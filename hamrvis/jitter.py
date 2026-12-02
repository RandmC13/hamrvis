"""Transition jitter, transition curvature and side-track erasure of the HAMR writes in a bundle.

Everything is read from the bundle (manifest, grain map, grain series), so a bundle copied away from its raw run files
can still be analysed. `hamrvis reduce` runs this as its last step (reduce.jitter_stage); `hamrvis jitter` runs it on
an existing bundle (main). The result goes into the run's manifest entry under "jitter", and the viewer shows it at
the end of the Write analysis section. docs/how-it-works.md ("Jitter and side-track erasure") has every definition.

The steps, in the order analyse() runs them:

    freezing temperature   T_f, the median decision temperature T_dec of the heated, settled, on-track grains, and
                           the freeze lag it implies on the track centre. Bundles reduced before T_f was taken
                           on-track are brought up to date (update_tf) and every grain is rescored (rescore)
    profile                the mean m_z across the on-track grain-map pixels, per pixel column, at the last frame:
                           what a reader would see (track_profile)
    transitions            every pair of neighbouring bits with opposite polarity (intended_transitions). The
                           intended position is the curved bit boundary b BL - lag(dy) averaged across the track
    detection              each transition is found in a window from the middle of the run before it to the middle
                           of the run after; its position is the centre of the change between the window's end levels
                           (centroid), or with --detector erf the centre of an erf fit (fit_transition)
    jitter                 standard deviation of (detected - intended); their mean (the mean position) is reported
                           apart and is not part of the jitter
    curvature              each transition found again in bands across the track; a parabola fitted to the band
                           means gives the bow and the radius, compared with the isotherm (curvature)
    measured lag           the centre-line lag whose isotherm best matches the band positions, and the laser
                           temperature on it, T_write (fit_measured_lag)
    thermal model          sigma_T / |dT/dx|, the jitter the spread of T_dec predicts (thermal_model)
    side-track erasure     each grain's sign just before the laser came near against its sign at the end, in bins of
                           distance from the track centre (erasure)
    field following        down to what temperature a cooling grain still follows a reversal of the head field:
                           P(follows | T at the reversal) and its 50 % point T_fw (field_follow)

Names used throughout: `model` is the head model (a vampire.Hamr built from the bundle's stored parameters), `run` is
one run's manifest entry, `dy` is a distance from the track centre (y - track centre), and BL, TW are the bit length
and track width.
"""
import argparse
import json
import math
import os
import time

import numpy as np

from . import __version__
from . import llb_head
from . import reduce as red
from . import vampire as vp

# write-analysis categories of grains the laser erased that settled into a final direction (have a decision moment)
DECIDED = ("full-field", "zero-field", "reversal")
# a transition whose half-step (the difference of the levels either side, halved) is below this is "not written"
MIN_AMPLITUDE = 0.1
# fewest grains a distance bin needs to take part in the erasure half-widths
MIN_BIN = 3
# "before the laser came near": the laser still far enough upstream that the track centre there is heated by only
# this fraction of the laser's rise above Tmin
PRE_RISE = 0.05
# how a transition's position is measured: the centre of the change (default) or the centre of an erf fit
DETECTORS = ("centroid", "erf")
# the transitions' window search: the shifts tried when too few transitions are found (in bit lengths, both ways)
SHIFT_SEARCH_STEPS_PER_BIT = 8
# the measured-lag search: the step of the trial lags (nm)
MEASURED_LAG_STEP = 0.005
# field following: a grain has a direction when |m_z |m|| is at least the write analysis's decision level (the window's
# thresholds["decision"], auto from the write: about 0.04 for a film erased right through, more with a high-Curie-temperature layer),
# never less than FOLLOW_MIN_MZ (a disordered grain's m_z fluctuates to about 0.03 - 0.05); the share is binned in
# this many K; the tail is the share that still follows this many sigma below T_fw
FOLLOW_MIN_MZ = 0.02
FOLLOW_BIN_K = 10
FOLLOW_TAIL_SIGMA = 3

curved_lag = red.curved_lag   # freeze lag at a distance dy from the track centre (the bit cells curve like it)

# What is where (the "# ----" headers below mark the same sections):
#   command line           add_arguments, _lag_arg, head_model
#   freezing temperature   freezing_temperatures, on_track_tf, thermal_model, update_tf, rescore
#   bundle data            grain_series, mz_at, pixel_centres, track_profile
#   finding a transition   _erf, fit_transition, centroid, _detect, intended_transitions
#   jitter                 the per-transition detection and the summary (jitter)
#   curvature              curvature
#   measured lag           fit_measured_lag, write_temperature
#   side-track erasure     laser_progress, clear_distance, before_frames, _half_width, erasure
#   field following        field_runs, field_follow
#   granular (MARS/LLB)    pixel_profile, transition_lag, llb_reanalyses: the pixel mesh and the re-reads
#                          (reanalyses) of the write's tracks after the later adjacent-track writes
#   one run                analyse: all of the above, written into the run's manifest entry
#                          (_reanalyses_windows: the later-adjacent-write profiles of a film-grid run's window)
#   report and command     _f, the _print_* helpers, report, main


# ------------------------------------------------------------------------------------------------ command line
def add_arguments(parser):
    parser.add_argument("bundle", help="bundle directory made by 'reduce'")
    parser.add_argument("--run", nargs="+", help="run ids (default: every HAMR write)")
    parser.add_argument("--lag", type=_lag_arg, default="measured", metavar="NM|measured|tf",
                        help="freeze lag on the track centre for the intended transition positions and bit cells "
                             "(default: measured -- the lag of the isotherm the transitions are found on, fitted to "
                             "their mean position across the track, and the write temperature it implies; a "
                             "MARS/LLB film gets the transition lag on its pixel profile); 'tf': from the on-track "
                             "T_f")
    parser.add_argument("--skip-first", type=int, default=0, metavar="N",
                        help="leave out the first N transitions of each track (turn-on transient; default 0)")
    parser.add_argument("--detector", choices=DETECTORS, default="centroid",
                        help="transition position: centroid = centre of the change across the window (default), "
                             "erf = centre of a least-squares erf fit")
    parser.add_argument("--slices", type=int, default=6, metavar="N",
                        help="bands across the track for the transition curvature (default 6; 0: none)")
    parser.add_argument("--bin", type=float, metavar="NM", help="|dy| bin width of the erasure profile (default TW / 4)")
    parser.add_argument("--json", metavar="FILE", help="also write the result to this file")
    parser.add_argument("--no-store", action="store_true",
                        help="do not write the result (or an updated T_f) into the bundle")


def _lag_arg(value):
    """--lag: 'tf' (None: from T_f), 'measured', or a lag in nm."""
    if value in ("measured", "tf"):
        return None if value == "tf" else value
    try:
        return float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"a lag in nm or 'measured', not {value!r}")


def head_model(params):
    """A vampire.Hamr filled from the parameters a bundle stores (Hamr.params()): enough for head(), track_centre(),
    track_of(), temperature() and freeze_lag() without the run's input file."""
    model = object.__new__(vp.Hamr)
    model.__dict__.update(lead=0.0, nl=0)                 # bundles before hamrvis 1.2.0 have no lead-in
    model.__dict__.update(params)
    # the order the tracks are written in: stored (as track_order) only when it is not the tracks in turn
    model.order = list(params.get("track_order") or range(int(params["n_tracks"])))
    return model


def head_for(bundle_dir, run_id, run):
    """The run's head model: the standard parametric Hamr, or the MarsHead that reads the run's own recorded
    trajectory when the run is a MARS/LLB write (its bundle entry has a llb.traj block pointing at the recorded
    rows, and the bundle stored them)."""
    recorded = (run.get("llb") or {}).get("traj")
    if recorded is None:
        return head_model(run["hamr"])
    return llb_head.MarsHead(run["hamr"], _load_traj(bundle_dir, run_id, recorded))


def _load_traj(bundle_dir, run_id, recorded):
    """The recorded trajectory rows as {column name: array}, from the bundle's traj file (one row per output
    frame)."""
    cols = recorded["columns"]
    data = np.fromfile(os.path.join(bundle_dir, run_id, recorded["file"]), np.float32) \
        .reshape(recorded["rows"], len(cols))
    return {c: data[:, i] for i, c in enumerate(cols)}


# ------------------------------------------------------------------------------------------------ freezing temperature
def freezing_temperatures(model, run):
    """T_dec of the grains T_f is the median of: decided (heated and settled), on the track, and decided while hotter
    than Tmin + 5 % of the laser's rise (under the laser, not a thermal flip far from it)."""
    grain_results, grain_y = run["analysis"]["grains"], run["grains"]["y"]
    on_track = red.on_track_mask(model, grain_y)
    min_temperature = model.Tmin + 0.05 * (model.Tmax - model.Tmin)
    return [g["T_dec"] for g, is_on_track in zip(grain_results, on_track)
            if is_on_track and g["category"] in DECIDED and g.get("T_dec", -1) > min_temperature]


def on_track_tf(model, run):
    """(T_f, number of grains): the median T_dec of the on-track freezing population; (None, 0) without any."""
    temperatures = freezing_temperatures(model, run)
    return (float(np.median(temperatures)), len(temperatures)) if temperatures else (None, 0)


def thermal_model(model, run, lag, measured=None):
    """The first-order thermal jitter model, sigma_x = sigma_T / |dT/dx|.

    sigma_T is the standard deviation of T_dec over the freezing population; |dT/dx| is the laser profile's along-track
    temperature gradient on the track centre at the freeze lag, (Tmax - Tmin) exp(-lag^2 / 2 sigma_x^2) lag / sigma_x^2.
    With `measured` (the measured jitter, nm) the result also holds its difference from the prediction in %.
    None without a lag or with fewer than two temperatures."""
    temperatures = freezing_temperatures(model, run)
    if len(temperatures) < 2 or not lag or lag <= 0:
        return None
    gaussian = math.exp(-lag ** 2 / (2 * model.sigma_x ** 2))
    gradient = (model.Tmax - model.Tmin) * gaussian * lag / model.sigma_x ** 2
    sigma_t = float(np.std(temperatures))
    result = dict(sigma_T_K=round(sigma_t, 2), n=len(temperatures), at_lag_nm=round(lag, 4),
                  at_K=round(model.Tmin + (model.Tmax - model.Tmin) * gaussian, 1),
                  gradient_K_per_nm=round(gradient, 4), predicted_nm=round(sigma_t / gradient, 4))
    if measured is not None and result["predicted_nm"] > 0:
        result["difference_pct"] = round(100 * (measured - result["predicted_nm"]) / result["predicted_nm"], 1)
    return result


def update_tf(model, run):
    """Bring a run reduced before T_f was taken on-track up to date: the on-track T_f, its freeze lag, and every
    grain rescored. Left alone when T_f was given with --freezing-temperature or is already on-track. The freezing
    temperature is stored as the "freezing" record (the "Tc" keys of bundles before hamrvis 1.2.0 are replaced).
    Returns (old T_f, new T_f) when it changed the run, else None."""
    old = red.freezing_of(run)
    source = str(old.get("source") or "")
    if old.get("kind") == "given" or source.startswith("given on the command line") \
            or source.startswith(red.TF_SOURCES_ON_TRACK):
        return None
    new_tf, n_grains = on_track_tf(model, run)
    lag = model.freeze_lag(new_tf) if new_tf and model.Tmin < new_tf < model.Tmax else 0.0
    for key in ("Tc", "Tc_source", "Tc_kind", "Tc_n"):
        run.pop(key, None)
    run.update(freezing=dict(T=new_tf, kind="inferred", n=n_grains, source=red.TF_SOURCE + " (updated by hamrvis jitter)"),
               freeze_lag_nm=lag)
    rescore(model, run, lag)
    return old.get("T"), new_tf


def _outcome_correct(grain, intended):
    return bool(grain["category"] not in ("unheated", "undecided", "empty") and intended is not None and intended != 0
                and np.sign(grain["final"]) == intended)


def rescore(model, run, lag):
    """Give every grain its track, bit, intended direction and outcome again at a freeze lag, against the curved bit
    cells (as the reducer scores). run with a "track" is one write window's analysis: a grain of another track is
    not addressed by that window and keeps intended None. The other magnetic components (scored against the
    recording layer's bits) are rescored with it, and the scores of the components' summaries follow. Returns how
    many grains changed outcome."""
    window_track = run["track"] if isinstance(run.get("analysis"), dict) and "track" in run else None
    rows = run["analysis"]["grains"]
    n_changed = 0
    for grain, x, y in zip(rows, run["grains"]["x"], run["grains"]["y"]):
        if window_track is not None and grain.get("track") != window_track:
            correct = False
        else:
            track, bit, intended = red.intended_bit(model, x, y, lag)
            correct = _outcome_correct(grain, intended)
            grain["track"], grain["bit"], grain["intended"] = track, bit, intended
        n_changed += correct != grain.get("correct")
        grain["correct"] = correct
    comps = run.get("components") or []
    if comps and comps[0].get("summary"):
        comps[0]["summary"].update(correct=sum(g["correct"] for g in rows), freeze_lag_nm=lag,
                                   freezing=red.freezing_of(run))
    for comp in comps[1:]:
        part = (comp.get("analysis") or {}).get("grains")
        if not part:
            continue
        for grain, rec in zip(part, rows):
            grain["bit"], grain["intended"] = rec["bit"], rec["intended"]
            grain["correct"] = _outcome_correct(grain, rec["intended"])
        if comp.get("summary"):
            comp["summary"]["correct"] = sum(g["correct"] for g in part)
    return n_changed


# ------------------------------------------------------------------------------------------------ bundle data
def grain_series(bundle_dir, run_id, run):
    """(series, scale, lead columns). series: the grain series memory-mapped, [frames, grains, 4] holding (unit m_x,
    m_y, m_z, |m|) per grain, multiplied by scale to give the values; lead columns: [frames, n] with time first."""
    info, n_grains = run["grain_series"], len(run["grains"]["id"])
    is_float = info.get("dtype") == "f32"
    series = np.memmap(os.path.join(bundle_dir, run_id, "grains.f32" if is_float else "grains.i16"),
                       np.float32 if is_float else np.int16, "r", shape=(info["frames"], n_grains, 4))
    lead_columns = np.fromfile(os.path.join(bundle_dir, run_id, "grain_lead.f64")).reshape(info["frames"], -1)
    return series, (1.0 if is_float else 1 / 32767), lead_columns


def mz_at(series, scale, frames, grains):
    """m_z |m| of each given grain at its given frame (frames and grains are paired, one frame per grain)."""
    values = np.asarray(series[frames, grains], np.float64) * scale
    return values[..., 2] * values[..., 3]


def pixel_centres(map_info):
    """A function giving the film position (nm) of the centre of grain-map pixel i along either axis: the mean of the
    atom columns the pixel holds (as the viewer's pixC)."""
    atom_pitch = map_info.get("atom_pitch_nm") or map_info["pitch_nm"]
    atoms_per_pixel = max(1, round(map_info["pitch_nm"] / atom_pitch))
    return lambda i: atom_pitch * (np.asarray(i) * atoms_per_pixel + (atoms_per_pixel - 1) / 2)


def track_profile(model, map_info, grain_map, grain_mz, track, dy_lo=None, dy_hi=None):
    """(x of every pixel column, mean m_z of the column's pixels). The pixels are those within half a track width of
    the track's centre, or with dy_lo <= dy < dy_hi when given; each pixel takes its grain's m_z; columns without a
    grain pixel are NaN."""
    centre_of = pixel_centres(map_info)
    row_dy = centre_of(np.arange(map_info["ny"])) - model.track_centre(track)
    rows = np.abs(row_dy) <= model.TW / 2 if dy_lo is None else (row_dy >= dy_lo) & (row_dy < dy_hi)
    grain_of_pixel = grain_map[rows]
    has_grain = grain_of_pixel >= 0
    pixel_mz = np.where(has_grain, grain_mz[np.where(has_grain, grain_of_pixel, 0)], 0.0)
    has_grain &= np.isfinite(pixel_mz)
    pixels_per_column = has_grain.sum(0)
    column_mean = np.where(pixels_per_column > 0,
                           np.where(has_grain, pixel_mz, 0).sum(0) / np.maximum(pixels_per_column, 1), np.nan)
    return centre_of(np.arange(map_info["nx"])), column_mean


def grain_track_profile(model, grain_x, grain_y, grain_mz, track, dy_lo=None, dy_hi=None):
    """The track's mz profile for a grain-based run (MARS/LLB bundles have no grain map: the magnetic unit is
    the grain itself). The grains within half a track width of the track's centre (or with dy_lo <= dy < dy_hi
    when given) are binned in equal columns along x; each column's value is its grains' mean m_z, NaN where a
    column holds no grain. Same output as track_profile: (x of every column, the column means)."""
    grain_x = np.asarray(grain_x, float)
    grain_y = np.asarray(grain_y, float)
    dy = grain_y - model.track_centre(track)
    rows = (np.abs(dy) <= model.TW / 2) if dy_lo is None else (dy >= dy_lo) & (dy < dy_hi)
    x = grain_x[rows]
    m = grain_mz[rows]
    p = max(1.5, model.TW / 8)          # column width (nm): a fraction of a bit (BL), the detector's resolution
    n = int(math.ceil(model.Lx / p))
    idx = np.clip(np.floor(np.asarray(x) / p).astype(np.int64), 0, n - 1)
    count = np.zeros(n, np.int64)
    total = np.zeros(n, np.float64)
    np.add.at(count, idx, 1)
    np.add.at(total, idx, m)
    column_mean = np.where(count > 0, total / np.maximum(count, 1), np.nan)
    return p * (np.arange(n) + 0.5), column_mean


# ------------------------------------------------------------------------------------------------ finding a transition
def _erf(x):
    """erf to 1.5e-7 (Abramowitz and Stegun 7.1.26), vectorised, so no scipy is needed."""
    sign, x = np.sign(x), np.abs(x)
    t = 1 / (1 + 0.3275911 * x)
    poly = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t
    return sign * (1 - poly * np.exp(-x * x))


def fit_transition(x, profile, window_start, window_end, direction, w_min=0.01):
    """Least-squares fit of profile = level + amplitude erf((x - x0) / (sqrt(2) w)) over the window, with the sign of
    amplitude that of `direction` (+1: the profile rises).

    x0 and w are searched on a grid (201 positions across the window and 28 widths from w_min to the window length),
    then on a finer grid around the best; for each (x0, w) the amplitude and level follow by linear least squares.
    Returns dict(x0, w, A amplitude, B level, rms residual, edge: x0 within 1.5 coarse steps of a window end) or None
    when nothing fits."""
    in_window = (x >= window_start) & (x <= window_end) & np.isfinite(profile)
    x, y = np.asarray(x, float)[in_window], np.asarray(profile, float)[in_window]
    if len(x) < 4 or np.ptp(x) <= 0:
        return None
    w_min = max(w_min, 1e-3)
    y_mean, y_dev = y.mean(), y - y.mean()

    def best_fit(centres, widths):
        """The best (x0, w, amplitude, level, squared error) on this grid of centres and widths."""
        basis = _erf((x[None, None, :] - centres[:, None, None]) / (math.sqrt(2) * widths[None, :, None]))
        basis_mean = basis.mean(-1)
        basis_dev = basis - basis_mean[..., None]
        basis_var, covariance = (basis_dev ** 2).sum(-1), (basis_dev * y_dev).sum(-1)
        amplitude = covariance / np.where(basis_var > 1e-12, basis_var, 1)
        squared_error = np.where((basis_var > 1e-12) & (amplitude * direction > 0),
                                 (y_dev ** 2).sum() - amplitude * covariance, np.inf)
        i, j = np.unravel_index(np.argmin(squared_error), squared_error.shape)
        return (centres[i], widths[j], amplitude[i, j], y_mean - amplitude[i, j] * basis_mean[i, j],
                squared_error[i, j])

    coarse_step = (window_end - window_start) / 200
    width_ratio = ((window_end - window_start) / w_min) ** (1 / 27)        # between neighbouring coarse widths
    x0, w, *_ = best_fit(np.linspace(window_start, window_end, 201), np.geomspace(w_min, window_end - window_start, 28))
    x0, w, amplitude, level, squared_error = best_fit(
        np.linspace(max(window_start, x0 - coarse_step), min(window_end, x0 + coarse_step), 41),
        np.geomspace(max(w_min, w / width_ratio), w * width_ratio, 25))
    if not np.isfinite(squared_error):
        return None
    return dict(x0=float(x0), w=float(w), A=float(amplitude), B=float(level),
                rms=float(math.sqrt(max(squared_error, 0) / len(x))),
                edge=bool(x0 - window_start < 1.5 * coarse_step or window_end - x0 < 1.5 * coarse_step))


def centroid(x, profile, window_start, window_end, direction):
    """The centre of the change of the profile across the window.

    The levels before and after the change, a and b, are the means of the first and last tenth of the window's columns
    (at least two each). Then x0 = x_first + integral of (profile - b) / (a - b) dx: the integrand is 1 before the
    change and 0 after it, so the integral is the distance to the change. For a sharp step that is the step, for an
    erf its centre, for a staircase of grain-sized steps the mean of the steps weighted by their heights.

    Returns dict(x0, levels [a, b], step (b - a) / 2, edge: x0 within a column of a window end). x0 is None when the
    step is smaller than MIN_AMPLITUDE or goes against `direction`. None when the window holds fewer than 4 columns."""
    in_window = (x >= window_start) & (x <= window_end) & np.isfinite(profile)
    x, y = np.asarray(x, float)[in_window], np.asarray(profile, float)[in_window]
    if len(x) < 4:
        return None
    n_end = max(2, len(x) // 10)
    level_before, level_after = float(y[:n_end].mean()), float(y[-n_end:].mean())
    result = dict(levels=[level_before, level_after], step=(level_after - level_before) / 2, x0=None, edge=False)
    if abs(result["step"]) < MIN_AMPLITUDE or np.sign(result["step"]) != direction:
        return result
    fraction_before = (y - level_after) / (level_before - level_after)          # 1 before the change, 0 after it
    x0 = float(x[0] + np.sum((fraction_before[1:] + fraction_before[:-1]) / 2 * np.diff(x)))   # trapezoid integral
    column_spacing = float(np.median(np.diff(x)))
    result.update(x0=x0, edge=bool(x0 - x[0] < column_spacing or x[-1] - x0 < column_spacing))
    return result


def _detect(x, profile, window_start, window_end, direction, detector, w_min):
    """Both estimates of one transition (the centre of the change and the erf fit, whose width is kept either way),
    and which one is the detected position, or the reason there is none ("left_out")."""
    out = {}
    fit = fit_transition(x, profile, window_start, window_end, direction, w_min=w_min)
    if fit:
        out.update(x_erf=fit["x0"], width=fit["w"], amplitude=fit["A"], level=fit["B"], rms=fit["rms"])
    change = centroid(x, profile, window_start, window_end, direction)
    if change:
        out.update(x_centroid=change["x0"], levels=change["levels"], step=change["step"])
    if detector == "erf":
        if fit is None:
            out["left_out"] = "no fit"
        elif abs(fit["A"]) < MIN_AMPLITUDE:
            out["left_out"] = f"no transition written (|A| < {MIN_AMPLITUDE})"
        elif fit["edge"]:
            out["left_out"] = "fit centre at the window edge"
        else:
            out["x_detected"] = fit["x0"]
    else:
        if change is None:
            out["left_out"] = "no profile in the window"
        elif abs(change["step"]) < MIN_AMPLITUDE:
            out["left_out"] = f"no transition written (|step| < {MIN_AMPLITUDE})"
        elif np.sign(change["step"]) != direction:
            out["left_out"] = "the profile changes the other way"
        elif change["edge"]:
            out["left_out"] = "centre at the window edge"
        else:
            out["x_detected"] = change["x0"]
    return out


def intended_transitions(model, track):
    """The transitions the bit sequence asks for on a track: [(bit, direction, run_before, run_after)] for every bit b
    whose polarity is opposite to bit b - 1 (both written, nonzero). direction is the polarity after the transition
    (+1: up); run_before and run_after are the lengths, in bits, of the runs of equal polarity either side."""
    n_bits, sequence = model.bits_per_track, model.sequence
    polarity = [int(np.sign(sequence[track * n_bits + bit] * model.field_uz)) if track * n_bits + bit < len(sequence)
                else 0 for bit in range(n_bits)]
    transitions = []
    for bit in range(1, n_bits):
        if polarity[bit - 1] and polarity[bit] and polarity[bit] != polarity[bit - 1]:
            run_before = next((k for k in range(1, bit + 1)
                               if bit - k - 1 < 0 or polarity[bit - k - 1] != polarity[bit - 1]), bit)
            run_after = next((k for k in range(1, n_bits - bit + 1)
                              if bit + k >= n_bits or polarity[bit + k] != polarity[bit]), n_bits - bit)
            transitions.append((bit, polarity[bit], run_before, run_after))
    return transitions


# ------------------------------------------------------------------------------------------------ jitter
def jitter(h, M, gm, mz, lag, skip_first=0, detector="centroid", reach=None, slices=6, track_subset=None):
    """(per-transition list, summary, per-track profiles {track, x0, dx, m}) (module docstring). M/gm/mz: the
    bundle's grain map (its info, the grain id per pixel and the final m_z per grain), each track's profile the
    pixel columns' means. reach(t): the largest x of track t the laser had passed and left to cool by the last
    frame (default: all of it). track_subset: the tracks to include (default: all; one write window's own
    track)."""
    def profile_of_track(track, dy_lo=None, dy_hi=None):
        return track_profile(h, M, gm, mz, track, dy_lo, dy_hi)
    return _jitter(h, profile_of_track, M["pitch_nm"] / 4, lag, skip_first, detector, reach, slices, track_subset)


def _jitter(model, profile_of_track, w_min, lag, skip_first=0, detector="centroid", reach=None, slices=6,
            track_subset=None):
    """The transition search of jitter() on pre-built profiles: profile_of_track(track, dy_lo, dy_hi) ->
    (x of every column, the column's m_z) and w_min the smallest transition width the fit attempts
    (the profile's resolution). Bundle entry: the grain map's pixels (jitter), or, for a grain-based run
    (no grain map), the track's grains binned in columns (grain_track_profile called from analyse).
    track_subset: the tracks to include (default: all, as for a pooled analysis; a window's own track for a
    per-window one)."""
    # The intended position of a transition is the curved boundary b BL - lag(dy) averaged across the track, as the
    # detected position is a cross-track mean: b BL - mean_curved_lag. (A model without sigmas: the straight lag.)
    if hasattr(model, "sigma_x") and lag > 0:
        mean_curved_lag = float(curved_lag(model, lag, np.linspace(-model.TW / 2, model.TW / 2, 401)).mean())
    else:
        mean_curved_lag = lag
    profiles, tracks = [], []
    for track in (track_subset if track_subset is not None else range(model.n_tracks)):
        x, profile = profile_of_track(track)
        profiles.append(dict(track=track, x0=round(float(x[0]), 4),
                             dx=round(float(x[1] - x[0]), 6) if len(x) > 1 else 0.0,
                             m=[None if not np.isfinite(v) else round(float(v), 4) for v in profile]))
        tracks.append((track, x, profile))

    def windows(shift):
        """Every intended transition with its window moved by shift: (track, x, profile, index on the track, bit,
        direction, run_before, run_after, intended x, window start, window end, reason it cannot be measured or None)."""
        for track, x, profile in tracks:
            written_up_to = reach(track) if reach else math.inf
            for index, (bit, direction, run_before, run_after) in enumerate(intended_transitions(model, track)):
                x_intended = bit * model.BL - mean_curved_lag + red.bit_origin(model, track)
                window_start = x_intended + shift - run_before * model.BL / 2
                window_end = x_intended + shift + run_after * model.BL / 2
                if index < skip_first:
                    reason = "skipped (--skip-first)"
                elif window_start < 0 or window_end > model.Lx:
                    reason = "window off the film"
                elif window_end > written_up_to:
                    reason = "not written yet: the laser had not passed it by the end"
                else:
                    reason = None
                yield (track, x, profile, bit, direction, run_before, run_after, x_intended, window_start, window_end,
                       reason)

    def quick_residuals(shift):
        """detected - intended of the transitions the centre-of-change detector finds with the windows moved by shift."""
        residuals = []
        for _, x, profile, _, direction, _, _, x_intended, start, end, reason in windows(shift):
            if reason is None:
                change = centroid(x, profile, start, end, direction)
                if change and change["x0"] is not None and not change["edge"]:
                    residuals.append(change["x0"] - x_intended)
        return residuals

    # Where are the transitions? Windows centred on the intended positions find them when the lag is about right.
    # When it is off by a large part of a bit (a poor T_f, or a given --lag), the shift across +-1 bit that finds the
    # most is taken. The windows are then centred on the median position found.
    first_pass = quick_residuals(0.0)
    n_intended = max(1, sum(len(intended_transitions(model, track)) for track, _, _ in tracks))
    if len(first_pass) < 0.5 * n_intended:
        shifts = np.arange(-model.BL, model.BL + 1e-9, model.BL / SHIFT_SEARCH_STEPS_PER_BIT)
        n_found, _, best_shift = max((len(quick_residuals(shift)), -abs(shift), shift) for shift in shifts)
        if n_found > len(first_pass):
            first_pass = quick_residuals(best_shift)
    window_shift = float(np.median(first_pass)) if len(first_pass) >= 3 else 0.0

    transitions = []
    for (track, x, profile, bit, direction, run_before, run_after, x_intended, start, end,
         reason) in windows(window_shift):
        entry = dict(track=track, bit=bit, direction=direction, run_before=run_before, run_after=run_after,
                     x_intended=round(x_intended, 4), window=[round(start, 4), round(end, 4)])
        if reason:
            entry["left_out"] = reason
        else:
            for key, value in _detect(x, profile, start, end, direction, detector, w_min).items():
                if key == "left_out":
                    entry[key] = value
                elif isinstance(value, list):
                    entry[key] = [round(v, 4) for v in value]
                else:
                    entry[key] = None if value is None else round(float(value), 4)
            if "x_detected" in entry:
                entry["residual"] = round(entry["x_detected"] - x_intended, 4)
        transitions.append(entry)

    detected = [t for t in transitions if "left_out" not in t]
    residuals = np.array([t["residual"] for t in detected])
    summary = dict(detector=detector, intended_lag_nm=round(mean_curved_lag, 4), window_shift_nm=round(window_shift, 4),
                   transitions=len(transitions), detected=len(detected), left_out=len(transitions) - len(detected))
    if len(residuals):
        widths = [t["width"] for t in detected if t.get("width") is not None]
        summary.update(offset_nm=round(float(residuals.mean()), 4),
                       median_width_nm=round(float(np.median(widths)), 4) if widths else None)
    if len(residuals) >= 2:
        summary.update(jitter_nm=round(float(residuals.std(ddof=1)), 4),
                       relative_uncertainty=round(1 / math.sqrt(2 * (len(residuals) - 1)), 4))
    for run_key in ("run_before", "run_after"):          # pattern dependence: mean residual by run length
        by_length = {}
        for t in detected:
            by_length.setdefault(t[run_key], []).append(t["residual"])
        summary["by_" + run_key] = {
            str(length): dict(n=len(values), mean_nm=round(float(np.mean(values)), 4),
                              std_nm=round(float(np.std(values, ddof=1)), 4) if len(values) > 1 else None)
            for length, values in sorted(by_length.items())}
    if slices and detected and hasattr(model, "sigma_x"):
        summary["curvature"] = curvature(model, profile_of_track, lag, detected, tracks, slices)
    return transitions, summary, profiles


# ------------------------------------------------------------------------------------------------ curvature
def curvature(model, profile_of_track, lag, detected, tracks, slices):
    """The mean shape of the transitions across the track.

    The track is cut into `slices` equal bands of dy. In each band the profile is built from that band's pixels only,
    and every detected transition is located again in it (centre of the change, same window length, centred on the
    transition's whole-track position); its position relative to the whole-track position is averaged over the
    transitions. A parabola a + c dy^2, weighted by the number found per band, gives the bow c (TW/2)^2 (positive:
    the track edges lead the centre, ahead in the head's direction) and the radius 1 / (2c) at the centre.

    The model is the isotherm of the lag: position -curved_lag(dy) plus its mean across the track, bow
    lag - lag(TW/2), radius sigma_y^2 lag / sigma_x^2. model_mean_position_nm, lag - (mean of curved_lag across the
    track), is how far the averaged curved boundary lies ahead of the centre-line one."""
    half_width = model.TW / 2
    edges = np.linspace(-half_width, half_width, slices + 1)
    edges[-1] += 1e-9                                        # so the last band includes its upper edge
    offsets_per_band = [[] for _ in range(slices)]
    for track, x, _ in tracks:
        band_profiles = [profile_of_track(track, dy_lo=edges[i], dy_hi=edges[i + 1])[1] for i in range(slices)]
        for t in (t for t in detected if t["track"] == track):
            x_detected = t["x_detected"]
            start = x_detected - t["run_before"] * model.BL / 2
            end = x_detected + t["run_after"] * model.BL / 2
            for i in range(slices):
                change = centroid(x, band_profiles[i], start, end, t["direction"])
                if change and change["x0"] is not None and not change["edge"]:
                    offsets_per_band[i].append(change["x0"] - x_detected)
    mean_lag = float(curved_lag(model, lag, np.linspace(-half_width, half_width, 401)).mean())
    bands = []
    for i in range(slices):
        offsets = np.array(offsets_per_band[i])
        band_end = min(edges[i + 1], half_width)
        band_dys = np.linspace(edges[i], band_end, 41)
        bands.append(dict(dy_lo=round(float(edges[i]), 4), dy_hi=round(float(band_end), 4),
                          dy=round(float((edges[i] + band_end) / 2), 4), n=len(offsets),
                          mean_nm=round(float(offsets.mean()), 4) if len(offsets) else None,
                          sem_nm=round(float(offsets.std(ddof=1) / math.sqrt(len(offsets))), 4)
                          if len(offsets) > 1 else None,
                          model_nm=round(float(mean_lag - curved_lag(model, lag, band_dys).mean()), 4)))
    result = dict(slices=bands, model_bow_nm=round(float(lag - curved_lag(model, lag, half_width)), 4),
                  model_mean_position_nm=round(lag - mean_lag, 4),
                  model_radius_nm=round(model.sigma_y ** 2 * lag / model.sigma_x ** 2, 4) if lag > 0 else None)
    usable = [b for b in bands if b["n"] >= 3]
    if len(usable) >= 3:
        band_means = np.array([b["mean_nm"] for b in usable])
        design = np.stack([np.ones(len(usable)), np.array([b["dy"] for b in usable]) ** 2], 1)   # columns: 1, dy^2
        weight = np.sqrt(np.array([b["n"] for b in usable], float))
        intercept, c = np.linalg.lstsq(design * weight[:, None], band_means * weight, rcond=None)[0]
        result.update(a_nm=round(float(intercept), 4), c_per_nm=round(float(c), 6),
                      bow_nm=round(float(c * half_width ** 2), 4), radius_nm=round(float(1 / (2 * c)), 4) if c > 0 else None)
    return result


# ------------------------------------------------------------------------------------------------ measured lag
def fit_measured_lag(model, lag0, offset, curvature_result):
    """The centre-line freeze lag L of the isotherm the transitions actually lie on, from where they were found at the
    lag lag0 (usually the T_f lag).

    In each band of dy, the transitions' mean position against b BL - lag0 is offset + model_mean_position + band
    mean (the residuals are against the curved boundary averaged across the track, which is model_mean_position
    ahead of b BL - lag0). The isotherm with centre-line lag L puts that band at lag0 - (mean over the band of
    curved_lag(L, dy)). L minimises the weighted squared differences (weights 1 / sem^2, or the number found when a
    band has no sem), searched in MEASURED_LAG_STEP steps; its error is where the misfit rises by
    max(1, misfit / (bands - 1)). The write temperature T_write is the laser temperature on the track centre at L.

    Returns dict(lag_nm, err_nm, T_write_K, T_write_err_K, bands, chi2, weights), or None with fewer than two bands
    holding three or more transitions."""
    bands = [b for b in curvature_result["slices"] if b["mean_nm"] is not None and b["n"] >= 3]
    if len(bands) < 2:
        return None
    band_positions = np.array([offset + curvature_result["model_mean_position_nm"] + b["mean_nm"] for b in bands])
    sems = [b.get("sem_nm") for b in bands]
    weighted_by_sem = all(sem for sem in sems)
    weights = (np.array([1 / max(sem, 1e-3) ** 2 for sem in sems]) if weighted_by_sem
               else np.array([b["n"] for b in bands], float))
    band_dys = np.array([np.linspace(b["dy_lo"], b["dy_hi"], 41) for b in bands])                # [bands, 41]
    trial_lags = np.arange(0.0, max(3 * lag0, 4 * model.sigma_x) + 1e-9, MEASURED_LAG_STEP)
    aspect = (model.sigma_x / model.sigma_y) ** 2
    predicted = lag0 - np.sqrt(np.maximum(trial_lags[:, None, None] ** 2 - aspect * band_dys[None] ** 2, 0)).mean(-1)
    misfit = (weights * (band_positions - predicted) ** 2).sum(1)                                 # per trial lag
    best = int(np.argmin(misfit))
    n_bands = len(bands)
    threshold = misfit[best] + (max(1.0, misfit[best] / (n_bands - 1)) if weighted_by_sem
                                else misfit[best] / max(n_bands - 1, 1))
    within = np.where(misfit <= threshold)[0]
    lag = float(trial_lags[best])
    error = float((trial_lags[within].max() - trial_lags[within].min()) / 2) if len(within) > 1 else MEASURED_LAG_STEP
    t_write, dt_dlag = write_temperature(model, lag)
    return dict(lag_nm=round(lag, 4), err_nm=round(error, 4), T_write_K=round(t_write, 1),
                T_write_err_K=round(dt_dlag * error, 1), bands=n_bands, chi2=round(float(misfit[best]), 4),
                weights="1/sem^2" if weighted_by_sem else "transitions found")


def write_temperature(model, lag):
    """(T_write_K, dT_write_d_lag): the laser temperature on the track centre lag nm behind the laser centre -- the
    isotherm the transitions lie on: T = T_min + (T_max - T_min) exp(-lag^2 / 2 sigma_x^2)."""
    gaussian = math.exp(-lag ** 2 / (2 * model.sigma_x ** 2))
    t_write = model.Tmin + (model.Tmax - model.Tmin) * gaussian
    return t_write, (model.Tmax - model.Tmin) * gaussian * lag / model.sigma_x ** 2


# ------------------------------------------------------------------------------------------------ side-track erasure
def laser_progress(model, steps):
    """(progress per frame, track_spacing): how far the laser has got, as one non-decreasing number per frame,
    track * track_spacing + head x. A point x of a track has been passed by a distance d once
    progress >= track * track_spacing + x + d."""
    head_x, _, _ = model.head(steps)
    head_track = model.laser_tracks(steps)
    track_spacing = 10 * (model.Lx + model.BL + model.NPS + 100)   # larger than any head x, so tracks never overlap
    return head_track * track_spacing + head_x, track_spacing


def clear_distance(model):
    """How far from the laser centre the track centre is back to Tmin + PRE_RISE of the laser's rise:
    sigma_x sqrt(2 ln(1 / PRE_RISE)), about 2.4 sigma_x."""
    return model.sigma_x * math.sqrt(2 * math.log(1 / PRE_RISE))


def before_frames(model, steps, grain_x, grain_y):
    """Per grain, the last frame before the laser came near it on its track's pass (the laser centre still at least
    clear_distance upstream); -1 when the laser started closer than that."""
    progress, track_spacing = laser_progress(model, steps)
    reached_at = model.track_of(grain_y) * track_spacing + np.asarray(grain_x) - clear_distance(model)
    return np.searchsorted(progress, reached_at, side="right") - 1


def _half_width(bins, key):
    """The |dy| where `key` ("erased" or "written") falls through 0.5 going out from the track centre, interpolated
    between bin centres, using bins of MIN_BIN or more grains. None if it does not start at 0.5 or more, or never
    falls below it."""
    points = [((b["lo_nm"] + b["hi_nm"]) / 2, b[key]) for b in bins if b[key] is not None and b["n_" + key] >= MIN_BIN]
    if not points or points[0][1] < 0.5:
        return None
    for (dy_in, value_in), (dy_out, value_out) in zip(points, points[1:]):
        if value_in >= 0.5 > value_out:
            return round(dy_in + (value_in - 0.5) / (value_in - value_out) * (dy_out - dy_in), 4)
    return None


def erasure(model, run, series, scale, lead_columns, lag, settled, bin_nm=None, window=None):
    """Did writing this track destroy the data beside it?

    Each grain is compared with itself: its sign just before the laser came near (before_frames) against its sign
    at the last frame. Only grains the laser has passed, with |m_z| >= settled before it came, take part.
      erased      = 1 - mean(sign before x sign after): 0 when every grain kept its sign, about 1 when none of the
                    old data is left (scrambled or overwritten; half of erased is the share that flipped)
      overwritten = mean(sign after x the written track's bit at that place, curved cells): how much of a region now
                    follows the track being written ("written" in the bins)
    Both in bins of |dy| and of signed dy, with the erased half-width, how far erasure reaches past the track edge,
    and the shares on the track, in the adjacent track (TW/2 < |dy| <= 3TW/2) and beyond it.

    window = (track, f0, f1) restricts the measurement to one write window: "before" is the last frame before this
    window's own sweep came near the grain (the other tracks' sweeps, before or after it, do not count), "after" is
    the window's last frame, and dy and the written bits are taken against the window's track."""
    grain_x, grain_y = np.asarray(run["grains"]["x"], float), np.asarray(run["grains"]["y"], float)
    n_grains, n_frames = len(grain_x), series.shape[0]
    magnetic_atoms = run["grains"].get("magnetic_atoms")
    is_magnetic = np.asarray(magnetic_atoms) > 0 if magnetic_atoms is not None else np.ones(n_grains, bool)
    steps = np.rint(lead_columns[:, 0] / model.dt).astype(np.int64)
    progress, track_spacing = laser_progress(model, steps)
    if window:
        t_w, f0, f1 = window
        on_track_mask = model.laser_tracks(steps) == t_w
        progress = np.where(on_track_mask, progress, -np.inf)
        centre = model.track_centre(t_w)
        dy = grain_y - centre
        final_frame = f1
        reached_at = t_w * track_spacing + grain_x - clear_distance(model)
        passed = progress[f1] >= t_w * track_spacing + grain_x + clear_distance(model)
        before_frame = np.searchsorted(progress, reached_at, side="right") - 1
        before_ok = (before_frame >= f0) & (before_frame <= f1)
    else:
        dy = grain_y - np.array([model.track_centre(int(track)) for track in model.track_of(grain_y)])
        final_frame = n_frames - 1
        before_frame = before_frames(model, steps, grain_x, grain_y)
        passed = progress[-1] >= model.track_of(grain_y) * track_spacing + grain_x + clear_distance(model)
        before_ok = before_frame >= 0
    abs_dy = np.abs(dy)
    mz_final = mz_at(series, scale, np.full(n_grains, final_frame), np.arange(n_grains))
    mz_before = np.where(before_ok, mz_at(series, scale, np.maximum(before_frame, 0), np.arange(n_grains)),
                         np.nan)
    ordered = is_magnetic & passed & before_ok & (np.abs(mz_before) >= settled) & np.isfinite(mz_final)
    kept_sign = np.sign(mz_before) * np.sign(mz_final)                    # +1 kept, -1 flipped
    if window:
        # the written track's bit at each place, curved cells, at the window's track (a grain of the adjacent track
        # in this window's bit cells has now been overwritten by it)
        t_w = window[0]
        origin = red.bit_origin(model, t_w)
        lag_here = red.curved_lag(model, lag, dy) if lag else 0.0
        bits = np.floor((grain_x - origin + lag_here) / model.BL).astype(int)
        cell = t_w * model.bits_per_track + bits
        seq = np.asarray(model.sequence[: model.n_tracks * model.bits_per_track] or [0])
        pol = np.where(cell < len(seq), seq[np.clip(cell, 0, len(seq) - 1)], 0)
        intended = np.where((bits >= 0) & (bits < model.bits_per_track), np.sign(pol * model.field_uz), 0)
    else:
        intended = np.array([red.intended_bit(model, x, y, lag)[2] for x, y in zip(grain_x, grain_y)])
    in_bit_cell = is_magnetic & passed & (intended != 0) & np.isfinite(mz_final)
    follows_bit = np.sign(mz_final) * intended                            # +1 follows the written track's bit
    bin_nm = bin_nm or model.TW / 4

    def bin_row(in_bin, lo, hi):
        counted, in_cell = in_bin & ordered, in_bin & in_bit_cell
        return dict(lo_nm=round(lo, 4), hi_nm=round(hi, 4), grains=int((in_bin & is_magnetic & passed).sum()),
                    n_erased=int(counted.sum()),
                    erased=round(float(1 - kept_sign[counted].mean()), 4) if counted.any() else None,
                    n_written=int(in_cell.sum()),
                    written=round(float(follows_bit[in_cell].mean()), 4) if in_cell.any() else None)

    widest = abs_dy[is_magnetic].max() if is_magnetic.any() else 0
    n_bins = int(math.ceil(widest / bin_nm + 1e-9))
    by_abs_dy = [bin_row((abs_dy >= k * bin_nm) & (abs_dy < (k + 1) * bin_nm), k * bin_nm, (k + 1) * bin_nm)
                 for k in range(n_bins)]
    by_dy = [bin_row((dy >= k * bin_nm) & (dy < (k + 1) * bin_nm), k * bin_nm, (k + 1) * bin_nm)
             for k in range(-n_bins, n_bins)]

    def region(in_region):
        counted, in_cell = in_region & ordered, in_region & in_bit_cell
        return dict(n=int(counted.sum()), erased=round(float(1 - kept_sign[counted].mean()), 4) if counted.any() else None,
                    overwritten=round(float(follows_bit[in_cell].mean()), 4) if in_cell.any() else None)

    erased_half_width = _half_width(by_abs_dy, "erased")
    return dict(bin_nm=round(bin_nm, 4), profile=by_abs_dy, profile_signed=[b for b in by_dy if b["grains"]],
                settled=settled, pre_rise=PRE_RISE, ordered_before=int(ordered.sum()),
                not_ordered_before=int((is_magnetic & passed & ~ordered).sum()),
                not_passed=int((is_magnetic & ~passed).sum()),
                erase_half_width_nm=erased_half_width, written_half_width_nm=_half_width(by_abs_dy, "written"),
                erased_beyond_edge_nm=round(erased_half_width - model.TW / 2, 4) if erased_half_width is not None else None,
                on_track=region(abs_dy <= model.TW / 2),
                adjacent_track=region((abs_dy > model.TW / 2) & (abs_dy <= 1.5 * model.TW)),
                far=region(abs_dy > 1.5 * model.TW), n_tracks=model.n_tracks)


# ------------------------------------------------------------------------------------------------ field following
def field_runs(signs):
    """The field's reversals in a sequence of field signs (+1, -1, 0 = off), one per frame: [(last frame of the old
    sign, first frame of the new sign, last frame of the new sign)]. The field ramps through zero between bits (a
    recorded MARS trajectory has rows at 0 there), so a gap of zeros between opposite signs is a reversal when it is
    shorter than either run of field beside it; a longer gap is the field turned off, not reversed."""
    signs = np.asarray(signs, int)
    on = np.nonzero(signs)[0]
    if len(on) < 2:
        return []
    cut = np.nonzero((np.diff(on) > 1) | (np.diff(signs[on]) != 0))[0]
    starts, ends = np.concatenate(([on[0]], on[cut + 1])), np.concatenate((on[cut], [on[-1]]))
    out = []
    for k in range(len(starts) - 1):
        gap = starts[k + 1] - ends[k] - 1
        if signs[starts[k + 1]] == -signs[ends[k]] and gap < min(ends[k] - starts[k] + 1, ends[k + 1] - starts[k + 1] + 1):
            out.append((int(ends[k]), int(starts[k + 1]), int(ends[k + 1])))
    return out


def field_follow(model, run, series, scale, lead_columns, window=None):
    """Down to what temperature does a cooling grain still follow the head field?

    Every reversal of the head field is a test of the grains it finds cooling: on the track, erased in this write
    (category not unheated or empty), inside the field box at the reversal, past their own peak temperature, and with
    a direction against the new field on the frame before it: m_z |m| against it by the level or more. The level is
    the write analysis's decision level (the window's thresholds["decision"], so a high-Curie-temperature layer's floor is allowed
    for, as in the decision), at least FOLLOW_MIN_MZ. The outcome is read on the last frame before the field next
    changes sign or turns off: followed when m_z |m| is along the new field by the level or more, did not follow
    when it is still against it by the level or more, and still disordered in between (left out of the share and
    the fit, counted apart: a grain near its Curie temperature has no direction, and its sign is noise). Only that
    frame counts (one that flips to the new field and back against it while the field is unchanged did not
    follow; a flip back at the next reversal is that reversal's own test). The field keeps its sign over the run of
    same-polarity bits after the reversal, so a grain has 1 to several bit periods to respond, as in a write. Its
    temperature is the laser temperature at its centre on the first frame of the new field (the head model, as
    T_dec); it cools on while it responds.

    The share that follows, in FOLLOW_BIN_K bins of that temperature, is fitted with P(follows | T) =
    Phi((T - T_fw) / sigma) (reduce._fit_switch, as the switching curve): T_fw is the field-freezing temperature,
    where half the grains still follow the field, sigma how sharply they stop. Good media keep T_fw high and sigma
    small: grains that still follow the field far below T_fw are written late, by the next bit's field, and roughen
    the transitions. tail: the share still following FOLLOW_TAIL_SIGMA sigma or more below T_fw.

    window = (track, f0, f1): the reversals of one write window, the grains of its track. None without a reversal
    that tested a grain. events: every test, as columns (grain index, the frames before / start / end of its
    reversal - the last frame of the old field, the first and the last of the new - its T and its outcome: 1
    followed, 0 did not, -1 still disordered), so the viewer can show the grains behind any bin."""
    grain_x, grain_y = np.asarray(run["grains"]["x"], float), np.asarray(run["grains"]["y"], float)
    steps = np.rint(lead_columns[:, 0] / model.dt).astype(np.int64)
    if window:
        t_w, f0, f1 = window
        on_track = np.abs(grain_y - model.track_centre(t_w)) <= model.TW / 2
    else:
        f0, f1 = 0, len(steps) - 1
        on_track = red.on_track_mask(model, grain_y)
    erased = np.array([g["category"] not in ("unheated", "empty") for g in run["analysis"]["grains"]])
    decision = (run["analysis"].get("thresholds") or {}).get("decision")
    level = max(FOLLOW_MIN_MZ, decision if decision is not None else red.DECISION)
    candidates = erased & on_track
    reversals = field_runs(np.sign(np.asarray(model.field(steps[f0:f1 + 1]), float) * model.field_uz))
    if not reversals or not candidates.any():
        return None
    # each grain's hottest frame in the window: it is cooling after it
    n_grains = len(grain_x)
    peak_frame, peak = np.zeros(n_grains, np.int64), np.full(n_grains, -np.inf)
    for a, b in red._frame_blocks(f0, f1, n_grains):
        T = model.temperature(grain_x[None, :], grain_y[None, :], steps[a:b, None])
        k = T.argmax(0)
        hottest = T[k, np.arange(n_grains)]
        hotter = hottest > peak
        peak = np.where(hotter, hottest, peak)
        peak_frame = np.where(hotter, a + k, peak_frame)

    def mz(frame):
        v = np.asarray(series[frame], np.float64) * scale
        return v[:, 2] * v[:, 3]
    temperatures, outcomes, grains = [], [], set()
    events = dict(grain=[], before=[], start=[], end=[], T=[], followed=[])
    for before, start, end in reversals:
        before, start, end = before + f0, start + f0, end + f0
        new = np.sign(model.field(steps[start]) * model.field_uz)
        m_before, m_after = mz(before), mz(end)
        tested = (candidates & model.in_field_box(grain_x, grain_y, steps[start]) & (start > peak_frame)
                  & (m_before * new <= -level) & np.isfinite(m_after))
        here = np.atleast_1d(model.temperature(grain_x[tested], grain_y[tested], steps[start])).tolist()
        along = m_after[tested] * new
        did = np.where(along >= level, 1, np.where(along <= -level, 0, -1)).tolist()
        temperatures.extend(here)
        outcomes.extend(did)
        index = np.nonzero(tested)[0].tolist()
        grains.update(index)
        events["grain"].extend(index)
        for key, frame in (("before", before), ("start", start), ("end", end)):
            events[key].extend([int(frame)] * len(index))
        events["T"].extend(round(float(v), 1) for v in here)
        events["followed"].extend(int(v) for v in did)
    if not temperatures:
        return None
    t_all, outcome = np.array(temperatures), np.array(outcomes)
    decided = outcome >= 0                                     # followed or not; the still disordered apart
    t, y = t_all[decided], outcome[decided].astype(float)
    lo = math.floor(t_all.min() / FOLLOW_BIN_K) * FOLLOW_BIN_K
    bins = []
    for k in range(int((t_all.max() - lo) // FOLLOW_BIN_K) + 1):
        inside = (t_all >= lo + k * FOLLOW_BIN_K) & (t_all < lo + (k + 1) * FOLLOW_BIN_K)
        if inside.any():
            counted = inside & decided
            bins.append(dict(lo_K=lo + k * FOLLOW_BIN_K, n=int(counted.sum()),
                             followed=round(float((outcome[counted] == 1).mean()), 4) if counted.any() else None,
                             disordered=int((inside & ~decided).sum())))
    result = dict(n=len(t), n_grains=len(grains), n_reversals=len(reversals), n_followed=int(y.sum()),
                  n_disordered=int((~decided).sum()), bin_K=FOLLOW_BIN_K, bins=bins, level=round(float(level), 4),
                  t_fw_K=None, sigma_K=None, t10_K=None, t90_K=None, tail=None,
                  coldest_followed_K=round(float(t[y == 1].min()), 1) if y.any() else None, events=events)
    if len(t) >= 30 and 0 < y.sum() < len(t):
        fit = red._fit_switch(t, y, float(t.min()) - 20, float(t.max()) + 20)
        if fit:
            t_fw, sigma = fit
            below = t <= t_fw - FOLLOW_TAIL_SIGMA * sigma
            result.update(t_fw_K=round(t_fw, 1), sigma_K=round(sigma, 1), t10_K=round(t_fw - 1.2816 * sigma, 1),
                          t90_K=round(t_fw + 1.2816 * sigma, 1),
                          tail=dict(sigmas=FOLLOW_TAIL_SIGMA, below_K=round(t_fw - FOLLOW_TAIL_SIGMA * sigma, 1),
                                    n=int(below.sum()),
                                    followed=round(float(y[below].mean()), 4) if below.any() else None))
    return result


# ------------------------------------------------------------------------------------------------ one run
def analyse(bundle_dir, run_id, run, lag=None, skip_first=0, bin_nm=None, detector="centroid", slices=6):
    """The whole analysis of one HAMR run. Returns (result, T_f change): the result to store under the run's "jitter"
    key, and (old T_f, new T_f) when update_tf changed the run (else None).

    lag: None (the T_f lag), a number (nm), or "measured" (fitted to the transitions found at the T_f lag by
    fit_measured_lag, then used for everything that depends on the lag: intended positions, curvature model,
    overwritten share, thermal model); the CLI default is "measured". The lag is set from the measured
    transitions, not inferred: a MARS/LLB run is read on the pixel mesh (the grain outlines rasterised,
    pixel_profile) and, for lag None or "measured", its lag is the transition lag -- the centre-line lag whose
    intended positions the transitions read on the pixel profile sit on (transition_lag, lag_source "transition").
    The run's stored T_f, lag and scores are only changed when lag is None or "measured" (update_tf, rescore).

    A multi-track write's bundle (its "analysis" a block per write window) is analysed per write window: result
    is then one list of per-window results, each measured on the window's own track, against its own sweep and
    with its own T_f and lag, tagged "track"/"window"; a window whose track was written earlier also carries its
    reanalyses (the track's down-track profile after each later adjacent-track write, profile only: the re-read
    a window makes of an earlier-written adjacent track is the granular one, llb_reanalyses, attached to these
    results)."""
    model = head_for(bundle_dir, run_id, run)
    series, scale, lead_columns = grain_series(bundle_dir, run_id, run)
    windows = red.write_windows(model, np.rint(lead_columns[:, 0] / model.dt).astype(np.int64))
    if isinstance(run.get("analysis"), list) and len(windows) == len(run["analysis"]):
        results = []
        for block, window in zip(run["analysis"], windows):
            sub = dict(run, **block)                    # the window block: its T_f, lag and per-window grain scores
            r, _ = _analyse_window(bundle_dir, run_id, model, sub, series, scale, lead_columns,
                                   window, windows,
                                   lag, skip_first, bin_nm, detector, slices)
            results.append(r)
        return results, None
    return _analyse_window(bundle_dir, run_id, model, run, series, scale, lead_columns, None, windows,
                           lag, skip_first, bin_nm, detector, slices)


def _reanalyses_windows(model, map_info, grain_map, series, scale, n_grains, window, windows):
    """The window's track, re-read after each later adjacent-track write: its down-track magnetisation profile at
    the last frame of that later sweep, nothing else. A re-analysis makes no measurement of any write (no lag
    -- the lag comes from the write the transitions and the jitter are measured on; no transitions either; no
    decisions, no readback), it exists to be looked at: the shape of the profile after the adjacent write,
    against the window's own. blocks [{after, frame, profile {x0, dx, m}}] (empty for the later-written or
    non-adjacent tracks); None without a window or a grain map. windows: the run's write windows in time order
    (track, f0, f1, s0, s1); the later sweep's end is that window's last frame."""
    if not window or not windows or map_info is None:
        return None
    t_w = window[0]
    centre = model.track_centre(t_w)
    own = windows.index(window)
    blocks = []
    for window2 in windows[own + 1:]:
        t2, f12 = window2[0], window2[2]
        if t2 == t_w or abs(model.track_centre(t2) - centre) > 1.02 * model.TW:
            continue
        mz_later = mz_at(series, scale, np.full(n_grains, f12), np.arange(n_grains))
        x, col = track_profile(model, map_info, grain_map, mz_later, t_w)
        blocks.append(dict(after=int(t2), frame=int(f12), profile=dict(
            x0=round(float(x[0]), 4), dx=round(float(x[1] - x[0]), 6) if len(x) > 1 else 0.0,
            m=[None if not np.isfinite(v) else round(float(v), 4) for v in col])))
    return blocks


def _analyse_window(bundle_dir, run_id, model, run, series, scale, lead_columns, window, windows,
                    lag, skip_first, bin_nm, detector, slices):
    """The analysis of one run or of one write window of a run. window = (track, f0, f1, s0, s1): the transitions are
    taken on the window's own track only, the profiles and the erasure against the window's own sweep (its head
    reach, its last frame f1, its track centre). windows: all of the run's write windows (the later adjacent
    writes the reanalyses are read at); window None: the pooled run over all its frames, the classic
    result. Returns (result, T_f change)."""
    from_tf = lag is None or lag == "measured"
    tf_change = update_tf(model, run) if from_tf else None
    tf_lag = run.get("freeze_lag_nm") or 0.0
    if from_tf:
        rescore(model, run, tf_lag)    # the stored outcomes against the curved bit cells, as the reducer now scores
    n_grains = series.shape[1]
    if window:
        t_w, f0, f1, s0, s1 = window
        t_last, subset = f1, (t_w,)

        def written_up_to(track):
            # this window's own sweep: the largest x its head reached before the window ended, minus the clear
            return float(model.head(np.atleast_1d(s1))[0][0]) - clear_distance(model)
    else:
        t_last, subset = series.shape[0] - 1, None
        written_up_to = None
    map_info = run.get("grain_map")
    profile_of_track = None
    on_pixels = False                                       # a MARS/LLB film grid: the pixel mesh, not grain columns
    w_min = max(1.5, model.TW / 8) / 4                      # the transition fit's minimum width (a fraction of a column)
    grain_mz = mz_at(series, scale, np.full(n_grains, t_last), np.arange(n_grains))
    if map_info:
        grain_map = np.fromfile(os.path.join(bundle_dir, run_id, "grain_map.i16"),
                                np.int16).reshape(map_info["ny"], map_info["nx"])

        def profile_of_track(track, dy_lo=None, dy_hi=None):
            return track_profile(model, map_info, grain_map, grain_mz, track, dy_lo, dy_hi)
    elif run["grains"].get("x") is not None:
        # grain-based run (a MARS/LLB write): no grain map, the grain itself is the magnetic unit
        gx, gy = np.array(run["grains"]["x"], float), np.array(run["grains"]["y"], float)
        if run.get("type") == "llb" and run["grains"].get("outline"):
            # a MARS film: read it on the pixel mesh like a VAMPIRE film grid -- the track's band as the
            # area-weighted pixel columns at this window's last frame (the same profile its write set is read)
            pix_pitch = (run.get("pixel") or {}).get("pitch") or 0.5
            pprof, _ = pixel_profile(series, scale, run, pix_pitch)
            w_min = pix_pitch / 4
            on_pixels = True

            def profile_of_track(track, dy_lo=None, dy_hi=None):
                return pprof(track, t_last, dy_lo, dy_hi)
        else:
            # the profile is the column means of the track's grains binned in columns (the coarse-grained fallback)
            def profile_of_track(track, dy_lo=None, dy_hi=None):
                return grain_track_profile(model, gx, gy, grain_mz, track, dy_lo, dy_hi)

    if written_up_to is None and profile_of_track is not None:
        progress, track_spacing = laser_progress(model, np.rint(lead_columns[:, 0] / model.dt).astype(np.int64))

        def written_up_to(track):
            """The largest x of a track the laser had passed and left to cool by the last frame."""
            return progress[-1] - track * track_spacing - clear_distance(model)

    def measure(at_lag, n_slices):
        if map_info:
            return jitter(model, map_info, grain_map, grain_mz, at_lag, skip_first, detector, written_up_to, n_slices,
                          track_subset=subset)
        if profile_of_track is not None:          # grain-based (MARS/LLB): no grain map, the grain is the unit
            return _jitter(model, profile_of_track, w_min, at_lag, skip_first, detector,
                           written_up_to, n_slices, track_subset=subset)
        return [], dict(note="no grain map in the bundle (the run wrote no coordinates)"), None

    measured, note = None, None
    if on_pixels and lag in (None, "measured"):
        # a MARS film: the centre-line lag whose intended transition positions the transitions on the pixel
        # profile sit on -- the lag the track's write is measured at (the transitions are the write's)
        lag, _jit, _det, offset = transition_lag(model, profile_of_track, w_min, tf_lag,
                                                 subset[0] if subset else 0, reach=written_up_to)
        if offset is not None:
            t_write, _ = write_temperature(model, lag)
            measured = dict(lag_nm=round(lag, 4), err_nm=None, T_write_K=round(t_write, 1), T_write_err_K=None,
                            T_f_lag_nm=round(tf_lag, 4), T_f=red.freezing_of(run).get("T"))
            lag, lag_source = lag, "transition"
        else:
            lag, lag_source = tf_lag, "T_f"
            note = "no transitions found on the pixel profile: the T_f lag is used"
    elif lag is None:
        lag, lag_source = tf_lag, "T_f"
    elif lag == "measured":
        _, first_summary, _ = measure(tf_lag, slices or 6)
        if first_summary.get("curvature") and first_summary.get("offset_nm") is not None and tf_lag > 0:
            measured = fit_measured_lag(model, tf_lag, first_summary["offset_nm"], first_summary["curvature"])
        if measured:
            measured.update(T_f_lag_nm=round(tf_lag, 4), T_f=red.freezing_of(run).get("T"))
            lag, lag_source = measured["lag_nm"], "measured"
        else:
            lag, lag_source = tf_lag, "T_f"
            note = "--lag measured: too few transitions found across the track to fit a lag; the T_f lag is used"
    else:
        lag_source = "--lag"
    result = dict(hamrvis_version=__version__, date=time.strftime("%Y-%m-%d %H:%M:%S"), T_f=red.freezing_of(run).get("T"),
                  lag_nm=round(lag, 4), lag_source=lag_source, skip_first=skip_first)
    if window:
        result["track"], result["window"] = t_w, [round(s0 * model.dt * 1e9, 6), round((s1 + 1) * model.dt * 1e9, 6)]
    if measured:
        result["measured_lag"] = measured
    if note:
        result["note"] = note
    result["transitions"], result["summary"], profiles = measure(lag, slices)
    if profiles is not None:
        result["profiles"] = profiles
    result["thermal_model"] = thermal_model(model, run, lag, result["summary"].get("jitter_nm"))
    result["erasure"] = erasure(model, run, series, scale, lead_columns, lag, run["analysis"]["thresholds"]["settled"],
                                bin_nm, window=(t_w, f0, f1) if window else None)
    follow = field_follow(model, run, series, scale, lead_columns, window=(t_w, f0, f1) if window else None)
    if follow:
        result["field_follow"] = follow
    if window and windows:
        # the window's track written earlier: its profile after each later adjacent-track write (a re-read this
        # window makes of it, film grain-map runs; the granular ones come from llb_reanalyses)
        reanalyses = _reanalyses_windows(model, map_info, grain_map if map_info else None,
                                         series, scale, n_grains, window, windows)
        if reanalyses is not None:
            result["reanalyses"] = reanalyses
    return result, tf_change


# ------------------------------------------------------------------------------------------------ granular (MARS/LLB) pixel mesh
def pixel_profile(series, scale, run, pitch):
    """The MARS/LLB run's film profiles on the pixel mesh: (profile, rast). profile(track, frame, dy_lo=None,
    dy_hi=None) -> (the x of every pixel column, the area-weighted m_z|m| column means of the track's band -- |y -
    track centre| <= TW/2, or dy_lo <= dy < dy_hi when given -- NaN where a column has no coverage). The grain
    outlines are rasterised onto the mesh (pixgrid), so MARS/LLB -- one grain per magnetic unit -- is read the same
    way a VAMPIRE film grid is (track_profile): pixel columns, and the transition search runs on the same kind of
    data for both. rast: the mesh geometry (x0, y0, nx, ny)."""
    from . import pixgrid

    llb = run["llb"]
    TW = run["hamr"]["TW"]
    centre_y = {t["track"]: float(t["y"]) for t in llb.get("tracks", [])}
    rast = pixgrid.rasterize(run["grains"]["outline"], pitch)
    nx, ny = rast["nx"], rast["ny"]
    pj, pi = rast["pixel"] // nx, rast["pixel"] % nx
    rci, rw = rast["cell"], rast["weight"]
    xs = rast["x0"] + (np.arange(nx) + 0.5) * pitch
    ys = rast["y0"] + (np.arange(ny) + 0.5) * pitch
    cache = {}

    def frame_pixels(k):
        """(num, den) per pixel at frame k: num = sum of (overlap * m_z|m|) over the cells covering the pixel,
        den the overlap weights (the pixel's magnetic-coverage fraction)."""
        if k not in cache:
            row = np.asarray(series[k], dtype=np.float64) * scale
            mzz = row[:, 2] * row[:, 3]
            num = np.zeros((ny, nx), np.float64)
            den = np.zeros((ny, nx), np.float64)
            np.add.at(num, (pj, pi), rw * mzz[rci])
            np.add.at(den, (pj, pi), rw)
            cache[k] = (num, den)
        return cache[k]

    def profile(track, frame, dy_lo=None, dy_hi=None):
        num, den = frame_pixels(frame)
        dy = ys - centre_y[track]
        band = (np.abs(dy) <= TW / 2) if (dy_lo is None and dy_hi is None) else (dy >= dy_lo) & (dy < dy_hi)
        dd = den[band].sum(0)
        nn = num[band].sum(0)
        return xs, np.where(dd > 0, nn / np.maximum(dd, 1e-30), np.nan)

    return profile, rast


def transition_lag(model, profile_of_track, w_min, lag0, track, reach=None):
    """(lag, jitter, detected, offset): the centre-line lag whose intended transition positions the transitions on
    profile_of_track sit on. Run the transition search at lag0 (no slice bands); when it finds transitions, shift
    the lag by their mean (detected - intended) and re-measure, returning the re-measured jitter and offset.
    offset None: the search found no transitions and lag0 is returned unchanged."""
    _tr, s0, _ = _jitter(model, profile_of_track, w_min, lag0, slices=0, reach=reach, track_subset=(track,))
    if not s0.get("offset_nm"):
        return lag0, s0.get("jitter_nm"), s0.get("detected"), None
    lag = lag0 - s0["offset_nm"]
    _tr, s1, _ = _jitter(model, profile_of_track, w_min, lag, slices=0, reach=reach, track_subset=(track,))
    return lag, s1.get("jitter_nm"), s1.get("detected"), s1.get("offset_nm")


# ------------------------------------------------------------------------------------------------ granular (MARS/LLB) re-analyses
def llb_reanalyses(bundle_dir, run_id, run, results, pitch=0.5):
    """The re-analyses of a granular (MARS/LLB) write, attached to its per-window jitter results.

    After each later adjacent-track write, the track written earlier is re-read once: its down-track
    magnetisation profile at the end of the later sweep, stored in that track's window result under "reanalyses"
    -- one block per later adjacent write, {after: the track the laser then wrote, frame: the end of that sweep,
    profile: {x0, dx, m}} -- and nothing else. A re-analysis makes no measurement of any write: no lag (the lag
    comes from the write, and there are no transitions to locate at a frame when no write happened then), no
    jitter, no transitions, no decisions, no readback. It is the quick way to see the degradation of the
    profile the adjacent write did to the track (the window's own-write profile is its profiles[0], to compare
    against).

    A track is adjacent to a later one a track-width apart in y; the sweep end is the last writer-trajectory row
    of the later sweep, read at the nearest grain-series frame (the same two agree at grain_every 1, every
    frame). The profile is the pixel one on the --pixel mesh (the area-weighted m_z|m| down-track columns, the
    same the per-window analysis reads).

    Also written here: the run-level pixel mesh (run["pixel"] = {x0, y0, nx, ny, pitch}: the mesh the reads
    use), and any legacy per-set spatial analysis of a bundle reduced by 1.1.0/1.1.1 (the run's "sets",
    <run>/set_profiles.f32) dropped, so a refreshed bundle carries only the per-track-write layout. Returns the
    pixel-mesh geometry.
    """
    hamr, llb = run["hamr"], run["llb"]
    TW = hamr["TW"]
    centre_y = {t["track"]: float(t["y"]) for t in llb.get("tracks", [])}
    write_order = list(llb.get("write_order") or sorted(centre_y))

    series, scale, lead = grain_series(bundle_dir, run_id, run)
    profile, rast = pixel_profile(series, scale, run, pitch)

    traj = _load_traj(bundle_dir, run_id, llb["traj"])
    track_col = np.asarray(traj["track"], int)
    # The re-analyses read the grain series, whose frames coarser runs have fewer of than the writer-trajectory
    # rows, so a sweep's end (a trajectory row) is read at the nearest grain-series frame (the same two agree at
    # grain_every 1, every frame).
    gs_time = np.asarray(lead[:, 0], np.float64)
    traj_time = np.asarray(traj[llb["traj"]["columns"][0]], np.float64)

    sweep_end = {}
    for t in write_order:
        idx = np.nonzero(track_col == t)[0]
        if len(idx):
            row = int(idx[-1])                                            # the last trajectory row on that track
            sweep_end[t] = int(np.argmin(np.abs(gs_time - traj_time[row])))  # the grain-series frame nearest its time

    def adjacent(a, b):
        return abs(centre_y[a] - centre_y[b]) <= TW * 1.02

    def profile_block(track, frame):
        """The profile as the result stores it: {x0, dx, m}, a column with no magnetised pixels as None (as the
        window's own profiles)."""
        x, col = profile(track, frame)
        return dict(x0=round(float(x[0]), 4), dx=round(float(x[1] - x[0]), 6) if len(x) > 1 else 0.0,
                    m=[None if not np.isfinite(v) else round(float(v), 4) for v in col])

    position = {t: i for i, t in enumerate(write_order)}
    for r in (results if isinstance(results, list) else [results]):
        t = r.get("track")
        if t is None or t not in centre_y:
            continue
        blocks = []
        for s in write_order:
            if s != t and position[s] > position[t] and adjacent(t, s) and s in sweep_end:
                frame = sweep_end[s]
                blocks.append(dict(after=int(s), frame=int(frame), profile=profile_block(t, frame)))
                red.log(f"  re-analysis, track {t} after track {s} wrote: its profile at the end of that sweep "
                        f"(frame {frame}) stored for the viewer")
        if isinstance(results, list):
            r["reanalyses"] = blocks
    run.pop("sets", None)
    profile_file = os.path.join(bundle_dir, run_id, "set_profiles.f32")
    if os.path.exists(profile_file):
        os.remove(profile_file)
    geometry = dict(x0=round(float(rast["x0"]), 4), y0=round(float(rast["y0"]), 4),
                    nx=int(rast["nx"]), ny=int(rast["ny"]), pitch=round(float(pitch), 4))
    run["pixel"] = geometry
    return geometry


# ------------------------------------------------------------------------------------------------ report and command
def _f(value, decimals=2, unit=""):
    """A number for the report, or n/a."""
    return "n/a" if value is None else f"{value:.{decimals}f}{unit}"


def _print_head(run_id, run, result, tf_change, window=None):
    """The run's identity, T_f and its freeze lag, and the measured lag when there is one. window: the write
    window of a per-window result ((track, t0_s, t1_s)), which then heads the section instead of the run's line."""
    summary = result["summary"]
    if window:
        print(f"{run_id}, write window (track {window[0]}, {window[1]:g} to {window[2]:g} ns) of "
              f"{run['hamr']['n_tracks']} track(s): its own T_f, lag, transitions and erasure")
    else:
        print(f"{run_id}: {run['hamr']['n_tracks']} track(s), {run['hamr']['bits_per_track']} bits of "
              f"{run['hamr']['BL']:.3g} nm, track width {run['hamr']['TW']:.3g} nm")
    if tf_change:
        print(f"  T_f taken on-track: {_f(tf_change[0], 1)} -> {_f(tf_change[1], 1)} K; freeze lag and grain outcomes "
              f"updated")
    intended_lag = summary.get("intended_lag_nm", result["lag_nm"])
    print(f"  T_f {_f(result['T_f'], 1)} K, freeze lag {result['lag_nm']:.3f} nm on the track centre "
          f"({result['lag_source']}); intended transition = b BL - {intended_lag:.3f} nm, the curved boundary's average "
          f"across the track")
    measured = result.get("measured_lag")
    if measured:
        if measured.get("err_nm") is None:               # the MARS film's transition lag: read, not fitted -- no error
            print(f"  transition lag {measured['lag_nm']:.2f} nm (T_f lag {measured['T_f_lag_nm']:.2f} nm): the "
                  f"centre-line lag whose intended positions the transitions on the pixel profile sit on, the run's "
                  f"own write set; they lie on the isotherm of {measured['T_write_K']:.0f} K, the write temperature "
                  f"(T_f {_f(measured['T_f'], 0)} K)")
        else:
            print(f"  measured lag {measured['lag_nm']:.2f} +/- {measured['err_nm']:.2f} nm (T_f lag "
                  f"{measured['T_f_lag_nm']:.2f} nm): the transitions lie on the isotherm of {measured['T_write_K']:.0f} "
                  f"+/- {measured['T_write_err_K']:.0f} K, the write temperature (T_f {_f(measured['T_f'], 0)} K); fitted to "
                  f"{measured['bands']} bands across the track")
    if result.get("note"):
        print("  " + result["note"])


def _print_transitions(summary):
    """How many transitions were detected, the jitter, and the mean position kept apart from it."""
    print(f"  transitions {summary['transitions']}, detected {summary['detected']} ({summary['detector']}), left "
          f"out {summary['left_out']}; windows centred {summary['window_shift_nm']:+.2f} nm from the intended "
          f"positions")
    if summary.get("jitter_nm") is not None:
        print(f"  jitter = scatter of the transition positions about their mean: {summary['jitter_nm']:.3f} nm "
              f"(+/- {100 * summary['relative_uncertainty']:.0f} % statistical)")
        print(f"  mean position, detected - intended: {summary['offset_nm']:+.3f} nm (how far the transitions sit "
              f"from the boundary of the lag in use; not part of the jitter)")


def _print_curvature(summary):
    """The shape of the transitions across the track, against the isotherm of the lag in use."""
    curv = summary.get("curvature")
    if curv:
        print(f"  transition curvature: track edges lead the centre by {_f(curv.get('bow_nm'), 2, ' nm')} "
              f"(model {_f(curv['model_bow_nm'], 2, ' nm')}), radius {_f(curv.get('radius_nm'), 1, ' nm')} "
              f"(model {_f(curv['model_radius_nm'], 1, ' nm')}); by dy: " + ", ".join(
                  f"{band['dy']:+.1f}: {_f(band['mean_nm'], 2)}" for band in curv["slices"]))


def _print_thermal(result):
    """The thermal model, and how the measured jitter compares with it when both are present."""
    thermal = result.get("thermal_model")
    if thermal:
        print(f"  thermal model sigma_T / |dT/dx| = {thermal['sigma_T_K']:.1f} K / "
              f"{thermal['gradient_K_per_nm']:.2f} K/nm = {thermal['predicted_nm']:.3f} nm (sigma_T over "
              f"{thermal['n']} grains, gradient at {thermal['at_lag_nm']:.2f} nm, {thermal['at_K']:.0f} K)"
              + (f"; measured jitter {thermal['difference_pct']:+.0f} % of it"
                 if thermal.get("difference_pct") is not None else ""))


def _print_run_lengths(summary):
    """The mean of detected - intended by the length of the run each side of the transitions."""
    for run_key in ("run_before", "run_after"):
        if summary["by_" + run_key]:
            print(f"    mean detected - intended by {run_key.replace('_', ' ')} (bits): " + ", ".join(
                f"{length}: {v['mean_nm']:+.2f} nm (n {v['n']})" for length, v in summary["by_" + run_key].items()))


def _print_erasure(run, result):
    """Side-track erasure: the shares, the widths, and how far erasure reaches past the track edge."""
    er, track_width = result["erasure"], run["hamr"]["TW"]
    print(f"  side-track erasure: {er['ordered_before']} grains ordered before the laser came "
          f"({er['not_ordered_before']} not ordered, {er['not_passed']} not yet passed by the laser, left out)")
    print(f"    erased = 1 - mean(sign before x sign after): 0 kept, 1 no trace of the old sign left "
          f"(randomised or overwritten by the track's bits)")
    print(f"    erasure reaches |dy| {_f(er['erase_half_width_nm'], 2, ' nm')} (track edge {track_width / 2:.2f} nm: "
          f"{_f(er['erased_beyond_edge_nm'], 2, ' nm')} beyond it); overwritten with the track's bits to "
          f"|dy| {_f(er['written_half_width_nm'], 2, ' nm')}")
    for key, label in (("adjacent_track", f"adjacent track ({track_width / 2:.1f} < |dy| <= {1.5 * track_width:.1f} nm)"),
                       ("far", f"beyond it (|dy| > {1.5 * track_width:.1f} nm)"),
                       ("on_track", "on the track (written on purpose)")):
        print(f"    {label}: erased {_f(er[key]['erased'], 3)}, overwritten {_f(er[key]['overwritten'], 3)} "
              f"(n {er[key]['n']})")
    if er["n_tracks"] > 1:
        print("    (several tracks: grains off one track lie on the next, so erasure here mixes in rewriting)")


def _print_follow(result):
    """Field following: down to what temperature the cooling grains still follow a reversal of the head field."""
    ff = result.get("field_follow")
    if not ff:
        return
    print(f"  field following: {ff['n']} tests ({ff['n_grains']} cooling on-track grains, {ff['n_reversals']} field "
          f"reversals, |m_z|m|| level {ff['level']}), {ff['n_followed']} followed the new field; "
          f"{ff['n_disordered']} more were still disordered at the end of the field period (left out)")
    if ff["t_fw_K"] is not None:
        tail = ff["tail"]
        share = None if tail["followed"] is None else 100 * tail["followed"]
        print(f"    P(follows | T) = Phi((T - T_fw {ff['t_fw_K']:.0f} K)/sigma {ff['sigma_K']:.0f} K): 90 % follow at "
              f"{ff['t90_K']:.0f} K, 10 % at {ff['t10_K']:.0f} K; below {tail['below_K']:.0f} K (T_fw - "
              f"{tail['sigmas']} sigma) {_f(share, 1, ' %')} still follow (n {tail['n']}); coldest that followed "
              f"{_f(ff['coldest_followed_K'], 0, ' K')}")


def _print_reanalyses(result):
    """The re-analyses: this track re-read after each later adjacent-track write (its profile then; profile only)."""
    for ra in result.get("reanalyses") or []:
        print(f"  re-analysis, this track after track {ra['after']}'s write: its profile at the end of that "
              f"sweep (frame {ra['frame']}) stored for the viewer, to compare with the own-write profile (no "
              f"measurement there: the lag, jitter and transitions are the write's)")


def _print_rest(run, result):
    summary = result["summary"]
    if "note" in summary:
        print(f"  jitter: {summary['note']}")
    else:
        _print_transitions(summary)
        _print_curvature(summary)
        _print_thermal(result)
        _print_run_lengths(summary)
    _print_follow(result)
    _print_erasure(run, result)
    _print_reanalyses(result)


def report(run_id, run, result, tf_change):
    """Print the result of one run, as `hamrvis jitter` and `hamrvis reduce` show it (one section per write window
    for a multi-track write)."""
    if isinstance(result, list):
        for r in result:
            t0, t1 = r["window"]
            _print_head(run_id, run, r, None, window=(r["track"], t0, t1))
            _print_rest(run, r)
        return
    _print_head(run_id, run, result, tf_change)
    _print_rest(run, result)


def main(args):
    """hamrvis jitter: analyse every HAMR write of a bundle (or those of --run), print each, and store the results in
    the bundle unless --no-store. Exit status 0, or 2 without a bundle or a HAMR write to analyse."""
    manifest_path = os.path.join(args.bundle, "manifest.json")
    if not os.path.exists(manifest_path):
        print(f"no manifest.json in {args.bundle}: not a bundle made by 'hamrvis reduce'")
        return 2
    manifest = json.load(open(manifest_path))
    to_analyse = [(run_id, run) for run_id, run in red.bundle_runs(manifest)
                  if run.get("hamr") and run.get("analysis") and (not args.run or run_id in args.run)]
    if not to_analyse:
        print("no HAMR write with a write analysis in this bundle"
              + (f" among {', '.join(args.run)}" if args.run else ""))
        return 2
    results = {}
    for run_id, run in to_analyse:
        result, tf_change = analyse(args.bundle, run_id, run, args.lag, args.skip_first, args.bin, args.detector,
                                    args.slices)
        report(run_id, run, result, tf_change)
        for r in (result if isinstance(result, list) else [result]):
            r["computed_by"] = "hamrvis jitter"
        run["jitter"] = results[run_id] = result
        if run.get("type") == "llb":
            # the granular write's re-analyses (the re-reads of its tracks after the later adjacent-track
            # writes), attached to the window results; also rewrites the run's pixel mesh and drops any legacy
            # per-set analysis (hamrvis/jitter.llb_reanalyses)
            pitch = (run.get("pixel") or {}).get("pitch") or 0.5
            llb_reanalyses(args.bundle, run_id, run, result, pitch=pitch)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(results, f, indent=1)
    if not args.no_store:
        # re-stamp the bundle: the stored write numbers and re-reads are now what this version computes, so
        # the viewer's "reduced with an older hamrvis" note must go away when this refresh is done (the
        # analysis block itself was written by the reduce; a refresh of it needs the run re-reduced)
        manifest["hamrvis_version"] = __version__
        manifest["version"] = red.FORMAT_VERSION
        temporary = manifest_path + ".tmp"
        with open(temporary, "w") as f:
            json.dump(manifest, f, separators=(",", ":"))
        os.replace(temporary, manifest_path)
    return 0
