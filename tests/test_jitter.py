"""Tests for hamrvis jitter (transition jitter and side-track erasure from a bundle) and the on-track freezing
temperature T_f: python3 -m unittest tests.test_jitter"""
import argparse
import contextlib
import io
import json
import math
import os
import shutil
import tempfile
import unittest

import numpy as np

from hamrvis import jitter as J, reduce

HERE = os.path.dirname(os.path.abspath(__file__))
SCEN = os.path.join(HERE, "scenarios")


def args(bundle, **kw):
    a = dict(bundle=bundle, run=None, lag=None, skip_first=0, bin=None, json=None, no_store=False,
             detector="centroid", slices=6)
    a.update(kw)
    return argparse.Namespace(**a)


def _parse(argv):
    ap = argparse.ArgumentParser()
    J.add_arguments(ap)
    with contextlib.redirect_stderr(io.StringIO()):
        return ap.parse_args(argv)


def quiet(f, *a):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a)


class Fit(unittest.TestCase):
    def test_erf_matches_math(self):
        x = np.linspace(-4, 4, 801)
        np.testing.assert_allclose(J.red._erf(x), [math.erf(v) for v in x], atol=2e-7)

    def test_fit_recovers_centre_and_width(self):
        x = np.arange(0, 20, 0.25)
        m = 0.1 - 0.8 * J.red._erf((x - 9.37) / (math.sqrt(2) * 0.9))
        f = J.fit_transition(x, m, 2, 18, -1)
        self.assertAlmostEqual(f["x0"], 9.37, delta=0.01)
        self.assertAlmostEqual(f["w"], 0.9, delta=0.05)
        self.assertAlmostEqual(f["A"], -0.8, delta=0.01)
        self.assertFalse(f["edge"])
        # the wrong sign of A cannot fit a falling step anywhere inside: the best is at the window edge
        g = J.fit_transition(x, m, 2, 18, +1)
        self.assertTrue(g is None or g["edge"] or abs(g["A"]) < J.MIN_AMPLITUDE)

    def test_centroid_of_a_staircase(self):
        # three grains across the track switching at 10, 12 and 15 nm: the mean steps by 2/3 at each
        x = np.arange(0, 25, 0.25) + 0.125
        m = 1 - (2 / 3) * ((x > 10).astype(float) + (x > 12) + (x > 15))
        c = J.centroid(x, m, 2, 23, -1)
        self.assertAlmostEqual(c["x0"], (10 + 12 + 15) / 3, delta=1e-9)
        self.assertEqual(c["levels"], [1.0, -1.0])
        # an overshoot (a grain ahead of the others) moves the centre as its area does, not as a fit compromise
        m2 = m + np.where((x > 8) & (x < 9), -0.5, 0)
        self.assertAlmostEqual(J.centroid(x, m2, 2, 23, -1)["x0"], (10 + 12 + 15) / 3 - 0.5 * 1 / 2, delta=1e-9)
        self.assertIsNone(J.centroid(x, m, 2, 23, +1)["x0"])               # the wrong way
        self.assertIsNone(J.centroid(x, np.full_like(x, 0.7), 2, 23, -1)["x0"])   # no step

    def test_runs_either_side(self):
        p = dict(bits_per_track=8, sequence=[1, 1, -1, 1, 1, 1, -1, 0], field_uz=-1, n_tracks=1, TW=10, pad=0,
                 written=8)
        tr = J.intended_transitions(J.head_model(p), 0)
        # field_uz = -1 flips every polarity; bit 7 is field-free, so 6 -> 7 is no transition
        self.assertEqual(tr, [(2, 1, 2, 1), (3, -1, 1, 3), (6, 1, 3, 1)])


class SyntheticFilm(unittest.TestCase):
    """A film of one-pixel-wide grains whose transitions are moved by known amounts from the intended positions."""

    def test_detected_positions_are_the_known_ones(self):
        rng = np.random.default_rng(7)
        BL, n, lag, pitch = 10.0, 48, 3.0, 0.25
        seq = [int(v) for v in rng.choice([-1, 1], n)]
        p = dict(BL=BL, bits_per_track=n, sequence=seq, field_uz=1, n_tracks=1, TW=20.0, pad=5.0, Lx=BL * n + 20,
                 written=n)
        h = J.head_model(p)
        M = dict(nx=int(p["Lx"] / pitch), ny=int(30 / pitch), pitch_nm=pitch, atom_pitch_nm=pitch)
        xc = J.pixel_centres(M)(np.arange(M["nx"]))
        shift = {b: float(rng.normal(0, 0.8)) for b, *_ in J.intended_transitions(h, 0)}
        bit = np.array([sum(1 for k in range(1, n) if x >= k * BL - lag + shift.get(k, 0)) for x in xc])
        mz = np.where(xc + lag >= 0, np.asarray(seq)[np.clip(bit, 0, n - 1)], 0) * 0.9
        gm = np.tile(np.arange(M["nx"], dtype=np.int16), (M["ny"], 1))
        gm[:8] = -1                                       # pixels without grains (off the track here) change nothing
        rows, s, prof = J.jitter(h, M, gm, mz, lag)
        used = [r for r in rows if "left_out" not in r]
        self.assertEqual(len(rows), len(shift))
        self.assertGreaterEqual(len(used), len(rows) - 1)      # the first may reach off the film
        true = np.array([shift[r["bit"]] for r in used])
        res = np.array([r["residual"] for r in used])
        # a sharp step lies between two pixel centres: any x0 there fits as well, so half a pixel
        self.assertLessEqual(np.abs(res - true).max(), pitch / 2 + 1e-6)
        self.assertAlmostEqual(s["jitter_nm"], true.std(ddof=1), delta=pitch / 4)
        self.assertAlmostEqual(s["offset_nm"], true.mean(), delta=pitch / 2)
        # the stored profile is the one fitted: the fit at each detected transition reproduces it
        P = prof[0]
        xs = P["x0"] + P["dx"] * np.arange(len(P["m"]))
        np.testing.assert_allclose(xs, xc, atol=1e-6)
        for r in used:
            sel = (xs >= r["window"][0]) & (xs <= r["window"][1])
            fit = r["level"] + r["amplitude"] * J.red._erf((xs[sel] - r["x_erf"]) / (math.sqrt(2) * r["width"]))
            self.assertLess(np.abs(fit - np.array(P["m"])[sel]).max(), 0.95)       # a step: one pixel may sit mid-way
            self.assertLessEqual(math.sqrt(np.mean((fit - np.array(P["m"])[sel]) ** 2)), r["rms"] + 1e-3)
        # a constant shift is all offset: the jitter does not see it
        rows2, s2, _ = J.jitter(h, M, gm, mz, lag + 1.5)
        self.assertAlmostEqual(s2["offset_nm"], s["offset_nm"] + 1.5, delta=pitch)
        self.assertAlmostEqual(s2["jitter_nm"], s["jitter_nm"], delta=pitch / 4)
        # the laser had not finished the end of the track: those transitions are not counted
        rows4, s4, _ = J.jitter(h, M, gm, mz, lag, reach=lambda t: 200.0)
        self.assertTrue(all(r["left_out"].startswith("not written yet") for r in rows4 if r["window"][1] > 200))
        self.assertTrue(all("left_out" not in r for r in rows4 if 0 <= r["window"][0] and r["window"][1] <= 190))
        # --skip-first
        rows3, s3, _ = J.jitter(h, M, gm, mz, lag, skip_first=3)
        self.assertEqual([r.get("left_out") for r in rows3[:3]], ["skipped (--skip-first)"] * 3)


class ShiftedTransitions(unittest.TestCase):
    """Every transition written 3 nm upstream of its intended place, on an alternating (1-bit run) pattern: windows
    centred on the intended positions would cut each transition; they are centred on where the transitions are."""

    def test_windows_follow_the_transitions(self):
        for shift in (-3.0, -7.0):         # -7: windows on the intended places find nothing; the scan over +-1 bit does
            self._check(shift)

    def _check(self, shift):
        BL, n, pitch = 10.0, 30, 0.25
        seq = [1 if b % 2 else -1 for b in range(n)]
        p = dict(BL=BL, bits_per_track=n, sequence=seq, field_uz=1, n_tracks=1, TW=20.0, pad=5.0, Lx=BL * n + 20,
                 written=n)
        h = J.head_model(p)
        M = dict(nx=int(p["Lx"] / pitch), ny=int(30 / pitch), pitch_nm=pitch, atom_pitch_nm=pitch)
        xc = J.pixel_centres(M)(np.arange(M["nx"]))
        bit = np.clip(np.floor((xc - shift) / BL).astype(int), 0, n - 1)
        mz = 0.75 * np.asarray(seq)[bit]
        gm = np.tile(np.arange(M["nx"], dtype=np.int16), (M["ny"], 1))
        for det in J.DETECTORS:
            rows, s, _ = J.jitter(h, M, gm, mz, 0.0, detector=det)
            used = [r for r in rows if "left_out" not in r]
            self.assertGreaterEqual(len(used), len(rows) - 2, det)
            self.assertAlmostEqual(s["window_shift_nm"], shift, delta=pitch, msg=det)
            self.assertAlmostEqual(s["offset_nm"], shift, delta=pitch / 2, msg=det)
            self.assertLess(s["jitter_nm"], pitch / 2, det)


class CurvedTransitions(unittest.TestCase):
    """Transitions curved exactly as the freeze-lag isotherm, on a film of one-pixel grains: the measured shape across
    the track is the model's, and grains off the track are scored against the curved bit cells."""

    def setUp(self):
        BL, n, pitch, self.lag = 10.0, 24, 0.25, 6.0
        seq = [1 if b % 3 else -1 for b in range(n)]
        p = dict(BL=BL, bits_per_track=n, sequence=seq, field_uz=1, n_tracks=1, TW=8.0, pad=6.0, Lx=BL * n + 20,
                 written=n, sigma_x=6.0, sigma_y=5.0, Tmin=300.0, Tmax=700.0)
        self.h = h = J.head_model(p)
        self.M = M = dict(nx=int(p["Lx"] / pitch), ny=int(20 / pitch), pitch_nm=pitch, atom_pitch_nm=pitch)
        cen = J.pixel_centres(M)
        xc, yc = cen(np.arange(M["nx"])), cen(np.arange(M["ny"]))
        X, Y = np.meshgrid(xc, yc)
        cl = J.curved_lag(h, self.lag, Y - h.track_centre(0))
        bit = np.clip(np.floor((X + cl) / BL).astype(int), 0, n - 1)
        self.mz = 0.8 * np.asarray(seq, float)[bit].ravel()
        self.gm = np.arange(M["nx"] * M["ny"]).reshape(M["ny"], M["nx"])

    def test_measured_lag_is_the_isotherm_drawn(self):
        # transitions drawn on the isotherm of a 6 nm centre-line lag: found from any starting lag
        for lag0 in (4.0, 6.0, 8.0):
            rows, s, _ = J.jitter(self.h, self.M, self.gm, self.mz, lag0, slices=6)
            m = J.fit_measured_lag(self.h, lag0, s["offset_nm"], s["curvature"])
            self.assertAlmostEqual(m["lag_nm"], self.lag, delta=0.1, msg=lag0)
            T = 300 + 400 * math.exp(-m["lag_nm"] ** 2 / (2 * 6.0 ** 2))
            self.assertAlmostEqual(m["T_write_K"], T, delta=0.1)
        self.assertIsNone(J.fit_measured_lag(self.h, 4.0, 0.0, dict(slices=[])))
        # transitions further downstream than any isotherm puts them: the best lag is the first tried, so no fit
        bands = [dict(mean_nm=0.0, n=5, sem_nm=0.1, dy_lo=lo, dy_hi=lo + 2.0) for lo in (-4.0, -2.0, 0.0, 2.0)]
        self.assertIsNone(J.fit_measured_lag(self.h, 4.0, 8.0, dict(slices=bands, model_mean_position_nm=0.0)))

    def test_curved_lag(self):
        h = self.h
        self.assertAlmostEqual(float(J.curved_lag(h, 6.0, 0.0)), 6.0)
        self.assertAlmostEqual(float(J.curved_lag(h, 6.0, 3.0)), math.sqrt(36 - (6 / 5) ** 2 * 9))
        self.assertEqual(float(J.curved_lag(h, 6.0, 5.0)), 0.0)                 # beyond the isotherm's reach

    def test_measured_shape_is_the_model(self):
        rows, s, _ = J.jitter(self.h, self.M, self.gm, self.mz, self.lag, slices=4)
        cv = s["curvature"]
        for q in cv["slices"]:
            self.assertGreater(q["n"], 5)
            self.assertAlmostEqual(q["mean_nm"], q["model_nm"], delta=0.25)   # a pixel, plus the slice's spread
        self.assertGreater(cv["model_bow_nm"], 0.5)
        self.assertAlmostEqual(cv["bow_nm"], cv["model_bow_nm"], delta=0.4)
        # with every transition exactly on the isotherm, they sit on the intended (track-averaged curved) boundary
        self.assertAlmostEqual(s["offset_nm"], 0.0, delta=0.15)
        self.assertAlmostEqual(s["intended_lag_nm"], self.lag - cv["model_mean_position_nm"], delta=1e-3)
        self.assertLess(s["jitter_nm"], 0.15)


class Bundles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.out = {}
        for name in ("write-only", "chain", "two-tracks"):
            cls.out[name] = os.path.join(cls.tmp, name)
            quiet(reduce.reduce, [os.path.join(SCEN, name)], cls.out[name], True, 1, None, 1)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def manifest(self, name):
        return json.load(open(os.path.join(self.out[name], "manifest.json")))

    def jitters(self, e):
        """One entry per write window (a multi-track bundle stores a list under "jitter")."""
        r = e.get("jitter")
        return [] if r is None else (r if isinstance(r, list) else [r])

    def copy(self, name):
        d = os.path.join(self.tmp, f"{name}-{self.id().split('.')[-1]}")
        shutil.copytree(self.out[name], d)
        return d

    def test_reduce_stores_the_jitter(self):
        # every HAMR write of a fresh bundle has it, at the measured lag (the T_f lag when too few transitions are
        # found); a multi-track write stores one entry per write window
        n = 0
        for name in self.out:
            for e in (e for e in self.manifest(name)["runs"] if e.get("analysis")):
                self.assertEqual(len(self.jitters(e)),
                                 len(e["analysis"]) if isinstance(e["analysis"], list) else 1)
                for r in self.jitters(e):
                    self.assertIn(r["lag_source"], ("measured", "T_f"))
                    self.assertEqual(r["lag_source"] == "measured", "measured_lag" in r)
                    self.assertIn("erasure", r)
                    if isinstance(e["jitter"], list):
                        self.assertIn("track", r)
                        self.assertIn("window", r)
                    n += 1
        self.assertGreaterEqual(n, 3)

    def test_multitrack_reanalyses(self):
        # a track written earlier is re-read after the later adjacent write (profile only: the magnetisation
        # profile at the end of that sweep); the later-written track's window has none; a single write, never
        # re-read, has no reanalyses at all
        e = next(e for e in self.manifest("two-tracks")["runs"] if e.get("jitter") and isinstance(e["jitter"], list))
        j = e["jitter"]
        self.assertEqual([w["track"] for w in e["analysis"]], [0, 1])
        self.assertEqual([(x["after"], x["frame"]) for x in j[0]["reanalyses"]], [(1, 376)])
        for x in j[0]["reanalyses"]:
            self.assertEqual(set(x), {"after", "frame", "profile"})
            self.assertEqual(set(x["profile"]), {"x0", "dx", "m"})
            self.assertTrue(all(isinstance(v, float) or v is None for v in x["profile"]["m"]),
                            "the film grain-map profile values")
        self.assertEqual(j[1]["reanalyses"], [])
        e1 = next(e for e in self.manifest("write-only")["runs"] if e.get("jitter") and not isinstance(e["jitter"], list))
        self.assertNotIn("reanalyses", e1["jitter"])

    def test_field_follow_counts_every_reversal(self):
        # the stored field following against a plain recount, grain by grain and reversal by reversal: a melted
        # on-track grain in the field box, past its peak, against the new field by the decision level before it;
        # followed (1) when along it by the level on the last frame of the new field, not (0) when still against it
        # by the level, still disordered (-1, left out of the share) in between
        n_checked = 0
        for name in self.out:
            for e in (e for e in self.manifest(name)["runs"] if e.get("jitter")):
                model = J.head_for(self.out[name], e["id"], e)
                series, scale, lead = J.grain_series(self.out[name], e["id"], e)
                steps = np.rint(lead[:, 0] / model.dt).astype(np.int64)
                red_windows = reduce.write_windows(model, steps)
                blocks = e["analysis"] if isinstance(e["analysis"], list) else [dict(analysis=e["analysis"])]
                for k, r in enumerate(self.jitters(e)):
                    block = blocks[k]["analysis"]["grains"]
                    level = max(J.FOLLOW_MIN_MZ, blocks[k]["analysis"]["thresholds"]["decision"])
                    track, f0, f1 = (red_windows[k][0], red_windows[k][1], red_windows[k][2]) if isinstance(e["jitter"], list) \
                        else (None, 0, len(steps) - 1)
                    want = []
                    sign = [int(np.sign(model.field(s) * model.field_uz)) for s in steps[f0:f1 + 1]]
                    for before, start, end in J.field_runs(sign):
                        before, start, end = before + f0, start + f0, end + f0
                        new = sign[start - f0]
                        for g, a in enumerate(block):
                            x, y = e["grains"]["x"][g], e["grains"]["y"][g]
                            centre = model.track_centre(track if track is not None else int(model.track_of(y)))
                            if a["category"] in ("unheated", "empty") or abs(y - centre) > model.TW / 2:
                                continue
                            T = [float(model.temperature(x, y, s)) for s in steps[f0:f1 + 1]]
                            if not model.in_field_box(x, y, steps[start]) or start <= f0 + int(np.argmax(T)):
                                continue
                            m0 = float(series[before, g, 2]) * scale * float(series[before, g, 3]) * scale
                            m1 = float(series[end, g, 2]) * scale * float(series[end, g, 3]) * scale
                            if m0 * new <= -level:
                                outcome = 1 if m1 * new >= level else 0 if m1 * new <= -level else -1
                                want.append((T[start - f0], outcome))
                    ff = r.get("field_follow")
                    if not want:
                        self.assertIsNone(ff)
                        continue
                    counted = [(t, o) for t, o in want if o >= 0]
                    self.assertEqual(ff["level"], round(level, 4))
                    self.assertEqual((ff["n"], ff["n_followed"], ff["n_disordered"]),
                                     (len(counted), sum(o for _, o in counted), len(want) - len(counted)))
                    self.assertEqual(sum(b["n"] for b in ff["bins"]), len(counted))
                    self.assertEqual(sum(b["disordered"] for b in ff["bins"]), len(want) - len(counted))
                    ev = ff["events"]                       # every test, for the viewer's per-bin view
                    self.assertEqual(len(ev["grain"]), len(want))
                    self.assertEqual(sorted(zip(ev["T"], ev["followed"])), sorted((round(t, 1), o) for t, o in want))
                    for g, b0, s0, e0 in zip(ev["grain"], ev["before"], ev["start"], ev["end"]):
                        self.assertTrue(f0 <= b0 < s0 <= e0 <= f1)
                    for b in ff["bins"]:
                        inside = [o for t, o in counted if b["lo_K"] <= t < b["lo_K"] + ff["bin_K"]]
                        self.assertEqual(b["n"], len(inside))
                        if inside:
                            self.assertAlmostEqual(b["followed"], sum(inside) / len(inside), places=4)
                        else:
                            self.assertIsNone(b["followed"])
                    again = J.field_follow(model, dict(e, analysis=blocks[k]["analysis"]), series, scale, lead,
                                           (track, f0, f1) if track is not None else None)
                    self.assertEqual(again, ff)
                    n_checked += 1
        self.assertGreater(n_checked, 0)

    def test_field_runs(self):
        # a reversal: opposite signs either side of a gap of zeros shorter than both runs (a ramp through zero); a
        # longer gap is the field turned off
        self.assertEqual(J.field_runs([1, 1, 1, -1, -1, -1]), [(2, 3, 5)])
        self.assertEqual(J.field_runs([1, 1, 1, 0, -1, -1, 0, 1, 1]), [(2, 4, 5), (5, 7, 8)])
        self.assertEqual(J.field_runs([1, 1, 0, 0, 0, -1, -1]), [])
        self.assertEqual(J.field_runs([1, 1, 1, 1, -1]), [(3, 4, 4)])
        self.assertEqual(J.field_runs([0, 0, 1, 1, 1, 1]), [])

    def test_field_follow_finds_a_known_freezing_temperature(self):
        # synthetic: a grain follows the field (instantly) while hotter than its own freezing temperature, drawn
        # N(550 K, 10 K), and keeps its sign below it; so P(follows | T) = Phi((T - 550) / 10)
        rng = np.random.default_rng(3)
        n_grains, n_steps, period = 400, 700, 10

        class Model:
            dt, field_uz, TW, Tmin = 1.0, 1, 100.0, 300.0
            track_centre = staticmethod(lambda track: 0.0)

            def field(self, steps):
                return np.where((np.asarray(steps) // period) % 2 == 0, 1.0, -1.0)

            def in_field_box(self, x, y, steps):
                return np.ones(np.broadcast(np.asarray(x), np.asarray(steps)).shape, bool)

            def temperature(self, x, y, steps):     # grain x peaks at step x
                return self.Tmin + 400 * np.exp(-((np.asarray(steps, float) - np.asarray(x, float)) / 60) ** 2)
        model = Model()
        x = rng.uniform(80, 400, n_grains)
        freeze = rng.normal(550, 10, n_grains)
        steps = np.arange(n_steps)
        T = model.temperature(x[None, :], 0, steps[:, None])
        sign = np.zeros((n_steps, n_grains))
        for s in steps:
            follow = T[s] > freeze
            sign[s] = np.where(follow, model.field(s), sign[s - 1] if s else model.field(s))
        series = np.zeros((n_steps, n_grains, 4), np.float32)
        series[:, :, 2], series[:, :, 3] = sign, 0.6
        run = dict(grains=dict(x=x.tolist(), y=[0.0] * n_grains),
                   analysis=dict(grains=[dict(category="full-field")] * n_grains))
        ff = J.field_follow(model, run, series, 1.0, np.stack([steps * 1.0, steps * 0.0], 1), (0, 0, n_steps - 1))
        self.assertGreater(ff["n"], 1000)
        self.assertAlmostEqual(ff["t_fw_K"], 550, delta=3)
        self.assertAlmostEqual(ff["sigma_K"], 10, delta=3)
        self.assertLess(ff["tail"]["followed"], 0.01)
        self.assertAlmostEqual(ff["t10_K"], ff["t_fw_K"] - 1.2816 * ff["sigma_K"], delta=0.2)   # from the unrounded fit

    def test_reduce_without_jitter_and_a_failing_one(self):
        out = os.path.join(self.tmp, "nojit")
        quiet(reduce.reduce, [os.path.join(SCEN, "write-only")], out, True, 1, None, 1, None, None, None,
              dict(jitter=False, snapshots=False))
        self.assertFalse(any("jitter" in e for e in json.load(open(os.path.join(out, "manifest.json")))["runs"]))
        # a failure in the jitter stage leaves a complete bundle with a note
        old = J.analyse
        J.analyse = lambda *a, **k: 1 / 0
        try:
            out2 = os.path.join(self.tmp, "jitfail")
            quiet(reduce.reduce, [os.path.join(SCEN, "write-only")], out2, True, 1, None, 1, None, None, None,
                  dict(snapshots=False))
        finally:
            J.analyse = old
        e = next(e for e in json.load(open(os.path.join(out2, "manifest.json")))["runs"] if e.get("analysis"))
        self.assertNotIn("jitter", e)
        self.assertTrue(any(n.startswith("jitter not computed (ZeroDivisionError") for n in e["notes"]))
        self.assertFalse(os.path.exists(os.path.join(out2, reduce.WORK)))

    def test_tf_is_the_on_track_median(self):
        for name in self.out:
            for e in (e for e in self.manifest(name)["runs"] if e.get("analysis")):
                h = J.head_model(e["hamr"])
                if isinstance(e["analysis"], list):
                    for w in e["analysis"]:            # per write window, over the window's own track
                        t = [g["T_dec"] for g, y in zip(w["analysis"]["grains"], e["grains"]["y"])
                             if abs(y - h.track_centre(w["track"])) <= h.TW / 2
                             and g["category"] in J.DECIDED
                             and g.get("T_dec", -1) > h.Tmin + 0.05 * (h.Tmax - h.Tmin)]
                        F = w["freezing"]
                        self.assertEqual(F["n"], len(t))
                        self.assertAlmostEqual(F["T"], float(np.median(t)), delta=0.05)   # T_dec is stored to 0.1 K
                        self.assertEqual(F["source"], reduce.TF_SOURCE)
                        if w["analysis"]["freeze_t"]["n"]:
                            self.assertAlmostEqual(F["T"], w["analysis"]["freeze_t"]["median"], delta=0.05)
                    continue
                tf, n = J.on_track_tf(h, e)
                F = e["freezing"]
                self.assertEqual(F["n"], n)
                self.assertAlmostEqual(F["T"], tf, delta=0.05)          # T_dec is stored to 0.1 K
                self.assertEqual(F["source"], reduce.TF_SOURCE)
                if e["analysis"]["freeze_t"]["n"]:
                    self.assertAlmostEqual(F["T"], e["analysis"]["freeze_t"]["median"], delta=0.05)

    def test_old_bundle_is_brought_to_the_on_track_tf(self):
        d = self.copy("chain")
        man = self.manifest("chain")
        new = next(e for e in man["runs"] if e.get("analysis"))
        old = json.loads(json.dumps(new))
        h = J.head_model(old["hamr"])
        old.pop("freezing")                                         # as hamrvis 1.1.0 and earlier stored it
        old.update(Tc=old["hamr"]["Tmin"] + 0.6 * (old["hamr"]["Tmax"] - old["hamr"]["Tmin"]),
                   Tc_source="median grain-centre laser temperature at the decision moment of heated grains")
        old["freeze_lag_nm"] = h.freeze_lag(old["Tc"])   # 1.1.0 and earlier
        for a, x, y in zip(old["analysis"]["grains"], old["grains"]["x"], old["grains"]["y"]):
            t, b, want = reduce.intended_bit(h, x, y, old["freeze_lag_nm"])
            a.update(bit=b, intended=want, correct=bool(a["category"] not in ("unheated", "undecided", "empty")
                                                        and want != 0 and np.sign(a["final"]) == want))
        changed = J.update_tf(h, old)
        self.assertIsNotNone(changed)
        self.assertNotIn("Tc", old)                                 # replaced by the freezing record
        self.assertAlmostEqual(old["freezing"]["T"], new["freezing"]["T"], delta=0.05)
        self.assertAlmostEqual(old["freeze_lag_nm"], new["freeze_lag_nm"], delta=1e-3)
        self.assertEqual([(a["bit"], a["intended"], a["correct"]) for a in old["analysis"]["grains"]],
                         [(a["bit"], a["intended"], a["correct"]) for a in new["analysis"]["grains"]])
        self.assertIsNone(J.update_tf(h, old))                         # once only
        given = dict(new, freezing=dict(new["freezing"], kind="given", source=reduce.TF_GIVEN))
        self.assertIsNone(J.update_tf(h, given))
        given_old = {k: v for k, v in new.items() if k != "freezing"}       # 1.1.0 and earlier
        given_old.update(Tc=new["freezing"]["T"], Tc_kind="given", Tc_source="given on the command line")
        self.assertIsNone(J.update_tf(h, given_old))
        shutil.rmtree(d)

    def test_command_stores_its_result(self):
        for name in self.out:
            d = self.copy(name)
            self.assertEqual(quiet(J.main, args(d)), 0)
            for e in (e for e in json.load(open(os.path.join(d, "manifest.json")))["runs"] if e.get("analysis")):
                multi = isinstance(e["jitter"], list)
                for i, r in enumerate(self.jitters(e)):
                    lag_ref = e["analysis"][i]["freeze_lag_nm"] if multi else e["freeze_lag_nm"]
                    self.assertEqual(r["lag_nm"], round(lag_ref, 4))
                    self.assertEqual(r["summary"]["transitions"], len(r["transitions"]))
                    er = r["erasure"]
                    magnetic = sum(1 for v in e["grains"]["magnetic_atoms"] if v > 0)
                    if multi:            # a window's own sweep may not pass the whole film
                        self.assertEqual(sum(b["grains"] for b in er["profile"]) + er["not_passed"], magnetic)
                    else:
                        self.assertEqual(sum(b["grains"] for b in er["profile"]), magnetic)
                    self.assertEqual(er["ordered_before"] + er["not_ordered_before"],
                                     sum(b["grains"] for b in er["profile"]))
                    for b in er["profile"]:
                        for k in ("erased", "written"):
                            if b[k] is not None:
                                self.assertLessEqual(abs(b[k] - (1 if k == "erased" else 0)), 1 + 1e-9)
            shutil.rmtree(d)

    def test_thermal_model(self):
        man = self.manifest("write-only")
        e = next(e for e in man["runs"] if e.get("analysis"))
        h = J.head_model(e["hamr"])
        T = J.freezing_temperatures(h, e)
        lag = e["freeze_lag_nm"]
        tm = J.thermal_model(h, e, lag, measured=1.0)

        def T_at(x):                   # the laser's T(x) = Tmin + (Tmax - Tmin) exp(-x^2 / 2 sigma_x^2)
            return h.Tmin + (h.Tmax - h.Tmin) * math.exp(-x ** 2 / (2 * h.sigma_x ** 2))
        grad = (T_at(lag - 1e-4) - T_at(lag + 1e-4)) / 2e-4                     # by finite difference
        self.assertAlmostEqual(tm["gradient_K_per_nm"], grad, delta=1e-3)
        self.assertAlmostEqual(tm["at_K"], round(e["freezing"]["T"], 1), delta=0.11)        # the lag is where T = T_f
        self.assertAlmostEqual(tm["predicted_nm"], np.std(T) / grad, delta=1e-3)
        self.assertAlmostEqual(tm["difference_pct"], 100 * (1.0 - tm["predicted_nm"]) / tm["predicted_nm"], delta=0.1)
        self.assertIsNone(J.thermal_model(h, e, 0.0))

    def test_measured_lag_end_to_end(self):
        d = self.copy("write-only")
        self.assertEqual(quiet(J.main, args(d, lag="measured")), 0)
        e = next(e for e in json.load(open(os.path.join(d, "manifest.json")))["runs"] if e.get("jitter"))
        r = e["jitter"]
        if r["lag_source"] == "measured":                       # enough transitions across the track to fit
            self.assertEqual(r["lag_nm"], r["measured_lag"]["lag_nm"])
            self.assertEqual(r["measured_lag"]["T_f_lag_nm"], round(e["freeze_lag_nm"], 4))
        else:                                                   # the 3-bit scenario has too few: T_f lag, with a note
            self.assertEqual(r["lag_nm"], round(e["freeze_lag_nm"], 4))
            self.assertIn("so the T_f lag is used", r["note"])
        self.assertRaises(SystemExit, _parse, ["b", "--lag", "x"])
        self.assertEqual(_parse(["b", "--lag", "measured"]).lag, "measured")
        self.assertEqual(_parse(["b", "--lag", "2.5"]).lag, 2.5)
        shutil.rmtree(d)

    def test_no_store_and_given_lag(self):
        d = self.copy("write-only")
        before = open(os.path.join(d, "manifest.json")).read()
        js = os.path.join(d, "out.json")
        self.assertEqual(quiet(J.main, args(d, no_store=True, lag=0.0, json=js)), 0)
        self.assertEqual(open(os.path.join(d, "manifest.json")).read(), before)
        r = next(iter(json.load(open(js)).values()))
        self.assertEqual((r["lag_nm"], r["lag_source"]), (0.0, "--lag"))
        self.assertEqual(quiet(J.main, args(os.path.join(self.tmp, "nowhere"))), 2)
        shutil.rmtree(d)

    def test_before_frames_are_before_the_laser(self):
        man = self.manifest("write-only")
        e = next(e for e in man["runs"] if e.get("analysis"))
        h = J.head_model(e["hamr"])
        _, _, lead = J.grain_series(self.out["write-only"], e["id"], e)
        steps = np.rint(lead[:, 0] / h.dt).astype(np.int64)
        gx, gy = np.array(e["grains"]["x"]), np.array(e["grains"]["y"])
        bf = J.before_frames(h, steps, gx, gy)
        d_pre = h.sigma_x * math.sqrt(2 * math.log(1 / J.PRE_RISE))
        hx = h.head(steps)[0]
        trk = (np.clip(steps - h.eq, 1, None) - 1) // h.nt          # the head's track (the next one after the laser)
        self.assertTrue((bf >= 0).any())
        for g in range(len(gx)):
            if bf[g] >= 0:
                self.assertLessEqual(hx[bf[g]], gx[g] - d_pre + 1e-9)
            if bf[g] + 1 < len(steps) and trk[bf[g] + 1] == 0:
                self.assertGreater(hx[bf[g] + 1], gx[g] - d_pre)


class ViewerSwitchFit(unittest.TestCase):
    """The viewer refits the switching curve at the lag in use (app.js switchFit); at the bundle's own lag it is the
    reducer's fit, on the same grains."""

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_refit_is_the_reducers(self):
        import subprocess
        import sys
        sys.path.insert(0, HERE)
        import make_large
        tmp = tempfile.mkdtemp()
        try:
            run, out = os.path.join(tmp, "run"), os.path.join(tmp, "b")
            with contextlib.redirect_stdout(io.StringIO()):
                make_large.make(run, 300, 60, 1e6, 600, 600, 1, track=20)
            quiet(reduce.reduce, [run], out, True, 1, None, 1)
            e = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
            if isinstance(e["analysis"], list):           # two tracks: the first write window, as the viewer merges it
                e = dict(e, **e["analysis"][0])
            src = open(os.path.join(HERE, "..", "hamrvis", "viewer", "app.js"), encoding="utf-8").read()
            grab = lambda a, b: src[src.index(a):src.index(b, src.index(a))]             # noqa: E731
            js = "\n".join([grab("const fmt = ", "\n"), grab("// Bit b of a track starts", "function Model(p)"),
                            grab("const curvedLag = ", "// ---"),
                            grab("const normCdf = x => {", "// f(T_dec)"),
                            "const lagOf = W => ({ lag: W.freeze_lag_nm || 0, src: 'inferred' });",
                            "const viewE = d => d.e;",                               # the window's merged entry
                            f"const e = {json.dumps(e)};",
                            "const sw = switchFit({ e, anW: scoreGrains(e.analysis.grains, e, e.freeze_lag_nm) });",
                            "console.log(JSON.stringify([sw.t_sw, sw.sigma, sw.n, sw.n_ok]));"])
            t_sw, sig, n, ok = json.loads(subprocess.run(["node", "-"], input=js.encode("utf-8"), capture_output=True, check=True).stdout)
            ft = e["analysis"]["freeze_t"]
            self.assertEqual((n, ok), (ft["n_correct"] + ft["n_wrong"], ft["n_correct"]))
            self.assertEqual(t_sw, ft["t_sw"])
            self.assertAlmostEqual(sig, ft["sigma_t"], delta=0.05)
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
