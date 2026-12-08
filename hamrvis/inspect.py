"""hamrvis inspect: what hamrvis finds in run directories and what each view needs, without reducing anything.

Reads only small files (inputs, logs, meta files, file sizes, the first rows of tables and the first atoms of the
coordinate file), so it is quick on any size of run.
"""
import math
import os

import numpy as np

from . import reduce as red
from . import runs as rn
from . import vampire as vp

# measured on a 1.5M-atom granular write (text snapshots, 2026-11-04): gzip keeps these fractions of the int8 grids;
# reducing ran at ~45 MB/s of spin files per worker. grain.txt: GRAIN_MB_PER_S, one process (make_large.py run, 2026-11-05)
GZ_TOP, GZ_VOL, MB_PER_S, GRAIN_MB_PER_S = 0.53, 0.68, 45.0, 50.0


def _lines(path):
    """Data rows of a text table (lines not starting with '#')."""
    n = 0
    with open(path, "rb") as f:
        for line in f:
            n += not line.startswith(b"#") and bool(line.strip())
    return n


def _table_rows(path, sample=1 << 20):
    """Data rows of a text table; of a large one, estimated from the size of its first rows (rows of a VAMPIRE table
    are nearly the same length, and counting would mean reading tens of GB)."""
    size = os.path.getsize(path)
    if size <= 1 << 28:
        return _lines(path)
    with open(path, "rb") as f:
        lines = [l for l in f.readlines(max(sample, 1)) if l.strip() and not l.startswith(b"#")]
    return int(size / (sum(map(len, lines)) / len(lines))) if lines else 0


def _sample_atoms(path, pieces=64, each=4096):
    """xyz (A) of a sample of a coordinate data file, from all over it (pitch and extent estimate): a file may hold one
    atomic layer after another."""
    if not vp._is_binary(path):
        return next(vp.coord_chunks(path, pieces * each))[1]
    n = int(np.fromfile(path, np.uint64, 1)[0])
    rows = [np.fromfile(path, np.float64, 3 * min(each, n - a), offset=8 + 8 * n + 24 * a)
            for a in sorted({int(k * max(n - each, 0) / max(pieces - 1, 1)) for k in range(pieces)})]
    return np.concatenate(rows).reshape(-1, 3)


def _mb(b):
    return f"{b / 1e6:.1f} MB" if b < 1e9 else f"{b / 1e9:.2f} GB"


def lead_in_advice(h):
    """What the write's lead-in (hamr:lead-in-length) holds: a grain freezes the freeze lag behind the laser, which on
    the track centre is sigma_x sqrt(2 ln((Tmax - Tmin) / (T_f - Tmin))); a lead-in of FWHM_x / 2 equals it when T_f is
    halfway between Tmin and Tmax, so it holds the whole first bit for any freezing temperature above that."""
    half = h.fwhm_x / 2
    mid = (h.Tmin + h.Tmax) / 2
    if h.lead >= half - 1e-9:
        return f"{h.lead:g} nm: the first bit lies whole on the film for a freezing temperature above {mid:.0f} K"
    need = "for a freezing temperature T_f the first bit needs at least sigma_x sqrt(2 ln((Tmax - Tmin)/(T_f - Tmin))) nm"
    return (f"{h.lead:g} nm: the first bit may be recorded partly off the film ({need}); hamr:lead-in-length = "
            f"{math.ceil(half):g} !nm holds it for any T_f above {mid:.0f} K, the middle of the laser's range")


def run_report(r, opts):
    d, out = r.dir, []
    say = out.append
    inp = vp.Input(d)
    say(f"{r.id}: {r.type} tab \"{r.title}\"" + (f", {len(r.dirs)} jobs joined: " + ", ".join(
        os.path.basename(x) for x in r.dirs) if len(r.dirs) > 1 else ""))
    say(f"  folder        {d}")
    say(f"  started       {vp.log_start(d) or 'unknown (no log time stamp)'}")
    say(f"  program       {inp.str('sim:program', '(none)')}, integrator {inp.str('sim:integrator', 'llg-heun')}")
    oname = vp.output_name(d)
    names = f"input file '{inp.name}', output table '{oname}'"
    say(f"  files         {names}")
    mat = inp.str("material:file")
    say("  materials     " + (f"{mat}" if mat and os.path.isfile(os.path.join(d, mat)) else
                              f"{mat!r} missing: every material counts as magnetic" if mat else
                              "no material:file: every material counts as magnetic"))
    size, sec = 0, 0.0
    try:
        if oname:
            cols, _ = vp.read_output(d)
            say(f"  output table  {len(cols)} columns ({', '.join(cols[:6])}{', ...' if len(cols) > 6 else ''})")
            size += 8 * len(cols) * _lines(os.path.join(d, oname))
        else:
            traj = os.path.join(d, "writer_trajectory.dat")
            say("  output table  none" + (" (an LLB/MARS run: its head is the recorded "
                 "trajectory writer_trajectory.dat)" if os.path.exists(traj) else ""))
    except (OSError, ValueError, IndexError) as err:
        say(f"  output table  NOT USABLE: {err}")
    # grains
    gfile = os.path.join(d, "grain-coordinates.txt")
    if not os.path.exists(gfile):
        say("  grain views   no: no grain-coordinates.txt (VAMPIRE writes it for granular systems only)")
    else:
        nG = len(vp.read_grain_coordinates(d))
        if not os.path.exists(vp.grain_path(d)):
            say(f"  grain views   no: {nG} grains but no grain.txt (add grain:magnetisation and grain:real-time)")
        gbytes = 0
        if os.path.exists(vp.grain_path(d)):
            try:
                vp.grain_columns(d, nG)
                frames = sum(_table_rows(vp.grain_path(x)) for x in r.dirs)
                fr = -(-frames // opts.get("grain_every", 1))
                gbytes = fr * nG * 4 * (4 if opts.get("grain_precision", 16) == 32 else 2) + fr * 16
                if gbytes > red.GRAIN_WHOLE_MAX:
                    gbytes += min(red.OVERVIEW_BINS, fr) * nG * 8
                size += gbytes
                sec += sum(os.path.getsize(vp.grain_path(x)) for x in r.dirs) / (GRAIN_MB_PER_S * 1e6)
                est = any(os.path.getsize(vp.grain_path(x)) > 1 << 28 for x in r.dirs)   # _table_rows estimates these
                say(f"  grain views   yes: {nG} grains x {'~' if est else ''}{frames} frames in grain.txt"
                    f"{' (estimated from the file size)' if est else ''} ({_mb(gbytes)} in the bundle)")
            except ValueError as err:
                say(f"  grain views   no: grain.txt not usable: {err}")
        comps = red.components(d, opts.get("components"))
        if len(comps) > 1:
            n_mat = len(red.material_moments(d))
            apart = all(vp.material_block(x, nG, n_mat) is not None for x in r.dirs)
            for k, c in enumerate(comps):
                say(f"  {'components' if k == 0 else '':14s}{c['name']}: materials {', '.join(str(t + 1) for t in c['types'])}, "
                    f"heights {c['height'][0]:g}-{c['height'][1]:g}" + (" (recording layer)" if k == 0 else ""))
            if apart:
                size += gbytes * (len(comps) - 1)
                say(f"                each component's grain series and analysis from grain:material-magnetisation "
                    f"(+{len(comps) - 1} grain series in the bundle)")
            elif os.path.exists(vp.grain_path(d)):
                gm = os.path.getsize(vp.grain_path(d))
                say(f"                grain.txt has no grain:material-magnetisation: the grain series holds every component "
                    f"together; with it each is shown alone (grain.txt about {1 + n_mat}x larger, ~{_mb(gm * (1 + n_mat))})")
    # atoms
    cfiles = vp.coord_files(d)
    snaps = red.run_snapshots(r.dirs, inp.num("sim:time-step", 1e-15, "time")) if cfiles else []
    if not cfiles and vp.atom_data_missing(d):
        say("  atom views    no: atoms-coords.meta is here but not its data files (snapshots left on the cluster?)")
    elif not cfiles:
        say("  atom views    no: no atom coordinates (add config:atoms and config:atoms-output-rate)")
    elif not snaps:
        say("  atom views    no: coordinates but no spin snapshots (add config:atoms-output-rate)")
    else:
        meta = os.path.join(d, "atoms-coords.meta")
        n_atoms = int(vp._meta_files(meta)[0].get("Number of atoms", "0").split()[0]) if os.path.exists(meta) else 0
        windowed = sum(1 for *_, w in snaps if w)
        spin_bytes = sum(os.path.getsize(f) for _, _, fs, _ in snaps for f in fs if os.path.exists(f))
        xyz = _sample_atoms(cfiles[0])
        Lx, Ly, Lz = inp.system_size()
        g = red.Grid(Lx, Ly, red.axis_stats(xyz),
                     None, opts.get("top_max", red.TOP_MAX), opts.get("layer_max", red.LAYER_MAX))
        g.nz = max(1, int(round(Lz * 10 / g.pz)))   # first atoms may miss layers
        bits = opts.get("precision", 8)
        kept = len(snaps[::opts.get("every", 1)])
        n_comp = max(1, len(red.components(d, opts.get("components"))))     # columns of each component
        top, vol = 3 * g.nx * g.ny * bits // 8 * n_comp, 3 * g.nz * g.vy * g.vx * bits // 8
        gz = (GZ_TOP, GZ_VOL) if bits == 8 else (1.0, 1.0)
        snap_bytes = kept * (top * gz[0] + (vol * gz[1] if opts.get("volume", True) else 0))
        if opts.get("snapshots", True):
            size += snap_bytes
            sec += spin_bytes / (MB_PER_S * 1e6) / max(1, opts.get("workers") or (os.cpu_count() or 2) - 1)
        say(f"  atom views    yes: {n_atoms or '?'} atoms in {len(cfiles)} coordinate file(s), {len(snaps)} snapshots"
            + (f" ({windowed} window snapshots)" if windowed else "") + f", {_mb(spin_bytes)} of spin files")
        say(f"                grid ~{g.nx} x {g.ny} columns of {g.p * g.tf / 10:.3f} nm, layers ~{g.vx} x {g.vy} x {g.nz}"
            f"; {kept} snapshots kept, ~{_mb(snap_bytes)} in the bundle"
            + ("" if opts.get("snapshots", True) else " (left out: --no-snapshots)"))
        if opts.get("snapshots", True):
            per_file = (n_atoms or vp.CHUNK_ATOMS) // max(1, len(cfiles))
            each = red.worker_memory(g, per_file, opts.get("volume", True), bits)
            n, why = red.worker_count(kept, each, opts.get("workers"), opts.get("mem"))
            coords = min(n_atoms or vp.CHUNK_ATOMS, vp.CHUNK_ATOMS) * 90   # coordinates are read CHUNK_ATOMS at a time, ~90 bytes an atom
            say(f"  memory        {n} snapshot worker(s) of ~{each / 1e9:.2f} GB ({why}); up to ~{_mb(coords)} for the coordinates; "
                f"up to ~{13 * (n_atoms or 0) / 1e9:.1f} GB of indices on disk while reducing")
        size += 4 * g.nx * g.ny
    # type-specific
    if r.type == "hamr":
        try:
            h = vp.Hamr(d, r.dirs)
            say(f"  head          {h.n_tracks} track(s) x {h.bits_per_track} bits, {h.written} written per track,"
                f" bit {h.BL:g} nm, track {h.TW:g} nm, speed {h.v:g} m/s")
            say("  lead-in       " + lead_in_advice(h))
        except (ValueError, ZeroDivisionError) as err:
            say(f"  head          NOT USABLE: {err}")
    last = r.dirs[-1]
    if os.path.exists(os.path.join(last, "dipole-field.txt")):
        say("  field map     yes: dipole-field.txt")
        size += os.path.getsize(os.path.join(last, "dipole-field.txt")) // 6
    elif r.type == "dipole-read":
        say("  field map     no dipole-field.txt (add dipole:output-dipole-field)")
    return out, size, sec


def inspect(paths, order=None, opts=None):
    opts = opts or {}
    from . import llb
    mars = llb.run_dirs(paths)
    for d in mars:
        llb.report(d)
        print()
    found = rn.find(paths, order)
    if mars and found:
        print("MARS/LLB and VAMPIRE runs: reduce each kind into its own bundle\n")
    if mars and not found:
        return
    if not found:
        raise SystemExit(f"no VAMPIRE or MARS/LLB runs in {paths}")
    print(f"{len(found)} run(s), in tab order ({'as given by --order' if order else 'log start time, then name'}):\n")
    total, secs = 0, 0.0
    for r in found:
        lines, size, sec = run_report(r, opts)
        total, secs = total + size, secs + sec
        print("\n".join(lines) + "\n")
    print(f"estimated bundle ~{_mb(total)}, reduce ~{max(1, round(secs))} s (rough: measured compression and speed of "
          f"a 1.5M-atom run and of grain.txt)")
