"""Reduce VAMPIRE runs (any mix of HAMR writes, Monte Carlo runs, dipole reads, ...) to a compact bundle the viewer loads.

Bundle layout (see docs/bundle-format.md):
    manifest.json                     run list (in run order), parameters, array index
    <run>/output.f64                  'output' file, [rows, cols]
    <run>/grains.i16                grain.txt per-grain block, [frames, grains, 4] x 1/32767
    <run>/grain_lead.f64            grain.txt leading columns (time, temperature), [frames, n_lead]
    <run>/grains_overview.i16       long series only: per time bin mz min, mz max, |m| min, |m| max, [bins, grains, 4] x 1/32767
    <run>/top/NNNNNNNN.i8.gz        snapshot NNNNNNNN: column-averaged magnetisation, [3, ny, nx] x 1/127
    <run>/vol/NNNNNNNN.i8.gz        snapshot NNNNNNNN: per-layer magnetisation, [3, nz, ny/2, nx/2] x 1/127
                                      (.i16.gz x 1/32767 or .f32.gz with --precision 16 / 32)
    <run>/top_count.u8, vol_count.u8  magnetic atoms per pixel (0 = no magnetic atom: grain boundary)
    <run>/min_m.u8                  lowest column |m| any snapshot reached, x 1/255
    <run>/grain_map.i16             grain index of the magnetic atoms in each column, [ny, nx] (-1: none)
    <run>/dipole.f32                  dipole cell field, [3, nz, ny, nx] (T)
    <run>/dipole_atoms.u16             atoms per dipole cell (0 = field probe cell)
Empty pixels hold -128 (int8), -32768 (int16) or NaN (float32); grains.f32 replaces grains.i16 with
--grain-precision 32. Everything is little-endian.
"""
import contextlib
import gzip
import io
import json
import math
import multiprocessing
import os
import re
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

import numpy as np

from . import __version__
from . import runs as rn
from . import vampire as vp

FORMAT_VERSION = 3
WORK = ".reduce-work"   # inside the bundle while reducing: per-atom indices and progress; removed at the end

# write analysis thresholds (see docs/how-it-works.md). decision and heated are |m| levels; None (the default) sets
# them from the run itself (auto_thresholds), so a film whose high-Curie-temperature layer keeps |m| well above 0 when the rest has
# been erased is read on its own scale. DECISION and HEATED are the fixed levels used when that is not possible.
DECISION = 0.05     # m_z|m| below this in the final direction = not yet decided
HEATED = 0.1        # lowest |m| in the hot window below this = the laser erased the grain
SETTLED = 0.3       # |final m_z|m|| below this = no clear direction at the end (undecided)
FULL_FIELD = 0.4    # |B| / Hpeak at the decision above this = full field, below = reversal
THRESHOLDS = dict(decision=None, heated=None, settled=SETTLED, full_field=FULL_FIELD)
HOT = 0.8           # a grain's hot window: laser temperature >= Tmin + HOT x (its peak - Tmin)
AUTO_HEATED = 0.1   # auto heated level: floor + this x (cold - floor), floor = the hottest grains' lowest |m|
AUTO_DECISION = 0.05  # auto decision level: floor + this x (cold - floor); 0.1 and 0.05 of a full erasure, as the fixed levels
AUTO_HOTTEST = 0.9  # the grains whose peak rise is at least this x the window's highest set the |m| floor ...
AUTO_FLOOR_Q = 25   # ... as this percentile of their lowest |m| (a few of them the laser did not erase do not lift it)
AUTO_MIN_DROP = 0.25  # cold - floor below this x cold: nothing was erased far enough to scale from; the fixed levels are used


def log(msg):
    print(f"[hamrvis {time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ------------------------------------------------------------------------------------------------ helpers
def magnetic_types(run_dir):
    """Material indices (0-based, as in the coordinate files) that are magnetic, from the material file, or None
    (every material counts as magnetic) when the run's material file is not there."""
    inp = vp.Input(run_dir)
    name = inp.str("material:file")
    path = os.path.join(run_dir, name) if name else None
    if not path or not os.path.isfile(path):
        log(f"  WARNING: material file {name!r} not in {run_dir}: every material is treated as magnetic "
            f"(non-magnetic atoms would then count in the atom views)" if name else
            f"  WARNING: the input names no material:file: every material is treated as magnetic")
        return None
    mat = vp.read_keys(path)
    idx = [int(k.split("[")[1].split("]")[0]) for k in mat if k.startswith("material[")]
    if not idx:
        log(f"  WARNING: {name} defines no material[n] keys: every material is treated as magnetic")
        return None
    nonmag = {int(k.split("[")[1].split("]")[0]) for k in mat if k.startswith("material[") and k.endswith(":non-magnetic")}
    return [i - 1 for i in range(1, max(idx) + 1) if i not in nonmag]


def _material_file(run_dir):
    name = vp.Input(run_dir).str("material:file")
    path = os.path.join(run_dir, name) if name else None
    return vp.read_keys(path) if path and os.path.isfile(path) else None


def _material_flag(mat, key):
    """0-based materials with material[n]:key in the file (VAMPIRE sets the flag whatever value follows)."""
    return sorted(int(k.split("[")[1].split("]")[0]) - 1 for k in mat if k.startswith("material[") and k.endswith(":" + key))


def _material_name(mat, m):
    """Name of material m (0-based) as the material file gives it, without quotes."""
    return mat.get(f"material[{m + 1}]:material-name", (f"material {m + 1}",))[0].strip("\"'") or f"material {m + 1}"


def _stem(names):
    """Common name of a component's materials: their longest common start without trailing digits or separators
    ("FePt1", "FePt2", "FePt3" -> "FePt"), else the names joined with "+"."""
    stem = os.path.commonprefix(names).rstrip("0123456789_-. ")
    return stem if stem else "+".join(names)


def components(run_dir, override=None):
    """Magnetic components of a run: [{name, types (0-based materials), height [min, max], core_shell}], the recording
    layer first. Materials with the same minimum-height, maximum-height and core-shell-size (VAMPIRE's defaults 0, 1, 1)
    form one component: the sublattice copies and alloy parts of one layer merge, layers (and core and shell) stay
    apart. The recording layer is the lowest (smallest core first); the others follow by height. The material
    element (material[n]:material-element) is for drawing only and is not used. override: ["NAME=1,2,3", ...]
    (1-based materials, in that order, the first the recording layer) replaces the grouping; every magnetic
    material must be in exactly one. [] without a material file."""
    mat = _material_file(run_dir)
    if not mat:
        if override:
            raise SystemExit(f"--components: {run_dir} has no material file to take the materials from")
        return []
    every = {int(k.split("[")[1].split("]")[0]) - 1 for k in mat if k.startswith("material[")}
    mags = sorted(every - set(_material_flag(mat, "non-magnetic")))
    num = lambda m, k, d: float(mat.get(f"material[{m + 1}]:{k}", (d,))[0])
    shape = {m: (num(m, "minimum-height", 0.0), num(m, "maximum-height", 1.0), num(m, "core-shell-size", 1.0)) for m in mags}
    if override:
        comps = []
        for item in override:
            name, sep, ids = item.partition("=")
            try:
                types = [int(i) - 1 for i in ids.split(",")] if sep and name.strip() else None
            except ValueError:
                types = None
            if not types:
                raise SystemExit(f"--components {item!r}: give NAME=1,2,3 (the component's material numbers)")
            bad = [t + 1 for t in types if t not in mags]
            if bad:
                raise SystemExit(f"--components {item!r}: material {', '.join(map(str, bad))} is not a magnetic material of {run_dir}")
            comps.append(dict(name=name.strip(), types=types))
        listed = [t for c in comps for t in c["types"]]
        if len(set(listed)) != len(listed) or set(listed) != set(mags):
            raise SystemExit(f"--components: each magnetic material ({', '.join(str(m + 1) for m in mags)}) must be in exactly one component")
    else:
        groups = {}
        for m in mags:
            groups.setdefault(shape[m], []).append(m)
        comps = [dict(name=_stem([_material_name(mat, m) for m in ms]), types=ms)
                 for key, ms in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2]))]
    for c in comps:
        lo, hi, cs = (min(shape[t][i] for t in c["types"]) if i == 0 else max(shape[t][i] for t in c["types"]) for i in range(3))
        c.update(height=[lo, hi], core_shell=cs, materials=[_material_name(mat, t) for t in c["types"]])
    names = [c["name"] for c in comps]
    for c in comps:                                  # two components of one name (one alloy in two layers): say where
        if names.count(c["name"]) > 1:
            c["name"] += f" ({c['height'][0]:g}–{c['height'][1]:g})"
    return comps


def component_of(entry, n_types=None):
    """int8 lookup: material (0-based) -> component index (0, the recording layer, for materials of none)."""
    comps = entry.get("components") or []
    n = max([t for c in comps for t in c["types"]] + [n_types - 1 if n_types else 0, 0]) + 1
    lut = np.zeros(n, np.int8)
    for k, c in enumerate(comps):
        lut[c["types"]] = k
    return lut


def component_dirs(entry):
    """Bundle names of each component's columns: top for the recording layer, then cap, cap2, ... (cap: the name
    hamrvis 1.1 gave the one other component it knew)."""
    return ["top"] + ["cap" if k == 1 else f"cap{k}" for k in range(1, len(entry.get("components") or [None]))]


def material_moments(run_dir):
    """Atomic spin moment (muB) of every material, 0-based, VAMPIRE's 1.72 muB where the material file gives none.
    shortcut: values are taken as written, so materials must give their moments in one unit (muB in practice); convert
    with the unit when a material file mixes units."""
    mat = _material_file(run_dir) or {}
    idx = [int(k.split("[")[1].split("]")[0]) for k in mat if k.startswith("material[")]
    n = max(idx + [int(float(mat["material:num-materials"][0])) if "material:num-materials" in mat else 0])
    mu = np.full(n, 1.72)
    for k, (v, _) in mat.items():
        if k.startswith("material[") and k.endswith(":atomic-spin-moment"):
            mu[int(k.split("[")[1].split("]")[0]) - 1] = float(v)
    return mu


def grain_material_weights(run_dir, n_grains, n_materials):
    """float64 [grains, materials]: number of atoms of each material in each grain (grain IDs 0 .. n_grains - 1, as
    VAMPIRE numbers its statistics), from the coordinate files; None without grain IDs in them."""
    W = np.zeros(n_grains * n_materials)
    for f in vp.coord_files(run_dir):
        for t, _, g in vp.coord_chunks(f):
            if g is None:
                return None
            ok = (g >= 0) & (g < n_grains) & (t >= 0) & (t < n_materials)
            W += np.bincount(g[ok] * n_materials + t[ok], minlength=W.size)
    return W.reshape(n_grains, n_materials)


TOL = 1e-3         # coordinates closer than 2 TOL (A) count as equal


def axis_stats(xyz, stats=None):
    """Add atoms to the extent of a run's lattice, which Grid needs: distinct x and z values and the z range."""
    ux, uz = np.unique(np.round(xyz[:, 0] / TOL) * TOL), np.unique(np.round(xyz[:, 2] / TOL) * TOL)
    if stats is None:
        return dict(ux=ux, uz=uz, z0=float(xyz[:, 2].min()), z1=float(xyz[:, 2].max()))
    return dict(ux=np.union1d(stats["ux"], ux), uz=np.union1d(stats["uz"], uz),
                z0=min(stats["z0"], float(xyz[:, 2].min())), z1=max(stats["z1"], float(xyz[:, 2].max())))


def _pitch(u):
    """Smallest spacing between distinct coordinate values (A)."""
    d = np.diff(u)
    d = d[d > 2 * TOL]
    return float(d.min()) if len(d) else 1.0


TOP_MAX = 4e6      # top-down pixels per snapshot before the column map is coarsened
LAYER_MAX = 2.5e6  # per-layer cells per snapshot before the layer grid is coarsened


class Grid:
    """Pixel grids on the atomic in-plane pitch p (smallest spacing between atom x coordinates):
    top-down columns of tf x tf sites (tf = 1, i.e. single atom columns, unless that exceeds TOP_MAX pixels) and a
    per-layer grid of lf x lf sites per atomic layer (lf = 2 by default: one site per layer can be empty in
    non-cubic lattices, 2 x 2 sites never are inside a grain; larger when LAYER_MAX would be exceeded)."""

    def __init__(self, Lx_nm, Ly_nm, stats, layer_factor=None, top_max=TOP_MAX, layer_max=LAYER_MAX):
        self.p = _pitch(stats["ux"])                              # A
        self.pz = _pitch(stats["uz"])
        self.z0 = stats["z0"]
        self.nx0 = int(round(Lx_nm * 10 / self.p))
        self.ny0 = int(round(Ly_nm * 10 / self.p))
        self.nz = int(round((stats["z1"] - self.z0) / self.pz)) + 1
        self.tf = max(1, math.ceil(math.sqrt(self.nx0 * self.ny0 / top_max)))
        self.lf = layer_factor or max(2, math.ceil(math.sqrt(self.nx0 * self.ny0 * self.nz / layer_max)))
        self.nx, self.ny = -(-self.nx0 // self.tf), -(-self.ny0 // self.tf)
        self.vx, self.vy = -(-self.nx0 // self.lf), -(-self.ny0 // self.lf)

    def indices(self, xyz):
        ix = np.rint(xyz[:, 0] / self.p).astype(np.int64) % self.nx0
        iy = np.rint(xyz[:, 1] / self.p).astype(np.int64) % self.ny0
        iz = np.clip(np.rint((xyz[:, 2] - self.z0) / self.pz).astype(np.int64), 0, self.nz - 1)
        return (iy // self.tf) * self.nx + ix // self.tf, (iz * self.vy + iy // self.lf) * self.vx + ix // self.lf

    def info(self):
        return dict(pitch_nm=self.p * self.tf / 10, layer_pitch_nm=self.p * self.lf / 10, atom_pitch_nm=self.p / 10,
                    pitch_z_nm=self.pz / 10, z0_nm=self.z0 / 10, nx=self.nx, ny=self.ny, nz=self.nz, vx=self.vx,
                    vy=self.vy)


# snapshot grid encodings (--precision): bits -> (file tag, dtype, scale; None = stored as float32)
ENCODINGS = {8: ("i8", np.int8, 127), 16: ("i16", np.int16, 32767), 32: ("f32", np.float32, None)}


def _quantise(sums, count, bits=8):
    """Mean spin components (the average of the atoms' unit spins, so shorter than 1 when they disagree): int8 x 1/127
    (-128 where a pixel has no atoms), int16 x 1/32767 (-32768) or float32 (NaN)."""
    _, dtype, sc = ENCODINGS[bits]
    with np.errstate(invalid="ignore", divide="ignore"):
        if sc is None:
            return np.where(count > 0, sums / count, np.nan).astype(np.float32)
        q = np.rint(sc * sums / count)
    return np.where(count > 0, np.clip(q, -sc, sc), -sc - 1).astype(dtype)


def _decode(q, bits=8):
    sc = ENCODINGS[bits][2]
    return q.astype(np.float64) if sc is None else q / sc


def _write_gz(path, arr):
    with gzip.open(path, "wb", compresslevel=6) as f:
        f.write(np.ascontiguousarray(arr).tobytes())


# ------------------------------------------------------------------------------------------------ snapshots
_W = {}   # per-worker state, set by _init_worker


def _init_worker(state):
    """Worker set-up (works with spawn, so on every platform): the per-atom bin indices stay in files mapped read-only,
    so all workers share one copy in the page cache instead of each holding its own."""
    _W.update(state)
    _W["bins"] = [[tuple(np.load(os.path.join(state["work"], f"{prefix}{k}.{n}.npy"), mmap_mode="r") for n in BIN_ARRAYS)
                   for k in range(n_files)] for prefix, n_files in state["layouts"]]   # one set per atom layout
    _W["ct"], _W["cv"] = (np.load(os.path.join(state["work"], f"{n}.npy")) for n in ("ct", "cv"))


BIN_ARRAYS = ("mask", "kt", "kv", "gi")


def _bin_snapshot(job):
    try:
        return _bin_snapshot_checked(job)
    except (IOError, ValueError) as err:          # truncated copy, missing file
        return job[0], None, None, str(err)


def _new_sums():
    g, nG, K = _W["grid"], _W["n_grains"], _W.get("K", 1)
    return (np.zeros((3, g.ny * g.nx * K)), np.zeros((3, g.nz * g.vy * g.vx)) if _W["volume"] else None,
            np.zeros((3, (nG + 1) * K)))   # per component: bins 0 .. nG - 1 its grains, bin nG atoms of no listed grain


def _add_spins(sums, s, kt, kv, gi):
    """Add spins of magnetic atoms to the column, volume and grain sums."""
    top, vol, gs = sums
    for c in range(3):
        top[c] += np.bincount(kt, s[:, c], minlength=top.shape[1])
        gs[c] += np.bincount(gi, s[:, c], minlength=gs.shape[1])
        if vol is not None:
            vol[c] += np.bincount(kv, s[:, c], minlength=vol.shape[1])


def _bin_snapshot_checked(job):
    idx, files, out_dir, lay = job
    sums = _new_sums()
    for f, (mask, kt, kv, gi) in zip(files, _W["bins"][lay]):
        a, m = 0, 0                                # atoms and magnetic atoms done in this file
        for s in vp.spin_chunks(f):
            sel = np.asarray(mask[a:a + len(s)])
            if len(sel) != len(s):
                raise IOError(f"{f}: more spins than the {len(mask)} atoms of its coordinate file")
            s, c = s[sel], int(sel.sum())
            _add_spins(sums, s, kt[m:m + c], kv[m:m + c], gi[m:m + c])
            a, m = a + len(sel), m + c
        if a != len(mask):
            raise IOError(f"{f}: {a} spins, but its coordinate file has {len(mask)} atoms")
    return _write_snapshot(idx, out_dir, *sums)


def _window_series(snaps, out_dir, keep):
    """Results of the snapshots in keep, in order, for a run with window snapshots (hamr:active-window): the
    sums of a complete snapshot are binned in full, and a window snapshot changes them by the binned
    difference of the spins it holds (new minus old), so only the atoms near the head are touched."""
    state, sums, cur = None, None, None
    mask_index = [[np.cumsum(np.asarray(mask)).astype(np.int64) - 1 for mask, *_ in bins] for bins in _W["bins"]]
    for (idx, t, files, window), lay in snaps:
        if window and lay != cur:
            raise IOError(f"snapshot {idx} is a window snapshot, the first of a job with its atoms in another order")
        cur = lay
        if not window:
            state = []
            sums = _new_sums()
            for f, (mask, kt, kv, gi) in zip(files, _W["bins"][lay]):
                s = vp.read_spins(f)
                if len(s) != len(mask):
                    raise IOError(f"{f}: {len(s)} spins, but its coordinate file has {len(mask)} atoms")
                state.append(s)
                _add_spins(sums, s[np.asarray(mask)], kt, kv, gi)
        elif state is None:
            raise IOError(f"snapshot {idx} is a window snapshot with no complete snapshot before it")
        else:
            top, vol, gs = sums
            nG = _W["n_grains"]
            for s, f, (mask, kt, kv, gi), midx in zip(state, files, _W["bins"][lay], mask_index[lay]):
                n, pos, new = vp.read_window_spins(f)
                if n != len(mask):
                    raise IOError(f"{f}: {n} atoms, but its coordinate file has {len(mask)}")
                d, sel = new - s[pos], np.asarray(mask[pos])
                k = midx[pos[sel]]
                for c in range(3):
                    top[c] += np.bincount(kt[k], d[sel, c], minlength=top.shape[1])
                    gs[c] += np.bincount(gi[k], d[sel, c], minlength=gs.shape[1])
                    if vol is not None:
                        vol[c] += np.bincount(kv[k], d[sel, c], minlength=vol.shape[1])
                s[pos] = new
        if idx in keep:
            yield _write_snapshot(idx, out_dir, *sums)


def _write_snapshot(idx, out_dir, top, vol, gs):
    g = _W["grid"]
    bits = _W["bits"]
    tag = ENCODINGS[bits][0]
    qt = _quantise(top, _W["ct"], bits)
    n = g.ny * g.nx                                # columns of the recording layer's atoms, then of each other component's
    for k, kind in enumerate(_W.get("dirs", ["top"])):
        _write_gz(os.path.join(out_dir, kind, f"{idx:08d}.{tag}.gz"), qt[:, k * n:(k + 1) * n].reshape(3, g.ny, g.nx))
    if vol is not None:
        _write_gz(os.path.join(out_dir, "vol", f"{idx:08d}.{tag}.gz"),
                  _quantise(vol, _W["cv"], bits).reshape(3, g.nz, g.vy, g.vx))
    m = np.sqrt((top[:, :n] ** 2).sum(0)) / np.maximum(_W["ct"][:n], 1)
    # largest rounding error of the stored columns against the full-precision means (checks the int8 encoding)
    with np.errstate(invalid="ignore", divide="ignore"):
        q_err = np.nanmax(np.abs(_decode(qt[:, _W["ct"] > 0], bits) - top[:, _W["ct"] > 0] / _W["ct"][_W["ct"] > 0]))
    return idx, m.astype(np.float32), gs, float(q_err)


def available_memory():
    """Bytes this job may still use: free memory, or what is left of its cgroup (Slurm) limit if that is lower."""
    best = None
    try:
        with open("/proc/meminfo") as f:
            best = int(re.search(r"MemAvailable:\s*(\d+)", f.read()).group(1)) * 1024
    except (OSError, AttributeError):
        try:
            best = os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
        except (ValueError, OSError, AttributeError):
            pass
    slurm = os.environ.get("SLURM_MEM_PER_NODE") or (os.environ.get("SLURM_MEM_PER_CPU") and
                                                     int(os.environ["SLURM_MEM_PER_CPU"]) * _cpus())
    if slurm:                                      # MB; a tenth is left for the main process
        best = 0.9 * int(slurm) * 1e6 if best is None else min(best, 0.9 * int(slurm) * 1e6)
    try:
        with open("/sys/fs/cgroup/memory.max") as f, open("/sys/fs/cgroup/memory.current") as g:
            limit = f.read().strip()
            if limit != "max":
                left = int(limit) - int(g.read())
                best = left if best is None else min(best, left)
    except (OSError, ValueError):
        pass
    return best


def _cpus():
    try:
        return len(os.sched_getaffinity(0))        # the CPUs of this job, not of the node (Linux only)
    except AttributeError:
        return os.cpu_count() or 2


def worker_memory(grid, max_atoms_per_file, volume, bits=8, n_components=1):
    """Peak bytes of one snapshot worker: a piece of a spin file (twice during the mask copy), the sums and quantised grids."""
    atoms = min(max_atoms_per_file, vp.CHUNK_ATOMS)
    cells = grid.nx * grid.ny * n_components + (grid.nz * grid.vy * grid.vx if volume else 0)
    return 2 * 24 * atoms + cells * (24 + 3 * bits // 8) + 100e6


def worker_count(jobs, each, requested=None, mem=None):
    """(workers, why): the -j value, else one per CPU (one left free) as far as the memory budget allows."""
    if requested:
        return requested, "as requested"
    n = min(jobs, max(1, _cpus() - 1))
    budget = mem if mem else available_memory()
    if budget and n * each > budget:
        n = max(1, int(budget // each))
        return n, f"limited by memory: {each / 1e9:.1f} GB each, budget {budget / 1e9:.1f} GB"
    return n, "one per CPU"


def _resume_steps(dirs):
    """Step at which each segment after the first took over (None for the first)."""
    return [None] + [vp.checkpoint_resume_step(d) for d in dirs[1:]]


def run_snapshots(dirs, dt):
    """Snapshots of a run over its segments: each segment's own up to the step the next one resumed from (the later
    job wins where they overlap)."""
    res, stops = [], _resume_steps(dirs)[1:] + [None]
    for d, stop in zip(dirs, stops):
        res += [s for s in vp.snapshots(d) if stop is None or s[1] / dt <= stop + 0.5]
    idx = [s[0] for s in res]
    if len(set(idx)) != len(idx):
        raise SystemExit(f"{dirs}: snapshot numbers repeat across the jobs of this run")
    return res


def _join_rows(parts, times, dirs, dt):
    """Rows of each segment's table up to the step the next segment resumed from, concatenated."""
    stops = _resume_steps(dirs)[1:] + [None]
    keep = [a if stop is None or t is None else a[t / dt <= stop + 0.5] for a, t, stop in zip(parts, times, stops)]
    return np.concatenate(keep) if len(keep) > 1 else keep[0]


def _index_type(n):
    return np.int32 if n < 2 ** 31 else np.int64


def _merge_counts(keys, counts, new):
    """Add the keys in new to sorted unique keys with counts."""
    k, c = np.unique(new, return_counts=True)
    if keys is None:
        return k, c
    merged, inv = np.unique(np.concatenate([keys, k]), return_inverse=True)
    return merged, np.bincount(inv, np.concatenate([counts, c]), minlength=len(merged)).astype(np.int64)


def _bin_files(cfiles, work, prefix, grid, magnetic, gindex, have_ids, nG, n_atoms, n_magnetic, comp, K):
    """Write work/<prefix><k>.<mask|kt|kv|gi>.npy for each coordinate file k (raw arrays after a header, for np.load's
    mmap) and yield (xyz, mask, kt, kv, gk, c, magnetic atoms' types) per piece read, for the caller's sums (c: the magnetic atoms'
    component). Atoms of component c > 0 count in the layer cells, but in columns of their own (kt + c ny nx);
    gk = c (nG + 1) + grain index (nG: no listed grain), as in the gi files, so the snapshot sums hold each component
    of each grain apart (the recording layer's bins are the grains')."""
    n_top = grid.ny * grid.nx
    tt, tv = _index_type(K * n_top), _index_type(grid.nz * grid.vy * grid.vx)
    for k, f in enumerate(cfiles):
        out = {}
        for n, dtype, count in (("mask", bool, n_atoms[k]), ("kt", tt, n_magnetic[k]), ("kv", tv, n_magnetic[k]),
                                ("gi", np.int32, n_magnetic[k])):
            out[n] = open(os.path.join(work, f"{prefix}{k}.{n}.npy"), "wb")
            np.lib.format.write_array_header_1_0(out[n], dict(descr=np.lib.format.dtype_to_descr(np.dtype(dtype)),
                                                              fortran_order=False, shape=(count,)))
        for t, xyz, g in vp.coord_chunks(f):
            mask = magnetic(t)
            kt, kv = grid.indices(xyz[mask])
            gi = gindex[np.clip(g[mask], 0, len(gindex) - 1)] if have_ids else np.full(mask.sum(), nG)
            c = comp(t[mask]).astype(np.int64)
            kt, gk = kt + c * n_top, c * (nG + 1) + gi
            for n, a in (("mask", mask), ("kt", kt.astype(tt)), ("kv", kv.astype(tv)), ("gi", gk.astype(np.int32))):
                a.tofile(out[n])
            yield xyz, mask, kt, kv, gk, c, t[mask]
        for fh in out.values():
            fh.close()


def _grain_lookup(entry):
    """(is-magnetic test for atom types, grain ID -> grain index with nG for other IDs, atom type -> component) of a run."""
    mtypes, ids = entry["magnetic_types"], entry["grains"]["id"]
    gindex = np.full(max(ids, default=-1) + 2, len(ids), np.int64)
    gindex[ids] = np.arange(len(ids))
    lut = component_of(entry)
    return ((lambda t: np.ones(len(t), bool)) if mtypes is None else (lambda t: np.isin(t, mtypes)), gindex,
            lambda t: lut[np.clip(t, 0, len(lut) - 1)])


def _n_components(entry):
    return max(1, len(entry.get("components") or []))


def _n_top(grid, entry):
    """Column bins: the recording layer's atoms' columns, then each other component's."""
    return grid.ny * grid.nx * _n_components(entry)


def _segment_layout(cfiles, entry, work, prefix, grid, have_ids):
    """Bins of a later job of a run, from its own coordinate files: a job continued on another number of processes
    or with another file layout lists the atoms in another order. Its atoms must fill the pixels exactly as the
    first job's did (the same system), else the reduce stops."""
    magnetic, gindex, comp = _grain_lookup(entry)
    n_atoms, n_magnetic = [], []
    for f in cfiles:
        n, nm = 0, 0
        for t, _, _ in vp.coord_chunks(f):
            n, nm = n + len(t), nm + int(magnetic(t).sum())
        n_atoms.append(n)
        n_magnetic.append(nm)
    ct = np.zeros(_n_top(grid, entry))
    for _, _, kt, _, _, _, _ in _bin_files(cfiles, work, prefix, grid, magnetic, gindex, have_ids, len(entry["grains"]["id"]),
                                        n_atoms, n_magnetic, comp, _n_components(entry)):
        ct += np.bincount(kt, minlength=ct.size)
    if not np.array_equal(ct, np.load(os.path.join(work, "ct.npy"))):
        raise SystemExit(f"{os.path.dirname(cfiles[0])}: its atoms differ from those of the job it continues")
    return max(n_atoms)


def _coordinate_pass(cfiles, entry, out_dir, work, opts, layer_factor):
    """Read the coordinate files a piece at a time: lattice extent, then per-atom bin indices (written to work/, one
    set per data file), atom counts per pixel, grain map, grain centres. Returns what the snapshot pass needs."""
    Lx, Ly = entry["size_nm"][:2]
    nG = len(entry["grains"]["id"])
    if nG > 32768:                                        # grain_map.i16 holds grain indices 0..32767 (-1: none)
        raise SystemExit(f"{nG} grains: hamrvis can map at most 32768 (its grain map stores 16-bit grain indices)")
    magnetic, gindex, comp = _grain_lookup(entry)
    K = _n_components(entry)
    log(f"  reading {len(cfiles)} coordinate files")
    stats, have_ids, atoms_per_file, magnetic_per_file = None, True, [], []
    for f in cfiles:
        n, nm = 0, 0
        for t, xyz, g in vp.coord_chunks(f):
            n += len(t)
            have_ids = have_ids and g is not None
            m = xyz[magnetic(t)]
            nm += len(m)
            if len(m):
                stats = axis_stats(m, stats)
        atoms_per_file.append(n)
        magnetic_per_file.append(nm)
    if stats is None:
        raise SystemExit(f"{cfiles[0]}: no magnetic atoms in the coordinate files")
    grid = Grid(Lx, Ly, stats, layer_factor, opts.get("top_max", TOP_MAX), opts.get("layer_max", LAYER_MAX))
    if not have_ids:
        msg = ("the coordinate files hold no grain IDs (older text format): grain shapes stay VAMPIRE's "
               "approximate Voronoi outlines and snapshots are not checked against grain.txt")
        log("  WARNING: " + msg)
        entry["notes"] = entry.get("notes", []) + [msg]
    n_cells = grid.nz * grid.vy * grid.vx
    ct, cv = np.zeros(_n_top(grid, entry)), np.zeros(n_cells)
    cvk = np.zeros(n_cells * K) if K > 1 else None         # atoms of each component per layer cell
    ka = np.zeros(K * (nG + 1))                             # atoms of each component per grain
    cx, sx, cy, sy, na = (np.zeros(nG + 1) for _ in range(5))
    comp_z = np.array([[np.inf, -np.inf]] * K)
    keys, counts = None, None
    per_type = {}                                           # magnetic atoms of each material
    for xyz, mask, kt, kv, gk, c, t in _bin_files(cfiles, work, "bin", grid, magnetic, gindex, have_ids, nG,
                                                  atoms_per_file, magnetic_per_file, comp, K):
        for v, n in zip(*np.unique(t, return_counts=True)):
            per_type[int(v)] = per_type.get(int(v), 0) + int(n)
        gi = np.where(c > 0, nG, gk)                        # the grains are the recording layer's atoms
        ka += np.bincount(gk, minlength=ka.size)
        ct += np.bincount(kt, minlength=ct.size)
        cv += np.bincount(kv, minlength=cv.size)
        if K > 1:
            z = xyz[mask, 2]
            for k in np.unique(c):
                comp_z[k] = [min(comp_z[k, 0], float(z[c == k].min())), max(comp_z[k, 1], float(z[c == k].max()))]
            cvk += np.bincount(kv * K + c, minlength=cvk.size)
        ax, ay = 2 * np.pi * xyz[mask, 0] / (Lx * 10), 2 * np.pi * xyz[mask, 1] / (Ly * 10)
        for acc, v in ((cx, np.cos(ax)), (sx, np.sin(ax)), (cy, np.cos(ay)), (sy, np.sin(ay)), (na, 1.0)):
            acc += np.bincount(gi, np.broadcast_to(v, gi.shape), minlength=nG + 1)
        if have_ids and nG:
            keys, counts = _merge_counts(keys, counts, kt[c == 0].astype(np.int64) * (nG + 1) + gi[c == 0])   # (column, grain)
    entry["atoms_source"] = dict(coordinate_files=len(cfiles), bytes=sum(os.path.getsize(f) for f in cfiles))
    if K > 1:
        n_top = grid.ny * grid.nx
        for k, (c, z) in enumerate(zip(entry["components"], comp_z)):
            layers = [int(np.clip(np.rint((v - grid.z0) / grid.pz), 0, grid.nz - 1)) for v in z] if z[1] >= z[0] else None
            col = ct[k * n_top:(k + 1) * n_top]
            c.update(atoms=int(col.sum()), columns=int((col > 0).sum()), layers=layers,
                     z_nm=[round(float(v) / 10, 4) for v in z] if layers else None,
                     material_atoms=[per_type.get(t, 0) for t in c["types"]])
            log(f"  component {c['name']} (materials {', '.join(c['materials'])}): {c['atoms']} atoms in layers {layers}"
                + (", binned apart from the recording layer" if k else ", the recording layer"))
        # the component of each layer cell (the one with most atoms there; 255: no magnetic atom)
        cvk = cvk.reshape(n_cells, K)
        np.where(cv > 0, cvk.argmax(1), 255).astype(np.uint8).tofile(os.path.join(out_dir, "vol_material.u8"))
        entry["grains"]["component_atoms"] = ka.reshape(K, nG + 1)[:, :nG].astype(int).tolist()

    # grain map: the grain of the magnetic atoms in each column (columns hold one grain in a columnar film; the
    # majority grain otherwise); -1 = no magnetic atom
    if have_ids and nG:
        col, gr = keys // (nG + 1), keys % (nG + 1)
        order = np.lexsort((-counts, col))                # per column, most atoms first
        col, gr = col[order], gr[order]
        first = np.r_[True, col[1:] != col[:-1]]
        gm = np.full(grid.ny * grid.nx, -1, np.int64)
        gm[col[first]] = np.where(gr[first] == nG, -1, gr[first])
        gm.astype(np.int16).tofile(os.path.join(out_dir, "grain_map.i16"))
        entry["grain_map"] = dict(nx=grid.nx, ny=grid.ny, pitch_nm=grid.p * grid.tf / 10, atom_pitch_nm=grid.p / 10,
                                  mixed_columns=int(len(col) - first.sum()))
    # periodic-aware centres (circular means) and magnetic atom counts replace grain-coordinates.txt values,
    # which include non-magnetic atoms assigned to a grain
    ok = na[:nG] > 0
    if not have_ids:
        ok[:] = False
    gx = (np.arctan2(sx[:nG], cx[:nG]) % (2 * np.pi)) * Lx / (2 * np.pi)
    gy = (np.arctan2(sy[:nG], cy[:nG]) % (2 * np.pi)) * Ly / (2 * np.pi)
    G = entry["grains"]
    G["x"] = np.round(np.where(ok, gx, G["x"]), 3).tolist()
    G["y"] = np.round(np.where(ok, gy, G["y"]), 3).tolist()
    if have_ids:
        G["magnetic_atoms"] = na[:nG].astype(int).tolist()
        G.pop("outline", None)
    np.save(os.path.join(work, "ct.npy"), ct)
    np.save(os.path.join(work, "cv.npy"), cv)
    return dict(grid=grid.__dict__, have_ids=have_ids, ok=ok.tolist(), na=na[:nG].tolist(), max_atoms=max(atoms_per_file))


def _save_json(path, obj):
    with open(path + ".tmp", "w") as f:
        json.dump(obj, f)
    os.replace(path + ".tmp", path)


SAVE_EVERY = 60     # seconds between saves of a run's snapshot progress (for resuming an interrupted reduce)


def _save_progress(path, done, min_m, q_max, checks, bad):
    with open(path + ".tmp", "wb") as f:
        np.savez(f, done=np.array(sorted(done), np.int64), min_m=min_m, q_max=q_max,
                 checks=np.array(checks, np.float64).reshape(-1, 3), bad=np.array(sorted(bad), np.int64))
    os.replace(path + ".tmp", path)


def _until_worker_lost(results):
    """A worker killed from outside, nearly always for lack of memory, stops the reduce with advice, not a traceback."""
    try:
        yield from results
    except BrokenProcessPool:
        raise SystemExit("A snapshot worker was killed, most likely because memory ran out. Run the same command to carry "
                         "on, with fewer workers (-j) or a lower memory budget (--mem).") from None


def _component_moments(run_dir, entry):
    """Atomic moment of each component, to form grain.txt's moment-weighted means from the snapshot sums, or None
    when a component's materials differ in moment (no check then: the sums count atoms, not moments)."""
    mu = material_moments(run_dir)
    comps = entry.get("components") or []
    if len(comps) <= 1:                              # one component: grain.txt's grain magnetisation, as before
        return [1.0]
    out = []
    for c in comps:
        m = {float(mu[t]) for t in c["types"] if t < len(mu)}
        if len(m) != 1:
            return None
        out.append(m.pop())
    return out


def reduce_atoms(dirs, out_dir, entry, series=None, volume=True, every=1, workers=None, layer_factor=None, opts=None,
                 work=None):
    """From the atom coordinates: exact top-down grain map, grain centres; then bin every spin snapshot onto the
    grids and check each snapshot's per-grain mean spin against grain.txt at the same time step. work: folder for
    the per-atom indices and the progress, which an interrupted reduce carries on from."""
    run_dir = dirs[0]                                     # the jobs of a run share its atoms
    cfiles = vp.coord_files(run_dir)
    if not cfiles:
        return
    opts = opts or {}
    state_file = os.path.join(work, "atoms.json")
    if os.path.exists(state_file):
        A = json.load(open(state_file))
        entry.clear()
        entry.update(A["entry"])
        log("  coordinates already read by the interrupted reduce")
    else:
        A = _coordinate_pass(cfiles, entry, out_dir, work, opts, layer_factor)
        A["entry"] = entry
        _save_json(state_file, A)
    grid = Grid.__new__(Grid)
    grid.__dict__.update(A["grid"])
    have_ids, ok, na = A["have_ids"], np.array(A["ok"], bool), np.array(A["na"])
    nG = len(entry["grains"]["id"])
    K = _n_components(entry)
    mu_k = _component_moments(dirs[0], entry)
    na_k = np.array(entry["grains"].get("component_atoms") or [na], np.float64)   # [components, grains]
    ct, cv = np.load(os.path.join(work, "ct.npy")), np.load(os.path.join(work, "cv.npy"))
    if not opts.get("snapshots", True):
        log("  spin snapshots left out (--no-snapshots)")
        return
    snaps = all_snaps = run_snapshots(dirs, entry["dt"])
    if not snaps:
        return
    # one atom layout per job that wrote its own coordinate files (a job continued on another number of processes
    # lists its atoms in another order); a job without them uses the layout before it
    layouts, max_atoms = [("bin", len(cfiles))], A["max_atoms"]
    lay_of = {s[0]: 0 for s in vp.snapshots(dirs[0])}     # snapshot number -> layout; a later job wins, as in run_snapshots
    for k, d in enumerate(dirs[1:], 1):
        cf = vp.coord_files(d)
        if cf:
            done_file = os.path.join(work, f"seg{k}.json")
            if os.path.exists(done_file):
                n_max = json.load(open(done_file))["max_atoms"]
            else:
                log(f"  reading the coordinate files of {os.path.basename(d)}")
                n_max = _segment_layout(cf, entry, work, f"seg{k}-", grid, have_ids)
                _save_json(done_file, dict(max_atoms=n_max))
            layouts.append((f"seg{k}-", len(cf)))
            max_atoms = max(max_atoms, n_max)
        lay_of.update({s[0]: len(layouts) - 1 for s in vp.snapshots(d)})
    snaps = snaps[::every] if snaps[-1] in snaps[::every] else snaps[::every] + [snaps[-1]]
    log(f"  {len(snaps)} snapshots")
    kinds = component_dirs(entry)
    for d in kinds + (["vol"] if volume else []):
        os.makedirs(os.path.join(out_dir, d), exist_ok=True)
    n_top = grid.ny * grid.nx
    for k, kind in enumerate(kinds):                       # top_count.u8, cap_count.u8, cap2_count.u8, ...
        np.minimum(ct[k * n_top:(k + 1) * n_top], 255).astype(np.uint8).tofile(os.path.join(out_dir, f"{kind}_count.u8"))
    np.minimum(cv, 255).astype(np.uint8).tofile(os.path.join(out_dir, "vol_count.u8"))
    bits = opts.get("precision", 8)
    state = dict(grid=grid, volume=volume, n_grains=nG, bits=bits, work=work, layouts=layouts, K=K, dirs=kinds)
    step_of = {i: int(round(t / entry["dt"])) for i, t, _, _ in snaps}
    min_m = np.full(n_top, np.inf, np.float32)
    checks, q_max, t0, bad, done = [], 0.0, time.time(), set(), set()
    progress = os.path.join(work, "progress.npz")
    if os.path.exists(progress):
        with np.load(progress) as z:
            done, bad = set(z["done"].tolist()), set(z["bad"].tolist())
            min_m, q_max, checks = z["min_m"], float(z["q_max"]), [tuple(c) for c in z["checks"].tolist()]
        log(f"  carrying on: {len(done)} of {len(snaps)} snapshots done by the interrupted reduce")
    jobs = [(i, files, out_dir, lay_of[i]) for i, _, files, _ in snaps if i not in done]
    windowed = any(w for *_, w in all_snaps)
    if windowed:
        log("  window snapshots (hamr:active-window): read in order, each updating the previous one" if jobs
            else "  every window snapshot is already done, nothing to read")
        _init_worker(state)
        pool = contextlib.nullcontext()
    else:
        each = worker_memory(grid, max_atoms, volume, bits, K)
        n, why = worker_count(len(jobs) or 1, each, workers, opts.get("mem"))
        log(f"  {n} snapshot workers ({why})")
        pool = ProcessPoolExecutor(n, multiprocessing.get_context("spawn"), _init_worker, (state,))
    saved = time.time()
    with pool as P:
        if windowed and not jobs:
            # a window series is a delta chain it cannot skip ahead in, so a run interrupted after its last snapshot
            # would re-read every file to write nothing: the saved progress already holds everything the loop would add
            results = iter(())
        elif windowed:
            results = _window_series([(sn, lay_of[sn[0]]) for sn in all_snaps], out_dir, {j[0] for j in jobs})
        else:
            results = (f.result() for f in as_completed([P.submit(_bin_snapshot, j) for j in jobs]))
        for n, (idx, m, gs, q_err) in enumerate(_until_worker_lost(results), 1):
            if m is None:
                log(f"  WARNING: snapshot {idx} skipped: {q_err}")
                bad.add(idx)
                done.add(idx)
                continue
            done.add(idx)
            np.minimum(min_m, m, out=min_m)
            q_max = max(q_max, q_err)
            if series is not None and have_ids and mu_k is not None:
                # per-grain means against grain.txt at the same step (they agree exactly then), else one step
                # earlier: VAMPIRE writes snapshot k at step k * rate + 1, one step after the grain row of that output
                for lag in (0, 1):
                    d = _grain_check(gs, series, step_of[idx] - lag, nG, K, na_k, mu_k, ok)
                    if d is not None:
                        checks.append((idx, lag, d))
                        break
            if n % max(1, len(jobs) // 20) == 0 or n == len(jobs):
                el = time.time() - t0
                log(f"  snapshot {n}/{len(jobs)} ({el:.0f} s, ~{el / n * (len(jobs) - n):.0f} s left)")
            if time.time() - saved > SAVE_EVERY:
                _save_progress(progress, done, min_m, q_max, checks, bad)
                saved = time.time()
    _W.clear()
    min_m[ct[:n_top] == 0] = 0
    np.rint(np.clip(min_m, 0, 1) * 255).astype(np.uint8).tofile(os.path.join(out_dir, "min_m.u8"))
    entry["snapshots"] = dict(grid=grid.info(), volume=volume, skipped=sorted(bad),
                              frames=[dict(index=i, time=t) for i, t, *_ in snaps if i not in bad])
    if bits != 8:
        entry["snapshots"]["dtype"] = ENCODINGS[bits][0]
    if K > 1:
        entry["snapshots"]["components"] = kinds
    same = [c[2] for c in checks if c[1] == 0]
    prev = [c[2] for c in checks if c[1] == 1]
    entry["checks"] = dict(column_rounding_max=q_max,
                           grain_txt_same_step=dict(n=len(same), max_diff=max(same, default=None)),
                           grain_txt_one_step_earlier=dict(n=len(prev), max_diff=max(prev, default=None),
                                                           median_diff=float(np.median(prev)) if prev else None))
    log(f"  checks: stored columns within {q_max:.4f} of the exact column means; per-grain means vs grain.txt: "
        f"{len(same)} snapshots at the same step (max diff {max(same, default=0):.1e}), {len(prev)} one step "
        f"earlier (max {max(prev, default=0):.1e}, median {np.median(prev) if prev else 0:.1e}: one step of motion)")


def _grain_check(gs, series, step, nG, K, na_k, mu_k, ok):
    """Largest difference between the snapshot's per-grain means and grain.txt's frame at step (None without that
    frame): each component's own series when there is one for each (grain:material-magnetisation), else VAMPIRE's
    grain:magnetisation, the moment-weighted mean over the grain's components."""
    if series["frames"].get(step) is None:
        return None
    sums = gs[:, :K * (nG + 1)].reshape(3, K, nG + 1)[:, :, :nG]         # [3, components, grains]
    worst = 0.0
    if series.get("comps") is not None:                                  # each component alone
        for k, frames in enumerate([series["frames"]] + [c["frames"] for c in series["comps"]]):
            f = frames[step]
            sel = (na_k[k] > 0) & (ok if k == 0 else True)
            mine = (sums[:, k] / np.maximum(na_k[k], 1)).T
            if sel.any():
                worst = max(worst, float(np.abs(mine - f[:, :3] * f[:, 3:4])[sel].max()))
        return worst
    f = series["frames"][step]
    w = np.array(mu_k)[:, None]
    mine = ((sums * w[None]).sum(1) / np.maximum((na_k * w).sum(0), 1e-30)).T
    return float(np.abs(mine - f[:, :3] * f[:, 3:4])[ok].max())


# ------------------------------------------------------------------------------------------------ tables
def reduce_tables(dirs, out_dir, entry, opts=None, check_steps=frozenset()):
    """'output' and grain.txt of a run (its segments joined), grain list and outlines. Returns (grain.txt leading columns,
    {frames: float32 frames at check_steps}), or (None, None) without a grain series."""
    run_dir, dt = dirs[0], entry["dt"]
    parts = [vp.read_output(d) for d in dirs]
    cols = parts[0][0]
    if any(c != cols for c, _ in parts):
        raise SystemExit(f"{dirs}: the jobs of this run have different output columns")
    ti = cols.index("Real_time") if "Real_time" in cols else None
    out = _join_rows([o for _, o in parts], [None if ti is None else o[:, ti] for _, o in parts], dirs, dt)
    out.astype(np.float64).tofile(os.path.join(out_dir, "output.f64"))   # float32 loses steps beyond 2^24
    entry["output"] = dict(columns=cols, rows=len(out), dtype="f64")
    if not os.path.exists(os.path.join(run_dir, "grain-coordinates.txt")):
        # VAMPIRE writes it only for more than one grain: a continuous film (its grain.txt, if any, holds the
        # whole film, which the output table has already)
        log("  no grain-coordinates.txt (continuous film or not granular): no grain views")
        entry["grains"] = dict(id=[], x=[], y=[], atoms=[], outline=[])
        entry["notes"] = entry.get("notes", []) + ["no grain-coordinates.txt: VAMPIRE writes it only for granular "
                                                   "systems, so this run has atom views only"]
        return None, None
    gc = vp.read_grain_coordinates(run_dir)
    mat = _material_file(run_dir) or {}
    outlines = vp.grain_outlines(gc, vp.read_grain_shapes(run_dir), continuous=bool(_material_flag(mat, "continuous")))
    entry["grains"] = dict(
        id=gc[:, 0].astype(int).tolist(), x=np.round(gc[:, 1], 3).tolist(), y=np.round(gc[:, 2], 3).tolist(),
        atoms=gc[:, 3].astype(int).tolist(),
        outline=[None if o is None else np.round(o, 3).tolist() for o in outlines])
    if not all(os.path.exists(vp.grain_path(d)) for d in dirs):
        return None, None
    log("  parsing grain.txt")
    opts = opts or {}
    try:
        return _stream_grains(dirs, out_dir, entry, len(gc), dt, opts, check_steps)
    except ValueError as err:
        for f in os.listdir(out_dir):                   # grains.i16.tmp and each component's series
            if f.startswith("grains") and f.endswith(".tmp"):
                with contextlib.suppress(OSError):
                    os.remove(os.path.join(out_dir, f))
        log(f"  WARNING: grain.txt not used, so no grain magnetisation views: {err}")
        entry["notes"] = entry.get("notes", []) + [f"grain.txt not used: {err}"]
        return None, None


def open_grain_series(run_dir, entry, name=None):
    """(series, scale): a run's stored grain series memory-mapped, [frames, grains, 4] of (unit m_x, m_y, m_z, |m|),
    times scale for the values (grains.i16, or grains.f32 with --grain-precision 32; name: a component's own series,
    e.g. grains_cap.i16)."""
    info, n_grains = entry["grain_series"], len(entry["grains"]["id"])
    f32 = info.get("dtype") == "f32"
    series = np.memmap(os.path.join(run_dir, name or ("grains.f32" if f32 else "grains.i16")),
                       np.float32 if f32 else np.int16, "r", shape=(info["frames"], n_grains, 4))
    return series, (1.0 if f32 else 1 / 32767)


def _frame_blocks(f0, f1, n_grains):
    """[a, b) blocks of frames f0..f1 (inclusive), about 16 MB of float32 series each."""
    step = max(1, (1 << 22) // max(4 * n_grains, 1))
    for a in range(f0, f1 + 1, step):
        yield a, min(a + step, f1 + 1)


def _mz_m(series, scale, a, b):
    """(m_z |m|, |m|), float32 [b - a, grains], of frames a..b-1."""
    v = np.asarray(series[a:b], np.float32) * np.float32(scale)
    return v[..., 2] * v[..., 3], v[..., 3]


def hot_windows(h, gx, gy, steps, f0, f1):
    """(peak, first, last) per grain over frames f0..f1: the highest laser temperature at the grain centre, and the
    first and last frame at which it is at least Tmin + HOT x (peak - Tmin) - the grain's hot window."""
    peak = np.full(len(gx), -np.inf)
    for a, b in _frame_blocks(f0, f1, len(gx)):
        np.maximum(peak, h.temperature(gx[None, :], gy[None, :], steps[a:b, None]).max(0), out=peak)
    level = h.Tmin + HOT * (peak - h.Tmin)
    first, last = np.full(len(gx), -1, np.int64), np.full(len(gx), -1, np.int64)
    for a, b in _frame_blocks(f0, f1, len(gx)):
        hot = h.temperature(gx[None, :], gy[None, :], steps[a:b, None]) >= level
        rows = np.arange(a, b)[:, None]
        anyhot = hot.any(0)
        first = np.where((first < 0) & anyhot, (np.where(hot, rows, b)).min(0), first)
        last = np.where(anyhot, np.where(hot, rows, -1).max(0), last)
    return peak, first, last


def grain_window_stats(series, scale, f0, f1, first, last):
    """(final m_z|m|, highest |m|, lowest |m| in the hot window, the frame of that lowest |m|) per grain over frames
    f0..f1: the final value is that of frame f1; the hot window of each grain is first..last (hot_windows)."""
    n = series.shape[1]
    hi = np.zeros(n, np.float32)
    lo = np.full(n, np.inf, np.float32)
    lo_frame = np.maximum(first, f0)
    for a, b in _frame_blocks(f0, f1, n):
        _, ml = _mz_m(series, scale, a, b)
        np.maximum(hi, ml.max(0), out=hi)
        rows = np.arange(a, b)[:, None]
        inside = np.where((rows >= first) & (rows <= last), ml, np.inf)
        j = inside.argmin(0)
        better = inside[j, np.arange(n)] < lo
        lo = np.where(better, inside[j, np.arange(n)], lo)
        lo_frame = np.where(better, a + j, lo_frame)
    final = _mz_m(series, scale, f1, f1 + 1)[0][0]
    return final, hi, lo, lo_frame


def last_uncommitted(series, scale, f0, f1, start, final, level):
    """Per grain, the last frame in max(start, f0)..f1 with m_z|m| in the final direction below level (the grain has
    not yet settled into the direction it ends in), or -1 when there is none. A final m_z of exactly 0 has no
    direction: its last frame is f1."""
    n = series.shape[1]
    sgn = np.sign(final).astype(np.float32)
    out = np.full(n, -1, np.int64)
    for a, b in _frame_blocks(f0, f1, n):
        mz, _ = _mz_m(series, scale, a, b)
        rows = np.arange(a, b)[:, None]
        below = (mz * sgn < level) & (rows >= start)
        out = np.where(below.any(0), np.where(below, rows, -1).max(0), out)
    return np.where(final == 0, f1, out)


def auto_thresholds(low, high, peak, pool, Tmin):
    """The decision and heated |m| levels of a window, from its own grains: the |m| floor the hottest grains of pool
    (peak rise >= AUTO_HOTTEST x the highest in pool) reach in their hot window (the AUTO_FLOOR_Q percentile of
    their lowest |m|) - about 0 for a film erased right through, the order the high-Curie-temperature part keeps
    for one with such a layer - and the cold |m| (median highest |m| of the pool).
    Returns dict(decision, heated, floor, cold, n) or None when nothing in pool was erased far enough to scale from."""
    pool = pool & np.isfinite(low)
    if not pool.any():
        return None
    rise = peak - Tmin
    hottest = pool & (rise >= AUTO_HOTTEST * rise[pool].max())
    floor, cold = float(np.percentile(low[hottest], AUTO_FLOOR_Q)), float(np.median(high[pool]))
    if not cold - floor >= AUTO_MIN_DROP * cold:
        return None
    drop = cold - floor
    return dict(decision=round(floor + AUTO_DECISION * drop, 4), heated=round(floor + AUTO_HEATED * drop, 4),
                floor=round(floor, 4), cold=round(cold, 4), n=int(hottest.sum()))


def grains_alone(block, W):
    """[grains, 4] grain magnetisation (mx, my, mz direction, |m|) of the materials with weight W [grains, materials]
    (their moment in each grain, 0 to leave a material out), from grain:material-magnetisation rows [grains,
    materials, 4], each normalised by its own moment: the moment-weighted sum, as VAMPIRE forms grain:magnetisation."""
    v = (np.nan_to_num(block[..., :3]) * np.nan_to_num(block[..., 3:4]) * W[..., None]).sum(1)
    tot = W.sum(1)
    v /= np.where(tot > 0, tot, 1)[:, None]
    m = np.linalg.norm(v, axis=1)
    return np.column_stack([v / np.where(m > 0, m, 1)[:, None], m])


def _component_weights(dirs, entry, n_grains):
    """(W [components, grains, materials] for grains_alone, each component's moments only; first column of the
    material block in each job's grain.txt), or None when the grain series must keep grain:magnetisation (then the
    grains hold every component's atoms)."""
    mu = material_moments(dirs[0])
    if entry["grains"]["id"] != list(range(n_grains)) or not vp.coord_files(dirs[0]):
        return None
    W = grain_material_weights(dirs[0], n_grains, len(mu))
    if W is None:
        return None
    offs = [vp.material_block(d, n_grains, len(mu)) for d in dirs]
    if None in offs:
        return None
    W = W * mu
    Wk = np.zeros((len(entry["components"]),) + W.shape)
    for k, c in enumerate(entry["components"]):
        Wk[k][:, c["types"]] = W[:, c["types"]]
    return Wk, offs


def _stream_grains(dirs, out_dir, entry, n_grains, dt, opts, check_steps):
    """Write the grain series from the runs' grain.txt, one frame in memory at a time. Returns (lead columns [frames,
    2], {frames at check_steps}), or raises ValueError for an unusable grain.txt. The write analysis reads the
    stored series afterwards (write_analysis)."""
    every = opts.get("grain_every", 1)
    f32 = opts.get("grain_precision", 16) == 32
    name = os.path.join(out_dir, "grains.f32" if f32 else "grains.i16")
    stops = _resume_steps(dirs)[1:] + [None]
    lead, count, held = [], 0, None
    comp = _component_weights(dirs, entry, n_grains) if _n_components(entry) > 1 else None
    kinds = component_dirs(entry) if comp else ["top"]
    names_out = [name] + [os.path.join(out_dir, f"grains_{k}.{'f32' if f32 else 'i16'}") for k in kinds[1:]]
    frames = [{} for _ in kinds]

    def keep(row_lead, ms):
        lead.append(row_lead)
        step = int(np.rint(row_lead[0] / dt))
        for m, out, fr in zip(ms, outs, frames):
            # stored from grain.txt's values (float64): quantising a float32 copy could miss the half-step bound
            (m.astype(np.float32) if f32 else np.rint(np.clip(m, -1, 1) * 32767).astype(np.int16)).tofile(out)
            if step in check_steps and step not in fr:
                fr[step] = m.astype(np.float32)                 # the checks work on float32, as before

    with contextlib.ExitStack() as stack:
        outs = [stack.enter_context(open(n + ".tmp", "wb")) for n in names_out]
        for j, (d, stop) in enumerate(zip(dirs, stops)):
            off = comp[1][j] if comp else None
            names, rows = vp.grain_rows(d, n_grains, off + comp[0][0].size * 4 if comp else 0)
            ti, si, ci = (names.index(k) if k in names else None for k in ("time", "step", "temperature"))
            if ti is None and si is None:   # neither grain:real-time nor grain:time-steps: frames every output-rate steps
                if len(dirs) > 1:
                    raise SystemExit(f"{dirs}: grain.txt needs grain:real-time or grain:time-steps to join the jobs")
                rate = vp.Input(d).num("grain:output-rate", 1, "int")
                entry["grain_time_note"] = "grain.txt has no time column: frame times assumed from grain:output-rate"
            for i, v in enumerate(rows):
                t = v[ti] if ti is not None else v[si] * dt if si is not None else (i + 1) * rate * dt
                if stop is not None and t / dt > stop + 0.5:
                    continue
                row_lead = (t, v[ci] if ci is not None else np.nan)
                if comp:
                    block = v[off:off + comp[0][0].size * 4].reshape(*comp[0][0].shape, 4)
                    m = [grains_alone(block, W) for W in comp[0]]
                else:
                    m = [v[len(names):len(names) + 4 * n_grains].reshape(n_grains, 4)]
                if count % every == 0:      # thinned frames: the last one is kept too (below); the analysis uses the kept frames
                    keep(row_lead, m)
                    held = None
                else:
                    held = (row_lead, m)
                count += 1
        if held:
            keep(*held)
    for n in names_out:
        os.replace(n + ".tmp", n)
    lead = np.array(lead, np.float64).reshape(-1, 2)
    lead.tofile(os.path.join(out_dir, "grain_lead.f64"))
    entry["grain_series"] = dict(frames=len(lead), lead=["time", "temperature"], columns=names)
    if _n_components(entry) > 1:
        # each component alone (from grain:material-magnetisation), or VAMPIRE's grain:magnetisation of all of them
        entry["grain_series"]["components"] = "apart" if comp else "together"
        if comp:
            for c, n in zip(entry["components"][1:], names_out[1:]):
                c["series"] = os.path.basename(n)
            # each component's moment in each grain (atoms x moment): the whole grain is their moment-weighted mean
            entry["grains"]["component_moments"] = [[float(f"{v:.6g}") for v in W.sum(1)] for W in comp[0]]
        else:
            entry["notes"] = entry.get("notes", []) + [
                f"the grain magnetisation of grain.txt holds every component of each grain ({', '.join(c['name'] for c in entry['components'])}); "
                "with grain:material-magnetisation in the input (and coordinate files) each is shown alone, with its own analysis"]
    if f32:
        entry["grain_series"]["dtype"] = "f32"
    if every > 1:
        entry["grain_series"]["every"] = every
    if len(lead) * n_grains * 8 * (2 if f32 else 1) > GRAIN_WHOLE_MAX:
        for k, n in enumerate(names_out):
            write_grain_overview(n, out_dir, entry, n_grains, f32, "" if k == 0 else "_" + kinds[k])
    return lead, dict(frames=frames[0], comps=[dict(frames=f) for f in frames[1:]] if comp else None)


GRAIN_WHOLE_MAX = 512e6    # above this size (bytes) the viewer reads the grain series in blocks, not all at once
OVERVIEW_BINS = 1024       # time bins of the overview of such a series


def write_grain_overview(name, out_dir, entry, n_grains, f32, suffix=""):
    """grains_overview.i16 [bins, grains, 4]: lowest and highest m_z = mz x |m|, lowest and highest |m| in each time bin of
    a long grain series, x 32767, so the viewer's whole-run views need not read it all and miss no short event."""
    frames = entry["grain_series"]["frames"]
    dtype = np.float32 if f32 else np.int16
    scale = 1.0 if f32 else 1.0 / 32767
    bins = min(OVERVIEW_BINS, frames)
    row_bytes = n_grains * 4 * np.dtype(dtype).itemsize
    with open(os.path.join(out_dir, f"grains_overview{suffix}.i16"), "wb") as f:
        for b in range(bins):
            f0, f1 = b * frames // bins, (b + 1) * frames // bins
            part = np.fromfile(name, dtype, (f1 - f0) * n_grains * 4, offset=f0 * row_bytes).reshape(f1 - f0, n_grains, 4)
            mz, ml = part[:, :, 2] * scale * part[:, :, 3] * scale, part[:, :, 3] * scale
            row = np.stack([mz.min(0), mz.max(0), ml.min(0), ml.max(0)], axis=1)
            np.rint(np.clip(row, -1, 1) * 32767).astype(np.int16).tofile(f)
    entry["grain_series"]["overview"] = dict(bins=bins)
    if suffix:
        return
    log(f"  grain series {frames * row_bytes / 1e9:.1f} GB: the viewer reads it in blocks; overview of {bins} time bins written")


def read_state(read_dir, write_dirs, h):
    """The state of the write that a read-back loaded, or None: the write snapshot whose magnetisation (the direction VAMPIRE
    prints in its .meta file) is the read's first output row, when exactly one is (VAMPIRE's restart sets the time to 0,
    and the checkpoint file the read loaded is not named anywhere). {time, snapshot, track}: track (0-based, by position)
    when the snapshot is the state after a track (hamr:save-track-states writes one there), else None."""
    try:
        cols, out = vp.read_output(read_dir)
        m = out[0, [cols.index(f"s0M_norm_{a}") for a in "xyz"]]
    except (ValueError, OSError, IndexError):
        return None
    hits = []
    for d in write_dirs:
        for idx, t, _, _ in vp.snapshots(d):
            head = vp._meta_files(os.path.join(d, f"spins-{idx:08d}.meta"))[0]
            v = [float(x) for x in head.get("Magnetisation", "").split()[:3]]
            if len(v) == 3 and np.max(np.abs(np.array(v) - m)) <= 5e-6:   # both printed to 6 significant figures
                hits.append((idx, t))
    if len({i for i, _ in hits}) != 1:
        return None
    idx, t = hits[0]
    k = (t / h.dt - h.eq) / h.nt                                    # tracks finished at this step
    track = None
    if 1 <= round(k) <= h.n_tracks and abs(k - round(k)) * h.nt <= max(1000, 1e-5 * t / h.dt):
        track = int(h.order[round(k) - 1])
        t = (h.eq + round(k) * h.nt) * h.dt                         # the exact step; the .meta time is rounded
    return dict(time=t, snapshot=idx, track=track)


def _order_reads(runs):
    """Read-backs of one write with known states, in the order of their states (as written), keeping every other run in place."""
    i = 0
    while i < len(runs):
        j = i
        while j < len(runs) and runs[j].get("state") and runs[j].get("ref") == runs[i].get("ref"):
            j += 1
        if j - i > 1:
            runs[i:j] = sorted(runs[i:j], key=lambda e: e["state"]["time"])
        i = max(j, i + 1)


def reduce_dipole(run_dir, out_dir, entry):
    """Grid dipole-field.txt by cell ID: macrocells are numbered x-major, z fastest, on a grid of
    ceil((L + 0.01 A) / cell size) cells per axis (src/cells/initialize.cpp). Its x, y, z columns are atom centroids, not
    cell centres."""
    d = vp.read_dipole_cells(run_dir)
    inp = vp.Input(run_dir)
    cell = []
    for a in "xyz":   # cells:macro-cell-size sets all three axes, -x/-y/-z one; the last line wins (src/cells)
        keys = [k for k in inp.keys if k in ("cells:macro-cell-size", f"cells:macro-cell-size-{a}")]
        cell.append(inp.num(keys[-1]) if keys else 1.0)                      # nm; VAMPIRE's default is 10 A
    n = [math.ceil((L * 10 + 0.01) / (c * 10)) for L, c in zip(entry["size_nm"], cell)]   # nx, ny, nz, in A
    if n[0] * n[1] * n[2] != len(d) or not np.array_equal(d[:, 0], np.arange(len(d))):
        raise ValueError(f"dipole-field.txt has {len(d)} cells, expected {n[0]} x {n[1]} x {n[2]} in ID order")
    # file order is (x, y, z) with z fastest: reshape to [nx, ny, nz], store as [nz, ny, nx]
    B = d[:, 6:9].reshape(n[0], n[1], n[2], 3).transpose(3, 2, 1, 0).astype(np.float32)
    A = np.minimum(d[:, 1], 65535).reshape(n[0], n[1], n[2]).transpose(2, 1, 0).astype(np.uint16)
    np.ascontiguousarray(B).tofile(os.path.join(out_dir, "dipole.f32"))
    np.ascontiguousarray(A).tofile(os.path.join(out_dir, "dipole_atoms.u16"))
    entry["dipole"] = dict(nx=n[0], ny=n[1], nz=n[2], cell_nm=cell[0])
    if len(set(cell)) > 1:
        entry["dipole"]["cell_nm_xyz"] = cell
    # shortcut: atomistic_dipole_field.txt (per-atom read-back field) is not reduced yet; add it when the
    # cell field's 1 nm resolution is not enough for read-back analysis


# ------------------------------------------------------------------------------------------------ write analysis
def _erf(x):
    """erf to 1.5e-7 (Abramowitz and Stegun 7.1.26), vectorised, so no scipy is needed."""
    sign, x = np.sign(x), np.abs(x)
    t = 1 / (1 + 0.3275911 * x)
    poly = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t
    return sign * (1 - poly * np.exp(-x * x))


def _norm_cdf(x):
    """Standard-normal CDF, so that P = _norm_cdf((T_dec - T_sw) / sigma_sw) needs no scipy (the viewer's normCdf
    uses the same erf)."""
    return 0.5 * (1.0 + _erf(x / math.sqrt(2.0)))


def _fit_switch(t, y, t_lo, t_hi):
    """Least squares (mu, sig) of P(correct) = Phi((t - mu) / sig) on a 2-D grid, deterministic without optimizers:
    mu is the switching temperature (where the curve is at 50 %), sig its width; the fraction of grains that switch
    to the intended polarity rises to 100 % as the freezing temperature is raised."""
    mu = np.arange(np.ceil(t_lo / 2.5) * 2.5, np.floor(t_hi / 2.5) * 2.5 + 1, 2.5)
    sig = np.geomspace(5.0, 300.0, 32)
    best, best_err = None, np.inf
    for m in mu:
        err = ((_norm_cdf((t[None, :] - m) / sig[:, None]) - y[None, :]) ** 2).sum(1)
        i = int(err.argmin())
        if err[i] < best_err:
            best, best_err = (float(m), float(sig[i])), float(err[i])
    return best


TF_SOURCE = "median grain-centre laser temperature at the decision moment of erased, settled on-track grains"
TF_GIVEN = "given on the command line (--freezing-temperature)"


def freezing_of(run):
    """The freezing temperature record {T, kind, n, source} of a run or of one write window's block: the "freezing"
    key, or the keys of bundles of hamrvis 1.1.0 and earlier ("Tc", "Tc_kind", "Tc_n", "Tc_source")."""
    if "freezing" in run:
        return run["freezing"]
    out = dict(T=run.get("Tc"), kind=run.get("Tc_kind"), source=run.get("Tc_source"))   # 1.1.0 and earlier
    if "Tc_n" in run:                                    # 1.1.0 and earlier
        out["n"] = run["Tc_n"]
    return out


def on_track_mask(h, grain_y):
    """Which grains lie within half a track width of the centre of their track: the part of the film the drive aims
    at. h is the head model (vampire.Hamr)."""
    grain_y = np.asarray(grain_y, float)
    tracks = h.track_of(grain_y)
    track_centres = np.array([h.track_centre(int(track)) for track in np.atleast_1d(tracks)]).reshape(grain_y.shape)
    return np.abs(grain_y - track_centres) <= h.TW / 2


def write_windows(model, steps):
    """The run's write windows, in time order: one per contiguous period the head writes one track.

    A window is (track, f0, f1, s0, s1): the track; the first and last of its frames (indices into the frame
    order of `steps`) and the step of those frames. The track comes from the model's laser_tracks (VAMPIRE: the
    marched (steps - eq - 1) // nt; a MARS run: its recorded track column), clipped to the written tracks, and
    frames the model's head is off (approach and clear-and-cool) belong to no window."""
    steps = np.asarray(steps, np.int64)
    if not len(steps):
        return []
    tracks = np.clip(np.asarray(model.laser_tracks(steps), np.int64), 0, int(model.n_tracks) - 1)
    key = np.where(np.asarray(model.head(steps)[2], bool), tracks, -1)
    if not np.any(key >= 0):
        return []
    d = np.nonzero(np.diff(key) != 0)[0]
    starts = np.concatenate(([0], d + 1))
    ends = np.concatenate((d, [len(key) - 1]))
    return [(int(t), int(a), int(b), int(steps[a]), int(steps[b])) for t, a, b in zip(key[starts], starts, ends)
            if t >= 0]


def curved_lag(h, lag, dy):
    """The freeze lag at a distance dy from the track centre, for the freeze lag `lag` on the centre line.

    Off the centre the laser is cooler, so a grain cools through the same temperature nearer the laser: the lag
    follows the isotherm through (-lag, 0), dx^2 / sigma_x^2 + dy^2 / sigma_y^2 = lag^2 / sigma_x^2, i.e.
    sqrt(lag^2 - (sigma_x / sigma_y)^2 dy^2), and is 0 beyond the isotherm's reach (grains there never get that hot
    and freeze nearest the laser). The bit cells curve like it."""
    under_root = lag ** 2 - (h.sigma_x / h.sigma_y) ** 2 * np.asarray(dy, float) ** 2
    return np.sqrt(np.maximum(under_root, 0.0))


def bit_origin(h, track):
    """The film x where bit 0 of the track starts: the lead-in for the VAMPIRE geometry (hamr:lead-in-length, 0 by
    default and in bundles before it), the recorded origin for a MARS run (the hamr dict's bit_x0, MARS's
    storage:padding-x past the system origin). The bit-cell and intended-transition formulae subtract it."""
    o = getattr(h, "bit_x0", None)
    return float(getattr(h, "lead", 0.0) or 0.0) if o is None else float(o[int(track)])


def intended_bit(h, x, y, lag):
    """(track, bit, intended z direction) of a grain at (x, y) for a freeze lag on the track centre.

    Bit b of a track covers bit_origin + b BL - lag(dy) <= x < bit_origin + (b + 1) BL - lag(dy), lag(dy) =
    curved_lag at the grain's distance dy from the track centre, so the cells curve like the T_f isotherm
    (bit_origin, the lead-in or the hamr dict's bit_x0, shifts the whole grid, e.g. a MARS run's storage:padding-x).
    The direction is 0 outside the track's bits or where the head field was off."""
    track = int(h.track_of(y))
    lag_here = float(curved_lag(h, lag, y - h.track_centre(track))) if lag else 0.0
    bit = int(math.floor((x - bit_origin(h, track) + lag_here) / h.BL))
    cell = track * h.bits_per_track + bit                   # index into the per-cell sequence
    polarity = h.sequence[cell] if 0 <= bit < h.bits_per_track and cell < len(h.sequence) else 0
    return track, bit, int(np.sign(polarity * h.field_uz))


NO_WINDOW_LAG_NOTE = ("no freezing temperature between the laser's minimum and maximum (no settled grain decided "
                      "under the laser, or --freezing-temperature outside it): grains are scored with no freeze lag")


def _median(v):
    v = np.asarray(v, np.float64)
    v = v[np.isfinite(v)]
    return round(float(np.median(v)), 3) if len(v) else None


def order_lost(series, scale, f0, until, level):
    """Per grain, the first frame of the stretch of |m| below level that holds frame until (the lowest |m| of its hot
    window): where the grain lost its order on the way to being erased. f0 when |m| was below level from f0 on."""
    n = series.shape[1]
    out = np.full(n, f0 - 1, np.int64)
    for a, b in _frame_blocks(f0, int(np.max(until)), n):
        _, ml = _mz_m(series, scale, a, b)
        rows = np.arange(a, b)[:, None]
        above = (ml >= level) & (rows <= until)
        out = np.where(above.any(0), np.maximum(out, np.where(above, rows, -1).max(0)), out)
    return np.minimum(out + 1, until)


def _window_outcome(h, gx, gy, steps, part, f0, f1, hot, empty, on_track, th, freezing_T=None):
    """Per-grain outcome of one series (the recording layer's or another component's) over write window f0..f1:
    the |m| levels used (given, else set from this series' own grains, auto_thresholds), which grains the laser erased
    (lowest |m| in the hot window below *heated*), the decision frame (the frame after the last one, from the start of
    the hot window on, with m_z|m| in the final direction below *decision*), the laser temperatures at the decision and
    where the grain lost its order, and the freezing temperature (given, or the median T_dec of the erased, settled,
    on-track grains decided under the laser) with its freeze lag."""
    series, scale = part
    peak, hot0, hot1 = hot
    min_decision_T = h.Tmin + 0.05 * (h.Tmax - h.Tmin)
    final, highM, minM, min_frame = grain_window_stats(series, scale, f0, f1, hot0, hot1)
    if empty is None:                                     # without atom counts, |m| = 0 throughout marks them
        empty = highM == 0
    auto = None
    if th["decision"] is None or th["heated"] is None:
        auto = auto_thresholds(minM, highM, peak, on_track & ~empty & (peak > min_decision_T), h.Tmin)
    dec_level = th["decision"] if th["decision"] is not None else auto["decision"] if auto else DECISION
    heat_level = th["heated"] if th["heated"] is not None else auto["heated"] if auto else HEATED
    used = dict(decision=dec_level, heated=heat_level, settled=th["settled"], full_field=th["full_field"], hot=HOT)
    if auto:
        used["auto"] = dict(floor=auto["floor"], cold=auto["cold"], n=auto["n"])
    erased = (minM < heat_level) & (peak > min_decision_T) & ~empty
    last = last_uncommitted(series, scale, f0, f1, hot0, final, dec_level)
    # decided the frame after the last uncommitted one; an erased grain that kept its direction through the hot
    # window (m_z|m| never below the decision level there) decides at its lowest |m|, its most disordered moment
    min_frame = np.clip(min_frame, f0, f1)
    dec = np.where(last >= 0, np.minimum(last + 1, f1), min_frame).astype(np.int64)
    m_dec = np.asarray(series[dec, np.arange(len(gx))], np.float32)[:, 3] * np.float32(scale)
    Tdec = h.temperature(gx, gy, steps[dec])
    lost = order_lost(series, scale, f0, min_frame, heat_level)
    Tlost = np.where(erased, h.temperature(gx, gy, steps[lost]), np.nan)
    population = erased & (np.abs(final) >= th["settled"]) & on_track & (Tdec > min_decision_T)
    if freezing_T is None:
        Td = Tdec[population]
        T_f = float(np.median(Td)) if len(Td) else None
        freezing = dict(T=T_f, kind="inferred", n=int(len(Td)), source=TF_SOURCE)
    else:
        T_f = freezing_T
        freezing = dict(T=T_f, kind="given", source=TF_GIVEN)
    lag = h.freeze_lag(T_f) if T_f and h.Tmin < T_f < h.Tmax else 0.0
    return dict(final=final, minM=minM, peak=peak, erased=erased, dec=dec, m_dec=m_dec, Tdec=Tdec, Tlost=Tlost,
                population=population, freezing=freezing, T_f=T_f, lag=lag, empty=empty, used=used, auto=auto)


def _category(o, i, th):
    if o["empty"][i]:
        return "empty"
    if not o["erased"][i]:
        return "unheated"
    return "undecided" if abs(o["final"][i]) < th["settled"] else None     # None: decided, the field decides the name


def _decision(h, r, o, i, steps, B, gx, gy, th):
    """Category (by the head field then) and circumstances of grain i's decision, into its row r."""
    d = int(o["dec"][i])
    hx, hy, _ = h.head(steps[d])
    bz = float(B[d]) if h.in_field_box(gx[i], gy[i], steps[d]) else 0.0
    bd = float(h.field(steps[d]))
    r["category"] = "zero-field" if bd == 0 else "reversal" if abs(bd) < th["full_field"] * h.Hpeak else "full-field"
    r.update(decision_frame=d, decision_step=int(steps[d]), Bz_dec=round(bz, 3), B_dec=round(bd, 3),
             T_dec=round(float(o["Tdec"][i]), 1), m_dec=round(float(o["m_dec"][i]), 4),
             lag_dec=round(float(hx - gx[i]), 3), dy=round(float(gy[i] - hy), 3))


def _addressed(r):
    """The grain was addressed by the write: a bit of its track asked for a direction."""
    return r["intended"] is not None and r["intended"] != 0


def _summary(rows, o, parallel, delays, h):
    """The numbers of one component that the viewer's analysis table shows."""
    cats = {}
    for r in rows:
        cats[r["category"]] = cats.get(r["category"], 0) + 1
    written = [r for r in rows if _addressed(r) and r["category"] not in ("unheated", "empty")]
    out = dict(categories=cats, freezing=o["freezing"], freeze_lag_nm=o["lag"],
               T_lost_median=_median([r.get("T_lost", np.nan) for r in rows if r["category"] != "empty"]),
               minM_median=_median([r["minM"] for r in rows if r["category"] != "empty"]),
               correct=sum(r["correct"] for r in rows), written=len(written))
    if parallel is not None:
        out["parallel"] = dict(n=int(parallel[0]), of=int(parallel[1]))
    if delays is not None:
        out["delay_ps_median"] = _median(np.array(delays) * h.dt * 1e12)
        out["delay_nm_median"] = _median(np.array(delays) * h.dt * h.v * 1e9)
        out["delay_n"] = len(delays)
    return out


def _component_window(h, comp, k, entry, part, f0, f1, hot, on_track, steps, B, gx, gy, rec, targets, th):
    """Outcome of component k (not the recording layer) in each grain over one write window, from its own series:
    its |m| levels and freezing temperature from its own grains, and the lag that implies (information: the bits are
    those of the recording layer, so the component is scored at the recording layer's lag, in targets), its score,
    where it lost its order, and how it follows its grain's recording layer (same final direction; how many steps
    after the recording layer it decided). rec: the recording layer's rows of this window."""
    na = np.array(entry["grains"]["component_atoms"][k])
    o = _window_outcome(h, gx, gy, steps, part, f0, f1, hot, na == 0, on_track, th)
    rows, par, delays = [], [0, 0], []
    for i, (_, b, want) in enumerate(targets):
        r = dict(bit=b, intended=want, final=round(float(o["final"][i]), 4), minM=round(float(o["minM"][i]), 4))
        if np.isfinite(o["Tlost"][i]):
            r["T_lost"] = round(float(o["Tlost"][i]), 1)
        r["category"] = cat = _category(o, i, o["used"])
        if cat is None:
            _decision(h, r, o, i, steps, B, gx, gy, o["used"])
            if "decision_step" in rec[i]:
                r["delay_steps"] = r["decision_step"] - rec[i]["decision_step"]
                delays.append(r["delay_steps"])
        r["correct"] = bool(r["category"] not in ("unheated", "undecided", "empty") and _addressed(r)
                            and np.sign(o["final"][i]) == want)
        if (cat != "empty" and rec[i]["category"] != "empty" and abs(o["final"][i]) >= th["settled"]
                and abs(rec[i]["final"]) >= th["settled"]):
            r["parallel"] = bool(np.sign(o["final"][i]) == np.sign(rec[i]["final"]))
            par[0] += r["parallel"]
            par[1] += 1
        rows.append(r)
    S = _summary(rows, o, par, delays, h)
    log(f"  {comp['name']}: freezing temperature {o['T_f'] or 0:.0f} K, order lost at {S['T_lost_median'] or 0:.0f} K "
        f"(median), lowest |m| {S['minM_median'] or 0:.3f} (median), parallel to the recording layer in {par[0]} of "
        f"{par[1]} grains, correct {S['correct']} of {S['written']}")
    return dict(analysis=dict(grains=rows, thresholds=o["used"]), summary=S)


def write_analysis(h, entry, lead, run_dir, freezing_T=None, thresholds=None):
    """Per-grain outcome of the write: intended polarity, final state, decision moment and its circumstances; for a
    run of several components, each component's own outcome and summary.

    For a run that writes several tracks (the head sweeps one track after another), the analysis comes out once
    per write window - a window being one period the head writes a single track (a contiguous run of one track
    of the head's laser_tracks, see write_windows). A grain then keeps a decision, a category and a decision
    temperature for every window it was involved in, and T_f, the freeze lag, the categories and the freezing
    distribution are per window, over the grains of the window's track: entry["analysis"] is then a list of one
    block per window (each block's "grains" hold the same fields as before, per window, and its "components" each
    component's rows and summary). A single-window write keeps the entry's single-write shape (run-level "freezing",
    one "analysis" block, each component's "analysis" and "summary" on entry["components"]).

    The grain series are read from run_dir (the stored grains.i16 / grains.f32, and each component's own), a block
    of frames at a time. Each grain is judged over its hot window (laser temperature at its centre >= Tmin + HOT x
    (its peak - Tmin), see hot_windows), so a film that starts disordered (an unequilibrated initial state) is not read
    as erased and decided before the laser arrives (_window_outcome). Both |m| levels are set per window and per
    component from the grains themselves unless given (auto_thresholds)."""
    th = dict(THRESHOLDS, **(thresholds or {}))
    g = entry["grains"]
    gx, gy = np.array(g["x"]), np.array(g["y"])
    steps = np.rint(lead[:, 0] / h.dt).astype(np.int64)
    B = h.field(steps) * h.field_uz                                  # z field inside the box
    # grains with no magnetic atoms (e.g. a non-magnetic layer given a grain ID): VAMPIRE writes 0 for them, which
    # would otherwise read as erased; without atom counts (no coordinate files), |m| = 0 in every frame marks them
    na = g.get("magnetic_atoms")
    empty = np.asarray(na) == 0 if na is not None else None
    comps = entry.get("components") or []
    apart = len(comps) > 1 and (entry.get("grain_series") or {}).get("components") == "apart"
    parts = [open_grain_series(run_dir, entry)]
    if apart:
        parts += [open_grain_series(run_dir, entry, c["series"]) for c in comps[1:]]
    # the freezing population of a window: erased in it, settled at its end (|m_z|m| of the window's last frame
    # >= settled), on the window's track (|y - track centre| <= TW / 2, what the drive aims at) and decided under
    # the laser (above Tmin + 5 % of the rise, not thermal flips far from it). Its median decision temperature is
    # the window's freezing temperature T_f ("freezing"), and its spread the freeze_t distribution below
    windows = write_windows(h, steps)
    wins = []
    for wi, (track, fa, fb, s0, s1) in enumerate(windows):
        f0 = int(np.searchsorted(steps, s0, "left"))
        f1 = int(np.searchsorted(steps, s1, "right")) - 1
        if f0 > f1:
            continue
        wins.append((int(track), wi, f0, f1, round(s0 * h.dt * 1e9, 6), round((s1 + 1) * h.dt * 1e9, 6)))
    if not wins:                                          # the head was off throughout: one window over the whole run
        wins = [(None, -1, 0, len(steps) - 1, round(float(steps[0]) * h.dt * 1e9, 6),
                 round(float(steps[-1] + 1) * h.dt * 1e9, 6))]
    single = len(wins) == 1

    blocks = []
    for (t_w, wi, f0, f1, t0, t1) in wins:
        hot = hot_windows(h, gx, gy, steps, f0, f1)
        on_track = (np.abs(gy - h.track_centre(t_w)) <= h.TW / 2) if t_w is not None else on_track_mask(h, gy)
        o = _window_outcome(h, gx, gy, steps, parts[0], f0, f1, hot, empty, on_track, th, freezing_T)
        final, minM, peak, lag_w = o["final"], o["minM"], o["peak"], o["lag"]
        sgn = np.sign(final)
        # the window gives a grain its intended bit on its own track (the track this window writes); a grain of
        # another track is not addressed by this write
        targets = []
        for i in range(len(gx)):
            own_track = int(h.track_of(gy[i]))
            targets.append(intended_bit(h, gx[i], gy[i], lag_w) if t_w is None or own_track == t_w
                           else (own_track, None, None))
        res = []
        for i, (t_b, b, want) in enumerate(targets):
            r = dict(track=t_b, bit=b, intended=want, final=round(float(final[i]), 4),
                     peakT=round(float(peak[i]), 1), minM=round(float(minM[i]), 4))
            if np.isfinite(o["Tlost"][i]):
                r["T_lost"] = round(float(o["Tlost"][i]), 1)
            r["category"] = _category(o, i, th)
            if r["category"] is None:
                _decision(h, r, o, i, steps, B, gx, gy, th)
            r["correct"] = bool(r["category"] not in ("unheated", "undecided", "empty") and _addressed(r)
                                and sgn[i] == want)
            res.append(r)
        # freezing-temperature distribution: the laser temperature at each grain of the freezing population at its
        # decision moment (the per-grain T_f, of which the median is the T_f above), and the switching curve of the
        # intended grains of that population, P(correct) = Phi((T_dec - T_sw) / sigma_sw) (manifest key sigma_t)
        pop = o["population"]
        Tfs = o["Tdec"][pop]
        ft = dict(n=int(len(Tfs)), values=np.round(Tfs, 1).tolist(), median=None, std=None, min=None, max=None,
                  t_sw=None, sigma_t=None, n_wrong=0, n_correct=0)
        if len(Tfs):
            ft.update(median=round(float(np.median(Tfs)), 1), std=round(float(np.std(Tfs)), 1),
                      min=round(float(Tfs.min()), 1), max=round(float(Tfs.max()), 1))
            ind = np.array([0 if r["intended"] is None else r["intended"] for r in res])
            im = ind[pop] != 0                            # within the Tfs subset: grains the write addressed
            y = (sgn[pop] == ind[pop])[im].astype(np.float64)   # 1 = switched to intended
            tf = Tfs[im]
            ft.update(n_correct=int(y.sum()), n_wrong=int(len(y) - y.sum()))
            if len(y) >= 30 and 0 < y.sum() < len(y):
                f = _fit_switch(tf, y, float(tf.min()) - 20, float(tf.max()) + 20)
                if f:
                    ft["t_sw"], ft["sigma_t"] = round(f[0], 1), round(f[1], 1)
                    log(f"  freezing: {ft['n']} settled on-track grains, T_f (median T_dec) {ft['median']} K; "
                        f"P(correct | T_dec) = Phi((T_dec - T_sw {f[0]:.0f})/sigma_sw {f[1]:.0f}): "
                        f"{int(y.sum())} of {len(y)} intended grains switched")
        cats = {}
        for r in res:
            cats[r["category"]] = cats.get(r["category"], 0) + 1
        written = [r for r in res if _addressed(r) and r["category"] not in ("unheated", "empty")]
        T_f = o["T_f"]
        if single:
            head = f"freezing temperature {T_f or 0:.0f} K, lag {lag_w:.2f} nm"
        else:
            head = f"write window {len(blocks) + 1}/{len(wins)} (track {t_w + 1}, {t0:g} to {t1:g} ns): " \
                   f"freezing temperature {T_f or 0:.0f} K, lag {lag_w:.2f} nm"
        log(f"  {head}; categories {cats}; correct {sum(r['correct'] for r in res)}"
            f" of {len(written)} erased grains inside the bit windows")
        auto = o["auto"]
        if auto:
            log(f"  |m| levels from the grains: floor {auto['floor']} (lowest |m| of the {auto['n']} hottest), cold "
                f"{auto['cold']}: erased below {o['used']['heated']}, decided above {o['used']['decision']}")
        block = dict(track=t_w, window=[t0, t1], freezing=o["freezing"], lag=lag_w, grains=res, freeze_t=ft,
                     thresholds=o["used"], note=None if lag_w else NO_WINDOW_LAG_NOTE)
        if len(comps) > 1:
            block["components"] = [dict(summary=_summary(res, o, None, None, h))]
            if apart:
                for k, (c, part) in enumerate(zip(comps[1:], parts[1:]), 1):
                    block["components"].append(_component_window(h, c, k, entry, part, f0, f1, hot, on_track, steps,
                                                                  B, gx, gy, res, targets, th))
        blocks.append(block)

    notes = []
    lag_max = max(b["lag"] for b in blocks)
    lead_in = float(getattr(h, "lead", 0.0) or 0.0)
    if lag_max and getattr(h, "bit_x0", None) is None and lead_in - lag_max < -1e-9:   # the first bit starts off the film
        msg = (f"the first bit of each track is recorded from x = {lead_in - lag_max:.2f} nm, partly off the film (freeze "
               f"lag {lag_max:.2f} nm{f' after a lead-in of {lead_in:g} nm' if lead_in else ''}): for the next write, "
               f"hamr:lead-in-length = {math.ceil(lag_max):g} !nm or more puts it on the film")
        notes.append(msg)
        log(f"  note: {msg}")
    if single:
        b = blocks[0]
        entry["freezing"] = b["freezing"]
        entry["freeze_lag_nm"] = b["lag"]
        if b["note"]:
            notes.append(b["note"])
        entry["analysis"] = dict(grains=b["grains"], thresholds=b["thresholds"], freeze_t=b["freeze_t"])
        for c, cb in zip(comps, b.get("components") or []):
            c.update(cb)
    else:
        entry["analysis"] = []
        for b in blocks:
            block = dict(track=b["track"], window=b["window"], freezing=b["freezing"], freeze_lag_nm=b["lag"],
                         analysis=dict(grains=b["grains"], thresholds=b["thresholds"], freeze_t=b["freeze_t"]))
            if b["note"]:
                block["notes"] = [b["note"]]
            if "components" in b:
                block["components"] = b["components"]
            entry["analysis"].append(block)
    if notes:
        entry["notes"] = entry.get("notes", []) + notes


def jitter_stage(out, manifest, lag="measured", pixel=None):
    """Transition jitter, curvature and side-track erasure of every HAMR write (hamrvis/jitter.py), from the finished
    bundle, stored under the run's "jitter" key as `hamrvis jitter` would. lag: "measured" (the isotherm the transitions
    lie on, the T_f lag if too few are found), "tf" or a number (nm). pixel: the granular (MARS/LLB) run's pixel-mesh
    pitch (nm, default 0.5): the per-window analysis and the re-analyses both read the film on this mesh (the run's
    "jitter" windows' "reanalyses" and its "pixel" mesh). A failure is noted on the run, not raised: the bundle is
    complete without it, and `hamrvis jitter` can be run on it later."""
    from . import jitter
    for run in manifest["runs"]:
        if not (run.get("hamr") and run.get("analysis")):
            continue
        log(f"{run['id']}: jitter and side-track erasure")
        if run.get("type") == "llb":
            # the per-window analysis reads the pixel profile at this pitch (llb_reanalyses below fills in the full mesh)
            base = dict(run.get("pixel") or {})
            base["pitch"] = pixel if pixel else 0.5
            run["pixel"] = base
        try:
            result, _ = jitter.analyse(out, run["id"], run, lag=None if lag == "tf" else lag)
        except Exception as error:                   # noqa: BLE001  (the bundle stands without it)
            message = f"{type(error).__name__}: {error}"
            run["notes"] = run.get("notes", []) + [f"jitter not computed ({message}); run hamrvis jitter"]
            log(f"  WARNING: jitter not computed: {message}")
            continue
        for r in (result if isinstance(result, list) else [result]):
            r.pop("date", None)                      # the bundle's own "created" dates it: reduces stay reproducible
            r["computed_by"] = "hamrvis reduce"
        run["jitter"] = result
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            jitter.report(run["id"], run, result, None)
        for line in printed.getvalue().splitlines()[1:]:   # the first line repeats the run's name
            log(line)
        if run.get("type") == "llb":
            # the granular write's re-analyses: the tracks written earlier, re-read after each later adjacent write
            # (the profile then, profile only), attached to the window results; also the run's pixel-mesh geometry
            # (hamrvis/jitter.llb_reanalyses)
            try:
                jitter.llb_reanalyses(out, run["id"], run, result, pitch=pixel if pixel else 0.5)
            except Exception as error:                     # noqa: BLE001  (the bundle stands without it)
                message = f"{type(error).__name__}: {error}"
                run["notes"] = run.get("notes", []) + [f"re-analyses not computed ({message}); run hamrvis jitter"]
                log(f"  WARNING: re-analyses not computed: {message}")
    _write_manifest(out, manifest)


def share_grain_map(out, manifest):
    """Runs without coordinate output (e.g. a read that wrote no config) take the grain map and centres of the
    nearest run of the same structure (same size and grains); only then fall back to the approximate Voronoi
    outlines."""
    runs = manifest["runs"]
    for i, e in enumerate(runs):
        if "grain_map" in e:
            continue
        near = sorted(range(len(runs)), key=lambda j: (abs(j - i), j > i))
        donor = next((runs[j] for j in near if "grain_map" in runs[j] and "from_run" not in runs[j]["grain_map"]
                      and runs[j]["size_nm"] == e["size_nm"] and runs[j]["grains"]["id"] == e["grains"]["id"]), None)
        if donor is None:
            continue
        shutil.copy(os.path.join(out, donor["id"], "grain_map.i16"), os.path.join(out, e["id"], "grain_map.i16"))
        e["grain_map"] = dict(donor["grain_map"], from_run=donor["id"])
        for k in ("x", "y", "magnetic_atoms"):
            e["grains"][k] = donor["grains"][k]
        e["grains"].pop("outline", None)
    _write_manifest(out, manifest)


def _write_manifest(out, manifest):
    tmp = os.path.join(out, "manifest.json.tmp")
    with open(tmp, "w") as f:
        json.dump(manifest, f, separators=(",", ":"))
    os.replace(tmp, os.path.join(out, "manifest.json"))


def bundle_runs(man):
    """[(run id, entry)] of a manifest, in run order; version 1 bundles had the fixed stages relax, write, read."""
    if "runs" in man:
        return [(e["id"], e) for e in man["runs"]]
    return [(s, man["stages"][s]) for s in ("relax", "write", "read") if s in man["stages"]]


def _prepare_out(out, request):
    """Make out ready for a bundle; True if an interrupted reduce of the same runs with the same options carries on.
    Otherwise an existing bundle's run folders and manifest are removed (so no files of an earlier reduction stay
    behind); any other non-empty directory is refused."""
    state = os.path.join(out, WORK, "state.json")
    if os.path.exists(state) and json.load(open(state)) == request:
        return True
    if os.path.isdir(out) and os.listdir(out):
        mp = os.path.join(out, "manifest.json")
        work = os.path.join(out, WORK)
        if not os.path.exists(mp) and not os.path.isdir(work):
            raise SystemExit(f"{out} is not empty and holds no hamrvis bundle: choose a new or empty directory")
        if os.path.isdir(work):                           # an unfinished reduce's folder holds only what it wrote
            for name in os.listdir(out):
                shutil.rmtree(os.path.join(out, name)) if os.path.isdir(os.path.join(out, name)) else os.remove(os.path.join(out, name))
        elif os.path.exists(mp):
            for rid, _ in bundle_runs(json.load(open(mp))):
                if re.fullmatch(r"[A-Za-z0-9._-]+", rid) and rid not in (".", ".."):   # never leave the bundle
                    shutil.rmtree(os.path.join(out, rid), ignore_errors=True)
            os.remove(mp)
    os.makedirs(os.path.join(out, WORK), exist_ok=True)
    _save_json(state, request)
    return False


# ------------------------------------------------------------------------------------------------ driver
def _tables_stage(r, sd, e, opts, work):
    """reduce_tables, or its saved results if an interrupted reduce got past it (grain.txt may take long to parse)."""
    state = os.path.join(work, "tables.json")
    nG = len(e.get("grains", {}).get("id", []))
    if os.path.exists(state):
        s = json.load(open(state))
        e.clear()
        e.update(s["entry"])
        log("  grain.txt already parsed by the interrupted reduce")
        if not s["series"]:
            return None, None
        nG = len(e["grains"]["id"])
        parts = []
        with np.load(os.path.join(work, "tables.npz")) as z:
            for k in range(s["series"]):                   # the recording layer, then each other component
                parts.append(dict(frames=dict(zip(z[f"{k}_frame_steps"].tolist(), z[f"{k}_frames"]))))
            lead = z["lead"]
        return lead, dict(parts[0], comps=parts[1:] if s["apart"] else None)
    check_steps = set()
    if opts.get("snapshots", True) and vp.coord_files(r.dir):
        for _, t, *_ in run_snapshots(r.dirs, e["dt"]):
            step = int(round(t / e["dt"]))
            check_steps.update((step, step - 1))
    lead, series = reduce_tables(r.dirs, sd, e, opts, check_steps)
    parts = [series] + (series["comps"] or []) if series else []
    if series:
        nG = len(e["grains"]["id"])
        arrays = dict(lead=lead)
        for k, p in enumerate(parts):
            steps = sorted(p["frames"])
            arrays[f"{k}_frame_steps"] = np.array(steps, np.int64)
            arrays[f"{k}_frames"] = np.array([p["frames"][t] for t in steps], np.float32).reshape(len(steps), nG, 4)
        with open(os.path.join(work, "tables.tmp"), "wb") as f:
            np.savez(f, **arrays)
        os.replace(os.path.join(work, "tables.tmp"), os.path.join(work, "tables.npz"))
    _save_json(state, dict(entry=e, series=len(parts), apart=bool(series and series["comps"] is not None)))
    return lead, series


def reduce(paths, out, volume=True, every=1, freezing_T=None, workers=None, name=None, layer_factor=None, order=None,
           opts=None):
    """opts (all optional, defaults give today's bundle): precision 8|16|32 (snapshot grids), grain_precision
    16|32, grain_every, snapshots (False: leave the spin snapshots out), top_max, layer_max, thresholds
    {decision, heated, settled, full_field} of the write analysis, mem (bytes: memory budget for the snapshot
    workers; default what is free), components ["NAME=1,2,3", ...] (replaces the grouping of the materials). Run again with the same arguments after an interruption to carry on."""
    opts = opts or {}
    runs = rn.find(paths, order)
    if not runs:
        raise SystemExit(f"no run directories (folders with an 'input' file) in {paths}")
    dirs = [os.path.abspath(d) for r in runs for d in r.dirs]
    # anything that changes the bundle; the same request again carries on from where an interrupted reduce stopped
    request = dict(version=FORMAT_VERSION, hamrvis_version=__version__, dirs=dirs, every=every, volume=volume, freezing_T=freezing_T, name=name, layer_factor=layer_factor,
                   opts={k: v for k, v in opts.items() if k not in ("workers", "mem", "jitter", "jitter_lag")},
                   inputs=[[os.path.getsize(f), int(os.path.getmtime(f))] for f in
                           (os.path.join(d, vp.input_name(d)) for d in dirs)])
    resuming = _prepare_out(out, request)
    mp = os.path.join(out, "manifest.json")
    if resuming and os.path.exists(mp):
        manifest = json.load(open(mp))
    else:
        manifest = dict(format="hamrvis-bundle", version=FORMAT_VERSION, hamrvis_version=__version__, created=time.strftime("%Y-%m-%d %H:%M:%S"),
                        name=name or os.path.basename(os.path.commonpath(dirs) if len(dirs) > 1 else dirs[0]), runs=[])
    if resuming:
        log(f"carrying on the interrupted reduce in {out}: {len(manifest['runs'])} of {len(runs)} runs were complete")
    finished = {e["id"] for e in manifest["runs"]}
    last_hamr, writes = None, {}
    for r in runs:
        if r.type == "hamr":
            writes[r.id] = r
        if r.id in finished:
            if r.type == "hamr":
                last_hamr = r.id
            continue
        log(f"{r.id} ({r.type}): " + ", ".join(r.dirs))
        sd = os.path.join(out, r.id)
        os.makedirs(sd, exist_ok=True)
        work = os.path.join(out, WORK, r.id)
        os.makedirs(work, exist_ok=True)
        run = r.dir
        inp = vp.Input(run)
        e = dict(id=r.id, type=r.type, title=r.title, source=os.path.abspath(run),
                 segments=[os.path.abspath(d) for d in r.dirs],
                 input={k: v for k, (v, u) in inp.keys.items()},
                 input_units={k: u for k, (v, u) in inp.keys.items() if u},
                 dt=inp.num("sim:time-step", 1e-15, "time"), monte_carlo=rn.is_monte_carlo(inp),
                 size_nm=inp.system_size(),
                 magnetic_types=magnetic_types(run))
        comps = components(run, opts.get("components"))
        if comps:
            e["components"] = comps
            mu = material_moments(run)
            for c, kind in zip(comps, component_dirs(e)):
                c["dir"] = kind
                c["moments"] = [float(mu[t]) if t < len(mu) else 1.72 for t in c["types"]]   # muB, for output:material-magnetisation
            if opts.get("components"):
                e["components_from"] = "--components"
        if e["magnetic_types"] is None:
            e["notes"] = ["every material counted as magnetic: the material file is missing or names no material[n] keys"]
        if vp.atom_data_missing(run):
            msg = ("the folder holds atoms-coords.meta but not the data files it lists: no atom views (copy "
                   "atoms-coords*.data and spins-*.data next to their .meta files, or reduce where they are)")
            log("  WARNING: " + msg)
            e["notes"] = e.get("notes", []) + [msg]
        if r.type != "hamr" and last_hamr:
            e["ref"] = last_hamr                       # the write whose bits this run is compared with
        jobs = [dict(zip(("seconds", "how"), vp.log_run_time(d))) for d in r.dirs]
        if any(j["seconds"] is not None for j in jobs):   # wall-clock time VAMPIRE ran, per job (a lower bound where "stamps")
            e["run_time"] = dict(seconds=sum(j["seconds"] or 0 for j in jobs), jobs=jobs)
        for f in ("log", "stdout", "time.txt"):
            if os.path.exists(os.path.join(run, f)):
                e.setdefault("files", []).append(f)
        meta = os.path.join(run, "atoms-coords.meta")
        if os.path.exists(meta):
            e["n_atoms"] = int(vp._meta_files(meta)[0].get("Number of atoms", "0").split()[0])
        e["source_files"] = {f: [os.path.getsize(os.path.join(run, f)), int(os.path.getmtime(os.path.join(run, f)))]
                             for f in (inp.name, vp.output_name(run), os.path.basename(vp.grain_path(run)), "dipole-field.txt")
                             if f and os.path.exists(os.path.join(run, f))}
        h = vp.Hamr(run, r.dirs) if r.type == "hamr" else None
        lead, series = _tables_stage(r, sd, e, opts, work)
        reduce_atoms(r.dirs, sd, e, series, volume, every, workers, layer_factor, opts, work)
        if r.type == "hamr":
            e["hamr"] = h.params()
            if h.written_source == "formula":
                e["notes"] = e.get("notes", []) + [f"bits written per track ({h.written} of {h.bits_per_track}) taken from "
                                                   "VAMPIRE's bit loop, as the log has no whole track"]
            cols = e["output"]["columns"]
            table = np.fromfile(os.path.join(sd, "output.f64")).reshape(-1, len(cols))
            e["head_check"] = h.check(r.dirs, cols, table)
            bad = {k: v["bad"] for k, v in e["head_check"].items() if v["bad"]}
            if bad:
                e["notes"] = e.get("notes", []) + [f"head model differs from VAMPIRE's record: {bad}"]
                log(f"  WARNING: head model differs from VAMPIRE's record: {bad}")
            if lead is not None:
                write_analysis(h, e, lead, sd, freezing_T, opts.get("thresholds"))
            last_hamr = r.id
        last = r.dirs[-1]                              # field maps are written at the end of a run
        if os.path.exists(os.path.join(last, "dipole-field.txt")):
            log("  gridding dipole-field.txt")
            reduce_dipole(last, sd, e)
            if e.get("ref"):
                w = writes[e["ref"]]
                state = read_state(run, w.dirs, vp.Hamr(w.dir, w.dirs))
                if state:
                    e["state"] = state
                    log(f"  reads the write at {state['time'] * 1e9:.3f} ns (snapshot {state['snapshot']})" +
                        (f": the state after track {state['track'] + 1}" if state["track"] is not None else ""))
        manifest["runs"].append(e)
        _write_manifest(out, manifest)                 # after each run, so a partial bundle opens
        shutil.rmtree(work)
    _order_reads(manifest["runs"])
    _write_manifest(out, manifest)
    share_grain_map(out, manifest)
    if opts.get("jitter", True):
        jitter_stage(out, manifest, opts.get("jitter_lag", "measured"))
    shutil.rmtree(os.path.join(out, WORK))
    size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(out) for f in fs)
    log(f"bundle {out}: {size / 1e6:.1f} MB")
