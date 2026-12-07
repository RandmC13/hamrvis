"""Readers for MARS (the LLB micromagnetic code) run directories.

A run is one directory written by `MARS -f input.cfg`. This module reads it into
in-memory arrays; nothing here writes files. Stage 1 reads a single run (the
reader is deliberately unaware of the 20-run collection that contains it).

Units: nm for lengths, K for temperatures, T for fields, s for times in the
trajectory only; `<media>.Cells` "Vol" is the 2D grain area in nm**2 and
`<media>.Elements` "Vol" is the grain volume in m**3.

Files read (all text, `--- <n> ---` chunked or plain):

  <media>.Cells            one chunk per cell: ID, Vol (nm**2), Dia (nm), Pos (nm, x y),
                           Vertices (the grain polygon) and face adjacency
  <media>.Elements         one chunk per cell, the anchor state: the unit magnetisation m,
                           Ms (A/m), the easy axis ea, K1, Gamma (1/s), Lambda, Tc (K),
                           Vol (m**3), Temperature (K), H_appl (T) and further fields
  <media>.Self             the media construction parameters (system size, seeds, rules)
  <media>.Materials        the material definitions (Ms, Axy, Tc, JInt, ...)
  <media>.TinyElements.meta  "TinyElements format 1" descriptor: the per-frame value list
                           ('fields: m Temperature H_appl'), the static per-element columns
                           ('static: CellID LayerID') -- one line per element, in element
                           order -- and the element count
  <media>_<k>.TinyElements snapshot k. When <media>.TinyElements.meta is present the format
                           is the format above's frame layout: a '# t = <s> s' line with the
                           simulation time, then for every element in element order one
                           value line per 'fields:' entry (m and H_appl are vec3, the rest
                           scalars) -- no key names. With the .meta absent (the legacy
                           format) it is '--- <cell> ---' chunks of 'key: value' lines for
                           every cell whose state differs from the previous output
                           (CellID, m, Temperature, H_appl); a cell not present keeps its
                           previous value (the anchor state for k = 0), and the frames
                           carry no timestamp, so snapshot k's write time is only known up
                           to a window of one output interval relative to the start of the
                           write
  writer_trajectory.dat    the one timestamped file: writer, laser-centre and field-centre
                           positions (nm), the current track, bit id and value and the
                           applied field (T), one row per output frame of the write. In the
                           current runs the laser centre coincides with the writer
                           position, the field centre trails the laser by 35 nm, the field
                           is a fixed unit vector whose sign encodes the bit value, the
                           laser is on throughout the sweep, and the field is zero on the
                           lead-in and trailing rows
  input.cfg                the LLB configuration, `section:key = value ! unit`

The media object name `<media>` (e.g. `GranularMedia_HAMR`) is found from the
`<media>_<k>.TinyElements` filenames; the anchor is the `<media>.Cells`/`.Elements` pair
exported before the simulation. A run may hold further media objects (e.g.
`GranularMedia_0` and a `*_final` export); this reader picks the one the snapshots
belong to.

Bundles (llb.run_dirs / llb.reduce): one run is written as a standard hamrvis bundle for
the viewer's generic run view, with the run type "llb". A grain is exactly a cell with a
uniform spin and there is no in-plane atomistic discretisation, so the bundle stores no atom
snapshots and no atom grid: the film is drawn from the cells' exact polygons (grains.outline)
and the grain series is the per-frame cell m (grains.i16 / grains.f32 + grain_lead.f64).
MARS records its head -- writer_trajectory.dat holds the head positions and applied field per
output frame -- so the bundle carries the standard head model ("hamr", served by
llb_head.MarsHead over the recorded traj.f32) and runs the standard write analysis, T_f and
transition jitter unchanged from the VAMPIRE path; the record itself, the written bits
(llb.bits) and the per-grain temperature (grain_T.f32) are stored beside it. Film
coordinates are the run's SystemMin frame (everything shifted by SystemMin, so all x, y
are >= 0) and the bit grid (origin storage:padding-x past the system origin -- MARS shifts
the whole grid by the full padding, not padding-x/2 -- pitch 25400/storage:bits-per-inch
where input.cfg names it; the fitted turn-on slope is fallback-only) is carried per track
in the standard head model's bit_x0 (VAMPIRE's is 0, so the standard 0-based formulae are
unchanged).
"""
import glob
import json
import math
import os
import re
import shutil
import time

import numpy as np

from . import __version__
from . import llb_head
from . import reduce as _red

# ---------------------------------------------------------------------------
# generic chunk parsing: files of '--- <n> ---' blocks of 'Key: value' lines,
# ending with '--- END ---'. A value is either plain numbers or '(N) numbers'.
# ---------------------------------------------------------------------------

_END = ("--- ", 4, -4)  # marker, start and end offsets of the inner index


def _num(s):
    """'737000' -> ['737000']; None if s is not plain numbers."""
    parts = s.split()
    if not parts:
        return None
    for p in parts:
        try:
            float(p)
        except ValueError:
            return None
    return parts


def _value(v):
    """The meaning of a 'key: value' value: '(N) a b c' groups, a multi-number vector,
    a single number, or a string."""
    v = v.strip()
    m = re.match(r"\((\d+)\)\s*(.*)", v)
    if m:
        # (N) opens a group of N logical entries; coordinate keys (Vertices) name
        # points but carry twice the scalars, so the count is taken as advisory.
        return tuple(float(x) for x in m.group(2).split())
    parts = _num(v)
    if parts is None:
        return v
    if len(parts) == 1:
        return float(parts[0])
    return tuple(float(x) for x in parts)


def read_chunks(path):
    """Iterator of (index, {key: value}) over the indexed chunks of a chunked file.
    value is a number (single value), a tuple (vector) or a raw string, and
    stops at the '--- END ---' trailer. The index is the number in '--- <n> ---'."""
    n = None
    fields = {}
    with open(path, r"r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("--- "):
                if n is not None:
                    yield n, fields
                inner = s[4:-4]
                n = int(inner) if inner.isdigit() else None  # None: '--- END ---'
                fields = {}
            elif n is not None:
                k, _, v = s.partition(":")
                v = v.strip()
                fields[k] = _value(v)
    if n is not None:  # no '--- END ---' trailer: the last chunk ends the file
        yield n, fields


# ---------------------------------------------------------------------------
# the media object
# ---------------------------------------------------------------------------

def read_cells(path):
    """The grain geometry of <media>.Cells -> {'cell_ids', 'pos' (N,2), 'area_nm2' (N,),
    'dia' (N,), 'vertices' (N arrays of (V,2))}."""
    cell_ids, pos, area, dia, verts = [], [], [], [], []
    for _, f in read_chunks(path):
        assert "ID" in f and "Pos" in f and "Vertices" in f, f"cell chunk missing keys: {sorted(f)}"
        cell_ids.append(f["ID"])
        p = f["Pos"]
        assert len(p) == 2
        pos.append(p)
        area.append(f["Vol"])
        dia.append(f.get("Dia", float("nan")))
        v = f["Vertices"]
        assert len(v) % 2 == 0 and len(v) >= 4
        verts.append(np.asarray(v).reshape(-1, 2))
    return {"cell_ids": np.asarray(cell_ids, dtype="int64"),
            "pos": np.asarray(pos, dtype="float64"),
            "area_nm2": np.asarray(area, dtype="float64"),
            "dia": np.asarray(dia, dtype="float64"),
            "vertices": verts}


def read_elements(path):
    """The anchor state of <media>.Elements -> 'cell_ids' plus, for every key that is a
    number in the first chunk, one array: scalar keys -> (N,), vector keys -> (N, dim).
    Keys that are not numbers (e.g. 'mTdep') are kept as the first chunk's string under
    'const'. A key present only later in the file is not collected."""
    rows, const = [], {}
    for _, f in read_chunks(path):
        d = {}
        for k, v in f.items():
            if isinstance(v, str):
                const.setdefault(k, v)
            else:
                d[k] = v
        rows.append(d)
    assert rows, f"no chunks in {path}"
    out = {"const": const}
    for k, v0 in rows[0].items():
        dim = len(v0) if isinstance(v0, tuple) else 1
        arr = np.empty((len(rows),) if dim == 1 else (len(rows), dim), dtype="float64")
        for i, d in enumerate(rows):
            v = d.get(k)
            if v is None:
                arr[i] = np.nan
            elif dim > 1:
                arr[i] = v
            else:
                arr[i] = v
        out[k] = arr
    out["cell_ids"] = np.asarray([f.get("CellID") for f in rows], dtype="int64")
    return out


def read_self(path):
    """<media>.Self -> {key: number or string} with the leading underscore dropped.
    A flat 'key: value' file (no '--- n ---' chunks)."""
    out = {}
    with open(path, r"r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("---"):
                continue
            k, _, v = s.partition(":")
            k = k.strip()
            if k:
                out[k.lstrip("_")] = _value(v)
    return out


def read_materials(path):
    """<media>.Materials -> list of one dict per material, numeric keys as arrays of
    length 1 where the value carries no per-material structure."""
    return [dict(f) for _, f in read_chunks(path)]


# ---------------------------------------------------------------------------
# the snapshots
# ---------------------------------------------------------------------------

_FRAME_RE = re.compile(r"^(?P<media>.+)_(?P<k>\d+)\.TinyElements$")
_META_RE = re.compile(r"^(?P<media>.+)\.TinyElements\.meta$")
_FRAME_T_RE = re.compile(r"^#\s*t\s*=\s*([0-9.eE+-]+)\s*s\s*$")     # '# t = 7.0001e-11 s'
_TINY_FIELDS = ("CellID", "LayerID", "m", "Temperature", "H_appl")   # the legacy chunk's keys
_VEC_FIELDS = ("m", "H_appl")                                        # format 1: the vec3 value lines


def frame_meta(media, run_dir):
    """<media>.TinyElements.meta ('TinyElements format 1') ->
    {'fields': (names,), 'static': {name: array}, 'elements': int} -- or None when the
    run predates the format: its frame files carry the key names per cell, so no meta."""
    path = os.path.join(run_dir, f"{media}.TinyElements.meta")
    if not os.path.isfile(path):
        return None
    fields = static = None
    N = None
    rows = []
    pending = {"fields", "static", "elements"}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if not pending:                      # the static table: one line per element
                parts = _num(line)
                assert parts is not None, f"{os.path.basename(path)}: static line {len(rows) + 1} is not numbers"
                rows.append(parts)
                continue
            key, sep, val = line.partition(":")
            assert sep and key.strip() in pending, f"{os.path.basename(path)}: unexpected line {line!r}"
            key, val = key.strip(), val.split("#")[0].strip()
            pending.discard(key)
            if key == "fields":
                fields = tuple(val.split())
            elif key == "static":
                static = tuple(val.split())
            else:                                          # elements:
                try:
                    N = int(val)
                except ValueError:
                    raise SystemExit(f"{path}: bad 'elements: {val}'") from None
                assert N > 0, f"{path}: 'elements: {N}'"
    assert not pending, f"{os.path.basename(path)}: missing {sorted(pending)} of the meta"
    assert all(len(r) == len(static) for r in rows), f"{os.path.basename(path)}: a static line has != {len(static)} values"
    assert N == len(rows), f"{os.path.basename(path)}: 'elements: {N}' but {len(rows)} static lines"
    static_cols = {name: np.asarray([[float(x) for x in r] for r in rows], dtype="float64")[:, j]
                   for j, name in enumerate(static)}
    static_cols["CellID"] = static_cols["CellID"].astype("int64")
    assert np.issubdtype(static_cols["CellID"].dtype, np.integer) and \
        np.array_equal(np.sort(static_cols["CellID"]), np.arange(N)), \
        f"{os.path.basename(path)}: the CellIDs are not a permutation of 0..{N - 1}"
    return {"fields": fields, "static": static_cols, "elements": N}


def snapshot_frame(media, run_dir, k, meta=None):
    """One <media>_<k>.TinyElements file -> {'cell_ids' (n,), 'm' (n,3), 'T' (n,),
    'H_appl' (n,3), 'time'} : with meta (format 1) the whole element state at the
    recorded time; otherwise the cells that changed (n is the number of cells in the
    file, NOT the total: unlisted cells are unchanged) and 'time' is None."""
    path = os.path.join(run_dir, f"{media}_{k}.TinyElements")
    if meta is None:
        cids, m, T, H = [], [], [], []
        for n, f in read_chunks(path):
            assert n == len(cids), f"{os.path.basename(path)}: chunk {n} but {len(cids)} cells precede it"
            for k_req in _TINY_FIELDS:
                assert k_req in f, f"{os.path.basename(path)}: cell {n} has no {k_req}"
            assert len(f["m"]) == 3 and len(f["H_appl"]) == 3
            cids.append(f["CellID"])
            m.append(f["m"])
            T.append(f["Temperature"])
            H.append(f["H_appl"])
        return {"cell_ids": np.asarray(cids, dtype="int64"),
                "m": np.asarray(m, dtype="float64"),
                "T": np.asarray(T, dtype="float64"),
                "H_appl": np.asarray(H, dtype="float64"),
                "time": None}
    with open(path, "r", encoding="utf-8") as f:
        head = f.readline().rstrip("\r\n")
        body = f.read()
    mt = _FRAME_T_RE.match(head)
    assert mt, f"{os.path.basename(path)}: a format 1 frame opens with '# t = <s> s', got {head!r}"
    width = {name: (3 if name in _VEC_FIELDS else 1) for name in meta["fields"]}
    want = meta["elements"] * sum(width.values())
    vals = np.array(body.split(), dtype=np.float64)
    assert vals.size == want, (f"{os.path.basename(path)}: {vals.size} values but {meta['elements']} elements "
                               f"with 'fields: {' '.join(meta['fields'])}' want {want}")
    grid = vals.reshape(meta["elements"], -1)
    out, o = {}, 0
    for name, w in width.items():
        out[name] = grid[:, o] if w == 1 else grid[:, o:o + w].copy()
        o += w
    assert not set(meta["fields"]) - {"m", "Temperature", "H_appl"}, \
        f"{os.path.basename(path)}: unknown format 1 field(s) {sorted(set(meta['fields']) - {'m', 'Temperature', 'H_appl'})}"
    return {"cell_ids": meta["static"]["CellID"].copy(),
            "m": out["m"].copy(),
            "T": out["Temperature"].copy(),
            "H_appl": out["H_appl"].copy(),
            "time": float(mt.group(1))}


def read_frames(media, run_dir, elements):
    """All <media>_<k>.TinyElements, k = 0..F-1 ->
    {'m' (F,N,3), 'T' (F,N), 'H_appl' (F,N,3), 'cell_ids' (N,), 'listed' (F,), 'time' (F,)}
    where 'listed'[k] is how many cells snapshot k actually carries (all == N means every
    snapshot is a full dump), and 'time' the recorded frame times in s (None for the
    legacy format, whose frames have no timestamp and are applied to the anchor state).
    Row i of a frame holds the state of cell cell_ids[i]."""
    paths = glob.glob(os.path.join(run_dir, f"{media}_*.TinyElements"))
    ks = {}
    for p in paths:
        mt = _FRAME_RE.match(os.path.basename(p))
        assert mt and mt.group("media") == media
        ks[int(mt.group("k"))] = p
    F = len(ks)
    assert sorted(ks) == list(range(F)), \
        f"frame numbers not contiguous from 0: {sorted(ks)[:8]}...(count {F})"

    meta = frame_meta(media, run_dir)
    if meta is not None:
        # format 1: every frame carries every element, at a recorded time
        N = meta["elements"]
        assert N == len(elements["cell_ids"]), \
            f"{media}.TinyElements.meta lists {N} elements but {media}.Elements {len(elements['cell_ids'])}"
        cids = meta["static"]["CellID"]
        m = np.empty((F, N, 3), dtype="float32")
        T = np.empty((F, N), dtype="float32")
        H = np.empty((F, N, 3), dtype="float32")
        times = np.empty(F, dtype="float64")
        for k in range(F):
            fr = snapshot_frame(media, run_dir, k, meta)
            m[k][cids] = fr["m"]                        # frame rows are in element order
            T[k][cids] = fr["T"]
            H[k][cids] = fr["H_appl"]
            times[k] = fr["time"]
        assert np.all(np.diff(times) > 0), "frame times not strictly increasing"
        return {"m": m, "T": T, "H_appl": H, "cell_ids": np.arange(N, dtype="int64"),
                "listed": np.full(F, N, dtype="int64"), "time": times}

    N = len(elements["cell_ids"])
    # The anchor .Elements lists each cell exactly once, so its CellIDs are a permutation
    # of 0..N-1. Reindex the anchor state to be addressed directly by CellID (row i =
    # CellID i); frames then patch by CellID with no per-frame reordering.
    assert np.array_equal(np.sort(elements["cell_ids"]), np.arange(N)), \
        f"anchor CellIDs are not a permutation of 0..{N - 1}"
    cids = elements["cell_ids"]
    m0 = np.zeros((N, 3)); T0 = np.zeros(N); H0 = np.zeros((N, 3))
    if "m" in elements:
        m0[cids] = elements["m"]
    if "Temperature" in elements:
        T0[cids] = elements["Temperature"]
    if "H_appl" in elements:
        H0[cids] = elements["H_appl"]

    m = np.empty((F, N, 3), dtype="float32")
    T = np.empty((F, N), dtype="float32")
    H = np.empty((F, N, 3), dtype="float32")
    listed = np.zeros(F, dtype="int64")
    state_m, state_T, state_H = m0.copy(), T0.copy(), H0.copy()
    for k in range(F):
        fr = snapshot_frame(media, run_dir, k)
        assert len(np.unique(fr["cell_ids"])) == len(fr["cell_ids"]), f"frame {k} lists a cell twice"
        state_m[fr["cell_ids"]] = fr["m"]
        state_T[fr["cell_ids"]] = fr["T"]
        state_H[fr["cell_ids"]] = fr["H_appl"]
        m[k] = state_m
        T[k] = state_T
        H[k] = state_H
        listed[k] = len(fr["cell_ids"])
    # row i of every frame is the state of CellID i
    return {"m": m, "T": T, "H_appl": H, "cell_ids": np.arange(N, dtype="int64"),
            "listed": listed, "time": None}


# ---------------------------------------------------------------------------
# input.cfg and the writer trajectory
# ---------------------------------------------------------------------------

def read_cfg(path):
    """input.cfg -> {section: {key: (value, unit or None)}}: a later line overwrites an
    earlier one, ' ! ' starts the unit, '#' starts a comment. Keys keep their spacing
    except around ':'."""
    sections = {}
    with open(path, r"r", encoding="utf-8") as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            k, _, v = line.partition("=")
            if ":" not in k:
                continue  # a bare key: not this file's style
            section, _, key = (x.strip() for x in k.partition(":"))
            v, _, unit = (x.strip() for x in v.partition("!"))
            sections.setdefault(section, {})[key] = (v, unit or None)
    return sections


def cfg_float(cfg, section, key, dflt=None):
    """The number at cfg[section][key] (its unit comment removed) -- or dflt when the key is absent or not a number."""
    try:
        v = cfg[section][key][0]
        return float(v)
    except (KeyError, ValueError):
        return dflt


def read_trajectory(path):
    """writer_trajectory.dat -> {column: array} as written (t in s, positions nm, field
    in T, plus track, bit_id, bit_value), and 'columns': the column names in order."""
    t = np.genfromtxt(path, names=True)
    out = dict((k, t[k]) for k in t.dtype.names)
    out["columns"] = list(t.dtype.names)
    return out


def frame_windows(traj, frame_dt_s, n_frames):
    """The write-time window of each snapshot: an (n_frames, 2) array of [t_lo, t_hi] (s).

    The snapshots carry no timestamp; this recovers the clock from the trajectory. The
    trajectory rows are written at the end of each step (the first is one row step after
    the equilibration interval), so the write starts one row step before the first row, and
    snapshot k, written every frame_dt_s, is
    [t0 + k*frame_dt_s, t0 + (k+1)*frame_dt_s] with its state at the end of the window:
    the recorded field extent and hot region of run_000 match the head position at the
    window end (within a row step)."""
    t = traj["time"]
    step = t[1] - t[0] if len(t) > 1 else frame_dt_s
    t0 = t[0] - step
    lo = t0 + np.arange(n_frames) * frame_dt_s
    return np.stack([lo, lo + frame_dt_s], axis=1)


def bit_sequences(traj):
    """The bits the writer wrote: {track: {'bit_ids': (B,), 'values': (B,)}}, tracks in
    write order (insertion order). Only field-on rows carry a bit (lead-in and trailing
    rows have the field off and an untrustworthy bit id); a bit's value is the value of
    the first field-on row that lists it."""
    h = np.linalg.norm(np.stack([traj["field_x"], traj["field_y"], traj["field_z"]], axis=1), axis=1)
    on = h > 1e-12
    out = {}
    for j in np.where(on)[0]:
        d = out.setdefault(int(traj["track"][j]), {"last": None, "bit_ids": [], "values": []})
        bid = int(traj["bit_id"][j])
        if bid != d["last"]:
            d["bit_ids"].append(bid)
            d["values"].append(int(traj["bit_value"][j]))
            d["last"] = bid
    for d in out.values():
        d.pop("last")
        d["bit_ids"] = np.asarray(d["bit_ids"], dtype="int64")
        d["values"] = np.asarray(d["values"], dtype="int64")
    return out


# ---------------------------------------------------------------------------
# one run
# ---------------------------------------------------------------------------

def media_of(run_dir):
    """The <media> name the TinyElements snapshots belong to, or None."""
    for f in os.listdir(run_dir):
        mt = _FRAME_RE.match(f)
        if mt:
            return mt.group("media")
    return None


def read_run(run_dir, frames=True):
    """Read one MARS/LLB run directory -> {'dir', 'run', 'media', 'cfg', 'self',
    'materials', 'cells', 'elements', 'trajectory', 'frames', 'frame_dt_ns'}.
    'frames' is None unless frames=True (its layout is the reader's main product)."""
    run_dir = os.path.abspath(run_dir)
    media = media_of(run_dir)
    assert media is not None, f"no <media>_<k>.TinyElements snapshots in {run_dir}"
    cfg = read_cfg(os.path.join(run_dir, "input.cfg"))
    elements = read_elements(os.path.join(run_dir, f"{media}.Elements"))
    out = {
        "dir": run_dir,
        "run": os.path.basename(run_dir),
        "media": media,
        "cfg": cfg,
        "self": read_self(os.path.join(run_dir, f"{media}.Self")),
        "materials": read_materials(os.path.join(run_dir, f"{media}.Materials")),
        "cells": read_cells(os.path.join(run_dir, f"{media}.Cells")),
        "elements": elements,
        "trajectory": read_trajectory(os.path.join(run_dir, "writer_trajectory.dat")),
        "frames": None,
        "frame_dt_ns": _cfg_ns(cfg, "sim:output-spins-time", default=2.0),
    }
    if frames:
        out["frames"] = read_frames(media, run_dir, elements)
    return out


def _cfg_ns(cfg, key, default):
    for section in ("sim", "IO"):
        for k, (v, unit) in cfg.get(section, {}).items():
            if f"{section}:{k}" == key:
                try:
                    val = float(v)
                except ValueError:
                    return default
                return val if unit in (None, "ns") else val * {"s": 1e9, "us": 1e3, "ps": 1e-3, "fs": 1e-6}[unit]
    return default


# ---------------------------------------------------------------------------
# bundles: one run -> a standard bundle, the viewer's generic run view
# ---------------------------------------------------------------------------

TOP_PITCH_NM = 2.5    # default top-down column pitch (nm): cells are a few nm across, so a
                      # column holds a few sites of a cell and grain boundaries come out empty


def is_llb_run(d):
    """True if d is an MARS/LLB run directory: an input.cfg and at least one
    <media>_<k>.TinyElements snapshot."""
    return os.path.isfile(os.path.join(d, "input.cfg")) and media_of(d) is not None


def run_dirs(paths):
    """LLB run directories among paths and their immediate subfolders (a path given directly
    must itself be a run), in sorted order."""
    out, seen = [], set()
    for p in paths:
        if not os.path.isdir(p):
            raise SystemExit(f"{p}: not a directory")
        p = os.path.abspath(p)
        subs = [p] if is_llb_run(p) else [os.path.join(p, d) for d in sorted(os.listdir(p))
                                           if os.path.isdir(os.path.join(p, d))]
        for q in subs:
            if is_llb_run(q) and q not in seen:
                seen.add(q)
                out.append(q)
    return out


def _in_poly(px, py, x, y):
    """Even-odd rule: for each of the points (px, py) whether it is inside the polygon (x, y)."""
    c = np.zeros(len(px), bool)
    with np.errstate(invalid="ignore", divide="ignore"):
        for i in range(len(x)):
            j = (i - 1) % len(x)
            c ^= ((y[i] > py) != (y[j] > py)) & (px < (x[j] - x[i]) * (py - y[i]) / (y[j] - y[i]) + x[i])
    return c


def _column_grid(verts, pitch):
    """The bundle's top-down columns for film [0, Lx] x [0, Ly] with the film origin at (0, 0).
    A column's centre is at (ix p, iy p) (the viewer's atom grid starts half a pitch below 0, so
    column ix spans ix p - p/2 to (ix+1) p - p/2). Returns (nx, ny, gmap (ny, nx) int32, col_of):
    gmap is the 0-based index of the cell whose polygon (verts, shifted to film coordinates)
    contains the column's centre, -1 outside the cells; col_of lists the cells for the rare
    columns that fall in more than one."""
    Lx = max(float(v[:, 0].max()) for v in verts)
    Ly = max(float(v[:, 1].max()) for v in verts)
    nx = int(math.ceil((Lx + pitch / 2) / pitch))
    ny = int(math.ceil((Ly + pitch / 2) / pitch))
    PX, PY = np.meshgrid(np.arange(nx) * pitch, np.arange(ny) * pitch)
    ix, iy = np.where(np.ones((ny, nx), bool))
    gmap = np.full(nx * ny, -1, np.int32)
    col_of = {}
    for g, v in enumerate(verts):
        sel = (PX >= v[:, 0].min()) & (PX <= v[:, 0].max()) & (PY >= v[:, 1].min()) & (PY <= v[:, 1].max())
        if not sel.any():
            continue
        inside = _in_poly(PX[sel], PY[sel], v[:, 0], v[:, 1])
        hit = (np.where(sel)[0] * nx + np.where(sel)[1])[inside]
        for c in sorted(set(int(h) for h in hit)):
            if gmap[c] < 0:
                gmap[c] = g
            else:
                col_of.setdefault(c, [int(gmap[c]), g])
    return nx, ny, gmap.reshape(ny, nx), col_of


def _keep_indices(F, every):
    """The frame numbers kept when a series of F frames is thinned by `every` (the last one is
    always kept), as in the VAMPIRE reduce."""
    keep = list(range(0, F, int(every)))
    if (F - 1) not in keep:
        keep.append(F - 1)
    return keep


def _prepare_out(out):
    """Prepare out for a new bundle. An earlier bundle's run folders and manifest are removed
    (no files of an earlier reduction stay behind); any other non-empty directory is refused."""
    if os.path.isdir(out) and os.listdir(out):
        mp = os.path.join(out, "manifest.json")
        if not os.path.exists(mp):
            raise SystemExit(f"{out} is not empty and holds no hamrvis bundle: choose a new or empty directory")
        for rid, _ in _red.bundle_runs(json.load(open(mp))):
            if re.fullmatch(r"[A-Za-z0-9._-]+", rid) and rid not in (".", ".."):
                shutil.rmtree(os.path.join(out, rid), ignore_errors=True)
        os.remove(mp)
    os.makedirs(out, exist_ok=True)


def _reduce_run(run_dir, sd, rid, opts=None):
    """One LLB run directory -> the bundle files under sd and its manifest run entry. opts:
    grain_precision 16|32 (the grain m series), grain_every (keep every n-th frame, the last
    is kept), grain_T (False: leave the per-grain temperature series out), tc (the freezing
    temperature T_f, default: inferred) and thresholds (the write analysis thresholds).

    An LLB grain is a single cell with a uniform spin and there is no in-plane atomistic
    discretisation, so the bundle has no atom snapshots and no atom grid: the film is drawn
    from the cells' polygons (grains.outline). Stored: the grain series (grains.i16/.f32 +
    grain_lead.f64), the per-grain temperature (grain_T.f32), the recorded head trajectory
    (traj.f32) and the written bits (the manifest's llb.bits) -- and, as for a VAMPIRE write,
    the standard head model (e["hamr"]), the write analysis (Tc, freeze_lag_nm, analysis)
    and, for the finished bundle, the transition jitter (reduce.jitter_stage).

    MARS records its head: writer_trajectory.dat has one row per output frame with the laser
    and field-centre positions and the applied field, so the head model is that record
    (llb_head.MarsHead): head positions and field read off the trajectory rows, temperature
    the gaussian laser at the recorded laser centre (a pooled fit of the run's own per-grain
    temperatures reproduces it to under a kelvin: same spot width and peak, no lag).

    Film coordinates: the run's SystemMin frame, that writer_trajectory.dat is written in
    (every position shifted by SystemMin, so all film x, y are >= 0). MARS starts each track's
    bit grid storage:padding-x past the system origin (the whole padding, not padding-x/2 --
    the first bit's left edge is the system origin + padding-x; bit b of a track covers
    [x0 + b BL, x0 + (b+1) BL) with x0 = padding-x, 0 when input.cfg names no padding-x),
    so the per-track bit origin is carried in the standard head model's bit_x0 (VAMPIRE's
    is 0) and the standard formulae read that origin off it."""
    d = dict(grain_precision=16, grain_every=1, grain_T=True)
    d.update(opts or {})
    opts = d
    _red.log("  reading the MARS/LLB files")
    r = read_run(run_dir)
    frames, cells, trj, cfg = r["frames"], r["cells"], r["trajectory"], r["cfg"]
    F, N, _ = frames["m"].shape
    verts, pos, thick = _film_frame(r)

    # .Cells and .Elements list the cells alike; everything is kept in CellID order, so a grain
    # series row i is the grain of CellID id[i] and the manifest's grains are in the same order
    cids = r["elements"]["cell_ids"]
    assert np.array_equal(np.sort(cids), np.arange(N)), "anchor CellIDs are not a permutation of 0..N-1"
    assert np.array_equal(cells["cell_ids"], cids, equal_nan=True), ".Cells and .Elements list the cells differently"
    order = np.argsort(cids)

    t_dt, frame_end, keep, lead, gbits = _grain_series(r, sd, opts, order)
    tcols = _trajectory(run_dir, trj)
    g = _bit_grid(run_dir, cfg, trj, sd, tcols)
    inp, units = _input_keys(cfg)

    llb = dict(traj=dict(file="traj.f32", columns=tcols, rows=int(len(trj["time"]))))
    if g["bits"]:
        llb.update(bits=g["bits"], bits_per_track=int(g["B_bits"]),
                   bit_length_nm=round(float(g["BL_def"]), 4),
                   tracks=g["tracks_llb"], bit_sign=g["bit_sign"], write_order=g["to"] or sorted(g["tracks_all"]))
        if g["est_tracks"]:
            llb["swept_tracks"], llb["estimated_tracks"] = sorted(g["by_track"]), g["est_tracks"]
        if g["sequence"]:
            llb["sequence"] = g["sequence"]
            llb["sequence_check"] = ("storage:data-sequence in input.cfg, "
                                      f"{g['mism']}/{g['checked']} rows disagree with the writer_trajectory.dat bit_value")
    if opts["grain_T"]:
        llb["grain_T"] = "grain_T.f32"

    size_nm = [round(float(max(v[:, 0].max() for v in verts)), 3),
               round(float(max(v[:, 1].max() for v in verts)), 3), round(float(thick), 3)]
    hamr, head_check, hamr_notes = _head_model(cfg, trj, g, t_dt, size_nm, thick, lead) if g["B_bits"] \
        else (None, None, [])

    x0_bit, BL_def = g["x0_bit"], g["BL_def"]
    if frames["time"] is not None:
        frame_note = ("each frame records its time on its first line (the writer_trajectory.dat rows carry the same "
                      "times row for row), so a frame's head and field are the recorded row at that time")
    else:
        t0 = frame_end[0] - t_dt
        frame_note = (f"frames carry no timestamp: frame k is bounded to one {t_dt * 1e9:g} ns output interval of the "
                      f"run, [{t0 * 1e9:g} + {t_dt * 1e9:g} * k, ...], the state recorded at the interval's end; a "
                      f"frame's head and field are the writer_trajectory.dat row at that time")
    media = r["media"]
    e = dict(id=rid, type="llb", title="Write",
             source=os.path.abspath(run_dir), segments=[os.path.abspath(run_dir)],
             input=inp, input_units=units, monte_carlo=False,
             dt=float(t_dt),
             size_nm=size_nm,
             n_atoms=N, magnetic_types=[0],
             grains=dict(id=[int(c) for c in cids[order]],
                         x=np.round(pos[order][:, 0], 3).tolist(),
                         y=np.round(pos[order][:, 1], 3).tolist(),
                         atoms=[1] * N,
                         outline=[[[round(float(a), 3), round(float(b), 3)] for a, b in p]
                                   for p in (verts[i] for i in order)]),
             grain_series=dict(frames=len(keep), lead=["time", "temperature"],
                               **({"dtype": "f32"} if gbits == 32 else {})),
             llb=llb,
             hamr=hamr, head_check=head_check,
             source_files={f: [os.path.getsize(os.path.join(run_dir, f)),
                               int(os.path.getmtime(os.path.join(run_dir, f)))]
                           for f in ("input.cfg", "writer_trajectory.dat", f"{media}.Cells", f"{media}.Elements",
                                     f"{media}.TinyElements.meta")
                           if os.path.isfile(os.path.join(run_dir, f))},
             notes=["MARS/LLB run: a grain is one cell with a uniform spin (no atomistic in-plane discretisation); "
                    "the film is drawn from the cells' exact polygons (grains.outline) and row i of a frame holds the "
                    "cell of CellID i",
                    frame_note,
                    f"film coordinates are the run's system frame with its origin at (0, 0) (the .Self's SystemMin, "
                    f"the cells' bounding box when that is absent), so all x, y are >= 0; the bit grid's per-track "
                    f"origin (the hamr dict's bit_x0, which the standard 0-based bit formulae subtract) is {x0_bit:g} "
                    f"nm (storage:padding-x past the system origin; MARS shifts the whole bit grid by the full "
                    f"padding, not padding-x/2) and bit b covers [{x0_bit:g} + b BL, {x0_bit:g} + (b + 1) BL) with "
                    f"BL = {BL_def:g} nm; "
                    "the head model (e['hamr']), write analysis, T_f and transitions (e['analysis'], Tc) are the "
                    "standard hamrvis pipeline run on the RECORDED head (llb_head.MarsHead over traj.f32, stored "
                    "beside the grains): head positions and field read off the writer trajectory (one row per "
                    "output frame), temperature the gaussian laser at the recorded laser centre (a pooled fit of "
                    "the run's own per-grain temperatures: same spot width and peak, no lag); e['head_check'] "
                    "records input.cfg values against the record"])
    if g["est_tracks"]:
        e["notes"].append(f"partial run: the writer has only written tracks {sorted(g['by_track'])} so far "
                          f"(of {len(g['tracks_all'])}), and {F} frames are recorded up to {frame_end[-1] * 1e9:4g} ns; the "
                          f"writer/laser/field and temperature overlays are the recorded data, tracks "
                          f"{g['est_tracks']} have their y and bit centres estimated from input.cfg, and the write "
                          f"analysis is provisional while the run has not finished")
    e["notes"].extend(hamr_notes)
    if hamr is not None:
        head = llb_head.MarsHead(hamr, {c: np.asarray(trj[c], dtype=np.float64)
                                        for c in llb_head.MarsHead.COLUMNS})
        # the standard write analysis, over the grain series just stored (grains.i16 / .f32 in sd)
        _red.write_analysis(head, e, lead, sd, opts.get("freezing_T"), opts.get("thresholds"))
    _red.log(f"  {F} frames x {N} cells: {len(keep)} kept, {len(g['bits'])} bits, {len(trj['time'])} trajectory rows")
    return e


def _film_frame(r):
    """Film coordinates: the run's SystemMin (the frame writer_trajectory.dat is written in) at the origin, the extent
    the cells' bounding box (a grain pokes a bit past the media box). Shifts the trajectory's positions into that
    frame in place; returns (cell polygons, cell centres, film thickness) in it."""
    cells, trj, self_ = r["cells"], r["trajectory"], r["self"]
    if isinstance(self_.get("SystemMin"), tuple) and len(self_["SystemMin"]) == 2:
        x0, y0 = float(self_["SystemMin"][0]), float(self_["SystemMin"][1])
    else:                                     # no construction record: the cells' bounding box
        xy = np.concatenate(cells["vertices"])
        x0, y0 = float(xy[:, 0].min()), float(xy[:, 1].min())
    thick = cfg_float(r["cfg"], "media", "thickness") or 10.0
    verts = [np.asarray(v) - np.asarray([x0, y0]) for v in cells["vertices"]]
    pos = np.asarray(cells["pos"]) - np.asarray([x0, y0])

    # writer_trajectory.dat is written in the system frame (the same frame as the cells);
    # bring it into film coordinates so the recorded head positions share the film's origin
    # (writer_y then equals storage:padding-y + (t + 0.5) * TW to the last digit)
    for col, o in (("writer_x", x0), ("writer_y", y0), ("laser_center_x", x0), ("laser_center_y", y0),
                   ("field_center_x", x0), ("field_center_y", y0)):
        trj[col] = trj[col] - o
    return verts, pos, thick


def _grain_series(r, sd, opts, order):
    """Store the grain series (grains.i16 / .f32, grain_lead.f64) and the per-grain temperature (grain_T.f32) under
    sd; returns (frame interval s, frame end times, kept frames, lead, grain precision)."""
    frames = r["frames"]
    F = frames["m"].shape[0]
    # frame times: recorded on the frame's first line (TinyElements format 1) or one output
    # interval of the trajectory when the legacy frames carry no timestamp
    times = frames["time"]
    if times is not None:
        t_dt = float(np.median(np.diff(times)))
        frame_end = times
    else:
        t_dt = r["frame_dt_ns"] * 1e-9
        frame_end = frame_windows(r["trajectory"], t_dt, F)[:, 1]
    if frame_end[-1] > r["trajectory"]["time"][-1]:
        _red.log(f"  WARNING: writer_trajectory.dat ends at {r['trajectory']['time'][-1] * 1e9:4g} ns but the "
                 f"frames extend to {frame_end[-1] * 1e9:4g} ns; the trailing frames pin their head/field to the "
                 f"last row")
    keep = _keep_indices(F, opts["grain_every"])

    # grain series [frames, grains, 4] (mx, my, mz, |m|); the lead is (frame time, that
    # frame's hottest grain temperature) as the VAMPIRE grain series writes it. Rows are in
    # manifest grain order (CellID ascending), not the anchor file's order.
    M, Tg = np.concatenate([frames["m"], np.linalg.norm(frames["m"], axis=2)[..., None]], axis=2)[:, order, :], \
        np.asarray(frames["T"])[keep][:, order]
    lead = np.array([[frame_end[k], Tg[f].max()] for f, k in enumerate(keep)], np.float64)
    lead.tofile(os.path.join(sd, "grain_lead.f64"))
    gbits = int(opts["grain_precision"])
    assert gbits in (16, 32)
    gname = "grains.f32" if gbits == 32 else "grains.i16"
    with open(os.path.join(sd, gname + ".tmp"), "wb") as fh:
        for k in keep:
            row = M[k] if gbits == 32 else np.rint(np.clip(M[k], -1, 1) * 32767).astype(np.int16)
            np.ascontiguousarray(row).tofile(fh)
    os.replace(os.path.join(sd, gname + ".tmp"), os.path.join(sd, gname))

    # per-grain temperature [frames, grains] (the same kept frames as the grain series)
    if opts["grain_T"]:
        np.ascontiguousarray(Tg.astype(np.float32)).tofile(os.path.join(sd, "grain_T.f32"))
    return t_dt, frame_end, keep, lead, gbits


def _trajectory(run_dir, trj):
    """Check the writer trajectory's columns and add field_abs; returns the columns stored in traj.f32: the recorded
    writer trajectory as a fixed-column array (t s, positions nm, field T), the columns the head model
    (llb_head.MarsHead) reads, kept for the viewer's recorded overlays."""
    need = ["time", "writer_x", "writer_y", "laser_center_x", "laser_center_y",
            "field_center_x", "field_center_y", "track", "bit_id", "bit_value",
            "field_x", "field_y", "field_z"]
    missing = [c for c in need if c not in trj.get("columns", [])]
    if missing:
        raise SystemExit(f"{run_dir}: writer_trajectory.dat lacks column(s) {missing}; has {trj['columns']}")
    trj["field_abs"] = np.sqrt(trj["field_x"] ** 2 + trj["field_y"] ** 2 + trj["field_z"] ** 2)
    return ["time", "writer_x", "writer_y", "laser_center_x", "laser_center_y",
            "field_center_x", "field_center_y", "track", "field_abs", "field_z"]


def _cfg_str(cfg, section, key):
    """The text at cfg[section][key], None when absent."""
    try:
        return cfg[section][key][0]
    except (KeyError, TypeError):
        return None


def _bit_grid(run_dir, cfg, trj, sd, tcols):
    """The written bits and the tracks, by track number; stores traj.f32 (the head record, in the film coordinates
    the bits and cells are stored in). Returns a dict of the grid and what the head model needs of it.

    The intended sequence is storage:data-sequence in input.cfg, one
    B-bit stretch per track, stretch t is track t's (the sequence is track-number ordered,
    not write ordered; the trajectory's bit_value matches
    it row for row, which is checked and noted). The field is the writer's fixed unit vector,
    on while a track is written, so its sign is the written value's sign (bit 0 with the +z
    field, bit 1 with the -z); bit b of a track is the cell [x0 + b*BL, x0 + (b+1)*BL) with
    x0 = storage:padding-x, the distance MARS starts every track's bit grid past the system
    origin (the film's (0, 0)) -- the whole padding (the first bit's left edge is the origin
    + padding-x). The BL pitch is input.cfg's 25400/storage:bits-per-inch when it names it;
    writer turn-on rows are reported against the origin in head_check as the writer's offset."""
    habs = trj["field_abs"]
    sequence = re.sub(r"[^01]", "", (_cfg_str(cfg, "storage", "data-sequence") or "").replace('"', ""))
    v = _cfg_str(cfg, "storage", "bits-per-track")
    try:
        B_bits = int(float(v))
    except (TypeError, ValueError):
        B_bits = None
    on_rows = []
    for j in np.where(habs > 1e-12)[0]:
        on_rows.append((int(trj["track"][j]), int(j)))
    by_track, seen = {}, {}
    for tt, jj in on_rows:
        by_track.setdefault(tt, []).append(jj)
        seen[tt] = max(seen.get(tt, -1), int(trj["bit_id"][jj]) + 1)
    if B_bits is None and seen:
        B_bits = max(seen.values())

    # a partial run's trajectory covers only the tracks the writer has already swept. The
    # bundle still maps all the cfg's tracks: the bit origin is storage:padding-x for every
    # track (marching the whole grid past the system origin; 0 when the cfg lacks padding-x,
    # MARS's own default), and a track not yet swept is estimated entirely: y = padding-y +
    # (t+0.5)*TW from input.cfg. Track t's sequence stretch is t*B_bits either way.
    def sfloat(key):
        return cfg_float(cfg, "storage", key)
    TW_nm = 25400.0 / sfloat("tracks-per-inch") if sfloat("tracks-per-inch") else None
    BL_nm = 25400.0 / sfloat("bits-per-inch") if sfloat("bits-per-inch") else None
    pad_y = sfloat("padding-y") or 0.0
    to, to_raw = [], _cfg_str(cfg, "storage", "track-order")
    if to_raw:
        try:
            to = [int(v) for v in re.split(r"[,\s]+", to_raw.strip()) if v]
        except ValueError:
            to = []
    ntr = int(sfloat("number-of-tracks") or 0)
    tracks_all = to or (list(range(ntr)) if ntr else sorted(by_track))
    for t in sorted(by_track):
        if t not in tracks_all:
            tracks_all.append(t)
    # index everything by track number (data-sequence and storage are track-number ordered;
    # the write order only decides the time order of the trajectory). List order == number,
    # so a list position is a track index everywhere (manifest, viewer, write analysis).
    tracks_all = sorted(tracks_all)

    fits = {}
    for tt in sorted(by_track):
        rows_j = by_track[tt]
        # the first row of each bit's field-on block straddles a cell's left edge (the
        # writer stepped across the edge on the previous row); fit writer x on those rows
        # to the bit index -> the cell origin C0 (bit 0's left edge) and the pitch BL
        turn = {}
        prev_bit = None
        for j in rows_j:
            b = int(trj["bit_id"][j])
            if b != prev_bit:
                turn.setdefault(b, int(j))
                prev_bit = b
        tb = np.array(sorted(turn), dtype="float64")
        tw = trj["writer_x"][[turn[b] for b in tb]]
        m_ = None
        if len(tb) >= 5:
            m_ = np.linalg.lstsq(np.vstack([np.ones(len(tb)), tb]).T, tw, rcond=None)[0]
        fits[tt] = (m_,)
    full = [tuple(float(x) for x in m_) for m_, in fits.values() if m_ is not None]
    # the bit pitch is input.cfg's 25400/BPI when it names storage:bits-per-inch (the grid is then
    # computable from SystemMin, padding and BPI alone); the fitted turn-on slope is a fallback only
    BL_def = BL_nm if BL_nm is not None else (float(np.median([b for _, b in full])) if full else 15.0)

    # bit-cell origin: the film frame is SystemMin's (everything >= 0, no further rebase) and
    # MARS starts every track's bit grid storage:padding-x past it (the whole padding is a
    # literal shift from the system boundary, not split on both sides), so bit b of a track
    # covers [x0 + b BL, x0 + (b+1) BL) with x0 = padding-x, 0 when input.cfg names no
    # padding-x. The standard 0-based pipeline formulae read this per-track origin off the
    # hamr dict's bit_x0 (VAMPIRE's is 0); the recorded writer turn-on (the fit intercept)
    # is head-checked against it.
    pad_x_cfg = sfloat("padding-x")
    x0_bit = float(pad_x_cfg) if pad_x_cfg is not None else 0.0
    # the head record, stored the film coordinates the bits and cells are stored in
    np.ascontiguousarray(np.column_stack([trj[c] for c in tcols]).astype(np.float32)) \
        .tofile(os.path.join(sd, "traj.f32"))
    _red.log(f"  bit grid: origin storage:padding-x = {x0_bit:.3f} film nm (the film's (0, 0) is the "
             f"run's SystemMin, so all film x, y are >= 0), pitch {BL_def:.4f} nm"
             + (" (storage:bits-per-inch)" if BL_nm is not None
                else ", fitted from the recorded turn-on (input.cfg names no storage:bits-per-inch)"))
    if full:
        turn_off = float(np.median([c - x0_bit for c, _ in full]))
        _red.log(f"  writer turn-on, the recorded position where each bit's field first turns on, sits "
                 f"{turn_off:+.3f} nm from the bit origin (median across tracks)")

    est_tracks, bits, tracks_llb, origin_off = [], [], [], []
    mism, checked, sign_of = 0, 0, {}
    for tt in tracks_all:
        rows_j = by_track.get(tt)
        if rows_j is not None:
            (m_,) = fits[tt]
            if m_ is not None:
                BL_t, estimated = BL_def, False
                origin_off.append(float(m_[0]) - x0_bit)     # the recorded writer turn-on offset
            else:                                    # a sweep with too few field-on bits to fit
                BL_t, estimated = BL_def, True
            y_t = float(np.median(trj["writer_y"][rows_j]))
        else:
            if TW_nm is None:
                raise SystemExit(f"{run_dir}: track {tt} has not been written yet and input.cfg lacks "
                                 "storage:tracks-per-inch, so its y cannot be estimated")
            BL_t, estimated = BL_def, True
            y_t = pad_y + (tt + .5) * TW_nm
        if estimated:
            est_tracks.append(int(tt))
        tracks_llb.append(dict(track=int(tt), y=round(y_t, 4), estimated=estimated,
                               origin_film=round(x0_bit, 4), bit_length_nm=round(BL_t, 4)))
        for b in range(B_bits):
            k = tt * B_bits + b
            value = int(sequence[k]) if sequence and k < len(sequence) else None
            if value is not None and rows_j is not None:
                for j in rows_j:
                    if int(trj["bit_id"][j]) == b:
                        checked += 1
                        if int(trj["bit_value"][j]) != value:
                            mism += 1
                        sign_of.setdefault(value, []).append(int(np.sign(trj["field_z"][j])))
            bits.append(dict(track=int(tt), bit=int(b), value=value,
                             x0=round(x0_bit + b * BL_def, 3), x1=round(x0_bit + (b + 1) * BL_def, 3)))
    bit_sign = [int(np.median(sign_of[k])) if k in sign_of and sign_of[k] else (1 if k == 0 else -1)
                for k in (0, 1)]
    return dict(sequence=sequence, B_bits=B_bits, by_track=by_track, TW_nm=TW_nm, BL_nm=BL_nm, pad_y=pad_y, to=to,
                ntr=ntr, tracks_all=tracks_all, BL_def=BL_def, pad_x_cfg=pad_x_cfg, x0_bit=x0_bit,
                est_tracks=est_tracks, bits=bits, tracks_llb=tracks_llb, origin_off=origin_off, mism=mism,
                checked=checked, bit_sign=bit_sign)


def _input_keys(cfg):
    """input.cfg as the manifest's input dict and input units, plus the aliases the viewer's generic facts read."""
    inp, units = {}, {}
    for s, dd in cfg.items():
        for k, (v, u) in dd.items():
            inp[f"{s}:{k}"] = v
            if u:
                units[f"{s}:{k}"] = u
    if cfg.get("Integrator", {}).get("Type"):
        inp["sim:integrator"] = cfg["Integrator"]["Type"][0]
    if cfg.get("env", {}).get("temperature"):
        inp["sim:temperature"] = cfg["env"]["temperature"][0]
    inp["sim:program"] = "MARS (LLB)"
    return inp, units


def _head_model(cfg, trj, g, t_dt, size_nm, thick, lead):
    """The standard head model (e["hamr"]), its head_check and notes: input.cfg plays the VAMPIRE input's part (laser
    and field geometry, temperatures, speed, bits) and the recorded trajectory provides the head positions and field
    the model would otherwise march; llb_head.MarsHead serves the shared write analysis and transition stage from
    the record."""
    habs, by_track, B_bits, TW_nm, BL_def = trj["field_abs"], g["by_track"], g["B_bits"], g["TW_nm"], g["BL_def"]
    sequence, tracks_all, ntr, x0_bit, pad_y = g["sequence"], g["tracks_all"], g["ntr"], g["x0_bit"], g["pad_y"]
    checked, mism, pad_x_cfg, origin_off, BL_nm = g["checked"], g["mism"], g["pad_x_cfg"], g["origin_off"], g["BL_nm"]
    hamr_notes = []
    TMin = float(cfg_float(cfg, "sim", "environment-temperature", 300.0))

    def wf(key, dflt=None):
        a = cfg_float(cfg, "writer", key)
        return dflt if a is None else a

    amp = float(wf("desired-amplitude", float(habs.max()) if habs.size else 1.0))
    raw_u = (cfg.get("writer", {}).get("unit-vector", (None,)) or (None,))[0]
    uv = [float(n) for n in re.findall(r"[-+]?\d*\.?\d+", raw_u)] if raw_u else (0.0, 0.0, 1.0)
    if len(uv) > 2 and sum(c * c for c in uv) > 0:
        field_uz = uv[2] / math.sqrt(sum(c * c for c in uv))
    else:
        field_uz = 1.0
    Tmax = float(wf("peak-temperature", TMin + 450.0))
    v_head = float(wf("vx", 22.0))
    step_nm = v_head * 1e9 * t_dt
    swt = float(cfg_float(cfg, "writer", "switching-time", 1e-10))
    fwhm_x, fwhm_y = float(wf("spot-fwhm-x", 40.0)), float(wf("spot-fwhm-y", 40.0))
    box_x, box_y = float(wf("rect-width", 100.0)), float(wf("rect-height", 100.0))
    tcol = np.asarray(trj["track"])
    rows_on = np.where(habs > 1e-12)[0]
    starts = {tt: int(np.where(tcol == tt)[0][0]) for tt in by_track}
    pre = [by_track[tt][0] - starts[tt] for tt in by_track]
    nt_rec = int(round(np.median([len(r) for r in by_track.values()]))) if by_track else int(len(trj["time"]))
    nps_rec = float(np.median(trj["writer_x"][rows_on] - trj["field_center_x"][rows_on])) if len(rows_on) else None
    sp = []
    for tt in sorted(by_track):
        rt = np.where(tcol == tt)[0]
        if len(rt) > 2:
            sp.append(np.diff(trj["writer_x"][rt]) / np.diff(trj["time"][rt]) * 1e-9)    # writer x in nm, time in s -> m/s
    speed_rec = float(np.median(np.concatenate(sp))) if sp else None
    twy = {tt: float(np.median(trj["writer_y"][rows])) for tt, rows in by_track.items()}
    tw_rec = float(np.median(np.diff(sorted(twy.values())))) if len(twy) > 1 else None
    TW_h = float(TW_nm if TW_nm else (tw_rec or 15.0))
    pad_rec = float(np.median([y_t - (tt + 0.5) * TW_nm for tt, y_t in twy.items()])) if (TW_nm and twy) else float(pad_y)
    seqp = [1 if int(b) == 0 else -1 for b in sequence] if sequence else []
    seqp += [0] * (B_bits * len(tracks_all) - len(seqp))
    hamr = dict(dt=float(t_dt), eq=0, Tmin=TMin, Tmax=Tmax, Hmin=0.0, Hmax=amp, Hpeak=amp,
                field_uz=round(field_uz, 6),
                rise=max(1, int(round(swt / t_dt))), fall=max(1, int(round(swt / t_dt))),
                Lx=size_nm[0], Ly=size_nm[1], Lz=float(thick), v=v_head,
                BL=float(BL_def), TW=TW_h, pad=round(pad_rec, 4), NPS=float(wf("nps", 35.0)),
                fwhm_x=fwhm_x, fwhm_y=fwhm_y, box_x=box_x, box_y=box_y,
                sigma_x=round(fwhm_x / math.sqrt(8.0 * math.log(2.0)), 4),
                sigma_y=round(fwhm_y / math.sqrt(8.0 * math.log(2.0)), 4),
                step_nm=round(step_nm, 4), nb=max(1, int(round(BL_def / step_nm))),
                ne=int(np.median(pre)) if pre else 0, nt=nt_rec, bits_per_track=int(B_bits),
                written=int(B_bits), written_source="input.cfg storage: (MARS)",
                n_tracks=int(ntr or len(tracks_all)), laser_steps=int(len(trj["time"])),
                bit_x0=[round(x0_bit, 4)] * int(ntr or len(tracks_all)),
                sequence=seqp)
    head_check = dict()
    if checked:
        head_check["data sequence"] = dict(rows=int(checked), mism=int(mism))
    head_check["bit origin"] = dict(cfg_padding_x_nm=float(pad_x_cfg) if pad_x_cfg is not None else None,
                                    origin_nm=round(x0_bit, 4),
                                    writer_turnon_offset_nm=(round(float(np.median(origin_off)), 4)
                                                              if origin_off else None),
                                    max_track_spread_nm=(round(float(max(map(abs, origin_off))), 4)
                                                         if origin_off else 0.0))
    if BL_nm:
        head_check["bit length"] = dict(cfg_nm=round(float(BL_nm), 4), fitted_nm=round(float(BL_def), 4))
    if TW_nm and tw_rec:
        head_check["track pitch"] = dict(cfg_nm=round(float(TW_nm), 4), recorded_nm=round(tw_rec, 4))
    head_check["track padding y"] = dict(cfg_nm=float(pad_y), recorded_nm=round(pad_rec, 4))
    if speed_rec is not None:
        head_check["writer speed"] = dict(cfg_m_s=v_head, recorded_m_s=round(speed_rec, 4))
    head_check["peak temperature"] = dict(cfg_K=Tmax, recorded_K=round(float(lead[:, 1].max()), 2))
    if len(rows_on):
        head_check["field amplitude"] = dict(cfg_T=amp, recorded_T=round(float(np.median(habs[rows_on])), 4),
                                             rows=int(len(rows_on)))
        head_check["field z unit vector"] = dict(cfg=round(field_uz, 6),
                                                 recorded=round(float(np.median(trj["field_z"][rows_on] / habs[rows_on])), 6))
        head_check["field behind laser (NPS)"] = dict(cfg_nm=float(wf("nps", 0.0)), recorded_nm=round(nps_rec, 4))
        if abs(float(np.median(habs[rows_on])) - amp) / amp > 2e-3:
            hamr_notes.append(f"the median |field| on field-on rows is {float(np.median(habs[rows_on])):.4f} T but "
                              f"input.cfg desired-amplitude is {amp:g} T")
        if abs(float(np.median(trj["field_z"][rows_on] / habs[rows_on])) - field_uz) > 2e-3:
            hamr_notes.append(f"the applied field's z unit vector is "
                              f"{float(np.median(trj['field_z'][rows_on] / habs[rows_on])):.4f}, input.cfg "
                              f"unit-vector gives {field_uz:.4f}")
    if checked and mism:
        hamr_notes.append(f"{mism} of {checked} field-on rows have a bit_value that does not match "
                          "storage:data-sequence in input.cfg")
    return hamr, head_check, hamr_notes


def reduce(paths, out, name=None, opts=None):
    """Reduce one MARS/LLB run directory or a folder of them to a standard hamrvis bundle at out, one
    tab per run, for hamrvis view. Re-running replaces an earlier bundle in out."""
    runs = run_dirs(paths)
    if not runs:
        raise SystemExit(f"no MARS/LLB run directories (an input.cfg plus <media>_<k>.TinyElements) in {paths}")
    _prepare_out(out)
    manifest = dict(format="hamrvis-bundle", version=_red.FORMAT_VERSION, hamrvis_version=__version__,
                    created=time.strftime("%Y-%m-%d %H:%M:%S"),
                    name=name or os.path.basename(os.path.commonpath(runs) if len(runs) > 1 else runs[0]),
                    runs=[])
    used = set()
    for d in runs:
        rid, k = re.sub(r"[^A-Za-z0-9._-]+", "-", os.path.basename(d)) or "llb-run", 2
        while rid in used:
            rid, k = f"{rid}-{k}", k + 1
        used.add(rid)
        _red.log(f"{rid} (llb): {d}")
        sd = os.path.join(out, rid)
        os.makedirs(sd, exist_ok=True)
        manifest["runs"].append(_reduce_run(d, sd, rid, opts))
        _red._write_manifest(out, manifest)
    if opts.get("jitter", True):
        _red.jitter_stage(out, manifest, opts.get("jitter_lag", "measured"), pixel=opts.get("pixel"))
    size = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(out) for f in fs)
    _red.log(f"bundle {out}: {size / 1e6:.1f} MB")


# ---------------------------------------------------------------------------
# a quick look at one run (hamrvis inspect)
# ---------------------------------------------------------------------------

def report(run_dir):
    """Print what a MARS/LLB run holds: cells, head, tracks and bits, trajectory and frames."""
    r = read_run(run_dir)
    frames, cells, elems, traj = r["frames"], r["cells"], r["elements"], r["trajectory"]
    F = frames["m"].shape[0]
    N = len(cells["cell_ids"])

    print(f"{r['run']}: media {r['media']}, {N} cells in {r['self'].get('inSysDim')} nm "
          f"(from {r['self'].get('SystemMin')} to {r['self'].get('SystemMax')})")
    tc = elems["Tc"]
    print(f"  Tc  {tc.min():.1f}..{tc.max():.1f} K, mean {tc.mean():.1f}")
    print(f"  anchor |m|  {np.linalg.norm(elems['m'], axis=1).min():.4f}..{np.linalg.norm(elems['m'], axis=1).max():.4f}")

    t = traj["time"]
    H = np.stack([traj["field_x"], traj["field_y"], traj["field_z"]], axis=1)
    hmag = np.linalg.norm(H, axis=1)
    on = hmag > 1e-12
    if on.any():
        u = H[on][0] / hmag[on][0]
        if u[0] < 0:  # report the write-direction (+x) sign of the field
            u = -u
        signs = {}
        for v in np.unique(traj["bit_value"][on]):
            i = on & (traj["bit_value"] == v)
            a = H[i].mean(axis=0)
            signs[int(v)] = np.sign(np.dot(a / np.linalg.norm(a), u))
        lag = float(np.median(traj["laser_center_x"] - traj["field_center_x"]))
        sgn = ", ".join(f"{v} -> {'+' if signs[v] > 0 else '-'}" for v in sorted(signs))
        print(f"  head: laser at the writer position; field centre {lag:.0f} nm behind the laser; "
              f"field {hmag[on][0]:.3f} T along ({u[0]:.3f}, {u[1]:.3f}, {u[2]:.3f}), "
              f"bit value {sgn}; field on {int(on.sum())}/{len(t)} rows")
    bits = bit_sequences(traj)
    seen = []
    for v in traj["track"]:
        v = int(v)
        if v not in seen:
            seen.append(v)
    for tr in seen:
        i = (traj["track"] == tr)
        io = on & i
        b = bits.get(tr, {"bit_ids": [], "values": []})
        seq = "".join(str(int(x)) for x in b["values"])
        if io.any():
            sp = (traj["writer_x"][io][-1] - traj["writer_x"][io][0]) / (t[io][-1] - t[io][0]) / 1e9
            print(f"  track {tr} (writer_y {traj['writer_y'][i][0]:.2f} nm): field on t "
                  f"{t[io][0]*1e9:.2f}..{t[io][-1]*1e9:.2f} ns at {sp:.1f} m/s, "
                  f"bits {int(b['bit_ids'].min())}..{int(b['bit_ids'].max())}: {seq}")
        else:
            print(f"  track {tr} (writer_y {traj['writer_y'][i][0]:.2f} nm): field never on")
    print(f"  trajectory: {len(t)} rows, {(t[1] - t[0])*1e9:.2f} ns apart, "
          f"t {t[0]*1e9:.2f}..{t[-1]*1e9:.2f} ns")

    times = frames["time"]
    if times is not None:
        dt_s = float(np.median(np.diff(times))) if F > 1 else 0.0
        end = times
        clock = ("recorded on each frame's first line (the trajectory rows carry the same times row for row)")
    else:
        dt_s = r["frame_dt_ns"] * 1e-9
        end = frame_windows(traj, dt_s, F)[:, 1]
        t0 = (end[0] - dt_s) * 1e9
        clock = (f"bounded to one output interval: frame k = [{t0:.2f} + {dt_s * 1e9:g}k, "
                 f"the interval's end] ns (these frames record no timestamps)")
    print(f"  frames: {F} x {N} cells, {dt_s * 1e9:g} ns apart, t {end[0] * 1e9:.2f}..{end[-1] * 1e9:.2f} ns; "
          f"listed cells per frame {frames['listed'].min()}..{frames['listed'].max()}; frame time {clock}")
    mag = np.linalg.norm(frames["m"], axis=2)
    for k in sorted({0, F // 2, F - 1}):
        te, j = end[k], int(np.argmin(np.abs(t - end[k])))
        bit = f", bit {int(traj['bit_id'][j])}={int(traj['bit_value'][j])}" if on[j] else " (field off)"
        print(f"    frame {k:3d}: |m| {mag[k].min():.4f}..{mag[k].max():.4f}, "
              f"T {frames['T'][k].min():.1f}..{frames['T'][k].max():.1f} K, "
              f"field on {int((np.abs(frames['H_appl'][k]).max(axis=1) > 1e-9).sum())} cells"
              f" | head @ t {te*1e9:.2f} ns: x {traj['writer_x'][j]:.1f} nm, track {int(traj['track'][j])}{bit}")
