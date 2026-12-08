"""What the viewer prints and plots equals what the bundle holds: the clock, film tooltips, bits lane and stray field
tooltips, and the chart series (scrubber, life story, space-time, score against lag, read-back waveform), at several
frames of every run. Expected values come from the bundle files and the independent head model in
hamrvis/verify/reference.py, never from app.js. Printed numbers must agree within the digits shown, chart values to
float rounding. Skipped without node and Playwright."""
import gzip
import json
import math
import os
import re
import subprocess
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also when run as tests.<module>
from test_viewer_smoke import HERE, Expected, curved_lag, have_playwright, real_bundles, scenario_tests, serve, track_centre, windows
from hamrvis.verify.reference import Head

CAT = {"full-field": "full field", "reversal": "field reversal", "zero-field": "field off", "unheated": "not erased",
       "undecided": "undecided", "empty": "no magnetic atoms"}
NUM = re.compile(r"[-−+]?\d[\d,]*(?:\.(\d+))?")


def nums(text):
    """[(value, half a unit of the last digit shown)] of the numbers in a printed value."""
    out = []
    for m in NUM.finditer(text):
        v = float(m.group(0).replace("−", "-").replace(",", ""))
        out.append((v, 0.5 * 10.0 ** -(len(m.group(1)) if m.group(1) else 0)))
    return out


def printed(text, value, unit=1.0):
    """True if the first number of text equals value (in units of unit) to the digits shown."""
    (v, tol), = nums(text)[:1] or [(math.nan, 0)]
    return abs(v - value / unit) <= tol + 1e-9 * abs(value / unit)


def printed_time(text, t, dt, mc):
    """A time as the viewer prints it: 'MC step N', 'x ps' (2 decimals, trailing zeros dropped) or 'x ns' (3)."""
    if mc:
        return nums(text)[0][0] == round(t / dt)
    v = nums(text)[0][0]
    if text.strip().endswith("ps"):
        return abs(v - t * 1e12) <= 0.005 + 1e-9
    return abs(v - t * 1e9) <= 0.0005 + 1e-9


class Run:
    """One run of a bundle, read from its files."""

    def __init__(self, bundle, e, run=None, active=0):
        self.e, self.d = e, os.path.join(bundle, e["id"])
        self.run, self.active = run or e, active                  # the whole run entry and the active write window
        self.dt = e["dt"]
        # version 1 bundles hold no monte_carlo flag: their relax stage is Monte Carlo when its integrator is (bundle-format.md)
        self.mc = bool(e["monte_carlo"]) if "monte_carlo" in e else e["id"] == "relax" and "monte-carlo" in e["input"].get("sim:integrator", "")
        nG = len(e["grains"]["id"])
        gs = e.get("grain_series")
        if gs:
            f32 = gs.get("dtype") == "f32"
            raw = np.fromfile(os.path.join(self.d, "grains.f32" if f32 else "grains.i16"), np.float32 if f32 else np.int16)
            self.g = raw.reshape(gs["frames"], nG, 4).astype(np.float64)
            self.gs = 1.0 if f32 else 32767.0
            self.time = np.fromfile(os.path.join(self.d, "grain_lead.f64")).reshape(gs["frames"], -1)[:, 0]
        else:
            self.g = None
            snaps = (e.get("snapshots") or {}).get("frames") or []
            self.time = np.array([s["time"] for s in snaps]) if len(snaps) > 1 else np.zeros(1)
        self.steps = [int(k) for k in np.floor(self.time / self.dt + 0.5)]
        self.nF = len(self.time)
        self.head = Head(e["hamr"]) if e.get("hamr") else None
        self.gm = e.get("grain_map")
        if self.gm:
            self.gmap = np.fromfile(os.path.join(self.d, "grain_map.i16"), np.int16).reshape(self.gm["ny"], self.gm["nx"])
        sn = e.get("snapshots")
        if sn:
            G = self.grid = sn["grid"]
            self.snaps = [(s["index"], math.floor(s["time"] / self.dt + 0.5)) for s in sn["frames"]]
            self.count = np.fromfile(os.path.join(self.d, "top_count.u8"), np.uint8).reshape(G["ny"], G["nx"])
            self.minm = np.fromfile(os.path.join(self.d, "min_m.u8"), np.uint8).reshape(G["ny"], G["nx"])
            self.kinds = sn.get("components") or ["top"]           # columns of each component
            self.counts = {k: np.fromfile(os.path.join(self.d, f"{k}_count.u8"), np.uint8).reshape(G["ny"], G["nx"]) for k in self.kinds}
        if e.get("dipole"):
            P = e["dipole"]
            self.B = np.fromfile(os.path.join(self.d, "dipole.f32"), np.float32).reshape(3, P["nz"], P["ny"], P["nx"]).astype(np.float64)
        cols = e["output"]["columns"]
        f64 = e["output"].get("dtype") == "f64"
        self.out = np.fromfile(os.path.join(self.d, "output.f64" if f64 else "output.f32"), np.float64 if f64 else np.float32)
        self.out = self.out.astype(np.float64).reshape(-1, len(cols))
        self.cols = cols

    def part_m(self, part, f, g):
        """(m_z, |m|) of grain g at frame f in the grain series of a component (its own file), or of the whole grain
        (part "whole": the moment-weighted mean of the components' series)."""
        C, nG = self.e["components"], len(self.e["grains"]["id"])
        if not hasattr(self, "_parts"):
            self._parts = [self.g / self.gs] + [np.fromfile(os.path.join(self.d, c["series"]), np.int16).reshape(-1, nG, 4) / 32767 for c in C[1:]]
        if part != "whole":
            m = self._parts[int(part)][f, g]
            return m[2] * m[3], m[3]
        W = [w[g] for w in self.e["grains"]["component_moments"]]
        v = sum(w * P[f, g, :3] * P[f, g, 3] for w, P in zip(W, self._parts)) / sum(W)
        q = np.rint(np.clip(np.r_[v / (np.linalg.norm(v) or 1), np.linalg.norm(v)], -1, 1) * 32767) / 32767   # the viewer stores it as int16
        return q[2] * q[3], q[3]

    def mz(self, f, g):
        return self.g[f, g, 2] / self.gs * self.g[f, g, 3] / self.gs

    def ml(self, f, g):
        return self.g[f, g, 3] / self.gs

    def grain_at(self, x, y):
        if not self.gm:   # no grain map: the first of VAMPIRE's Voronoi outlines that holds the point (even-odd rule)
            for g, o in enumerate(self.e["grains"].get("outline") or []):
                inside = False
                for (x0, y0), (x1, y1) in zip(o, o[1:] + o[:1]):
                    if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
                        inside = not inside
                if o and inside:
                    return g
            return -1
        a = self.gm.get("atom_pitch_nm") or self.gm["pitch_nm"]
        f = round(self.gm["pitch_nm"] / a)
        ix, iy = int(np.rint(x / a)) // f, int(np.rint(y / a)) // f
        return int(self.gmap[iy, ix]) if 0 <= ix < self.gm["nx"] and 0 <= iy < self.gm["ny"] else -1

    def column(self, f, x, y, kind="top"):
        """(stored column m_z or nan, atoms, lowest |m| or None) at the snapshot nearest frame f: the columns of one
        component (kind top, cap, cap2, ...; lowest |m| only for top), or "all": every component's, atom-weighted."""
        G = self.grid
        idx = min(self.snaps, key=lambda s: abs(s[1] - self.steps[f]))[0]
        tag = self.e["snapshots"].get("dtype", "i8")
        dtype, sc, empty = {"i8": (np.int8, 127, -128), "i16": (np.int16, 32767, -32768), "f32": (np.float32, 1, None)}[tag]
        p = G["atom_pitch_nm"]
        k = round(G["pitch_nm"] / p)
        ix, iy = int(np.rint(x / p)) // k, int(np.rint(y / p)) // k
        vals = []
        for kd in (self.kinds if kind == "all" else [kind]):
            a = np.frombuffer(gzip.open(os.path.join(self.d, kd, f"{idx:08d}.{tag}.gz")).read(), dtype).reshape(3, G["ny"], G["nx"])
            v = a[2, iy, ix]
            vals.append((math.nan if (empty is not None and v == empty) or v != v else v / sc, int(self.counts[kd][iy, ix])))
        n = sum(c for _, c in vals)
        v = sum(v * c for v, c in vals if c) / n if n else math.nan
        return v, n, self.minm[iy, ix] / 255 if kind == "top" else None

    def film(self):
        """The film's expectations: every track in its own write window (tests/test_viewer_smoke.py Expected)."""
        if not hasattr(self, "_film"):
            self._film = Expected(os.path.dirname(self.d), self.run, self.active)
        return self._film

    def lag_of(self, lag):
        """The lag of each write window: lag for the active one (the lag in use), the inferred lag for the others
        (the readouts are taken with the viewer's lag mode on inferred)."""
        A = self.film().active
        return lambda w: lag if w is A else (w.get("freeze_lag_nm") or 0.0)

    def track_lag(self, t, lag):
        return self.lag_of(lag)(self.film().view(t))

    def row(self, g):
        return self.film().row(g)

    def cells(self, lag):
        """Bit cells as tests/test_viewer_smoke.py Expected.cells works them out from the bundle, cached."""
        if getattr(self, "_cells", (None,))[0] != lag:
            self._cells = (lag, self.film().cells(self.lag_of(lag)))
        return self._cells[1]

    def scores(self, lag):
        """Per grain (bit, intended, correct), each in its own track's write window at that window's lag:
        bit floor((x + lag(dy)) / BL) of its track."""
        e, p, X = self.e, self.e["hamr"], self.film()
        seq, n, res = p["sequence"], p["bits_per_track"], []
        for g, (x, y) in enumerate(zip(e["grains"]["x"], e["grains"]["y"])):
            a = X.row(g)
            v = X.view(a["track"])
            if v.get("track") is not None and a["track"] != v["track"]:   # a track no window wrote: not scored
                res.append((None, 0, False))
                continue
            gl = self.lag_of(lag)(v)
            b = math.floor((x + curved_lag(p, gl, y - track_centre(p, a["track"]))) / p["BL"])
            k = a["track"] * n + b
            want = int(np.sign((seq[k] if 0 <= b < n and k < len(seq) else 0) * p["field_uz"]))
            ok = a["category"] not in ("unheated", "undecided", "empty") and want != 0 and np.sign(a["final"]) == want
            res.append((b, want, bool(ok)))
        return res


def erased(a):
    return a["category"] not in ("unheated", "empty")


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerReadouts(unittest.TestCase):

    def check_bundle(self, bundle):
        M = json.load(open(os.path.join(bundle, "manifest.json"), encoding="utf-8"))
        runs = M.get("runs") or [dict(e, id=k) for k, e in M["stages"].items()]
        view, url = serve(bundle)
        try:
            r = subprocess.run(["node", "viewer_readouts.js", url] + [k for e in runs for k, _ in windows(e)], cwd=HERE,
                               capture_output=True, text=True)
        finally:
            view.kill()
            view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        got = json.loads(r.stdout)
        byid = {e["id"]: e for e in runs}
        for e0 in runs:
            if not M.get("runs"):   # version 1: read compares with write
                e0.setdefault("ref", "write" if e0["id"] == "read" and "write" in byid else None)
            for i, (key, e) in enumerate(windows(e0)):
                R = Run(bundle, e, e0, i)
                v = got[key]
                bad = []
                self.check_frames(R, byid, v, bad)
                self.check_charts(R, v, bad)
                with self.subTest(bundle=os.path.basename(bundle), run=key):
                    self.assertEqual(bad[:12], [], f"{len(bad)} readouts differ")
        return len(runs)

    # ---------------------------------------------------------------- printed values
    def check_frames(self, R, byid, v, bad):
        e, h = R.e, R.head
        lag = v["lag"] or 0.0
        sc = R.scores(lag) if e.get("analysis") and h else None
        for fr in v["frames"]:
            f, step = fr["f"], R.steps[fr["f"]]
            clock = dict(fr["clock"])
            if R.nF > 1:
                a, b = clock["t"].split(" / ")
                if not (printed_time(a, R.time[f], R.dt, R.mc) and printed_time(b, R.time[-1], R.dt, R.mc)):
                    bad.append(("clock t", f, clock["t"], R.time[f]))
            if h:
                hx, _, on, _, _ = h.at(step)
                if (clock["laser x"] == "off") == on or (on and not printed(clock["laser x"], hx)):
                    bad.append(("clock laser x", f, clock["laser x"], hx, on))
                bt = h.bit(step)
                want_bit = f"{bt[1] + 1} / {e['hamr']['bits_per_track']}" if bt else "–"
                if clock["bit"] != want_bit:
                    bad.append(("clock bit", f, clock["bit"], want_bit))
                Bz = h.field(step) * e["hamr"]["field_uz"]
                if not (clock["Bz head"] == "0 T" if Bz == 0 else printed(clock["Bz head"], Bz)):
                    bad.append(("clock Bz", f, clock["Bz head"], Bz))
            for view, tips in fr["tips"].items():
                for x, y, rows in tips:
                    self.check_tip(R, sc, lag, f, view, x, y, rows, bad)
            for x, rows in fr.get("bits", []):
                self.check_bits(R, sc, lag, f, x, dict(rows), bad)
            for x, y, rows in fr.get("bmap", []):
                rows, P = dict(rows), e["dipole"]
                cx, cy = (P.get("cell_nm_xyz") or [P["cell_nm"]] * 3)[:2]
                ix, iy, z = math.floor(x / cx), math.floor(y / cy), fr["wave"]["z"]
                for c, k in enumerate(("Bx", "By", "Bz")):
                    if not printed(rows[k], R.B[c, z, iy, ix] * 1e3):
                        bad.append(("stray field tip", k, x, y, rows[k], R.B[c, z, iy, ix] * 1e3))
            if fr.get("wave"):
                W, P = fr["wave"], e["dipole"]
                cy = (P.get("cell_nm_xyz") or [P["cell_nm"]] * 3)[1]
                rows_in = [iy for iy in range(P["ny"] - 1) if abs((iy + .5) * cy - W["ysec"]) <= W["rw"] / 2]
                want = R.B[2, W["z"], rows_in, :P["nx"] - 1].sum(0) / max(len(rows_in), 1)
                if len(W["v"]) != P["nx"] - 1 or np.abs(np.array(W["v"]) - want).max() > 1e-12:
                    bad.append(("read-back waveform", f))
                fb = fr.get("fbits")
                if fb and fb.get("bits"):   # bits read: the waveform at each bit centre, split midway between the two levels
                    self.bits_read_checked = getattr(self, "bits_read_checked", 0) + 1
                    wr = byid[e["ref"]] if e.get("ref") else e
                    BL, wlag, cx = wr["hamr"]["BL"], wr["freeze_lag_nm"], (P.get("cell_nm_xyz") or [P["cell_nm"]] * 3)[0]
                    xs = (np.arange(P["nx"] - 1) + .5) * cx
                    for c in fb["bits"]:
                        if abs(c["x"] - ((c["b"] + .5) * BL - wlag)) > 1e-9 or abs(c["v"] - np.interp(c["x"], xs, want)) > 1e-12:
                            bad.append(("bit read: sample", f, c["b"]))
                    vs = np.array([c["v"] for c in fb["bits"]])
                    th = vs.mean()
                    for _ in range(50):
                        if not ((vs > th).any() and (vs <= th).any()):
                            break
                        th = (vs[vs > th].mean() + vs[vs <= th].mean()) / 2
                    if abs(th - fb["th"]) > 1e-12 or any((1 if c["v"] > th else -1) != c["fd"] for c in fb["bits"]):
                        bad.append(("bit read: threshold or direction", f, th, fb["th"]))

    def check_tip(self, R, sc, lag, f, view, x, y, rows, bad):
        e, h, got = R.e, R.head, dict(rows)
        want = {}
        xs = nums(got.get("x, y", ""))
        if len(xs) != 2 or abs(xs[0][0] - x) > xs[0][1] + 1e-9 or abs(xs[1][0] - y) > xs[1][1] + 1e-9:
            bad.append(("tip x, y", view, x, y, got.get("x, y")))
        if view == "atoms" or view.startswith("atoms|"):
            kind = view.split("|")[2] if "|" in view else "top"
            C = e.get("components") or []
            many, name = len(C) > 1, next((c["name"] for c in C if c.get("dir", "top") == kind), "")
            mzc, n, low = R.column(f, x, y, kind)
            who = "" if not many or kind == "all" else f"{name} "
            want[f"{who}column mz"] = ("–" if mzc != mzc else mzc)
            want[(("magnetic" if kind == "all" else name) + " atoms in column") if many else "atoms in column"] = n
            if low is not None:
                want["lowest column |m|"] = low
        if h:
            want["laser T now"] = h.T(x, y, R.steps[f])
            want["peak laser T"] = h.peak_T(x, y)
        g = R.grain_at(x, y)
        if view == "cells" and sc is not None:
            p = e["hamr"]
            t = min(p["n_tracks"] - 1, max(0, math.floor((y - p["pad"]) / p["TW"])))
            tl = R.track_lag(t, lag)                                   # the track's own write window
            b = math.floor((x + curved_lag(p, tl, y - (p["pad"] + (t + .5) * p["TW"]))) / p["BL"])
            if 0 <= b < p["bits_per_track"]:
                _, _, w, parts = R.cells(lag)[t * p["bits_per_track"] + b]
                m = sum(c * R.mz(f, k) for k, c in parts.items()) / sum(parts.values()) if parts else 0.0
                want[f"bit {b + 1} mean mz"] = (m, "" if not w else "✓" if np.sign(m) == w and parts else "✗")
        if g >= 0:
            want["grain"] = e["grains"]["id"][g]
            for k, c in enumerate(e.get("components") or []):
                if k and e["grains"].get("component_atoms"):
                    want[f"{c['name']} atoms"] = e["grains"]["component_atoms"][k][g]
            part = view.split("|")[1] if view.startswith("atoms|") else None
            apart = (e.get("grain_series") or {}).get("components") == "apart"
            if R.g is not None and part not in (None, "0") and apart:
                want["mz"], want["|m|"] = R.part_m(part, f, g)        # the grain series of the component selected
            elif R.g is not None and part not in (None, "whole") and not apart and len(e.get("components") or []) > 1:
                pass                                                  # a component without a series of its own
            elif R.g is not None:
                want["mz"], want["|m|"] = R.mz(f, g), R.ml(f, g)
            if part not in (None, "0", "whole") and sc is not None:
                want["outcome"] = None          # the component's own analysis: test_viewer_components checks it
            elif sc is not None:
                a, (_, w, ok) = R.row(g), sc[g]
                lab = CAT[a["category"]]
                want["outcome"] = lab if not erased(a) or a["category"] == "undecided" or not w else ("✓ " if ok else "✗ ") + lab
            elif e.get("analysis"):
                want["outcome"] = None          # analysis without a head model (not expected); compared loosely
        missing = set(want) ^ (set(got) - {"x, y"})
        if missing:
            bad.append(("tip rows", view, f, x, y, sorted(missing)))
            return
        for k, w in want.items():
            s = got[k]
            if isinstance(w, tuple):
                ok = printed(s, w[0]) and s.endswith(w[1])
            elif isinstance(w, str):
                ok = s == w
            elif w is None:
                ok = True
            elif k == "grain":
                ok = s == str(w)
            else:
                ok = printed(s, w)
            if not ok:
                bad.append(("tip", view, f, x, y, k, s, w))

    def check_bits(self, R, sc, lag, f, x, got, bad):
        e, p = R.e, R.e["hamr"]
        lag = R.track_lag(0, lag)                                      # the bits tip is on track 1, in its own window
        b = math.floor((x + lag) / p["BL"])
        if not 0 <= b < p["bits_per_track"]:
            if got:
                bad.append(("bits tip outside the bits", x, got))
            return
        an = [R.row(g) for g in range(len(e["grains"]["x"]))]
        gs = [g for g, a in enumerate(an) if erased(a) and sc[g][1] and a["track"] == 0 and sc[g][0] == b]
        w = int(np.sign(p["sequence"][b] * p["field_uz"]))
        written = f == R.nF - 1 or any(an[g].get("decision_step") is not None and an[g]["decision_step"] <= R.steps[f] for g in gs)
        now = sum(np.sign(R.mz(f, g)) == sc[g][1] for g in gs)
        end = sum(sc[g][2] for g in gs)
        want = {"bit": f"{b + 1} / {p['bits_per_track']}", "intended": "up (+z)" if w > 0 else "down (−z)" if w < 0 else "no field"}
        at = next((k for k in got if k.startswith("✓ at ") and k != "✓ at end"), None)
        lo, hi = (n for n, _ in nums(got.get("x", "")))
        checks = [got.get("bit") == want["bit"], got.get("intended") == want["intended"],
                  abs(lo - (b * p["BL"] - lag)) <= 0.05 + 1e-9, abs(hi - ((b + 1) * p["BL"] - lag)) <= 0.05 + 1e-9,
                  ("written" in got) == (not written), at is not None and got[at] == f"{now} / {len(gs)}",
                  got.get("✓ at end") == f"{end} / {len(gs)}"]
        if not all(checks):
            bad.append(("bits tip", f, x, got, want, now, end, len(gs), checks))

    # ---------------------------------------------------------------- chart series
    def check_charts(self, R, v, bad):
        e, h = R.e, R.head
        S = v["scrub"]
        if S:
            cols = R.cols
            ci = lambda n: next((i for i, c in enumerate(cols) if c.endswith(n)), -1)
            iz, il, tc = ci("M_norm_z"), ci("M_norm_l"), cols.index("Real_time") if "Real_time" in cols else -1
            rows, t1 = len(R.out), (R.time[-1] or 1)
            tOf = (lambda r: R.out[r, tc]) if tc >= 0 else (lambda r: r / rows * t1)
            val = {"M_l": lambda r: R.out[r, il], "M_z": lambda r: R.out[r, iz] * (R.out[r, il] if il >= 0 else 1)}
            for c in (e.get("components") or []) if len(e.get("components") or []) > 1 else []:   # each component's M_z from output:material-magnetisation, weighted by atoms x moment
                parts = [(cols.index(f"m{t}M_norm_z"), cols.index(f"m{t}M_norm_l"), n * mu) for t, n, mu in zip(c["types"], c["material_atoms"], c["moments"])
                         if f"m{t}M_norm_z" in cols]
                val[f"M_z {c['name']}"] = lambda r, P=parts: sum(w * R.out[r, a] * R.out[r, b] for a, b, w in P) / sum(w for *_, w in P)
            for s in S["series"]:
                fn = val[s["key"]]
                if S["mode"] == "rows":
                    step = max(1, math.floor(rows / (S["w"] * 2)))
                    want = [[r, tOf(r), fn(r)] for r in range(0, rows, step)]
                    if len(want) != len(s["pts"]) or any(a[0] != b[0] or abs(a[1] - b[1]) > 1e-24 or abs(a[2] - b[2]) > 1e-12 for a, b in zip(want, s["pts"])):
                        bad.append(("scrubber", s["key"], "rows"))
                else:
                    n = math.ceil(S["w"]) + 1
                    lo, hi = np.full(n, np.inf), np.full(n, -np.inf)
                    for r in range(rows):
                        k = max(0, min(n - 1, math.floor(tOf(r) / t1 * S["w"])))
                        lo[k], hi[k] = min(lo[k], fn(r)), max(hi[k], fn(r))
                    want = [[k, lo[k], hi[k]] for k in range(n) if hi[k] >= lo[k]]
                    if len(want) != len(s["pts"]) or any(a[0] != b[0] or abs(a[1] - b[1]) > 1e-12 or abs(a[2] - b[2]) > 1e-12 for a, b in zip(want, s["pts"])):
                        bad.append(("scrubber", s["key"], "min/max per pixel"))
        for st in v["story"]:
            g, gx, gy = st["g"], e["grains"]["x"][st["g"]], e["grains"]["y"][st["g"]]
            f0, f1 = 0, R.nF - 1
            if h and not st["all"]:
                best, bf = 0, 0
                for f in range(0, R.nF, 2):
                    T = h.T(gx, gy, R.steps[f])
                    if T > best:
                        best, bf = T, f
                p = e["hamr"]
                half = math.floor(3 * p["sigma_x"] / p["v"] * 1e-9 / ((R.time[1] - R.time[0]) or 1e-12) + 0.5)
                f0, f1 = max(0, bf - half), min(R.nF - 1, bf + 2 * half)
            pst = max(1, (f1 - f0) // 300)
            if (st["f0"], st["f1"], st["pst"]) != (f0, f1, pst):
                bad.append(("life story window", g, st["all"], (st["f0"], st["f1"], st["pst"]), (f0, f1, pst)))
                continue
            fs = range(f0, f1 + 1, pst)
            fn = {"T": lambda f: h.T(gx, gy, R.steps[f]), "m": lambda f: R.ml(f, g), "mz": lambda f: R.mz(f, g),
                  "Bz": lambda f: h.field(R.steps[f]) * e["hamr"]["field_uz"] if h.in_box(gx, gy, R.steps[f]) else 0.0}
            keys = (["T"] if h else []) + ["m", "mz"] + (["Bz"] if h else [])
            if [P["key"] for P in st["panels"]] != keys:
                bad.append(("life story panels", g, [P["key"] for P in st["panels"]]))
                continue
            for P in st["panels"]:
                if [q[0] for q in P["pts"]] != list(fs) or any(abs(q[1] - fn[P["key"]](q[0])) > 1e-9 * max(1, abs(q[1])) for q in P["pts"]):
                    bad.append(("life story", g, st["all"], P["key"]))
        if v["st"]:
            an = [R.row(g) for g in range(len(e["grains"]["id"]))] if e.get("analysis") else None   # each grain's own track's window
            rows = [g for g in range(len(e["grains"]["id"])) if not an or erased(an[g])]
            rows.sort(key=lambda g: (an[g]["track"] if an else 0, e["grains"]["x"][g]))
            if v["st"]["rows"] != rows:
                bad.append(("space-time rows", v["st"]["rows"][:8], rows[:8]))
            elif h:
                if v["st"]["pass"] != [h.pass_step(e["grains"]["x"][g], an[g]["track"] if an else 0) for g in rows]:
                    bad.append(("space-time laser passes",))
                if an and v["st"]["dec"] != [an[g].get("decision_step") for g in rows]:
                    bad.append(("space-time decision ticks",))
        if v["lagscan"]:
            p, inf = e["hamr"], e.get("freeze_lag_nm") or 0
            xmax = max(3 * p["BL"], 2 * inf, (v["lag"] or 0) * 1.2, 1)
            an = e["analysis"]["grains"]
            for i, (l, ok, n, out) in enumerate(v["lagscan"]):
                sc = R.scores(i / 150 * xmax)
                m = [g for g, a in enumerate(an) if erased(a)]
                w = [g for g in m if sc[g][1]]
                want = (sum(sc[g][2] for g in w), len(w), len(m) - len(w))
                if abs(l - i / 150 * xmax) > 1e-12 or (ok, n, out) != want:
                    bad.append(("score against lag", l, (ok, n, out), want))
                    break

    # ---------------------------------------------------------------- bundles
    def test_real_bundles(self):
        found = real_bundles(self, ("h3", "h3-v1", "2x11", "h3-scale-window", "h3-scale-full"))
        for b in found:
            self.check_bundle(b)


def _bits_read(test, name):
    if name in ("chain", "rewrite"):            # their read-backs have bits read
        test.assertGreater(getattr(test, "bits_read_checked", 0), 0)


scenario_tests(ViewerReadouts, ("chain", "two-tracks", "rewrite", "continuous", "llg-relax", "capped", "capped-grains", "three-layers"), _bits_read)


if __name__ == "__main__":
    unittest.main()
