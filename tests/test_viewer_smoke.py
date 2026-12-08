"""Every scenario's bundle in a real browser: no page errors, every lane drawn; and what the page computes and prints
for a write equals what the bundle holds. Skipped without node and Playwright."""
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCEN = os.path.join(HERE, "scenarios")
sys.path.insert(0, ROOT)
from hamrvis import reduce  # noqa: E402


def have_playwright():
    return shutil.which("node") and subprocess.run(["node", "-e", "require('playwright')"], cwd=HERE,
                                                   capture_output=True).returncode == 0


def curved_lag(p, lag, dy):
    """The freeze lag at a distance dy from the track centre, as the viewer's curvedLag (bit cells curve like the
    T_f isotherm through the lag on the centre line)."""
    return math.sqrt(max(0.0, lag * lag - (p["sigma_x"] / p["sigma_y"]) ** 2 * dy * dy)) if lag else 0.0


def track_centre(p, t):
    """The centre line of track t by position, as the viewer's trackCentre (vampire.Hamr.track_centre)."""
    return p["TW"] * (t + 0.5) + p["pad"]


def windows(e):
    """A write run as the viewer shows each of its write windows (app.js windowView): the run's entry with one window's
    block laid over it, so that analysis, freezing, freeze_lag_nm and the components' rows are that window's. A write
    of one window is its own only window. Returns [(viewer run id, entry)]: "<run>@<i>" selects window i."""
    A = e.get("analysis")
    if not isinstance(A, list):
        return [(e["id"], e)]
    out = []
    for i, w in enumerate(A):
        v = dict(e, **w)
        if isinstance(e.get("jitter"), list):
            v["jitter"] = e["jitter"][i]
        if e.get("components") and w.get("components"):
            v["components"] = [dict(c, **(w["components"][k] if k < len(w["components"]) else {}))
                               for k, c in enumerate(e["components"])]
        out.append((f"{e['id']}@{i}", v))
    return out


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerSmoke(unittest.TestCase):
    def test_every_scenario_draws(self):
        for name in sorted(os.listdir(SCEN)):
            with self.subTest(name), tempfile.TemporaryDirectory() as tmp:
                out = os.path.join(tmp, "bundle")
                reduce.reduce([os.path.join(SCEN, name)], out, workers=1)
                checked = name == "chain"
                if checked:          # the Run details row shows what hamrvis verify stored
                    subprocess.run([sys.executable, "-m", "hamrvis", "verify", out], cwd=ROOT, check=True, capture_output=True)
                runs = [r["id"] for r in json.load(open(os.path.join(out, "manifest.json")))["runs"]]
                with socket.socket() as s:
                    s.bind(("127.0.0.1", 0))
                    port = s.getsockname()[1]
                view = subprocess.Popen([sys.executable, "-m", "hamrvis", "view", out, "-p", str(port), "--no-browser"],
                                        cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                try:
                    url = f"http://127.0.0.1:{port}/"
                    for _ in range(100):
                        try:
                            urllib.request.urlopen(url)
                            break
                        except OSError:
                            time.sleep(0.1)
                    r = subprocess.run(["node", "viewer_smoke.js", url] + runs, cwd=HERE, capture_output=True, text=True)
                    self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
                    M = {e["id"]: e for e in json.load(open(os.path.join(out, "manifest.json")))["runs"]}
                    for line in r.stdout.splitlines():   # the run time from the logs, in Run details and the header line
                        rid, rt = line.split(":", 1)[0], line.split("run time: ", 1)[1]
                        R = M[rid].get("run_time")
                        if R:
                            s = R["seconds"]
                            want = (f"{round(s, 1):g} s" if s < 60 else f"{int(s // 60)} min {round(s % 60)} s")   # test runs: under an hour
                            want = ("at least " if any(j["how"] != "recorded" for j in R["jobs"]) else "") + want
                            details, facts = rt.split(" || ")
                            self.assertTrue(details.startswith(want + (f" over {len(R['jobs'])} jobs" if len(R["jobs"]) > 1 else "")), (rid, details, want))
                            self.assertTrue(facts.startswith(want), (rid, facts, want))
                        else:
                            self.assertEqual(rt, "- || -", rid)
                    if checked:
                        self.assertEqual(r.stdout.count("checks, 0 differ"), len(runs), r.stdout)
                    else:          # an unverified bundle has no such row
                        self.assertEqual(r.stdout.count("(no row)"), len(runs), r.stdout)
                finally:
                    view.kill()
                    view.wait()


if __name__ == "__main__":
    unittest.main()


# ------------------------------------------------------------------------------------------------ viewer fidelity
import math  # noqa: E402
import re  # noqa: E402
from collections import Counter  # noqa: E402

import numpy as np  # noqa: E402


def scenario_tests(cls, names, check=None):
    """One test per scenario, test_scenario_<name>, so that tests/run.py can run them side by side: each reduces the
    scenario and passes the bundle to cls.check_bundle, then calls check(test, name) if given."""
    def make(name):
        def test(self):
            with tempfile.TemporaryDirectory() as tmp:
                out = os.path.join(tmp, name)
                reduce.reduce([os.path.join(SCEN, name)], out, workers=1)
                self.check_bundle(out)
            if check:
                check(self, name)
        return test
    for name in names:
        setattr(cls, "test_scenario_" + name.replace("-", "_"), make(name))


def real_bundles(test, names):
    """Bundles of real runs kept in bundles/ (git-ignored), or skip the test: none there, or HAMRVIS_QUICK set (a quicker
    run while iterating; run without it before committing)."""
    if os.environ.get("HAMRVIS_QUICK"):
        test.skipTest("HAMRVIS_QUICK: real-run bundles left out")
    found = [os.path.join(ROOT, "bundles", b) for b in names if os.path.exists(os.path.join(ROOT, "bundles", b, "manifest.json"))]
    if not found:
        test.skipTest("real-run bundles in bundles/ (git-ignored) not present")
    return found


def freezing_T(e):
    """Freezing temperature of a write run; bundles of hamrvis 1.1.0 and earlier store it as Tc."""
    return e["freezing"]["T"] if "freezing" in e else e.get("Tc")


def serve(bundle):
    """Start `hamrvis view` on a free port; returns (process, url)."""
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    view = subprocess.Popen([sys.executable, "-m", "hamrvis", "view", bundle, "-p", str(port), "--no-browser"],
                            cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    url = f"http://127.0.0.1:{port}/"
    for _ in range(100):
        try:
            urllib.request.urlopen(url)
            break
        except OSError:
            time.sleep(0.1)
    return view, url


def num(text):
    """First number in a printed value (VAMPIRE-style minus signs included)."""
    return float(re.search(r"[-−+]?\d+(\.\d+)?", text).group(0).replace("−", "-"))


class Expected:
    """What the viewer's film should show for a write run, worked out from the bundle files alone (not from app.js).
    e is the run's entry; each track is drawn and scored in its own write window (the last one that wrote it), a track
    no window wrote in the active window (index active)."""

    def __init__(self, bundle, e, active=0):
        self.e, self.p = e, e["hamr"]
        self.views = [v for _, v in windows(e)]
        self.active = self.views[active]
        self.by_track = {v["track"]: v for v in self.views} if len(self.views) > 1 else {}
        d = os.path.join(bundle, e["id"])
        nG, nF = len(e["grains"]["id"]), e["grain_series"]["frames"]
        g = np.fromfile(os.path.join(d, "grains.i16"), np.int16).reshape(nF, nG, 4)[-1].astype(np.float64) / 32767
        self.mz, self.ml = g[:, 2] * g[:, 3], g[:, 3]                    # last frame: m_z |m| and |m|
        self.gm = e.get("grain_map")
        if self.gm:
            self.gmap = np.fromfile(os.path.join(d, "grain_map.i16"), np.int16).reshape(self.gm["ny"], self.gm["nx"])
            grid = (e.get("snapshots") or {}).get("grid", {})
            self.a = self.gm.get("atom_pitch_nm") or grid.get("atom_pitch_nm") or self.gm["pitch_nm"]
            self.f = round(self.gm["pitch_nm"] / self.a)

    def view(self, t):
        """The write window track t is drawn and scored in."""
        return self.by_track.get(t, self.active)

    def row(self, g):
        """Grain g's analysis row as the film shows it: from its own track's write window."""
        t = self.active["analysis"]["grains"][g]["track"]
        return self.view(t)["analysis"]["grains"][g]

    def centre(self, i):
        """Mean position of the atom columns k = i f ... i f + f - 1 of pixel i (the reducer bins k = rint(x / a) // f)."""
        return self.a * (i * self.f + (self.f - 1) / 2)

    def cells(self, lag_of):
        """Bit cells, each track at lag_of(its write window) and in its window's T_f band."""
        p, e, out = self.p, self.e, []
        for t in range(p["n_tracks"]):
            v = self.view(t)
            T_f, lag = freezing_T(v), lag_of(v)
            half = p["sigma_y"] * math.sqrt(2 * math.log((p["Tmax"] - p["Tmin"]) / (T_f - p["Tmin"]))) if T_f and p["Tmin"] < T_f < p["Tmax"] else 0
            hw = half or p["TW"] / 2
            for b in range(p["bits_per_track"]):
                yc = p["pad"] + (t + .5) * p["TW"]

                def x0(dy):            # the left edge of bit b's cell: the cells curve like the T_f isotherm
                    return b * p["BL"] - curved_lag(p, lag, dy)

                if self.gm:
                    parts = Counter()
                    for iy in range(self.gm["ny"]):
                        dy = self.centre(iy) - yc
                        if abs(dy) <= hw:
                            xs = [ix for ix in range(self.gm["nx"]) if x0(dy) <= self.centre(ix) < x0(dy) + p["BL"]]
                            parts.update(int(k) for k in self.gmap[iy, xs] if k >= 0)
                else:
                    gx, gy, at = e["grains"]["x"], e["grains"]["y"], e["grains"]["atoms"]
                    parts = Counter({k: at[k] for k in range(len(gx)) if x0(gy[k] - yc) <= gx[k] < x0(gy[k] - yc) + p["BL"]
                                     and abs(gy[k] - yc) <= hw})
                out.append([t, b, int(np.sign(p["sequence"][t * p["bits_per_track"] + b] * p["field_uz"])), dict(parts)])
        return out

    def bits_ok(self, cells):
        ok = n = 0
        for _, _, want, parts in cells:
            if want and parts:
                n += 1
                ok += np.sign(sum(w * self.mz[k] for k, w in parts.items()) / sum(parts.values())) == want
        return ok, n

    def grains_ok(self, lag_of):
        """Erased grains matching their intended bit, each grain in its own track's window at lag_of(that window)."""
        p, ok, n = self.p, 0, 0
        for g, (x, y) in enumerate(zip(self.e["grains"]["x"], self.e["grains"]["y"])):
            a = self.row(g)
            v = self.view(a["track"])
            if v.get("track") is not None and a["track"] != v["track"]:   # a track no window wrote: not scored
                continue
            lag = lag_of(v)
            b = math.floor((x + curved_lag(p, lag, y - track_centre(p, a["track"]))) / p["BL"])
            k = a["track"] * p["bits_per_track"] + b
            want = int(np.sign((p["sequence"][k] if 0 <= b < p["bits_per_track"] and k < len(p["sequence"]) else 0) * p["field_uz"]))
            if a["category"] not in ("unheated", "empty") and want:
                n += 1
                ok += a["category"] != "undecided" and np.sign(a["final"]) == want
        return ok, n


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerFidelity(unittest.TestCase):
    """What the page computes and prints for a write equals what the bundle holds."""

    def check_bundle(self, bundle):
        M = json.load(open(os.path.join(bundle, "manifest.json"), encoding="utf-8"))
        runs = M.get("runs") or [dict(e, id=k) for k, e in M["stages"].items()]
        writes = [(k, e, i) for e in runs if e.get("analysis") and e.get("grain_series") for i, (k, _) in enumerate(windows(e))]
        view, url = serve(bundle)
        try:
            r = subprocess.run(["node", "viewer_fidelity.js", url] + [k for k, _, _ in writes], cwd=HERE, capture_output=True, text=True)
        finally:
            view.kill()
            view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        got = json.loads(r.stdout)
        for key, e, i in writes:
            X = Expected(bundle, e, i)
            for mode, lag_of in (("inferred", lambda w: w["freeze_lag_nm"]), ("none", lambda w: 0.0)):
                with self.subTest(bundle=os.path.basename(bundle), run=key, lag=mode):
                    v = got[key][mode]
                    self.assertEqual(v["lag"], lag_of(X.active))              # the active window's lag (Write analysis)
                    cells = X.cells(lag_of)
                    self.assertEqual([[t, b, w, {int(k): c for k, c in parts}] for t, b, w, parts in v["cells"]], cells)
                    facts = dict(v["facts"])
                    ok, n = X.grains_ok(lag_of)
                    self.assertEqual(facts["grains correct at end"], f"{ok} / {n} ({100 * ok / n:.0f} %)" if n else "0 / 0 (– %)")
                    ws = sorted(X.views, key=lambda w: w.get("track") or 0)   # the film's facts: every track's window
                    per = f" (track {' / '.join(str(w['track'] + 1) for w in ws)})" if len(ws) > 1 else ""
                    self.assertEqual(facts["freezing Tf" + per], " / ".join(f"{freezing_T(w):.0f} K" for w in ws))   # new bundles and 1.1.0 ones (Tc)
                    bok, bn = X.bits_ok(cells)
                    if bn:
                        self.assertEqual(facts["bits correct at end"], f"{bok} / {bn}")
                    if X.gm:
                        for x, y, g in v["hover"]:
                            # the viewer's pixel rule (pixOf, aGeo), so that a point halfway between atom rows falls alike
                            ix, iy = (math.floor((v + X.a / 2) / X.gm["pitch_nm"]) for v in (x, y))
                            self.assertEqual(g, int(X.gmap[iy, ix]), (x, y))
                    for g, rows in v["inspector"].items():
                        a, rows = X.row(int(g)), dict(rows)
                        self.assertAlmostEqual(num(rows["mz"]), X.mz[int(g)], delta=5e-4 + 1e-12)
                        self.assertAlmostEqual(num(rows["|m|"]), X.ml[int(g)], delta=5e-4 + 1e-12)
                        self.assertAlmostEqual(num(rows["final mz"]), a["final"], delta=5e-4 + 1e-12)
                        self.assertAlmostEqual(num(rows["head Bz then"]), a["B_dec"] * X.p["field_uz"], delta=5e-3 + 1e-12)
                        self.assertAlmostEqual(num(rows["Bz at grain then"]), a["Bz_dec"], delta=5e-3 + 1e-12)
                        self.assertEqual("(outside the field box)" in rows["Bz at grain then"], a["Bz_dec"] == 0 and a["B_dec"] != 0)
        return len(writes)

    def test_scenarios(self):
        n = 0
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("chain", "two-tracks", "rewrite", "write-only"):
                out = os.path.join(tmp, name)
                reduce.reduce([os.path.join(SCEN, name)], out, workers=1)
                n += self.check_bundle(out)
        self.assertGreaterEqual(n, 5)

    def test_real_bundles(self):
        found = real_bundles(self, ("h3", "h3-v1", "2x11", "h3-scale-window", "h3-scale-full"))
        for b in found:
            self.check_bundle(b)
