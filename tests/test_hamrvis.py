"""Tests for hamrvis: python3 -m unittest discover tests  (from the repository root)

fixture-run/ is a tiny granular HAMR write made by VAMPIRE (3 bits, 2624 atoms, 11 binary snapshots, output with
B_applied); regenerate it with tests/make_fixture.sh if the formats change. fixture-leadin/ is the same film with a
lead-in (half a bit + NPS) longer than a bit and two tracks, made by VAMPIRE before its bit loop was fixed: it reports
6 bits but writes 4 (see its log). fixture-leadin-fixed is the same input run by the fixed VAMPIRE: all 6 bits.
scenarios/ holds folders of chained runs (MC relax, writes, reads, a write split over two jobs, ...) made by
tests/make_scenarios.py; the tests reduce each folder as a whole. They also cover two tracks with field-free bits,
a continuous (grain-less) film, text snapshots, one data file per MPI process, custom file names with other
units, and caps over the grains (continuous, or in each grain's column) with tracks written in another order. tests/fidelity/ checks bundles against an independent reader of the raw files.
"""
import base64
import contextlib
import functools
import gzip
import http.server
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

from hamrvis import export, inspect, reduce, runs, serve, vampire as vp
from hamrvis.verify import check
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_viewer_smoke import windows  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "fixture-run")
LEADIN = os.path.join(HERE, "fixture-leadin")
LEADIN_FIXED = os.path.join(HERE, "fixture-leadin-fixed")
RUN_T0 = os.path.join(HERE, "fixture-t0")    # 0 K time series: snapshot and grain.txt share step 0
APP = os.path.join(HERE, "..", "hamrvis", "viewer", "app.js")
SCEN = os.path.join(HERE, "scenarios")


def read_coords(path):
    """(type, xyz, grain) of a whole coordinate file."""
    parts = list(vp.coord_chunks(path))
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(3))


def read_grain_file(run_dir, n_grains):
    """({name: column}, float64 [frames, grains, 4]) of a whole grain.txt."""
    names, rows = vp.grain_rows(run_dir, n_grains)
    d = np.array(list(rows))
    return {n: d[:, i] for i, n in enumerate(names)}, d[:, len(names):].reshape(len(d), n_grains, 4)


class FieldModel(unittest.TestCase):
    def test_matches_vampire_output(self):
        for run in (RUN, LEADIN, LEADIN_FIXED):
            h = vp.Hamr(run)
            cols, out = vp.read_output(run)
            steps = np.rint(out[:, cols.index("Real_time")] / h.dt).astype(int)
            np.testing.assert_allclose(h.field(steps), out[:, cols.index("B_applied")], atol=1e-12, err_msg=run)

    def test_bits_lost_to_a_long_lead_in(self):
        # the last bit of each track is never written and the second track is written on the first (log: y = 1.25 nm)
        h = vp.Hamr(LEADIN)
        self.assertEqual((h.n_tracks, h.bits_per_track, h.written), (2, 3, 2))
        self.assertEqual(h.sequence, [-1, 1, 0, -1, 1, 0])
        self.assertEqual(h.track_y(1), h.track_y(0))
        self.assertAlmostEqual(h.track_y(0), 1.25)
        self.assertEqual(vp.Hamr(RUN).written, 3)

    def test_fixed_bit_loop_writes_every_bit(self):
        # the same input run by the fixed VAMPIRE: every bit written, the second track at its own y (log: 3.75 nm)
        h = vp.Hamr(LEADIN_FIXED)
        self.assertEqual((h.n_tracks, h.bits_per_track, h.written), (2, 3, 3))
        self.assertEqual(h.sequence, [-1, 1, -1, 1, -1, 1])
        self.assertAlmostEqual(h.track_y(0), 1.25)
        self.assertAlmostEqual(h.track_y(1), 3.75)

    def test_default_peak_is_hmax_minus_hmin(self):
        # VAMPIRE's defaults are Hmax = +1 T, Hmin = -1 T, so an input that sets neither writes at 2 T
        with tempfile.TemporaryDirectory() as d:
            text = open(os.path.join(RUN, "input")).read()
            text = re.sub(r"sim:(minimum|maximum)-applied-field-strength.*\n", "", text)
            open(os.path.join(d, "input"), "w").write(text)
            self.assertEqual(vp.Hamr(d).Hpeak, 2.0)


class TrackRules(unittest.TestCase):
    """Tracks, bits and sequence as src/hamr/initialize.cpp and bit_sequence.cpp decide them."""

    def hamr(self, **keys):
        text = open(os.path.join(RUN, "input")).read()
        for k, v in keys.items():
            text = re.sub(rf"hamr:{k}\s*=.*\n", "", text) + (f"hamr:{k} = {v}\n" if v is not None else "")
        with tempfile.TemporaryDirectory() as d:
            open(os.path.join(d, "input"), "w").write(text)
            return vp.Hamr(d)

    def test_tracks_fit_the_film(self):
        # 12 x 6 nm film, 3 nm bits: 3 bits per track; 2.5 nm tracks fit twice, so 6 bits give 2 tracks
        h = self.hamr(**{"track-size": "2.5 !nm", "number-of-bits": 6})
        self.assertEqual((h.n_tracks, h.bits_per_track, len(h.sequence)), (2, 3, 6))
        # 9 bits still only fit 2 tracks: the sequence is cut to 6
        h = self.hamr(**{"track-size": "2.5 !nm", "number-of-bits": 9})
        self.assertEqual((h.n_tracks, len(h.sequence)), (2, 6))

    def test_user_sequence_padded_with_zero_bits(self):
        h = self.hamr(**{"bit-sequence-type": "user-defined", "bit-sequence": "1,1", "number-of-bits": 3})
        self.assertEqual(h.sequence, [1, 1, 0])
        self.assertEqual(h.field(np.array([h.eq + h.ne + 2 * h.nb + 5]))[0], 0.0)   # field off in a 0 bit

    def test_grain_columns_follow_the_input(self):
        with tempfile.TemporaryDirectory() as d:
            for f in ("grain.txt", "m.mat"):
                shutil.copy(os.path.join(RUN, f), d)
            text = open(os.path.join(RUN, "input")).read().replace("grain:real-time", "grain:time-steps")
            open(os.path.join(d, "input"), "w").write(text)
            cols, m = read_grain_file(d, 9)
            self.assertEqual(list(cols), ["step"])
            self.assertEqual(m.shape[1:], (9, 4))


class WindowSnapshots(unittest.TestCase):
    """Window snapshots (hamr:active-window): a series built from fixture-run in which each snapshot after the first
    takes only the atoms of a few ranges from the run (the rest keep their spins), written once as full snapshots
    and once as window snapshots holding just those ranges, as VAMPIRE writes them."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.full, cls.window = (os.path.join(cls.tmp, d) for d in ("full", "window"))
        for d in (cls.full, cls.window):
            shutil.copytree(RUN, d, ignore=shutil.ignore_patterns("spins-*"))
        cls.truth, state = [], None
        for k, (idx, _, files, _) in enumerate(vp.snapshots(RUN)):
            new = vp.read_spins(files[0])
            n = len(new)
            ranges = [] if state is None else [(k * 37 % n, min(50, n - k * 37 % n)), (n // 2, n // 3)]
            if state is None:
                state = new.copy()
            for a, c in ranges:
                state[a:a + c] = new[a:a + c]
            cls.truth.append(state.copy())
            meta = open(files[0][:-4] + "meta").read()
            name = f"spins-{idx:08d}"
            for d, window in ((cls.full, False), (cls.window, 0 < k < 10)):
                with open(os.path.join(d, name + ".meta"), "w") as f:
                    f.write(meta + "Spin data: window\n" if window else meta)
                with open(os.path.join(d, name + ".data"), "wb") as f:
                    if window:
                        np.array([n, len(ranges)], np.uint64).tofile(f)
                        np.array(ranges, np.uint64).tofile(f)
                        np.concatenate([state[a:a + c] for a, c in ranges]).tofile(f)
                    else:
                        np.array([n], np.uint64).tofile(f)
                        state.tofile(f)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_series_rebuilds_every_snapshot(self):
        snaps = vp.snapshots(self.window)
        self.assertEqual([w for *_, w in snaps], [False] + [True] * 9 + [False] * (len(snaps) - 10))
        for (idx, _, spins), truth in zip(vp.spin_series(snaps), self.truth):
            np.testing.assert_array_equal(spins[0], truth, err_msg=f"snapshot {idx}")

    def test_reduce_same_as_full_snapshots(self):
        out = {}
        for name, run in (("full", self.full), ("window", self.window)):
            out[name] = os.path.join(self.tmp, "bundle-" + name)
            reduce.reduce([run], out[name], workers=2)
        compared = 0
        full, window = os.path.join(out["full"], "full"), os.path.join(out["window"], "window")   # run folders
        for dp, _, files in os.walk(full):
            for f in files:
                a = os.path.join(dp, f)
                b = os.path.join(window, os.path.relpath(a, full))
                read = (lambda p: gzip.decompress(Path(p).read_bytes())) if f.endswith(".gz") else (lambda p: Path(p).read_bytes())
                self.assertEqual(read(a), read(b), msg=os.path.relpath(a, full))
                compared += 1
        self.assertGreater(compared, 10)


class Reduce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.bundle = os.path.join(cls.tmp, "bundle")
        reduce.reduce([RUN], cls.bundle, workers=2)
        cls.man = json.load(open(os.path.join(cls.bundle, "manifest.json")))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_manifest(self):
        e = self.man["runs"][0]
        self.assertEqual(len(e["snapshots"]["frames"]), len(vp.snapshots(RUN)))
        self.assertEqual(len(e["grains"]["id"]), 9)
        self.assertEqual(e["hamr"]["bits_per_track"], 3)
        self.assertNotIn("outline", e["grains"])      # shapes come from the atoms, not grain_shapes.txt

    def test_grain_map_matches_atoms(self):
        # every column of the map holds the grain of its magnetic atoms
        e = self.man["runs"][0]
        M = e["grain_map"]
        gm = np.fromfile(os.path.join(self.bundle, "fixture-run", "grain_map.i16"), np.int16).reshape(M["ny"], M["nx"])
        typ, xyz, g = read_coords(vp.coord_files(RUN)[0])
        mag = np.isin(typ, e["magnetic_types"])
        ix = np.rint(xyz[mag, 0] / (M["pitch_nm"] * 10)).astype(int) % M["nx"]
        iy = np.rint(xyz[mag, 1] / (M["pitch_nm"] * 10)).astype(int) % M["ny"]
        index = {gid: i for i, gid in enumerate(e["grains"]["id"])}
        np.testing.assert_array_equal(gm[iy, ix], [index[v] for v in g[mag]])
        self.assertEqual(M["mixed_columns"], 0)
        self.assertEqual(int((gm >= 0).sum()), len(set(zip(iy, ix))))

    def test_snapshots_match_grain_txt(self):
        # one step apart (snapshots are written one step after the grain row): small but non-zero differences
        c = self.man["runs"][0]["checks"]
        self.assertEqual(c["grain_txt_one_step_earlier"]["n"], len(vp.snapshots(RUN)) - 2)
        self.assertLess(c["column_rounding_max"], 0.5 / 127 + 1e-6)

    def test_snapshot_reading_exact_at_same_step(self):
        with tempfile.TemporaryDirectory() as d:
            reduce.reduce([RUN_T0], os.path.join(d, "b"), workers=1)
            c = json.load(open(os.path.join(d, "b", "manifest.json")))["runs"][0]["checks"]
        self.assertGreaterEqual(c["grain_txt_same_step"]["n"], 1)
        self.assertLess(c["grain_txt_same_step"]["max_diff"], 1e-5)   # grain.txt prints 6 significant digits

    def test_column_average_matches_spins(self):
        e = self.man["runs"][0]
        G = e["snapshots"]["grid"]
        idx, _, files, _ = vp.snapshots(RUN)[-1]
        q = np.frombuffer(gzip.open(os.path.join(self.bundle, "fixture-run", "top", f"{idx:08d}.i8.gz")).read(), np.int8)
        q = q.reshape(3, G["ny"], G["nx"])
        typ, xyz, _ = read_coords(vp.coord_files(RUN)[0])
        s = vp.read_spins(files[0])
        mag = np.isin(typ, e["magnetic_types"])
        ix = np.rint(xyz[mag, 0] / (G["pitch_nm"] * 10)).astype(int) % G["nx"]
        iy = np.rint(xyz[mag, 1] / (G["pitch_nm"] * 10)).astype(int) % G["ny"]
        n = np.zeros((G["ny"], G["nx"]))
        sz = np.zeros((G["ny"], G["nx"]))
        np.add.at(n, (iy, ix), 1)
        np.add.at(sz, (iy, ix), s[mag, 2])
        filled = n > 0
        np.testing.assert_allclose(q[2][filled] / 127, sz[filled] / n[filled], atol=0.5 / 127 + 1e-9)
        self.assertTrue((q[2][~filled] == -128).all())

    def test_analysis(self):
        a = self.man["runs"][0]["analysis"]["grains"]
        self.assertEqual(len(a), 9)
        cats = {g["category"] for g in a}
        self.assertTrue(cats <= {"full-field", "reversal", "zero-field", "unheated", "undecided", "empty"})
        for g in a:
            if g["category"] in ("full-field", "reversal", "zero-field"):
                self.assertIn("decision_step", g)

    def test_folder_scan_skips_non_runs(self):
        with tempfile.TemporaryDirectory() as d:
            os.symlink(RUN, os.path.join(d, "write"))
            os.makedirs(os.path.join(d, "src"))
            shutil.copy(os.path.join(RUN, "input"), os.path.join(d, "src"))     # an input copy that never ran
            self.assertEqual([os.path.basename(r) for r in runs.candidates([d])], ["write"])

    def test_export(self):
        out = os.path.join(self.tmp, "page.html")
        export.export(self.bundle, out, grain_step=2)
        html = open(out, encoding="utf-8").read()
        self.assertIn("window.HV_EMBED=", html)
        self.assertNotIn('src="app.js"', html)

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_model_matches_python(self):
        # the viewer's JavaScript port of the head / field / temperature model must agree with vampire.py
        src = open(APP, encoding="utf-8").read()
        model = bit_helpers(src) + src[src.index("function Model(p)"):src.index("// ---", src.index("function Model(p)"))]
        for run in (RUN, LEADIN):
            h = vp.Hamr(run)
            steps = list(range(0, h.eq + h.laser_steps + 50, 37))
            js = model + f"""
                const m = Model({json.dumps(h.params())});
                console.log(JSON.stringify({json.dumps(steps)}.map(s => {{ const hd = m.head(s);
                  return [hd.x, hd.y, hd.on ? 1 : 0, m.field(s), m.T(4.0, 2.5, s)]; }})));"""
            res = np.array(json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout))
            x, y, on = h.head(steps)
            np.testing.assert_allclose(res[:, 0][on], x[on], atol=1e-9)
            np.testing.assert_allclose(res[:, 1][on], y[on], atol=1e-9)
            np.testing.assert_array_equal(res[:, 2].astype(bool), on)
            np.testing.assert_allclose(res[:, 3], h.field(steps), atol=1e-12)
            np.testing.assert_allclose(res[:, 4], h.temperature(4.0, 2.5, np.array(steps)), atol=1e-9)


class RunDiscovery(unittest.TestCase):
    """Runs are found, ordered and typed from their own files, whatever mix a folder holds."""

    def found(self, name):
        return [(r.id, r.type, [os.path.basename(d) for d in r.dirs]) for r in runs.find([os.path.join(SCEN, name)])]

    def test_types_and_order(self):
        self.assertEqual(self.found("chain"), [("relax", "monte-carlo", ["relax"]), ("write", "hamr", ["write"]),
                                               ("read", "dipole-read", ["read"])])
        self.assertEqual(self.found("write-only"), [("write", "hamr", ["write"])])
        self.assertEqual([t for _, t, _ in self.found("rewrite")], ["hamr", "dipole-read", "hamr", "dipole-read"])
        self.assertEqual(self.found("llg-relax"), [("anneal", "generic", ["anneal"]), ("write", "hamr", ["write"])])

    def test_renamed_tables_are_found(self):
        # a job script that keeps each job's tables apart renames output and grain.txt (here to *.segment1): the output
        # table is known by its header, grain.txt (no header) as the one file named grain.txt.<suffix>
        with tempfile.TemporaryDirectory() as tmp:
            src, d = os.path.join(SCEN, "write-only", "write"), os.path.join(tmp, "runs", "write")
            shutil.copytree(src, d)
            for f in ("output", "grain.txt"):
                os.rename(os.path.join(d, f), os.path.join(d, f + ".segment1"))
            reduce.reduce([os.path.join(tmp, "runs")], os.path.join(tmp, "b"), workers=1, volume=False)
            reduce.reduce([os.path.join(SCEN, "write-only")], os.path.join(tmp, "a"), workers=1, volume=False)
            for name in ("grains.i16", "grain_lead.f64", "output.f64"):
                with open(os.path.join(tmp, "a", "write", name), "rb") as x, open(os.path.join(tmp, "b", "write", name), "rb") as y:
                    self.assertEqual(x.read(), y.read(), name)
            e = json.load(open(os.path.join(tmp, "b", "manifest.json")))["runs"][0]
            self.assertIn("analysis", e)
            shutil.copy(os.path.join(d, "grain.txt.segment1"), os.path.join(d, "grain.txt.segment2"))
            with self.assertRaises(SystemExit):
                vp.grain_path(d)

    def test_jobs_continued_in_one_folder_are_one_run(self):
        # a job script that continues a write in its own folder renames the earlier job's tables to *.segment1: the run
        # reduces as when each job has a folder of its own (split-write), and verify finds the raw files
        with tempfile.TemporaryDirectory() as tmp:
            d, src = os.path.join(tmp, "runs", "write"), os.path.join(SCEN, "split-write")
            shutil.copytree(os.path.join(src, "job1"), d)
            for f in ("output", "grain.txt", "log", "stdout"):
                os.rename(os.path.join(d, f), os.path.join(d, f + ".segment1"))
            for f in os.listdir(os.path.join(src, "job2")):
                shutil.copy(os.path.join(src, "job2", f), d)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual([len(r.dirs) for r in runs.find([os.path.join(tmp, "runs")])], [2])
                reduce.reduce([os.path.join(tmp, "runs")], os.path.join(tmp, "a"), workers=1)
                reduce.reduce([src], os.path.join(tmp, "b"), workers=1)
                from hamrvis.verify import check
                self.assertEqual(check.verify(os.path.join(tmp, "a")), 0)
            for name in ("grains.i16", "grain_lead.f64", "output.f64", "top/00000010.i8.gz"):
                read = lambda p: gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
                self.assertEqual(read(os.path.join(tmp, "a", "write", name)), read(os.path.join(tmp, "b", "job1", name)), name)

    def test_continued_jobs_are_one_run(self):
        self.assertEqual(self.found("split-write"), [("job1", "hamr", ["job1", "job2"])])
        # the first job on 2 processes with a file each, continued on 1: its input differs in the output mode
        self.assertEqual(self.found("mpi-continue"), [("job1", "hamr", ["job1", "job2"])])

    def test_continued_on_other_hardware_is_one_run(self):
        # the first job on several processes with one file each, or on a GPU: still the same run; a changed physics
        # key makes it another run
        with tempfile.TemporaryDirectory() as tmp:
            root = os.path.join(tmp, "split")
            shutil.copytree(os.path.join(SCEN, "split-write"), root)
            with open(os.path.join(root, "job1", "input"), "a") as f:
                f.write("config:output-mode = file-per-process\nconfig:output-nodes = 4\ngpu:acceleration\n")
            ids = lambda: [(r.id, [os.path.basename(d) for d in r.dirs]) for r in runs.find([root])]
            self.assertEqual(ids(), [("job1", ["job1", "job2"])])
            with open(os.path.join(root, "job2", "input"), "a") as f:
                f.write("sim:temperature = 400\n")
            self.assertEqual(ids(), [("job1", ["job1"]), ("job2", ["job2"])])

    def test_order_follows_the_logs_not_the_names(self):
        # names sort as read, relax, write; the logs say relax ran first
        self.assertEqual([i for i, _, _ in self.found("chain")], ["relax", "write", "read"])
        order = [r.id for r in runs.find([os.path.join(SCEN, "chain")], order=["read", "write"])]
        self.assertEqual(order, ["read", "write", "relax"])

    def test_run_time_from_the_logs(self):
        # VAMPIRE's recorded run time; a job killed before its end: the span of its log's time stamps (a lower bound)
        self.assertEqual(vp.log_run_time(os.path.join(SCEN, "chain", "write")), (6.15853, "recorded"))
        self.assertEqual(vp.log_run_time(os.path.join(SCEN, "split-write", "job1")), (3.0, "stamps"))
        self.assertEqual(vp.log_run_time(os.path.join(SCEN, "split-write", "no-such-job")), (None, None))
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "b")
            with contextlib.redirect_stdout(io.StringIO()):
                reduce.reduce([os.path.join(SCEN, "split-write")], out, workers=1, opts=dict(snapshots=False))
            e = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
        self.assertEqual(e["run_time"], dict(seconds=3.0 + 3.26008, jobs=[dict(seconds=3.0, how="stamps"), dict(seconds=3.26008, how="recorded")]))

    def test_resumed_log_counts_bits_once(self):
        # the second job replays its loop and logs bits 1-3 again
        d = [os.path.join(SCEN, "split-write", j) for j in ("job1", "job2")]
        self.assertEqual(vp.Hamr(d[0], d).written, 3)


class Bundles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.man = {}
        for name in ("chain", "write-only", "split-write", "rewrite", "llg-relax", "two-tracks"):
            reduce.reduce([os.path.join(SCEN, name)], os.path.join(cls.tmp, name), workers=1)
            cls.man[name] = json.load(open(os.path.join(cls.tmp, name, "manifest.json")))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_head_checked_against_vampire_at_reduce_time(self):
        n = 0
        for man in self.man.values():
            for e in (e for e in man["runs"] if e["type"] == "hamr"):
                hc = e["head_check"]
                self.assertEqual((hc["B_applied"]["bad"], hc["positions"]["bad"]), (0, 0), e["source"])
                self.assertGreater(hc["positions"]["lines"], 0)
                self.assertEqual(e["hamr"]["written_source"], "log")
                n += 1
        self.assertGreaterEqual(n, 5)

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_scores_grains_as_the_reducer(self):
        # the viewer rescores the write at the lag in use; at the bundle's own lag it must give the reducer's numbers
        manifests = list(self.man.values())
        for name in ("h3", "h3-v1", "2x11", "h3-scale-window", "h3-scale-full"):   # real-run bundles in bundles/ (git-ignored), when present
            mp = os.path.join(HERE, "..", "bundles", name, "manifest.json")
            if os.path.exists(mp):
                manifests.append(json.load(open(mp, encoding="utf-8")))
        n = 0
        for man in manifests:
            if (man.get("version") or 1) < 3:      # reduced before the per-window analysis (straight bit cells): not comparable
                continue
            for e0 in man.get("runs") or man["stages"].values():
                for key, e in windows(e0) if e0.get("analysis") else []:   # each write window, as the viewer shows it
                    with self.subTest(run=key):
                        self.assertEqual(viewer_scores(e, e["freeze_lag_nm"]),
                                         [[a["bit"], a["intended"] or 0, a["correct"]] for a in e["analysis"]["grains"]])
                    n += 1
        self.assertGreaterEqual(n, 7)

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_rescores_at_another_lag(self):
        # at another lag the viewer's scoring must equal write_analysis run again with that lag (here via --freezing-temperature)
        h = vp.Hamr(os.path.join(SCEN, "write-only", "write"))
        e = next(e for e in self.man["write-only"]["runs"] if e["type"] == "hamr")
        T_f = h.Tmin + (h.Tmax - h.Tmin) * 0.9
        out = os.path.join(self.tmp, "given-freezing-T")
        reduce.reduce([os.path.join(SCEN, "write-only")], out, workers=1, freezing_T=T_f, opts=dict(snapshots=False))
        f = next(f for f in json.load(open(os.path.join(out, "manifest.json")))["runs"] if f["type"] == "hamr")
        self.assertNotEqual(f["freeze_lag_nm"], e["freeze_lag_nm"])
        self.assertEqual((f["freezing"]["kind"], f["freezing"]["T"]), ("given", T_f))
        self.assertEqual(viewer_scores(e, f["freeze_lag_nm"]), [[a["bit"], a["intended"] or 0, a["correct"]] for a in f["analysis"]["grains"]])

    def test_joined_jobs_equal_one_job(self):
        # the same write run uninterrupted and as two jobs (the first killed mid-write, the second continued from
        # its checkpoint, overlapping it) gives the same bundle, byte for byte
        a, b = os.path.join(self.tmp, "write-only", "write"), os.path.join(self.tmp, "split-write", "job1")
        compared = 0
        for dp, _, files in os.walk(a):
            for f in files:
                p = os.path.join(dp, f)
                q = os.path.join(b, os.path.relpath(p, a))
                read = (lambda x: gzip.decompress(Path(x).read_bytes())) if f.endswith(".gz") else (lambda x: Path(x).read_bytes())
                self.assertEqual(read(p), read(q), msg=os.path.relpath(p, a))
                compared += 1
        self.assertGreater(compared, 20)
        ea, eb = self.man["write-only"]["runs"][0], self.man["split-write"]["runs"][0]
        for k in ("hamr", "analysis", "freezing", "output", "grain_series", "snapshots"):
            self.assertEqual(ea[k], eb[k], msg=k)
        self.assertEqual(len(eb["segments"]), 2)

    def test_reads_compare_with_the_write_before_them(self):
        r = self.man["rewrite"]["runs"]
        self.assertEqual([e.get("ref") for e in r], [None, "1-write", None, "3-rewrite"])
        self.assertNotIn("ref", self.man["chain"]["runs"][0])     # the relax comes before any write
        self.assertTrue(all("dipole" in e for e in r if e["type"] == "dipole-read"))

    def test_time_axis(self):
        self.assertEqual([e["monte_carlo"] for e in self.man["chain"]["runs"]], [True, False, False])

    def test_freezing_temperature_above_laser_minimum(self):
        # decisions far from the laser (thermal flips of small grains) used to pull the estimate to Tmin
        e = self.man["chain"]["runs"][1]
        self.assertGreater(e["freezing"]["T"], e["hamr"]["Tmin"] + 50)

    def test_reduce_again_replaces_the_bundle(self):
        out = os.path.join(self.tmp, "again")
        reduce.reduce([os.path.join(SCEN, "rewrite")], out, workers=1)
        reduce.reduce([os.path.join(SCEN, "write-only")], out, workers=1)
        self.assertEqual(sorted(os.listdir(out)), ["manifest.json", "write"])
        with tempfile.TemporaryDirectory() as d:
            open(os.path.join(d, "notes.txt"), "w").write("not a bundle")
            with self.assertRaises(SystemExit):
                reduce.reduce([os.path.join(SCEN, "write-only")], d, workers=1)
            self.assertTrue(os.path.exists(os.path.join(d, "notes.txt")))

    def test_export_takes_every_run(self):
        out = os.path.join(self.tmp, "rewrite.html")
        export.export(os.path.join(self.tmp, "rewrite"), out)
        html = open(out, encoding="utf-8").read()
        for rid in ("1-write", "2-read", "3-rewrite", "4-read"):
            self.assertIn(f'"{rid}/output.f64"', html)

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def _run_with_input(self, tmp, edit):
        """A copy of a write's input with edit(lines) applied, as a run directory."""
        os.makedirs(tmp, exist_ok=True)
        lines = open(os.path.join(SCEN, "write-only", "write", "input")).read().split("\n")
        with open(os.path.join(tmp, "input"), "w") as f:
            f.write("\n".join(edit(lines)))
        return tmp

    def test_defaults_are_vampires(self):
        # sim::Tmax starts at 300 K (src/simulate/sim.cpp): a write that does not set it is heated to 300 K
        with tempfile.TemporaryDirectory() as tmp:
            h = vp.Hamr(self._run_with_input(tmp, lambda ls: [l for l in ls if "maximum-temperature" not in l]))
            self.assertEqual(h.Tmax, 300.0)
            self.assertEqual(h.Tmin, vp.Hamr(os.path.join(SCEN, "write-only", "write")).Tmin)

    def test_system_size_sets_every_axis(self):
        # dimensions:system-size sets all three, -x/-y/-z one, the last line wins (src/create/interface.cpp)
        no_size = lambda ls: [l for l in ls if "system-size" not in l]
        with tempfile.TemporaryDirectory() as tmp:
            # 10 nm by default, periodic in x and y here: 34 unit cells of 3 A
            np.testing.assert_allclose(vp.Input(self._run_with_input(tmp, no_size)).system_size(), [10.2, 10.2, 10.0])
            h = vp.Hamr(self._run_with_input(tmp, lambda ls: no_size(ls) + ["dimensions:system-size = 12 !nm"]))
            self.assertEqual((h.Lx, h.Ly, h.Lz), (12.0, 12.0, 12.0))
            h = vp.Hamr(self._run_with_input(tmp, lambda ls: no_size(ls) + ["dimensions:system-size = 12 !nm",
                                                                            "dimensions:system-size-z = 3 !nm"]))
            self.assertEqual((h.Lx, h.Ly, h.Lz), (12.0, 12.0, 3.0))
            h = vp.Hamr(self._run_with_input(tmp, lambda ls: no_size(ls) + ["dimensions:system-size-z = 3 !nm",
                                                                            "dimensions:system-size = 12 !nm"]))
            self.assertEqual((h.Lx, h.Ly, h.Lz), (12.0, 12.0, 12.0))

    def test_periodic_size_is_whole_unit_cells(self):
        # along a periodic axis VAMPIRE rounds the size up to whole unit cells and works with that (src/create/create.cpp)
        base = lambda extra: lambda ls: [l for l in ls if not re.match(r"(dimensions:(system|unit-cell)-size|create:periodic)", l)] + [
            "dimensions:unit-cell-size = 10 !A", "dimensions:system-size-x = 12.3 !nm", "dimensions:system-size-y = 9.94 !nm",
            "dimensions:system-size-z = 2.5 !nm"] + extra
        with tempfile.TemporaryDirectory() as tmp:
            size = lambda *extra: vp.Input(self._run_with_input(tmp, base(list(extra)))).system_size()
            np.testing.assert_allclose(size(), [12.3, 9.94, 2.5])
            np.testing.assert_allclose(size("create:periodic-boundaries = xy"), [13.0, 10.0, 2.5])
            np.testing.assert_allclose(size("create:periodic-boundaries-y"), [12.3, 10.0, 2.5])
            np.testing.assert_allclose(size("create:periodic-boundaries"), [13.0, 10.0, 3.0])

    def test_write_without_bit_or_track_size_says_so(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = self._run_with_input(tmp, lambda ls: [l for l in ls if "hamr:bit-size" not in l])
            with self.assertRaisesRegex(ValueError, "hamr:bit-size"):
                vp.Hamr(run)

    def test_empty_output_table_says_so(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = self._run_with_input(tmp, lambda ls: ls)
            with open(os.path.join(run, "output"), "w") as f:
                f.write("#----\n# Output file for vampire simulation\n")
            with self.assertRaisesRegex(ValueError, "no rows"):
                vp.read_output(run)

    def test_server_stays_inside_the_bundle(self):
        h = serve.Handler.__new__(serve.Handler)
        with tempfile.TemporaryDirectory() as tmp:
            h.bundle = os.path.abspath(tmp)
            self.assertEqual(h.translate_path("/bundle/write/output.f64"), os.path.join(h.bundle, "write", "output.f64"))
            for bad in ("/bundle/../secret", "/bundle/a/../../secret", "/bundle/" + os.path.abspath(os.sep) + "secret",
                        "/bundle/C:/secret"):
                path = h.translate_path(bad)
                self.assertTrue(path.startswith(h.bundle + os.sep), path)
                self.assertFalse(os.path.exists(path))

    def test_test_data_has_no_machine_details(self):
        for root in [SCEN] + [os.path.join(HERE, d) for d in os.listdir(HERE) if d.startswith("fixture-")]:
            for d, _, files in os.walk(root):
                for f in files:
                    if f in ("log", "stdout", "output", "results.txt"):
                        data = open(os.path.join(d, f), "rb").read()
                        self.assertNotIn(b"/home/", data, os.path.join(d, f))

    def test_version_is_the_same_everywhere(self):
        import hamrvis
        self.assertIn(f'HAMRVIS_VERSION = "{hamrvis.__version__}"', open(APP, encoding="utf-8").read())
        self.assertIn(f"version: {hamrvis.__version__}", open(os.path.join(HERE, "..", "CITATION.cff")).read())
        with tempfile.TemporaryDirectory() as tmp:
            reduce.reduce([os.path.join(SCEN, "write-only")], tmp + "/b", workers=1)
            self.assertEqual(json.load(open(tmp + "/b/manifest.json"))["hamrvis_version"], hamrvis.__version__)

    def test_viewer_reads_version_1_manifests(self):
        # bundles reduced before the run list keep their three tabs, titles and links (#relax, #write, #read)
        src = open(APP, encoding="utf-8").read()
        fn = src[src.index("function normalise(M)"):src.index("\n}\n", src.index("function normalise(M)")) + 3]
        v1 = {"version": 1, "stages": {
            "read": {"input": {"sim:integrator": "llg-heun"}, "dipole": {}},
            "relax": {"input": {"sim:integrator": "monte-carlo"}},
            "write": {"input": {"sim:integrator": "llg-heun"}, "hamr": {}}}}
        js = fn + f"""const M = normalise({json.dumps(v1)});
            console.log(JSON.stringify(M.runs.map(e => [e.id, e.title, e.type, e.ref || null, e.monte_carlo])));"""
        res = json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout)
        self.assertEqual(res, [["relax", "Relaxation", "monte-carlo", None, True], ["write", "Write", "hamr", None, False],
                               ["read", "Read-back", "dipole-read", "write", False]])


def bit_helpers(src):
    """app.js's bit position helpers (bitX, bitOf, leadSteps), which Model and scoreGrains use."""
    return src[src.index("// Bit b of a track starts"):src.index("function Model(p)")]


def viewer_scores(e, lag):
    """[bit, intended, correct] per grain from the viewer's own scoring code (app.js scoreGrains, run in node); the
    viewer's intended is 0 where the reducer's is None (a grain the window does not address)."""
    src = open(APP, encoding="utf-8").read()
    a = src.index("const curvedLag = ")
    js = bit_helpers(src) + src[a:src.index("// ---", a)] + f"""
        const e = {json.dumps(dict(hamr=e["hamr"], grains=dict(x=e["grains"]["x"], y=e["grains"]["y"]), analysis=e["analysis"], track=e.get("track")))};
        console.log(JSON.stringify(scoreGrains(e.analysis.grains, e, {json.dumps(lag)}).map(a => [a.bit, a.intended, a.correct])));"""
    return json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout)


def copy_run(src, d, edit=None):
    """Copy run directory src to d (files only); edit(input text) -> new input text."""
    shutil.copytree(src, d)
    if edit:
        name = vp.input_name(d)
        text = open(os.path.join(d, name)).read()
        open(os.path.join(d, name), "w").write(edit(text))
    return d


class Parsing(unittest.TestCase):
    """VAMPIRE's file names, units and missing or damaged files."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)
        vp.NAMES.update(input=None, output=None)

    def write(self, text):
        d = os.path.join(self.tmp, "r")
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "input"), "w").write(text)
        return vp.Input(d)

    def test_units_as_vampire_converts_them(self):
        inp = self.write("a:x = 0.012 !um\nb:t = 0.001 !ps\nc:h = 15 !kOe\nd:v = 1.5e13\ne:v = 1500 !m/s\n"
                         "f:x = 30\ng:n = 7 !fs\nh:t = 300\n")
        self.assertAlmostEqual(inp.num("a:x"), 12.0)                       # nm
        self.assertAlmostEqual(inp.num("b:t", kind="time"), 1e-15)
        self.assertAlmostEqual(inp.num("c:h", kind="field"), 1.5)
        self.assertAlmostEqual(inp.num("d:v", kind="velocity"), 1500.0)    # no unit: VAMPIRE's A/s
        self.assertAlmostEqual(inp.num("e:v", kind="velocity"), 1500.0)
        self.assertAlmostEqual(inp.num("f:x"), 3.0)                        # no unit: A
        self.assertEqual(inp.num("g:n", kind="int"), 7)                    # VAMPIRE ignores units on integers
        self.assertEqual(inp.num("h:t", kind="none"), 300.0)

    def test_bad_units_say_what_is_wrong(self):
        inp = self.write("a:x = 3 !furlong\nb:x = 3 !ns\nc:t = 300 !K\n")
        with self.assertRaisesRegex(ValueError, "not one of VAMPIRE's units"):
            inp.num("a:x")
        with self.assertRaisesRegex(ValueError, "reads b:x as a length, but 'ns' is a time unit"):
            inp.num("b:x")
        with self.assertRaisesRegex(ValueError, "not one of VAMPIRE's units"):   # VAMPIRE rejects !K too
            inp.num("c:t", kind="none")

    def test_keys_as_vampire_reads_them(self):
        inp = self.write("sim : time-step\t= 1 !fs # comment\nhamr:bit-size = 1 !nm\nhamr:bit-size = 2 !nm\n")
        self.assertEqual(inp.keys["sim:time-step"], ("1", "fs"))
        self.assertEqual(inp.num("hamr:bit-size"), 2.0)
        self.assertEqual(list(inp.keys)[-1], "hamr:bit-size")

    def test_custom_file_names(self):
        d = os.path.join(SCEN, "custom-names", "write")
        self.assertEqual((vp.input_name(d), vp.output_name(d)), ("write.in", "results.txt"))   # log, header
        self.assertEqual([os.path.basename(r) for r in runs.candidates([os.path.dirname(d)])], ["write"])
        vp.NAMES.update(input="nothing.in")
        self.assertEqual(vp.input_name(d), "write.in")         # a name that is not there: found as before

    def test_continued_jobs_with_a_custom_output_name(self):
        # VAMPIRE appends a continued job's rows to its table without the header, so only --output-file finds it
        root = os.path.join(self.tmp, "split")
        shutil.copytree(os.path.join(SCEN, "split-write"), root)
        for j in ("job1", "job2"):
            os.rename(os.path.join(root, j, "output"), os.path.join(root, j, "results.txt"))
        self.assertEqual([r.dirs for r in runs.find([root])], [[os.path.join(root, "job1")]])
        vp.NAMES.update(output="results.txt")
        found = runs.find([root])
        self.assertEqual([[os.path.basename(d) for d in r.dirs] for r in found], [["job1", "job2"]])
        a, b = os.path.join(self.tmp, "a"), os.path.join(self.tmp, "b")
        reduce.reduce([root], a, workers=1)
        vp.NAMES.update(output=None)
        reduce.reduce([os.path.join(SCEN, "split-write")], b, workers=1)
        for f in ("output.f64", "grains.i16", "grain_lead.f64"):
            self.assertEqual(Path(a, "job1", f).read_bytes(), Path(b, "job1", f).read_bytes(), msg=f)

    def test_custom_names_and_units_give_the_same_bundle(self):
        # the same write as write-only, run with --input-file / --output-file and the lengths, times, fields and
        # speed in other units (VAMPIRE's own output is identical)
        a, b = os.path.join(self.tmp, "a"), os.path.join(self.tmp, "b")
        reduce.reduce([os.path.join(SCEN, "write-only")], a, workers=1)
        reduce.reduce([os.path.join(SCEN, "custom-names")], b, workers=1)
        ea, eb = (json.load(open(os.path.join(x, "manifest.json")))["runs"][0] for x in (a, b))
        for k in ("hamr", "analysis", "freezing", "dt", "size_nm", "snapshots", "grain_series", "output", "checks"):
            self.assertEqual(ea[k], eb[k], msg=k)
        for f in os.listdir(os.path.join(a, "write")):
            if os.path.isfile(os.path.join(a, "write", f)):
                self.assertEqual(Path(a, "write", f).read_bytes(), Path(b, "write", f).read_bytes(), msg=f)

    def test_missing_material_file(self):
        d = copy_run(os.path.join(SCEN, "write-only", "write"), os.path.join(self.tmp, "w"))
        os.remove(os.path.join(d, "m.mat"))
        self.assertIsNone(reduce.magnetic_types(d))
        reduce.reduce([d], os.path.join(self.tmp, "b"), workers=1)
        e = json.load(open(os.path.join(self.tmp, "b", "manifest.json")))["runs"][0]
        self.assertIn("snapshots", e)
        self.assertEqual(len(e["grains"]["magnetic_atoms"]), 9)
        self.assertIn("every material counted as magnetic", " ".join(e["notes"]))   # said on the page, not only in the log

    def test_continuous_film_has_atom_views_only(self):
        reduce.reduce([os.path.join(SCEN, "continuous")], os.path.join(self.tmp, "b"), workers=1)
        e = json.load(open(os.path.join(self.tmp, "b", "manifest.json")))["runs"][0]
        self.assertEqual(e["grains"]["id"], [])
        self.assertNotIn("grain_series", e)
        self.assertNotIn("grain_map", e)
        self.assertEqual(len(e["snapshots"]["frames"]), 11)
        self.assertTrue(e["notes"])

    def test_unusable_grain_file_skips_grain_views(self):
        edit = lambda t: t.replace("grain:magnetisation", "grain:material-magnetisation\ngrain:magnetisation")
        d = copy_run(os.path.join(SCEN, "write-only", "write"), os.path.join(self.tmp, "w"), edit)
        reduce.reduce([d], os.path.join(self.tmp, "b"), workers=1)
        e = json.load(open(os.path.join(self.tmp, "b", "manifest.json")))["runs"][0]
        self.assertNotIn("grain_series", e)
        self.assertIn("snapshots", e)
        self.assertIn("material-magnetisation", " ".join(e["notes"]))

    def test_truncated_text_snapshot(self):
        d = copy_run(os.path.join(SCEN, "text-snapshots", "write"), os.path.join(self.tmp, "w"))
        p = os.path.join(d, "spins-00000005.data")
        data = open(p).read()
        open(p, "w").write(data[: len(data) // 2])
        with self.assertRaisesRegex(IOError, "truncated or damaged text file"):
            vp.read_spins(p)
        reduce.reduce([d], os.path.join(self.tmp, "b"), workers=1)
        e = json.load(open(os.path.join(self.tmp, "b", "manifest.json")))["runs"][0]
        self.assertEqual(e["snapshots"]["skipped"], [5])

    def test_half_written_last_row(self):
        d = copy_run(os.path.join(SCEN, "write-only", "write"), os.path.join(self.tmp, "w"))
        for f in ("output", "grain.txt"):
            text = open(os.path.join(d, f)).read()
            open(os.path.join(d, f), "w").write(text[: -len(text.splitlines()[-1]) // 2 - 1])
        cols, out = vp.read_output(d)
        full = vp.read_output(os.path.join(SCEN, "write-only", "write"))[1]
        np.testing.assert_array_equal(out, full[:-1])
        lead, m = read_grain_file(d, 9)
        self.assertEqual(len(m), len(read_grain_file(os.path.join(SCEN, "write-only", "write"), 9)[1]) - 1)

    def test_read_state_is_matched_to_a_snapshot(self):
        # a read-back restarted from the state saved after a track starts with that snapshot's magnetisation (scenario capped:
        # tracks in the order 2, 1; snapshot 4 is the state after track 2)
        w = os.path.join(SCEN, "capped", "write")
        h = vp.Hamr(w)
        m = re.search(r"Magnetisation:\s*(.*)", open(os.path.join(w, "spins-00000004.meta")).read()).group(1).split()

        def read_with(m):
            d = copy_run(os.path.join(SCEN, "chain", "read"), os.path.join(self.tmp, "r" + "".join(m)[:12]))
            lines = open(os.path.join(d, "output")).read().split("\n")
            i = next(k for k, l in enumerate(lines) if l.startswith("Real_time"))
            row = lines[i + 1].split()
            row[2:5] = m
            lines[i + 1] = "\t".join(row)
            open(os.path.join(d, "output"), "w").write("\n".join(lines))
            return d
        rd = read_with(m)
        st = reduce.read_state(rd, [w], h)
        self.assertEqual((st["snapshot"], st["track"]), (4, 1))
        runs_dir = os.path.join(self.tmp, "state-runs")             # through reduce and verify: the read's tab knows its state
        shutil.copytree(w, os.path.join(runs_dir, "write"))
        shutil.copytree(rd, os.path.join(runs_dir, "read"))
        out = os.path.join(self.tmp, "state-b")
        reduce.reduce([runs_dir], out, workers=1, order=["write", "read"])
        e = json.load(open(os.path.join(out, "manifest.json")))["runs"][1]
        self.assertEqual((e["ref"], e["state"]["snapshot"], e["state"]["track"]), ("write", 4, 1))
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(out), 0)
        self.assertAlmostEqual(st["time"], (h.eq + h.nt) * h.dt)
        self.assertIsNone(reduce.read_state(read_with(["0.5", "0.5", "0.707107"]), [w], h))
        runs = [dict(id="w"), dict(id="a", ref="w", state=dict(time=2)), dict(id="b", ref="w", state=dict(time=1)), dict(id="c")]
        reduce._order_reads(runs)
        self.assertEqual([e["id"] for e in runs], ["w", "b", "a", "c"])

    def test_dipole_cells_default_to_vampire_size(self):
        # cells:macro-cell-size defaults to 10 A in VAMPIRE; the read was run with 1 nm cells written out
        edit = lambda t: re.sub(r"cells:macro-cell-size.*\n", "", t)
        d = copy_run(os.path.join(SCEN, "chain", "read"), os.path.join(self.tmp, "r"), edit)
        e = dict(size_nm=[12.0, 6.0, 1.2])
        os.makedirs(os.path.join(self.tmp, "out"))
        reduce.reduce_dipole(d, os.path.join(self.tmp, "out"), e)
        self.assertEqual(e["dipole"], dict(nx=13, ny=7, nz=2, cell_nm=1.0))
        # ceil((L + 0.01 A) / cell) cells per axis (src/cells/initialize.cpp): 12.6 x 6.4 x 1.2 nm gives the same grid
        e = dict(size_nm=[12.6, 6.4, 1.2])
        reduce.reduce_dipole(d, os.path.join(self.tmp, "out"), e)
        self.assertEqual(e["dipole"], dict(nx=13, ny=7, nz=2, cell_nm=1.0))


class CappedFilm(unittest.TestCase):
    """A continuous cap (material:continuous) over the grains and the gaps, tracks written in the order 2, 1 with the state saved
    after each (scenarios/capped)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.src = os.path.join(SCEN, "capped", "write")
        cls.out = os.path.join(cls.tmp, "b")
        reduce.reduce([os.path.join(SCEN, "capped")], cls.out, workers=1)
        cls.e = json.load(open(os.path.join(cls.out, "manifest.json")))["runs"][0]
        cls.t, cls.xyz, cls.g = read_coords(os.path.join(cls.src, "atoms-coords.data"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_cap_binned_apart_from_the_grains(self):
        e, cap = self.e, self.t == 2
        self.assertEqual([(c["name"], c["types"], c["dir"]) for c in e["components"]], [("FePt", [0], "top"), ("cap", [2], "cap")])
        self.assertEqual(e["components"][1]["materials"], ["cap"])
        self.assertEqual(e["components"][1]["atoms"], int(cap.sum()))
        self.assertEqual((e["components"][0]["layers"], e["components"][1]["layers"]), ([0, 3], [4, 5]))
        self.assertEqual(e["snapshots"]["components"], ["top", "cap"])
        G = e["snapshots"]["grid"]
        top = np.fromfile(os.path.join(self.out, "write", "top_count.u8"), np.uint8)
        capc = np.fromfile(os.path.join(self.out, "write", "cap_count.u8"), np.uint8)
        self.assertEqual((int(top.sum()), int(capc.sum())), (int((self.t == 0).sum()), int(cap.sum())))
        self.assertEqual(len(os.listdir(os.path.join(self.out, "write", "cap"))), len(e["snapshots"]["frames"]))
        # the grain map holds the grains only: columns with cap atoms alone (the gaps) are empty
        gm = np.fromfile(os.path.join(self.out, "write", "grain_map.i16"), np.int16)
        self.assertTrue(((gm < 0) == (top == 0)).all())
        self.assertEqual(G["nz"], 6)

    def test_cap_over_the_gaps_is_no_grain(self):
        e = self.e
        G = e["grains"]
        windows = e["analysis"] if isinstance(e["analysis"], list) else [e]      # the tracks' write windows
        only = [g for g in range(len(G["id"])) if G["magnetic_atoms"][g] == 0]
        self.assertEqual(only, [16])
        self.assertEqual(G["component_atoms"][1][16], int(((self.t == 2) & (self.g == 16)).sum()))
        self.assertEqual(G["component_atoms"][1][:16], np.bincount(self.g[self.t == 2], minlength=17)[:16].tolist())
        self.assertEqual(G["component_atoms"][0], G["magnetic_atoms"])
        self.assertEqual([w["analysis"]["grains"][16]["category"] for w in windows], ["empty"] * len(windows))
        self.assertNotIn(16, np.fromfile(os.path.join(self.out, "write", "grain_map.i16"), np.int16))

    def test_grains_shown_without_the_cap(self):
        # moment-weighted grain magnetisation of the FePt atoms alone, from the per-material block of grain.txt
        self.assertEqual(self.e["grain_series"]["components"], "apart")
        nG, mu = 17, {0: 2.0, 2: 1.6}
        rows = np.loadtxt(os.path.join(self.src, "grain.txt"))
        block = rows[:, 1 + 4 * nG:].reshape(len(rows), nG, 3, 4)
        n = np.zeros((nG, 3))
        np.add.at(n, (self.g, self.t), 1)
        w = n[:, 0] * mu[0]
        v = (block[:, :, 0, :3] * block[:, :, 0, 3:4] * w[None, :, None]) / np.maximum(w, 1)[None, :, None]
        got = np.fromfile(os.path.join(self.out, "write", "grains.i16"), np.int16).reshape(len(rows), nG, 4) / 32767
        mz = v[..., 2]
        self.assertLess(np.abs(got[..., 2] * got[..., 3] - mz).max(), 1e-4)
        # with the cap, as grain:magnetisation has it, the grains look less hot
        with_cap = rows[:, 1:1 + 4 * nG].reshape(len(rows), nG, 4)
        self.assertGreater(np.abs(with_cap[:, :16, 3] - got[:, :16, 3]).max(), 0.01)
        # no note about the cap (the write has no lead-in, so its first bit is noted as partly off the film)
        self.assertEqual([n for n in self.e.get("notes", []) if "first bit" not in n], [])
        self.assertGreater(self.e["checks"]["grain_txt_one_step_earlier"]["n"], 0)

    def test_without_material_magnetisation_the_series_includes_the_cap(self):
        d = copy_run(self.src, os.path.join(self.tmp, "nomat", "write"), lambda t: t.replace("grain:material-magnetisation\n", ""))
        lines = open(os.path.join(d, "grain.txt")).read().splitlines()
        open(os.path.join(d, "grain.txt"), "w").write("\n".join(" ".join(l.split()[:1 + 4 * 17]) if l.strip() and not l.startswith("#") else l
                                                       for l in lines) + "\n")
        out = os.path.join(self.tmp, "nomat-b")
        reduce.reduce([os.path.dirname(d)], out, workers=1)
        e = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
        self.assertEqual(e["grain_series"]["components"], "together")
        self.assertNotIn("series", e["components"][1])
        self.assertTrue(any("holds every component of each grain" in n for n in e["notes"]))
        # the snapshots' moment-weighted grain + cap means against grain.txt: as close as the grains alone are to theirs
        # (one time step apart); equal weights for grain and cap (1.6 and 2.0 muB here) would be further off
        early = e["checks"]["grain_txt_one_step_earlier"]
        self.assertGreater(early["n"], 0)
        self.assertLess(early["median_diff"], 0.05)
        got = np.fromfile(os.path.join(out, "write", "grains.i16"), np.int16).reshape(-1, 17, 4) / 32767
        self.assertLess(np.abs(got - np.clip(read_grain_file(d, 17)[1], -1, 1)).max(), 1 / 32767)

    def test_tracks_in_the_order_written(self):
        h = vp.Hamr(self.src)
        self.assertEqual((h.order, self.e["hamr"]["track_order"]), ([1, 0], [1, 0]))
        x, y, on = h.head([h.eq + 1, h.eq + h.nt + 1])
        self.assertEqual(list(y), [h.TW * 1.5 + h.pad, h.TW * 0.5 + h.pad])   # track 2 first
        hc = self.e["head_check"]
        self.assertEqual((hc["B_applied"]["bad"], hc["positions"]["bad"]), (0, 0))
        self.assertEqual(hc["positions"]["lines"], 6)

    def test_verify_passes(self):
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(self.out), 0)

    def test_grains_alone(self):
        # two materials in one grain, each normalised by its own moment: the moment-weighted mean of the two
        block = np.array([[[0, 0, 1, 0.5], [1, 0, 0, 1.0]]])
        m = reduce.grains_alone(block, np.array([[3.0, 1.0]]))
        v = (3 * 0.5 * np.array([0, 0, 1]) + 1 * np.array([1, 0, 0])) / 4
        self.assertTrue(np.allclose(m[0], [*(v / np.linalg.norm(v)), np.linalg.norm(v)]))
        self.assertTrue(np.allclose(reduce.grains_alone(block, np.array([[0.0, 0.0]])), 0))   # no atoms: 0, as VAMPIRE


class ThreeLayers(unittest.TestCase):
    """Three magnetic components (scenarios/three-layers): a hard recording layer, a soft layer on it and a continuous
    cap over both, with grain:material-magnetisation and output:material-magnetisation."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.src = os.path.join(SCEN, "three-layers", "write")
        cls.out = os.path.join(cls.tmp, "b")
        with contextlib.redirect_stdout(io.StringIO()):
            reduce.reduce([os.path.dirname(cls.src)], cls.out, workers=1)
        cls.e = json.load(open(os.path.join(cls.out, "manifest.json")))["runs"][0]
        cls.t, cls.xyz, cls.g = read_coords(os.path.join(cls.src, "atoms-coords.data"))
        rows = np.loadtxt(os.path.join(cls.src, "grain.txt"))
        cls.time, cls.nG = rows[:, 0], 17
        cls.whole = rows[:, 1:1 + 4 * cls.nG].reshape(len(rows), cls.nG, 4)
        cls.block = rows[:, 1 + 4 * cls.nG:].reshape(len(rows), cls.nG, 4, 4)       # [frames, grains, materials, 4]

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def series(self, k):
        name = "grains.i16" if k == 0 else self.e["components"][k]["series"]
        return np.fromfile(os.path.join(self.out, "write", name), np.int16).reshape(len(self.time), self.nG, 4) / 32767

    def test_components_by_height(self):
        C = self.e["components"]
        self.assertEqual([(c["name"], c["types"], c["dir"], c["layers"]) for c in C],
                         [("FePt", [0], "top", [0, 2]), ("soft", [1], "cap", [3, 3]), ("cap", [3], "cap2", [4, 5])])
        self.assertEqual([c["atoms"] for c in C], [int((self.t == m).sum()) for m in (0, 1, 3)])
        self.assertEqual(self.e["snapshots"]["components"], ["top", "cap", "cap2"])
        for k, kind in enumerate(("top", "cap", "cap2")):           # each component's own columns
            n = np.fromfile(os.path.join(self.out, "write", f"{kind}_count.u8"), np.uint8)
            self.assertEqual(int(n.sum()), C[k]["atoms"])
            self.assertEqual(len(os.listdir(os.path.join(self.out, "write", kind))), len(self.e["snapshots"]["frames"]))
        # the component of each layer cell: one per atomic layer here
        G = self.e["snapshots"]["grid"]
        vm = np.fromfile(os.path.join(self.out, "write", "vol_material.u8"), np.uint8).reshape(G["nz"], G["vy"], G["vx"])
        for z, k in enumerate((0, 0, 0, 1, 2, 2)):
            self.assertEqual(set(np.unique(vm[z])) - {255}, {k})
        self.assertEqual(self.e["grains"]["component_atoms"], [np.bincount(self.g[self.t == m], minlength=self.nG).tolist() for m in (0, 1, 3)])

    def test_each_component_alone(self):
        # each component's series: its material's block of grain.txt (one material per component here)
        self.assertEqual(self.e["grain_series"]["components"], "apart")
        for k, m in enumerate((0, 1, 3)):
            want = self.block[:, :, m, :]
            has = np.array(self.e["grains"]["component_atoms"][k]) > 0
            got = self.series(k)
            self.assertLess(np.abs(got[:, has, 2] * got[:, has, 3] - want[:, has, 2] * want[:, has, 3]).max(), 1e-4, k)
        # their moment-weighted mean is VAMPIRE's whole grain magnetisation
        W = np.array(self.e["grains"]["component_moments"])
        v = sum(W[k][None, :, None] * self.series(k)[..., :3] * self.series(k)[..., 3:4] for k in range(3)) / np.maximum(W.sum(0), 1e-30)[None, :, None]
        self.assertLess(np.abs(v - self.whole[..., :3] * self.whole[..., 3:4])[:, W.sum(0) > 0].max(), 1e-3)

    def test_component_analysis(self):
        # numbers of the soft layer recomputed from its own series and the head model, in each write window (the
        # film writes two tracks): its lowest |m| in the grain's hot window, where it lost its order on the way there,
        # its decision against the recording layer's, scored at the recording layer's bits
        h, m = vp.Hamr(self.src), self.series(1)
        steps = np.rint(self.time / h.dt).astype(int)
        gx, gy = np.array(self.e["grains"]["x"]), np.array(self.e["grains"]["y"])
        windows = self.e["analysis"]
        self.assertIsInstance(windows, list)
        self.assertEqual(len(windows), 2)
        for w in windows:
            an, rec = w["components"][1]["analysis"]["grains"], w["analysis"]["grains"]
            level = w["components"][1]["analysis"]["thresholds"]["heated"]
            s0, s1 = round(w["window"][0] * 1e-9 / h.dt), round(w["window"][1] * 1e-9 / h.dt) - 1
            fr = np.nonzero((steps >= s0) & (steps <= s1))[0]
            for g, a in enumerate(an):
                T = h.temperature(gx[g], gy[g], steps[fr])
                hot = fr[T >= h.Tmin + reduce.HOT * (T.max() - h.Tmin)]
                lo = hot[np.argmin(m[hot, g, 3])]
                self.assertAlmostEqual(a["minM"], float(m[lo, g, 3]), delta=1e-3)
                if a["category"] in ("unheated", "empty"):
                    self.assertNotIn("T_lost", a)
                else:                            # the start of the stretch below the erased level that holds lo
                    above = [f for f in fr if f <= lo and m[f, g, 3] >= level]
                    start = above[-1] + 1 if above else fr[0]
                    self.assertAlmostEqual(a["T_lost"], float(h.temperature(gx[g], gy[g], steps[start])), delta=0.1)
                if "decision_step" in a and "decision_step" in rec[g]:
                    self.assertEqual(a["delay_steps"], a["decision_step"] - rec[g]["decision_step"])
                if "parallel" in a:
                    self.assertEqual(a["parallel"], np.sign(a["final"]) == np.sign(rec[g]["final"]))
                # scored against the recording layer's bit cells (its lag), whatever the component's own freezing T
                self.assertEqual((a["bit"], a["intended"]), (rec[g]["bit"], rec[g]["intended"]))
            S = w["components"][1]["summary"]
            par = [a["parallel"] for a in an if "parallel" in a]
            self.assertEqual((S["parallel"]["n"], S["parallel"]["of"]), (sum(par), len(par)))
            self.assertEqual(S["delay_n"], sum("delay_steps" in a for a in an))
            self.assertEqual(S["categories"], {c: sum(a["category"] == c for a in an) for c in {a["category"] for a in an}})
            on = np.abs(gy - h.track_centre(w["track"])) <= h.TW / 2
            Td = [a["T_dec"] for a, o in zip(an, on) if o and a["category"] not in ("unheated", "undecided", "empty")
                  and a["T_dec"] > h.Tmin + 0.05 * (h.Tmax - h.Tmin)]
            if Td:
                self.assertAlmostEqual(S["freezing"]["T"], float(np.median(Td)), delta=0.1)
            self.assertEqual(set(w["components"][0]["summary"]), {"categories", "freezing", "freeze_lag_nm", "T_lost_median", "minM_median", "correct", "written"})

    def test_material_curves_and_moments(self):
        C = self.e["components"]
        self.assertEqual([c["moments"] for c in C], [[2.0], [1.8], [1.6]])
        self.assertEqual([c["material_atoms"] for c in C], [[c["atoms"]] for c in C])
        self.assertIn("m3M_norm_z", self.e["output"]["columns"])

    def test_given_components(self):
        out = os.path.join(self.tmp, "given")
        with contextlib.redirect_stdout(io.StringIO()):
            reduce.reduce([os.path.dirname(self.src)], out, workers=1, opts=dict(components=["hard=1", "top=2,4"]))
        e = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
        self.assertEqual([(c["name"], c["types"]) for c in e["components"]], [("hard", [0]), ("top", [1, 3])])
        self.assertEqual(e["components_from"], "--components")
        for bad in (["hard=1"], ["a=1", "b=1,2,4"], ["a=1,2,3,4"], ["oops"]):   # a material left out, twice, non-magnetic, no list
            with self.assertRaises(SystemExit):
                reduce.components(self.src, bad)
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(out), 0)

    def test_verify_passes(self):
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(self.out), 0)

    def test_export_holds_every_component(self):
        html = os.path.join(self.tmp, "page.html")
        with contextlib.redirect_stdout(io.StringIO()):
            export.export(self.out, html, grain_step=2)
        emb = json.loads(open(html, encoding="utf-8").read().split("window.HV_EMBED=", 1)[1].split(";</script>", 1)[0])
        for f in ("grains_cap.i16", "grains_cap2.i16", "cap_count.u8", "cap2_count.u8", "vol_material.u8"):
            self.assertIn(f"write/{f}", emb)
        self.assertTrue(any(k.startswith("write/cap2/") for k in emb))
        self.assertEqual(len(gzip.decompress(base64.b64decode(emb["write/grains_cap2.i16"]))),
                         len(gzip.decompress(base64.b64decode(emb["write/grains.i16"]))))


class ComponentGrouping(unittest.TestCase):
    """Materials grouped into components from a material file alone."""

    def group(self, mat):
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d)
        open(os.path.join(d, "input"), "w").write("material:file = m.mat\n")
        open(os.path.join(d, "m.mat"), "w").write(mat)
        return [(c["name"], c["types"]) for c in reduce.components(d)]

    def test_sublattices_and_alloys_merge_layers_stay_apart(self):
        mat = "".join(f"material[{i}]:material-name={n}\nmaterial[{i}]:minimum-height={lo}\nmaterial[{i}]:maximum-height={hi}\n"
                      for i, (n, lo, hi) in enumerate([("FePt1", 0, 0.5), ("FePt2", 0, 0.5), ("FePt3", 0, 0.5), ("fill", 0, 0.5),
                                                       ("Co3Pt_1", 0.5, 1), ("Co3Pt_2", 0.5, 1)], 1))
        mat += "material[4]:non-magnetic=keep\nmaterial[1]:material-element=Fe\n"
        self.assertEqual(self.group(mat), [("FePt", [0, 1, 2]), ("Co3Pt", [4, 5])])

    def test_core_and_shell_and_joined_names(self):
        mat = ("material[1]:material-name=core\nmaterial[1]:core-shell-size=0.5\n"
               "material[2]:material-name=shell\n"                                       # VAMPIRE's default size 1
               "material[3]:material-name=\"Fe\"\nmaterial[3]:minimum-height=0.8\n"
               "material[4]:material-name=Pt\nmaterial[4]:minimum-height=0.8\n")
        self.assertEqual(self.group(mat), [("core", [0]), ("shell", [1]), ("Fe+Pt", [2, 3])])

    def test_one_alloy_in_two_layers(self):
        mat = "material[1]:material-name=FePt\nmaterial[1]:maximum-height=0.5\nmaterial[2]:material-name=FePt\nmaterial[2]:minimum-height=0.5\n"
        self.assertEqual(self.group(mat), [("FePt (0–0.5)", [0]), ("FePt (0.5–1)", [1])])


class CappedGrains(unittest.TestCase):
    """A cap made per grain (scenarios/capped-grains): the cap material lies in each grain's column, without
    material:continuous, so its atoms carry the grain IDs and the gaps hold none."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.src = os.path.join(SCEN, "capped-grains", "write")
        cls.out = os.path.join(cls.tmp, "b")
        reduce.reduce([os.path.dirname(cls.src)], cls.out, workers=1)
        cls.e = json.load(open(os.path.join(cls.out, "manifest.json")))["runs"][0]
        cls.t, cls.xyz, cls.g = read_coords(os.path.join(cls.src, "atoms-coords.data"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_cap_found_from_the_heights(self):
        self.assertEqual([c["types"] for c in reduce.components(self.src)], [[0], [2]])
        self.assertEqual(self.e["components"][1]["atoms"], int((self.t == 2).sum()))
        self.assertEqual([c["types"] for c in reduce.components(os.path.join(SCEN, "two-tracks", "write"))], [[0]])   # one magnetic layer

    def test_cap_on_each_grain_and_none_between(self):
        G = self.e["grains"]
        self.assertEqual(G["component_atoms"][1], np.bincount(self.g[self.t == 2], minlength=len(G["id"])).tolist())
        self.assertTrue(all(n > 0 for n in G["magnetic_atoms"]))                              # no cap-only grain
        top = np.fromfile(os.path.join(self.out, "write", "top_count.u8"), np.uint8)
        capc = np.fromfile(os.path.join(self.out, "write", "cap_count.u8"), np.uint8)
        self.assertEqual(int(((capc > 0) & (top == 0)).sum()), 0)                             # the cap only over grains
        self.assertEqual(self.e["grain_series"]["components"], "apart")

    def test_verify_passes(self):
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(self.out), 0)

    def test_snapshots_left_elsewhere(self):
        # only the .meta files copied (the data stayed on the cluster): no atom views, a note, the rest as usual
        d = os.path.join(self.tmp, "nodata", "write")
        shutil.copytree(self.src, d, ignore=shutil.ignore_patterns("*.data"))
        self.assertTrue(vp.atom_data_missing(d))
        out = os.path.join(self.tmp, "nodata-b")
        reduce.reduce([os.path.dirname(d)], out, workers=1)
        e = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
        self.assertNotIn("snapshots", e)
        self.assertTrue(any("not the data files" in n for n in e["notes"]))
        self.assertEqual(e["grain_series"]["components"], "together")   # no atoms to weigh the materials: one series of both
        self.assertEqual((e["head_check"]["positions"]["bad"], [c["types"] for c in e["components"]]), (0, [[0], [2]]))
        from hamrvis.verify import check
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(out), 0)


class EmptyGrains(unittest.TestCase):
    """A grain with no magnetic atoms: VAMPIRE writes 0 for it in grain.txt, which must not read as an erased grain."""

    def reduce_with_empty_grain(self, tmp, g, keep_coordinates, blank=True):
        """blank=False: the reference, the same run (coordinate files kept or removed alike) with grain g left as it
        is. Without coordinate files the grain centres come from grain-coordinates.txt, and the analysis's hot
        windows depend on them, so each case has its own reference."""
        d = copy_run(os.path.join(SCEN, "write-only", "write"), os.path.join(tmp, "write"))
        if not blank:
            if not keep_coordinates:
                for f in os.listdir(d):
                    if f.startswith(("atoms-coords", "spins-")):
                        os.remove(os.path.join(d, f))
            reduce.reduce([d], os.path.join(tmp, "b"), workers=1)
            return json.load(open(os.path.join(tmp, "b", "manifest.json")))["runs"][0]
        lines = open(os.path.join(d, "grain.txt")).read().splitlines()
        rows = [l.split() if l.strip() and not l.startswith("#") else None for l in lines]
        for r in rows:
            if r:
                r[1 + 4 * g:5 + 4 * g] = ["0"] * 4          # one lead column (time), then mx my mz |m| per grain
        open(os.path.join(d, "grain.txt"), "w").write("\n".join(" ".join(r) if r else l for r, l in zip(rows, lines)) + "\n")
        if keep_coordinates:                                # the grain's atoms get an ID of no listed grain
            path = os.path.join(d, "atoms-coords.data")
            n = int(np.fromfile(path, np.uint64, 1)[0])
            ids = np.memmap(path, np.int32, "r+", offset=8 + 32 * n, shape=(n,))
            ids[ids == g] = 99
            ids.flush()
        else:                                               # no coordinate files: |m| = 0 throughout marks it
            for f in os.listdir(d):
                if f.startswith(("atoms-coords", "spins-")):
                    os.remove(os.path.join(d, f))
        reduce.reduce([d], os.path.join(tmp, "b"), workers=1)
        return json.load(open(os.path.join(tmp, "b", "manifest.json")))["runs"][0]

    def test_empty_grain_is_left_out(self):
        g = 1
        for keep in (True, False):
            with self.subTest(coordinates=keep), tempfile.TemporaryDirectory() as tmp:
                a = self.reduce_with_empty_grain(os.path.join(tmp, "ref"), g, keep, blank=False)["analysis"]["grains"]
                self.assertEqual((a[g]["category"], a[g]["correct"]), ("full-field", True))   # erased and scored before
                e = self.reduce_with_empty_grain(tmp, g, keep)
                if keep:
                    self.assertEqual(e["grains"]["magnetic_atoms"][g], 0)
                b = e["analysis"]["grains"]
                self.assertEqual((b[g]["category"], b[g]["correct"]), ("empty", False))
                erased = lambda an: [r for r in an if r["category"] not in ("unheated", "empty") and r["intended"]]
                self.assertEqual(len(erased(b)), len(erased(a)) - 1)
                self.assertEqual([r["correct"] for k, r in enumerate(b) if k != g], [r["correct"] for k, r in enumerate(a) if k != g])
                if shutil.which("node"):                    # the viewer's scoring agrees
                    self.assertEqual(viewer_scores(e, e["freeze_lag_nm"]), [[r["bit"], r["intended"], r["correct"]] for r in b])


class HotWindow(unittest.TestCase):
    """Each grain is judged over its hot window (laser temperature >= Tmin + HOT x (its peak - Tmin)) on |m| levels
    taken from the run itself: a film that starts disordered, or whose high-Tc layer never lets |m| fall near 0, is
    read as it should be. The write-only scenario's stored series, edited, analysed again from the bundle."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.out = os.path.join(cls.tmp, "b")
        reduce.reduce([os.path.join(SCEN, "write-only")], cls.out, workers=1, opts=dict(snapshots=False, jitter=False))
        cls.e = json.load(open(os.path.join(cls.out, "manifest.json")))["runs"][0]

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def reanalyse(self, edit, thresholds=None):
        from hamrvis import jitter
        e = json.loads(json.dumps(self.e))
        src, d = os.path.join(self.out, e["id"]), tempfile.mkdtemp(dir=self.tmp)
        series, scale = reduce.open_grain_series(src, e)
        m = np.asarray(series, np.float64) * scale
        del series
        edit(m)
        np.rint(np.clip(m, -1, 1) * 32767).astype(np.int16).tofile(os.path.join(d, "grains.i16"))
        lead = np.fromfile(os.path.join(src, "grain_lead.f64")).reshape(e["grain_series"]["frames"], -1)
        with contextlib.redirect_stdout(io.StringIO()):
            reduce.write_analysis(jitter.head_model(e["hamr"]), e, lead, d, None, thresholds)
        return e

    def test_unchanged_series_gives_the_bundle(self):
        self.assertEqual(self.reanalyse(lambda m: None)["analysis"], self.e["analysis"])

    def test_a_disordered_start_is_not_a_melt(self):
        # frame 0 replaced by an unequilibrated, nearly disordered state (|m| 0.02, m_z ~ 0): before every grain's
        # hot window, so nothing changes (it used to read as melted and decided at the ambient temperature)
        def disorder(m):
            m[0, :, 2], m[0, :, 3] = 0.001, 0.02
        e = self.reanalyse(disorder)
        self.assertEqual([g["category"] for g in e["analysis"]["grains"]], [g["category"] for g in self.e["analysis"]["grains"]])
        self.assertEqual([g.get("decision_frame") for g in e["analysis"]["grains"]],
                         [g.get("decision_frame") for g in self.e["analysis"]["grains"]])

    def test_a_high_tc_floor_moves_the_levels(self):
        # |m| -> 0.2 + 0.8 |m|: a layer that stays ordered at 0.2 through the write. The levels follow the floor
        # and the same grains melt; the fixed levels (0.1, 0.05) would see no grain melt at all. (Whether a melted
        # grain counts as settled - final m_z|m| against the fixed settled level - may change with the offset.)
        def floor(m):
            m[:, :, 3] = 0.2 + 0.8 * m[:, :, 3]
        e = self.reanalyse(floor)
        th, th0 = e["analysis"]["thresholds"], self.e["analysis"]["thresholds"]
        self.assertAlmostEqual(th["auto"]["floor"], 0.2 + 0.8 * th0["auto"]["floor"], delta=1e-3)
        self.assertGreater(th["heated"], 0.2)
        melted = lambda x: [g["category"] not in ("unheated", "empty") for g in x["analysis"]["grains"]]
        self.assertEqual(melted(e), melted(self.e))
        self.assertTrue(any(melted(e)))
        fixed = self.reanalyse(floor, dict(heated=reduce.HEATED, decision=reduce.DECISION))
        self.assertEqual({g["category"] for g in fixed["analysis"]["grains"]}, {"unheated"})
        self.assertNotIn("auto", fixed["analysis"]["thresholds"])


class ReduceOptions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def make(self, name, **opts):
        out = os.path.join(self.tmp, name)
        reduce.reduce([os.path.join(SCEN, "write-only")], out, workers=1, opts=opts)
        return out, json.load(open(os.path.join(out, "manifest.json")))["runs"][0]

    def test_defaults_add_nothing(self):
        _, e = self.make("default")
        self.assertNotIn("dtype", e["snapshots"])
        self.assertNotIn("dtype", e["grain_series"])
        self.assertNotIn("every", e["grain_series"])

    def test_precision(self):
        for bits, tag in ((16, "i16"), (32, "f32")):
            out, e = self.make(f"p{bits}", precision=bits, grain_precision=32 if bits == 32 else 16)
            self.assertEqual(e["snapshots"]["dtype"], tag)
            self.assertTrue(os.path.exists(os.path.join(out, "write", "top", f"00000000.{tag}.gz")))
            self.assertLess(e["checks"]["column_rounding_max"], 0.5 / 32767 + 1e-7)
        self.assertEqual(e["grain_series"]["dtype"], "f32")
        self.assertTrue(os.path.exists(os.path.join(out, "write", "grains.f32")))
        export.export(out, os.path.join(self.tmp, "p32.html"))
        html = open(os.path.join(self.tmp, "p32.html"), encoding="utf-8").read()
        self.assertIn('"write/grains.f32"', html)
        self.assertIn('"write/top/00000000.f32.gz"', html)

    def test_grain_every_and_no_snapshots(self):
        _, full = self.make("full")
        _, e = self.make("thin", grain_every=4, snapshots=False)
        n = full["grain_series"]["frames"]
        self.assertEqual(e["grain_series"]["frames"], len(range(0, n - 1, 4)) + 1)
        self.assertNotIn("snapshots", e)
        self.assertIn("grain_map", e)                       # grain shapes still come from the atoms

    def test_thresholds_and_grid_limits(self):
        _, e = self.make("th", thresholds=dict(heated=0.0), top_max=200)
        self.assertEqual(e["analysis"]["thresholds"]["heated"], 0.0)
        self.assertEqual({g["category"] for g in e["analysis"]["grains"]}, {"unheated"})
        self.assertEqual(e["snapshots"]["grid"]["nx"], 20)  # 40 x 20 columns > 200 pixels: 2 x 2 columns per pixel

    def test_inspect_every_scenario(self):
        import contextlib, io
        from hamrvis import inspect
        for name in sorted(os.listdir(SCEN)):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                inspect.inspect([os.path.join(SCEN, name)])
            text = buf.getvalue()
            self.assertIn("estimated bundle", text, msg=name)
            if name == "continuous":
                self.assertIn("grain views   no", text)
            if name == "custom-names":
                self.assertIn("'write.in', output table 'results.txt'", text)

    def test_serve_refuses_a_busy_port(self):
        import socket
        from hamrvis import serve
        out, _ = self.make("serve")
        with socket.socket() as s:
            s.bind(("127.0.0.1", 0))
            s.listen()
            with self.assertRaisesRegex(SystemExit, "another viewer or program is using it"):
                serve.serve(out, s.getsockname()[1], browser=False)

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_decodes_every_precision(self):
        src = open(APP, encoding="utf-8").read()
        code = src[src.index("const SNAP = "):src.index("// one snapshot array")]
        js = code + """const raw = { i8: [0, 127, -127, -128], i16: [0, 32767, -32767, -32768], f32: [0, 0.25, -1, NaN] };
            const out = Object.entries(SNAP).map(([k, [T, sc, E]]) => { const a = new T(raw[k]); a.S = sc; a.E = E;
              return [0, 1, 2, 3].map(i => snapVal(a, i)); });
            console.log(JSON.stringify(out.map(r => r.map(v => v !== v ? null : v))));"""
        res = json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout)
        self.assertEqual(res, [[0, 1, -1, None], [0, 1, -1, None], [0, 0.25, -1, None]])

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_writes_quantity_names_with_subscripts(self):
        src = open(APP, encoding="utf-8").read()
        code = src[src.index("const SUB_RE = "):src.index("function setText(")]
        js = code + """console.log(JSON.stringify(["T_f 562 K", "Φ((T_dec − T_sw)/σ_sw)", "mean m_z", "M_norm_z", "grain_T.f32",
            "T_fw", "T_x"].map(subHtml)));"""
        res = json.loads(subprocess.run(["node", "-e", js], capture_output=True, encoding="utf-8", check=True).stdout)
        self.assertEqual(res, ["T<sub>f</sub> 562 K", "Φ((T<sub>dec</sub> − T<sub>sw</sub>)/σ<sub>sw</sub>)", "mean m<sub>z</sub>",
                               "M_norm_z", "grain_T.f32", "T<sub>fw</sub>", "T_x"])   # column and file names stay as they are


class HeadCheck(unittest.TestCase):
    def test_a_wrong_model_is_caught(self):
        run = os.path.join(SCEN, "write-only", "write")
        cols, out = vp.read_output(run)
        h = vp.Hamr(run)
        self.assertEqual({k: v["bad"] for k, v in h.check([run], cols, out).items()}, {"B_applied": 0, "positions": 0})
        h.Hpeak *= 1.001
        h.step_nm *= 1.001
        bad = h.check([run], cols, out)
        self.assertGreater(bad["B_applied"]["bad"], 0)
        self.assertGreater(bad["positions"]["bad"], 0)

    def test_nothing_to_check_against(self):
        h = vp.Hamr(os.path.join(SCEN, "write-only", "write"))
        self.assertEqual(h.check([], ["Real_time"], np.zeros((0, 1))), {})


class NewScenarios(unittest.TestCase):
    def test_head_field_matches_vampire_in_every_write(self):
        h = vp.Hamr(os.path.join(SCEN, "two-tracks", "write"))
        self.assertEqual((h.n_tracks, h.bits_per_track, h.written, h.sequence), (2, 3, 3, [1, 0, -1, 0, 1, -1]))
        # '{1,1,-1}' is not VAMPIRE syntax: VAMPIRE reads the first bit as 0 (its stdout: "0 1 -1")
        self.assertEqual(vp.Hamr(os.path.join(SCEN, "rewrite", "3-rewrite")).sequence, [0, 1, -1])
        n = 0
        for r in (r for name in os.listdir(SCEN) for r in runs.find([os.path.join(SCEN, name)]) if r.type == "hamr"):
            h = vp.Hamr(r.dir, r.dirs)
            for d in r.dirs:
                cols, out = vp.read_output(d)
                steps = np.rint(out[:, cols.index("Real_time")] / h.dt).astype(int)
                np.testing.assert_allclose(h.field(steps), out[:, cols.index("B_applied")], atol=1e-12, err_msg=d)
            n += 1
        self.assertGreaterEqual(n, 10)

    def test_file_per_process(self):
        d = os.path.join(SCEN, "file-per-process", "write")
        self.assertEqual(len(vp.coord_files(d)), 2)
        self.assertEqual(len(vp.snapshots(d)[0][2]), 2)


class Scale(unittest.TestCase):
    """Generated run of known content (tests/make_large.py) and what makes the reducer work at any size."""

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, HERE)
        import make_large
        cls.ml = make_large
        cls.tmp = tempfile.mkdtemp()
        cls.rundir = os.path.join(cls.tmp, "run")
        with contextlib.redirect_stdout(io.StringIO()):
            make_large.make(cls.rundir, 100, 30, 2e5, 60, 400, 3)
        cls.h = vp.Hamr(cls.rundir)
        cls.nF, cls.film = 0, make_large.Film(100, 30, 2e5, 60)
        cls.x, cls.y, cls.mags = cls.film.centres()
        cls.state = make_large.State(cls.h, cls.x, cls.y)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def bundle(self, name, **kw):
        out = os.path.join(self.tmp, name)
        reduce.reduce([self.rundir], out, workers=1, **kw)
        return out, json.load(open(os.path.join(out, "manifest.json")))["runs"][0]

    def test_grain_series_and_overview_hold_the_known_answer(self):
        old = reduce.GRAIN_WHOLE_MAX
        reduce.GRAIN_WHOLE_MAX = 0                        # as a long series
        try:
            out, e = self.bundle("long")
        finally:
            reduce.GRAIN_WHOLE_MAX = old
        gs = e["grain_series"]
        nG, nF, bins = len(e["grains"]["id"]), gs["frames"], gs["overview"]["bins"]
        steps = np.rint(np.fromfile(os.path.join(out, "run", "grain_lead.f64")).reshape(nF, 2)[:, 0] / self.h.dt).astype(int)
        g = np.fromfile(os.path.join(out, "run", "grains.i16"), np.int16).reshape(nF, nG, 4) / 32767
        for f in range(0, nF, 37):
            d, m = self.state.at(steps[f])
            np.testing.assert_allclose(g[f, :, 2], d, atol=1e-4)
            np.testing.assert_allclose(g[f, :, 3], m, atol=1e-4)
        ov = np.fromfile(os.path.join(out, "run", "grains_overview.i16"), np.int16).reshape(bins, nG, 4) / 32767
        mz = g[:, :, 2] * g[:, :, 3]
        for b in range(bins):
            part, ml = mz[b * nF // bins:(b + 1) * nF // bins], g[b * nF // bins:(b + 1) * nF // bins, :, 3]
            np.testing.assert_allclose(ov[b, :, 0], part.min(0), atol=1 / 32767)
            np.testing.assert_allclose(ov[b, :, 1], part.max(0), atol=1 / 32767)
            np.testing.assert_allclose(ov[b, :, 2], ml.min(0), atol=1 / 32767)
            np.testing.assert_allclose(ov[b, :, 3], ml.max(0), atol=1 / 32767)
        # export holds the thinned series whole, so without the overview
        html = os.path.join(self.tmp, "long.html")
        with contextlib.redirect_stdout(io.StringIO()):
            export.export(out, html, grain_step=20, volume=False, limit_mb=1000)
        self.assertNotIn('"overview"', re.search(r'manifest.json":"([^"]*)"', open(html, encoding="utf-8").read()).group(0))

    def test_snapshots_hold_the_known_answer(self):
        out, e = self.bundle("snaps")
        G = e["snapshots"]["grid"]
        self.assertEqual((G["nx"], G["ny"]), (self.film.nx, self.film.ny))
        fr = e["snapshots"]["frames"][-1]
        d, m = self.state.at(round(fr["time"] / self.h.dt))
        q = np.frombuffer(gzip.open(os.path.join(out, "run", "top", f"{fr['index']:08d}.i8.gz")).read(), np.int8).reshape(3, G["ny"], G["nx"])
        gm = np.fromfile(os.path.join(out, "run", "grain_map.i16"), np.int16).reshape(G["ny"], G["nx"])
        ok = gm >= 0
        self.assertEqual(int(ok.sum()), int((self.mags / self.film.nz).sum()))
        np.testing.assert_allclose(q[2][ok] / 127, (d * m)[gm[ok]], atol=0.5 / 127 + 1e-9)
        self.assertTrue((q[2][~ok] == -128).all())
        self.assertLess(e["checks"]["grain_txt_one_step_earlier"]["max_diff"], 2e-3)   # spins against grain.txt
        self.assertGreaterEqual(e["checks"]["grain_txt_one_step_earlier"]["n"], 2)

    def test_pieces_change_nothing(self):
        out_a, a = self.bundle("whole")
        old = vp.coord_chunks.__defaults__
        vp.coord_chunks.__defaults__ = (777,)
        try:
            out_b, b = self.bundle("pieces")
        finally:
            vp.coord_chunks.__defaults__ = old
        self.assertEqual(open(os.path.join(out_a, "run", "grain_map.i16"), "rb").read(), open(os.path.join(out_b, "run", "grain_map.i16"), "rb").read())
        self.assertEqual(open(os.path.join(out_a, "run", "top_count.u8"), "rb").read(), open(os.path.join(out_b, "run", "top_count.u8"), "rb").read())
        for k in ("x", "y", "magnetic_atoms"):
            self.assertEqual(a["grains"][k], b["grains"][k])
        f = vp.snapshots(self.rundir)[1][2][0]
        np.testing.assert_array_equal(np.concatenate(list(vp.spin_chunks(f, 777))), vp.read_spins(f))

    def test_interrupted_reduce_carries_on(self):
        def tree(out):
            return {os.path.relpath(os.path.join(d, f), out): gzip.decompress(open(os.path.join(d, f), "rb").read()) if f.endswith(".gz") else open(os.path.join(d, f), "rb").read()
                    for d, _, fs in os.walk(out) for f in fs if f != "manifest.json"}
        whole, _ = self.bundle("uninterrupted")
        # during the snapshots: the first save of progress is the last thing the job does
        saver, every = reduce._save_progress, reduce.SAVE_EVERY

        def killed(*a):
            saver(*a)
            raise KeyboardInterrupt
        reduce._save_progress, reduce.SAVE_EVERY = killed, -1
        out = os.path.join(self.tmp, "killed")
        try:
            with self.assertRaises(KeyboardInterrupt):
                reduce.reduce([self.rundir], out, workers=1)
        finally:
            reduce._save_progress, reduce.SAVE_EVERY = saver, every
        self.assertTrue(os.path.exists(os.path.join(out, reduce.WORK, "run", "progress.npz")))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            reduce.reduce([self.rundir], out, workers=1)
        self.assertIn("carrying on", buf.getvalue())
        self.assertIn("already parsed", buf.getvalue())
        self.assertFalse(os.path.exists(os.path.join(out, reduce.WORK)))
        self.assertEqual(tree(whole), tree(out))
        ma, mb = (json.load(open(os.path.join(p, "manifest.json")))["runs"] for p in (whole, out))
        self.assertEqual(ma, mb)

    def test_interrupted_between_runs_and_other_options_start_again(self):
        out = os.path.join(self.tmp, "between")
        scen = os.path.join(SCEN, "chain")
        atoms = reduce.reduce_atoms

        def stop_at_write(dirs, *a, **k):
            if dirs[0].endswith("write"):
                raise KeyboardInterrupt
            return atoms(dirs, *a, **k)
        reduce.reduce_atoms = stop_at_write
        try:
            with self.assertRaises(KeyboardInterrupt):
                reduce.reduce([scen], out, workers=1)
        finally:
            reduce.reduce_atoms = atoms
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            reduce.reduce([scen], out, workers=1)
        self.assertIn("1 of 3 runs were complete", buf.getvalue())
        self.assertEqual([e["id"] for e in json.load(open(os.path.join(out, "manifest.json")))["runs"]], ["relax", "write", "read"])
        self.assertEqual(json.load(open(os.path.join(out, "manifest.json")))["runs"][2]["ref"], "write")
        # nothing to carry on after a complete reduce, and a different request starts again
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            reduce.reduce([scen], out, every=2, workers=1)
        self.assertNotIn("carrying on", buf.getvalue())

    def test_changed_options_leave_nothing_of_the_unfinished_reduce(self):
        out = os.path.join(self.tmp, "changed")
        atoms = reduce.reduce_atoms

        def stop(*a, **k):
            raise KeyboardInterrupt
        reduce.reduce_atoms = stop
        try:
            with self.assertRaises(KeyboardInterrupt):
                reduce.reduce([self.rundir], out, workers=1, opts=dict(grain_precision=32))
        finally:
            reduce.reduce_atoms = atoms
        self.assertTrue(os.path.exists(os.path.join(out, "run", "grains.f32")))
        reduce.reduce([self.rundir], out, workers=1)      # different options: starts again
        self.assertFalse(os.path.exists(os.path.join(out, "run", "grains.f32")))
        self.assertFalse(os.path.exists(os.path.join(out, reduce.WORK)))

    def test_window_statistics_match_the_whole_series(self):
        # the block-wise passes of write_analysis (hot_windows, grain_window_stats, last_uncommitted) against the
        # formulas on the whole array, over a window f0..f1 of a series longer than one block
        rng = np.random.default_rng(7)
        F, G, f0, f1 = 700, 40, 50, 640
        m = rng.uniform(-1, 1, (F, G, 4)).astype(np.float32)
        m[:, :, 3] = np.abs(m[:, :, 3])
        m[f1, 3, 2] = 0                                   # final m_z exactly 0
        m[400:, 5, 2] = np.sign(m[400, 5, 2]) or 1        # settled long before the end
        m[:, 6, 2], m[:, 6, 3] = 1, .9                    # never below the level

        class Head:                                       # a laser crossing the grains (x = grain index) in time
            Tmin = 300.0

            def temperature(self, x, y, steps):
                return self.Tmin + 400 * np.exp(-((np.asarray(steps) / 10 - x) / 3.0) ** 2)
        h, gx, gy, steps = Head(), np.arange(G, dtype=float), np.zeros(G), np.arange(F) * 7
        old = reduce._frame_blocks
        reduce._frame_blocks = lambda a, b, n: ((k, min(k + 37, b + 1)) for k in range(a, b + 1, 37))
        try:
            peak, first, last = reduce.hot_windows(h, gx, gy, steps, f0, f1)
            final, high, low, low_frame = reduce.grain_window_stats(m, 1.0, f0, f1, first, last)
            dec = reduce.last_uncommitted(m, 1.0, f0, f1, first, final, 0.05)
        finally:
            reduce._frame_blocks = old
        T = h.temperature(gx[None, :], gy[None, :], steps[f0:f1 + 1, None])
        hot = T >= h.Tmin + reduce.HOT * (T.max(0) - h.Tmin)
        rows = np.arange(f0, f1 + 1)[:, None]
        np.testing.assert_array_equal(peak, T.max(0))
        np.testing.assert_array_equal(first, np.where(hot, rows, F).min(0))
        np.testing.assert_array_equal(last, np.where(hot, rows, -1).max(0))
        mz, ml = m[f0:f1 + 1, :, 2] * m[f0:f1 + 1, :, 3], m[f0:f1 + 1, :, 3]
        np.testing.assert_array_equal(final, mz[-1])
        np.testing.assert_array_equal(high, ml.max(0))
        inside = np.where(hot, ml, np.inf)
        np.testing.assert_array_equal(low, inside.min(0))
        np.testing.assert_array_equal(low_frame, f0 + inside.argmin(0))
        below = (mz * np.sign(mz[-1]) < 0.05) & (rows >= first)
        want = np.where(mz[-1] == 0, f1, np.where(below.any(0), np.where(below, rows, -1).max(0), -1))
        np.testing.assert_array_equal(dec, want)
        self.assertEqual(dec[3], f1)
        self.assertEqual(dec[6], -1)

    def test_auto_levels_follow_the_floor(self):
        # a film that melts through (floor 0) and one whose high-Tc layer keeps |m| at 0.2: the levels sit the
        # same fraction of the drop above the floor; nothing melted far enough: no levels (the fixed ones are used)
        peak = np.array([700, 690, 680, 500, 320.0])
        pool = np.ones(5, bool)
        for floor in (0.0, 0.2):
            low = np.array([floor, floor, floor, .6, .78])
            a = reduce.auto_thresholds(low, np.full(5, .8), peak, pool, 300.0)
            self.assertEqual((a["floor"], a["cold"], a["n"]), (floor, .8, 3))
            self.assertAlmostEqual(a["heated"], floor + reduce.AUTO_HEATED * (.8 - floor), places=4)
            self.assertAlmostEqual(a["decision"], floor + reduce.AUTO_DECISION * (.8 - floor), places=4)
        self.assertIsNone(reduce.auto_thresholds(np.full(5, .7), np.full(5, .8), peak, pool, 300.0))

    def test_outlines_hold_their_grains_atoms(self):
        # VAMPIRE's Voronoi cells in grain order: every atom of a grain lies in its outline (or a periodic image of it),
        # wrapped edge grains included, and a continuous layer's extra grain gets none
        for d in (RUN, os.path.join(SCEN, "capped", "write")):
            coords, shapes = np.array(vp.read_grain_coordinates(d)), vp.read_grain_shapes(d)
            res = vp.grain_outlines(coords, shapes, continuous=d != RUN)
            t, xyz, g = read_coords(os.path.join(d, "atoms-coords.data"))
            L = vp.Input(d).system_size()[:2]
            for k, o in enumerate(res):
                if o is None:
                    self.assertEqual((d, k), (os.path.join(SCEN, "capped", "write"), len(shapes)))   # the cap's grain
                    continue
                for x, y in xyz[g == k][::7, :2] / 10:
                    self.assertTrue(any(vp._contains(o, x + i * L[0], y + j * L[1]) for i in (-1, 0, 1) for j in (-1, 0, 1)), (d, k, x, y))

    def test_outlines_after_a_cut(self):
        # a cut removed a cell: grains are matched to cells by their centres, each cell to one grain at most
        coords, shapes = np.array(vp.read_grain_coordinates(RUN)), vp.read_grain_shapes(RUN)
        cut = shapes[:3] + shapes[4:]
        res = vp.grain_outlines(coords, cut)
        used = [id(o) for o in res if o is not None]
        self.assertEqual(len(used), len(set(used)))
        for (x, y), o in zip(coords[:, 1:3], res):
            inside = [s for s in cut if vp._contains(s, x, y)]
            if len(inside) == 1 and o is not None:
                self.assertIs(o, inside[0])

    def test_worker_count_follows_the_memory_budget(self):
        self.assertEqual(reduce.worker_count(100, 1e9, 3, 1e9)[0], 3)              # -j wins
        self.assertEqual(reduce.worker_count(100, 1e9, None, 2.5e9)[0], min(2, reduce._cpus() - 1 or 1))
        self.assertEqual(reduce.worker_count(100, 1e12, None, 1e9)[0], 1)
        self.assertEqual(reduce.worker_count(1, 1e6, None, 1e12)[0], 1)            # never more than jobs

    def test_too_many_grains_for_the_grain_map(self):
        entry = dict(size_nm=[1.0, 1.0, 1.0], grains=dict(id=list(range(32769))))
        with self.assertRaises(SystemExit) as ctx:
            reduce._coordinate_pass([], entry, None, None, {}, 2)
        self.assertIn("32768", str(ctx.exception))

    def test_server_answers_byte_ranges(self):
        out, _ = self.bundle("ranges")
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(serve.Handler, bundle=out))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        try:
            url = f"http://127.0.0.1:{srv.server_address[1]}/bundle/run/grains.i16"
            raw = open(os.path.join(out, "run", "grains.i16"), "rb").read()
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=800-815"}))
            self.assertEqual((r.status, r.read(), r.headers["Content-Range"]), (206, raw[800:816], f"bytes 800-815/{len(raw)}"))
            self.assertEqual(urllib.request.urlopen(url).read(), raw)                 # no Range: whole file
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={len(raw) - 2}-{len(raw) + 9}"}))
            self.assertEqual(r.read(), raw[-2:])                                     # past the end: what is there
            with self.assertRaises(urllib.error.HTTPError) as ctx:
                urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={len(raw) + 5}-{len(raw) + 9}"}))
            self.assertEqual(ctx.exception.code, 416)
            with self.assertRaises(urllib.error.HTTPError):                          # never outside the bundle
                urllib.request.urlopen(urllib.request.Request(url.replace("run/grains.i16", "../../input"), headers={"Range": "bytes=0-5"}))
            gz = gzip.compress(raw)                                                  # .gz files: sent as stored, gzip-encoded
            open(os.path.join(out, "run", "t.gz"), "wb").write(gz)
            r = urllib.request.urlopen(url.replace("grains.i16", "t.gz"))
            self.assertEqual((r.headers["Content-Encoding"], r.read()), ("gzip", gz))
            r = urllib.request.urlopen(urllib.request.Request(url.replace("grains.i16", "t.gz"), headers={"Range": "bytes=0-5"}))
            self.assertEqual((r.headers["Content-Encoding"], r.read()), (None, gz[:6]))
            with self.assertRaises(urllib.error.HTTPError) as ctx:
                urllib.request.urlopen(url.replace("grains.i16", "missing.gz"))
            self.assertIsNone(ctx.exception.headers["Content-Encoding"])
        finally:
            srv.shutdown()

    def test_server_answers_conditional_requests(self):
        out, _ = self.bundle("cond")
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(serve.Handler, bundle=out))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        try:
            url = f"http://127.0.0.1:{srv.server_address[1]}/bundle/run/grains.i16"
            raw = open(os.path.join(out, "run", "grains.i16"), "rb").read()
            r = urllib.request.urlopen(url)
            etag = r.headers["ETag"]
            self.assertEqual((r.read(), r.headers["Cache-Control"], r.headers["Accept-Ranges"]), (raw, "no-cache", "bytes"))
            with self.assertRaises(urllib.error.HTTPError) as ctx:                    # unchanged: a 304 without a body
                urllib.request.urlopen(urllib.request.Request(url, headers={"If-None-Match": etag}))
            self.assertEqual(ctx.exception.code, 304)
            self.assertEqual(urllib.request.urlopen(urllib.request.Request(url, headers={"If-None-Match": etag + "x"})).read(),
                             raw)                                                     # a stale etag: the file again
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=8-15", "If-None-Match": etag + "x"}))
            self.assertEqual((r.status, r.read(), r.headers["Content-Range"]), (206, raw[8:16], f"bytes 8-15/{len(raw)}"))
            with self.assertRaises(urllib.error.HTTPError) as ctx:                    # current etag: the client can keep using its copy
                urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=8-15", "If-None-Match": etag}))
            self.assertEqual(ctx.exception.code, 304)
        finally:
            srv.shutdown()

    def test_server_streams_a_large_file(self):
        import tracemalloc
        out, _ = self.bundle("stream")
        big = os.path.join(out, "run", "big.bin")
        with open(big, "wb") as f:
            f.truncate(200 * 2 ** 20)                                                 # sparse: 200 MB of zeros, no disk used
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(serve.Handler, bundle=out))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        tracemalloc.start()
        try:
            n = 0
            with urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/bundle/run/big.bin") as r:
                while chunk := r.read(2 ** 20):
                    n += len(chunk)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
            srv.shutdown()
        self.assertEqual(n, 200 * 2 ** 20)
        self.assertLess(peak, 20 * 2 ** 20)                                           # streamed, never held whole

    def test_server_binds_ipv6(self):
        import socket
        try:
            socket.socket(socket.AF_INET6).bind(("::1", 0))
        except OSError:
            self.skipTest("no IPv6 here")
        out, _ = self.bundle("ipv6")
        with socket.socket(socket.AF_INET6) as s:
            s.bind(("::1", 0))
            port = s.getsockname()[1]
        view = subprocess.Popen([sys.executable, "-m", "hamrvis", "view", out, "--host", "::1", "-p", str(port), "--no-browser"],
                                cwd=os.path.dirname(HERE), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        try:
            url, direct = f"http://[::1]:{port}/bundle/manifest.json", urllib.request.build_opener(urllib.request.ProxyHandler({}))
            for _ in range(100):
                try:
                    body = direct.open(url).read()
                    break
                except OSError:
                    time.sleep(0.1)
            self.assertEqual(json.loads(body)["format"], "hamrvis-bundle")
        finally:
            view.terminate()
            text = view.communicate()[0]
        self.assertIn(f"Open http://[::1]:{port}/", text)

    def test_serve_refuses_an_address_not_of_this_machine(self):
        out, _ = self.bundle("serve-host")
        with self.assertRaisesRegex(SystemExit, "give an address of this machine with --host"):
            serve.serve(out, 0, browser=False, host="192.0.2.1")                    # TEST-NET-1: never local


if __name__ == "__main__":
    unittest.main()


class Wording(unittest.TestCase):
    """Users read the freezing temperature as T_f (Tc would mean the Curie temperature) and grains the laser
    erased as "erased"; the viewer, the command line and the manual keep to that."""

    ROOT = Path(__file__).resolve().parent.parent
    FILES = ["hamrvis/viewer/app.js", "hamrvis/viewer/index.html", "hamrvis/__main__.py", "hamrvis/reduce.py",
             "hamrvis/vampire.py", "hamrvis/inspect.py", "docs/user-guide.md", "docs/how-it-works.md",
             "docs/bundle-format.md", "docs/decisions.md", "README.md"]

    def lines(self):
        for f in self.FILES:
            for n, line in enumerate((self.ROOT / f).read_text(encoding="utf-8").splitlines(), 1):
                yield f, n, line

    def test_no_melted(self):
        bad = [f"{f}:{n}" for f, n, line in self.lines() if re.search(r"melt", line, re.I)]
        self.assertEqual(bad, [])

    def test_tc_only_for_curie_temperature(self):
        # allowed: the keys older bundles store the freezing temperature under (read for compatibility, never shown),
        # on lines that say so or read them (e.Tc)
        legacy = re.compile(r"1\.1\.0 and earlier|e\.Tc")
        bad = [f"{f}:{n}: {line.strip()}" for f, n, line in self.lines()
               if re.search(r"\bT_?c\b|T<sub>c</sub>|--tc\b", line) and not legacy.search(line)]
        self.assertEqual(bad, [])

    def test_command_line_has_no_tc(self):
        r = subprocess.run([sys.executable, "-m", "hamrvis", "reduce", "--help"], cwd=self.ROOT, capture_output=True, text=True)
        self.assertIn("--freezing-temperature", r.stdout)
        self.assertNotIn("--tc", r.stdout)


class LeadIn(unittest.TestCase):
    """hamr:lead-in-length: the first bit 3 nm into the film, so that it is recorded on the film after the freeze lag;
    once in one job and once over two (scenarios/lead-in and lead-in-split, made with VAMPIRE's lead-in)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.out = os.path.join(cls.tmp, "lead-in")
        reduce.reduce([os.path.join(SCEN, "lead-in"), os.path.join(SCEN, "lead-in-split")], cls.out, workers=1)
        cls.runs = {e["id"]: e for e in json.load(open(os.path.join(cls.out, "manifest.json")))["runs"]}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_head_model_follows_vampire(self):
        for e in self.runs.values():
            hc, p = e["head_check"], e["hamr"]
            self.assertEqual((hc["B_applied"]["bad"], hc["positions"]["bad"]), (0, 0), e["id"])
            self.assertGreater(hc["B_applied"]["rows"], 1000)
            self.assertEqual((p["lead"], p["bits_per_track"], p["written"], p["written_source"]), (3.0, 2, 2, "log"))
            self.assertEqual(p["nl"], round(3.0 / p["step_nm"]))
            self.assertEqual(p["nt"], p["bits_per_track"] * p["nb"] + 2 * p["ne"] + p["nl"])

    def test_first_bit_on_the_film(self):
        e = self.runs["write"]
        self.assertGreater(e["hamr"]["lead"] - e["freeze_lag_nm"], 0)
        self.assertFalse([n for n in e.get("notes", []) if "first bit" in n])
        first = [a for a in e["analysis"]["grains"] if a["bit"] == 0 and a["category"] not in ("unheated", "empty")]
        self.assertTrue(first and all(a["intended"] for a in first), "no erased grain scored in the first bit")

    @unittest.skipUnless(shutil.which("node"), "node not installed")
    def test_viewer_scores_with_the_lead_in(self):
        e = self.runs["write"]
        self.assertEqual(viewer_scores(e, e["freeze_lag_nm"]), [[a["bit"], a["intended"] or 0, a["correct"]] for a in e["analysis"]["grains"]])

    def test_two_jobs_equal_one(self):
        a, b = self.runs["write"], self.runs["job1"]
        self.assertEqual(len(b["segments"]), 2)
        for k in ("hamr", "analysis", "freezing", "freeze_lag_nm", "head_check"):
            self.assertEqual(a[k], b[k], msg=k)

    def test_verify(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.verify(self.out), 0)

    def test_advice_without_a_lead_in(self):
        # the write without a lead-in records its first bit partly off the film (lag 2.7 nm), and the reduce says so
        out = os.path.join(self.tmp, "no-lead-in")
        reduce.reduce([os.path.join(SCEN, "write-only")], out, workers=1, opts=dict(snapshots=False))
        w = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
        note = [n for n in w["notes"] if "first bit" in n]
        self.assertEqual(len(note), 1, w.get("notes"))
        self.assertIn(f"hamr:lead-in-length = {math.ceil(w['freeze_lag_nm'])} !nm", note[0])
        h = vp.Hamr(os.path.join(SCEN, "write-only", "write"))
        self.assertIn("may be recorded partly off the film", inspect.lead_in_advice(h))
        self.assertIn("lies whole on the film", inspect.lead_in_advice(vp.Hamr(os.path.join(SCEN, "lead-in", "write"))))
