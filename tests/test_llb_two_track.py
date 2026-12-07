"""The per-write-window analysis on a synthetic two-track MARS/LLB run (hamrvis.llb.reduce): the writer sweeps
track 0 and then track 1, so the bundle's write analysis comes out once per write window, with a grain heated
by both sweeps keeping a distinct decision (frame and T_dec) for each — the multi-track defect the per-window
analysis fixes (a pooled run kept one decision per grain).

The run is structural, not physical (as tests/test_llb.py's): three cells, two snapshots, a 16-row trajectory.
"""
import json
import math
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.request

import numpy as np
from hamrvis import llb
from tests.test_llb import _chunks, _write
from tests.test_viewer_smoke import HERE, ROOT, have_playwright


def make_run(d):
    """Three cells (2 on track 0 at y = 40, 1 on track 1 at y = 70), 2 snapshots, a 16-row trajectory whose
    first 8 rows write track 0 (y = 40) and the last 8 track 1 (y = 70). storage:padding-y = 25 puts the track
    centres at 25 + (t + 0.5) * TW, TW = 30 from the recorded track pitch (40, 70)."""
    media = "GranularMedia_HAMR"
    # The cells are given in the system frame (the run's SystemMin at (0, 0)), as writer_trajectory.dat is;
    # the bundle re-based film frame puts the track centres at 25 + (t + 0.5) * 30 = 40 (track 0) and 70 (track 1):
    # A, B on track 0, C on track 1.
    _write(d, f"{media}.Cells", _chunks([
        # A: track 0, unheated throughout. B: track 0, dips in frame 0 (the track-0 window).
        # C: track 1, dips in frame 0 (under the track-0 sweep, 30 nm across) and again in frame 2 (track 1's own
        # sweep) - the boundary grain: a decision in each write window, at different frames and temperatures.
        (0, {"ID": 0, "Vol": 10.0, "Dia": 3.5, "Pos": (9.0, 79.0),
             "Vertices": (10.0, 79.0, 9.0, 79.0, 8.0, 79.0, 9.0, 78.0)}),
        (1, {"ID": 1, "Vol": 10.0, "Dia": 3.5, "Pos": (19.0, 79.0),
             "Vertices": (20.0, 79.0, 19.0, 79.0, 18.0, 79.0, 19.0, 78.0)}),
        (2, {"ID": 2, "Vol": 10.0, "Dia": 3.5, "Pos": (14.0, 109.0),
             "Vertices": (15.0, 109.0, 14.0, 109.0, 13.0, 109.0, 14.0, 108.0)}),
    ]))
    _write(d, f"{media}.Elements", _chunks([
        (0, {"CellID": 0, "LayerID": 0, "m": (-0.0, -0.0, -1.0), "Ms": 737000, "ea": (0.0, 0.0, 1.0),
               "Tc": 700.0, "Vol": 1.0e-25, "Temperature": 0.0, "H_appl": (0.0, 0.0, 0.0), "mTdep": "bulk"}),
        (1, {"CellID": 1, "LayerID": 0, "m": (0.0, 0.0, 1.0), "Ms": 737000, "ea": (0.0, 0.0, 1.0),
               "Tc": 710.0, "Vol": 1.0e-25, "Temperature": 0.0, "H_appl": (0.0, 0.0, 0.0), "mTdep": "bulk"}),
        (2, {"CellID": 2, "LayerID": 0, "m": (-0.0, -0.0, -1.0), "Ms": 737000, "ea": (0.0, 0.0, 1.0),
               "Tc": 690.0, "Vol": 1.0e-25, "Temperature": 0.0, "H_appl": (0.0, 0.0, 0.0), "mTdep": "bulk"}),
    ]))
    _write(d, f"{media}.Self",
           "_NumCells: 3\n_inSysDim: 30 80\n_TcStandard: 0.05\n_ParameterSeed: 1234\n" "SystemMin: -1 39\n")
    _write(d, f"{media}.Materials", _chunks(
        [(0, {"zTop": 10, "Thickness": 10, "materialID": "fept", "Ms": 737000, "Tcinf": 750})]))
    # A cell melts when |m| dips below 0.1 (heated) and it is decided the frame after its m_z drops below 0.05 in
    # the final direction - so each cell dips, then recovers to full polarisation by the end of the window: B on the
    # track-0 sweep (window 0 = frames 0-1, frames 2-3 on track 1), C on both sweeps - once under the track-0 laser
    # 30 nm across it, once under its own track's laser - the boundary grain with a decision in each write window.
    _write(d, f"{media}_0.TinyElements", _chunks([
        (0, {"CellID": 1, "LayerID": 0, "m": (0.0, 0.0, 0.03), "Temperature": 745.0, "H_appl": (0.6, 0.0, 0.8)}),
        (1, {"CellID": 2, "LayerID": 0, "m": (0.0, 0.0, 0.02), "Temperature": 500.0, "H_appl": (-0.5, 0.0, 0.5)}),
    ]))
    _write(d, f"{media}_1.TinyElements", _chunks([
        (0, {"CellID": 1, "LayerID": 0, "m": (0.0, 0.0, 1.0), "Temperature": 350.0, "H_appl": (0.0, 0.0, 0.0)}),
        (1, {"CellID": 2, "LayerID": 0, "m": (0.0, 0.0, 1.0), "Temperature": 380.0, "H_appl": (0.0, 0.0, 0.0)}),
    ]))
    _write(d, f"{media}_2.TinyElements", _chunks([
        (0, {"CellID": 2, "LayerID": 0, "m": (0.0, 0.0, 0.02), "Temperature": 745.0, "H_appl": (0.6, 0.0, 0.8)}),
    ]))
    _write(d, f"{media}_3.TinyElements", _chunks([
        (0, {"CellID": 2, "LayerID": 0, "m": (0.0, 0.0, 1.0), "Temperature": 350.0, "H_appl": (0.0, 0.0, 0.0)}),
    ]))
    hdr = "time writer_x writer_y laser_center_x laser_center_y field_center_x field_center_y track bit_id " \
          "bit_value field_x field_y field_z\n"
    rows = []
    for t in range(2):                       # track 0 (rows 0-7), then track 1 (rows 8-15), system frame: 0.5 ns apart
        y = 79.0 + 30.0 * t
        for k in range(8):
            i = t * 8 + k
            tm = (0.55 + 0.5 * i) * 1e-9
            x = 5.0 + 5.0 * k
            lead_in = k == 0
            bit = min(max(0, (k - 1) // 2), 3)
            value = 1 if (lead_in or (k - 1) % 4 < 2) else 0
            field = not (k == 0 or k == 7)   # lead-in and trailing rows carry no field (as in the real runs)
            fx = x - 35.0
            uz = 0.766 if field else 0.0
            fz = -uz if value else uz        # +/- per the bit's value
            rows.append(f"{tm:.1e} {x:.1f} {y:.1f} {x:.1f} {y:.1f} {fx:.1f} {y:.1f} {t} {bit} {value} "
                        f"{fz / uz * 0.643 if field else 0.0:.3f} 0.0 {fz:.3f}")
    _write(d, "writer_trajectory.dat", hdr + "\n".join(rows) + "\n")
    _write(d, "input.cfg",
           "# synthetic two-track write\nsim:type = hamr_write\nsim:output-spins = true\n"
           "sim:output-spins-time = 2 ! ns\nmedia:size-X = 30 ! nm\nmedia:size-Y = 80 ! nm\n"
           "storage:padding-y = 25 ! nm\nIntegrator:Type = LLB\n")
    return media


class LlbTwoTrackBundle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.out = os.path.join(cls.tmp, "bundle")
        cls.run_dir = os.path.join(cls.tmp, "MARS", "Run_000")
        os.makedirs(cls.run_dir)
        make_run(cls.run_dir)
        llb.reduce([cls.run_dir], cls.out, opts=dict(grain_precision=16))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def setUp(self):
        self.man = json.load(open(os.path.join(self.out, "manifest.json")))
        self.e = next(e for e in self.man["runs"] if e.get("analysis"))

    @unittest.skipUnless(have_playwright(), "needs node and playwright")
    def test_viewer_shows_the_head_check(self):
        with socket.socket() as s:
            s.bind(("127.0.0.1", 0))
            port = s.getsockname()[1]
        view = subprocess.Popen([sys.executable, "-m", "hamrvis", "view", self.out, "-p", str(port), "--no-browser"],
                                cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            url = f"http://127.0.0.1:{port}/"
            for _ in range(100):
                try:
                    urllib.request.urlopen(url)
                    break
                except OSError:
                    time.sleep(0.1)
            r = subprocess.run(["node", "viewer_details.js", url, self.e["id"]], cwd=HERE, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr)
            rows = json.loads(r.stdout)
        finally:
            view.terminate()
            view.wait()
        self.assertNotIn("head position and field", rows)                 # VAMPIRE's check, not a MARS run's
        self.assertEqual(rows["bit origin"], "0 nm (storage:padding-x)")
        head = rows["head record against input.cfg"]
        self.assertIn("track padding y: input.cfg 25 nm, recorded 25 nm", head)
        self.assertIn("writer speed: input.cfg 22 m/s, recorded 10 m/s", head)
        self.assertIn("field behind laser (NPS): input.cfg 0 nm, recorded 35 nm", head)

    def test_note_sentences_are_separated(self):
        self.assertFalse([n for n in self.e["notes"] if "nmthe" in n])

    def test_model_tracks(self):
        self.assertEqual(self.e["hamr"]["n_tracks"], 2)
        self.assertEqual(self.e["hamr"]["TW"], 30.0)                       # recorded pitch (40, 70)
        self.assertEqual(self.e["hamr"]["pad"], 25.0)                      # storage:padding-y

    def test_two_write_windows(self):
        a = self.e["analysis"]
        self.assertIsInstance(a, list)
        self.assertEqual([w["track"] for w in a], [0, 1])
        for w in a:
            self.assertEqual(len(w["analysis"]["grains"]), 3)
            self.assertIn("freezing", w)
            self.assertIn("freeze_lag_nm", w)
            self.assertEqual(len(w["window"]), 2)                          # the window's ns range
        # run-level pooled keys are gone: T_f and lag live per window
        self.assertNotIn("freezing", self.e)
        self.assertNotIn("freeze_lag_nm", self.e)

    def test_boundary_grain_keeps_a_decision_per_window(self):
        a = self.e["analysis"]
        c0, c1 = a[0]["analysis"]["grains"][2], a[1]["analysis"]["grains"][2]
        for g in (c0, c1):                                                # heated under both sweeps
            self.assertNotIn(g["category"], ("unheated", "empty"))
            self.assertIn("decision_frame", g)
            self.assertIn("T_dec", g)
        self.assertNotEqual(c0["decision_frame"], c1["decision_frame"])   # distinct decisions per write
        self.assertNotAlmostEqual(c0["T_dec"], c1["T_dec"], delta=0.05)

    def test_intended_only_on_the_windows_track(self):
        a = self.e["analysis"]
        # cells 0, 1 (y = 40) are on track 0; cell 2 (y = 70) on track 1
        for i in range(3):
            own = 0 if i < 2 else 1
            for j, w in enumerate(a):
                self.assertEqual(w["analysis"]["grains"][i]["intended"] is None, own != w["track"])

    def test_jitter_is_per_window(self):
        j = self.e["jitter"]
        self.assertIsInstance(j, list)
        self.assertEqual(len(j), 2)
        for r in j:
            self.assertIn("track", r)
            self.assertIn("window", r)
            self.assertIn("erasure", r)
            self.assertIn("lag_source", r)
            self.assertEqual(r["computed_by"], "hamrvis reduce")

    def test_reanalyses(self):
        """The track written earlier (0) is re-read after the later adjacent write (1): its profile at the end
        of that sweep, profile only; the later-written track's window has no re-read. The set analysis is gone
        (no run-level sets, no set_profiles.f32; the pixel mesh documents the mesh the re-reads use)."""
        j = self.e["jitter"]
        ra = j[0]["reanalyses"]
        self.assertEqual(len(ra), 1)
        self.assertEqual(ra[0]["after"], 1)
        self.assertIsInstance(ra[0]["frame"], int)
        self.assertEqual(set(ra[0]), {"after", "frame", "profile"})
        p = ra[0]["profile"]
        self.assertEqual(set(p), {"x0", "dx", "m"})
        self.assertEqual(len(p["m"]), self.e["pixel"]["nx"])
        self.assertEqual(j[1]["reanalyses"], [])                 # nothing was written after track 1
        self.assertEqual(set(self.e["pixel"]), {"x0", "y0", "nx", "ny", "pitch"})
        self.assertNotIn("sets", self.e)
        self.assertFalse(os.path.exists(os.path.join(self.out, self.e["id"], "set_profiles.f32")))


if __name__ == "__main__":
    unittest.main()
