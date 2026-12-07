"""Tests for the LLB bundle writer (hamrvis.llb.reduce): a run directory of MARS/LLB output is
reduced to a standard bundle the viewer reads (grain series, recorded head trajectory, written
bits, and the standard head model + write analysis run on the record).

Reuses the synthetic run from tests.test_llb (3 cells, 2 sparse snapshots, 8-row trajectory).
The synthetic run is not a physically consistent HAMR write (one track, +/- field, cells far from
the writer), so these tests assert the bundle's structure and provenance, not the physics: the
real run's numbers are checked by the end-to-end reduce in the acceptance tests.
"""
import contextlib
import io
import json
import os
import tempfile
import unittest

import numpy as np
from hamrvis import inspect, llb
from tests.test_llb import make_run


def q16(v):
    """int16 quantisation as the writer does it."""
    return int(np.rint(np.clip(np.asarray(v, np.float64), -1, 1) * 32767))


class LlbBundle(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root, self.out = self.tmp.name, os.path.join(self.tmp.name, "bundle")
        self.run = os.path.join(root, "MARS", "Run_000")
        os.makedirs(self.run)
        make_run(self.run)

    def tearDown(self):
        self.tmp.cleanup()

    def reduce(self, opts=None):
        # the synthetic run's field alternates +/-z in one track, so skip the transition stage
        llb.reduce([self.run], self.out,
                   opts=dict(grain_precision=16, jitter=False, **(opts or {})))
        return json.load(open(os.path.join(self.out, "manifest.json")))

    def test_run_dirs(self):
        self.assertEqual(llb.run_dirs([self.run]), [self.run])                    # the run given directly
        self.assertEqual(llb.run_dirs([os.path.dirname(self.run)]), [self.run])   # a folder of runs
        os.makedirs(os.path.join(self.tmp.name, "empty"))
        self.assertEqual(llb.run_dirs([os.path.join(self.tmp.name, "empty")]), [])  # no runs
        with self.assertRaises(SystemExit):
            llb.run_dirs([os.path.join(self.tmp.name, "nope")])

    def test_inspect(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            inspect.inspect([os.path.dirname(self.run)])
        text = out.getvalue()
        self.assertIn("Run_000: media GranularMedia_HAMR, 3 cells", text)
        self.assertIn("track 0 (writer_y 40.00 nm)", text)
        self.assertEqual(text.count("frame   1:"), 1)            # two frames: each listed once

    def test_manifest(self):
        man = self.reduce()
        e = man["runs"][0]
        self.assertEqual(e["id"], "Run_000")
        self.assertEqual(e["type"], "llb")
        self.assertEqual(e["title"], "Write")
        self.assertEqual(e["dt"], 2e-9)                       # sim:output-spins-time
        self.assertEqual(e["size_nm"], [22.0, 2.0, 10.0])     # cells' bounding box (no SystemMin)
        self.assertEqual(e["n_atoms"], 3)                     # one grain (cell) per cell
        self.assertEqual(e["magnetic_types"], [0])
        self.assertTrue(os.path.exists(os.path.join(self.out, e["id"], "grains.i16")))
        self.assertTrue(e["input"]["sim:program"].startswith("MARS"))
        self.assertEqual(e["grain_series"], dict(frames=2, lead=["time", "temperature"]))
        # no atom snapshots or grain map: the grain itself is the magnetic unit (film from polygons)
        self.assertNotIn("snapshots", e)
        self.assertFalse(os.path.exists(os.path.join(self.out, e["id"], "top")))
        # the film is drawn from the cells' exact polygons
        self.assertEqual(e["grains"]["id"], [0, 1, 2])
        self.assertEqual(e["grains"]["atoms"], [1, 1, 1])
        self.assertEqual(len(e["grains"]["outline"][0]), 4)
        # film frame: system origin at (0, 0), per-track bit origin in the hamr dict's bit_x0
        self.assertTrue(any("bit_x0" in n for n in e["notes"]))

    def test_grain_series(self):
        self.reduce()
        m = np.fromfile(os.path.join(self.out, "Run_000", "grains.i16"), np.int16).reshape(2, 3, 4)
        self.assertEqual(int(m[0, 0, 2]), -32767)             # anchor cell 0: -z
        self.assertEqual(int(m[0, 1, 0]), q16(0.3))           # frame 0: cell 1 as written
        self.assertEqual(int(m[0, 1, 2]), q16(0.94))
        self.assertEqual(int(m[0, 1, 3]), q16(np.sqrt(0.3**2 + 0.1**2 + 0.94**2)))
        self.assertEqual(int(m[0, 2, 2]), -32767)             # anchor cell 2
        # frame 1: cell 0 flipped; cell 1 keeps frame 0's state (delta merge), cell 2 the anchor
        self.assertEqual(int(m[1, 0, 2]), 32767)
        self.assertEqual(int(m[1, 0, 3]), 32767)
        self.assertEqual(int(m[1, 1, 0]), q16(0.3))
        self.assertEqual(int(m[1, 1, 2]), q16(0.94))
        self.assertEqual(int(m[1, 2, 2]), -32767)
        lead = np.fromfile(os.path.join(self.out, "Run_000", "grain_lead.f64"), np.float64).reshape(2, 2)
        self.assertTrue(np.allclose(lead[:, 0], [2.05e-9, 4.05e-9]))
        self.assertTrue(np.allclose(lead[:, 1], [745.0, 745.0]))  # the hottest grain of the frame

    def test_grain_temperature_series(self):
        self.reduce()
        T = np.fromfile(os.path.join(self.out, "Run_000", "grain_T.f32"), np.float32).reshape(2, 3)
        # frame 0: anchor 0, cell 1 heated to 745, anchor 0; frame 1: cell 0 320, cell 1 745, anchor 0
        self.assertEqual([int(round(v)) for v in T[0]], [0, 745, 0])
        self.assertEqual([int(round(v)) for v in T[1]], [320, 745, 0])

    def test_trajectory_file(self):
        man = self.reduce()
        tcols = man["runs"][0]["llb"]["traj"]["columns"]
        # the column set the head model (llb_head.MarsHead) reads
        for c in ("time", "laser_center_x", "laser_center_y", "field_center_x", "field_center_y",
                  "field_z", "field_abs", "track"):
            self.assertIn(c, tcols)
        n = man["runs"][0]["llb"]["traj"]["rows"]
        self.assertEqual(n, 8)
        data = np.fromfile(os.path.join(self.out, "Run_000", "traj.f32"), np.float32).reshape(n, len(tcols))
        self.assertTrue(np.allclose(np.unique(data[:, tcols.index("track")]), [0.0]))
        # the recorded writer's field is zero on the lead-in and trailing rows (rows 0 and 7)
        fa = data[:, tcols.index("field_abs")]
        self.assertEqual(int(np.count_nonzero(fa)), 6)

    def test_bits_and_head(self):
        man = self.reduce()
        e = man["runs"][0]
        llb_ = e["llb"]
        # the synthetic cfg names no data-sequence, so bits carry no value (None) but a cell in x
        self.assertEqual(llb_["bits_per_track"], 4)
        self.assertEqual([b["bit"] for b in llb_["bits"]], [0, 1, 2, 3])
        self.assertEqual([b["track"] for b in llb_["bits"]], [0, 0, 0, 0])
        # no storage:padding-x in the synthetic cfg and too few bits to fit a grid: origin 0
        self.assertEqual(e["hamr"]["bit_x0"], [0.0])
        self.assertEqual([b["x0"] for b in llb_["bits"]], [0.0, 15.0, 30.0, 45.0])
        self.assertEqual(llb_["tracks"][0]["origin_film"], 0.0)
        # a single track, estimated (too few bits to fit a grid), at the recorded writer y
        self.assertEqual(len(llb_["tracks"]), 1)
        self.assertTrue(llb_["tracks"][0]["estimated"])
        self.assertEqual(llb_["estimated_tracks"], [0])
        # the standard head model is stored and run on the record (e["hamr"], e["head_check"])
        self.assertIsNotNone(e["hamr"])
        self.assertEqual(e["hamr"]["n_tracks"], 1)
        self.assertEqual(e["hamr"]["bits_per_track"], 4)
        self.assertEqual(e["hamr"]["written"], 4)
        self.assertIn("bit origin", e["head_check"])
        self.assertIn("peak temperature", e["head_check"])
        self.assertIsNotNone(e["analysis"])                    # the standard write analysis ran

    def test_padding_x_origin(self):
        # MARS marches the whole bit grid storage:padding-x past the system origin
        # (StorageInfo: not split on both sides), so the bit origin is padding-x, not padding-x/2
        with open(os.path.join(self.run, "input.cfg"), "a", encoding="utf-8") as f:
            f.write("storage:padding-x = 12 ! nm\n")
        man = self.reduce()
        e = man["runs"][0]
        self.assertEqual(e["hamr"]["bit_x0"], [12.0])
        self.assertEqual([b["x0"] for b in e["llb"]["bits"]], [12.0, 27.0, 42.0, 57.0])
        self.assertEqual(e["llb"]["tracks"][0]["origin_film"], 12.0)
        self.assertEqual(e["head_check"]["bit origin"]["cfg_padding_x_nm"], 12.0)

    def test_no_grain_temperature(self):
        man = self.reduce(opts=dict(grain_T=False))
        e = man["runs"][0]
        self.assertNotIn("grain_T", e["llb"])
        self.assertFalse(os.path.exists(os.path.join(self.out, e["id"], "grain_T.f32")))


if __name__ == "__main__":
    unittest.main()
