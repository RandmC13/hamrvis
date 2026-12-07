"""Tests for the MARS/LLB reader (hamrvis.llb) on a small synthetic run.

The synthetic run uses sparse TinyElements frames on purpose: run_000's frames all
happen to be full dumps, so a synthetic run is what exercises the "unlisted cell keeps
its previous value" delta semantics the reader must implement.
"""
import json
import os
import tempfile
import unittest

import numpy as np
from hamrvis import llb


def _chunks(items):
    """items: list of (index, {key: value}); 'value' is a number, tuple or string."""
    lines = []
    for i, f in items:
        lines.append(f"--- {i} ---")
        for k, v in f.items():
            if isinstance(v, tuple) and k in ("Vertices",):
                pass
            if isinstance(v, tuple):
                lines.append(f"{k}: ({len(v)}) " + " ".join(repr(float(x)) for x in v))
            elif isinstance(v, str):
                lines.append(f"{k}: {v}")
            else:
                lines.append(f"{k}: {v}")
    lines.append("--- END ---")
    return "\n".join(lines) + "\n"


def _write(d, name, text):
    with open(os.path.join(d, name), "w", encoding="utf-8") as f:
        f.write(text)


def make_run(d):
    """A 3-cell granular media, 2 snapshots (the 2nd sparse), an 8-row writer trajectory
    and a minimal input.cfg."""
    media = "GranularMedia_HAMR"
    _write(d, f"{media}.Cells", _chunks([
        (0, {"ID": 0, "Vol": 10.0, "Dia": 3.5, "Pos": (0.0, 0.0), "Vertices": (1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0)}),
        (1, {"ID": 1, "Vol": 10.0, "Dia": 3.5, "Pos": (10.0, 0.0), "Vertices": (11.0, 0.0, 10.0, 1.0, 9.0, 0.0, 10.0, -1.0)}),
        (2, {"ID": 2, "Vol": 10.0, "Dia": 3.5, "Pos": (20.0, 0.0), "Vertices": (21.0, 0.0, 20.0, 1.0, 19.0, 0.0, 20.0, -1.0)}),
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
           "_NumCells: 3\n_inSysDim: 30 10\n_TcStandard: 0.05\n_ParameterSeed: 1234\n")
    _write(d, f"{media}.Materials", _chunks(
        [(0, {"zTop": 10, "Thickness": 10, "materialID": "fept", "Ms": 737000, "Tcinf": 750})]))
    # snapshot 0: only cell 1 changed (heated + field on); snapshot 1: sparser, only cell 0.
    _write(d, f"{media}_0.TinyElements", _chunks([
        (0, {"CellID": 1, "LayerID": 0, "m": (0.3, -0.1, 0.94), "Temperature": 745.0, "H_appl": (0.6, 0.0, 0.8)}),
    ]))
    _write(d, f"{media}_1.TinyElements", _chunks([
        (0, {"CellID": 0, "LayerID": 0, "m": (0.0, 0.0, 1.0), "Temperature": 320.0, "H_appl": (0.0, 0.0, 0.0)}),
    ]))
    # 8 rows 0.5 ns apart: writer == laser centre, field centre 35 nm behind the laser,
    # field off on the first and last rows (lead-in and trailing), +/- per bit value.
    _write(d, "writer_trajectory.dat",
           "time writer_x writer_y laser_center_x laser_center_y field_center_x field_center_y track bit_id bit_value field_x field_y field_z\n"
           "5.5e-10 0.0 40.0 0.0 40.0 -35.0 40.0 0 0 0 0.0 0.0 0.0\n"
           "1.05e-9 5.0 40.0 5.0 40.0 -30.0 40.0 0 0 1 -0.643 0.0 -0.766\n"
           "1.55e-9 10.0 40.0 10.0 40.0 -25.0 40.0 0 0 1 -0.643 0.0 -0.766\n"
           "2.05e-9 15.0 40.0 15.0 40.0 -20.0 40.0 0 1 0 0.643 0.0 0.766\n"
           "2.55e-9 20.0 40.0 20.0 40.0 -15.0 40.0 0 1 0 0.643 0.0 0.766\n"
           "3.05e-9 25.0 40.0 25.0 40.0 -10.0 40.0 0 2 1 -0.643 0.0 -0.766\n"
           "3.55e-9 30.0 40.0 30.0 40.0 -5.0 40.0 0 3 0 0.643 0.0 0.766\n"
           "4.05e-9 35.0 40.0 35.0 40.0 0.0 40.0 0 3 0 0.0 0.0 0.0\n")
    _write(d, "input.cfg",
           "# synthetic\nsim:type = hamr_write\nsim:output-spins = true\nsim:output-spins-time = 2 ! ns\n"
           "media:size-X = 30 ! nm\nmedia:size-Y = 10 ! nm\nIntegrator:Type = LLB\n")
    return media


class LlbReader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run = os.path.join(self.tmp.name, "Run_000")
        os.makedirs(self.run)
        self.media = make_run(self.run)

    def tearDown(self):
        self.tmp.cleanup()

    def test_read_cells(self):
        r = llb.read_run(self.run, frames=False)
        self.assertEqual(r["media"], self.media)
        self.assertEqual(len(r["cells"]["cell_ids"]), 3)
        self.assertTrue(np.allclose(r["cells"]["pos"], [[0, 0], [10, 0], [20, 0]]))
        self.assertEqual(r["cells"]["vertices"][0].shape, (4, 2))
        self.assertEqual(r["self"]["NumCells"], 3)

    def test_read_elements(self):
        r = llb.read_run(self.run, frames=False)
        e = r["elements"]
        self.assertEqual(e["const"]["mTdep"], "bulk")
        self.assertTrue(np.allclose(e["Tc"], [700, 710, 690]))
        self.assertEqual(e["m"].shape, (3, 3))

    def test_cfg(self):
        r = llb.read_run(self.run, frames=False)
        self.assertEqual(llb.cfg_float(r["cfg"], "sim", "output-spins-time"), 2.0)
        self.assertEqual(r["frame_dt_ns"], 2.0)

    def test_trajectory(self):
        t = llb.read_trajectory(os.path.join(self.run, "writer_trajectory.dat"))
        self.assertEqual(len(t["time"]), 8)
        self.assertEqual(t["columns"][:3], ["time", "writer_x", "writer_y"])
        self.assertEqual(int(t["bit_id"][3]), 1)
        self.assertEqual(int(t["bit_value"][3]), 0)
        self.assertTrue(np.allclose(t["laser_center_x"], t["writer_x"]))

    def test_frame_windows(self):
        """t0 = first row minus one row step (0.55 - 0.5 = 0.05 ns); 2 ns windows."""
        r = llb.read_run(self.run, frames=False)
        win = llb.frame_windows(r["trajectory"], r["frame_dt_ns"] * 1e-9, 2)
        want = np.array([[0.05, 2.05], [2.05, 4.05]]) * 1e-9
        self.assertTrue(np.allclose(win, want))

    def test_bit_sequences(self):
        """Only field-on rows carry a bit: 0 -> 1, 1 -> 0, 2 -> 1, 3 -> 0."""
        r = llb.read_run(self.run, frames=False)
        b = llb.bit_sequences(r["trajectory"])
        self.assertEqual(list(b), [0])
        self.assertTrue(np.array_equal(b[0]["bit_ids"], [0, 1, 2, 3]))
        self.assertTrue(np.array_equal(b[0]["values"], [1, 0, 1, 0]))

    def test_frames_sparse(self):
        """Unlisted cells keep their previous (or anchor) value; listed cells are patched."""
        r = llb.read_run(self.run)
        f = r["frames"]
        self.assertEqual(f["m"].shape, (2, 3, 3))
        self.assertEqual(f["listed"].tolist(), [1, 1])

        # frame 0: cell 1 heated by the snapshot; cells 0 and 2 still at the anchor
        self.assertTrue(np.allclose(f["m"][0, 1], [0.3, -0.1, 0.94]))
        self.assertEqual(float(f["T"][0, 1]), 745.0)
        self.assertTrue(np.allclose(f["H_appl"][0, 1], [0.6, 0.0, 0.8]))
        self.assertTrue(np.allclose(f["m"][0, 0], [0.0, 0.0, -1.0]))   # anchor
        self.assertTrue(np.allclose(f["m"][0, 2], [0.0, 0.0, -1.0]))   # anchor
        self.assertEqual(float(f["T"][0, 0]), 0.0)                      # anchor

        # frame 1: cell 0 flipped; cell 1 keeps frame 0's value (not the anchor)
        self.assertTrue(np.allclose(f["m"][1, 0], [0.0, 0.0, 1.0]))
        self.assertEqual(float(f["T"][1, 0]), 320.0)
        self.assertTrue(np.allclose(f["m"][1, 1], [0.3, -0.1, 0.94]))
        self.assertEqual(float(f["T"][1, 1]), 745.0)
        self.assertTrue(np.allclose(f["H_appl"][1, 1], [0.6, 0.0, 0.8]))
        self.assertTrue(np.allclose(f["m"][1, 2], [0.0, 0.0, -1.0]))


def make_run_v1(d):
    """make_run's geometry with TinyElements format 1 instead: a <media>.TinyElements.meta
    descriptor (whose element order is NOT the CellID order, so re-indexing is exercised)
    and full frames, each opening with '# t = <s> s'. The two frame times are the first
    two trajectory rows, and the output interval is 0.5 ns."""
    media = make_run(d)
    _write(d, "input.cfg",
           "# synthetic\nsim:type = hamr_write\nsim:output-spins = true\nsim:output-spins-time = 0.5 ! ns\n"
           "media:size-X = 30 ! nm\nmedia:size-Y = 10 ! nm\nIntegrator:Type = LLB\n")
    # element order: 0 -> CellID 2, 1 -> CellID 0, 2 -> CellID 1 (each entry: m, T, H_appl)
    dip, H0 = (0.3, -0.1, 0.94), (0.0, 0.0, 0.0)
    frames = {
        0: (5.5e-10, [(dip, 745.0, (0.6, 0.0, 0.8)),
                      ((0.0, 0.0, -1.0), 0.0, H0),
                      ((0.0, 0.0, 1.0), 320.0, H0)]),
        1: (1.05e-09, [(dip, 745.0, (0.6, 0.0, 0.8)),
                       ((0.0, 0.0, 1.0), 320.0, H0),
                       ((0.0, 0.0, 1.0), 300.0, H0)]),
    }
    with open(os.path.join(d, media + ".TinyElements.meta"), "w", newline="\n") as fh:
        fh.write(
            "# TinyElements format 1 meta: static per-element data, one line per element in element order.\n"
            f"# Frames ({media}_<k>.TinyElements) carry a \"# t = <s> s\" line then three value lines\n"
            "# per element in element order: m (vec3), Temperature (scalar), H_appl (vec3).\n"
            "fields: m Temperature H_appl\n"
            "static: CellID LayerID\n"
            "elements: 3\n"
            "2 0\n0 0\n1 0\n")
    for k, (t, elems) in frames.items():
        with open(os.path.join(d, f"{media}_{k}.TinyElements"), "w", newline="\n") as fh:
            fh.write(f"# t = {t!r} s\n")
            for m, T, H in elems:
                fh.write(" ".join(repr(float(x)) for x in m) + "\n"
                         + repr(float(T)) + "\n"
                         + " ".join(repr(float(x)) for x in H) + "\n")
    return media


class LlbReaderV1(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run = os.path.join(self.tmp.name, "Run_001")
        os.makedirs(self.run)
        self.media = make_run_v1(self.run)

    def tearDown(self):
        self.tmp.cleanup()

    def test_meta(self):
        meta = llb.frame_meta(self.media, self.run)
        self.assertEqual(meta["fields"], ("m", "Temperature", "H_appl"))
        self.assertEqual(meta["elements"], 3)
        # element order is not the CellID order
        self.assertListEqual(meta["static"]["CellID"].tolist(), [2, 0, 1])

    def test_frames_full_and_reindexed(self):
        r = llb.read_run(self.run)
        f = r["frames"]
        self.assertEqual(f["m"].shape, (2, 3, 3))
        self.assertListEqual(f["listed"].tolist(), [3, 3])
        self.assertTrue(np.allclose(f["time"], [5.5e-10, 1.05e-09]))
        dip = [0.3, -0.1, 0.94]
        # row i is the state of CellID i, whatever the element order in the files was
        self.assertTrue(np.allclose(f["m"][0][0], [0.0, 0.0, -1.0]))
        self.assertTrue(np.allclose(f["m"][0][2], dip))
        self.assertEqual(float(f["T"][0][2]), 745.0)
        self.assertTrue(np.allclose(f["H_appl"][0][2], [0.6, 0.0, 0.8]))
        # frame 1: cell 0 flipped, cell 1 cooled
        self.assertTrue(np.allclose(f["m"][1][0], [0.0, 0.0, 1.0]))
        self.assertEqual(float(f["T"][1][0]), 320.0)
        self.assertEqual(float(f["T"][1][1]), 300.0)

    def test_one_frame(self):
        r = llb.read_run(self.run, frames=False)
        meta = llb.frame_meta(self.media, self.run)
        f = llb.snapshot_frame(self.media, self.run, 0, meta)
        self.assertListEqual(f["cell_ids"].tolist(), [2, 0, 1])
        self.assertEqual(float(f["time"]), 5.5e-10)
        self.assertTrue(np.allclose(f["m"][0], [0.3, -0.1, 0.94]))      # element 0 = CellID 2

    def test_frame_times_match_the_trajectory(self):
        r = llb.read_run(self.run)
        t = r["trajectory"]["time"]
        for tf in r["frames"]["time"]:
            self.assertTrue(np.isin(tf, t).any())

    def test_reduce_uses_the_recorded_times(self):
        out = os.path.join(self.tmp.name, "bundle-v1")
        llb.reduce([self.run], out,
                   opts=dict(grain_precision=16, grain_every=1, grain_T=True, jitter=False))
        man = json.load(open(os.path.join(out, "manifest.json")))
        e = man["runs"][0]
        self.assertEqual(e["grain_series"]["frames"], 2)
        # the trajectory's field-on rows build the head model from the recorded data
        self.assertIsInstance(e["hamr"], dict)
        self.assertTrue(np.isclose(e["dt"], 5e-10, rtol=0, atol=1e-15))   # the median of the diffs
        lead = np.fromfile(os.path.join(out, e["id"], "grain_lead.f64"), np.float64).reshape(-1, 2)
        self.assertTrue(np.allclose(lead[:, 0], [5.5e-10, 1.05e-09]))
        self.assertTrue(np.allclose(lead[:, 1], [745.0, 745.0]))
        self.assertIn(self.media + ".TinyElements.meta", e["source_files"])
        self.assertTrue(any("records its time" in n for n in e["notes"]))
        self.assertListEqual(e["grains"]["id"], [0, 1, 2])

    def test_verify_checks_the_bundle(self):
        from hamrvis.verify import check
        out = os.path.join(self.tmp.name, "bundle-verify")
        llb.reduce([self.run], out, opts=dict(grain_precision=16, grain_every=1, grain_T=True, jitter=False))
        self.assertEqual(check.verify(out), 0)         # the LLB internal-consistency checks pass


if __name__ == "main":
    unittest.main()
