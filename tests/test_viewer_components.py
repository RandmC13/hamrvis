"""Magnetic components in the viewer (viewer_components.js): the selector offers the whole grain and each component; each
part shows its own write analysis (heading, score, lag), the grain inspector lists every component of the selected
grain with its own numbers, the tooltips follow the part, the timeline draws each component's M_z, and the material
outlines draw the boundaries between components in the x-z section. A hamrvis 1.1 bundle (a cap without its own
series) opens with the cap as a second component. Browser part skipped without node and Playwright."""
import json
import os
import subprocess
import tempfile
import unittest

import numpy as np

from test_viewer_smoke import HERE, SCEN, have_playwright, reduce, serve, windows


def num(s):
    return float(s.split()[0].replace("−", "-"))


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerComponents(unittest.TestCase):

    def read(self, bundle, run="write"):
        view, url = serve(bundle)
        try:
            r = subprocess.run(["node", "viewer_components.js", url, run], cwd=HERE, capture_output=True, text=True)
        finally:
            view.kill()
            view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        return json.loads(r.stdout)

    def check_parts(self, e, got, series):
        C, CA = e["components"], e["grains"]["component_atoms"]
        self.assertEqual([(k, t) for k, t, _ in got["buttons"]], [("whole", "Whole grain"), ("0", "FePt"), ("1", "soft"), ("2", "cap")])
        self.assertEqual([k for k, _, on in got["buttons"] if on], ["0"])                 # the recording layer first
        self.assertEqual([k for k, _, on in got["after"] if on], ["2"])                   # the last one pressed
        for P in got["parts"]:
            with self.subTest(part=P["key"]):
                k = 0 if P["key"] == "whole" else int(P["key"])
                s, g = C[k]["summary"], P["g"]
                self.assertTrue(P["part"]["series"])
                if P["key"] == "whole":
                    self.assertIn("has no analysis of its own", P["heading"])
                    W = [w[g] for w in e["grains"]["component_moments"]]
                    v = sum(w * m[g, :3] * m[g, 3] for w, m in zip(W, series)) / sum(W)
                    want_mz = v[2]
                else:
                    self.assertTrue(P["heading"].split(" · ")[0].endswith(": " + C[k]["name"]), P["heading"])   # then the window
                    want_mz = series[k][g, 2] * series[k][g, 3]
                self.assertTrue(P["score"].startswith(f"{s['correct']} / {s['written']}"), (P["score"], s))
                self.assertAlmostEqual(P["lag"], e["freeze_lag_nm"], places=9)     # the bits stay where the recording layer has them
                self.assertAlmostEqual(num(P["grainTip"]["mz"]), want_mz, delta=6e-4)
                # every component of the grain: its atoms, m_z at the end (its own series), lowest |m|
                self.assertEqual([r[0] for r in P["comps"]], [c["name"] for c in C])
                for j, r in enumerate(P["comps"]):
                    a = C[j]["analysis"]["grains"][g] if j else e["analysis"]["grains"][g]
                    self.assertEqual(int(r[1].replace(",", "")), CA[j][g])
                    self.assertAlmostEqual(num(r[2]), series[j][g, 2] * series[j][g, 3], delta=6e-4)
                    self.assertAlmostEqual(num(r[3]), a["minM"], delta=6e-4)
                # the atom columns of the part: its own component's, or every component's
                name = "" if P["part"]["kind"] == "all" else C[k]["name"] + " "
                self.assertIn(f"{name}column mz", P["colTip"])
                self.assertIn(f"{name.strip() or 'magnetic'} atoms in column", P["colTip"])
                self.assertEqual([r[0] for r in P["table"]], [c["name"] for c in C])
                self.assertEqual(P["table"][1][6], f"{s['parallel']['n']} / {s['parallel']['of']}" if k else P["table"][1][6])
                self.assertEqual([c for c in P["curves"] if c.startswith("M_z ")], [f"M_z {c['name']}" for c in C])

    def test_three_layers(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "b")
            reduce.reduce([os.path.join(SCEN, "three-layers")], out, workers=1)
            e0 = json.load(open(os.path.join(out, "manifest.json")))["runs"][0]
            views = [(key, e, self.read(out, key)) for key, e in windows(e0)]     # every write window, as the viewer shows it
            nG = len(e0["grains"]["id"])
            series = [np.fromfile(os.path.join(out, "write", "grains.i16" if k == 0 else c["series"]), np.int16).reshape(-1, nG, 4)[-1] / 32767
                      for k, c in enumerate(e0["components"])]
        self.assertGreater(len(views), 1)
        for key, e, got in views:
            with self.subTest(window=key):
                self.check_parts(e, got, series)
        got = views[-1][2]
        # material outlines: ink across the section where the soft layer starts (layer 3) and where the cap starts (layer 4)
        L = got["lines"]
        H, nz, extra = L["H"], L["nz"], np.array(L["rows"])
        for z in (3, 4):
            y = round(H * (1 - z / nz))
            self.assertGreater(extra[max(0, y - 3):y + 3].max(), 0.9 * L["W"], z)
        away = [r for r in range(H) if min(abs(r - H * (1 - z / nz)) for z in (3, 4)) > 4]
        self.assertEqual(extra[away].max(), 0)

    def test_bundle_of_hamrvis_1_1(self):
        # the capped bundle as hamrvis 1.1 wrote it: a cap (no series of its own, grains alone) instead of components
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "b")
            reduce.reduce([os.path.join(SCEN, "capped")], out, workers=1)
            mp = os.path.join(out, "manifest.json")
            M = json.load(open(mp))
            e = M["runs"][0]
            C = e.pop("components")
            w = e["analysis"][0]                                   # one analysis block, freezing and lag on the run, no component analyses
            e["analysis"], e["freezing"], e["freeze_lag_nm"] = w["analysis"], w["freezing"], w["freeze_lag_nm"]
            if isinstance(e.get("jitter"), list):
                e["jitter"] = e["jitter"][0]
            e["cap_types"], e["cap"] = C[1]["types"], dict(materials=C[1]["materials"], atoms=C[1]["atoms"], columns=C[1]["columns"],
                                                         layers=C[1]["layers"], z_nm=C[1]["z_nm"])
            G = e["grains"]
            G["cap_atoms"] = G.pop("component_atoms")[1]
            G.pop("component_moments")
            e["grain_series"].pop("components")
            e["grain_series"]["cap"] = "left out"
            e["snapshots"].pop("components")
            e["snapshots"]["cap"] = True
            M["hamrvis_version"] = "1.1.0"
            os.remove(os.path.join(out, "write", "grains_cap.i16"))
            os.remove(os.path.join(out, "write", "vol_material.u8"))
            json.dump(M, open(mp, "w"))
            got = self.read(out)
        self.assertEqual([(k, t) for k, t, _ in got["buttons"]], [("0", "grains"), ("1", "cap")])
        grains, cap = got["parts"]
        self.assertEqual((grains["part"], cap["part"]), (dict(own=True, kind="top", series=True), dict(own=False, kind="cap", series=False)))
        self.assertNotIn("mz", cap["grainTip"])                    # no series of its own: no grain m_z for the cap
        self.assertIn("cap column mz", cap["colTip"])
        self.assertIn("has no analysis of its own", cap["heading"])
        self.assertEqual(cap["score"], grains["score"])
        self.assertIsNone(got["lines"])                           # no material map in a 1.1 bundle


if __name__ == "__main__":
    unittest.main()
