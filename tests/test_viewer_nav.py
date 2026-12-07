"""Moving about the film with the mouse, wheel and keys (viewer_nav.js): the film keeps its true aspect ratio at every
step, the wheel zooms about the pointer, a drag pans, shift + drag zooms to a box, double-click zooms in, 0 resets the
view, F shows the whole film, the section line moves when dragged from it, a click still selects a grain and the
overview moves the view. Skipped without node and Playwright."""
import json
import os
import subprocess
import tempfile
import unittest

from test_viewer_smoke import HERE, SCEN, have_playwright, reduce, serve


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerNavigation(unittest.TestCase):

    def steps(self, scenario):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, scenario)
            reduce.reduce([os.path.join(SCEN, scenario)], out, workers=1)
            runs = [e["id"] for e in json.load(open(os.path.join(out, "manifest.json"), encoding="utf-8"))["runs"]]
            view, url = serve(out)
            try:
                r = subprocess.run(["node", "viewer_nav.js", url, runs[0]], cwd=HERE, capture_output=True, text=True)
            finally:
                view.kill()
                view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        return {s["step"]: s for s in json.loads(r.stdout)[runs[0]]}

    def near(self, a, b, tol, msg):
        for u, v in zip(a, b):
            self.assertAlmostEqual(u, v, delta=tol, msg=msg)

    def check(self, scenario):
        S = self.steps(scenario)
        o = S["open"]
        Lx, Ly = o["L"][:2]
        px = lambda s: 1.01 / s["sx"]                       # one screen pixel (nm), with rounding of the pointer
        for name, s in S.items():
            with self.subTest(scenario=scenario, step=name):
                self.assertAlmostEqual(s["sx"], s["sy"], delta=1e-9 * s["sx"], msg="x and y scales differ")
                self.assertAlmostEqual(s["h"], o["h"], delta=0.5 if name not in ("whole-centred", "box", "dblclick") else 1e9,
                                       msg="the lane changed height")   # a box gives the lane its shape until 0 or F
        for name, s in S.items():                                  # the x axis spans the film lanes, so its ticks line up
            self.assertEqual(s["axisW"], s["w"], f"{name}: the x axis is not as wide as the film lane")
        self.assertTrue(o["hint"], "no navigation hint on first view")
        self.assertFalse(o["help"], "the controls list shows without hovering ?")
        self.assertTrue(S["help-hover"]["help"], "hovering ? does not show the controls")
        self.assertFalse(o["fitShown"], "↔ shown although the opening view holds the whole film (⌂ does the same)")
        self.assertTrue(S["whole-centred"]["fitShown"], "↔ hidden although the opening view does not hold the whole film")
        self.assertFalse(S["wheel-in"]["hint"], "the hint stays after zooming")
        self.assertEqual((o["x0"], o["x1"], o["y0"] <= 1e-9 and o["y1"] >= Ly - 1e-9), (0, o["dspan"], True))

        w = S["wheel-in"]
        self.assertLess(w["x1"] - w["x0"], o["x1"] - o["x0"], "the wheel did not zoom in")
        # the opening view's lane is a whole number of pixels high, so its film can sit up to half a pixel off centre
        # until the first zoom clamps it to the lane's edge
        self.near(w["after"], w["before"], 2 * px(w), "the film point under the pointer moved while zooming")

        d = S["drag-pan"]
        self.near(d["after"], d["under"], px(d), "the film did not follow the drag")
        self.assertEqual(d["sel"], d["sel0"], "a drag selected a grain")

        b = S["box"]
        (xa, ya), (xb, yb) = b["box"]
        self.assertLessEqual(b["x0"], min(xa, xb) + 1e-6); self.assertGreaterEqual(b["x1"], max(xa, xb) - 1e-6)
        self.assertLessEqual(b["y0"], min(ya, yb) + 1 / b["sy"]); self.assertGreaterEqual(b["y1"], max(ya, yb) - 1 / b["sy"])
        self.assertLess(b["x1"] - b["x0"], d["x1"] - d["x0"], "the box did not zoom in")
        # the film lanes take the box's shape, so the box fills the view in x and y (lane heights are whole pixels)
        self.assertAlmostEqual(b["x1"] - b["x0"], max(abs(xb - xa), 2 * b["pixel"]), delta=1e-6 * abs(xb - xa),
                               msg="the box does not fill the view in x")   # nor narrower than two pixels of the data
        self.assertAlmostEqual(b["y1"] - b["y0"], abs(yb - ya), delta=1 / b["sy"], msg="the box does not fill the view in y")

        c = S["dblclick"]
        self.assertAlmostEqual(c["x1"] - c["x0"], c["span0"] / 2, delta=1e-6 * c["span0"])
        self.near(c["after"], c["before"], px(c), "the point double-clicked moved")

        for k in ("key-0", "section", "click"):
            self.assertEqual((S[k]["x0"], S[k]["x1"]), (0, o["dspan"]), f"{k}: not the opening view")
            self.assertEqual(S[k]["h"], o["h"], f"{k}: the film lane does not have its own height back")
        f = S["key-f"]
        self.assertLessEqual(f["x0"], 1e-9); self.assertGreaterEqual(f["x1"], Lx - 1e-9)
        self.assertLessEqual(f["y0"], 1e-9); self.assertGreaterEqual(f["y1"], Ly - 1e-9)
        p = S["key-plus"]
        self.assertAlmostEqual(p["x1"] - p["x0"], o["dspan"] / 1.6, delta=1e-6 * o["dspan"])

        s = S["section"]
        self.assertAlmostEqual(s["ysec"], s["ysec0"] + s["dy"] / s["sy"], delta=px(s), msg="the section line did not follow the drag")

        self.assertEqual(S["click"]["sel"], S["click"]["want"], "a click did not select the grain under it")

        m = S["minimap"]
        self.assertAlmostEqual((m["x0"] + m["x1"]) / 2, min(max(0.75 * Lx, (m["x1"] - m["x0"]) / 2), Lx - (m["x1"] - m["x0"]) / 2),
                               delta=0.02 * Lx, msg="the overview did not centre the view in x")

        z = S["whole-centred"]
        self.assertLessEqual(z["x0"], 1e-9); self.assertGreaterEqual(z["x1"], Lx - 1e-9)
        self.assertLess(Ly * z["sy"], z["h"] - 10, "not a film centred in a taller lane")
        self.assertAlmostEqual(z["y0"] + z["y1"], Ly, delta=1e-6, msg="the film is not centred in the lane")

    def test_granular_film(self):
        self.check("chain")

    def test_two_tracks(self):
        self.check("two-tracks")


if __name__ == "__main__":
    unittest.main()
