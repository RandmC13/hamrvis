"""Industry units (viewer_units.js): every temperature, head field and read-back field the page shows in SI units
appears in the same place in industry units, converted (T -> kOe, mT -> Oe; temperatures stay in K) within the digits shown; writes
also show their linear, track and areal density and data rate; pressing the button again goes back to SI. And no
readout in the viewer's code prints a unit without going through its unit helper. Browser part skipped without node
and Playwright."""
import json
import os
import re
import subprocess
import tempfile
import unittest

from test_viewer_smoke import HERE, ROOT, SCEN, have_playwright, reduce, serve

QTY = re.compile(r"(?<![\w.+−-])([+−-]?\d+(?:\.\d+)?)[ \u00a0]?(K|°C|kOe|T|mT|Oe)(?![\w/])")
IND = {"K": ("K", lambda v: v), "T": ("kOe", lambda v: 10 * v), "mT": ("Oe", lambda v: 10 * v)}
SCALE = {"K": 1, "T": 10, "mT": 10}
IN_NM = 25.4e6


def quantities(text):
    """(value, unit, decimals) of every number with a temperature or field unit, in order."""
    return [(float(v.replace("−", "-")), u, len(v.split(".")[1]) if "." in v else 0) for v, u in QTY.findall(text)]


class UnitsInCode(unittest.TestCase):
    """Each temperature and field readout of the viewer goes through U, so the units toggle reaches all of them."""

    def test_no_unit_outside_the_helper(self):
        src = open(os.path.join(ROOT, "hamrvis", "viewer", "app.js"), encoding="utf-8").read().splitlines()
        a = next(i for i, l in enumerate(src) if l.startswith("const U = {"))
        b = next(i for i in range(a, len(src)) if src[i] == "};")
        bad = [f"app.js:{i + 1}: {l.strip()}" for i, l in enumerate(src)
               if not a <= i <= b and not l.lstrip().startswith("//")
               and re.search(r"(\}|\d) ?(K|T|mT|kOe|Oe|°C)\b[`\"]|\b(mT|kOe|°C)\b", l)
               and "B_applied column" not in l]                  # the head check compares with VAMPIRE's column, in T
        self.assertEqual(bad, [])


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerUnits(unittest.TestCase):

    def check(self, scenario):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, scenario)
            reduce.reduce([os.path.join(SCEN, scenario)], out, workers=1)
            M = json.load(open(os.path.join(out, "manifest.json"), encoding="utf-8"))
            view, url = serve(out)
            try:
                r = subprocess.run(["node", "viewer_units.js", url] + [e["id"] for e in M["runs"]], cwd=HERE, capture_output=True, text=True)
            finally:
                view.kill()
                view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        got, n = json.loads(r.stdout), 0
        for e in M["runs"]:
            g = got[e["id"]]
            self.assertTrue(g["back"], f"{e['id']}: pressing the button again does not give SI back")
            self.assertEqual(g["labels"], ["SI units", "Industry units", "SI units"], "the button does not name the units shown")
            with self.subTest(scenario=scenario, run=e["id"], part="legend"):
                self.check_legend(g, e)
            for part, si in g["si"].items():
                if part == "legend":
                    continue
                with self.subTest(scenario=scenario, run=e["id"], part=part):
                    a, b = quantities(si), quantities(g["industry"][part])
                    self.assertEqual(len(a), len(b), f"{part}: {[x[1] for x in a]} vs {[x[1] for x in b]}")
                    for (v, u, dv), (w, uw, dw) in zip(a, b):
                        if u not in IND:
                            self.fail(f"{part}: {v} {u} shown in SI mode")
                        want_unit, conv = IND[u]
                        self.assertEqual(uw, want_unit, f"{part}: {v} {u} shown as {w} {uw}")
                        tol = SCALE[u] * 0.5 * 10 ** -dv + 0.5 * 10 ** -dw + 1e-9   # both rounded to the digits shown
                        self.assertAlmostEqual(w, conv(v), delta=tol, msg=f"{part}: {v} {u} shown as {w} {uw}")
                        n += 1
            p = e.get("hamr")
            if p:
                run = g["industry"]["run"]
                for label, value, d in (("linear density", IN_NM / p["BL"] / 1e3, 0), ("track density", IN_NM / p["TW"] / 1e3, 0),
                                        ("areal density", IN_NM ** 2 / (p["BL"] * p["TW"]) / 1e12, 2), ("data rate", p["v"] / p["BL"], 2)):
                    m = re.search(label + r"\s+([\d.]+)", run)
                    self.assertIsNotNone(m, f"{label} not shown in industry units")
                    self.assertAlmostEqual(float(m.group(1)), value, delta=0.5 * 10 ** -d + 1e-9, msg=label)
                    self.assertNotIn(label, g["si"]["run"], f"{label} shown in SI mode")
        return n

    def check_legend(self, g, e):
        """Isotherms at round values in the units shown (multiples of 100 K in both), the freezing temperature's own
        line the same temperature in both, and the head-field box's field in the units shown."""
        def lines(text):
            return [(quantities(l), "freezing" in l or "(Tf)" in l) for l in text.splitlines() if quantities(l)]   # "(Tf)": T<sub>f</sub> as text
        for text, T_unit, B_unit in ((g["si"]["legend"], "K", "T"), (g["industry"]["legend"], "K", "kOe")):
            for q, freezing in lines(text):
                v, u, _ = q[0]
                if u in ("T", "kOe"):                              # the head-field box: dashed 0 T
                    self.assertEqual((v, u), (0, B_unit))
                else:
                    self.assertEqual(u, T_unit)
                    if not freezing:                               # isotherms at round values in the units shown
                        self.assertEqual(v % 100, 0, text)
        fa = [q[0][0] for q, f in lines(g["si"]["legend"]) if f]
        fb = [q[0][0] for q, f in lines(g["industry"]["legend"]) if f]
        self.assertEqual(len(fa), len(fb))
        for k, c in zip(fa, fb):                                   # the freezing temperature's line: the same temperature
            self.assertEqual(c, k)

    def test_writes_and_read_backs(self):
        self.assertGreater(self.check("chain"), 10)              # a relax, a write and a read-back with its stray field

    def test_two_tracks(self):
        self.assertGreater(self.check("two-tracks"), 10)


if __name__ == "__main__":
    unittest.main()
