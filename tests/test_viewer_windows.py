"""The Write window control of a write of several tracks (viewer_windows.js): on Auto it follows the track being
written at the frame shown; a window picked by hand stays until Auto is picked again; the film's facts (scores, every
track's T_f and lag) do not depend on the window chosen. Skipped without node and Playwright."""
import json
import os
import subprocess
import tempfile
import unittest

from test_viewer_smoke import HERE, SCEN, have_playwright, reduce, serve


@unittest.skipUnless(have_playwright() or os.environ.get("HAMRVIS_REQUIRE_VIEWER_TEST"), "needs node and Playwright")
class ViewerWriteWindows(unittest.TestCase):

    def test_two_tracks(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "two-tracks")
            reduce.reduce([os.path.join(SCEN, "two-tracks")], out, workers=1)
            e = json.load(open(os.path.join(out, "manifest.json"), encoding="utf-8"))["runs"][0]
            view, url = serve(out)
            try:
                r = subprocess.run(["node", "viewer_windows.js", url, e["id"]], cwd=HERE, capture_output=True, text=True)
            finally:
                view.kill()
                view.wait()
        self.assertEqual(r.returncode, 0, r.stderr)
        s = {x["step"]: x for x in json.loads(r.stdout)}
        tracks = [w["track"] + 1 for w in e["analysis"]]
        self.assertEqual(len(tracks), 2)
        # Auto: the window of the track being written, named in the control and the analysis title
        for step, i in (("open", 0), ("window 2 start", 1), ("auto, back to the start", 0)):
            x = s[step]
            self.assertEqual((x["value"], x["auto"], x["wv"]), ("auto", True, i), step)
            self.assertTrue(x["label"].startswith(f"Auto: track {tracks[i]} "), (step, x["label"]))
            self.assertIn(f"track {tracks[i]} ", x["title"], step)
        # a window picked by hand stays, wherever playback goes; Auto picked again follows playback (the end: the last)
        for step in ("picked window 1", "picked, then the end"):
            self.assertEqual((s[step]["value"], s[step]["auto"], s[step]["wv"]), ("0", False, 0), step)
        self.assertEqual((s["auto again"]["auto"], s["auto again"]["wv"]), (True, 1))
        # the film does not depend on the window chosen: the same facts at the same frame
        self.assertEqual(s["picked, then the end"]["facts"], s["auto again"]["facts"])
        facts = dict(s["open"]["facts"])
        self.assertIn("freezing Tf (track 1 / 2)", facts)
        self.assertIn("freeze lag (track 1 / 2)", facts)


if __name__ == "__main__":
    unittest.main()
