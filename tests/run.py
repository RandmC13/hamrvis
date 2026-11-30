"""Run the test suite in parallel processes: python3 tests/run.py [-j N] [--quick]

The same tests as `python3 -m unittest discover tests`, each viewer test and each other test class in a process of its
own, the slowest first. --quick leaves out the bundles of real runs in bundles/ (HAMRVIS_QUICK=1), for a quicker
run while changing the code; run without it before committing.
"""
import argparse
import os
import subprocess
import sys
import time
import unittest
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VIEWER = ("test_viewer_smoke", "test_viewer_readouts", "test_viewer_pixels", "test_viewer_nav", "test_viewer_units", "test_viewer_components")   # browser tests, the slowest


def units():
    """Test ids to run apart: each viewer test method, each class of the other modules; viewer tests first."""
    found = []
    sys.path[:0] = [ROOT, HERE]                 # as `python3 -m unittest discover tests` run in the repository

    def walk(suite):
        for t in suite:
            if isinstance(t, unittest.TestSuite):
                walk(t)
            else:
                found.append(t.id())
    walk(unittest.defaultTestLoader.discover(HERE, top_level_dir=HERE))
    for t in found:
        if t.startswith("unittest.loader"):        # a module that does not import: let unittest say why
            raise SystemExit(subprocess.run([sys.executable, "-m", "unittest", "discover", "tests"], cwd=ROOT).returncode)
    viewer = [t for t in found if t.split(".")[0] in VIEWER]
    other = list(dict.fromkeys(t.rsplit(".", 1)[0] for t in found if t.split(".")[0] not in VIEWER))
    return viewer + other


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-j", type=int, default=os.cpu_count() or 2, help="processes (default: one per CPU)")
    ap.add_argument("--quick", action="store_true", help="leave out the bundles of real runs")
    a = ap.parse_args()
    path = os.pathsep.join([ROOT, HERE] + ([os.environ["PYTHONPATH"]] if os.environ.get("PYTHONPATH") else []))
    env = dict(os.environ, PYTHONPATH=path, **({"HAMRVIS_QUICK": "1"} if a.quick else {}))
    todo, t0, failed = units(), time.time(), []

    def run(test):
        t = time.time()
        r = subprocess.run([sys.executable, "-m", "unittest", test], cwd=HERE, env=env, capture_output=True, text=True)
        return test, r, time.time() - t

    with ThreadPoolExecutor(max(1, a.j)) as P:
        for test, r, sec in P.map(run, todo):
            tail = r.stderr.strip().splitlines()[-1] if r.stderr.strip() else ""
            print(f"{'ok  ' if r.returncode == 0 else 'FAIL'} {sec:6.1f} s  {test}  ({tail})", flush=True)
            if r.returncode:
                failed.append((test, r.stderr))
    for test, err in failed:
        print(f"\n==== {test}\n{err}")
    print(f"\n{len(todo) - len(failed)} of {len(todo)} test groups passed in {time.time() - t0:.0f} s"
          + (" (real-run bundles left out)" if a.quick else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
