"""Cross-checks: the engine against the legacy GAP implementation, and the web data
against the golden file.

The degree-n dimensions here are the ones computed independently in GAP by
`legacy/qlie/deg_crosscheck.g` (output in `cases/degree345-crosscheck.txt`), where dim B_n
is the rank of the n-fold products of the closure generators in U_q -- a different
definition from the engine's, which counts the relations in B_1^{tensor n}.

Two groups are opt-in because they are slow or need GAP installed:

    BP_SLOW=1    the degree-5 checks (A3 alone takes about five minutes)
    BP_RUN_GAP=1 run the GAP script itself and compare its output
"""
import json
import os
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from braided_parabolics import Parabolic                      # noqa: E402

CASES = {
    "C2-2": ("C", 2, [2]),
    "C2-1": ("C", 2, [1]),
    "G2-1": ("G", 2, [1]),
    "A3-2": ("A", 3, [2]),
}

# dim B_n as computed by GAP (see cases/degree345-crosscheck.txt)
GAP_DIMS = {
    "C2-2": {3: 10, 4: 15},
    "C2-1": {3: 6, 4: 9, 5: 12},
    "G2-1": {3: 8, 4: 13, 5: 20},
    "A3-2": {3: 20, 4: 35, 5: 56},
}

# the subset cheap enough to run on every invocation
FAST = {("C2-2", 3), ("C2-2", 4), ("C2-1", 3), ("C2-1", 4),
        ("G2-1", 3), ("G2-1", 4), ("A3-2", 3)}

_cache = {}


def degree_dim(key, n):
    if (key, n) not in _cache:
        family, rank, deleted = CASES[key]
        P = Parabolic(family, rank, deleted=deleted)
        _cache[(key, n)] = P.dim ** n - len(P.homogeneous_relations(n))
    return _cache[(key, n)]


class CrossCheck(unittest.TestCase):

    def test_degrees_fast(self):
        """dim B_3 and B_4 agree with the GAP computation, including the C2 and G2 cases."""
        for key, expected in GAP_DIMS.items():
            for n, want in expected.items():
                if (key, n) in FAST:
                    self.assertEqual(degree_dim(key, n), want,
                                     "%s: dim B_%d" % (key, n))

    @unittest.skipUnless(os.environ.get("BP_SLOW"),
                         "set BP_SLOW=1 to run the degree-5 checks (minutes)")
    def test_degrees_slow(self):
        for key, expected in GAP_DIMS.items():
            for n, want in expected.items():
                if (key, n) not in FAST:
                    self.assertEqual(degree_dim(key, n), want,
                                     "%s: dim B_%d" % (key, n))

    @unittest.skipUnless(os.environ.get("BP_RUN_GAP"),
                         "set BP_RUN_GAP=1 to run the GAP implementation itself")
    def test_gap_script_agrees(self):
        """Run legacy/qlie/deg_crosscheck.g and compare every line with the engine."""
        gap = shutil.which("gap") or "/opt/math/bin/gap"
        if not Path(gap).exists():
            self.skipTest("no GAP interpreter")
        work = ROOT / "legacy" / "qlie"
        out = subprocess.run([gap, "-q", "-b", "deg_crosscheck.g"], cwd=str(work),
                             capture_output=True, text=True, timeout=3600)
        lines = [l for l in out.stdout.splitlines() if l.startswith("GAP")]
        self.assertTrue(lines, "GAP produced no output:\n%s\n%s" % (out.stdout, out.stderr))
        for line in lines:
            # GAP  C2 D=[ 2 ] deg 3:  dim B1 = 3  monomials = 27  dim B3 = 10  (relations = 17)
            words = line.replace("]", " ] ").split()
            family = words[1][0]
            rank = int(words[1][1:])
            deleted = [int(x) for x in line.split("D=[")[1].split("]")[0].replace(",", " ").split()]
            degree = int(line.split("deg ")[1].split(":")[0])
            got = int(line.split("= ")[-2].split()[0])
            key = "%s%d-%s" % (family, rank, "".join(map(str, sorted(deleted))))
            self.assertEqual(degree_dim(key, degree), got,
                             "%s: dim B_%d, GAP says %d" % (key, degree, got))

    def test_web_data_matches_golden(self):
        """Every golden case must appear in the web data, with the same numbers.

        The web data now also carries the whole sweep table (cases/all-cases.json),
        so it is a superset of the golden cases rather than an exact copy.
        """
        golden = json.loads((ROOT / "cases" / "golden.json").read_text())
        web = json.loads((ROOT / "docs" / "web" / "data" / "cases.json").read_text())
        missing = set(golden) - set(web["cases"])
        self.assertEqual(missing, set(),
                         "the web data is out of date: run 'python3 bp.py webbuild'")
        for key, entry in golden.items():
            for field in ("dim_B1", "spectrum", "quadratic_relations", "dim_B2"):
                self.assertEqual(web["cases"][key][field], entry[field],
                                 "%s: %s differs between the web data and the golden file"
                                 % (key, field))

    def test_web_data_carries_the_sweep_table(self):
        """The page should offer every case of cases/computed-cases.md."""
        import re
        table = (ROOT / "cases" / "computed-cases.md").read_text()
        keys = set()
        for line in table.splitlines():
            m = re.match(r"\|\s*([A-G])(\d)\s*\|\s*\{([\d,]*)\}\s*\|", line)
            if m:
                d = "".join(sorted(m.group(3).split(",")))
                keys.add("%s%s-%s" % (m.group(1), m.group(2), d))
        web = json.loads((ROOT / "docs" / "web" / "data" / "cases.json").read_text())
        self.assertEqual(keys - set(web["cases"]), set(),
                         "some computed case is missing from the web data")


if __name__ == "__main__":
    unittest.main()
