"""Tests for the graded dual B* (see dual.py).

Each case is checked three ways: the dimensions of B_n against the values computed
independently by the engine (and, for these cases, cross-checked against GAP), the
eight braided-Hopf axioms on B *and* on B*, and the Nichols criterion on the dual
side -- that B*_n is spanned by products of n elements of B*_1.

A4 at degree 3 takes about fourteen seconds, so it is behind BP_SLOW=1.  The three
default cases take about ten seconds together.
"""
import json
import os
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dual                                                      # noqa: E402


class DualTest(unittest.TestCase):

    def check(self, family, rank, deleted, N, dims):
        d = dual.summary(family, rank, deleted, N=N)
        self.assertEqual(d["dim_B"], dims, "dimensions of B_n")
        for side in ("axioms_B", "axioms_Bstar"):
            failed = [k for k, v in d[side].items() if not v]
            self.assertFalse(failed, "%s fails: %s" % (side, failed))
        for n, (r, m) in d["nichols"].items():
            self.assertEqual(r, m, "Nichols at degree %d: rank %d of %d" % (n, r, m))
        return d

    def test_c2(self):
        """C2 with D={2}."""
        self.check("C", 2, [2], 3, [1, 3, 6, 10])

    def test_a3(self):
        """A3 with D={2}, the paper's §4 case."""
        self.check("A", 3, [2], 3, [1, 4, 10, 20])

    def test_d4(self):
        """D4 with D={2}, a branching diagram."""
        self.check("D", 4, [2], 2, [1, 8, 37])

    @unittest.skipUnless(os.environ.get("BP_SLOW"),
                         "set BP_SLOW=1 to run A4 to degree 3 (about 14 s)")
    def test_a4(self):
        """A4 with D={1,4}: the dual is generated in degree 1 up to degree 3 (62)."""
        self.check("A", 4, [1, 4], 3, [1, 6, 22, 62])

    def test_recorded_in_golden(self):
        """The recorded dual data in cases/golden.json must still be true."""
        golden = json.loads((HERE.parent / "cases" / "golden.json").read_text())
        entry = golden.get("C2-2", {}).get("dual")
        if entry is None:
            self.skipTest("no dual data recorded for C2-2")
        d = dual.summary("C", 2, [2], N=entry["N"])
        self.assertEqual(d["dim_B"], entry["dim_B"])
        got = {str(n): list(v) for n, v in sorted(d["nichols"].items())}
        self.assertEqual(got, entry["nichols"])
        self.assertEqual({k: bool(v) for k, v in d["axioms_Bstar"].items()},
                         entry["axioms_Bstar"])


if __name__ == "__main__":
    unittest.main()
