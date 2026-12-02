"""Shared helpers for the command line and the web page.

Kept separate from ``braided_parabolics`` so that the package itself stays as its author
wrote it.  Everything here is pure Python + sympy, so it runs unchanged under SageMath,
under a plain python3, and under Pyodide in a browser.
"""
import json
import re

from braided_parabolics import Parabolic
from braided_parabolics.exact import public_scalar


def canon(root):
    """A string for an eigenvalue that does not depend on Sage vs sympy spelling."""
    s = str(root).replace("**", "^").replace(" ", "")
    m = re.fullmatch(r"q\^\((-?\d+)\)", s)
    if m:
        k = int(m.group(1))
        return "1/q^%d" % -k if k < 0 else "q^%d" % k
    m = re.fullmatch(r"q\^(-?\d+)", s)
    if m:
        return "1/q^%d" % -int(m.group(1)) if m.group(1).startswith("-") else s
    return s


def case_key(family, rank, deleted):
    """The naming convention of bp.py: A4 with [1,4] is 'A4-14'."""
    return "%s%d-%s" % (family, rank, "".join(str(i) for i in sorted(deleted)))


def compute(family, rank, deleted, summands=True, max_full=12):
    """All the data we can compute for one case, as plain JSON-able values."""
    P = Parabolic(family, rank, deleted=list(deleted))
    full = P.dim <= max_full
    rels = P.quadratic_relations() if full else None
    out = {
        "case": case_key(family, rank, deleted),
        "family": P.family,
        "rank": P.H.rank,
        "deleted": sorted(P.deleted),
        "dim_B1": P.dim,
        "weights": [list(w) for w in P.weights],
        "spectrum": {canon(public_scalar(r)): c for r, c in P.spectrum().items()},
        "quadratic_relations": len(rels) if rels is not None else None,
        "dim_B2": P.dim ** 2 - len(rels) if rels is not None else None,
        "summand_dims": (sorted((len(s.basis) for s in P.summands()), reverse=True)
                         if (summands and full) else None),
    }
    return out


def dumps(obj):
    return json.dumps(obj, indent=2, sort_keys=True)
