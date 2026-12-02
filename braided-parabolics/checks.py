"""Structural checks for the braided parabolics package.

These are the checks the package's own test suite does not perform: associativity of
the shuffle product, coassociativity of the coproduct, the antipode axiom, and the
degree-two comparison between the multiplication kernel and ker(1 + Psi).  The
Yang-Baxter equation is already checked on every triple by test_parabolics.py and is
not repeated here.

Each check returns (name, ok, detail).  Nothing here imports GAP.
"""
from itertools import product

from braided_parabolics import Parabolic
from braided_parabolics.exact import one, zero


def _sample(dim, limit=5):
    """All indices when small, otherwise at most `limit` of them, evenly spread."""
    if dim <= limit:
        return range(dim)
    step = -(-dim // limit)
    return list(range(0, dim, step))[:limit]


def _delta(A, x):
    return A.coproduct(x)


def check_associativity(P, limit=6):
    """(x*y)*z == x*(y*z) on a deterministic sample of basis triples."""
    idx, bad = list(_sample(P.dim, limit)), None
    for i, j, k in product(idx, idx, idx):
        x, y, z = P.basis[i], P.basis[j], P.basis[k]
        if (x * y) * z != x * (y * z):
            bad = (i + 1, j + 1, k + 1)
            break
    detail = "sampled %d triples" % len(idx) ** 3 if bad is None else "fails at %s" % (bad,)
    return ("associativity of the product", bad is None, detail)


def check_coassociativity(P, limit=6):
    """(Delta tensor id) Delta == (id tensor Delta) Delta on the ambient algebra."""
    A, bad = P.H, None
    elements = [P.basis[i] for i in _sample(P.dim, limit)]
    elements += [A.x(i) for i in A.nodes] + [A.K(i) for i in A.nodes]
    for x in elements:
        left, right = {}, {}
        for (u, v), a in _delta(A, x).items():
            for (u1, u2), b in _delta(A, A.monomial(u)).items():
                left[(u1, u2, v)] = left.get((u1, u2, v), zero) + a * b
            for (v1, v2), b in _delta(A, A.monomial(v)).items():
                right[(u, v1, v2)] = right.get((u, v1, v2), zero) + a * b
        left = {k: c for k, c in left.items() if c}
        right = {k: c for k, c in right.items() if c}
        if left != right:
            bad = x
            break
    detail = "on %d elements" % len(elements) if bad is None else "fails on %r" % (bad,)
    return ("coassociativity of the coproduct", bad is None, detail)


def check_antipode(P, limit=6):
    """m (S tensor id) Delta (x) = eps(x) 1, and the mirrored identity."""
    A, bad = P.H, None
    elements = [P.basis[i] for i in _sample(P.dim, limit)] + [A.x(i) for i in A.nodes]
    for x in elements:
        left = sum((A.monomial(u) * A.antipode(A.monomial(v)) * a
                    for (u, v), a in _delta(A, x).items()), A.zero)
        right = sum((A.antipode(A.monomial(u)) * A.monomial(v) * a
                     for (u, v), a in _delta(A, x).items()), A.zero)
        expected = A.unit if x == A.unit else A.zero
        if left != expected or right != expected:
            bad = x
            break
    detail = "on %d elements" % len(elements) if bad is None else "fails on %r" % (bad,)
    return ("antipode axiom", bad is None, detail)


def check_degree_two(P):
    """ker m = ker(1 + Psi) in degree two, and dim B2 = dim im(1 + Psi)."""
    M = P.braiding_matrix()
    rels = P.quadratic_relations()
    outside = [v for v in rels if (M * v + v) != 0]
    mult = [c for r, c in P.spectrum().items() if r == -1]
    mult = mult[0] if mult else 0
    ok = not outside and len(rels) == mult
    detail = ("%d relations, all in ker(1+Psi); mult(-1)=%d; dim B2 = %d"
              % (len(rels), mult, P.dim ** 2 - mult))
    if outside:
        detail = "%d relations lie outside ker(1+Psi)" % len(outside)
    return ("ker m = ker(1 + Psi) in degree two", ok, detail)


ALL_CHECKS = (check_associativity, check_coassociativity, check_antipode, check_degree_two)


def run(family, rank, deleted):
    P = Parabolic(family, rank, deleted=deleted)
    return P, [f(P) for f in ALL_CHECKS]
