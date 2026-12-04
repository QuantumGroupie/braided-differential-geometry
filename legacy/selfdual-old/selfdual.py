"""An explicit nondegenerate Hopf pairing B x B -> k (self-duality of B).

For a case (type, rank, deleted) this extends a degree-one pairing matrix G1 to
G_2, G_3, ... and checks the two Hopf-pairing adjunction identities

    (A)  <x y, z> = <x (x) y, Delta z>       (product in B, coproduct in B)
    (B)  <x, y z> = <Delta x, y (x) z>       (coproduct in B, product in B)

in each degree.  In degree n, (A) determines G_n from G_1..G_{n-1} whenever the
product map B_p (x) B_q -> B_n (p+q = n) is surjective; (B) is then an identity
with no freedom left.  A nondegenerate solution in every degree <= N exhibits B
dually paired with itself, hence identifies the graded dual B* with B.

This is the corrected form of the question in paper/dual-b-prime.tex.  The
object dually paired with B is B itself -- equivalently op(B'), the positive
coinvariant algebra transported by the Cartan involution, which keeps q fixed --
and NOT the q -> q^-1 mirror of B.  The mirror cannot be the graded dual: in
rank one the degree-two data

    e^2 = c E,        Delta(E) = d e (x) e + ...

have the basis-independent invariant c*d (under e -> L e, E -> M E one gets
c -> L^2 c / M and d -> M d / L^2).  For A1 with D = {1} it is (q^2+1)/q^2 for B
and for B*, but q^2+1 for the q -> q^-1 mirror, so the mirror is not isomorphic
to B* even as a graded bialgebra.

Requires SageMath (the exact matrices are Sage matrices over QQ(q)).

Run:  python3 selfdual.py            (all cases below)
      python3 selfdual.py C2-2 A3-2  (named cases)
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from braided_parabolics.exact import SAGE, field, one, zero, power   # noqa: E402
import dual                                                          # noqa: E402

if not SAGE:
    raise SystemExit("selfdual.py needs SageMath; run it with /opt/math/bin/python3")


def _dense(cols, nrows):
    from sage.all import matrix
    return matrix(field, nrows, len(cols),
                  {(r, j): a for j, c in enumerate(cols) for r, a in c.items()})


def pairing(case, N=3, g1=None, verbose=False):
    """Extend a degree-one pairing to degrees <= N.

    g1: exponents per B_1 basis vector; G1 = diag(q**g1).  Weight conservation
    forces G1 diagonal (the B_1 weights are distinct).  Default G1 = identity.
    Returns (ok, info) with info[n] the outcome in degree n.
    """
    from sage.all import identity_matrix, diagonal_matrix
    G = dual.Graded(*case, N=N)
    G.build()
    d = {n: G.dim[n] for n in range(N + 1)}
    if g1 is None:
        G1 = identity_matrix(field, d[1])
    else:
        G1 = diagonal_matrix(field, [power(e) for e in g1])
    Gp = {1: G1}
    info = {}
    ok = True
    for n in range(2, N + 1):
        blocks = [(p, n - p) for p in range(1, n)]
        Mt, RR = None, None
        for (p, q) in blocks:
            A = _dense(G.M[(p, q)], d[n]).transpose()        # (d_p d_q) x d_n
            r = _dense([], d[p] * d[q])
            r = __import__("sage.all", fromlist=["matrix"]).matrix(field, d[p] * d[q], d[n])
            for i in range(d[p]):
                for j in range(d[q]):
                    for k in range(d[n]):
                        s = zero
                        for a in range(d[p]):
                            for b in range(d[q]):
                                s += Gp[p][i, a] * Gp[q][j, b] * G.D[(p, q)][k].get(a * d[q] + b, zero)
                        r[i * d[q] + j, k] = s
            Mt = A if Mt is None else Mt.stack(A)
            RR = r if RR is None else RR.stack(r)
        L = (Mt.transpose() * Mt).inverse() * Mt.transpose()
        Gn = L * RR
        cons = sum(1 for e in (Mt * Gn - RR).list() if e != 0)
        bad = 0
        for (p, q) in blocks:
            M = _dense(G.M[(p, q)], d[n])
            rr = __import__("sage.all", fromlist=["matrix"]).matrix(field, d[n], d[p] * d[q])
            for t in range(d[n]):
                for j in range(d[p]):
                    for k in range(d[q]):
                        s = zero
                        for a in range(d[p]):
                            for b in range(d[q]):
                                s += Gp[p][a, j] * Gp[q][b, k] * G.D[(p, q)][t].get(a * d[q] + b, zero)
                        rr[t, j * d[q] + k] = s
            bad += sum(1 for e in (Gn * M - rr).list() if e != 0)
        info[n] = {"A_residual_entries": cons, "B_failures": bad, "det_nonzero": Gn.det() != 0}
        if verbose:
            print("    n=%d: (A) residual %d, (B) nonzero %d, det G_n %s" %
                  (n, cons, bad, "nonzero" if Gn.det() != 0 else "ZERO"))
        ok = ok and cons == 0 and bad == 0 and Gn.det() != 0
        Gp[n] = Gn
    return ok, info


CASES = {
    "A1-1":  ("A", 1, [1]),
    "A2-2":  ("A", 2, [2]),
    "A2-12": ("A", 2, [1, 2]),
    "C2-1":  ("C", 2, [1]),
    "C2-2":  ("C", 2, [2]),
    "A3-2":  ("A", 3, [2]),
    "B3-2":  ("B", 3, [2]),
    "D4-2":  ("D", 4, [2]),
}


def _negated_model(case, N=2):
    """The q -> q^-1 mirror: the same engine with the Cartan form negated, so
    that the shuffle crossing is q^{+G_ij}."""
    import braided_parabolics.borel as borel
    original = borel.cartan_form
    borel.cartan_form = lambda f, r: tuple(tuple(-x for x in row) for row in original(f, r))
    try:
        G = dual.Graded(*case, N=N)
        G.build()
    finally:
        borel.cartan_form = original
    return G


def cd_invariant(case):
    """The basis-independent degree-two invariant c*d (see the module docstring).

    Returns {(label, c, d, c*d)} for B, for B* and for the mirror.  For A1 with
    D={1}: B and B* give (q^2+1)/q^2, the mirror q^2+1.
    """
    G = dual.Graded(*case, N=2)
    G.build()
    out = {}
    for label, H, mul, cop in (("B", G, G.M[(1, 1)], G.D[(1, 1)]),
                               ("mirror", _negated_model(case),
                                None, None)):
        if mul is None:
            mul, cop = H.M[(1, 1)], H.D[(1, 1)]
        if H.dim[2] != 1:
            out[label] = "dim B_2 = %d, invariant not defined here" % H.dim[2]
            continue
        c = mul[0].get(0, zero)              # e^2 = c E
        d = cop[0].get(0, zero)              # Delta(E) = d e (x) e
        out[label] = (c, d, c * d)
    Ms, Ds, _, _ = G.dual()
    out["B*"] = (Ms[(1, 1)][0].get(0, zero), Ds[(1, 1)][0].get(0, zero),
                 Ms[(1, 1)][0].get(0, zero) * Ds[(1, 1)][0].get(0, zero))
    return out


if __name__ == "__main__":
    names = sys.argv[1:] or list(CASES)
    for name in names:
        case = CASES[name]
        ok, info = pairing(case, N=3, verbose=True)
        note = ""
        if not ok and name == "C2-2":
            ok2, _ = pairing(case, N=3, g1=[1, 0, 1], verbose=False)
            note = "    (with G1 = diag(q,1,q): %s)" % ok2
        print("%-7s self-dual in degrees <= 3: %s%s\n" % (name, ok, note))
    print("the c*d invariant (only defined when dim B_2 = 1):")
    for name in ("A1-1",):
        for label, val in cd_invariant(CASES[name]).items():
            print("  %-7s %-6s %s" % (name, label, val))
