"""Tests for the three braided factors B, C and Cbar (see factors.py).

These pin the conventions and the degree-one construction.  The braided
coproduct and braiding of C and Cbar are not built yet, so they are not tested
here.
"""
import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from braided_parabolics.borel import Borel        # noqa: E402
import factors                                    # noqa: E402

CASES = [("A", 3, [3]), ("A", 4, [1, 4]), ("B", 2, [2]), ("C", 2, [2]), ("G", 2, [1])]


def words_of(factor):
    """The word of each degree-one basis element, read off its leading term."""
    out = []
    for b in factor.basis:
        key = min(b.terms)
        out.append(tuple(key[0]))
    return out


def test_degree_one_dimensions_agree():
    for case in CASES:
        dims = [factors.factor(name, *case).dim for name in ("B", "C", "Cbar")]
        assert len(set(dims)) == 1, (case, dims)
        assert dims[0] > 0


def test_seeds_satisfy_the_coinvariant_conditions():
    for case in CASES:
        C, Cb = factors.factor("C", *case), factors.factor("Cbar", *case)
        for s in C.seeds:
            assert C.H.in_factor(s, "right")
        for s in Cb.seeds:
            assert Cb.H.in_factor(s, "left")


def test_a3_example_basis():
    """The note's A3, D={3}: C has x1,x2,x3 on [3],[2,3],[1,2,3]; Cbar is the reverse."""
    C = factors.factor("C", "A", 3, [3])
    Cb = factors.factor("Cbar", "A", 3, [3])
    assert sorted(words_of(C)) == [(1, 2, 3), (2, 3), (3,)]
    assert sorted(words_of(Cb)) == [(3,), (3, 2), (3, 2, 1)]


def test_positive_coproduct_and_antipode_on_a_seed():
    """Delta(x_d) = K_d (x) x_d + x_d (x) 1 on the positive side."""
    for case in CASES:
        H = Borel(*case, side="+")
        null = H.null
        for d in sorted(case[2]):
            x = H.x(d)
            xd = ((d,), null)
            kd = ((), tuple(1 if i == d - 1 else 0 for i in range(case[1])))
            cop = dict(H.coproduct(x))
            assert cop == {(kd, xd): 1, (xd, ((), null)): 1}, (case, d, cop)


def test_delta_is_multiplicative_on_the_positive_side():
    def tmul(H, U, V):
        out = {}
        for (u1, v1), c1 in U.items():
            for (u2, v2), c2 in V.items():
                L = H.monomial(u1) * H.monomial(u2)
                R = H.monomial(v1) * H.monomial(v2)
                for kl, cl in L.terms.items():
                    for kr, cr in R.terms.items():
                        k = (kl, kr)
                        out[k] = out.get(k, 0) + c1 * c2 * cl * cr
        return {k: v for k, v in out.items() if v}

    for case in CASES:
        H = Borel(*case, side="+")
        for a, b in itertools.product(range(1, case[1] + 1), repeat=2):
            x, y = H.x(a), H.x(b)
            assert dict(H.coproduct(x * y)) == tmul(H, dict(H.coproduct(x)), dict(H.coproduct(y)))


def test_positive_antipode_axiom_on_seeds():
    for case in CASES:
        H = Borel(*case, side="+")
        d = sorted(case[2])[0]
        x = H.x(d)
        tot = {}
        for (u, v), c in H.coproduct(x).items():
            term = H.antipode(H.monomial(u)) * H.monomial(v)
            for k, val in term.terms.items():
                tot[k] = tot.get(k, 0) + c * val
        assert {k: v for k, v in tot.items() if v} == {}


def test_rank_one_braiding_scalars():
    """The note: q_d^-2 for B, q_d^+2 for C and Cbar, on the seed's tensor square."""
    from braided_parabolics.exact import power
    for case in [("A", 1, [1]), ("A", 3, [3]), ("C", 2, [2]), ("G", 2, [1])]:
        for name, sign in (("B", -1), ("C", 1), ("Cbar", 1)):
            f = factors.factor(name, *case)
            d = f.deleted[0]
            z = f.basis[0]
            c = f.H.gram[d - 1][d - 1] // 2
            p = f.braiding(z, z)
            assert len(p) == 1, (case, name, p)
            assert list(p.values())[0] == power(sign * 2 * c), (case, name, p)


def test_braided_coproduct_is_primitive_on_seeds():
    for case in [("A", 1, [1]), ("A", 3, [3]), ("C", 2, [2]), ("G", 2, [1])]:
        for name in ("C", "Cbar"):
            f = factors.factor(name, *case)
            z = f.basis[0]
            zk = min(z.terms)
            unit = f.H.unit_key
            assert dict(f.braided_coproduct(z)) == {(zk, unit): 1, (unit, zk): 1}, (case, name)


def test_braided_coproduct_lands_in_the_factor_tensor_the_factor():
    """Zero residual in F_p (x) F_q, degrees 1 and 2, both positive factors.

    Reduced at the level of the whole tensor: a single summand's factors need not
    lie in the factor even when the tensor does, and testing them separately gives
    spurious failures (this is what misled two members of the swarm).
    """
    for case in [("A", 3, [3]), ("C", 2, [2]), ("B", 2, [2])]:
        for name in ("C", "Cbar"):
            f = factors.factor(name, *case)
            for n in (1, 2):
                assert f.coproduct_residual(n) == 0, (case, name, n, f.coproduct_residual(n))
