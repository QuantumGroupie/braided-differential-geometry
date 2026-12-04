"""Coinvariance legs, categorical order, and exact braided-isomorphism certificates."""
import unittest
from itertools import product

from braided_parabolics import Factor, Parabolic, q, qcomm
from braided_parabolics.exact import add_scaled, one, public_scalar, sparse_vector, zero


# Images v_i -> a_i w_{p(i)} for the abstract braided-space isomorphisms.
CASES = [
    ("C", 2, [2], [3, 2, 1], [q**2, 1, 1], 6),
    ("C", 2, [1], [2, 1], None, 4),
    ("A", 3, [2], [4, 3, 2, 1], None, 10),
    ("D", 4, [2], list(range(8, 0, -1)), None, 37),
    ("A", 4, [1, 4], [5, 6, 3, 4, 1, 2], None, 22),
    ("C", 3, [1], [4, 3, 2, 1], None, 11),
]


def tensor_column(P, i, j):
    out = {}
    for k, a in P._braid[i*P.dim+j].items():
        r, s = divmod(k, P.dim)
        add_scaled(out, P.H.tensor(P.basis[r], P.basis[s]), a)
    return out


class FourFactors(unittest.TestCase):
    def test_all_examples_and_braided_isomorphisms(self):
        for family, rank, deleted, perm, scales, dim2 in CASES:
            for sign in ("negative", "positive"):
                R = Parabolic(family, rank, deleted, sign+"_right")
                for P in (R, Parabolic(family, rank, deleted, sign+"_left"),
                           Parabolic(family, rank, deleted, sign+"_right_dual")):
                    with self.subTest(family=family, rank=rank, deleted=deleted, factor=P.factor):
                        if P is not R:
                            R.braided_basis_map(P, perm, scales)
                        self.assertEqual(P.spectrum(), R.spectrum())
                        content = tuple(map(sum, zip(*P.weights)))
                        exponent = R.H.sign * R.H.pair(content, content)
                        determinant = (-1)**(P.dim*(P.dim-1)//2) * q**exponent
                        computed = 1
                        for eigenvalue, dimension in P.spectrum().items():
                            computed *= eigenvalue**dimension
                        self.assertEqual(computed, determinant)
                        relations = P.quadratic_relations()
                        self.assertEqual(P.dim**2-len(relations), dim2)
                        self.assertEqual(P.spectrum().get(-1, 0), len(relations))
                        for v in relations:
                            self.assertFalse(sparse_vector(P.braiding_matrix()*v+v, P.dim**2))
                        self.assertEqual(sum(len(s.basis) for s in P.summands(by_eigenvalue=True)), P.dim**2)
                        for i, j in product(range(P.dim), repeat=2):
                            self.assertEqual(tensor_column(P, i, j), P.H.braiding(P.basis[i], P.basis[j]))

    def test_projections_and_antipodes(self):
        for f in (factor for factor in Factor if not factor.dual):
            P = Parabolic("C", 2, [2], f)
            H, (x, y, z) = P.H, P.basis
            for a in (H.unit, H.K(1, 2)*H.x(2)*H.x(1), x*y):
                self.assertEqual(H.antipode(H.antipode(a), inverse=True), a)
                self.assertTrue(H.in_factor(H.coinvariant_projection(a)))
            for b in P.basis:
                self.assertTrue(H.in_factor(b) and H.primitive(b))
                self.assertEqual(H.braided_antipode(b), -b)
                self.assertEqual(H.coinvariant_projection(b), b)
            self.assertFalse(H.in_factor(H.K(2)))
            self.assertEqual(H.product_map(H.braiding(x, y)), x*y-H.braided_adjoint(x,y))
            d = H.braided_coproduct(x*y)
            expected = H.tensor(x*y, H.unit)
            for term in (H.tensor(H.unit, x*y), H.tensor(x, y), H.braiding(x, y)):
                add_scaled(expected, term)
            self.assertEqual(d, expected)
            for i, j in [(1,2), (2,3)]:
                a = P.basis[i-1] * P.basis[j-1]
                for op in ("E", "F", "K", "Kinv"):
                    self.assertEqual(P.multiply_tensor(P.action(op,1,True)*P.tensor(i,j)),
                                     H.levi_action(op,1,a))
                for leg in (0, 1):
                    conv = H.zero
                    for (u,v), k in H.braided_coproduct(a).items():
                        u,v = H.monomial(u), H.monomial(v)
                        conv += (H.braided_antipode(u)*v if leg==0 else u*H.braided_antipode(v))*k
                    self.assertFalse(conv)

    def test_comparison_maps_on_elements(self):
        R = Parabolic("A",3,[3])
        u, v, _ = R.basis
        for via, name, reverse in [("S","negative_left",True), ("omega","positive_left",False),
                                   ("S_omega","positive_right",True), ("invert_q","positive_right",False)]:
            T = Parabolic("A",3,[3],name)
            def move(x):
                return R.transport(x,T,via)
            self.assertTrue(T.H.in_factor(move(u*v)))
            self.assertEqual(move(u*v), move(v)*move(u) if reverse else move(u)*move(v))
            self.assertEqual(move(u*q), move(u)*(1/q if via=="invert_q" else q))
            if via=="S_omega":
                self.assertEqual(move(u), -T.basis[0])
            if via in ("omega", "invert_q"):
                self.assertEqual(T.transport(move(u*v), R, via), u*v)
        with self.assertRaises(ValueError):
            R.transport(u, R, "omega")

    def test_dual_pairing_and_coaction(self):
        for name in ("B'", "C'"):
            P = Parabolic("C", 2, [2], name)
            R, A = P.primal, P.H
            H = R.H
            for i, j in product(range(P.dim), repeat=2):
                f, g = P.basis[i], P.basis[j]
                self.assertEqual(A.evaluate(f, R.basis[j]), int(i==j))
                # Compute the dual crossing directly from its coaction and S(h)-transpose action.
                out = {}
                for (key, v), c in A.coaction(f).items():
                    h = H.antipode(H.monomial(key))
                    for k, b in enumerate(R.basis):
                        act = H.adjoint(h, b)
                        pivot = next(iter(R.basis[j].terms))
                        a = act.terms.get(pivot, zero)/R.basis[j].terms[pivot]
                        add_scaled(out, A.tensor(P.basis[k], A.monomial(v)), a*c)
                self.assertEqual(out, A.braiding(f, g))
                for k, l in product(range(P.dim), repeat=2):
                    x, y = R.basis[k], R.basis[l]
                    d = H.braided_coproduct(x*y)
                    # Evaluate coefficient functionals in the primal basis on each leg.
                    def coord(key, idx):
                        b = R.basis[idx]
                        pivot = next(iter(b.terms))
                        return one/b.terms[pivot] if key == pivot else zero
                    from_delta = sum((a*coord(u,j)*coord(v,i) for (u,v),a in d.items()), zero)
                    self.assertEqual(A.evaluate(f*g, x*y), A.evaluate_word(f*g, (k+1,l+1)))
                    self.assertEqual(A.evaluate(f*g, x*y), public_scalar(from_delta))
            f,g,h = P.basis
            self.assertEqual((f*g)*h, f*(g*h))
            self.assertEqual(A.levi_action("K",1,f*g), A.levi_action("K",1,f)*A.levi_action("K",1,g))
            self.assertFalse(sum((A.braided_antipode(A.monomial(u))*A.monomial(v)*a
                                for (u,v),a in A.braided_coproduct(f*g*h).items()), A.zero))

    def test_seeds_translates_and_mixed_deletion(self):
        for name, expected in [("B", q**-2), ("B'", q**-2), ("negative_left", q**-2),
                               ("C", q**2), ("C'", q**2), ("(B')^op", q**2)]:
            self.assertEqual(Parabolic("A",1,[1],name).spectrum(), {expected:1})
            self.assertEqual(Parabolic("A",2,[],name).spectrum(), {})
        B = Parabolic("A", 3, [3])
        C = Parabolic("A", 3, [3], "C")
        x, y, _ = C.basis
        self.assertEqual(y, qcomm(C.H.E(2), x, q**-1))
        self.assertFalse(sparse_vector(C.braiding_matrix()*C.tensor(2,1)-q*C.tensor(1,2)
                                        -(q**2-1)*C.tensor(2,1), C.dim**2))
        with self.assertRaises(ValueError):
            B.braided_basis_map(C,[1,2,3])
        for f in Factor:
            P = Parabolic("A",4,[1,4],f)
            self.assertEqual(len(P.invariants()), 2)
            self.assertEqual(sorted(len(s.basis) for s in P.summands(by_eigenvalue=True)),
                             [1,1,3,3,6,6,8,8])


if __name__ == "__main__":
    unittest.main()
