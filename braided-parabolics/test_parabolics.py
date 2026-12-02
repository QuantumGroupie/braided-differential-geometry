"""Run with sage -python -m unittest -v or python -m unittest -v."""
import unittest
from itertools import combinations, product

from braided_parabolics import Borel, Parabolic, q, qcomm
from braided_parabolics.exact import (add_scaled, add_to, apply, coefficient,
                                      coordinates, one, sparse_vector)

CASES = [('C', 2, 2), ('C', 2, 1), ('A', 3, 2), ('D', 4, 2)]


class Examples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = [Parabolic(f, n, [d]) for f, n, d in CASES]

    def test_dimensions_roots_and_hopf_maps(self):
        for P, dim, dim2 in zip(self.models, (3, 2, 4, 8), (6, 4, 10, 37)):
            H = P.H
            self.assertEqual(P.dim, dim)
            self.assertEqual(set(P.weights), {w for w in P.positive_roots if P.root_degree(w) == 1})
            self.assertEqual(dim**2-len(P.quadratic_relations()), dim2)
            for i in H.nodes:
                self.assertEqual(-H.antipode(H.F(i)), H.x(i))
            for b in P.basis:
                self.assertTrue(H.in_B(b))
                self.assertEqual(H.coinvariant_projection(b), b)
                self.assertTrue(H.primitive(b))
                self.assertEqual(H.braided_antipode(b), -b)
            for x in (H.zero, H.unit, H.F(1)*H.K(1, -2), P.basis[0]*P.basis[-1]):
                m = sum((H.monomial(k)*H.antipode(H.monomial(l))*a
                         for (k,l),a in H.coproduct(x).items()), H.zero)
                counit = sum((a for (w,_),a in x.terms.items() if not w), 0)
                self.assertEqual(m, H.scalar(counit))

    def test_all_braiding_columns_against_projected_coproduct(self):
        for P in self.models:
            H, n, M = P.H, P.dim, P.braiding_matrix()
            for i, j in product(range(n), repeat=2):
                column = sparse_vector(M*P.tensor(i+1, j+1), n*n)
                ambient = {}
                for k, a in column.items():
                    s, t = divmod(k, n)
                    add_scaled(ambient, H.tensor(P.basis[s], P.basis[t]), a)
                self.assertEqual(ambient, H.braiding(P.basis[i], P.basis[j]))

    def test_notes_coefficients_and_order(self):
        P = self.models[0]
        t = P.tensor
        rhs = t(1,3) - (q**2-q**-2)*t(2,2) + (q**2-1-q**-2+q**-4)*t(3,1)
        self.assertEqual(sparse_vector(P.braiding_matrix()*t(3,1)-rhs, 9), {})
        P = self.models[2]
        t = P.tensor
        rhs = t(1,4)+(q**-1-q)*(t(2,3)+t(3,2))+(q**2-2+q**-2)*t(4,1)
        self.assertEqual(sparse_vector(P.braiding_matrix()*t(4,1)-rhs, 16), {})
        P = self.models[-1]
        t = P.tensor
        rhs = q*t(1,8)
        for i in (2,3,4):
            rhs -= (q**2-1)*t(i,9-i)
            rhs += q**-1*(q**2-1)**2*t(9-i,i)
        rhs -= q**-2*(q**2-1)**3*t(8,1)
        self.assertEqual(sparse_vector(P.braiding_matrix()*t(8,1)-rhs, 64), {})

    def test_yang_baxter_on_triples(self):
        for P in self.models:
            n = P.dim
            def cross(v, pos):
                out = {}
                for w, a in v.items():
                    i, j = w[pos:pos+2]
                    for k, b in P._braid[i*n+j].items():
                        add_to(out, w[:pos]+divmod(k,n)+w[pos+2:], a*b)
                return out
            for word in product(range(n), repeat=3):
                v = {word: one}
                self.assertEqual(cross(cross(cross(v,0),1),0), cross(cross(cross(v,1),0),1))

    def test_spectra_and_multiplication_kernel(self):
        spectra = [{q**-4:5, -1:3, q**2:1}, {q**-2:3, -q**2:1},
                   {q**-2:9, -1:6, q**2:1}, {q**-2:27, -1:27, q**2:9, -q**4:1}]
        for P, expected in zip(self.models, spectra):
            self.assertEqual(P.spectrum(), expected)
            self.assertEqual(sum(expected.values()), P.dim**2)
            for lam, vectors in P.eigenspaces().items():
                for v in vectors:
                    self.assertFalse(sparse_vector(P.braiding_matrix()*v-lam*v, P.dim**2))
            relations = P.quadratic_relations()
            self.assertEqual(len(relations), expected.get(-1, 0))
            for v in relations:
                self.assertFalse(P.multiply_tensor(v))
                self.assertFalse(sparse_vector(P.braiding_matrix()*v+v, P.dim**2))

    def test_decompositions_and_invariants(self):
        dims = [[1,3,5], [1,3], [1,3,3,9], [1,3,3,3,9,9,9,27]]
        for P, sizes in zip(self.models, dims):
            summands = P.summands()
            self.assertEqual(sorted(len(s.basis) for s in summands), sizes)
            cols = [sparse_vector(v, P.dim**2) for s in summands for v in s.basis]
            self.assertEqual(len(coordinates(cols)[0]), P.dim**2)
            h, = P.invariants()
            self.assertTrue(P.multiply_tensor(h))
            for j in P.levi:
                for op in ("E", "F"):
                    self.assertFalse(sparse_vector(P.action(op,j,True)*h, P.dim**2))
                self.assertFalse(sparse_vector(P.action("K",j,True)*h-h, P.dim**2))
                for s in summands:
                    restricted = P.action_in_basis("F", j, s.basis)
                    for i, v in enumerate(s.basis):
                        lift = sum((restricted[k,i]*u for k,u in enumerate(s.basis)), v*0)
                        self.assertFalse(sparse_vector(lift-P.action("F",j,True)*v, P.dim**2))

    def test_non_cominuscule_elements(self):
        P = self.models[1]
        H, (a,b) = P.H, P.basis
        c = H.braided_adjoint(a,b)
        self.assertEqual(c, qcomm(a,b,1))
        for op, v in (("E",a),("F",b)):
            self.assertEqual(H.levi_action(op,2,c), (v*v)*(q**2-1))
        d = qcomm(a,b,q**2)
        self.assertTrue(d)
        for op in ("E","F"):
            self.assertFalse(H.levi_action(op,2,d))
        cubics = P.homogeneous_relations(3)
        self.assertEqual(len(cubics),2)
        for rel in cubics:
            self.assertFalse(sum((P.basis[i-1]*P.basis[j-1]*P.basis[k-1]*r
                                  for (i,j,k),r in rel.items()), H.zero))
        P = self.models[-1]
        H, h = P.H, P.basis
        inv, = P.invariants()
        expected = [1,-q,-q,-q,q**2,q**2,q**2,-q**3]
        self.assertEqual([inv[i*8+(7-i)] for i in range(8)], expected)
        self.assertFalse(sparse_vector(P.braiding_matrix()*inv+q**4*inv, 64))
        self.assertEqual({H.weight(w) for w,t in P.multiply_tensor(inv).terms}, {(1,2,1,1)})
        h9 = H.braided_adjoint(h[0],h[1])
        self.assertTrue(h9)
        rhs = qcomm(H.F(2),qcomm(H.F(1),H.F(2)),q**-1)*H.K(1)*H.K(2,2)*q**-1
        self.assertEqual(h9, rhs)
        self.assertEqual({H.weight(w) for w,t in h9.terms}, {(1,2,0,0)})

    def test_braided_enveloping_paper_end_node(self):
        P = Parabolic("A", 3, [3])
        a, b, c = P.basis
        H = P.H
        self.assertEqual(b, qcomm(H.F(2),H.F(3))*H.K(2)*H.K(3))
        self.assertEqual(c, qcomm(H.F(1),qcomm(H.F(2),H.F(3)))*H.K(1)*H.K(2)*H.K(3))
        for x,y in combinations(P.basis, 2):
            self.assertFalse(qcomm(x,y,q))
        M = P.braiding_matrix()
        for i in range(1,4):
            self.assertFalse(sparse_vector(M*P.tensor(i,i)-q**-2*P.tensor(i,i),9))
            for j in range(i+1,4):
                u, v = P.tensor(i,j), P.tensor(j,i)
                self.assertFalse(sparse_vector(M*u-q**-1*v,9))
                self.assertFalse(sparse_vector(M*v-q**-1*u-(q**-2-1)*v,9))

    def test_cluster_paper_convention(self):
        P = Parabolic("A", 4, [2])
        a,d,b,e,c,f = P.basis  # rows (a,b,c) and (d,e,f)
        for x,y in [*combinations((a,b,c),2),*combinations((d,e,f),2),(a,d),(b,e),(c,f)]:
            self.assertFalse(qcomm(x,y,q))
        for x,y in [(d,b),(d,c),(e,c)]:
            self.assertFalse(qcomm(x,y,1))
        # Literal LHS - RHS of the expanded mu_2 display in section 3.2.
        lhs = (b*a*f)*q - b*c*d
        rhs = a*b*f-(a*c*e)*q**-1+(c*a*e)*q**2-(c*b*d)*q
        self.assertEqual(lhs-rhs, (c*a*e)*(1-q**2))
        self.assertTrue(lhs-rhs)
        # The same minor identity using row-ordered quantum minors with parameter q.
        self.assertEqual(b*(a*f-(c*d)*q), (a*(b*f-(c*e)*q))*q**-1 +
                         (c*(a*e-(b*d)*q))*q)

    def test_other_deletions_and_contexts(self):
        self.assertEqual(Parabolic("A",4,[1,2]).dim,4)
        self.assertEqual(Parabolic("A",2,[1,2]).dim,2)
        self.assertEqual(Parabolic("A",2,[]).basis,())
        a,b = Borel("A",2,[1]), Borel("A",2,[2])
        with self.assertRaises(ValueError):
            a.x(1)*b.x(1)
        with self.assertRaises(ValueError):
            Parabolic("C",2,[3])


if __name__ == "__main__":
    unittest.main()
