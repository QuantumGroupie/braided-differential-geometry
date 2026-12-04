"""Finite-type parabolic degree one, its tensor square and multiplication."""
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import cached_property, lru_cache
from operator import index
from itertools import product

from .dual import DualShuffle
from .factors import Factor
from .borel import Borel, Element
from .exact import (SAGE, ColumnReducer, coefficient, public_scalar, add_scaled, add_to, apply, coordinates, field, native_matrix,
                    native_vector, one, power, q, scale, sparse_vector, zero)


@dataclass
class Summand:
    highest_weight: tuple  # Dynkin labels, in Levi node order
    highest: object       # column vector
    basis: tuple          # unrescaled lowering descendants, including highest


def _sum_weights(a, b):
    return tuple(i+j for i, j in zip(a, b))


def _block_kernel(columns, blocks):
    result = []
    for indices in blocks.values():
        _, relations = coordinates([columns[j] for j in indices])
        result.extend({indices[i]: a for i, a in v.items()} for v in relations)
    return result


def _rational_roots(columns, indices):
    """Distinct roots of a weight block in QQ(q). Fail explicitly if it does not split."""
    if len(indices) == 1:
        i = indices[0]
        return [columns[i].get(i, zero)]
    local = [{r: columns[i][j] for r, j in enumerate(indices) if j in columns[i]}
             for i in indices]
    if SAGE:
        factors = native_matrix(local, len(local)).charpoly().factor()
        if any(f.degree() != 1 for f, _ in factors):
            raise ValueError("Characteristic polynomial does not split over QQ(q)")
        return [-f[0]/f[1] for f, _ in factors]
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    n = len(local)
    rows = [[col.get(j, zero) for col in local] for j in range(n)]
    coeffs = DomainMatrix(rows, (n, n), field).charpoly()
    poly = sp.Poly.from_list([x.as_expr() for x in coeffs], sp.Symbol("T"), domain=field)
    factors = poly.factor_list()[1]
    if any(f.degree() != 1 for f, _ in factors):
        raise ValueError("Characteristic polynomial does not split over QQ(q)")
    return [field.convert(-f.nth(0)/f.nth(1)) for f, _ in factors]


class Parabolic:
    """A selected parabolic braided factor over QQ(q), with column-vector matrices."""

    def __init__(self, family, rank, deleted, factor="negative_right"):
        self.family = family.upper()
        self.factor = Factor.parse(factor)
        self.q = public_scalar(q)
        self.field = field
        self.growth = "E" if self.factor.positive else "F"
        if self.factor.dual:
            self.primal = Parabolic(family, rank, deleted, self.factor.value.removesuffix("_dual"))
            self.H = DualShuffle(self.primal)
            self.basis = tuple(self.H.letter(i+1) for i in range(self.primal.dim))
            self.weights = self.primal.weights
            self._parents = self.primal._parents
        else:
            self.H = Borel(family, rank, deleted, self.factor)
            self.basis, self.weights, self._parents = self._generate_basis()
        self.levi, self.deleted = self.H.levi, self.H.deleted
        self._index = {w: i for i, w in enumerate(self.weights)}
        self.dim = len(self.basis)
        self.prefix = {("C", 2, (2,)): "b", ("C", 2, (1,)): "c",
                       ("A", 3, (2,)): "g", ("D", 4, (2,)): "h"}.get(
                       (self.family, self.H.rank, tuple(sorted(self.deleted))), "v")
        self._action = lru_cache(maxsize=None)(self._make_action)
        self._product = lru_cache(maxsize=None)(lambda k: self.basis[k//self.dim] *
                                                       self.basis[k%self.dim])

    def _generate_basis(self):
        basis, weights, parents = [], [], []
        seen = {}

        def record(b, parent):
            if not b:
                return
            w = self.H.weight(next(iter(b.terms))[0])
            if w in seen:
                # Degree-one root spaces have multiplicity one. Verify even on
                # alternate lowering paths with different normalizing scalars.
                self._multiple(b, basis[seen[w]])
            else:
                seen[w] = len(basis)
                basis.append(b)
                weights.append(w)
                parents.append(parent)

        for d in sorted(self.H.deleted):
            record(self.H.seed(d), None)
        for k, b in enumerate(basis):  # breadth first as new weights are appended
            for i in self.H.levi:
                record(self.H.levi_action(self.growth, i, b), (k, i))
        return tuple(basis), tuple(weights), parents

    @staticmethod
    def _multiple(x, b):
        key = next(iter(b.terms))
        factor = x.terms.get(key, zero)/b.terms[key]
        if x != b*factor:
            raise ArithmeticError("Expected a one-dimensional root space")
        return factor

    @cached_property
    def positive_roots(self):
        """Finite Weyl-orbit enumeration, in height order (not PBW order)."""
        H = self.H
        todo = deque(tuple(int(i == j) for j in H.nodes) for i in H.nodes)
        seen = set(todo)
        while todo:
            w = todo.popleft()
            for i in H.nodes:
                r = list(w)
                r[i-1] -= sum(a*b for a, b in zip(H.gram[i-1], w))//(H.gram[i-1][i-1]//2)
                r = tuple(r)
                if r not in seen:
                    seen.add(r)
                    todo.append(r)
        return tuple(sorted((w for w in seen if min(w) >= 0), key=lambda w: (sum(w), w)))

    def root_degree(self, weight):
        return sum(weight[i-1] for i in self.deleted)

    def labels(self, weight):
        """Dynkin labels for the native torus action on the stated positive content."""
        H = self.H
        sign = 1 if self.factor.positive else -1
        if self.factor.left_coinvariants or self.factor.dual:
            sign = -sign
        return tuple(sign*sum(a*b for a, b in zip(H.gram[i-1], weight))//(H.gram[i-1][i-1]//2)
                     for i in self.levi)

    @cached_property
    def _blocks(self):
        blocks = defaultdict(list)
        for i, w in enumerate(self.weights):
            for j, v in enumerate(self.weights):
                blocks[_sum_weights(w, v)].append(i*self.dim+j)
        return dict(blocks)

    def tensor(self, i, j):
        """Standard column e_i tensor e_j, with one-based basis labels."""
        i, j = index(i), index(j)
        if not (1 <= i <= self.dim and 1 <= j <= self.dim):
            raise IndexError("Basis labels start at 1")
        return native_vector({(i-1)*self.dim+j-1: one}, self.dim**2)

    def _make_action(self, op, node, square):
        if node not in self.levi or op not in ("E", "F", "K", "Kinv"):
            raise ValueError("Use E, F, K, or Kinv and a retained Levi node")
        n = self.dim
        if not square:
            cols = []
            for b in self.basis:
                x = self.H.levi_action(op, node, b)
                if x:
                    w = self.H.weight(next(iter(x.terms))[0])
                    k = self._index[w]
                    cols.append({k: self._multiple(x, self.basis[k])})
                else:
                    cols.append({})
            return cols
        identity = [{i: one} for i in range(n)]
        a = self._action(op, node, False)
        if op == "E":
            terms = [(a, identity), (self._action("K", node, False), a)]
        elif op == "F":
            terms = [(a, self._action("Kinv", node, False)), (identity, a)]
        else:
            terms = [(a, a)]
        result = []
        for i in range(n):
            for j in range(n):
                col = {}
                for left, right in terms:
                    for s, x in left[i].items():
                        for t, y in right[j].items():
                            add_to(col, s*n+t, x*y)
                result.append(col)
        return result

    def action(self, op, node, square=False):
        """Native matrix of the left or right action on degree one or its tensor square."""
        return native_matrix(self._action(op, node, square), self.dim**(2 if square else 1))

    @cached_property
    def _braid(self):
        if self.factor.dual:
            return self.H.braid_columns
        # Extend the seed coaction along the basis tree using Delta(growth).
        # The known slot is first for a left action and second for a right action.
        n, left, op = self.dim, self.factor.left_coinvariants, self.growth
        cols = [{} for _ in range(n*n)]
        def slot(i, j):
            return j*n+i if left else i*n+j
        for i, parent in enumerate(self._parents):
            for j in range(n):
                target = slot(i, j)
                if parent is None:
                    scalar = power(self.H.sign*self.H.pair(self.weights[i], self.weights[j]))
                    cols[target] = {slot(j, i): scalar}
                    continue
                k, node = parent
                col = apply(self._action(op, node, True), cols[slot(k, j)])
                # Delta E = E x 1 + K x E; Delta F = F x Kinv + 1 x F.
                scale_other = (op == "E" and not left) or (op == "F" and left)
                diag = self._action("K" if op == "E" else "Kinv", node, False)
                other_coeff = diag[k][k] if scale_other else one
                for t, a in self._action(op, node, False)[j].items():
                    add_scaled(col, cols[slot(k, t)], -other_coeff*a)
                cols[target] = col if scale_other else scale(col, one/diag[j][j])
        return cols

    def braiding_matrix(self):
        return native_matrix(self._braid, self.dim**2)

    def transport(self, x, target, via):
        """Transport an embedded element by S, omega, S_omega or invert_q."""
        f, g = self.factor, target.factor
        if f.dual or g.dual:
            raise ValueError("Use the dual pairing for a categorical dual")
        if (self.family, self.H.rank, self.deleted) != (target.family, target.H.rank, target.deleted):
            raise ValueError("The Cartan type and deleted nodes must agree")
        changes = {"S": (False, True), "omega": (True, True),
                   "S_omega": (True, False), "invert_q": (True, False)}
        actual = (f.positive != g.positive, f.left_coinvariants != g.left_coinvariants)
        if via not in changes or actual != changes[via]:
            raise ValueError("Map and target must have matching Borel sign and coinvariance leg")
        if not self.H.in_factor(x):
            raise ValueError("Expected an element in the source coinvariants")
        if via == "S":
            return Element(target.H, self.H.antipode(x).terms)
        if via == "invert_q":
            def invert(c):
                if SAGE:
                    return c.numerator()(one/q)/c.denominator()(one/q)
                return coefficient(c.as_expr().subs(public_scalar(q), 1/public_scalar(q)))
            return Element(target.H, {k: invert(c) for k, c in x.terms.items()})
        # omega reverses deconcatenation and sends each [i] to [i] K_i^{-1}.
        terms = {}
        for (word, torus), c in x.terms.items():
            new_torus = tuple(-a-b for a, b in zip(torus, self.H.weight(word)))
            terms[(word[::-1], new_torus)] = c
        y = Element(target.H, terms)
        return target.H.antipode(y) if via == "S_omega" else y

    def braided_basis_map(self, target, images, scalars=None):
        """Verify v_i -> a_i w_{images[i]} against both braidings; return its matrix.

        Images are one-based. For Nichols algebras the verified map extends uniquely
        to a graded braided Hopf isomorphism on underlying braided vector spaces.
        """
        n = self.dim
        images = tuple(index(j)-1 for j in images)
        if target.dim != n or sorted(images) != list(range(n)):
            raise ValueError("Expected a permutation of a target basis of the same dimension")
        factors = (one,)*n if scalars is None else tuple(map(coefficient, scalars))
        if len(factors) != n or not all(factors):
            raise ValueError("Expected one nonzero scalar per generator")
        for i, j in product(range(n), repeat=2):
            source = {}
            for k, a in self._braid[i*n+j].items():
                r, s = divmod(k, n)
                source[images[r]*n+images[s]] = a*factors[r]*factors[s]
            other = target._braid[images[i]*n+images[j]]
            if source != scale(other, factors[i]*factors[j]):
                raise ValueError(f"Map fails to intertwine the braiding on ({i+1}, {j+1})")
        return native_matrix([{j: a} for j, a in zip(images, factors)], n)

    def _eigenkernel(self, eigenvalue):
        cols = [add_scaled(dict(v), {i: one}, -eigenvalue) for i, v in enumerate(self._braid)]
        return _block_kernel(cols, self._blocks)

    @cached_property
    def _eigenspaces(self):
        roots = set()
        for indices in self._blocks.values():
            roots.update(_rational_roots(self._braid, indices))
        return {r: self._eigenkernel(r) for r in sorted(roots, key=str)}

    def eigenspaces(self):
        """Right eigenvectors, in the lexicographic tensor basis over QQ(q)."""
        return {public_scalar(r): tuple(native_vector(v, self.dim**2) for v in basis)
                for r, basis in self._eigenspaces.items()}

    def spectrum(self):
        """Geometric multiplicities. Equality of their sum with dim^2 certifies semisimplicity."""
        return {public_scalar(r): len(v) for r, v in self._eigenspaces.items()}

    def minimal_polynomial(self):
        if sum(self.spectrum().values()) != self.dim**2:
            return self.braiding_matrix().minpoly() if SAGE else self._nondiagonal_minpoly()
        if SAGE:
            from sage.all import PolynomialRing
            T = PolynomialRing(field, "T").gen()
            return T.parent()(self._poly_product(T, self.spectrum()))
        import sympy as sp
        T = sp.Symbol("T")
        return self._poly_product(T, self.spectrum())

    @staticmethod
    def _poly_product(T, roots):
        p = 1
        for r in roots:
            p *= T-r
        return p

    def _nondiagonal_minpoly(self):
        # Linear dependence of I, M, ... (only needed outside the four examples).
        import sympy as sp
        M = self.braiding_matrix()
        v, powers = sp.eye(M.rows), []
        for k in range(M.rows+1):
            powers.append(v.reshape(M.rows**2, 1))
            rels = sp.Matrix.hstack(*powers).nullspace()
            if rels:
                r = rels[0]
                return sum(a*sp.Symbol("T")**i for i, a in enumerate(r))/r[k]
            v = v*M
        raise ArithmeticError("Minimal polynomial computation failed")

    def _highest(self, ops, eigenvalue=None):
        cols = []
        actions = [self._action(op, i, True) for op in ops for i in self.levi]
        for k in range(self.dim**2):
            cols.append({(t, j): c for t, action in enumerate(actions)
                         for j, c in action[k].items()})
        if eigenvalue is not None:
            for k, col in enumerate(self._braid):
                diff = add_scaled(dict(col), {k: one}, -eigenvalue)
                cols[k].update({(len(actions), j): c for j, c in diff.items()})
        return _block_kernel(cols, self._blocks)

    def invariants(self):
        """Common E,F kernels in Levi weight zero. First nonzero coefficient is 1."""
        out = []
        for v in self._highest(("E", "F")):
            i, j = divmod(min(v), self.dim)
            if not any(self.labels(_sum_weights(self.weights[i], self.weights[j]))):
                out.append(native_vector(v, self.dim**2))
        return tuple(out)

    def summands(self, by_eigenvalue=False):
        """Generate simple summands; by_eigenvalue also diagonalizes repeated isotypes."""
        n = self.dim
        out = []
        raise_op, lower_op = ("F", "E") if self.factor.left_coinvariants else ("E", "F")
        roots = self._eigenspaces if by_eigenvalue else (None,)
        if by_eigenvalue and sum(map(len, self._eigenspaces.values())) != n*n:
            raise ValueError("Eigenvectors do not span the tensor square")
        for hw in (v for r in roots for v in self._highest((raise_op,), r)):
            i, j = divmod(min(hw), n)
            basis = [hw]
            by_content = defaultdict(list)
            by_content[_sum_weights(self.weights[i], self.weights[j])].append(hw)
            for v in basis:
                for node in self.levi:
                    w = apply(self._action(lower_op, node, True), v)
                    if w:
                        a, b = divmod(min(w), n)
                        group = by_content[_sum_weights(self.weights[a], self.weights[b])]
                        if not coordinates(group+[w])[1]:
                            group.append(w)
                            basis.append(w)
            label = self.labels(_sum_weights(self.weights[i], self.weights[j]))
            out.append(Summand(label, native_vector(hw, n*n),
                               tuple(native_vector(v, n*n) for v in basis)))
        return tuple(out)

    def action_in_basis(self, op, node, vectors):
        """Restrict the tensor action to an ordered independent, invariant basis."""
        cols = [sparse_vector(v, self.dim**2) for v in vectors]
        reducer = ColumnReducer()
        for k, v in enumerate(cols):
            if reducer.insert(k, v) is not None:
                raise ValueError("Basis is linearly dependent")
        result = []
        for v in cols:
            residual, c = reducer.reduce(apply(self._action(op, node, True), v))
            if residual:
                raise ValueError(f"Subspace is not stable under {op}{node}")
            result.append(c)
        return native_matrix(result, len(cols))

    def multiply_tensor(self, v):
        coords = sparse_vector(v, self.dim**2)
        terms = apply({i: self._product(i).terms for i in coords}, coords)
        return Element(self.H, terms)

    def multiplication_matrix(self):
        """Return (row keys, matrix of m) in the ambient shuffle word basis."""
        cols = [self._product(i).terms for i in range(self.dim**2)]
        rows = sorted({k for v in cols for k in v})
        rowid = {k: i for i, k in enumerate(rows)}
        return rows, native_matrix([{rowid[k]: a for k, a in c.items()} for c in cols], len(rows))

    @cached_property
    def _relations(self):
        return _block_kernel([self._product(i).terms for i in range(self.dim**2)], self._blocks)

    def quadratic_relations(self):
        """Actual kernel of multiplication, independently of the braiding."""
        return tuple(native_vector(v, self.dim**2) for v in self._relations)

    def homogeneous_relations(self, degree):
        """Kernel of V^tensor(degree) -> R_degree, including consequences of lower relations.

        Return a tuple of sparse relations with one-based tuples of generator indices.
        Work and output grow with dim(V)**degree. Degree two uses the cached products.
        """
        degree = index(degree)
        if degree < 1:
            raise ValueError("Use a positive degree")
        if degree == 2:
            return tuple({tuple(i+1 for i in divmod(k, self.dim)): public_scalar(a)
                          for k, a in v.items()} for v in self._relations)
        reducers, relations = {}, []
        for word in product(range(1, self.dim+1), repeat=degree):
            b, wt = self.H.unit, self.H.null
            for j in word:
                b = b*self.basis[j-1]
                wt = _sum_weights(wt, self.weights[j-1])
            if wt not in reducers:
                reducers[wt] = ColumnReducer()
            c = reducers[wt].insert(word, b.terms)
            if c is not None:
                c[word] = -one
                relations.append({w: public_scalar(a/c[min(c)]) for w, a in c.items()})
        return tuple(relations)

    def expression(self, v, product=False):
        """Print a tensor column in the notation of the notes."""
        v = sparse_vector(v, self.dim**2)
        pieces = []
        for k in sorted(v):
            i, j = divmod(k, self.dim)
            sep = " " if product else " ⊗ "
            a = v[k]
            negative = a.numerator().leading_coefficient() < 0 if SAGE else a.numer.LC < 0
            magnitude = -a if negative else a
            sign = (" - " if negative else " + ") if pieces else ("-" if negative else "")
            coeff = "" if magnitude == one else f"({public_scalar(magnitude)}) "
            pieces.append(f"{sign}{coeff}{self.prefix}{i+1}{sep}{self.prefix}{j+1}")
        return "".join(pieces) or "0"
