"""Quantum shuffle model of the bosonized Borels and its coinvariants.

A monomial key (word,torus) denotes a shuffle basis word followed by K^torus.
A one-letter word [i] represents F_i K_i (negative) or E_i (positive). All node labels start at 1.
"""
from functools import lru_cache
from operator import index
from types import MappingProxyType

from .factors import Factor
from .exact import CoercionFailed, add_scaled, add_to, coefficient, one, power, q, scale, zero


def cartan_form(family, rank):
    family, n = family.upper(), index(rank)
    limits = {"A": n >= 1, "B": n >= 2, "C": n >= 2, "D": n >= 4,
              "E": n in (6, 7, 8), "F": n == 4, "G": n == 2}
    if not limits.get(family):
        raise ValueError(f"Unsupported finite Cartan type {family}{n}")
    d = [1]*n
    edges = [(i, i+1) for i in range(1, n)]
    if family == "B":
        d = [2]*(n-1) + [1]
    elif family == "C":
        d[-1] = 2
    elif family == "D":
        edges[-1] = (n-2, n)
    elif family == "E":
        edges = [(1, 3), (2, 4)] + [(i, i+1) for i in range(3, n)]
    elif family == "F":
        d = [2, 2, 1, 1]
    elif family == "G":
        d = [1, 3]
    gram = [[2*d[i] if i == j else 0 for j in range(n)] for i in range(n)]
    for i, j in edges:
        gram[i-1][j-1] = gram[j-1][i-1] = -max(d[i-1], d[j-1])
    return tuple(tuple(row) for row in gram)


class Element:
    """A sparse element with exact arithmetic and equality in the shuffle embedding."""

    def __init__(self, algebra, terms):
        self.A = algebra
        self.terms = MappingProxyType({k: v for k, v in terms.items() if v})

    def __bool__(self):
        return bool(self.terms)

    def __repr__(self):
        if not self:
            return "0"
        return " + ".join(f"({a})[{','.join(map(str, w))}]" +
                          (f"K^{t}" if any(t) else "")
                          for (w, t), a in sorted(self.terms.items()))

    def __eq__(self, y):
        if isinstance(y, Element):
            return self.A is y.A and self.terms == y.terms
        try:
            return self.terms == self.A.scalar(y).terms
        except (TypeError, ValueError, CoercionFailed):
            return NotImplemented

    def __neg__(self):
        return self * (-one)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __add__(self, y):
        if not isinstance(y, Element):
            y = self.A.scalar(y)
        self.A.check(y)
        return Element(self.A, add_scaled(dict(self.terms), y.terms))

    __radd__ = __add__

    def __mul__(self, y):
        if isinstance(y, Element):
            return self.A.multiply(self, y)
        return Element(self.A, scale(self.terms, coefficient(y)))

    def __rmul__(self, x):
        return self * x

    def __pow__(self, n):
        n = index(n)
        if n < 0:
            raise ValueError("Use K(i, exponent) for inverse torus generators")
        result, base = self.A.unit, self
        while n:
            if n % 2:
                result = result * base
            n //= 2
            if n:
                base = base * base
        return result


class BraidedOperations:
    """Element and braided tensor operations common to both realizations."""

    def tensor(self, x, y):
        self.check(x, y)
        return {(u, v): a*b for u, a in x.terms.items() for v, b in y.terms.items()}

    def product_map(self, tensor):
        out = {}
        for (u, v), a in tensor.items():
            add_scaled(out, (self.monomial(u)*self.monomial(v)).terms, a)
        return Element(self, out)

    def primitive(self, b):
        return self.braided_coproduct(b) == add_scaled(self.tensor(b, self.unit),
                                                      self.tensor(self.unit, b))

    def braided_adjoint(self, b, c):
        out = self.zero
        for (u, v), a in self.braided_coproduct(b).items():
            crossing = self.braiding(self.braided_antipode(self.monomial(v)), c)
            out += self.monomial(u)*self.product_map(crossing)*a
        return out

    def monomial(self, key):
        return Element(self, {key: one})

    def scalar(self, c):
        return Element(self, {self.unit_key: coefficient(c)})

    def check(self, *elements):
        if any(x.A is not self for x in elements):
            raise ValueError("Elements belong to different parabolic contexts")


class Borel(BraidedOperations):
    """Ambient quantum Borel with a selected coinvariance leg. K(i) denotes H_i."""

    def __init__(self, family, rank, deleted, factor="negative_right"):
        self.factor = Factor.parse(factor)
        if self.factor.dual:
            raise ValueError("Use Parabolic for a graded dual")
        self.sign = 1 if self.factor.positive else -1
        self.left = self.factor.left_coinvariants
        self.rank = index(rank)
        self.gram = cartan_form(family, rank)
        self.nodes = tuple(range(1, self.rank+1))
        self.deleted = frozenset(map(index, deleted))
        if not self.deleted.issubset(self.nodes):
            raise ValueError("Deleted nodes must lie in 1..rank")
        self.levi = tuple(i for i in self.nodes if i not in self.deleted)
        self.null = (0,)*self.rank
        self.unit_key = ((), self.null)
        self.unit = self.monomial(self.unit_key)
        self.zero = Element(self, {})
        # Caches belong to this Cartan datum, so different sessions stay independent.
        self.weight = lru_cache(2048)(self._weight)
        self.shuffle = lru_cache(8192)(self._shuffle)

    def _node(self, i):
        if i not in self.nodes:
            raise ValueError(f"Invalid simple node {i}")
        return i

    def _weight(self, word):
        return tuple(word.count(i) for i in self.nodes)

    def degree(self, word):
        """Deletion degree, accepting a tuple of one-based simple labels."""
        return sum(i in self.deleted for i in word)

    def pair(self, a, b):
        return sum(x*y*g for x, row in zip(a, self.gram) if x
                   for y, g in zip(b, row) if y and g)

    def x(self, i):
        return self.monomial(((self._node(i),), self.null))

    def K(self, i, exponent=1):
        w = self.weight((self._node(i),))
        return self.monomial(((), tuple(index(exponent)*v for v in w)))

    def F(self, i):
        if self.factor.positive:
            raise ValueError("F_i lies in the negative Borel")
        return self.x(i) * self.K(i, -1)

    def E(self, i):
        if not self.factor.positive:
            raise ValueError("E_i lies in the positive Borel")
        return self.x(i)

    def seed(self, i):
        if not self.left:
            return self.x(i)
        return self.K(i, -1)*self.E(i) if self.factor.positive else self.F(i)

    def _shuffle(self, u, v):
        if not u or not v:
            return {u+v: one}
        out = {(u[0],)+w: a for w, a in self.shuffle(u[1:], v).items()}
        cross = power(self.sign*sum(self.gram[i-1][v[0]-1] for i in u))
        for w, a in self.shuffle(u, v[1:]).items():
            add_to(out, (v[0],)+w, cross*a)
        return out

    def multiply(self, x, y):
        self.check(x, y)
        out = {}
        for (u, t), a in x.terms.items():
            for (v, s), b in y.terms.items():
                torus = tuple(i+j for i, j in zip(t, s))
                factor = a*b*power(self.sign*self.pair(t, self.weight(v)))
                for w, c in self.shuffle(u, v).items():
                    add_to(out, (w, torus), factor*c)
        return Element(self, out)

    def coproduct(self, x):
        self.check(x)
        out = {}
        for (w, t), a in x.terms.items():
            for k in range(len(w)+1):
                v = w[k:]
                shifted = tuple(i+j for i, j in zip(t, self.weight(v)))
                add_to(out, ((w[:k], shifted), (v, t)), a)
        return out

    def antipode(self, x, inverse=False):
        self.check(x)
        out = {}
        for (w, t), a in x.terms.items():
            wt = self.weight(w)
            rev_cross = sum(self.gram[i-1][j-1] for k, i in enumerate(w) for j in w[:k])
            torus = tuple(-i-j for i, j in zip(t, wt))
            exponent = self.sign*(self.pair(torus, wt) + rev_cross)
            if inverse:
                # S^2 on a simple letter is conjugation by K_i^{-1}.
                exponent += self.sign*sum(self.gram[i-1][i-1] for i in w)
            add_to(out, (w[::-1], torus), (-1)**len(w)*power(exponent)*a)
        return Element(self, out)

    def project(self, x):
        self.check(x)
        return Element(self, {k: a for k, a in x.terms.items() if not self.degree(k[0])})

    def projected_delta(self, x, leg):
        if leg not in (0, 1):
            raise ValueError("leg must be 0 (left) or 1 (right)")
        return {k: a for k, a in self.coproduct(x).items() if not self.degree(k[leg][0])}

    def in_factor(self, x):
        if self.left:
            return self.projected_delta(x, 0) == self.tensor(self.unit, x)
        return self.projected_delta(x, 1) == self.tensor(x, self.unit)

    in_B = in_factor

    def coaction(self, x):
        """Yetter–Drinfeld coaction on the selected factor."""
        return self.projected_delta(x, 1 if self.left else 0)

    def coinvariant_projection(self, x):
        out = {}
        for (u, v), a in self.projected_delta(x, 0 if self.left else 1).items():
            u, v = self.monomial(u), self.monomial(v)
            term = self.antipode(u)*v if self.left else u*self.antipode(v)
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def adjoint(self, h, x):
        self.check(h, x)
        out = {}
        for (u, v), a in self.coproduct(h).items():
            term = self.monomial(u) * x * self.antipode(self.monomial(v))
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def right_adjoint(self, x, h):
        """Historical GAP Raction, x acted on by the left adjoint of S(h)."""
        return self.adjoint(self.antipode(h), x)

    def right_hopf_adjoint(self, x, h):
        """The right adjoint S(h_1) x h_2 used by left coinvariants."""
        self.check(x, h)
        out = {}
        for (u, v), a in self.coproduct(h).items():
            term = self.antipode(self.monomial(u))*x*self.monomial(v)
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def _left_levi(self, op, i, x):
        if op in ("K", "Kinv"):
            return self.adjoint(self.K(i, 1 if op == "K" else -1), x)
        if op == ("E" if self.factor.positive else "F"):
            return self.adjoint(self.x(i) if self.factor.positive else self.F(i), x)
        # The trailing-letter derivative vanishes on right coinvariants.
        d = self.gram[i-1][i-1]//2
        factor = self.sign/(power(d)-power(-d))
        out = {}
        for (w, t), a in x.terms.items():
            if w and w[0] == i:
                exponent = -sum(self.gram[i-1][j-1] for j in w[1:]) if self.factor.positive else 0
                add_to(out, (w[1:], t), a*factor*power(exponent))
        return Element(self, out)

    def levi_action(self, op, i, x):
        """Native left or right Levi action on an element of the selected factor."""
        self.check(x)
        if i not in self.levi or op not in ("E", "F", "K", "Kinv"):
            raise ValueError("Use E, F, K, or Kinv and a retained Levi node")
        if not self.in_factor(x):
            raise ValueError("Levi action requires a coinvariant in the selected factor")
        if not self.left:
            return self._left_levi(op, i, x)
        if op in ("K", "Kinv"):
            return self._left_levi("Kinv" if op == "K" else "K", i, x)
        if op == ("E" if self.factor.positive else "F"):
            return self.right_hopf_adjoint(x, self.x(i) if self.factor.positive else self.F(i))
        # S(y) acted on from the right by h equals S(ad_{S^{-1}(h)} y).
        y = self.antipode(x, inverse=True)
        if op == "E":
            y = self._left_levi("E", i, self._left_levi("Kinv", i, y))
        else:
            y = self._left_levi("K", i, self._left_levi("F", i, y))
        return -self.antipode(y)

    def braided_coproduct(self, b):
        out = {}
        for (u, v), a in self.coproduct(b).items():
            p = self.coinvariant_projection(self.monomial(v if self.left else u))
            for w, c in p.terms.items():
                add_to(out, (u, w) if self.left else (w, v), a*c)
        return out

    def braided_antipode(self, b):
        out = {}
        for (u, v), a in self.coaction(b).items():
            u, v = self.monomial(u), self.monomial(v)
            term = self.antipode(u)*v if self.left else u*self.antipode(v)
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def braiding(self, b, c):
        """Ambient word coordinates of Psi(b tensor c) for coinvariants b,c."""
        self.check(b, c)
        out = {}
        if self.left:
            for (u, v), a in self.coaction(c).items():
                for w, coeff in self.right_hopf_adjoint(b, self.monomial(v)).terms.items():
                    add_to(out, (u, w), a*coeff)
            return out
        for (u, v), a in self.coaction(b).items():
            for w, coeff in self.adjoint(self.monomial(u), c).terms.items():
                add_to(out, (w, v), a*coeff)
        return out



def qcomm(x, y, parameter=q):
    return x*y - (y*x)*parameter
