"""Quantum shuffle model of the bosonized negative Borel and its coinvariants.

A monomial key (word,torus) denotes a shuffle basis word followed by K^torus.
A one-letter word [i] represents x_i = F_i K_i. All node labels start at 1.
"""
from functools import lru_cache
from operator import index
from types import MappingProxyType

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


class Borel:
    """H = U_q^{<=}, its grading, and the Radford–Majid maps for a node deletion."""

    def __init__(self, family, rank, deleted, side="-"):
        self.rank = index(rank)
        if side not in ("-", "+"):
            raise ValueError("side must be '-' (negative Borel) or '+' (positive Borel)")
        self.side = side
        # Every q-exponent in the model reverses on the positive side, because
        # that is the negative Borel with q -> q^-1 (the letter is then E_i,
        # undressed, instead of F_i K_i).  flip = +1 reproduces the negative
        # Borel exactly, so existing behaviour is untouched.
        self.flip = 1 if side == "-" else -1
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

    def check(self, *elements):
        if any(x.A is not self for x in elements):
            raise ValueError("Elements belong to different parabolic contexts")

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

    def monomial(self, key):
        return Element(self, {key: one})

    def scalar(self, c):
        return Element(self, {self.unit_key: coefficient(c)})

    def x(self, i):
        return self.monomial(((self._node(i),), self.null))

    def K(self, i, exponent=1):
        w = self.weight((self._node(i),))
        return self.monomial(((), tuple(index(exponent)*v for v in w)))

    def E(self, i):
        """The undressed generator E_i; a letter only on the positive side."""
        if self.side != "+":
            raise ValueError("E_i does not lie in the negative Borel; there the letter is F_iK_i")
        return self.x(i)

    def F(self, i):
        """The undressed generator F_i; not an element of the positive Borel."""
        if self.side != "-":
            raise ValueError("F_i does not lie in the positive Borel")
        return self.x(i) * self.K(i, -1)

    def _shuffle(self, u, v):
        if not u or not v:
            return {u+v: one}
        out = {(u[0],)+w: a for w, a in self.shuffle(u[1:], v).items()}
        cross = power(-self.flip * sum(self.gram[i-1][v[0]-1] for i in u))
        for w, a in self.shuffle(u, v[1:]).items():
            add_to(out, (v[0],)+w, cross*a)
        return out

    def multiply(self, x, y):
        self.check(x, y)
        out = {}
        for (u, t), a in x.terms.items():
            for (v, s), b in y.terms.items():
                torus = tuple(i+j for i, j in zip(t, s))
                factor = a*b*power(-self.flip * self.pair(t, self.weight(v)))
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

    def antipode(self, x):
        self.check(x)
        out = {}
        for (w, t), a in x.terms.items():
            wt = self.weight(w)
            rev_cross = sum(self.gram[i-1][j-1] for k, i in enumerate(w) for j in w[:k])
            torus = tuple(-i-j for i, j in zip(t, wt))
            exponent = self.flip * (-self.pair(torus, wt) - rev_cross)
            add_to(out, (w[::-1], torus), (-1)**len(w)*power(exponent)*a)
        return Element(self, out)

    def project(self, x):
        self.check(x)
        return Element(self, {k: a for k, a in x.terms.items() if not self.degree(k[0])})

    def projected_delta(self, x, leg):
        if leg not in (0, 1):
            raise ValueError("leg must be 0 (left) or 1 (right)")
        return {k: a for k, a in self.coproduct(x).items() if not self.degree(k[leg][0])}

    def tensor(self, x, y):
        self.check(x, y)
        return {(u, v): a*b for u, a in x.terms.items() for v, b in y.terms.items()}

    def product_map(self, tensor):
        out = {}
        for (u, v), a in tensor.items():
            add_scaled(out, (self.monomial(u)*self.monomial(v)).terms, a)
        return Element(self, out)

    def in_B(self, x):
        return self.projected_delta(x, 1) == self.tensor(x, self.unit)

    def in_factor(self, x, coaction="right"):
        """Is x in the right- or the left-coinvariant space of this Borel?"""
        if coaction == "right":
            return self.in_B(x)
        if coaction == "left":
            return self.projected_delta(x, 0) == self.tensor(self.unit, x)
        raise ValueError("coaction must be 'right' or 'left'")

    def coinvariant_projection(self, x):
        out = {}
        for (u, v), a in self.projected_delta(x, 1).items():
            term = self.monomial(u) * self.antipode(self.monomial(v))
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def left_projection(self, x):
        """Projection onto the left coinvariants, m(S (x) id)(pi (x) id)Delta."""
        out = {}
        for (u, v), a in self.projected_delta(x, 0).items():
            term = self.antipode(self.monomial(u)) * self.monomial(v)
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
        return self.adjoint(self.antipode(h), x)

    def levi_action(self, op, i, x):
        """Adjoint E, F, K on a coinvariant, on either side.

        On the negative Borel ``E`` is the skew derivative valid on B (fast path).
        On the positive Borel ``E`` is the undressed letter, and the adjoint is
        computed from the coproduct; ``F`` is unavailable there because F_i is
        not an element of the positive Borel (it acts on C from the Levi, but
        that action is not needed to generate C_1).
        """
        self.check(x)
        if i not in self.levi:
            raise ValueError("Use a retained Levi node")
        if op in ("K", "Kinv"):
            return self.adjoint(self.K(i, 1 if op == "K" else -1), x)
        if op == "F":
            if self.side != "-":
                raise ValueError("ad F_j is not implemented on the positive Borel")
            return self.adjoint(self.F(i), x)
        if op == "E":
            if self.side == "+":
                return self.adjoint(self.E(i), x)
            if not self.in_B(x):
                raise ValueError("E is implemented on B")
            d = self.gram[i-1][i-1]//2
            factor = -one/(power(d)-power(-d))
            return Element(self, {(w[1:], t): a*factor for (w, t), a in x.terms.items()
                                  if w and w[0] == i})
        raise ValueError("op must be E, F, K, or Kinv")

    def right_action(self, h, z):
        """z <| h = sum S(h_(1)) z h_(2), the action on the right coinvariants' mirror."""
        self.check(h, z)
        out = {}
        for (u, v), a in self.coproduct(h).items():
            term = self.antipode(self.monomial(u)) * z * self.monomial(v)
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def braided_coproduct_left(self, z):
        """Braided coproduct on the left coinvariants: (id (x) Pi_L) Delta."""
        out = {}
        for (u, v), a in self.coproduct(z).items():
            p = self.left_projection(self.monomial(v))
            for k, c in p.terms.items():
                add_to(out, (u, k), a*c)
        return out

    def right_braiding(self, z, w):
        """Psi_Z(z (x) w) = sum w_(0) (x) (z <| w_(1)), the right-right braiding.

        delta_R(w) = (id (x) pi)Delta(w) = sum w_(0) (x) w_(1) is the right
        coaction; this is the note's sum w_(1) (x) S(pi w_(2)) z pi(w_(3)),
        rewritten with the coaction and the right action z <| h.
        """
        out = {}
        for (u, v), a in self.projected_delta(w, 1).items():
            act = self.right_action(self.monomial(v), z)
            for k, c in act.terms.items():
                add_to(out, (u, k), a*c)
        return out

    def braided_coproduct(self, b):
        out = {}
        for (u, v), a in self.coproduct(b).items():
            p = self.coinvariant_projection(self.monomial(u))
            for w, c in p.terms.items():
                add_to(out, (w, v), a*c)
        return out

    def braided_antipode(self, b):
        out = {}
        for (u, v), a in self.projected_delta(b, 0).items():
            term = self.monomial(u) * self.antipode(self.monomial(v))
            add_scaled(out, term.terms, a)
        return Element(self, out)

    def primitive(self, b):
        return self.braided_coproduct(b) == add_scaled(self.tensor(b, self.unit),
                                                      self.tensor(self.unit, b))

    def braiding(self, b, c):
        """Ambient word coordinates of Psi(b tensor c) for coinvariants b,c."""
        self.check(b, c)
        out = {}
        for (u, v), a in self.projected_delta(b, 0).items():
            for w, coeff in self.adjoint(self.monomial(u), c).terms.items():
                add_to(out, (w, v), a*coeff)
        return out

    def braided_adjoint(self, b, c):
        out = self.zero
        for (u, v), a in self.braided_coproduct(b).items():
            crossing = self.braiding(self.braided_antipode(self.monomial(v)), c)
            out += self.monomial(u)*self.product_map(crossing)*a
        return out


def qcomm(x, y, parameter=q):
    return x*y - (y*x)*parameter
