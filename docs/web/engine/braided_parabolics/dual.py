"""Graded categorical dual in the quantum shuffle algebra on the dual of V."""
from functools import lru_cache
from operator import index

from .borel import BraidedOperations, Element
from .exact import ColumnReducer, add_scaled, add_to, one, public_scalar, zero


class DualShuffle(BraidedOperations):
    """A word (i,...,j) records a functional on the reversed primal generator word."""

    def __init__(self, primal):
        self.primal = primal
        self.rank, self.nodes, self.gram = primal.H.rank, primal.H.nodes, primal.H.gram
        self.deleted, self.levi, self.null = primal.deleted, primal.levi, primal.H.null
        self.unit_key = ((), self.null)
        self.unit, self.zero = self.monomial(self.unit_key), Element(self, {})
        self.shuffle = lru_cache(4096)(self._shuffle)
        self.cross = lru_cache(4096)(self._cross)
        self.letter_action = lru_cache(None)(self._letter_action)
        self.coaction_letter = lru_cache(None)(self._coaction_letter)
        self.product_basis = lru_cache(256)(self._product_basis)
        n = primal.dim
        self.braid_columns = [{} for _ in range(n*n)]
        # P M^t P, using the coordinate basis dual to primal.basis.
        for ij, col in enumerate(primal._braid):
            i, j = divmod(ij, n)
            for kl, a in col.items():
                k, l = divmod(kl, n)
                self.braid_columns[l*n+k][j*n+i] = a

    def letter(self, j):
        return self.monomial(((j,), self.null))

    def weight(self, word):
        return tuple(sum(self.primal.weights[j-1][i] for j in word) for i in range(self.rank))

    def _adjacent(self, terms, pos):
        out, n = {}, self.primal.dim
        for word, a in terms.items():
            i, j = word[pos:pos+2]
            for k, b in self.braid_columns[(i-1)*n+j-1].items():
                r, s = divmod(k, n)
                add_to(out, word[:pos]+(r+1, s+1)+word[pos+2:], a*b)
        return out

    def _cross(self, u, v):
        out = {u+v: one}
        for j in range(len(v)):
            for p in reversed(range(j, j+len(u))):
                out = self._adjacent(out, p)
        return out

    def _shuffle(self, u, v):
        if not u or not v:
            return {u+v: one}
        out = {(u[0],)+w: c for w, c in self.shuffle(u[1:], v).items()}
        for crossed, a in self.cross(u, v[:1]).items():
            for w, b in self.shuffle(crossed[1:], v[1:]).items():
                add_to(out, crossed[:1]+w, a*b)
        return out

    def multiply(self, x, y):
        self.check(x, y)
        out = {}
        for (u, _), a in x.terms.items():
            for (v, _), b in y.terms.items():
                for w, c in self.shuffle(u, v).items():
                    add_to(out, (w, self.null), a*b*c)
        return Element(self, out)

    def braiding(self, x, y):
        self.check(x, y)
        out = {}
        for (u, _), a in x.terms.items():
            for (v, _), b in y.terms.items():
                for w, c in self.cross(u, v).items():
                    add_to(out, ((w[:len(v)], self.null), (w[len(v):], self.null)), a*b*c)
        return out

    def braided_coproduct(self, x):
        self.check(x)
        out = {}
        for (w, _), a in x.terms.items():
            for j in range(len(w)+1):
                add_to(out, ((w[:j], self.null), (w[j:], self.null)), a)
        return out

    def braided_antipode(self, x):
        self.check(x)
        out = {}
        for (w, _), a in x.terms.items():
            crossed = {w: (-1)**len(w)*a}
            for j in range(1, len(w)):
                for p in reversed(range(j)):
                    crossed = self._adjacent(crossed, p)
            for v, c in crossed.items():
                add_to(out, (v, self.null), c)
        return Element(self, out)

    def _letter_action(self, op, i):
        P = self.primal
        cols = [{} for _ in P.basis]
        # (h.f)(x) = f(S(h).x); S(E)=-K^{-1}E, S(F)=-FK.
        if op in ("K", "Kinv"):
            return P._action("Kinv" if op == "K" else "K", i, False)
        for j, col in enumerate(P._action(op, i, False)):
            for k, a in col.items():
                scalar = (P._action("Kinv", i, False)[k][k] if op == "E"
                          else P._action("K", i, False)[j][j])
                cols[k][j] = -a*scalar
        return cols

    def levi_action(self, op, i, x):
        self.check(x)
        if op not in ("E", "F", "K", "Kinv") or i not in self.levi:
            raise ValueError("Use a retained Levi node and E, F, K or Kinv")
        action = self.letter_action(op, i)
        out = {}
        for (w, t), a in x.terms.items():
            if op in ("K", "Kinv"):
                for j in w:
                    a *= action[j-1][j-1]
                add_to(out, (w, t), a)
                continue
            diagonal = self.letter_action("K" if op == "E" else "Kinv", i)
            positions = range(len(w)) if op == "E" else reversed(range(len(w)))
            for pos in positions:
                j = w[pos]-1
                for k, b in action[j].items():
                    add_to(out, (w[:pos]+(k+1,)+w[pos+1:], t), a*b)
                a *= diagonal[j][j]
        return Element(self, out)

    def _coaction_letter(self, i):
        P, out = self.primal, {}
        basis = P.basis[i-1]
        pivot = next(iter(basis.terms))
        for j, b in enumerate(P.basis, 1):
            for (h, v), a in P.H.coaction(b).items():
                if v == pivot:
                    s = P.H.antipode(P.H.monomial(h), inverse=True)
                    for k, c in s.terms.items():
                        add_to(out, (k, j), c*a/basis.terms[pivot])
        return out

    def coaction(self, x):
        """Left dual coaction. The first output key belongs to primal.H."""
        self.check(x)
        H, out = self.primal.H, {}
        for (word, _), a in x.terms.items():
            terms = {(H.unit_key, ()): a}
            for i in word:
                step = {}
                for (u, w), b in terms.items():
                    for (v, j), c in self.coaction_letter(i).items():
                        for h, d in (H.monomial(u)*H.monomial(v)).terms.items():
                            add_to(step, (h, w+(j,)), b*c*d)
                terms = step
            for (h, w), b in terms.items():
                add_to(out, (h, (w, self.null)), b)
        return out

    def evaluate_word(self, f, word):
        """Evaluate f on a product of primal generators (one-based indices)."""
        self.check(f)
        w = tuple(map(index, word))
        if any(j < 1 or j > self.primal.dim for j in w):
            raise IndexError("Basis labels start at 1")
        return public_scalar(f.terms.get((w[::-1], self.null), zero))

    def _product_basis(self, weight):
        P, reducer = self.primal, ColumnReducer()

        def visit(w, remaining, x):
            if not any(remaining):
                reducer.insert(w, x.terms)
                return
            for j, beta in enumerate(P.weights, 1):
                rest = tuple(a-b for a, b in zip(remaining, beta))
                if min(rest) >= 0:
                    visit(w+(j,), rest, x*P.basis[j-1])
        visit((), weight, P.H.unit)
        return reducer

    def evaluate(self, f, x):
        """Pair f with an arbitrary element in its defining primal model."""
        self.check(f)
        H = self.primal.H
        H.check(x)
        if not H.in_factor(x):
            raise ValueError("Expected an element of the primal coinvariants")
        blocks = {}
        for (w, t), a in x.terms.items():
            blocks.setdefault(H.weight(w), {})[(w, t)] = a
        result = zero
        for weight, block in blocks.items():
            residual, coords = self.product_basis(weight).reduce(block)
            if residual:
                raise ValueError("Element is outside the generated primal algebra")
            for word, a in coords.items():
                result += a*f.terms.get((word[::-1], self.null), zero)
        return public_scalar(result)
