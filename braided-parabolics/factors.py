"""The three braided factors of the two Borel projections.

For a simple type, a set D of deleted nodes and a parameter q, the two Borel
subalgebras P^- = U_q^{<=0} and P^+ = U_q^{>=0} each carry a degree given by the
number of deleted letters, and a projection onto the degree-zero part.  Radford's
split projection gives factors:

    P^- = B   rtimes H_-    B    = right coinvariants of P^-  (seeds F_d H_d)
    P^+ = C   rtimes H_+    C    = right coinvariants of P^+  (seeds E_d)
    P^+ = H_+ ltimes Cbar   Cbar = left  coinvariants of P^+  (seeds H_d^-1 E_d)

with Cbar = Z = (B')^op = S(C) in the notation of the note
"Positive and negative braided factors of a quantum parabolic".

Naming: the code says Factor(side=..., coaction=...); the write-up says B, C,
Cbar.  The four combinations are (side, coaction) in {-,+} x {right,left}.  The
fourth, the negative left coinvariants, is not needed here and raises.

Conventions: see CONVENTIONS.md.  In particular the engine's K(i) is Lusztig's
\\tilde K_i = Grabowski's H_i, so the seed of Cbar is x(d)*K(d,-1) -- ONE unit of
torus, not c_d units.

Status: degrees 0 and 1 (seeds, basis, weights, dimensions).

KNOWN GAP, found while building this: the degree-one basis cannot be obtained by
a naive breadth-first search with the Levi raising operator for every factor.  On
the negative side (and on C) the ambient adjoint orbit happens to terminate,
because the Serre relations are exactly what kills it: (ad E_2)^2 E_3 = 0 in A_3
is the Serre relation.  For a *torus-dressed* seed such as H_d^-1 E_d the torus
does not commute with the raising operator, so the ambient orbit never
terminates: (ad E_2)^2 (H_3^-1 E_3) is not a multiple of (ad E_2)^2 E_3.  The
orbit is finite only in the coinvariant space, so the correct construction
projects into C (or Cbar) at every step:
     C_1 = span{ Pi_R(w) : deg w = 1 },   Cbar_1 = span{ Pi_L(w) : deg w = 1 },
with Pi_R, Pi_L the coinvariant projections.  That is the next thing to build;
Cbar currently raises rather than returning a wrong answer.

The braided coproduct, braiding and antipode of C and Cbar, the structural checks
and the relation spaces come after that; B already has them in model.py and
dual.py.
"""
from braided_parabolics.borel import Borel

# written name -> (side, coaction)
NAMED = {
    "B":    ("-", "right"),
    "C":    ("+", "right"),
    "Cbar": ("+", "left"),
}


class Factor:
    """One factor of one projection, with its degree-one basis.

    Attributes
    ----------
    H        the Borel model (a Borel with side)
    side     '-' or '+'
    coaction 'right' or 'left'
    seeds    the degree-one seed elements, one per deleted node
    basis    degree-one basis, one element per weight class
    dim      len(basis)
    weights  the weight of each basis element, in the order of basis
    """

    def __init__(self, family, rank, deleted, side="-", coaction="right"):
        if (side, coaction) not in set(NAMED.values()):
            raise NotImplementedError(
                "implemented (side, coaction): %s" % sorted(set(NAMED.values())))
        self.family, self.rank, self.deleted = family, rank, sorted(deleted)
        self.side, self.coaction = side, coaction
        self.H = Borel(family, rank, deleted, side=side)
        self.levi = self.H.levi
        self.seeds = [self._seed(d) for d in self.deleted]
        self._degree_one()

    def _seed(self, d):
        H = self.H
        if self.coaction == "right":
            return H.x(d)                     # F_d H_d on the negative side, E_d on the positive
        return H.x(d) * H.K(d, -1)            # H_d^{-1} E_d

    def _degree_one(self):
        """Breadth first over weight classes, applying the Levi raising operator."""
        H, op = self.H, ("F" if self.side == "-" else "E")
        basis, seen = [], {}
        for s in self.seeds:
            w = H.weight(next(iter(s.terms))[0])
            if w in seen:
                raise ArithmeticError("two seeds of the same weight")
            seen[w] = len(basis)
            basis.append(s)
        cap = 60                     # guards the divergent case; see the module docstring
        k = 0
        while k < len(basis):
            for j in self.levi:
                y = H.levi_action(op, j, basis[k])
                if y:
                    w = H.weight(next(iter(y.terms))[0])
                    if w not in seen:
                        if len(basis) > cap:
                            raise ArithmeticError(
                                "degree-one BFS does not terminate: the ambient adjoint orbit of a "
                                "torus-dressed seed is infinite, so the coinvariant projection has to be "
                                "applied at each step (see the module docstring)")
                        seen[w] = len(basis)
                        basis.append(y)
            k += 1
        self.basis, self.weights = tuple(basis), tuple(seen)
        self._index = seen
        self.dim = len(basis)

    def repr_terms(self, i):
        """The i-th degree-one basis element as text."""
        return repr(self.basis[i])

    def __repr__(self):
        return "<Factor %s%d D=%s side=%r coaction=%r dim_1=%d>" % (
            self.family, self.rank, self.deleted, self.side, self.coaction, self.dim)


def factor(name, family, rank, deleted):
    """Build a factor by its written name: 'B', 'C' or 'Cbar'."""
    if name not in NAMED:
        raise ValueError("unknown factor %r; use one of %s" % (name, sorted(NAMED)))
    side, coaction = NAMED[name]
    return Factor(family, rank, deleted, side=side, coaction=coaction)
