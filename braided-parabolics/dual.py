"""The graded dual B* of the braided Hopf algebra B.

For a case (type, rank, deleted set) this builds

    B_0, B_1, ..., B_N      with explicit bases (spans of n-fold products of B_1),

the structure maps of B as matrices in those bases,

    m   : B_p (x) B_q -> B_{p+q}
    Dbar: B_{p+q}     -> B_p (x) B_q        (braided coproduct)
    Psi : B_p (x) B_q -> B_q (x) B_p        (braiding)
    Sbar: B_n         -> B_n                (braided antipode)

and then the graded dual B* by transposition:

    m* = Dbar^T,   Dbar* = m^T,   Psi*_{p,q} = (Psi_{q,p})^T,   S* = Sbar^T.

The three structure maps are the package's own (``Borel.braided_coproduct``,
``Borel.braiding``, ``Borel.braided_antipode``).  Those return coordinates in the
ambient shuffle algebra; what this module adds is the reduction into B_p (x) B_q,
which is what makes them maps *of B*.  The reduction is exact: if a tensor is not
in B_p (x) B_q the residual is non-zero and an error is raised, never silently
dropped.  (Reading a single tensor summand's factors as elements of B would be
wrong -- individual factors need not lie in B even when the tensor does.)

Written by adapting the verified construction of the verification swarm's member
m2 (route (a)); the reduction and the axiom checks follow that code, the
structure maps are taken from the package instead of being re-derived.
"""
from itertools import product

from braided_parabolics import Parabolic
from braided_parabolics.exact import (ColumnReducer, add_to, one, scale, zero)


# --------------------------------------------------------------------------
# sparse maps over Q(q): a map is a list of columns, each a dict row -> coeff
# --------------------------------------------------------------------------

def ident(n):
    return [{i: one} for i in range(n)]


def compose(A, B):
    """A o B."""
    out = []
    for col in B:
        v = {}
        for i, a in col.items():
            for r, c in A[i].items():
                add_to(v, r, a * c)
        out.append(v)
    return out


def add_cols(A, B):
    out = []
    for a, b in zip(A, B):
        v = dict(a)
        for r, c in b.items():
            add_to(v, r, c)
        out.append(v)
    return out


def tensor_map(maps, indims, outdims):
    """Tensor product of maps, left factor major (mixed radix)."""
    def mix(idx, dims):
        s = 0
        for i, d in zip(idx, dims):
            s = s * d + i
        return s

    out = []
    for idx in product(*[range(d) for d in indims]):
        col = {}
        facs = [maps[k][idx[k]] for k in range(len(maps))]
        for rid in product(*[range(d) for d in outdims]):
            a = one
            for k, r in enumerate(rid):
                a = a * facs[k].get(r, zero)
                if not a:
                    break
            if a:
                add_to(col, mix(rid, outdims), a)
        out.append(col)
    return out


def permute(dims, perm):
    """Map from tensor(dims) to tensor([dims[p] for p in perm]); perm[out] = in."""
    odims = [dims[p] for p in perm]
    out = []
    for idx in product(*[range(d) for d in dims]):
        oidx = tuple(idx[p] for p in perm)
        s = 0
        for i, d in zip(oidx, odims):
            s = s * d + i
        out.append({s: one})
    return out


def transpose(A, nrows):
    out = [{} for _ in range(nrows)]
    for j, col in enumerate(A):
        for i, a in col.items():
            out[i][j] = a
    return out


def equal(A, B):
    if len(A) != len(B):
        return False
    for a, b in zip(A, B):
        if {k: v for k, v in a.items() if v} != {k: v for k, v in b.items() if v}:
            return False
    return True


def rank(cols):
    r = ColumnReducer()
    for k, c in enumerate(cols):
        r.insert(k, c)
    return len(r.pivots)


# --------------------------------------------------------------------------
# B with bases, and the structure maps reduced into them
# --------------------------------------------------------------------------

class Graded:
    """B_0..B_N with bases, and the structure maps as sparse matrices."""

    def __init__(self, family, rank_, deleted, N=3):
        self.P = Parabolic(family, rank_, deleted=list(deleted))
        self.H = self.P.H
        self.N = N
        self.family, self.rank_, self.deleted = family, self.H.rank, sorted(self.P.deleted)
        self._basis()
        self._treducers = {}
        self._maps = None

    # -- bases -----------------------------------------------------------
    def _basis(self):
        H, P, N = self.H, self.P, self.N
        self.basis, self.reducer = {0: [H.unit]}, {}
        r0 = ColumnReducer()
        r0.insert(0, dict(H.unit.terms))
        self.reducer[0] = r0
        for n in range(1, N + 1):
            r, kept = ColumnReducer(), []
            for word in product(range(P.dim), repeat=n):
                b = H.unit
                for j in word:
                    b = b * P.basis[j]
                    if not b:
                        break
                if not b:
                    continue
                if r.insert(len(kept), dict(b.terms)) is None:
                    kept.append(b)
            self.basis[n], self.reducer[n] = kept, r
        self.dim = {n: len(self.basis[n]) for n in self.basis}

    def coords(self, n, element):
        """Coordinates of an element of B_n; (coeffs, residual)."""
        terms = dict(element.terms) if hasattr(element, "terms") else dict(element)
        residual, cf = self.reducer[n].reduce(terms)
        return cf, residual

    def in_B(self, n, element):
        return not self.coords(n, element)[1]

    # -- reduction of tensors into B_p (x) B_q ----------------------------
    def _treducer(self, p, q):
        key = (p, q)
        if key not in self._treducers:
            r = ColumnReducer()
            k = 0
            for s in range(self.dim[p]):
                for t in range(self.dim[q]):
                    col = {}
                    for k1, c1 in self.basis[p][s].terms.items():
                        for k2, c2 in self.basis[q][t].terms.items():
                            add_to(col, (k1, k2), c1 * c2)
                    r.insert(k, col)
                    k += 1
            self._treducers[key] = r
        return self._treducers[key]

    def tensor_coords(self, p, q, terms):
        """Coordinates in B_p (x) B_q, or an error if the tensor is not there."""
        residual, cf = self._treducer(p, q).reduce(dict(terms))
        if residual:
            raise ArithmeticError(
                "tensor not in B_%d (x) B_%d: %d residual monomials" % (p, q, len(residual)))
        return cf

    # -- the structure maps, from the package's own -----------------------
    def delta(self, z):
        """Braided coproduct, as coordinates in each B_p (x) B_q."""
        H = self.H
        acc = {}
        for (uk, vk), a in H.braided_coproduct(z).items():
            p, q = H.degree(uk[0]), H.degree(vk[0])
            add_to(acc.setdefault((p, q), {}), (uk, vk), a)
        out = {}
        for (p, q), terms in acc.items():
            out[(p, q)] = self.tensor_coords(p, q, terms)
        return out

    def psi(self, b, c):
        """Braiding Psi(b (x) c) in B_{deg c} (x) B_{deg b}."""
        H = self.H
        terms = {k: v for k, v in H.braiding(b, c).items() if v}
        return self.tensor_coords(self.deg(c), self.deg(b), terms)

    def antipode(self, z):
        """Braided antipode, in B_{deg z}."""
        n = self.deg(z)
        cf, residual = self.coords(n, self.H.braided_antipode(z))
        if residual:
            raise ArithmeticError("braided antipode not in B_%d" % n)
        return cf

    def deg(self, el):
        return self.H.degree(next(iter(el.terms))[0])

    # -- matrices ---------------------------------------------------------
    def build(self):
        if self._maps is not None:
            return self._maps
        P, N, dim = self.P, self.N, self.dim
        M, D, PSI, S = {}, {}, {}, {}
        for n in range(N + 1):
            S[n] = [self.antipode(z) for z in self.basis[n]]
        for p in range(N + 1):
            for q in range(N + 1 - p):
                cols = []
                for i in range(dim[p]):
                    for j in range(dim[q]):
                        cf, res = self.coords(p + q, self.basis[p][i] * self.basis[q][j])
                        if res:
                            raise ArithmeticError("product not in B_%d" % (p + q))
                        cols.append(cf)
                M[(p, q)] = cols
                cols = [{} for _ in range(dim[p + q])]
                for k, z in enumerate(self.basis[p + q]):
                    for (pp, qq), col in self.delta(z).items():
                        if (pp, qq) == (p, q):
                            for r, a in col.items():
                                add_to(cols[k], r, a)
                D[(p, q)] = cols
                cols = []
                for i in range(dim[p]):
                    for j in range(dim[q]):
                        cols.append(self.psi(self.basis[p][i], self.basis[q][j]))
                PSI[(p, q)] = cols
        self.M, self.D, self.PSI, self.S = M, D, PSI, S
        self._maps = (M, D, PSI, S)
        return self._maps

    # -- the dual ---------------------------------------------------------
    def dual(self):
        """Structure matrices of the graded dual, by transposition."""
        M, D, PSI, S = self.build()
        N, dim = self.N, self.dim
        Ms, Ds, PSIs, Ss = {}, {}, {}, {}
        for (p, q), cols in D.items():
            Ms[(p, q)] = transpose(cols, dim[p] * dim[q])   # (B_p (x) B_q)* -> B*_{p+q}
        for (p, q), cols in M.items():
            Ds[(p, q)] = transpose(cols, dim[p + q])        # B*_{p+q} -> (B_p (x) B_q)*
        for (p, q), cols in PSI.items():
            PSIs[(p, q)] = transpose(PSI[(q, p)], dim[q] * dim[p])
        for n, cols in S.items():
            Ss[n] = transpose(cols, dim[n])
        return Ms, Ds, PSIs, Ss


# --------------------------------------------------------------------------
# axioms
# --------------------------------------------------------------------------

def check_axioms(M, D, PSI, S, dim, N, report=None):
    """Associativity, coassociativity, counit, unit, braided bialgebra,
    antipode, braid equation, braid unit, for a set of structure matrices."""
    res = {}
    idn = {n: ident(dim[n]) for n in dim}

    ok = True
    for p in range(N + 1):
        for q in range(N + 1 - p):
            for r in range(N + 1 - p - q):
                lhs = compose(M[(p + q, r)],
                              tensor_map([M[(p, q)], idn[r]],
                                         [dim[p] * dim[q], dim[r]],
                                         [dim[p + q], dim[r]]))
                rhs = compose(M[(p, q + r)],
                              tensor_map([idn[p], M[(q, r)]],
                                         [dim[p], dim[q] * dim[r]],
                                         [dim[p], dim[q + r]]))
                ok = ok and equal(lhs, rhs)
    res["associativity"] = ok

    ok = True
    for p in range(N + 1):
        for q in range(N + 1 - p):
            for r in range(N + 1 - p - q):
                lhs = compose(tensor_map([idn[p], D[(q, r)]],
                                         [dim[p], dim[q + r]],
                                         [dim[p], dim[q] * dim[r]]), D[(p, q + r)])
                rhs = compose(tensor_map([D[(p, q)], idn[r]],
                                         [dim[p + q], dim[r]],
                                         [dim[p] * dim[q], dim[r]]), D[(p + q, r)])
                ok = ok and equal(lhs, rhs)
    res["coassociativity"] = ok

    res["counit"] = all(equal(D[(n, 0)], idn[n]) and equal(D[(0, n)], idn[n])
                        for n in range(N + 1))
    res["unit"] = all(equal(M[(0, n)], idn[n]) and equal(M[(n, 0)], idn[n])
                      for n in range(N + 1))

    ok, bad = True, []
    for p in range(N + 1):
        for r in range(N + 1 - p):
            for P in range(p + r + 1):
                Q = p + r - P
                lhs = compose(D[(P, Q)], M[(p, r)])
                rhs = None
                for p1 in range(max(0, P - r), min(p, P) + 1):
                    p2, r1 = p - p1, P - p1
                    r2 = r - r1
                    psi_mid = compose(PSI[(p2, r1)], permute([dim[r1], dim[p2]], [1, 0]))
                    inner = compose(
                        tensor_map([idn[p1], psi_mid, idn[r2]],
                                   [dim[p1], dim[r1] * dim[p2], dim[r2]],
                                   [dim[p1], dim[r1] * dim[p2], dim[r2]]),
                        permute([dim[p1], dim[p2], dim[r1], dim[r2]], [0, 2, 1, 3]))
                    part = compose(
                        tensor_map([M[(p1, r1)], M[(p2, r2)]],
                                   [dim[p1] * dim[r1], dim[p2] * dim[r2]],
                                   [dim[p1 + r1], dim[p2 + r2]]),
                        compose(inner, tensor_map([D[(p1, p2)], D[(r1, r2)]],
                                                  [dim[p], dim[r]],
                                                  [dim[p1] * dim[p2], dim[r1] * dim[r2]])))
                    rhs = part if rhs is None else add_cols(rhs, part)
                # rhs is None only when p + r = 0
                if rhs is None:
                    rhs = [{} for _ in range(len(lhs))]
                if not equal(lhs, rhs):
                    bad.append(((p, r), (P, Q)))
                    ok = False
    res["braided_bialgebra"] = ok
    if bad and report:
        report("      braided_bialgebra fails at (p,r)->(P,Q) = %s" % bad[:4])

    ok = True
    for n in range(N + 1):
        tot1 = [{} for _ in range(dim[n])]
        tot2 = [{} for _ in range(dim[n])]
        for p in range(n + 1):
            q = n - p
            a1 = compose(M[(p, q)], tensor_map([S[p], idn[q]], [dim[p], dim[q]], [dim[p], dim[q]]))
            a2 = compose(M[(p, q)], tensor_map([idn[p], S[q]], [dim[p], dim[q]], [dim[p], dim[q]]))
            tot1 = add_cols(tot1, compose(a1, D[(p, q)]))
            tot2 = add_cols(tot2, compose(a2, D[(p, q)]))
        target = idn[n] if n == 0 else [{} for _ in range(dim[n])]
        ok = ok and equal(tot1, target) and equal(tot2, target)
    res["antipode"] = ok

    def psi1(a, b, c):
        return tensor_map([PSI[(a, b)], idn[c]],
                          [dim[a] * dim[b], dim[c]], [dim[b] * dim[a], dim[c]])

    def psi2(a, b, c):
        return tensor_map([idn[a], PSI[(b, c)]],
                          [dim[a], dim[b] * dim[c]], [dim[a], dim[c] * dim[b]])

    ok = True
    for a in range(1, N + 1):
        for b in range(1, N + 1):
            for c in range(1, N + 1):
                if a + b + c > N:
                    continue
                A1, A2 = psi1(a, b, c), psi2(a, b, c)
                ok = ok and equal(compose(A1, compose(A2, A1)), compose(A2, compose(A1, A2)))
    res["braid_equation"] = ok

    res["braid_unit"] = all(equal(PSI[(0, n)], idn[n]) and equal(PSI[(n, 0)], idn[n])
                            for n in range(N + 1))

    if report:
        for k in ("associativity", "coassociativity", "counit", "unit",
                  "braided_bialgebra", "antipode", "braid_equation", "braid_unit"):
            report("    %-22s %s" % (k, res[k]))
    return res


def nichols(dim, Ms, N):
    """Is B*_n spanned by products of n elements of B*_1?

    Returns {n: (rank of (B*_1)^{(x)n} -> B*_n, dim B*_n)}.  Surjective means
    rank == dim, which is the paper's criterion B* = alg<B*_1>.
    """
    d1 = dim[1]
    out = {}
    cols, cur = ident(d1), d1
    for n in range(1, N + 1):
        if n > 1:
            t = tensor_map([cols, ident(d1)], [d1 ** (n - 1), d1], [cur, d1])
            cols, cur = compose(Ms[(n - 1, 1)], t), dim[n]
        out[n] = (rank(cols), dim[n])
    return out


def summary(family, rank_, deleted, N=3, report=None):
    """Everything computed for one case: dimensions, axioms, dual, Nichols."""
    G = Graded(family, rank_, deleted, N=N)
    M, D, PSI, S = G.build()
    Ms, Ds, PSIs, Ss = G.dual()
    res = {"case": "%s%d-%s" % (family, rank_, "".join(str(i) for i in sorted(deleted))),
           "N": N,
           "dim_B": [G.dim[n] for n in range(N + 1)],
           "dim_Bstar": [G.dim[n] for n in range(N + 1)],
           "axioms_B": check_axioms(M, D, PSI, S, G.dim, N, report=report),
           "axioms_Bstar": check_axioms(Ms, Ds, PSIs, Ss, G.dim, N, report=report),
           "nichols": nichols(G.dim, Ms, N)}
    return res
