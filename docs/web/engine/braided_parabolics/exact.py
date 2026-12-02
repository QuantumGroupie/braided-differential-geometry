"""Exact coefficients, sparse coordinate operations and native matrix output."""
from functools import cache

try:
    from sage.all import QQ, PolynomialRing, matrix, vector
except ModuleNotFoundError as error:
    if error.name != "sage":
        raise
    import sympy as sp
    from sympy.polys.polyerrors import CoercionFailed
    SAGE = False
    field = sp.QQ.frac_field("q")
    q = field.gens[0]
    one, zero = field.one, field.zero
else:
    CoercionFailed = TypeError
    SAGE = True
    field = PolynomialRing(QQ, "q").fraction_field()
    q = field.gen()
    one, zero = field.one(), field.zero()


def public_scalar(a):
    return a if SAGE else a.as_expr()


@cache
def power(n):
    return q ** n


def coefficient(x):
    if SAGE:
        return field(x)
    return field.convert(x)


def add_to(v, i, a):
    if a:
        a = v.get(i, zero) + a
        if a:
            v[i] = a
        else:
            v.pop(i, None)


def add_scaled(v, w, a=one):
    if a:
        for i, c in w.items():
            add_to(v, i, c if a == one else a*c)
    return v


def scale(v, a):
    return {i: a*c for i, c in v.items()} if a else {}


def apply(columns, v):
    out = {}
    for i, a in v.items():
        add_scaled(out, columns[i], a)
    return out


class ColumnReducer:
    """Sparse echelon reduction, retaining coordinates in the original columns."""

    def __init__(self):
        self.pivots = {}

    def reduce(self, column):
        residual, coeffs = dict(column), {}
        while residual:
            p = min(residual)
            if p not in self.pivots:
                break
            w, v = self.pivots[p]
            a = residual[p]
            add_scaled(residual, w, -a)
            add_scaled(coeffs, v, a)
        return residual, coeffs

    def insert(self, index, column):
        residual, coeffs = self.reduce(column)
        if not residual:
            return coeffs
        p = min(residual)
        a = one/residual[p]
        v = scale(coeffs, -a)
        v[index] = a
        self.pivots[p] = (scale(residual, a), v)
        return None


def coordinates(columns):
    """Column dependencies as sparse vectors; rows may have arbitrary ordered keys."""
    reducer, independent, relations = ColumnReducer(), [], []
    for i, column in enumerate(columns):
        c = reducer.insert(i, column)
        if c is None:
            independent.append(i)
        else:
            c[i] = -one
            relations.append(scale(c, one/c[min(c)]))
    return independent, relations


def native_matrix(columns, rows):
    entries = {(r, i): a for i, col in enumerate(columns) for r, a in col.items()}
    if SAGE:
        return matrix(field, rows, len(columns), entries, sparse=True)
    return sp.SparseMatrix(rows, len(columns), {k: v.as_expr() for k, v in entries.items()})


def native_vector(values, n):
    entries = [values.get(i, zero) for i in range(n)]
    if SAGE:
        return vector(field, entries)
    return sp.Matrix(n, 1, [v.as_expr() for v in entries])


def sparse_vector(v, n):
    if len(v) != n:
        raise ValueError(f"Expected {n} coordinates")
    values = ((i, coefficient(a)) for i, a in enumerate(v) if a)
    return {i: a for i, a in values if a}
