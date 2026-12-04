"""Recompute the examples, and optionally write the standalone LaTeX tables."""
import argparse
from collections import Counter
from pathlib import Path
from fractions import Fraction

from braided_parabolics import Factor, Parabolic, SAGE
from braided_parabolics.exact import coefficient, public_scalar, sparse_vector

SECTION_CASES = ("C2-2", "C2-1", "A3-2", "D4-2")
CASES = {"C2-2": ("C", 2, [2]), "C2-1": ("C", 2, [1]),
         "A3-2": ("A", 3, [2]), "D4-2": ("D", 4, [2]),
         "A4-1-4": ("A", 4, [1, 4]), "C3-1": ("C", 3, [1])}


def factor_title(P):
    sign = "positive" if P.factor.positive else "negative"
    if P.factor.dual:
        return "Dual of " + sign + " right coinvariants"
    side = "left" if P.factor.left_coinvariants else "right"
    return f"{sign.capitalize()} {side} coinvariants"


def seed_tex(P, d):
    if P.factor.left_coinvariants:
        return rf"H_{{{d}}}^{{-1}}E_{{{d}}}" if P.factor.positive else rf"F_{{{d}}}"
    return rf"E_{{{d}}}" if P.factor.positive else rf"F_{{{d}}}H_{{{d}}}"


def tex(a):
    if SAGE:
        from sage.all import latex
        return str(latex(a))
    from sympy import latex
    return latex(a)


def latex_factor(a):
    """Compact Laurent notation for the coefficients that occur in the tables."""
    if SAGE:
        num = a.numerator().dict()
        den = a.denominator().dict()
    else:
        num = {m[0]: c for m,c in a.numer.terms()}
        den = {m[0]: c for m,c in a.denom.terms()}
    if len(den) != 1:
        return r"\left(" + tex(public_scalar(a)) + r"\right)"
    shift, divisor = next(iter(den.items()))
    pieces = []
    for k in sorted(num, reverse=True):
        c = Fraction(str(num[k]))/Fraction(str(divisor))
        exponent = k-shift
        sign = "-" if c < 0 else ("+" if pieces else "")
        magnitude = abs(c)
        integer = str(magnitude.numerator)
        if magnitude.denominator != 1:
            integer = rf"\tfrac{{{integer}}}{{{magnitude.denominator}}}"
        if exponent:
            integer = (integer if magnitude != 1 else "") + ("q" if exponent == 1 else rf"q^{{{exponent}}}")
        pieces.append(sign+integer)
    term = "".join(pieces)
    if len(pieces) > 1:
        return r"\left("+term+r"\right)"
    return "" if term == "1" else term


def expansion(v, P, product=False):
    parts = []
    for k, a in sorted(sparse_vector(v, P.dim**2).items()):
        i,j = divmod(k, P.dim)
        label = (rf"{P.prefix}_{{{i+1}}}{P.prefix}_{{{j+1}}}" if product else
                 rf"t_{{{i+1}{j+1}}}")
        # Determine the typographic sign by leading coefficient in QQ(q).
        negative = (a.numerator().leading_coefficient() < 0 if SAGE else a.numer.LC < 0)
        factor = latex_factor(-a if negative else a)
        sign = "-" if negative else ("+" if parts else "")
        parts.append(sign + factor + label)
    return parts or ["0"]


def equations(entries):
    rows = [r"\begingroup\small\begin{longtable}{@{}ll@{}}"]
    for lhs, terms in entries:
        for i in range(0,len(terms),3):
            left = f"${lhs}$" if i == 0 else ""
            right = ("=" if i == 0 else "") + "".join(terms[i:i+3])
            rows.append(rf"{left} & ${right}$ \\")
    return "\n".join(rows+[r"\end{longtable}\endgroup"])


def summary(P):
    print(f"{factor_title(P)}  {P.family}{P.H.rank}  D={sorted(P.deleted)}  J={list(P.levi)}")
    print(f"dim V = {P.dim}; dim degree two = {P.dim**2-len(P.quadratic_relations())}")
    print("Braiding eigenvalue : multiplicity", P.spectrum())
    print("Minimal polynomial", P.minimal_polynomial())
    print("Levi summands (highest weight, dimension)",
          [(s.highest_weight,len(s.basis)) for s in P.summands()])
    for v in P.invariants():
        print("Invariant", P.expression(v))
        print("Nonzero product", bool(P.multiply_tensor(v)))
    print()


def section(P):
    H, p, n = P.H, P.prefix, P.dim
    root_count = Counter(P.root_degree(w) for w in P.positive_roots)
    relations, spectrum = P.quadratic_relations(), P.spectrum()
    live = all(H.primitive(b) and H.braided_antipode(b) == -b for b in P.basis)
    if not P.factor.dual:
        live = live and all(H.in_factor(b) for b in P.basis)
    if not live:
        raise ArithmeticError("A degree-one Hopf check failed")
    head = rf"\section{{{factor_title(P)}. ${P.family}_{{{H.rank}}}$, \(D=\{{{','.join(map(str,sorted(P.deleted)))}\}}\)}}"
    lines = [head, rf"Write \(t_{{ij}}={p}_i\otimes {p}_j\). " +
             rf"The calculation gives \(\dim V={n}\) and \(\dim R_2={n*n-len(relations)}\).",
             r"\subsection*{Degree-one generators}",
             r"Each generator is braided primitive, with braided antipode its negative.",
             r"\begin{longtable}{@{}lll@{}}\toprule Generator & Construction & Content \\\midrule"]
    for i,w in enumerate(P.weights):
        parent = P._parents[i]
        if P.factor.dual:
            definition = rf"v^{{{i+1}}}\quad(\text{{dual to primal }}v_{{{i+1}}})"
        elif parent is None:
            d = w.index(1)+1
            definition = seed_tex(P, d)
        else:
            k, j = parent
            definition = (rf"{p}_{{{k+1}}}\triangleleft {P.growth}_{{{j}}}" if P.factor.left_coinvariants
                          else rf"{P.growth}_{{{j}}}\triangleright {p}_{{{k+1}}}")
        lines.append(rf"${p}_{{{i+1}}}$ & ${definition}$ & ${w}$ \\")
    lines += [r"\bottomrule\end{longtable}", "Positive roots by deletion degree " +
              ", ".join(rf"\({k}\mapsto {v}\)" for k,v in sorted(root_count.items()))+".",
              r"\subsection*{Tensor square and multiplication}",
              r"\begin{longtable}{@{}lrr@{}}\toprule Levi highest weight & Dimension & Braiding eigenvalue \\\midrule"]
    M = P.braiding_matrix()
    for s in P.summands(by_eigenvalue=True):
        v = sparse_vector(s.highest,n*n)
        w = sparse_vector(M*s.highest,n*n)
        lam = w.get(min(v), 0) / v[min(v)]
        if not all(w.get(k,0) == lam*a for k,a in v.items()) or set(w) != set(v):
            raise ArithmeticError("Braiding mixed the chosen summands")
        lines.append(rf"${s.highest_weight if len(s.highest_weight)!=1 else s.highest_weight[0]}$ & {len(s.basis)} & ${tex(public_scalar(lam))}$ \\")
    lines += [r"\bottomrule\end{longtable}",
              r"Braiding spectrum, given as pairs of eigenvalues and multiplicities,",
              "\\["+r",\qquad ".join(rf"\bigl({tex(r)},\,{m}\bigr)" for r,m in spectrum.items())+"\\]",
              r"\paragraph{Invariant tensors.} Each displayed vector has first nonzero coefficient one."]
    for j, v in enumerate(P.invariants(), 1):
        lines.append(equations([(rf"H_{{{j}}}",expansion(v,P))]))
        lines.append(r"Its product is " + ("nonzero." if P.multiply_tensor(v) else "zero."))
    lines.append(r"\paragraph{Quadratic relations from the kernel of multiplication.}")
    if relations:
        lines.append(equations([("0",expansion(v,P,True)) for v in relations]))
    else:
        lines.append(r"Multiplication is injective in degree two.")
        if P.prefix == "c":
            lines.append(r"The first relations occur in degree three.")
            entries = []
            for relation in P.homogeneous_relations(3):
                terms = []
                for word, a in sorted(relation.items()):
                    word_tex = "".join(rf"{p}_{{{i}}}" for i in word)
                    c = coefficient(a)
                    negative = (c.numerator().leading_coefficient() < 0 if SAGE else c.numer.LC < 0)
                    sign = "-" if negative else ("+" if terms else "")
                    terms.append(sign + latex_factor(-c if negative else c) + word_tex)
                entries.append(("0", terms))
            lines.append(equations(entries))
    if P.prefix == "h":
        bracket = H.braided_adjoint(P.basis[0],P.basis[1])
        content = {H.weight(w) for w,t in bracket.terms}
        invariant_content = {H.weight(w) for w,t in P.multiply_tensor(P.invariants()[0]).terms}
        lines.append(r"\paragraph{Root content.} The element \(\underline{\rm ad}(h_1)h_2\) has content "
                     + rf"\({next(iter(content))}\). The invariant product has content \({next(iter(invariant_content))}\).")
    lines += [r"\subsection*{Braiding on the ordered basis}",
              equations([(rf"\Psi(t_{{{i+1}{j+1}}})",expansion(M*P.tensor(i+1,j+1),P))
                         for i in range(n) for j in range(n)])]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, action="append", help="Repeat to select several examples")
    parser.add_argument("--factor", action="append", default=[], metavar="NAME",
                        help="Select a named factor, B, C, B' or C'. Repeat or use all.")
    parser.add_argument("--tex", type=Path, help="Write standalone LaTeX, including every braiding column")
    args = parser.parse_args()
    try:
        factors = list(Factor) if "all" in args.factor else [
            Factor.parse(name) for name in (args.factor or ["negative_right"])]
    except ValueError as error:
        parser.error(str(error))
    models = [Parabolic(*CASES[k], factor=f) for k in (args.case or SECTION_CASES) for f in factors]
    for P in models:
        summary(P)
    if args.tex:
        preamble = r"""\documentclass[10pt]{article}
\usepackage[a4paper,hmargin=22mm,vmargin=16mm]{geometry}
\usepackage{amsmath,amssymb,booktabs,longtable}
\setcounter{secnumdepth}{0}
\setlength{\parindent}{0pt}
\setlength{\parskip}{2pt}
\setlength{\LTleft}{0pt}
\setlength{\LTcapwidth}{\textwidth}
\raggedbottom
\setlength{\LTpre}{5pt}
\setlength{\LTpost}{4pt}
\setlength{\emergencystretch}{2em}
\begin{document}
{\LARGE Braided enveloping algebras}\\[4pt]
{\large Degree one, its tensor square and multiplication}\\[6pt]
All calculations use $\mathbb Q(q)$ with indeterminate $q$. The tensor basis is ordered
lexicographically, and matrices act on columns. Embedded bases use iterated native adjoints. Dual bases pair to the identity in degree one.
Write $R$ for the selected factor and $V=R_1$. A Levi highest weight lists Dynkin labels at the retained
nodes in increasing order. Content is recorded in positive simple-root coordinates.
"""
        if len(models) > 6:
            preamble += "\\tableofcontents\\clearpage\n"
        args.tex.write_text(preamble+"\n\\clearpage\n".join(section(P) for P in models)
                            +"\n\\end{document}\n",encoding="utf-8")


if __name__ == "__main__":
    main()
