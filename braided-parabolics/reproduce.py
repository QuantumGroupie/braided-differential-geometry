"""Recompute the examples, and optionally write the standalone LaTeX tables."""
import argparse
from collections import Counter
from pathlib import Path
from fractions import Fraction

from braided_parabolics import Parabolic, SAGE, q
from braided_parabolics.exact import public_scalar, sparse_vector

CASES = {"C2-2": ("C",2,2), "C2-1": ("C",2,1), "A3-2": ("A",3,2), "D4-2": ("D",4,2)}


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
    print(f"{P.family}{P.H.rank}  D={sorted(P.deleted)}  J={list(P.levi)}")
    print(f"dim B1 = {P.dim}; dim B2 = {P.dim**2-len(P.quadratic_relations())}")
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
    live = all(H.primitive(b) and H.in_B(b) and H.braided_antipode(b) == -b for b in P.basis)
    if not live:
        raise ArithmeticError("A degree-one Hopf check failed")
    head = rf"\section*{{${P.family}_{{{H.rank}}}$, \(D=\{{{','.join(map(str,sorted(P.deleted)))}\}}\)}}"
    lines = [head, rf"Write \(t_{{ij}}={p}_i\otimes {p}_j\). " +
             rf"The calculation gives \(\dim B_1={n}\) and \(\dim B_2={n*n-len(relations)}\).",
             r"\subsection*{Degree-one generators}",
             r"Each generator is coinvariant and braided primitive, with braided antipode its negative.",
             r"\begin{longtable}{@{}lll@{}}\toprule Generator & Construction & Content \\\midrule"]
    for i,w in enumerate(P.weights):
        parent = P._parents[i]
        if parent is None:
            d = w.index(1)+1
            definition = rf"F_{d}K_{d}"
        else:
            k, j = parent
            definition = rf"\operatorname{{ad}}(F_{j}){p}_{{{k+1}}}"
        lines.append(rf"${p}_{{{i+1}}}$ & ${definition}$ & ${w}$ \\")
    lines += [r"\bottomrule\end{longtable}", "Positive roots by deletion degree " +
              ", ".join(rf"\({k}\mapsto {v}\)" for k,v in sorted(root_count.items()))+".",
              r"\subsection*{Tensor square and multiplication}",
              r"\begin{longtable}{@{}lrr@{}}\toprule Levi highest weight & Dimension & Braiding eigenvalue \\\midrule"]
    M = P.braiding_matrix()
    for s in P.summands():
        v = sparse_vector(s.highest,n*n)
        w = sparse_vector(M*s.highest,n*n)
        lam = w[min(v)] / v[min(v)]
        if not all(w.get(k,0) == lam*a for k,a in v.items()) or set(w) != set(v):
            raise ArithmeticError("Braiding mixed the chosen summands")
        lines.append(rf"${s.highest_weight if len(s.highest_weight)>1 else s.highest_weight[0]}$ & {len(s.basis)} & ${tex(public_scalar(lam))}$ \\")
    lines += [r"\bottomrule\end{longtable}",
              r"Braiding spectrum, given as pairs of eigenvalues and multiplicities,",
              "\\["+r",\qquad ".join(rf"\bigl({tex(r)},\,{m}\bigr)" for r,m in spectrum.items())+"\\]",
              r"\paragraph{Invariant line.} With its first nonzero tensor coefficient equal to one,"]
    for v in P.invariants():
        lines.append(equations([("H",expansion(v,P))]))
        lines.append(r"The product \(m(H)\) is " + ("nonzero." if P.multiply_tensor(v) else "zero."))
    lines.append(r"\paragraph{Quadratic relations from the kernel of multiplication.}")
    if relations:
        lines.append(equations([("0",expansion(v,P,True)) for v in relations]))
    else:
        lines.append(r"Multiplication is injective in degree two.")
        if P.prefix == "c":
            lines += [r"The first relations occur in degree three. With \(a=c_1\) and \(b=c_2\),",
                      r"\[a^2b-(1+q^2)aba+q^2ba^2=0,\qquad ab^2-(1+q^2)bab+q^2b^2a=0.\]"]
            # Verify the displayed coefficients before export.
            cubics = P.homogeneous_relations(3)
            expected = [{(1,1,2):1,(1,2,1):-1-q**2,(2,1,1):q**2},
                        {(1,2,2):1,(2,1,2):-1-q**2,(2,2,1):q**2}]
            if cubics != tuple(expected):
                raise ArithmeticError("Cubic normalization mismatch")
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
    parser.add_argument("--tex", type=Path, help="Write standalone LaTeX, including every braiding column")
    args = parser.parse_args()
    models = [Parabolic(f,n,[d]) for f,n,d in [CASES[k] for k in (args.case or CASES)]]
    for P in models:
        summary(P)
    if args.tex:
        preamble = r"""\documentclass[10pt]{article}
\usepackage[a4paper,hmargin=22mm,vmargin=16mm]{geometry}
\usepackage{amsmath,amssymb,booktabs,longtable}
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
{\large Calculations for sections 3--5}\\[6pt]
All calculations use $\mathbb Q(q)$ with indeterminate $q$. The tensor basis is ordered
lexicographically, and matrices act on columns. The coefficients of $F_i$ in a lowering
chain use ordinary powers. A Levi highest weight lists Dynkin labels at the retained
nodes in increasing order. Content is recorded in positive simple-root coordinates.
"""
        args.tex.write_text(preamble+"\n\\clearpage\n".join(section(P) for P in models)
                            +"\n\\end{document}\n",encoding="utf-8")


if __name__ == "__main__":
    main()
