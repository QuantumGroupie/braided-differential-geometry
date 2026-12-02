# Braided enveloping algebras in SageMath

Construct the negative parabolic coinvariants over the rational function field ℚ(q), generate the degree-one basis from the deleted nodes, and calculate in the algebra or in its Levi modules. The four worked examples follow §§3–5 of *Preliminary notes on NCDG via braided enveloping algebras*. The package needs no GAP session or QuaGroup installation.

## First session

Unzip the project and start Sage in the directory containing this README. Open **sections-3-5.ipynb** with a SageMath kernel for the worked examples. To recompute the four summaries, regenerate all braiding tables as LaTeX, or run the checks, use the following commands in a shell.

```sh
sage -python reproduce.py
sage -python reproduce.py --case D4-2 --tex d4.tex
sage -python -m unittest -v
```

From that directory you can also run `sage -n jupyter` and select the notebook. For import from other projects, run `sage -pip install -e .`. The package uses Sage's native rational functions, matrices and vectors whenever Sage is present. Ordinary Python 3.10+ with SymPy also works, using `python -m pip install -e '.[sympy]'` and `python reproduce.py`. The included calculations and tests were executed with Python 3.12 and SymPy 1.14. A Sage installation was unavailable for an end-to-end run here. Both environments use the same shuffle, Hopf, basis and braiding algorithms.

```python
from braided_parabolics import Parabolic, q
P = Parabolic("D", 4, deleted=[2])
h1, h2, h3, h4, h5, h6, h7, h8 = P.basis
Psi = P.braiding_matrix()
print(P.expression(Psi * P.tensor(8, 1)))
H, = P.invariants()
print(P.expression(H))
mH = P.multiply_tensor(H)
assert mH != 0
```

Use one-based indices for Dynkin nodes and for `P.tensor(i,j)`. Python tuples and matrix entries use zero-based indices. Matrix columns are images, tensor order is lexicographic with the right index varying fastest, and actions use the ordinary coproduct. The named bases use ordinary iterated lowering, including both steps of the length-two string in C₂. In the tensor-square decomposition, generated highest vectors have first nonzero coefficient one. Descendants retain their lowering factors. Individual eigenvectors may differ from those in the notes by scaling or by a change of basis within a repeated eigenspace.

## Results from the four examples

| Section | Type, deletion | dim B₁ | Braiding eigenvalues (multiplicity) | dim ker m | dim B₂ |
|---|---|---:|---|---:|---:|
| 3, D = {2} | C₂, {2} | 3 | q⁻⁴ (5), −1 (3), q² (1) | 3 | 6 |
| 3, D = {1} | C₂, {1} | 2 | q⁻² (3), −q² (1) | 0 | 4 |
| 4 | A₃, {2} | 4 | q⁻² (9), −1 (6), q² (1) | 6 | 10 |
| 5 | D₄, {2} | 8 | q⁻² (27), −1 (27), q² (9), −q⁴ (1) | 27 | 37 |

Here m maps B₁ ⊗ B₁ onto B₂. Its independently calculated kernel agrees with ker(id + Ψ) in every case. For braided primitive generators, the component of the coproduct of a quadratic product in bidegree (1,1) is id + Ψ. In these generic Nichols algebras this gives the quadratic relation space. The absence of eigenvalue +1 in the draft does not imply that this space vanishes. For instance, in C₂ with D = {2}, b₁b₂ − q²b₂b₁ vanishes by direct multiplication. In the other C₂ case the first relations are the two cubics printed in the generated tables.

For D₄ the simultaneous invariant H has coefficients **(1, −q, −q, −q, q², q², q², −q³)** on hᵢ ⊗ h₉₋ᵢ in increasing order of i. The braiding acts on this line by −q⁴. Its product is nonzero and has positive root content (1,2,1,1). The other candidate called h₉ in the notes, the braided adjoint of h₁ on h₂, is nonzero of content (1,2,0,0). The eight simple tensor-square summands have dimensions 27, 9, 9, 9, 3, 3, 3, 1. The three 9-dimensional summands span the kernel of multiplication.

## Calculation interface

| Calculation | Python / Sage |
|---|---|
| Root contents and positive roots | `P.weights`, `P.positive_roots`, `P.root_degree(w)`, `P.labels(w)` |
| Simple generators of the negative Borel | `A = P.H`, `A.F(j)`, `A.K(j, -1)`, `A.x(j)` for FⱼKⱼ |
| Element arithmetic and q-commutators | `a*b`, `a**2`, `qcomm(a,b,q)` after importing `qcomm` |
| Hopf structure, degree-zero projection | `A.coproduct(a)`, `A.antipode(a)`, `A.project(a)` |
| Project either coproduct factor | `A.projected_delta(a, 0)` or `A.projected_delta(a, 1)` |
| Old IsInB, idSp, Laction, Raction | `A.in_B(b)`, `A.coinvariant_projection(a)`, `A.adjoint(h,b)`, `A.right_adjoint(b,h)` |
| Old Dbar, Sbar, Braiding, BrAd | `A.braided_coproduct(b)`, `A.braided_antipode(b)`, `A.braiding(b,c)`, `A.braided_adjoint(b,c)` |
| Levi action on products and generators | `A.levi_action("E", j, b)` with E, F, K or Kinv |
| Levi matrices on B₁ or its tensor square | `P.action("F", j)`, `P.action("F", j, square=True)` |
| Braiding on B₁ ⊗ B₁ | `P.braiding_matrix()`, `P.eigenspaces()`, `P.spectrum()`, `P.minimal_polynomial()` |
| Highest vectors and lowering descendants | `P.summands()`, `P.invariants()` |
| Action in a chosen ordered submodule basis | `P.action_in_basis("E", j, vectors)` |
| Multiply a tensor or see all product columns | `P.multiply_tensor(v)`, `rows, M = P.multiplication_matrix()` |
| Read tensor coordinates as a formula | `P.expression(v)`, `P.expression(v, product=True)` |
| Relations in degree 2 or any given degree | `P.quadratic_relations()`, `P.homogeneous_relations(3)` |

Elements support exact equality. Ambient tensor maps return sparse dictionaries keyed by two ambient monomials. Use `A.tensor(a,b)` to build a comparison tensor and `A.product_map(t)` to multiply the factors. Each ambient monomial is a pair (shuffle word, torus exponent tuple). The empty word and the zero torus exponent represent the unit. A string of simple labels in square brackets in element output is a **shuffle coordinate**. Products of the shifted generators expand into linear combinations of these coordinates. The multiplication matrix includes its row keys so its entries can be interpreted without reconstructing an ordering.

## Conventions and algorithms

The form is the symmetric integer matrix G with Gᵢᵢ = 2dᵢ and qᵢ = q to the power dᵢ. In C₂ the squared root lengths are 2 and 4, and the off-diagonal entry is −2. This fixes the short and long nodes independently of the row/column convention used to print a Cartan matrix. D₄ has central node 2. Root contents are nonnegative tuples for the negative weights. Levi Dynkin labels include their sign.

* The quantum shuffle embedding sends xᵢ = FᵢKᵢ to the one-letter word i. Each time a right-hand letter j crosses a left-hand letter i, the coefficient acquires q to the power −Gᵢⱼ. Torus monomials stand on the right. The bosonized coproduct cuts a word into u followed by v, placing K of the weight of v in the left tensor factor. In particular ΔFᵢ = Fᵢ ⊗ Kᵢ⁻¹ + 1 ⊗ Fᵢ.
* The degree-zero projection kills words containing a deleted letter. The ambient coproduct, antipode and this projection give the coinvariant projection, braided coproduct, antipode and left Yetter–Drinfeld braiding. Levi raising on coinvariants is the leading-letter skew derivative with coefficient −1/(qⱼ − qⱼ⁻¹). The right-letter derivative vanishes because nonempty coinvariant words end at a deleted node.
* Basis generation starts at each shifted deleted generator F𝑑K𝑑 and applies the retained Fⱼ breadth first. Paths reaching the same root are checked for proportionality. Computing within the quantum shuffle embedding accounts for the quantum Serre relations during algebra operations.
* The matrix algorithm starts with the torus coaction of each deleted simple. It extends the braiding by commutation with ΔFⱼ. This avoids expanding large shuffle products for every matrix entry. The regression suite computes every column a second time from the projected ambient coproduct. A further test checks the braid equation on every basis triple.
* Exact elimination takes place in blocks of equal root content. Stacked raising maps give highest vectors. Adding all lowering maps and restricting to zero Levi weight gives simultaneous invariants. Braiding eigenvalues are found from factored block characteristic polynomials. Multiplication kernels come directly from shuffle coefficients of actual products. Higher homogeneous kernels include all consequences of lower-degree relations.

The constructor accepts finite simple types A–G and any subset of nodes in standard Bourbaki numbering. The four tabled examples and selected additional type-A deletions have regression coverage. Shuffles and higher tensor powers grow quickly with root height and degree. Braiding eigenspaces are computed over ℚ(q) when the characteristic polynomial splits there. The scope is the negative Borel and its parabolic coinvariants, with positive Levi generators acting on B. The old draft's unfinished dual-positive construction, root-of-unity specialization and automatic cluster mutation lie outside this implementation.

## Comparison with the two papers

The algebra and its braiding follow the split-projection description of the negative parabolic and its adjoint-generated degree one. The test suite reproduces the end-node A₃ example, including its q-commuting generators and all nine Hecke braiding values. [Braided enveloping algebras associated to quantum parabolic subalgebras](https://arxiv.org/abs/0706.0455)

The test `test_cluster_paper_convention` constructs the six A₄ generators from §3.2 of the cluster paper and verifies its listed row, column and cross commutations. It also records a convention discrepancy worth checking against the published expanded μ₂ equation. Substitution of those generators into the literal display gives **left side minus right side = (1 − q²) g₁₃ g₁₁ g₂₂**, which is nonzero. This follows already from the same-row commutations. The test gives the vanishing minor identity with row-ordered minors g₁ᵢg₂ⱼ − q g₁ⱼg₂ᵢ, so both conventions can be compared directly. [Examples of quantum cluster algebras associated to partial flag varieties](https://arxiv.org/abs/0907.4922)

For the quantum shuffle realization underlying the arithmetic, see the introduction and §2 of [Leclerc, *Dual canonical bases, quantum shuffles and q-characters*](https://arxiv.org/abs/math/0209133).
