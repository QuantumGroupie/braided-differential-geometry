# Quantum parabolic coinvariants and their graded duals

Compute the four embedded braided factors of a finite-type quantum parabolic over ℚ(q), and the categorical graded duals of the two right-coinvariant factors. **parabolic-factors.pdf** gives the comparison maps and the precise isomorphism results. **all-factors-tables.pdf** contains generators, eigensummands, invariant tensors, relations and every braiding column for six deletions in all six realisations. The LaTeX sources and a worked Sage notebook are included.

| `factor` selector | Earlier name | Degree-one seed or basis | Native module |
|---|---|---|---|
| `negative_right` (default) | `B` | F_d H_d | left over the negative degree-zero Borel |
| `positive_right` | `C` | E_d | left over the positive degree-zero Borel |
| `positive_left` | `(B')^op` | H_d⁻¹ E_d | right over the positive degree-zero Borel |
| `negative_left` | `(C')^op` | F_d | right over the negative degree-zero Borel |
| `negative_right_dual` | `B'` | basis pairing to the identity with the chosen basis of B₁ | contragredient left |
| `positive_right_dual` | `C'` | basis pairing to the identity with the chosen basis of C₁ | contragredient left |

The first word of an embedded selector names the Borel. The second word names the **leg of coinvariance**. Right coinvariants have left action and left coaction. Left coinvariants have right action and right coaction. For a dual, the sign names its primal Borel. The entries in the earlier-name column also work as constructor arguments. The torus generator `A.K(i)` is the paper's H_i, with conjugation exponent given by the symmetrised Cartan form.

## First session

Unzip the project and start Sage in the directory containing this README. Open **sections-3-5.ipynb** with a SageMath kernel for the worked examples. To recompute the four summaries, regenerate all braiding tables as LaTeX, or run the checks, use the following commands in a shell.

```sh
sage -python reproduce.py
sage -python reproduce.py --case D4-2 --factor "B'" --tex dual-d4.tex
sage -python reproduce.py --case A4-1-4 --case C3-1 --factor all --tex contact.tex
sage -python -m unittest -v
```

From that directory you can also run `sage -n jupyter` and select the notebook. For import from other projects, run `sage -pip install -e .`. The package uses Sage's native rational functions, matrices and vectors whenever Sage is present. Ordinary Python 3.10+ with SymPy also works, using `python -m pip install -e '.[sympy]'` and `python reproduce.py`. The calculations, reports, notebook code and tests were executed with Python and SymPy 1.14. Native Sage execution still needs verification. Both environments use the same shuffle, Hopf, basis and braiding algorithms.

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

Use one-based indices for Dynkin nodes and for `P.tensor(i,j)`. Python tuples and matrix entries use zero-based indices. Matrix columns are images, tensor order is lexicographic with the right index varying fastest, and actions use the ordinary coproduct. Embedded bases use unrescaled iterated native adjoints, F for the negative Borel and E for the positive Borel. The dual basis is normalised by evaluation. For right modules, the column matrices compose in reverse order for multiplication in the acting algebra. Highest vectors there are killed by right F at every retained node. In the tensor-square decomposition, generated highest vectors have first nonzero coefficient one. Descendants retain their lowering factors. Individual eigenvectors may differ from those in the notes by scaling or by a change of basis within a repeated eigenspace.

## Comparing factors in Sage

```python
from braided_parabolics import Factor, Parabolic, q

for factor in Factor:
    R = Parabolic("A", 4, [1, 4], factor)
    print(factor.value, R.spectrum(), len(R.quadratic_relations()))
    for summand in R.summands(by_eigenvalue=True):
        print(summand.highest_weight, len(summand.basis), R.expression(summand.highest))

C = Parabolic("A", 3, [3], factor="positive_right")
x, y, z = C.basis
assert C.H.in_factor(y)
print(C.expression(C.braiding_matrix() * C.tensor(2, 1)))

D = Parabolic("C", 2, [2], factor="negative_right_dual")
f, g, h = D.basis
a, b, c = D.primal.basis
assert D.H.evaluate(f, a) == 1
assert D.H.evaluate(f*g, a*b) == D.H.evaluate_word(f*g, (1, 2))
U = D.primal.braided_basis_map(D, [3, 2, 1], [q**2, 1, 1])
```

Use `D.primal` when constructing an argument of `evaluate`. This associates elements with the exact basis that defines the functionals. For a general proposed map, `R.braided_basis_map(T, images, scalars)` returns the one-particle matrix after checking every tensor column. The images are one-based and a missing scalar list means all ones. The test certifies a braided vector space map. The Nichols property extends it to a graded braided Hopf map. Equivariance for an identified acting Levi is a separate condition.

## Results for the negative right coinvariants

The displayed spectra also apply to the negative left coinvariants and B′. Reciprocate each eigenvalue for the positive right and left coinvariants and C′. Eigenspace and homogeneous dimensions agree across the six selectors.

| Section | Type, deletion | dim B₁ | Braiding eigenvalues (multiplicity) | dim ker m | dim B₂ |
|---|---|---:|---|---:|---:|
| 3, D = {2} | C₂, {2} | 3 | q⁻⁴ (5), −1 (3), q² (1) | 3 | 6 |
| 3, D = {1} | C₂, {1} | 2 | q⁻² (3), −q² (1) | 0 | 4 |
| 4 | A₃, {2} | 4 | q⁻² (9), −1 (6), q² (1) | 6 | 10 |
| 5 | D₄, {2} | 8 | q⁻² (27), −1 (27), q² (9), −q⁴ (1) | 27 | 37 |
| Contact | A₄, {1,4} | 6 | q⁻² (12), −1 (14), +1 (8), ±q³ (1 each) | 14 | 22 |
| Contact | C₃, {1} | 4 | q⁻² (10), −1 (5), −q⁴ (1) | 5 | 11 |

Here m maps B₁ ⊗ B₁ onto B₂. Its independently calculated kernel agrees with ker(id + Ψ) in every case. For braided primitive generators, the component of the coproduct of a quadratic product in bidegree (1,1) is id + Ψ. In these generic Nichols algebras this gives the quadratic relation space. The absence of eigenvalue +1 in the draft does not imply that this space vanishes. For instance, in C₂ with D = {2}, b₁b₂ − q²b₂b₁ vanishes by direct multiplication. In the other C₂ case the first relations are the two cubics printed in the generated tables.

For D₄ the simultaneous invariant H has coefficients **(1, −q, −q, −q, q², q², q², −q³)** on hᵢ ⊗ h₉₋ᵢ in increasing order of i. The braiding acts on this line by −q⁴. Its product is nonzero and has positive root content (1,2,1,1). The other candidate called h₉ in the notes, the braided adjoint of h₁ on h₂, is nonzero of content (1,2,0,0). The eight simple tensor-square summands have dimensions 27, 9, 9, 9, 3, 3, 3, 1. The three 9-dimensional summands span the kernel of multiplication.

## Calculation interface

All six models implement the degree-one and tensor-square APIs, algebra arithmetic, braided coproduct, braided antipode, braided adjoint, coaction and Levi action. For an embedded factor, `P.H` gives its ambient Borel and its projection. For a graded dual it gives the braided shuffle algebra on the pairing-dual alphabet. Use `P.primal.H` for that model's paired ambient Borel.

| Calculation | Python / Sage |
|---|---|
| Root contents and positive roots | `P.weights`, `P.positive_roots`, `P.root_degree(w)`, `P.labels(w)` |
| Embedded seed and ambient generators | `A = P.H`, `A.seed(d)`, `A.F(j)` (negative), `A.E(j)` (positive), `A.K(j, -1)` |
| Element arithmetic and q-commutators | `a*b`, `a**2`, `qcomm(a,b,q)` after importing `qcomm` |
| Hopf structure, degree-zero projection | `A.coproduct(a)`, `A.antipode(a)`, `A.project(a)` |
| Project either coproduct factor | `A.projected_delta(a, 0)` or `A.projected_delta(a, 1)` |
| Old IsInB, idSp, Laction, Raction | `A.in_B(b)`, `A.coinvariant_projection(a)`, `A.adjoint(h,b)`, `A.right_adjoint(b,h)` |
| Old Dbar, Sbar, Braiding, BrAd | `A.braided_coproduct(b)`, `A.braided_antipode(b)`, `A.braiding(b,c)`, `A.braided_adjoint(b,c)` |
| Comparison maps on embedded elements | `R.transport(x, target, via)` with `"S"`, `"omega"`, `"S_omega"` or the semilinear `"invert_q"`. The target must have the side and sign specified in the comparison note. |
| Native coaction and right adjoint | `A.coaction(b)`, `A.right_hopf_adjoint(z,h)` on an ambient Borel. The historical `right_adjoint` is GAP’s action by ad(S(h)). |
| Levi action on products and generators | `A.levi_action("E", j, b)` with E, F, K or Kinv |
| Levi matrices on degree one or its tensor square | `P.action("F", j)`, `P.action("F", j, square=True)` |
| Braiding on the degree-one tensor square | `P.braiding_matrix()`, `P.eigenspaces()`, `P.spectrum()`, `P.minimal_polynomial()` |
| Simple summands, eigensummands, semisimple Levi invariants | `P.summands()`, `P.summands(by_eigenvalue=True)`, `P.invariants()` |
| Action in a chosen ordered submodule basis | `P.action_in_basis("E", j, vectors)` |
| Multiply a tensor or see all product columns | `P.multiply_tensor(v)`, `rows, M = P.multiplication_matrix()` |
| Read tensor coordinates as a formula | `P.expression(v)`, `P.expression(v, product=True)` |
| Relations in degree 2 or any given degree | `P.quadratic_relations()`, `P.homogeneous_relations(3)` |

Elements support exact equality. In a dual algebra the word alphabet indexes the degree-one **basis**. The torus tuple in each dual key is zero. Dual coaction outputs have a primal Borel key on the first leg and a dual word key on the second. Ambient Borel tensor maps return sparse dictionaries keyed by two ambient monomials. Use `A.tensor(a,b)` to build a comparison tensor and `A.product_map(t)` to multiply the factors. Each ambient monomial is a pair (shuffle word, torus exponent tuple). The empty word and the zero torus exponent represent the unit. A string of simple labels in square brackets in element output is a **shuffle coordinate**. Products of the shifted generators expand into linear combinations of these coordinates. The multiplication matrix includes its row keys so its entries can be interpreted without reconstructing an ordering.

## Conventions and algorithms

The form is the symmetric integer matrix G with Gᵢᵢ = 2dᵢ and qᵢ = q to the power dᵢ. In C₂ the squared root lengths are 2 and 4, and the off-diagonal entry is −2. This fixes the short and long nodes independently of the row/column convention used to print a Cartan matrix. D₄ has central node 2. Root contents are nonnegative tuples in all models. Levi Dynkin labels include their sign.

* In the original negative right model the quantum shuffle embedding sends xᵢ = FᵢKᵢ to the one-letter word i. Each time a right-hand letter j crosses a left-hand letter i, the coefficient acquires q to the power −Gᵢⱼ. Torus monomials stand on the right. The bosonized coproduct cuts a word into u followed by v, placing K of the weight of v in the left tensor factor. In particular ΔFᵢ = Fᵢ ⊗ Kᵢ⁻¹ + 1 ⊗ Fᵢ.
* The degree-zero projection kills words containing a deleted letter. The ambient coproduct, antipode and this projection give the coinvariant projection, braided coproduct, antipode and left Yetter–Drinfeld braiding. Levi raising on coinvariants is the leading-letter skew derivative with coefficient −1/(qⱼ − qⱼ⁻¹). The right-letter derivative vanishes because nonempty right-coinvariant words end at a deleted node. In the positive model the shuffle and torus exponents change sign. Its retained E action uses the actual ambient adjoint. The complementary F derivative on [iw] has coefficient q raised to −(i, wt(w)), divided by q_i−q_i⁻¹.
* Embedded bases start from the seed in the selector table and apply retained generators breadth first. Paths reaching the same root are checked for proportionality. Computing within the quantum shuffle embedding accounts for the quantum Serre relations during algebra operations.
* The matrix algorithm starts with the torus coaction of each deleted simple. It extends the braiding by commutation with ΔFⱼ or ΔEⱼ in the appropriate slot. This avoids expanding large shuffle products for every matrix entry. The regression suite computes every column a second time from the projected ambient coproduct. A further test checks the braid equation on every basis triple.
* Left coinvariants use the right Hopf adjoint and the opposite projected leg. Categorical duals use P Mᵀ P on two letters, braided shuffle multiplication and deconcatenation. Their higher products evaluate on the reversed sequence of primal basis generators. The tests compare dual products with the primal braided coproduct and reconstruct the dual crossing from its coaction.
* Exact elimination takes place in blocks of equal root content. Stacked raising maps give highest vectors. Adding all lowering maps and restricting to zero Levi weight gives simultaneous invariants. Braiding eigenvalues are found from factored block characteristic polynomials. Multiplication kernels come directly from shuffle coefficients of actual products. Higher homogeneous kernels include all consequences of lower-degree relations.

The constructor accepts finite simple types A–G and any subset of nodes in standard Bourbaki numbering. The six tabled examples and selected additional type-A deletions have regression coverage. Shuffles and higher tensor powers grow quickly with root height and degree. Braiding eigenspaces are computed over ℚ(q) when the characteristic polynomial splits there. Coefficients live in the generic field ℚ(q). Root-of-unity specialisation requires separate methods.

## Comparison with the two papers

The algebra and its braiding follow the split-projection description of the negative parabolic and its adjoint-generated degree one. The test suite reproduces the end-node A₃ example, including its q-commuting generators and all nine Hecke braiding values. [Braided enveloping algebras associated to quantum parabolic subalgebras](https://arxiv.org/abs/0706.0455)

The test `test_cluster_paper_convention` constructs the six A₄ generators from §3.2 of the cluster paper and verifies its listed row, column and cross commutations. It also records a convention discrepancy worth checking against the published expanded μ₂ equation. Substitution of those generators into the literal display gives **left side minus right side = (1 − q²) g₁₃ g₁₁ g₂₂**, which is nonzero. This follows already from the same-row commutations. The test gives the vanishing minor identity with row-ordered minors g₁ᵢg₂ⱼ − q g₁ⱼg₂ᵢ, so both conventions can be compared directly. [Examples of quantum cluster algebras associated to partial flag varieties](https://arxiv.org/abs/0907.4922)

For the quantum shuffle realization underlying the arithmetic, see the introduction and §2 of [Leclerc, *Dual canonical bases, quantum shuffles and q-characters*](https://arxiv.org/abs/math/0209133).
