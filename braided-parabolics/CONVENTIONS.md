# The torus in U_q: what "K_i" means in each source

Written to settle one question before adding the positive factors C and C_lambda:
does the `K` of the code, the `K` of Grabowski's paper, and the `H` of
`parabolic-braidings.tex` denote the same element?

**Answer: no single symbol agrees, but there is no mathematical conflict.**

* the note's `H_d` = QuaGroup's `K_d` = the code's `K(d)`;
* the paper's bare `K_d` is a *finer* generator (coroot-indexed) that appears in
  neither implementation and cannot be expressed in the code's lattice when
  `c_d > 1`.

So the note is correct as written, and the code is correct as written; only the
name `K` has been recycled. The rest of this file is the evidence.

## 1. Side by side

Notation: `(,)` is the symmetric invariant form, `c_i = (a_i,a_i)/2`,
`C_ij = 2(a_i,a_j)/(a_i,a_i)` (Bourbaki's Cartan matrix), `q_i = q^{c_i}`.

| | Grabowski, arXiv:0706.0455 (Def. 3.1) | QuaGroup 1.8.4 | braided-parabolics | parabolic-braidings.tex |
|---|---|---|---|---|
| torus generators | `K_mu`, `mu` in `Z = Z[i_1(I)]`, the **coroot** lattice | `K_i`, one per node | `K(i)` = exponent vector `e_i` in alpha-coordinates | `H_i = K_i^{c_i}` |
| what `K_i` acts by on `E_j` | `q^{C_ij}` | `q^{(a_i,a_j)}` (measured) | `q^{(a_i,a_j)}` (measured) | — |
| what `K_i` acts by on `F_j` | `q^{-C_ij}` | `q^{-(a_i,a_j)}` (measured) | `q^{-(a_i,a_j)}` (measured) | — |
| so the element named `K_i` is | `K_{a_i^vee}` (coroot) | `K_{c_i a_i^vee}` | `K_{c_i a_i^vee}` | `K_{c_i a_i^vee}` |
| coproduct on `E_i` | `E_i(x)1 + H_i (x) E_i` | `E_i(x)1 + K_i(x)E_i` | `e_i(x)1 + K_i(x)e_i` | `e_d(x)1 + H_d(x)e_d` |
| coproduct on `F_i` | `F_i(x)H_i^{-1} + 1(x)F_i` | `F_i(x)K_i^{-1} + 1(x)F_i` | `x_i(x)1 + K_i(x)x_i`, `x_i = F_iK_i` | `b_d(x)1 + H_d(x)b_d`, `b_d = F_dH_d` |
| `q_i` | `q^{c_i}` | `q^{B[i][i]/2}` = `q^{c_i}` | implicit in `gram` | `q^{c_i}` |
| Cartan matrix stored | `C_ij = <i_1(i),i_2(j)>` | `CartanMatrix(R)` = `C^T` | none; `gram` = `c_i C_ij` | — |
| symmetric form | `(,)` on `Z[I]` | `BilinearFormMatNF(R)` = `(a_i,a_j)` | `cartan_form()` = `(a_i,a_j)` | — |

The two implementations agree with each other and with the paper's `H`-notation
in every column. The only real transfer risk is the Cartan matrix: QuaGroup's
`CartanMatrix` is the **transpose** of Bourbaki's, but neither the code nor the
paper ever uses a Cartan matrix — both use the symmetric form — so the
transposition is inert. It matters only if you call QuaGroup and the code in the
same computation, which is why the project's cross-checks call QuaGroup only to
count dimensions.

## 2. What was measured, not read

GAP (`/opt/math/bin/gap`, SizeScreen([200,24]) first):

```gap
R:= RootSystem("C",2);;  U:= QuantizedUEA(R);;  G:= GeneratorsOfAlgebra(U);;
CartanMatrix(R);            # [ [ 2, -1 ], [ -2, 2 ] ]
BilinearFormMatNF(R);       # [ [ 2, -2 ], [ -2, 4 ] ]
D:= ComultiplicationMap(U,2);;
Image(D, G[9]);             # E1(x)1 + K1(x)E1
K1*G[1] = (q^-2)*G[1]*K1;   # F at convex position 1 = alpha_1
K1*G[2] = (q^-2)*G[2]*K1;   # convex position 2 = 2a_1+a_2
K2*G[1] = (q^2)*G[1]*K2;
K2*G[2] = G[2]*K2;
```

The last four lines pin the torus action to `q^{(a_i,a_j)}`: with
`(a_1,a_1)=2`, `(a_2,a_2)=4`, `(a_1,a_2)=-2` one gets `(a_1,2a_1+a_2)=2`,
`(a_2,a_1)=-2`, `(a_2,2a_1+a_2)=0` — exactly the exponents printed. Note that
`GeneratorsOfAlgebra` orders the root vectors by **convex order**, so `G[2]` is
the vector of `2a_1+a_2`, not of `a_2`; misreading this is what makes the
measured exponents look arbitrary.

Python:

```python
Borel("C",2,[2]).gram        # ((2,-2),(-2,4))  == BilinearFormMatNF
K(1)*x(1) -> q^-2 x(1)K(1);  K(1)*x(2) -> q^2 x(2)K(1)
K(2)*x(1) -> q^2 x(1)K(2);   K(2)*x(2) -> q^-4 x(2)K(2)
coproduct(x(1)) = K_1 (x) x_1 + x_1 (x) 1
antipode(F(1)) = -x_1 = -F_1 K_1        # paper: S F_i = -F_i H_i
antipode(x(1)) = -q^2 F_1               # paper: S(F_iH_i) = -q^{2c_i}F_i
```

`cartan_form` equals `BilinearFormMatNF` exactly in A3, B2, C2, D4, F4, G2 (all
six checked). So the algebra the shuffle model builds is the paper's
`U_q^{<=0}` with the torus normalised as `H`, not as the paper's `K`.

## 3. Consequence for the new factors

With `H_d` = the code's `K(d)` = one unit of torus, the degree-one seeds of the
three factors are:

| factor | seed | code representative | torus exponent |
|---|---|---|---|
| `B` | `b_d = F_d H_d` | `x(d)` | `0` |
| `C` | `e_d = E_d` | `x(d)` on the positive side | `0` |
| `C_lambda` (was `Z`) | `z_d = H_d^{-1} E_d` | `x(d) * K(d,-1)` | `-e_d`, i.e. **one** unit |

The trap: written in the paper's own symbols `z_d = K_d^{-c_d}E_d`, which
suggests the exponent `-c_d` — two units at the long node of `C_2`. That is
wrong in the code's coordinates, because the code's `K_d` *already is*
`H_d = K_d^{c_d}`. Verified for `C_2`, `D={2}`:

```
z_d = [2]K^(0,-1)        Delta z_d = 1 (x) z_d + z_d (x) K^(0,-1)
lambda(z_d) = 1 (x) z_d          (left coinvariant, as required)
Delta e_d = e_d (x) 1 + K^(0,1) (x) e_d     ( = E_d(x)1 + H_d(x)E_d )
rho(e_d) = e_d (x) 1             (right coinvariant, as required)
```

Both coactions come out as the note says they should, with the one-unit
exponent. Using `-c_d e_d` would break both.

## 4. What is not verified here

The literature rows (Lusztig, Introd. to Quantum Groups 3.1.1-3.1.2; Jantzen
4.1-4.2; Klimyk-Schmuedgen ch. 3) are not in this table: none of the three books
is on this machine, and a convention stated from memory is exactly what this
file exists to avoid. The paper itself says its definition "is close to that of
Lusztig", with `K_mu` indexed by `Y` there rather than by `Z`, and that it
"resembles Jantzen". Those two rows should be filled from the printed texts
before the paper's prose is changed.
