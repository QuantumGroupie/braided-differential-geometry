# The torus in U_q: what "K_i" means in each source

Written to settle one question before adding the positive factors C and C_lambda:
does the `K` of the code, the `K` of Grabowski's paper, and the `H` of
`parabolic-braidings.tex` denote the same element?

**Answer: no single symbol agrees, but there is no mathematical conflict.**

* the note's `H_d` = Lusztig's `\tilde K_d` = QuaGroup's `K_d` = the code's `K(d)`;
* the paper's bare `K_d` (= Lusztig's bare `K_d`) is a *finer* generator
  (coroot-indexed) that appears in neither implementation and cannot be
  expressed in the code's lattice when `c_d > 1`.

So the note is correct as written, the code is correct as written, and the
paper follows Lusztig verbatim; only the name `K` has been recycled. The rest
of this file is the evidence.

## 1. Side by side

Notation: `(,)` is the symmetric invariant form, `c_i = (a_i,a_i)/2`,
`C_ij = 2(a_i,a_j)/(a_i,a_i)` (Bourbaki's Cartan matrix), `q_i = q^{c_i}`.

| | Grabowski, arXiv:0706.0455 (Def. 3.1) | Lusztig, *Introd. to Quantum Groups*, ch. 3 | QuaGroup 1.8.4 | braided-parabolics | parabolic-braidings.tex |
|---|---|---|---|---|---|
| torus generators | `K_mu`, `mu` in `Z = Z[i_1(I)]`, the **coroot** lattice | `K_mu`, `mu` in `Y` (coroot lattice); bare `K_i = K_{i_1(i)}` | `K_i`, one per node | `K(i)` = exponent vector `e_i` in alpha-coordinates | `H_i = K_i^{c_i}` |
| the element used in the relations | `H_i := K_i^{c_i}` | `\tilde K_i := K_{(i.i/2)i}` (3.1) | `K_i` | `K(i)` | `H_i` |
| `K_i` acts on `E_j` | `q^{C_ij}` | `\tilde K_i`: `v^{(i,j)}`; bare `K_i`: `v^{C_ij}` | `q^{(a_i,a_j)}` *(measured)* | `q^{(a_i,a_j)}` *(measured)* | — |
| `K_i` acts on `F_j` | `q^{-C_ij}` | `\tilde K_i`: `v^{-(i,j)}` | `q^{-(a_i,a_j)}` *(measured)* | `q^{-(a_i,a_j)}` *(measured)* | — |
| so the element named `K_i` is | `K_{a_i^vee}` (coroot) | bare `K_i` = coroot; `\tilde K_i` = `K_{c_i a_i^vee}` | `K_{c_i a_i^vee}` | `K_{c_i a_i^vee}` | `K_{c_i a_i^vee}` |
| coproduct on `E_i` | `E_i(x)1 + H_i (x) E_i` | — | `E_i(x)1 + K_i(x)E_i` | `e_i(x)1 + K_i(x)e_i` | `e_d(x)1 + H_d(x)e_d` |
| coproduct on `F_i` | `F_i(x)H_i^{-1} + 1(x)F_i` | `F_i(x)\tilde K_{-i} + 1(x)F_i` (3.1.4) | `F_i(x)K_i^{-1} + 1(x)F_i` | `x_i(x)1 + K_i(x)x_i`, `x_i = F_iK_i` | `b_d(x)1 + H_d(x)b_d` |
| `q_i` | `q^{c_i}` | `v_i = v^{i.i/2} = v^{c_i}` | `q^{B[i][i]/2}` = `q^{c_i}` | implicit in `gram` | `q^{c_i}` |
| Cartan matrix | `C_ij = <i_1(i),i_2(j)>` | `a_ij = <i,j>` on `Y x X` | `CartanMatrix(R)` = `C^T` | not used; `gram` = `c_i C_ij` | — |
| symmetric form | `(,)` on `Z[I]` | `(,)` on `Z[I]` | `BilinearFormMatNF(R)` = `(a_i,a_j)` | `cartan_form()` = `(a_i,a_j)` | — |

Lusztig's `v` is our `q`. With that substitution the three texts and both
programs agree line for line, and the dictionary is

    H_i (paper) = \tilde K_i (Lusztig) = K_i (QuaGroup) = K(i) (engine) = K_{c_i a_i^vee}
    bare K_i (paper) = bare K_i (Lusztig) = K_{a_i^vee}      <- coroot, in neither program

**Jantzen** (4.3) is indexed by *roots*, not nodes, and is the safest of the
three texts to quote from because the convention is written into the symbol:

    E_a F_b - F_b E_a = delta_{ab} (K_a - K_a^{-1})/(q_a - q_a^{-1}),
    q_a = q^{(a,a)/2}.

So his `K_a` is the dressed root operator: for `a = a_i` it is exactly
Lusztig's `\tilde K_i`, the paper's `H_i`, and QuaGroup's / the engine's `K_i`.
There is no coroot/dressed ambiguity to resolve in Jantzen — the subscript on
`q_a` announces which one it is.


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

With `H_d` = the code's `K(d)` = Lusztig's `\tilde K_d` = one unit of torus, the
degree-one seeds of the three factors are:

| factor | seed | code representative | torus exponent |
|---|---|---|---|
| `B` | `b_d = F_d H_d` | `x(d)` | `0` |
| `C` | `e_d = E_d` | `x(d)` on the positive side | `0` |
| `C_lambda` (was `Z`) | `z_d = H_d^{-1} E_d` | `x(d) * K(d,-1)` | `-e_d`, i.e. **one** unit |

The trap: written in the paper's own symbols `z_d = K_d^{-c_d}E_d`, which
suggests the exponent `-c_d` — two units at the long node of `C_2`. That is
wrong in the code's coordinates, because the code's `K_d` *already is*
`H_d = K_d^{c_d}`. Lusztig writes the same thing unambiguously as
`z_d = \tilde K_d^{-1}E_d`; the ambiguity is purely the paper's reuse of the
letter `K`, first bare (coroot) and then dressed (`H = K^{c}`). Verified for
`C_2`, `D={2}`:

```
z_d = [2]K^(0,-1)        Delta z_d = 1 (x) z_d + z_d (x) K^(0,-1)
lambda(z_d) = 1 (x) z_d          (left coinvariant, as required)
Delta e_d = e_d (x) 1 + K^(0,1) (x) e_d     ( = E_d(x)1 + H_d(x)E_d )
rho(e_d) = e_d (x) 1             (right coinvariant, as required)
```

Both coactions come out as the note says they should, with the one-unit
exponent. Using `-c_d e_d` would break both.

## 4. Verification status of the literature rows

**Lusztig is now filled in** from the author's own copy: 3.1 gives
`E_iF_j - F_jE_i = \delta_ij (\tilde K_i - \tilde K_{-i})/(v_i - v_i^{-1})` with
`\tilde K_i = K_{(i\cdot i/2)i}`, and 3.1.4 gives
`\Delta F_i = F_i (x) \tilde K_{-i} + 1 (x) F_i`. That is the paper's (R4) and
coproduct verbatim with `H_i = \tilde K_i` and `q = v`, so the paper is
following Lusztig exactly.


**Jantzen is now filled in** as well, from 4.3:

    E_a F_b - F_b E_a = delta_{ab} (K_a - K_a^{-1})/(q_a - q_a^{-1}),
    q_a = q^{(a,a)/2},

so his `K_a` is the dressed root operator — the same convention as QuaGroup and
the engine, and for `a = a_i` literally Lusztig's `\tilde K_i`. The caution I
raised earlier, that a coroot-indexed `K_i` would make his formulas off by `c_i`
at every non-simply-laced node, does not apply. **The only unchecked row is
Klimyk-Schmuedgen ch. 3**, which is not on this machine and is not decisive: it
can corroborate the dictionary but cannot disturb it.

The lesson worth keeping even with the books to hand: the exponent in
`K_i E_j K_i^{-1}` identifies the convention. `a_ij` (the Cartan integer) means
coroot-indexed; `(a_i,a_j)` means dressed. Check any formula against that
before copying it into the engine.
