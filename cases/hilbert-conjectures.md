# Hilbert series of B: conjectures from the computed dimensions (PRIVATE)

**Not part of the website.**  Working note only; nothing here is exported to
`docs/web/`.  Generated 4 December from `cases/computed-cases.md` by
`.scratch/hilbert.py`, `hilbert2.py`, `hilbert4.py`.

The input is the table: for 136 of the 143 cases both $\dim B_1$ and enough
higher dimensions are known to test a conjecture.  Everything below is a
conjecture unless it says "verified".

## The one structural test that decides most of it

$B$ is generated in degree one and $\ker m_2=\ker(1+\Psi)$ is known, so for each
case there is a *quadratic candidate* $A=TV/(R)$ with $V=B_1$ and $R=\ker m_2$,
whose Hilbert series is determined by $R$ alone.  Computing $A$'s dimensions and
comparing:

| outcome | cases |
|---|---|
| the quadratic candidate reproduces **every** known $\dim B_n$ | **52** |
| it overshoots, so $B$ has relations in degree $\ge3$ | **84** |

In all 84 the first discrepancy is at degree 3, with one exception: $G_2$ with
$D=\{1\}$, whose dimensions $2,4,8,13,20$ follow the free series $2^k$ through
degree 3 and drop at degree 4 — a quartic relation.

**Conjecture.**  For the 52 quadratic cases the Hilbert series of $B$ is that of
$A=TV/(R)$ in *all* degrees.  (Verified only over the computed range; for $n\ge7$
that is degree 3, so it is a genuine conjecture there.)

## Closed forms that occur

### (a) Polynomial ring — 23 cases

$$H_B(t)=\frac{1}{(1-t)^{n}},\qquad n=\dim B_1 .$$

Occurs exactly when $r=\dim\ker m_2=\binom{n}{2}$: the criterion and the series
match in **all 23 cases** and in no others (the 136-case check is exact).

$A_1\{1\}$; $A_n$ with any **single** deleted node, $n\le5$ (all 15 cases);
$B_2\{1\}$, $B_3\{1\}$, $B_4\{1\}$; $C_2\{2\}$, $C_3\{3\}$; $D_4\{1\},\{3\},\{4\}$.

So $\dim B_k=\binom{n+k-1}{k}$: $B$ is the **quantum symmetric algebra** of $B_1$
(a skew polynomial ring, one $q$-commutation per pair of generators).  This is
what one expects when the braiding on $B_1$ is diagonalisable with no eigenvalue
$1$; the observed $r=\binom n2$ says exactly that only the pairwise relations
occur.

Conjecture: for a single deleted node at an end of $A_n$ (and for the long node
of $B_n$/$C_n$) this holds for all $n$.  Counterexamples to "single deleted node
always polynomial": $B_2\{2\}$ and $C_2\{1\}$ ($2,4,6,9,12$), $G_2\{1\}$
($2,4,8,13,20$), $G_2\{2\}$ ($4,11,24$).

### (b) Complete intersection of degrees $(1,1,2)$ — 3 cases

$$H_B(t)=\frac{1}{(1-t)^2(1-t^2)}=1+2t+4t^2+6t^3+9t^4+12t^5+\cdots$$

$A_2\{1,2\}$, $B_2\{2\}$, $C_2\{1\}$ — the sequence $2,4,6,9,12$ that the table
gives in all three.  A weighted polynomial ring: two generators of degree 1 and
one of degree 2.

### (c) Complete intersection of degrees $(1,1,1,2,2)$ — 2 cases

$$H_B(t)=\frac{1}{(1-t)^3(1-t^2)^2}=1+3t+8t^2+16t^3+30t^4+50t^5+\cdots$$

$A_3\{1,2\}$ and $A_3\{2,3\}$, i.e. $D$ = an end node plus the middle node.

### (d) Free algebra — only trivially

$1/(1-nt)$ occurs only at $n=1$ ($A_1\{1\}$).  No case with $n\ge2$ is free:
every one has at least one relation.

### (e) Exterior algebra — none

$(1+t)^n$ would need $\dim B_2=\binom n2$, i.e. $r=n^2-\binom n2$; no case has
that.

## The contact family $A_n$ with $D=\{1,n\}$

| $n$ | $\dim B_\bullet$ | quadratic? |
|---|---|---|
| 2 | $2,4,6,9,12$ — series (b) | no (cubic relation) |
| 3 | $4,11,24,46$ | yes, through degree 4 |
| 4 | $6,22,62,148$ | yes, through degree 4 |
| 5 | $8,37,128$ | yes, through degree 3 |
| 6 | $10,56,230$ | yes, through degree 3 |

The paper's $|B_1|=2m$, $\dim B_2=2m^2+m+1$ ($m=n-1$) is confirmed in all four:
$m=2,3,4,5$ give $11,22,37,56$.

**Degree 4 in the contact family** (computed 4 December):

* $A_4,\{1,4\}$: $\dim B_4=148$.  **Measured** ($19$ s) and it confirms the
  value already in the table; together with $6,22,62$ this settles the family at
  $n=4$ through degree 4.
* $A_5,\{1,5\}$: the direct enumeration is $4096$ words over $\mathbb{Q}(q)$ and
  did not finish in $35$ minutes, so **no measurement exists**.  The quadratic
  candidate gives $\dim B_4=367$.

### Predictions (not measurements)

The quadratic candidate agrees with the engine at every known degree in the
contact family, so it predicts:

| $n$ | quadratic candidate $\dim B_\bullet$ | status of each entry |
|---|---|---|
| 3 | $4,11,24,46,\mathbf{80}$ | 4,11,24,46 measured; **80 predicted** |
| 4 | $6,22,62,148,\mathbf{314}$ | all four measured; **314 predicted** |
| 5 | $8,37,128,\mathbf{367},\mathbf{920}$ | 8,37,128 measured; **367, 920 predicted** |
| 6 | $10,56,230,\mathbf{771},\mathbf{2232}$ | 10,56,230 measured; **771, 2232 predicted** |

The whole of each row is the Hilbert series of $TV/(R)$ with $R=\ker m_2$; calling
it the Hilbert series of $B$ is a conjecture, and only the entries marked
measured test it.  Number of untested entries: 6.

For $n\ge3$ the series is **not** polynomial and not a low-type complete
intersection.  $4,11,24,46$ / $6,22,62,148$ / $8,37,128$ / $10,56,230$ do not fit
a low-order linear recurrence from four terms; the fifth terms $80, 314, 367, 920$
above are what the quadratic candidate says they should be, so testing the
recurrence against a real fifth term remains open.


## What this note does not settle

1. Quadraticity beyond the computed degree for the 52 cases with $n\ge7$.
2. A closed form for the contact family and for the other 108 unmatched cases.
3. Whether the 84 non-quadratic cases are "quadratic plus a cubic relation"
   (uniformly degree 3, which the data suggests) or have relations in all higher
   degrees.

## State of the degree-4 computations (4 December, end of session)

**Measured.**  $A_4,\{1,4\}$: $\dim B_4=148$, from `homogeneous_relations(4)`
(1296 words, 1148 relations, 19 s).  Confirms the value already in the table.

**Not measured.**  $A_5,\{1,5\}$: three routes were tried and none finished
inside the time available.

1. Direct `homogeneous_relations(4)`: 4096 words over $\mathbb{Q}(q)$, still
   running after 35 minutes; stopped on request.
2. $B_4=B_2\cdot B_2$: build a basis of $B_2$ (37 elements) and take the rank of
   the 1369 pairwise products.  Started, stopped before completing, so there is
   no number from this either.
3. Numerical $q$ over $\mathbb{F}_p$: evaluate every coefficient at $q=a$ mod
   $p$ and compute ranks by elimination mod $p$.  Two implementations were
   written (`.scratch/modq.py`, `.scratch/modq2.py`); the first was quadratic in
   the number of columns and unusable at 4096, the second was still running when
   the session was stopped, so **no modular value was obtained**.

A rank computed mod $p$ is an upper bound for the rank over $\mathbb{Q}(q)$ and
equals it for all but finitely many $(p,a)$; the method therefore gives a
certificate for the *lower* bound only in the sense that a value below 367 would
prove the prediction wrong.  This is the route to take next, and it needs a
faster elimination than the two attempted: the columns are sparse, so a
pivot-by-minimum-row reduction over a dict of pivots (the `ColumnReducer` the
package already uses) is the right structure, with the q-evaluation done once
per coefficient and cached per $(a,p)$.

So the only number in this note that tests the quadratic conjecture at degree 4
in the contact family is the $148$; everything marked **predicted** in the table
above is still unverified.
