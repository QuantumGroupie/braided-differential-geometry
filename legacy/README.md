# Legacy: the GAP + QuaGroup implementation

`qlie/` is the first implementation of these computations, written against
[QuaGroup](https://gap-packages.github.io/quagroup/) 1.8.4 inside GAP 4.14. It works in the full
quantum group $U_q$ with QuaGroup's PBW basis, builds $B$ as the closure of $\{-S(F_d)\}_{d\in D}$
under the adjoint action of the Levi generators, and assembles the braided coproduct, antipode and
braiding from `ComultiplicationMap`, `AntipodeMap` and a projection.

It is **archived, not maintained.** Everything it computed is reproduced by
`../braided-parabolics/`, which is faster and free of the defects below.

## Why it was retired

* **Speed.** The braiding is assembled by expanding tensor products monomial by monomial. $A_5$
  takes minutes; $A_6$ was abandoned after 39 minutes with no result (100-dimensional tensor
  square). The quantum-shuffle engine does $A_6$ in 0.1 s.
* **A hard ceiling.** `ComultiplicationMap` and `AntipodeMap` do not finish for $F_4$ and above, so
  the exceptional types are out of reach in this implementation, independent of the mathematics.
* **Defects.** Nine are documented in §3 of `../paper/qlie-report.pdf`. The two that matter:
  `MonomialDegree` stops at the first $K$-entry and loses any $E$-part; `IsInB` tests the coideal
  condition $(id\otimes p)\Delta(x)=x\otimes1$ rather than membership in $B$, so it returns `true`
  for every deleted $E_d$ and cannot be used as a membership test.
* **An unfinished dual.** `Bdual`, `Dbardual`, `Sbardual` are defined but never used, and the
  generating set for the dual is marked `NEEDS FIXING!!` in the source.

## What it is still good for

It is a **genuinely independent implementation**, in a different model (full $U_q$ in a PBW basis
rather than a shuffle algebra) and a different computer algebra system. That is worth keeping:
comparing the two is what exposed the defects above, and it is the natural regression check for
the four published cases $C_2$ (both deletions), $A_3$ and $D_4$. It is also the only place the
notes' original function names (`Dbar`, `Sbar`, `Braiding`, `Lg`) survive.

## Degree-n cross-check

`qlie/deg_crosscheck.g` computes $\dim B_n$ independently: it forms the $n$-fold products of
`BGens` in $U_q$ and takes the rank over $\mathbb{Q}(q)$ in QuaGroup's monomial basis. That is a
different definition from the engine's (which counts the relations in $B_1^{\otimes n}$), so it is a
genuine check. `cases/degree34-crosscheck.txt` records the output:

| case | $\dim B_1$ | $\dim B_3$ | $\dim B_4$ |
|---|---:|---:|---:|
| $C_2$, $D=\{2\}$ | 3 | 10 | 15 |
| $C_2$, $D=\{1\}$ | 2 | 6 | 9 |
| $G_2$, $D=\{1\}$ | 2 | 8 | 13 |
| $A_3$, $D=\{2\}$ | 4 | 20 | 35 |

The engine gives the same numbers, so the non-simply-laced cases agree with GAP in degree three and
four as well as in degree two.

## Running it

QuaGroup must be installed (pure GAP, no compilation):

```sh
curl -sSL -o /tmp/q.tar.gz \
  https://github.com/gap-packages/quagroup/releases/download/v1.8.4/quagroup-1.8.4.tar.gz
mkdir -p ~/.gap/pkg && tar xzf /tmp/q.tar.gz -C ~/.gap/pkg \
  && mv ~/.gap/pkg/quagroup-1.8.4 ~/.gap/pkg/quagroup
```

Then, from inside this directory:

```sh
gap -q
gap> type:="A";; rank:=4;; deletion:=[1,4];; LogToFileOn:=false;; Read("qlieinduction.g");
gap> Length(BGens);
```

`qlie/SETUP.md` has the operational details and the conventions that cost time (QuaGroup's Cartan
matrix is the transpose of Bourbaki's; its $K_j$ are root operators; the simple generator $F_i$ is
`Gminus[SimpleRoots[i][2]]`, not `Gminus[i]`).

`qlie-a4-work.tar.gz` is a snapshot of the whole GAP tree as it stood at the end of the first
round of work.
