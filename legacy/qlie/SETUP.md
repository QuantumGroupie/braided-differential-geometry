# Resuming this work

## What is here

* `qlie/` — the GAP scripts. `qlieinduction.g` is the paper's script with the trailing
  `quit;` removed so it can be `Read` into a session. `linalg.g` is a Gaussian-elimination
  layer over `QuantumField` (GAP has no `SolutionMat` for it) plus coordinate extraction.
  The per-case drivers are `a4_*.g`, `a5_*.g`, `a6_*.g`, `c3_*.g`, `d4_*.g`, `d5_quantum.g`;
  the Sage analysis scripts are the `*.py` files.
* `qlie/arxiv/` — the LaTeX source of arXiv:0706.0455, downloaded for comparison.
* `paper/` — the documents and their sources:
  `Prelim-Notes-On-NCDG-Via-Braided-Env-Algs.tex` (the notes, with §§6–8 and appendices),
  `qlie-report.tex`, `five-cases.tex`, `contact-geometry.tex`, `root-vectors.tex`,
  `transcript.tex` (the record of the working session), and `qca-tables.tex`, the shared
  definitions of the three tables.
* `qca-tables.tex` is `\input` by three documents, so it must be edited there, not per document.

## Environment

GAP 4.14 and SageMath 10.8 are installed. The one thing that lives outside the repository is
the GAP package QuaGroup, in `~/.gap/pkg/quagroup`; GAP finds it automatically. If it is
missing, reinstall with

    curl -sSL -o /tmp/q.tar.gz \
      https://github.com/gap-packages/quagroup/releases/download/v1.8.4/quagroup-1.8.4.tar.gz
    mkdir -p ~/.gap/pkg && tar xzf /tmp/q.tar.gz -C ~/.gap/pkg && mv ~/.gap/pkg/quagroup-1.8.4 ~/.gap/pkg/quagroup

It is pure GAP, so no compilation is needed.

## Running a case

From `qlie/`:

    type:="A";; rank:=6;; deletion:=[1,6];; LogToFileOn:=false;; Read("qlieinduction.g");
    Length(BGens);

Then `Read("linalg.g");` for the linear algebra. A full braiding or multiplication run is
`gap -q a5_braid.g` etc.; the output files consumed by the `*.py` scripts are `braid_*.out`
and `products_*.out`.

## Conventions that cost time

* QuaGroup's `CartanMatrix` is the transpose of Bourbaki's, and its `K_j` acts by
  q^{-<lambda, alpha_j^v>}. Node numbering agrees with Bourbaki (checked for C3 and D4).
* QuaGroup's monomial basis is **not** the PBW basis of its root vectors: it satisfies
  `F_{10}F_6 = q F_6 F_{10} + F_9`, so `F_9` is the reverse q-commutator.
* For the root-vector construction the reduced word must match the convex order:
  for A3 `[1,2,1]`, for A4 `[1,2,1,3,2,1,4,3,2,1]`.
* `IsInB` is the coideal condition, not membership in B, and `MonomialDegree` truncates at
  the first K-entry; see §3 of `qlie-report.pdf`.

## Do not re-attempt

* The $A_6$ ($D=\{1,6\}$) braiding run. It is finite but far out of reach here: the linear
  system for the braiding matrix on the 100-dimensional $B_1\otimes B_1$ was stopped after
  39 minutes at full CPU with no output, whereas the $A_5$ solve takes 117 ms. The relation
  count at $A_6$ is fine ($\dim B_2=56$, 44 relations); only $\chi_\Psi$ is unavailable.
  It HAS one: `braided-parabolics/` (a quantum shuffle model of the negative Borel, Python +
  Sage) does the 100-dimensional case in 0.1 s and gives (x-q^-2)^30 (x+1)^44 (x-1)^24 (x-q^5)(x+q^5).
* Nothing about Lusztig root vectors: that question is closed. QuaGroup has
  `AutomorphismTalpha(U,i)`, its own implementation of Lusztig's braid action, with the
  Cartan rule `T_i(K_j) = K_j*K_i^-a_ij` (NOT `K_j` -- `K_j` is the fundamental-weight
  convention and is what made the old word-level code leave uncancelled `[K_j;1]` factors)
  and `T_i(E_j) = E_iE_j - q^-1 E_jE_i`. Applying it along the convex word reproduces
  `GeneratorsOfAlgebra(Uq)[k]` exactly. See paper/root-vectors.pdf.
