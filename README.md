# Braided enveloping algebras and noncommutative differential calculi

Computations and write-up for the braided Hopf algebra $B$ attached to a simple Lie type and a
set $D$ of deleted Dynkin nodes (the *contact nodes*), in the setting of

* J. E. Grabowski, *Braided enveloping algebras associated to quantum parabolic subalgebras*,
  Comm. Algebra 39 (2011) 3491–3514, arXiv:0706.0455;
* the preliminary notes *Noncommutative differential calculi via braided enveloping algebras*
  (Grabowski–Ó Buachalla), whose §§3–8 are the worked cases.

## Quick start

```sh
cd braided-parabolics
python3 bp.py list          # the named cases
python3 bp.py case A6-16    # dimension, spectrum, relation count for one case
python3 bp.py verify        # every case against cases/golden.json
```

Needs Python 3.10+ and `sympy`; SageMath is optional and only makes the large cases faster.
A full guide for a new user is `docs/student-guide.pdf` (source `docs/student-guide.tex`).

## What is where

| path | what it is |
|---|---|
| `braided-parabolics/` | **the engine.** A quantum-shuffle model of the negative quantum Borel and its parabolic coinvariants, exact over ℚ(q). `bp.py` is the command line, `checks.py` the structural checks, `dual.py` the graded dual B*, `selfdual.py` the explicit self-pairing of B, `factors.py` the three braided factors B, C and C̄, `CONVENTIONS.md` the table of what K_i means in each source, `test_parabolics.py` and `test_dual.py` the test suites, `reproduce.py` the LaTeX-table generator |
| `cases/golden.json` | reference output for the twelve named cases; `bp.py verify` checks against it |
| `paper/` | the LaTeX sources and PDFs of the seven documents: the notes (with §§6–8 and the appendices), the computation report, the summary of the worked cases, the contact-geometry note, the note on Lusztig root vectors, the note on the dual $B'$, and the session transcript |
| `docs/web/` | **the case explorer**: a static page where you pick a type and rank, click the Dynkin nodes to delete, and see every computed invariant. Cases not yet computed can be run in the browser (Pyodide), and the result downloaded and merged with `bp.py merge` |
| `docs/student-guide.pdf` | how to use the package, for someone new to Sage, Python and non-interactive work; Windows and Linux |
| `legacy/` | the earlier GAP + QuaGroup implementation, archived, and still used as an independent check: see `legacy/README.md` and `cases/degree34-crosscheck.txt` |
| `refs/arxiv-0706.0455/` | the LaTeX source of the paper, kept for reference |
| `resume.txt` | where the work stands, how to restart it, and what is open |

The seven document PDFs are also copied to the top level of the repository, so they can be found
without navigating `paper/`.

## The web page

`docs/web/` is a self-contained static site. It needs no server and no database: the precomputed
cases live in `docs/web/data/cases.json`, which `python3 bp.py webbuild` regenerates from
`cases/golden.json`, and the engine is copied into `docs/web/engine/` by the same command.

To publish it on GitHub Pages: in the repository, **Settings → Pages → Build and deployment**,
choose *Deploy from a branch*, branch `main`, folder `/docs`, and save. The explorer is then at
`https://<user>.github.io/<repo>/web/` and the landing page at `https://<user>.github.io/<repo>/`.
`docs/.nojekyll` is present so that the files are served as they are.

To try it locally, serve the folder rather than opening the file (the browser blocks `fetch` from
`file://`):

```sh
cd docs/web && python3 -m http.server 8000     # then open http://localhost:8000
```

Computing a new case in the browser uses Pyodide (about 10 MB, downloaded once per session, so it
needs a network connection); the precomputed cases work offline.

## Correctness of the model

The ambient quantum shuffle algebra is a correct model of the negative quantum Borel in **all**
finite types, simply-laced or not. `bp.py serre` checks every quantum Serre relation, formed with
the symmetric $q_i$-binomial of length $1-a_{ij}$ and $q_i=q^{d_i}$, in $A_3$, $B_3$, $C_2$, $C_3$,
$D_4$, $F_4$, $G_2$ and $E_6$; every one vanishes. This is the model of Rosso--Green and Leclerc
(arXiv:math/0209133), which is stated for a general quantum enveloping algebra.

A cautionary note, because it cost time: an audit once reported that the model fails for $C_2$. It
does not. The relation tested was the three-term combination
$F_1^2F_2-(q+q^{-1})F_1F_2F_1+F_2F_1^2$, which is the relation for $a_{12}=-1$; for $C_2$ at node 1
$a_{12}=-2$ and the relation has four terms with the $q_1$-binomial $q^2+1+q^{-2}$. With the right
length and the right $q$-binomial, every relation vanishes. Use `bp.py serre` rather than a
hand-written relation.

## Status

The degree-one part $B_1$ and the braiding $\Psi$ are understood computationally across all
finite types: $C_2$, $A_3$, $A_4$, $A_5$, $A_6$, $B_3$, $C_3$, $D_4$, $D_5$, $G_2$ in full and
$E_6$ partially (spectrum only). The relation space is $\ker(1+\Psi)$ in every case where both
sides are computable. The graded dual $B^*$ is part of the package: `python3 bp.py dual A4-14` builds it by transposing
the multiplication and the braided coproduct, checks the eight braided-Hopf axioms on $B$ and on
$B^*$, and checks the Nichols criterion $B^*=\mathrm{alg}\langle B^*_1\rangle$ degree by degree.
It passes in $C_2$, $A_3$ and $D_4$ (to degree two) and $A_4$ (to degree three, where the ranks are
$6, 22, 62$); `test_dual.py` is the regression suite and the four results are recorded in
`cases/golden.json` under the key `dual`.

The positive-side question is now settled in outline (`paper/dual-b-prime.pdf`): $B'$ is a braided
Hopf algebra, $B^*$ is dually paired with $B$, but the $q\mapsto q^{-1}$ mirror of $B$ is *not*
$B^*$ — the basis-independent degree-two invariant $c\cdot d$ separates them
($(q^2+1)/q^2$ against $q^2+1$ for $A_1$ with $D=\{1\}$). What is true instead is that $B$ is
dually paired **with itself**: `selfdual.py` exhibits an explicit non-degenerate pairing satisfying
both adjunctions in degrees $\le 3$ for $A_1$, $A_2$, $C_2$ and $A_3$. Since $B\cong\operatorname{op}(B')$
by the Cartan involution, which fixes $q$, that is the paper's duality realised in this
normalisation. Open: compatibility of the pairing with the braiding, more degrees, and the explicit
Cartan-involution map.

In progress: the two positive factors $C$ and $\overline C=S(C)=(B')^{\mathrm{op}}$, with the same
functionality as $B$. `borel.py` is parametrised by `side`, so the positive Borel is the same model
with every $q$-exponent reversed; `factors.py` carries the seeds and the degree-one basis, and
$\dim C_1=\dim B_1$ in $A_3$, $C_2$ and $A_4$. The open point is the construction of $C_1$ and
$\overline C_1$ as spans of the coinvariant projections rather than by a raising search — see
`resume.txt`. The torus convention that everything rests on is in `CONVENTIONS.md`.
Open otherwise: a proof for general $n$, containment and invariance. Details in `resume.txt`.

## Provenance

The computations were carried out in interactive sessions with an AI assistant (DeepSeek V4.1
Flash on Open Math OS), at the direction of the author; `paper/transcript.pdf` records the
session and the notes carry a provenance note at the head of §6. The quantum-shuffle engine in
`braided-parabolics/` was contributed as a separate implementation by another agent and has been
verified against the earlier GAP results case by case.
