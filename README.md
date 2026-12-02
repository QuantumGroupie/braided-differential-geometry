# Braided enveloping algebras and noncommutative differential calculi

Computations and write-up for the braided Hopf algebra $B$ attached to a simple Lie type and a
set $D$ of deleted Dynkin nodes (the *black nodes*), in the setting of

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
| `braided-parabolics/` | **the engine.** A quantum-shuffle model of the negative quantum Borel and its parabolic coinvariants, exact over ℚ(q). `bp.py` is the command line, `checks.py` the structural checks, `test_parabolics.py` the test suite, `reproduce.py` the LaTeX-table generator |
| `cases/golden.json` | reference output for the twelve named cases; `bp.py verify` checks against it |
| `paper/` | the LaTeX sources and PDFs of the six documents: the notes (with §§6–8 and the appendices), the computation report, the summary of the worked cases, the contact-geometry note, the note on Lusztig root vectors, and the session transcript |
| `docs/student-guide.pdf` | how to use the package, for someone new to Sage, Python and non-interactive work; Windows and Linux |
| `legacy/` | the earlier GAP + QuaGroup implementation, archived. See `legacy/README.md` |
| `refs/arxiv-0706.0455/` | the LaTeX source of the paper, kept for reference |
| `resume.txt` | where the work stands, how to restart it, and what is open |

The six document PDFs are also copied to the top level of the repository, so they can be found
without navigating `paper/`.

## Known limitation

The ambient shuffle algebra is a correct model of the negative quantum Borel for the simply-laced
types. For the others it is not: in $C_2$ the length-three Serre combination
$F_1^2F_2-(q+q^{-1})F_1F_2F_1+F_2F_1^2$ does not vanish there, so the ambient algebra is strictly
larger than $U_q^-(C_2)$. Degree-one and degree-two data agree with the independent GAP computation
in every case checked, including $C_2$ and $G_2$, so the published numbers are unaffected; but
higher-degree computations for non-simply-laced types should not be trusted from this engine as it
stands. Found by an independent audit (swarm `smx5x7cf7`, member m5) and reproduced at the time.

## Status

The degree-one part $B_1$ and the braiding $\Psi$ are understood computationally across all
finite types: $C_2$, $A_3$, $A_4$, $A_5$, $A_6$, $B_3$, $C_3$, $D_4$, $D_5$, $G_2$ in full and
$E_6$ partially (spectrum only). The relation space is $\ker(1+\Psi)$ in every case where both
sides are computable. The graded dual $B^*$ now exists computationally: built by transposing the
multiplication and the braided coproduct, it is verified to be a braided Hopf algebra satisfying
all the axioms in $C_2$, $A_3$, $A_4$ (to degree three) and $D_4$ (to degree two), and on the dual
side the Nichols criterion $B^*=\mathrm{alg}\langle B^*_1\rangle$ holds in those degrees. Open: a
proof for general $n$, containment and invariance, and the pairing of the graded dual with the
positive-side construction $B'$ that double-bosonisation needs. Details in `resume.txt`.

## Provenance

The computations were carried out in interactive sessions with an AI assistant (DeepSeek V4.1
Flash on Open Math OS), at the direction of the author; `paper/transcript.pdf` records the
session and the notes carry a provenance note at the head of §6. The quantum-shuffle engine in
`braided-parabolics/` was contributed as a separate implementation by another agent and has been
verified against the earlier GAP results case by case.
