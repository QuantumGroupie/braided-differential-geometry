# selfdual.py (retired 4 December)

This script built an explicit nondegenerate pairing of B with itself, using the
older `dual.Graded` module to assemble B_0..B_N and their structure matrices. It
established that the q -> q^-1 mirror of B is not the graded dual (the invariant
c*d separates them) and that B is dually paired with itself in degrees <= 3.

It is retired because the package now builds the graded dual itself:

    Parabolic(family, rank, deleted, "B'")     # B* as a braided factor
      .primal                                  # the primal factor B
      .H.evaluate(f, b)                        # the pairing

and `python3 bp.py dual CASE` checks that the pairing is perfect and prints the
two spectra.  The *results* above are unaffected and remain in
paper/dual-b-prime.pdf; only the code path that produced them is superseded.

Keeping it here rather than deleting it: it is the only record of the c*d
argument as a computation, and the note paper/dual-b-prime.tex refers to it.
