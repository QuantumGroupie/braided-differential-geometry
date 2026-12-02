# Every case computed so far

`dim B_n` is the dimension of the n-th graded piece of the braided Hopf algebra B; `rel.` is
the number of quadratic relations, i.e. dim ker(B_1 (x) B_1 -> B_2).  `#k` counts the positive
roots of D-degree k, where the D-degree is the sum of the coefficients over the deleted nodes.

Provenance: dim B_1 and the #k columns are root-system data and hold for every type and rank.
Degrees 3, 4, 5 marked GAP in the notes were recomputed independently in the legacy GAP
implementation (rank of the n-fold products in U_q); the others come from the engine's relation
count.  D4[2] at degree 3 is from an independent implementation (verification swarm, member m2).

| case | D | \|R+\| | #1 | #2 | #3 | dim B1 | dim B2 | dim B3 | dim B4 | dim B5 | rel. |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | {1} | 1 | 1 | 0 | 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| A2 | {1} | 3 | 2 | 0 | 0 | 2 | 3 | 4 | 5 | 6 | 1 |
| A2 | {2} | 3 | 2 | 0 | 0 | 2 | 3 | 4 | 5 | 6 | 1 |
| A2 | {1,2} | 3 | 2 | 1 | 0 | 2 | 4 | 6 | 9 | 12 | 0 |
| A3 | {1} | 6 | 3 | 0 | 0 | 3 | 6 | 10 | 15 | 21 | 3 |
| A3 | {2} | 6 | 4 | 0 | 0 | 4 | 10 | 20 | 35 | 56 | 6 |
| A3 | {3} | 6 | 3 | 0 | 0 | 3 | 6 | 10 | 15 | 21 | 3 |
| A3 | {1,3} | 6 | 4 | 1 | 0 | 4 | 11 | 24 | 46 | -- | 5 |
| A3 | {2,3} | 6 | 3 | 2 | 0 | 3 | 8 | 16 | 30 | 50 | 1 |
| A4 | {1,4} | 10 | 6 | 1 | 0 | 6 | 22 | 62 | 148 | -- | 14 |
| A5 | {1,5} | 15 | 8 | 1 | 0 | 8 | 37 | 128 | -- | -- | 27 |
| A6 | {1,6} | 21 | 10 | 1 | 0 | 10 | 56 | 230 | -- | -- | 44 |
| B2 | {1} | 4 | 3 | 0 | 0 | 3 | 6 | 10 | 15 | 21 | 3 |
| B2 | {2} | 4 | 2 | 1 | 0 | 2 | 4 | 6 | 9 | 12 | 0 |
| B3 | {1} | 9 | 5 | 0 | 0 | 5 | 15 | -- | -- | -- | 10 |
| B3 | {2} | 9 | 6 | 1 | 0 | 6 | 22 | 62 | -- | -- | 14 |
| B3 | {3} | 9 | 3 | 3 | 0 | 3 | 9 | -- | -- | -- | 0 |
| C2 | {1} | 4 | 2 | 1 | 0 | 2 | 4 | 6 | 9 | 12 | 0 |
| C2 | {2} | 4 | 3 | 0 | 0 | 3 | 6 | 10 | 15 | 21 | 3 |
| C3 | {1} | 9 | 4 | 1 | 0 | 4 | 11 | -- | -- | -- | 5 |
| C3 | {2} | 9 | 4 | 3 | 0 | 4 | 13 | -- | -- | -- | 3 |
| C3 | {3} | 9 | 6 | 0 | 0 | 6 | 21 | -- | -- | -- | 15 |
| C4 | {1} | 16 | 6 | 1 | 0 | 6 | 22 | 62 | -- | -- | 14 |
| D4 | {1} | 12 | 6 | 0 | 0 | 6 | 21 | -- | -- | -- | 15 |
| D4 | {2} | 12 | 8 | 1 | 0 | 8 | 37 | 128 | -- | -- | 27 |
| D5 | {2} | 20 | 12 | 1 | 0 | 12 | 79 | -- | -- | -- | 65 |
| G2 | {1} | 6 | 2 | 1 | 2 | 2 | 4 | 8 | 13 | 20 | 0 |
| G2 | {2} | 6 | 4 | 1 | 0 | 4 | 11 | -- | -- | -- | 5 |
| F4 | {1} | 24 | 14 | 1 | 0 | 14 | -- | -- | -- | -- | -- |
| E6 | {2} | 36 | 20 | 1 | 0 | 20 | -- | -- | -- | -- | -- |

GAP-verified at degrees 3, 4, 5: A3[2] (20, 35, 56), C2[1] (6, 9, 12), C2[2] (10, 15, 21),
G2[1] (8, 13, 20).

Checks that hold in every row: #1 = dim B1; the #k add up to |R+|; #0 equals the number of
positive roots of the Levi subsystem J.

C4 with {1} was added last: dim B1 = 6, B1 = V(w1) of C3 = sp6 (the six-dimensional standard
module), and B1 tensor B1 = V(2w1) + V(w2) + V(0) = 21 + 14 + 1, which is the classical
decomposition of the tensor square of the standard representation.
