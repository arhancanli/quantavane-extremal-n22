Programs for "A proof that the list of extremal N=(2,2) elliptic genera is complete" (Arhan Canli, preprint, 22 December 2026).

Requirements: Python 3.9 or later; python-flint (tested with 0.9.0) for all programs except scalar_a.py, scalar_b.py and positivity_a.py.
All calculations are in exact integers, except constants.py, which uses ball arithmetic (rigorous error bounds).
Each program is one process, uses less than 100 MB, and was run on a laptop in the time given. Run them inside this folder.
The "last line" is the last line of output.

1. python3 -I scalar_a.py 1200          about 1 s
   Proves: the three scalar conditions hold, for m <= 2400, only for the thirteen values listed. Also R_2(N) = -2, -4, -6, -2 for N = 2, 4, 6, 8 and
   R_2(N) > 0 for even N from 10 to 1200 (the output lists the exceptions as pairs m = 2N, R_2).
   Last line: scalar test passes for m <= 2400 : [1, 2, 3, 4, 5, 7, 8, 11, 12, 13, 19, 31, 41]

2. python3 -I scalar_b.py 1200          about 1 s
   Proves: the same, by a second program that uses the unsimplified formulas of arXiv:0805.4216 and counts partitions. Prints R_2 at N = 2, 4, 6, 8, the minimum of R_2
   over even N from 10 to 1200 (2, at N = 10) and the ratio of R_2 to its leading term.
   Last line: scalar test passes for m <= 2400 : [1, 2, 3, 4, 5, 7, 8, 11, 12, 13, 19, 31, 41]

3. python3 -I linear_a.py 1 41          about 15 s
   Proves: for m <= 41, the extremal form exists only for the nine values, and a form with the prescribed light coefficients exists only for the thirteen values
   (ranks of integer matrices).
   Last line: m from 1 to 41 : full system solvable for [1, 2, 3, 4, 5, 7, 8, 11, 13] ; light system solvable for [1, 2, 3, 4, 5, 7, 8, 11, 12, 13, 19, 31, 41]

4. python3 -I linear_b.py exact 1 41    about 15 s
   Proves: the same, by a second program that constructs the two generators of index 1 from Taylor conditions.
   Last line: the same as for linear_a.py

5. python3 -I linear_b.py sumrules      about 1 s
   Checks: the sum rule 2 a_0 + b_0 = 0 behind the three scalar conditions, on every basis form with m <= 12. A test of signs and normalisations, not a step of the proof.
   Last line: basis forms tested, m=1..12: 101 ; failures of the sum rules: 0

6. python3 -I integral_a.py             about 1 s
   Proves: for the nine values of m, the extremal form is an integral combination of products of forms with integral Fourier coefficients.
   Last line: extremal form integral for m in [1, 2, 3, 4, 5, 7, 8, 11, 13]

7. python3 -I integral_b.py             about 1 s
   Proves: the same, by a second program with another construction of the integral forms; m = 6, where no extremal form exists, is a control and must be absent.
   Last line: extremal vector in the lattice for m in [1, 2, 3, 4, 5, 7, 8, 11, 13]

8. python3 -I positivity_a.py           about 1 s
   Proves: V_n >= V_(n-1) for all n >= 2, and that (1-x)V/(1+x) has non-negative coefficients from degree 6 on (inequality (5) of the paper), for all degrees.
   Last line: both certificates hold: True

9. python3 -I positivity_b.py           about 1 s
   Proves: the same two statements with a second kind of certificate.
   Last line: both certificates hold: True

10. python3 -I constants.py             about 1 s
   Proves: the numerical constants in the lower bound for R_2(N) at N = 1000. The paper shows that each error term decreases in N.
   Last line: total relative loss [0.30262472 +/- 2.38e-9]
