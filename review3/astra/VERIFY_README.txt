QSound v5 independent verification
=================================

Extract this archive into one directory. Also extract qsound-paper-v5.zip, supplied
with the manuscript. Pass its qsound-paper directory as the single argument.

    python run_v5_review.py /path/to/qsound-paper

Requires Python 3, NumPy, SciPy and SymPy. Tested versions are printed at the
top of QSound_v5_verification_output.txt. The independent scripts use SciPy and
integer certificate checks and do not require CVXPY, Qiskit or a quantum device.
The final implementation audit imports only the narrow qharmony modules needed
to inspect the MILP branch and threshold routine. The package's own text checker
is run separately and identified at the start.

verify_v5.py           Odd-cycle identities, C-major game, unbiased and fixed
                       mask certificates, near-optimal witness, scope, weights,
                       ternary classical search and Hoeffding comparisons.
repeat_bound.py        Rational level-one upper bound for repeated notes and
                       shared routines for verifying positive definiteness.
census_v5.py           Complete cyclic census, reduced by symmetries.
census_exact.py        Exact comparisons using rational intervals, cyclotomic
                       remainders and Chebyshev root isolation.
ranged_v5.py           Range payoffs, integer best replies, exact LP primal
                       and dual solutions, inversion and witness scoring.
ranking_v5.py          Certifies all three winners against every rival class.
exact_witness.py       Evaluates admissible POVMs with rational real and
                       imaginary parts and exact normalized-state expectation.
full_bounds_v5.py      Checks the quantum ceiling in exact C major and the
                       searched twelfth game, and four small-gap placements.
audit_details_v5.py    Exact positive witnesses, duplicate tables, onset of
                       the declared range advantage and implementation audit.

Floating-point routines propose dual variables. Verified upper bounds follow
from integer matrix checks or rational LP inequalities. Another platform can
propose a slightly different rational upper bound. The console transcript
includes the fractions and output from the tested environment.
