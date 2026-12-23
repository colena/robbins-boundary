# Lower bounds for the empty history and for the first decision

From this directory in a writable copy, use x86-64 Linux, Bash, Python 3.11 or later (standard library) and GNU g++ with C++17 and 128-bit integer support. Keep Python and C++ assertions enabled.

    bash run.sh all

This recompiles and reruns every pricing computation used in the direct lower bound. Allow tens of minutes. No network or third-party price table is required. The calculation writes fresh tables in place. Its principal outputs are V > 2.300215815278 and b > 1.6753048.

    bash run.sh audit

This shorter command checks the saved empty-history panel grids and sums, recomputes the tail estimates and verifies the final arithmetic. It does not repeat the pricing recursions or prove the single-mark inequalities. The final computation in tail.py also reports the consequence for the stronger conditional calculation. Its four integer inputs are external to this directory and are used only for that separate consequence.

## Dependency order

1. The preliminary curve in baseline/check.py supplies the independent premise V > 2.29562. Only the sums labelled base and late enter this step. The additional sum labelled strong is a cross-check using the six single-mark prices verified next and is unnecessary for the initial premise.
2. The six prices computed by baseline/check_singletons.py bound j(p) from below on the height grid after the interpolation described in the paper. The second and final checks use these six rounded floors explicitly.
3. The second curve in second/check.py gives V > 2.3000946165. The first decision test in baseline/opening.py uses only 2.300094, computes a single new conditional price at 1.675 and checks the derivative estimate by fractions.
4. The final acceptance and rejection bounds are calculated by final/early.py and final/driven.py. The two guide.dat files contain only coefficients for selecting trial durations. The continuation costs are recalculated with directed rounding for every use. The files place no assumption on the value or any error bound. The trial price 2.300113 is justified by the deficit argument in the paper.
5. The final rejection sum covers reciprocal times through 16. On [16,128] use the final three bands in second/latecells.txt, with the same underlying comparison rule. assemble.py verifies every time and width, applies rational survival weights, rounds each band upwards and combines the sums with tail.py.

The text files containing panel data use units of 10^-12. In each row the first three entries give left time, right time and comparison width. The next integer is an upper charge before weighting. In final/driven.txt five columns give alternative upper charges, with the last column used in the proof. Logs in record provide the reference run. The order of concurrent progress messages can vary.
