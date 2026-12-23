# The initial Poisson cutoff

Run the calculation from this directory with assertions enabled.

    g++ -O3 -march=native -std=c++17 Rank.cpp -o Rank
    ./Rank > regenerated.log
    python3 check_first.py

The supplied Rank.log records standard output. Progress on standard error does not affect the calculation. The executable takes no data files or numerical bounds as inputs. It needs GNU C++ support for signed 128-bit integers and an arithmetic signed right shift. To check integer overflow during a slower rerun, add -ftrapv to the compiler options.

The printed price interval encloses a one-sided estimator. Only its right endpoint bounds the optimum. Its numerator and denominator are the last integers printed on the Numerator line. No claim is made that the optimum lies inside that printing interval. The decimal report lines display an intercept, a slope and the value of that line at the indicated trial abscissa. They are diagnostic. The calculation uses the signed fixed-point numbers before printing.

The short Python script checks the reported decimal arithmetic against the saved log and enumerates the relative-order probability used for the first arrival in a bin. It does not evaluate the dynamic programme. The executable recomputes the full certificate. A floating-point tie in the proposal step may change a policy on another platform. Each selected table is priced afresh. The final assertion checks the ceiling needed for the theorem.

The test concerns the empty-history cutoff in the unit Poisson strip. The price is that of continuing after a single fixed point. The lower bound for the fresh optimal expected rank plays no role.

For the main calculation the lower saving has numerator 303151690418035 and the schedule ceiling has numerator 12423873297976505, both at scale 2^52. The resulting numerator is 12120721607558470. The last short argument in the paper uses the same actions after moving the initial point a little to the left. It is checked by the Python script using only fractions.
