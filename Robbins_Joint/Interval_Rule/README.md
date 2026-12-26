# Robbins' problem with an interval rule

This package evaluates one admissible policy for the planar Poisson minimum rank problem from an empty history. Section 8.9 of the [paper](https://github.com/colena/robbins-boundary/blob/main/Robbins_Joint/Robbins_Minimum_Rank.pdf) and Section 12 of the [numerical supplement](https://github.com/colena/robbins-boundary/blob/main/Robbins_Joint/Robbins_Numerical_Supplement.pdf) define the rule and prove the inequalities behind its upper charge. The resulting bound is V < 2.307044521245114.

## Reproduce the bound

On a 64-bit Linux system with Python 3.10 or later, GCC 14 or compatible C++20, OpenMP and unsigned 128-bit arithmetic, run the following command from this directory.

```sh
python3 -B verify.py
```

The main verification uses only the Python standard library. The original run used Python 3.12.16, GCC 14.2.0 on x86-64, eight OpenMP threads and MALLOC_ARENA_MAX=10. Allow at least 10 GiB of RAM, preferably 16 GiB, and some tens of minutes depending on the machine. On the same system you can also use the following steps.

```sh
python3 -B tests.py
python3 -B generate.py > input.txt
g++ -std=c++20 -O3 -march=native -ffp-contract=off -fopenmp run.cpp -o rule
OMP_NUM_THREADS=8 MALLOC_ARENA_MAX=10 ./rule < input.txt > replay.txt
diff -u stages.txt replay.txt
```

The coefficient file is generated without inputs. Its SHA-256 digest is 832237f9f10d6ab048b786130ebe244e93b07945aae34c24c3b6fcf0069685a1 with LF line endings. The policy calculation does not read a saved decision table, a comparison bound, the transcript, a pilot output or a price from another calculation. The driver compares the newly generated output to the supplied transcript after the computation. No numerical bound for a different rule is needed.

The five columns of stages.txt are the number of stages completed, number of live rows, cumulative upper charge, cumulative covered mass and number of processed rows. Charge and coverage have denominator 2^111. To check the exact identities and transcript arithmetic in seconds, run `python3 -B verify.py --logs`. This shorter check does not regenerate the forward calculation. To verify the package files themselves, run `sha256sum -c SHA256SUMS`.

## What to inspect

* generate.py constructs the calendar, integer coefficients, exact rank integrals, shifted singleton integrals and the schedule family for exits. It uses rational arithmetic and directed enclosures of exponentials.
* run.cpp defines the decisions from the fitted gap, including the label convention, applies upward integer pricing and aggregates states by low label and total occupancy. Use the stated floating-point options for reproducibility. Guide rounding affects action choices only.
* tests.py independently integrates the singletons using the shifted old point as integration variable, expands the ordinary incomplete beta integrals into finite polynomials, and checks the calendar and the coding of all seven positive labels.
* pilot is optional. Its simulation and least-squares fit were used to choose constants. These files and NumPy can be removed without changing the proof calculation.

## Credit

The moving-bin and uniform-order-statistic framework and several pricing techniques follow sinana, *Robbins' problem*, version 1.2, 16 December 2026, [Zenodo 25266731](https://doi.org/10.5281/zenodo.25266731), especially the policy specification accompanying Sections 35 and 44, available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The programs build on our separate implementation of the accounting. The conditional transport on rejection, the fitted gap, interval comparisons and labels, grid choices, menu and exit parameters are set out in the numerical supplement. These changes define a different rule. No endorsement is implied.

For the earlier work of E. Boguslavskaya see the [Robbins project repository](https://github.com/colena/robbins-boundary). No checkout or internet connection is required here.


For a single realised rejection, transport.py illustrates the descending conditional-quantile map and the within-bin comparison. Running it executes examples and coordinate-order checks. The pricing proof integrates the transition law directly and does not use this floating-point illustration.
