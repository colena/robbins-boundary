# The stopping boundary and limiting value in Robbins’ minimum rank problem

**Elena Boguslavskaya**

## Joint bounds for the first threshold and the limiting value · 26 December 2026

[Main paper](Robbins_Joint/Robbins_Minimum_Rank.pdf) · [LaTeX](Robbins_Joint/Robbins_Minimum_Rank.tex) · [Numerical supplement](Robbins_Joint/Robbins_Numerical_Supplement.pdf) · [Supplement LaTeX](Robbins_Joint/Robbins_Numerical_Supplement.tex)

[Full verification instructions](Robbins_Joint/) · [Interval-rule code](Robbins_Joint/Interval_Rule/) · [Standalone upper-bound package](Robbins_Joint/Robbins_Interval_Rule_Verification.zip)

Theorem 1.1 gives the computer-assisted bounds

    1.682934045841 < b < 1.687790904771
    2.303310003551 < V < 2.307044521245114

Section 1.4 compares deterministic bounds and reports simulation intervals separately. The main paper and supplement use consistent notation for stopping and continuation costs. The [complete package](Robbins_Joint/#assemble-and-check-the-complete-proof-package) contains both revised PDFs and sources. The numerical programs, inputs, tables and logs are unchanged.

The upper bound comes from a stopping rule that retains part of an earlier rejection cutoff. Section 8.9 proves the conditional transport lemma and describes the decisions. Section 12 of the numerical supplement gives the separate calculation of their expected cost. The rule uses its own decision function and shares the moving bins and method for pooling histories of sinana. No external numerical bound is used.

Theorem 2.4 relates a common shift of the rejected heights to the time and rank of selection. Corollary 2.5 recovers b and V from the sensitivity to a single rejection. The threshold bounds are unchanged. The sign of the residual at 1.6844371759135 remains undetermined.

The sections below document earlier versions. Their numerical results and verification scripts belong to the indicated versions.


## Revised manuscript and numerical verification · 23 December 2026

[Stochastic transport of continuation prices in Robbins’ minimum rank problem](Robbins_Transport/Robbins_Stochastic_Transport.pdf) · [LaTeX](Robbins_Transport/Robbins_Stochastic_Transport.tex) · [Complete verification package and instructions](Robbins_Transport/)

Theorem 1.1 gives the computer-assisted bounds **2.303197478570 < V < 2.307882082619**. The revised paper treats the limiting minimum expected rank. The initial threshold and the conditional estimates below belong to the earlier paper.

## Earlier boundary paper

[Read the paper](Robbins_Boundary.pdf) · [LaTeX source](Robbins_Boundary.tex)

With one unit of time left in the Poisson model, let `b` be the first acceptance threshold and `V` the minimum expected rank. Equivalently, `b` is the limit of the first uniform threshold multiplied by the number of observations still to come.

| Quantity | Strict lower bound | Strict upper bound | Basis |
| --- | ---: | ---: | --- |
| Initial threshold b | 1.6798216572 | 1.6914252 | Direct computation |
| Minimum expected rank V | 2.300215815278 | 2.307973170460 | Direct computation |
| Minimum expected rank V | 2.303166829435 | 2.307155773228 | Conditional on Sections 10 and 11 |

The midpoint of the threshold interval is 1.6856234286, with an absolute error below 0.0058017714. Both endpoints for the threshold use only the direct calculations. The conditional lower and upper bounds for V have different hypotheses.

## Check the results

Use a writable copy on x86-64 Linux with Bash, GNU core utilities and Python 3.11 or later. For the full direct calculation use GNU g++ with C++17 and 128-bit integer support. Keep assertions enabled. The direct calculations run offline. Check the manifest first, since the longer runs can rewrite tables.

```sh
sha256sum -c SHA256SUMS
bash run.sh quick
```

The short check assembles the direct bounds using the recorded results, tests the rounding at 17,976 moving endpoints and runs small examples with rational arithmetic. Compare its output with [quick.log](quick.log). The last price printed by the forward kernel is the price *before* the saving from changing the rule. The subtraction that gives 2.307973170460 is checked in [check.py](check.py).

To recompute the threshold, run `bash run.sh boundary`. This rebuilds the lower comparison, including the six costs for histories with one point, then runs both threshold tests. For all direct bounds, run `bash run.sh all` instead. This adds the forward calculation with 306,469,935 row visits and the improvement to the rule. Allow several GB of memory and working space. The calculations may take tens of minutes or longer.

The guide files hold coefficients used to choose feasible actions. The costs of those actions are bounded separately with directed arithmetic. Different machines may choose different actions. If the comparison with the recorded price fails, check the newly generated rule and its cost before using any endpoint.

## Conditional results

Run `bash run.sh conditional` to recompute the tail allowance, assemble the four sums in Proposition 10.1 and evaluate the projected saving in Section 11. See [the integral calculations](Conditional/integrals/README.md) for the panel data, code, additional dependencies and instructions for longer checks.

The four inequalities in Proposition 10.1 are assumptions. Recovering the totals from the saved rows checks the arithmetic. It leaves the validity of the underlying integral estimates to be established. The upper bound in Section 11 assumes the policy description and cost in [sinana, version 1.2](https://zenodo.org/records/25266731). The calculation here evaluates the improvement to that policy. Neither assumption enters the first two rows of the table.

## Where to find each calculation

| Path | Calculation |
| --- | --- |
| [rectangle.py](rectangle.py) | Three-observation example and finite rational recursion |
| [Lower](Lower/) | Bellman comparison, single-point costs, panel sums and tail allowance |
| [Opening](Opening/) | Lower threshold test at 1.6795, including the rounding check |
| [FirstCutoff](FirstCutoff/) | Upper threshold test from a feasible continuation after one rejection |
| [independent_upper](independent_upper/) | Forward policy evaluation and improvement on record offers |
| [Conditional](Conditional/) | Four conditional integral bounds and timing correction |
| [check.py](check.py) | Arithmetic for the stated endpoints and policy iteration estimate |

## Compile the paper

Use a current TeX Live distribution with the AMS classes and packages, Latin Modern, TikZ, booktabs, microtype, mathtools, geometry and hyperref. The bibliography and figure are in the source. Run the following command three times to resolve references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error Robbins_Boundary.tex
```

The proofs are computer-assisted. The software performs arithmetic and consistency checks without formal proof verification.
