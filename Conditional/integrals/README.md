# Conditional lower bound for Robbins’ problem

This directory reconstructs four numerical inputs to the lower bound for the empty history. It can be used on its own. All panel times are reciprocal remaining times. Table entries for times, comparison widths and charges are integers in units of 10^−12 unless otherwise indicated.

Run these commands from this directory, with assertions enabled. The first uses only Python 3.11 or later. The others require Bash, GNU utilities and NumPy. For compiled checks use x86-64 Linux and GNU g++ with C++17 and 128-bit integers. No network access is required.

| Command | Scope |
| --- | --- |
| `python3 -B check.py` | Check the grids, reweight all panels using rational arithmetic, and assemble the four inputs. |
| `bash run.sh audit` | Also rebuild the arrival allowance and the 144 dense-history deductions. |
| `bash run.sh sample` | Also compile the kernels and test panel 72, indexed from zero, in each of eleven tables. |
| `JOBS=2 bash run.sh panels` | Recompute those eleven tables in full, including the record credits, probability tables and energy calculation. Allow several hours and several GB of working space. |

The compiled checks write to `build/`. The two longer modes compare numerical output with the supplied tables. A complete run of `panels` has not been tested in this distribution.

## Calculation

* **Acceptance** gives 6,052,427,570. In `accept/`, the final column of `base.txt` is the full-panel estimate. Apply the savings for the first 75 panels and take the minimum with the available full-panel alternatives. Compare each complete result with the weighted sum over its subdivisions, using the smaller applicable charge from `time.txt` and `rows.txt` on each piece. Round upward once per dyadic band.
* **Rejection through 16** gives 23,564,256,839. For each of 1,232 panels, take the minimum last column in `reject/{basic,refined,tree}.txt`, subtract the largest fourth column in `reject/{credits,six,wide}.txt` and add the last column of `reject/sharper.txt`. Round upward by band.
* **Rejection from 16 to 128** gives 539,001,681. The 144 energy ceilings in `dense/energy.txt` sum to 539,926,589. The weighted deduction from `dense/dense.txt` rounds down to 924,908.
* **First-arrival credit** gives 1,544,262. Weight both savings in `arrival/rows.txt` over 512 panels and round their joint sum down.

With the separate analytic remainder 0.000012362070014, subtract the first three charges from 7/3, add the credit and subtract the remainder. This gives a conditional lower bound greater than 2.303166829435.

## Scope of verification

The values above are conditional on the validity of the comparison inequalities and input enclosures. Even the longest command treats the following as supplied inputs.

* In `accept/`, the complete-panel base estimates, their four savings tables and four alternatives for the last 144 panels, the singleton offsets in `prices.txt` (units of 10^−6) and the two-mark estimates in `pairs.txt`.
* The action tables in `shared/`, the terminal schedules and high-offer plans in `reject/`, and the fourth column of `sharper.txt` used as a competing upper bound.
* The fresh-rank floors in the kernels, the comparison tables `dense/{earlycells,latecells}.txt` and the analytic remainder.

These checks isolate the numerical assumptions. They do not establish those inputs independently or certify the implementation formally.
