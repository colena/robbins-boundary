# The first threshold and the limiting value in Robbins’ minimum rank problem

Elena Boguslavskaya · 26 December 2026

[Main paper](Robbins_Minimum_Rank.pdf) · [LaTeX](Robbins_Minimum_Rank.tex) · [Numerical supplement](Robbins_Numerical_Supplement.pdf) · [Supplement LaTeX](Robbins_Numerical_Supplement.tex)

Theorem 1.1 gives the following computer-assisted bounds.

    1.682934045841 < b < 1.687790904771
    2.303310003551 < V < 2.307044521245114

Section 1.4 distinguishes deterministic bounds from simulation intervals. The manuscript and supplement now use the same notation for the reference stopping advantage, trial rule and test heights. All numerical programs, inputs, tables and execution records are unchanged from [the preceding revision](https://github.com/colena/robbins-boundary/commit/4dd7889d3a1d13b830681a26e3144291a118ff18).

## The upper bound

[Interval rule and source code](Interval_Rule/) · [Standalone verification ZIP](Robbins_Interval_Rule_Verification.zip)

Section 8.9 of the paper and Section 12 of the supplement give the stopping rule and its verification. When a bin contains one rejected observation, a label records a lower endpoint of its possible position. Lemma 8.1 transports the ordered points back to uniform coordinates after another rejection. The fitted continuation gain guides the choice of actions. A separate forward calculation bounds the expected rank from the empty history. Equation (8.4) takes expectations under the trial rule. Sections 12.1 and 12.6 of the supplement distinguish the precomputed time used for decisions from the realised time integrated in the verification.

The calculation visits 6,151,369,257 rows in 36 stages. Its upper charge is 5989430010080493385456808119976503 divided by 2^111. The verification uses no numerical estimate from another policy. The paper credits sinana’s moving bins and method for pooling histories. The comparison in Section 1.4 concerns upper and lower bounds for the optimal value. The sign at the trial height 1.6844371759135 remains open.

To check the new calculation alone, use this directory or extract the standalone ZIP. Run the first two commands to check the recorded arithmetic, then the third to regenerate all coefficients and replay every stage.

    cd Interval_Rule
    python3 -B verify.py --logs
    python3 -B verify.py

See [the program notes](Interval_Rule/README.md) for the compiler and resource requirements. The simulation used to choose the coefficients is optional.

## Assemble and check the complete proof package

Start in this directory in a fresh download or clone. Use 64-bit Linux, Bash, GNU coreutils, diffutils, unzip and Python 3.10 or later with assertions enabled.

    sha256sum --quiet -c SHA256SUMS
    python3 assemble.py
    unzip -q Robbins_Minimum_Rank_Verification.zip
    cd Robbins_Minimum_Rank_Verification
    bash verify.sh

The assembler joins 50 binary parts and verifies the archive of 149669178 bytes. It compares the papers and sources, the [threshold addendum](Robbins_Verification_Addendum.zip) and the interval-rule files to the copies in the archive. The SHA-256 digest is

    f785e470a05082cf2b4abe529e865f01a6956178ee5268a6737475eec8e13e28  Robbins_Minimum_Rank_Verification.zip

The short check runs the saved-table arithmetic. The historical logs give intermediate values, including the earlier rank ceiling 2.307881458138. The last two lines give the current intervals. The threshold addendum is preserved as issued on 25 December. The upper bound in that historical package is superseded by Section 12 of the supplement.

## Full numerical reproduction

In the extracted full package, regenerate the switching and adaptive calculations in Section 11 and the interval rule in Section 12 with

    JOBS=6 OMP_NUM_THREADS=8 bash verify.sh all

On a separate clean extraction, regenerate the earlier calculations with

    bash audit12/run.sh all

The full historical run takes several hours. The archive README gives requirements and instructions. Reproduction checks the programs and saved results. The analytical inequalities in the texts are also part of the proof.

## Reading the paper

* Theorem 2.4 gives the derivative under a common translation of rejected heights. Corollary 2.5 recovers both constants from the sensitivity to one old point.
* Proposition 7.4 and Section 8.5 evaluate adaptive continuations for the lower bound on the first threshold. Section 11 of the supplement gives the numerical details.
* Sections 8.6–8.8 give an earlier comparison based on rejection losses. Section 8.9 proves the final upper bound directly. Theorem 9.1 gives the finite-sample estimate.
* For either PDF run pdflatex three times on the corresponding source, using the AMS classes, Latin Modern, booktabs, mathtools, microtype, geometry and hyperref.

