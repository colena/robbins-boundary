# The first threshold and the limiting value in Robbins’ minimum rank problem

Elena Boguslavskaya · 25 December 2026

[Paper](Robbins_Minimum_Rank.pdf) · [LaTeX](Robbins_Minimum_Rank.tex) · [Numerical supplement](Robbins_Numerical_Supplement.pdf) · [Supplement LaTeX](Robbins_Numerical_Supplement.tex) · [Updated calculations](Robbins_Verification_Addendum.zip)

Theorem 1.1 gives the following computer-assisted estimates for the full-information problem.

    1.682934045841 < b < 1.687790904771
    2.303310003551 < V < 2.307881458138

No external numerical price bound enters the proof. Section 1.4 compares these estimates with the literature. The earlier upper bound for V reported by sinana in version 1.2 is smaller. The sign at the interior trial height 1.6844371759135 is still undetermined.

## What changed

* Theorem 2.4 gives the derivative of the optimal cost when all old heights move together. Corollary 2.5 recovers the initial threshold and expected rank from the one-mark sensitivity. Finding that sensitivity remains a history-dependent problem.
* Proposition 7.4 transports survival probabilities and first moments of counts. Section 8.5 uses these quantities to price adaptive continuations. The lower endpoint for b increases by 0.000190579706. The other three endpoints are unchanged.
* Theorem 9.1 strengthens the lower estimate for the scaled finite-sample gap to 1.18761. The revised proof on page 38 uses the rescaled old height x/B and bounds the extra cost of lowering it from x/m.
* Section 11 of the supplement and the two notes in the updated calculations give the new comparisons. The earlier floors in Section 9 of the supplement are retained as intermediate results.

## Check the complete package

Clone or download the repository. From the repository root run these commands on 64-bit Linux with Bash, GNU coreutils, diffutils, unzip and Python 3.10 or later. Use a fresh directory and keep assertions enabled.

    cd Robbins_Joint
    sha256sum --quiet -c SHA256SUMS
    python3 assemble.py
    unzip -q Robbins_Minimum_Rank_Verification.zip
    cd Robbins_Minimum_Rank_Verification
    bash verify.sh

The assembler joins the 50 binary parts. The archive preserves the original paper and source at commit 8396d60. Use the PDF and LaTeX linked above for the correction to Theorem 9.1. The assembler verifies the archive digest, both archived manuscript hashes, the numerical supplement and the updated calculations. The numerical results are unchanged. The archive has 149,554,489 bytes.

    7d8adeef3470d86a39e859008dbecd85e2199f51f43928afc4debf12232bb27a  Robbins_Minimum_Rank_Verification.zip

The short check first confirms the earlier results in short.log. It then checks the conditional switching and adaptive tables and matches the shared inputs to the earlier package. The last lines give the revised bounds. To check only the new calculations with their bundled inputs, download Robbins_Verification_Addendum.zip, extract it and run bash verify.sh from its Revision directory.

## Regeneration

To regenerate the changed numerical calculations and test their links to the earlier data, use the following command from the extracted full package.

    JOBS=6 bash verify.sh all

For the original calculation through Section 10 of the supplement use another clean extraction. The first command below checks stored tables. The second rebuilds the numerical chain and takes several hours. Choose one per extraction.

    bash audit12/run.sh check
    bash audit12/run.sh all

The archive README gives dependencies and detailed instructions. The proof also requires the analytical estimates in the manuscript, supplement and notes. Reproducing the computations does not rule out a shared implementation error.
