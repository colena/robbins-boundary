# The first threshold and the limiting value in Robbins’ minimum rank problem

Elena Boguslavskaya · 24 December 2026

[Paper](Robbins_Minimum_Rank.pdf) · [Source](Robbins_Minimum_Rank.tex) · [Numerical supplement](Robbins_Numerical_Supplement.pdf) · [Supplement source](Robbins_Numerical_Supplement.tex)

Theorem 1.1 gives the following computer-assisted estimates for the full-information problem.

    1.682743466135 < b < 1.687790904771
    2.303310003551 < V < 2.307881458138

The proof uses no external numerical price bound. The upper bound for V reported by sinana in version 1.2 is smaller. The present calculation improves the reported lower bound and narrows the interval for b. The two calculations have separate numerical dependencies.

## Where to find the argument

* Sections 1.4 and 1.5 give the historical comparison and the role of stochastic transport calculus.
* Sections 2 and 3 give the Bellman comparison, insertion in spacing and Poisson intensity coordinates, the sensitivity identity and the interpolation estimates.
* Sections 4 to 7 control histories containing several rejections.
* Sections 8.4 and 8.5 give the successive price calculations and the two tests at the boundary. The sign at 1.6844371759135 remains unresolved.
* Section 9 gives the finite-sample threshold comparison. The index m counts observations remaining after the first decision.
* Sections 9 and 10 of the supplement give the order of numerical substitution and the last 7040 acceptance panels.

## Reproduce the calculations

Clone this repository or download the whole repository as a ZIP and extract it. Run these commands from the repository root.

    cd Robbins_Joint
    python3 assemble.py
    unzip -q Robbins_Minimum_Rank_Verification.zip
    cd Robbins_Minimum_Rank_Verification
    sha256sum --quiet -c SHA256SUMS
    python3 check_endpoints.py > local.log
    diff -u short.log local.log

The assembler joins all 50 parts, verifies the SHA-256 digest and compares the two PDF files and both LaTeX files with the copies in the archive. The archive size is 147,652,003 bytes.

    179ae5a373db5ced92e629af4e8d9f3a2def74393584a865ad462d68bb27ccea  Robbins_Minimum_Rank_Verification.zip

The short calculation needs Python 3.10 or later. It recomputes the sensitivity tests, rank fractions and cutoff signs using stored bounds and panels. For the fuller check of the supplied numerical tables run the following command in a fresh extraction.

    bash audit12/run.sh check

For a complete regeneration use another fresh extraction and run

    bash audit12/run.sh all

See the README inside the assembled archive for dependencies and details. Full regeneration takes several hours. The large propagations were rerun with the original solvers. There are independent checks of selected calculations. The work is a computer-assisted proof and has not been formalised.

