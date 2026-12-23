# Stochastic transport of continuation prices in Robbins’ minimum rank problem

Elena Boguslavskaya · 23 December 2026

[Read the manuscript](Robbins_Stochastic_Transport.pdf) · [LaTeX source](Robbins_Stochastic_Transport.tex) · [Short numerical checks](Check_Robbins_Transport.py)

Theorem 1.1 gives the following computer-assisted bounds on the limiting minimum expected rank.

    2.303197478570 < V < 2.307882082619

Theorem 3.3 proves the sensitivity estimate using the nearest rejected observation. Lemmas 7.2 and 7.3 give the corrected estimates for dense histories. Section 8 describes which computations were rerun with the original solvers and which were checked independently.

## Complete verification package

Download the entire repository using **Code → Download ZIP** and extract it, or clone the repository. From the top-level directory run

```sh
cd Robbins_Transport
python3 assemble.py
```

The script joins all 31 parts in [package](package/) and verifies the original ZIP against its SHA-256 digest. It works offline with Python 3 and requires no additional packages. The complete file is 91,766,790 bytes.

```text
da38efa1e94c8672b084b77b1371dc9030cc153112fee04f4dd8165343184dc5  Robbins_Transport_Package.zip
```

The [PDF](Robbins_Stochastic_Transport.pdf) and [LaTeX source](Robbins_Stochastic_Transport.tex) in this directory include the revised introduction. The verification package retains the earlier manuscript and source alongside the original tests, programs, input data and run records. The numerical bounds are unchanged.

## Verification

For the short checks, run the following commands from this directory with Python assertions enabled.

```sh
python3 Check_Robbins_Transport.py > check.log
diff -u Short_checks.log check.log
```

The short tests cover analytical constants and the assembly of the final fractions. To regenerate the underlying numerical enclosures, extract the package into a fresh directory and read the enclosed instructions before starting the full calculation.

```sh
unzip Robbins_Transport_Package.zip -d replay
cd replay/Robbins_Transport
unzip Robbins_V_Full_Replay.zip
cd Robbins_V_Full_Replay
cat README.md
bash audit.sh all
```

The full calculation takes several hours on compatible 64-bit Linux hardware. It requires Bash, GNU utilities, Python with NumPy and SciPy, C++17 with signed 128-bit integers, about 10 GB of RAM and at least 8 GB of working space. The archived verification log is in `evidence/audit.log`.

To check the individual repository files before assembly, run `sha256sum -c SHA256SUMS` from this directory. To compile the manuscript, run `pdflatex Robbins_Stochastic_Transport.tex` until references stabilise.
