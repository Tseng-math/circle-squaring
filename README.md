# Circle squaring with four isometries and five translations

**Tseng**

[Article](circle-squaring.pdf) · [LaTeX source](circle-squaring.tex)

A closed disk and a closed square of equal positive area require exactly four pieces under plane isometries and exactly five under translations. Four orientation-preserving isometries suffice. Both minima are attained by Borel pieces, and the five translation pieces can be chosen as finite Boolean combinations of $F_\sigma$ sets. The lower bounds allow arbitrary subsets. Both partitions include the boundaries.

## Reading the paper

Theorem 1.1 states the result. Proposition 2.1 gives a finite obstruction for any three isometries. In at least one direction, a set of at most 27 points admits no injection using the prescribed maps. When the three linear parts have the same determinant, 22 points suffice. Section 3 rules out four translations by a Fourier argument.

Section 4 gives the local rounding argument used in both constructions. Sections 5–8 treat translations and Sections 9–13 treat direct isometries. Section 14 relates the finite computations to the proofs in the text and appendices.

## Reproducing the finite verifications

Run the following command from the directory containing this file.

```sh
bash verification/verify.sh
```

The three groups can also be run independently.

| Command | Part of the proof | Results checked |
| --- | --- | --- |
| `bash verification/verify.sh lower` | Section 2 and Appendix A | Eight cases, 51,886,210 boxes visited, no unresolved leaves |
| `bash verification/verify.sh four` | Sections 9–10 and Appendix B | 679,616 configurations on 1,024 tiles, feasibility of the flows and connectivity of the required support |
| `bash verification/verify.sh five` | Sections 5–8 and Appendices C–G | 151,290 transportation tests on 17,564 configurations, 64 walk tiles and 14 time intervals |

A successful full run ends with `ALL CHECKS PASS`. Each group stops on a failed test. The computations establish the finite assertions identified in Section 14. The Fourier obstruction in Section 3 is independent of them.

### Requirements

Use 64-bit Linux with Bash, GNU coreutils, grep, diff, Python 3.10 or later and GNU C++ with C++17, C++20, OpenMP and 128-bit integers. The programs use only the Python standard library and the system C++ toolchain. No network access is required.

Allow 8 GiB of available memory and 1 GiB of temporary disk space. The verification is CPU-intensive. The default is four threads. To set the thread count, choose an integer from 1 through 8, for example

```sh
OMP_NUM_THREADS=8 bash verification/verify.sh
```

The driver checks [SHA256SUMS](verification/SHA256SUMS) before compiling. The checksums cover all source files, data tables and the driver in [verification/](verification/), including LF line endings. Executables and intermediate tables are created in a private temporary directory and removed on exit. To choose its location, set `TMPDIR` to a writable directory that permits execution.

### Data and numerical bounds

The lower bound uses no external data. The four-motion networks read [profile.txt](verification/four/profile.txt) and [adjustments.txt](verification/four/adjustments.txt). Appendix B specifies the keys and scales. The five-translation networks read [weights.txt](verification/five/weights.txt), whose directed edge types and integer weights are defined in Section 6.

The short-time computation gives a maximum integer upper bound of 54,454,282 for walks of length 44. The fourteen long-time contributions sum to 0.393663102. After incorporating the error estimates, the edge bound is 1.479, leaving a margin of 0.021 below the capacity of 1.5.

## Building the article

Use a current TeX Live installation with pdfLaTeX, AMS-LaTeX, Latin Modern, MathPazo, TikZ, microtype, hyperref, bookmark and the standard LaTeX extra packages. All figures and references are included in the single source file. Run pdfLaTeX three times to resolve the cross-references and the contents page.

```sh
pdflatex -halt-on-error circle-squaring.tex
pdflatex -halt-on-error circle-squaring.tex
pdflatex -halt-on-error circle-squaring.tex
```

**AI Disclosure:** The author selected the problem. AI developed the proof and wrote the manuscript.
