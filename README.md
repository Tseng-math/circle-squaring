# The minimum number of pieces in circle squaring by translations

**Tseng**

[Read the paper](circle-squaring.pdf) · [LaTeX source](circle-squaring.tex)

The manuscript gives a computer-assisted proof that a closed disk and a closed square of equal positive area require exactly five pieces when only translations are allowed. The partitions include every boundary point. The construction uses choice and makes no measurability claim.

## Verify the finite part of the proof

Run from the repository root on a 64-bit Linux system with Python 3.10 or later, GNU C++ with C++20, OpenMP and 128-bit integers, and at least 8 GiB of available memory. The full run is CPU-intensive. It needs no network access, third-party Python packages or optimization solver.

```sh
python3 checks/verify.py --workers 4
```

The driver verifies SHA-256 digests, checks the rational bounds and compiles the C++ programs in a temporary directory. The supplied [weight table](checks/weights.txt) is required. Keep the files in `checks/` unchanged, including their LF line endings.

| Check | Expected result |
| --- | ---: |
| Local configurations | 17,564 |
| Transportation networks | 151,290 |
| Long-time sum in units of 10⁻⁹ | 393,663,102 |
| Maximum 44-step weight in units of 10⁻⁶ | 54,454,282 |

A successful full run ends with `ALL CHECKS PASS`. Use `--workers N` for 1 to 8 threads. The optional `--quick` flag checks only the constants and local transportation.

## Build the PDF

Use a recent TeX Live installation with pdfLaTeX, AMS-LaTeX, Latin Modern, PSNFSS (MathPazo), TikZ and the standard LaTeX extra packages. The figures and bibliography are embedded in the single source file.

```sh
pdflatex -halt-on-error circle-squaring.tex
pdflatex -halt-on-error circle-squaring.tex
pdflatex -halt-on-error circle-squaring.tex
```

**AI Disclosure:** The author selected the problem. AI developed the proof and wrote the manuscript.
