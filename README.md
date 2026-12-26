# Maximum image disks in gravitational lensing

The [research note](proof.pdf) asks for the sharp asymptotic radius of a disk of sources with 5n−5 regular images from a single lens of total mass one. It gives a uniform constructive lower bound on a sequence of sizes and a general upper bound. The constants differ. The lower bound uses staggered concentric polygons and a central mass. The image count concerns geometric optics.

## Reproduce

Run `sh run.sh` from a local copy and compare with [output.txt](output.txt). Tested with Python 3.12.3, python-flint 0.9.0, mpmath 1.3.0, NumPy 2.5.5 and SciPy 1.18.1. The main checker needs only python-flint. Build the figure from this directory using `python3 -B figure.py` with Matplotlib 3.11.2. Use `latexmk -pdf proof.tex` to build the note.

## Check a new family of examples

Run `python3 -B verify.py your-file.json`. Use [certificates.json](certificates.json) as a template. The input is a nonempty array of records. Each must satisfy the following constraints.

* M is an integer at least three. All other numbers are rational pairs of integers [numerator, positive denominator].
* L is the scaled spacing, W the half-width allowed in log radius, with 0 < 2W < L. The positive fraction F bounds N/m from above.
* interior and edge give [l,r,h] in Section 7, with −W ≤ l < r ≤ W and 0 < h < π/2. For interior we also require l > 0. The angular centers and reflections are fixed.
* radius gives C and slack gives the common strict face bound S. Both must be positive. All six model face minima must exceed S, and the sum of the four force error bounds must be below S.

Each successful row certifies the disk of radius C/m in the lens of Sections 6–9 for *all* integers m ≥ M and 1 ≤ N ≤ Fm, conditional on the analytic proof. A failed check can reflect conservative estimates or finite enclosure precision. The checker is intended for trusted local inputs of reasonable size.

The file [audit.md](audit.md) describes the scope and checks. See [log.md](log.md) and [actions.jsonl](actions.jsonl) for a selected development history.

The independent script `python3 -B refine.py` checks the stronger fixed parameters in Section 11 by bounding the errors on smaller portions of each angular face. It also tests three larger claims. This script uses the model formulas in verify.py but does not use the JSON records.
## Attribution and terms

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, calculations, code, checks and writing.

Text, figures and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
