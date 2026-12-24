# Four Kuramoto oscillators can be chaotic: a computer-assisted proof

**Author:** Kevin P. O'Keeffe (Starling Research Institute, Seattle, WA 98112, USA)  
**Zenodo DOI:** [10.5281/zenodo.25604784](https://doi.org/10.5281/zenodo.25604784)  
**License:** CC BY 4.0 (manuscript and figures); GNU GPL v3.0 (verification code in `code/`, compatible with CAPD)

## Abstract

Simulations suggest that as few as four coupled oscillators can be chaotic: in the Kuramoto model of synchrony, they drift past one another, never settling or repeating. With three or fewer, chaos is impossible. But a simulation follows an orbit only approximately and for a finite time, whereas chaos concerns exact orbits over all time, and to our knowledge there has been no rigorous proof of chaos in the all-to-all Kuramoto model with distinct frequencies. Here we prove it for four oscillators with evenly spaced natural frequencies and one coupling strength. The model has two unstable, mirror-image periodic patterns of the phase gaps. For any list of positive whole numbers, however irregular, some initial phases keep the gaps near the first pattern for the first number of successive meetings of the middle pair, near the second for the next, and so on. Two independent programs bound truncation and rounding errors and verify the covering relations that imply positive entropy; one also verifies the derivative bound used for uniqueness and transversality. These orbits require particular initial phases; whether typical initial phases also lead to chaos remains open.

## Archive contents

- `main_n4_chaos.pdf` — Compiled preprint (12 pages, 6 figures, 3 tables).
- `submission_n4_chaos.tar.gz` — Self-contained arXiv LaTeX source bundle (`main.tex` and 7 vector PDF figures in `figs/`).
- `code/` — Exact parallelogram data (`hsets.json`), purpose-built C++ zonotope interval integrator (`zonotope/`), independent CAPD 6.1 checker (`capd/`), expected verification logs (`expected/`), `LICENSE` (GPL-3.0), and `SHA256SUMS`.
- `ABSTRACT.txt`, `METADATA.txt`, `CITATION.cff` — Plain-text abstract, submission metadata, and citation file.
- `README.md` — This file.

## Reproducibility & verification overview

Verify file integrity first:

```bash
cd code
sha256sum -c SHA256SUMS
```

### 1. Purpose-built zonotope integrator (`code/zonotope/`, no external dependencies)

Requires x86-64 Linux, `g++` with C++20 and OpenMP, and Python 3 (standard library only):

```bash
cd code/zonotope
python3 graph.py        # exact arithmetic entropy of the covering graph
./run.sh c0             # disjointness + 9 covering relations (seconds)
./run.sh c0 padded      # second rounding scheme (< 1 min)
./run.sh c1             # adds full derivative / cone inequality (< 1 min)
./run.sh c1 padded      # second rounding scheme (several minutes)
```

### 2. Independent CAPD 6.1 checker (`code/capd/`)

Requires CAPD 6.1 (see `code/capd/INSTALL.md` for exact commit and build instructions):

```bash
cd code/capd
export CAPD=/path/to/capd-config
JOBS=2 ./run_all.sh out               # all 18 coverings directly, disjointness, derivative signs
JOBS=2 ./controls.sh                  # 6 control inputs (5 must FAIL, 1 must PASS)
python3 float_check.py out/center.txt # nonrigorous comparison (numpy, scipy)
```

See `code/README.md` for full details, naming conventions, and expected log comparisons.
