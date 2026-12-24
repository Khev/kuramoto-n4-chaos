# Chaos in the four-oscillator Kuramoto model: certificates

Computer-assisted part of "Four Kuramoto oscillators can be chaotic: a computer-assisted proof" (K. P. O'Keeffe).

The system is theta_i' = omega_i + (K/4) sum_j sin(theta_j - theta_i) with omega = (-1, -1/3, 1/3, 1) and K = 23/20.
The programs verify Proposition 1 of the paper: sixteen small parallelograms ("h-sets") on the section theta_3 = theta_2 are disjoint,
the first-return map is defined on all of them, and it satisfies the covering relations

    N1 => N1,   N1 => H-2 => H-1 => H0 => H1 => H2 => H3 => H4 => sN1

and their mirror images. With the arguments in the paper's appendices this gives topological entropy > 0.0163 for the time-one flow.
**Nothing here shows that the numerically observed attractor is chaotic.**

| Folder or file | Contents |
|---|---|
| `hsets.json` | the sixteen parallelograms, as exact decimal strings (the only input) |
| `zonotope/` | purpose-built C++ interval integrator, plus exact rational checks in Python |
| `capd/` | independent check with the CAPD library |
| `expected/` | output of both, produced from the files in this folder |
| `SHA256SUMS` | checksums of all files |

Naming: the code indexes oscillators 0..3 (the paper uses 1..4). The code's p1, p2, p3 (or x, g, z) are the paper's phi_1, phi_2, phi_3.
A leading `s` means the mirror image sigma, so `sN1` is sigma(N_1).

## 1. Purpose-built program (no dependencies)

Needs x86-64 Linux, g++ with C++20 and OpenMP, and Python 3 (standard library only). Tested with g++ 13.3.

```bash
cd zonotope
python3 graph.py        # entropy of the graph, exact arithmetic (instant)
./run.sh c0             # disjointness and covering relations (seconds)
./run.sh c0 padded      # the same with a second rounding scheme (under a minute)
./run.sh c1             # adds the derivative inequality (under a minute)
./run.sh c1 padded      # the same with the second rounding scheme (several minutes)
```

`THREADS=4 ./run.sh ...` uses four threads (default 2, maximum 4). Every check is an assertion: a failure aborts with a nonzero exit code.
A successful run prints eight sources and nine arrows. For each arrow, `exit min` must exceed 1, `strip |s| max` must be below 0.9, and
(for `c1`) `contraction` must be below 0.95. Compare with `expected/zonotope_*.log` and `expected/graph.log`; only dates and wall times should differ.

## 2. CAPD program

Needs CAPD 6.1; `capd/INSTALL.md` gives the exact commit and build commands.

```bash
cd capd
export CAPD=/path/to/capd-config      # default: ~/opt/capd/install/bin/capd-config
JOBS=2 ./run_all.sh out               # 18 coverings, derivative signs, disjointness (minutes)
JOBS=2 ./controls.sh                  # six control inputs: five must FAIL, one must PASS
python3 float_check.py out/center.txt # nonrigorous comparison (needs numpy, scipy)
```

The last line must read `PASS lines: cover 18/18, c1 9/9; exit 0`. In `cover.log`, `i`, `ii`, `iii` are margins: `ii` is min|U| - 1 on the ends, and
`iii` is 1 - max|S| where |U| <= 1. All must be positive. Compare with `expected/capd/`. The order of lines may differ.
`sample_margins.py H0:H1` prints a nonrigorous estimate of the true margins.

## Which program checks what

| Statement | zonotope | CAPD |
|---|---|---|
| parallelograms disjoint | yes (rational arithmetic) | yes (intervals) |
| return map defined, return time < 12.782 | yes | yes |
| covering relations | 9, the rest by symmetry | all 18 directly |
| derivative inequality (uniqueness, saddles, transversality) | yes | sign of one entry only |

## Provenance

`certify.cpp`, `prepare.py`, `graph.py` and `cones.hpp` are the verified originals, unchanged. `extend.py` is changed in one line: it reads the exact decimal
data directly, where the original enclosed two floating-point versions of it as well. In `capd/` only file paths and job counts were changed. All logs in
`expected/` were regenerated from this folder.
See the paper's "Use of AI tools" section for who wrote what.

## License

All verification code, scripts, and data in this directory are distributed under the GNU General Public License v3.0 (see `LICENSE`), which is compatible with CAPD (GPL-licensed).
