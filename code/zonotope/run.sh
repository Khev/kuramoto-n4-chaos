#!/bin/bash
# usage: run.sh c0|c1 [padded]     THREADS=2 by default
# c0: covering relations; c1: covering relations + derivative (cone) test.
# "padded" repeats the test with round-to-nearest plus one-ulp padding instead of directed rounding.
set -euo pipefail
cd "$(dirname "$0")"
kind=$1; pad=${2:-}
export D="${D:-$PWD/..}" OMP_THREAD_LIMIT="${THREADS:-2}" PYTHONDONTWRITEBYTECODE=1
F="-std=c++20 -Wall -O3 -frounding-math -fno-fast-math -ffp-contract=off -fopenmp -msse2 -mfpmath=sse"
[ "$pad" = padded ] && F="$F -DPADDED"
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cp prepare.py certify.cpp cones.hpp extend.py "$W"; cd "$W"
date
python3 prepare.py
src=certify.cpp
[ "$kind" = c1 ] && { python3 extend.py; src=extended.cpp; }
g++ $F $src -o check
./check
date
