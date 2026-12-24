#!/bin/bash
# usage: run_all.sh OUTDIR      JOBS=2 processes by default
# 9 covering relations and their 9 mirror images (each integrated directly), then the C1 sign pass.
# Entries are source:target:MINM, MINM = margin demanded of conditions (i) and (iii).
cd "$(dirname "$0")"; make -s || exit 1
OUT=${1:-out}; mkdir -p "$OUT"; J=${JOBS:-2}; export OUT
B="H0:H1:0.15 H1:H2:0.5 H3:H4:0.5 H-1:H0:0.5 H4:sN1:0.3 H2:H3:0.5 H-2:H-1:0.5 N1:N1:0.5 N1:H-2:0.5"
L=""; for r in $B; do IFS=: read a b m <<<$r; sb=s$b; [ $b = sN1 ] && sb=N1; L="$L $a:$b:$m s$a:$sb:$m"; done
date > "$OUT/run.log"; rc=0
echo $L | tr ' ' '\n' | xargs -P$J -I{} bash -c 'IFS=: read a b m <<<{}; MINM=$m ./capd_check cover $a $b' > "$OUT/cover.log" 2>&1 || rc=1
echo $B | tr ' ' '\n' | xargs -P$J -I{} bash -c 'IFS=: read a b m <<<{}; ./capd_check c1 $a $b' > "$OUT/c1.log" 2>&1 || rc=1
./capd_check static > "$OUT/static.log" || rc=1
./capd_check center > "$OUT/center.txt" || rc=1
date >> "$OUT/run.log"
echo "PASS lines: cover $(grep -c '^COVER.* PASS ' "$OUT/cover.log")/18, c1 $(grep -c '^C1.* PASS ' "$OUT/c1.log")/9; exit $rc" | tee -a "$OUT/run.log"
exit $rc
