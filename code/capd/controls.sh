#!/bin/bash
# Negative controls: deliberately broken data; every line must say FAIL (except the one marked).
cd "$(dirname "$0")"; T=$(mktemp -d); trap 'rm -rf $T' EXIT
python3 - $T <<'P'
import json,sys
S='../hsets.json'
def w(n,f):
    H=json.load(open(S)); f(H); json.dump(H,open(f'{sys.argv[1]}/{n}.json','w'),indent=1)
w('thin', lambda H:H['H1'].update(half_widths_u_s=['0.008','0.0010']))   # sampled |s'| reaches 1.10
w('snug', lambda H:H['H1'].update(half_widths_u_s=['0.008','0.0012']))   # sampled |s'| reaches 0.92
w('wide', lambda H:H['H1'].update(half_widths_u_s=['0.025','0.0015']))   # image edges fall at |u|~0.89
w('over', lambda H:H['H-2'].update(center=H['N1']['center']))
P
export T
run(){ IFS='|' read -r name want cmd <<<"$1"; echo "[$name] expect $want: $(eval "$cmd" 2>&1 | grep -E 'COVER|STATIC disjoint' | cut -c1-190)"; }
export -f run
# (iii)/(ii)-type controls; DEPTH caps the bisection because a false relation can never succeed
printf '%s\n' \
 'H1 too thin, true max|s| 1.10: (iii)|FAIL|HSETS=$T/thin.json DEPTH=5 DS=5e-4 ./capd_check cover H0 H1' \
 'H1 a bit thinner, true max|s| 0.92|PASS|HSETS=$T/snug.json DS=5e-4 ./capd_check cover H0 H1' \
 'H1 too wide, image edges inside: (ii)|FAIL|HSETS=$T/wide.json DEPTH=1 DU=5e-4 ./capd_check cover H0 H1' \
 'relation not in graph N1=>H1|FAIL|DEPTH=1 ./capd_check cover N1 H1' \
 'relation not in graph H-2=>N1|FAIL|DEPTH=1 ./capd_check cover H-2 N1' \
 'H-2 moved onto N1: disjointness|FAIL|HSETS=$T/over.json ./capd_check static' \
 | sed 's/max|s|/max s/' | tr '\n' '\0' | xargs -0 -P${JOBS:-2} -I{} bash -c 'run "$1"' _ {}
