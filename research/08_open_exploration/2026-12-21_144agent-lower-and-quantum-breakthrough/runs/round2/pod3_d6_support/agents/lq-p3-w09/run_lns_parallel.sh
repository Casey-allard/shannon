#!/bin/bash
# Launch 8 parallel deterministic LNS workers from the M1120/M1119 base codes.
set -u
cd "$(dirname "$0")"
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
TIME="${1:-300}"
B1120=../../common/base/witness_d6_M1120.json
B1119=../../common/base/witness_d6_M1119.json
run() {
  tag="$1"; start="$2"; seed="$3"; kmax="$4"; loss="$5"; tries="$6"
  "$PY" -B -W error d6_lns.py --start "$start" --seed "$seed" --time "$TIME" \
    --tag "$tag" --kmax "$kmax" --lossprob "$loss" --maxtries "$tries" \
    > "lns_${tag}.log" 2>&1 &
}
run s101 "$B1120" 101 32 0.01 2
run s102 "$B1120" 102 24 0.03 2
run s103 "$B1120" 103 48 0.005 2
run s104 "$B1119" 104 32 0.02 2
run s105 "$B1119" 105 40 0.01 3
run s106 "$B1120" 106 16 0.04 1
run s107 "$B1120" 107 64 0.02 2
run s108 "$B1119" 108 28 0.02 3
wait
echo ALL_LNS_DONE
