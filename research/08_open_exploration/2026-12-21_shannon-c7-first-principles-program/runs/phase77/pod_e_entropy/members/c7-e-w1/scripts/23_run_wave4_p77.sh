#!/bin/bash
# Phase77 Pod E w1: wave 4 (short, 210 s) -- focused deep order optimisation of
# the distinct-D structural codes nearest below the current D7721 best
# (D7569, D7553, D7609, D7617, D7577, D7561, D7015) + structural anneal
# around the current best. Usage: bash scripts/23_run_wave4_p77.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-210}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/newbest_candidate.json
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave4.txt; }
rm -f outputs/logs/_exits_wave4.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave4.txt
run w4_ils_D7569 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 775001 --candidate outputs/cand_D7569.json &
run w4_sa_D7569 scripts/02_order_mix.py --role sa --code current --candidate outputs/cand_D7569.json --tag w4_sa_7569 --budget "$SECS" --seed 775002 &
run w4_lahc_D7553 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 775003 --candidate outputs/cand_D7553.json &
run w4_ils_D7553 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 775004 --candidate outputs/cand_D7553.json &
run w4_lahc_D7609 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 775005 --candidate outputs/cand_D7609.json &
run w4_ils_D7617 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 775006 --candidate outputs/cand_D7617.json &
run w4_lahc_D7577 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 775007 --candidate outputs/cand_D7577.json &
run w4_sa_D7577 scripts/02_order_mix.py --role sa --code current --candidate outputs/cand_D7577.json --tag w4_sa_7577 --budget "$SECS" --seed 775008 &
run w4_lahc_D7015 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 775009 --candidate outputs/cand_D7015.json &
run w4_annealw scripts/03_search_p76.py --role annealw4 --seconds "$SECS" --seed 775010 --init-candidate "$BEST" --gauge --widepolish --wide-thresh 0.015 &
run w4_annealk scripts/03_search_p76.py --role annealk4 --seconds "$SECS" --seed 775011 --init-candidate "$BEST" --gauge --bigkick --widepolish --wide-thresh 0.015 &
run w4_colnew scripts/03_search_p76.py --role colorderg3 --seconds "$SECS" --seed 775012 --init-candidate "$BEST" --gauge &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave4.txt
