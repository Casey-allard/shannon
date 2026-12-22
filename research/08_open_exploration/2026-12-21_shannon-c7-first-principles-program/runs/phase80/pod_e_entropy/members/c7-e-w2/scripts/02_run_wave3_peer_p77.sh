#!/bin/bash
# Phase77 Pod E w2 wave3: lifted from confirmed peer w1 new best
# R_phi .9515559318615896, D7015, rank7 pivots [0,1,2,3,4,6,11], bad0/823542.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-100}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt; }
rm -f outputs/logs/_exits_wave3.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave3.txt
C=outputs/00_peer_best_latest.json
run order_peer1 scripts/03_search_p77.py --role order_peer1 --candidate "$C" --seconds "$SECS" --seed 991001 &
run order_peer2 scripts/03_search_p77.py --role order_peer2 --candidate "$C" --seconds "$SECS" --seed 992002 &
run o_peer_ils scripts/02_order_mix.py --role ils --tag o_peer_ils --candidate "$C" --budget "$SECS" --seed 993003 &
run o_peer_anneal scripts/02_order_mix.py --role anneal --tag o_peer_anneal --candidate "$C" --budget "$SECS" --seed 994004 &
run o_peer_evo scripts/02_order_mix.py --role evo --tag o_peer_evo --candidate "$C" --budget "$SECS" --seed 995005 &
run o_peer_beam scripts/02_order_mix.py --role beam --tag o_peer_beam --candidate "$C" --budget "$SECS" --seed 996006 &
run anneal_peer scripts/03_search_p77.py --role anneal_peer --candidate "$C" --seconds "$SECS" --seed 997007 &
run colsa_peer scripts/03_search_p77.py --role colsa_peer --candidate "$C" --seconds "$SECS" --seed 998008 &
run colorder_peer scripts/03_search_p77.py --role colorder_peer --candidate "$C" --seconds "$SECS" --seed 999009 &
run single_sweep_peer scripts/08_single_sweep.py --candidate "$C" --seconds "$((SECS-5))" --modes both --polish-thresh 0.0004 &
run pcfA scripts/09_colfull.py --tag pcfA --candidate "$C" --cols "4,8,12,15,6,13,9,10,2,18" --seconds "$((SECS-5))" --polish-thresh 0.0004 --polish-above-thresh 0.0002 &
run pcfB scripts/09_colfull.py --tag pcfB --candidate "$C" --cols "0" --seconds "$((SECS-5))" --polish-thresh 0.0004 --polish-above-thresh 0.0002 &
run peer_poll scripts/04_peer_poll.py --seconds "$((SECS+20))" --interval 8 --filter 0.9615 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt
