#!/bin/bash
# Phase77 Pod E w2: second deep wave, seeded from the new best ordered D7633
# code R_phi 0.9594114929005704 (R2 0.6098371161027778) found in wave1.
# 8 core workers + 4 exhaustive column-replacement workers.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-380}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave2.txt
run order1 scripts/03_search_p77.py --role order1 --seconds "$SECS" --seed 861001 &
run order2 scripts/03_search_p77.py --role order2 --seconds "$SECS" --seed 862002 &
run o_ils2 scripts/02_order_mix.py --role ils --tag o_ils2 --budget "$SECS" --seed 864004 &
run o_beam2 scripts/02_order_mix.py --role beam --tag o_beam2 --budget "$SECS" --seed 866006 &
run annealorder1 scripts/03_search_p77.py --role annealorder1 --seconds "$SECS" --seed 867007 &
run colsa1 scripts/03_search_p77.py --role colsa1 --seconds "$SECS" --seed 869009 &
run sweep_single_shear scripts/08_single_sweep.py --candidate outputs/best_overall.json --seconds "$SECS" --modes both --polish-thresh 0.0004 &
run peer_order scripts/05_peer_order.py --seconds "$SECS" --per-cand-seconds 4 --max-cands 40 --threshold 0.9615 &
run cf_col0 scripts/09_colfull.py --tag cf0 --cols "0" --seconds "$SECS" --polish-thresh 0.0003 --polish-above-thresh 0.00015 &
run cf_col8 scripts/09_colfull.py --tag cf8 --cols "8" --seconds "$SECS" --polish-thresh 0.0003 --polish-above-thresh 0.00015 &
run cf_colsB scripts/09_colfull.py --tag cfB --cols "2,17,13" --seconds "$SECS" --polish-thresh 0.0003 --polish-above-thresh 0.00015 &
run cf_small scripts/09_colfull.py --tag cfSmall --cols "20,7,5,16,3,12,9" --seconds "$SECS" --polish-thresh 0.0003 --polish-above-thresh 0.00015 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
