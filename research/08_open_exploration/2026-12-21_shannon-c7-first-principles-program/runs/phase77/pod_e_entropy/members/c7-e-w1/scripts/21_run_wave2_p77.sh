#!/bin/bash
# Phase77 Pod E w1: wave 2 from the NEW BEST found in wave 1:
#   R_phi 0.9515559318615896, R2 0.5607088239707654, D 7015, rank 7,
#   pivots [0,1,2,3,4,6,11], bad 0/823542, source colorderg1 (random-gauge
#   column-replacement SA + order polish).
# All order workers now target the D7015 code directly (13_deep_order/
# 02_order_mix --candidate; 03_search --init-candidate), structural anneal/
# column SA and exhaustive sweeps start from it, and a wide 23,367-order audit
# is run on it. Usage: bash scripts/21_run_wave2_p77.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-360}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/newbest_candidate.json
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave2.txt
run o_sa_new scripts/02_order_mix.py --role sa --code current --candidate "$BEST" --tag o_sa_new --budget "$SECS" --seed 773001 &
run o_ils_new scripts/02_order_mix.py --role ils --code current --candidate "$BEST" --tag o_ils_new --budget "$SECS" --seed 773002 &
run o_evo_new scripts/02_order_mix.py --role evo --code current --candidate "$BEST" --tag o_evo_new --budget "$SECS" --seed 773003 &
run deep_lahc_new scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 773004 --candidate "$BEST" &
run deep_ils_new scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 773005 --candidate "$BEST" &
run deep_wide_new scripts/13_deep_order.py --role wideB --seconds "$SECS" --seed 773006 --candidate "$BEST" &
run order_ils_new scripts/03_search_p76.py --role order1 --seconds "$SECS" --seed 773007 --init-candidate "$BEST" --widepolish &
run order_sa_new scripts/03_search_p76.py --role order2 --seconds "$SECS" --seed 773008 --init-candidate "$BEST" --widepolish &
run anneal_new1 scripts/03_search_p76.py --role annealr1 --seconds "$SECS" --seed 773009 --init-candidate "$BEST" --gauge --widepolish &
run annealk_new scripts/03_search_p76.py --role annealk1 --seconds "$SECS" --seed 773010 --init-candidate "$BEST" --gauge --bigkick --widepolish &
run colnew scripts/03_search_p76.py --role colorderg2 --seconds "$SECS" --seed 773011 --init-candidate "$BEST" --gauge &
run sweep_new scripts/08_single_sweep.py --candidate "$BEST" --seconds "$SECS" --modes both --polish-thresh 0.0004 &
run colfull_new scripts/09_colfull.py --candidate "$BEST" --tag cfNew --seconds "$SECS" --cap 2000 --polish-thresh 0.0003 --polish-above-thresh 0.00015 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
