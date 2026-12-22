#!/bin/bash
# Phase71 w1 wave 1: deep multi-start direct search + 2 order-SA workers + lifter.
set -u
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECONDS_MAIN=${1:-390}
SECONDS_KICK=${2:-240}
$PY -B -W error scripts/03_search_n18.py --seconds "$SECONDS_MAIN" --roles 0,1,2,3 --tag phase71_w1_wave1 > outputs/wave1_direct.log 2>&1 &
P1=$!
$PY -B -W error scripts/03_search_n18.py --seconds "$SECONDS_KICK" --roles 6 --tag phase71_w1_kick > outputs/wave1_kick.log 2>&1 &
P2=$!
$PY -B -W error scripts/04_order_sa.py --seconds $((SECONDS_MAIN+10)) --seed 2026127188 --name w8 --publish 1 > outputs/wave1_order_w8.log 2>&1 &
P3=$!
$PY -B -W error scripts/04_order_sa.py --seconds $((SECONDS_MAIN+10)) --seed 2026127199 --name w10 --publish 0 > outputs/wave1_order_w10.log 2>&1 &
P4=$!
$PY -B -W error scripts/05_lift_peers.py --seconds "$SECONDS_MAIN" > outputs/wave1_lift.log 2>&1 &
P5=$!
wait $P1 $P2 $P3 $P4 $P5
echo WAVE1_DONE
