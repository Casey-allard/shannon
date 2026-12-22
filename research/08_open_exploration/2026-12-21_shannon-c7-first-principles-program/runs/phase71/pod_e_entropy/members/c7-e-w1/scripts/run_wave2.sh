#!/bin/bash
# Phase71 w1 wave 2: fresh-seed direct search, 2 order-SA workers, exhaustive
# polish, exhaustive sign/scale scan, and exhaustive same-row double-entry
# pair-edit workers, all warm-started from the wave-1 aggregate best.
set -u
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
S2=${1:-330}
$PY -B -W error scripts/03_search_n18.py --seconds "$S2" --roles 0,1,2,3 --seed-offset 5000 --tag phase71_w1_wave2 > outputs/wave2_direct.log 2>&1 &
P1=$!
$PY -B -W error scripts/04_order_sa.py --seconds $((S2+10)) --seed 2026127288 --name w8 --publish 1 > outputs/wave2_order_w8.log 2>&1 &
P2=$!
$PY -B -W error scripts/04_order_sa.py --seconds $((S2+10)) --seed 2026127299 --name w10 --publish 0 > outputs/wave2_order_w10.log 2>&1 &
P3=$!
$PY -B -W error scripts/08_polish.py > outputs/wave2_polish.log 2>&1 &
P4=$!
$PY -B -W error scripts/10_sign_scan.py --seconds "$S2" --name w18 --random 800 --seed 2026127322 > outputs/wave2_signscan.log 2>&1 &
P5=$!
$PY -B -W error scripts/10_pair_edits.py --rows 0,1 --name w12 --seconds "$S2" > outputs/wave2_pair_w12.log 2>&1 &
P6=$!
$PY -B -W error scripts/10_pair_edits.py --rows 2,3 --name w13 --seconds "$S2" > outputs/wave2_pair_w13.log 2>&1 &
P7=$!
$PY -B -W error scripts/10_pair_edits.py --rows 4,5 --name w14 --seconds "$S2" > outputs/wave2_pair_w14.log 2>&1 &
P8=$!
wait $P1 $P2 $P3 $P4 $P5 $P6 $P7 $P8
echo WAVE2_DONE
