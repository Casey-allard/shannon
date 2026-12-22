#!/bin/bash
# Phase83 Pod E w2 run script (fresh seeds 830001-830008). Usage: bash run_wave.sh [seconds]
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECS=${1:-200}; LOG=outputs/logs; mkdir -p $LOG outputs/states outputs/queue
$PY -B -W error 01_verify_baseline.py 110 > $LOG/01_baseline.log 2>&1 &
$PY -B -W error 03_search.py --role sa1 --kind sa --seed 830001 --seconds $SECS --t0 0.004 --t1 0.0002 --cycle 50 --colmode uniform > $LOG/sa1.log 2>&1 &
$PY -B -W error 03_search.py --role sa2 --kind sa --seed 830002 --seconds $SECS --t0 0.002 --t1 0.0001 --cycle 50 --colmode boundary > $LOG/sa2.log 2>&1 &
$PY -B -W error 03_search.py --role sa3 --kind sa --seed 830003 --seconds $SECS --t0 0.008 --t1 0.0003 --cycle 50 --colmode critical > $LOG/sa3.log 2>&1 &
$PY -B -W error 03_search.py --role ils1 --kind ils --seed 830004 --seconds $SECS --batch 30 --cap 700 > $LOG/ils1.log 2>&1 &
$PY -B -W error 03_search.py --role ils2 --kind ils --seed 830005 --seconds $SECS --batch 24 --cap 300 > $LOG/ils2.log 2>&1 &
$PY -B -W error 03_search.py --role sweep1 --kind sweep --seed 830006 --seconds $SECS --cols 4,9,12 > $LOG/sweep1.log 2>&1 &
$PY -B -W error 03_search.py --role shear1 --kind shear --seed 830007 --seconds $SECS > $LOG/shear1.log 2>&1 &
$PY -B -W error 03_search.py --role kick1 --kind kick --seed 830008 --seconds $SECS > $LOG/kick1.log 2>&1 &
wait
$PY -B -W error 05_collect.py
$PY -B -W error 06_write_docs.py
