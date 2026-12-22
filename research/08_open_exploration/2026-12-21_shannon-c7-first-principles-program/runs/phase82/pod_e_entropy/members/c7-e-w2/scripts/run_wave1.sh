#!/bin/bash
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
FLAGS="-B -W error"
mkdir -p outputs/logs outputs/states outputs/queue
$PY $FLAGS scripts/02_search.py --role sa1 --kind sa --seed 82001 --seconds 50 --t0 0.35 --t1 0.008 --cycle 40 > outputs/logs/sa1.log 2>&1 &
$PY $FLAGS scripts/02_search.py --role sa2 --kind sa --seed 82002 --seconds 50 --t0 0.15 --t1 0.004 --cycle 30 > outputs/logs/sa2.log 2>&1 &
$PY $FLAGS scripts/02_search.py --role sa3low --kind sa --seed 82003 --seconds 50 --t0 0.04 --t1 0.0008 --cycle 25 > outputs/logs/sa3low.log 2>&1 &
$PY $FLAGS scripts/02_search.py --role ils1 --kind ils --seed 82004 --seconds 50 --batch 32 > outputs/logs/ils1.log 2>&1 &
$PY $FLAGS scripts/02_search.py --role beam1 --kind beam --seed 82005 --seconds 50 --beam 2 --expand 8 > outputs/logs/beam1.log 2>&1 &
$PY $FLAGS scripts/02_search.py --role colfull1 --kind colfull --seed 82006 --seconds 50 --full-cap 100 --samples 8 --sparse-cap 16 > outputs/logs/colfull1.log 2>&1 &
$PY $FLAGS scripts/03_order.py --role order1 --seed 82007 --seconds 50 --polish-seconds 0.7 > outputs/logs/order1.log 2>&1 &
wait
