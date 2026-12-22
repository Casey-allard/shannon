#!/bin/bash
# Phase74 Pod E w1: launch 9 multi-start search workers from the ORDERED n21
# D7317 record (.9677050396321487).  Usage: bash scripts/02_run_all.sh [seconds]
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
mkdir -p outputs/logs outputs/states outputs/queue outputs/history
run() { local role="$1" seed="$2"; shift 2; "$PY" -u -B -W error scripts/03_search_p74.py --role "$role" --seconds "$SECS" --seed "$seed" "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits.txt; }
rm -f outputs/logs/_exits.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch.txt
run order1 741001 &
run order2 742002 &
run order3 743003 &
run colsa1 744004 &
run colsa2 745005 &
run colorder1 746006 &
run colfull1 747007 &
run colfull2 748008 &
run anneal1 749009 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits.txt
