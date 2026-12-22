#!/bin/bash
# Phase73 Pod E w1: launch 9 multi-start search workers from the D7317 record.
# Usage: bash scripts/02_run_all.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-300}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states
run() { local role="$1" seed="$2"; shift 2; "$PY" -u -B -W error scripts/03_search_p73.py --role "$role" --seconds "$SECS" --seed "$seed" "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits.txt; }
rm -f outputs/logs/_exits.txt
run anneal1 730101 &
run anneal2 730202 &
run colsa1 730303 &
run colsa2 730404 &
run colorder 730505 &
run order 730606 &
run evolve 730707 &
run colfull 730808 &
run sweep1 730909 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits.txt
