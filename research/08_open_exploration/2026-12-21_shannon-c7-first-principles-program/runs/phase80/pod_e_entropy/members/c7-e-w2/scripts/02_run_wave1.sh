#!/bin/bash
# Phase77 Pod E w2: main deep multi-start wave from current n21 D7633 record.
# 8 concurrent workers ~ mixed order SA/ILS/anneal/evolution/beam (C++ fast
# order evaluator / exact Python beam) + structural annealing/column-order
# search with exact incremental Overlay screening and order polish.
# Usage: bash scripts/02_run_wave1.sh [seconds]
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
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt; }
rm -f outputs/states/order_smoke_sa.json outputs/logs/_exits_wave1.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave1.txt
run order1 scripts/03_search_p77.py --role order1 --seconds "$SECS" --seed 761001 &
run o_anneal scripts/02_order_mix.py --role anneal --tag o_anneal --budget "$SECS" --seed 763003 &
run o_ils scripts/02_order_mix.py --role ils --tag o_ils --budget "$SECS" --seed 764004 &
run o_evo scripts/02_order_mix.py --role evo --tag o_evo --budget "$SECS" --seed 765005 &
run o_beam scripts/02_order_mix.py --role beam --tag o_beam --budget "$SECS" --seed 766006 &
run anneal1 scripts/03_search_p77.py --role anneal1 --seconds "$SECS" --seed 767007 &
run anneal2 scripts/03_search_p77.py --role anneal2 --seconds "$SECS" --seed 768008 &
run colorder1 scripts/03_search_p77.py --role colorder1 --seconds "$SECS" --seed 769009 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
