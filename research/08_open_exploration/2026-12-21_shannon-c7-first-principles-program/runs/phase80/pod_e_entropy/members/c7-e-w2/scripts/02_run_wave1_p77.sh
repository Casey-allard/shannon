#!/bin/bash
# Phase77 Pod E w2 wave1: deep multi-start order SA/ILS/beam/anneal/evolution
# + structural hitting-safe edits/lifts from verified preferred w1-stateK D7633.
# Usage: bash scripts/02_run_wave1_p77.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-250}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt; }
rm -f outputs/logs/_exits_wave1.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave1.txt
run order1 scripts/03_search_p77.py --role order1 --seconds "$SECS" --seed 771001 &
run order2 scripts/03_search_p77.py --role order2 --seconds "$SECS" --seed 772002 &
run order3 scripts/03_search_p77.py --role order3 --seconds "$SECS" --seed 773003 &
run o_anneal scripts/02_order_mix.py --role anneal --tag o_anneal --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 774004 &
run o_ils scripts/02_order_mix.py --role ils --tag o_ils --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 775005 &
run o_evo scripts/02_order_mix.py --role evo --tag o_evo --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 776006 &
run o_beam scripts/02_order_mix.py --role beam --tag o_beam --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 777007 &
run anneal1 scripts/03_search_p77.py --role anneal1 --seconds "$SECS" --seed 778008 &
run colsa1 scripts/03_search_p77.py --role colsa1 --seconds "$SECS" --seed 779009 &
run colorder1 scripts/03_search_p77.py --role colorder1 --seconds "$SECS" --seed 780010 &
run peer_poll scripts/04_peer_poll.py --seconds "$((SECS+25))" --interval 8 --filter 0.9615 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
