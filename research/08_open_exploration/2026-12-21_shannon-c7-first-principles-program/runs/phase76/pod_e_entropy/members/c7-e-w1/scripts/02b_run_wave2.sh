#!/bin/bash
# Phase76 Pod E w1 wave 2: continue deep search from wave-1 archive and the
# polled peer pool (state_peer_pool.json), plus exhaustive single-edit/scale/
# shear presweep around the wave-1 best candidate.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-240}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
PEER_W2="../c7-e-w2/outputs/00_current_best_candidate.json"
mkdir -p outputs/logs outputs/states outputs/queue outputs/history
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits2.txt; }
rm -f outputs/logs/_exits2.txt
echo "LAUNCH2 $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch2.txt
run order4 scripts/03_search_p74.py --role order4 --seconds "$SECS" --seed 771004 &
run annealorder2 scripts/03_search_p74.py --role annealorder2 --seconds "$SECS" --seed 772005 &
run colorder2 scripts/03_search_p74.py --role colorder2 --seconds "$SECS" --seed 773006 &
run colsa2 scripts/03_search_p74.py --role colsa2 --seconds "$SECS" --seed 774007 &
run orderpeer_w2 scripts/07_order_candidate.py --candidate "$PEER_W2" --seconds "$SECS" --seed 775008 --tag orderpeer_w2 &
run presweep2 scripts/02b_presweep_p76.py --candidate outputs/wave1_best_candidate.json --seconds "$SECS" --mode all --tag presweep2 --out 02b_presweep2.json --seed 77002 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits2.txt
