#!/bin/bash
# Phase77 Pod E w1: wave 1 deep multi-start search from the preferred
# w1-stateK n21 D7633 record (R_phi 0.9594114929005713, R2 .6098371161027787,
# R_J .43516182021390915, R_full -.49414349013438263, pivots [0..5,13]).
# Mixed: ILS/SA/hybrid order workers (03_search_p76.py roles order1/2/3),
# deep LAHC + super-neighbourhood wide audit + multi-kick ILS
# (13_deep_order.py), memetic order evolution (02_order_mix.py),
# random-gauge structural SA with wide order polish (roles annealr1/anneal1),
# random-gauge column-replacement SA with order polish (colorderg1),
# and exhaustive single-entry/scale/shear sweep around the baseline.
# Usage: bash scripts/20_run_wave1_p77.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-420}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt; }
rm -f outputs/logs/_exits_wave1.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave1.txt
run order1 scripts/03_search_p76.py --role order1 --seconds "$SECS" --seed 771001 &
run order2 scripts/03_search_p76.py --role order2 --seconds "$SECS" --seed 771002 &
run order3 scripts/03_search_p76.py --role order3 --seconds "$SECS" --seed 771003 &
run o_lahc scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 771004 &
run o_evo scripts/02_order_mix.py --role evo --tag o_evo --code brief --budget "$SECS" --seed 771005 &
run o_wideA scripts/13_deep_order.py --role wideA --seconds "$SECS" --seed 771006 &
run annealr1 scripts/03_search_p76.py --role annealr1 --seconds "$SECS" --seed 771007 --gauge --widepolish &
run anneal1 scripts/03_search_p76.py --role anneal1 --seconds "$SECS" --seed 771008 --widepolish &
run colorderg1 scripts/03_search_p76.py --role colorderg1 --seconds "$SECS" --seed 771009 --gauge &
run ils2a scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 771010 &
run presweep77 scripts/02b_presweep_p76.py --seconds "$SECS" --seed 77002 --candidate outputs/00_baseline_candidate.json --tag presweep77 --out 02b_presweep77.json --mode all &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
