#!/bin/bash
# Phase77 Pod E w2 wave2: second deep wave seeded from verified baseline +
# the structural tie code Kb found in wave1 (different D, identical Decimal80
# R_phi/R2) + fresh peer-poll candidates; exhaustive single/shear + colfull
# on the wave1 best, peer order polish, continued peer polling.
# Usage: bash scripts/02_run_wave2_p77.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-170}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave2.txt
run order1b scripts/03_search_p77.py --role order1b --seconds "$SECS" --seed 881001 &
run order2b scripts/03_search_p77.py --role order2b --seconds "$SECS" --seed 882002 &
run order3b scripts/03_search_p77.py --role order3b --seconds "$SECS" --seed 883003 &
run o_anneal2 scripts/02_order_mix.py --role anneal --tag o_anneal2 --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 884004 &
run o_ils2 scripts/02_order_mix.py --role ils --tag o_ils2 --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 885005 &
run o_beam2 scripts/02_order_mix.py --role beam --tag o_beam2 --candidate outputs/00_baseline_candidate.json --budget "$SECS" --seed 886006 &
run o_tie_ils scripts/02_order_mix.py --role ils --tag o_tie_ils --candidate outputs/00_tie_candidate_Kb.json --budget "$SECS" --seed 887007 &
run anneal2 scripts/03_search_p77.py --role anneal2 --seconds "$SECS" --seed 888008 &
run colsa2 scripts/03_search_p77.py --role colsa2 --seconds "$SECS" --seed 889009 &
run colorder2 scripts/03_search_p77.py --role colorder2 --seconds "$SECS" --seed 890010 &
run single_sweep scripts/08_single_sweep.py --candidate outputs/best_overall_wave1.json --seconds "$((SECS-5))" --modes both --polish-thresh 0.0004 &
run cfA scripts/09_colfull.py --tag cfA --candidate outputs/best_overall_wave1.json --cols "9,15,3,19,5,7,20,16" --seconds "$((SECS-5))" --polish-thresh 0.0004 --polish-above-thresh 0.0002 &
run cfB scripts/09_colfull.py --tag cfB --candidate outputs/best_overall_wave1.json --cols "2,10" --seconds "$((SECS-5))" --polish-thresh 0.0004 --polish-above-thresh 0.0002 &
run peer_order scripts/05_peer_order.py --seconds "$((SECS-10))" --per-cand-seconds 3 --max-cands 30 --threshold 0.9615 &
run peer_poll scripts/04_peer_poll.py --seconds "$((SECS+20))" --interval 8 --filter 0.9615 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
