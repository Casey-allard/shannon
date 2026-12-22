#!/bin/bash
# Phase77 Pod E w1: wave 3 (short, 240 s) -- order-optimise the top distinct-D
# structural codes found in wave 2 (D7577, D7561, D7015, D7661) plus the
# current D7721 best, and run wider-threshold structural anneal + single sweep
# around the current best. Usage: bash scripts/22_run_wave3_p77.sh [seconds]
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
BEST=outputs/newbest_candidate.json
if [ -f outputs/single_sweep_results.json ]; then cp -f outputs/single_sweep_results.json outputs/single_sweep_wave2_results.json; fi
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt; }
rm -f outputs/logs/_exits_wave3.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave3.txt
run w3_ils_D7577 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 774001 --candidate outputs/cand_D7577.json &
run w3_sa_D7577 scripts/02_order_mix.py --role sa --code current --candidate outputs/cand_D7577.json --tag w3_sa_7577 --budget "$SECS" --seed 774002 &
run w3_lahc_D7577 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 774003 --candidate outputs/cand_D7577.json &
run w3_ils_D7561 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 774004 --candidate outputs/cand_D7561.json &
run w3_lahc_D7015 scripts/13_deep_order.py --role lahc --seconds "$SECS" --seed 774005 --candidate outputs/cand_D7015.json &
run w3_ils_D7015 scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 774006 --candidate outputs/cand_D7015.json &
run w3_evo_D7661 scripts/02_order_mix.py --role evo --code current --candidate outputs/cand_D7661.json --tag w3_evo_7661 --budget "$SECS" --seed 774007 &
run w3_sa_cur scripts/02_order_mix.py --role sa --code current --candidate "$BEST" --tag w3_sa_cur --budget "$SECS" --seed 774008 &
run w3_ils_cur scripts/13_deep_order.py --role ils2 --seconds "$SECS" --seed 774009 --candidate "$BEST" &
run w3_annealw scripts/03_search_p76.py --role annealw3 --seconds "$SECS" --seed 774010 --init-candidate "$BEST" --gauge --widepolish --wide-thresh 0.012 &
run w3_annealk scripts/03_search_p76.py --role annealk3 --seconds "$SECS" --seed 774011 --init-candidate "$BEST" --gauge --bigkick --widepolish --wide-thresh 0.012 &
run w3_sweep scripts/08_single_sweep.py --candidate "$BEST" --seconds "$SECS" --modes single --polish-thresh 0.01 &
wait
if [ -f outputs/single_sweep_results.json ]; then cp -f outputs/single_sweep_results.json outputs/single_sweep_wave3_results.json; fi
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt
