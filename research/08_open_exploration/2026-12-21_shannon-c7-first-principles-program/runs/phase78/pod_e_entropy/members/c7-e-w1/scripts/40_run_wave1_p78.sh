#!/bin/bash
# Phase78 Pod E w1 wave1: deep multi-start structural/anneal/evolution/order search from D7721
set -u
cd "$(dirname "$0")/.."
SECS="${1:-300}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/00_baseline_candidate.json
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll outputs/final
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt; }
rm -f outputs/logs/_exits_wave1.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave1.txt
# order-space multi-start: evolution, SA, and wider super-neighbourhood audit + ILS
run o_evo scripts/02_order_mix.py --role evo --code brief --candidate "$BEST" --tag w1_o_evo --budget "$SECS" --seed 781001 &
run o_sa scripts/02_order_mix.py --role sa --code brief --candidate "$BEST" --tag w1_o_sa --budget "$SECS" --seed 781002 &
run o_wide scripts/13_deep_order.py --role wide --tag w1_o_wide --seconds "$SECS" --seed 781003 --candidate "$BEST" &
# mixed structural SA / evolution with wide order polish (gauge + non-gauge)
run anneal1 scripts/03_search_p76.py --role anneal1 --seconds "$SECS" --seed 781004 --init-candidate "$BEST" --gauge --widepolish --wide-thresh 0.012 &
run annealr1 scripts/03_search_p76.py --role annealr1 --seconds "$SECS" --seed 781005 --init-candidate "$BEST" --gauge --bigkick --widepolish --wide-thresh 0.012 &
# column-replacement SA with random gauge + order polish
run colorderg1 scripts/03_search_p76.py --role colorderg1 --seconds "$SECS" --seed 781006 --init-candidate "$BEST" --gauge &
run colorderg2 scripts/03_search_p76.py --role colorderg2 --seconds "$SECS" --seed 781007 --init-candidate "$BEST" --gauge &
# exhaustive low-count single-column replacement enumeration split
run cf_A scripts/09_colfull.py --tag w1_cf_A --candidate "$BEST" --cols "0" --seconds "$((SECS-2))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run cf_B scripts/09_colfull.py --tag w1_cf_B --candidate "$BEST" --cols "20" --seconds "$((SECS-2))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run cf_C scripts/09_colfull.py --tag w1_cf_C --candidate "$BEST" --cols "12,4,9,15,8,13,7,10,2,18" --seconds "$((SECS-2))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
# exhaustive single-entry edit + column shear sweep
run sweep scripts/08_single_sweep.py --candidate "$BEST" --seconds "$((SECS-2))" --modes both --polish-thresh 0.0012 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
