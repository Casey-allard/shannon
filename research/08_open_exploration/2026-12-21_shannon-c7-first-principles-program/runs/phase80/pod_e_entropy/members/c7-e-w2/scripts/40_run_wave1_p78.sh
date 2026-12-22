#!/bin/bash
# Phase78 Pod E w2 wave1: independent deep structural/order/gauge search from D7721
set -u
cd "$(dirname "$0")/.."
SECS="${1:-200}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST="${2:-outputs/00_baseline_D7721.json}"
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt; }
rm -f outputs/logs/_exits_wave1.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS best=$BEST" > outputs/logs/_launch_wave1.txt
run o_ils scripts/02_order_mix.py --role ils --code brief --candidate "$BEST" --tag w2_o_ils --budget "$SECS" --seed 782001 &
run o_evo scripts/02_order_mix.py --role evo --code brief --candidate "$BEST" --tag w2_o_evo --budget "$SECS" --seed 782002 &
run o_wide scripts/13_deep_order.py --role wide --tag w2_o_wide --seconds "$SECS" --seed 782003 --candidate "$BEST" &
run o_ils2 scripts/13_deep_order.py --role ils2 --tag w2_o_ils2 --seconds "$SECS" --seed 782004 --candidate "$BEST" &
run g_colord1 scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 782005 --gauge --init-candidate "$BEST" &
run g_colord2 scripts/03_search_p78g.py --role colorderg2 --seconds "$SECS" --seed 782006 --gauge --init-candidate "$BEST" &
run g_anneal1 scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 782007 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$BEST" &
run colsa1 scripts/03_search_p77.py --role colsa1 --candidate "$BEST" --seconds "$SECS" --seed 782008 &
run anneal1 scripts/03_search_p77.py --role anneal1 --candidate "$BEST" --seconds "$SECS" --seed 782010 &
run sweep scripts/08_single_sweep.py --candidate "$BEST" --seconds "$((SECS-3))" --modes both --polish-thresh 0.0012 &
run cf_small scripts/09_colfull.py --tag w2_cf_small --candidate "$BEST" --cols "12,4,9,15,8,13,7,10,2,18" --seconds "$((SECS-3))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run cf_1 scripts/09_colfull.py --tag w2_cf_1 --candidate "$BEST" --cols "1" --seconds "$((SECS-3))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run cf_19 scripts/09_colfull.py --tag w2_cf_19 --candidate "$BEST" --cols "19" --seconds "$((SECS-3))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run cf_14 scripts/09_colfull.py --tag w2_cf_14 --candidate "$BEST" --cols "14" --seconds "$((SECS-3))" --polish-thresh 0.0012 --polish-above-thresh 0.0008 &
run peer_poll scripts/04_peer_poll.py --seconds "$((SECS+15))" --interval 8 --filter 0.955 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
