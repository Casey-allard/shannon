#!/bin/bash
# Phase80 Pod E w2 wave1: independent FRESH random-gauge structural/order search
# from n21 D7721 (R_phi .9468978101681209). Fresh seeds 801001-801040 only.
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
# ---- order-space workers (fresh seeds 801001-801004, 801009-801010) ----
run o_ils scripts/02_order_mix.py --role ils --code brief --candidate "$BEST" --tag w2_o_ils --budget "$SECS" --seed 801001 &
run o_evo scripts/02_order_mix.py --role evo --code brief --candidate "$BEST" --tag w2_o_evo --budget "$SECS" --seed 801002 &
run o_wide scripts/13_deep_order.py --role wide --tag w2_o_wide --seconds "$SECS" --seed 801003 --candidate "$BEST" &
run o_ils2 scripts/13_deep_order.py --role ils2 --tag w2_o_ils2 --seconds "$SECS" --seed 801004 --candidate "$BEST" &
run o_lahc scripts/13_deep_order.py --role lahc --tag w2_o_lahc --seconds "$SECS" --seed 801009 --candidate "$BEST" &
run o_evo2 scripts/13_deep_order.py --role evo2 --tag w2_o_evo2 --seconds "$SECS" --seed 801010 --candidate "$BEST" &
# ---- random-gauge structural workers (fresh seeds 801005-801008) ----
run g_colord1 scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 801005 --gauge --widepolish --init-candidate "$BEST" &
run g_anneal1 scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 801006 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$BEST" &
run g_colord2 scripts/03_search_p78g.py --role colorderg2 --seconds "$SECS" --seed 801007 --gauge --widepolish --init-candidate "$BEST" &
run g_annealg scripts/03_search_p78g.py --role annealg1 --seconds "$SECS" --seed 801008 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$BEST" &
# ---- p77 column SA / column-order + wide-order polish (fresh seeds 801011-801012) ----
run p_colorder1 scripts/03_search_p77.py --role colorder1 --candidate "$BEST" --seconds "$SECS" --seed 801011 &
run p_colsa1 scripts/03_search_p77.py --role colsa1 --candidate "$BEST" --seconds "$SECS" --seed 801012 &
# ---- peer poller (w1 + all phase80 members) ----
run peer_poll scripts/04_peer_poll.py --seconds "$((SECS+14))" --interval 8 --filter 0.955 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
