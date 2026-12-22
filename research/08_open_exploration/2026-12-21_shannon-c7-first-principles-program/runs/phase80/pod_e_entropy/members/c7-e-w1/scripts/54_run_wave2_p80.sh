#!/bin/bash
# Phase80 Pod E w1 wave2: FRESH-seed continuation from best_overall (D7721 if
# no improvement): evo2/deep-wide/beam order, big-kick random-gauge structural
# SA, column SA, and fresh-offset single-column replacement probes.
# Seeds 802001..802010 are new in Phase80.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-180}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/best_overall.json
BASE=outputs/00_baseline_candidate.json
if [ ! -f "$BEST" ]; then BEST="$BASE"; fi
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll outputs/final
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS best=$BEST seeds=802001-802012" > outputs/logs/_launch_wave2.txt
# ---- wide-order continuation (fresh seeds) ----
run o_evo2 scripts/02_order_mix.py --role evo --code brief --candidate "$BEST" --tag p80w2_o_evo --budget "$SECS" --seed 802001 &
run deep_evo2 scripts/13_deep_order.py --role evo2 --tag p80w2_evo2 --seconds "$SECS" --seed 802003 --candidate "$BEST" &
run deep_ils2 scripts/13_deep_order.py --role ils2 --tag p80w2_ils2 --seconds "$SECS" --seed 802004 --candidate "$BEST" &
run deep_wideB scripts/13_deep_order.py --role wideB --tag p80w2_wideB --seconds "$SECS" --seed 802005 --candidate "$BEST" &
# ---- fresh random-GL/sign/perm gauge structural SA / column replacement SA ----
run annealf2 scripts/03_search_p76.py --role annealf2 --seconds "$SECS" --seed 802006 --init-candidate "$BEST" --gauge --fullgauge --widepolish --wide-thresh 0.012 &
run annealfr2 scripts/03_search_p76.py --role annealfr2 --seconds "$SECS" --seed 802007 --init-candidate "$BEST" --gauge --fullgauge --bigkick --widepolish --wide-thresh 0.015 &
run colorderf2 scripts/03_search_p76.py --role colorderf2 --seconds "$SECS" --seed 802008 --init-candidate "$BEST" --gauge --fullgauge &
# ---- non-gauge natural-order structural SA / column SA / big-kick SA around best ----
run annealn1 scripts/03_search_p76.py --role annealn1 --seconds "$SECS" --seed 802009 --init-candidate "$BEST" --widepolish --wide-thresh 0.02 &
run annealn2 scripts/03_search_p76.py --role annealn2 --seconds "$SECS" --seed 802010 --init-candidate "$BEST" --bigkick --widepolish --wide-thresh 0.02 &
run colordern1 scripts/03_search_p76.py --role colordern1 --seconds "$SECS" --seed 802011 --init-candidate "$BEST" &
run colsan1 scripts/03_search_p76.py --role colsan1 --seconds "$SECS" --seed 802012 --init-candidate "$BEST" &
# ---- fresh-offset single-column replacement coverage ----
run cfo19 scripts/43_colfull_offset.py --candidate "$BEST" --tag p80w2_19 --cols 19 --skip-map 19:10000 --seconds "$((SECS-3))" &
run cfo1b scripts/43_colfull_offset.py --candidate "$BEST" --tag p80w2_1b --cols 1 --skip-map 1:12000 --seconds "$((SECS-3))" &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
