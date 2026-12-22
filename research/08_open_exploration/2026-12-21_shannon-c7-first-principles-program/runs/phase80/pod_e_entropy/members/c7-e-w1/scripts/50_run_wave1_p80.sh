#!/bin/bash
# Phase80 Pod E w1 wave1: FRESH-seed deep random-gauge structural SA / column
# replacement / column-SA / wide-order search from canonical n21 D7721.
# Seeds 801001..801012 are new in Phase80 (Phase77 used 77xxxx, Phase78 781xxx/782xxx).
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
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS best=$BEST seeds=801001-801012" > outputs/logs/_launch_wave1.txt
# ---- wide-order space (fresh seeds; C++ order evaluator) ----
run o_evo scripts/02_order_mix.py --role evo --code brief --candidate "$BEST" --tag p80w1_o_evo --budget "$SECS" --seed 801001 &
run o_sa scripts/02_order_mix.py --role sa --code brief --candidate "$BEST" --tag p80w1_o_sa --budget "$SECS" --seed 801002 &
run o_ils scripts/02_order_mix.py --role ils --code brief --candidate "$BEST" --tag p80w1_o_ils --budget "$SECS" --seed 801003 &
run deep_wide scripts/13_deep_order.py --role wide --tag p80w1_wide --seconds "$SECS" --seed 801004 --candidate "$BEST" &
run deep_lahc scripts/13_deep_order.py --role lahc --tag p80w1_lahc --seconds "$SECS" --seed 801005 --candidate "$BEST" &
# ---- structural SA with FRESH random GL(7,7)/sign/column-permutation gauge ----
run annealf1 scripts/03_search_p76.py --role annealf1 --seconds "$SECS" --seed 801006 --init-candidate "$BEST" --gauge --fullgauge --widepolish --wide-thresh 0.012 &
run annealfr1 scripts/03_search_p76.py --role annealfr1 --seconds "$SECS" --seed 801007 --init-candidate "$BEST" --gauge --fullgauge --bigkick --widepolish --wide-thresh 0.012 &
run colorderf1 scripts/03_search_p76.py --role colorderf1 --seconds "$SECS" --seed 801008 --init-candidate "$BEST" --gauge --fullgauge &
run colsaf1 scripts/03_search_p76.py --role colsaf1 --seconds "$SECS" --seed 801009 --init-candidate "$BEST" --gauge --fullgauge &
# ---- exhaustive-ish single-column replacements at FRESH offsets ----
# col18 already had 368/685 tested in Phase78; resume at 368 and finish, then col1.
run cfo18 scripts/43_colfull_offset.py --candidate "$BEST" --tag p80w1_18 --cols 18,1 --skip-map 18:368 --seconds "$((SECS-3))" &
run cfo1a scripts/43_colfull_offset.py --candidate "$BEST" --tag p80w1_1a --cols 1 --skip-map 1:3000 --seconds "$((SECS-3))" &
run cfo14 scripts/43_colfull_offset.py --candidate "$BEST" --tag p80w1_14 --cols 14 --skip-map 14:6000 --seconds "$((SECS-3))" &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave1.txt
