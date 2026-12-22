#!/bin/bash
# Phase78 Pod E w1 wave2: finish low-count colfull offsets + fresh order/structural workers
set -u
cd "$(dirname "$0")/.."
SECS="${1:-180}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/best_overall.json
if [ ! -f "$BEST" ]; then BEST=outputs/00_baseline_candidate.json; fi
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll outputs/final
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS best=$BEST" > outputs/logs/_launch_wave2.txt
# remaining low-count single-column exact enumeration (resume offsets, no wasted sign-gauge polish)
run cfo_0a scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_0a --cols 0 --skip-map 0:643 --limit 707 --seconds "$((SECS-2))" &
run cfo_0b scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_0b --cols 0 --skip-map 0:1350 --limit 707 --seconds "$((SECS-2))" &
run cfo_20a scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_20a --cols 20 --skip-map 20:612 --limit 723 --seconds "$((SECS-2))" &
run cfo_20b scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_20b --cols 20 --skip-map 20:1335 --limit 722 --seconds "$((SECS-2))" &
run cfo_2_18 scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_2_18 --cols 2,18 --seconds "$((SECS-2))" &
run cfo_10_rest scripts/43_colfull_offset.py --candidate outputs/00_baseline_candidate.json --tag w2_10 --cols 10 --skip-map 10:312 --seconds "$((SECS-2))" &
# fresh order LAHC and ILS, seeded D7721
run o_lahc scripts/13_deep_order.py --role lahc --tag w2_o_lahc --seconds "$SECS" --seed 782001 --candidate outputs/00_baseline_candidate.json &
run o_ils scripts/02_order_mix.py --role ils --code brief --candidate outputs/00_baseline_candidate.json --tag w2_o_ils --budget "$SECS" --seed 782002 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
