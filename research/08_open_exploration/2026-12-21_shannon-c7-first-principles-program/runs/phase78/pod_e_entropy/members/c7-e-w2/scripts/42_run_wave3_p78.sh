#!/bin/bash
# Phase78 Pod E w2 wave3: finish exact shear/single sweeps + colfull cols 10,2,18
# + continuation gauge/anneal structural workers.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-120}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/00_baseline_D7721.json
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt; }
rm -f outputs/logs/_exits_wave3.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave3.txt
run sh_shearA_rem scripts/13_exact_sweep.py --mode shear --jrange 10:11 --tag shearArem --seconds "$SECS" &
run sh_shearB_rem scripts/13_exact_sweep.py --mode shear --jrange 19:21 --tag shearBrem --seconds "$SECS" &
run sh_single_rem scripts/13_exact_sweep.py --mode single --jrange 17:21 --tag singlerem --seconds "$SECS" &
run cf2_a scripts/14_colfull_shard.py --tag w2_cf2a --cols "2" --shard 0/2 --seconds "$((SECS-2))" &
run cf2_b scripts/14_colfull_shard.py --tag w2_cf2b --cols "2" --shard 1/2 --seconds "$((SECS-2))" &
run cf18_a scripts/14_colfull_shard.py --tag w2_cf18a --cols "18" --shard 0/2 --seconds "$((SECS-2))" &
run cf18_b scripts/14_colfull_shard.py --tag w2_cf18b --cols "18" --shard 1/2 --seconds "$((SECS-2))" &
run cf10_rem scripts/14_colfull_shard.py --tag w2_cf10rem --cols "10" --tstart 324 --tend 391 --seconds "$((SECS-2))" &
run g_anneal3 scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 784001 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$BEST" &
run g_colord3 scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 784002 --gauge --init-candidate "$BEST" &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave3.txt
