#!/bin/bash
# Wave1: deterministic exhaustive feasible single-column replacement sweep, 6 shards.
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
SECS=${1:-330}
COLS="4,9,12,15,8,13,7,10"
N=6
mkdir -p outputs/enum outputs/logs
for k in $(seq 0 $((N-1))); do
  $PY -B -W error scripts/10_enum_columns.py --cols "$COLS" --shard $k --nshards $N \
    --seconds $SECS --tag w1 --outdir outputs/enum \
    > outputs/logs/enum_w1_s$k.log 2>&1 &
  echo $! > outputs/logs/enum_w1_s$k.pid
done
wait
for k in $(seq 0 $((N-1))); do
  echo "shard=$k exit_marker_pid=$(cat outputs/logs/enum_w1_s$k.pid)"
done
echo WAVE1_ALL_DONE $(date +%H:%M:%S)
