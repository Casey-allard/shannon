#!/bin/bash
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p output
pids=""
for s in "$@"; do
  TMPDIR="$PWD/tmp" $PY -B -W error lns_d6.py --seed "$s" --iters 10000000 --time 180 --tag "r2s$s" --slice-prob 0.08 --ball-prob 0.55 --kmin 3 --kmax 30 > "output/lns_r2s$s.txt" 2>&1 &
  pids="$pids $!"
done
wait $pids
echo "batch done"
