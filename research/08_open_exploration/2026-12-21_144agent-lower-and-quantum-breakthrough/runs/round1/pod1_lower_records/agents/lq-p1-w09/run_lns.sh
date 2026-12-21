#!/bin/bash
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd "$(dirname "$0")"
pids=""
for s in "$@"; do
  $PY -B -W error lns.py --seed "$s" --iters 100000 --time 600 --tag "s$s" > "output/lns_s$s.txt" 2>&1 &
  pids="$pids $!"
done
wait $pids
echo "lns batch done"
