#!/bin/bash
# usage: run_lns2.sh <time_seconds> <spec> <spec> ...
# spec = seed:tag:profile:extra_args_with_underscores_for_spaces
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd "$(dirname "$0")"
TIME="$1"; shift
pids=""
for spec in "$@"; do
  IFS=':' read -r seed tag profile extra <<< "$spec"
  args=(--seed "$seed" --tag "$tag" --profile "$profile" --time "$TIME")
  if [ -n "$extra" ]; then
    extra="${extra//_/ }"
    # shellcheck disable=SC2206
    args+=($extra)
  fi
  echo "launch $tag seed=$seed profile=$profile extra=$extra"
  $PY -B -W error lns2.py "${args[@]}" > "output/log_${tag}.txt" 2>&1 &
  pids="$pids $!"
done
wait $pids
echo "lns2 batch done"
