#!/bin/bash
# Run band MILPs sequentially; each captures its own output.
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd "$(dirname "$0")"
for spec in "$@"; do
  coord="${spec%%:*}"; rest="${spec#*:}"; vals="${rest%%:*}"; tlim="${rest#*:}"
  tag="c${coord}_v${vals//,/_}"
  if [ -f "output/band_${tag}.json" ]; then echo "skip $tag (exists)"; continue; fi
  echo "=== running coord $coord values $vals tlim $tlim"
  $PY -B -W error band_milp.py "$coord" "$vals" "$tlim" 0.0 "$tag" > "output/band_${tag}.txt" 2>&1
  echo "exit:$? $(tail -2 output/band_${tag}.txt | tr '\n' ' ')"
done
