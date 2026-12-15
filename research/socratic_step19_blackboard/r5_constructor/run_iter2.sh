#!/bin/bash
# iterative-K 2-zone driver: run_iter2.sh L m1 m2 workers tl K1 K2 ...
L=$1; m1=$2; m2=$3; W=$4; TL=$5; shift 5
PY="env PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error"
prev=""
for K in "$@"; do
  if [ -z "$prev" ]; then $PY s3_twozone.py $L $m1 $m2 $K $TL $W; else $PY s3_twozone.py $L $m1 $m2 $K $TL $W $prev; fi
  prev=tz_L${L}_m${m1}x${m2}_K${K}.pkl
done
