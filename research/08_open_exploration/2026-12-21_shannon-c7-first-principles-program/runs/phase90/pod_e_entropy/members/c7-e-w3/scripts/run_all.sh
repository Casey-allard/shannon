#!/bin/sh
# Phase 90 c7-e-w3: reproduce all outputs with pinned Python.
set -e
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
for s in 01_verify_baseline.py 02_guidance.py 03_order_exact.py 04_propagation.py 05_build_submission.py; do
  echo "== $s"
  "$PY" -B -W error "$s" 2>&1 | tee "../outputs/${s%.py}.log"
done
