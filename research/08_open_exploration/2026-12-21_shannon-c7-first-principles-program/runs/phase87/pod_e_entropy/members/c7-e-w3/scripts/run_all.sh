#!/bin/sh
# Phase 87 c7-e-w3: reproduce all outputs (run from scripts/).
set -e
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
for s in 00_explore_9.py 01_verify_baseline_9.py 02_guidance_9.py 03_order_exact_9.py 04_propagation_9.py 05_build_submission_9.py; do
  "$PY" -B -W error "$s"
done
