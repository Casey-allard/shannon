#!/bin/sh
# Phase 88 c7-e-w3: reproduce all outputs with pinned Python.
set -e
cd "$(dirname "$0")"
PY="/opt/homebrew/opt/python@3.15/bin/python3"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
O=../outputs
mkdir -p "$O"
$PY -B -W error 00_explore_9.py > "$O/00_explore.log" 2>&1
$PY -B -W error 01_verify_baseline_9.py > "$O/01_verify_baseline.log" 2>&1
$PY -B -W error 02_guidance_9.py > "$O/02_guidance.log" 2>&1
$PY -B -W error 03_order_exact_9.py > "$O/03_order_exact.log" 2>&1
$PY -B -W error 04_propagation_9.py > "$O/04_propagation.log" 2>&1
$PY -B -W error 05_verify_order_optimized_9.py > "$O/05_order_optimized_candidate.log" 2>&1
$PY -B -W error 06_build_submission_9.py > "$O/06_build_submission.log" 2>&1
echo "ALL PASS"
