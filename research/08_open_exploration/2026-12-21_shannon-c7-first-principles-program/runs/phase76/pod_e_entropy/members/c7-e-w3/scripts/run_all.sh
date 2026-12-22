#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE="1"
mkdir -p outputs
$PY -B -W error scripts/01_verify_baseline.py 2>&1 | tee outputs/01_verify_baseline.log
$PY -B -W error scripts/02_guidance.py 2>&1 | tee outputs/02_guidance.log
$PY -B -W error scripts/03_order_search.py 2>&1 | tee outputs/03_order_search.log
$PY -B -W error scripts/05_refine_order.py 2>&1 | tee outputs/05_refine_order.log
$PY -B -W error scripts/06_new_order_guidance.py 2>&1 | tee outputs/06_new_order_guidance.log
$PY -B -W error scripts/04_build_submission.py 2>&1 | tee outputs/04_build_submission.log
