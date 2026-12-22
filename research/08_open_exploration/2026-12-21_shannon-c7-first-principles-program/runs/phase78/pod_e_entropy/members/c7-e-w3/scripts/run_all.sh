#!/bin/bash
# Phase 78 c7-e-w3 reproduction: run pinned Python, logs in outputs/.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
$PY -B -W error scripts/01_verify_baseline.py | tee outputs/01_verify_baseline.log
$PY -B -W error scripts/02_guidance.py | tee outputs/02_guidance.log
$PY -B -W error scripts/03_shear.py | tee outputs/03_shear.log
$PY -B -W error scripts/04_order_search.py | tee outputs/04_order_search.log
$PY -B -W error scripts/06_exact_tie_check.py | tee outputs/06_exact_tie_check.log
$PY -B -W error scripts/05_finalize.py | tee outputs/05_finalize.log
