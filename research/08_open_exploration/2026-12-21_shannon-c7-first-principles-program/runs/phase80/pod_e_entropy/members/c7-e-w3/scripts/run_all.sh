#!/bin/bash
# Phase 80 c7-e-w3 reproduction (pinned Python, logs in outputs/).
set -euo pipefail
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
$PY -B -W error scripts/01_verify_baseline.py | tee outputs/01_verify_baseline.log
$PY -B -W error scripts/02_gauge_theory.py   | tee outputs/02_gauge_theory.log
$PY -B -W error scripts/03_finalize.py       | tee outputs/03_finalize.log
