#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
$PY -B -W error scripts/01_verify_baseline.py
$PY -B -W error scripts/02_theory_predictions.py
$PY -B -W error scripts/03_build_submission.py
