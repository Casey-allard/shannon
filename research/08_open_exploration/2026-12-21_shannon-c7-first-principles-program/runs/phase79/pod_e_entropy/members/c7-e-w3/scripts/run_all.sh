#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs
"$PY" -B -W error scripts/01_factor_audit.py 2>&1 | tee outputs/01_factor_audit.log
"$PY" -B -W error scripts/02_additive_theory.py 2>&1 | tee outputs/02_additive_theory.log
"$PY" -B -W error scripts/03_predictions.py 2>&1 | tee outputs/03_predictions.log
"$PY" -B -W error scripts/04_finalize.py 2>&1 | tee outputs/04_finalize.log
