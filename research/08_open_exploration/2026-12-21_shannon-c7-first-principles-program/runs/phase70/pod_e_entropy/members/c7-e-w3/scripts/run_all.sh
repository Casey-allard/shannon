#!/usr/bin/env bash
# Phase70 c7-e-w3 reproduction. Run from this member directory.
set -euo pipefail
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
"$PY" -B -W error scripts/01_verify_n18_D2069.py
"$PY" -B -W error scripts/02_theory_and_predictions.py
"$PY" -B -W error scripts/03_build_submission.py
