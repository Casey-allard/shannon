#!/bin/bash
# Reproduce all c7-e-w3 Phase-69 outputs (run from this member directory).
set -euo pipefail
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_records.py
$PY -B -W error scripts/02_order_theory.py
$PY -B -W error scripts/03_neighborhood_guidance.py
$PY -B -W error scripts/04_order_structure.py
$PY -B -W error scripts/05_build_submission.py
