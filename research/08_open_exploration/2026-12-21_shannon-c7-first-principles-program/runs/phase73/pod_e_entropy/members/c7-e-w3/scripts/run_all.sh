#!/bin/bash
# Phase 73 c7-e-w3 reproduction (pinned Python, CPU only).
set -euo pipefail
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline.py > outputs/01_verify_baseline.log 2>&1
$PY -B -W error scripts/02_guidance.py > outputs/02_guidance.log 2>&1
$PY -B -W error scripts/03_order_search.py > outputs/03_order_search.log 2>&1
$PY -B -W error scripts/04_verify_candidate.py > outputs/04_candidate.log 2>&1
$PY -B -W error scripts/05_build_submission.py
