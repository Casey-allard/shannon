#!/usr/bin/env bash
# Phase 72 c7-e-w3 pinned reproduction (run from this scripts/ directory).
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
"$PY" -B -W error 01_verify_baselines.py
"$PY" -B -W error 02_guidance.py
"$PY" -B -W error 03_build_submission.py
