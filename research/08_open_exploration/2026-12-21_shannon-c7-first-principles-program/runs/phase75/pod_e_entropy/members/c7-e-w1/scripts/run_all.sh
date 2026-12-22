#!/bin/bash
# Phase75 Pod E w1: full verification pipeline for n24 = n21 D7633 (+) line(1,2,3)
# Pinned Python invocation; writes only under this member directory.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/00_selftest.py
$PY -B -W error scripts/01_verify_baseline_n21.py
$PY -B -W error scripts/02_verify_product_n24.py
$PY -B -W error scripts/03_compare_old_n24.py
$PY -B -W error scripts/04_write_submission.py
echo "ALL SCRIPTS DONE"
