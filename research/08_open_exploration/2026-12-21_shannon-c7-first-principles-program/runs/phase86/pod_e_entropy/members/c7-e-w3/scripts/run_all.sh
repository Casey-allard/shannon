#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_86.py 2>&1 | tee outputs/01_verify_baseline.log
$PY -B -W error scripts/02_feasibility_guidance_86.py 2>&1 | tee outputs/02_guidance.log
$PY -B -W error scripts/02b_feasible_classification_86.py 2>&1 | tee outputs/02b_feasible_classification.log
$PY -B -W error scripts/03_probes_86.py 2>&1 | tee outputs/03_probes.log
$PY -B -W error scripts/04_order_exact_86.py 2>&1 | tee outputs/04_order_exact.log
$PY -B -W error scripts/05_propagation_86.py 2>&1 | tee outputs/05_propagation.log
$PY -B -W error scripts/06_build_submission_86.py 2>&1 | tee outputs/06_build_submission.log
