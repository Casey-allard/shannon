#!/usr/bin/env bash
# Reproduce the lq-p1-w22 audit from scratch.
# Writes only inside this directory. Reads only seeds/ and Pod-1 agents/ (read-only).
set -euo pipefail
cd "$(dirname "$0")"

PY="/opt/homebrew/opt/python@3.15/bin/python3"
run() {
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    "$PY" -B -W error "$@"
}

run verify_witness.py --selftest | tee selftest_output.txt
run verify_witness.py --seeds | tee seeds_output.txt
run phi_stats.py | tee phi_stats_output.txt
run audit_text_candidates.py | tee text_candidates_output.txt
run verify_witness.py --scan-pod1 | tee scan_output_latest.txt
run make_summary.py

{
  echo "===== selftest_output.txt ====="; cat selftest_output.txt
  echo "===== seeds_output.txt ====="; cat seeds_output.txt
  echo "===== phi_stats_output.txt ====="; cat phi_stats_output.txt
  echo "===== text_candidates_output.txt ====="; cat text_candidates_output.txt
  echo "===== scan_output_latest.txt ====="; cat scan_output_latest.txt
  echo "===== make_summary ====="; run make_summary.py
} > output.txt
echo "wrote $(pwd)/output.txt"
