#!/usr/bin/env bash
# Phase 77 c7-e-w3: full reproduction. Pinned Python, CPU only, no bytecode.
set -u
cd "$(dirname "$0")"
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
for s in 01_verify_baseline.py 02_equivalence_orders.py 03_guidance.py 04_order_search.py; do
  echo "=== $s ==="
  "$PY" -B -W error "$s" || exit 1
done
echo "=== 05_finalize.py ==="
"$PY" -B -W error 05_finalize.py || exit 1
