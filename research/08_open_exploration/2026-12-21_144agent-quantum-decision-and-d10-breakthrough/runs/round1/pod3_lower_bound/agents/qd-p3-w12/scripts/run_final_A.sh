#!/bin/bash
# Final real-valued twisted-phase BP decimation runs from scratch (d=8).
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
OUT=outputs/final
COMMON="--scheme real --eps 1.0 --z 4000 --eta 0.2 --iters 6 --rounds 10 --batch 2000 --outdir $OUT"
$PY -B -W error scripts/run_bp.py --tag A0_real_scratch_k0_zero $COMMON --k0 "0 0 0 0 0 0 0 0" > $OUT/A0.log 2>&1
$PY -B -W error scripts/run_bp.py --tag A1_real_scratch_k0_e0 $COMMON --k0 "1 0 0 0 0 0 0 0" > $OUT/A1.log 2>&1
$PY -B -W error scripts/run_bp.py --tag A2_real_scratch_k0_11000000 $COMMON --k0 "1 1 0 0 0 0 0 0" > $OUT/A2.log 2>&1
$PY -B -W error scripts/run_bp.py --tag A3_real_scratch_k0_seedBragg_11300000 $COMMON --k0 "1 1 3 0 0 0 0 0" > $OUT/A3.log 2>&1
$PY -B -W error scripts/run_bp.py --tag A4_real_scratch_k0_generic_12345612 $COMMON --k0 "1 2 3 4 5 6 1 2" > $OUT/A4.log 2>&1
