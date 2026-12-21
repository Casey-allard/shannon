#!/bin/bash
# From-seed slab-release repair: fix all seed points outside a coordinate slab,
# release the slab, refill by twisted-phase BP decimation (d=8).
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
OUT=outputs/final
SB="--scheme real --eps 1.0 --z 4000 --eta 0.2 --iters 5 --rounds 8 --batch 800 --seed-path data/d8_M12143_seed.txt --seed-mode destroy_slab --outdir $OUT"
$PY -B -W error scripts/run_bp.py --tag R0_slab0_drop0_k0_e0 $SB --drop-axis 0 --drop-vals "0" --k0 "1 0 0 0 0 0 0 0" > $OUT/R0.log 2>&1
$PY -B -W error scripts/run_bp.py --tag R1_slab0_drop0_k0_zero $SB --drop-axis 0 --drop-vals "0" --k0 "0 0 0 0 0 0 0 0" > $OUT/R1.log 2>&1
$PY -B -W error scripts/run_bp.py --tag R2_slab0_drop01_k0_e0 $SB --drop-axis 0 --drop-vals "0 1" --k0 "1 0 0 0 0 0 0 0" > $OUT/R2.log 2>&1
