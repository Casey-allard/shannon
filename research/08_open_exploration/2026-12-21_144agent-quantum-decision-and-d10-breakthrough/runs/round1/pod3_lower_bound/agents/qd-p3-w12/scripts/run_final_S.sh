#!/bin/bash
# Final from-seed (destroy 5% of seed then BP refill), d=8; corrected relative seed path.
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
OUT=outputs/final
SD="--scheme real --eps 1.0 --z 4000 --eta 0.2 --iters 6 --rounds 8 --batch 1500 --seed-path data/d8_M12143_seed.txt --seed-mode destroy --destroy-frac 0.05 --rng-seed 7 --outdir $OUT"
$PY -B -W error scripts/run_bp.py --tag S0_seed_destroy5_k0_zero $SD --k0 "0 0 0 0 0 0 0 0" > $OUT/S0.log 2>&1
$PY -B -W error scripts/run_bp.py --tag S1_seed_destroy5_k0_seedBragg_11300000 $SD --k0 "1 1 3 0 0 0 0 0" > $OUT/S1.log 2>&1
$PY -B -W error scripts/run_bp.py --tag S2_seed_destroy5_k0_e0 $SD --k0 "1 0 0 0 0 0 0 0" > $OUT/S2.log 2>&1
