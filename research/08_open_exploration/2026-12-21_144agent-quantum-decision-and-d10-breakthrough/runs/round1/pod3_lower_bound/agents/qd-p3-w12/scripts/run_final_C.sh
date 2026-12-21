#!/bin/bash
# Field dynamics probes + complex twisted-phase BP decimation (d=8).
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES=""
OUT=outputs/final
$PY -B -W error scripts/field_probe.py --tag probe_real_k0_zero --scheme real --k0 "0 0 0 0 0 0 0 0" --eps 1.0 --z 4000 --eta 0.2 --iters 6 --out $OUT/probe_real_k0_zero.json --fft-at-end > $OUT/probe_real_k0_zero.log 2>&1
$PY -B -W error scripts/field_probe.py --tag probe_real_k0_seedBragg_11300000 --scheme real --k0 "1 1 3 0 0 0 0 0" --eps 1.0 --z 4000 --eta 0.2 --iters 10 --out $OUT/probe_real_k0_seedBragg_11300000.json --fft-at-end > $OUT/probe_real_k0_seedBragg_11300000.log 2>&1
$PY -B -W error scripts/field_probe.py --tag probe_real_k0_generic_12345612 --scheme real --k0 "1 2 3 4 5 6 1 2" --eps 1.0 --z 4000 --eta 0.2 --iters 10 --out $OUT/probe_real_k0_generic_12345612.json --fft-at-end > $OUT/probe_real_k0_generic_12345612.log 2>&1
$PY -B -W error scripts/field_probe.py --tag probe_complex_k0_e0 --scheme complex --k0 "1 0 0 0 0 0 0 0" --eps 1.0 --z 4000 --eta 0.2 --iters 6 --out $OUT/probe_complex_k0_e0.json --fft-at-end > $OUT/probe_complex_k0_e0.log 2>&1
CX="--scheme complex --eps 1.0 --z 4000 --eta 0.2 --iters 6 --rounds 8 --batch 1500 --outdir $OUT"
$PY -B -W error scripts/run_bp.py --tag C1_complex_scratch_k0_seedBragg_11300000 $CX --k0 "1 1 3 0 0 0 0 0" > $OUT/C1.log 2>&1
$PY -B -W error scripts/run_bp.py --tag C2_complex_scratch_k0_e0 $CX --k0 "1 0 0 0 0 0 0 0" > $OUT/C2.log 2>&1
