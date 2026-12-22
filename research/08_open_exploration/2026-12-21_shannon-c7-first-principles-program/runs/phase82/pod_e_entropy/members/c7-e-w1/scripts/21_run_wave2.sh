#!/bin/bash
# Wave2: fresh-seed structural SA / gauge-SA / sampled column replacements, 6 workers.
set -u
cd "$(dirname "$0")/.."
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
SECS=${1:-240}
OUT=outputs/search
mkdir -p "$OUT" outputs/logs
$PY -B -W error scripts/11_search.py --mode colsa --seed 821001 --seconds $SECS --tag w2_colsa_s821001 --temp 0.08 --tau 70 --max-steps 160 --stag-sec 70 --order-prob 0.12 --outdir $OUT > outputs/logs/search_w2_colsa_s821001.log 2>&1 &
$PY -B -W error scripts/11_search.py --mode colsa --seed 821002 --seconds $SECS --tag w2_colsa_s821002 --temp 0.15 --tau 80 --max-steps 160 --stag-sec 70 --order-prob 0.12 --outdir $OUT > outputs/logs/search_w2_colsa_s821002.log 2>&1 &
$PY -B -W error scripts/11_search.py --mode gauge_sa --seed 821003 --seconds $SECS --tag w2_gauge_s821003 --temp 0.10 --tau 60 --max-steps 120 --stag-sec 60 --order-prob 0.15 --outdir $OUT > outputs/logs/search_w2_gauge_s821003.log 2>&1 &
$PY -B -W error scripts/11_search.py --mode gauge_sa --seed 821004 --seconds $SECS --tag w2_gauge_s821004 --temp 0.05 --tau 80 --max-steps 160 --stag-sec 70 --order-prob 0.20 --outdir $OUT > outputs/logs/search_w2_gauge_s821004.log 2>&1 &
$PY -B -W error scripts/11_search.py --mode sample_cols --seed 821005 --seconds $SECS --tag w2_samp_s821005 --outdir $OUT > outputs/logs/search_w2_samp_s821005.log 2>&1 &
$PY -B -W error scripts/11_search.py --mode sample_cols --seed 821006 --cols 11,16,17,21,22,23,1,3,5,6,14,19,18,0,20 --seconds $SECS --tag w2_sampbig_s821006 --outdir $OUT > outputs/logs/search_w2_sampbig_s821006.log 2>&1 &
wait
echo WAVE2_ALL_DONE $(date +%H:%M:%S)
