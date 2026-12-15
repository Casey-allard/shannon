#!/bin/bash
# Re-run the independent certificate checker on every available cert, then rebuild RESULTS.json.
cd /home/callard/shannon/research/socratic_step19_blackboard/track_m
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES= OPENBLAS_NUM_THREADS=2
PY="/home/callard/shannon/.venv/bin/python -B -W error"
: > logs/cert_check.log
for c in theta/*_cert.npz theta_m2/*_cert.npz; do [ -f "$c" ] && $PY v_cert_check.py "$c" >> logs/cert_check.log; done
$PY m_collect_results.py
