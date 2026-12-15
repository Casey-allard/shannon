#!/bin/bash
cd /home/callard/shannon/research/socratic_step19_blackboard/track_m
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1
PY="/home/callard/shannon/.venv/bin/python -B -W error"
mkdir -p m2
for s in lowe rand; do for K in 3 4 5 6 7 8; do $PY m_alpha_cpsat.py frames/U_${s}_K${K}.txt m2/alpha_U_${s}_K${K}.json 3600 4 data/I_tandon.txt data/X_tandon.txt; done; done
