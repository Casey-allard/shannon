#!/bin/bash
cd /home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1
PY="/home/callard/shannon/.venv/bin/python -B -W error"
for g in g710 gbridge900 g3frame; do $PY m_alpha_cpsat.py /home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/${g}_verts.txt m1/alpha_${g}.json 1800 4 data/I_tandon.txt data/X_tandon.txt; done
$PY m_alpha_cpsat.py frames/U_closure_k2.txt m1/alpha_g712.json 1800 4 data/I_tandon.txt data/X_tandon.txt
for p in 0 1 2 3; do $PY m_alpha_cpsat.py m1/part3_union_$p.txt m1/alpha_part3_union_$p.json 1800 4 data/I_tandon.txt data/X_tandon.txt; done
