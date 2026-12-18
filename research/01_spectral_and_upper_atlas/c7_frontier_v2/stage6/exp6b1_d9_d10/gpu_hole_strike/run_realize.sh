#!/bin/bash
cd /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/gpu_hole_strike
PROD_DUMP_ALL=run_realize/lin_T150_all.bin ./prod_sa_v2 probs/realize_lin.bin run_realize/lin_T150 240 256 150 4 2000000
/home/callard/shannon/.venv/bin/python realize_prob.py score run_realize/lin_T150_all.bin 256 > run_realize/lin_T150_score.txt 2>&1
PROD_DUMP_ALL=run_realize/lin_T40_all.bin ./prod_sa_v2 probs/realize_lin.bin run_realize/lin_T40 240 256 40 2 2000000
/home/callard/shannon/.venv/bin/python realize_prob.py score run_realize/lin_T40_all.bin 256 > run_realize/lin_T40_score.txt 2>&1
