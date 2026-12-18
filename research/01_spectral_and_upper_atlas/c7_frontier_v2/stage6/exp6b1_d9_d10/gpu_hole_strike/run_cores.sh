#!/bin/bash
# sequential core-product SA strikes (opus-gpu-strike); logs in run_core/
cd /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/gpu_hole_strike
./prod_sa probs/core_HE0_2541.bin run_core/HE0_seeded 1200 512 0.8 0.03 3000000
./prod_sa probs/core_MAX_THETA.bin run_core/MAXTH_cold 1200 512 0.8 0.03 3000000
./prod_sa probs/core_E0K3_744.bin run_core/E0K3_long 900 512 0.6 0.02 20000000
