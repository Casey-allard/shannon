# Checks and result files

All results are numerical and were re-run on wick with CUDA_VISIBLE_DEVICES="".

| script | result | content |
| :--- | :--- | :--- |
| `seed_xray.py` | `seed_xray_results.json` | corrected 6D/7D FFT top modes; block-local fractions; B4/B5 determinants |
| `bragg6_search.py` | `bragg6_search_results.json` | Toeplitz phase sweep, K=2/4/8 CP-SAT; random 3I+S sweep |
| `bragg6_phase_multi.py` | `bragg6_phase_multi_results.json` | 38-phase K=2 CP-SAT scan (1091 old vs 1089 new) |
| `bragg6_ejection.py` | `bragg6_ejection_results.json` | 64-corner 1-out/2-in blocker scan |
| `bragg6_tabu.py` | `bragg6_tabu_results.json` | 200-step 1-swap tabu walk |
| `f_lasserre.py` | `f_lasserre_results.json` | F1/F2 order-2 Lasserre SDP |
| `f3_entropy_search.py` | `f3_entropy_search_results.json` | multi-start F3 entropy search; new H=4.299721888 |
| `f3_entropy_sample2.py` | `f3_entropy_sample2_results.json` | 5000-vertex follow-up (4.31857) |
| `f3_entropy_refine.py` | `f3_entropy_refine_results.json` | powers/tilt/SLSQP refinement from the record (no improvement) |

Witnesses are `witness_toeplitz_bestphase_K8.npy` (1099), `..._K4.npy` (1096),
`witness_toeplitz_K2_phase_multi.npy` (1089) and the random-top K2 witnesses.
All were independently checked to have zero C7^6 edges.
