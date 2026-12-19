# Checks and result files

All numerical scripts were run on wick with `CUDA_VISIBLE_DEVICES=""`.

| script | result | content |
| :--- | :--- | :--- |
| `f4_entropy_search.py` | `f4_entropy_search_interrupted_results.json` | F4 seeds + first 64 random LP vertices (min p2^2); interrupted during power-4 seed1 |
| `f4_entropy_followup.py` | `f4_entropy_followup_results.json` | 64 more random vertices (min 6.078) + local descent LP at p2^2 (objective0); p4 witness |
| `c5_calibration.py` | `c5_calibration_results.json` | C5^4 25-code: 0 edges, H=ln25, Δ4=0 |
| `gibbs_dual_diagnostic.py` | `gibbs_dual_diagnostic_results.json` | Δ1–Δ3 table, relative entropy, affine dual=0, Rényi-2/DNN collapse |
| `f_dnn_n3.py` | (no result) | n=3 DNN lift attempted; SCS/CVXPY std::bad_alloc |
| `bragg7_toeplitz_scan.py` | `bragg7_toeplitz_scan_results.json` | exhaustive 531441 Toeplitz7 patterns; best connected det4029 r_min1.88682 |
| `bragg7_random_scan.py` | `bragg7_random_scan_results.json` | 1.2M random 3I+S samples, 37798 accepted; max r_min1.6804 |
| `bragg7_phason_search.py` | `bragg7_phason_results.json` | phase-tuned CP-SAT on toep4029 and toep4030; K2/K4 |
| `bragg5_window_search.py` | `bragg5_window_search_results.json` | 30 random frozen windows, all OPTIMAL367 |
| `bragg5_cluster_windows.py` | `bragg5_cluster_windows_results.json` | 12 radius-2 cluster windows, all OPTIMAL367 |

Witnesses: `witness_f4_p2tensor2.npy` (F4 best = p2⊗p2), and
`witness_bragg7_toep4029_K{2,4}.npy`, `witness_bragg7_toep4030_K{2,4}.npy`
(all zero-edge).  No 5D 368 witness was found.
