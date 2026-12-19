# Checks and witnesses

| file | content |
| :--- | :--- |
| `signrank_search.py` | calibration + C7² r=9/10 (100 seeds each) + C7³ r=35..40 multi-start |
| `signrank_calibration.json` | C5, C7, C5² r=4/5/6 calibration margins |
| `signrank_c7sq_results.json` | C7² r9/r10 margins, saved r10 witness references |
| `witness_c7sq_signrank_r10_verified.json` | Stage-18 r10 witness with margin, lambda_min, rank |
| `signrank_c7sq_r10_truncV.npy`, `signrank_c7sq_r10_V.npy` | r10 factors from reoptimization and random search |
| `signrank_c7cube_results.json` | C7³ r35/36/37/38/40 best margins and r41 reference |
| `trackm_simplex.py` | Track M tensor-contraction simplex-QP solver |
| `trackm_simplex_results.json` | all Psi lower bounds, baselines, supports, KKT |
| `witness_trackm_d*.npy` | best simplex probability vector for each requested (d,k) |
| `verify_results.py` | standalone reload/verification of sign-rank and Track-M witnesses |

Independent verifier: `python3 -B -W error verify_results.py` → `ALL PASS`.
