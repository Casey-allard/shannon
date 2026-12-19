# Checks and result files

| script / file | content |
| :--- | :--- |
| `minrank_ap_only.py` / `minrank_ap_only_results.json` | 40-start AP tail residuals for C5², C7, C7² over R and C |
| `minrank_search.py` / `minrank_lbfgs_partial_results.json` | earlier AP+L-BFGS runner; partial stdout (crashed/killed in C7² L-BFGS) |
| `finite_field_status.json` | prior Cycle-8/Cycle-18 finite-field minrank record and closure citation |
| `h11223_cpsat.py` / `h11223_cpsat_results.json` | cold CP-SAT on 2,401-vertex H: 303, bound470 |
| `h11223_cpsat_warm.py` / `h11223_cpsat_warm_results.json` | B343-hinted CP-SAT: 339, bound470 |
| `continuous_packing.py` | soft-L∞ overlap Adam+L-BFGS-B optimizer |
| `continuous_m368_d5_results.json` | 8 starts, best loss124.539351 |
| `continuous_m1120_d6_results.json` | 1 start, loss724.046492 |

All results are numerical.  The rank≤11 minrank target and the 343-vertex
quotient target≥53 are already closed in prior records; see the campaign
README for exact citations.
