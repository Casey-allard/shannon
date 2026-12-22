# Phase 77 submission — `c7-s-w1`: partial n21 deep anneal from current ordered D7633 `.959411492901`

**Scope:** Phase 77, Pod S. Write scope only this directory.
**Verdict:** Full-kernel MITM n21 evaluator; partial SA/repair from CURRENT ordered D7633 `.9594114929005944` (raw .9594114929008253). Frozen states: main chain0 props358 valid180 unique186 sec69.14; b chain0 288/142/147/53.79; c chain0 288/133/138/49.86; total proposals934, valid455, sum unique471. Best remains baseline `.9594114929005944` (independent validation .959411492900581,D7633,rank7,full hitting823542 bad0 via both MITM splits,Z7.832192218161073,R2 .6098371161027742,target4.43972136265206,Rfull -.494143490134); NO lower and NO Rphi≤0. Local order all210 swaps identity already local optimum. All complete=false; no IMPROVED lines. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,01_anneal_n21.py,_b.py,_c.py,03_validate_best_n21.py}`; outputs `{01_n21_state.json,_b.json,_c.json,01_order_hillclimb.json,03_validate_best_n21.json,summary.json}`; logs. No files outside scope; no __pycache__.
