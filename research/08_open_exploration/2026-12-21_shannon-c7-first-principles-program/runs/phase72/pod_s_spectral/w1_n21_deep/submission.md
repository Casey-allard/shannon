# Phase 72 submission — `c7-s-w1`: partial n21 deep anneal from D6207 `.972639366614`

**Scope:** Phase 72, Pod S. Write scope only this directory.
**Verdict:** Independent n21 evaluator (RREF7x21,two-stage hitting823542,split10+11 MITM,fast_stats_m3). Three distinct D6207-seeded SA/repair workers frozen at chain0: main props406 valid187 uniq189 sec80.11; b326/140/142/66.08; c326/146/148/61.27; total proposals1058, valid473, sum unique479. Best remains D6207 baseline **R_phi=.9726393666136804** (validated .9726393666137119,D6207,rank7,hitting823542 bad0,Z7.832192218161072,R2 .6022595675936238,target4.195111018013183). No lower than .9726393666136804 and no Rphi≤0 found; local order all210 swaps identity local optimum. Seeds D6207 .972639366614, D6193 .984332360393, D6273 .988771071439, D5067 .992466281958. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,01_anneal_n21.py,_b.py,_c.py,03_validate_best_n21.py}`; outputs `{01_n21_state.json,_b.json,_c.json,01_order_local.json,03_validate_best_n21.json,summary.json}`; logs. No files outside scope; no __pycache__.
