# Phase 78 submission — `c7-s-w1`: partial n21 deep anneal from current D7721 `.946897810168`

**Scope:** Phase 78, Pod S. Write scope only this directory.
**Verdict:** Full-kernel MITM n21 evaluator; partial SA/repair from CURRENT D7721 `.9468978101681191` (raw .9468978101684291). Saved states b chain0 props289 valid156 unique161 sec70.65; c chain0 289/145/152/78.42; total proposals578 valid301 sum unique313. Main frozen before chain0 checkpoint, no state. Best remains baseline `.9468978101681191` (independent validation .9468978101681351,D7721,rank7,full hitting823542 bad0 via both MITM splits,Z7.832192218161073,R2 .6035790071966884,target4.4136727443008965); NO lower and NO Rphi≤0. Local order all210 swaps identity already local optimum. All saved complete=false; no IMPROVED lines. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,01_anneal_n21.py,_b.py,_c.py,03_validate_best_n21.py}`; outputs `{01_n21_state_b.json,01_n21_state_c.json,01_order_hillclimb.json,03_validate_best_n21.json,summary.json}`; logs. No files outside scope; no __pycache__.
