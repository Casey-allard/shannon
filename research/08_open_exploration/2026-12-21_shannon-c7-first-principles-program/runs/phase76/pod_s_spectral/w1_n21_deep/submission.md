# Phase 76 submission — `c7-s-w1`: partial n21 deep anneal from current D7633 `.960679731742`

**Scope:** Phase 76, Pod S. Write scope only this directory.
**Verdict:** Full-kernel MITM n21 evaluator; partial SA/repair from CURRENT D7633 ordered record .9606797317418057. Frozen states: main chain0 props357 valid163 unique165 sec59.38; b chain1 568/297/300/120.14; c chain1 568/299/302/126.07; total proposals1493, valid759, sum unique767. Best remains baseline D7633 .9606797317418057 (validated .9606797317418145,D7633,rank7,full hitting823542 bad0,Z7.832192218161072,R2 .6198393001165234,target4.439721362652061); no lower than baseline and no Rphi≤0. Local order all210 swaps identity already local optimum. Seed values: D7633 current .960679731742, oldD7633 .964476623869, D7317 .969450504133, D6207 .972639366614, D6193 .984332360393, D6273 .988771071439. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,01_anneal_n21.py,_b.py,_c.py,03_validate_best_n21.py}`; outputs `{01_n21_state.json,_b.json,_c.json,01_order_hillclimb.json,03_validate_best_n21.json,summary.json}`; logs. No files outside scope; no __pycache__.
