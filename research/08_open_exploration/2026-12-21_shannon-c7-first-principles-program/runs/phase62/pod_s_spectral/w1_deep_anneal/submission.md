# Phase 62 submission — `c7-s-w1`: deep anneal/evolution from record `.5590882802896164`

**Scope:** Phase 62, Pod S, task-246. Write scope only this directory.
**Verdict:** Deep multi-restart SA/repair/random-hitting search from Phase61 record `.5590882802896164` and old seeds completed3 independent runs: total351,405 proposals,97,698 valid evaluations, sum per-run unique valid RREFs95,411 (not cross-run deduped); times main464.56s, b180.44s, c179.16s. Best across all runs remains the same Phase61 record .5590882802896164 (D153,R2 .3340663669789663,RJ .25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838938), same K12 rows/identity order; direct validation rank4,hitting2400 bad0,D153, exact12! order DP identity optimal. No Rphi<.5590882802896164 and no Rphi≤0 found; top50 archives are mostly D153 with other D sizes also represented. No finite-only Θ claim.

## 1. Coverage/runs

Main84×1800+36 random trials:194,495 proposals,54,589 valid,53,319 unique,464.56s. b44×1400+14 trials:78,455/21,802/21,312,180.44s. c:78,455/21,307/20,780,179.16s. Variant d failed NumPy seed>2^32−1 unused. `01_deep_state*.json`, logs. Checkpoint/partial saving every~1200 proposals/chains.

## 2. Best/validation

Best K12 rows (same as Phase61 record, RREF identity): README. `03_validate_best.json`: rank4,bad0,D153 direct,Rphi.5590882802896164,R2.3340663669789663,RJ.25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937. `04_exact_order_best.json`: exact12! DP minRphi identity .5590882802896164. No lower/no Rphi≤0.

## 3. Files

`scripts/{fast_stats_m3.py,base_anneal.py,01_deep_anneal.py,01_deep_anneal_b.py,01_deep_anneal_c.py,03_validate_best.py,04_exact_order_best.py}`; outputs `{01_deep_state.json,01_deep_state_b.json,01_deep_state_c.json,03_validate_best.json,04_exact_order_best.json,summary.json}`; logs; README/submission. No files outside scope; no __pycache__; stochastic search not global proof.
