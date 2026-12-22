# Phase 71 submission — `c7-s-w1`: partial n18 deep anneal from D2069 `.820148703660`

**Scope:** Phase 71, Pod S. Write scope only this directory.
**Verdict:** Independent n18 evaluator (RREF6x18,hitting117648,split9+9 MITM,fast_stats_m3); main D2069-seeded SA/repair run reached chain3/24:650 proposals,277 valid,276 unique,91.58s. Best remains current D2069 baseline **R_phi=.8201487036600299** (validated .8201487036600317,D2069,rank6,hitting117648 bad0,Z5.836946568352741,R2 .5210083565049737,RJ .3715502260713266,Rfull -.3661345472349438,Ea6.359843424194516,target3.7450739710074656,Cfull.03408358381113028). No lower than .8201487036600299 and no Rphi≤0 found in frozen partial. Local order hillclimb all153 swaps: identity already local optimum. Seed outputs: D2069 .82014870366007; D1689 .839975619; D1353 .852497934; D1617 .854436836; D1683 .855935685; D1681 .859365582. First launch accidentally ran3 identical main copies; stopped; genuine b/c scripts seeded distinct but killed before chain0 checkpoint→no b/c state. Only main D2069-seeded state valid (`01_n18_state_main.json`). Partial search not global; no finite-only Theta.

## 1. Files

`scripts/fast_stats_m3.py`,`n18_lib.py`,`01_anneal_n18.py`,`01_anneal_n18_b.py`,`01_anneal_n18_c.py`,`03_validate_best_n18.py`; outputs `01_n18_state_main.json`,`01_n18_state.json`,`01_order_local.json`,`03_validate_best_n18.json`,`summary.json`; logs. No files outside scope; no __pycache__.
