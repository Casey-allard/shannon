# Phase 92 submission — `c7-s-w1`: exact 2^18 order DP on n18 D2069 — no lower Rphi

**Scope:** Phase 92, Pod S. Write scope only this directory.
**Verdict:** Exact Held-Karp over ALL2^18 subsets/2,359,296 transitions on full D2069: DP phi mincost4.56522267466744,target3.7450739710074656, implied Rphi=.820148703659974 vs baseline .8201487036600725 (diff−9.86e−14 rounding; given .8201487036600299). NO lower n18 Rphi; identity is among optimal orders; **362,880 (=9!) optimal orders tie at tol1e−11** (w2 independent agrees); propagation not triggered. R2 secondary optimum .13508147348261668 (baseline .5210083565050341) at order[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17], count276480, Rphi1.03369668395255>baseline. RJ secondary optimum .03312855932843828 (baseline .37155022607158417) at order[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17], count2822400, Rphi1.032953299770027>baseline. Tiny n=4 brute24 orders matches DP exact diff0; full-kernel validation D2069 hit117648 bad0 baseline+secondary orders; EC in 03_validation.json. No Rphi≤0; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n18_lib.py,01_dump_n18D.py,order_dp.cpp,03_validate_and_brute.py}`; outputs `{n18_D_p.txt,order_dp.log,test_order_phi.json,test_order_R2.json,test_order_RJ.json,03_validation.json,02_order_dp.json,summary.json}`; README/submission. No files outside scope; compiled binary removed; no __pycache__.
