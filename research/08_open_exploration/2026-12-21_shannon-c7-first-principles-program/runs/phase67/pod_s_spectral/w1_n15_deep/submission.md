# Phase 67 submission — `c7-s-w1`: new n15 Rphi record `.700007271217` D451

**Scope:** Phase 67, Pod S. Write scope only this directory.
**HEADLINE:** New n15 Rphi record **.7000072712166161** (R2=.4257401471622124,RJ=.33071044732193844,Rfull=-.16227928678795545,Ea5.028424058018903,target2.9610508936797304,Cfull.060884807185510065,Z4.349988393135243,D=451,rank5,hitting16806 bad0, order identity), improving Phase65 D539 .7019461729036869 by .00193890168707. K15 rows in README/JSON; raw variant b/c chain2 scores .7000072712166232/.6241; independent p36.stats validation .6161.

## 1. Coverage/validation

Three partial deep runs (main2/30,b2/20,c2/20): total proposals12,399, valid1,576, per-run unique sum1,577; times50.65s/47.45s/47.82s; stopped urgent; states complete=false. Local coordinate order hillclimb on old D539 all105 swaps+iters: identity already local optimum. `03_validate_deep_best.json`: rank5,bad0/16806,D451,p36 stats above. Predicted n18 propagation n15new⊕L3: Rphi .8524979341702665,D1353,R2 .5069913582508654,RJ .4119616584105908,Rfull -.08102807569930287,Ea5.7926720211301035,target3.411087940685448,Cfull.035790962378053015,Z5.83694656835274 (not independently constructed here). No Rphi≤0; stochastic/partial not global proof; no finite-only Θ claim.

## 2. Files

`scripts/{fast_stats_m3.py,n15_lib.py,02_deep_n15.py,_b.py,_c.py,03_validate_deep_best.py}`; outputs `{02_deep_n15_state.json,_b.json,_c.json,03_validate_deep_best.json,01_order_local_best.json,summary.json}`; logs. No files outside scope; no __pycache__.
