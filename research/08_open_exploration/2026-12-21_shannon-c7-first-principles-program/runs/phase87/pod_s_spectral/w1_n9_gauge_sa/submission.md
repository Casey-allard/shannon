# Phase 87 submission — `c7-s-w1`: deep structural/order search on n9 D41, no lower Rphi

**Scope:** Phase 87, Pod S. Write scope only this directory.
**Verdict:** n9 rank3 seed full hitting342 bad0,D41,Z2.4159773526158608,Rphi safe.4296827911491288 (given .429682791149131),R2.26145148765147996,RJ.20262957313767238. Partial exhaustive9! order:168000/362880 perms across4 shards (42000 each), fails0, min Rphi remains baseline .4296827911491288,D41; secondary best R2=.09251592367447459 and best RJ=.06148185224613134 at order [0,3,1,5,2,4,6,7,8], Rphi=.5105623785057414>baseline (secondary only). Structural SA both complete40 chains×350 steps: main props14040 rank_reject8405 rank3/hitpass5635 Drebuilds5635; b14040/8350/5690/5690; totals28080/16755/11325/11325; no IMPROVED history; best baseline. NO lower/no Rphi≤0; n30 propagation not triggered. Full hit342+MITM4+5 D every rank3; no D-slicing; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n9_search_lib.py,02_order_exhaustive.py,03_structural_sa.py}`; outputs `{01_seed_validation.json,02_order_shard_0..3.json,03_state.json,03_state_b.json,summary.json}`; logs. No files outside scope; no __pycache__.
