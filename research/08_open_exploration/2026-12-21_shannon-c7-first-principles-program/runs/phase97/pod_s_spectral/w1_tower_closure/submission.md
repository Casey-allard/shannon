# Phase 97 submission — `c7-s-w1`: independent tower closure, N900 expansion, pmax fixed point .5260475418008436

**Scope:** Phase 97, Pod S. Write scope only this directory.
**Verdict:** Independently reconstructed atoms n3..n21 D sizes3,11,47,153,563,2069,7721 and q vectors n21/n12 from own cosets/MITM; q maxima n21(.4968534945908336 k10,.5797618105524004 k13), n12(.4538884853585831,.5910606051925337 k10); deltas .0005953362599038226/.0035518952554370875. Formula verified: N900 DP matches Phase96 closure≤300 maxdR3.80e−13,maxdpmax2.22e−16; 84 improvements vs Phase95 baseline exactly. Analytic common pmax fixed point p*≈.5260475418008436: H21 coord13 q0=.4664292012952373,q1=.5797618105524004→p*=.5260475418008435; H12 coord10 q0=.4538884853585831,q1=.5910606051925337→p*=.5260475418008436. pmax monotone→p*; stable by n291 frontier1; N900 pmax .5260475418008435. Extension N900 0.88s,maxfrontier13; >300 gives200 new-length tower states (172 F2,28 add), no existing Phase96 records >300 and no new strict record improvements beyond300; all≤300 unchanged. n900 R=40.576722975124014,pmax=.5260475418008435,comp f2 n21 of879. Exact Decimal audit vs Phase96 exact84 records in summary.json; no new strict record exact replay triggered. No unified Θ; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n15_search_lib.py,n18_lib.py,n21_lib.py,01_reconstruct_extend.py,02_closure_extend.py}`; outputs `{01_atoms_q.json,02_closure_n900.json,summary.json}`; README/submission. No files outside scope; no __pycache__.
