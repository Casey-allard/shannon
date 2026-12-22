# Phase 80 submission — `c7-s-w1`: frozen partial n24 order search D23163 (no lower Rphi)

**Scope:** Phase 80, Pod S. Write scope only this directory.
**Verdict:** Full-kernel n24 MITM split12+12 and independent split13+11 both D23163,Z10.509473441956603; direct hitting all7^8=5764801 good5764800 bad_all1 bad_nonzero0. Seed p36 Rphi1.0993884731217918,R2.6848302182853816,RJ.497420078379311; safe stats Rphi1.0993884731213397. Completed:276 single swaps (min Rphi=baseline; identity local optimum),276 contiguous reversals (min=baseline),250 sampled insertions (min .121338, −1.7e−15 noise, not validated lower); total803 raw evals. **No meaningful lower R_phi than baseline/rounding found.** Secondary best R2/RJ from swap(5,12): R2=.42583261191938515,RJ=.2728802519069857,Rphi1.1940698233532805>baseline. Random full perms/SA stage was running when frozen, no saved result; gauge/sign/structural not reached. Consolidated outputs/02_order_search.json, summary/README/submission saved. No Rphi≤0; partial not global; no finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,n24_lib.py,01_seed_validation.py,02_order_search.py}`; outputs `{01_seed_validation.json,02_single_swaps.json,03_hillclimb_rphi.json,04_reverse_insertion.json,02_order_search.json}`; log. No files outside scope; no __pycache__.
