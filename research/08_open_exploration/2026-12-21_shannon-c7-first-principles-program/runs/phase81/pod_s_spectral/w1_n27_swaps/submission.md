# Phase 81 submission — `c7-s-w1`: n27 D84931 all351 single swaps, no lower Rphi

**Scope:** Phase 81, Pod S. Write scope only this directory.
**Verdict:** Order-only on current n27=n21(D7721)⊕n6best, full D set84931,Z14.101930717569086,rank9. All C(27,2)=351 single swaps evaluated: min Rphi=1.2437452145074177 safe vs baseline1.2437452145074186 (−9e−16 tie/rounding; baseline p36 1.2437452145094783); steepest-swap Rphi hillclimb local optimum at iter0. Random transposition SA partial200/400 iters, no gains, distinct orders evaluated547. Secondary best swap(5,12): R2=.5165361907777566,RJ=.33752006026737025,Rphi=1.3384265647393576>baseline. No lower Rphi; no Rphi≤0. Full D set; no D-slicing; hitting theorem unchanged (n21 full823542 bad0 & n6 full48 bad0, OR theorem total7^9=40353607 nonzero40353606 bad0). No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n21_lib.py,n27_lib.py,01_seed_validation.py,02_order_search.py}`; outputs `{01_seed_validation.json,02_single_swaps.json,03_hillclimb_rphi.json,04_sa_swap_partial.json,summary.json}`; log. No files outside scope; no __pycache__.
