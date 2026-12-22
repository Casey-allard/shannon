# Phase 85 submission — `c7-s-w1`: n15 D563 random-gauge structural/order SA, no lower

**Scope:** Phase 85, Pod S. Write scope only this directory.
**Verdict:** n15 final rank5 seed full hitting16806 bad0,D563,Z4.349988393135242,Rphi safe.6874849560509926 (given .6874849560509868),R2.4250354480634222,RJ.3079638415747916. Order search completed55.82s:105 swaps (min .6874849560509921 tie −5e−16), hillclimb local iter0,3000 random permutations (best .7010428835),3000 permutation SA iters; no lower; bestR2/RJ secondary .176946749/.098211185 at order [0,1,2,13,4,5,6,7,8,9,10,11,12,3,14] but Rphi .814278686>baseline. Structural/gauge SA completed both workers40 chains×250 steps: main props10040 rank_reject5745 rank5/hitpass4295 Drebuilds4295; b props10040 rank_reject5776 rank5/hitpass4264 Drebuilds4264; total proposals20080 rank_reject11521 rank5/hitpass8559 Drebuilds8559; no IMPROVED history; best baseline. NO lower/no Rphi≤0. Full hit16806 + full-kernel MITM7+8 D rebuild every rank5 candidate; no D-slicing. No additive propagation triggered. No finite-only Theta.

## 1. Files

`scripts/{fast_stats_m3.py,n15_lib.py,n15_search_lib.py,02_order_search.py,03_structural_sa.py}`; outputs `{01_seed_validation.json,02_swaps.json,03_hillclimb_rphi.json,04_order_all.json,05_state.json,05_state_b.json,summary.json}`; logs. No files outside scope; no __pycache__.
