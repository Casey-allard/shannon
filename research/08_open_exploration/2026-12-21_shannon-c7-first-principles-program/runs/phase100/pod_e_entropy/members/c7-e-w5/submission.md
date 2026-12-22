# c7-e-w5 Phase100 submission — PTC audit UPDATED after w3 Z correction

**Verdict:** PASS AFTER MANDATORY Z CORRECTION. Old w3 `03_dfs_*_c21` all-three claim INVALID: old `ZD=Σ_pairs u^w=(Z_true−1)/2`, missing zero row/factor2; pair masses inflated by `2.2927318 / 2.2103166 / 2.1115922` (n21/n24/n30). Corrected `Z=1+2Σ_pairs u^w` matches my exact full-D Z to >60 digits.

**Corrected w3 DFS status:**
- c21: n21 `03_dfs_n21_c21` nodes487 closed_rank244 closed_end0 proved (exact Decimal DFS); n24new nodes11889 closed_rank5945 proved; n30 old 03 stale REJECTED; corrected n30 proved via `05_opt_n30_c21` nodes4509 pruned_S2182 gaps 4.60e−6/3.40e−5.
- c12: n21 proved `05_opt_n21_c12` nodes26847 gaps3.72e−7/1.32e−5; n24new proved nodes84599 gaps2.32e−7/6.60e−6; **n30 c12 output exists but proved=false (node cap, 11095 nodes, ok=false) — NOT closed**.

**Other verified:** D 7721/22755/355543 byte-equal w1/w2; spans dim 13/14/19 strict inside ker 14/16/20; exact Z & Decimal Rφ; literal H_B=1 witnesses in ann(W) ⇒ require a|_W≠0; weight≤2 max .909081019973525 consistent w1/w2 searches; thresholds H_thr21 .9894596057234142, H_thr12 .9318242670595942, c21 .01054039427658577, **c12 .068175732940405814 (not .068158)**; Bmax21 .00499564578. Corrected c21 > Bmax21 recovers outer-n21 hyperplane no-beat all three B. Outer n12 excluded by ideal rates .045471689/.045914020/.045697646 >γ by ≥.000396. Open: rank(U|_W)≤1 / U(W)⊆span(t_A) arbitrary ℓ (search-only P1max<p*). Recurrence-only, no Θ, corridor unchanged.
