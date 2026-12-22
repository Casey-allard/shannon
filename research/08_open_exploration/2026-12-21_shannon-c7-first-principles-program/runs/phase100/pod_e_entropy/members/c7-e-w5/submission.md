# c7-e-w5 Phase100 submission — PTC audit PASS (scope-corrected)

**Verdict:** PASS WITH MANDATORY SCOPE CORRECTION. Literal `H_B=max_{a notin rowspace K_B} P(a.y=0)=1` for B=n21,n24new,n30new because D_B spans strict W⊊ker K_B (def1/2/1); these are counterexamples to any literal H_B bound, not rate counterexamples. Valid statement must restrict to `a|_W != 0`.

**Verified independently:** D sizes 7721/22755/355543 byte-equal to w1/w2; ranks K 7/8/10, dim W 13/14/19, dim kerK 14/16/20; exact Z 7.83219221816107049…/10.50947344195660018…/18.92239902041132303…; exact Decimal Rφ matches pinned 79 digits; weight enumerators match.

**Corrected-domain bound:** Weight≤2 exact max P0=.90908101997352494 all three (pairs (1,6),(4,9),(10,15)); w1 final search and w2 search both .909081019973525 nonzero-W (w1 transient 1.0 zero-vector rejected as degenerate). w3 c21 forced DFS (sound, closed_end=0) proves outside≥.01054039427658678866 for all nonzero a on W ⇒ H_B^W≤.9894596<H_thr21, and ≥c21>Bmax21=.0049956457778 ⇒ outer A=n21 hyperplane no-beat. Effective rank split required: ambient rank≥2 not enough; remaining open case U(W)⊆span(t_A) (ℓ:W→F7, P1 search-only <p*) not closed.

**Thresholds:** H_thr21=.9894596057234142; H_thr12=.9318242670595942; c21=.01054039427658577; **c12=.068175732940405814 (not .068158)**. w3 only proved c21; c12 n21 DFS did not finish in 90s (w3 150s), so c12 threshold bound NOT established. Outer A=n12 excluded by ideal effective lower-bound rates .045471689/.045914020/.045697646 (B=n21/n24/n30) all >γ21 by ≥.000396.

**Files:** README.md, submission.json/md, scripts/01..05, outputs/*.json+logs. Recurrence-only, no Θ claim, corridor unchanged.
