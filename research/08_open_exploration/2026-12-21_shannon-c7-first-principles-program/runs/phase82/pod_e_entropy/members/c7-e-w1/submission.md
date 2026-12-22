# Submission c7-pod-e/p82-w1 — Phase82

**No strict improvement; n24 D23163 record holds.** Baseline exact verified: rank 8, pivots [0,1,2,3,4,7,11,21], hitting bad 0 / 5,764,800 (pivot-exact + direct brute), D=23163 by MITM 12+12 and 13+11, product D7721×3, Decimal120 R_phi `1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649084803807224798836814`.

- **Wave1 completed:** exhaustive feasible single-column replacement over cols [4,7,8,9,10,12,13,15], **3,982/3,982** nonzero feasible candidates evaluated in ~256 s with 6 workers (1539 CPU-s), D range 18,237–32,063 (138 distinct D), **0 strictly below baseline**, 12 float ties (all D=23163), best non-tied +0.0083073939760080317… above baseline (D=27301).
- **Exact tie audit:** `w1_top_00` (j=9, v=[0,0,0,0,4,0,0,0]) different D digest but Decimal120 delta **0E-119** = exact tie, not below.
- **Wave2 fresh seeds 821001–821006** (modes colsa/gauge_sa/sample_cols) launched then SIGTERM'ed on parent FINALIZE NOW after ~15 s; only two gauge-start evaluations logged (1.6856, 1.7599), zero persisted candidate evals — not claimed as completed search.
- **n3 additive lift check:** 8/57 lines hitting (D=3, R_phi .1524906629536505, order-invariant), 0/57 rank2 planes hitting, all 8 blockdiag lifts tie baseline.
- No R_phi≤0, no negative R2, no new record; finite search only; corridor unchanged; EOH out of scope. Full details in `README.md`, `submission.json`, `outputs/`, `scripts/`.
