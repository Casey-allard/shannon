# Phase-5 claim ledger — c7-t-w5

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | w2 Phase-5 exact certificates: all 11 verified exactly over Q (P3rec6,8,10,11,13,15, E77_2, coordblock_p3_23_ones, P3rec9, E77_7, E77_17); mode convention [0,2,1] where mode_pair says so | computer-assisted-exact audit | outputs/audit_w2_all_phase5.json, log |
| 2 | Consequence: all 7 hard P3 sealed; hard 77 sealed E77_2,7,8,9,17,20,30; remaining certificate-less 9: E77_0,6,10,11,13,16,24,28,F567 O34 | status | OBSTRUCTION_P5.md §2 |
| 3 | E77_17 Krawczyk64 exact-rational audit ACCEPT: 32 offdiag, ranks (7,7,7), escape-free; full J rank mod 2 primes [64,64]; inclusion all 64 equations at radius 1/1e8, exact margin 7.396319396551111e-09; Q>=4 exact; maps-only rank64 ⇒ generic on 39-dim stratum | computer-assisted-exact | outputs/exact_audit_E77_17.json/log |
| 4 | Support-size threshold ≤6 offdiag (support ≤13) all-T coordinate-sealed; sharp at 7; P3 and all 77 families | proved + MILP exact | OBSTRUCTION_P5.md §1 |
| 5 | Attempt to extend all-T to offdiag=7: fixed block ansatz fails for random coefficients on P3 idx25/28; deeper numeric solves still succeed; no proof beyond ≤6 | open/negative attempt | §1 |
| 6 | All-T Q>=4 for size-21 slice strata (rel(0,±1)) over F2: all 2^14 cyclic-tridiagonal matrices with nonzero diag have rank≥4 (exhaustive) | computer-assisted-exact (F2) | §1 |
| 7 | w4 Phase-5 flagged algebraic failures (rms 7.9e-6/3.3e-7/1.04e-8) are shallow-optimization false alarms: deeper solves yield residual 6.6e-17/1.1e-15/5.2e-16/1.7e-16 | numerical + audit-finding | §4 |
| 8 | F567 O34 numeric-only: general max numeric rank 58–59, no rank64, symmetric 37–39; F357/F367 accepted via repaired 40x40 Krawczyk | numeric/accepted | §4; PodV ledger |
| 9 | w3 Phase-5 max ranks: only E77_17 reached rank64/Krawczyk64; other hard candidates 51–60; perturbation no new | numeric diagnostic | w3 p5_search.json; §4 |
| 10 | w1 search_remaining numeric only; E77_2 own Krawczyk failed (negative margin) but w2 exact block cert proves E77_2 | audit/fact | w1 outputs; §4 |
| 11 | Errata reconciled: w2 phase4 exhaustive block scan invalid; 36x36 O34 Krawczyk withdrawn; repaired 40x40 F357/F367 only; containment tangent-only retracted; combined-rank wording invalid; hard-screen exact-per-log unverified; border-rank LBs not subrank; w4 rank-count 10+2=12; F567 numeric | corrected | §5 |
| 12 | ML-P5: seal nine remaining hard candidates (exact rational/Krawczyk/structural Q>=4) or exhibit Q(T)=3 & H(T)<theta; no Q~>=7/2 theorem | open | §6 |
