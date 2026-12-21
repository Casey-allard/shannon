# Phase-6 claim ledger — c7-t-w5

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | All 9 remaining candidates have mode-swap symmetry: E77_0,6,10,11,13,16,24,28 swap01; F567_O34 swap12; S3 autos exactly 2; 40 equation orbits (24 duplicates) | exact-check | outputs/symmetry_reproduction.json/log; OBSTRUCTION_P6 §1 |
| 2 | Symmetric Krawczyk40 exact-rational audit E77_0 ACCEPT: J40 rank [40,40] mod two primes, selected J rank [40,40], inclusion all 40 distinct equations, exact margin 9.99991200956174e-11 at r=1/1e10; covers all 64 rows by swap symmetry; Q>=4 exact | computer-assisted-exact | outputs/exact_audit_sym40_E77_0.json/log |
| 3 | Same for E77_10: margin 9.998524162627578e-11 ACCEPT | computer-assisted-exact | outputs/exact_audit_sym40_E77_10.json |
| 4 | Same for E77_11: margin 9.999934214022232e-11 ACCEPT | computer-assisted-exact | outputs/exact_audit_sym40_E77_11.json |
| 5 | w1 corrected exact audits agree (E77_0,10,11); earlier w1 E77_0 negative-margin log was buggy/superseded | audit | w1 audit_krawczyk40_w3.log; OBSTRUCTION_P6 §2 |
| 6 | Symmetric existence proof does NOT imply full 84-var maps-only rank64; no generic stratum dominance claimed from symmetric Krawczyk40 | caveat | §2 |
| 7 | Updated remaining certificate-less set = 6: E77_6,13,16,24,28,F567_O34_allones; E77_0,10,11 newly sealed | status | §2 |
| 8 | E77_6 NO_RANK40_SYMMETRIC_POINT (record max_rank ambiguous 39/40; no accepted pass); E77_13,16,24,28,F567 pending/numeric-only | audit/numeric | w3 p6 json/log; §4 |
| 9 | F2 slice bonus substantiated F2-only: exhaustive 2^14 F2 cyclic-tridiagonal nonzero-diag matrices rank dist {4:49,5:2226,6:9235,7:4874}, min4 ⇒ all-T Q>=4 over F2 for size-21 slice strata rel(0,±1) | computer-assisted-exact (F2) | outputs/F2_slice_strata_evidence.json; §3 |
| 10 | No binaries: no .npy/.npz/.pyc/__pycache__ in phase6 Pod T tree; lead stray npy gone | audit | find over runs/phase6/pod_t_tensor |
| 11 | w3 README/screens stale statuses superseded by later accepted audits (E77_9,20,8,30,17,0,10,11) | audit-note | §3 |
| 12 | All-T threshold remains ≤6 offdiag (support≤13); no all-T proof beyond; size-7 arbitrary coeffs numerically solvable but fixed block ansatz not universal | proved/negative-attempt | §4 |
| 13 | ML-P6: seal remaining 6 (E77_6,13,16,24,28,F567 O34) or exhibit Q=3/H<theta; no Q~<theta; corridor unchanged | open | §5 |
