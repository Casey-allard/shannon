# LEDGER.md (Phase 6 update) — Pod T task-82

Status key: **PROVED**, **EXACT-COMP**, **ACCEPTED**, **CLAIMED-PENDING-AUDIT**,
**RETRACTED**, **OPEN**, **DIAGNOSTIC**, **KILLED**.

## A. New Phase-6 results

| id | item | status | evidence |
|---|---|---|---|
| P6-A0 | Mode-swap symmetry: E77_0,6,10,11,13,16,24,28 invariant under swap modes 0↔1; F567_O34 under swap 1↔2. 64 target equations = 40 orbits (16 fixed + 24 pairs). Symmetric ansatz (M,M,C) 56 vars, 40 distinct equations. | EXACT-COMP (independent: lead,w5,w4,w2,w3) | lead `symmetry_automorphisms.json`; w5 `symmetry_reproduction.json`. |
| P6-A1 | **E77_0**: symmetric Krawczyk40 PASS (all 40 distinct eqs, 16 fixed vars, r=1e-10) ⇒ real D4 ⇒ Q≥4, all admissible H≥4; full 64×84 maps-only rank 64 at centered rational point ⇒ generic stratum dominance too. | **ACCEPTED** (PodV exact margin ≈2.818239176955363e-7; w1 exact 9.999910681917045e-11; w5 exact ~9.99991e-11) | w3 `p6_krawczyk40_all.json`; w1 `audit_krawczyk40_w3_E77_0.json`; PodV `krawczyk40_phase6_exact_audit.json`. |
| P6-A2 | **E77_10**: symmetric Krawczyk40 PASS ⇒ Q≥4; full 64×84 rank 64 at centers; w2 also exact rational symmetric certificate (M rows + C rows). | **ACCEPTED** (PodV ≈2.3831774050962228e-7; w1 9.998524162628312e-11; w5 9.99852e-11) | w3; w1 `audit_krawczyk40_w3_E77_10.json`; w2 `certificates_phase6.json`; PodV. |
| P6-A3 | **E77_11**: symmetric Krawczyk40 PASS ⇒ Q≥4; full 64×84 rank 64 at centers. | **ACCEPTED** (PodV ≈7.665708610264802e-8; w1 9.999931378503973e-11; w5 9.99993e-11) | w3; w1 `audit_krawczyk40_w3_E77_11.json`; PodV. |
| P6-A4 | **E77_24**: symmetric Krawczyk40 PASS ⇒ Q≥4; full 64×84 rank 64 at centers. | **ACCEPTED** (PodV ≈7.93874187594596e-8; w1 9.999801810966952e-11) | w3 `p6_krawczyk40_all.json`; w1 `audit_krawczyk40_w3_E77_24.json`; PodV. |
| P6-A5 | Remaining five: **E77_6, E77_13, E77_16, E77_28, F567_O34_allones** — symmetric Krawczyk40 no pass (rank40 only at high residual ~1e-5), w1 converged symmetric max rank 39 each, general max ≤60, w2 signed row-dictionary symmetric search no cert. | OPEN / numeric-only | w3 `p6_fast_rem.log`, `p6_summary.json`; w1 `sym_rank_scan.json`; w2 `symmetric_ls_phase6.json`. |
| P6-A6 | Extended D4-failure screen complete: 594/594; 57 provisional flags (56 algebraic coeff families on size-7 blocking supports + 77rec30_rnd1 at 1.0807e-11); 55 refined: 51/55 ≤1e-11; four above 1e-11 (alg_77_1_poly_ijk 2.20e-8, alg_77_19_prod_linear 7.87e-9, alg_p3_16_prod_linear 2.17e-10, alg_77_5_prod_linear 1.58e-10); one outlier resolved to 2.85e-16; remaining outliers open. No confirmed D4 failure; no Q=3 signal. | DIAGNOSTIC / OPEN | w4 `extend_screen_full.json`, `refine_all.json`, `refine_outliers.json`, `phase6_summary.json`. |
| P6-A7 | Cut-combination entropy H_min fails M1 (1.4355→1.5449); H_max/2^{sum H_i} not validated; no new H. | KILLED | w4 `functional_probe_p6.json`. |
| P6-A8 | F2 slice bonus substantiated (F2-only): exhaustive 2^14 F2 cyclic-tridiagonal nonzero-diag matrices rank distribution {4:49,5:2226,6:9235,7:4874}, min 4 ⇒ all-T Q≥4 over F2 on size-21 slice strata rel(0,±1), rel(±1,0). | EXACT-COMP (w5) | w5 `F2_slice_strata_evidence.json`. |
| P6-A9 | w5 exact audits ACCEPT E77_0,10,11 symmetric Krawczyk40; symmetries independently reproduced; PodV Phase-5 notes reconciled (F2 bonus substantiated; w3 stale statuses superseded; no .npy). | ACCEPTED / reconciled | w5 `exact_audit_sym40_E77_{0,10,11}.json`, `OBSTRUCTION_P6.md`. |
| P6-A10 | w2 new exact symmetric rational certificate E77_10 (swap pair 0,1; M rows 0/1/±1; C rational); row dictionary 442 rows ×6500 trials for remaining 8 no cert; symmetric LS residuals 5.2e-16..4.1e-15 saved. | EXACT (E77_10) / negative (others) | w2 `certificates_phase6.json`, `symmetric_signed_search_phase6.json`. |
| P6-A11 | w1: exact Krawczyk40 audits E77_0,10,11,24 ACCEPT; full64×84 rank 64 at all four centers; E77_0 some rank40 numeric points ill-conditioned (Krawczyk fails) ⇒ w3 xstar essential; own bounded symmetric scan max ranks (E77_6 39, E77_13 39, E77_16 39, E77_24 40, E77_28 39, F567 39). | ACCEPTED / DIAGNOSTIC | w1 `audit_krawczyk40_w3_*.json`, `sym_rank_scan.json`. |

## B. Retractions/corrections kept

| id | item | status | reason |
|---|---|---|---|
| P6-X1 | w2 Phase-4 block/random-AB negative scan | RETRACTED | eval_M bug. |
| P6-X2 | w3 original 36×36 O34 Krawczyk | RETRACTED | omitted equations. |
| P6-X3 | w5 containment stratum dominance | RETRACTED (tangent-only) | not sufficient; maps-only rank64 valid. |
| P6-X4 | combined `[δT|maps]` rank64 as sufficient criterion | not sufficient | only smoothness. |
| P6-X5 | w4 border/Koszul LBs as subrank bounds | not valid for subrank | border rank only. |
| P6-X6 | w4 rank-count slip; PHASE2 combined-rank wording | corrected | as before. |
| P6-X7 | w4 draft |O|=7 all-T conditional extension | NOT claimed/not audited | w4 final Phase-5 only carried ≤6; open. |
| P6-X8 | lead stray `rank64_E77_17.npy` | REMOVED | no binaries in deliverables. |
| P6-X9 | w3 README stale statuses (Phase-5) | superseded | current accepted statuses in root docs. |
| P6-X10 | F2 slice bonus reported-unverified (Phase-5 PodV) | SUBSTANTIATED F2-only | w5 `F2_slice_strata_evidence.json`; no claim other fields. |
| P6-X11 | w1 E77_2 own Krawczyk failure | not a refutation | ill-conditioned subsystem; E77_2 exact block cert. |

## C. Open / live hard locus (Phase 6)

| id | item | status | note |
|---|---|---|---|
| P6-C1 | `Q(T)=3` sound C7-fitting tensor | NOT FOUND | full 594 screen + refinements: no confirmed D4 failure; all resolved flags optimization artifacts. |
| P6-C2 | `Q~(T)<theta` or explicit `H(T)` in window | NOT FOUND | no admissible H; floors ≥3.5/≥4. |
| P6-C3 | **E77_6, E77_13, E77_16, E77_28** exact D4/Krawczyk | OPEN | symmetric rank40 only at residual ~1e-5; converged symmetric max39; general max 59/59/59/56; signed row-dictionary no cert. |
| P6-C4 | **F567_O34_allones** exact certificate | OPEN | general max 59; symmetric converged max39; rank40 only high residual. |
| P6-C5 | `Q(T)≥4` for all sound C7-fitting tensors / all sparse escape | OPEN | all P3 sealed; hard 77 sealed 11 of 15 (E77_0,2,7,8,9,10,11,17,20,24,30); remaining 4 rank-(7,7,5) E77_6,13,16,28 + F567 O34; all-T threshold ≤6 offdiag. |
| P6-C6 | all-`T` threshold beyond ≤6 offdiag | OPEN | size-7 escape-free blocking supports numerous; no proof. |
| P6-C7 | outlier D4 flags (4 >1e-11 + 77rec30_rnd1) | OPEN | likely optimization artifacts; not confirmed failures. |
| P6-C8 | non-monomial/2-parameter border degenerations; higher-order P4/P5 sparse escape | OPEN | unclassified. |
