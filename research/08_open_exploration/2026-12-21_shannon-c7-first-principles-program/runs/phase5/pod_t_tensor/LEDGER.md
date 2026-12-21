# LEDGER.md (Phase 5 update) — Pod T task-76

Status key: **PROVED**, **EXACT-COMP**, **ACCEPTED**, **CLAIMED-PENDING-AUDIT**,
**RETRACTED**, **OPEN**, **DIAGNOSTIC**, **KILLED**.

## A. New Phase-5 results

| id | item | status | evidence |
|---|---|---|---|
| P5-A1 | **P3rec6,8,10,11,13,15**: exact rational `D4≤T` via A=B block-partition ansatz (blocks `[[0,1,2],[3,4],[5],[6]]`, `[[0,1,2],[3],[4,5],[6]]`, `[[0,1,5],[2],[3,4],[6]]`, `[[0,1,2,6],[3],[4],[5]]`, `[[0,1],[2,6],[3,4],[5]]`, `[[0,1,2],[3],[4,5],[6]]`) ⇒ Q≥4 | **ACCEPTED** (w2 exact; w5 exact; PodV exact first 8 incl these) | w2 `phase5_exact_scan.json`; w5 `audit_w2_all_phase5.json`; PodV `phase5_block_cert_audit.json`. |
| P5-A2 | **P3rec9**: exact rational `D4≤T` via partial coordinate+block A=B partition (mode 0,1,2) ⇒ Q≥4 | exact (w2/w5) ; PodV audit requested | w2 `phase5_partial_partitions.json`, `all_certificates_phase5.json`; w5 exact true. |
| P5-A3 | **E77_2**: exact rational `D4≤T` via A=B block `[[0],[1,2,3],[4,5],[6]]` ⇒ Q≥4 | **ACCEPTED** (w2/w5/PodV) | w2 exact; w5; PodV `phase5_block_cert_audit.json`. |
| P5-A4 | **E77_7**: exact rational `D4≤T` via partial A=B partition (mode 0,2,1) ⇒ Q≥4 | exact (w2/w5); PodV requested | w2 `phase5_partial_partitions.json`; w5 `audit_w2_all_phase5.json`. |
| P5-A5 | **E77_17**: exact rational `D4≤T` via partial A=B partition (mode 0,1,2) AND via full maps-only rank-64 Krawczyk64 (r≈1.032e-8; w3 float margin 7.7139e-9; w1 exact 7.714887109662142e-9; w5 exact 7.396319396551111e-9; **PodV exact-rational ACCEPT margin ≈2.183927373258343e-7**, r=1/500000, center den 1e6, B den 1e8) ⇒ Q≥4; maps-only rank64 ⇒ generic Q≥4 on Zariski-open dense subset of 39-dim support stratum | **ACCEPTED** (PodV Krawczyk + w2/w5 exact block) | w3 `p5_krawczyk64_certificates.json`; w1 `audit_krawczyk_w3_E77_17.json`; w5 `exact_audit_E77_17.json`; PodV `krawczyk64_exact_audit.json`. |
| P5-A6 | **coordblock_p3_23_ones** exact rational D4 via block `[[0,1,2,3],[4],[5],[6]]` ⇒ Q≥4 | **ACCEPTED** (w2/w5/PodV) | w2 `phase5_exact_scan.json`; PodV `phase5_block_cert_audit.json`. |
| P5-A7 | **Consequence:** all 7 hard P3 sealed exact; hard 77 sealed = E77_2,7,8,9,17,20,30; remaining certificate-less hard candidates = 9: E77_0,6,10,11,13,16,24,28, F567 O34_allones | derived | above + Phase-4 records. |
| P5-A8 | w2 on remaining 9: exhaustive coordinate, full A=B block partition, partial coordinate+block A=B, 5500 random ordered full/partial general A,B pairs each → no certificate (eval_M fixed) | EXACT-COMP negative | w2 `phase5_random_ab_extended.json`, README. |
| P5-A9 | w1 bounded general 84-var rank push: E77_0 61, E77_6 59, E77_7 60 (moot), E77_10 59, E77_11 60, E77_13 59, E77_16 59, E77_17 61 (sealed), E77_24 58(partial), E77_28 prior56, F567 prior59; no new rank64 among nine. E77_2 rank64 moot (exact block). E77_2 own Krawczyk failed (ill-conditioned subsystem) — not used. | DIAGNOSTIC | w1 `search_remaining.{json,log}`, `krawczyk_own_E77_2.{json,log}`. |
| P5-A10 | w3 expanded + extra rank search: rank64 only E77_17; max ranks E77_0 56, E77_6 58, E77_10 56, E77_11 60, E77_13 59, E77_16 58, E77_24 56, E77_28 56, F567 58; perturbation 20 restarts no new 64; extra seeds 101–149 no 64. Rectangular/cokernel interval-Newton for r<64 NOT produced. | DIAGNOSTIC / OPEN | w3 `p5_search.json`, `p5_extra_search.json`, `p5_summary.json`. |
| P5-A11 | **All-`T` threshold beyond ≤6 offdiag: OPEN.** w4 final claims only carried Phase-4 theorem (≤6 nonzero offdiag, support ≤13: coordinate-sealed Q≥4 all T, P3 + all 77 families; sharp at 7/O7). No all-`T` proof beyond ≤6 claimed. Earlier draft |O|=7 conditional argument NOT claimed/not audited. Size-7 escape-free blocking supports numerous (partial P3 enum ≥475; full classification open). | w4 final message/README; Phase-4 w5. |
| P5-A12 | w4 extended D4-failure screen PARTIAL (~450/594): 55 provisional low-budget flags (all algebraic coeff families on size-7 blocking supports); refinement 24/55 all ≤2.17e-10 (most ≤1e-12; largest 2.31e-3→5.14e-14); w5 refined 4 P3 variants to ~1e-16 ⇒ shallow-optimization artifacts; no confirmed D4 failure/Q=3; 31 flags unrefined. | DIAGNOSTIC | w4 `extend_screen.log`, `refine_flags.json`, `phase5_summary.json`; w5 message. |
| P5-A13 | w5: all 11 w2 certs 11/11 exact true; E77_17 exact audit accept; O34 F567 numeric-only (max 58/59); threshold beyond ≤6 not proved; bonus all-T Q≥4 over F2 for size-21 slice strata rel(0,±1) (2^14 cyclic tridiagonal nonzero-diag matrices rank≥4). | ACCEPTED / EXACT | w5 `audit_w2_all_phase5.json`, `exact_audit_E77_17.json`, `CLAIM_LEDGER_P5.md`. |
| P5-A14 | No new valid H: Rényi α=2,3,5,∞ fail M1; analytic rank fails M3; Koszul-ratio fails M2. No Q(T)=3, no Q~<theta, no corridor move. | KILLED / OPEN | w4/w5/w1. |

## B. Retractions/corrections kept

| id | item | status | reason |
|---|---|---|---|
| P5-X1 | w2 Phase-4 exhaustive A=B block / random general AB "no certificate" scan | RETRACTED | eval_M bug (Pod V audit); fixed in Phase 5, new certs exact. |
| P5-X2 | w3 original 36×36 O34 Krawczyk | RETRACTED | omitted equations/residual ~1e-6. |
| P5-X3 | w5 containment `im(L_T)⊆im(J)` stratum dominance | RETRACTED (tangent-only) | not sufficient; maps-only rank64 valid. |
| P5-X4 | combined `[δT|maps]` rank64 as dominance criterion | not sufficient | only smoothness; maps-only rank64 correct. |
| P5-X5 | w4 border/Koszul rank LBs as subrank bounds | not valid for subrank | border rank only. |
| P5-X6 | w4 rank-count slip 10+2 vs 12; PHASE2 combined-rank wording | corrected | as before. |
| P5-X7 | w4 draft |O|=7 all-T conditional extension | NOT claimed/not audited | w4 final only claims carried ≤6; recorded open. |
| P5-X8 | w1 E77_2 own Krawczyk failure | not a refutation | ill-conditioned subsystem; E77_2 sealed by exact block cert. |

## C. Open / live hard locus (Phase 5)

| id | item | status | note |
|---|---|---|---|
| P5-C1 | `Q(T)=3` sound C7-fitting tensor | NOT FOUND | 420+1140 candidate screens no confirmed D4 failure; flags were optimization artifacts. |
| P5-C2 | `Q~(T)<theta` or explicit `H(T)` in window | NOT FOUND | no admissible H; floors ≥3.5/≥4. |
| P5-C3 | **E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28** exact D4/Krawczyk | OPEN | max numeric maps-only ranks 56–61; no certificate; D4 residual ~1e-16. |
| P5-C4 | **F567 O34_allones** exact certificate | OPEN | general max rank 59; symmetric 37–39; no rank64. |
| P5-C5 | `Q(T)≥4` for all sound C7-fitting tensors / all sparse escape | OPEN | all P3 hard sealed; 7/15 hard 77 sealed; all-T threshold ≤6 offdiag; remaining 9 + size-7 blocking all-T status + higher-order open. |
| P5-C6 | all-`T` threshold beyond ≤6 offdiag | OPEN | size-7 escape-free blocking supports numerous; no proof. |
| P5-C7 | extended screen full 594 + remaining 31 flags | OPEN | partial 450/594; no confirmed failure so far. |
| P5-C8 | non-monomial/2-parameter border degenerations; P4/P5 higher-order sparse escape | OPEN | unclassified. |
