# LEDGER.md (Phase 4 update) — Pod T task-69

Status key: **PROVED**, **EXACT-COMP**, **ACCEPTED (Pod V audit)**,
**CLAIMED-PENDING-AUDIT**, **RETRACTED**, **OPEN**, **DIAGNOSTIC**, **KILLED**.

## A. New Phase-4 results

| id | item | status | evidence |
|---|---|---|---|
| P4-A1 | **E77_9** (`escape77_milp.json` idx 9; 33 offdiag + 7 diag, 40 nnz, ranks (7,7,7)): general maps-only Jacobian rank 64; exact-rational Krawczyk64 inclusion on all 64 equations (full 64×64 square subsystem, 84 vars/64 free/20 fixed) ⇒ real `D4≤T` ⇒ **Q(T)≥4, all admissible H≥4** | **ACCEPTED (Pod V exact-rational audit)** | w3 `p4_krawczyk_general.json`; w1 `audit_krawczyk_w3_E77_9.json` exact margin 9.556791400835072e-11; Pod V `c7-v-w1` `krawczyk64_exact_audit.json` exact margin ≈3.05770179983e-7 (own Fraction intervals, center den 1e6, B den 1e8, r=1e-6). |
| P4-A2b | **E77_8**, **E77_30** (hard 77 escape idx 8,30; size 34; ranks (7,7,6)): maps-only rank 64; Krawczyk64 PASS; w1 exact-rational ACCEPT exact margins 9.984913894735075e-11 / 9.991614683053245e-11; **Pod V c7-v-w1 exact-rational ACCEPT** margins ≈4.44709995e-7 / ≈4.78762424e-9 | **ACCEPTED (w1 + Pod V exact-rational audits)** | w3 `p4_krawczyk64_certificates.json`; w1 audit jsons; PodV `krawczyk64_exact_audit.json`. |
| P4-A2c | generic `Q≥4` on Zariski-open dense subset of E77_9 (40-dim) / E77_20 (41-dim) support strata | PROVED conditional on accepted exact roots | maps-only rank 64 at exact root (nonzero minor persists in Krawczyk box); submersion IFT. |
| P4-A2 | **E77_20** (`escape77_milp.json` idx 20; 34 offdiag+7 diag, ranks (7,7,6)): maps-only rank 64; exact-rational Krawczyk64 pass ⇒ **Q(T)≥4, all H≥4** | **ACCEPTED (Pod V exact-rational audit)** | w3 `p4_krawczyk_general.{json,log}` (r=1e-10, margin 8.956090209732981e-11); w1 exact margin 9.98935078879464e-11; Pod V `krawczyk64_exact_audit.json` min exact margin ≈3.58068210279e-7. |
| P4-A3 | **all-T support-size threshold:** minimum coordinate-blocking set = 7 in both P3-offdiag (56) and F357-offdiag (70); hence every tensor with **≤6 nonzero off-diagonal triples (support ≤13)** is coordinate-sealed (some W has no offdiag support in W³) ⇒ **Q(T)≥4 for all T on that stratum with nonzero diagonal** (P3 and all 3 77 families) | EXACT-COMP / PROVED | w5 independent MILP (`agents/c7-t-w5/outputs`); coordinate projection. |
| P4-A4 | complete coordinate screen of 26 hard candidates: only **P3rec0** (W=[1,3,4,6]) and **P3rec1** (W=[1,3,5,6]) admit coordinate W certs; other 24 no coordinate W | EXACT-COMP | w2 `coord_screen_phase4.json` (maps persisted). |
| P4-A5 | w3 `p4_screen_all`: coordinate certs P3rec0,1,5,7,12,14; block ansatz A=B certs P3rec2,3,4 (maps persisted in Phase 4; Pod V verified exactly); E77_9,E77_20 PodV-accepted; E77_8,E77_30 PodV-accepted; remaining numeric-only: P3rec6,8,9,10,11,13,15 and E77_0,2,6,7,10,11,13,16,17,24,28 (ranks 51–62, residual ~1e-16); O34_357/367 Phase-2 accepted, O34_567 numeric-only | EXACT-COMP / OPEN | w3 `p4_screen_all.json`, `p4_rank_search.json`. |
| P4-A6 | w2 hard scan: **exhaustive A=B 8400/random-AB "no certificate" claim RETRACTED (code bug eval_M, Pod V audit; not cited)**. Valid: coordinate screen (2/26, §P4-A4) and LS residual screening P3 7.18e-16..2.02e-13, 77 (7/15) 1.68e-14..2.89e-11 ⇒ no Q=3 flag (numeric) | RETRACTED (block scan) / DIAGNOSTIC (LS) | Pod V audit; w2 outputs. |
| P4-A7 | w4: 30 size-7 P3 + 30 size-7 F357 coordinate-blocking escape supports (all ranks (7,7,7)); A=B block certs 29/30 P3, 30/30 F357; **new hard candidate coordblock_p3_23_ones** (O=[(0,6,0),(1,1,0),(2,1,2),(3,2,3),(3,4,3),(4,5,4),(5,6,5)], 14 nnz, ranks (7,7,7), no coordinate/block cert, Koszul LB 7, LS RMS 3.44e-16) | EXACT-COMP / DIAGNOSTIC | w4 `coord_blocking_p3.json`, `coord_blocking_77.json`, `coord_blocking_exact.json`, `koszul_phase4.json`. |
| P4-A8 | w4 420-candidate D4-failure screen: **zero flagged** (RMS>1e-11); max RMS 4.54e-12, median 4.20e-15, min 2.61e-17 ⇒ no numerical D4 failure/Q=3 candidate (diagnostic) | DIAGNOSTIC | w4 `hard_screen.json`, `phase4_summary.json`. |
| P4-A9 | Rényi flattening entropies α=2,3,5,∞ fail M1 on explicit restriction counterexample; no new admissible H | KILLED | w4 `renyi_probe.json`. |
| P4-A10 | F567 O34_allones: general non-symmetric LS solutions exist (~1e-16) but maps-only rank max 59 (w1 59, w5 59, w3 58; symmetric 37–39); **no rank64, no exact/Krawczyk certificate** | OPEN / numeric-only | w1 numeric summary/logs; w3 `p4_rank_search.json`; w5. |
| P4-A11 | F357/F367 O34 general max ranks 62/61 (w1), still no rank64 general point (accepted only via Phase-2 repaired 40×40 symmetric Krawczyk) | DIAGNOSTIC | w1. |
| P4-A12 | w4 rank-count erratum fixed: 12 rank-drop supports = 10 `(7,6,7)` + 2 `(7,7,6)`, 48 `(7,7,7)` | corrected | w4 `phase4_summary.json`. |

## B. Retractions/corrections carried (must stay)

| id | item | status | reason |
|---|---|---|---|
| P4-X0 | w2 phase-4 exhaustive A=B block / 60 random general A,B partition-pair "no certificate" scan | RETRACTED | code bug eval_M loops 0/1 row vectors instead of vertex lists; Pod V audit; do not cite. w3 persisted A=B certs P3rec2,3,4 verified exactly by Pod V. |
| P4-X1 | w3 original 36×36 Krawczyk | RETRACTED | omitted 28/64 equations, residual ~1e-6 (PodV). |
| P4-X2 | w5 `im(L_T)⊆im(J_maps)` / rank-equality stratum dominance | RETRACTED (tangent-only) | not sufficient; counterexample h=T^2; maps-only ranks at 16 exact phase-1 points 40..56<64. |
| P4-X3 | combined `[δT|maps]` rank 64 as dominance criterion | not sufficient | only smoothness of incidence; correct sufficient = maps-only rank 64 at exact point (or real algebraic/dimension proof). |
| P4-X4 | w3 phase-2 "exact per log" P3rec2,3,4 without maps | reported-unverified in phase 2; **maps persisted in Phase 4 and verified exactly by Pod V** (`p4_screen_all.json`). |
| P4-X5 | w4 border-rank LBs as subrank/Q~ lower bounds | NOT valid for subrank | border rank ≥ subrank direction; recorded as rank/border only. |
| P4-X6 | PHASE2_RESULTS "combined rank64" wording; w4 rank-count 10+2 vs 12 | corrected | as above. |
| P4-X7 | PHASE4 acceptance corrections | — | E77_9, E77_20 accepted by Pod V exact-rational audit; O34 F357/F367 accepted; O34 F567 numeric-only; original 36×36 retracted. |

## C. Open / live hard locus (Phase 4)

| id | item | status | note |
|---|---|---|---|
| P4-C1 | `Q(T)=3` sound C7-fitting tensor | NOT FOUND | 420+ candidates numerical D4 residual tiny; exact certs cover many; no flag. |
| P4-C2 | `Q~(T)<theta` or explicit `H(T)` in window | NOT FOUND | no new admissible H; known floors ≥3.5/≥4. |
| P4-C3 | F567 O34_allones exact certificate | OPEN | general maps-only rank max ~59; symmetric 39; no rank64; no known obstruction to rank64. |
| P4-C4 | hard P3 P3rec6,8,9,10,11,13,15 exact `D4`/Krawczyk | OPEN | numeric residual ~1e-16, maps-only ranks 51–59; no coordinate/block cert. |
| P4-C5 | hard 77 E77_0,2,6,7,8,10,11,13,16,17,24,28,30 (8,30 pass pending) (incl. four rank-(7,7,5)) exact cert | OPEN | numeric residual ~1e-16, maps-only ranks 56–62; seek rank64 point/Krawczyk or other certificate. |
| P4-C6 | new hard `coordblock_p3_23_ones` (7 offdiag) exact cert | OPEN | no coordinate/block cert; LS RMS 3.44e-16; needs general maps/Krawczyk/block-with-other-ansatz. |
| P4-C7 | `Q(T)≥4` for all sound C7-fitting tensors / sparse escape | OPEN | all-T thresholds: support ≤13; 11 coordinate-sealed strata; generic full-77; E77_9,E77_20,O34 F357/F367 exact; rest open. |
| P4-C8 | non-monomial/2-parameter border degenerations; higher-order P4/P5 sparse escape | OPEN | not classified. |
