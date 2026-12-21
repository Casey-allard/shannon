# PHASE4_RESULTS.md — Pod T (task-69, tree `tree-6be26c8968d658d3`)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Phase-4 dir:** `runs/phase4/pod_t_tensor/` · **Roster:** same 6 = lead `c7-pod-t`
+ `c7-t-w1`..`c7-t-w5` (no new agents).
**Verdict: no corridor move; no `Q(T)=3` witness, no certified `Q~(T)<theta`,
no new admissible `H` with `H(T)<theta`. New computer-assisted-exact `Q≥4`
results on hard sparse 77 escape tensors (E77_9 accepted by Pod V exact-rational
audit; E77_20, E77_8, E77_30 accepted by exact-rational audits), a new all-`T` support-size
threshold lower bound, a complete coordinate screen of the 26 hard candidates,
new hard candidate `coordblock_p3_23_ones`, and a 420-candidate numerical
D4-failure screen with zero flags.**

## 0. Summary of new Phase-4 results

1. **E77_9 hard 77-escape tensor `Q(T)≥4`: ACCEPTED computer-assisted exact.**
   `E77_9_rank(7,7,7)_sz33` = support of w4 phase-2 `escape77_milp.json`
   index 9 (40 nnz = 33 offdiag + 7 diag, ranks `(7,7,7)`, no coordinate/block
   certificate). w3 found a general non-symmetric solution with maps-only
   Jacobian rank **64** (numeric residual `7.7e-15`) and Krawczyk64 pass
   (r=1e-10, margin ~9.55e-11). **w1 exact-rational Fraction audit ACCEPTED**
   (`agents/c7-t-w1/outputs/audit_krawczyk_w3_E77_9.json`: all 64 equations,
   full 64×64 square subsystem, exact margin `9.5567914e-11`). **Pod V
   `c7-v-w1` independently ACCEPTED** with its own exact-rational Fraction
   interval arithmetic (`runs/phase4/pod_v_verify/c7-v-w1/outputs/krawczyk64_exact_audit.json`:
   exact margin `≈3.0577018e-7`; rational center den 1e6, rational B den 1e8,
   radius 1e-6; maps-only rank 64 recomputed). Hence a real `(A⊗B⊗C)T=D4`
   exists ⇒ **`Q(T)≥4` and `H(T)≥4` for every admissible `(M1)-(M3)` `H`** on
   this hard sparse 77 escape tensor. This is a new all-`H` seal on a tensor
   that escaped coordinate and block-ansatz certificates.
2. **E77_20 hard 77-escape tensor: `Q(T)≥4` ACCEPTED computer-assisted exact.**
   `E77_20_rank(7,7,6)_sz34` (w4 `escape77_milp.json` index 20, size 34 offdiag;
   ranks `(7,7,6)`). w3 `p4_rank_search.json` found maps-only rank **64**
   (seed 13×4; numeric residual `2.67e-16`); `p4_krawczyk_general.log` reports
   `KRAWCZYK64_PASS_REAL_D4` (r=1e-10, margin `8.956090209732981e-11`).
   **Pod V `c7-v-w1` INDEPENDENTLY ACCEPTED** with its own exact-rational
   Fraction interval audit (`krawczyk64_exact_audit.json`: strict Krawczyk
   inclusion holds; E77_20 min exact margin `≈3.58068210279e-7`; E77_9
   `≈3.05770179983e-7`; all 64 distinct equations, rational center den 1e6,
   rational B den 1e8, radius 1e-6) ⇒ `Q(T)≥4` and `H(T)≥4` for every
   admissible `H`. w1/w5 audits agree.
2b. **E77_8 and E77_30 (two further hard 77-escape tensors): `Q(T)≥4`
   ACCEPTED by w1 exact-rational audit (Pod V audit requested).** w3's broader
   rank search (`p4_krawczyk64_certificates.json`) found maps-only rank 64 and
   `KRAWCZYK64_PASS_REAL_D4` for `E77_8_rank(7,7,6)_sz34` (margin
   `9.877486328857543e-11`) and `E77_30_rank(7,7,6)_sz34` (margin
   `9.95370175171928e-11`), r=1e-10. **w1 exact-rational Fraction interval
   audit ACCEPTED both** (`audit_krawczyk_w3_E77_8.json`, `..._E77_30.json`:
   exact J ranks 64/64, Y ranks 64/64, inclusion TRUE on all 64 rows; min
   exact margins `9.984913894735075e-11` (E77_8) and
   `9.991614683053245e-11` (E77_30)) ⇒ `Q_C(T)≥4`, all admissible `H≥4>theta`.
   **Pod V `c7-v-w1` independently ACCEPTED both** with own exact-rational
   Fraction interval arithmetic (`krawczyk64_exact_audit.json`): E77_8 min exact
   margin `≈4.44709995e-7` (radius 1/500000, B den 1e8); E77_30 min exact
   margin `≈4.78762424e-9` (radius 1e-6, B den 1e8). All four E77_9,E77_20,
   E77_8,E77_30 are now Pod V-accepted computer-assisted exact (`Q(T)≥4`).
   **Corollary (w5, for accepted E77_9/E77_20):** maps-only rank 64 at the
   exact root implies a nonzero 64×64 minor persists in the Krawczyk box, so
   the submersion criterion yields `Q(T)≥4` on a nonempty Zariski-open dense
   subset of the 40-/41-dimensional support strata as well (generic on those
   strata). This is valid IFT dominance (maps-only rank 64), unlike the
   retracted containment criterion.
3. **New all-`T` support-size threshold lower bound (w5).** Independent MILP
   over the 35 coordinate 4-subsets `W`: the minimum coordinate-blocking set has
   size **7** in both the P3 off-diagonal universe (56 triples) and the F357
   off-diagonal universe (70 triples) (status 0; same 7-blocker example works).
   Hence **every tensor whose support has at most 6 nonzero off-diagonal triples
   (support size ≤ 13) has an unblocked `W`** and is coordinate-sealed:
   coordinate projection onto `W` gives `D4≤T` for **all** tensors in that
   support stratum with nonzero diagonal ⇒ `Q(T)≥4` for every such `T`.
   Valid for P3 and all three 77 families (mode permutations). More generally
   any support `O` not hitting every `W` is all-`T` coordinate-sealed. Sharp
   at 7: O7 blocks all `W`.
4. **Complete coordinate screen of the 26 hard candidates (w2).** Every one of
   the 26 hard candidates (w4 P3 11 + hard 77 15) checked against all 35
   four-subsets `W`: **exactly TWO admit a coordinate D4 certificate**:
   `P3rec0` (size 20, ranks `(7,7,7)`, W=[1,3,4,6]) and `P3rec1` (size 20,
   ranks `(7,7,7)`, W=[1,3,5,6]); maps persisted
   (`agents/c7-t-w2/outputs/coord_screen_phase4.json`). All other **24 hard
   candidates have no coordinate `W`**.
5. **w3 full hard screen (`p4_screen_all.json`, 34 candidates incl. O34×3,
   P3rec0–15, 15 hard 77):** exact certificates (maps persisted this time) via
   coordinate `W`: P3rec0, rec1, rec5, rec7, rec12, rec14; via block ansatz
   A=B: P3rec2, rec3, rec4 (Pod V verified exactly); `E77_9`,`E77_20` Pod V-accepted and `E77_8`,`E77_30` w1-exact-rational-accepted via Krawczyk64 (above);
   **numeric-only** (no coordinate/block/Krawczyk cert): P3rec6, rec8, rec9,
   rec10, rec11, rec13, rec15 (ranks `(7,6,7)`, numeric residual `~1e-16`,
   maps-only ranks 51–59) and E77_0,2,6,7,8,10,11,13,16,17,24,28,30 (ranks
   `(7,7,6)/(7,7,5)/(7,7,7)`, maps-only ranks 56–62, residual `~1e-16`;
   E77_20's earlier screen residual was 3.4e-8 with rank 62, later refined to
   rank 64). O34_allones_357/367 are accepted via Phase-2 repaired Krawczyk
   (this screen's `exactQ4 False` only means no coordinate/block cert);
   O34_allones_567 numeric-only (rank 58).
6. **w2 hard-candidate work — RETRACTION (Pod V audit).** w2's
   "exhaustive `A=B` 4-block-partition scan (8400/family) + 60 random general
   A,B partition pairs: no certificate" claim is **INVALID** due to a code bug
   (eval_M loops 0/1 row vectors instead of vertex lists); it is **RETRACTED
   and must not be cited**. The valid w2 results are the complete coordinate
   screen (§0.4) and the LS D4 residual screening (all 11 hard P3 and 7/15
   hard 77 indices 0,2,6,7,8,9,10): residuals P3 `7.18e-16..2.02e-13`, 77
   `1.68e-14..2.89e-11` ⇒ no `Q(T)=3` flag (numeric only). w3's persisted
   `A=B` block-ansatz certificates for P3rec2,3,4 were independently verified
   exactly by Pod V (unaffected by the w2 bug).
7. **w4 new results:** 30 distinct size-7 P3 coordinate-blocking escape supports
   and 30 distinct size-7 F357 supports (all block all 35 W and contain no
   monomial E_D); all-ones exact ranks `(7,7,7)` over Q. Exact `A=B`
   block-partition certificates: 29/30 P3, 30/30 F357. **Exceptional new hard
   candidate `coordblock_p3_23_ones`**: O=`[(0,6,0),(1,1,0),(2,1,2),(3,2,3),
   (3,4,3),(4,5,4),(5,6,5)]`, 14 nnz (7 offdiag), no coordinate cert (by
   construction), no A=B block cert over all 350 partitions, ranks `(7,7,7)`,
   Koszul border LB 7, numeric LS RMS 3.44e-16 (diagnostic only).
   **420-candidate D4-failure screen** (analytic-Jacobian LS, 2 starts each):
   **zero candidates flagged** (`RMS>1e-11`); max RMS `4.54e-12`
   (`rndsub_O20_sz8_1`), median `4.20e-15`, min `2.61e-17`; groups: 3
   baselines, 180 coordinate-blocking tensors, 16 phase-2 P3 records, 31
   phase-2 77 escape supports, 112 single-offdiag, 36 translation-orbit, 42
   random subsupports. No numerical D4 failure ⇒ no Q=3 candidate (diagnostic).
   **Rényi flattening entropies α=2,3,5,∞ all fail (M1)** on the explicit
   phase-2 restriction counterexample (α=2: H(T)=1.20050 < H(X)=1.99726;
   α=∞: 1.09846 < 1.92855). Erratum fixed: of 60 P3 maximal escape supports,
   exactly 12 drop a rank 7→6 = 10 type `(7,6,7)` + 2 type `(7,7,6)`, rest
   `(7,7,7)`.
8. **F567 O34_allones remains numeric-only.** General non-symmetric LS
   solutions exist (residual `~1e-16`) with maps-only ranks: w1 58–59, w3 58,
   w5 59, symmetric ansatz 37–39; **no rank-64 point found**, no exact/Krawczyk
   certificate. w1 second-batch seeds 100–104 had residuals `1.3e-2`, `7e-4`,
   `2.7e-15` (rank 59), `5e-5`, `9.7e-15` (rank 56); rank-64 not attained.
9. **w1 criteria/audit:** independently reproduced E77_9 xstar (seed 31,
   residual 7.69e-15, rank 64) and exact-rational audit accepted; also
   independently confirmed the earlier Phase-2/Phase-1 facts unchanged.
10. **w5 new all-`T` bound and audits:** coordinate-blocking threshold 7 (above);
    E77_9 numeric full-rank point reproduced (residual 5.3e-14, rank 64,
    smallest sv 0.0589); F567 general diagnostics up to rank 59; audit of
    w1/w3 certificates requested/ongoing; Phase-2 errata reconciliation
    acknowledged (containment tangent-only retracted; 36×36 withdrawn;
    repaired 40×40 O34 F357/F367 accepted, F567 numeric; w3 phase-2
    "exact per log" without maps reported-unverified; w4 border-rank LBs do
    not lower-bound subrank).

## 1. Updated blocker (ML-P4)

> **ML-P4.** Exhibit a sound C7-fitting tensor `T` with plain subrank `Q(T)=3`
> and certified `Q~(T) < theta(C7)=3.3176672073940954` — equivalently an explicit
> restriction-monotone multiplicative normalised `H` with `H(T)<theta` (weaker
> `<3.5`); **or prove `Q(T)≥4` (or `Q~(T)≥7/2`) for every sound C7-fitting
> tensor**, or at least for the remaining hard sparse escape candidates.

Remaining hard sparse candidate set after Phase 4:
- **F567 O34_allones** (numeric-only; general max rank 59; no exact cert);
- **hard P3** numeric-only: P3rec6, rec8, rec9, rec10, rec11, rec13, rec15
  (rank `(7,6,7)`; residual `~1e-16`; maps-only ranks 51–59);
- **hard 77** numeric-only (13 of the 15 hard 77; E77_9 and E77_20 accepted): E77_0,2,6,7,8,10,11,13,16,17,24,28,30 (incl. all
  four rank `(7,7,5)` supports E77_6,13,16,28; maps-only ranks 56–62);
- **new hard** `coordblock_p3_23_ones` (7 offdiag; no coord/block cert; numeric
  residual `~3e-16`).
No `Q(T)=3` tensor exists in any of the screened 420+ candidates (numeric).
No `Q~(T)<theta`/`H<theta` construction. No new admissible spectral point.

## 2. What is proved/exact now (cumulative)

- All-`H` seal `H(T)≥Q~(T)≥Q(T)`; exact `Q≥4` seals every admissible `H` at
  `≥4>theta`.
- O34 F357/F367 `Q≥4` exact (Pod V-audited repaired 40×40 Krawczyk); **E77_9**
  `Q≥4` exact (Pod V-audited 64×64 Krawczyk); **E77_20** accepted exact (Pod V audit); O34 F567 numeric-only.
- All-`T` coordinate-sealed strata: support with ≤6 nonzero off-diagonal triples
  (support ≤13) for P3 and all three 77 families; plus the 11 Phase-1
  coordinate-sealed sparse strata; T_cover block-diagonal stratum.
- 16 Phase-1 exact rational `D4` points + O7 + w4 T_Q4 (`Q=Q~=4`) + w1 weighted
  special points; exact `Q≥4` at all.
- Dense/generic seals: P3 ≥21 nonzero offdiag, 77 ≥35; P4 generic; generic
  full-77 dominance (maps-only rank 64).
- Koszul border-rank lower bounds (w4): T_Q4 7, O20 8, O34 9, O7 8, new rank5/6
  8; border-range bounds do not lower-bound subrank.

## 3. Audit / errata reconciliation

- **Invalid/retracted (kept retracted):** w2 phase-4 exhaustive `A=B` block /
  random general `A,B` partition-pair "no certificate" scan (code bug
  eval_M; Pod V audit) — retracted, not cited; w3 original 36×36 Krawczyk; w5
  tangent containment stratum dominance; combined `[δT|maps]` rank-64 as
  dominance criterion (only smoothness; correct sufficient criterion is
  maps-only rank 64 at an exact point, or an actual algebraic/dimension proof).
- **Correct/accepted:** repaired 40×40 Krawczyk O34 F357/F367 (Pod V exact
  rational audit); E77_9 64×64 Krawczyk (w1 exact rational + Pod V exact
  rational audit); E77_20 accepted (Pod V exact-rational audit); Phase-1 full-77 dominance
  (maps-only rank 64 witnesses); w5 retraction of containment; w2 coordinate
  screen; w4 erratum count 10+2=12.
- **w3 phase-2 "exact per log" records (P3rec2,3,4):** maps were not persisted
  in phase 2; in Phase 4 `p4_screen_all.json` **does persist `maps_rational`**
  for these block-ansatz certificates (e.g. P3rec2 blocks
  `[[0,2],[1],[3,4,6],[5]]`); pending w5/Pod V audit of the persisted maps.
- **w4 border-rank LBs** do not lower-bound subrank `Q~` (they are lower bounds
  on border rank/rank); recorded as such.
- Arithmetic-tensor-geometry cut integral/cut ranks ≥4; CVZ/support/slice
  ≥3.5; integer ranks ≥4; fixed-basis entropy not monotone; Rényi entropies
  fail M1; F2 analytic rank fails M3; Koszul-ratio fails M2; no new `H`.
- No finite-level-only Θ claim.

## 4. Files

- `COMMON_BRIEF_P4.md`, `PHASE4_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`.
- `agents/c7-pod-t/{scripts,outputs}`: `fullrank_o34_search.py` (F567 general
  rank search diagnostics); outputs from lead.
- `agents/c7-t-w1/`: `audit_krawczyk_w3_E77_9.{json,log}`, numeric F567 logs,
  README/submission.
- `agents/c7-t-w2/`: `coord_screen_phase4.json`, `block_ansatz_phase4_partial.json`,
  `hard_ls_partial_phase4.json`, README/submission.
- `agents/c7-t-w3/`: `p4_screen_all.{json,log}`, `p4_krawczyk_general.{json,log}`,
  `p4_rank_search.{json,log}`, `p4_summary.json`, README/submission.
- `agents/c7-t-w4/`: `coord_blocking_p3.json`, `coord_blocking_77.json`,
  `coord_blocking_exact.json`, `hard_screen.json`, `koszul_phase4.json`,
  `phase4_summary.json`, `renyi_probe.json`, README/submission.
- `agents/c7-t-w5/`: `E77_9_numeric_fullrank_point.json`,
  `audit_krawczyk64_E77_9.json`, `audit_krawczyk64.log`, README,
  `OBSTRUCTION_P4.md`, `CLAIM_LEDGER_P4.md`, submission.
