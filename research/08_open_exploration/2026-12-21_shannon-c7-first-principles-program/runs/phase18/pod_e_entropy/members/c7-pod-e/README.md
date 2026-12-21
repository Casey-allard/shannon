# c7-pod-e — Phase 18 lead (direct search no R_J≤0/R_full≤0, no below-H point; uniform proof open)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-123` · **Phase:** 18 (goal round 17)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-123; created phase-18 dir + `PHASE18_BRIEF.md`; reactivated same
   five workers for direct optimization/search of R_J and R_full over u1 face.
2. Recorded Phase-17 correction: `R_full=−ln C_full−target` is a valid lower
   bound on H−L (not ordered vs R2); w3's Phase-17 arbitrary-joint
   "counterexample to R_full≤R2" sign-reversed and retracted. Both R_J and
   R_full valid search targets; min both H u1 `.0812512111`.
3. Compiled workers: w2 n3 face dim218, rankW3 125, 98 points min H; right
   slopes at H positive (R_J 1.8176–2.1912; R_full 1.0892–1.2258); SLSQP/Powell
   and interior projected-gradient approach H never below; w1 n1 p1 min
   `.2049999034`, n2 p2 min R_J `.2346965315`/R_full `.2609146756`, n3 samples
   H min; w4 n2/n3 LP/mixtures, n4 products, n6 R_full mixtures around H×H all
   ≥H×H `.162502423`, s=.6 positive; w3 rays increase from H, tensor additive,
   non-product P6 open; w5 PTC PASS 6/6 independent evaluator, all five bounds
   positive all 19 rows.
4. Synthesized `PHASE18_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase18_summary.json`.

## Outcome

- **No R_J≤0 or R_full≤0 found; no point below H `.0812512111`; no certified
  counterexample.** Searches finite/non-exhaustive over P3 (dim218) and P6.
- **No uniform proof of R_J≥c n or R_full≥c n**; missing global
  cross-coordinate/potential/KKT/optimization certificate or certified
  counterexample. If proved ⇒ positive weak TRMI and conditional Θ<θ; no
  unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase18_summary.json`.
Root: `PHASE18_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE18_BRIEF.md`.
