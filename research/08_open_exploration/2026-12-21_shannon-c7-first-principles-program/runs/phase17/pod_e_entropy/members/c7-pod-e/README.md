# c7-pod-e — Phase 17 lead (new valid R_J positive all tested; no uniform inductive proof)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-120` · **Phase:** 17 (goal round 16)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-120; created phase-17 dir + `PHASE17_BRIEF.md`; reactivated same
   five workers for inductive/coordinate-chain proof attempts on Rphi/R2.
2. Found valid intermediate bound `R_J=Σ_i−ln(E C_i)−nΛln(1/s)≤R2` by
   levelwise Jensen (`E[−lnC_i]≥−ln E C_i`). Pilot R_J positive everywhere:
   min H u1 `.0812512111` (c=.02708374); p1 `.20499990`; p2 `.23469653`;
   uniform `.70359941n`; S62 `.21074461`; p* `.25273391`; S20 `.19338871`.
3. Also tested candidate `R_full=−ln C_full−target`,
   `C_full=E[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²`: positive and aggregate ≤R2 on
   tested structured points, but per-x fails (p2 11/21) and w3 found an
   arbitrary-joint counterexample; recorded as unproved candidate only, NOT
   valid and not used.
4. Workers: w1 32-row R_J/R_full table, per-coordinate margins, tensor
   additivity; w2 53-point search any_R_J/R2/Rphi/Rrep≤0 all False, hierarchy
   true, min H; w3 per-level delta positive/negative analysis, slicing
   obstruction, R_full counterexample; w4 prefix/KKT/potential tests (KKT
   residuals ~1e−16; 6 individual negative drifts; all prefix sums positive
   empirically; H grouped drift negative); w5 PTC PASS 5/5.
5. Synthesized `PHASE17_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase17_summary.json`.

## Outcome

- **No uniform inductive/coordinate-chain proof of R_J≥c n, R2≥c n, or
  Rphi≥c n; no certified counterexample.** Per-coordinate positivity fails
  (H delta `[+.381276,−.150012,−.150012]`); prefix sums positive only
  empirically; grouped deterministic rows not positive. `R_full` unproved.
- **R_J valid and positive all tested** (w2 53/w1 32/w4 22/w5 19), min H u1
  `.0812512111`; tensor additive and positive on all products. If uniform
  R_J≥c n proved ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no
  unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase17_summary.json`.
Root: `PHASE17_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE17_BRIEF.md`.
