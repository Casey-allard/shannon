# c7-pod-e — Phase 22 lead (R_J positive all wider tests; mean-Taylor B2>0 min H +.04705; variance only R2)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-134` · **Phase:** 22 (goal round 21)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-134; created phase-22 dir + `PHASE22_BRIEF.md`; reactivated
   same five workers to attack R_J analytically via moments/variance/KKT or
   wider optimization.
2. Found valid mean-Taylor bound `B2=Σ[z_i+z_i²/2]−target≤R_J`, `z_i=1−E C_i`,
   from `−ln x≥(1−x)+(1−x)²/2`. B2 positive all tested min H `.047050743`;
   linear T1 fails H `−.037884`/H×H `−.075768` but quadratic mean-curvature
   `.084935` flips positive; H Var=0 so not variance.
3. Corrected variance/second moments: `T2^mom=B2+½ΣVar(C_i)≤R2` only, NOT R_J;
   exceeds R_J at 13/19 rows (p1,p2,S62,p*,S20,etc). `B2+½ΣVar≤R_J` false.
4. Compiled wider searches: w1 n1–n6 optimization (H/p1/p2 minima); w2 449
   points no negative/below-H; w3 analytic obstruction (pointwise B2 fails at
   deterministic-adjacent rows; H levels2,3 paid by i=1; missing global
   compensation/prefix bound); w4 16 candidates moments/B2; w5 PTC PASS 5/5.
5. Synthesized `PHASE22_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase22_summary.json`.

## Outcome

- **No negative R_J or below-H point; min H `.0812512111`; no uniform proof.**
  B2 valid and positive all tested min H `.047050743`. Variance helps R2 only.
  Pointwise B2 fails; need global KKT/potential/prefix compensation bound
  `B2≥E[a]ln1/s+c n` (or R_J≥c n) or certified counterexample. If proved ⇒
  positive weak TRMI and conditional Θ<θ; no unconditional Theta bound;
  corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase22_summary.json`.
Root: `PHASE22_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE22_BRIEF.md`.
