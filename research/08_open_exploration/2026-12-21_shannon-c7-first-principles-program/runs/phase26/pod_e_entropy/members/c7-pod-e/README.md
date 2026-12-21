# c7-pod-e — Phase 26 lead (universal X-slice superadditivity REFUTED; arbitrary n2 R_J negative off-face; face points still positive; no linear gap)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-146` · **Phase:** 26 (goal round 25)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-146; created phase-26 dir + `PHASE26_BRIEF.md`; reactivated
   same five workers to test/prove universal `R_J(p)≥Σw_aR_J(p_a)` arbitrary p.
2. Compiled refutation: w3/w1 exact sparse n2 support6 counterexample Δ=
   `.2305515243−.3107921780=−.0802406537`; w2 361/4000 n2 negative min Δ
   `−.1209107858`, n3 45/740; w1 random confirmations n2 945/4686, n3
   360/1250; w4 n4 counterexamples incl negative R_J. Arbitrary n2 R_J
   negative off-face min w2 `−.0074102722`; n1 empirical ≥0 (25615 min
   ~−2.3e−16) unproved.
3. Face/global candidates still positive and inequality holds with positive
   surplus (min S62 u1 `.05198555`; H `.08125121`; p2 `+.11421466`; products
   `.2049999`; uniform `.70359941`); no face/global counterexample. Correct
   p2 weighted slice `.1204818726`; w2 `.110084` missing root row mass
   superseded.
4. Equality single-slice `p=δ_a⊗q`, point masses/crystals; iteration only
   nonnegativity not linear c n; true conditional suffix is row-weighted
   Y-slice not X-slice. w1–w5 docs present. **w5 audit flag:** w2 stored extrema not reproducible under normalized q (w5 +.00605664/+.06879262 vs w2 −.00741027/−.12091079); w2 numeric minima need recalculation; qualitative refutation robust via w3/w1/w4.
5. Synthesized `PHASE26_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase26_summary.json`.

## Outcome

- **Universal arbitrary-p superadditivity dead; arbitrary n2 R_J can be
  negative off-face; face/global candidates still positive/no counterexample.**
- No proof of face-only inequality/linear gap; missing quantitative
  face-only mixing/amortized potential. If uniform R_J≥c n (or R2/Rphi/B2)
  proved ⇒ positive weak TRMI and conditional Θ<θ; no unconditional Theta
  bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase26_summary.json`.
Root: `PHASE26_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE26_BRIEF.md`.
