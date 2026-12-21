# c7-pod-e — Phase 25 lead (slice-face FALSE at H/p2; no naive induction; amortized potential open)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-144` · **Phase:** 25 (goal round 24)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-144; created phase-25 dir + `PHASE25_BRIEF.md`; reactivated
   same five workers for slicing/conditional-face induction proof attempt.
2. Compiled slice-face refutation: face slices only products/uniform; H n3
   all7 first/last slices are uniform affine lines size7, mass1/7, nonface
   crystals q diagonal C_i=1 E[a]=0, slice R_J=R2=Rphi=0; energy .142857 vs
   θ^-2 .090852 residual .05200517; H entire gap .081251 is mixing. p2 all7
   slices nonface energies .448–.680 vs .301417; slice R_J [.185725,0,.041478,
   .041478,0,.185725,.399924]. H×H slices line⊗H nonface R_J .08125121; etc.
3. Found no X-slice entropy identity: suffix conditional is row-weighted
   Y-slice ∝p_{y,z}W(x_suf,z), not normalized X-slice; weighted R_J below
   parent. Naive induction gaps negative (w4); H energy excess .052 << .300
   deficit; no positive amortized correction.
4. w2 candidate R_J≥ΣwR_Jslice held10 tested (insufficient; weighted sum not
   bounded; p2 weighted .110084 vs w3/w4 .120482 discrepancy noted). B1 mixing
   negative H −.037884 slices0; B2 mixing +.047051. w1 90+7 slices; w5 PTC
   report PASS checks.
5. Synthesized `PHASE25_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase25_summary.json`.

## Outcome

- **Slices of global minimizers are NOT face points at H/p2/nonproducts;
  naive slices∈face induction fails; no X-slice entropy identity.**
- **No amortized potential/proof; no counterexample to R_J/R2/R_phi
  positivity.** Missing global amortized mixing inequality/conditional
  Y-prefix drift; H×H/H^m need amortized block correction .081251 per H block.
  If uniform R_J≥c n (or R2/Rphi/B2) proved ⇒ positive weak TRMI and conditional
  Θ<θ; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase25_summary.json`.
Root: `PHASE25_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE25_BRIEF.md`.
