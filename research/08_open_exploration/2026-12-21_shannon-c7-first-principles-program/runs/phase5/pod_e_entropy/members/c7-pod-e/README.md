# c7-pod-e — Phase 5 lead (TRMI(1/8) stationary/KKT classification)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-72` · **Phase:** 5 (goal round 4)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
EOH out of scope; no finite-only Theta claim.

## What the lead did

1. Claimed task-72; read PHASE4_SYNTHESIS; created phase-5 dir and
   `PHASE5_BRIEF.md`; reactivated same five workers (no new agents).
2. Derived the stationary-class classification: `W_s` eigenvalues
   `1+2s cos(2pi k/7)`; only zero on `[u1,1]` at `s=u1`; for `s>u1`
   `W_s` invertible ⇒ unique stationary `p=7^{-n}1`, `m=(1+2s)^n/7^n`;
   uniform stationary has `Delta_n=log(1+2s)`, `I_q/n<=log7`, so TRMI(1/8)
   `8Delta_n>=5.973186>log7>=I_q/n`; RENYI(3/2) and RENYI-LP also proved.
   At `s=u1`, `W=theta^{-1}J+R` (`R>=0,R1=0`) makes all stationary points
   `ker R_n cap Delta = Argmin_n(u1)` (global minimizers; face affine dims 2,24,218 (kernel dims 3,25,219)).
3. Wrote `scripts/lead_stationary_check.py` → `outputs/lead_stationary_check.json`
   (eigenvalues, uniform stationary ratios n-independent: TRMI .8394096(u1),
   .8971767(.6), 1.2966069(1); RENYI ratios 6.55574-10.37286), synthesized
   `PHASE5_RESULTS.md/json`, updated `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`.

## Outcome

- **Stationary class solved:** TRMI(1/8), RENYI(3/2), RENYI-LP proved for all n,
  s∈(u1,1] on the unique uniform stationary point. At s=u1 all stationary points
  are global minimizers; face TRMI reduces to the u1-slice and known/sampled
  points pass (all-n entropy floor `Delta>=(1/8)log theta=.1499077359` open).
- **KKT class not refuted/not proved:** exhaustive exact rational n=1 (all 127
  supports × 11 s) 0 violations; n=2 (40/40/40/39/39 exact KKT) 0 violations;
  n=3 (7/11/12 exact KKT) 0 violations; S62 exact ratio `.1272978422` tightest
  anywhere; no exact rational falsifier; random supports usually infeasible.
- **Global certification unchanged:** exact rational K1 n=2 lower bound
  `.092765173` (gap `.000491897`, .52746%); K1 n=3/KKT-MILP incomplete; p*,
  n=2 s<1, n=4 global open; no certified-global window counterexample.

## Files

`README.md`, `submission.json`, `scripts/lead_stationary_check.py`,
`outputs/lead_stationary_check.json`, `outputs/lead_phase5_summary.json`.
