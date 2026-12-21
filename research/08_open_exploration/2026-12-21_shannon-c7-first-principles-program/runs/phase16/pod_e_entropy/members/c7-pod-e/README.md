# c7-pod-e — Phase 16 lead (E Z identity FALSE at p2; actual Jensen R_rep positive all tested, unproved)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-117` · **Phase:** 16 (goal round 15)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-117; created phase-16 dir + `PHASE16_BRIEF.md`; reactivated same
   five workers on the Jensen collapse `R_rep` and the proposed E Z identity.
2. Direct exact enumeration of `Z=∏C_i` over `(x,y)` found proposed identity
   `E Z=m^{-2}Σp_xp_y²W²` FALSE at p2 n2: actual `.617499500040` vs candidate
   `.612973524595` (diff `.004525975445`). Candidate = full-row collision
   `E_q[Σ_yK_x(y)²]=E_q[∏q_i(Y_i)]`, actual = `E_q[∏C_i]`; at failures
   actual>candidate, so candidate-based R overestimates. Holds n=1, p1 powers,
   H,Hdef,uniform,H×H.
3. Computed actual `R_rep=−ln E_q[Z]−nΛln(1/s)`: p1 `.20499990`, p2 `.25355816`,
   H u1 `.08125121` (=R2, minimum, c=.02708374), H s=.6 `.16662106` (=R2),
   H×H `.16250242`, uniform n1–3 `.70359941/1.40719882/2.11079823`.
4. Workers extended: w2 51 points any_R_rep≤0 False (min H u1); w4 22 all
   positive; w1 29 rows positive, hierarchy R_rep≤R2≤Rphi≤H−L, tensor EZ
   multiplicative/R_rep additive, p1⁴ `.81999961`, p2² `.50711632`; w3 prefix
   DP/covariance identity refutation/obstruction; w5 PTC PASS 5/5.
5. Synthesized `PHASE16_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase16_summary.json`.

## Outcome

- Proposed closed-form E Z identity is false at p2/generic points (candidate
  overestimates R_rep); actual E Z requires sequential enumeration/DP.
- Actual Jensen relaxation `R_rep` positive at every tested point; no
  R_rep≤0; tensor additive and positive for H^{⊗m}, p1/p2 powers.
- No uniform proof of `R_rep≥c n` or R2/Rphi; no certified counterexample. If
  proved ⇒ positive weak TRMI and conditional Θ<θ; no unconditional Theta
  bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase16_summary.json`.
Root: `PHASE16_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE16_BRIEF.md`.
