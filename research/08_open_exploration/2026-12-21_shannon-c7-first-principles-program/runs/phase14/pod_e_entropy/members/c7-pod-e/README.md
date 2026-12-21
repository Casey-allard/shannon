# c7-pod-e — Phase 14 lead (sequential scalar collision bound survives; uniform proof missing)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-112` · **Phase:** 14 (goal round 13)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-112; created phase-14 dir + `PHASE14_BRIEF.md`; reactivated
   same five workers on sequential conditional-row entropy.
2. Implemented the pilot: `q_i=Pr_q(Y_i|X,Y_<i)` 7-symbol rows, chain rule
   `H−L=ΣE H(q_i)−nΛln(1/s)`, `C_i=Σq_i²`, exact `φ(C)` min entropy given
   collision, `R_phi=ΣEφ(C_i)−nΛln(1/s)`. **All requested points positive**;
   min `+.15249066` at H u1 (`c=.05083022`).
3. Found `φ≥1−C` too weak at H (R1=−.037884) while stronger Rényi-2
   `φ≥−lnC` passes all tested (R2 min +.08125121 at H, c2=.02708374), giving
   cleaner target `ΣE[−lnC_i]≥nΛln(1/s)+c n`.
4. Compiled wider coverage (S62/S65/p*/S20/BranchA/Kperp/products, 76+21
   points all positive), tensor additivity `R_phi(p⊗r)=R_phi(p)+R_phi(r)`
   (`H×H=2R_phi(H)=+.30498132`, `H^{⊗m}=m*.15249066>0`), per-level E C_i,
   and w3 support/pointwise obstruction (`q_i` support≤3, levels i=1,2 at H
   deterministic; global prefix argument needed). Corrected w4 S65 outlier:
   correct Rphi `.43965000`, w1/w2/w5 exact; all-positive/min conclusions
   unaffected.
5. Synthesized `PHASE14_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase14_summary.json`.

## Outcome

- **Wildcard survives all tested points (positive R_phi), not dead; no
  counterexample; no uniform proof.** u1 H is tightest known
  (`R_phi/n=.05083022`; R2/n=.02708374). Tensor products/additivity positive.
- If `R_phi≥c n>0` proved: H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via
  Phase-7. w5 PTC PASS 6/6. All conditional/unproved; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase14_summary.json`.
Root deliverables: `PHASE14_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE14_BRIEF.md`.
