# c7-pod-e — Phase 20 lead (finite Bellman potential = harmonic root, circular; c_cap retracted, c_H stands; no uniform contraction)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-129` · **Phase:** 20 (goal round 19)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-129; created phase-20 dir + `PHASE20_BRIEF.md`; reactivated same
   five workers for nonconstant Bellman potential LP on finite reachable prefix
   trees (A: C-collision/R_rep; B: path-probability/R_full).
2. **Applied urgent Pod V correction:** Phase-19 mixture
   `0.8H×H+0.2H2×H2` `R_full=.11489899` was wrong (double-counted `p_y`).
   Correct `C_full=.199885639488`, `target=1.206808258269`,
   `R_full=.403201620267`, `R_full/6=.06720027>c_H=.027083737`,
   `R_rep=.502365052926`; roots at c_H A `.711868`, B `.786078` (<1).
   **`c_cap=.01914983` retracted**; use c_H=.02708374 only. H remains tightest
   per-coordinate R_full `.02708374`; H/H×H saturate root1. Corrected mixture
   λ-grid endpoints `.16250242`, intermediate higher, no lower cap.
3. Compiled finite-DAG equivalence (w3): harmonic `W_A/W_B`, scaled `V_ρ`
   exact equality, root `=Eproduct/ρ^n=exp(−R+nc)`; arbitrary-V normalized
   certificate iff target `R≥cn`; LP circular/equivalent. w1 LP n1–n3 min
   roots equal harmonic ≤6e−15 all≤1 at c_H; w4 harmonic V ranges and V=1
   pointwise failures (p1⁴/p1⁶ x=5 triple M=1 ratio1.64022) fixed by
   nonconstant V; no p-independent low-degree strict V; no cycle/counterexample.
4. Synthesized corrected `PHASE20_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase20_summary.json`.

## Outcome

- **Finite nonconstant Bellman potentials exist as exact harmonic V_ρ with
  root≤1 at all corrected tested points at c_H; LP returns same. But arbitrary-V
  LP is equivalent/circular to the averaged target; no strict contraction or
  p-independent low-degree V; no positive-probability cycle violating R_full;
  no R_full≤0/R_rep≤0; no uniform proof.** c_H stands; c_cap retracted.
- If uniform R_full≥c_H n or R_rep≥c_H n proved ⇒ positive weak TRMI and
  conditional Θ<θ; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase20_summary.json`.
Root: `PHASE20_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE20_BRIEF.md`.
