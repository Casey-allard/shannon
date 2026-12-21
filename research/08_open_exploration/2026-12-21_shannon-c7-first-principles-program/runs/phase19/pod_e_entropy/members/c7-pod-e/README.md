# c7-pod-e — Phase 19 lead (V=1 Bellman contraction FAILS at many prefixes; no R_full counterexample; arbitrary-V route circular)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-126` · **Phase:** 19 (goal round 18)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-126; created phase-19 dir + `PHASE19_BRIEF.md`; asked lead for
   exact V/ρ definition; received: arbitrary nonnegative V, target
   ρ³≤exp(−3Λln1/s−3c), c=.02708374 (H margin); start V≡1, fit V by Bellman
   LP/SOS; positive-prob cycle violating R_full counterexample route.
2. Implemented/briefed V=1 test M(u)=E[∏_{j=1}³C_{i+j}|u]/exp(−3Λln1/s−3c)
   with C_j=Σq_j². Compiled: H u1 and H×H n6 saturate ratio1 all prefixes;
   Hdef .918173, uniform .131395 pass; **V=1 fails** at p1,p1²,p2,p1³,p1⊗p2,
   S62,S65,p*,S20,p1⁴,p2²,S20²,p1⁶,p1²⊗p2 and non-product n6, worst
   `1.640224` at p1³/p1⁴/p1⁶ (positive prob .1591; x=285 wt .027384).
3. Recorded A/B operator distinction: C_j collisions tower bounds
   E[∏C]=E[Z]⇒R_rep; C_full/R_full needs path-probability multipliers q_j(Y_j).
   w3 harmonic theory W_A/W_B shows arbitrary-V Bellman LP/SOS is circular/
   equivalent to target; no strict potential found; Csuf doesn't dominate M.
4. No R_full≤0 and no positive-probability cycle/path product≥threshold found;
   H×H block ratio product exactly1 saturation; p1³ repeated block expected
   ratio decays; nonproduct n6 mixture R_full=.11489899>0. All tested R_full
   positive (H min .08125121).
5. Synthesized `PHASE19_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase19_summary.json`.

## Outcome

- V=1 uniform three-step contraction false at many positive-prob prefixes,
  independent of c; H/H×H saturation not violation.
- No R_full counterexample; arbitrary-V potential route circular; no uniform
  proof. If direct uniform E[Z] or C_full ≤ρ^n (or Bellman potential
  root≤1/terminal≥1) proved ⇒ positive weak TRMI and conditional Θ<θ; no
  unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase19_summary.json`.
Root: `PHASE19_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE19_BRIEF.md`.
