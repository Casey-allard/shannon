# c7-pod-e — Phase 7 lead (weak TRMI(beta>0): conditional reduction, polynomial lemma, synthesis)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-84` · **Phase:** 7 (goal round 6)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-84; read PHASE6_SYNTHESIS and Phase-1 conditional derivation;
   created phase-7 dir + `PHASE7_BRIEF.md`; reactivated same five workers on
   weak-TRMI(beta) (conditional integration, entropy floors, face search,
   global search, audit).
2. Derived and sent early the **polynomial-method bound** for the linear-code
   u1 family: any linear `K<=F7^n` with every nonzero codeword hitting zero
   modes `{3,4}` has `dim K<=n/3` (`g_i=f_i^2−2`; `P=prod g_i` degree2n
   vanishes on K\{0}, nonzero at0; indicator `prod(1−y_j^6)` degree6k). Direct
   sums of 3-block hyperplanes attain k=n/3 and give the same Delta
   `.0980115451`, ratio `.0934110919`; the linear family cannot drive ratio→0.
   The bound gives only ratio `>=delta0/ln theta=.0817265571` (NOT `.093411`);
   direct sums attain `.0934110919` but the minimum over all K is not proved.
   This is for linear K^perp at u1 only and does NOT extend to s>u1 globals.
3. Verified/computed conditional Theta numbers for beta candidates; w1 then
   delivered rigorous rational interval certificates: 1/16 `3.3141480544`,
   1/32 `3.3161364819`, .05 `3.3149817923`, .09 `3.3121615592`, .081732
   `3.3127793430`, .005 `3.3174837906` (all <theta_hi); w5 independent weaker
   bounds; w4's integration assertion failure excluded.
4. Identified sufficient route `H(p)>=(2/3)n ln7` ⇒ Delta≥delta0
   `.0980115451` ⇒ TRMI(beta0=.0817265570919272)>1/16; w3 proposed sharper H2
   floor `||p||²<=7^{-2n/3}` on u1 face ONLY; this does NOT automatically extend
   to s>u1 global minimizers (separate missing lemma). All known window
   candidates pass, outside crystals fail; unproved.
5. Compiled `PHASE7_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`, `outputs/lead_phase7_summary.json`.

## Outcome

- **Conditional reduction proved/certified:** any uniform beta>0 on closed
  `[u1,3/5]` ⇒ `Theta<theta`; candidate betas down to `.005` all give
  conditional upper <theta. **But no proof of TRMI(beta) for any beta>0.**
- Minimum known window ratio `.0934110919` (u1 hyperplane); no counterexample
  below it found; linear-code family bounded at rate 1/3 (ratio>=.0817265571
  only; direct sums attain .093411, min over all K not proved); w4's numeric
  'p_H ties global at .5552/.5560' was an artifact (direct p1⊗p2 lower by
  1.699e-6; global-min TRMI on strictly (u1,.6] open).
- Remaining open: prove TRMI(beta) for some `0<beta<=.0934110919`; sufficient
  unproved `H>=(2/3)n ln7` on window global minimizers or `||p||^2<=7^{-2n/3}`
  on u1 face. No unconditional Theta bound; corridor unchanged; EOH out of scope.

## Files

`README.md`, `submission.json`, `outputs/lead_phase7_summary.json`.
Root deliverables: `PHASE7_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE7_BRIEF.md`.
