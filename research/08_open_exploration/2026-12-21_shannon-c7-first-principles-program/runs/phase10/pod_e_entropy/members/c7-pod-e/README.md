# c7-pod-e — Phase 10 lead (grand proof sprint: entropy-gap / weak TRMI / PZ second moment)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-96` · **Phase:** 10 (goal round 9)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-96; read PHASE9_SYNTHESIS; created phase-10 dir +
   `PHASE10_BRIEF.md`; reactivated same five workers for the grand sprint on
   ANY uniform beta>0 TRMI, H>=L_n+c n, or PZ second-moment condition.
2. Compiled outcome: **no proof of any target; no certified-global
   counterexample.** All 28 known window candidates pass PZ/two-moment LP;
   trivial `1−Λ` fails 11/28; tightest PZ margin `+.042234` at S62; tightest E2
   deficit `+.160019` at p*; outside n2 crystals s=.70–.95 fail.
3. Recorded structural corrections/obstructions: envelope second-derivative E2
   formula invalid (p'(s) response; n1 BranchA negative RHS vs actual E2);
   fixed-p identities valid; log m_n numerically concave in log s; H realizes
   a∈{0,n} extremal (E2=nE,D=0,PZ=qx=1−Λ) so pure moment bounds can't prove
   PZ; LSI/SDPI unavailable (spectral gap0); no new E2 upper bound from
   derivatives/coefficients/LSI.
4. Synthesized `PHASE10_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase10_summary.json`.

## Outcome

- **Targets unproved, no counterexample.** Chain verified: PZ condition ⇒
  qx≤m^{1/16} ⇒ H2≥17/16L ⇒ H≥17/16L ⇒ nΔ≥L/16≥I_q/16 ⇒ TRMI(1/16) ⇒
  conditional Θ≤3.3141480544; does not imply strong H floor or TRMI(1/8)
  (Hdef passes weak chain but fails1/8 and non-global).
- w5 PTC PASS 6/6; w4/w2/w3 searches negative; w1/w3/w5 corrections recorded.
- Remaining open: prove PZ E2 bound or entropy gap/collision; nonlinear u1 face
  and s>u1 global minimizers separate; global certification unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase10_summary.json`.
Root deliverables: `PHASE10_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE10_BRIEF.md`.
