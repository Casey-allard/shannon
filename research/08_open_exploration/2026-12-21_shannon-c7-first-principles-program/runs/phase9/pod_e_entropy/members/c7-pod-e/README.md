# c7-pod-e — Phase 9 lead (new mechanisms for weak entropy/collision floor)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-92` · **Phase:** 9 (goal round 8)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-92; read PHASE8_SYNTHESIS; created phase-9 dir +
   `PHASE9_BRIEF.md`; reactivated same five workers on genuinely new
   mechanisms: PZ/second-moment bounds, higher-order copositivity,
   vertex/box-character/entropy-concavity/support, Fourier positivity, any
   positive linear gap `H>=L_n+c n`.
2. Compiled results: **no proof** of entropy-gap, collision/norm, any positive
   c, or second-moment lemma; **no certified-global counterexample**. All 28
   known window candidates `c_i=(H−L)/n>0`; min `c=.0980115451` at u1
   hyperplane / H×H n6; outside n2 crystals min `.069888612` at s=.95 (s=.70
   `.070727`), s=1 `c=0`.
3. **New positive mechanism:** PZ bound `q_x<=1−(nΛ)²/E2` (and tighter
   two-moment LP) passes 16/16 tested window points vs mean-only `1−Λ` 11/16;
   sufficient lemma `E_q[a²]<=(nΛ)²/(1−m_n^{1/16})` unproved. Supporting
   details/thresholds in root reports.
4. Verified vertex/box-character characterization (`B={0,±1,±2}`, `|B|=5`,
   `rank(E_S)=T` ⇔ `rank(V_S)=T−1`, `T<=5^n`; p2 T21 nonlinear, etc.); corrected
   support-count route (`T>=7^{2n/3}` does not imply H≥logT; cap-only T=49
   allows H_min≈3.607<3.892); copositivity algebra corrected; cap+collision
   N2_cap only .3–1.3% above m^{17/16}.
5. Synthesized `PHASE9_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase9_summary.json`.

## Outcome

- **Weak floor/positive c remains unproved; no counterexample.** New analytic
  target: second-moment lemma `E_q[a²]<=(nΛ)²/(1−m_n^{1/16})` (or LP `E2_max`),
  sufficient via PZ/LP for `q_x<=m_n^{1/16} ⇒ H2≥17/16L_n ⇒ H≥17/16L_n ⇒
  TRMI(1/16) ⇒ conditional Theta<=3.3141480544`. Any positive linear gap
  `H>=L_n+c n` gives TRMI(`c/lnθ`)>0 and conditional Theta<theta. u1 nonlinear
  vertices and s>u1 global minimizers separate; support/cap counting alone
  insufficient.
- Searches negative: w2 vertex enumeration (n1 7; n2 825 unique vertices
  supports22–25; n3 470 + extra149 incl 56 hyperplane cosets support49; n4 896
  linear cosets; caveat p2 T21/low-support missed, nonexhaustive); w4 c table
  and FISTA/mixture search positive margins; w3 box structure/PZ; w5 PTC
  PASS 5/5.

## Files

`README.md`, `submission.json`, `outputs/lead_phase9_summary.json`.
Root deliverables: `PHASE9_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE9_BRIEF.md`.
