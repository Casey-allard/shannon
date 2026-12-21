# c7-pod-e — Phase 4 lead (TRMI(1/8) / RENYI(3/2) proof and global certification)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-70` · **Phase:** 4 (goal round 3)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`. **Corridor unchanged**:
`3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. EOH out of scope.
No finite-only Theta claim.

## What the lead did

1. Claimed task-70; read PHASE2/PHASE3 syntheses; created phase-4 dir + `PHASE4_BRIEF.md`;
   reactivated same five workers (no new agents).
2. Focused the pod on TRMI(1/8) / RENYI(3/2): proof via spectral/PSD/Rényi/entropy
   and exact global classification/copositivity; EOH excluded.
3. Recovered worker outputs from disk after harness restart and completed root
   deliverables: `PHASE4_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
   `POD_REPORT.md/json`.
4. Compiled `outputs/lead_phase4_summary.json` from verified phase-4 member results:
   RENYI(3/2) ratios, endpoint-MGF LP margins, exact brackets, rational K1 n=2
   bound/gap, K1 n=3/KKT-MILP status, crystals. Key values are in root reports.

## Outcome

- No all-n proof of TRMI(1/8)/RENYI(3/2); no certified-global counterexample inside
  `[u1,3/5]` at n=3/4. Only certified-global failures outside window: n=2 Stage-30
  crystals s=.70-.95 (TRMI .0607-.0616; RENYI .486-.492) and s=1 crystals.
- New proved all-n endpoint-MGF/RENYI-LP reduction
  `E_q[s^{a/2}]<=F_n=q_x+eta[(1-theta)sqrt(s)+theta s^{n/2}]`,
  `D_{3/2}<=B_LP=L_n+2ln F_n`, sufficient `8nDelta>=B_LP` (unproved; holds all
  window candidates, tightest S62 margin +.011765).
- PSD `W_{s^{3/2}}` true on window (t<=.464758<u1; PD up to s<=u1^{2/3}=.6753156482)
  but only gives lower bounds/entrywise `D_{3/2}<=L_n` (H>=(9/8)L fails S62)/Hölder
  `D_{3/2}<=D_2` (S8 fails S62). Variance threshold at S62 V*=1.078910 unproved.
- Exact rational K1 n=2 certificate replayed/independently verified:
  `m_K1>=92765173/1000000000=.092765173`, gap to candidate `.000491897` (0.52746%);
  K1 n=3 CLARABEL/SCS incomplete; KKT-MILP all cases time-limited; case-A
  over-restriction corrected; no n=3/n=4 global cert; global p*, n2 s<1, n4 OPEN.

## Files

- `README.md`, `submission.json`, `outputs/lead_phase4_summary.json`.
