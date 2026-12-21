# Pod S — POD_REPORT (Phase 7)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-85` |
| Phase | 7 — independent weak-TRMI proof/counterexample on [u1,3/5] |
| Write scope | `runs/phase7/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-7 complete |

## Verdict
Proved **Alon–Füredi hit-code rate bound k/n≤1/3** and, as corollary, **weak
TRMI(1/16) for all u1 uniform-code global minimizers**: `R≥[(2/3)ln7−lnθ]/lnθ
= 0.081726557091927>1/16`; direct sums attain `.093411091947`; this class
cannot refute β≤1/16 or give ratio→0. Exact u1 hyperplane certificate
(`W_u1^{⊗3}p=θ^{-3}1` all 343 states in Q(cosπ/7); R=.093411091947<1/8,
>1/16) reproduced. Universal reductions `R≥H/L−1`, entropy-gap sufficient
lemma `H≥(1+β)L`; target β=1/16 iff `H≥(17/16)L`. **General non-uniform u1
face and s>u1 global minimizers remain OPEN**: no uniform β>0 proof for all
window global minimizers; no certified-global ratio→0; all recorded window
candidates pass 1/16. KKT-only route blocked by code-supported crystals
(Δ=0,R=0 outside window); all recorded window KKT points pass 1/16. Corridor
unchanged.

## Key results
- w1: rate theorem verified k=1..5 direct sums; uniform-code corollary;
  corrected numeric .08172655709.
- w2: exact reductions global minimizers H≥L, p_x≤m, I_q≤L, R≥H/L−1;
  sufficient entropy-gap lemma; candidate verification; no full proof.
- w3: exhaustive RREF n=3/4; face sampling minima .58015/.70048; known
  candidate ratios; uniform-code proof; target open.
- w4: exact p_H KKT family s=.56-.6 ratios .095906-.116945; u1 .093411;
  KKT-universal caps; code-supported KKT obstruction; face entropy floor
  H≥(2/3)nln7 sufficient unproved.
- w5: exact u1 certificate; independent audit of rate theorem/direct sums;
  w1 audit pass; only corrected lead typo.
- Lead: coding theorem, corrected constant, constants script, synthesis.

## Blockers
Entropy-gap lemma H≥(17/16)L (at u1 H≥(2/3)nln7 for all p∈ker R_n∩Δ) for
all window global minimizers; non-uniform u1 face/nonlinear; global
certification s>u1; KKT-only exclusion of crystals; no Θ claim.

Files: PHASE7_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/(PHASE7_STATUS_NOTES.md,
scripts/phase7_constants.py, outputs/phase7_constants.json),
w1_code_search/, w2_beta_proof/, w3_global_min/, w4_kkt_beta/,
w5_phase7_audit/.
