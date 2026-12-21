# Pod S — POD_REPORT (Phase 11)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-101` |
| Phase | 11 — u1-face collision bound / CE special case |
| Write scope | `runs/phase11/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-11 complete |

## Verdict
No proof and no counterexample for collision `||p||²≤7^{-2n/3}`, entropy
floor `H≥(2/3)nln7`, or weak gap `H≥(17/16)L_n` on P_n at u1. **Main new
result: the Gibbs diagonal-atom CE lower bound is insufficient** — CE RHS is
negative at uniform full-support p for n≥2 (n1 +.38202, n2 −.086832, n3
−.590250, n4 −1.039214, n5 −1.435940; actual gap .746648n, CE→−∞), below both
targets at p_H n3 (CE +.117456 vs weak .224862/strong .294035), negative at
n3 max-atom vertex (−.011131), n3 random vertices (−.061648..−.003139) and
coset mixtures (min −.555360), while actual H/collision pass. Identities
`H−L=m(−Σt ln t)`, `H(Y|X)=H−L+nΛln(1/u1)`, t/Gibbs kernel stationarity
verified. n=2 exact analytic p_x≤θ^{-2}=.09085197228 and filler bound
H≥2.40164894>L2 by .003125 (exact weaker H≥2lnθ for n2) but short of
17/16L2=2.54843151. t-space random n3 80 vertices minH4.467653 maxcoll
.013719; n4 one vertex H6.1359 coll .002577; all pass; no counterexample n≤4.
w5 audit pass=True with CE-positivity discrepancy.

## Key results
- w1: t/Gibbs identities; uniform CE negative (rigorous/verified);
  hyperplane CE .117456; random n3 15 vertices CE negative; random n2 min
  .136838 (2 below weak); no new t inequality beyond Wt=1,0≤t≤1.
- w2: CE negative at n3 max-atom vertex −.011131/random −.042115; t-space
  n3 80 vertices/n4 one vertex pass; no counterexample.
- w3: exact n2 p_x≤θ^{-2}, filler H≥2.40165>L2 but <17/16L2; sampled minH
  2.846534 maxcoll .063173; targets open.
- w4: Gibbs kernel K=t_yW^{⊗n}; uniform eigenvalues 1,.801938×2,.356896×2,
  0×2, spectral gap .198062; simple gap bound insufficient; full CE table.
- w5: audit pass with CE-positivity discrepancy; coset mixtures n3 all CE
  negative; identities/targets verified.
- Lead: discovered/verified uniform CE obstruction, exact H−L=m H(t) identity,
  synthesis.

## Blockers
CE route dead as uniform proof (need full conditional entropy/K support/
spectral/LSI or another inequality); positive gap/collision targets open;
n=2 global cert; n≥3 sparse support/counterexample; s>u1; no Θ claim.

Files: PHASE11_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_ce_u1/, w2_counterexample_search/,
w3_n2_global/, w4_gibbs_theory/, w5_phase11_audit/.
