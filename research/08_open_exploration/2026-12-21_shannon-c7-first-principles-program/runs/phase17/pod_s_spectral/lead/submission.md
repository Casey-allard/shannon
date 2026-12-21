# Pod S lead submission — Phase 17 (task-121)

- Claimed task-121; same five workers c7-s-w1..w5 under
  runs/phase17/pod_s_spectral/.
- Lead independently evaluated p_outer via sparse evaluator (support16807,
  110.9s): Rφ=2.460887309353969,R2=2.3019114894321, matching w1/w2/w3.
- Integrated w1 exact evaluator/p_t table/slopes/mixtures; w2 baseline/p_outer/
  Q mixtures; w3 scan; w4 P6 tangent obstruction/Rφ +∞ barrier; w5 audit pass.
- Verdict: no nonproduct point below H×H (.304981325907/.162502422177) or
  Rφ≤0; explicit p_t ray monotone increase; all mixtures/tangents above;
  global positivity/minimality unproved, R2 nondeterministic signs open;
  sample bounds only; no finite-only Θ claim; corridor unchanged.
