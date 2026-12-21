# Pod S lead submission — Phase 21 (task-132)

- Claimed task-132; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase21/pod_s_spectral/.
- Lead independently assembled 300-sample full586 evaluation matrix: rank137,
  HiGHS rank-deficiency unknown status (superseded); independently recomputed
  minimax residual s*=2.181555e−5 from w2 saved A140,q140.
- Integrated w4 full586 orbit data/rank137; w1 full586 LP infeasible/Farkas
  b·y=−.00283555; w2 independent infeasible/Farkas rounded y strict
  q·y<0,minAᵀy>0 + tolerance + slack/minimax; w3 no Q<0/H first-order min
  +2.5146267; w5 re-audit pass true.
- Verdict: full586 degree-3 orbit-sum Handelman LP numerically INFEASIBLE
  (rank137); Farkas dual/separation extracted; max uniform slack t*=-.3615,
  minimax residual2.18e−5; no exact rational/interval proof yet; no Q<0
  counterexample; degree≤3 symmetry-reduced Handelman cert ruled out
  numerically; higher degree/other cert or point counterexample open; no
  R_full≥0 proof; no finite-only Θ claim; corridor unchanged.
