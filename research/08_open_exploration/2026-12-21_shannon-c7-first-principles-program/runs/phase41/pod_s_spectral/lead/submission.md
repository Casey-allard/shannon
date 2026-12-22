# Pod S lead submission — Phase 41 (task-192)

- Claimed task-192; same five workers under runs/phase41/pod_s_spectral/.
- **No drop below n6 minima/no counterexample; 0 LP vertices returned.**
- P6 matrix verified A=Wsel^{⊗6} shape15625×117649,nnz11,390,625,rank15625;
  known crystals feasible support2401,sum1,residual7.6e−19.
- True n6 minima separate: R2 .021955432225414 orbit5 (Rphi .327422050195
  there); Rphi .296847404341358 different orbit1 (R2 .171954789950 there).
  Lead .030747107975/.296847404346 pairs K* R2 with different-orbit Rphi-min;
  flagged. K* .030747107974951/.328194578472768; leadK .190253473026/
  .328820050559.
- w2 LP Gaussian HiGHS time_limit25 status1 Time limit reached,nit2284,27.77s,
  no vertex; w1 LP Gaussian/sparse time_limit90 still running >2min at wrap,
  no output; **0 vertices evaluated**. Tensor/decomposition/warm-start/longer
  runtime needed.
- w4 local/coset P6 evaluator validated; single-coset scans336 tests each
  orbit5_R2min,Rphi_min orbit1,K* all baseline best delta0; randomq56 each
  orbit5/Rphi_min baseline best; distinct-K mixture script running/no output
  at wrap. No improvement/lower values.
- w3: P6 rank15625,N117649,kernel102024,sum implied; generic vertex support
  ≤15625; all n6 crystals are vertices of full P6 (Fourier proof+K+P6=F7^6
  all7 orbits); random objective a.s. support15625 vertex not crystal; crystal
  normal cone cut by115248 inequalities narrow; mixtures may dip in principle
  (n9 humps only evidence); no all-n proof.
- w5 early audit pass:false predates outputs; recorded baselines/flags; re-audit
  requested; no confirmed final pass at wrap. No LP vertex to audit; local
  scans baseline; w1/w4 pending; fallback docs.
- Open: LP vertex sampling blocked by HiGHS cost; distinct-K mixtures pending;
  local scans same-K only; no R2 below .021955432225 or Rphi below .296847404346;
  no≤0; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ;
  corridor unchanged.
