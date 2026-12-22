# Pod S lead submission — Phase 43 (task-198)

- Claimed task-198; same five workers under runs/phase43/pod_s_spectral/.
- **No drop below explicit P5 product vertex H×p2 (.392719957157/.584176013899);
  no counterexample; no new feasible P5 LP vertex.**
- w3 product-vertex theorem; w1/w5 certified **H×p2 P5 vertex**: support1029,
  p≥0,sum1,face residual1.08e−17,SVD rank1029,min singular.0126813 ⇒ vertex;
  R2 .392719957157,Rphi .584176013899,RJ .315947742545,Rfull .342165886701;
  other products H×p1² .609177/.808405; p4line×p1 1.048814/1.220380; p1³×p2
  1.103358/1.415556; p1⁵ 1.319815/1.639785; line1.488450/1.632356 all higher.
- w1 invalid basis candidate: x_min−15.29375,face residual.0137,apparent R2
  .073664/Rphi.160790 NOT P5; excluded/flagged, vector renamed INVALID_.
- w2 highspy corrected model: dual presolve on t45 kTimeLimit51.2s,nit3580,
  incomplete p Ares4.232,sum8727.99,support1172,max102.16 not feasible/vertex;
  IPM presolve on t45 kTimeLimit45.26s,IPM7,Ares2.64e−6,sum1.009796,all positive
  max.000148 not basic. Earlier kModelEmpty bug flagged not real solves.
  0 P5 vertices/mixtures.
- w4 all2801 lines/1360 hitting evaluated: best R2 line[0,1,3,2,2] R2
  1.286922578024,Rphi1.501033679800,RJ1.235223732407,Rfull1.406787399908,D33;
  best Rphi line[1,3,2,2,2] Rphi1.486162931279,R2 1.306001904161,RJ1.244529935737,
  Rfull1.451641301183,D33; still >>product. Kernel/coset local426 tests all
  baseline best; distinct-line pair mixtures15 all humps (best t=.1 R2
  1.533828476836,Rphi1.774618626074).
- w5 semi-audit final pass:true,audit_complete:true; confirmed valid H×p2 vertex
  SVD/min singular,excluded invalid basis,audited w4/w2/w3; semi-audit only.
- Open: no new feasible P5 LP vertex; H×p2 lowest valid tested; local search not
  around product vertices; no full P5 minima proof; float64 only; no exact/
  interval cert; no all-n proof; no R2/Rphi≤0; no drop below product; no
  finite-only Θ claim; corridor unchanged.
