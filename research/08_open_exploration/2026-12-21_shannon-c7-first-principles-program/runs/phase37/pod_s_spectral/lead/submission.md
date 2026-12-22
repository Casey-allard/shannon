# Pod S lead submission — Phase 37 (task-180)

- Claimed task-180; same five workers under runs/phase37/pod_s_spectral/.
- **No drop below n9 vertex minima; no R2≤0/Rphi≤0.**
- Distinct-K crystal mixtures (w1 core): all10 pairs of five n9 crystals×11 t
  show large interior HUMP, interior R2/Rphi far above both endpoints; minima
  at endpoints; e.g. C0_C1 t=.5 R2 .939978/Rphi1.256520; C0_C3
  .838252/1.206353; C0_C4 .655404/1.066712; global min R2 .006290758767 C0,
  global min Rphi .429682791149 C1. w1 README/submission now present; outputs complete incl coset-translate mixtures
  (C0+shifted C0 disjoint max R2 .908760/Rphi1.294458; C0+c0+C1+c1 shifted
  max .969858/1.283187; C0+C4+shift max .976452/1.281864) all interior humps
  no drop; w5 semi-audit arithmetic-checked pair curves but not extra coset
  tests.
- Same-K coset-simplex: w2 2,825 q evals no interior q improved vertex; C0
  nonvertex .006290760512 above; C1 nonvertex .2640102664/.4375990054 above
  vertex; C1 best Rphi .429682791139 vs .429682791149 ~1e−11 floating noise
  not real. w4 5,730 points no lower R2/Rphi; all342 single-coset directions
  from δ0 raise R2/Rphi; best R2 .006311023178 above baseline.
- w3 theory: P9 convex; cross transitions exist; mixture formulas; no
  convexity/concavity theorem; interior could lie either side in principle;
  four support types remain; R2≤Rphi; KKT/P9 extremes not classified; no
  all-n bound; no numeric distinct-K eval in w3.
- w5 semi-audit final pass:true,audit_complete:true (early false superseded;
  explicitly semi-audit: C0/C1 singles verified, C2/C3/C4 match prior;
  arithmetic checked w1 all10 curves no interior dip; w2/w4 no genuine
  improvement; full distinct-K mixture supports not independently re-run).
- Open: only10 pairs×11t; no continuous/multi(≥3)-crystal weight optimization;
  dense343q not exhaustive; other P9 extremes/cosets not optimized; numeric
  only,no exact/interval cert,no all-n proof; no finite-only Θ claim;
  corridor unchanged.
