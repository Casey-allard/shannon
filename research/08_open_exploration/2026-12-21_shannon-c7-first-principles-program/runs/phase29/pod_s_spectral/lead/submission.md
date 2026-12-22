# Pod S lead submission — Phase 29 (task-156)

- Claimed task-156; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase29/pod_s_spectral/.
- **No R2/Rphi≤0 at n12.** Lowest numeric n12 R2=+.043910864451 at
  order-minimized K*⊕K* (w1; w5 independently verified); lowest Rphi=
  +.573899143626 at w4 permutation candidate (w5 verified). Both above n9
  minima .006290758767/.429682791149 and n6 minima .021955432/.296847404.
- Direct products verified (lead⊕lead, K*⊕K*, mixed, n9best⊕L3, four lines)
  positive R2/Rphi; K*⊕K* base R_J−.040796,R2 .061494216,Rphi .656389157;
  lead⊕lead Rfull−.130694,R2 .380506946,Rphi .657640101.
- w1 order scan lowers R2 to .043910864 (K*⊕K*), .081680498 (mixed),
  .119450131 (lead⊕lead), .087541970 (n9r2best), .189927573 (n9rphibest);
  Rphi mins .65465444/.63958516/.63949033/.61653585/.58217345/.60996265;
  all positive.
- w2 8,725 sampled rank-1 shears of 588,245 possible: all minima R2/Rphi at
  u=0 split; no shear lowered; sampled min R2 .08754197,Rphi .58217345,
  RJ .0349975; no nonpositive. w3 rank r∈{1,2,3,4}, weight/product/shear
  formulas; 60 shears raise R2/Rphi, deepen negative Rfull; r2–r4 open.
  w4 5,559 evals no R2/Rphi≤0; best Rphi .573899143626 (D141); best
  searched R2 .0899069144 (not global; omitted K*⊕K*).
- w5 final audit pass true, audit_complete true, discrepancies empty.
- All float64; no exhaustive/all-order/exact global min/interval or rational
  certificate; R2/Rphi positivity unproved; R_J/R_full failures persist;
  no finite-only Θ claim; corridor unchanged.
