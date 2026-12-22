# Pod S lead submission — Phase 61 (task-243)

- Claimed task-243; same five workers under runs/phase61/pod_s_spectral/.
- **NEW n12 Rphi record .5642481330958686,D153 by w2 order optimization;
  independently verified w5 and lead. Beats D153 identity .5650165430592486 by
  .000768409963; beats old D141 .5692533082091198 by .005005175; still above
  n9 .429682791149129; Rphi positive/no Rphi≤0.**
- Ordered K rows [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],
  [0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]] = D153 base K columns
  perm[0,1,2,4,5,9,3,8,11,6,7,10]; rank4/hitting2400 bad0/D153,Z
  3.241831803464918; Rphi w2 .5642481330958686 / w5 .5642481330892419 / lead
  .564248133089249 (diff~6.6e−12); R2 .33927419078882615/w5 .33927419078881726;
  RJ .25570378195425425; Rfull−.14757344989641386; Ea4.034708077850381;
  target2.3758887122106733; Cfull.10770974002124675; EC ordered first6
  [.556706434,.591846535,.541617478,.546421595,.781922598,.943831052,1×6].
- w2 search16337 unique perms29.9s;66 single swaps identity best;sign invariant;
  multistart greedy found .564248;anneal6000 no further;bestR2 order
  .066686042848 at Rphi.681887632;local edits288 checked105 hitting best tied
  base .5650165430592482,no beat;top3 edit+order no beat;docs present.
- **BONUS NEW n12 R2 MIN −.09185907847529462 at D173 (w4; w5
  −.09185907847529506 diff4.4e−16); deeper than Phase46 −.09165432488815961
  by .00020475. Rphi .6263511276327378 positive,RJ−.1561353405548016,Rfull
  −.2079607924803506,E4.140854551041586,target2.438394401006458,Cfull
  .1074818149987799. K rows [[1,0,4,1,5,6,0,0,1,6,0,6],[0,1,2,2,4,2,0,0,1,6,0,2],
  [0,0,0,0,0,0,1,0,0,3,3,5],[0,0,0,0,0,0,0,1,5,3,0,1]];rank4/hitting2400 bad0;
  Rphi positive,no Rphi≤0.** w4 also562 evals/549 unique28.3s,no genuine Rphi
  below D153;did not find w2 order record;docs present.
- w3 D153 structure: D153,Z3.241831803464918,hist;rank4,first9=4,last3=3,MI3ln7;
  EC identity[.556706434,.591846535,.541617478,.924832076,.547904652,.794501522,
  1×6];target gain.130978734>Ephi sum+.126741969→Rphi−.004236765;Elog sum
  +.132686648 slightly>target→R2+.001707913;gap falls.005944679;300 random perms
  bestRphi.58036,minrandomR2.2194;b* margin.462337;Rphi≥R2;no lower/no≤0;docs present.
- w1 running: state01 iters10053,valid4685,33.85s,best D153-like .5650165430524496
  noise;state02 668 evals9.96s best original .565016543052451;diverse chain1
  best.583280716,globalbest.565016543;no final docs/archive;no beat.564248;
  fallback.
- w5 audit final pass:true,audit_complete:true: both new witnesses
  independently verified from K rows; w2 ordered Rphi .5642481330892419,R2
  .33927419078881726; new record genuine; w4 R2−.09185907847529506,Rphi
  .6263511276327378;w1 pending;semi-audit only search/order provenance
  report-level,no full independent search/preimage recompute.
- Open: new Rphi record .5642481330958686,D153; new R2 min−.09185907847529462,
  D173,Rphi positive; no Rphi≤0; Rphi above n9 .429682791149129; global minimum
  not proven; order16337 perms not exhaustive12!;w2 local edits no beat;w1
  running/no archive;evolutionary/order path not independently reproduced;Rphi
  positivity/all-n proof absent;float64 only;no exact/interval cert;no finite-only
  Θ claim;corridor unchanged.
