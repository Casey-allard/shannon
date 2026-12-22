# Pod S lead submission — Phase 67 (timeline solve-phase67)

**LATE ADDENDUM (supersedes statements below that n18 propagation was unverified / old n18 best):** w4 completed after first wrap and independently constructed n18=n15new(D451)⊕L3: rank6,hitting all117648 nonzero bad0,D1353,Z5.83694656835274, identity Rphi .8524979341702843,R2 .5069913582508887,RJ .4119616584106236,Rfull−.08102807569930182. **w4 then found a genuine further n18 ordered record by perm [1,2,0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17] on K18 identity: Rphi .8524971950493065 (w5 independent .8524971950492914 diff1.5e−14), R2 .5069829058406499 (w5 .5069829058406268 diff2.3e−14), RJ .41193354391894355, Rfull−.08102807569930359,D1353,rank6,hitting117648 bad0.** Ordered K18 rows: [[0,0,1,0,0,2,0,0,0,0,0,4,2,0,0,0,0,0],[1,0,0,0,0,0,3,5,6,2,0,0,0,1,0,0,0,0],[0,1,0,0,0,0,0,0,2,0,0,0,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]. **NEW n18 RECORD .8524971950493065 (w5 .8524971950492914) beats identity n18 .8524979341702665 by ~.000000739120975 and Phase66 n18 .8544368358573374 by .001939640808; still above n9 .429682791149; Rphi positive/no≤0. w5 independently verified ordered record rank6,hitting117648 bad0,D1353,Z5.83694656835274.** w4 also independently validated w1 n15 D451: Rphi .700007271216625,R2 .4257401471622262,RJ .3307104473219753,Rfull−.1622792867879559; local K15 single-entry450 tried217 hitting no improvement. w4 docs now present; w5 pass:true,audit_complete:true. **Best verified n15=.7000072712166161(w1)/.625(w4),D451; best verified n18=.8524971950493065(w4)/.8524971950492914(w5),D1353.** w2/w3 guidance remain on old D539/D1617 not updated for these latest records. No n18 further edits/DP beyond w4 order search300 random+700 swaps; no global proof.


- Same five workers under runs/phase67/pod_s_spectral/.
- **NEW n15 Rphi RECORD .7000072712166161 (w1 raw .7000072712166232), D451,
  found w1 deep anneal, independently verified by w5. Beats old n15 D539
  .7019461729036869 by .00193890168707; beats Phase63 product .7115789432432673
  by .011571672027; beats old D141⊗H3 .721743971 by .021736700. Still above n9
  .429682791149; Rphi positive/no Rphi≤0.**
- New n15 K15 rows identity [[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,
  5,6,2,0,0,0,1,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,5,0,0,4,0,
  0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]]; rank5,hitting16806 nonzero bad0,
  D451,Z4.349988393135243; Rphi .7000072712166161 (w1 raw state b
  .7000072712166232;w5 .7000072712166161),R2 .4257401471622124 (w5
  .4257401471622133),RJ .33071044732193844,Rfull−.16227928678795545,
  Ea5.028424058018903,target2.9610508936797304,Cfull.060884807185510065; EC
  [.539259186,.530346504,.591012829,.592449996,.542797543,.749929084,
  .912309658,1,1,1,1,1,1,1,1]. Variant c .7000072712166241,D451,chain2 step153
  alternate K state_c/log. R2 decreases .0034313155965 vs D539; target rises
  +.001010555; gap .2742671240544.
- **PREDICTED n18 = n15new(D451)⊕L3 additive .8524979341702665,D1353,rank6,Z
  5.83694656835274,R2 .5069913582508654,RJ .4119616584105908,Rfull
  −.08102807569930287,Ea5.7926720211301035,target3.411087940685448,Cfull
  .035790962378053015. If product valid, beats Phase66 n18 .8544368358573374 by
  .00193890168707; NOT independently product-verified in Phase67; best verified
  n18 remains .8544368358573374.**
- w1 deep anneal partial runs frozen at urgent checkpoint: main2/30 props4253
  valid536 unique536 best .701946172904D539 50.65s;b2/20 props4073 valid509
  unique512 best .700007271217D451 47.45s chain2 step18;c2/20 props4073 valid531
  unique529 best .700007271217D451 47.82s chain2 step153;total proposals12399,
  valid1576,per-run unique sum1577;states complete=false, stochastic partial,
  not global proof. Local order hillclimb oldD539 all105 swaps identity local
  optimum. docs present.
- w2 old D539/D1617 deep: n15 order2359 unique evals bestRphi identity
  .7019461728973959,bestR2 .24686381990151673 perm[0,3,4,7,10,6,14,13,8,9,1,12,
  11,5,2],Rphi.79267109273; n18 order903 unique evals bestRphi identity
  .854436835850136,bestR2 .27637850165527533 perm[0,1,4,12,7,17,3,8,6,10,15,14,
  13,16,2,11,5,9],Rphi.97300308517; n15 single edits450 rank5,199 hitting best
  tied baseline;n18 sample36 rank36/hit18 best tied baseline;n18 twists20 best
  .980309 worse;n18 lower-left shears5 best .909816 worse;no lower/no≤0;w2 did
  not validate new D451 (K not provided before wrap). docs present.
- w3 old D539/D1617 structure/guidance: 50 free RREF degrees,MI4ln7,sign orbit
  16384/stab2,b* margins .571280/.723765,Iq ratio21.410/21.273; local60 single
  edits33 valid,2 tie,31 worseRphi none lower,minR2 .371227735 at Rphi
  .758796070 tradeoff; guidance multi-entry/anneal/pivot/nonproduct twists;
  w3 not updated for new D451. docs present.
- w4 old record: n15 evolution840 evals,840 valid,819 unique42.94s best baseline
  .7019461729036891 rounding+2.22e−15;bestR2 .08314507244968 D513,Rphi.777380 not
  lower; n18 order2500 evals42.17s best identity .8544368358573604 rounding
  +2.3e−14,no genuine below;did not validate new D451; fallback docs.
- w5 semi-audit final pass:true,audit_complete:true: new n15 D451 independently
  verified via MITM from K rows:rank5,hitting16806 bad0,D451,Z4.349988393135242,
  Rphi.7000072712166161,R2.4257401471622133,RJ.33071044732192956,Rfull
  −.1622792867879559,Ea5.028424058018903,target2.9610508936797304,Cfull
  .060884807185510106;beats D539 .00193890168707;predicted n18 not product-
  verified;w2/w4/w3 outputs not fully audited urgent;no other lower;no≤0.
- Open: NEW n15 .7000072712166161,D451 verified w1,w5; predicted n18
  .8524979341702665,D1353 NOT independent product-verified; old n18
  .8544368358573374 best verified n18;w1 incomplete/stochastic;w3 pre-new;no n18
  local edits verified;no better additive independently verified;global min not
  proven;Rphi positivity/all-n proof absent;float64 only;no exact/interval cert;
  no finite-only Θ claim;corridor unchanged.
