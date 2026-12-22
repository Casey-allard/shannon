# Pod S lead submission — Phase 80 (timeline solve-phase80)

- Same five workers under runs/phase80/pod_s_spectral/.
- **NO genuine n24 Rphi below CURRENT n24 D23163 `.1.0993884731214152` and NO
  Rphi≤0 found; Rphi record holds; still above n9 `.429682791149`.** K24=first7
  current n21(D7721) rows padded3 zeros+line row[0^21|1,2,3];rank8,
  pivots[0,1,2,3,4,7,11,21],hitting5764800bad0,D23163,Z10.509473441956604;
  Rphi range1.0993884731214152–.121775 (w5 baseline `.12179`;w3 `.1217713`;
  w4 `.1213397`;w2 internal `.1217918`),R2 `.6848302182853825` (w5
  `.2853718`;w3 `.2853461`;w4 `.2847448`),RJ `.49742007837927815` (w5
  `.3795055`;w3 `.3805376`),Rfull−.38692410805001476,Ea8.259498469962315,
  target4.863709791306615,Cfull.011369900944571841. Full-kernel MITM
  split12+12/13+11 and full hitting5764800 every eval;no D-slicing.
- **w2 alternate order verified independently w5:** perm `[0,1,2,3,4,5,6,7,8,
  11,10,9,12,13,14,15,16,17,18,19,20,21,22,23]` (block9↔11 reversal),full
  ordered K in w2 outputs. rank8,D23163,Z10.509473441956604,hitting5764800bad0.
  **Rphi `.1217918` vs baseline `.12179` diff+1.8e−15 ⇒ ROUNDING TIE, NOT
  genuine Rphi lower; R2 `.6844737692984904` vs baseline `.6848302182853718`,
  lower by `.000356448986881` ⇒ GENUINE secondary R2 improvement; RJ
  `.4990084230136409` vs baseline `.4974200783795055`, worse/higher by
  `.001588344634`; Rfull−.386924108050013,Ea8.259498469962313,target
  4.863709791306613,Cfull.011369900944571845 invariant.** w2 internal full
  MITM Rphi1.09938847312067 vs baseline .1206993 diff−2.9e−14 pure rounding;R2
  .684473769297953 lower .0003564489869 secondary;RJ .4990084230143452
  worse. **Not an Rphi record; secondary R2 only,RJ tradeoff worse.**
- **w1 direct order:** seed MITM12+12 D23163,independent13+11 D23163,
  Z10.509473441956603,direct hitting all7^8=5764801 tuples good5764800,
  bad_all1,bad_nonzero0;seed p36 Rphi1.0993884731217918,R2.6848302182853816,
  RJ.497420078379311; safe Rphi1.0993884731213397. Completed raw803 evals:
  baseline1, all276 single swaps, all276 contiguous reversals,250/529 sampled
  insertions,hillclimb extra0. Single swaps min=baseline safe1.0993884731213397
  tie[9,10];reversals min=baseline;insertions min1.099388473121338
  (−1.7e−15 noise far below safe-vs-p36 offset4.5e−13,not validated lower).No
  meaningful lower. Secondary bestR2 `.42583261191938515` and bestRJ
  `.2728802519069857` at swap(5,12) order[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,
  15,16,17,18,19,20,21,22,23],Rphi1.1940698233532805>baseline tradeoff not
  record. Random full24+SA stage running when frozen,no result/count/no lower
  claim. baseline15.1s,reversals10.1s,insertions11.4s;docs present.
- **w2 direct order+structural:** baseline full MITM Rphi1.0993884731206993,
  R2.6848302182848336,RJ.4974200783803946. Order337 unique evals276 swaps+20
  random full24 perms+40 anneal41.9s;best block9↔11 perm above rounding tie/
  secondary R2;bestR2 `.4258326119194731`,bestRJ `.2728802519069724` at
  swap5↔12 perm[0,1,2,3,4,12,6,7,8,9,10,11,5,13..23],Rphi1.1940698233537965
  tradeoff. **Structural32 candidates(6 single_free,7 upper_right couplings,
  8 lower_left line shears,6 row replacements,5 two-entry) every full MITM+
  full hitting5764800:32 rank8,20 hitting;all D larger23691–38841;best
  single_free D23691 Rphi1.151550844049611>baseline;top5 [D23691
  1.151550844049611,D29745 lower_left1.1731932075365181,D24399
  1.173554283638329,D29799 lower_left1.1772511471018658,...];none lower.**
  Lower-left full-kernel D~29745–29999 properly counted (no Phase72 artifact);
  allRphi≥1.17. Total68.5s;no Rphi≤0;docs present.
- **w3 structure/guidance:** rank8,pivots[0,1,2,3,4,7,11,21],free16,RREF
  degrees128;MI(21|3)=0 product,other cuts positive(3:3ln7,6:5ln7,9:6ln7,12:7ln7,
  15:6ln7,16:5ln7,18:3ln7);sign stabilizer4/orbit4194304;D23163,Z
  10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull
  .011369900944571838;Rphi1.0993884731217713,R2.6848302182853461,RJ
  .4974200783805376,Rfull−.3869241080500121;gap.414558254836425,per-symbol
  .045807853880,b*margin1.047266532893792>0,Iq23.91857551061478 ratio
  21.756254586422;additivity vs n21+line~2e−15. Local60 random single-entry
  free-col:44 valid(73.3%),16 invalid,D19491–29201;none lower Rphi,none equal;
  all44 worseRphi1.110225090792–1.390165873788;best distinct trial46[7,12]0→2,
  D28815,Rphi1.11022509079217,R2 .6977051335052584;min localR2
  .6665601714245533 at trial49[0,17]0→2,D23163,Rphi1.117566458087305 (R2
  lower than base by−.018270046861,Rphi higher+.018177984966 trade). All276
  swaps from current:best[9,10] tied exactly current Rphi/R2 no lower;current
  strict/tied local optimum,greedy stops step0;random10 full orders
  minRphi1.369704798334. Order changes only Rphi/R2/RJ/EC/Elog/Ephi;target/
  Ea/Rfull/Cfull/D invariant. Rphi≥R2 strict;no Rphi≤0;below n9 needs
  .669705681972(~60.9%) cut;no theorem/no evidence;no all-n;docs present.
- **w4 independent:** current validated D23163,rank8,hitting5764800bad0,Rphi
  1.0993884731213397 rounding,R2.6848302182847448. 54 order candidates:swap
  [9,11],all23 adjacent swaps,30 random swaps—all full MITM,none lower,identity
  best. 15 nonzero lower-left twists K24[:7,21:]=phi(random single-entry7,
  two-entry4,all-ones/diagonal2) hitting preserved via first21 K21 hitting+
  line;all full MITM;all raisedRphi(e.g1.323870,1.257442,1.560048),none lower.
  Total71 full-kernel evals,wall47.6s;best identity baseline,rank8,hitbad0.
  Arbitrary single/two/multi-entry edits,row replacements,crossovers,upper-right
  mixing not completed—partial coverage;no Rphi≤0;docs present.
- **w5 semi-audit final pass:true,audit_complete:true:** baseline independently
  verified full D rebuild D=23163,Z10.509473441956604,rank8,hitting5764800bad0;
  Rphi1.09938847312179,R2.6848302182853718,RJ.4974200783795055,Rfull
  −.386924108050013,Ea8.259498469962313,target4.863709791306613,Cfull
  .011369900944571845. w2 order candidate independent full-kernel verified
  rounding tie not lower,R2 genuine secondary lower .0003564489869,RJ worse;
  not Rphi record. w2 structural all full MITM/hitting5764800 best
  1.151550844049611>baseline;w4 complete71 evals no lower;w3 complete local60
  none lower,all276 swaps tied;w1 outputs/docs saved after w5 snapshot—803 raw
  evals no lower,random/SA stage frozen without result;all docs present.
  Semi-audit caveat:no full independent deep-search recompute;partial coverage;
  no global proof.
- Open: current n24 D23163 Rphi `.1.0993884731214152–.121775` holds;no genuine
  lower/no Rphi≤0;still above n9 `.429682791149`;w2 alternate order Rphi tie
  only,secondary R2 lower but RJ worse—not Rphi record;w1 803 raw evals no
  lower,random/SA stage frozen unfinished;w2 structural32 candidates20 hitting
  all worse best1.15155;w3 local60 all worse,all276 swaps tied;w4 71 evals
  partial no lower;arbitrary deep non-additive edits/crossovers/SA not
  exhausted;global min not proven;no all-n proof;Rphi positivity proof absent;
  float64 only;no exact/interval cert;no finite-only Θ claim;corridor unchanged.
