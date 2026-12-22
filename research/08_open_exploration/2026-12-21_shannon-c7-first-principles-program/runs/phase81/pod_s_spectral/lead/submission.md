# Pod S lead submission — Phase 81 (timeline solve-phase81)

- Same five workers under runs/phase81/pod_s_spectral/.
- **NO genuine Rphi below CURRENT n27=n21(D7721)⊕n6best `.1.2437452145094772`
  and NO Rphi≤0 found; block-identity n27 order remains best Rphi; still above
  n9 `.429682791149`.** K27=Phase79 w1 n27_new rows; rank9,D84931,
  Z14.101930717569086; hitting theorem total7^9 nonzero40,353,606 bad0;
  R2 `.7755337971460774`,RJ `.5620598867441311`,Rfull−.42000420806011984,
  Ea9.265642064456992,target5.456190130131173,Cfull.006498486846214761.
  w5 independent full-D rebuild Rphi1.243745214509409,R2.7755337971460818,
  RJ.5620598867437261. Order-only permutations; D/rank/hitting invariant; full
  D set/kernel evaluation; no D-slicing.
- **w1:** all351 single swaps56.6s; min Rphi1.2437452145074177 at swap[9,10]
  order[0..8,10,9,11..26] vs baseline safe1.2437452145074186 diff−9e−16
  tie/rounding,R2 same; hillclimb iter0 identity local optimum distinct352
  56.8s;SA partial200/400 iters no improvements,best identity,current different
  order Rphi1.2477170874753476,R2.7345092759329352,distinct547,wall98.35s.
  Secondary swap5↔12 order[0,1,2,3,4,12,6,7,8,9,10,11,5,13..26]:R2
  .5165361907777566,RJ.33752006026737025,Rphi1.3384265647393576>baseline
  tradeoff not record. No Rphi≤0; partial SA not global27! proof;docs present.
- **w2:** direct D27=84931,rank9 baseline Rphi1.2437452145139458,R2
  .7755337971439156,RJ.5620598867412401. n6 all720 internal orders min
  .2968474043464955 identity/tie optimal,max.478948. n21 internal410 unique
  evals(210 swaps+120 random full21+80 SA moves):bestRphi.9468978101682062
  block9↔11 perm rounding tie vs baseline .1682346;bestR2.3445814008316779/
  bestRJ.19162904081852794 swap5↔12 perm Rphi1.0415791604013327 tradeoff.
  Structured direct D27 block identity Rphi1.2437452145139458;n6-first tie;
  **block9↔11 n6last order[0..8,11,10,9,12..26]:Rphi1.2437452145139174
  rounding tie,R2.775177348157035 lower.0003564489869 secondary,RJ
  .5636482313751916 worse;D84931,rank9;NOT Rphi record.** 15 product-preserving
  interleavings factorized Rphi maxdiff0.0;direct random interleave
  Rphi1.2437452145139236,R2.7755337971439067;80 random full27 bestRphi
  1.4016763069297 worse. BestR2 factorized .5165361907812414 at n21 bestR2
  order+n6 identity global perm[0,1,2,3,4,12,6,7,8,9,10,11,5,13..20,21..26],
  Rphi1.3384265647426905,RJ.33752006026859194 tradeoff (not direct full D27).
  No genuine lower/no Rphi≤0;docs present.
- **w3:** n33 D1181313,rank11 baseline Rphi1.5059860904577365(expected
  1.5059860904577344),R2.9376453741756592,RJ.6679634347445322;completed29 evals
  57.43s,best=base;interleave0/1 tie;block9↔11 R2.937288925189 lower secondary,
  RJ.669551779378 worse,Rphi tie;randperm0 Rphi2.198271534525,R2 1.416684426761;
  random swaps/insertions/SA mostly worse/tie;no n33 lower. n36 D4346923,rank12
  baseline Rphi1.6343827662191055,R2 1.0286144552604606,RJ.7241327088667449,
  6.67s;interleave0 elapsed11.24 exact tie;interleave1 elapsed14.91 exact tie;
  only3 evals completed,random n36 sampling not run,partial frozen;no lower
  observed. Real JSON outputs/01_interleave.json+README/submission docs present.
  No Rphi≤0;order only;D/rank invariant.
- **w4:** exact product evaluator D21 MITM7721,D6 11,full D27 materialized
  84931;all720 n6 orders precomputed;baseline full D27 Rphi1.2437452145074195,
  R2.7755337971431162,RJ.5620598867407889. Deep S27 search626 permutations,
  567 distinct projected n21 orders(all26 adjacent swaps+100 random full
  perms+500 SA/hillclimb moves swap/insertion/reversal/block);no lower Rphi,
  identity best;n6 all720 min identity;full best K27 rank9,D84931;hitting
  theorem all7^27−1 nonzero;wall34.4s. **Initial genuine_below_baseline:true
  corrected false/rounding_artifact_only:true:best perm identity,bestRphi
  .5097874 vs baseline raw .5074195 only~2.1e−12 evaluator rounding—not
  genuine lower.** docs present.
- **w5 semi-audit final pass:true,audit_complete:true:** n27 baseline
  independently full-D verified D84931,rank9,hitting product theorem,Z
  14.101930717569086,Rphi1.243745214509409(target.5094772 diff6.9e−14),R2
  .7755337971460818,RJ.5620598867437261,Rfull−.42000420806011896,Ea
  9.26564206445699,target5.456190130131172,Cfull.00649848684621476. w1 all351
  swaps no lower,hillclimb iter0 identity,SA partial no improvements;w2
  block9↔11 n6last Rphi rounding tie not lower,R2 secondary lower.000356449,RJ
  worse;interleavings invariant/random worse;w4 coherent artifact flag best
  identity;w3 n33 complete no lower,n36 baseline+2 interleaves tie partial. No
  genuine Rphi<1.2437452145094772/no Rphi≤0;all w1–w5 docs/outputs present.
  Semi-audit caveat:w3 n36 only3 evals;w1 SA partial200/400;some w2/w4
  projected factorized eval;no exhaustive27!;no all-n.
- Open: CURRENT n27 D84931 block-identity Rphi `.1.2437452145094772` holds;no
  genuine lower/no Rphi≤0;still above n9 `.429682791149`;w2 block9↔11 Rphi
  rounding tie only,secondary R2 lower but RJ worse—not Rphi record;w1 351
  swaps no lower,SA partial;w2 complete order evals+80 random global none
  lower;w4 626 perms/567 projected none lower,flag corrected;w3 n33 29 evals
  none lower,n36 baseline+2 ties partial;random global interleavings mostly
  worse;global min not proven;no all-n proof;Rphi positivity proof absent;
  float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.
