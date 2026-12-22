# Pod S lead submission — Phase 82 (timeline solve-phase82)

- Same five workers under runs/phase82/pod_s_spectral/. **All five completed and
  delivered; w4 finished late and real outputs/docs superseded temporary note.**
- **NO genuine Rphi below CURRENT n24 D23163 `.1.0993884731214152` and NO
  Rphi≤0 found; n24 Rphi record holds among completed/audited work; still above
  n9 `.429682791149`.** K24=first7 current n21(D7721) rows padded3 zeros+line
  row[0^21|1,2,3];rank8,piv[0,1,2,3,4,7,11,21],D23163,Z10.509473441956604,
  hitting5764800bad0; Rphi range1.0993884731214152–.121775 (w5 .12179;w3
  .1217713;w1/w2/w4 safe .1213397;w1 p36 .1217918), R2 .6848302182853825
  (w5 .2853718;w3 .2853461;w4 .2847448;w2 .2848336), RJ .49742007837927815
  (w5 .3795055;w3 .3805376;w4 .3804106;w2 .3803946), Rfull−.38692410805001476,
  Ea8.259498469962315,target4.863709791306615,Cfull.011369900944571841.
  Full-kernel MITM12+12/direct D rebuild+hitting5764800 every candidate; no
  D-slicing. Rphi/R2 positive,no Rphi≤0.
- **w1 frozen partial random-gauge structural SA/ILS:** main chain1 step18:
  proposals39,rank_reject0,rank8 evaluated39,hit_reject18,hit_pass21,checks39,
  D rebuilds21,stats21,63.15s; b chain2 step1:42 proposals,rank_reject3,rank8
  evaluated39,hit_reject19,hit_pass20,checks39,D rebuilds20,63.62s; c chain1
  step18:39 proposals,rank_reject2,rank8 evaluated37,hit_reject16,hit_pass21,
  checks37,D rebuilds21,62.44s. **Totals proposals120,rank_reject5,rank8
  evaluated115,hit_reject53,hit_pass/D rebuilds/stats62,full hitting checks115,
  tuples checked662,952,115 (115×5,764,801). Best baseline safe Rphi
  1.0993884731213397 (p36 .1217918),D23163,rank8;no lower/no Rphi≤0;no
  IMPROVED;states complete=false;archive all D23163/Rphi≥baseline.** Proposals
  single/two-entry edits,random col replacement,col add/shear/twist,random
  rowGL gauge,crossover/row replacement,col swap; random gauges at chain init.
  Partial chain1/2, not global;docs present. Summary stale sentence total116—
  authoritative state counters sum120/115/62/53/62.
- **w2 column-replacement/shear ILS across random gauges:** baseline full
  MITM+full hitting D23163,rank8,bad0,Rphi1.0993884731206993,R2
  .6848302182848336,RJ.4974200783803946. Gauge rowGL8 exact D23163,Rphi diff0,
  R2 diff0; column signs±1 Rphi diff−1.78e−15,R2 diff+1.8e−15 invariant.
  **ILS88.3s:99 candidates evaluated full-MITM+full hitting;99 rank8;15 passed
  full hitting(col_shear12,col_random2,block_last3 1); all15 valid had
  Rphi>baseline; lower count0.** **Best archived structural col_shear
  j=5+=6*k=22,D28865,Rphi1.1102741140906307,R2.6977633777668579,RJ
  .4742599106190122>baseline.** Second j=17+=5*k=2,D22983,Rphi
  1.1176083482426504,R2.7061866667202414,RJ.5199143938424697; next
  j=22+=1*k=6,D24499,Rphi1.1657106483388162,R2.7250419496914882; j=22+=4*k=6,
  D23029,Rphi1.1678473174953776,R2.6204492743869228,RJ.4372317603489426;
  j=16+=5*k=6,D23835,Rphi1.1737964556233678; j=21+=5*k=2,D23103,Rphi
  1.1760704305753116; j=21+=1*k=5,D22827,Rphi1.1961721303946433; etc all worse.
  Full K rows01_ils.json/02_archive_top.json;docs present. Gauge invariance
  confirms rowGL/sign not new lower; only structural moves change D/Rphi.
- **w3 gauge theory/structural full-kernel probes:** baseline rank8,canonical
  pivots[0,1,2,3,4,7,11,21],free16,degrees128,hitting5764800bad0,sign
  stabilizer4/orbit4194304,MI(21|3)=0;D23163,Z10.509473441956604,Ea
  8.259498469962313,target4.863709791306613,Cfull.011369900944571838;Rphi
  1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull
  −.3869241080500121;gap .414558254836425,per .045807853880,b* margin
  1.047266532893792>0,Iq23.91857551061478 ratio21.756254586422. Row GL8 exact
  gauge:3 random invertible A full MITM D23163,Rphi1.0993884731217696–.7713
  ties,no lower. Sign flips±1 exact gauge:2 full MITM D23163 ties,no lower.
  Random full permutations higherRphi1.619383670102,1.537474722587. Nonzero
  column scalings F7*\{±1}:0/4 hitting-valid(col14×3 bad6,col7×5 bad46,col4×4
  bad116,col23×2 bad2); only ±1 preserve hitting. **Replace line-block cols
  21–23(10):2valid/8invalid;col21 D35021 Rphi1.507285563930 R2.965064435272;
  col21 D29817 Rphi1.335470809213 R2.779676546651—both>base. Replace n21
  cols0–20(10):1valid/9invalid,col16 D33849 Rphi1.535272132974 R2.1.01756719
  worse. Column shears K[:,j]+=cK[:,k](10):5valid/5invalid;dst21/src9/c3 D24273
  Rphi1.323870305895 R2.811653563009;dst3/src22/c6 D27171 Rphi
  1.107303851049 closest(+.007915377927),R2.694234427500,Rfull
  −.533929121208;dst7/src12/c5 D24375 Rphi1.223923085507;dst21/src17/c1 D28473
  Rphi1.204331456202,R2.647358183214,RJ.440550310599,Rfull−.621932876050 R2/RJ
  lower tradeoff atRphi cost;dst11/src20/c4 D25545 Rphi1.360910167114; no
  shear lowered Rphi.** 27 structural/gauge evals16.8s;no lower/no Rphi≤0;docs
  present.
- **w4 independent gauge SA/ILS completed late:** full-kernel MITM split12+12
  D rebuild+full hitting5764800 per accepted candidate; no D-slicing.
  **Baseline validated D23163,rank8,bad0,Rphi1.0993884731213397,R2
  .6848302182847448,RJ.4974200783804106,Rfull−.38692410805001565,E
  8.259498469962317,target4.863709791306616,Cfull.011369900944571848. 40
  random gauge/order evaluations(column permutations,column signs,rowGL8
  gauges) no improvement. 150 structural mutation attempts(single/two/
  multi-entry edits,column replacement,coupled row+column edits,row
  replacement/crossover,lower-left twists);rank8+full hitting filter accepted65
  hitting candidates,all full-MITM evaluated—none lower. Total105 full-kernel
  evaluations wall145.03s;checkpoint it25 attempts26 accepted11 evalmut11 wall
  54.89s best baseline. Best current identity K24 baseline rank8,bad0;
  genuine_below_baseline false,delta_vs_baseline0.0;no lower/no Rphi≤0/
  counterexample.** Earlier placeholder superseded by real outputs/README/
  submission;docs present.
- **w5 semi-audit final pass:true,audit_complete:true:** baseline n24 D23163
  Rphi1.09938847312179/.1213397,rank8,piv[0,1,2,3,4,7,11,21],hitting5764800
  bad0; w3 complete no lower; w2 complete ILS99/hitting15 allRphi>baseline,best
  structural1.1102741140906307; w1 frozen partial baseline only,120 proposals/
  115 rank8/53 hit_reject/62 hit_pass/D rebuilds no lower; w4 completed late:105
  full-kernel evals(40 gauges+65 accepted mutations from150 attempts),none
  lower,best identity baseline. No genuine Rphi<1.0993884731214152/no Rphi≤0.
  All w1–w5 docs/outputs present. Semi-audit caveat:w1 partial chain1/2;w2
  stochastic88.3s;w3 sampled;w4 late105 evals;no independent deep-search
  recompute;no global proof.
- Open: current n24 D23163 Rphi `.1.0993884731214152–.121775` holds; no genuine
  lower/no Rphi≤0; still above n9 `.429682791149`; w1 partial no lower; w2 99
  ILS/15 hitting all worse; w3 exact gauge rowGL/sign ties,structural probes
  all worse closest1.107303851049; w4 105 full-kernel evals no lower; arbitrary
  deep multi-step structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
