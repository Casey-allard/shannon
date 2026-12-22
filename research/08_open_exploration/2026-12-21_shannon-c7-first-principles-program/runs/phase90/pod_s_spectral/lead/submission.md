# Pod S lead submission — Phase 90 (timeline solve-phase90)

- Same five workers under runs/phase90/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n9 Kopt `.41896528721671098` and NO Rphi≤0 found in Phase90; n9 Kopt
  D47 record holds; NO n30/n48/n51 propagation.** w5 semi-audit final
  pass:true,audit_complete:true;all w1–w5 real docs/outputs present.
- **Baseline A:** K=[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],
  [0,0,0,0,1,3,5,6,4]],rank3,piv[0,2,4],free[1,3,5,6,7,8],degrees18,D47,
  Z2.4159773526158603,hit342bad0,weight hist{0:1,3:2,4:2,5:4,6:10,7:18,8:10};
  Rphi `.41896528721671098`(w1/w4 .21671067;w2 .21804116 float;w5/w3
  .2167102),R2 `.14275656579235101`,RJ `.08720945371309408`,Rfull
  −.12452324283567855,Ea3.0431395869292004,target1.7919911068556502,Cfull
  .18872433680952677. **Tie B**=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],
  [0,0,0,0,1,4,2,4,6]] not coordinate-equiv to A (exhaustive9! not found) yet
  identical invariants/pivots/free/degrees/MI/signstab/orbit/weight hist/D47,Z,
  Ea,target,Cfull and record metrics/EC (D digests differ). Identity
  C=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] coord-equiv
  B via perm[0,2,1,3,4,5,6,7,8],pre-order Rphi.4246734368029619,R2
  .14209591345567207 worse. Both optimized A/B verified record reps.
- **w2 exact all9! order DP+exhaustive probes (real docs):** exact order DP both
  A,B minRphi `.41896528721804116` identity[0..8] exact global order optimum;
  A minR2 `.032853768705292774` order[0,1,5,3,2,4,6,7,8],Rphi
  .44260426789791363,RJ−.03597585987575003;B minR2 .03285376870529366
  [0,1,7,3,2,4,5,6,8];A minRJ−.04045772602630748 order[0,1,3,5,2,4,6,7,8],
  Rphi.4593759791518808,R2.04536844255082273. Structural8678 tried;2240 fully
  evaluated;3.1s;D range[37,51];lower_count0;A&B each single_entry162→46
  hitting;col_shear432→130;all single-column replacements over every F7^3
  vector3087→286;all512 signs→512;swaps36;A random100/SA100;rowGL10 each. Best
  Rphi `.4189652872180405` A_all512_signs,D47 vsbaseline−6.6e−16 pure rounding
  tie,NOT genuine lower. BestR2 `.032853768705292774` perm[0,1,5,3,4,2,6,7,8],
  Rphi.44260426789791363;bestRJ−.04045772602630748 SA perm[0,1,3,5,6,7,4,2,8],
  Rphi.4593759791518808,R2.04536844255082273 tradeoffs. Validated tie D47,r3,
  hit342bad0. Named classes not all3×9;double/multi-entry not exhaustive.
- **w3 invariants/probes (real docs):** A/B piv[0,2,4],free6,degrees18,
  signstab2/orbit256,MI k3,k4 rankA2/rankB3→2ln7,k6(3,3)→3ln7 nonproduct;D47,
  Z2.4159773526158603,Ea3.0431395869292017,target1.791991106855651,Cfull
  .18872433680952672;A Rphi.4189652872167102,R2.14275656579235085,RJ
  .08720945371309319,Rfull−.12452324283567884. RowGL6/sign4 ties;scale_all45
  valid9/non_signvalid0;single replacements exhaustive277valid,D37–51,best
  tiesbase,minR2.03923064850964231;double sample100 valid1,bestRphi
  .6477680405029644,minR2.37991858111080723,D49;triple20 0valid;shears432
  valid130(30.09%),D39–51,besttiebase,minR2.0694417122335762;no lower.
- **w4 independent deep search A/B (complete, real docs):** baseline D47,r3,
  hitbad0,Rphi.41896528721671067,R2.1427565657923504,RJ.08720945371309363,
  Rfull−.1245232428356784,Ea3.0431395869292013,target1.7919911068556507,Cfull
  .18872433680952672. Evaluated56 order candidates(adjacent8+random20 each
  A,B),12 rowGL3/sign/perm gauges,all324 single-entry edits around A+B→92
  accepted rank3+hitting fullMITM,12,000 SA/ILS attempts alternating A/B
  restarts every500→3232 accepted fullMITM/stats;total3392 full-kernel D
  rebuilds,wall25.03s;best baseline A;partialfalse,genuine_below_baseline
  false,delta−3.33e−16 evaluator roundoff,Rphi_le0 false;no lower.
- **w1 neighborhoods+order+partial SA (real docs):** seed A D47,Z
  2.4159773526158603,Rphi.41896528721671067,R2.1427565657923504,RJ
  .08720945371309363. **Neighborhoods complete:31524 proposals,rank_reject
  29016,rank3=2508,hit_reject0,hit_pass2508;best baseline D47;bestR2
  `.029878347132337613` at Rphi.48708641597596025;bestRJ−.020218574225479458
  at Rphi.4583564274413148;6.81s.** Order A/B distinct_evaluated8281,19.42s;
  swaps min.4189652872167102 tie−5e−16;hillclimb step0;3000 random perms+3000
  SA each no lower;secondary tradeoffs. **Structural SA partial completefalse:
  main chain75/600 proposals45600,rank_reject30650,rank3=14950,hit_reject0,
  hit_pass14950,D rebuilds14950,stats14950,31.73s; b chain76/199 proposals
  45800,rank_reject30671,rank3=15129,hit_reject0,hit_pass15129,D rebuilds15129,
  stats15129,31.71s. Totals proposals91400,rank_reject61321,rank3/hitpass/
  Drebuilds/stats30079;best baseline D47 both;histories empty;no lower/no
  Rphi≤0.** Every rank3 candidate full hitting342+full MITM4+5 D rebuild;no D
  slicing. Earlier wrap snapshot85800/57521/28279 superseded.
- **Propagation n30/n48/n51:** current n30=n21(D7721)⊕n9Kopt
  `1.3658630973848302`(D362,887,r10,Z18.922399020411323);n48=n21D7721⊕n18D2069
  ⊕n9Kopt `2.186011801045`(D750,813,203,r16,Z110.44903202719118);n51=n21²
  ⊕n9Kopt `2.312760907553`(D2,801,850,527,r17,Z148.20386635660435). **Any new
  n9 Rphi=Rcurrent−Δ Δ>0 would lower each by exactlyΔ**;ranks/D/Z/Cfull
  products,R2 etc additive accordingly;other records unaffected. **No genuine
  lower found⇒n9Kopt.418965287216711,n301.3658630973848302,n482.186011801045,
  n512.312760907553 unchanged.** Conditional only.
- **w5 semi-audit final pass:true,audit_complete:true partial caveats:**
  baseline A full-D verified D47,rank3,piv[0,2,4],hit342bad0,Rphi
  .4189652872167102;A/B inequivalent tie same metrics;C worse;w2 exact order
  DP A+B identity optimum+structural no lower;w4 actual final complete
  partialfalse3392 full evals,no lower,delta−3.33e−16;w3 real JSON exhaustive
  probes no lower;w1 final real docs structural partial totals91400 proposals/
  30079 rank3 candidates best baseline,neighborhoods/order no lower. No
  genuine Rphi<.41896528721671098/no Rphi≤0;no propagation;n30/n48/n51
  unchanged. w5 snapshot cited w4partial/w1/w3pending;actual w4 complete,w1/w3
  real docs present. Semi-audit caveat:w1 SA partial;no full independent deep
  recompute beyond w2 exact all9! order/structural named classes;no global proof.
- Open: CURRENT n9 Kopt D47 Rphi `.41896528721671098` holds;no genuine lower/no
  Rphi≤0;A/B inequivalent ties same record;identity exact order optimum both;
  w2 exhaustive named edits no lower;w4 3392 full evals no lower;w3 probes no
  lower;w1 neighborhoods/order no lower+partial structural totals91400/30079;
  arbitrary deep structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
