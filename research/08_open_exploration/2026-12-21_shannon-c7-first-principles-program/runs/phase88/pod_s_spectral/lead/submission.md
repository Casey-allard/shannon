# Pod S lead submission — Phase 88 (timeline solve-phase88)

- Same five workers under runs/phase88/pod_s_spectral/. **NO Rphi below NEW
  n9C1 D41 record `.42702612995651834` and NO Rphi≤0 found in Phase88; NEW n9
  record holds; NEW n30 M+C record1.3739239401246374 holds; no further n30
  propagation.** w5 semi-audit final pass:true,audit_complete:true; all w1–w5
  real docs/outputs present.
- **Baseline K9new:** [[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],
  [0,0,1,0,4,4,0,5,2]];rank3,pivots[0,1,2],D41,Z2.4159773526158603,
  hitting342bad0,nonproduct standalone;Rphi `.42702612995651834`(lead
  .4270261299565181565;w2 exact .96198996;w4/w1 .9565197;w3 .9565188;w5
  .9565179 rounding),R2 `.24943751747963328`,RJ `.19909195389280154`,Rfull
  −.026879713024961394,Ea2.8567641329192766,target1.6822415713573504,Cfull
  .19102291996228102. Rphi/R2 positive/no Rphi≤0.
- **w2 exact order DP+structural probes (real docs):** baseline full MITM4+5
  D41,rank3,Rphi `.42702612996198996`,R2.2494375174796326,RJ
  .19909195389280065. **Exact order DP all9!=362880 orders(512 subsets,
  0.06s):minRphi `.42702612996198996` at identity[0,1,2,3,4,5,6,7,8] ⇒ exact
  global order optimum for NEW K. MinR2 `.030409570809671882` at order
  [0,6,2,3,1,4,5,7,8],Rphi.4942524831146844,RJ.0182442648989507;minRJ at
  [0,6,2,4,1,5,7,8,3],same R2/Rphi,RJ.01824426489895048.** Structural2422
  tried/1037 fully evaluated0.8s,D[33,51],lower_count0;single_entry162→65
  hitting;col_shear432→186;col_replace_2combo_pm1 1008→26;unit27→3;scale45→9;
  all512 column signs all pass;orders pass. **Best empirical Rphi
  `.4270261299619895` at SA perm[0,1,2,5,3,8,4,6,7] vsbase.96198996
  diff−4.6e−16 pure rounding tie,NOT genuine lower.** BestR2
  `.030409570809671882`/bestRJ `.0182442648989507` at perms[0,6,2,3,4,5,1,7,8]
  and[0,6,2,3,5,1,4,8,7],Rphi.4942524831146844 tradeoffs. Validated best tie
  D41,rank3,hit342bad0,Rphi.42702612996198996,R2.24943751747963328,RJ
  .19909195389280132. Structural named classes not all3×9.
- **w3 gauge theory/exhaustive probes (real docs):** pivots[0,1,2],free[3..8],
  degrees18,rank3,hit342bad0,signstab2/orbit256;MI k3,k4,k6 all3ln7
  nonproduct;D41,Z2.4159773526158603,Ea2.8567641329192766,target
  1.6822415713573504,Cfull.19102291996228102;Rphi `.4270261299565188`,R2
  `.2494375174796335`,RJ `.19909195389280088`,Rfull−.026879713024961394,gap
  `.1775886124768853`,per `.0474473477729465`,b*margin `.4185495914249111`>0,
  Iq9.111115416863171,ratio21.336201177644316. vs old n9C1 Rphi
  −.0026566611926115,R2−.0120140701718478,RJ−.003537619244868,Rfull
  +.0202647294955964(less negative),target−.0262183569186501,Ea
  −.0445237253344304,Cfull+.00113390053473894,gap+.0093573089792363,per
  −.0002951845769569. **RowGL8/sign4 ties;swaps36 tie/minR2
  `.030409570809672326`;random100 besttie,minR2.149973;scale_all45 valid9/
  36invalid non-sign valid0;exhaustive single-entry replacements3078→421valid
  (13.68%)/2657invalid,D33–51,lower0,best ties/higher,minvalidR2
  `.15732743213647993` at col7v[2,1,2]D45,Rphi.4775031233409768,RJ
  .09930941155853978;double sample100→5valid,minR2.31245662561424825,D35–43,
  bestRphi.4750233694163899;triple20→0valid. Exhaustive shears432→186valid
  (43.06%)/246invalid,D33–51,best tiesbase at multipleD41;next D37
  dst2/src0/c2 Rphi.4382297290581134,R2.2473028285485699;minshearR2
  `.18658552506194614` atD51dst7/src1/c6,Rphi.5009493964236327,RJ
  .11613911643196984. No lower/no≤0.**
- **w4 independent deep search (real docs):** baseline D41,rank3,hitbad0,Rphi
  `.4270261299565197`,R2 `.24943751747963439`,RJ `.19909195389279888`,Rfull
  −.026879713024961838,E2.8567641329192766,target1.6822415713573504,Cfull
  .1910229199622811. **evalcounts order48,gauge12,single_edits65,sa3415=
  3540 full evals;sa_attempts10000,sa_accepted3415;wall18.144s;best baseline
  identity;genuine_below_baseline false,delta+1.3322676e−15 roundoff,Rphi_le0
  false,partialfalse;no lower.**
- **w1 random-gauge structural SA+order (real docs):** seed MITM4+5 NEW n9
  D41,rank3,Z2.41597735261586,Rphi `.4270261299565197`,R2.24943751747963439,
  RJ.19909195389279888. **Order:36 swaps bestRphi.4270261299565179 vsbase
  .4270261299565197 tie rounding;hillclimb iter0;3000 random full perms best
  .42702612995651834 baseline tie;3000 SA iters no improvements;secondary
  bestR2 `.030409570809672548` at order[0,6,2,3,4,5,1,7,8],bestRJ
  `.0182442648989507` at[0,6,2,3,8,5,1,7,4],bothRphi.49425248311383707>
  baseline tradeoff;distinct5463.** **Structural 3 workers all complete60
  chains×500 steps:main proposals30060,rank_reject17844,rank3=12216,hit_reject0,
  hit_pass12216,D rebuilds12216,stats12216,21.47s; b30060,17941,12119,12119,
  12119,12119,21.21s; c30060,17958,12102,12102,12102,12102,21.44s. Totals
  proposals90180,rank_reject53743,rank3/hitpass/Drebuilds/stats36437;best
  baseline D41;histories empty;no lower/no≤0.**
- **Propagation n30:** n30=n21(D7721)⊕n9 M+C with NEW n9 Rphi
  `.9468978101681191+.42702612995651834=1.3739239401246374` — already NEW n30
  additive record beating previous B²=n15²1.3749699121019736 by
  .0010459719773362;rank10,D7721×41=316,561,Z=7.832192218161073×
  2.4159773526158603,R2/RJ/Rfull additive,Ea/target add,Cfull product. **Any
  further n9 lowering Δ>0 lowers this M+C record byΔ exactly;no threshold
  needed to beat B² anymore. Other current records n33M+A,n36M+B,n39M+N,n42M²,
  n45M²+L,n48M²+F,n24M+L do not contain Cnew. No lower n9⇒new n9 and new n30
  records hold.**
- **w5 semi-audit final pass:true,audit_complete:true:** baseline NEW n9
  full-D verified D41,rank3,Z2.4159773526158603,Rphi.4270261299565179/lead
  .95651834,R2.2494375174796326;identity adjacent-local optimum;w2 exact all9!
  order DP identity optimum+structural no genuine lower;w3 real docs
  exhaustive no lower;w4 complete3540 evals no lower;w1 final real docs
  structural complete totals90180 proposals/36437 rank3 candidates best
  baseline,order swaps/random/SA no improvement. No Rphi<.42702612995651834/no
  Rphi≤0;no further n30 propagation;all w1–w5 real docs/outputs present.
  Semi-audit caveat:no full independent deep recompute beyond w2 exact order/
  structural named classes;no global proof.
- Open: NEW n9C1 D41 Rphi `.42702612995651834` holds;no lower/no Rphi≤0;new n30
  M+C `1.3739239401246374` holds;w1 structural complete totals90180/36437 no
  lower;w2 exact global order optimum identity+structural named classes no
  lower;w3 exhaustive replacements/shears no lower;w4 3540 full evals no lower;
  arbitrary deep structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
