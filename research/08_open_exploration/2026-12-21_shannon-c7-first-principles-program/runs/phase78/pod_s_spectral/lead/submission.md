# Pod S lead submission — Phase 78 (timeline solve-phase78)

- Same five workers under runs/phase78/pod_s_spectral/.
- **NO genuine Rphi below CURRENT n21 D7721 `.9468978101681209` and NO Rphi≤0
  found in Phase78; Rphi record holds; no Rphi counterexample; still above n9
  `.429682791149`.** Current D7721 K21 validation_final rows,pivots[0,1,2,3,4,
  7,11]: [[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,
  0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,
  0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],
  [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,
  0,5,3,0,0,0]]; rank7,hitting823542bad0,D7721,Z7.832192218161073; Rphi
  `.9468978101681191` (range .1681209–.1683643; w5 .1681396; w1 validation
  .1681351; w4 .1684291 rounding),R2 `.6035790071966929` (w5 .1966858; w1
  validation .1966884; w4 .1971512),RJ `.4161688672918826` (w5 .2903434; w1
  validation .2899029; w2 .29194835),Rfull−.46817531913866617,Ea
  7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726. Rphi
  positive,R2 positive,no Rphi≤0. Full-kernel MITM split10+11/11+10 and full
  hitting823542 every eval;no D-slicing. (`cand_D7721.json` differs slightly;
  validation_final is current.)
- **w2 alternate order verified independently w5:** perm `[0,1,2,3,4,5,6,7,8,
  11,10,9,12,13,14,15,16,17,18,19,20]` (block9↔11 reversal),K=Kbase[:,perm],
  full rows w2 outputs/02_order_record.json. rank7,D7721,Z7.832192218161073,
  hitting all823542bad0 by column-perm invariance. **Rphi `.9468978101681342`
  vs baseline `.9468978101681396`, diff−5.4e−15 ⇒ ROUNDING TIE, NOT genuine
  Rphi lower; R2 `.6032225582098052` vs baseline `.6035790071966858`, lower
  by `.0003564489869` ⇒ GENUINE secondary R2 improvement; RJ
  `.4177572119245161` vs baseline `.4161688672903434` worse/higher by
  .0015883; Rfull−.4681753191386657,Ea7.495250506851113,target
  4.413672744300896,Cfull.019341592981391733 invariant.** Rphi positive/no
  Rphi≤0. **Not an Rphi record; secondary R2 improvement only,RJ tradeoff
  worse.** w2 internal full MITM candidate Rphi .9468978101681964 vs record
  .1681191 diff+7.7e−14 pure rounding;R2 .603222558210156 vs baseline
  .6035790071970384 lower .000356448987. w2 order: block reversal found
  round0(211 unique evals10.1s),round1 no further(total unique420,18.5s),50
  random full21 perms+120 anneal585 unique29.8s no Rphi improvement;bestR2
  order .3445814008316779 and bestRJ .19162904081852794 at perm[0,1,2,3,4,12,
  6,7,8,9,10,11,5,13,14,15,16,17,18,19,20] swap5↔12,Rphi1.0415791604013327
  tradeoff;docs present.
- **w2 edits:** baseline full MITM D7721,rank7,hitting823542bad0,Rphi
  .9468978101682346,R2.6035790071970384,RJ.41616886729194835,Rfull
  −.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull
  .019341592981391726. RREF pivots[0,1,2,3,4,7,11],free cols[5,6,8,9,10,12,13,
  14,15,16,17,18,19,20]. Single-entry edits347 tried347 rank7,152 hitting70.6s;
  best edit[0,18,3] D7721 Rphi.9468978101682337 tied baseline,R2 same; top5
  [0,20,2],[2,10,2],[2,20,5],[3,5,5] rounding;no lower. Remaining241 singles,
  two-entry/rows/GL/insertion/reversal/shears/twists not run;total101.1s;no
  Rphi≤0;docs present.
- **w1 D7721-seeded partial deep SA frozen:** main frozen before chain0
  checkpoint—no main state/counters. b chain0:289 proposals,156 valid,161
  unique,70.65s;c chain0:289 proposals,145 valid,152 unique,78.42s;partial
  total proposals578,valid301,sum unique313. All best raw .9468978101684291
  rounding baseline .9468978101681191,D7721;no IMPROVED. Validation source b
  03_validate_best_n21.json: order identity,rank7,hitting823542bad0,D MITM
  10+11=7721,11+10=7721,D_match true,Z7.832192218161073,Rphi
  .9468978101681351,R2.6035790071966884,RJ.4161688672899029,Rfull
  −.4681753191386666,Ea7.495250506851114,target4.4136727443008965,Cfull
  .01934159298139173. Local coordinate-order hillclimb all210 swaps identity
  local optimum. States complete=false partial frozen;main missing;not global
  proof;no lower/no Rphi≤0;docs present.
- **w3 structure/guidance:** canonical RREF pivots[0,1,2,3,4,7,11],free cols
  [5,6,8,9,10,12,13,14,15,16,17,18,19,20](14 free,RREF degrees98);rank7;rankA9
  =6,B12=7⇒MI(9|12)=6ln7;zero cols0;sign stabilizer2/orbit1048576;D7721,Z
  7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull
  .019341592981391726;Rphi.9468978101681191,R2.6035790071966929,RJ
  .4161688672918826,Rfull−.46817531913866617;gap.343318802971426;per-symbol
  .045090372865;b*margin.894781406594>0;Iq20.770826894880 ratio
  21.935658390838 new highest known(baseD7633 ratio21.6224). EC nondeg1–12,
  deterministic13–21(9),near-det7 .897975,11 .934245,12 .988899;Elog sum
  5.017251751498,Ephi sum5.360570554469,gap levels sum.343318802971;h list in
  root;negatives7,11–21,positives1–6,8–10. vs orderedD7633 .9594114929005713:
  Rphi−.012513682732,R2−.006258108906,RJ−.019010320972,Rfull
  +.025968170996,Ea−.044235477166,target−.026048618351,Cfull+.000001555917,
  D7721vs7633;Ephi sum current5.360570554469 vsD7633 5.399132855553
  (−.038562301084);target drops .026048618351 but Ephi drops more⇒Rphi lower;
  Elog sum5.017251751498 vs5.049558478755(−.032306727257)>target decrease⇒R2
  lower;gap current.343318802971 vs.349574376798(−.006255573827);new different
  nonproduct code not order-only;improves Rphi,R2,RJ,Rfull simultaneously while
  Ea/target lower. vs intermediateD7015 .9515559 lower.004658089832 not
  recomputed. Per-symbol.045090372865 new best factor beating N.045563816870,
  M.045686261567,B.045832330403,A.046590690024,C.047742532350,F.049474567390,
  L.050830220985. **Additive implications computed not rerun as records:**
  n24 M+L≈1.099388473122,D23163 beats M_base+L1.1131703946954552 by
  .013781921574;n27 M+F≈1.243745214510 beats current B+A1.246573236341 by
  .002828021832;n30 M+C1.376580601317 worse current B²1.374969912102 by
  +.001610689215;n42 M²1.893795620336. Local60 single-entry free-col changes:
  27/60 valid,33 invalid,D6395–8597;none lower;1 sym/equal trial1[2,20]2→5
  (D7721 same Rphi/R2);remaining26 worseRphi.961376732831–1.237675210834;
  best distinct trial38[4,16]6→4,D7561,Rphi.9613767328309137,R2
  .6227956927527067,Rfull−.5224407985441117;trial29[4,17]1→3,D7565,
  .9614162897462046,R2.622807494137195;trial37[2,16]0→5,D7661,.9651176852817054,
  R2.6249354556320981;trial25[2,16]0→2,D7721,.9705992217607449,R2
  .6200803895152687;trial6[2,18]0→5,D7811,1.017090461761291,R2
  .6443852685640099;trial36[4,14]0→3,D8125,1.0224960710460476,R2
  .6696101730091133;min localR2 equals base at equal trial1;among distinct valid
  minR2 .620080389515 at trial25;no single entry lowers R2 either. All210 swaps
  best[9,10] Rphi/R2 exactly equal current;no lower;current strict/tied local
  optimum,greedy stops step0;random10 minRphi1.196943464227. Rphi≥R2 strict;no
  Rphi≤0;below n9 needs.517215019019(~54.62%) cut;no theorem/no evidence/no
  all-n;docs present.
- **w4 independent full-MITM:** current validated D7721,rank7,hittingbad0,Rphi
  .9468978101684291 rounding,R2.6035790071971512. All20 adjacent swaps none
  lower;30 random-swap hillclimb steps none lower(identity best);120 hitting-
  filtered subspace mutation attempts(single/two-entry,row replacement,
  crossover):29 valid hitting full MITM none lower;total79 full MITM evals
  beyond seeds,wall34.3s;best identity current record. Extra seeds:orderedD7633
  .9594114929008253,baseD7633 .9606797317420623,D6207 .9726393666139064,D6193
  .984332360392516,D6273 .988771071438947,all higher/hitbad0. No Rphi≤0;docs
  present.
- **w5 semi-audit final pass:true,audit_complete:true:** current D7721 Rphi
  remains best;w2 alternate order independently verified Rphi rounding tie (not
  lower),R2 genuine secondary improvement lower .000356449,RJ worse/higher;
  Rphi positive/R2 positive/no Rphi≤0. w2 edits347 tried/152 hitting best tied
  baseline;w4 complete79 evals no lower;w3 complete local60 none lower;w1 final
  frozen b/c only b289/156/161/70.65s,c289/145/152/78.42s,main missing no
  state,partial total578 proposals/301 valid/sum unique313,validation baseline
  rounding,no lower;docs present. Semi-audit caveat: w2 candidate independently
  verified;w1/w3/w4 summaries;no full independent deep-search recompute;w1
  partial/main missing not global proof.
- Open: current n21 D7721 Rphi `.9468978101681209–.1683643` holds;no genuine
  lower/no Rphi≤0;still above n9 .429682791149;w2 alternate order is Rphi tie
  only,secondary R2 lower but RJ worse—not Rphi record;w1 partial b/c only/main
  missing no lower;w2 347 free-col single edits152 hitting best tied,remaining
  241/two-entry/rows/GL/insertion/reversal/shears not run;w3 local60 none lower;
  w4 79 evals partial no lower;global min not proven;no all-n proof;Rphi
  positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ
  claim;corridor unchanged.
