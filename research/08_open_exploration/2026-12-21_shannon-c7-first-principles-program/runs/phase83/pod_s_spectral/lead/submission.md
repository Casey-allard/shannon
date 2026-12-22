# Pod S lead submission — Phase 83 (timeline solve-phase83)

- Same five workers under runs/phase83/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n27=n21(D7721)⊕n6best `.1.2437452145094772` and NO Rphi≤0 found in
  Phase83; baseline D84931 holds among completed/partial work; still above n9
  `.429682791149`.** All workers partial except w3 completed probes; w5
  pass:true,audit_complete:true with partial caveats.
- **Baseline/K27:** Phase79 w1 n27_new K_rows;rank9,D84931,Z14.101930717569086,
  hitting theorem nonzero40,353,606 bad0; Rphi range1.2437452145094772(w5 full
  .509409;p36 .5094783;w1 safe .5072143;w2 .5138996;w4 .507718),R2
  .7755337971460774(w5 .1460818;w1 .1430407;w2 .1436118;w4 .1436109),RJ
  .5620598867441311(w5 .7437261;w1 .7412063;w2 .7410491;w4 .7410482),Rfull
  −.42000420806011984,Ea9.265642064456992,target5.456190130131173,Cfull
  .006498486846214761. Full MITM/direct D rebuild;no D-slicing.
- **w1 frozen partial random-gauge SA:** seed MITM13+14 D84931,Z
  14.101930717569086,Rphi safe1.2437452145072143(p36 .5094783),R2
  .7755337971430407,RJ.5620598867412063; exact bitmask full hitting all7^9=
  40,353,607 tuples good40,353,606,bad_all1,bad_nonzero0 (prototype validated
  rank4/n6/n21/n24). **Total4 proposals(main3,b1),2 hit-reject,2 hitting-valid
  structural candidates with D changed both higher: main ch0 step2 D86735,Rphi
  1.3085107221326338,R2.7844403088804555,RJ.5675050207540009; b ch0 step0
  D107291,Rphi1.290169643569202,R2.8403574895950507,RJ.5714344207019186.**
  main counters proposals3,rank9=3,screenpass3,fullchecks3,hit_reject2,
  hit_pass1,D rebuilds1,stats1,sec10.94,chain0 step2,11.79s,completefalse; b
  proposals1,rank9=1,screenpass1,fullchecks1,hit_reject0,hit_pass1,D rebuilds1,
  stats1,sec9.96,chain0 step0,10.0s,completefalse. Best baseline;no lower/no
  Rphi≤0;docs present.
- **w2 stochastic partial column-replacement ILS:** baseline full MITM D84931,
  rank9,Z14.101930717569086,fullhit40,353,606 bad0 True7.3s,Rphi
  1.2437452145138996,R2.7755337971436118,RJ.5620598867410491. **ILS100.6s:
  generated14(block_three6,col_random3,col_shear1,n6_block_random1,coupled2,
  col_sparse1),rank9_pass14,screenpass11,screen_rejected3,fullhit_pass1,
  fullhit_rejected10,fully_evaluated1; only col_random passed1. Best col_random
  j=25,D108283,Rphi1.6257388614337982,R2 1.1119971726775173,RJ
  .8236302343399862>baseline;others rejected/worse.** Lower count0;no lower/
  no Rphi≤0;full K rows in02_archive_top.json;docs present;only1 nonbaseline
  fully verified.
- **w3 gauge theory/structural probes:** baseline pivots[0,1,2,3,4,7,11,21,24],
  free18,degrees162,rank9,sign stabilizer4/orbit33554432;MI(21|6)=0,MI(24|3)=1
  ln7,others positive;D84931,Z14.101930717569086,Ea9.265642064456992,target
  5.456190130131173,Cfull.00649848684621476;Rphi1.2437452145094783,R2
  .7755337971462559,RJ.562059886741948,Rfull−.42000420806011984,gap
  .468211417363222,per.046064637574,b* margin1.191346924111219>0,Iq
  26.923880834530397,ratio21.647424665789714;base full chunked hit40,353,606
  4.2s. RowGL1 full MITM+hitting D84931,Rphi1.2437452145094792,R2
  .7755337971462568,10.36s tie;sign1 D84931,Rphi1.2437452145094783,R2
  .7755337971462568,7.42s tie;perm2 Rphi1.932927282,1.6631302 higher;scalings
  4 0/4 pass;replace n6-block cols21–26(6)1pass/5fail valid col24 Rphi
  1.636879256539,R2 1.102760898416 worse;replace n21 cols0–20(6)0/6 pass;
  shears trials0–4(5 of intended8)3pass/2fail dst26/src12/c6 Rphi
  1.380584146915,R2.818723556854;dst14/src20/c3 Rphi1.560233257376,R2
  1.022313794581;dst14/src0/c1 Rphi1.471768470996,R2.904698815515;invalid
  dst7/src14/c5,dst9/src18/c5. All valid structural worseRphi;captured validR2
  all>base,noR2 lower. Stopped during shear5;D fields valid structural not
  captured;rowGL/sign D84931 confirmed;partialtrue;no lower/no Rphi≤0;docs
  present.
- **w4 partial independent gauge-only:** real JSON baseline full MITM13+14
  D84931,rank9,Rphi1.243745214507718,R2.7755337971436109,RJ.5620598867410482,
  Rfull−.42000420806011984,E9.265642064456992,target5.456190130131173,Cfull
  .00649848684621476; eval_order10(rowGL/order gauge),mutation_attempts0,
  accepted0,eval_mutations_accepted0,checkpoints[],partialtrue,wall30.84s;best
  baseline identity;no lower/no Rphi≤0. **Structural mutation stage did not
  execute before freeze;only partial gauge evidence,not structural SA
  coverage.** fallback docs from JSON.
- **w5 semi-audit final pass:true,audit_complete:true with partial caveats:**
  baseline full-D verified D84931,rank9,Z14.101930717569086,Rphi
  1.243745214509409,R2.7755337971460818,RJ.5620598867437261;w1 frozen partial2
  hitting-valid structural both worse D86735/D107291;w2 baseline fullhit7.3s+
  PASS1 col_random j25 Rphi1.62573886,D108283;w3 partial rowGL/sign ties,
  structural valid all worse;w4 partial gauge-only eval_order10 no mutations.
  No genuine Rphi<1.2437452145094772/no Rphi≤0. Semi-audit caveat:w1 partial4
  proposals;w2 stochastic14 generated/only1 fully evaluated;w3 partial shears;
  w4 gauge-only partial no mutations;no full independent deep-search recompute;
  no global proof.
- Open: current n27 D84931 baseline Rphi `.1.2437452145094772` holds among
  completed/partial work;no genuine lower/no Rphi≤0;still above n9
  `.429682791149`;w1 partial no lower;w2 stochastic only1 hitting-valid fully
  evaluated worse;w3 exact rowGL/sign ties,structural valid all higher;w4
  gauge-only partial no structural mutations;hitting filter strong;arbitrary
  deep random-gauge structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
