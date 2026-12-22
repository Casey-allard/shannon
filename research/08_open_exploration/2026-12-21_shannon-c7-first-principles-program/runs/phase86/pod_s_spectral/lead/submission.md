# Pod S lead submission — Phase 86 (timeline solve-phase86)

- Same five workers under runs/phase86/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n12 D153 `.5590882802896151` and NO Rphi≤0 found in Phase86; baseline
  holds among completed/partial searches; NO n33 propagation; still far above
  n9 `.429682791149`.** w5 semi-audit final pass:true,audit_complete:true; all
  w1–w5 real docs/outputs present.
- **Baseline K12:** Phase79 w4 factors.n12_current.K [[1,0,0,0,2,2,0,0,0,3,0,0],
  [0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]];
  rank4,D153,Z3.241831803464918,hitting2400bad0,nonproduct standalone;Rphi
  `.5590882802896151`(w2 base .2865407;w3 .2896155;w4 .2896218;w5 .2896164
  rounding),R2 `.3340663669789663`,RJ `.25179456745262874`,Rfull
  −.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull
  .10772813676838937. Rphi/R2 positive/no Rphi≤0.
- **w2 exhaustive structural/order (real docs):** **4216 tried;918 fully
  evaluated;1.5s;D range121–183;lower_count0.** single_entry288 tried/288
  rank4/123 hitting,best[1,11,3]Rphi `.5590882802865402` vs baseline.2865407
  tie−5e−16 rounding;col_shear792/792/357 hitting best ties baseline within
  5e−16;col_replace_2combo_pm1 2640/2640/34;col_replace_unit48/48/4;
  col_scale60/60/12;orders swaps66,3×24 block72,random full12 100,SA150 all
  rank4/hitting,D153 invariant,no lower. BestR2 `.13442345045715998` at
  perm[0,1,9,3,4,5,6,7,8,2,10,11],Rphi.6248792615059315 tradeoff;bestRJ
  `.0748744101376424` at perm[0,9,2,3,4,5,6,7,8,1,10,11],Rphi
  .6500220815977924 tradeoff. Validated best tie D153,rank4,hitting2400bad0,
  Rphi.5590882802865402,R2.3340663669789752,RJ.25179456745264917. No Rphi≤0/
  no genuine lower;n33 propagation unchanged1.5059860904577516. Tried-vs-
  evaluated count resolved by w5.
- **w3 gauge theory/exhaustive probes (real docs):** pivots[0,1,2,3],free8,
  degrees32,rank4,hitting2400bad0,signstab2/orbit2048;MI all positive
  nonproduct(3:3,4:4,6:4,8:4,9:3 overln7);D153,Z3.241831803464918,Ea
  4.029036883450888,target2.3725491578988067,Cfull.10772813676838937;Rphi
  `.5590882802896155`,R2 `.33406636697896497`,RJ `.25179456745264783`,Rfull
  −.14440468029020348,gap `.22502191331065058`,per `.0465906900241346`,b*
  margin `.5387593617989981`>0,Iq12.018593493061891,ratio21.496772364529072.
  **RowGL8/8 valid D153 ties;sign4/4 ties;all66 single swaps no lower,many
  ties base;minR2 swap[2,9]:R2 `.13442345045714976` at Rphi.624879261513,RJ
  .083429303343,Rfull invariant tradeoff;random50 bestRphi.599069974911
  higher. Non± scalings10 0/10. Single replacements100:13valid/87invalid
  (13%),D127–193,bestRphi `.6038948188625723` col8,D127,R2.386312112756,RJ
  .303493713235 worse;minvalidR2.386312>base. Double50 0/50;3-column block20
  0/20. Shears100:50valid/50invalid(50%),D123–161;bestRphi ties base
  `.5590882802896155` at trial41 dst3/src10/c6,D153 and trial68 dst1/src11/c3,
  D153,R2/RJ equal base;remaining valid .571124+ higher;no lower Rphi/R2.**
  No lower/no≤0.
- **w4 independent deep search (complete, real docs):** baseline D153,rank4,
  hitbad0,Rphi `.5590882802896218`,R2 `.3340663669789743`,RJ
  `.2517945674526487`,Rfull−.14440468029020392,E4.029036883450888,target
  2.3725491578988067,Cfull.10772813676838938. **41 order candidates(11 adjacent
  +30 random swaps),10 rowGL4/signs/perm gauges,all288 single-entry edits→123
  accepted,4000 SA/ILS attempts→1452 accepted;1626 full-kernel D rebuilds total
  wall11.0s;identity baseline best;genuine_below_baseline false,delta+6.66e−15
  roundoff,Rphi_le0 false,partialfalse;no lower.**
- **w1 final real docs:** structural complete40 chains×350 steps;order partial.
  Seed full-kernel MITM6+6 D153,rank4,Z3.241831803464918;best D153,Rphi
  `.5590882802896218`,R2.3340663669789743,RJ.2517945674526487,identity.
  **All66 swaps min`.5590882802896213` vs baseline`.5590882802896218`
  tie−5e−16;hillclimb local optimum iter0;8000 random full12 perms best
  baseline;permutation SA checkpoint3000/8000 iters frozen,no improvements.
  Secondary swaps bestR2 `.13442345045715864` at order[0,1,9,3,4,5,6,7,8,2,
  10,11],Rphi.6248792615;bestRJ `.0748744101376424` at[0,9,2,3,4,5,6,7,8,1,
  10,11],Rphi.6500220816;both higher Rphi tradeoffs.** **Structural main
  proposals14040,rank_reject8293,rank4=5747,hit_reject0,hit_pass5747,D
  rebuilds5747,stats5747,19.79s; b proposals14040,rank_reject8255,rank4=5785,
  hit_reject0,hit_pass5785,D rebuilds5785,stats5785,20.05s. Totals proposals
  28080,rank_reject16548,rank4/hitpass/Drebuilds/stats11532;best baseline D153
  both;history empty/0 IMPROVED;archive top20 each.** No lower/no≤0. (Earlier
  wrap state totals22184/13062/9122 superseded by final complete chains.)
- **Propagation:** n33=n21(D7721)⊕n12 current additive Rphi
  `1.5059860904577356`(task1.5059860904577516/7344 rounding),rank11,D
  1,181,313,Z=7.832192218161073×3.241831803464918,additive R2/RJ/Rfull,Ea/
  target add,Cfull product. Any new R12=R−Δ Δ>0 lowers n33 Rphi byΔ exactly:
  new n331.5059860904577356−Δ,newD=7721×Dnew,Z/target/Ea/Cfull product,rank11;
  no threshold barrier;A current partner. Other records n42 M²,n45 M²+L,n48
  M²+F,n39 M+N,n24 M+L,n36 M+B,n30 B² don't contain A. **No lower⇒no
  propagation;n33 unchanged1.5059860904577516.**
- **w5 semi-audit final pass:true,audit_complete:true:** baseline full-D
  verified D153,rank4,Z3.241831803464918,Rphi.5590882802896164,R2
  .3340663669789663,RJ.2517945674526225,Rfull−.14440468029020392;w2 exhaustive
  no lower,4216 tried vs918 evaluated resolved;w3 exhaustive no lower;w4 1626
  full evals no lower;w1 final real docs complete40×350 totals28080 proposals/
  11532 rank4 candidates best baseline,completefalse. No genuine Rphi<
  .5590882802896151/no Rphi≤0;no propagation;all w1–w5 real docs/outputs
  present. Semi-audit caveat:w1 structural complete but order SA partial3000/
  8000;no full independent deep search recompute;no global proof.
- Open: CURRENT n12 D153 Rphi `.5590882802896151` holds among completed/
  partial work;no genuine lower/no Rphi≤0;still far above n9 `.429682791149`;
  w1 structural complete no lower,order SA partial;w2 exhaustive4216tried/
  918eval no lower,secondary R2/RJ tradeoffs;w3 exhaustive shears/replacements
  no lower;w4 1626 full evals no lower;arbitrary deep structural SA/ILS not
  exhausted;global min not proven;no all-n proof;Rphi positivity proof absent;
  float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.
