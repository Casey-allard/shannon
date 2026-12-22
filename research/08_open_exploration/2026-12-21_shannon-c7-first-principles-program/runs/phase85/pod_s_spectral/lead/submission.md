# Pod S lead submission — Phase 85 (timeline solve-phase85)

- Same five workers under runs/phase85/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n15final D563 `.6874849560509868` and NO Rphi≤0 found in Phase85
  partial work; baseline holds among completed/partial searches; NO n30/n36
  propagation; still far above n9 `.429682791149`.** w5 semi-audit final
  pass:true,audit_complete:true with partial caveats; w1 partial/real docs present
  real docs present, upper text says docs present.
- **Baseline K15:** Phase79 w4 factors.n15_final.K/w2 factors.n15final.K_rows;
  rank5,D563,Z4.349988393135243/242,hitting16806bad0,nonproduct;Rphi
  `.6874849560509868`(w2 .042697;w3 .0509877;w4 .0509926;w5 .0509886
  rounding),R2 `.425035448063415`(w2 .4222;w4 .4222;w5 .41376;w3 .41553),RJ
  `.30796384157477`(w2 .7965;w4 .7916;w3 .7925),Rfull−.27497497505775,Ea
  5.228641366336081,target3.078951379573974,Cfull.0605687373390242. Rphi/R2
  positive/no Rphi≤0.
- **w1 frozen partial random-gauge structural SA+swaps/hillclimb:** seed
  MITM7+8 D563,rank5,Z4.349988393135242;state best D563,Rphi
  `.6874849560509926`,R2 `.4250354480634222`,RJ `.3079638415747916` (p36
  rounding). All105 swaps min Rphi .6874849560509921 vs baseline .6874849560509926 tie−5e−16;hillclimb local optimum iter0;3000 random full15 perms best .7010428834953149 higher;3000 perm SA iterations no lower. **Structural main:
  proposals10040,rank_reject5745,rank5=4295,hit_reject0,hit_pass4295,D
  rebuilds4295,stats4295,sec53.55s,seconds53.55,steps250; b:proposals10040,
  rank_reject5776,rank5=4264,hit_reject0,hit_pass4264,D rebuilds4264,stats4264,
  sec53.19s,seconds53.19,steps250. Totals proposals20080,rank_reject11521,
  rank5/hitpass/D rebuilds/stats8559; best baseline D563 both; completefalse;
  partial chains.** No lower/no Rphi≤0; docs real docs present from saved states/outputs.
- **w2 exhaustive order optimization (real docs):** baseline D563,rank5,Z
  4.349988393135243,Rphi `.687484956042697`,R2 `.4250354480634222`,RJ
  `.3079638415747965`. **5!=120 permutes only a five-coordinate slice,not
  all15. All120 perms each contiguous block[0..4],[5..9],[10..14]: identity
  best Rphi all three;block0 bestR2 `.3039139398105508` at[0,4,2,1,3,5..14],
  Rphi.743876447356;bestRJ `.2215746973337267` at[0,4,1,3,2,5..14],Rphi
  .743928174645. Search105 swaps+100 random full15+150 SA(51 insertions,
  50 reversals),unique676 evals1.3s;bestRphi identity;bestR2
  `.17694674916724873`/bestRJ `.09821118504815374` at swap3↔13 perm
  [0,1,2,13,4,5,6,7,8,9,10,11,12,3,14],Rphi.8142786866357441 tradeoff not
  record.** Validated D563,rank5,hit16806bad0;Rfull/Ea/target/Cfull unchanged;
  not full15!;no multi-entry edits/shears.
- **w3 gauge theory/structural probes (real docs):** pivots[0,1,2,5,9],free10
  [3,4,6,7,8,10,11,12,13,14],degrees50,rank5,hit16806bad0,signstab2/orbit16384;
  MI all positive nonproduct(3:3,5:3,6:4,9:4,12:3 overln7);D563,
  Z4.349988393135242,Ea5.228641366336081,target3.0789513795739736,Cfull
  .06056873733902423;Rphi `.6874849560509877`,R2 `.42503544806341553`,RJ
  `.3079638415747925`,Rfull−.27497497505775037,gap `.26244950798757216`,per
  `.045832330403399`,b*margin `.6572844169994583`>0,Iq14.909976934126897,
  ratio21.6877137497989. **RowGL6/6 D563 ties;sign3/3 ties;swaps105 best tie
  swap[7,8],minR2.17694674916724207 at swap[3,13],Rphi.814278686646,RJ
  .098211185048;random50 min.774911 higher;scalings8 0/8;single replacements
  60 1valid/59invalid col14 D633,Rphi.939585985975,R2.612773210237 worse;
  double replacements30 0/30;triple consecutive block replacements15 0/15;
  shears60 21valid/39invalid,D453–609,bestRphi.7060442572703081 dst14/src13/c4
  D551,R2.451387918826 worse;minR2shear.3812647869169621 at dst9/src7/c4 D533,
  Rphi.769279102941>base,RJ.270792797251 tradeoff. No lower/no≤0.**
- **w4 both complete (real docs):** baseline D563,rank5,hitbad0,Rphi
  `.6874849560509926`,R2 `.4250354480634222`,RJ `.3079638415747916`,Rfull
  −.27497497505775037,E5.228641366336081,target3.0789513795739736,Cfull
  .06056873733902422. **Run1:44 orders+10 gauges+260 structural attempts→92
  accepted hitting full MITM,146 total full evals,wall2.0s,no lower. Run2 deep
  completed partial:false:54 order/gauge evals+1600 SA mutation attempts→550
  accepted hitting full MITM,604 total full evals,wall12.8s,no lower;identity
  baseline best.** Both genuine_below_baseline false,delta+5.77e−15 roundoff,
  Rphi_le0 false;combined750 full evals;no lower/no≤0.
- **Additive propagation:** n30=n15² current additive1.3749699121019736 would
  improve by2Δ any Δ>0;n36=n21(D7721)⊕n15 current1.6343827662191055/106 would
  improve byΔ any Δ>0;additive ranks/D/Z/Cfull as specified;other current
  records n33 M+A,n39 M+N,n42 M²,n45 M²+L,n48 M²+F don't contain n15.
  **No lower⇒no propagation;n30 unchanged,n36 unchanged.**
- **w5 semi-audit final pass:true,audit_complete:true partial caveats:**
  baseline full-D verified D563,rank5,Z4.349988393135243,Rphi
  .6874849560509886,R2.42503544806341376,RJ.3079638415747703,Rfull
  −.2749749750577499;w2 complete no lower;w4 both complete750 full evals no
  lower;w3 real docs probes no lower;w1 real docs partial20080 proposals/
  8559 rank5 candidates best baseline,completefalse,docs present.
  No genuine Rphi<.6874849560509868/no Rphi≤0;no propagation. Semi-audit
  caveat:w1 partial real docs;w2 not full15!;w3 sampled;no full independent
  deep search recompute;no global proof.
- Open: CURRENT n15final D563 Rphi `.6874849560509868` holds among completed/
  partial work;no genuine lower/no Rphi≤0;still far above n9 `.429682791149`;
  w1 partial no lower;w2 exhaustive three five-block120+676 evals identity best;
  w3 all valid structural worse;w4 two complete runs750 full evals identity
  best;arbitrary deep structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
