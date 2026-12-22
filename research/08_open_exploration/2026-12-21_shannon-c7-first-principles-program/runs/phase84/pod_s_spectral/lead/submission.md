# Pod S lead submission — Phase 84 (timeline solve-phase84)

- Same five workers under runs/phase84/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n18new D2069 `.8201487036600299` and NO Rphi≤0 found in Phase84
  partial work; baseline holds among completed/partial searches; no additive
  propagation; still far above n9 `.429682791149`.** w5 semi-audit final
  pass:true,audit_complete:true with partial caveats.
- **Baseline K18:** Phase79 w2 factors.n18new.K_rows;rank6,D2069,Z
  5.83694656835274/741,hitting all117648bad0,nonproduct standalone;Rphi
  `.8201487036600299`(w2 Phase79 .6631887;w4 .66003;p36 rounding),R2
  `.5210083565049737`(w2 .5050319),RJ `.3715502260715797`(w2 .07157306),Rfull
  −.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull
  .03408358381113028. Rphi/R2 positive/no Rphi≤0.
- **w1 frozen partial random-gauge SA+order (real docs):** seed MITM9+9 D2069,
  rank6,Z5.836946568352741,full hit117648bad0. Order checkpoint1140 distinct
  18-coordinate perms(first lexicographic,includes all720 last6),fails0,all
  full hitting+D/stats;best Rphi/R2/RJ baseline `.8201487036600725`,D2069,Z
  5.836946568352741,R2 `.5210083565050341`,RJ `.37155022607158417`,identity.
  **Structural/gauge SA main chain17 step64 proposals1783,rank_reject968,rank6/
  hitpass815,D rebuilds815,stats815,62.13s; b chain17 step4 proposals1723,
  rank_reject902,rank6/hitpass821,D rebuilds821,stats821,61.78s. Totals
  proposals3506,rank_reject1870,rank6/hitpass/D rebuilds/stats1636; best
  baseline D2069; completefalse;0 IMPROVED;archive top20 each;partial chains.**
  Every rank6 proposal full hitting117648+full MITM9+9 D rebuild;D allowed to
  change,best stayed D2069;no D slicing;moves single/two-entry edits,column
  shears/replacements/swaps,random rowGL,sign flips,crossover/row replacement,
  block replacement,coupled edits. No lower/no Rphi≤0;order sample only1140 of
  18!,not global;docs present.
- **w2 complete order optimization (real docs):** baseline full MITM D2069,
  rank6,Z5.836946568352741,Rphi.8201487036631887,R2.5210083565050319,RJ
  .37155022607157306,Rfull−.3661345472349442,Ea6.3598434241945165,target
  3.745073971007466,Cfull.03408358381113028. **6!=720 permutes only six-coordinate
  slice,not all18. Exhaustive all720 last6[12..17]: identity best Rphi/R2/RJ.
  Exhaustive all720 first6[0..5]: identity best Rphi;bestR2 `.5155842533348691`
  at perm[1,2,4,5,0,3,6..17],Rphi.8751201914941849 tradeoff;bestRJ
  `.3653217026745912` at perm[2,4,1,0,3,5,6..17],Rphi.8783696508008152
  tradeoff. Search153 swaps+100 random full18+150 SA moves(59 insertions,
  40 reversals)+blocks,unique1806 evals,26.5s;bestRphi identity baseline.
  BestR2 `.23515981790812468`/bestRJ `.13951903089899753` at swap4↔10 perm
  [0,1,2,3,10,5,6,7,8,9,4,11..17],Rphi.8976420007754093 tradeoff not record.**
  Validated D2069,rank6,hit117648bad0;Rfull/Ea/target/Cfull unchanged;no
  lower/no≤0;no propagation;n39 remains1.7670465138314233.
- **w3 complete gauge theory/structural probes (real docs):** pivots
  [0,1,2,3,5,9],free12,degrees72,rank6,hit117648bad0,signstab2/orbit131072;MI
  all positive:MI(9|9)=5ln7;k3(3,6)3ln7,k6(5,6)5ln7,k12(6,6)6ln7,k15(6,3)3ln7
  ⇒ nonproduct standalone,no direct-sum factor. D2069,Z5.836946568352741,Ea
  6.359843424194515,target3.7450739710074648,Cfull.03408358381113028;Rphi
  .8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull
  −.3661345472349429,gap.2991403471550562,per.045563816870,b*margin
  .767503866191205>0,Iq17.84164000543358,ratio21.754152540646263. **RowGL4/4
  valid D2069 tie;sign2/2 valid D2069 tie;all153 single swaps no lower,ties
  swaps[9,10]/[9,11]/[9,12],identity local optimum;minR2 swap[4,10] .235159817908
  at Rphi.897642000774 tradeoff;random30 full perms min.938558626473 higher;
  non± scalings6 0/6;single-column replacements30 1valid/29invalid col15D2339
  Rphi.951590472563,R2.626449108095 worse;double replacements15 0/15;shears30
  12valid/18invalid,D2069–2261,bestRphi.878482428505 dst13/src16/c4D2139,R2
  .583129273059 worse;min shearR2 .491740487279 at dst9/src13/c2D2069,Rphi
  .909625>base,RJ.352226<base tradeoff. No lower/no≤0.**
- **w4 partial order/gauge (real JSON,README refreshed):** partial true,
  order_evals5400,wall120.30s,checkpoint order evals5400 wall120.2995 best
  .8201487036600725;best baseline identity Rphi.8201487036600725,D2069,R2
  .5210083565050341. **No structural mutation results/counters/accepted
  structural candidates saved;partial order/gauge evidence only.**
- **Additive propagation thresholds:** current records use n18 only in
  n39=n21⊕n18 ⇒ **n39 improves by any Δ>0 if R18new<.8201487036600299**
  (current1.7670465138314233). Other current records don't use n18(n33 n12,
  n36 n15,n45 line,n48 n6);conditional if only n18 varies:n33 Δ>.001647569253
  (N≤.818501134406749 vs1.5059860904577356);n36 Δ>.002957320550 per N
  (N≤.817191383109553 vs1.634382766219106);n45 Δ>.017607634880
  (N≤.802541068780412 vs2.0462862832898887);n48 Δ>.004475591084
  (N≤.815673112575623 vs2.190643024677596). **No lower⇒no propagation;all
  records unchanged.**
- **w5 semi-audit final pass:true,audit_complete:true partial caveats:**
  baseline full-D verified D2069,rank6,Z5.83694656835274,Rphi.8201487036600312/
  lead.6600299,R2.5210083565049715,RJ.3715502260713084,Rfull
  −.3661345472349442;w2 complete real docs no lower;w3 complete probes no
  lower;w1 final real docs totals3506 proposals/1636 rank6 candidates/
  checkpoint1140 distinct perms best baseline;w4 partial order5400 best
  baseline,no saved structural results. No genuine Rphi<.8201487036600299/no
  Rphi≤0;all outputs/docs present. Semi-audit caveat:w1 partial;w2 not full18!;
  w3 probes sampled;w4 partial order-only no saved structural;no full
  independent deep search recompute;no global proof.
- Open: CURRENT n18new D2069 Rphi `.8201487036600299` holds among completed/
  partial work;no genuine lower/no Rphi≤0;still far above n9 `.429682791149`;
  w1 partial no lower;w2 exhaustive two6-block720+1806 evals identity best;w3
  all valid probes worse/trades;w4 partial order5400 best baseline,structural
  not saved;arbitrary deep structural SA/ILS not exhausted;global min not
  proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/
  interval cert;no finite-only Θ;corridor unchanged.
