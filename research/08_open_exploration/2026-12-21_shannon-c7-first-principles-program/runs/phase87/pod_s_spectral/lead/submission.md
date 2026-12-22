# Pod S lead submission — Phase 87 (timeline solve-phase87)

- Same five workers under runs/phase87/pod_s_spectral/. **NO genuine Rphi below
  CURRENT n9C1 D41 `.429682791149131` and NO Rphi≤0 found in Phase87; baseline
  holds; NO n30 propagation.** w5 semi-audit final pass:true,audit_complete:
  true with w1 docs docs present.
- **Baseline K9:** Phase79 w4 `factors.n9_C1.K` [[6,4,4,4,2,1,3,6,0],
  [6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]];rank3,D41,Z2.4159773526158603,
  hitting342bad0,nonproduct standalone;Rphi `.429682791149131`(w2 exact-DP
  base .13892316;w3 .1303;w4 .1292;w1 safe .1288;w5 .131 rounding),R2
  `.26145148765148174`,RJ `.20262957313767194`,Rfull−.047144442520557606,Ea
  2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208. Rphi/R2
  positive/no Rphi≤0.
- **w2 exhaustive order DP+structural probes (real docs):** exact order DP all
  9!=362880 orders(512 subsets,0.06s): minRphi `.42968279113892316` at identity
  [0,1,2,3,4,5,6,7,8] ⇒ **exact global order optimum**;minR2 order
  [0,3,1,5,2,4,6,7,8] R2.09251592367447481,Rphi.5105623785027917,RJ
  .061481852246131785;minRJ same order. Structural probes2422 tried/1013 fully
  evaluated0.8s,D range[33,43],lower_count0;single_entry162→47 hitting,
  col_shear432→184,col_replace_2combo_pm1 1008→22,unit27→3,scale45→9,all512
  signs all pass,order swaps36/random100/SA100 all pass. **BestRphi
  `.42968279113892294`(col_shear,D41) vs baseline `.42968279113892316`
  diff−2.2e−16 rounding tie,NOT genuine lower.** BestR2 `.11362032469354011`/
  RJ `.07918552876442697` at swap graph? order[0,1,5,3,4,2,6,7,8],Rphi
  `.4917514845191209` tradeoff. Validated tie D41,rank3,hitting342bad0,Rphi
  .42968279113892294,R2.26145148765148063,RJ.20262957313766905. No genuine
  lower/no Rphi≤0; no propagation; exact DP all9! orders; structural named
  classes not all3×9 matrices.
- **w3 gauge theory/exhaustive probes (real docs):** pivots[0,1,6],free
  [2,3,4,5,7,8],degrees18,rank3,hit342bad0,signstab2/orbit256;MI all positive
  k3,k4,k6 each2ln7 ⇒ nonproduct standalone;D41,Z2.4159773526158603,Ea
  2.901287858253707,target1.7084599282760005,Cfull.18988901942754208;Rphi
  `.4296827911491303`,R2 `.2614514876514813`,RJ `.20262957313766883`,Rfull
  −.04714444252055783,gap `.16823130349764903`,per `.0477425323499034`,b*
  margin `.41684095466321924`>0,Iq9.08489705994452,ratio21.143264862081523.
  **RowGL8/8 D41 ties;sign4/4 ties;all36 swaps no lower,best tie base
  swap[4,5],minR2 swap[2,5] `.11362032469354078` atRphi.491751484523404,RJ
  .079185528764,Rfull invariant;random50 bestRphi.442802655509 higher;non±
  scalings10 0/10;single replacements100:10valid/90invalid(10%),D33–43,best
  Rphi ties base at col2/6D41(R2/RJ equalbase);remaining valid.460135–.562579
  worse;minvalidR2 .187716042564 trial93 col7D33,Rphi.500883>base;double
  replacements50 1valid/49invalid cols[5,6]D49,Rphi.647898214295,R2
  .455076687906 worse;3-col consecutive block20 1valid/19invalid cols[6,7,8]
  D43,Rphi.579579097445,R2.332804617742 worse;shears100 53valid/47invalid
  (53%),D33–43,bestRphi ties base at dst3/src0/c1D41,dst5/src2/c3D41;manyD41
  ties.444992984439;min shearR2 .187716042564 dst8/src7/c4D33,Rphi.500883>
  base;next.237254733897 dst6/src2/c1D39,Rphi.504490. No shear lowerRphi;
  structural minR2<base only at higherRphi.**
- **w4 independent deep search (complete, real docs):** full-kernel MITM4+5 D
  rebuild+hitting342 per candidate;baseline D41,rank3,hitbad0,Rphi
  `.4296827911491292`,R2 `.26145148765147996`,RJ `.20262957313766905`,Rfull
  −.047144442520557384,E2.9012878582537067,target1.7084599282760002,Cfull
  .18988901942754205. **evalcounts order48,gauge12,single_edits47,sa3639 =
  3746 full evals;sa_attempts10000,sa_accepted3639;wall23.478s;best baseline
  identity;genuine_below_baseline false,delta−1.776e−15 roundoff,Rphi_le0
  false,partialfalse;no lower.**
- **w1 random-gauge structural SA+order shards (structural complete; order
  sample partial; states/outputs saved, real docs present):** seed MITM4+5 D41,
  rank3,Z2.4159773526158608,safeRphi `.4296827911491288`,R2
  .26145148765147996,RJ.20262957313767238. **Order shards0–3 each evaluated
  42000 distinct perms,no fails,total168000 of9!=362880;each best ties safe
  baseline `.4296827911491288`,D41.** **Structural both complete40 chains×350
  steps:main proposals14040,rank_reject8405,rank3=5635,hit_reject0,hit_pass
  5635,D rebuilds5635,stats5635,completeTrue,14.43s;b proposals14040,rank_reject
  8350,rank3=5690,hit_reject0,hit_pass5690,D rebuilds5690,stats5690,complete
  True,13.94s. Totals proposals28080,rank_reject16755,rank3/hitpass/Drebuilds/
  stats11325;best baseline D41 both;no lower/no Rphi≤0.** Order sample only
  168000/362880 (w2 exact DP separately proves identity exact optimum).
- **Propagation:** n30=n21(D7721)⊕n9 M+C current additive
  `.9468978101681191+.429682791149131=1.3765806013172502`;rank10,D=7721×Dnew,
  Z=7.832192218161073×Znew,additive R2/RJ/Rfull,Ea/target add,Cfull product.
  **Any Δ>0 lowers M+C byΔ;current n30 additive min B²=n15²
  `1.3749699121019736`;need Δ>.0016106892152766 to beat current min.** Other
  records n33M+A,n36M+B,n39M+N,n42M²,n45M²+L,n48M²+F,n24M+L don't contain C9.
  **No genuine lower⇒no propagation;n30 unchanged1.3749699121019736.**
- **w5 semi-audit final pass:true,audit_complete:true with w1 docs fallback
  caveat:** baseline full-D verified D41,rank3,Z2.4159773526158603,Rphi
  .429682791149131,R2.26145148765148174,RJ.20262957313767127,Rfull
  −.047144442520557384;w2 exact order DP all9! identity optimum+structural no
  genuine lower;w3 real docs exhaustive probes no lower;w4 complete3746 full
  evals no lower;w1 states structural complete40×350 totals28080 proposals/
  11325 rank3 candidates best baseline,order sample168000 perms,real docs present
  flagged. No genuine Rphi<.429682791149131/no Rphi≤0;no propagation.
  Semi-audit caveat:w1 order sample partial/real docs present;no full independent
  deep recompute;no global proof beyond order DP.
- Open: CURRENT n9C1 D41 Rphi `.429682791149131` holds;no genuine lower/no
  Rphi≤0;w1 structural complete no lower,order sample168000 perms best tie;w2
  exact global order optimum identity+structural exhaustive named classes no
  lower;w3 exhaustive replacements/shears no lower;w4 3746 full evals no lower;
  arbitrary deep structural SA/ILS not exhausted;global min not proven;no
  all-n proof;Rphi positivity proof absent;float64 only;no exact/interval
  cert;no finite-only Θ;corridor unchanged.
