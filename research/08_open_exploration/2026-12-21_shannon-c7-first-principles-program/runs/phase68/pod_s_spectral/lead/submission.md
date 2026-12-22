# Pod S lead submission — Phase 68 (timeline solve-phase68) CORRECTED

- Same five workers under runs/phase68/pod_s_spectral/. **CORRECTED using FINAL
  Phase67 n15 D563 `.6874849560509868`; earlier D451 `.7000072712166161`
  outputs and D4961/D18491 products RETRACTED, not current.**
- Final n15 canonical ordered RREF K15 rows (pivots[0,1,2,5,9]): [[1,0,0,3,4,0,
  0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,
  0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]];
  rank5,hitting16806 bad0,D563,Z4.349988393135243,Rphi .6874849560509868
  (w4/w5 .6874849560509886;w2 .687484956042697 rounding),R2 .425035448063415,
  RJ .30796384157477,Rfull−.27497497505775,Ea5.228641366336081,target
  3.078951379573974,Cfull.0605687373390242;rankA9=4,rankB6=5,MI4ln7;b* margin
  .542727519317685;Iq14.909976934126897,ratio21.6877137497989.
- **NEW n21 RECORD = n15final(D563)⊕K6min: Rphi .9843323603923446,D6193,
  rank7,hitting all823542 nonzero bad0,Z7.832192218161072,R2
  .5969902380129781,RJ .4538548610244,Rfull−.22680386397920405,Ea
  6.99903292394196,target4.12146876540425,Cfull.020350192627265378. w4 direct
  .9843323603923722,w1 .9843323603923553,w2 .9843323603892946,w5
  .9843323603974852 rounding; additivity diff≤4.54e−13. Beats prior n21
  .9887710714387765 by .0044387110464.**
- **NEW n24 RECORD = n15final(D563)⊕n9C1: Rphi1.1171677472001178,D23083,
  rank8,hitting all5764800 nonzero bad0,Z10.509473441956604,R2
  .6864869357148963,RJ .5105934147135223,Rfull−.32211941757830775,Ea
  8.129929224589787,target4.787411307849974,Cfull.01150133814127166. w4 direct
  1.1171677472000816,w1 1.1171677472001136,w2 additive1.1171677471816202; w2
  n24 direct eval int64 overflow but direct-sum theorem;w1/w4 direct. Beats
  prior n24 1.1181765605792329 by .0010088133791. Earlier lead prediction
  1.129690063365747 was stale D451; corrected D563 prediction
  1.1171677472001178 matches direct.**
- Full K21 rows = final K15 5 rows padded6 zeros + K6min 2 rows padded15 zeros;
  K24 = final K15 rows padded9 zeros + n9C1 3 rows padded15 zeros; full rows in
  w4 outputs/02_final_D563_verify.json and w1
  outputs/02_final_n15D563_products.json.
- Corrected additive landscape: n18=n15final⊕L3 D1689,rank6,hitting117648 bad0,
  Rphi .8399756190046381–.0046421 (w3 .8399756190046378;w4 .8399756190046391;w1
  .8399756190046421;w2 .8399756189954268 rounding), current n18 record
  .8399756190046381 ordered; beats prior .852497195049 by .012522576. n21
  n15final⊕2L3 .992466281958>new n21; n27 n15final⊕n12new
  1.246573236341,D86139 improves prior 1.261034453193/n15newD451 1.259095552;
  n30 n15final²1.374969912102,D316969 improves prior 1.403892345807; n30
  n12new²⊕K6min1.415023964921 higher; all8 L3 lines equal
  .1524906629536505,D3,rank1. No further additive improvement; w2 DP n15..30
  new bests n21,n24,n27,n30.
- w3 final landscape: factor per-symbol B=n15final .0458323304 (best),A
  .046590690024,C .047742532350,F .049474567390,L .050830220985; new n21 per
  .0468729695,n24 .0465486561; b* margin .542727519; gap .262449508; Iq ratio
  21.687714; Rphi≥R2 strict;no Rphi≤0/all-n; docs updated D563.
- w5 final corrected pass:true,audit_complete:true: final n15 D563 independently
  verified MITM rank5,hitting16806 bad0,D563,Z4.349988393135243,Rphi
  .6874849560509886,R2 .42503544806341376,RJ .3079638415747703,Rfull
  −.2749749750577499; corrected n21/n24 new records verified via factor/additivity
  and w1/w4 direct; D451 outputs retracted/renamed stale. Semi-audit only; no
  huge direct enumeration beyond w1/w4 n21/n24; no finite-only Θ.
- Open: NEW n21 .9843323603923446,D6193 and NEW n24
  1.1171677472001178,D23083; n18 current .8399756190046381; all above n9
  .429682791149; global minimum not proven; w2 n24 direct int64 overflow but
  additive/direct-sum theorem,w1/w4 direct; no global proof; Rphi positivity/
  all-n proof absent; float64 only; no exact/interval cert; no finite-only Θ
  claim; corridor unchanged.
