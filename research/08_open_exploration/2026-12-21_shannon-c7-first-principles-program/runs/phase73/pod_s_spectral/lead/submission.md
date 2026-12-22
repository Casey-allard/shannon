# Pod S lead submission — Phase 73 (timeline solve-phase73)

- Same five workers under runs/phase73/pod_s_spectral/.
- **NEW n21 ORDER Rphi RECORD `.967705039632162` (w5 independent
  `.9677050396321647`) via w1 order hillclimb permutation
  `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` on D7317 K21,
  K_ordered=Kbase[:,perm] identity order. rank7,hitting all823542 nonzero bad0,
  D7317,Z7.832192218161072; Rphi .967705039632162,R2 .6110491316828526,RJ
  .4487898937190815,Rfull−.41908259929044966,Ea7.405797397545263,target
  4.360997153261569,Cfull.01941101570975693.** Ordered K21 rows in root
  (w1 outputs/02_order_record.json,02_validate_order_record.json). **Beats base
  D7317 identity `.9694505041325705` by `.0017454645004085`; beats intermediate
  swap[4,5] `.9689125033622359` by `.001207463730`; beats old D6207
  `.9726393666136804` by `.0049343269815184`. Still above n9 `.429682791149`;
  Rphi positive/no Rphi≤0.** All D counts full-kernel MITM split10+11/11+10,no
  D-slicing artifact.
- w1 order hillclimb3 iterations×210 swaps34.27s+validation7.4s; permutation
  from swaps(4,5),(1,2),(2,3); full MITM split10+11/11+10 both D7317;full
  hitting823542bad0; no SA chains launched urgent window; docs present.
- Base D7317 structure w3: identity K21 rows,pivots[0,1,2,3,4,8,12],free14/RREF
  98,MI(9|12)=6ln7,hitting823542bad0,D7317,Z7.832192218161074,Rphi
  .9694505041325705,R2 .6109684990837678,Rfull−.41908259929044833;gap
  .358482005049,per-symbol.046164309721,b*margin.898367659032,Iq20.823502485920,
  ratio21.479696381768,sign stabilizer2/orbit1048576;EC/Elog/Ephi/h;local60
  random single-entry edits:34valid,3sym-equal,31worseRphi none lower;best
  distinct .989402568063,min localR2 .455638307423 atRphi1.041478337;all210
  swap scan found swap45 .9689125033620023 intermediate;minR2 swap[6,10]
  .403821165220 atRphi1.016854954317;random10 minRphi1.179856813;Rphi≥R2;no
  Rphi≤0;below n9 needs≈.5398(55.7%) cut;no all-n;docs present.
- w2 full MITM: baseline .9694505041316699 rounding;sign invariant. Order329
  unique evals30.6s best perm[0,1,2,3,5,4,...] Rphi .9689125033626755,R2
  .6110452716250192,RJ.44878238980318397,Rfull−.41908259929045055,Ea
  7.405797397545265,target4.36099715326157,Cfull.019411015709756934,D7317,
  rank7,hitting823542bad0 — intermediate record superseded by w1 hillclimb.
  BestR2 order .3941273561908787 perm[1,0,2,3,5,4,10,7,8,17,13,9,11,18,20,14,
  19,16,6,15,12],Rphi1.0230362601436997. Single edits24 rank7,9 hitting,best
  Rphi1.0370007698231234 worse;row replacements10,1 hitting,bestRphi
  1.291472456452488 worse;no two-entry/shears;docs present.
- w4 full MITM: evolution seeds D7317,D6207,D6193,D6273,2 perms;210 attempts,
  105 valid,101 unique,57.0s;best baseline .9694505041328032 rounding,no
  mutation lower;validated swap45 .9689125033622359,R2 .6110452716249499;
  adjacent swap perm[0,2,1,3,5,4,6..] gives .9689124896512205,R2
  .6110453101466353,RJ.44878233809422774,Rfull−.41908259929044966,D7317,rank7,
  hittingbad0;lower than swap45 but above w1 final .967705039632162;external
  w1 final not revalidated by w4;no Rphi≤0;docs present.
- w5 full-kernel final **pass:true,audit_complete:true**: baseD7317 verified;
  swap45 `.9689125033620156` intermediate;w1 best_order full-kernel verified
  .9677050396321647(w1 .967705039632162 diff2.7e−15),R2 .6110491316828455,RJ
  .4487898937186836,Rfull−.41908259929045055,Ea7.405797397545264,target
  4.36099715326157,Cfull.019411015709756934,D7317,Z7.8321922181610715,rank7,
  hitting823542bad0;beats base/swap45;still positive,>n9,no Rphi≤0;semi-audit
  only provenance order report-level.
- Open: NEW n21 .967705039632162(w5 .9677050396321647),D7317; beats base
  .9694505041325705 by .0017454645004085,oldD6207 by .0049343269815184;still
  >n9 .429682791149;Rphi positive/no Rphi≤0;order hillclimb local not
  exhaustive21!;w4 evolution210 attempts no lower;w2 edits samples;w3 local60
  none lower;global min not proven;no all-n proof;Rphi positivity proof absent;
  float64 only;no exact/interval cert;no finite-only Θ claim;corridor unchanged.
