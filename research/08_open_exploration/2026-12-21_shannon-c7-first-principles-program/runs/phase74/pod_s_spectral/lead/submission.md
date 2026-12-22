# Pod S lead submission — Phase 74 (timeline solve-phase74)

- Same five workers under runs/phase74/pod_s_spectral/.
- **NEW n21 D7633 RECORD Rphi `.9644766238689924` (w5 independent
  `.9644766238689968`), found w1 variant b deep SA/evolution chain0 step155,
  independently full-kernel verified w5. rank7,hitting all823542 nonzero bad0,
  D7633,Z7.832192218161072; Rphi `.9644766238689924` (log raw
  .9644766238692446),R2 `.6224871091423347` (w5 .6224871091423338),RJ
  `.4363896940487839` (w5 .4363896940484233),Rfull−.4941458586608447,Ea
  7.539488305285831,target4.439722729560324,Cfull.019340056435314577 (w5
  .019340056435314574).** K21 identity rows:
  [[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,
  0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,3,
  2,6,3,0,0,6,0,3,0,6,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,
  0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,
  0,0]]; w1 outputs/final_candidate_validation.json,final_candidate.json,
  01_n21_state_b_best.json,summary/README/submission; w5
  phase74_w1_latest_D7633_verification.json. w1 split10+11 and11+10 both
  D7633,D_match; full hitting823542bad0; validation2.47s. **Beats ordered D7317
  `.967705039632162` by `.0032284157631697`; beats old D6207 `.9726393666136804`
  by `.008162742744688`; supersedes w1 intermediate D7633 `.9650877001559088`.
  Still above n9 `.429682791149`; Rphi positive/no Rphi≤0.** Full-kernel MITM
  always;no D-slicing.
- w1 intermediate step80 `.9650877001559088`,R2 `.6225928984444957`,D7633 (w5
  verified `.9650877001556202`,R2 .6225928984440428,RJ .4362713956347797,Rfull
  −.49414349013438486,Ea7.539485984017254,target4.439721362652062,Cfull
  .019340037063971804) superseded by step155. Main/c no IMPROVED lines before
  freeze; all stopped/frozen partial chain0 only; exact proposals/valid counters
  not captured chain-end; best witness fully validated; partial not global proof;
  docs present.
- w2 order hillclimb full MITM on ordered baseline evaluator .9677050396350264
  rounding,R2 .6110491316832682,RJ .44878989372073175,D7317,rank7. Exhaustive210
  single swaps round0:211 unique evals20.9s,best swap equals current identity
  delta0⇒current order local optimum under ANY single swap. 30 random full21+
  100-swap annealing total339 unique evals33.4s no improvement. BestR2 order
  .4039017978199624 perm[0,1,2,3,4,5,10,7,8,9,6,11,12,13,14,15,16,17,18,19,20]
  swap[6,10],Rphi1.0151094898162771;bestRJ .27902571886277006 same perm. No
  edits/shears run;sign invariant prior;final validation crashed bool `.all()`
  typo after saved;values run.log/02_summary;w1 SA supersedes order-only record;
  docs present.
- w3 ordered D7317 probe (valid ordered record; superseded for records by w1
  D7633): canonical RREF pivots[0,1,2,3,5,8,12],free cols[4,6,7,9,10,11,13,14,
  15,16,17,18,19,20],RREF degrees98,MI(9|12)=6ln7,rank7,hitting823542bad0,D7317,
  Z7.832192218161074,Ea7.4057973975452605,target4.360997153261567,Cfull
  .01941101570975692,Rphi .9677050396321514,R2 .6110491316828552,RJ
  .4487898937206518,Rfull−.41908259929044744;gap .356655907949;b*margin
  .898358600091>0;Iq20.823502485920 ratio21.518439641314;sign stabilizer2/orbit
  1048576;EC/Elog/Ephi/h. Local60 single-entry free-col changes:28 valid,2
  symmetry-equal,26 worse none lower;best distinct .987459060098;min localR2
  .455744042588 atRphi1.040157856378765. All210 single swaps none lower;best
  swap[10,11] tied identical Rphi;minR2 swap[6,10] .403901797820 atRphi
  1.015109489816;random10 minRphi1.276419273473. vs base identity .9694505041325705:
  ordered lowersRphi .0017454645004085,raisesR2 .0000806325990874,shrinksgap
  .0018260970995051,target/Ea/Rfull/D invariant. Rphi≥R2 strict;no Rphi≤0;below
  n9 needs≈.538022248483(55.6%) cut;no theorem/no evidence;no all-n;docs present.
- w4 independent full-MITM: ordered baseline validated D7317,rank7,hittingbad0,
  Rphi .9677050396323876,R2 .6110491316831999 rounding. All20 adjacent swaps none
  lower;30 random-swap hillclimb steps none lower(identity best);30 hitting-
  filtered subspace mutation attempts(single/two-entry,row replacement,
  crossover;3 valid hitting) none lower;total~54 full MITM evals wall41.6s;best
  identity ordered baseline;partial coverage;no Rphi≤0;docs present.
- w5 full-kernel audit final **pass:true,audit_complete:true**: ordered D7317
  verified;latest w1 D7633 K rows independently verified rank7,hitting823542bad0,
  D7633,Z7.832192218161072,Rphi .9644766238689968(w1 .9644766238689924 diff
  4.4e−15),R2 .6224871091423338,RJ .4363896940484233,Rfull
  −.4941458586608447,Ea7.539488305285831,target4.439722729560324,Cfull
  .019340056435314574;beats ordered baseline by .003228415763165;Rphi positive/
  no≤0;still>n9. Earlier .9650877001559088 verified intermediate superseded;w4
  no lower;w2 order local optimum;w3 ordered probe valid;w1 docs saved;semi-audit
  only provenance report-level.
- Open: NEW n21 D7633 `.9644766238689924`(w5 `.9644766238689968`),rank7,
  hitting823542bad0,Z7.832192218161072;beats ordered D7317 `.967705039632162` by
  .0032284157631697,oldD6207 by .008162742744688;intermediate
  .9650877001559088 superseded;still>n9 .429682791149;Rphi positive/no Rphi≤0;
  w1 b chain partial SA/evolution step155,main/c no improving;w2 exhaustive
  single-swap order local optimum;w4 54 evals partial no lower;w3 ordered local
  probe;global min not proven;no all-n proof;Rphi positivity proof absent;
  float64 only;no exact/interval cert;no finite-only Θ claim;corridor unchanged.
