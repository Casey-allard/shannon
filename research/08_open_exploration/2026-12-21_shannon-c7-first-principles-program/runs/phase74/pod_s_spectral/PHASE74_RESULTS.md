# Pod S — PHASE 74 RESULTS (timeline solve-phase74, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + `c7-s-w1..w5`). **Write scope only**
`runs/phase74/pod_s_spectral/`. **Status:** Phase-74 complete. **No corridor
movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954; no finite-only Θ.

**Task:** independent deep search from ordered n21 D7317 record `.967705039632`;
seek lower/counterexample. **Full-kernel MITM split10+11/11+10 and full hitting
check823542 used every Phase74 evaluation; no D-slicing/homogeneous shortcut.**

# HEADLINE: NEW n21 D7633 RECORD Rphi `.9644766238689924` (w5 independent
# `.9644766238689968`), found by w1 variant b deep SA/evolution chain0 step155
# and independently full-kernel verified w5. rank7,hitting all823542 nonzero
# bad0,D7633,Z7.832192218161072; Rphi `.9644766238689924`,R2
# `.6224871091423347`,RJ `.4363896940487839`,Rfull−.4941458586608447,
# Ea7.539488305285831,target4.439722729560324,Cfull.019340056435314577.
# Beats ordered D7317 record `.967705039632162` by `.0032284157631697`; beats
# old D6207 `.9726393666136804` by `.008162742744688`; supersedes w1
# intermediate D7633 `.9650877001559088`. Still above n9 `.429682791149`; Rphi
# positive/no Rphi≤0.

**NEW n21 K21 rows (order identity [0..20]; w1 outputs/final_candidate_validation.json,summary.json; w5 verification JSON):**
```
[[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,3,2,6,3,0,0,6,0,3,0,6,0,0],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,0,0]]
```
**rank mod7=7; hitting all823542 nonzero bad0; w1 full MITM split10+11 and11+10 both D7633,D_match; Z7.832192218161072. Rphi .9644766238689924 (log raw .9644766238692446; w5 .9644766238689968),R2 .6224871091423347 (w5 .6224871091423338),RJ .4363896940487839 (w5 .4363896940484233),Rfull−.4941458586608447,Ea7.539488305285831,target4.439722729560324,Cfull.019340056435314577 (w5 .019340056435314574).** EC=[.50941793158,.55917868483,.53311509814,.52622329592,.55914031876,.54591299299,.60808314520,.89931411326,.74077674678,.86721579142,.95568166719,1,.98443834779,.94597678861,1×7]. w1 validation seconds2.47; provenance variant b chain0 step155 IMPROVED; w5 independent full-kernel recompute rank7,hitting823542bad0,D7633,Z7.832192218161072,Rphi .9644766238689968,R2 .6224871091423338,RJ .4363896940484233,Rfull−.4941458586608447,Ea7.539488305285831,target4.439722729560324,Cfull.019340056435314574. **Improvement vs ordered record .967705039632162 = .0032284157631696786.** Rphi still positive, far above n9, no Rphi≤0. Docs present.

## w1 search/intermediate
Variant b chain0: at step80 intermediate IMPROVED Rphi `.9650877001559088`,R2 `.6225928984444957`,D7633,K rows in b log; w5 verified intermediate rank7,hitting823542bad0,D7633,Z7.832192218161072,Rphi `.9650877001556202`,R2 `.6225928984440428`,RJ `.4362713956347797`,Rfull−.49414349013438486,Ea7.539485984017254,target4.439721362652062,Cfull.019340037063971804 — superseded by step155 `.9644766238689924`. Main/c chains no improving candidate found before save; b best saved/validated; docs `final_candidate_validation.json`,summary/README/submission. Seed list current ordered record,D7317 base,D6207,D6193,D6273. New record D7633 (higher than D7317) with Rphi lower, R2 higher; Rfull more negative−.494146 (vs−.419083); Ea/target higher; still above n9 .429682791149; no all-n proof.

## w2 order hillclimb (full MITM; docs present)
Current ordered baseline evaluator Rphi `.9677050396350264` rounding,R2 .6110491316832682,RJ .44878989372073175,D7317,rank7. **Exhaustive210 single swaps steepest-swap hillclimb round0:211 unique evals20.9s; best swap equals current identity delta0⇒current order is local optimum under ANY single swap; no second step.** 30 random full21 perms+100-swap annealing total339 unique evals33.4s no improvement. BestR2 order `.4039017978199624` perm[0,1,2,3,4,5,10,7,8,9,6,11,12,13,14,15,16,17,18,19,20] swap[6,10],Rphi1.0151094898162771; bestRJ `.27902571886277006` same perm. No Rphi≤0. Local edits/shears not run; sign flips invariant prior; final validation crashed bool `.all()` typo after base/hillclimb saved, values in run.log/02_summary. w1 new SA supersedes order-only record.

## w3 ordered-record probe (valid for D7317 ordered; superseded for records by w1 D7633)
Ordered D7317 canonical RREF pivots[0,1,2,3,5,8,12],free cols[4,6,7,9,10,11,13,14,15,16,17,18,19,20] (14 free,RREF degrees98),MI(9|12)=6ln7,rank7,hitting823542bad0,D7317,Z7.832192218161074,Ea7.4057973975452605,target4.360997153261567,Cfull.01941101570975692;Rphi .9677050396321514,R2 .6110491316828552,RJ .4487898937206518,Rfull−.41908259929044744;gap .356655907949;b* margin .898358600091>0;Iq20.823502485920,ordered ratio21.518439641314;sign stabilizer2/orbit1048576;EC/Elog/Ephi/h computed. Local60 random single-entry free-col changes:28 valid,2 symmetry-equal,26 worseRphi none lower;best distinct .987459060098;min localR2 .455744042588 atRphi1.040157856378765. All210 single swaps from ordered: none lower;best swap[10,11] tied identical Rphi;minR2 swap[6,10] .403901797820 atRphi1.015109489816;random10 orders minRphi1.276419273473. vs base identity .9694505041325705: ordered lowersRphi .0017454645004085,raisesR2 .0000806325990874,shrinksgap .0018260970995051,target/Ea/Rfull/D invariant. Rphi≥R2 strict;no Rphi≤0;below n9 needs≈.538022248483(55.6%) cut;no theorem/no evidence;no all-n;docs present;w1 D7633 candidate pending at w3 wrap now validated/w5 verified and supersedes for records.

## w4 independent full-MITM order/mutation search
Ordered D7317 baseline validated D7317,rank7,hittingbad0,Rphi `.9677050396323876`,R2 `.6110491316831999` rounding. **All20 adjacent swaps none lower;30 random-swap hillclimb steps none lower (identity best);30 hitting-filtered subspace mutation attempts (single/two-entry,row replacement,crossover;3 valid hitting) evaluated full MITM none lower. Total~54 full MITM evaluations,wall41.6s;best remains identity ordered baseline.** Multi-seed deep evolution cut to order/mutation polish—partial coverage;no Rphi≤0/counterexample;docs present.

## Audit/status/open
w5 full-kernel final **pass:true,audit_complete:true**: ordered D7317 baseline verified; **latest w1 D7633 K rows independently verified full-kernel MITM: rank7,hitting823542bad0,D7633,Z7.832192218161072,Rphi .9644766238689968(w1 .9644766238689924 diff4.4e−15),R2 .6224871091423338,RJ .4363896940484233,Rfull−.4941458586608447,Ea7.539488305285831,target4.439722729560324,Cfull.019340056435314574; beats ordered baseline .967705039632162 by .003228415763165; Rphi positive/no≤0; still>n9 .429682791149.** Earlier w1 `.9650877001559088` verified intermediate superseded. w4 complete54 evals no lower;w2 order local optimum;w3 ordered probe valid;w1 docs saved. Semi-audit only: latest K rows independently verified full-kernel MITM/hitting; provenance/w1 hillclimb report-level;no exhaustive global proof.

**Open:** NEW n21 D7633 record `.9644766238689924` (w5 `.9644766238689968`),rank7,hitting823542bad0,Z7.832192218161072; beats ordered D7317 `.967705039632162` by `.0032284157631697`,old D6207 by `.008162742744688`; intermediate `.9650877001559088` superseded; still above n9 `.429682791149`; Rphi positive/no Rphi≤0; w1 b chain saved at step155 partial SA/evolution,main/c no improving candidate;w2 exhaustive single-swap order local optimum;w4 54 evals no lower partial;w3 ordered-record local probe;global min not proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

## Files
`PHASE74_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n21_deep/`,
`w2_order_edits/`, `w3_structure_guidance/`, `w4_independent_deep/`,
`w5_phase74_audit/`.
