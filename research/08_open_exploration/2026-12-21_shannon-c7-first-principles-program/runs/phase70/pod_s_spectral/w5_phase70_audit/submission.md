# w5_phase70_audit — Phase 70 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-270** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n18new D2069 baseline independently verified; no Phase70 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase70_baselines.json`, `outputs/phase70_baseline_D2069_verification.json`, `outputs/verify_phase70_audit.json` (valid JSON).

## Verified baseline
n18new D2069 K rows above; w5 MITM rank6,hitting117648 bad0,D2069,Z5.83694656835274,Rφ .8201487036600312,R2 .5210083565049715,RJ .3715502260713084,Rfull−.3661345472349442,Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028.

## Predicted
n21≈.9726393666136804,R2 .6022595675936267,D6207 (new record by .011692993778664); n24≈1.1169961080065265,R2 .6929631464545367,D22759 (new record by~.000171639); lead n24 target differs5e−12 rounding.

## Pending
No Phase70 w1/w2/w4 product witnesses or w3 landscape outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1 NEW n21/n24 records verified
w1 n18new baseline agrees w5. **n21** D6207,rank7,hitting823542 bad0,Rφ=.9726393666137012,R2=.6022595675936255,RJ=.45280143715970844,Rfull−.2848833361462906,Ea7.1240913873057155,target4.195111018013183,Cfull.02003593872238951; improves by.011692993778654. **n24** D22759,rank8,hitting5764800 bad0,Rφ1.1169961080013922,R2=.6929631464545283,RJ=.517441245522277,Rfull−.317963436156397,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486567; improves by.000171639198721. Other variants n27/n30/n24+2L3 worse than current. w2/w4/w3 present; semi-audit; no Rφ≤0; no finite-only Θ claim.

## FINAL WRAP — w1/w2/w3/w4 confirmations
K21 block rows + line, K24 block rows + K6min. n21 Rφ .9726393666136804(w4 .7092,w1 .7012,w2 .6160051),R2 .6022595675936267,RJ .452801437160232,Rfull−.2848833361462903,Cfull.020035938722389516,D6207,rank7,hitting823542 bad0; new record by.011692993778664. n24 Rφ1.1169961080013877(w4 .0013744,w1 .0013922,w2 .0096842),R2 .6929631464545368,RJ .5174412455216435,Rfull−.31796343615639613,Cfull.011451575952486567,D22759,rank8,hitting5764800 bad0; new record by.0001716391987301; w2 direct overflow, direct-sum theorem. Other n27/n30/n24+2L3/n36 worse. No Rφ≤0; semi-audit; no finite-only Θ claim.
