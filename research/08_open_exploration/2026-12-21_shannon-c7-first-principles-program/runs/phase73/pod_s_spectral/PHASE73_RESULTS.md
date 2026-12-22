# Pod S — PHASE 73 RESULTS (timeline solve-phase73, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + `c7-s-w1..w5`). **Write scope only**
`runs/phase73/pod_s_spectral/`. **Status:** Phase-73 complete. **No corridor
movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954; no finite-only Θ.

**Task:** independent deep anneal/evolution/order around n21 D7317
`.969450504133`; seek lower/counterexample. **All Phase73 D counts used full-
kernel MITM split10+11/11+10 (no D-slicing/homogeneous shortcut; Phase72 lesson).**

# HEADLINE: NEW n21 ORDER Rphi RECORD `.967705039632162` (w5 independent
# `.9677050396321647`) via w1 order hillclimb permutation
# `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` on D7317 K21.
# Same rank7,D7317,hitting823542 bad0; Rphi .967705039632162,R2
# .6110491316828526,RJ .4487898937190815,Rfull−.41908259929044966; beats base
# D7317 identity .9694505041325705 by .0017454645004085; beats w2/w4 swap[4,5]
# .968912503 intermediate by .001207463730; beats old D6207 .9726393666136804 by
# .0049343269815184. Still above n9 .429682791149; Rphi positive/no Rphi≤0.

**Best ordered n21 K21 rows = K_D7317[:, perm], perm [0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20], identity order (w1 outputs/02_order_record.json,02_validate_order_record.json):**
```
[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
```
**rank7; hitting all823542 nonzero bad0; D7317,Z7.832192218161072; Rphi
.967705039632162 (w5 .9677050396321647),R2 .6110491316828526 (w5
.6110491316828455),RJ .4487898937190815 (w5 .4487898937186836),Rfull
−.41908259929044966,Ea7.405797397545263,target4.360997153261569,Cfull
.01941101570975693.** EC=[.50941793158,.55917868483,.53311509814,.55180902453,
.54640053247,.55919361242,.60419461104,.89801130139,.68298514274,
.86803885756,1,.98950734072,1,1,1,1,1,1,1,1,1]. K_ordered=Kbase[:,perm];
w1 full MITM split10+11/11+10 both D7317; w5 independently full-kernel verified
rank7/hitting823542bad0/D7317/Z/Rphi/R2/RJ/Rfull. Order hillclimb3 iterations×
210 swaps34.27s+validation7.4s; permutation from swaps(4,5),(1,2),(2,3). No SA
chains launched urgent window; order polish alone achieved lower record. Still
above n9; positive/no Rphi≤0; stochastic/local order search not exhaustive21!.

## 1. Base D7317 reproduction/structure (w3 probe; docs present)
Base K21 identity rows (from PodE w1 final): [[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]; pivots[0,1,2,3,4,8,12],free cols[5,6,7,9,10,11,13,14,15,16,17,18,19,20] (14 free,RREF degrees98);rank7,hitting823542bad0,D7317,Z7.832192218161074;Ea7.405797397545261,target4.360997153261568,Cfull.01941101570975692,Rphi .9694505041325705,R2 .6109684990837678,RJ .44879245656571154,Rfull−.41908259929044833;MI(9|12)=6ln7;gap.358482005049;per-symbol.046164309721;b* margin.898367659032;Iq20.823502485920,ratio21.479696381768;sign stabilizer2/orbit1048576. EC/Elog/Ephi/Epnz/h computed: nondeg levels1–10,12; deterministic11,13–21; near-det8 .898011,12 .989507,9 .868039; h negatives8,10–21,positives1–7,9. **Local60 random single-entry free-col changes:34 valid,3 symmetry-equal,31 worse Rphi,none lower; best distinct Rphi .989402568063; min local R2 .455638307423 at Rphi1.041478337.** All210 swap scan independently found swap[4,5] .9689125033620023 (intermediate);minR2 swap[6,10] .403821165220 atRphi1.016854954317;random10 orders minRphi1.179856813. vs oldD6207 target gain .165886135248>Ephi gain .162697272767⇒baseRphi lower .003188862481;Elog gain .174595066739>target⇒R2 higher .008708931491;gap shrinks .011897793971;Rfull more negative−.134199263144;MI6ln7. Rphi≥R2 strict;no Rphi≤0;below n9 needs≈.5398(55.7%) cut;no theorem/no evidence;no all-n;docs present.

## 2. w2 orders/edits (docs/outputs present)
Own full-kernel MITM baseline .9694505041316699 rounding; sign flip col0 diff0 invariant. **Order search329 unique evals30.6s (210 swaps+40 random full21+80 anneal): best perm[0,1,2,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20] gives Rphi .9689125033626755,R2 .6110452716250192,RJ .44878238980318397,Rfull−.41908259929045055,Ea7.405797397545265,target4.36099715326157,Cfull.019411015709756934,D7317,rank7,hitting823542bad0 — intermediate new record (superseded by w1 hillclimb .9677050396).** BestR2 order .3941273561908787 perm[1,0,2,3,5,4,10,7,8,17,13,9,11,18,20,14,19,16,6,15,12],Rphi1.0230362601436997 tradeoff. Single edits sample24 rank7,9 hitting8.1s,bestRphi1.0370007698231234 worse;row replacements10,1 hitting2.4s,bestRphi1.291472456452488 worse. Two-entry/shears not run; full MITM/hitting every candidate; docs present.

## 3. w4 independent deep/order (docs/outputs present)
Own full MITM split10+11 per candidate. **Evolution seeded D7317,D6207,D6193,D6273,2 perm seeds:210 attempts,105 valid hitting,101 unique states,wall57.0s; best remained D7317 baseline .9694505041328032 rounding; no mutation lower.** Independently validated w1/w2 swap[4,5]: Rphi .9689125033622359,R2 .6110452716249499,D7317,rank7,hittingbad0. **Adjacent-swap polish found permutation [0,2,1,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20] gives Rphi .9689124896512205,R2 .6110453101466353,RJ .44878233809422774,Rfull−.41908259929044966,E7.405797397545263,target4.360997153261569,Cfull.01941101570975693,D7317,rank7,hittingbad0; lower than swap45 but still above w1 final .967705039632162.** External w1 final not revalidated by w4; no Rphi≤0/counterexample. docs present.

## 4. Audit/status/open
w5 full-kernel audit final **pass:true,audit_complete:true**: base D7317 independently full MITM verified; **w2 swap45 verified Rphi .9689125033620156** intermediate; **w1 best_order record independently full-kernel verified: order[0,2,3,1,5,4,6..],K=Kbase[:,order],rank7,D7317,Z7.8321922181610715,Rphi .9677050396321647(w1 .967705039632162 diff2.7e−15),R2 .6110491316828455,RJ .4487898937186836,Rfull−.41908259929045055,Ea7.405797397545264,target4.36099715326157,Cfull.019411015709756934; beats base .9694505041325705 by .001745464500406 and swap45 .9689125033620156; still positive,>n9 .429682791149,no Rphi≤0.** Every Phase73 D count full-kernel; no Phase72 artifact. Semi-audit only; no exhaustive21! proof; no all-n proof; no Rphi≤0.

**Open:** NEW n21 order record `.967705039632162` (w5 `.9677050396321647`),D7317,rank7,hitting823542bad0, order perm[0,2,3,1,5,4,6..]; beats base .9694505041325705 by .0017454645004085 and oldD6207 by .0049343269815184; still above n9 .429682791149; Rphi positive/no Rphi≤0; order hillclimb local (3×210 swaps) not exhaustive21!;w4 evolution210 attempts no lower;w2 edits samples;w3 local60 none lower;global min not proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

## 5. Files
`PHASE73_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n21_deep/`,
`w2_orders_edits/`, `w3_structure_guidance/`, `w4_independent_deep/`,
`w5_phase73_audit/`.
