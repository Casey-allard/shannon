# Pod S — Phase 50 BLOCKER/VERDICT (task-219, tree-6be26c8968d658d3)

**NO genuine Rphi below n12 record .5692533082091198 and NO Rphi≤0
counterexample; NO NEW RECORD. Best remains D141 Phase47 Rphi record
.5692533082091198 (R2.341589235681,D141,Rfull−.047301849339), from prior phase;
Phase50 shears/edits/orders/local searches did not improve it.** w2 eval
.5692533081966 differs1.25e−11 rounding noise NOT improvement. No R2≤0 in
Phase50 (R2≤0 already known n12/n15 Phase46/47; Rphi positive there).

w4 EXHAUSTIVE SHEAR MATRIX: all343 s∈F7³ ×8 hitting L3 lines ×8 n9 bases =
**21,952 n12 evals(~75s)**. **Best Rphi .5821734541027817** at n9Rphibest,
h3=(1,2,3),s[0,0,0],R2 .287143139921; does not beat .569253308209; above n9
.429682791149. Best R2 shear family .04967530089528038 (n9base,h3,s[1,6,6]);
above Phase46 negative-R2. Per-base best Rphi all h3 line: n9Rphibest
.582173454103; n9base .616756646360; n6bestR2+line .624269454536; n6orbit5+
line .624269454536; n6star+line .625041982814; n6lead+line .625667454901;
n6Rphimin+line .593694808683; shear(1,2)+line .629585777993. No Rphi≤0/
R2≤0. Docs present.

w1 n9 SCREEN: screened2405/unique_bases2400 n9 hitting bases16.92s; best
n9bestRphi Rphi.429682791149,R2.261451487651,D9=41; next random_phi r84/r127/
r189/r214 Rphi.449338067295008,R2.2532060010382162,D9=33. all343 s on3 bases:
n9bestRphi D9=41 min Rphi **.5821734541027817** s0,R2.3427026987401347,RJ
.283880784226318,Rfull.03410676856809536,Ea3.665535821364907,target
2.1584969752817176,Cfull.11162572511117327,D123; minR2.27832965803957244
s[1,4,5] Rphi.66832075708587; random r84/r127 D9=33 min Rphi
.6018287302486593 s0,R2.33445721212686874,RJ.30839344162736926,Rfull
.21067353325585336,Ea3.2988874838282793,target1.9425914798417112,Cfull
.11610445567617998. Other2397 bases not n12-sheared. No lower/no≤0. Docs fallback.

w2 D141 LOCAL: ordered Kperm rows in w2 outputs; perm[0,1,8,4,5,3,6,7,2,9,10,11];
D141,rank4,hitting2400 bad0; Rphi.5692533082091198,R2.3415892356811643,RJ
.26834323051312214,Rfull−.047301849339272284,Ea3.812281431596304,target
2.2449099777066657,Cfull.11106850250167995; eval rounding1.25e−11. 288 edits
(104 hitting) best Rphi baseline; best R2 edit R2.3279016816290796 but Rphi
.6472661966181676 (worse),D125,rank4/hitting. Greedy multi-edit none;66 swaps
best Rphi unchanged identity optimal; sign flips invariant;GL4 row ops K
unchanged. Docs present.

w3 D141 STRUCTURE: D141,Z3.241831803464918,hist{0:1,3:4,4:2,5:6,6:10,7:14,
8:32,9:32,10:22,11:14,12:4}; Ea3.8122814315963,target2.2449099777067,Cfull
.11106850250168,Rfull−.04730184933927. **rankK4,rank first9=4(injective),
rank last3=3(full),MI=(4+3−4)ln7=3ln7=5.837730447 maximal; general non-block
non-shear non-product rank4 graph over4D first9 into all last3; no obvious
base/shear/L decomposition; high entanglement correlates lower Rphi.** Identity
order R2.348599872351,Rphi.573899143626,RJ.272202479484; EC[.533201219,
.559679249,.595989478,1,.563522366,.870575466,.924794925,1,1,1,1,1]; Elog
2.593509423,Ephi2.818809121,gap.225299271. Perm order R2.341589235681,Rphi
.569253308209,RJ.268343230513; EC[.533201219,.559679249,.595346567,.561310722,
.862438010,.941838808,1,1,1,1,1,1]; Elog2.586499213,Ephi2.814163286,gap
.227664073. h levels identity[.481944520,.467678798,.446547287,−.150012349,
.473909191,−.001560461,−.093012914,−.228943355,−.227378138,−.259375307,
−.185885778,−.150012349],sum=Rphi; negative-h deterministic forced-nonzero
tail levels4,8–12 offset positive first3/5. Rphi/n12.047437776 slightly below
n9 .047742532. Rigorous Rphi≥R2; strict positive gap; equality iff conditional
uniform support. Rphi≤0 needs avg h≤0; negative tail exists but positive levels
dominate; no structural n12/n9 lower bound/no all-n proof. 200 random perms
best Rphi.593746>.569253,minR2.255109 at Rphi.679; record order strongly
optimized relative random sample,not exhaustive12!. Docs present.

w5 SEMI-AUDIT FINAL pass:true,audit_complete:true: updated with w1/w4 completed;
baseline remains best; w4 min .5821734541027817; w1 min .5821734541027817/
.6018287302486593; w2 rounding noise flagged; no genuine Rphi<.5692533082091198,
no Rphi≤0,no Phase50 R2≤0; semi-audit only (values from outputs/summaries,no
full independent recomputation). w2/w3/w4/w5 docs present; w1 fallback.
**Open:** no genuine lower/no≤0; other2397 n9 bases n12 shears untested; D141
local edits/swaps no improvement; order optimization not exhaustive; no
structural lower bound/no all-n proof; float64 only; no exact/interval cert;
no finite-only Θ; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
