# w5_phase72_audit — Phase 72 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-276** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Current n21/n24 baselines recorded; no Phase72 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase72_baselines.json`, `outputs/verify_phase72_audit.json` (valid JSON).

## Current baselines
n21 D6207 Rφ .9726393666136804,R2 .6022595675936267,RJ .4528014371602320,Rfull−.2848833361462903. n24 D22759 Rφ1.1169961080013877,R2 .6929631464545368,RJ .5174412455216435,Rfull−.31796343615639613.

## Pending
No Phase72 w1/w2/w4 n21/n24 deep/order/edit candidates or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4 complete; w1 running; w2 partial; w3 pending docs)
w4 factor/order only:K6min720 perms identity best;n18 900 evals identity best rounding;direct n21 .9726393666139126 rounding vs .9726393666136804;n24 1.1169961080009392 rounding vs1.1169961080013877;no genuine lower;coverage limited not full mutation. w1 3 D6207-seeded chains running,best baseline/no lower yet;w2 AxisError partial;w3 output docs pending. No genuine Rφ<n21/n24 baselines/no≤0; semi-audit; no finite-only Θ claim.

## w1 frozen partial final
main406/187/189/80.11s;b326/140/142/66.08;c326/146/148/61.27;total proposals1058 valid473 unique479;best D6207 baseline .9726393666136804(raw rounding);validation .9726393666137119,D6207,rank7,hitting823542 bad0,Z7.832192218161072,R2 .6022595675936238,RJ .452801437160;no lower/no Rφ≤0;local order210 swaps identity local optimum. Seeds correct D6207/D6193/D6273/D5067. Semi-audit; no finite-only Θ claim.

## URGENT — MASSIVE NEW n21/n24 Rφ records independently verified
**n21 new:** K21 first6 K18new|0³+row7 [t|1,2,3], t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0]; w5 rank7,all823542 hitting bad0,D873,Z2.0056399843066934,Rφ=.25097192500663246,R2=−.32123591440868404,RJ=−.448186024491644,Rfull−.9172101793889582,Ea3.818091795259606,target2.248331483593861,Cfull.2641808680391872. Rφ positive; R2 negative allowed; massively below .9726393666136804.
**n24 new:** K24 first6 K18new|0⁶+rows7/8[t5|K6row1],[t6|K6row2] full rows in JSON; w5 rank8,D341,Z1.825086842391014,Rφ=.30094710308793116,R2=.12092085818927911,RJ=.08814007791626577,Rfull−.02575570807459293,Ea1.9419679712815414,target1.143552319874571,Cfull.3269995082855338; hitting all5764800 bad0 direct-sum theorem; massively below1.1169961080013877. New global Rφ min n21 .250971925 < n9 .429682791149; still positive no Rφ≤0. Earlier no-lower claims superseded. Semi-audit; no finite-only Θ claim.

## CRITICAL CORRECTION — LOWER-LEFT .25097/.300947 RECORDS RETRACTED
w2 D873/D341 were D-undercoverage: restricted z/y to homogeneous kernels, omitted inhomogeneous box solutions; w5 urgent run repeated same bug. Corrected full-kernel w5 enumeration: n21 D7985,Z7.832192218161075,Rφ=1.053620754891882,R2=.7027565535646296 positive,RJ .4897175391875006,Rfull−.630446654474774; n24 D30869,Z10.509473441956601,Rφ=1.2846325063392525,R2=.8742440173323631 positive,RJ .6040954259621252,Rfull−.9138483667317026. Both FAR WORSE than old n21 .9726393666136804/n24 1.1169961080013877; old records hold; NOT new records; no negative R2/no Rφ≤0. Retract all urgent new-record claims. Semi-audit; no finite-only Θ claim.
