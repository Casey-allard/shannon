# Pod S — Phase 45 LEDGER (task-204, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BF1 | **NEW n12 record R2 .0132830642853** | VERIFIED lead+w5 | swap coords3↔4 then edit [3,6]=5 on Phase44 witness → K as headline; rank4,hitting2400 bad0,D171,Ea4.128111492897207,target2.430890490582187,R2=.013283064285307233,Rphi=.638258822403627,RJ=−.059821711058423155,Rfull=−.20070418698672698; w2 03_final_witnesses; lead independently recomputed; w5 independently confirmed. Below Phase44/semigroup2a/n6 a; above n9 b .006290758767 and n18 2b .012581517534; Rphi>.573899143626; no≤0. |
| BF2 | w2 permutation swap3↔4 | NUMERIC | R2 .019390791170133426,Rphi.6470151951431364,RJ−.020930932166674,D149; w4 independent .0193907911701241/.6470151951342253. |
| BF3 | w2 edits/refine | NUMERIC | original K288 edits99 hitting no R2 improvement; swapped K66 swaps no R2 improve,best Rphi .6022507336945 at K in02_K12_refine (R2 .08900749954,D149);99 edits best R2 [3,6,5] .013283; docs/witnesses present. |
| BF4 | w4 independent search | NUMERIC | best Rphi .5970109562787651 perm[0,1,2,5,6,4,7,9,10,11,3,8],R2 .164495308787,D149;54 last3 edits bestR2 .16223;8 line repl no improve;41 K9 single no improve;120 hill no R2; docs present. |
| BF5 | w3 structure | VERIFIED | witness D149/EC; K9gap D33,R2.125286,Rphi.483798; rankK12=4,first9=3,last3=2 ⇒ MI=ln7; split product D99 R2 .206537375,Rphi .636288513; all343 s min[4,2,2];500 random perms minR2 .193010663; docs fallback. |
| BF6 | w1 order search | VERIFIED w5 | all66 swaps best[3,4] R2 .019390791170123656,Rphi.6470151951342253,RJ−.0209309321667;random120 bestR2 .191692017,Rphi.613190414;greedy swap hillclimb5 starts141s no R2 beyond .01939079117;bestRphi .597010956279 at order[0,1,2,5,6,4,3,7,8,9,10,11],R2.164495308787,RJ.111944386256;12 sign flips+neg invariant0.0;no K edits; docs present. |
| BF7 | w5 semi-audit | pass:true | independent recompute of new record witness D171/rank4/hitting2400/R2/Rphi/RJ; other candidates semi-audited from outputs;  no R2/Rphi≤0; no drop below n9 b. |
| BF8 | Open | OPEN | New record .013283 (only one edit after swap) not further refined;additional K9 bases/343 scans/mutants untested;w1 incomplete;no n15/n18/n21 follow-up;float64 only;no exact/interval cert;no all-n proof;no finite-only Θ; corridor unchanged. |

## One-line outcome
New n12 record via swap3↔4 then edit[3,6]=5: D171,rank4,hitting2400 bad0,R2=.013283064285307<2a .04391086445,n6 a .021955432225;Rphi.6382588224,RJ−.0598217110584,Rfull−.200704187; lead+w5 verified. Still above n9 b .006290758767 and n18 2b .012581517534; Rphi above .573899; no R2/Rphi≤0. w4 best Rphi .5970109563>target; w1 incomplete;w3 MI ln7/structure;w5 pass true;numeric only;no all-n proof;no finite-only Θ.
