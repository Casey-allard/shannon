# Pod S — Phase 50 LEDGER (task-219, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BK1 | w1 n9 base screen | VERIFIED numeric | screened2405/unique_bases2400,16.92s; best n9bestRphi .429682791149,R2.261451487651,D9=41; next random r84/r127/etc .449338067295008,R2.2532060010382162,D9=33; no n12 claim. docs fallback. |
| BK2 | w1 multi-base all343 | VERIFIED numeric | 3 bases×343: n9bestRphi minRphi.5821734541027817 s0,R2.3427026987401347,RJ.283880784226,Rfull.0341067685681,D123; minR2.2783296580396 s[1,4,5]; r84/r127 minRphi.6018287302486593 s0,R2.3344572121268687,Rfull.210673533255853; no lower/no≤0; other2397 bases untested. docs fallback. |
| BK3 | w4 exhaustive shear matrix | VERIFIED numeric | 343s×8 hitting L3 lines×8 n9 bases=21,952 evals~75s; bestRphi.5821734541027817 at n9Rphibest,h3(1,2,3),s0,R2.287143139921; bestR2 shear.0496753008953; per-base best Rphi list; no beat.569253308209/no Rphi≤0/R2≤0; docs present. |
| BK4 | w2 D141 local moves | VERIFIED w5 semi | D141 valid;288 edits104 hitting bestRphi baseline.569253308209; best R2 edit .327901681629 but Rphi.647266196618 worse,D125; greedy no;66 swaps identity optimal;sign/GL invariant; eval diff1.25e−11 rounding noise; docs present. |
| BK5 | w3 D141 structure | VERIFIED | D141,Z,hist; rank4,first9=4,last3=3⇒MI3ln7 maximal; non-block/non-shear/non-product; identity Rphi.573899143626/R2.348599872351,gap.225299271; perm .569253308209/.341589235681,gap.227664073; h negative tail levels offset; Rphi≥R2 strict;200 random perms best.593746; no structural bound/all-n. docs present. |
| BK6 | w5 semi-audit | pass:true | final pass true,audit_complete true updated w1/w4; baseline best; w4 min.5821734541027817,w1 min.5821734541027817/.6018287302486593;w2 rounding noise flagged;no genuine Rphi<.5692533082091198/no Rphi≤0/no Phase50 R2≤0;semi-audit only. |
| BK7 | Open | OPEN | No genuine lower/no Rphi≤0; other2397 bases n12 shears untested; D141 edits/swaps no improvement; order not exhaustive; no structural lower bound/all-n proof;float64 only;no exact cert;no finite-only Θ;corridor unchanged. |

## One-line outcome
No genuine Rphi below n12 record .5692533082091198/no Rphi≤0; no new record. w4 21,952 evals best.5821734541027817(n9Rphibest,h3,s0,R2.287143139921);w1 screen2400 n9 bases best.429682791149,next.449338067;3 bases×343 min.582173454/.601828730;w2 D141 288 edits104 hitting/66 swaps no improve,eval diff1.25e−11 noise;w3 D141 rankfirst9=4,last3=3,MImax3ln7,non-block/non-shear/non-product,identity .573899143626 perm.569253308209,negative-h tail offset;w5 pass true;w1 docs fallback;float64;no all-n;corridor unchanged.
