# w5_phase50_audit — Phase 50 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-219** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines recorded; no Phase50 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase50_baselines.json`, `outputs/verify_phase50_audit.json` (valid JSON).

## Baselines
n12 Rφ-min .5692533082091198,D141,R2 .341589235681,RJ .017489409077 (Phase47 exact DP; order discrepancy flagged); prior .573899143626; n9 Rφ-min .429682791149129,D41. Phase46 n12 R2≤0 witness R2 −.09165432488815961,Rφ .6311841667604474,D171.

## Pending
No Phase50 w1/w2/w4 shears/edits/orders candidates/witness integrity/R2/Rφ/RJ/Rfull or w3 outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (current results; w4/n12 pending)
w2 D141 valid288 edits/104 hitting+66 swaps+greedy no Rφ improve; baseline .5692533082091198,w2 eval diff1.25e−11 noise. w3 D141 rank4,first9 rank4,last3 rank3 ⇒ MI=3ln7=5.837730447 general non-block/non-shear/non-product; D141,Z3.241831803464918,hist; identity R2 .348599872351/Rφ .573899143626; perm R2 .341589235681/Rφ .569253308209; gap .225299271/.227664073; negative-h tail but weighted Rφ positive. w1 n9 screen min .42968279,next .449338; n12 pending; w4 pending. No Rφ≤0/no genuine Rφ<.569253; no finite-only Θ claim.

## FINAL ADDITIONS (w1/w4 complete)
w4 exhaustive343 s×8 L3×8 n9 bases=21,952 n12 evals,min Rφ=.5821734541027817 at n9Rphibest,h3=(1,2,3),s[0,0,0],R2=.287143139921 > baseline. w1 screen2405/2400 n9 bases best .42968279,next .449338; all343 scans on3 bases n9bestRphi min .5821734541027817(s0,R2 .342702698740,D123,Rfull .034106768568),random min .601828730249(R2 .334457212127,Rfull .210673533256). No lower; w2/w3 as before. No genuine Rφ<.5692533082091198 or≤0; w2 diff1.25e−11 rounding noise; no finite-only Θ claim.

## w1 multi_base_shears final outputs audited
2405 n9 bases: n9bestRphi lowest .429682791149, best random .449338067. All343 s for11 bases (known C1+10 random;3773 evals): best C1 s[0,0,0] Rφ .5821734541027817,D123,R2 .342702698740,RJ .283880784226,Rfull .034106768568; random min .601828730249; min R2 .191286344050 at r319 s[3,6,5],Rφ .655872804562. No lower; L/local K9 edits not run. Semi-audit; no Rφ≤0/genuine below .569253; no finite-only Θ claim.
