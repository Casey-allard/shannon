# w5_phase96_audit — Phase 96 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-349** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines recorded; no Phase96 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase96_baselines.json`, `outputs/verify_phase96_audit.json` (valid JSON).

## Key refresh finding
New n30 (F2 coset n21+n9, Rφ1.365633219567450054) can replace n21+n9 in products: candidate n51=n30new+n21≈2.31253102973557; **also n48=n30new+n18≈2.18578192322748 (old2.186011801045) and n69=n30new+n21+n18≈3.13267973339562 (old3.132909611212979) lower by~.000229877817** — likely overlooked in Phase94 "other records unchanged" propagation. Additive candidates pending full witness validation; not yet recorded.

## Baselines
n24≈1.0993884731214152;n33 new1.5042213188829896,D1158705,r11;n36≈1.6343827662191052;n39≈1.7670465138281481;n42≈1.8937956203362383;n45≈2.046286283289888;n48 old≈2.186011801045;n51 old≈2.312760907553;n30 new1.365633219567450054,D355543,r10;n54 candidate2.4511191290511087.

## Pending
No Phase96 w1/w2/w3/w4 outputs; multi-column U candidates unaudited. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT — w2 formula candidates pending full validation
w2 formula-only single-column U: n36 Rφ1.6340958666409497 vs current1.6343827662191052,Δ−.0002868995781555,U row2col8=3,row5col8=6;n39 1.766750718930112 vs1.7670465138281481,Δ−.0002957948980362,U row2col16=3,row5col16=6;n42 1.8934998254351576 vs1.8937956203362383,Δ−.00029579490108067,U row2col10=3,row5col10=6. FORMULA ONLY; full D/stats/EC/Decimal pending w2; not multi-column; do NOT record yet. Refreshed n48≈2.18578192322748,n51≈2.31253102973557,n69≈3.13267973339562 pending validation. w1/w3/w4 pending. Semi-audit; no finite-only Θ claim.

## Current SEMI-AUDIT — w3/w2 formula candidates pending
w3 formula-only pending full validation: n24 1.0992368116137643 vs1.0993884731217713 gain.000151661508;n45 2.0459904883886715 vs2.0462862832898905 gain.0002957949012;n48 2.185716006143754 vsold2.1860118010448586 gain.0002957949011 and below refreshed n30new+n18 2.18578192322748 by.000065917. NOT records yet. w2 n36/n39/n42 pending;w4 n33 multi-col3000 random+6000SA no lower current holds;w1 bug fixed maybe running. Semi-audit; no finite-only Θ claim.

## w2 FULL VALIDATIONS — CONFIRMED STRICT LOWER n36/n39/n42
n36 rank12,D4262875,Z34.06994524180484,Rφ1.6340958666409497 vs1.6343827662191052 Δ−.00028689957815528,R2 1.04175460757886,RJ.7346399736576712,Rfull−.8575533580852017,Ea12.975374019304637,target7.6407125557401265,Cfull.0011326908456718995,EC36;groups y0=151,±206;K21/K15. n39 rank13,D15665893,Z45.71608749047431,Rφ1.7667507189301117 Δ−.000295794898036433,R2 1.13813492690874,RJ.798552136271622,Rfull−.9499149020741324,Ea14.11437329001483,target8.311426634251184,Cfull.0006352374244530851,EC39;y0=555,±757;K21/K18. n42 rank14,D58460833,Z61.343234942222864,Rφ1.8934998254351576 Δ−.000295794901080733,R2 1.2207055776007465,RJ.8431707774919972,Rfull−1.0553020214802276,Ea15.249780372671426,target8.980025407544613,Cfull.00036168988445651416,EC42;y0=2069,±2826;K21/K21. Full coset breakdown validated,diff≤2.26e−12. w3 n24/n45/n48 still formula-only pending;w1 logs pending;w4 n33 no lower; semi-audit; no Rφ≤0; no finite-only Θ claim.

## w1 FROZEN docs SAVED — multi-column U no lower n33
Rank1 search12,121 evals no genuine improvement(avg.5573235087191744 vs single .7191935 rounding);multi-column U SA/ILS 3 workers total108,240 evals~20.8s,NO IMPROVED,archive top20 baseline,best Phase95 n33 1.5042213188829896 unchanged;coordinate descent failed missing math import/not rerun;greedy/structured incomplete;lower bound R21base+R12min=1.5024341952047324 room.001787123678257,no global no-lower. Semi-audit; no Rφ≤0; no finite-only Θ claim.

## LATE UPDATE
w3 outputs/02_validation.json INVALID/internally inconsistent (n24/n45 numbers/decimal/current mismatch,direct diff.12539); do NOT record n24/n45/n48 formula candidates as validated; only n48 decimal coincidentally matched. w2 confirmed records only n36/n39/n42 full validations. w2 propagation additive DP new candidate records pending independent witness audit: n45 2.0459904883888079[42,3],n48 2.1857160061468227[39,9],n51 2.3124651126518686[42,9] (also n54,n57,n60,etc89 lengths); n51 beats refreshed n30new+n21≈2.31253103 and old2.312760907553. w1 no lower n33 120361 evals;w4 no lower n33. Semi-audit; no Rφ≤0; no finite-only Θ claim.

## LATE UPDATE
w3 outputs/02_validation.json INVALID/internally inconsistent (n24/n45 numbers/decimal/current mismatch,direct diff.12539); do NOT record n24/n45/n48 formula candidates as validated; only n48 decimal coincidentally matched. w2 confirmed records only n36/n39/n42 full validations. w2 propagation additive DP new candidate records pending independent witness audit: n45 2.0459904883888079[42,3],n48 2.1857160061468227[39,9],n51 2.3124651126518686[42,9] (also n54,n57,n60,etc89 lengths); n51 beats refreshed n30new+n21≈2.31253103 and old2.312760907553. w1 no lower n33 120361 evals;w4 no lower n33. Semi-audit; no Rφ≤0; no finite-only Θ claim.
