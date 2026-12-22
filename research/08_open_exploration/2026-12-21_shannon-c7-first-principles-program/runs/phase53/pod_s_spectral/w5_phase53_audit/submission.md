# w5_phase53_audit — Phase 53 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-228** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines recorded; no Phase53 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase53_baselines.json`, `outputs/verify_phase53_audit.json` (valid JSON).

## Baselines
n18 n9φ² Rφ=.8593655822778619,D1681 (global n18 best known); D141⊕K6min .8661007125431222,D1551,R2 .513544025631; n12 D141 .5692533082091198,D141,R2 .341589235681; n15 .7217439711627707,D423; n9 .429682791149129,D41. Rounding context: .866100712550 vs .866100712543 diff~7e−12 noise not record.

## Pending
No Phase53 w1/w2/w4 n21 candidates/params/transformations or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3 present; w1/w4 pending)
w2: D141⊕K6min⊕H3 s0 D4653,Rφ1.0185913755017753,R2 .5947952367195848,RJ .4954854610518762,Rfull .08212047282792811,Ea6.346920952313383,target3.7374644105426595,Cfull.02193690537864;97 evals baseline best. D141⊕K6star⊕H3 1.049938549618259,D4653,66 evals baseline best Rφ,bestR2 .435174692198 s[0..0,2],Rφ1.088617816947 worse. w3 additive:n18best×H3 1.0118562452315119,D5043;D141×K6min×H3 1.018591375496772,D4653;n18split×H3 1.026725297070,D3807;D141×n9bestRphi .9989360993582488,D5781,R2 .6030407233324804,Rfull−.094446291859558; gains needed15.07%/43.74%. No n21 below .859365582278/.5692533082091198 or Rφ≤0. w1/w4 pending; semi-audit; no finite-only Θ claim.

## FINAL ADDITIONS (w2 docs/witness; w4 baselines only)
w2 docs/witness: primary D141⊕K6min⊕H3 s0 D4653,Rφ1.0185913755017753,R2 .5947952367195848,RJ .4954854610518762,Rfull .08212047282792811;97 evals no improve;witness rank7,hitting823542/0bad. w4 docs present but bug aborted after s0 baselines: ZERO nonzero shears; n9φ²⊕line D5043 Rφ1.011856245251924,R2 .6041541863916176,Rfull−.013037673952462026;D141⊕K6min⊕line D4653 1.0185913755041502,R2 .5947952367193841; diffs rounding only. w3 additive best D141×n9bestRphi .9989360993582488,D5781. w1 scripts only. No n21 below .859365582278/.5692533082091198 or Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 n21_from_bestn18 broad scan outputs audited
D21=1681+2c(sA)c(sB); scanned3354/117649 s,114.32s (partial,no local orders). Best Rφ s0 1.011856245252067,D5043,R2 .604154186391844,RJ .486510357364,Rfull−.013037673952,Ea6.566823679619,target3.866956903558,Cfull.021196499484 matches baseline~2e−11; bestR2 .539781145691 s[0,0,0,1,4,5],D5945,Rφ1.098. K21 s0 rank7,hitting823542 bad0. No sampled lower/no Rφ≤0. Coverage partial; semi-audit; no finite-only Θ claim.
