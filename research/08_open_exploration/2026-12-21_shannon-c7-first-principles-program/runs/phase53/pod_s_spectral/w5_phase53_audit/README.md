# w5_phase53_audit — Phase 53 n21 extensions/shears/orders audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-228** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase53/pod_s_spectral/w5_phase53_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase53 worker outputs at audit time.

## Known baselines
- **n18 global Rφ best known: n9φ² Rφ=.8593655822778619, D1681.**
- n18 D141⊕K6min: Rφ=.8661007125431222, D1551, R2=.513544025631.
- n12 D141: Rφ=.5692533082091198, D141, R2=.341589235681.
- n15 .7217439711627707,D423; n9 .429682791149129,D41.
- Rounding context: Phase52 n18 values .866100712550... vs baseline .866100712543... differ~7e−12 = rounding noise, not new record. n12 D141 remains lower than both n18 baselines.

Targets: genuine Rφ<.5692533082091198 or ≤0, or genuine new n21 record below .8593655822778619; distinguish rounding noise.

## Pending
No Phase53 w1/w2/w4 n21 extensions/shears/orders candidates, rank/hitting/D/R2/Rφ/RJ/Rfull/params or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3 present; w1/w4 pending)
- **w2 n21 families:** D141⊕K6min⊕H3 s0 D4653,Rφ=1.0185913755017753,R2=.5947952367195848,RJ.4954854610518762,Rfull.08212047282792811,Ea6.346920952313383,target3.7374644105426595,Cfull.02193690537864;97 evals best Rφ baseline s0 no improve. D141⊕K6star⊕H3 s0 D4653,Rφ1.049938549618259,R2=.4535875547449728;66 evals best Rφ baseline; best R2=.435174692198 at s[0,0,0,0,0,2],Rφ1.088617816947 worse.
- **w3 additive n21:** n18best×H3 Rφ1.0118562452315119,D5043,R2=.604154186391654,Rfull−.01303767395246,per-symbol.048183630725; D141×K6min×H3 1.018591375496772,D4653; n18split×H3 1.026725297070,D3807; **D141×n9bestRphi .9989360993582488,D5781,R2=.6030407233324804,Rfull−.094446291859558,per-symbol.047568385684**. Rφ≥R2. Gains needed: to beat n18best .859365582278 from1.011856 needs .15249=15.07%; from D141 absolute .569253 needs .44260=43.74%; D21 shears F7^6=117649.
- **No n21 below n18 best .859365582278 or n12 .5692533082091198 or Rφ≤0 so far.** w1/w4 pending; semi-audit; no finite-only Θ claim.

## FINAL ADDITIONS (w2 docs/witness; w4 s0 baselines only; w1 pending)
- **w2:** docs/witness now present; primary D141⊕K6min⊕H3 s0 D4653 **Rφ=1.0185913755017753,R2=.5947952367195848,RJ=.4954854610518762,Rfull=.08212047282792811**;97 evals no Rφ improvement; full rows 02_witness rank7,hitting all823542 nonzero bad0.
- **w4:** docs present; evaluator implemented but bug aborted after s0 baselines — **ZERO nonzero n21 shears completed**. Baselines: n18 n9φ²⊕line D5043,Rφ=1.011856245251924,R2=.6041541863916176,RJ=.4865103573636671,Rfull=−.013037673952462026; D141⊕K6min⊕line D4653,Rφ=1.0185913755041502,R2=.5947952367193841,RJ=.49548546105156444,Rfull=.08212047282792811. Differences vs w2/w3 ~1e−11/1e−12 rounding, not records.
- **w3:** docs present; additive best D141×n9bestRphi .9989360993582488,D5781.
- **w1 scripts only/no output.** No n21 below n18best .859365582278 / n12 .5692533082091198 / Rφ≤0. Semi-audit; no finite-only Θ claim.

## w1 n21_from_bestn18 broad scan outputs audited
- Factored n21 shear family from n18 n9φ²: D21=1681+2c(sA)c(sB),D9 preimages39–64. Parallel8-CPU broad structured/random scan **3354 unique s/117649 evaluated,114.32s**; full not completed; no local orders/L variants.
- Best Rφ s0 **1.011856245252067**,D5043,R2=.604154186391844,RJ=.486510357364,Rfull=−.013037673952,Ea=6.566823679619,target=3.866956903558,Cfull=.021196499484 — matches lead s0 baseline~2e−11. No sampled shear lower; none below n21 best .998936099358/n18 .859365582278/n12 .569253308209; no Rφ≤0.
- Best R2=.539781145691 at s[0,0,0,1,4,5],D5945,Rφ=1.098. K21 s0 validated **rank7,hitting all823542 nonzero bad0**.
- Coverage partial (3354/117649; w4 zero nonzero shears). Semi-audit; no finite-only Θ claim.
