# w5_phase59_audit — Phase 59 n21 coverage/completeness audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-237** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase59/pod_s_spectral/w5_phase59_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase59 worker outputs at audit time.

## Known baselines
- **n21 s0 from n18best n9φ²:** Rφ=1.011856245252067, D5043, R2=.604154186391844, RJ=.486510357364, Rfull=−.013037673952.
- **Previous best n21 additive** D141×n9bestRphi: Rφ=.9989360993582488, D5781, R2=.6030407233324804.
- n18 global best .8593655822778619,D1681; n12 D141 .5692533082091198,D141.
- Search context: n21 shears F7^6=117649 for fixed K; Phase53 w1 sampled3354/117649; w4 zero nonzero shears; w2 97 evals; full enumeration costly.

## Pending
No Phase59 w1/w2/w4 coverage/completeness data (evaluated unique s, duplicates/holes/checkpoint counts, sample recomputation, lower candidates/completeness proof) or w3 theory/group counts/minima outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w3 present; w1 checkpoint partial; w2/w4 pending)
- **w3:** c distribution counts39–64; product D21 distribution sum117649,minD4723,maxD9873; orbits Z2×Z2 29584, global sign58825. Probes: s0 D5043,Rφ1.0118562452519204,R2 .604154186391614 (≈canonical1.011856245252067 within1.5e−13 rounding); minD sA[4,1,0],sB[3,6,0] D4723,Rφ1.188393036420,R2 .746643468636 (>s0); pair39,41 D4879,Rφ1.09412. No lower/no Rφ≤0.
- **Coverage INCOMPLETE:** w1 full parallel scan running with only partial checkpoint rows.jsonl at wrap; w2 fixing missing-key bug; w4 pending. **No complete unique-s count/holes/completeness proof certified.**
- No lower n21 candidate found so far beyond additive .998936099358; semi-audit; no finite-only Θ claim.

## w1 complete_n21 partial checkpoint output
- Background full117649 low-D-first scan **killed at wrap after3063 unique rows** (rows.jsonl no bad lines; D range4723–6193); **union with Phase53 broad3354 rows =6038 unique (overlap379)**; **complete=false**, coverage ~5.13%; w2 fixing missing-key bug; w4 pending.
- Best covered Rφ remains s0 D5043 **1.011856245252067**,R2=.604154186391844,RJ=.486510357364016,Rfull=−.013037673952462,Ea6.566823679618614,target3.866956903557718,Cfull.021196499484249; best R2=.539781145691350 at s[0,0,0,1,4,5],D5945,Rφ=1.098003548235195.
- Optimized m≤3 φ evaluator validated exact on [1/3,1] vs Phase36 phi7. **No covered shear below s0/known .998936099358/.859365582278/.569253308209; no Rφ≤0.** No completeness proof; semi-audit; no finite-only Θ claim.

## FINAL WRAP (w1 checkpoint partial; w2 partial171; w4 no outputs; w3 complete)
- **w1:** checkpoint partial3063/117649 unique low-D-first,complete=false; union with Phase53 broad=6038 unique(overlap379); best s0 unchanged1.011856245252067,D5043,R2 .604154186391844; best covered R2 .539781145691350 at s[0,0,0,1,4,5],Rφ1.098003548235195 (higher).
- **w2:** partial171 evals D141⊕K6min n21 support≤2 subset; best Rφ s0 1.0185913755017753,D4653,R2 .5947952367195848; no improve.
- **w4:** script only/no outputs at wrap.
- **w3:** complete D counts/minD4723 Rφ1.188393036420>s0; c counts39–64,D21 sum117649,min4723,max9873,orbits29584/sign58825; pair39,41 D4879 Rφ1.09412.
- **Full117649 NOT completed; coverage partial (w1~5.13% unique; w2 subset; w4 none) — no completeness/holes proof.** No lower/no Rφ≤0; semi-audit; no finite-only Θ claim.
