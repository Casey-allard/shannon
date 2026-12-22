# w5_phase59_audit — Phase 59 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-237** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Known baselines recorded; no Phase59 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase59_baselines.json`, `outputs/verify_phase59_audit.json` (valid JSON).

## Known baselines
n21 s0 Rφ1.011856245252067,D5043,R2 .604154186391844,RJ .486510357364,Rfull−.013037673952; previous n21 best additive D141×n9bestRphi .9989360993582488,D5781; n18 best .859365582278,D1681; n12 .5692533082091198,D141. Search context n21 shears F7^6=117649; Phase53 w1 3354/117649; w4 zero nonzero.

## Pending
No Phase59 coverage/completeness data, unique s/duplicates/holes/checkpoints, sample recomputation/lower candidates or w3 theory/group/minima outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w3 present; w1 partial/w2/w4 pending)
w3 c counts39–64,D21 sum117649,min4723,max9873,orbits Z2×Z2 29584,global sign58825; probes s0 D5043 Rφ1.0118562452519204,R2 .604154186391614; minD sA[4,1,0],sB[3,6,0] D4723,Rφ1.188393036420,R2 .746643468636>s0; pair39,41 D4879,Rφ1.09412. No lower/no Rφ≤0. Coverage INCOMPLETE: w1 running/partial checkpoint,w2 bug,w4 pending; no completeness proof. Semi-audit; no finite-only Θ claim.

## w1 complete_n21 partial checkpoint output
Full scan killed after3063 unique rows (D4723–6193); union Phase53 3354 =6038 unique(overlap379),complete=false (~5.13%); best covered s0 1.011856245252067,D5043,R2 .604154186391844; bestR2 .539781145691350 s[0,0,0,1,4,5],D5945,Rφ1.098003548235195. Optimized m≤3 φ evaluator validated exact[1/3,1]. No covered below s0/.998936099358/.859365582278/.569253308209; no Rφ≤0; coverage partial/no completeness proof; semi-audit; no finite-only Θ claim.

## FINAL WRAP (w1 partial; w2 partial171; w4 no outputs; w3 complete)
w1 partial3063/117649 unique low-D-first,complete=false,union6038 unique; best s0 1.011856245252067,D5043,R2 .604154186391844;best covered R2 .539781145691350 s[0,0,0,1,4,5],Rφ1.098. w2 partial171 evals D141⊕K6min support≤2,best s0 1.0185913755017753,D4653 no improve. w4 script only/no outputs. w3 minD4723 Rφ1.188393>s0,group counts. Full117649 NOT completed; coverage partial; no completeness proof; no lower/no Rφ≤0; semi-audit; no finite-only Θ claim.
