# c7-v-w3 — Phase-43 independent adversarial audit: NO P5 random-objective LP vertex (w2 highspy all kModelEmpty empty-model failure, not timeouts); w1 product_vertex basis attempt INFEASIBLE (negative x −15.29,R2 .073664/Rphi .160790 must NOT cite); w3 product vertices valid H×p2 .392719957/.584176014 lowest,p1^5 R2 1.319815/Rphi1.639785 (R2≠RJ); w4 all1360 lines/cosets high positive no improvement; w5 early incomplete; no drop/counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-199`
**Write scope:** `runs/phase43/pod_v_verify/c7-v-w3/` only; phase0–42 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 43; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase43 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE43_RESULTS` absent close—worker outputs only. Pod E not audited here.
>
> ## Headline
> **Pod S obtained NO P5 random-objective LP vertex.** w2 highspy four attempts all returned `HighsModelStatus.kModelEmpty` (empty-model/build failure, **not timeout/infeasibility**), `vertices=[]`. w1 structural basis attempt for a "product_vertex" gave negative x entries (infeasible; metrics invalid). w3 product-vertex theorem valid; w4 all1360 lines and coset scans high positive/no improvement. **No drop below n5 product minima `.392719957/.584176014` and no R2/R_phi≤0 verified.**

## 1. w2 P5 highspy — NO random LP vertex; empty-model failure
Four attempts `default_dual_t60`, `ipm_presolve_on_t60`, `simplex_dual_presolve_off_t45`, `ipm_presolve_off_t45`: **all `model_status=HighsModelStatus.kModelEmpty`, `success=False`, seconds `.08–.22`, `nit_simplex=-1`, `nit_ipm=-1`, `A_resid=None`, `vertices=[]`**. This is empty model/build failure—**not** solver timeout or P5 infeasibility; no actual P5 LP solve/status/objective/optimality/vertex data. Setup reports A shape3125×16807/nnz759375, but solver never solved it.

## 2. w1 structural vertices — known baselines valid; basis `product_vertex` INVALID/infeasible
- Known feasible product **H×p2** support1029: `R2=.392719957157, R_phi=.584176013899, R_J=.315947742545, R_full=.342165886701` (matches w3). Known line support2401 `R2=1.488450033, R_phi=1.632356445`.
- **w1 `product_vertex` attempt is INFEASIBLE/invalid:** `x_min=−15.29375092615`, x_max `13.2897258026`, extra_abs_max `15.29375`, `face_residual=.013736594`, sum_x1.000000000000012, vertex_support934, `maxrowres=41.9872367`, `R2=.073664365`, `R_phi=.160789787`. Negative x entries ⇒ **not a feasible point/not a vertex; MUST NOT cite these R2/R_phi values.** `line_vertex` failed `Matrix is exactly singular`.

## 3. w3 product-vertex theorem — VALID; no new low vertex
- `p1` rank5/5, `p2` rank21/21, `H` rank49/49 all `W|support` injective; `W_n|_∏S=⊗W_i|S_i` injective by Kronecker rank ⇒ tensor products are vertices of P5.
- Verified product vertices: **H×p2** support1029 `R2=.392719957157,R_phi=.584176013899` (lowest tested); `p1×H×p1` support1225 `.609177263504/.808404527346`; `p1³×p2` support2625 `1.103357824691/1.415556147535`; **p1⁵** support3125 `R2=1.319815131038,R_phi=1.639784660982,R_J=1.024999517` (**R2≠R_J**). Random supports almost never positive; need LP/bias. No global proof/all-n.
- Known n5 product minima H×p2 `.392719957/.584176014`; no full random vertex low result.

## 4. w4 lines/cosets — VALID sampled, high positive, no improvement
- **All1360 hitting lines evaluated.** Best line R2 `1.286922578024` at line `[0,1,3,2,2]`, R_phi `1.501033680`, R_J `1.235223732`, R_full `1.406787400`; best line R_phi `1.486162931279` at `[1,3,2,2,2]`, R2 `1.306001904`; h3 line L1230 `R2=1.488450033,R_phi=1.632356445`.
- `coset_mixtures`: two lines h3_line,bestR2_line each tested **142**; best at `delta0` weights `[1.0]` baseline/no improvement. All line/coset R2≥1.286,R_phi≥1.486 far above n5 product minima `.39272/.584176` and n9 `.006290758767/.429682791149`; wall6.5s; no drop/no R2/R_phi≤0.

## 5. D1 evaluator and w5 audit
- **No D1=u1·Amat-specific output/claim found in Pod S phase43**; w1/w3/w4 evaluator values match known product/line baselines, but no P5 random LP vertices were evaluated (w2 kModelEmpty; w1 basis infeasible).
- w5 early `pass:false, audit_complete:false, core_checks_pass:true`: known expected P5 setup/baselines only; reason no Phase43 w1/w2/w4 constructed P5 vertices/structured supports/local-search/mixtures or w3 theory at audit time; discrepancies no worker outputs. Later w1/w2/w3/w4 outputs appeared but no valid P5 random LP vertices; w5 not updated; no final PASS/certificate.

## 6. Verdicts
| id | claim | verdict |
|---|---|---|
| P43-W2 | w2 highspy P5 random-objective LP vertices | **NO P5 LP VERTEX RESULT/EMPTY-MODEL BUILD FAILURE.** all4 attempts kModelEmpty/successfalse/nit−1/vertices[]; not timeouts/infeasibility; no actual LP solve/status/optimality/vertex/R2,Rphi values. |
| P43-W1 | w1 structural/product vertices/basis construction | **VALID BASELINES/INVALID INFEASIBLE PRODUCT_VERTEX ATTEMPT.** H×p2 `.392719957/.584176014`,line1.488450033/1.632356445 valid; product_vertex negative x−15.29,face residual.01374,maxrowres41.99,R2.073664/Rphi.160790 anyMetrics invalid—must not cite; line_vertex singular. |
| P43-TH | w3 product-vertex theorem/product values | **VALID PRODUCT VERTEX THEORY/NO NEW LOW VERTEX OR GLOBAL PROOF.** p1/p2/H ranks5/21/49 injective; products vertices; H×p2 `.392719957/.584176014` lowest; p1×H×p1 `.609177/.808405`; p1³×p2 `1.103358/1.415556`; p1⁵ R2 `1.319815331`/Rphi `1.639784661`/RJ1.025 (R2≠RJ); no global proof. |
| P43-W4 | w4 P5 lines/coset mixtures | **VALID LINE/COSET SCANS/NO IMPROVEMENT OR NEGATIVE.** all1360 lines best R2 `1.286922578`/Rphi `1.501033680`,best Rphi `1.486162931`/R2 `1.306001904`; cosets2×142 best baseline; all far above product minima/n9; no drop/negative. |
| P43-A1 | w5 final P5 LP vertex audit | **EARLY INCOMPLETE/BASELINE CORE ONLY.** pass false/audit complete false/core true; known baselines only; no constructed vertices/theory at its run; w1/w2/w3/w4 later no valid random vertices; w5 not updated; no final PASS/cert. |
| P43-T1 | drop/counterexample/Theta | **NO VALID P5 RANDOM VERTEX/DROP/COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 7. Receipts / errata
- `outputs/audit_p43_receipts.{json,out}` — w1 product/invalid basis; w2 highspy statuses/vertices; w3 product theorem/values; w4 1360 lines/cosets/best; w5 early; D1 absence.
- Errata: (1) w2 highspy all4 kModelEmpty/successfalse/sec.08–.22/nit−1/vertices[]; empty model/build failure NOT timeout/infeasibility; no P5 LP solve/status/optimality/vertex/R2,Rphi data. (2) w1 product_vertex x_min−15.29375,x_max13.28973,face_residual.0137366,maxrowres41.987,R2.073664,Rphi.160790 negative x ⇒ infeasible/invalid; MUST NOT cite; line_vertex singular; known product H×p2 `.392719957/.584176014` and line `1.488450033/1.632356445` valid. (3) w3 p1/p2/H ranks5/21/49 injective; products vertices H×p2 lowest `.392719957/.584176014`; p1×H×p1 `.609177/.808405`; p1³×p2 `1.103358/1.415556`; p1⁵ R2 `1.319815131038`,Rphi `1.639784660982`,RJ `1.024999517` (R2≠RJ); no global proof. (4) w4 all1360 lines best R2 `1.286922578024`/Rphi `1.501033680`,best Rphi `1.486162931279`/R2 `1.306001904`; cosets2×142 best baseline no improvement; all far above n5 product minima/n9; no negative. (5) w5 early passfalse/auditfalse/coretrue baseline only; no P5 vertices at its run; w1/w2/w3/w4 later no valid random vertices; D1-specific output not found but known evaluator baselines match; Pod S root/Pod L absent; Pod E not audited; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 8. Bottom line
Phase43 Pod S: **NO P5 random-objective LP vertex obtained**—w2 highspy all four attempts `kModelEmpty` (empty-model/build failure, not timeouts), vertices[]. w1 known product/line baselines valid (H×p2 `R2=.392719957/.584176014`; line `1.488450033/1.632356445`) but `product_vertex` basis attempt infeasible negative x `−15.29`,face residual `.01374`,maxrowres41.99,R2 `.073664`/Rphi `.160790`—must not cite; line_vertex singular. w3 product-vertex theorem valid: p1,p2,H ranks5/21/49 injective; products vertices—H×p2 lowest `.392719957/.584176014`; p1⁵ R2 `1.319815131`/Rphi `1.639784661` (R2≠RJ1.025); no global proof. w4 all1360 lines best R2 `1.286922578`/Rphi `1.501033680`; best Rphi `1.486162931`/R2 `1.306001904`; cosets 2×142 best baseline no improvement; all far above targets. w5 early pass false/incomplete/core baseline only; no D1-specific output (known baselines match). No new valid P5 random vertex/drop/R2/Rphi≤0 verified; Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
