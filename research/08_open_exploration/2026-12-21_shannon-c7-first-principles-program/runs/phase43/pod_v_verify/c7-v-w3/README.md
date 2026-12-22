# c7-v-w3 — Phase-43 independent adversarial audit: NO P5 random LP vertex (w2 highspy all kModelEmpty empty-model failure, not timeouts); w1 product_vertex basis INFEASIBLE negative x−15.29/R2.073664/Rphi.160790 must NOT cite; w3 products H×p2 .392719957/.584176014 lowest,p1^5 R2 1.319815/Rphi1.639785 (R2≠RJ); w4 all1360 lines/cosets high positive no improvement; w5 early incomplete; no drop/counterexample; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-199`.
**Write scope:** `runs/phase43/pod_v_verify/c7-v-w3/` only (phase0–42 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase43 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE43_RESULTS absent close—worker outputs only. Pod E not audited.

## w2 highspy P5 — NO random LP vertex; EMPTY-MODEL FAILURE
Four attempts default_dual_t60,ipm_presolve_on_t60,simplex_dual_presolve_off_t45,ipm_presolve_off_t45 ALL model_status HighsModelStatus.kModelEmpty,success False,seconds0.08–0.22,nit_simplex−1,nit_ipm−1,A_resid None,vertices[]. Empty model/build failure—NOT timeout/infeasibility; no actual P5 LP solve/status/objective/optimality/vertex data (setup A3125×16807 nnz759375 never solved).

## w1 structural vertices — known baselines valid; basis product_vertex INVALID/infeasible
Known feasible H×p2 support1029 R2 .392719957157,Rphi .584176013899,RJ .315947742545,Rfull .342165886701 matches w3; line support2401 R2 1.488450033,Rphi1.632356445. w1 product_vertex attempt INFEASIBLE/invalid: x_min−15.29375,x_max13.28973,extra_abs_max15.29375,face_residual.0137366,sum_x1.000000000000012,vertex_support934,maxrowres41.9872367,R2.073664,Rphi.160790—negative x entries ⇒ not feasible/not vertex; MUST NOT cite those values. line_vertex error Matrix exactly singular.

## w3 product-vertex theorem valid
p1 rank5/5,p2 rank21/21,H rank49/49 W|support injective; W_n|prodS=⊗W_i injective by Kronecker rank ⇒ products vertices P5. Verified products: H×p2 support1029 R2 .392719957157,Rphi .584176013899(lowest); p1×H×p1 support1225 .609177263504/.808404527346; p1³×p2 support2625 1.103357824691/1.415556147535; p1^5 support3125 R2 1.319815131038,Rphi1.639784660982,RJ1.024999517 (R2≠RJ). Random supports almost never positive; need LP/bias; no global proof.

## w4 lines/cosets valid sampled no improvement
All1360 hitting lines evaluated; best line R2 1.286922578024 line[0,1,3,2,2],Rphi1.501033680,RJ1.235223732,Rfull1.406787400; best line Rphi1.486162931279 line[1,3,2,2,2],R2 1.306001904; h3 line L1230 R2 1.488450033,Rphi1.632356445. coset_mixtures two lines h3_line,bestR2_line each tested142 best delta0 weights[1.0] baseline/no improvement; all R2≥1.286,Rphi≥1.486 far above n5 product minima .39272/.584176 and n9 .006290758767/.429682791149; wall6.5s; no drop/no R2/Rphi≤0.

## D1/w5
No D1=u1*Amat-specific output found in Pod S phase43; w1/w3/w4 values match known product/line baselines but no P5 random LP vertices evaluated. w5 early pass FALSE,audit_complete FALSE,core_checks_pass TRUE: known expected P5 setup/baselines only; reason no Phase43 w1/w2/w4 constructed P5 vertices/theory at audit time; discrepancies no worker outputs. Later w1/w2/w3/w4 appeared but no valid P5 random LP vertices; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p43_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p43_receipts.{json,out}, phase43_pods_poll.log.

**Bottom line:** NO P5 random LP vertex—w2 highspy all4 kModelEmpty empty-model failure not timeouts,vertices[]. w1 known H×p2 .392719957/.584176014,line1.488450033/1.632356445 valid BUT product_vertex infeasible negative x−15.29,face_residual.01374,maxrowres41.99,R2.073664/Rphi.160790 MUST NOT cite; line_vertex singular. w3 product vertices verified H×p2 lowest .392719957/.584176014; p1^5 R2 1.319815131,Rphi1.639784661,RJ1.025(R2≠RJ); no global proof/no new low vertex. w4 all1360 lines best R2 1.286922578/Rphi1.501033680,best Rphi1.486162931/R2 1.306001904; cosets2×142 best baseline no improvement; far above targets. w5 early incomplete/core baseline only; no D1-specific output known baselines match. No valid P5 random vertex/drop/R2/Rphi≤0; Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
