# c7-v-w3 — Phase-38 independent adversarial audit: endpoints/pairs/familyB singles valid no new best; w4 tested21 M≥3 no_lower_R2/Rphi True best mixture .308651/.555619 high; w2 m5 log high; w3 corrected theory (m constant θ⁻⁹; no convexity ALL-N proof); no drop/negative; w5 early incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-184`.
**Write scope:** `runs/phase38/pod_v_verify/c7-v-w3/` only (phase0–37 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase38 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE38_RESULTS absent close—worker outputs only. Pod E not audited.

## Endpoints/pairs/familyB singles
C0..C4 endpoints match w5/prior: C0 R2 .006290758767/Rphi .516431574789; C1 .261451487652/.429682791149; C2 .271504684115/.481310713513; C3 .111998319064/.480685241426; C4 .125286163881/.483797849567. Pair midpoints C0_C1 R2 .9399781556079734,Rphi1.2565195259076891,H_dim4,reps97 matches Phase37 half; C0_C4 R2 .6554035656037518,Rphi1.0667116505219953,H_dim5,reps13; far above endpoints/no pair drop. w2 49 familyB singles R2 range .006290758767..384390103035,Rphi .477095115040..597769766564 positive; R2_below_baseline_count0,best R2 s[1,6] baseline; Rphi_below_C1_count0,bestRphi s[1,2] .477095115040>C1 .429682791149; no new best/no negative.

## w4 M>=3 search
tested21,no_lower_R2 True,no_lower_Rphi True; best_R2_mixture m3[[1,6],[4,2],[4,0]] weights[.000218251094,.999308309644,.000473439262],support133,R2 .308651380494,Rphi .555618999402,RJ .245245407181,Rfull−.046298888848; bestRphi same. common_mix other R2~.96-1.11; K0 coset random m10 R2~2.0-2.45; all high positive. Only21 sampled no global proof/cert.

## w2 familyB m5 log (no final JSON)
equal mixture R2 1.671382072099,Rphi2.025296815766,RJ1.479184893267,Rfull1.037234400193; after random20 bestR2 .790997840843 weights[.0158174364,.8161761252,.0168123736,.0714729205,.0797211442],bestPhi1.095802355530; all far above baselines; process running/no summary/cert.

## w3 theory corrected
P9 convex; m=theta^-9 CONSTANT for every p∈P9 and cross p_a^TWp_b=theta^-9 too—corrects Phase37 draft variable m/c_ab. Target=(ln1/u/m)Σw_aw_b p_a^T(WoA)p_b quadratic in w; diagonal endpoint targets,cross tau_ab can vary. Row K_x(y)=Σw_a K_a(x,y) convex kernels; common stabilizer quotient; support≤3. NO convexity theorem; all-pairs/interior humps do NOT exclude multi-component dips; finite-state/KKT barriers; no all-n proof/interval cert.

## w5 early incomplete
pass FALSE,audit_complete FALSE,core_checks_pass TRUE: C0..C4 single baselines independently recomputed/verified; reason no Phase38 w1/w2/w4 multi-crystal witnesses or w3 theory at its run; discrepancies no witnesses/theory. Later w1/w2/w3/w4 outputs appeared; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p38_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p38_receipts.{json,out}, phase38_pods_poll.log.

**Bottom line:** Endpoints/pairs valid; pair mid C0_C1 .9399781556/1.256519526,C0_C4 .6554035656/1.0667116505 far above. 49 familyB singles all positive,no new R2/Rphi best. w4 tested21 no_lower_R2/Rphi True,best mixture R2 .308651380494/Rphi .555618999402 high. w2 m5 log equal1.671382072099/2.025296815766,random20 best .790997840843/1.095802355530; no final JSON. w3 corrected m constant θ⁻⁹/cross constant θ⁻⁹; target quadratic in w,cross tau can vary; row convex kernels; no convexity theorem/multi-dip exclusion. NO M>=3 drop below n9 .006290758767/Rphi .429682791149 and NO R2/Rphi≤0 verified; w5 early incomplete/core baselines true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
