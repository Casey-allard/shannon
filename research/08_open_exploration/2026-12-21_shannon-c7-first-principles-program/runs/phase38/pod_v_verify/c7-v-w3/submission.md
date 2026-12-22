# c7-v-w3 — Phase-38 independent adversarial audit: endpoints/pairs/49 familyB singles verified, no new best; w2 m5 log high (R2 .791, Rphi 1.096); w4 tested21 M≥3 no_lower_R2/Rphi True best mixture .308651/.555619 high; w3 corrected theory (m constant θ⁻⁹; no convexity theorem); no drop/negative; w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-184`
**Write scope:** `runs/phase38/pod_v_verify/c7-v-w3/` only; phase0–37 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 38; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 4.0?` actually `≤ 3.3176672073940954`.**
>
> **Pods:** phase38 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE38_RESULTS` absent close—worker outputs only. Pod E exists not audited here.
>
> ## Summary
> Endpoints C0–C4 reconfirmed; pair curves/midpoints high (`C0–C1` R2 `.939978155608`, R_phi `1.256519525908`; `C0–C4` `.655403565604/1.066711650522`); 49 familyB singles all positive, **no new R2/R_phi best**; M≥3 searches (w4 tested21, w2 m5 log) all far above baseline; **NO drop below n9 `.006290758767` and NO R2/R_phi≤0 verified.** w5 early incomplete; baselines verified.

## 1. Endpoints, pairs, 49 familyB singles — VALID no new best
- Five endpoints C0..C4 match w5/prior: C0 R2 `.006290758767`, R_phi `.516431574789`; C1 `.261451487652/.429682791149`; C2 `.271504684115/.481310713513`; C3 `.111998319064/.480685241426`; C4 `.125286163881/.483797849567`. All K343/hit/exact P9.
- w1 pair midpoints: **C0_C1** `R2=.9399781556079734,R_phi=1.2565195259076891`, H_dim4/H_size2401/reps97 (matches Phase37 half values); **C0_C4** `R2=.6554035656037518,R_phi=1.0667116505219953`, H_dim5/H_size16807/reps13; both far above endpoints/baselines, no pair drop.
- w2 **49 familyB singles** s∈F7²: R2 range `.006290758767..384390103035`, R_phi `.477095115040..597769766564`, all positive. `R2_below_baseline_count=0`, best R2 s[1,6]=baseline `.006290758767`; `Rphi_below_C1_count=0`, best R_phi s[1,2]=`.477095115040 > C1 .429682791149`. **No new R2/R_phi best, no negative.**

## 2. M≥3 mixtures — sampled/log only, high positive values, no drop
- **w4 multi_search:** tested **21**, `no_lower_R2=True`, `no_lower_Rphi=True`; best_R2_mixture m3 crystals `[[1,6],[4,2],[4,0]]`, weights `[.000218251094,.999308309644,.000473439262]`, support133, **R2=.308651380494, R_phi=.555618999402, R_J=.245245407181, R_full=−.046298888848**; best_Rphi mixture same. Other common_mix R2~`.96–1.11`; K0 coset random m10 R2~`2.0–2.45`; all positive far above baselines. Only21 sampled, no global proof/cert.
- **w2 familyB m5 log (no final JSON):** equal mixture R2 `1.671382072099`, R_phi `2.025296815766`, R_J `1.479184893267`, R_full `1.037234400193`; after random20 bestR2 `.790997840843` weights `[.0158174364,.8161761252,.0168123736,.0714729205,.0797211442]`, bestPhi `1.095802355530`—all far above baselines, process running/no final summary/cert.

## 3. w3 M≥3 theory — VALID corrected; no convexity/all-n proof
- P9 convex. **m=θ⁻⁹ CONSTANT for every p∈P9 and cross p_aᵀWp_b=θ⁻⁹ too**, correcting the Phase37 draft that allowed variable m/c_ab. **Target** `=(ln(1/u)/m)Σw_aw_b p_aᵀ(W∘A)p_b` is **quadratic in w**; diagonal endpoint targets, cross `τ_ab` can vary.
- Row `K_x(y)=Σw_a K_a(x,y)` convex mixture of stochastic kernels; common stabilizer quotient/coset reduction; support kept ≤3.
- **No convexity theorem; all-pairs/interior humps do NOT exclude multi-component dips**; finite-state/KKT barriers; no all-n proof/interval certificate.

## 4. w5 audit — EARLY INCOMPLETE
`pass:false, audit_complete:false, core_checks_pass:true`: five single-crystal C0..C4 baselines independently recomputed/verified; reason early: no Phase38 w1/w2/w4 multi-crystal mixture witnesses or w3 theory outputs at audit time; discrepancies no multi-crystal witness/theory unaudited. w1/w2/w3/w4 outputs later appeared (w4 tested21, w2 log only); w5 not updated; no final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P38-M1 | endpoints/pair curves/49 familyB singles | **VALID PAIRS/SINGLES/NO NEW BEST.** Endpoints match; C0_C1 `.9399781556/1.2565195259` matches Phase37 half; C0_C4 `.6554035656/1.0667116505`; all positive high. 49 singles R2 `.006290758767–.384390103`, Rphi `.477095115–.597769767`; no new R2/Rphi best, no negative. |
| P38-W4 | w4 M≥3 multi-crystal search | **VALID SAMPLED M≥3 SEARCH / NO DROP OR NEGATIVE.** tested21, no_lower_R2/Rphi True; best mixture R2 `.308651380494`, R_phi `.555618999402`, Rfull `−.046298889`; all far above baselines; limited sample/no global proof. |
| P38-LOG | w2 familyB m5 multi-weight log | **LOG ONLY / NO IMPROVEMENT OR NEGATIVE.** equal R2 `1.671382072099`, R_phi `2.025296815766`; after random20 bestR2 `.790997840843`, bestPhi `1.095802355530`; far above baselines; no final JSON/cert. |
| P38-TH | w3 M≥3 structure/convexity/cross terms | **VALID CORRECTED THEORY / NO CONVEXITY OR ALL-N PROOF.** P9 convex; m=θ⁻⁹ constant/cross constant θ⁻⁹; target quadratic in w with varying cross τ; row convex kernels; no convexity theorem/multi-dip exclusion/all-n proof. |
| P38-A1 | w5 final multi-crystal audit | **EARLY INCOMPLETE/BASELINE CORE PASS.** pass false/audit complete false/core true; C0..C4 baselines verified; no multi-crystal witness/theory at its run; no final PASS/cert. |
| P38-T1 | counterexample/Theta/roots | **NO R2/RPHI≤0 OR DROP VERIFIED; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata
- `outputs/audit_p38_receipts.{json,out}` — w1 endpoint/pair values; w2 familyB ranges/counts; w3 corrected theory/limits; w4 tested21/best/no-lower; w5 early.
- Errata: (1) Phase38 w3 corrects Phase37 draft variable m/c_ab: for P9 points m=θ⁻⁹ constant and cross p_aᵀWp_b=θ⁻⁹ constant; target cross τ_ab can vary/target quadratic in w; my Phase37 audit accepted variable-cross draft—use corrected constant m/cross, varying τ. (2) w1 pair midpoints C0_C1 `.9399781556079734/1.2565195259076891` far above endpoints (matches Phase37 half); C0_C4 `.6554035656/1.0667116505`; no pair drop. w2 49 familyB singles positive, no new R2/Rphi best. (3) w4 tested21 no_lower_R2/Rphi True; best mixture m3 R2 `.308651380494`, R_phi `.555618999402`, Rfull `−.046298889`; far above baselines, only21 sampled/no global proof. (4) w2 m5 log equal R2 `1.671382072099`, R_phi `2.025296815766`; random20 bestR2 `.790997840843`,bestPhi `1.095802355530`; no final JSON/cert. (5) w5 early pass false/incomplete/core true; no multi-crystal witnesses/theory at its run; later outputs not re-audited; root/PodL absent; PodE not audited; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 7. Bottom line
Phase38 Pod S: endpoints C0–C4 reconfirmed; pair midpoints `C0_C1=.939978155608/1.256519525908` (matches Phase37 half), `C0_C4=.655403565604/1.066711650522` high; 49 familyB singles all positive, no new R2/Rphi best. w4 M≥3 tested21 `no_lower_R2/Rphi=True`, best mixture R2 `.308651380494`, R_phi `.555618999402`, far above baselines; w2 m5 log equal R2 `1.671382072099`/R_phi `2.025296815766`, random20 best `.790997840843/1.095802355530`; no improvement. w3 corrected theory m=θ⁻⁹ constant/cross constant, target quadratic in w/no convexity theorem/no multi-dip exclusion. **No M≥3 drop below n9 `.006290758767`/R_phi `.429682791149`, no R2/Rphi≤0 verified; no global proof/cert.** w5 early incomplete/core baselines true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
