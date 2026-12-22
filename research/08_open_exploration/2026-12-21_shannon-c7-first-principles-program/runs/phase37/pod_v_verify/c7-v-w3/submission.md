# c7-v-w3 — Phase-37 independent adversarial audit: C0/C1 baselines verified; w3 mixture formulas valid (P9 convex, cross terms; half weighted average is reference only NOT mixture value); w4 3,078 same-K cosets no improvement; w2 log same-K vertex only; NO distinct-K mixture evaluator/results at close; w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-181`
**Write scope:** `runs/phase37/pod_v_verify/c7-v-w3/` only; phase0–36 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 37; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase37 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE37_RESULTS` absent close—worker outputs only. Pod E exists not audited here.
>
> ## Endpoints — VALID baselines (w5 independent)
> C0 n9bestR2: `R2=.006290758767,R_phi=.516431574789,D39,R_J=−.020822570100,R_full=.003175785`; C1 n9Rphimin: `R2=.261451487652,R_phi=.429682791149,D41,R_J=.202629573138,R_full=−.047144443`; both K343/342 hit/exact P9. Prior n9 minima remain C0 R2 min `.006290758767`, C1 R_phi min `.429682791149`.
>
> ## w3 mixture theory — VALID formulas; reference average is NOT a mixture value
> - P9 convex, so any `p=Σw_a p_a` stays P9. **m includes cross terms:** `m=pᵀWp=θ⁻⁹Σw²+2Σc_ab w_aw_b`; **target includes cross terms** `=(ln(1/u)/m)pᵀ(W∘A)p`; `K_x(y)=p_yW_xy/m` with cross transitions across crystals; support still subset≤3; `R2=R_J+Σgaps`.
> - **No convexity/concavity theorem** along weights; same-K interior above tied vertices is evidence only; endpoints/weighted averages do not determine interior.
> - Half weighted average endpoints `R2=.133871123209,R_phi=.473057182969` is **reference linear interpolation only, NOT actual mixture value**; my arithmetic matches exactly, but w3 explicitly says actual may differ/above/below. No numerical distinct-K mixture evaluated by w3.
>
> ## w4 single-coset scan — VALID sampled same-K cosets, no improvement/negative
> tested **3078** (16.64 s) C0 coset shifts: `lower_R2_count=0`, `lower_phi_count=0`, `improvement_candidates=[]`; best R2 `.006311023178` at eps `1e−5` **> baseline `.006290758767`**; best R_phi `.516487096770` **> C0 `.516431574789`**; supports `[0,154]/[0,193]`, weights `[.99999,1e-5]`. Small same-K coset mixtures **raise** R2/R_phi; no drop/negative; not a distinct-K general mixture.
>
> ## w1/w2 distinct-K mixtures — NO results at close; w2 same-K log only
> - `w1_mixture_eval/outputs` **EMPTY** only scripts; no pair curves/distinct-K weights/mixture values.
> - `w2_mixtures_opt/outputs` only `cosets_search.log` (no summary JSON): `KEY C0 vertex R2=.006290758767102167,R_phi=.5164315747914952,R_J=−.02082257009973354,R_full=.003175784868793885`; `pair midpoints done evals [343] bestI R2/R_phi both baseline at {0:1.0} sec1.4`—same-K C0 coset mixtures only. **No distinct-K multi-crystal evaluator/grid/SLSQP output/final weights/minima.**
> - No mixture drop below n9 or R2/R_phi≤0 verified.
>
> ## w5 audit — EARLY INCOMPLETE
> `verify pass:false,audit_complete:false,core_checks_pass:true`: C0/C1 baselines independently recomputed/verified; reason early: no Phase37 w1 mixture evaluator/witness, w2/w4 optimized mixtures or w3 theory outputs at audit time; discrepancies no worker mixture outputs. Later w3 theory/w4 coset scan/w2 same-K log appeared; NO distinct-K mixture outputs; w5 not updated. No final PASS/certificate.

## 1. Verdicts
| id | claim | verdict |
|---|---|---|
| P37-M1 | mixed P9 formulas/endpoints/mixture-vs-crystal | **VALID BASELINES/FORMULAS.** C0/C1 verified; P9 convex; m/target cross terms; R2=RJ+gaps; no convexity theorem; half weighted average `.133871123209/.473057182969` is reference only NOT actual mixture value. |
| P37-W4 | w4 other P9/coset scan improvements | **VALID SAMPLED SAME-K COSETS/NO IMPROVEMENT OR NEGATIVE.** tested3078, lower counts0, improvement empty; bestR2 `.006311023178`>baseline, bestRphi `.51648709677`>C0; small coset mixtures raise; no distinct-K/no negative. |
| P37-W1 | w1/w2 distinct-K mixture evaluator/optimized minima/drops | **NO DISTINCT-K MIXTURE RESULT YET/SAME-K LOG ONLY.** w1 outputs empty; w2 only same-K C0 coset log baseline vertex `.006290758767/.516431574791`, pair midpoints343 best vertex{0:1.0}; no grid/SLSQP/final distinct-K weights; no drop below n9/no R2/Rphi≤0 verified. |
| P37-A1 | w5 final mixture audit | **EARLY INCOMPLETE/BASELINE CORE PASS.** pass false/audit_complete false/core true; C0/C1 baselines verified; no distinct-K mixture outputs at its run; w3/w4/w2 same-K log later; no final pass/cert. |
| P37-T1 | counterexample/roots/Theta | **NO R2/RPHI≤0 OR DROP VERIFIED; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts / errata
- `outputs/audit_p37_receipts.{json,out}` — C0/C1 endpoint values; average reference exact but not mixture; w4 scan counts/best; w2 log; w1 empty status; w5 early pass/discrepancies.
- `outputs/phase37_pods_poll.log`; inherited receipts.
- Errata: (1) half weighted average endpoints `.133871123209/.473057182969` is reference only NOT actual mixture; no convexity theorem; actual may differ above/below. (2) w4 tested3078 same-K cosets lower counts0/improvement empty/best above baseline; small mixtures raise; no distinct-K. (3) w1 outputs empty; w2 only same-K vertex log baseline/R2/Rphi at{0:1.0},pair midpoints343; no distinct-K evaluator/grid/SLSQP/final weights/minima; no drop/R2/Rphi≤0 verified. (4) w5 early pass false/incomplete/core true; C0/C1 baselines verified; w3/w4/w2 log later no distinct-K outputs; w5 not updated. (5) Pod S root/Pod L absent; Pod E not audited; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 3. Bottom line
Phase37 Pod S: C0/C1 baselines verified; w3 mixture theory formulas valid—P9 convex, m/target include cross terms, support≤3, R2=RJ+gaps, NO convexity theorem; half weighted average `.133871123209/.473057182969` is reference only NOT actual mixture. w4 3078 same-K C0 cosets: lower counts0, best R2 `.006311023178`>baseline `.006290758767`, best Rphi `.51648709677`>C0 `.516431574789`; small same-K coset mixtures raise. w2 log same-K C0 vertex R2 `.006290758767`/Rphi `.516431574791`, pair midpoints343 best vertex{0:1.0}; w1 outputs empty. **NO distinct-K multi-crystal mixture evaluator/grid/SLSQP/final weights/minima at close; no drop below n9 or R2/Rphi≤0 verified.** w5 early pass false/incomplete/core baselines true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
