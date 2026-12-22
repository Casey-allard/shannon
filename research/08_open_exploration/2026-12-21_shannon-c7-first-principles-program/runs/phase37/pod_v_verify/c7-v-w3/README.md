# c7-v-w3 — Phase-37 independent adversarial audit: C0/C1 baselines verified; w3 formulas/reference average not mixture; w4 3078 same-K cosets no improvement; w2 same-K vertex log only; NO distinct-K mixture results at close; w5 early incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-181`.
**Write scope:** `runs/phase37/pod_v_verify/c7-v-w3/` only (phase0–36 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase37 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE37_RESULTS absent close—worker outputs only. Pod E not audited.

## Endpoints valid (w5 independent)
C0 n9bestR2 R2=.006290758767,Rphi=.516431574789,D39,RJ−.020822570100,Rfull.003175785; C1 n9Rphimin R2=.261451487652,Rphi=.429682791149,D41,RJ.202629573138,Rfull−.047144443; both K343/342 hit/exact P9. Prior n9 minima remain C0 R2 min .006290758767,C1 Rphi min .429682791149.

## w3 mixture theory valid formulas; reference average NOT mixture value
P9 convex; p=Σw_a p_a stays P9. m=p^TWp=theta^-9Σw²+2Σc_ab w_aw_b cross terms; target=(ln1/u/m)p^T(WoA)p cross terms included; K_x(y)=p_yW_xy/m with cross transitions; support subset≤3; R2=RJ+Σgaps. NO convexity/concavity theorem along weights; same-K interior above tied vertices is evidence only; endpoints/weighted averages do not determine interior. Half weighted average endpoints R2=.133871123209,Rphi=.473057182969 is REFERENCE linear interpolation only, NOT actual mixture; my average matches exactly but w3 says actual may differ above/below. No numerical distinct-K mixture evaluated by w3.

## w4 single-coset scan valid sampled same-K, no improvement/negative
tested3078 (16.64s) C0 coset shifts: lower_R2_count0,lower_phi_count0,improvement_candidates[]; bestR2 at eps1e−5 .006311023178 > baseline .006290758767; bestRphi .516487096770 > C0 .516431574789; supports[0,154]/[0,193],weights[.99999,1e-5]. Small same-K C0 coset mixtures raise R2/Rphi; no drop/negative; not distinct-K general mixture.

## w1/w2 distinct-K mixtures — NO results at close; w2 same-K log only
w1_mixture_eval/outputs EMPTY only scripts; no pair curves/distinct-K weights/mixture values. w2_mixtures_opt/outputs only cosets_search.log (no summary JSON): KEY C0 vertex R2=.006290758767102167,Rphi=.5164315747914952,RJ−.02082257009973354,Rfull.003175784868793885; pair midpoints done evals[343] bestI R2/Rphi both baseline at{0:1.0} sec1.4—same-K C0 cosets only. NO distinct-K multi-crystal evaluator/grid/SLSQP output/final weights/minima. No mixture drop below n9 or R2/Rphi≤0 verified.

## w5 early incomplete
verify pass FALSE,audit_complete FALSE,core_checks_pass TRUE: C0/C1 baselines independently recomputed/verified; reason early no Phase37 w1 mixture evaluator/witness,w2/w4 optimized mixtures or w3 theory at audit time; discrepancies no worker mixture outputs. Later w3 theory/w4 coset scan/w2 same-K log appeared; NO distinct-K mixture outputs; w5 not updated. No final PASS/cert.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p37_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p37_receipts.{json,out}, phase37_pods_poll.log.

**Bottom line:** C0/C1 baselines verified; w3 mixture formulas valid/P9 convex/cross terms, NO convexity theorem; half weighted average .133871/.473057 is reference only NOT mixture. w4 3078 same-K C0 cosets no improvement (best R2 .006311023178>baseline,bestRphi .51648709677>C0); small mixtures raise. w2 log same-K vertex R2 .006290758767/Rphi .516431574791,pair midpoints343 best vertex{0:1.0}; w1 outputs empty. NO distinct-K mixture results/final weights/minima; no drop below n9/no R2/Rphi≤0. w5 early pass false/incomplete/core true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
