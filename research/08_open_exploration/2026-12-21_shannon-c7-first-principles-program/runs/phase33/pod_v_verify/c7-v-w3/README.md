# c7-v-w3 — Phase-33 independent adversarial audit: exact u1 bracket verified; 4-moment G4 numerically certifies baseline R2>0 (.006287979784) float64 only; G5 raw overestimates actual by 3.066e−8 rounded inputs not exact; w1/w2/w3 interval certs absent/running; w5 early incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-169`.
**Write scope:** `runs/phase33/pod_v_verify/c7-v-w3/` only (phase0–32 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase33 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE33_RESULTS absent close—worker outputs only. w1_exact_field/w2_g3_interval/w3_barG_interval outputs EMPTY at close (scripts only/running); Pod E exists not audited.

## Exact u1 isolation VALID
Independent Fraction check: P=x³−2x²−x+1; a=554958132087/1e12,b=554958132088/1e12 width1e−12; P(a)>0,P(b)<0; P'(a),P'(b)<0; P''(b)=6b−4<0 → unique root; P(1)=P(−1)=−1 → irreducible. Matches w5 core_checks_pass true. Constant isolation only.

## w4 4-moment quartic G4 — CONDITIONAL NUMERICAL baseline cert
sumG4=.0271105498832693 vs actual gap .027113328867 residual2.7789837e−6; R_J+sumG4=.006287979784 POSITIVE; sum max dual dense violations1.1589379e−7 subtract still ~.006287864 positive. Rounded atom sum_g .027113359526 differs actual3.066e−8. Levels residual:1 0;2 1.384e−6;3 2.75e−10;5 1.425e−6. HiGHS/quartic float64 baseline only; no exact/interval cert.

## w4 5-moment G5 — CAUTION raw overestimate, not exact
Raw sumG5=.0271133595288 EXCEEDS actual gap .027113328867 by3.06618e−8; R_J+sumG5=.006290789429 exceeds actual R2 .006290758767 by3.066e−8; impossible for valid lower bound; due rounded 6-decimal atom probabilities. w4 README acknowledges within rounded-atom error~3e−8/numeric; G5 level3 max violation5.07e−8. Raw G5 not valid exact comparison/exact R2 match; no interval cert.

## Interval certificates w1/w2/w3 — NO OUTPUTS at close
w1_exact_field/outputs,w2_g3_interval/outputs,w3_barG_interval/outputs EMPTY; only scripts running. No rational interval moments/log/exp/G3/barG enclosures produced/audited; no distribution-free/uniform all-n interval cert established. w5 verify pass FALSE,audit_complete FALSE,core_checks_pass TRUE: exact u1 isolation verified but no w1/w2/w3 cert or w4 output at its run. w4 output later appeared not re-audited; discrepancy stale for w4 only; interval certs absent.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p33_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p33_receipts.{json,out}, phase33_pods_poll.log.

**Bottom line:** exact u1 bracket valid constant. w4 G4 sum .027110549883, residual2.779e−6,RJ+G4=.006287979784>0; dual violations1.159e−7 subtract still positive → float64 baseline cert only. G5 raw sum .027113359529 exceeds actual gap by3.066e−8 rounded inputs; RJ+G5 exceeds actual R2 by3.066e−8 → not valid exact lower bound/exact match. w1/w2/w3 interval outputs absent/running; w5 early pass false/incomplete (core u1 true; w4 flag stale). No rigorous interval/distribution-free all-n cert; no R2/Rphi≤0; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
