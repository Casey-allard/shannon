# c7-v-w3 — Phase-30 independent adversarial audit: n9 fixed-K all-9! order DP reproduced (R2 .006290758767, Rphi .464045191372 positive; RJ negative); no R2/Rphi counterexample; no Pod S n15 outputs; w5 final verify malformed JSON; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-160`.
**Write scope:** `runs/phase30/pod_v_verify/c7-v-w3/` only (phase0–29 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase30 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE30_RESULTS absent close—worker outputs only. **NO Pod S n15 outputs/files** (n9 local optimization only); Pod E n15 not audited.

## n9 baseline K exact all-9! order DP — independently reproduced
Baseline K rows [4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]; D=Kperp∩D9 size39,Z2.41597735261586. My independent 512-subset DP matches w1 to1e−12: R2 min .006290758767 at identity order POSITIVE (no order lowers baseline R2); R_phi min .464045191372 at order[6,1,0,2,3,4,5,7,8] POSITIVE (below baseline .516431575 but above n9 best .429682791); R_J min −.020822570100 NEGATIVE, max .437852308674; R_full invariant .003175784869 positive; H−L .882103906111. w1 random5000 orders same minima; all512 sign flips invariant maxdiff0. Fixed baseline K only.

## w2 edits/Rphi hillclimb; w3 analysis
162 single-entry edits all rank3,41 hitting; best R2 remains baseline .006290758767; best single Rphi .4770951150; R2 hillclimb5184 evals steps0 no improvement;300 multiedit trials0 improvements; Rphi hillclimb12 basis tries best .472840297436 positive (R2.213198690,RJ.126981558,Rfull−.124882544,D43), >w1 perm min .4640451914 and >n9 best .4296827911. Rfull single best−.107202747. w3 baseline/200 random orderings/Jensen gaps no lower. No negative R2/Rphi.

## w4 independent strong search
tested13909 (17.22s), negative_R2_count0, lower_than_baseline_R2_count0; best R2 baseline .006290758767 positive; best Rphi .429682791149 positive at K[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] (R2.261451488,RJ.202629573,Rfull−.047144443). No R2/Rphi≤0; sampled only.

## w5 final audit artifact — MALFORMED strict JSON
verify_phase30_audit.json invalid leading-dot number .464045191372 at line23 "expected_Rphi":.464045191372; json.load JSONDecodeError line23 col233 char1411. Raw text markers pass:true,audit_complete:true,discrepancies[]; earlier verify pass:false/incomplete before w1/w2/w4 outputs; valid phase30_audit.json baseline-only pass:true phase28_files. Final PASS text-only/not machine-parseable; substance corroborated by my independent DP.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p30_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p30_receipts.{json,out}, phase30_pods_poll.log.

**Bottom line:** n9 baseline fixed-K all9! order DP reproduced: R2 min .006290758767 positive, Rphi min .464045191372 positive, RJ min−.020822570100 negative,max.437852308674,Rfull invariant .003175784869 positive. w2/w4 local searches positive R2/Rphi (w4 bestR2 baseline .006290758767,bestRphi .429682791149). NO Pod S n15 outputs; w5 final verify malformed JSON (.464045191372 leading dot) though text pass true. No R2/Rphi counterexample/proof/cert; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
