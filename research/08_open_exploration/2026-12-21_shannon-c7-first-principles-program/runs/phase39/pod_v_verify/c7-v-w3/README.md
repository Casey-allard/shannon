# c7-v-w3 — Phase-39 independent adversarial audit: w3 cover theory valid, brief expected random bad 233→703.067469; w4 greedy/local FAILED residual222, no new hitting K/R2/Rphi; w2 baseline log only; w1 outputs absent/running; w5 early incomplete; no Θ(C7) proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-187`.
**Write scope:** `runs/phase39/pod_v_verify/c7-v-w3/` only (phase0–38 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase39 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE39_RESULTS absent close—worker outputs only. Pod E not audited.

## w3 cover theory valid; brief expected bad corrected
U nonzero F7^7=823542; any nonzero column covers exactly2*7^6=235298=2/7. Expected random bad after21 cols=823542*(5/7)^21=703.067468927—brief approx233 WRONG,w3 correct/my exact. Expected bad k1,7,14,21,28=[588244.286,78124.905,7411.281,703.067,66.696]. Systematic first7 e_i leave D7\{0}=78124; remaining14 cols[2I,3I] cover it; direct sum [I7|2I7|3I7] uncovered0,hitting True. Local moves GL7 rows invariant; column perms hitting invariant/R2,Rphi,RJ order-dependent; sign flip c_j→−c_j automorphism; general scaling not preserve{3,4}; column replacement local. No general random/greedy K built by w3.

## w4 random greedy/local repair valid negative FAILED
bad_set_size78124; greedy trial residuals226,228,...; local_best_residual222; greedy_best_residual_bad222; new_hitting_from_random_greedy False. NO new general hitting K constructed/evaluated; NO new R2/Rphi values from greedy. w4 verified known n21 direct best hitting_all823542 True R2 .050201623218,Rphi1.171275675179,RJ−.015467806,Rfull.099518007; shear baseline R2 .093832728623; no drop/negative.

## w2 baseline log only
run.log: n12best D121 R2 .043910864451,Rphi .654844100371,RJ .005354764; direct baseline D4719 R2 .050201623218,Rphi1.171275675163,RJ−.015467806187,Rfull.099518007026. No new shear/general candidate/minimum/drop/negative output; no summary JSON.

## w1 general covers NO output at close
w1_general_covers outputs EMPTY; only scripts/process running. No general 7D hitting K from greedy/random covers; no general MITM D-trie R2/Rphi/drop/counterexample.

## w5 early incomplete
pass FALSE,audit_complete FALSE,core_checks_pass TRUE: known Phase36 n21 baselines only; reason no Phase39 w1/w2/w4 general/shear generator or hitting/candidate outputs at audit time; discrepancies no Phase39 general/shear outputs unaudited. w2 log/w4 failure later appeared; no general hitting K; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p39_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p39_receipts.{json,out}, phase39_pods_poll.log.

**Bottom line:** No general n21 hitting K produced. w3 cover theory valid expected bad703.067469 (brief233 wrong),systematic direct sum hitting; w4 greedy/local failed residual222>0,no new K/R2/Rphi,known n21 direct best .050201623218/1.171275675179,shear .093832728623 only. w2 baseline log only; w1 outputs empty/running. No new general R2/Rphi drop below n9 .006290758767/.429682791149,no R2/Rphi≤0 verified. w5 early incomplete/core true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
