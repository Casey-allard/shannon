# c7-v-w3 — Phase-40 independent adversarial audit: w4 alt greedy SUCCEEDED new general systematic cover residual0 explicit14 columns BUT NO R2/Rphi/D-trie metric evaluation; w2 swaps best R2 .840675/Rphi1.395717 improved general baseline but far above n21 direct/n9 minima; w3 strategy valid; w1 no output; w5 early incomplete; no evaluated drop/negative/no Θ proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-190`.
**Write scope:** `runs/phase40/pod_v_verify/c7-v-w3/` only (phase0–39 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase40 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE40_RESULTS absent close—worker outputs only. Pod E not audited.

## w4 alt greedy SUCCEEDED new general cover — metrics UNEVALUATED
A_size78124; seed20261240,pool16000; best_residual0,wall35.678s; residual_counts[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]. Chosen14 columns [[0,0,4,0,0,0,0],[0,0,5,0,0,0,0],[0,0,2,0,2,0,0],[0,0,0,0,4,0,0],[0,0,6,0,6,0,3],[0,0,0,0,0,0,5],[5,0,3,0,1,0,6],[3,0,2,0,6,0,0],[3,5,0,0,4,0,0],[6,4,2,0,5,0,1],[1,6,2,0,6,5,5],[2,6,6,0,0,3,5],[1,0,4,4,1,5,1],[2,1,0,2,2,4,6]]. Explicit systematic G=[I7|C14] cover of D7\{0}. HOWEVER output ONLY cover columns/residuals—NO R2/Rphi/D-trie metrics evaluation; no new R2/Rphi value/drop/negative verified from w4.

## w2 perm/sign/swap log only
Baseline general G D9533 R2 1.0823178600289118,Rphi1.5945807386885908,RJ .7866850631950673,Rfull−.9278915730253501,Ea8.334282935660704; sign flip diffs−8.9e−16/+8.9e−16 invariant. swaps done evals211 sec41.4 bestR2 .8406751346764949,bestPhi1.3957174116133215; random done evals241 same best sec47.1. Improved general G baseline1.0823/1.5946 but STILL FAR ABOVE n21 direct best .050201623218/Rphi1.011856245252 and n9 minima .006290758767/.429682791149; no R2/Rphi≤0/no drop toward n9; log only/no final summary JSON/cert.

## w3 cover strategy valid
Universe U0=D7\{0}=78124; first-column max31250; residual seq[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]; increments[31250,31250,6250,6250,1250,1250,250,250,50,50,10,10,2,2]; sum78124; residual reconstructed exactly. w1 pool12000(8000 dense+4000 sparse) residual0 after14; old w4 pool~330 residual226/228/local222. Pool diversity/high marginal late critical; first-step loss6250 propagates; recommend multi-column/backtracking/SAT/structured seeds. R2/Rphi order-dependent; D/Rfull/target perm-invariant. No new metrics/all-n proof.

## w1/w5
w1_more_covers outputs EMPTY only script/running; no additional cover/metrics/drop/counterexample. w5 early pass FALSE,audit_complete FALSE,core_checks_pass TRUE: known Phase39 baselines only; reason no Phase40 w1/w2/w4 general hitting/optimized-order outputs at audit time; discrepancies no Phase40 worker outputs. Later w4 cover/w2 log appeared but w4 no metrics; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p40_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p40_receipts.{json,out}, phase40_pods_poll.log.

**Bottom line:** w4 alt greedy succeeded new general cover residual0 explicit14 cols(seed20261240,pool16000,wall35.68s) BUT NO R2/Rphi/D-trie metrics evaluated—no new R2/Rphi drop/negative verified from w4. w2 swaps211/random241 bestR2 .840675134676/bestPhi1.395717411613 improved general baseline1.0823/1.5946 but far above n21 direct .050201623218/1.011856245252 and n9 .006290758767/.429682791149; no R2/Rphi≤0,log only. w3 strategy residual/increments sum78124 exact; w1 empty/running. w5 early incomplete/core baseline only. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
