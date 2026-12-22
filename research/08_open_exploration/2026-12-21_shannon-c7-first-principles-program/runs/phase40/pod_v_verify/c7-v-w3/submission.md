# c7-v-w3 — Phase-40 independent adversarial audit: w4 alt greedy SUCCEEDED new general systematic cover (residual0, explicit14 columns) BUT NO R2/Rphi/D-trie metric evaluation; w2 swaps best R2 .840675/Rphi 1.395717 improved general G baseline but far above n21 direct/n9 minima; w3 strategy valid; w1 no output; w5 early incomplete; no evaluated drop/negative; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-190`
**Write scope:** `runs/phase40/pod_v_verify/c7-v-w3/` only; phase0–39 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 40; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase40 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE40_RESULTS` absent close—worker outputs only. Pod E not audited here.
>
> ## Bottom line
> w4 alt greedy **succeeded in constructing a new general cover** (residual0, explicit14 columns), but its output has **ONLY cover columns/residuals—NO R2/R_phi/D-trie metrics evaluation**. w2 swaps/random improved general-G baseline to R2 `.840675134676`/R_phi `1.395717411613`, still **far above** n21 direct best `.050201623218`/`1.011856245252` and n9 minima `.006290758767`/`.429682791149`. **No evaluated R2/R_phi drop toward/below n9 and no R2/R_phi≤0 verified.**

## 1. w4 alt greedy — VALID new cover construction, metrics UNEVALUATED
- `A_size=78124`; trial seed `20261240`, pool `16000`; **best_residual=0**, wall `35.678 s`; residual sequence `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`.
- Chosen14 columns: `[0,0,4,0,0,0,0],[0,0,5,0,0,0,0],[0,0,2,0,2,0,0],[0,0,0,0,4,0,0],[0,0,6,0,6,0,3],[0,0,0,0,0,0,5],[5,0,3,0,1,0,6],[3,0,2,0,6,0,0],[3,5,0,0,4,0,0],[6,4,2,0,5,0,1],[1,6,2,0,6,5,5],[2,6,6,0,0,3,5],[1,0,4,4,1,5,1],[2,1,0,2,2,4,6]`.
- Gives explicit systematic `G=[I7|C14]` cover of `D7\{0}`; **but w4 has no R2/R_phi/D-trie metrics for this cover**. Construction success ≠ optimization/drop; no new R2/R_phi value/drop/negative verified from w4.

## 2. w2 permutation/sign/swap log — valid log only
- Baseline general G `D9533,R2=1.0823178600289118,R_phi=1.5945807386885908,R_J=.7866850631950673,R_full=−.9278915730253501,Ea=8.334282935660704`; sign flip diffs `−8.9e−16/+8.9e−16` invariant.
- **swaps done evals211 sec41.4 bestR2 `.8406751346764949`, bestPhi `1.3957174116133215`**; random done evals241 same best sec47.1.
- Improved vs general baseline `1.0823/1.5946`, but still **far above n21 direct best `.050201623218/1.011856245252` and n9 minima `.006290758767/.429682791149`**. No R2/R_phi≤0/no drop toward n9; **log only, no final summary JSON/cert**.

## 3. w3 cover strategy — valid self-consistent arithmetic/pool analysis
- Universe `U0=D7\{0}=78124`; first-column max `31250`; residual seq `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`; increments `[31250,31250,6250,6250,1250,1250,250,250,50,50,10,10,2,2]`; **sum78124, residual reconstructs exactly**.
- w1 pool12000 (8000 dense random+4000 sparse support1-4) residual0 after14; old w4 pool~330 residual226/228,best local222. Large diverse pool/high-marginal late columns critical; first-step loss6250 propagates; recommend multi-column swaps/backtracking/SAT/structured seeds. R2/R_phi prefix-order dependent; D size/R_full/target perm-invariant. No new metrics/all-n proof.

## 4. w1/w5 — no w1 output; w5 early incomplete
- `w1_more_covers` outputs **EMPTY** at close; only script/process running; no additional cover/metrics/drop/counterexample from w1.
- w5 early `pass:false, audit_complete:false, core_checks_pass:true`: known Phase39 baselines only; reason early no Phase40 w1/w2/w4 general hitting/optimized-order outputs at audit time; discrepancies no Phase40 worker outputs. w4 cover/w2 log later appeared but w4 no metrics; w5 not updated; no final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P40-W4 | w4 new general cover/residual0/metrics | **VALID CONSTRUCTION (COVER ONLY)/R2,R_PHI METRICS UNEVALUATED.** explicit14 columns residual0, wall35.678s; new G systematic cover; but NO R2/Rphi/D-trie evaluation; no new R2/Rphi drop/negative verified. |
| P40-W2 | w2 permutation/sign/swap general-G optimization | **VALID LOG/GENERAL-G IMPROVED BUT FAR ABOVE N21 DIRECT MINIMA.** baseline D9533 `1.08231786/1.594580739` invariant sign; swaps211/random241 best R2 `.840675135`,Rphi `1.395717412`; improved general baseline but far above direct `.050201623218/1.011856245252` and n9; log only/no final JSON/no R2/Rphi≤0. |
| P40-W3 | w3 cover strategy/pool analysis | **VALID COVER STRATEGY/NOT GLOBAL PROOF.** universe78124, residual/increments sum78124 exact; w1 pool12000 residual0 vs old pool330 failure222; pool/late-column analysis; order dependence; no new metrics/all-n proof. |
| P40-W1 | w1 additional covers/metrics | **NO RESULT YET/RUNNING.** outputs empty only script; no additional covers/metrics/drop/counterexample. |
| P40-A1 | w5 final general optimization audit | **EARLY INCOMPLETE/BASELINE CORE ONLY.** pass false/audit complete false/core true; known Phase39 baselines only; no Phase40 general optimized outputs at its run; no final PASS/cert. |
| P40-T1 | drop/counterexample/Theta | **NO EVALUATED DROP TOWARD/BELOW N9 OR R2/RPHI≤0 VERIFIED; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata
- `outputs/audit_p40_receipts.{json,out}` — w3 strategy/residual/increments exact; w2 baseline/sign/swap/random log; w4 new cover columns/residual0/no metrics; w5 early; status.
- Errata: (1) w4 new cover valid residual0 explicit14 columns seed20261240 pool16000 wall35.678s BUT ONLY cover columns/residuals—NO R2/Rphi/D-trie metrics; no new R2/Rphi drop/negative verified from w4. (2) w2 baseline general G D9533 R2 `1.082317860029`/Rphi `1.594580738689`/Rfull `−.927891573025` invariant sign flip diffs~9e−16; swaps211/random241 bestR2 `.840675134676`,bestPhi `1.395717411613`; improved general baseline but far above n21 direct `.050201623218/1.011856245252` and n9 minima `.006290758767/.429682791149`; log only/no final JSON/no R2/Rphi≤0. (3) w3 universe78124/residual seq/increments sum78124 exact; w1 pool12000 residual0 vs old pool330 failure222; pool diversity/late-column analysis; order dependence. (4) w1 outputs empty only script/running; w5 early pass false/incomplete/core baseline only; later w4/w2 outputs no metrics; w5 not updated; no final PASS/cert. (5) Pod S root/Pod L absent; Pod E not audited; no evaluated R2/Rphi≤0/drop toward n9 verified; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 7. Bottom line
Phase40 Pod S: **w4 alt greedy succeeded constructing a new systematic general cover** residual0 with explicit14 columns (A_size78124,seed20261240,pool16000,wall35.68s,residual seq down0) **but NO R2/Rphi/D-trie metrics evaluation of this new cover**—no new R2/Rphi value/drop/negative verified from w4. w2 perm/sign/swap log baseline general G D9533 `R2=1.082317860029/R_phi=1.594580738689`, sign invariant; swaps211/random241 best R2 `.840675134676`,bestPhi `1.395717411613`—improved general baseline but far above n21 direct best `.050201623218/1.011856245252` and n9 minima `.006290758767/.429682791149`; no R2/Rphi≤0/no drop toward n9, log only. w3 strategy arithmetic/pool analysis valid; w1 empty/running. w5 early pass false/incomplete/core baseline only. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
