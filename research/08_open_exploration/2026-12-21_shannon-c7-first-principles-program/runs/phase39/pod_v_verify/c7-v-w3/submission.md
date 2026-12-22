# c7-v-w3 — Phase-39 independent adversarial audit: w3 cover theory valid and corrects brief expected random bad 233→703.067469; w4 greedy/local repair FAILED residual222/no new hitting K/R2/Rphi; w2 log baseline only; w1 outputs absent; w5 early incomplete; no general n21 construction/drop/counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-187`
**Write scope:** `runs/phase39/pod_v_verify/c7-v-w3/` only; phase0–38 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 39; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase39 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE39_RESULTS` absent close—worker outputs only. Pod E exists not audited here.
>
> ## Bottom line
> Pod S did **not produce a general n21 7D hitting K** beyond known direct sums/shears. w3 cover theory valid and corrects the brief; **w4 random greedy/local repair failed (best residual bad 222)** with no new K or R2/Rphi values. w2 only baseline validation log; w1 outputs empty/running; w5 early incomplete. **No new R2/Rphi values for general K, no drop below n9 `.006290758767`/`.429682791149`, no R2/Rphi≤0 verified.**

## 1. w3 cover theory — VALID; brief numeric corrected
- `U=F7^7\{0}`, `|U|=823542`; any nonzero column covers exactly `2·7^6=235298=2/7` of U.
- **Expected random bad after21 cols `823542·(5/7)^21=703.067468927`**—Phase39 brief approx **233 is WRONG**; w3 and my exact numeric match. Expected bad k=1,7,14,21,28: `588244.286,78124.905,7411.281,703.067,66.696`.
- **Systematic first7 columns `e_i` leave `D7\{0}=78124`**; remaining14 columns `[2I,3I]` cover it: direct sum `[I7|2I7|3I7]` uncovered0, hitting True. Direct-sum baseline `H−L21=2.058242447593`.
- Local moves: GL7 row ops leave K/metrics invariant; column perms hitting invariant but R2/Rphi/RJ order-dependent; sign flip `c_j→−c_j` swaps3/4, automorphism preserves hitting/metrics; general scaling doesn't preserve `{3,4}`; column replacement local. No general random/greedy K built by w3.

## 2. w4 random greedy/local repair — VALID NEGATIVE, FAILED
`bad_set_size=78124`; greedy trial residuals `226,228,...`; **`local_best_residual=222`**, **`greedy_best_residual_bad=222`**, **`new_hitting_from_random_greedy=False`**. **No new general hitting K constructed/evaluated; no new R2/Rphi values from greedy.** w4 independently verified known n21 direct best `hitting_all823542=True`, `R2=.050201623218`, `R_phi=1.171275675179`, `R_J=−.015467806188`, `R_full=.099518007`; shear baseline `R2=.093832728623`; no drop/negative.

## 3. w2 shears/local — baseline log only
`run.log`: n12best D121 `R2=.043910864451,R_phi=.654844100371,RJ=.005354763912`; direct baseline D4719 `R2=.050201623218,R_phi=1.171275675163,RJ=−.015467806187,Rfull=.099518007026`. No new shear/general candidate/minimum/drop/negative output; no summary JSON.

## 4. w1 general covers — NO OUTPUT at close
`w1_general_covers/outputs` **EMPTY**; only scripts/process running. **No general 7D hitting K from greedy/random covers, no general MITM D-trie R2/Rphi values, no drop/counterexample** to audit.

## 5. w5 audit — EARLY INCOMPLETE
`pass:false, audit_complete:false, core_checks_pass:true`: known Phase36 n21 baselines only; reason early no Phase39 w1/w2/w4 general/shear generator or hitting/candidate outputs at audit time; discrepancies no Phase39 general/shear outputs unaudited. w2 log/w4 failure later appeared; no general hitting K; w5 not updated. No final PASS/certificate.

## 6. Verdicts
| id | claim | verdict |
|---|---|---|
| P39-TH | cover probabilities/systematic/direct-sum/local moves | **VALID COVER THEORY/BRIEF 233 CORRECTED TO 703.067469.** U823542; one col235298=2/7; exp21 bad703.067469; first7 e_i leave78124,14 cols[2I,3I] cover/direct sum hitting; moves classified; no general random/greedy K built. |
| P39-G1 | w4 random greedy/local repair general hitting K | **VALID NEGATIVE GREEDY FAILURE/NO NEW K OR R2-RPHI.** bad set78124; residuals226,228,...; best residual222>0; new_hitting False; no new K/R2/Rphi evaluated; known n21 baselines only; no drop/negative. |
| P39-W2 | w2 shears/local new candidates/drops | **BASELINE LOG ONLY/NO NEW CANDIDATE OR DROP.** n12best R2 `.043910864451/R_phi.654844100371`; direct `.050201623218/1.171275675163`; no new outputs/drops/negatives. |
| P39-W1 | w1 general greedy/random covers/MITM values | **NO GENERAL COVER RESULT YET/RUNNING.** outputs empty; only scripts; no general K or MITM R2/Rphi values/drop/counterexample. |
| P39-A1 | w5 final general-construction audit | **EARLY INCOMPLETE/BASELINE CORE ONLY.** pass false/audit complete false/core true; known Phase36 baselines only; no general/shear candidates at its run; no final PASS/cert. |
| P39-T1 | drop/counterexample/Theta | **NO NEW CONSTRUCTION/DROP/COUNTEREXAMPLE; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 7. Receipts / errata
- `outputs/audit_p39_receipts.{json,out}` — independent N/one-col/exp21 bad/systems; w3 theory/moves/direct-sum; w4 residual failures/new_hitting False/baselines; w2 run.log; w1 output status; w5 early.
- Errata: (1) Phase39 brief expected random bad≈233 WRONG; correct `823542·(5/7)^21=703.067468927`; w3 valid; first7 e_i leave78124,14 cols[2I,3I] direct sum hitting. (2) w4 greedy/local residuals226,228,...,best222; new_hitting False; NO new general K/R2/Rphi; known n21 direct best `.050201623218/1.171275675179`,shear `.093832728623` only. (3) w2 only run.log baseline n12best/direct; no new candidates/drops; w1 outputs EMPTY only scripts/running; no general K/MITM values. (4) w5 early pass false/incomplete/core true; known Phase36 baseline only; no general/shear candidates at its run; w2 log/w4 failure later; no general K; w5 not updated; no final PASS/cert. (5) Pod S root/Pod L absent; Pod E not audited; no R2/Rphi≤0/drop verified; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 8. Bottom line
Phase39 Pod S: **no general n21 7D hitting K produced.** w3 cover theory valid—U823542, one col235298=2/7, expected random bad21=`703.067469` (brief233 wrong), systematic first7 leave78124,14 cols[2I,3I] cover/direct-sum hitting; local move classifications. w4 greedy/local **FAILED** residual222>0,new_hitting False; no new K/R2/Rphi; known n21 baselines only. w2 baseline log only; w1 outputs empty/running. No new general R2/Rphi values, no drop below n9 `.006290758767`/`.429682791149`, no R2/Rphi≤0 verified; w5 early incomplete/core true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
