# c7-v-w3 — Phase-24 independent adversarial audit: corrected P2 target scaling/old bug verified; corrected SOS SDP solved numerically INFEASIBLE (CLARABEL+SCS), no Gram/Farkas/certificate; true Q/R_J positive; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-142`
**Write scope:** `runs/phase24/pod_v_verify/c7-v-w3/` only; phase0–23 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 4 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 24; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase24 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE24_RESULTS`/README absent at close—worker outputs/READMEs only. Pod E B1/R_J work not audited by this role.
>
> ## Target-scaling correction independently verified; old Phase-23 bug diagnosed exactly
> - Uniform `u=1/49` satisfies **`W2u=θ^-2·1=.0908519722822`** (residual `3.33e−16`), **not** `θ²/49=.224631`; W2 rank25/dim24, nullspace B valid. Lead’s note about wrong `Wu` was mistaken; the Phase-23 face/nullspace was valid—only `A1/Tcoef` was wrong.
> - Old `A1=M7−I=u1·A_ind` (weighted adjacency) ⇒ **`T_old=u1·T_true`**, **`L_old=L_true+(1−u1)·T_true`**; ratio `T_old/T_true=1/u1=1.8019377358`, `1−u1=.4450418679`.
> - Verified values:
>
> | point | L_true | L_old(wrong) | T_true |
> |---|---:|---:|---:|
> | uniform | **.959181065323** | 1.234902060482 | .619539452439 |
> | p1² | **.384305579362** | .507012966071 | .275720995159 |
> | p2 | **.161684456312** | .263384915845 | .228518858260 |
> | w4 support23 vertex | **.159996678354** | .308676070880 | .334079562499 |
>
> My `audit_p24_receipts.py` independently checks W2u, ratios, diffs, and all four rows. Old Phase-23 L values are retracted as true-Q evidence.
> - Corrected arrays **w1/w2/w4 consistent:** A shape `2925×16250`, nnz **391950**; L len2925, const `.959181065323`, range `[−59.6910656205, 65.9487260089]`; w4 polynomial direct identity errors ≤`1.6e−15`. w5 `pass:true`, discrepancies empty.
>
> ## Corrected P2 SOS/SDP — solved numerically INFEASIBLE by both CLARABEL and SCS; no Gram/Farkas/certificate
> - w1 saved `A_sos_trueP2.npz`/`Lcoeff_trueP2.npy` and **actually ran** CVXPY CLARABEL (max_iter500,tol1e-8) then SCS (eps1e-7,max_iters100000). Both returned **status infeasible, value inf**: CLARABEL 145.6 s, SCS 25.3 s. No optimal/optimal_inaccurate, so no Gram `.npz`, min-eig, residual, or dual/Farkas was produced.
> - w2 original SCS timed out ~150 s with only corrected values/A/L; new `02_solve_sdp_fast.py` (timeout120) running at close; no output JSON/Gram.
> - **Numerical infeasibility of the level-1 quadratic-module SOS ansatz** (σ0+Σp_iσ_i, σ_i quadratic SOS; 50 blocks 25×25, 16,250 Gram vars, 2925 constraints); no primal certificate, no PSD Gram, no Farkas dual. It does **not** prove L<0 or Q<0 and is not an exact/global proof. True numeric sample L positive (`uniform .959181065323`, p1² `.384305579362`, p2 `.161684456312`, w4 vertex `.159996678354`) is not a proof. Old wrong-scaled numeric values are retracted as SOS evidence.
>
> ## Q / R_J / B1 in Pod S
> - True Q positive: uniform `.959181065323`, p1² `.384305579362`, p2 `.161684456312`, w4 support23 vertex **`.159996678354`** (below p2, positive); R_full `.226431399>0`. No `Q<0`/`R_full≤0`.
> - Known P2 R_J positive: p2 `.2346965314568`, p1² `.4099998068`, uniform2 `1.40719882157`.
> - **No Pod S B1 outputs found in audit;** no B1 proof/counterexample from Pod S; Pod E B1/R_J analytic work not audited here. No global Q/R_J proof.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P24-C1 | corrected P2 target scaling/old bug/A,L arrays | **VALID CORRECTION/ARRAYS.** W2u=θ^-2 verified; old A1=u1A_ind ⇒ T_old=u1T_true,L_old=L_true+(1−u1)T_true; all four values/diffs verified; corrected A/L w1/w2/w4 consistent; old wrong L values retracted. |
| P24-S1 | corrected SOS SDP certificate/Gram/gap | **SOLVED NUMERICALLY INFEASIBLE (CLARABEL+SCS); NO CERTIFICATE.** w1 CLARABEL inf 145.6s, SCS inf25.3s; no Gram/PSD/residual/Farkas dual; level-1 ansatz numerically infeasible, not Q<0 proof; w2 timeout/fast running. |
| P24-Q1 | Q/R_J/B1 | **VALID KNOWN POSITIVE/NO PROOF.** True Q positive incl w4 vertex `.159996678354` below p2; R_J known positive; no Pod S B1 outputs; no negative/counterexample; no global proof. |
| P24-T1 | Pod S root/Pod L/Theta | **Pod L ABSENT; Pod S root absent at close; NO Θ(C7) PROOF.** no corrected SDP certificate/exact rational/global proof; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p24_receipts.{json,out}` — W2u/rank; old bug ratios; all four true/old values; corrected A/L shape/const/range; solver-file status; w5 pass/discrepancies.
- `outputs/phase24_pods_poll.log`; inherited receipts.
- Pod S w1 `A_sos_trueP2.npz`/`Lcoeff_trueP2.npy`/script, w2 `01_corrected_values.json`/`A_sos_corrected.npz`/`Lcoeff_corrected.npy`/scripts, w3 `01_true_p2_validation.json`, w4 `01_corrected_P2_poly.json`/`A_sos_corrected.npz`/`Lcoeff_corrected.npy`/README, w5 `phase24_audit.json`/`verify_phase24_audit.json`/README.

## 3. Errata / scope notes
1. **Old Phase23 w2 target bug:** A1=M7−I=u1A_ind ⇒ T_old=u1T_true,L_old=L_true+(1−u1)T_true; old L values uniform1.234902,p1² .507013,p2 .263385 wrong; true .959181/.384306/.161684, w4 vertex .159997. Lead Wu=θ²/49 wrong; W2u=θ^-2=.090852, face valid. Corrected arrays w1/w2/w4 consistent.
2. **Corrected SDP solved numerically infeasible:** w1 CLARABEL status infeasible inf145.6s + SCS status infeasible inf25.3s; no Gram/PSD/residual/Farkas dual; numerical infeasibility of level-1 ansatz only, not L<0 proof. w2 original timeout/fast running no output. Numeric true sample L positive only.
3. **Q/R_J known positive:** true Q values positive incl below-p2 w4 vertex .159996678; R_J p2 .234697/p1² .41/uniform2 1.4072; no Pod S B1 outputs; Pod E not audited; no global proof/counterexample.
4. **Scope:** Pod S root PHASE24_RESULTS absent at close; Pod L absent; w5 pass true covers corrected values/old bug, phase24_files empty because no SDP output; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase24 Pod S correctly fixes the Phase-23 n2 SDP target scaling: uniform satisfies W2u=θ^-2=.090852 (not θ²/49); old A1=M7−I=u1A_ind caused T_old=u1T_true,L_old=L_true+(1−u1)T_true; true values `.959181/.384306/.161684/.159997` verified, corrected A/L arrays consistent. **Corrected SOS/SDP was actually solved by w1: CLARABEL and SCS both returned infeasible; no Gram/PSD/Farkas/certificate**, numeric samples only. True Q/R_J known positive; no Pod S B1 outputs; Pod E B1 not audited. Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
