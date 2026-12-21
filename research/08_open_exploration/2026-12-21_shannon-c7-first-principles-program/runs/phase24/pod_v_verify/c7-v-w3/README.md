# c7-v-w3 — Phase-24 independent adversarial audit: corrected P2 scaling/old bug verified; corrected SOS SDP solved numerically INFEASIBLE (CLARABEL+SCS), no Gram/Farkas/cert; true Q/R_J positive; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-142`.
**Write scope:** `runs/phase24/pod_v_verify/c7-v-w3/` only (phase0–23 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase24 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE24_RESULTS absent close—worker outputs only (w1–w5). Pod E B1/R_J not audited here.

## Corrected target scaling/old bug independently verified
- uniform u=1/49: W2u=theta^-2 1=.0908519722822 residual3.33e−16; W2 rank25/dim24; B nullspace valid. Lead Wu=theta²/49 incorrect; face valid; only A1/Tcoef wrong.
- old A1=M7−I=u1*A_ind ⇒ T_old=u1*T_true; T_old/T_true=1/u1=1.8019377358; L_old=L_true+(1−u1)T_true; 1−u1=.4450418679.
- true vs old L: uniform .959181065323 vs1.234902060482; p1² .384305579362 vs.507012966071; p2 .161684456312 vs.263384915845; w4 vertex .159996678354 vs.308676070880. My independent audit checks all.
- corrected arrays w1/w2/w4 consistent: A shape2925×16250 nnz391950; L len2925 const .959181065323,range[−59.6910656205,65.9487260089]; w4 poly direct errors≤1.6e−15; w5 pass true/discrepancies empty. Old wrong L values retracted as true-Q evidence.

## Corrected P2 SOS/SDP — w1 solved numerically INFEASIBLE; no certificate
- w1 A_sos_trueP2/L saved; CLARABEL(max_iter500)+SCS script actually ran: both status infeasible,value inf: CLARABEL145.6s,SCS25.3s; no 01_corrected_sos_p2? it exists with these statuses; no Gram/min_eig/residual/Farkas.
- w2 SCS timeout~150s only values/A/L; 02_solve_sdp_fast still running/no output at audit.
- Numerical infeasibility of level-1 quadratic-module SOS ansatz (50 blocks25x25,16250 Gram vars,2925 constraints) only; does NOT prove L<0/Q<0; no exact/global proof/certificate. Numeric true sample L positive uniform.959181065323,p1².384305579362,p2.161684456312,w4vertex.159996678354.

## Q/R_J/B1
True Q positive incl w4 support23 vertex .159996678354 below p2 .161684456312; Rfull .226431399>0; known R_J p2 .2346965314568,p1² .4099998068,uniform2 1.40719882157 positive. No Pod S B1 outputs found; Pod E B1 not audited; no Q<0/R_J<=0/global proof.

## Deliverables
- `submission.json` —4 candidates,4 errata.
- `submission.md` — full report.
- `scripts/` — audit_p24_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p24_receipts.{json,out}, phase24_pods_poll.log.

**Bottom line:** Phase24 corrects P2 SDP target scaling (T_old=u1T_true,L_old=L_true+(1−u1)T_true); true values .959181/.384306/.161684/.159997 and corrected arrays verified. Corrected SOS SDP solved: CLARABEL+SCS both numerically infeasible; no Gram/PSD/Farkas/certificate; not Q<0 proof. w2 timeout/fast running no output. True Q/R_J known positive; no Pod S B1; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
