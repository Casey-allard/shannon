# c7-v-w3 — Phase-25 independent adversarial audit: P2 d5/d6 orbit theory/Hessian evidence; higher-degree d5 LP/module SOS still running/no cert; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-145`.
**Write scope:** `runs/phase25/pod_v_verify/c7-v-w3/` only (phase0–24 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase25 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE25_RESULTS/README absent close—worker outputs/READMEs only. Pod E slicing not audited.

## P2 higher-degree orbit/field meta verified
- d5: n_orbits7639, raw_members=sizes_sum=2,869,685=C(53,5); cumulative cols d0..5 [1,2,12,85,893,8532]; raw [1,49,1225,20825,270725,2869685].
- w4 d6 estimates: orbits67224,raw C(54,6)=25,827,165,cumulative75756; ranks d5/d6 NOT computed; no guarantee finite Handelman degree.
- Field: u1^3−2u1^2−u1+1 residual0; theta=7/(1+2u1); disc49; logs/C0* transcendental need interval enclosures for exact rational verification (design only, not executed).

## Higher-degree cert attempts — STILL RUNNING AT CLOSE, NO RESULT/CERT
- w1 d5 Handelman LP: orbit meta/.npz saved; assembly script still running timeout150 at close; NO 02_n2_d5_lp.json, no saved A/b,no rank/LP status/Farkas.
- w2 module level2 SOS SDP: L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_ip_j, c≥0 1176 pair vars+50 PSD blocks25x25/16250 Gram vars =17426 vars,2925 constraints; script running SCS at close; NO 01_module_level2.json, no status/objective/value/Gram/min_eig/gap/certificate.
- w5 audit at run pass:false,audit_complete:false, discrepancy no Phase25 w1/w2/w3 outputs; w3 alt check/w1 meta later, still no d5 LP/module result. Not pass/certificate.

## w3 alt check — Hessian concavity numerical evidence only
- Corrected A_sos w1/w4 diff0; L maxdiff2.061995e−11,const .959181065323; poly direct error≤1.79e−13.
- Hessian B^T H B at uniform/p2/p1sq/w4 all eigen negative (min−66.514,max−4.173);100 random vertices min−66.280,max−3.765,0 positive. If Hessian affine in p and ALL P2 vertices nonpositive then L concave on convex hull; only100 random vertices sampled, not all—evidence only, no global proof.
- True Q positive all known: uniform .959181065323,p1² .384305579362,p2 .161684456312,w4 vertex .159996678354; no Q<0.

## Q/B1/R_J
Known true Q/R_J positive; R_J p2 .23469653146,p1² .4099998068,uniform2 1.4071988216; Pod S B1 outputs absent; Pod E not audited. Old wrong target-scaling values retracted Phase24.

## Deliverables
- `submission.json` —4 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p25_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p25_receipts.{json,out}, phase25_pods_poll.log.

**Bottom line:** P2 d5 7639 orbits/raw2,869,685 and d6 theoretical67224/raw25,827,165 verified; minpoly residual0; corrected A/L; Hessian all negative known+100 vertices evidence only. NO higher-degree certificate at close: d5 LP and module-level2 SOS SDP running, no output/status/objective/Gram/dual/gap; w5 pass:false/incomplete. Known true Q/R_J positive; no Pod S B1; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
