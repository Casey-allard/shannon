# c7-v-w3 — Phase-25 independent adversarial audit: P2 d5/d6 orbit theory and Hessian concavity evidence verified; higher-degree d5 LP/module-level2 SDP still running/no certificate; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-145`
**Write scope:** `runs/phase25/pod_v_verify/c7-v-w3/` only; phase0–24 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 25; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase25 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE25_RESULTS`/README absent at close—worker outputs/READMEs only. Pod E all-n slicing work not audited by this role.
>
> ## P2 higher-degree orbit counts/field — verified meta, no certificate
> - **d5:** n_orbits **7639**, raw_members=sizes_sum **2,869,685 = C(53,5)** (meta self-consistent); cumulative orbit columns d0..5 `[1,2,12,85,893,8532]`; raw monomials d0..5 `[1,49,1225,20825,270725,2,869,685]`.
> - **d6 estimates (w4):** orbits **67,224**, raw `C(54,6)=25,827,165`, cumulative columns `75,756`. **Ranks d5/d6 not computed**; no guarantee finite Handelman degree suffices.
> - Field: `u1³−2u1²−u1+1=0` residual0; `θ=7/(1+2u1)`; discriminant49 (w4). W/polynomial coefficients in `Q(u1)`, but `ln(1/u1)` and `C0*` are transcendental—exact rational verification needs interval enclosures, design only, not executed.
>
> ## Higher-degree certificate attempts — still running at close, NO result/certificate
> - **w1 d5 Handelman LP:** orbit meta/.npz saved; assembly script (orbit columns d≤5, train/test samples, HiGHS LP/Farkas/max_t) was still running with 150 s timeout at close. **No `02_n2_d5_lp.json`, no saved A/b, no rank/LP status/Farkas.**
> - **w2 module-level2 SOS SDP:** ansatz `L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_i p_j` with `c≥0` (**1176** pair vars) + 50 PSD blocks 25×25 (16,250 Gram vars) ⇒ **17,426 total vars**, 2925 constraints. Script was still running SCS at close; **no `01_module_level2.json`, no status/objective/value/Gram/min-eig/gap/certificate.**
> - **w5 audit:** at its run `pass:false`, `audit_complete:false`, discrepancy “no Phase25 w1/w2/w3 outputs present; certificate/Farkas/counterexample audit pending.” w3 alt-check and w1 d5 meta appeared later, but still no d5 LP or level2 SDP result. Do not cite w5 as pass/certificate.
>
> ## w3 alternative check — concavity numerical evidence only
> - Corrected arrays w1/w4: `A_sos` diff **0**, L maxdiff `2.062e−11`, const `.959181065323`; polynomial direct error over10 random P2 points ≤`1.79e−13`.
> - Hessian `BᵀHB` at uniform/p2/p1²/w4 vertex: all eigenvalues negative (min `−66.514` at p1², max `−4.173`); **100 random vertices:** min eig `−66.280`, max `−3.765`, **0 vertices with positive eig**.
> - If Hessian is affine in p and **all** P2 vertices had ≤0 eigenvalues, L would be concave on the convex hull; only known points +100 random vertices were sampled, **not all vertices**—concavity evidence only, not global proof.
> - True Q known all positive: uniform `.959181065323`, p1² `.384305579362`, p2 `.161684456312`, w4 vertex `.159996678354` (below p2, positive); no `Q<0`.
>
> ## Q/B1/R_J in Pod S
> - True Q positive on all known; R_full positive. Known P2 R_J positive: p2 `.23469653146`, p1² `.4099998068`, uniform `1.4071988216`.
> - No Pod S B1 outputs found; Pod E slicing/B1 work not audited here. Old wrong target-scaling values from Phase23 were retracted in Phase24; true values above used.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P25-D1 | higher-degree orbit counts/field/arrays/Hessian evidence | **VALID META/EVIDENCE.** d5 7639 orbits/raw2,869,685 verified; cumulative8532; w4 d6 67224/raw25,827,165/cum75756; minpoly residual0; A diff0,L maxdiff2.06e−11; Hessian all negative at known+100 vertices—concavity evidence only/no global proof; Q positive. |
| P25-C1 | d5 Handelman LP / module-level2 SOS certificate/Gram/duals/gaps | **NO CERTIFICATE YET/RUNNING.** d5 LP no output/A,b/rank/LP status/Farkas at close; level2 SDP 17,426 vars,2925 constraints running SCS, no output/status/objective/Gram/min-eig/gap; w5 incomplete pass:false; no higher-degree cert. |
| P25-R1 | Q/B1/R_J | **VALID KNOWN Q/R_J POSITIVE/NO PROOF.** True Q positive incl w4 vertex `.159996678354`; R_J p2 `.23469653`,p1² `.4099998`,uniform2 `1.4071988`; no Pod S B1 outputs; no Q<0; no global proof. |
| P25-T1 | Pod S root/Pod L/Theta | **Pod L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** no higher-degree cert/exact rational/global proof; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p25_receipts.{json,out}` — d5 meta self-consistency/raw counts; w4 orbit/field data; w3 arrays/Hessian values; running-status/no-output checks; w5 pass:false/discrepancy; Q known.
- `outputs/phase25_pods_poll.log`; inherited receipts.
- Pod S w1 `deg5_orbits_meta.json`/members + scripts, w2 `01_module_level2.py`, w3 `01_alt_check.json`/README, w4 `01_degree_field_summary.json`/README, w5 `verify_phase25_audit.json`/README.

## 3. Errata / scope notes
1. **w5 phase25 audit stale/incomplete:** `pass:false`, `audit_complete:false`, discrepancy no w1/w2/w3 outputs at its run; later w1 meta/w3 alt-check exist but still no higher-degree LP/SDP result. Not a certificate/pass.
2. **Higher-degree attempts running/no result:** d5 LP assembly timeout150 at close, no output JSON/A,b/rank/Farkas; module-level2 SDP 1176 pair vars+50 PSD blocks25×25=17,426 vars,2925 constraints, SCS running, no output/status/objective/Gram/min-eig/gap. No certificate.
3. **Hessian concavity evidence only:** all negative eigen at known4+100 random vertices (min−66.28,max−3.765); if Hessian affine and all vertices nonpositive then concave on convex hull, but only100 random vertices—not exhaustive/all vertices; no global proof/Q<0.
4. **Orbit/field:** d5 7639/raw2,869,685 verified; w4 d6 67,224/raw25,827,165/cum75,756; ranks d5/d6 not computed; minpoly residual0; interval arithmetic design not executed.
5. **Scope:** Pod S root absent close; Pod L absent; Pod E slicing not audited; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase25 Pod S: P2 d5 orbits 7,639/raw2,869,685 and w4 d6 theoretical67,224/raw25,827,165 verified; field minpoly `u³−2u²−u+1` residual0; corrected A/L validated; Hessian all negative at known+100 random vertices gives concavity evidence only. **No higher-degree certificate at close:** d5 Handelman LP and module-level2 SOS SDP still running, no output/status/objective/Gram/dual/gap; w5 incomplete pass:false. Known true Q/R_J positive; no Pod S B1 outputs; no Q<0/global proof. Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
