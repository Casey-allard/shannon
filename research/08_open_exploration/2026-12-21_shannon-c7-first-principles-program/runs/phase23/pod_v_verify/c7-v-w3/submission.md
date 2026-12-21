# c7-v-w3 — Phase-23 independent adversarial audit: P2 low vertex Q=.1599967>0 below p2; no n2 Handelman/SOS certificate; matrices unverifiable/ SDP unsolved; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-139`
**Write scope:** `runs/phase23/pod_v_verify/c7-v-w3/` only; phase0–22 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 23; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase23 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE23_RESULTS`/README absent at close—worker outputs/READMEs only. Pod E is doing analytic n2 R_J/B2; this role audits Pod S P2 Q/polynomial/SOS claims; Pod E not audited here.
>
> ## P2 geometry and below-p2 low vertex — independently verified, still positive
> - `N=49`, `W⊗2` rank **25**, affine face dim **24**; raw monomials deg0..3 `[1,49,1225,20825]`; w4 orbit counts `[1,1,10,73]`; symmetry group order392; w1 d3 orbit_meta 10/1225 and 73/20825; d4 adds 808/270725.
> - w4 random LP vertex support23 saved by w5 (`w4_min_vertex_p.npy`): sum1, minp0, `W2p−θ^-2` residual `1.25e−16`; my independent recompute:
>   - `C_full=.5709172725608`, `T=.3340795624992`, `R_full=.2264313990033`
>   - **`Q_C0*=.1599966783539` (w4 C0) / `.1599966998275` (w3 C0)**
>   - **Below p2 Q `.1616844563117`/.1616844832245 by `.0016878`, but positive**; `R_full>0`.
> - w5 independently reproduced this and flagged lead assumption “baseline min probably p2” **false**; baseline min corrected to this w4 vertex. No `Q<0`/`R_full≤0`.
> - Known values: p2 support21 `C=.612973524595,T=.22851885826,R=.260914675613,Q=.161684483225,R_J=.234696531457`; p1² support25 `C=.50372701127,T=.27572099516,R=.4099998068,Q=.384305592146,R_J=.4099998068`; uniform support49 `C=.13176460102,T=.61953945244,R=Q=R_J=1.40719882157`.
> - w3 300 LP vertices Qmin `.181451642` (>p2; **missed w4 lower vertex**), mixtures min `.195562616`; SLSQP returns starts/local. **p2 first-order local min** in cone: min gradient·d `1.697155891>0`; Hessian at boundary all24 eigenvalues negative (min `−59.90636`, max `−5.94039`). No global min proof; p2 not global sampled min.
>
> ## n2 Handelman d3/d4 — sampled numerical obstruction only, matrices not saved
> - **d3:** 85 cols =1+1+10+73; train300/test120; rank **12**, `svmax24.6845`, `svmin3.09e−18`; HiGHS **INFEASIBLE** status2; reported Farkas `min bᵀy=−.1651191082893`, `min Aᵀy≈−3.64e−17`, `‖y‖₂=17.153`; y_len300 saved.
> - **d4:** 893 cols =85+808 (deg4 raw270725); train300/test120; rank **81**, `svmax24.6845`, `svmin4.77e−19`; **INFEASIBLE** status2; reported Farkas `min bᵀy=−.00137177524748`, `min Aᵀy≈−1.08e−18`, `‖y‖₂=15.920`; y_len300 saved.
> - **A/q matrices were not saved** → Farkas signs cannot be independently recomputed; y alone insufficient. Floating sample points; no exact rational/interval certificate; held-out M_test120 unused for certificate; no primal `c≥0`. If trusted, numerical obstruction to degree≤3/4 orbit-sum Handelman on sampled P2—not global Q proof or Q<0 counterexample.
>
> ## P2 SOS/PSD SDP — assembled but NO solver result/certificate
> - Ansatz `L(z)=σ0+Σ_i p_i(z)σ_i(z)`, `σ_i` quadratic SOS in z (basin25 monomials `[1,z]`); **50 PSD blocks 25×25**, **16,250 Gram vars**, **2925 constraints**, `A_sos.npz` shape2925×16250 nnz391950, `Lcoeff` range `−59.691..65.949`.
> - Polynomial built analytically; direct-vs-poly check ~`1e−15`; numeric sample L positive: uniform `1.23490206048`, p1² `.50701296607`, n2min `.26338491584`, random100 `.3481208707–.6184742739`.
> - **`01_sos_p2.json`: CLARABEL/SCS solve still running at lead wrap/stopped; NO solver status/objective/gap/`min_eig_blocks`/residual; `certificate=False`; no PSD Gram matrices saved.** No SOS certificate; numeric samples are not proof.
>
> ## R_J/B2 in Pod S
> Pod S known P2 R_J: p2 `.2346965314568`, p1² `.4099998068`, uniform2 `1.40719882157`—all positive; no B2 output found in Pod S audit; no negative R_J. Pod E n2 B2/R_J analytic/SOS work not audited here.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P23-G1 | P2 geometry, vertices, below-p2 point | **VALID BELOW-P2 POSITIVE SAMPLE.** W2 rank25/dim24 verified; low vertex support23 independently recomputed Q `.159996678/.159996699` below p2 `.161684456/.161684483` but >0; Rfull `.226431>0`; w5 correction; no Q<0; p2 local/Hessian indefinite; no global proof. |
| P23-H1 | n2 Handelman d3/d4 infeasibility/Farkas | **CONDITIONAL NUMERICAL ONLY.** d3 85 cols rank12 infeasible Farkas −.16512; d4 893 cols rank81 infeasible Farkas −.0013718; matrices A/q not saved, floats only; no exact/rational/global certificate; y signs unverified. |
| P23-S1 | n2 SOS/PSD SDP certificate | **INCOMPLETE/NO CERTIFICATE.** SDP assembled (50 blocks25×25,16250 vars,2925 constraints); numeric sample L positive; CLARABEL/SCS stopped before output; no status/objective/gap/eigs; certificate False; no Gram arrays. |
| P23-R1 | R_J/B2 Pod S | **VALID LIMITED R_J POSITIVE.** p2 .2346965,p1² .41,uniform2 1.4072; no B2 Pod S output/negative; Pod E out of scope. |
| P23-T1 | Pod S root/Pod L/Theta | **Pod L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** no n2 certificate/exact proof; no global Q proof/counterexample; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p23_receipts.{json,out}` — independent W2 rank/dim; low vertex recompute Q below p2 positive; w1 d3/d4 statuses/Farkas/matrix-save flags; w2 SDP dimensions/status; w3 local/Hessian/cone notes.
- `outputs/phase23_pods_poll.log`; inherited receipts.
- Pod S w1 `01_n2_handelman_d3.json`/`d4`, w2 `A_sos.npz`/`Lcoeff.npy`/`01_sos_p2.json`/script, w3 `01_p2_search.json`/`02_p2_cone.json`/README, w4 `01_P2_geometry.json`/README, w5 `p2_audit.json`/`verify_phase23_audit.json`/`w4_min_vertex_p.npy`/README.

## 3. Errata / scope notes
1. **Lead p2 global-min assumption false:** w4 support23 vertex Q `.159996678/.159996699` < p2 `.161684456/.161684483` by `.0016878`, still positive; Rfull `.226431>0`; w5 corrected baseline. Not Q<0.
2. **w1 d3/d4 matrices not saved:** Farkas signs reported only; floats samples; d3 rank12, d4 rank81; no exact/rational/interval proof; M_test unused; sampled obstruction only.
3. **w2 SOS SDP not solved:** assembled arrays and positive numeric sample L; no solver status/objective/gap/eigenvalues/residual; certificate False; no PSD Grams. No SOS certificate.
4. **w3 missed low vertex:** w3 LP vertices Qmin `.18145>p2`; w4 found support23 `.1599967`; sampling non-exhaustive. p2 first-order local min, Hessian all24 negative boundary; no global proof.
5. **Scope:** Pod L absent; Pod S root absent close; Pod E B2/R_J not audited; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase23 Pod S: P2 geometry rank25/dim24 verified; w4 support23 vertex independently recomputed Q_C0* `.159996678(w4)/.159996699(w3)>0`, below p2 `.161684456/.161684483` by `.0016878`—still positive, no Q<0; p2 not global sampled min. w1 n2 Handelman d3/d4 report sampled infeasible Farkas (`−.16512`, `−.0013718`) but A/q not saved, floats only, no exact/global certificate. w2 P2 SOS SDP assembled (50 blocks25×25,16250 Gram vars) but solve stopped/no PSD result; certificate False. R_J known P2 values positive only; Pod E not audited. Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
