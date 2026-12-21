# c7-v-w3 — Phase-16 independent adversarial audit: R_rep identity REFUTED at p2; actual Jensen collapse positive empirically; R_phi/R2 optimization stays above H; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-119`
**Write scope:** `runs/phase16/pod_v_verify/c7-v-w3/` only; phase0–15 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 6 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 16; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase16 dirs are `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod E root `PHASE16_RESULTS` present; **Pod S root `PHASE16_RESULTS` absent at close**—worker outputs/READMEs only (w1,w2,w3,w4 partial,w5 audit).
>
> ## R_rep identity: REFUTED at p2
> Proposed `E_q[Z] = m^{-2}Σ p_x p_y² W_xy²` with `Z=∏_i C_i`, `C_i=Σ q_i²`, `R_rep:=−ln E Z−nΛln(1/s)`.
> - **Counterexample p2 n2 u1:** actual sequential **`E[Z]=.6174995000400596`**, candidate **`.6129735245949441`**, diff **`.004525975445115`** (actual > candidate ~.74%). w2 fails **43/51** points (holds 8: p1,p1²,p1³,uniform n1–3,H u1,Hdef s=.6); w4 corrected fails **11/22** including p2,p1⊗p2,S62,S65,p*,S20,p2²,p1²⊗p2,S20²,K⊥; w5 independently confirms.
> - Candidate = expected **full-row collision** `Σ_x p_xΣ_y K_x(y)²` (`E_q[∏_i q_i(Y_i)]`), not product of sequential collisions. w3 n=2 covariance: `E[Z]=C1E[c2(X1)]`, full-row `=E[q1(X1)c2(X1)]`, diff `=−Cov(c2,q1)`. Actual>candidate at observed failures ⇒ candidate-based `−ln(candidate)−target` **overestimates R_rep** and is not a valid substitute. Equality only n1, product-symmetric p1 powers, H (C2=C3=1,C1 const), uniform stationary, H×H.
> - **Transient w4 draft** showed impossible `E Z>1` (e.g. p1 3.094, H×H 829.7; negative R_rep) before being overwritten; current w4 JSON/README matches w2/w5 actual values. Ignore old draft.
>
> ## Actual sequential `R_rep` and `R2` — positive at tested points, unproved uniformly
> - Definition/Jensen valid: `R2=E[−ln Z]−target ≥ R_rep=−ln E[Z]−target`; `R_rep≤R2≤Rphi≤H−L` (since `H(q_i)≥φ(C_i)≥−ln C_i`). Jensen gap zero at H/Hdef/H×H/uniform/p1 powers; positive at p2 `.05791058`, p1 `.05896312`, p* `.11557578`, p2² `.11582117`, p1²⊗p2 `.17583683`, max p1⁴ `.23585249`.
> - **All tested R_rep,R2 positive; no R_rep≤0 found.** Minimum `R_rep=+.08125121108865` at **H n3 u1** (`EZ=.5878471827791362`, equals R2); next H×H `.16250242217731=2H` (`EZ=.34556431`), Hdef s=.6 `.16662106`, n2 S20 `.20374654`, p1 `.2049999034`, p2 `.25355816187218`, S62 `.23303594`, S65 `.25151389`, p* `.22822529`, uniform n1/2/3 `.70359941/1.40719882/2.11079823`. w2 51 pts, w4 corrected 22, w1 29; w5 PASS pilot/identity/Jensen.
> - **No uniform proof `R_rep≥c n` (or R2/Rphi); no certified counterexample.** If uniform, then R2≥cn and H−L≥cn ⇒ TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ; a negative R_rep would kill only this stronger Jensen relaxation, not R2/Rphi/TRMI.
> - **Tensor scaling valid:** `q_{p⊗r}=q_p⊗q_r`; sequential C sequence concatenates; `Z_{p⊗r}=Z_pZ_r` independent ⇒ `E Z` multiplicative; R_rep,R2,Rphi,Jensen gap additive. Verified H×H `.1625024221773=2H`; H³ `.24375363`,H⁴ `.32500484`, p1⁴ `.81999961`,p1⁵ `1.02499952`,p1⁶ `1.22999942`, p2² `.50711632`,p2³ `.76067449`, p1²⊗p2 `.66355797`, p1²⊗p2² `.91711613`, H⊗p1 `.28625111`, H⊗p2 `.33480937`, S20² `.40749308`, uniform linear; w5 additivity Rphi `.3049813259073`, R2 `.1625024221773`.
>
> ## Pod S R_phi/R2 optimization — negative search, H lowest observed, no global proof
> - w2 80 random u1 vertices + mixtures: `best_Rphi=best_R2=H`, **Rphi=.1524906629538, R2=.08125121108865**, target `.4500370470057`; product baseline n6 Rphi `.3049813259076`. All 8 hyperplane dirs give same H values; 8-hyperplane uniform/Dirichlet mixes Rphi 1.23–1.68 > H.
> - w1 face rank125/nullity218: 25 random vertices Rphi `.777–.888`; mixture min `.316116` > H. w3 random n3 vertices Rphi ≥.8116, mixtures higher; known H/p1³/p1⊗p2/uniform reproduced.
> - **w5 independent audit:** H EH `.7440716823762`, target `.4500370470057`, Rphi `.1524906629537`, R2 `.0812512110887`, H−L `.2940346353705`, chain residual `−1.7e−16`; Rphi≤H−L true; matches prior. Feasible local mixtures **increase** both: uniform t=.001/.01/.1 ΔRphi `+.007835/+.058615/+.388695`; sparse t=.001/.01/.05 ΔRphi `+.006392/+.045941/+.166651`; no discrepancy, PASS.
> - w4 raw tangent Hessian negative/zero-mode eigenvalues are **not a feasible counterexample**: w5 flags raw d nonzero outside H support gives p<0; tested feasible directions increase; H local min along tested directions only, NOT global certification.
> - **No Rphi≤0 or below-H counterexample found; no uniform proof `Rphi≥c n`/`R2≥c n`; no certified-global minimizer; Pod S root absent at close.**

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P16-R1 | actual sequential R_rep/Jensen/R2 values | **VALID DEFINITION/JENSEN + positive empirical; UNIFORM OPEN.** R_rep min +.0812512111 H u1=R2; all tested positive; hierarchy R_rep≤R2≤Rphi≤H−L; no R_rep≤0; no proof/counterexample. |
| P16-R2 | identity E Z=m^-2Σp p²W² | **REFUTED.** p2 actual .617499500040 vs cand .612973524595 diff .004525975445; fails43/51 w2,11/22 w4; candidate full-row collision; actual>candidate; candidate-based R_rep overestimates; equality n1/H/uniform/p1 powers only. |
| P16-R3 | tensor scaling/additivity | **VALID TENSOR IDENTITY.** E Z multiplicative; R_rep,R2,Rphi,Jensen gap additive; H×H .162502422=2H; products verified; no uniform positivity proof. |
| P16-R4 | Rphi/R2 optimization search | **VALID NEGATIVE EMPIRICAL/NO GLOBAL PROOF.** H lowest observed .152490663/.081251211 across random vertices/mixtures/hyperplanes; local feasible increases; raw Hessian invalid direction not counterexample; no counterexample/global cert; Pod S root absent. |
| P16-R5 | Pod L and Theta(C7) | **Pod L ABSENT; NO Θ(C7) PROOF.** no uniform R_rep/R2/Rphi; no theta-tightness; no finite-only Θ bound; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112, Lean114). |

## 2. Receipts
- `outputs/audit_p16_receipts.{json,out}` — independent arithmetic checks R_rep from E Z, EZ≤1, Jensen positivity, R_rep≤H−L, p2 identity diff, tensor H×H, Rphi/R2 observed.
- `outputs/phase16_pods_poll.log`; inherited phase14/15 receipts.
- Pod E corrected `PHASE16_RESULTS.md`, w2 `01_rrep_search.json`, w3 `01_replica_collision.json`, corrected w4 `rrep_table.json`/README, w5 `ptc_phase16_report.{json,txt}`.
- Pod S w1 `01_face_points.json`, w2 `02_p3_search.json`/`03_all_hyperplane_dirs.json`/`04_mix8_hyperplanes.json`, w3 `02_experiments.json`, w4 `01_core_values.json`/`02_tangent_hessian.json`, w5 `verify_phase16_audit.json`/README.

## 3. Errata / scope notes
1. **Identity false at p2** actual .6174995 vs candidate .6129735; candidate overestimates R_rep; do not use closed-form two-replica expression. Equality only special cases.
2. **w4 transient draft bug** impossible EZ>1/negative R_rep was overwritten by corrected values; cite current w4/w2/w5 only.
3. **R_rep positivity empirical only:** min H u1 .081251211=R2; all51+22+29 points positive; Jensen verified; no uniform proof; negative R_rep would only kill stronger Jensen relaxation.
4. **Pod S searches:** H min observed Rphi .152490663/R2 .081251211; no lower/counterexample; local feasible increases; raw Hessian not counterexample; no global proof; Pod S root PHASE16_RESULTS absent at close.
5. **No Theta(C7)/theta-tightness proof; corridor unchanged;** α(C7^4)=108 never upper (authority108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase16 Pod E: actual sequential `R_rep` positive all tested, min H u1 `.081251211`=R2; identity `E Z=m^-2Σp p²W²` **false** at p2 (diff .00452598; candidate overestimates); Jensen R_rep≤R2 verified; tensor additive; no uniform proof. Pod S: Rphi/R2 random/mixture/hyperplane searches remain above H `.152490663/.081251211`; no counterexample/global certification; local feasible increases; raw Hessian not counterexample. Pod L absent. No Θ(C7) proof; corridor unchanged.
