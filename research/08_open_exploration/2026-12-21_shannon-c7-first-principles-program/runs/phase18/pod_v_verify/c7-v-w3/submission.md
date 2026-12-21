# c7-v-w3 — Phase-18 independent adversarial audit: R_full IS a valid lower bound (Phase-17 error corrected); R_J/R_full searches stay ≥H/H×H; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-125`
**Write scope:** `runs/phase18/pod_v_verify/c7-v-w3/` only; phase0–17 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 18; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase18 dirs are `pod_s_spectral`, `pod_e_entropy`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Neither Pod E nor Pod S root `PHASE18_RESULTS`/README was present at close—worker outputs/READMEs only.
>
> ## CRITICAL CORRECTION — `R_full` IS a valid lower bound; my Phase-17 claim was wrong
> - `C_full=Σ_x p_x C_x=E_q[Σ_y K_x(y)²]=m^{-2}Σp_xp_y²W²`, `R_full:=−ln C_full−target`.
> - For fixed x: `H(K_x)≥−ln C_x` (Rényi-2 ≤ Shannon). Average: `H(Y|X)=Σ_x p_x H(K_x)≥E[−ln C_x]≥−ln E C_x=−ln C_full` (Jensen). Hence **`R_full≤H−L` is a valid lower bound.**
> - `R_J=Σ−ln(E C_i)−target≤R2` remains valid by per-level Jensen.
> - **`R_full` and `R2` are NOT universally ordered:** Pod E w5 abstract-joint witness `R_full=4.4394116019 > R2=.0172964913` (difference4.4221); w3 joint `q1=(.9,.05,.05), c2=(.9,.5,.5), C1=.815` has `E lnZ−ln C_full=−.056048` ⇒ `R_full−R2=−.056048<0` (`R_full<R2`). **Both are valid lower bounds.** The earlier w3 “counterexample to R_full≤R2” had its sign reversed, and my Phase-17 audit wrongly accepted it as invalidity of R_full; **I retract that Phase-17 claim.** Window-tested points all happen to satisfy `R_full≤R2`, but this is not universal.
>
> ## Known values — minimum both `.0812512111` at H
> - H n3 u1: `R_J=R_full=.08125121108865`; target `.4500370470057`; H×H `.1625024221773=2H`.
> - `R_J`/`R_full`: p1 `.2049999034/.2049999034`; p2 `.2346965315/.2609146756`; p1⊗p2 `.4396964349/.4659145790`; p2² `.4693930629/.5218293512`; p1⁴ `.8199996136/.8199996136`; H s=.6 `.16662106` both; uniform n1/2/3 `.70359941/1.40719882/2.11079823` both; S62 `.21074461/.24157123`; S65 `.23244166/.25948500`; p* `.25273391/.23834819`; S20 `.19338871/.21028498`; BranchA `.20850467` both. All positive.
> - At p2 `R_full>R_J`; at p* `R_full<R_J`; H/p1/uniform/powers equal. Tensor additivity valid; w5 verifies.
>
> ## Optimization searches — no feasible below-H or negative point
> - **Pod S w1, P3 face dim218:** SLSQP from H returns `R_J=.081251211036` (~5e−11 below H) but with `p_min=−2.01e−13` negative—**infeasible numerical slack, not a counterexample**; R_full H_eps1e−3 `.08243865>H`. 12 random vertices min `R_J .48490059/R_full .41243504`; H-to-vertex slopes min `1.64067/1.04471`; H-to-uniform slopes `2.19117/1.18632` all positive.
> - **Pod S w3:** 12 n3 vertices min `.50921057/.47428273`; 60 n3 mixtures min `.57579958/.49898016`; coset lines min H at endpoints (interior higher); n6 saved `R_J` baseline `.1625024`, non-product mix `.944454>baseline`. No below-H/negative.
> - **Pod E w4 192 rows:** 60 n2 +25 n3 random LP vertices/mixtures/products/n6; min both H `.0812512111`; `any_RJ_le_zero=[]`, `any_Rfull_le_zero=[]`; n2 vertices min `.29334439/.26174244`; n3 vertices min `.4875928/.454166`. All above.
> - **n6/products/rays:** H×H `.1625024221773`; p1^4 `.81999961`; p2² `.46939306/.52182935`; p1²⊗p2 `.64469634/.67091448`; S20² `.38677742/.42056996`; additive/positive. Outer `p_outer` on H6: `R_full=2.1847504978`; ray slopes `Rφ9.808188, R2 2.560748, R_J2.191171, R_full1.186316` all positive finite (deterministic φ barrier absent for R_J/R_full). Pod E w4 n6 R_full coset mixes `.163888/.176515/.235915/.586117/.865219≥base`; uniform mixes `.163222/.169894/.203830/.489126/1.192521/4.221596≥base`. Dense n6 outer `R_J` not computed; R_full valid.
> - **No feasible point below H/H×H and no `R_J≤0`/`R_full≤0` found.** Samples only; no exhaustive/global lower bound beyond H; no uniform proof; no certified counterexample.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P18-R1 | R_full validity/nonordering; w3 sign | **VALID R_full LOWER BOUND via full-row Rényi-2+Jensen; R_J valid; R_full/R2 not ordered; my Phase17 error retracted.** Abstract witness Rfull>R2; w3 E lnZ−lnCfull −.056048 gives Rfull<R2; both valid. |
| P18-R2 | P2/P3/random/LP/mixture optimization | **VALID NEGATIVE SAMPLES.** Pod S w1/w3 + Pod E w4 all feasible points ≥H/H×H; only infeasible SLSQP p_min−2e−13 value 5e−11 below H numerical slack; no negative; samples only/global proof open. |
| P18-R3 | n6/products/rays/mixtures | **VALID NEGATIVE SAMPLES.** H×H .1625024 baseline; products additive positive; p_outer Rfull2.18475; ray slopes all positive finite; coset/uniform n6 Rfull mixes ≥base; no below/negative; dense R_J n6 uncomputed; no global cert. |
| P18-R4 | Uniform proof/Theta | **OPEN/NO Θ(C7) PROOF.** No uniform R_J/R_full/R2/Rphi≥cn; tensor only products; per-coordinate fails H; no KKT/potential/induction bound; no certified counterexample; Pod L absent; roots absent at close; corridor unchanged; α(C7^4)=108 never upper. |

## 2. Receipts
- `outputs/audit_p18_receipts.{json,out}` — proof/nonordering correction, known min/values, SLSQP slack note, optimization samples.
- `outputs/phase18_pods_poll.log`; inherited receipts.
- Pod S w1 `01_validate_known.json`/`02_optimize_jfull.json`, w2 `01_validate_ray.json`, w3 `01_scan_rj_rfull.json`/README, w4 `01_RJ_Rfull_values.json`/`02_ray_RJ_Rfull.json`/README, w5 `rj_audit.json`/verify/README.
- Pod E w3 `01_face_mixture_RJ_Rfull.json`, w4 `search_rj_rfull.json`/README, w5 `ptc_phase18_report.{json,txt}`/README.

## 3. Errata / scope notes
1. **CRITICAL: my Phase17 R_full verdict was wrong; retract.** R_full is valid on H−L via full-row conditional Rényi-2+Jensen; w3 arbitrary-joint example sign-reversed; R_full/R2 not ordered (abstract witness Rfull>R2; w3 example Rfull<R2).
2. **SLSQP tiny below-H not feasible:** p_min−2e−13, fun 5e−11 below H numerical slack; R_full H_eps1e−3 `.08243865>H`; known feasible min H `.0812512111`.
3. **Searches samples only:** Pod S/E random vertices/mixtures/LP/products/n6 all ≥H/H×H and positive; no `R_J≤0`/`R_full≤0`; no global lower bound/exhaustive proof; Pod S/E roots absent at close.
4. **n6 outer:** p_outer Rfull2.18475; ray slopes positive finite; dense R_J outer not computed; Pod E w4 n6 Rfull mixtures ≥base; no negative.
5. **No uniform proof/theorem:** no R_J/R_full/R2/Rphi uniform; no Theta proof/theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase18: `R_full` is a valid lower bound on H−L via full-row Rényi-2+Jensen (my Phase17 invalidity claim retracted); `R_J` valid; neither ordered vs the other/R2 universally. Known min both H u1 `.0812512111`; H×H double. Pod S/E optimization over P2/P3 faces/random/LP vertices/mixtures/products/n6 rays all stay ≥H/H×H and positive; only SLSQP numerical infeasible slack 5e−11 below H, not a counterexample. No `R_J≤0`/`R_full≤0`; no uniform proof/global cert. Pod L absent; no Θ(C7) proof; corridor unchanged.
