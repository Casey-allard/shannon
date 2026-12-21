# c7-v-w3 — Phase-26 independent adversarial audit: universal X-slice superadditivity REFUTED for arbitrary p (negative D and negative R_J); equality partial; P_n still positive empirically; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-148`
**Write scope:** `runs/phase26/pod_v_verify/c7-v-w3/` only; phase0–25 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 4 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 26; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase26 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE26_RESULTS`/README absent at close—worker outputs/READMEs only (w1–w5, lead). Pod E slicing work not audited separately; Pod S independently discovered/certified a violation.
>
> ## Universal X-slice superadditivity — REFUTED for arbitrary p
> `D(p)=R_J(p)−Σ_a w_a R_J(p_a)`.
> - **Lead witness n2:** `p` length49, sum `1.0000000000000002`, nonnegative, nz49 (support>1e−14=41); **`R_J=.1917530157302`**, weighted slice `=.2404295734039`, **`D=−.0486765576737<0`**, `EC=[.9853517585,.7100181376]`. w5 independent full evaluator reproduces R_J/EC/weighted/D; `pass:true,audit_complete:true,discrepancies:[]`; I also checked p probability.
> - **w1 search:** n2 959 samples: **52 negative**, min `D=−.0909493223558` (`R_J=.256886831573`, slice sum `.347836153929`, `EC=[1.0,.6190514850]`, support5); n3 494 samples: **38 negative**, min `D=−.06873338255945` (`R_J=.194271037838`, slice sum `.263004420398`, `EC=[.9502849361,.7314737026,.9721987189]`, support5). maxD `.7035994`; **90 violations saved**; n4 not attempted.
> - **w4 arbitrary p:** even **`R_J=−.0002761576276<0`**, weighted slice `1.503e−6`, `D=−.0002776608935<0`, `EC=[.9982062728,.9999911784]`, `E=.0035327718`. So R_J is not universally nonnegative on arbitrary p either.
> - **Consequence:** the proposed arbitrary-p inequality and all-n slicing induction using it are **invalid**. The violation witnesses are not constrained to `P_n`.
>
> ## Equality characterization — partial and valid; crystals excluded from P_n
> - **Independent-support crystals** (delta/max independent sets on `C7^n`, arbitrary weights): support independent ⇒ `Wp|_S=p_S`, `Wp=0` outside S; rows deterministic `C=1,E=0,target=0,R_J=0`, slices independent ⇒ **D=0 exactly**. w2 crystal sizes n1=3,n2=9,n3=27; random weights all R_J/D≈0.
> - **Single-slice distributions `delta_a⊗q`:** only one nonzero first coordinate ⇒ `w_a=1,p_a=q`, so **D=0 exactly** while `R_J=R_J(q)>0` (e.g. n2 `delta_a⊗p1`: R_J `.2049999034`, D0; n3 `delta_a⊗p2`: R_J `.2346965315`, D≈5e−16). Equality is not only crystals.
> - **Crystals excluded from P_n:** independent support would make `Wp` zero outside S, contradicting `Wp=θ^{-n}1>0` everywhere. w3 support residual lower bounds n2 `.0091480277`, n3 `.0029187369`; mixtures trade off D→0 only as residual→crystal residual (n2→.060054, n3→.012872), not at residual0. No equality in P_n found; classification not exhaustive.
> - **P_n known strict surplus empirical:** H D=`.081251211`; p1² `.205`; p1³ `.205`; uniform2 `.703599`; H×H `.08125121`; S62 `.067947`. w3 tradeoffs p2 D `.1142147→0` at crystal; H D `.081251→0` at crystal; no `D≤0` inside P_n found.
>
> ## P2/higher-degree and Q claims
> No P2/higher-degree certificate or optimization outputs in Phase26 Pod S (focus superadditivity/equality); carried Q/R_J known positive; no `Q<0`. Pod E slicing work not audited here.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P26-S1 | universal superadditivity D≥0 arbitrary p | **REFUTED.** Lead D `−.0486765577` verified by w5; w1 n2 min `−.0909493224` (52/959 negative), n3 min `−.0687333826` (38/494), 90 witnesses; w4 arbitrary p R_J `−.0002761576<0`; universal all-n slicing induction invalid. |
| P26-S2 | equality characterization/crystals vs P_n | **VALID PARTIAL.** D0 for independent-support crystals (R_J0) and single-slice δ_a⊗q (R_J(q)>0); crystals excluded P_n (Wp=m1>0 contradiction); P_n known strict positive surplus empirically; tradeoffs to crystals only; no P_n equality found; classification not exhaustive. |
| P26-Q1 | P_n optimization / P2-higher cert | **VALID EMPIRICAL Pn POSITIVE/NO P2 CERT.** w1/w3/w5 P_n known/tradeoff points strict positive surplus; w1 violations not face-constrained; no P_n D≤0/equality/counterexample; no Phase26 P2/higher cert; no Q<0. |
| P26-T1 | Pod S root/Pod L/Theta | **Pod L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** no global P_n superadditivity proof; no P2/higher cert; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p26_receipts.{json,out}` — lead p probability/D signs; w1 search counts/minima/witnesses; w4 negative R_J example; w2 crystal sizes; w3 equality examples/crystal residual LBs/tradeoffs; w5 pass/verification.
- `outputs/phase26_pods_poll.log`; inherited receipts.
- Pod S lead `lead_violation_example.json`, w1 `summary.json`/`02_random_search.json`/`03_witness_verification.json`/`04_witnesses.json`/README, w2 `01_equality_crystals.json`/README, w3 `01_exclusion.json`/README, w4 `01_equality_theory.json`/`arbitrary_p_negative_example.npy`/README, w5 `verify_phase26_audit.json`/README.

## 3. Errata / scope notes
1. **Universal superadditivity REFUTED arbitrary p:** lead D−.0486765577; w1 n2 minD−.0909493224 (52/959), n3 minD−.0687333826 (38/494), 90 saved; w4 arbitrary p R_J−.0002761576 and D−.00027766; w5 independently verified. Universal all-n slicing induction invalid.
2. **Equality partial:** independent-support crystals D0,R_J0 (excluded P_n) and single-slice δ_a⊗q D0,R_J(q)>0; w3 crystal residual lower bounds .009148 n2/.0029187 n3; tradeoffs D→0 only at crystal residuals; no P_n equality found; classification not exhaustive; P_n strict surplus empirical only.
3. **P_n restriction:** known P_n points strict positive surplus; w1 violations not face-constrained; no P_n D≤0/equality/counterexample found; no global proof.
4. **No P2/higher-degree cert in phase26 Pod S; no Q<0;** carried Q/R_J known positive; Pod E slicing not audited here.
5. **Scope:** Pod S root absent close; Pod L absent; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase26 Pod S: universal X-slice superadditivity `R_J(p)≥Σw_aR_J(p_a)` is **refuted for arbitrary p**—lead witness D `−.04867656`, w1 n2 min `−.09094932` (52/959 negative), n3 min `−.06873338` (38/494), w4 arbitrary p even `R_J=−.00027616<0`; w5 independently verifies. Equality D=0 holds for independent-support crystals (excluded P_n by `Wp=m1>0`) and single-slice δ_a⊗q (R_J(q)>0); P_n known points have strict positive surplus empirically, no P_n equality/counterexample found; tradeoffs only toward crystals. Universal slicing induction invalid; no P2/higher cert in Phase26; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
