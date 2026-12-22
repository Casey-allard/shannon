# c7-v-w3 — Phase-27 independent adversarial audit: n6 hitting-plane K crystal verified in P6; R_full NEGATIVE (−.065347) while R_J/R2/R_phi positive; n6 scan 7 orbits only lead R_full fails; n9/n12 positive; Phase26 Pod S witness citation retracted; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-151`
**Write scope:** `runs/phase27/pod_v_verify/c7-v-w3/` only; phase0–26 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 27; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase27 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE27_RESULTS` present. Pod E hitting-plane work not independently audited except lead values corroborated by Pod S/w5.
>
> ## Prior erratum — retract my Phase-26 citation of Pod S witness numerics
> Phase-26 synthesis: Pod S’s negative-D/negative-R_J witnesses were **invalid** because its slice evaluator omitted the q row-marginal weight on nonstationary rows (its n2 point actually has R_J `.2642812408`, weighted slice `.2301143989`, D `+.0341668419`). **My Phase-26 audit cited lead/w1/w4 Pod S witnesses as valid and repeated their negative D/R_J—retract those citations and numbers.** Universal arbitrary-p superadditivity refutation still stands independently via Pod E normalized evaluator/Pod V: corrected n2 `R_J=.2305515243,R2=.3208106962,target=.2179547182`, weighted slice `.3107921780`, **Δ=−.0802406537**; arbitrary negative `R_J≈−.0015323` while saved H−L positive; `R_J≤R2≤H−L` valid. Pod S qualitative equality/crystal/exclusion analysis remains usable; its specific Phase-26 witness numerics must not be cited.
>
> ## n6 hitting-plane K crystal — VALID/INDEPENDENTLY VERIFIED
> - `K` basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; |K|=49; all48 nonzero have a coordinate in `{3,4}`; `K∩{0,±1,±2}^6={0}`, `K∩D6={0}`, `K⊂A6`.
> - `|K⊥|=2401`; `D6∩K⊥` size13 (0+12 nonzero), weight counts `{0:1,4:4,5:8}`; `Zraw=1.800508762396=2401θ^-6` (residual−1.3e−15); `W6p=θ^-6·1` residual6.5e−19; uniform `K⊥` is exact u1 minimizer in P6. My independent enumerator confirms.
> - **Independent sequential EC:** `[.494144235971,.826584903129,.728297466967,.924794924653,1,1]`; `C_full=.3264058684183269`; `target=1.1849606776491175`; **`R_full=−.065347000818<0`** (`−ln C_full=1.119613677<target`; valid lower bound still, negative<trivial); **`R_J=.105648766900`, `R2=.190253473026`, `R_phi=.328820050559` all positive**; `EH=1.773029948`; `H=ln2401=7.783640596`, `L6=6lnθ=7.195571325`, **`H−L=.588069270741`** >R_phi so `R_full<R_J<R2<R_phi<H−L`.
> - **Lead H−L≈4.47989 is an arithmetic typo**; correct `.58806927074`. w1 final/w3/w5/root agree; earlier transient w1 values were replaced before audit close and final files consistent. Only R_full positivity fails; no negative H−L/R_J/R2/R_phi/TRMI.
>
> ## n6 hitting-plane enumeration and order scan
> - 25 row types, **593,775** multisets → **4,228 hitting multisets** → **7 GL2 orbits** sizes `[28,1008,336,1008,336,1008,504]`. R_full/Eadj/C/target orbit-invariant; **only lead orbit (size504) R_full negative −.065347**; others `.048171` or `.162502`; min Eadj `1.528495926`, max `2.012287189`.
> - **R_J/R2/R_phi are NOT coordinate-permutation invariant:** canonical orbit6 `R_J=.162356,R2=.282185,R_phi=.463101` vs lead original ordering `.1056488/.1902535/.3288201`. w2 scanned720 coordinate perms per rep: minima **`R_J=.1038713455,R2=.1625024222,R_phi=.3049813259` all positive; no R_J/R2/R_phi≤0**. Sampled orbit orderings, not all4228×orderings exhaustive; no global proof.
>
> ## n9/n12 analogues — samples positive except R_full product extension
> - **n9 K6lead⊕<(1,2,3)>:** A39,Z2.4159773526,C_full `.191876770192`,E `2.7765351521`,target `1.63499772465`; **R_full=+.015904210271** (additive −.065347+.081251), `R_J=.186899978,R2=.271504684,R_phi=.481310714` positive. Three-line direct sum `R_full=R_J=R2=.243753633,R_phi=.457471989` positive.
> - Random K6hitting+K3: 69/5000 hit; min R_full `.01590421,R_J .06085309,R2 .10320664,R_phi .44933807`, negative counts0. General random3×9:0/3000 hitting found.
> - **n12 K6⊕K6:** R_full `−.130694` persists, but `R_J=.2112975,R2=.3805069,R_phi=.6576401` positive. No n9/n12 R_J/R2/R_phi≤0; no new negative R_full beyond lead/product extension; samples only; hitting rank/rate≤1/3 cannot reach ρ*.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P27-K1 | n6 K crystal membership/values | **VALID.** K hitting/P6 verified; C_full `.326405868418`, target1.18496067765, R_full `−.065347000818<0`; R_J `.105648766900`, R2 `.190253473026`, R_phi `.328820050559` positive; H−L `.588069270741`; lead H−L4.47989 typo corrected; w1 final/w3/w5/independent agree. |
| P27-K2 | n6 orbits/order scan for failures | **VALID FINITE SCAN.** 593775→4228→7 orbits sizes sum4228; only lead orbit Rfull negative; others .048171/.162502; order-dependent minima R_J .103871,R2 .162502,Rphi .304981 positive; no RJ/R2/Rphi≤0; not all orderings exhaustive. |
| P27-K3 | n9/n12 analogues | **VALID SAMPLES.** n9 K6⊕K3 all positive Rfull .015904,RJ .1869,R2 .2715,Rphi .4813; three lines positive;69 random K6+K3 min positive,0 negative;0/3000 general; n12 K6⊕K6 Rfull−.130694 but RJ .2113/R2 .3805/Rphi .6576 positive; no global proof. |
| P27-E1 | Phase26 Pod S witnesses/my citation | **PRIOR ERRATUM CORRECTED.** Retract Pod S witness numerics cited in Phase26 (missing q row-marginal weight nonstationary rows); universal superadditivity refutation stands via Pod E normalized/Pod V corrected n2 Δ−.0802406537,RJ .2305515243,R2 .3208106962; arbitrary negative RJ≈−.0015323; H−L positive. |
| P27-T1 | Pod L/roots/Theta | **Pod L ABSENT; Pod S root present; NO Θ(C7) PROOF.** no all-n positivity proof; R_full positivity fails at P6 K crystal while RJ/R2/Rphi/H−L positive; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p27_receipts.{json,out}` — independent K/hitting/K⊥/D6 enumeration, Wp residual, exact sequential EC/Eneg/Ephi/R_J/R2/R_phi, comparisons w1/w3/w5, w2 orbit/order minima, w4 n9 families, Phase26 erratum.
- `outputs/phase27_pods_poll.log`; inherited receipts.
- Pod S `PHASE27_RESULTS.md`, w1 `01_verify_K_crystal.json`/README, w2 `01_plane_orbits.json`/`02_plane_RJR2Rphi.json`/`03_lead_ordered.json`/`03_orderings_scan.json`/`04_summary.json`, w3 `01_verify_crystal.json`/README, w4 `01_n9_planes.json`/README, w5 `phase27_audit.json`/README.

## 3. Errata / scope notes
1. **Retract my Phase26 Pod S witness citation:** Pod S negative-D/RJ witnesses invalid missing q row-marginal weight; use Pod E normalized/Pod V corrected witness (n2 Δ−.0802406537,RJ .2305515243,R2 .3208106962); universal refutation stands; Pod S qualitative equality/crystal/exclusion usable.
2. **K crystal values:** K hitting/P6 verified; independent EC `[.494144,.826585,.728297,.924795,1,1]`; Cfull `.326405868418`, Rfull `−.065347000818<0`; RJ `.1056487669`,R2 `.1902534730`,Rphi `.32882005056` positive; H−L `.58806927074`; lead H−L4.47989 typo corrected; w1 final/w3/w5 match.
3. **n6 scan:** 593775→4228→7 orbits; only lead orbit Rfull negative; others .048171/.162502; Rfull perm-invariant, RJ/R2/Rphi order-dependent; 720 perms/rep minima `.103871/.162502/.304981` positive; not all orderings exhaustive.
4. **n9/n12:** n9 K6⊕K3 positive Rfull .015904 etc;69 random positive;0/3000 general; n12 K6⊕K6 Rfull−.130694 but RJ/R2/Rphi positive; samples only, rate≤1/3 can't reach rho*; no new negative besides Rfull product extension.
5. **Scope:** Pod L absent; Pod E hitting work only corroborated via Pod S/lead; no all-n proof/Θ(C7) proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase27 Pod S: lead n6 hitting-plane K crystal independently verified as exact P6 minimizer; `R_full=−.065347<0` while `R_J=.10564877,R2=.19025347,R_phi=.32882005` and H−L `.58806927` remain positive (lead H−L4.47989 typo corrected). n6 enumeration 593775→4228→7 orbits; only lead orbit Rfull negative; order-dependent minima RJ.103871/R2.162502/Rphi.304981 positive. n9 K6⊕K3 positive;69 random positive;0/3000 general; n12 K6⊕K6 Rfull−.130694 persists but RJ/R2/Rphi positive. My Phase26 citation of Pod S witness numerics retracted; universal superadditivity refutation stands via Pod E normalized. No Θ(C7) proof; corridor unchanged.
