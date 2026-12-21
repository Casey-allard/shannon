# c7-v-w3 — Phase-22 independent adversarial audit: all 8 structured P6 hyperplane Q/R margins independently verified positive; broader searches no Q<0; SLSQP outliers infeasible; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-136`
**Write scope:** `runs/phase22/pod_v_verify/c7-v-w3/` only; phase0–21 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 3 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 22; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase22 dirs `pod_s_spectral`, `pod_e_entropy`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE22_RESULTS`/README absent at close—worker outputs/READMEs only. Pod E is doing R_J; this role audited Pod S Q claims; Pod E R_J not audited here.
>
> ## Structured P6 hyperplanes — all 8 patterns independently verified, all margins positive
> `p_K` uniform on `K^⊥`, `K=<k>`, lies in `P6` iff every nonzero multiple of `k` hits zero modes `{±3}`; for a line iff coordinates cover magnitude classes 1,2,3. Up to signed perms+scalar **8 patterns** `(z,n1,n2,n3)`.
> My independent direct D6 enumeration (729 vectors) for all 8 `k` reps reproduces w4 `C_full`, `E[a]`, `T=E[a]ln(1/u1)`, `R_full=−ln C−T`, `L_C0*=1−ln C0*−C/C0*−T` to `<1e−11`; all `Z=12.6035613368`:
>
> | pattern | D6∩K⊥ | C_full | T | R_full | L_C0* |
> |---|---:|---:|---:|---:|---:|
> | (0,1,1,4) | 101 | .019247093 | 1.768964281 | 2.181430984 | .087658387 |
> | (0,1,2,3) | 105 | .017977561 | 1.842299693 | 2.176331242 | .017458537 |
> | (0,1,3,2) | 103 | .018173055 | 1.821950651 | 2.185864634 | .037324736 |
> | (0,2,2,2) p_outer | 105 | .017538289 | 1.858618357 | 2.184750498 | **.002224811** |
> | (1,1,1,3) | 99 | .020429621 | 1.735528686 | 2.155240712 | .118173304 |
> | (1,1,2,2) | 105 | .019403867 | 1.812894476 | 2.129388435 | .043340982 |
> | (2,1,1,2) | 99 | .022734471 | 1.673486140 | 2.110386811 | .174523201 |
> | (3,1,1,1) product | 81 | .028116585 | 1.379346226 | 2.192049443 | .455370065 |
>
> - **All L>0; minimum p_outer `.002224811` tying H**; worst other `(0,1,2,3)` `.0174585`. w2 enumerated 19608 projective lines →29 signed-perm orbits→8 allowed, all positive. Q(H) positive at w4 C0 `.00222473747`, w3 C0 `.00222476113`. Finite family only; no global P6/P3 proof.
>
> ## Broader searches — no feasible Q<0/below H; SLSQP giant negatives are infeasible outliers
> - **w1 P3 multistart:** 134 LP vertices min L `.002224737470` at H support49 (max `.556906`, min support49);100 mixtures min H;60 H rays min `.002429727` (t1e−4)>H. SLSQP best H-type `.002224737436` with `p_min≈−1.12e−13` tolerance; strict feasible vertices ≥`.002224737470`.
> - **SLSQP artifacts:** runs vertex0/5/8/9/mix4 report huge negative L (`−5.96e26`, `−7.09e31`, `−2.46e14`, `−4.43e12`, `−6282`) but `status4/8`, `p_min` hugely negative (`−126,712,102`; `−4,671,790,183`; `−4619.5`; `−1200`; `−2.29`) and huge entries—**infeasible, filtered; `negative_found=False`**. They are not Q<0 counterexamples.
> - **w2 rays/products:** H×H→p_outer ray t=.001/.01/.1/.5/1 gives L `.150687/.151492/.154239/.088448/.002224811` all positive; 780 products all positive/R_full positive, min L `.039891621` at uniform×uniform.
> - **w2 K-second mixtures:** pK `(0,1,2,3)` L `.0174585`,R_full `2.17633124`,R_J `2.14769238`; mix t=.1 L `.1741663`,R_full `.25605286`,R_J `.39961421`; mix t=.5 L `.1315284`,R_full `1.1361333`,R_J `1.4341577`; all positive.
> - **w3 extreme scans:** 56 coset vectors min/max Q `.002224761133` (H-like); n6 products Q `.150591719`;40 random LP vertices support125 minQ `.405652633` (Rfull `.4072634`);5 reweighted minQ `.380595123`;200 low-point mixtures minQ `.05629744>H`; known all positive. **No Q<0/below H found; samples only, no global proof/SOS cert.**
>
> ## R_J (limited Pod S outputs)
> Only w2 K-mixtures report R_J: pK `2.14769238>0`, mix `.1` `.39961421>0`, mix `.5` `1.43415767>0`; all positive. No negative R_J/proof in Pod S phase22; Pod E R_J task not audited by this role.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P22-Q1 | structured P6 hyperplanes Q/R positivity | **VALID FINITE/INDEPENDENTLY VERIFIED.** All 8 patterns reproduced by direct D6 enumeration; all C,T,R_full,L positive; min p_outer `.002224811` tie H; w2 19608/29/8 count agrees; finite only/no global proof. |
| P22-Q2 | broader Q optimization/extreme scans | **VALID NEGATIVE EMPIRICAL.** w1/w2/w3 feasible vertices/mixtures/rays/products/60 cosets/200 mixtures all positive; no Q<0/below H; SLSQP giant negatives infeasible status4/8 filtered; no global cert. |
| P22-Q3 | R_J on structured points | **VALID LIMITED VALUES POSITIVE.** pK 2.14769, mix.1 .39961, mix.5 1.43416; no negative/no proof in Pod S; Pod E not audited here. |

## 2. Receipts
- `outputs/audit_p22_receipts.{json,out}` — independent direct D6 enumeration of all 8 hyperplane patterns vs w4 values; Q(H) at both C0; search/SLSQP outlier notes.
- `outputs/phase22_pods_poll.log`; inherited receipts.
- Pod S w1 `01_multistart_p3.json`/best_p/README, w2 `01_hyperplane_K_orbits.json`/`02_ray_products.json`/`03_K_second_mixtures.json`, w3 `01_phase22_scan.json`/README, w4 `01_hyperplane_lines.json`/`02_P3_extremes.json`/README, w5 base audit/verify/README, lead `lead_K6_hyperplanes.json`.

## 3. Errata / scope notes
1. **SLSQP giant negative L infeasible:** status4/8 failures, huge negative p_min, filtered; `negative_found=False`; not Q<0. Best SLSQP H `.002224737436` has `p_min−1.12e−13` tolerance; strict feasible vertices≥`.002224737470`.
2. **Structured hyperplanes verified:** 8 patterns/direct D6 values match w4; all positive; min p_outer `.002224811` tie H; w2 counts19608/29/8; finite family only/no global proof.
3. **Broader searches:** w1/w2/w3 feasible all positive; no Q<0/below H; samples only, no SOS/certificate/global proof.
4. **R_J limited:** w2 K mixtures positive only; no negative/proof in Pod S; Pod E not audited.
5. **Scope/Theta:** Pod S root absent at close; Pod L absent; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase22 Pod S: all 8 structured P6 hyperplane patterns independently verified by direct D6 enumeration; all `C,T,R_full,L` positive; p_outer `.002224811` ties H minimum L. w1/w2/w3 multistart/rays/products/extreme scans find no feasible Q<0/below H; huge negative SLSQP values are infeasible status4/8 outliers filtered. R_J limited values on K mixtures positive only. No global proof/SOS certificate/counterexample; Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
