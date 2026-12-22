# c7-v-w3 — Phase-36 independent adversarial audit: four n21 7D hitting direct sums verified exact P21; R2/R_phi all positive, min R2 .050201623218 / min R_phi 1.067434641 > n9 minima; no drop below n9; w2 only log, w4 outputs absent, w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-178`
**Write scope:** `runs/phase36/pod_v_verify/c7-v-w3/` only; phase0–35 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 36; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase36 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE36_RESULTS` absent at close—worker outputs only. Pod E exists not audited here.
>
> ## Summary
> Four n21 direct-sum bases verified by w1/w5: all `|K|=823543`, nonzero `823542`, `hitting_bad=0`, `K∩B21={0}` ⇒ uniform `K⊥` exact P21 (`|K⊥|=7^14`). **All R2/R_phi positive; min R2 `.050201623218` ≫ n9 `.006290758767`; min R_phi `1.067434641` > n9 global `.429682791`.** **No drop below n9 and no R2/R_phi≤0 in n21 direct sums.** R_J negative only C/D, positive AB/E; R_full positive all. w2 only search.log (no final JSON); w4 outputs empty; w5 early pass false/incomplete/core direct-sum true.

## 1. n21 direct sums — VALID exact P21 values
| basis | D | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|
| AB n9bestR2²⊕line | 4563 | **.093832728623** | **1.185353812532** | .039606070889 | .087602780826 |
| C n12bestR2+n9bestR2 | 4719 | **.050201623218** | **1.171275675179** | **−.015467806188** | .099518007026 |
| D n15best+n6bestR2 | 4719 | **.050201623218** | **1.171275675179** | **−.029714103487** | .099518007026 |
| E seven lines | 2187 | **.568758477621** | **1.067434640676** | .568758477621 | .568758477621 |

- Every basis verify: size823543, nonzero823542, hitting_bad0, K∩B21=1 (zero only) ⇒ exact P21; w3 `H−L21=2.058242447593166`.
- Additivity: AB `R2=2×.006290758767+.081251211089` diff `−7e−16`; Rphi `2×.516431574789+.152490662954=1.185353812532` diff `2.1e−14`; seven lines additive diffs ~`7e−15`. w5 direct-sum n9best²+line D4563,R2 `.093832728623`,Rphi `1.185353812532`,RJ `.039606070889`,Rfull `.087602780826`,H−L21 `2.058242447593`; additivity diffs R2 `−8e−15`,Rphi `7e−15`,RJ `−2.7e−13`.
- **Min R2 `.050201623218` > n9 `.006290758767`; min R_phi `1.067434641` > n9 `.429682791`.** No R2/Rphi≤0; no drop below n9.

## 2. w3 n21 theory — VALID
`H−L21=2.058242447593166`; extension `K21={(k,φ(k)+tL)}` hitting for all linear φ (first-nonzero-block argument); distinct shears `7^12=13,841,287,201`; `D3∩L⊥={0,±v}`, `v=(1,1,6)`, `D21` depends only on `s(k)=v·φ(k)∈K18*` (dim6) ⇒ **effective shears `7^6=117649`**. Direct sums values as above; n15+n6 R2 `.050201623225`; seven lines `.568758477621/Rphi1.067434640676`; n18best+line same AB. Phase34 n15+n3 shear R2 `.040017` quoted not recomputed here. No all-n/global proof.

## 3. Search outputs — NO FINAL n21 RESULTS at close
- `w2_n21_shears/outputs` only `search.log` (no summary JSON/candidate/cert): `KEY n9bestR2_x2 baseline R2 0.09383272862306091 Rphi 1.185353812535793 D 4563`; `sparse1 done evals [37] bestR2 (0.09383272862306091,[0,0,0,0,0,0]) bestPhi (1.162844131890754,[0,0,1,0,0,0]) sec1.6`. R_phi improved AB baseline to `1.162844131891` but **> n9 R_phi `.429682791`**; R2 no drop/negative.
- `w4_n21_search/outputs` **EMPTY**; only scripts; w1 order scan no output; processes running. **No n21 candidate beating n9 `.006290758767` or R2/R_phi≤0 verified; no final minima/cert.**

## 4. w5 audit — EARLY INCOMPLETE
`verify`: **`pass:false`, `audit_complete:false`, `core_checks_pass:true`**; independent direct-sum n9best²+line D4563/additivity validated (values above; diffs R2 `−8e−15`,Rphi `7e−15`,RJ `−2.7e−13`); reason early: no Phase36 w2/w4 search/candidate outputs at its run; discrepancies no w2/w4 outputs/candidates unaudited. w2 baseline log later appeared but no final JSON; w4 outputs still absent; w5 not updated. No final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P36-N21 | n21 direct sums/P21 values | **VALID n21 DIRECT SUMS/P21 EXACT.** All four bases hit823542/size823543/exact P21; R2/Rphi positive; min R2 `.050201623218`≫n9, min Rphi `1.067434641`>n9; RJ negative C/D only; Rfull positive; no drop/negative. |
| P36-T1 | w3 n21 theory/hitting/shears | **VALID THEORY.** H−L21; triangular shears preserve hitting; distinct7^12/effective7^6; direct sums positive; no all-n proof. |
| P36-S1 | w2/w4/order search/drops/negatives | **NO FINAL SEARCH RESULT.** w2 only search.log baseline+sparse37 evals bestR2 baseline `.093832728623`,bestPhi `1.162844131891` positive >n9 Rphi; w4 outputs empty; no final minima/cert; no drop below n9 or R2/Rphi≤0 verified. |
| P36-A1 | w5 final PASS/audit | **EARLY INCOMPLETE/NO FINAL PASS.** pass false/audit_complete false/core true; direct-sum calibration valid; candidate search unaudited/no cert. |
| P36-TH | counterexample/Theta/roots | **NO R2/RPHI≤0 COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata
- `outputs/audit_p36_receipts.{json,out}` — bases values, AB/seven-lines additivity checks, w5 direct-sum/additivity, w3 theory, w2 log tail, output status, w5 early pass/discrepancies.
- `outputs/phase36_pods_poll.log`; inherited receipts.
- Errata: (1) all four n21 bases verified hitting823542/size823543/exact P21; R2 `.093832728623`(AB),`.050201623218`(C,D),`.568758477621`(E); Rphi `1.185353812532,1.171275675179,1.171275675179,1.067434640676`; RJ negative C/D only; all R2/Rphi positive,min R2≫n9,min Rphi>n9; no drop/negative. (2) w2 only search.log baseline+sparse37 evals bestR2 baseline,bestPhi1.162844131891 positive >n9 Rphi; no final JSON/cert; w4 outputs empty; w1 order no output. (3) w3 H−L21 2.058242447593; triangular shears hitting; distinct7^12/effective7^6; n15+n3 `.040017` prior not recomputed; no all-n proof. (4) w5 early pass false/incomplete/core true; direct-sum n9best²+line validated; w2 log later no final outputs; w4 still absent; w5 not updated. (5) Pod S root/Pod L absent; Pod E not audited; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 7. Bottom line
Phase36 Pod S: four n21 direct sums verified exact P21—all **R2/R_phi positive**, min R2 `.050201623218`≫n9 `.006290758767`, min R_phi `1.067434641`>n9 `.429682791`; R_J negative at C/D only; Rfull positive all; no drop below n9/no negative. w3 theory H−L21 `2.058242447593`, triangular shears preserve hitting, distinct7^12/effective7^6. w2 only search.log baseline + sparse37 evals (bestR2 baseline,bestPhi `1.162844132` positive >n9 Rphi); w4 outputs empty; no final n21 minima/cert. w5 early pass false/incomplete/core direct-sum true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
