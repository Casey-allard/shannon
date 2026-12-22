# c7-v-w3 — Phase-28 independent adversarial audit: n9 3D hitting-plane P9 point verified; R_J NEGATIVE (−.02082257) while R2 near-zero positive (+.0062907588) and R_phi positive (+.51643157); no R2/R_phi counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-154`
**Write scope:** `runs/phase28/pod_v_verify/c7-v-w3/` only; phase0–27 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 4 candidate verdicts, 4 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 28; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase28 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE28_RESULTS` absent at close—worker outputs only; w5 final `pass:true,audit_complete:true,discrepancies:[]`. Pod E n9 work not separately audited.
>
> ## n9 best-R2 hitting-plane point — VALID/INDEPENDENTLY VERIFIED in P9
> `K` rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`; |K|=343, all342 nonzero hit `{3,4}`, `K∩D9={0}`; `D=K⊥∩D9` size39, `Z=2.41597735261586`; `Z/7^6=2.0535468662e−5=θ^-9` residual `−2.4e−20`, so `W9p=θ^-9·1` constant and uniform `K⊥∈P9` is exact u1 minimizer (Fourier zero-mode/hitting).
> - **Independent D-trie:** `Ea=2.801243955546`, `target=1.649547815037`, `C_full=.191527553174`, `R_full=+.003175784869>0`;
> - `EC=[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1]`;
> - **`R_J=−.020822570100 NEGATIVE`**, **`R2=+.006290758767 POSITIVE` (very near zero, below n6 min `.02195543`)**, **`R_phi=+.516431574789 POSITIVE`**; `H−L=.882103906111>R_phi`. Matches w4 best_R2 to `1e−12`.
> - Thus R_J positivity is false on a genuine P9 point too (already false on n6 K*); R2/R_phi remain positive here. **No R2≤0/R_phi≤0; no negative H−L.**
>
> ## Fixed-shear and coordinate-order scans — all R2/R_phi positive
> - w2: `K=K6+span{(u,L)}`, `L=(1,2,3)`, u over all 2401 cosets mod K6 for 8 K6 reps → **19,208 shears**, fixed order; global minima `R_J=.1602655203, R2=.2437536333, R_phi=.4574719889` all positive. Direct u0: lead K6+K3 `R2=.271504684,R_phi=.481310714,R_J=.186899978,Rfull=.015904210`; Kstar+L3 `R2=.111998319,R_phi=.480685241`; three lines `R2=.243753633,R_phi=.457471989`.
> - w1: lead K9 **593 coordinate orders**: min `R_J=.1033829897,R2=.1409762766,R_phi=.4876309600` all positive; base values match; H−L9 `.8821039061`. w5 final verify `pass:true,audit_complete:true,discrepancies:[]`. Scans finite/nonexhaustive.
>
> ## w4 broader n9 search — R2 minimum positive near zero; R_phi minimum positive
> - Tested **3125** n9 evaluations (101 n6 planes ×25 shears +300 hill-climb each for R2/R_phi) + local 3000 each; best R2 `.006290758767` at verified point above (`R_J−.02082257,R_phi .51643157,R_full+.00317578`).
> - Best R_phi **`.429682791149`** positive at `K=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]`, `R2=.2614514877,R_J=.2026295731,R_full=−.0471444425`; local mutations no improvement.
> - `negative_metrics_count=1874` counts any nonpositive metric, mostly R_J/R_full; **R2 and R_phi stayed positive in every tested plane**. General random3×9 r3: 0/3000 hitting found; r2 not constructed. Not exhaustive/all-n; no positivity proof/certificate.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P28-N1 | n9 best-R2 hitting point P9/R_J/R2/Rphi | **VALID n9 P9 POINT.** K343/342 hit,D39,Z=7^6θ^-9; independent D-trie R_J `−.0208225701<0`, R2 `.006290758767>0`, R_phi `.5164315748>0`, R_full `+.003175785>0`, H−L `.882103906`; matches w4. R_J positivity fails n9; R2/R_phi survive; no R2/Rphi counterexample. |
| P28-N2 | w2 fixed-shear/w1 order scans | **VALID FINITE SCANS.** 19208 shears min RJ .1602655,R2 .2437536,Rphi .45747199 positive; 593 orders lead K9 min RJ .103383,R2 .1409763,Rphi .487631 positive; w5 pass true complete; fixed order/nonexhaustive. |
| P28-N3 | w4 broader search/structure | **VALID SAMPLED SEARCH.** 3125+local3000; best R2 `.0062907588>0`, best R_phi `.4296828>0`; negative count mostly RJ/Rfull; no R2/Rphi≤0; random general0/3000; r2 not constructed; no global proof. |
| P28-T1 | certificates/Pod roots/Theta | **NO R2/RPHI PROOF OR COUNTEREXAMPLE; Pod L ABSENT; Pod S root absent at close; NO Θ(C7) PROOF.** R_J negativity on P9 kills positivity relaxation only; hierarchy/H−L preserved; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p28_receipts.{json,out}` — independent K hitting/D9/D-trie for best-R2 candidate; Z=m relation; EC/Elog/Ephi/R_J/R2/Rphi/Rfull; comparisons w4; w1/w2/w5 summaries.
- `outputs/phase28_pods_poll.log`; inherited receipts.
- Pod S w1 `01_n9_eval_orders.json`/summary/README,w2 `01_shear_scan.json`/`02_summary.json`/README,w3 `01_structure.json`,w4 `01_shear_search.json`/`02_more_local.json`/README,w5 `phase28_audit.json`/`verify_phase28_audit.json`/README.

## 3. Errata / scope notes
1. **n9 best-R2 point:** K rows above verified size343,342 hit,D39,Z=2.41597735=7^6θ^-9; independent R_J `−.02082257` NEGATIVE,R2 `.0062907588` POSITIVE near zero,R_phi `.51643157` positive,R_full `.00317578` positive,H−L `.882103906`; matches w4. R_J positivity also refuted on genuine P9; no R2/Rphi≤0.
2. **w2/w1 scans:** 19208 fixed-order shears global mins RJ .1602655,R2 .2437536,Rphi .45747199 positive; 593 lead-K9 orders min RJ .103383,R2 .140976,Rphi .487631 positive; finite/fixed order, not exhaustive; w5 pass true complete.
3. **w4 coverage:** 3125 evaluations+local3000; best R2 `.006290758767>0`, best R_phi `.429682791149>0`; negative_metrics_count1874 any nonpositive metric mostly R_J/Rfull; random general3×9 0/3000; r2 not constructed; no global proof/certificate.
4. **R_J negativity consequence:** R_J positivity false on P9; R_J still valid lower bound (`R_J≤R2≤Rphi≤H−L`); only R_full (n6) and R_J (n6 K*/n9) positivity killed; R2/R_phi live, unproved.
5. **Scope:** Pod S root absent at close; Pod L absent; Pod E not separately audited; no R2/Rphi positivity proof/cert; no theta-tightness/Θ(C7) proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase28 Pod S: n9 shear-search best-R2 K independently verified exact P9 hitting plane; **R_J=−.0208225701<0** (R_J positivity also refuted on genuine P9), **R2=+.0062907588>0** near zero, **R_phi=+.5164315748>0**, R_full `+.003175785>0`, H−L `.882103906>0`. w2 19208 fixed-order shears and w1 593 orders all R_J/R2/Rphi positive; w4 broader search best R2 `.0062907588`, best R_phi `.4296828`, both positive; negative count mostly R_J/R_full; no R2/Rphi counterexample. w3 splitting analysis no r2 construction/r3 example; no positivity proof/certificate. Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
