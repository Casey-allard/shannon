# c7-v-w3 — Phase-29 independent adversarial audit: n12 4D hitting-plane direct sum verified exact P12; R2/R_phi positive; R_J/R_full negativity persists at n12; no R2/R_phi counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-157`
**Write scope:** `runs/phase29/pod_v_verify/c7-v-w3/` only; phase0–28 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 29; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase29 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE29_RESULTS` absent at close—worker outputs/READMEs only. Pod E n12 work not separately audited.
>
> ## n12 direct-sum P12 point — VALID/INDEPENDENTLY VERIFIED
> `K9(best-R2 shear) ⊕ line(1,2,3)` in `F7^12`; rows:
> `[4,5,0,2,5,1,1,0,0,0,0,0]`, `[5,3,4,5,5,6,6,1,1,0,0,0]`, `[0,0,0,0,0,0,1,2,3,0,0,0]`, `[0,0,0,0,0,0,0,0,0,1,2,3]`.
> - |K|=2401, all 2400 nonzero hit `{3,4}`, `K∩D12={0}`; `D=K⊥∩D12` size **117**, `Z=3.241831803465`; `Z/7^8=5.6234929939e−7=θ^-12` residual `−9.5e−22`, so `W12p=θ^-12·1` and uniform `K⊥∈P12` is exact u1 minimizer.
> - **Independent D-trie:** `Ea=3.565491918657`, `target=2.099584862043`, `C_full=.112588932558`, `R_full=+.084426995957`;
> - `EC=[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1,.5878471828,1,1]`;
> - **`R_J=.060428640989`, `R2=.087541969856`, `R_phi=.668922237743` all positive**; `H−L=1.176138541482>R_phi`. Matches w5 additive values to `1e−12`.
>
> ## n12 direct sums and r1 shear probes — all R2/R_phi positive
> - lead×lead: `R2=.380506946052,R_phi=.657640101119,R_full=−.130694001636,R_J=.211297533799`.
> - **K*×K*: `R2=.061494215950,R_phi=.656389156946,R_full=.096342222157,R_J=−.040796239919`** (lowest n12 R2; R_J negative).
> - lead×K*: `R2=.221000581001,R_phi=.657014629032,R_full=−.017175889740,R_J=.085250646940`.
> - n9×line: bestR2×line `R2=.087541969856,R_phi=.668922237743`; bestRphi×line `R2=.342702698740,R_phi=.582173454102`; K*×line `R2=.193249530152,R_phi=.633175904368`; three lines `R2=.325004844355,R_phi=.609962651811`. Additivity checks ~`1e−14`.
> - w3 r1 n9-lead-split 20 probes: `R2∈[.39735035,.44658082]`, `R_phi∈[.66988029,.70918549]`, `R_full∈[−.17525950,−.06346403]`, `R_J∈[.26554330,.30249500]`; all R2/R_phi positive.
> - **R_J/R_full negativity persists at n12** (K*×K* R_J negative; lead×lead and lead×K* R_full negative), but all R2/R_phi positive; H−L `1.176138541482`.
>
> ## w2 n12 shear search — 8,725 sampled shears, no R2/R_phi counterexample
> `K12=K9×0+span{(u,L)}`, `L=(1,2,3)`, u sampled 1745 cosets mod K9 for each of **5 K9 bases** (bestR2,bestRphi,leadK6,Kstar,three_lines) = **8725 evaluations**:
> - Best R2 per base: `.0875419699,.3427026987,.3527558952,.1932495302,.3250048444` all positive.
> - Best R_phi per base: `.6689222377,.5821734541,.6338013765,.6331759044,.6099626518` all positive.
> - R_J best per base `.0349975,.2591267,.2449910,.1172473,.3040453` positive.
> - No `R2/R_phi≤0`; no lower than direct bestR2 `.08754197`; sampled cosets only (not all 117,649); not exhaustive/global; no certificate.
>
> ## w1/w4 status
> w1 n12 products and w4 n12 optimization scripts were still running at audit close with **no outputs dirs/files**; no claims/minima from w1/w4 audited; no negative R2/R_phi reported by them. w5 pass true on available data.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P29-N1 | n12 K9(bestR2)⊕line direct sum P12/R_J/R2/Rphi | **VALID n12 P12 POINT.** K2401/2400 hit,D117,Z=7^8θ^-12 residual−9.5e−22; independent D-trie R2 `.0875419699,R_phi .6689222377,R_J .060428641,R_full .084426996` positive; H−L1.176138541; matches w5. |
| P29-N2 | n12 direct products/r1 probes | **VALID PRODUCTS/R1 PROBES.** All R2/R_phi positive (min R2 `.061494 K*×K*`, min Rphi `.582173 bestRphi n9×line`); R_J negative K*×K* `−.040796`; Rfull negative lead×lead `−.130694`,lead×K* `−.017176`; additivity ~1e−14; no R2/Rphi counterexample. |
| P29-N3 | w2 n12 shear search | **VALID SAMPLED SEARCH.** 8725 shears across5 bases; best R2 `.08754197`..`.35275590` positive; best Rphi `.58217345`..`.66892224` positive; no R2/Rphi≤0; sampled only/no global proof. |
| P29-N4 | w1/w4 n12 output claims | **NO RESULT YET/RUNNING.** w1_n12_products/w4_n12_opt running at close, no outputs; no claims verified; no negative R2/Rphi reported. |
| P29-T1 | R2/Rphi cert/Pod roots/Theta | **NO R2/RPHI PROOF OR COUNTEREXAMPLE; Pod L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** R_J/Rfull negativity persists n12 only; R2/Rphi survive; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p29_receipts.{json,out}` — independent n12 K/P12/D-trie for K9(bestR2)⊕line; values vs w5; w2 coverage/minima; w3 direct/r1; w1/w4 absent status.
- `outputs/phase29_pods_poll.log`; inherited receipts.
- Pod S w1 `01_n12_products.py`, w2 `trie_lib.py`/`01_setup_n9.json`/`02_n12_shear_search.json`, w3 `01_n12_shear.json`/README, w4 `01_n12_search.py`, w5 `phase29_audit.json`/`verify_phase29_audit.json`/README.

## 3. Errata / scope notes
1. **n12 best-R2 direct-sum point:** K2401/2400 hit,D117,Z3.241831803465=7^8θ^-12 residual−9.5e−22, exact P12; independent R2 `.087541969856,R_phi .668922237743,R_J .060428640989,R_full .084426995957` positive; H−L1.176138541482; matches w5. No R2≤0/Rphi≤0.
2. **n12 direct products/r1 probes:** all R2/Rphi positive: lead×lead `.380507/.657640`; K*×K* `.061494/.656389`; lead×K* `.221001/.657015`; n9×line `.087542/.668922`, `.342703/.582173`, K*×line `.193250/.633176`, three lines `.325005/.609963`. R_J negative K*×K* `−.040796`; Rfull negative lead×lead `−.130694`,lead×K* `−.017176`; positivity relaxation false for R_J/Rfull but R2/Rphi survive.
3. **w2 n12 shear search:** 8725 sampled shears (1745 cosets×5 K9 bases); best R2 per base `.08754197,.34270270,.35275590,.19324953,.32500484` positive; best Rphi `.66892224,.58217345,.63380138,.63317590,.60996265` positive; no R2/Rphi≤0; sampled only/no global proof/cert.
4. **w1/w4 outputs:** scripts still running no outputs at close; no claims/minima verified from w1/w4; no negative R2/Rphi reported by them.
5. **Scope:** Pod S root absent close; Pod L absent; Pod E not separately audited; no R2/Rphi positivity proof/cert; no theta-tightness/Θ(C7) proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase29 Pod S: n12 4D hitting-plane direct sum K9(bestR2)⊕line independently verified exact P12 (K2401,2400 hit,D117,Z=7^8θ^-12); R2 `.0875419699`, R_phi `.6689222377`, R_J `.060428641`, R_full `.084426996` all positive; H−L `1.176138541`. n12 direct sums all R2/Rphi positive; R_J/Rfull negativity persists (K*×K* R_J−.040796; lead×lead R_full−.130694; lead×K* R_full−.017176). w2 8725 sampled shears across5 bases best R2 `.08754197–.35275590` positive, best Rphi `.58217345–.66892224` positive; w3 r1 probes positive R2/Rphi. w1 final 7 K4/order scans positive R2/Rphi (min R2 .0439109 K*⊕K*, min Rphi .5821735); w4 final tested5559 negative_count0 for R2/Rphi, min_R2 .08754197,min_Rphi .57389914 positive. No R2/Rphi≤0; no proof/certificate; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.

## Addendum — w1/w4 final outputs arrived near close (all R2/R_phi positive)
- **w1 final:** 7 n12 K4 verified exact P12 (|K|2401/2400 hit,D81..169). Order minima all R2/Rphi positive: lead⊕lead `.1194501310/.6546544379`; **K*⊕K* `.0439108645/.6395851596`**; K*⊕lead `.0816804977/.6394903284`; lead⊕K* `.0816804977/.6547492691`; n9bestR2⊕line `.0875419699/.6165358543`; n9bestRphi⊕line `.1899275727/.5821734541`; four lines `.3250048444/.6099626518`. R_J negative K*⊕K* `−.0407962399`; R_full negative lead⊕lead `−.1306940016`, mixed `−.0171758897`; no R2/Rphi≤0.
- **w4 final:** tested **5559**, **negative_count0 for R2/Rphi**, min_R2 `.087541969856` (baseline direct; searched best permutation `.0899069` higher), min_R_phi **`.573899143626` positive**; best_Rphi candidate A141,R2 `.348599872`,RJ `.272202479`,Rfull `−.047301849`; no R2/Rphi≤0; none below n6/n9 minima.
- Ledger P29-N4 updated: **VALID FINAL w1/w4 / R2,R_PHI POSITIVE.**
