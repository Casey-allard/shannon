# c7-v-w3 — Phase-31 independent adversarial audit: collision-variance envelope G verified but certification lower bound NEGATIVE (−.005204); w4 14,042 evals no R2/Rphi≤0; w1 Y-distributions INVALID (EC>1, R2=−23); w5 incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-163`
**Write scope:** `runs/phase31/pod_v_verify/c7-v-w3/` only; phase0–30 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 31; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase31 dirs `pod_s_spectral`, `pod_v_verify`; **`pod_e_entropy` and `pod_l_lower` ABSENT**. Pod S root `PHASE31_RESULTS` absent at close—worker outputs only w1–w5.
>
> ## Collision-variance Jensen-gap envelope — VALID derivation, NEGATIVE certification result
> Correct baseline independent moments (w5/Phase30 verified): `EC=[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1]`; `Elog=[.4304494072,.2010158040,.5101149408,.2007069200,0,.3135515017,0,0,0]`; `R2=.006290758767`, `R_J=−.020822570100`, target `1.649547815037`.
> - Exact identity **`R2=R_J+Σ gaps`** holds; `ΣElog=1.655838573804`, `Σ−lnEC=1.628725244937`, gap sum **`.027113328867`**.
> - For `Y=−ln C∈[0,L=ln7]`, sharp bounded mean/variance lower envelope `G(μ,v)=ln[(d² e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`, two-point extremizer `{a,L}`. My recompute: **`G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]`**, `ΣG=.015618537452`; each `G≥0` and `G≤actual gap`; matches w2/w3 to `1e−11`.
> - **Certification lower bound `R_J+ΣG=−.005204032648 <0`; optimal envelope constant `c_env=(ΣG+R_J)/9=−.000578225850 <0`.** Envelope captures only `.01561854` of gap `.02711333` (**57.6%**), shortfall `.011494791415`.
> - Thus mean+variance marginals **cannot certify positive R2** at n9 baseline; this is a valid negative result, not a proof/certificate. w3 also notes G not jointly convex (332/1000 random midpoint violations).
>
> ## w4 flattening/local search — VALID sampled, no R2/Rphi≤0
> - tested **14042** (15.08 s); **`negative_R2_count=0`**, **`R2_lower_than_baseline_count=0`**, **`gap_lower_than_baseline_count=1`**.
> - Best R2 = baseline **`.006290758767`** positive; best R_phi **`.464045191372`** positive (permutation candidate).
> - Best-gap candidate K `[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]` A33: `R2=.125286164,R_J=.108207722,R_phi=.483797850,R_full=.129422322`, gap sum `.0170784<baseline .0271133` but R2 positive.
> - No R2/Rphi≤0; sampled only.
>
> ## w1 Y_i distributions/cumulants — REFUTED / INVALID OUTPUT
> - w1 reports **`EC_i=[.6502168169,2.2757801921,5.6375011373,8.7420695173,23.0,19.4359267126,39,39,39]`**—**eight values >1**, impossible for `C_i=Σq²≤1`; `mean_mu` levels1–8 negative (e.g level1 `−.822322935`, level2 `−1.72944`); many variance0; sums **`R2=R_J=−23.032311598`, `R_phi=−1.115222881`**.
> - Its **own verification flags** `EC_max_abs_diff_to_expected=38.0` and expected `R2=.006290758767`.
> - **Must NOT use w1 Y-distributions/cumulants.** Correct independent moments from w5 baseline: level1 Y mean `.201015804`, var `.004798711`, κ3 `.000480695`, κ4 `7.11797e−05`; level2 mean `.510114941`, var `.029922283`, κ3 `−.01292757`, κ4 `.00682728`.
> - A w1 process was still running at close; current w1 JSON remains erroneous.
>
> ## w5 audit — INCOMPLETE at close
> - `verify_phase31_audit.json`: **`pass:false`, `audit_complete:false`**; discrepancies: w1_Yidist erroneous must not be used; w4_flattening had only script at audit time. w4 output later appeared (valid tested14042 no R2 negative) but w5 was not updated.
> - Valid `phase31_audit.json` contains baseline independent moments only; no final PASS/certificate. My recompute confirms baseline moments and w1 invalidity.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P31-E1 | sharp G(μ,v) envelope / sum lower bound | **VALID NEGATIVE ENVELOPE/NO CERT.** Identity R2=RJ+gap holds; G sum `.015618537452` recomputed; `R_J+ΣG=−.005204032648<0`, c_env `−.00057822585<0`; captures57.6% gap; cannot certify positive R2; not proof/certificate; G not jointly convex. |
| P31-F1 | w4 flattening/local search | **VALID SAMPLED SEARCH/NO COUNTEREXAMPLE.** tested14042, negative_R2_count0, R2_lower_count0, gap_lower_count1; best R2 baseline `.006290758767` positive; best Rphi `.464045191372` positive; best-gap R2 `.125286164` positive; no R2/Rphi≤0. |
| P31-W1 | w1 Y distributions/cumulants | **REFUTED/INVALID OUTPUT.** EC>1 eight levels impossible, negative means, R2=RJ=−23.0323, own verification EC diff38; w5 flags erroneous; cumulants must not be used; correct moments from w5 independent baseline. |
| P31-A1 | w5 final PASS/audit | **INCOMPLETE/STALE; NO CERTIFICATE.** pass:false,audit_complete:false; flags w1 erroneous and w4 outputs absent at its run (w4 later output not re-audited); phase31_audit baseline only. |
| P31-T1 | R2/Rphi proof; Pod roots; Theta | **NO R2/RPHI PROOF OR COUNTEREXAMPLE; Pod S root/Pod E/Pod L ABSENT; NO Θ(C7) PROOF.** R_J negative baseline persists; no theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p31_receipts.{json,out}` — independent identity/EC moments, G recompute from two-point formula, ΣG/lower bound/c_env/shortfall; w4 totals/minima; w1 EC>1 invalid diagnostic; w5 pass false/discrepancies.
- `outputs/phase31_pods_poll.log`; inherited receipts.
- Pod S w1 `01_Y_distributions.json`(INVALID)/script,w2 `01_baseline_moments.json`/`02_envelope_baseline.json`/`03_summary.json`/README,w3 `01_envelope.json`/README,w4 `01_flattening.json`/README,w5 `phase31_audit.json`/`verify_phase31_audit.json`/README.

## 3. Errata / scope notes
1. **w1_Yidist INVALID:** EC eight>1 impossible; negative mean_mu levels1–8; sums R2=RJ=−23.0323,Rphi=−1.1152; own verification EC diff38. Must not use w1 cumulants/distributions. Correct EC `[.6502168,.8197988,.6108930,.8187468,1,.7358231,1,1,1]`, Elog sum `1.655838573804`, w5 independent moments valid. w1 process still running at close, output erroneous.
2. **w2/w3 envelope valid negative:** recomputed G sum `.015618537452`; `R_J+ΣG=−.005204032648` NEGATIVE; c_env `−.00057822585` negative; captures only57.6% of gap `.0271133289`; cannot certify R2>0 baseline; G not jointly convex; not proof/certificate.
3. **w4 flattening:** tested14042, negative_R2_count0, R2_lower_than_baseline_count0, gap_lower_than_baseline_count1; best R2 baseline `.006290758767` positive, best Rphi `.464045191372` positive; best gap R2 `.125286164` positive; no R2/Rphi≤0; sampled only.
4. **w5 audit:** pass false/audit_complete false at close; flags w1 erroneous and w4 outputs absent at its run; w4 later output not re-audited; baseline valid only; no final pass/certificate.
5. **Scope:** Pod S root absent close; Pod E/Pod L absent phase31; no R2/Rphi proof/cert; no theta-tightness/Θ(C7) proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase31 Pod S: w2/w3 collision-variance envelope is valid but **cannot certify R2>0** — ΣG `.015618537452`, `R_J+ΣG=−.005204032648<0`, c_env `−.00057822585<0`, captures57.6% of gap `.02711333`. w4 flattening tested14042, negative_R2_count0/R2_lower_count0; best R2 baseline `.006290758767`, best Rphi `.464045191372` positive; no R2/Rphi counterexample. **w1 Y-distributions/cumulants output is invalid** (EC>1 eight levels, R2=RJ=−23.03; own verification flags; must not use); w1 still running at close. w5 audit pass false/incomplete flags w1 erroneous/w4 outputs absent at its run; w4 later output not re-audited. Pod S root/Pod E/Pod L absent; no R2/Rphi proof/cert; no Θ(C7) proof; corridor unchanged.
