# c7-v-w3 — Phase-32 independent adversarial audit: support L=ln3 2-moment envelope FAILS baseline by .000944; 3-moment Hermite G3 numerically closes gap (R_J+ΣG3≈+.0062625, baseline-only, not exact/all-n); w1 current valid; w5 pass with 3 discrepancies; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-166`
**Write scope:** `runs/phase32/pod_v_verify/c7-v-w3/` only; phase0–31 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 32; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase32 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE32_RESULTS` absent at audit close—worker outputs only. Pod E exists but not audited here.
>
> ## Support range and C_i≥1/3 — VALID
> Baseline n9 best-R2 K has max conditional support `[3,3,3,3,1,3,1,1,1]` ⇒ `C_i=Σq_i²≥1/3`, `Y_i=−ln C_i∈[0,ln3]`; all actual `Ymax≤ln3`. Deterministic levels support1 give Y=0.
>
> ## 2-moment / support-sharpened L=ln3 envelope — VALID NEGATIVE, fails at worst baseline
> - My independent recompute from w4 accurate `EY,VarY`: `G(μ,v;L₃)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, `d=L₃−μ`, sum **`.0198784628659468`**; matches w4 `G_L3_sum=.019878463`; support-dependent `L_i=ln(maxsupport)` gives same `G_support=.019878463` at baseline.
> - `R_J=−.020822570100`, `R2=.006290758767`, gap sum `.027113328867`; **`R_J+ΣG₂=−.000944107234 <0`**, **shortfall `−R_J−ΣG₂=+.000944107234 >0`** ⇒ 2-moment and support-dependent envelopes **cannot certify R2>0** at n9 baseline (fail by `.0009441`).
> - w4 all-crystal table: **only `n9_bestR2` has positive shortfall `.000944107`**; all other rows have negative shortfall (2-moment L=ln3 would certify their positivity); 647 random n6 planes `positive_shortfall_count=0`. No R2/R_phi≤0 counterexample.
>
> ## 3-moment Hermite/skewness G3 — CONDITIONAL NUMERICAL BASELINE CERTIFICATION (not complete proof)
> - w3 Hermite two-point formula using baseline first3 moments: nodes inside `[0,ln3]`; **`ΣG₃=.0270850872719284`**, **`R_J+ΣG₃=.0062625171721949 >0`**, `c3=.000695835241355` (actual `c0=.000698973196345`), loss `2.82415949e−5`, max Hermite grid violation `0.0`, `G3_certifies_positive=True`.
> - Analytic Hermite cubic `q≤e^{−y}` via `f^{(4)}=e^{−y}>0`; with identical first3 moments `E_actual q(Y)` equals two-point moment value; so mathematically sound up to floating moments/D-trie.
> - **w5 independent dual-adjusted:** `ΣG₃=.0270851463530112`, **`R_J+ΣG₃=.0062625762532808>0`**, `c_env3=.00069584180592`, `test sumG3>=-RJ True`. Margin ≈`.0062625` robust vs ~1e−7 errors.
> - **w2 raw LP values caution:** sum `.0270853788867214`, but per-level G3 exceeds actual gaps at levels1,3 by `+8.7e−8,+7.8e−8`; dual dense slack ~`−1e−7` ⇒ raw per-level values are numerical overestimates/not valid upper comparison; w5 flags must correct downward. w5 adjusted sum `.027085146353` or w3 Hermite `.027085087272` are conservative and positive-margin.
> - **Scope:** baseline K only, float moments, no exact rational/interval certificate, no all-crystal G3, no all-n/uniform proof; not a complete `Θ(C7)` proof.
>
> ## w1 current state — VALID FINAL AFTER CORRECTION
> Current w1 `n9_baseline`: `baseline_validation.all_match=True`, maxdiffs EC `2.88e−13`, mu `4.29e−13`, var `4.28e−13`, κ3 `5.28e−13`; `D=39`, `Ea=2.801243955546`, `EC0=.6502168169`. Earlier w1 erroneous state (D1,Ea0,EC all1,all_matchFalse) was replaced before audit close; **w5 discrepancy calling w1 erroneous is stale** (w5 ran before fix). Current w1 moments/crystals usable within float accuracy.
>
> ## w5 audit — PASS true/complete true, with 3 substantive discrepancies
> 1. w2 raw G3 slightly exceeds actual at levels1,3 / dual slack `−~1e−7` — must correct downward.
> 2. w1 n9_baseline erroneous/stale — now corrected after w5 run.
> 3. w4 is a **2-moment/support** envelope, not sharp 3-moment G3; not comparable; baseline `.019878463<−R_J`, shortfall `+.000944107` cannot certify baseline.
> w5 independently recomputed baseline atoms/moments and conservative adjusted G3; pass refers to its checks, not exact certificate/all-crystal G3/all-n proof.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P32-E1 | L=ln3/support 2-moment envelope | **VALID NEGATIVE/NO CERT.** Support≤3/Y≤ln3 valid; G2 sum `.019878462866`, `R_J+ΣG2=−.000944107234<0`, shortfall `+.000944107`; only n9_bestR2 positive-shortfall row; random647 none; fails baseline; no R2/Rphi negative. |
| P32-E2 | 3-moment Hermite G3 closes baseline gap | **CONDITIONAL NUMERICAL BASELINE CERT/NOT COMPLETE PROOF.** w3 ΣG3 `.027085087272`, `R_J+ΣG3=.006262517172>0`, loss2.824e−5, Hermite violation0; w5 adjusted `.027085146353`, `R_J+ΣG3=.006262576253>0`, test True; w2 raw overestimates levels1,3 by~8e−8 must correct; baseline-only float, no exact/all-n certificate. |
| P32-M1 | w1 moments/crystals current validity | **VALID FINAL AFTER CORRECTION.** Current baseline all_matchTrue,diffs~3e−13,D39,Ea2.80124,EC.650217; earlier erroneous state replaced before close; w5 flag stale; current usable within float accuracy. |
| P32-A1 | w5 audit PASS | **PASS WITH DISCREPANCIES / CONDITIONAL.** pass true,audit_complete true; 3 discrepancies (w2 raw overestimate,w1 stale,w4 2-moment not G3); w5 independent atoms + adjusted G3 valid; no exact/global certificate. |
| P32-T1 | R2/Rphi counterexample/proof; roots; Theta | **NO COMPLETE R2/RPHI PROOF OR COUNTEREXAMPLE; Pod S root absent at audit; Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p32_receipts.{json,out}` — independent G2 L=ln3 recompute/shortfall; w3 G3 sum/margin; w5 adjusted independent G3; w2 raw excess at levels1,3; current w1 validation; w4 all rows positive-shortfall list/random; w5 pass/discrepancies.
- `outputs/phase32_pods_poll.log`; inherited receipts.
- Pod S w1 `01_moments_crystals.json`/summary/README,w2 `01_moments3.json`/`02_g3_raw.json`,w3 `01_g3.json`/README,w4 `01_envelopes.json`/README,w5 `phase32_audit.json`/`verify_phase32_audit.json`/README.

## 3. Errata / scope notes
1. **w2 raw G3:** per levels1,3 exceeds actual gaps by `+8.7e−8,+7.8e−8`; dual dense slack~`−1e−7`; raw values numerical overestimates/not valid upper comparison; w5 flags correct downward. Raw sum `.027085378887`; use w5 conservative adjusted `.027085146353` or w3 Hermite `.027085087272`; both `R_J+ΣG3≈+.0062625`.
2. **w4 2-moment/support envelope:** computes `G(μ,VarY;L_i)`, not 3-moment G3; baseline sum `.019878462866`, `R_J+ΣG2=−.000944107234<0`, shortfall `+.000944107`; only n9_bestR2 positive shortfall, others negative, random647 zero; cannot certify baseline; not comparable to G3.
3. **G3 baseline:** w3 sum `.027085087272`, `R_J+ΣG3=.006262517172>0`; w5 adjusted `.027085146353`, `.006262576253>0`, test True; loss2.824e−5; Hermite violation0; baseline K only,float, no exact interval/rational cert, no all-crystal G3/all-n proof.
4. **w1 current state:** current corrected `all_matchTrue`, diffs~3e−13,D39,Ea2.80124,EC.650217 valid; earlier erroneous state replaced before close; w5 w1 discrepancy stale.
5. **w5/root/Theta:** w5 pass true/complete true with 3 discrepancies; no exact/global cert; Pod S root absent audit close; Pod L absent; Pod E not audited; no Θ(C7) proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 4. Bottom line
Phase32 Pod S: support range `C_i≥1/3,Y∈[0,ln3]` valid. **2-moment/support L=ln3 envelope fails** at n9 baseline: ΣG2 `.019878462866`, `R_J+ΣG2=−.000944107234<0`, shortfall `+.000944107`; only positive-shortfall row, others/random647 certify. **3-moment Hermite G3 numerically closes baseline gap:** w3 ΣG3 `.027085087272`, `R_J+ΣG3=.006262517172>0`; w5 independent adjusted ΣG3 `.027085146353`, `.006262576253>0`, test True; w2 raw slightly overestimates levels1,3 (~8e−8), must use adjusted. Baseline-only float, no exact/interval/all-crystal/all-n certificate; not complete Θ proof. w1 current valid all_matchTrue (earlier error replaced; w5 stale flag). w5 pass true with 3 discrepancies; no R2/Rphi counterexample; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
