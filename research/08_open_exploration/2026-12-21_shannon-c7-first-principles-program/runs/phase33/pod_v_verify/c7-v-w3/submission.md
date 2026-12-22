# c7-v-w3 — Phase-33 independent adversarial audit: exact u1 bracket verified; w4 4-moment G4 numerically certifies baseline R2>0 (.006287979784) but G5 raw overestimates actual by 3.066e−8 (rounded inputs, not exact); w1/w2/w3 interval cert outputs absent/running; w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-169`
**Write scope:** `runs/phase33/pod_v_verify/c7-v-w3/` only; phase0–32 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 33; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase33 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE33_RESULTS` absent at audit close—worker outputs only. **w1_exact_field/w2_g3_interval/w3_barG_interval outputs dirs EMPTY at close (scripts only, processes running)**; Pod E exists not audited here.
>
> ## Exact u1 cubic isolation — VALID exact constant result
> Independently checked with Fractions: `P=x³−2x²−x+1`, `a=554958132087/10¹²`, `b=554958132088/10¹²`, width `1e−12`; `P(a)>0`, `P(b)<0`, `P′(a),P′(b)<0`, `P″(b)=6b−4<0` ⇒ `P′<0` on bracket, unique root; `P(1)=P(−1)=−1` ⇒ no rational root/irreducible cubic. Matches w5 `core_checks_pass:true`. **Certifies u1 isolation only, not R2/G3/barG/Theta.**
>
> ## w4 4-moment quartic envelope — conditional numerical baseline certification
> - `ΣG4=.0271105498832693` vs actual gap `.027113328867`: residual **`2.7789837e−6`**; **`R_J+ΣG4=.006287979784>0`** (margin ~`.006288`).
> - Sum max quartic dual dense-grid violations `1.1589379e−7`; subtracting all violations still positive ~`.006287864`.
> - Rounded-atom `Σg=.027113359526` differs actual gap by `3.066e−8`. G4 residual levels: level1 0; level2 `1.384e−6`; level3 `2.75e−10`; level5 `1.425e−6`. HiGHS/quartic dual float64, grid violation>0; **no exact rational/interval certificate; baseline K only**.
>
> ## w4 5-moment G5 — caution: raw value exceeds actual (rounded-input overestimate), cannot cite exact match
> - Raw `ΣG5=.0271133595288` **exceeds actual gap `.027113328867` by `3.06618e−8`**; `R_J+ΣG5=.006290789429` **exceeds actual R2 `.006290758767` by `3.066e−8`**—impossible for a valid lower bound.
> - Cause: rounded atom probabilities (6 decimals) inputs; w4 README acknowledges within rounded-atom input error ~`3e−8`. G5 level3 max violation `5.07e−8`, sum `5.099e−8`. **Raw G5 not a valid exact lower-bound comparison; no exact R2 match/interval cert.**
>
> ## Rigorous interval certificates w1/w2/w3 — NO OUTPUTS at close
> - `w1_exact_field/outputs`, `w2_g3_interval/outputs`, `w3_barG_interval/outputs` are **empty**; only scripts exist and processes are still running. No rational interval moment/log/exp/G3/barG enclosures produced or audited; **no distribution-free/uniform all-n interval certificate established**.
> - w5 verify: **`pass:false`, `audit_complete:false`, `core_checks_pass:true`**; reason: exact u1 isolation verified, but no w1/w2/w3 interval certificate or w4 G4 output at its run. w4 output appeared later but w5 not updated; discrepancy stale for w4 only; interval certs still absent.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P33-U1 | exact u1 cubic isolation/minpoly | **VALID EXACT CONSTANT ISOLATION.** Independent Fraction check bracket width1e−12, P sign change, P′<0, P″(b)<0, P±1=−1 irreducible; matches w5 core; not R2/envelope/Theta proof. |
| P33-G4 | w4 4-moment quartic baseline cert | **CONDITIONAL NUMERICAL BASELINE CERT.** ΣG4 `.027110549883`, residual `2.779e−6`, `R_J+ΣG4=.006287979784>0`; sum dual violations `1.159e−7` subtract still ~`.006287864>0`; float64/HiGHS baseline only, no exact/interval cert. |
| P33-G5 | w4 5-moment G5 exact closure/R2 match | **OVERCLAIM IF EXACT / NUMERICAL ROUNDED-INPUT OVERESTIMATE.** Raw ΣG5 `.027113359529` exceeds actual gap by `3.066e−8`; R_J+G5 exceeds actual R2 by `3.066e−8`; rounded 6-decimal atom inputs; not valid exact lower bound; no exact match. |
| P33-I1 | rigorous barG/G3 interval certificates/w5 final audit | **NO INTERVAL CERT OUTPUTS AT CLOSE; w5 EARLY INCOMPLETE.** w1/w2/w3 only scripts, outputs empty/running; distribution-free interval claims unaudited/not established; w5 pass false/complete false/core u1 true; w4 flag stale only. |
| P33-T1 | counterexample/Theta/roots | **NO R2/RPHI≤0 COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p33_receipts.{json,out}` — independent exact u1 bracket signs/monotonicity/irreducibility; w4 G4/G5 sums/residuals/violations; interval outputs empty status; w5 pass false/complete false/core true/discrepancies.
- `outputs/phase33_pods_poll.log`; inherited receipts.
- Pod S w4 `01_G4.json`/README/submission,w5 `phase33_audit.json`/`verify_phase33_audit.json`/README; w1/w2/w3 scripts only (outputs absent).

## 3. Errata / scope notes
1. **G5 raw 5-moment values:** ΣG5 `.0271133595288` exceeds actual gap `.027113328867` by `3.066e−8`; R_J+ΣG5 `.006290789429` exceeds actual R2 `.006290758767` by `3.066e−8`; rounded 6-decimal atom inputs; raw not valid lower bound/exact match; w4 acknowledges numeric/rounded; no exact/interval certificate.
2. **G4 4-moment baseline:** ΣG4 `.027110549883`, actual gap `.027113328867`, residual `2.779e−6`; R_J+G4 `.006287979784>0`; max dual grid violations sum `1.159e−7`, subtract still ~`.006287864>0`; HiGHS/quartic float64 baseline only, no exact/interval cert.
3. **w1/w2/w3 interval outputs:** only scripts, outputs dirs empty/running at close; no rigorous interval moments/log/exp/G3/barG; distribution-free all-n interval claims unaudited/not established.
4. **w5 audit:** early verify pass false,audit_complete false,core_checks_pass true; exact u1 isolation verified; no w1/w2/w3 or w4 outputs at its run; w4 output later appeared not re-audited; interval certs still absent.
5. **Scope/Theta:** Pod S root absent close; Pod E not audited; Pod L absent; no R2/Rphi≤0; no complete positivity proof/interval cert/Theta proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 4. Bottom line
Phase33 Pod S: exact u1 bracket/minpoly independently verified (width1e−12,unique root,irreducible) but only constant isolation. w4 4-moment quartic envelope Σ `.027110549883`, residual `2.779e−6`, R_J+ΣG4 `.006287979784>0`; dual grid violation sum `1.159e−7` subtract still positive → float64 baseline numerical cert only. **G5 raw sum `.027113359529` exceeds actual gap by `.00000003066` (rounded inputs), R_J+G5 exceeds actual R2 by same—not valid exact lower bound/exact match.** w1/w2/w3 interval certificate outputs absent/running at close; no rigorous interval/distribution-free all-n cert established; w5 early pass false/incomplete (core u1 true; w4 flag stale). No R2/Rphi≤0; Pod S root/Pod L absent; no complete Θ(C7) proof; corridor unchanged.
