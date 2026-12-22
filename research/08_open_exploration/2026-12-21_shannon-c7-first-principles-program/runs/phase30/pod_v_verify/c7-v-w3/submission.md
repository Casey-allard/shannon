# c7-v-w3 — Phase-30 independent adversarial audit: n9 fixed-K all-9! order DP independently reproduced (R2 min .006290758767, R_phi min .464045191372, both positive; R_J negative); no R2/R_phi counterexample; no Pod S n15 outputs; w5 final verify malformed JSON; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-160`
**Write scope:** `runs/phase30/pod_v_verify/c7-v-w3/` only; phase0–29 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 30; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase30 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE30_RESULTS` absent at close—worker outputs/READMEs only. **No Pod S n15 outputs/files found** (Pod S did n9 local optimization only); Pod E n15 work not audited here.
>
> ## n9 baseline K exact all-9! coordinate-order DP — VALID/INDEPENDENTLY REPRODUCED
> Baseline K rows `[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]` (P9 verified Phase28; `D=K⊥∩D9` size39, Z=2.41597735261586).
> - **My independent 512-subset DP over all 9!=362,880 orders** matches w1 exact DP to `1e−12`:
> - **R2 min `.006290758767`** at identity order — positive; **no coordinate order lowers baseline R2**.
> - **R_phi min `.464045191372`** at order `[6,1,0,2,3,4,5,7,8]` — positive; below baseline `.516431575` but above n9 best `.429682791`.
> - **R_J min `−.020822570100`** (NEGATIVE; baseline/order); max `.437852308674`.
> - **R_full invariant `.003175784869`** positive; H−L `.882103906111`.
> - w1: 512-subset DP covers all362880 orders; random5000 orders same minima; all512 independent sign flips invariant maxdiff0. **Fixed baseline K only**, not all K.
>
> ## w2 row edits/hillclimb and w3 near-min analysis — all R2/R_phi positive
> - 162 single-entry edits: all rank3, 41 hitting; best R2 remains baseline `.006290758767`; best single R_phi `.4770951150` (R2 .194811174,RJ .121825993,Rfull `−.059853781`); best single Rfull `−.107202747` (R2 .373786449,Rphi .551721533,RJ .270221946).
> - R2 hillclimb 5,184 evals, steps0, no improvement; 300 multiedit trials0 improvements, best baseline.
> - R_phi hillclimb 12 basis tries best `.472840297436` positive (R2 .213198690,RJ .126981558,Rfull `−.124882544`,D43) > w1 global perm min `.4640451914` and > n9 best `.4296827911`.
> - w3 baseline/200 random orderings/Jensen-gap analysis no lower candidate; no negative R2/Rphi.
>
> ## w4 independent n9 strong search — 13,909 evaluations, no R2≤0/R_phi≤0
> - tested **13909** (17.22s), **`negative_R2_count=0`**, **`lower_than_baseline_R2_count=0`**.
> - Best R2 = baseline **`.006290758767`** positive; best R_phi **`.429682791149`** positive at K `[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]]` (R2 .261451488,RJ .202629573,Rfull `−.047144443`), unchanged from Phase28 n9 minimum.
> - No negative R2; no R2 below baseline; R_phi `.42968` below w1 fixed-K exact min `.464045` and w2 `.47284`; sampled only.
>
> ## w5 final audit artifact — malformed strict JSON
> - **`verify_phase30_audit.json` is malformed strict JSON:** invalid leading-dot number `.464045191372` at line23 `"expected_Rphi":.464045191372`; Python `json.load` raises `JSONDecodeError line23 col233 char1411`.
> - Raw text markers show `"pass": true, "audit_complete": true`, discrepancies `[]`; an earlier verify was `pass:false/incomplete` before w1/w2/w4 outputs; valid `phase30_audit.json` is baseline-only `pass:true` with `phase28_files`.
> - So w5 final PASS is **text-only / not machine-parseable**; substance is corroborated by my independent all-order DP reproducing w1 exact minima. Flag artifact, not certificate/proof.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P30-K1 | w1 exact all-9! order DP | **VALID EXACT DP.** Independent 512-subset DP: R2 min `.006290758767` identity positive; R_phi min `.464045191372` order[6,1,0,2,3,4,5,7,8] positive; R_J min `−.020822570100` negative,max `.437852308674`; Rfull invariant `.003175784869`; all512 sign flips invariant; fixed K only; no R2/Rphi≤0. |
| P30-K2 | w2 row edits/hillclimb,w3 analysis | **VALID LOCAL SEARCH/ANALYSIS.** 162 edits41 hitting best R2 baseline; Rphi hillclimb `.4728402974` positive; Rfull single `−.107202747`; 300 multiedit0; no R2/Rphi≤0. |
| P30-K3 | w4 independent strong search | **VALID SAMPLED SEARCH.** tested13909, negative_R2_count0, lower_than_baseline_R2_count0; best R2 baseline `.006290758767` positive; best R_phi `.429682791149` positive; no R2/Rphi≤0; sampled only. |
| P30-K4 | Pod S n15/w5 final PASS | **NO Pod S n15 OUTPUTS; w5 FINAL VERIFY MALFORMED JSON.** No n15 files/claims from Pod S (n9 only); w5 final verify invalid JSON leading-dot; text pass true/complete true; earlier verify stale false; substance corroborated by independent DP. |
| P30-T1 | R2/Rphi cert/Pod roots/Theta | **NO R2/RPHI PROOF OR COUNTEREXAMPLE; Pod L ABSENT; Pod S root absent close; NO Θ(C7) PROOF.** R_J negative baseline; Rfull negative at other candidates; hierarchy/H−L preserved; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p30_receipts.{json,out}` — independent D39 and 512-subset all-order DP min R2/Rphi/RJ/max; matches w1; w2/w3/w4 summaries; w5 malformed-JSON diagnostic/raw markers; n15 absence.
- `outputs/phase30_pods_poll.log`; inherited receipts.
- Pod S w1 `summary.json`/`01_perm_exhaustive_dp.json`/README,w2 `01_row_edits.json`/`02_rphi_hillclimb.json`/`03_summary.json`/README,w3 `01_r2_analysis.json`,w4 `01_strong_search.json`/README,w5 `verify_phase30_audit.json`(malformed)/`phase30_audit.json`/README.

## 3. Errata / scope notes
1. **w5 final verify JSON malformed:** leading-dot `.464045191372` at line23 expected_Rphi; json.load fails line23 col233 char1411. Raw text pass true/audit_complete true/discrepancies[]; earlier verify false/incomplete before w1/w2/w4; valid phase30_audit baseline-only pass true phase28_files. Final PASS text-only/not machine-parseable; substance independently reproduced.
2. **w1 exact DP:** independent 512-subset DP reproduces all362880 fixed-K orders: R2 min `.006290758767` identity positive; Rphi min `.464045191372` order[6,1,0,2,3,4,5,7,8] positive; RJ min `−.020822570100` negative,max `.437852308674`; Rfull invariant `.003175784869`; all512 sign flips invariant; fixed K only.
3. **w2/w4 local searches:** w2 162 single edits41 hitting best R2 baseline, Rphi hillclimb `.472840297436` positive; w4 tested13909 negative_R2_count0/lower_than_baseline_R2_count0,best R2 baseline `.006290758767`,best Rphi `.429682791149` positive; no R2/Rphi≤0; sampled only.
4. **NO Pod S n15 outputs/files in phase30;** Pod S did n9 local optimization only; Pod E n15 not audited; no n15 P15/R2/Rphi claims verified.
5. **Scope:** Pod S root absent close; Pod L absent; no R2/Rphi positivity proof/cert; no theta-tightness/Θ(C7) proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); α(Q²)=21 old Q_H finite.

## 4. Bottom line
Phase30 Pod S: n9 baseline K exact all-9! coordinate-order DP independently reproduced — R2 min `.006290758767` positive (no order lowers), R_phi min `.464045191372` positive (below baseline .516431575 but above n9 best .429682791), R_J min `−.020822570100` negative, max `.437852308674`, Rfull invariant `.003175784869` positive; all512 sign flips invariant. w2 edits/hillclimb and w4 13909-eval search all R2/Rphi positive; w4 best R2 baseline, best Rphi `.429682791149` positive. **No Pod S n15 outputs/claims** (n9 only); Pod E n15 not audited. w5 final verify JSON malformed leading-dot, though raw text pass true and independent DP corroborates substance. No R2/Rphi counterexample or proof/certificate; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.
