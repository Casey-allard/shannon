# c7-v-w3 — Phase-45 independent adversarial audit: VALID new n12 best R2 .0132830642853 (w2 swap3↔4 + row3 col6=5; independently rank4/hit0/D171/Rphi .6382588224) — beats Phase44 .0404289 & n6 .0219554 but STILL ABOVE n9 .006290758767 and n18 2b .012581517534; swap-only .0193907911701; w4 independent bestRphi .5970109563 (above prior n12 .5738991436/n9); w3 initial R2 −.004667 was U**2/U**3 weight bug, fixed to positive .0404289336; w1 absent; w5 early; no R2/Rphi≤0/no Θ counterexample/no Θ proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-205`
**Write scope:** `runs/phase45/pod_v_verify/c7-v-w3/` only; phase0–44 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 45; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase45 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE45_RESULTS` absent last check—worker outputs only. Pod E not audited here.
>
> ## Headline
> **VALID new n12 R2 best `.0132830642853`** (w2): swap coordinates3↔4 then edit row3 col6=5; I independently verified rank4, hitting all2400 bad0, D171, R2/R_phi/R_J/R_full. It beats Phase44 `.040428934` and n6 `a=.021955432`, **but remains above n9 `b=.006290758767` (2.11×) and above n18 `2b=.012581517534` by `.00070155`; R_phi `.6382588224 > n9 .42968`**; positive targets—no `R2/R_phi≤0`, no below-n9 value, no Θ counterexample. w3’s initial negative R2 was a weight bug, **since corrected**; w4 independently confirms swap drop and a bestRphi `.5970109563` still above prior n12 Rphi `.5738991436`.

## 1. w2 — VALID new n12 best; independent direct verification
- Original witness baseline: D149,R2 `.04042893361482447`,Rphi `.6619989804046229`,RJ `−.00323473552371434`,Rfull `−.0650359522784276`.
- **Swap pos3↔4** perm `[0,1,2,4,3,5,6,7,8,9,10,11]`: Kswap D149, rank4, hit2400 bad0,D149,Z `3.241831803464919`, **R2 `.019390791170124544`, Rphi `.6470151951342258`, RJ `−.0209309321666979`, Rfull `−.0650359522784267`**. Independently reproduced; w4 also.
- **Refined edit row3 col6=5** Kedit `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`: my direct 3^12 enumeration **rank4, hitting all2400 bad0, D171,Z3.241831803464918,Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438,R2 `.013283064285296131`, Rphi `.638258822395037`, RJ `−.0598217110584463`, Rfull `−.200704186986727`**; matches w2 `.013283064285307233` to `1e−14`.
- **Target check:** `.0132830642853 > b=.006290758767` by `.0069923055` (2.11×); `>2b=.012581517534` by `.0007015468`; Rphi `.63826 > n9 .42968`; both positive far above n9. **No R2/Rphi≤0, no below-n9, no Θ counterexample.**
- Best Rphi `.6022507336944805` at K D149,R2 `.0890074995425`; still > n9 `.42968` and > prior n12 Rphi `.5738991436`. No Rphi drop below prior n12 best.
- Coverage: original witness+66 swaps+99 hitting edits+refine66 swaps+99 hitting edits; other K9 bases/all343 scans not completed; no mixtures/broader GL. **VALID NEW N12 BEST / STILL ABOVE N9 AND 2B / NO COUNTEREXAMPLE.**

## 2. w4 — VALID independent local search
- Baseline `.04042893361482491` validated; **best permutation swap3↔4 R2 `.0193907911701241`, Rphi `.6470151951342253`, D149, hitfull true**.
- **Best Rphi perm `[0,1,2,5,6,4,7,9,10,11,3,8]`: Rphi `.5970109562787651`, R2 `.16449530878734953`, hitfull true**. Lower than w2 `.60225`, but **still > known n12 Rphi `.573899143626` and > n9 `.42968`**—no target Rphi drop.
- last3 edits54 best R2 `.162232814684`/Rphi `.624619401466`; 8 row3 line replacements baseline; K9 single edits41 hitting no improvement; hill120 R2 baseline/Rphi `.629585777993`; `lower_R2_baseline=True, lower_Phi_baseline=True, lower_Phi_global=False`, wall `75.5s`. w4 did not find `.013283` edit (w2 does). No R2/Rphi≤0. **VALID INDEPENDENT LOCAL SEARCH / NO DROP BELOW N9 OR RPHI RECORD.**

## 3. w3 — initial negative R2 was INVALID weight artifact; corrected output positive
- Initial w3 reported witness **R2 `−.004666966673`**,Z `3.9041156519`,Ea `4.49242817`,target `2.645422958`,RJ/J/full negative. **Spurious; not an R2≤0 counterexample.**
- Root cause in `D12_for_s`: rows `(d9,±V)` weighted `w9*(U**2)`, but `V=(1,1,6)` has Hamming weight **3**, must use `U**3`. My reproduction with buggy weights gives R2≈`−.00466697`; with `U**3` gives correct `Z=3.2418318034649185,Ea=3.84309280552469,target=2.263053643645233,Cfull=.1110230222668,R2=+.04042893361482491`.
- **w3 was corrected during audit** (script line65 `U**3`; output mtime 02:16:14/33): current witness **R2 `+.04042893361482447`,Z `3.2418318034649176`**; all343 min_R2 `.0404289336` at s[4,2,2]; random500 order minR2 `.19301066` (worse than base and w2 swap `.01939`). Block MI first9|last3 `ln7` coeff1; rankK12=4, first9 rank3,last3 rank2; permutation preserves D149/rank/hitting. No optimal-order theorem/lower bound. **DO NOT CITE original negative R2; corrected output valid positive. THEORY VALID AFTER FIX / INITIAL NEGATIVE R2 WEIGHT ARTIFACT.**

## 4. w1/w5 — w1 absent; w5 early incomplete
- `w1_order_opt/outputs` **EMPTY** at close only scripts/process; no w1 candidates/results to audit.
- w5 early `pass:false,audit_complete:false,core_checks_pass:true`: Phase44 baseline witness snapshot only; reason no Phase45 w1/w2/w4 local order/mutation/shear candidates or w3 theory at audit time; discrepancies no Phase45 outputs. w2/w3/w4 later appeared incl corrected w3; w5 not updated; no final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P45-W2 | w2 n12 order/edit local moves; new record | **VALID NEW N12 BEST / STILL ABOVE N9 AND 2B / NO COUNTEREXAMPLE.** Independently verified Kedit rank4/hit0/D171/R2 `.013283064285296`/Rphi `.638258822395`/RJ `−.0598217111`/Rfull `−.200704187`; swap-only `.019390791170125`; beats `.0404289` and n6 `a .0219554`, above n9 `.006290758767` & n18 `2b .012581517534`; bestRphi `.60225` high; no R2/Rphi≤0; limited coverage/no global. |
| P45-W4 | w4 independent perms/edits/hillclimb | **VALID INDEPENDENT LOCAL SEARCH / NO DROP BELOW N9 OR RPHI RECORD.** baseline `.0404289`; best perm R2 `.0193907911701241`,Rphi `.647015195134`; bestRphi perm `.597010956279`,R2 `.164495309`, still > prior n12 Rphi `.5738991436`/n9 `.42968`; edits/hill no better; lower flags True/True/False; no negative. |
| P45-W3 | w3 order/shear theory/all343 scan/negative R2 | **THEORY VALID AFTER FIX / INITIAL NEGATIVE R2 WEIGHT ARTIFACT REFUTED.** Initial `−.004666966673` due `U**2` vs `U**3`; corrected to positive `.0404289336`/Z `3.24183180346`; all343 min `.0404289336`; random500 min `.19301066`; MI ln7; no order lower bound; original negative invalid must not cite. |
| P45-W1 | w1 order optimization results | **NO W1 RESULT AT CLOSE.** outputs empty only scripts; no candidates/values. |
| P45-A1 | w5 final audit PASS | **EARLY INCOMPLETE/BASELINE ONLY.** pass false/audit complete false/core true; Phase44 baseline only; no Phase45 candidates at its run; w5 not updated; no final PASS/cert. |
| P45-T1 | R2/Rphi≤0/below n9/Θ counterexample/proof | **NO R2/RPHI≤0/NO BELOW N9/NO Θ COUNTEREXAMPLE/NO Θ PROOF.** Best n12 `.0132830643 > n9 .006290758767` & `>2b .012581517534`; Rphi `.63826/.60225/.59701` high; positive; PodS root/PodL absent; PodE not audited; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata / bottom line
- `outputs/audit_p45_receipts.{json,out}` — independent direct D enumeration for Kswap/Kedit/bestRphi; w3 buggy-vs-correct weights; w4 results; w5/status.
- Errata: (1) w3 initial negative R2 `−.004666966673`/Z `3.90411565` spurious from U**2 weight for ±V(weight3); U**3 gives `.04042893361482491`; w3 fixed at02:16:14/33 to current positive `.04042893361482447`, all343 min `.0404289336`; do not cite negative. (2) w2 Kedit `.0132830642853` verified rank4/hit0/D171; beats `.0404289`,n6 `.0219554`; above n9 `.006290758767` (2.11×) & n18 `2b .012581517534` by `.00070155`; Rphi `.63826>n9 .42968`; no R2/Rphi≤0/no below n9. Swap-only `.0193907911701`. (3) w4 independent swap `.0193907911701241`; bestRphi `.5970109562788` still > prior n12 Rphi `.5738991436`/n9; edits/hill no better; no negative. (4) w1 outputs empty only scripts; w5 early pass false/incomplete/core true baseline only; no final PASS/cert. (5) PodS root/PodL absent; PodE not audited; no Θ proof/counterexample; α(C7^4)=108 never upper; corridor unchanged.
- **Bottom line:** Phase45 Pod S: **valid new n12 R2 best `.0132830642853`** (w2 swap3↔4 + edit row3 col6=5; independently rank4/hit0/D171,Z3.241831803464918,Rphi `.6382588224`,RJ `−.0598217111`,Rfull `−.200704187`) beats Phase44 `.040428934` and n6 `a .021955432`, **but remains above n9 `b .006290758767` and n18 `2b .012581517534`; Rphi `.63826>n9 .42968`; both positive—no R2/Rphi≤0, no below-n9 value, no Θ counterexample.** Swap-only `.0193907911701`; w4 independent bestRphi `.5970109563` still above prior n12 Rphi `.5738991436`; w3 initial negative R2 was U**2/U**3 weight bug fixed to positive `.0404289336`; w1 outputs absent; w5 early incomplete. No complete Θ(C7) proof/counterexample; corridor unchanged.
