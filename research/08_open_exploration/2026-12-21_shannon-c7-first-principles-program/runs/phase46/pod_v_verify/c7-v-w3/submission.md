# c7-v-w3 — Phase-46 independent adversarial audit: VALID FINITE-n12 NEGATIVE R2 WITNESSES independently reproduced — Kneg (K0 swap cols6↔11) D171,R2 −.09165432488816,Rphi +.63118416676,RJ −.1542203261,Rfull −.200704187; w1 edit D149 R2 −.012314902274765,Rphi +.65823810806. R2≤0 & below n9 R2 .006290758767: numerical counterexample to R2≥0/nonneg relaxation & n9 tested R2 minimum. Rphi positive high > n9 .429682791149 & prior n12 .573899143626; no Rphi≤0/no Rphi drop. NOT a Θ(C7) counterexample/no Θ proof; w5 early; corridor unchanged.

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-208`
**Write scope:** `runs/phase46/pod_v_verify/c7-v-w3/` only; phase0–45 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 46; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase46 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE46_RESULTS` absent audit close—worker outputs only. Pod E not audited here.
>
> ## Headline — VALID NEGATIVE R2 at finite n12, restricted counterexample
> **Pod S found genuine R2≤0 witnesses and I independently reproduced them by direct 3^12 D enumeration + exact stats.** w2/w1 **Kneg = Phase45 D171 K0 with columns6↔11 swapped**: rank4, hitting all2400 bad0, D171, **`R2=−.09165432488816`**, `R_phi=.6311841667604`, `R_J=−.1542203261344`, `R_full=−.2007041869867`. w1 **Kedit row3 col7 0→5**: D149, rank4, hit0, **`R2=−.012314902274765`**, `R_phi=.6582381080607`. **R2 is negative, ≤0 and below n9 `.006290758767`**—a valid numerical counterexample to the `R2≥0`/nonnegativity relaxation and to n9 R2 being the tested minimum. **But R_phi is positive and high (>.429682791149 and > prior n12 Rphi .573899143626); no Rphi≤0, no Rphi record drop. This is finite-n12 only—NOT a Θ(C7) counterexample and no all-n/asymptotic proof.**

## 1. Negative-R2 witnesses — independently verified
- **Kneg (best, w2/w1/w4):** K0 with coordinate columns6↔11 swapped:
  `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`.
  My independent rank4, hitting all2400 nonzero bad0, direct 3^12 D enumeration **D171,Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,Cfull=.10750839906863438,R2 `−.09165432488815961`,Rphi `.6311841667604474`,RJ `−.15422032613443948`,Rfull `−.20070418698672654`**. Matches w1 swap[6,11] `−.09165432488816005`, w2 `−.09165432488814851`, w2 trie check `−.0916543248881605`.
- **Kedit (w1, also w3/w4):** K0 row3 col7 0→5:
  `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`.
  Independent rank4, hitting2400 bad0, **D149,Z3.241831803464918,Ea3.9315168996917507,target2.315123286148564,Cfull=.1087244940081951,R2 `−.01231490227476506`,Rphi `.6582381080606776`,RJ `−.05320755704881108`,Rfull `−.09618511177123912`**.
- **Targets:** R2 negative ≤0 and below n9 R2 `.006290758767`; Rphi `.6311841667604`/`.6582381080607` POSITIVE, above n9 Rphi `.429682791149` and above prior n12 Rphi best `.573899143626`; R_J/R_full negative allowed. **No Rphi≤0/no Rphi record drop. Restricted counterexample only; NOT Θ(C7) counterexample; no all-n proof.**

## 2. w1 — exhaustive single edits/swaps/hillclimb
- 288 single-entry edits tested, **82 valid hitting rank4**; best R2 edit[3,7] 0→5 negative `−.01231490227476506`,D149; best Rphi edit[1,2] baseline `.638258822395`,R2 `.0132830642853`.
- All66 coordinate swaps: best R2 **swap[6,11] `−.09165432488816005`**,Rphi `.631184166760447`,RJ `−.1542203261344`,Rfull `−.200704187`; best Rphi swap[4,6] `.5957880380849163`,R2 `.0822763164233`.
- 12 sign flips invariant (maxdiff0); random GL4 basis transforms invariant baseline; row4 shifts none; row3 last moves baseline; hillclimb best Rphi `.5871870592492545` order `[0,1,3,2,6,5,4,7,8,9,10,11]`,R2 `.09635660631`—still > prior n12 Rphi `.573899143626` & n9 `.429682791149`; identity-order R2 hill remains `−.09165432488816`.

## 3. w2 — exhaustive swaps/edits around D171
Start D171 R2 `.0132830642853`; 66 swaps best swap[6,11] Kneg **R2 `−.09165432488814851`**,Rphi `.63118416676578`,RJ `−.15422032613441`,Rfull `−.20070418698673`,D171; direct trie check `−.0916543248881605`. Edits on swapped K 82 hitting, best R2 edit[3,6,4] `−.0916543248881494` (no lower); **best Rphi K `.5957880380859777`,R2 `.0822763164232687`,D171** — still above prior n12 `.573899143626` & n9 `.429682791149`; no Rphi below threshold. Headline “numerical counterexample R2<0 at genuine n12” valid finite-n; explicitly no finite-only Θ claim.

## 4. w3/w4 — structure and independent confirmation
- **w3:** pure shear swapped D149 R2 `.019390791170124`; D171 base `.0132830642853`; single scan negative `[a5,j4]` D179 R2 `−.0007340235`; double top `[a5,j6,b5,k7]` D149 `−.012314902274765`; rank K12=4, first9=4,last3=2, MI=`2ln7` for swapped D171 vs before `ln7`; `02_counterexample` confirms negative witnesses; negative R2 real, not evaluator bug.
- **w4:** baseline `.0132830642853`; shears343 bestR2 `.0193907911701`,bestRphi `.61679863125`; random3000 perms best R2 **`−.025739337031672083`** at K given (D171,rank4,hit0; independent `02_verify_negative` `−.025739337031672527`,Rphi `.6134937233564`,RJ `−.09247457572`), above w2/w1 best negative `−.091654`; single edits288 valid82 bestR2 `−.0123149022747655`; bestRphi `.5925970028043377`,R2 `.16954816822085`,D171 > prior `.573899`/n9; wall22.98s. No lower negative than w2/w1; no Rphi target/≤0.

## 5. w5 — early incomplete
w5 early `pass:false,audit_complete:false,core_checks_pass:true`: Phase45 D171 baseline only; reason no Phase46 w1/w2/w4 local candidates/w3 outputs at audit time; discrepancies no worker outputs; w5 not updated; no final PASS/cert. Our independent enumeration validates negative witnesses.

## 6. Verdicts
| id | claim | verdict |
|---|---|---|
| P46-NEG | Negative R2 n12 witnesses/D171 local moves below n9 R2/≤0 | **VALID NEGATIVE R2 FINITE-n12 COUNTEREXAMPLE TO R2≥0 / NOT A Θ COUNTEREXAMPLE.** Independently ranked/hit/D verified Kneg D171 R2 `−.09165432488816`,Rphi `.6311841667604`,RJ `−.1542203261344`,Rfull `−.200704187`; w1 Kedit D149 R2 `−.012314902274765`,Rphi `.6582381080607`. R2≤0 & below n9 R2; Rphi positive high >n9 & prior n12; no Rphi≤0; finite-n only/no Θ proof. |
| P46-RPHI | Rphi drop below prior n12 `.573899143626`/n9 `.429682791149`/≤0 | **VALID NO RPHI DROP.** best found w1 `.5871870592493`,w2 `.595788038086`,w4 `.592597002804` all > prior `.573899143626` and n9 `.42968`; no Rphi≤0/no record. |
| P46-TH | w3 D171 structure/negative scans/theory | **VALID D171 STRUCTURE / NEGATIVE R2 REAL / NO GLOBAL BOUND.** pure shear D149 `.01939079117`; D171 base `.0132830642853`; negative single/double confirmed `−.000734`/`−.0123149`; rank/MI `2ln7`; no nonnegativity theorem/order lower bound/all-n claim. |
| P46-W4 | w4 independent random/shear/edit search | **VALID INDEPENDENT SEARCH / NEGATIVE R2 CONFIRMED / NO LOWER THAN −.091654.** random3000 best negative `−.02573933703`,D171; shears343 `.01939079117`; edits288 best `−.01231490227`; bestRphi `.59259700280` high; wall22.98s; no Rphi≤0/target. |
| P46-W5 | w5 final audit PASS validating negative witnesses | **EARLY INCOMPLETE w5 AUDIT / BASELINE ONLY.** pass false/audit complete false/core true; Phase45 baseline only; no Phase46 candidates at its run; not updated; no final PASS/cert; our independent enumeration validates. |
| P46-T1 | Θ(C7) counterexample/Θ proof/n9 global minimum | **OPEN / NO Θ PROOF OR COUNTEREXAMPLE.** R2 negative finite-n12 only (w2 −.0916543,w1 −.0123149); Rphi positive high >n9/.prior n12; no Rphi≤0/no asymptotic/all-n Θ counterexample; Phase45 synthesis n18 comparison error corrected (.0132830642853 is ABOVE 2b .012581517534 by .00070155; Phase46 brief flags); PodS root/PodL absent; PodE not audited; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged. |

## 7. Receipts / errata / bottom line
- `outputs/audit_p46_receipts.{json,out}` — independent direct 3^12 D enumeration + stats for K0/Kneg/Kedit/bestRphi; w1/w2/w3/w4 aggregates; w5/status.
- Errata: (1) **VALID negative R2**: Kneg R2 `−.0916543248881596`,Kedit `−.01231490227476506`; direct enumeration confirms; R2≤0/below n9; Rphi `.63118416676/.65823810806` positive high >n9 `.429682791149` & prior n12 `.573899143626`; no Rphi≤0/no Θ counterexample/no global proof. (2) Rphi no drop: w1 hill `.5871870592493`,w2 `.595788038086`,w4 `.592597002804` all high; no record. (3) w4 random3000 best negative `−.025739337031672`,above w2/w1 `−.091654`; shears/edits no lower. (4) w3 negative real/structure MI `2ln7`; w5 early pass false/incomplete/core true baseline only. (5) Phase45 synthesis said .013283 below n18 2b .012581517534—false; actual above by `.00070155`, Phase46 brief flags; negative R2 is below both n9 `.006290758767` and 2b but R2 only. PodS root/PodL absent; PodE not audited; no Θ proof; α(C7^4)=108 never upper; corridor unchanged.
- **Bottom line:** Phase46 Pod S: **VALID NEGATIVE R2 finite-n12 witnesses independently reproduced.** Best w2/w1 **Kneg (K0 swap cols6↔11): D171,rank4,hit0,R2 `−.09165432488816`,Rphi `.6311841667604`,RJ `−.1542203261344`,Rfull `−.200704187`**; w1 Kedit D149 R2 `−.012314902274765`,Rphi `.6582381080607`. R2≤0 & below n9 R2 `.006290758767`—**valid numerical counterexample to R2≥0/nonneg relaxation & n9 R2 tested minimum.** But Rphi positive high >n9 `.429682791149` & prior n12 `.573899143626`; no Rphi≤0/no Rphi drop; **finite-n12 only, NOT a Θ(C7) counterexample; no complete Θ proof; no all-n/asymptotic bound.** w4 independent best negative `−.025739337`; w1 hill Rphi `.587187059249` high; w5 early incomplete; corridor unchanged.
