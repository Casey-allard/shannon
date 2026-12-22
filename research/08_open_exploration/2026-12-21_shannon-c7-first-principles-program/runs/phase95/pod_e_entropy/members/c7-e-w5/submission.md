# c7-e-w5 Phase 95 submission — PASS

- **Verdict:** PASS, 435 checks, 0 failed.
- **n27 baseline:** PASS 63/63; rank9 piv[0,1,2,3,5,9,18,20,22] D97243; full direct hitting bad0/40,353,606; R_phi `1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200…` (full value in outputs/ptc_phase95_n27_baseline_audit.json). Pinned brief token tail diverges at char 114 (artifact).
- **n30 new baseline:** PASS 81/81; rank10 piv[0,2,4,5,9,10,11,12,13,20] key d267cbd65cbf2497 D355543 digest e4940adf…; full direct hitting bad0/282,475,248; R_phi `1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644…`; R2 positive.
- **Single-column candidates:** PASS 222/222; ALL 8 strictly lower (n24,n33,n36,n39,n42,n45,n48,n51); exact R_phi/R2/delta/rank/D in outputs/ptc_phase95_single_column_audit.json and submission.json.
- **Propagation:** PASS 69/69; 91 improved lengths (all multiples of 3 from 24 to 300); key records n54=2.45111912905576909803…, n57=2.58098478148603487709…, n60=2.71364852909507672356…, n72=3.25912510503462539745…, n300=13.54647714096870649255…; full exact values in outputs/ptc_phase95_propagation_audit.json.
- **Poll2:** no lower n27/n30 candidate in w1/w2/w3/pod-e outputs.
- **Brief discrepancies:** n27 token artifact from char114; n57 threshold typo (correct 1.2156473568197746822…); n51 threshold stale (correct 1.2131425566137997301…); n48 does not auto-lower for any lower n27 (needs delta27 > 0.00022987781738013278).
- **Pending:** candidate R_J not computed; large-D candidates structural D proof only; no global proof; corridor unchanged.
- **Deliverables:** README.md, submission.json, submission.md, scripts/, outputs/ (ptc_phase95_n27_baseline_audit.json, ptc_phase95_n30_baseline_audit.json, ptc_phase95_candidates_audit.json, ptc_phase95_single_column_audit.json, ptc_phase95_propagation_audit.json, ptc_phase95_final_submission.json, logs).
