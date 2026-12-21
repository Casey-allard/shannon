# c7-v-w2 — Phase 26 submission: universal X-slice superadditivity REFUTED; off-face R_J negative; w2 row-mass bug; face positivity still empirical

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-148; tree-6be26c8968d658d3). **Target:** `runs/phase26/pod_e_entropy/`. **Machine-readable:** `submission.json` (8 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Universal arbitrary-p `R_J(p)≥Σw_aR_J(p_a)` **FALSE**: w3 sparse6 Δ−.08024065; w1 n2 Δ−.1185452358,n3 Δ−.0468426138; w4 n4 Δ−.0101338993. Arbitrary off-face R_J can be negative: w1 n2 −.0015726748,n3 −.0087310656; w3 −.00153229795/R2−.00134099458; w4 n4 −.0071725270; n1 empirical≥0 only. w2 phase26 arbitrary-p numbers invalid (missing X row mass r_x): correct-weight saved best_RJ RJ **+.006056644 positive** not −.007410272; root cites invalid w2 numbers; w1/w3/w4 validate refutation. w3 saved negative examples H−L positive (+.0378317/+ .0339455); w3 H−L<0 explanation false. Face/global candidates positive/surplus positive empirical only; no face/global counterexample. Equality partial; iteration gives nonnegativity only not linear gap; no face-only all-n proof/amortized potential; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P26-UNIVERSAL-XSLICE-SUPERADDITIVITY-REFUTED | w3 sparse6 Δ−.08024,w1 n2Δ−.118545,n3Δ−.046843,w4 n4Δ−.010134 negative; no universal inequality | **REFUTED** universal claim |
| P26-ARBITRARY-RJ-NEGATIVE-OFF-FACE | w1 n2−.00157267,n3−.008731,w3−.0015323,w4 n4−.0071725; n1 empirical≥0; H−L saved examples positive; not face counterexample | **VALID_FRAGMENT** |
| P26-W2-ARBITRARY-EVALUATOR-MISSING-ROW-MASS | w2 missing r_x; minRJ−.0074103 invalid becomes +.0060566; bestDelta .20848→.40853; root cites invalid w2 quant | **REFUTED** w2 numbers/evaluator |
| P26-ITERATION-NO-LINEAR-GAP | leaf identity only nonnegativity not cn; face surpluses positive empirical min S62 u1 .05198555; H top-only; arbitrary n4 negative level surplus; no amortized proof | **VALID_FRAGMENT** |
| P26-EQUALITY-CHARACTERIZATION-PARTIAL | δ_a⊗q/point masses/independent codes equality; no complete classification | **VALID_FRAGMENT** |
| P26-NO-FACE-ALLN-PROOF-CONDITIONAL | face-only superadditivity/mixing/amortized potential/n1 proof missing; no face/global counterexample; conditional only | **CONDITIONAL/OPEN** |
| P26-ROOT-DOCS-AUDIT-W2-HL-W5 | root honest main; invalid w2 citations, w3 H−L<0 false for examples, w5 pending stale (PASS/files exist), w4 sample-only wording | **VALID_FRAGMENT** |
| P26-PRIOR-NO-SOLUTION-THETA | prior phase25/24/23/22/21/20 etc unchanged; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt360/361: w3 worst_sparse parent RJ .2305515243, weighted .3107921780, Δ−.0802406537; w1 n2 minDelta RJ .058492658, weighted .177037894, Δ−.118545236; w3 worst RJ .034102873, weighted .085318774, Δ−.051215902; w4 rand298 Δ−.0101338993,rand303 −.007172527. w1 n2 945/4686 Δ<0,12 neg RJ min−.0015726748; n3 360/1250 Δ<0,20 neg min−.0087310656. w3 random n2 min−.00258948 18/400; saved −.00153229795,R2−.00134099458. w4 rand305 RJ−.000480516.
- Receipt361 H−L: w3 saved RJ−.001532298,EC[.97662785,.99999964],H−L+.037831721; w1 minRJ EC[.97976878,1],H−L+.033945472; both positive; w3 README H−L<0 false. w4 rand303 H−L not independently computed.
- Receipt361 w2: saved best_RJ reported EC[.943274231,1],RJ−.007410272,weighted0; correct-weight EC[.930656388,1],target.065808504,RJ+.006056644,H−L+.078125686; best_Delta reported RJ .208479894,weighted.32939068; correct RJ .408528934,H−L .502480268. w2 ev normalizes K rows, EC+=px*prob*C misses r_x; w2 n3 numbers untrusted.
- Universal inequality face/global: w4 surpluses min S62 u1 .05198555,S65 .06106059,p* .06817007,H .08125121 top-only,Hdef .08125121,p2/p2² .11421466,p1^k .2049999,S20/S20² .07237349,uniform .70359941,H×H .08125121; empirical only no face/global counterexample. Equality δ_a⊗q/point masses/independent codes; classification unproved. Iteration identity gives only nonnegativity; need per-level/amortized positive surplus; arbitrary n4 negative level surplus; no linear gap proof.
- Root honest main; residual invalid w2 citations (361/4000,minΔ−.1209108,n3−.0954188,83/4000 R_J<0,minRJ−.0074103), w3 H−L<0 false for saved examples/H−L can be negative unverified, w5 pending stale (PASS/README/submission exist), w4 n4 first failure sample-only. No proof overclaim otherwise; no other entropy claims; no invalid support-EL; corridor unchanged. Prior phase25 slice-face false etc; phase24 B1 etc; phase23 exact p2; phase22 B2/K2; phase21 numeric Handelman; phase20 cH; alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/370+carried, outputs/360,361 receipts,poll log,pod_e snapshot. All runs pinned.
