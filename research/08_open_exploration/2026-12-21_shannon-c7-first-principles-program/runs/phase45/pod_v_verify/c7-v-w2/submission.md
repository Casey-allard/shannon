# c7-v-w2 — Phase 45 submission: n12 witness verified; all66 swaps best R2 .019390791170 (below n3 H/n6 a, above n9 .006290759); best Rφ .597010956279; no R2/Rφ≤0/no below n9/no global proof/no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-205). **Machine-readable:** `submission.json` (10 entries; 5 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** No R2/Rφ≤0; no below n9 R2 `.006290758767` or Rφ `.429682791149`; no counterexample. Best n12 R2 `.019390791170` at swap(3,4) improves witness `.040428934` by52%, is below n3 H R2 `.081251211` and n6 a `.021955432`, but still above n18 `.012581518` and n9 `.006290758767` (~3.08×); best Rφ `.597010956279` > prior n12 `.573899` and n9.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P45-WITNESS-N12-RANK4-HITTING-D149-VERIFIED | K rows rank4/hitting2400/D149/Z/weight hist; R2 .040428933615,Rφ.661998980405,RJ−.003234735524,Rfull−.065035952278; R2<2a refutes semigroup lower only | **VALID** |
| P45-ALL66-SWAPS-BEST-R2-SWAP34-VERIFIED | all66 swaps D149; best R2 .019390791170 at[3,4],Rφ.647015195134,RJ−.020930932167,Rfull; below n3 H/n6 a/2a, still above n9; best single-swap Rφ .613381447428 at[3,6],R2 .108498900121 | **VALID_FRAGMENT** |
| P45-BEST-RPHI-HILL-ORDER-ANALYTIC-VALUE | order[0,1,2,5,6,4,3,7,8,9,10,11], w2 Rφ .5970109562787647/w5 .5970109562787695 (w4 φ-grid .597010947055 offset9.2e−9); R2 .164495308787,RJ .111944386256; >n12 .573899/n9 | **VALID_FRAGMENT** |
| P45-W2-SA-HILL-RESTARTS-COVERAGE-W4-PARTIAL | w2 2200 perms/SA120/3 restarts; best R2 .01939079,bestRφ .597010956279; w4 all66+hill,24 restarts+6000 SA killed; D149 invariant; finite/local/no global proof | **VALID_FRAGMENT** |
| P45-W3-PERMUTATION-ACTION-ORDER-DEPENDENCE-NO-ORDER-THEOREM | permutation invariants D/Z/Ea/target/Cfull/Rfull/rank/hitting; R2/Rφ/RJ order-dependent; C_i monotone; no rearrangement/optimal order; averaging benchmark; no sharp lower; witness refutes semigroup only; no ≤0 proof | **VALID_FRAGMENT** |
| P45-W1-TRUNCATED-INVALID-OUTPUT-NO-README | w1 n12_order_opt.json truncated invalid26896 bytes; no README/submission; no w1 claims accepted; honest gap not negative evidence | **VALID_FRAGMENT** |
| P45-W5-PASS3-INDEPENDENT-WITNESS-SWAPS-RPHI-HILL | w5 PASS3/3 independent witness/all66/bestR2 .01939079117012943/best swapRφ .6133814474277286/best Rφ hill .5970109562787695; no ≤0/no below n9; docs pending report exists | **VALID_FRAGMENT** |
| P45-NO-R2-RPHI-BELOW-N9-NO-COUNTEREXAMPLE-CONDITIONAL | best R2 .01939079 still~3.08×n9; best Rφ .597010956279>n9; no ≤0/no below n9/no counterexample; finite/local coverage,w1 invalid,no global order proof/no all-n/no Θ | **CONDITIONAL** |
| P45-ROOT-DOCS-AUDIT | root honest; prefer w5/w2 analytic Rφ .597010956279 over w4 .597010947055 φ-grid; w4 hill R2 null w2 supplies; w1 invalid/no docs true; w5 docs pending; no overclaim otherwise/no Θ | **VALID_FRAGMENT** |
| P45-PRIOR-NO-SOLUTION-THETA | phase44 n12 witness refutes semigroup lower only/products/flattening valid; phase43 zero P5 vertices/no n5 LP R2,Rφ; phase42 P4 w4 below-n9 Rφ REFUTED bug; phase41 P6 zero LP vertices; phase40 G local far above; phase39 general G positive; phase38 M3 partial; phase37 pairs; phase36 n21 direct no drop; phase35 Grassmann/Pod S tautology; phase34 n18; phase33 barG/G3; phase32 valid barG R2>0 n9/all13; etc; no Θ | **PRIOR_ART** |

## 2. Exact receipts
- Witness K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],rank4,pivots[0,1,6,9],all2400 hit bad0,D149,Z3.2418318034649185,weight hist{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}; Ea3.84309280552469,target2.263053643645233,Cfull.111023022266802,R2 .040428933614825,Rφ.661998980404623,RJ−.0032347355237,Rfull−.0650359522784.
- All66 swaps: best R2 [3,4] order[0,1,2,4,3,5,6,7,8,9,10,11] w2 .019390791170124544,w5 .01939079117012943,w4 .0193907911701241; Rφ .647015195134 (w2/w5),w4 .647015185295; RJ−.0209309321667,Rfull−.0650359522784,D149. Best single-swap Rφ [3,6] .613381447428,R2 .108498900121,RJ .069294429620.
- Best Rφ hill order[0,1,2,5,6,4,3,7,8,9,10,11]: w2 Rφ .5970109562787647,w5 independent .5970109562787695,w4 .5970109470547382 φ-grid offset9.2e−9; w2 R2 .1644953087873504,RJ .111944386255844,Rfull−.065035952278,D149; w4 hill R2/RJ null not saved.
- Coverage: w2 2200 unique perms17.91s,SA bestR2 .263144424/bestRφ .607360743,restarts Rφ .6039–.6116; w4 24 restarts+6000 SA killed; w1 invalid truncated/no docs; w3 theory; w5 PASS3/3 report docs pending.
- Best R2 .019390791170 below n3 H R2 .081251211 and n6 a .021955432 and literal 2a .043910864; still above n18 .012581518 and n9 .006290758767 (~3.08×), far above0. Best Rφ .597010956279 > prior n12 .573899143626 and n9 .429682791149. No R2/Rφ≤0/no below n9/no counterexample/no global order-min/rearrangement/KKT/all-n proof/no Θ; R_J/Rfull negative allowed; H−L positive; only R2/Rφ live; conditional only; no unconditional Θ; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, make_submission_p45.py+carried, phase45_poll.log,pod_e_snapshot_final.json. All runs pinned.
