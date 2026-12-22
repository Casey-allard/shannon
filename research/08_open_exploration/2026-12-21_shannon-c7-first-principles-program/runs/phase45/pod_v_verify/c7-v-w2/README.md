# c7-v-w2 — Phase 45 audit: n12 witness verified; all66 swaps best R2 .019390791170 at swap(3,4) (below n3 H R2 .08125 and n6 a .021955, still above n9 .006290759); best Rphi .597010956279 (w4 phi-grid .597010947055); no R2/Rφ≤0/no below n9/no global proof/no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-205; tree-6be26c8968d658d3). **Status:** FINAL. Audited Pod E phase45 w1–w5 outputs/READMEs/report; Pod A absent.

## Bottom line
**No complete proof/counterexample for Θ(C7); corridor unchanged `3.2588407547461085≤Θ≤θ=3.3176672073940954`; no unconditional Θ.**

**Witness verified (w2/w3/w4/w5):** K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]], rank4,pivots[0,1,6,9], all2400 nonzero hit bad0, D149, Z3.2418318034649185, weight hist {0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}; E[a]3.84309280552469,target2.263053643645233,Cfull.111023022266802; **R2 .040428933614825,Rφ .661998980404623,RJ −.0032347355237,Rfull −.0650359522784**. Refutes literal semigroup lower bound 2a `.043910864451` by7.93%; not a Θ counterexample.

**All66 single swaps (w2,w4,w5 independent):** D149 invariant all orders. **Best R2 at swap [3,4], order [0,1,2,4,3,5,6,7,8,9,10,11]: R2 `.019390791170124544` (w2), `.01939079117012943` (w5 independent), `.0193907911701241` (w4); Rφ `.647015195134` (w2/w5; w4 .647015185295 φ-grid), RJ `−.0209309321667`, Rfull `−.0650359522784`, D149.** Improves witness by ~52%; **below n3 H R2 `.081251211`, below n6 R2-min a `.021955432` and below literal 2a `.043910864`, still above n18 `.012581518` and n9 `.006290758767` (~3.08× n9), far above0.** Best single-swap Rφ `[3,6]` order [0,1,2,6,4,5,3,7,8,9,10,11]: Rφ `.613381447428` (w2/w5; w4 .613381437984), R2 `.108498900121`, RJ `.069294429620`, Rfull−.065035952278.

**Best Rφ order (greedy hillclimb):** order [0,1,2,5,6,4,3,7,8,9,10,11]: **Rφ `.5970109562787647` (w2), independent w5 `.5970109562787695`**; w4 φ-grid `.5970109470547382` is 9.2e−9 lower. w2 full metrics: R2 `.1644953087873504`, RJ `.111944386256`,Rfull−.065035952278,D149. Rφ still > prior n12 `.573899143626` and n9 `.429682791149`; R2 .1645>n9. w4 hill_Rφ R2/RJ/Rfull null not saved; w2 supplies.

**Coverage:** w2 2200 unique perms in17.9s: all66 swaps, greedy hill R2 1 step local `.019390791170`, greedy Rφ 3 steps `.597010956279`, SA120 steps/objective 2 runs best R2 `.263144424`/best Rφ `.607360743`, 3 restarts; w4 all66+hillclimb, 24 restarts+6000-step SA killed deadline no extra minima. w2 finite/local; no global order-min proof; w3 theory only.

**w3 theory:** coordinate permutations Kπ=K Pπ, K⊥π=Pπ^T K⊥, Dπ=Pπ^T D; box/weights invariant ⇒|D|,Z,weight hist,E[a],target,Cfull,Rfull,H−L,rank,hitting invariant; R2/Rφ/RJ order-dependent; C_i nonincreasing in i; no rearrangement inequality/optimal order; averaging min≤avg≤max benchmark; no sharp order-independent lower near n9; Rfull not lower bound on R2 (witness −.065<R2 .0404); witness nonproduct refutes semigroup lower bound only; no order reach/≤0 proof; no KKT/all-n/no Θ.

**w1 truncated invalid output:** n12_order_opt.json 26896 bytes, JSON truncated inside restarts/final_order (json.loads fails char26896 line2111); no README/submission at final; no w1 claims accepted; honest gap not negative evidence.

**w5 report PASS3/3:** n12.witness.rank_hitting_D149, n12.permutation_search, audit.phase45_inventory; independently verifies witness/all66 swaps/best R2 `.01939079117012943`/best single-swap Rφ `.6133814474277286` and best Rφ hill `.5970109562787695`; **w5 README/submission pending at root audit; report exists; w5 inventory before w1 output**.

**Root/docs residual:** Root honest main witness/best R2 .019390791170 at swap(3,4)/best Rφ .5970109/no below n9/no ≤0/no global proof; w1 invalid/no docs true; w5 docs pending true; **root headline uses w4 Rφ `.597010947055` which is 9.2e−9 below w2/w5 analytic `.597010956279`**—prefer analytic and note w4 φ-grid offset; w4 hill R2/RJ null w2 supplies; no overclaim otherwise; no below n9/no counterexample/no all-n/no KKT/no interval; R_J/Rfull negative allowed; H−L positive; only R2/Rφ live; conditional only; no unconditional Θ; α(C7⁴)=108 never upper.

## Receipts
`scripts/make_submission_p45.py`→`submission.json` (10 entries: VALID×1, VALID_FRAGMENT×7, CONDITIONAL×1, PRIOR_ART×1; 5 doc issues); carried scripts. `outputs/phase45_poll.log`, `outputs/pod_e_snapshot_final.json`.
