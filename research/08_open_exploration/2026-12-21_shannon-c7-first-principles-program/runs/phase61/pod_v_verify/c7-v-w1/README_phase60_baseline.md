# c7-v-w1 — Phase-60 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 60 (goal round 59), shared task-241, tree tree-6be26c8968d658d3. Write scope only runs/phase60/pod_v_verify/c7-v-w1/; phase0–59 read-only. Pinned env as assigned. Baseline docs README_phase59_baseline.md, submission_phase59_baseline.md; phase59 hash baseline outputs/phase59_hashes_baseline.json.

## Answer — GENUINE NEW n12 R_phi RECORD

**New n12 rank4 hitting R_phi record `.565016543052443`** (archive `.5650165430592486`; own and Pod V w2 independent recompute `.56501654305244`), **D153**, rank4, pivots [0,1,2,3], **hitting bad0/2400**. Beats old D141 record `.5692533082091198` by **`.00423676515668`**. Candidate from Pod S w2_global_random heuristic anneal_mut (archive `runs/phase60/pod_s_spectral/w2_global_random/outputs/01_search.json` now present; earlier .565061/.565031 were intermediate superseded).

Exact K_rows, RREF pivots[0,1,2,3], this coordinate order:
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
Own from-scratch evaluator (RREF; brute all2400 nonzero hitting predicate any coordinate==3 or4; full box D=Kperp∩{0,±1}^12; sequential trie; own two-level φ): rank4, hitting bad0/2400, **D153, R_phi `.565016543052443`, R2 `.34329714899081676`, R_J `.2573691867855965`, R_full `−.14757344989641386`, Z3.241831803464918, Ea4.034708077850381, target2.3758887122106733, Cfull.10770974002124672**; EC `[0.556706433843,0.591846534834,0.541617478245,0.924832076191,0.547904651756,0.794501520745,1,1,1,1,1,1]`. Archive JSON values `.5650165430592486/.34329714899082653/.25736918678562315/−.1475734498964143` match R2/RJ/Rfull ~1e−14; R_phi diff6.8e−12 (archive φ grid/float vs own exact). Own high-accuracy value `.5650165430524`.

**Still positive and ABOVE n9 `.429682791149` (not below n9); no R_phi≤0; no counterexample/proof/Θ.** D153 R2 `.343297148991` positive but above old D141 R2 `.341589235681`, so not a new R2 low; prior finite n12 negative-R2 witnesses remain separate Phase46/47. New row space, not merely an order permutation of D141.

## Search coverage/budget and other workers
- **Pod S w2_global_random** (winner): heuristic anneal+perm+random over general rank4 hitting K; **11973 distinct valid hitting subspaces evaluated in52.4s** (budget78s); perms3500, random hits3; anneal_mut found D153 `.565016543052` below record. Not exhaustive; stochastic search cannot certify global optimum. Archive best_R2 `.027663336357` at R_phi `.626078431842` > new record; no R_phi improvement there.
- **E w1**: running snapshot gen11,233 exact evals; best old D141 `.569253,R2 .341589`; no lower.
- **E w4**: best old D141 clone `.569258290646` (grid-high ~5e−6 vs exact); generations80, evaluated1559; no lower.
- **Pod S w1**: partial/incomplete state (iters12000, valid6076, unique4096) best old D141 `.569253`; no lower.
- **Pod S w4**: 452 valid hitting candidates, best old D141 `.5692533082091193` (delta −4.4e−16 numerical noise, genuine_below_record False); best_R2 `.000564545970` at R_phi `.598746`; no lower.
- **E w5 PTC**: PASS3 early checks only known D141 baseline/old w1/w2/w4; inventory w2 empty at its run, so it did NOT audit the new Pod S w2 D153 candidate. Our own + Pod V w2 independently validate candidate.
- **Pod S w5**: early audit no candidates, pass false; superseded by w2 archive.

## Theory / scope
Gr(4,12)(F7) Gaussian binomial 1319738336534843578720956303 subspaces;495 pivot charts; r free entries0..32 avg16;12!=479001600 coordinate orders. GL4 row operations leave row space/Kperp and all metrics invariant; coordinate permutations change sequential R_phi/R2/RJ but preserve hitting/D multiset/Z/target/Rfull. Hitting rare: each nonzero word needs at least one coordinate==3 or4 mod7 (bad avoids both); random expected bad2400*(5/7)^12≈42.33; independent all-hit~4.1e−19; structured seeds required.

**No proof of global n12 optimum; heuristic search only.** No R_phi≤0; no below-n9; no all-n positivity/Θ proof. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114). Carried: new n12 R_phi record .56501654305244 (D153) supersedes old D141 .569253308209; new n21 additive record .99893609935825; n18 .8593655822982713; n15 .7217439711627711; n9 .429682791149; n6 .296847404346; n3H .152490662954; n12 old D141 R2 .341589235681; finite n12 negative R2 records −.098152577055 D149 DP order,R_phi+.643255619926; swap6,11−.0916543,R_phi+.631184; R2 positivity refuted finite n12; R_phi actual tested positive but unproved.

## Receipts
outputs/selftest_phase60.json, outputs/phase60_claim_audit.json, outputs/n12search_phase60_audit.json, outputs/new_candidate_w2.json, outputs/weak_trmi_conditional_audit.json, outputs/weak_trmi_linear_K_audit.json, outputs/hashes.json, outputs/check_hashes.txt; submission.json mirrors hashes.
