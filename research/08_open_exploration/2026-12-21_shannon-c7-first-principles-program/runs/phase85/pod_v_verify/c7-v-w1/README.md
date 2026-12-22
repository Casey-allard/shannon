# c7-v-w1 — Phase-85 independent n15 structural/order verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 85 (goal round 84), timeline solve-phase85, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase85/pod_v_verify/c7-v-w1/; phase0–84 read-only. Pinned env as assigned. Baseline docs README_phase84_baseline.md, submission_phase84_baseline.md; phase84 hash baseline outputs/phase84_hashes_baseline.json.

## Answer — NO genuine strict lower n15 candidate; D563 rank5 record holds; no n30/n36 propagation

Exact Decimal100 record `0.6874849560509863193913739811488734606957940985318197437128869930262447344346427346102620586955165849126563325…`; float `.6874849560509868`; strict comparisons exact Decimal. Own full baseline RREF/MITM/trie/brute all16806 nonzero: **rank5,pivots[0,1,2,5,9],hitbad0/16806,D563,Z4.349988393135242,Ea5.228641366336081,target3.0789513795739736,Cfull.06056873733902423,Rphi float `.6874849560509926` (+6e−15 high rendering vs exact `.05098631939`),R2 `.4250354480634151`>0,RJ `.3079638415747743`,Rfull `−.27497497505775037`**; hist `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}` sum563. **No candidate strictly lower beyond rounding; no Rphi≤0. No new n15 lower → no propagation; n30/n36 current hold; n45 explicitly unaffected.**

### PodE w1 exhaustive single-column replacement — complete; top exact tie/rounding
All15 columns exhausted: **17763 proposals,17748 feasible hitpass evals,rankfail0,hitfail0,wall30.98s**; best float `.6874849560509859` at col2 v294 (K row2 col6/11/13 changes),D563. **Own full evaluation top K: rank5,piv[0,1,2,5,9],D563,hitbad0/16806,hist baseline equal,Rphi float `.6874849560509921`,R2 `.4250354480634151`,RJ `.30796384157477474`,Rfull `−.27497497505775037`.** PodV w4 independent Decimal100 candidate `…6327` vs baseline `…6325` = **+2E−109 above baseline; strictly_lower False**; w1 `strict_decimal_improvement False`. Float low is rounding only — **NOT new record**. Receipts `outputs/own_w1_colrepl_top_phase85.json`.

### PodE w2 exhaustive sign-quotient single-column sweep + tools — complete; no lower
- **Sweep:**8881 exact evals,rankfail0,hitfail0,wall22.84s,4workers,completeTrue,top baseline D563 canonical `.6874849560509877`; no strict lower (top candidates D563 ties).
- **Tools:** single_entry_edits450 candidates/199 feasible/251 hitfail/13 ties/best `.6874849560509873`D563; shears1260 candidates/679 infeasible by B/581 feasible/21 ties/best `.6874849560509873`D563; row_replacements450 all hitfail/0 feasible; sparse_row_additions450/199 feasible/13 ties. **any_strict_improvement False; no lower.**
- PodE w2 baseline validation PASS all checks; exact Decimal80 prefix matches. PodE w3 baseline verification/guidance only at snapshot; no candidate lower. PodE w5 baseline full D/hp/dp/hist PASS.

### PodE w5 peer scan
Snapshot045143:20 peer files/64 raw n15 matrix occurrences/47 distinct RREF codes; near-band23 all `exact_tie_baseline` D563; **n_strictly_lower_float0,n_decimal_exact_ties23,n_near_higher0,n_invalid0,any_new_best False**; baseline PASS; propagation baseline unchanged.

### PodS workers
- **w1:** partial/frozen structural SA main+b each10040 proposals/rank5~4.3k/hitpass same D rebuilds/stats, archive top20 unique D563, best baseline gauge `.6874849560509926`; order search105 swaps best `.6874849560509921` tie/hillclimb steps0; no lower.
- **w2:** complete order: all120 perms each three five-blocks identity best Rphi/R2/RJ; block0 secondary bestR2 `.3039139398105508` at perm[0,4,2,1,3,5..14] Rphi`.743876447356`; bestRJ `.2215746973337267` at[0,4,1,3,2,5..14] Rphi`.743928174645`; blocks5_9/10_14 identity all best;105 swaps+100 random+150 SA unique676 no Rphi improve; bestR2 `.17694674916724873`/bestRJ `.09821118504815374` at swap3↔13 perm Rphi`.8142786866357441` worse tradeoff; validated best baseline D563; no lower/no≤0.
- **w3:** rowGL6/sign3 exact ties D563;105 swaps tie/minR2`.17694674916724207`;random50 higher;scalings0/8 valid; **replace1 1/60 valid col14 D633 Rphi`.9395859859754485` worse**; replace2 0/30;replace3 0/15; **shears60 trials21 valid best `.7060442572703081`,D453–609 worse**; all structural valid worse; no lower.
- **w4:** two complete runs (`partial False`): gauge/order wall1.97s eval_order54 gaugeevals10,genuine_below False,delta+5.773e−15,Rphi_le0 False; deep SA wall12.84s,gauge_evals10,mutation_attempts1600,accepted_hitting550,eval_mutations_accepted550,best baseline D563 gauge `.6874849560509926`,archive top10 baseline gauge; no lower.
- **w5:** passTrue independent baseline full D/hitting; early semi-audit.

## Propagation
No genuine new lower n15 → **no n30/n36 propagation**. n30=n15² current Rphi `1.3749699121019736` (=2×old n15),rank10,D563²=316969,hit all7^10−1=282,475,248; unchanged. n36=n21D7721⊕n15 current own w5 `Rphi 1.6343827662191206`,D4346923=7721×563,rank12,piv[0,1,2,3,4,7,11,21,22,23,26,30],hit40353606,R2 1.0286144552600938,RJ.7241327088650547,Rfull−.7431502941964174,Ea12.723891873187196,target7.4926241238748705,Cfull.0011714958650082305,Z34.06994524180484; old additive ref1.6402974073200598 unchanged. **n45=n24⊕n21 does NOT use n15; explicitly unaffected.** Other records n21 D7721,n24 D23163,n27/n33/n18 unchanged.

## Rounding/stale/hygiene
Exact n15 record Decimal100 above; own float +6e−15 high rendering; w1 exhaustive top float `.6874849560509859` low4.2e−16 but w4 Decimal100 candidate baseline+2E−109 (not lower),D563/hist equal tie; w2 sweep top `.6874849560509877`; w3 probes `.6874849560509864–.9873` ties; w5 scan23 near-band all exact ties; no strict lower. Structural valid replace1 D633 Rphi.9396,shears D453–609 best.7060; PodS w4 deep SA baseline gauge; no D-changing lower; no D-slicing/shrunken transport; own full baseline/top exhaustive; no raw key/order/pivot/int64 overflow; no Rphi≤0.

## Verdict/carried
**No genuine strict lower n15 structural/order/gauge candidate; current D563 rank5 exact Decimal record holds; no Rphi≤0; no n30/n36 propagation.** Finite fresh stochastic/structural/order search **not global proof/no all-n proof/no Θ**; corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; R2 positivity dead finite; Rphi actual positive sole live/unproved; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN.

## Receipts
outputs/selftest_phase85.json,outputs/phase85_claim_audit.json,outputs/deepsearch_phase85_audit.json,outputs/own_baseline_n15_phase85.json,outputs/own_w1_colrepl_top_phase85.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
