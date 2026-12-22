# c7-v-w1 — Phase-65 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 65 (goal round 64), shared task-256, tree tree-6be26c8968d658d3. Write scope only runs/phase65/pod_v_verify/c7-v-w1/; phase0–64 read-only. Pinned env as assigned. Baseline docs README_phase64_baseline.md, submission_phase64_baseline.md; phase64 hash baseline outputs/phase64_hashes_baseline.json.

## Answer — GENUINE NEW n15 Rphi RECORD CURRENT `.70194617290369`

Own from-scratch general n15 evaluator (RREF, brute all16806 nonzero hitting, MITM box D split7+8, exact trie) validates baseline and new lower candidates from Pod S w1 parallel anneal states.

**CURRENT NEW n15 record (state_b): own exact `Rphi .70194617290369`** (state archive `.7019461729036891`, diff1e−15), **D539, rank5, pivots [0,1,2,4,5], hitting bad0/16806**. Exact K rows:
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```
Own exact: **D539,Z4.349988393135242,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569,Rphi `.70194617290369`,R2 `.4291714627587333`,RJ `.3182126942523329`,Rfull `−.18767988723644136`**; EC `[.5332012186611785,.5596792489068702,.5953465671298616,.8593039569545372,.5462014826407746,.968896464983392,1,.5629375388128846,1,1,.8287725106518734,1,1,1,1]`. **Beats baseline `.7115789432432673` by `.00963277033958`; supersedes state_a `.7092178782848757`(D445) and state_c `.7041730700917705`(D563). Still POSITIVE and far ABOVE n9 `.429682791149` by `.272263381755`; no Rphi≤0/no counterexample to positivity.**

State_b at snapshot incomplete/running: proposals11338,valid2367,unique2327,sec145.6,chain10,step520,archive300 (latest check: proposals12380,valid2787,unique2740,chain12 same best); archive top5 only best then baseline ties; stochastic anneal, **not exhaustive/no global optimum proof**. No E worker search outputs present at audit cutoff; no E lower relied on.

## Baseline own validation
K15_0 = n12 D153 rows padded + [0^12|1,2,3]: [[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]. **rank5,piv[0,1,2,3,12],hitbad0/16806,D459,Z4.349988393135242,Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534317,Rphi `.7115789432432673`,R2 `.41531757806761904`,RJ `.3330457785412735`,Rfull `−.06315346920155074`.** Matches Phase63/workers ~e−14.

## Lower candidate chain (all own independently recomputed)
- **state_a:** K `[[1,0,0,0,0,2,0,5,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,0,2,0,0,0,2,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,0,2,5,0,0,3,2,2],[0,0,0,0,1,0,0,5,0,0,4,0,0,0,0]]`; own `.7092178782848757` (state `.7092178782848837`,diff8e−15),D445,rank5,piv[0,1,2,3,4],hitbad0,R2 .4513004870442825,RJ .342780690436681,Rfull−.19797412168466133. Superseded.
- **state_c:** K `[[1,0,0,0,0,2,2,0,0,4,0,0,0,3,3],[0,1,0,0,0,0,0,0,5,0,0,5,3,6,6],[0,0,1,0,0,0,0,0,0,0,4,2,0,3,5],[0,0,0,1,0,0,4,2,0,0,5,0,5,0,0],[0,0,0,0,1,0,0,0,0,0,0,0,0,5,4]]`; own `.7041730700917705` (state `.7041730700917812`,diff1.1e−14),D563,rank5,piv[0,1,2,3,4],hitbad0,R2 .42370691965690277,RJ .3120127398060428,Rfull−.30030990315534645. Superseded by state_b.
- **state_b current best** above.

## Worker/coverage audit and rounding
- **Pod S w4 independent MITM evolution:**594 tested,594 valid,583 unique,wall20.2s; best reported `.7115789432432718` (+4.4e−15 high) baseline tie; no lower. Its reported best K row2 edit (4→3,5→2) own-evaluates exact baseline `.7115789432432673`,D459 — not lower. Best R2 .094534 at D513,Rphi .790749 (not Rphi).
- **Pod S w2 orders/edits/shears:** fast evaluator baseline `.7115789432392696` lower by ~4e−12 than exact `.7115789432432673` is **rounding/φ-cache artifact, NOT a genuine record**; identity exact own `.7115789432432673`. Order search3151 unique evals:105 swaps/600 random perms/2500 anneal all best identity baseline;10 block interleavings invariant1.3e−15. 450 single edits all rank5,270 hitting, best ties baseline; own eval of reported edit best K row0 col4→5 is exact baseline tie `.7115789432432673`,D459. 60 two-entry edits58 rank5,22 hit,best tie baseline;40 row replacements2 hit best `.766117>baseline`;3 lower-left shears rank5 hit,D589,Rphi `.782890/.767756/.777701>`baseline. No lower.
- **Pod S w3 baseline structure:**D459,weight hist,rank5=rankA12 4+rankB3 1,hitbad0,b* margin .610739894345405,Iq15.166342,Iq ratio21.313647; order-check ranges rounding-level; baseline only, no lower claim.
- **Pod S w5 early:**passfalse at snapshot no worker candidates; superseded by own validations. E w5 snapshot audit only; E search outputs absent at cutoff, not relied on.

**No proof, global optimum, all-n positivity or Θ:** finite stochastic anneals/evolution, states incomplete/running/archives300 not exhaustive over Gr(5,15)(F7); new record positive above n9; no Rphi≤0/counterexample. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114). Carried n12 D153 Rphi `.5590882802896151`; new tensor records n15 baseline now superseded by `.70194617290369`, n18 `.855935684630974`,n21 `.98877107143875`,n24 `1.118176560579225`; finite negative R2 D149 `−.098152577055`/Rphi+.643255619926,D173 `−.091859078475`/Rphi+.626351; R2 positivity refuted finite n12; Rphi actual tested positive unproved.

## Receipts
outputs/selftest_phase65.json,outputs/phase65_claim_audit.json,outputs/n15search_phase65_audit.json,outputs/own_baseline_k15.json,outputs/new_candidate_w1_phase65.json,outputs/new_candidate_w1b_phase65.json,outputs/new_candidate_w1c_phase65.json,outputs/own_reported_ties_phase65.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
