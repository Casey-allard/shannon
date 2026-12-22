# c7-v-w1 — Phase-70 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 70 (goal round 69), timeline solve-phase70, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase70/pod_v_verify/c7-v-w1/; phase0–69 read-only. Pinned env as assigned. Baseline docs README_phase69_baseline.md, submission_phase69_baseline.md; phase69 hash baseline outputs/phase69_hashes_baseline.json.

## Answer — BOTH n18(D2069) products are NEW R_phi records (with tradeoffs)

Own from-scratch factors/evaluators, block-diagonal reconstruction, **full product D-trie over Cartesian factor D sets**, **brute chunked numpy hitting over all nonzero tuples**.

**Factor n18 final D2069 (canonical RREF from brief):** rank6,pivots[0,1,2,3,5,9],hitting bad0/117648,D2069,Z5.83694656835274,Ea6.359843424194515,target3.7450739710074648,Cfull.034083583811130296,**Rphi `.8201487036600299`**,R2 `.5210083565049763`>0,RJ `.3715502260713559`,Rfull `−.3661345472349433`. Line: rank1,D3,hitbad0/6,Rphi `.1524906629536505`,R2=RJ=Rfull `.08125121108865302`,Z1.341830377654359,Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362. K6min: rank2,piv[0,1],hitbad0/48,D11,Rphi `.29684740434135803`,R2 `.17195478994956348`,RJ `.14589101945006466`,Rfull `.04817111107854677`,Z1.8005087623960394,Ea1.7703915576058784,target1.0425173858302763,Cfull.33598508935985066.

### NEW n21 = n18 D2069 ⊕ line L123
- **rank7,pivots[0,1,2,3,5,9,18],D6207(=2069·3), brute hitting bad0/823542 nonzero,Z7.832192218161072,Ea7.1240913873057155,target4.195111018013183,Cfull.02003593872238951, Rphi `.9726393666136914` (pred `.9726393666136804`,diff1.1e−14),R2 `.602259567593622`>0,RJ `.45280143715974486`,Rfull `−.2848833361462906`.**
- **Beats old n21 `.984332360392342` by `.0116929937786506` — new n21 record.**
- **Tradeoff:** R2 regresses upward vs old `.5969902380129728` (+`.00526932958`, still positive); RJ improves slightly vs old `.45385486102446126`; Rfull improves more negative vs old `−.22680386397920405`. Additivity diffs Rphi+1.1e−14,R2−7.3e−15,RJ−2.64e−13,Rfull−2.8e−16,Ea0,target+8.9e−16,Z0,Cfull−6.9e−18.

### NEW n24 = n18 D2069 ⊕ K6min
- **rank8,pivots[0,1,2,3,5,9,18,19],D22759(=2069·11), brute hitting bad0/5764800 nonzero,Z10.509473441956603,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486569, Rphi `1.1169961080013708` (pred `1.1169961080013882`,diff−1.7e−14),R2 `.6929631464544892`>0,RJ `.5174412455222273`,Rfull `−.317963436156397`.**
- **Beats old n24 own best `1.1171677472000843` by `.0001716391987135` — new n24 record.**
- **Tradeoff:** only Rphi/target/Cfull(collision) improve; **R2 regresses upward vs old `.6864869357148864` (+`.00647621`, still positive); RJ regresses upward vs old `.5105934147133802` (+`.00684783`); Rfull regresses less negative vs old `−.32211941757830775`.** Additivity diffs Rphi−1.71e−14,R2−5.06e−14,RJ+8.07e−13,Rfull−4.4e−16,Ea0,target+8.9e−16,Z+1.8e−15,Cfull−3.5e−18.

Both new products **positive, far above n9 `.429682791149`**; R2 positive; no Rphi≤0/no counterexample. Finite tensor constructions: no global/all-n positivity/no Θ; R2 positivity dead finite; Rphi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN.

## Worker audit / rounding / anomalies
- **PodE w1:** status PASS,28 checks; correct D2069 factor; full D Cartesian/hitting; n21 `.9726393666136968`,D6207;n24 `.1.1169961080013922`,D22759; matches own e−14; old records reproduced; no overflow/stale.
- **PodS w1:** correct D2069 canonical; n21 D6207,Rphi `.9726393666137012`,hitting all823542/5764800 bad0; n24 D22759 matches own e−14; no stale factor.
- **PodS w4:** correct D2069; n21 `.9726393666137092`,D6207,R2 `.6022595675936193`; n24 `.1.1169961080013744`,D22759,R2 `.6929631464545203`; additivity checks match own; no anomaly.
- **PodS w2:** correct D2069/D6207/D22759 but **φ-grid drift high, not lower:** n18 fast `.8201487036631887` (+3.16e−12 vs own `.8201487036600299`); n21 `.9726393666160051` (+2.31e−12 vs own `.9726393666136914`); n24 additive `1.1169961080096842` (+8.31e−12 vs own `1.1169961080013708`). Use own/w1/w4 exact; these are higher-rounding artifacts. Full 5.76M n24 enumeration not run there (structural).
- **PodS w3:** landscape from correct n18 D2069; n27/n30 higher; no lower beyond n21/n24 products. **PodS w5:** early passfalse before product witnesses (baseline D2069 verified); superseded by own/PodE w1/PodS w4. PodV w4/w5 correct-D2069 outputs present; not relied on for own receipt.
- **No stale D451/D1689/D563-n15 factor in final witness outputs; no overflow.** Brief old n24 record `.2001766` differs own earlier `.2000843` at e−13 rounding; own old values used. Brief predicted new values differ own by e−14; own exact above authoritative.

## Receipts
outputs/selftest_phase70.json,outputs/phase70_claim_audit.json,outputs/products_phase70_audit.json,outputs/own_products_phase70.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
