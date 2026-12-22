# c7-v-w1 — Phase-82 independent n24 structural/gauge verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 82 (goal round 81), timeline solve-phase82, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase82/pod_v_verify/c7-v-w1/; phase0–81 read-only. Pinned env as assigned. Baseline docs README_phase81_baseline.md, submission_phase81_baseline.md; phase81 hash baseline outputs/phase81_hashes_baseline.json.

## Answer — NO genuine strict lower n24 candidate; D23163 record holds; sign/rowGL gauge float below exact is rounding tie; no Rphi≤0

Own full RREF/MITM12+12/complete trie/brute all5764800 nonzero on brief canonical n24 K: **rank8,pivots[0,1,2,3,4,7,11,21],hitbad0/5764800,D23163,Z10.509473441956603,Ea8.259498469962315,target4.863709791306615,Cfull.011369900944571843,R_phi float `1.099388473121775`,R2 `.6848302182853301`>0,RJ `.49742007837921154`,Rfull `−.38692410805001476`**; hist `{0:1,3:4,4:6,5:12,6:24,7:56,8:88,9:180,10:346,11:500,12:826,13:1214,14:1702,15:2466,16:2868,17:2974,18:3258,19:3100,20:2144,21:1022,22:312,23:56,24:4}` sum23163. **Exact additive Decimal record `1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607`**; own float is +5.5e−15 rendering high; strict comparisons use exact Decimal. No candidate strictly below.

### Gauge candidates — exact algebraic ties, NOT strict lower
- **PodS w3 sign trials** reported lowest Rphi `1.0993884731217687`/`.7696` float below exact record by~8e−16. **Own full sign0/sign1 (eps from w3 probes): Rphi `1.099388473121775` (=baseline own) / `1.0993884731217758` (+8e−16), D23163,hitbad0/5764800,Z/Ea/target/Cfull/Rfull identical,hist identical.** Coordinate sign flips are exact bijection on kernel D preserving weight/t and per-coordinate entropies (z→−z group masses) → **exact Decimal tie**, float low is φ-grid rounding only. lower_Rphi0. Not new record.
- **PodS w3 rowGL trials0–2:** own RREF of A·K exactly equals baseline canonical K/piv[0,1,2,3,4,7,11,21] → same rowspace, exact tie. Reported `.7696/.7705/.7713` float rounding. lower_Rphi0.
- **w3 other probes:** replace_line best1.335470809 valid worse; replace_n21 best1.535272133 valid worse; shears best1.107303851 >baseline worse; perm/scaling invalid0valid; no lower.
- **PodS w2 gauge tests:** rowGL D23163 diff0; col_signs diff−1.78e−15 rounding tie; `any_genuine_lower False`.

### Structural candidates — valid but worse (own full verification)
- **w2 best col_shear j=5 +=6*k=22:** own **rank8,piv[0,1,2,3,4,5,7,11],D28865,hitbad0/5764800,Rphi `1.1102741140899388`** (reported1.1102741140906307),Z10.509473441956603,Ea8.626146807498943,target5.079615286746621,Cfull.011242797185817943,R2 .6977633777675498,RJ .4742599106179908,Rfull−.5915876812177441. Valid code but Rphi worse than baseline `.1.099388`; not record.
- **w2 second col_shear j=17 +=5*k=2:** own **rank8,piv[0,1,2,3,4,7,11,21],D22983,hitbad0/5764800,Rphi `1.1176083482353478`** (reported1.1176083482426504),Ea8.353984033418719,target4.919348806410413,Cfull.011333529435428764,R2 .706186666720737,RJ .5199143938413542,Rfull−.43935906635269806. Valid worse; not record.
- w2 ILS 99 evaluated all rank8;15 full-hitting pass (12 col_shear,2 col_random,1 block_last3); **0 lower**; all passing Rphi > baseline; remaining ≥1.1657; every candidate full MITM/full hitting (no D slicing), rank failures/hit failures rejected.

## Worker audit
- **PodS w1** gauge SA partial frozen: proposals116, rank8 evaluated111, full hitting checks111 over full5,764,800 each, hit_pass60,D builds60,stats60; best remains baseline gauge fast `.1213397` safe, D23163; states completefalse partial, no lower/no Rphi≤0.
- **PodS w2** column replacement/random-gauge ILS: baseline fast1.0993884731206993,D23163,hit all5764800;99 candidates all rank8,15 full-hitting pass; no lower; best archive D28865 Rphi1.110274; second D22983 Rphi1.117608; top5 all >baseline; full MITM split12+12 and full hitting each; no Rphi≤0.
- **PodS w3** gauge theory/witness probes: rowGL3 valid3/sign2 valid2/lower_Rphi0; perm/scaling invalid; replace/shear valid worse; own full gauge verification above confirms exact tie and no strict below.
- **PodS w4** independent full MITM/hitting gauge+structural search:150 mutation attempts,65 accepted,eval_order40,best baseline identity fast1.0993884731213397,D23163,best hitbad0, `genuine_below_baseline False`,delta0,wall145.03s; no lower.
- **PodS w5** baseline full D verification pass; **PodV w5** independent baseline D23163 + w2 best col_shear audit, confirms valid worse; **PodE w5** baseline only; **PodE w1/w2/w3** produced scripts only/no structural candidate outputs at final snapshot; no conflict.

## Rounding/stale/hygiene
Exact record Decimal as above; own float baseline +5.5e−15 high rendering; worker fast baselines `.1206993/.1213397/.121789` differ e−13–e−12 low/high φ float. Gauge candidates rowGL/sign exact algebraic ties; w3 float `.7687` below exact by8e−16 is float rounding only; own full sign `.775/.7758`. w2 top valid ≥1.11027 worse; w1/w4 baseline. No stale D22759/D1689/n15D563 confusion; no D subset/shrunken transport bug; own full MITM12+12/brute for baseline/sign/w2 top2; zero/pivots/hist consistent; no raw-key/order/pivot/int64 overflow; no Rphi≤0.

## Verdict/carried
**No genuine strict lower n24 structural/gauge candidate; current n24 D23163 exact Decimal record holds; no Rphi≤0.** Finite stochastic/structural/gauge search **not global proof/no all-n proof/no Θ**; corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; R2 positivity dead finite; Rphi actual positive sole live/unproved; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current n21 `.9468978101681325` D7721; n24 direct/product exact Decimal1.0993884731217695325182… D23163; n27/n33/n36 identity and Phase79 additive lattice unchanged.

## Receipts
outputs/selftest_phase82.json,outputs/phase82_claim_audit.json,outputs/deepsearch_phase82_audit.json,outputs/own_baseline_n24_phase82.json,outputs/own_phase82_candidates.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
