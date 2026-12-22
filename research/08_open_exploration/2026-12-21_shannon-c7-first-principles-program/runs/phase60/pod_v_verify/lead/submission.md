# c7-pod-v — Phase 60 lead submission

**Answer: GENUINE NEW VALID n12 rank4 hitting Rφ record `.565016543052443`–`.5650165430592486` at D153, beating old D141 `.5692533082091198` by `.00423676515` (~0.744%). Still POSITIVE and ABOVE n9 `.429682791149` by `.135333751903`; NO Rφ≤0, NO below n9, NO new negative R2 at best, NO counterexample, NO Θ proof. Heuristic finite search—not exhaustive, no global n12 optimum proof. Corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`.**

## New record witness

K (4×12 over F7, RREF identity coordinate order 0..11, pivots [0,1,2,3]):
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
Found by PodS w2_global_random/outputs/01_search.json best_Rphi (`anneal_mut`, final22:53; sha256 `1192af76bfeb7aded6977122bbae2c3813937421e28e8440aa4866518bc3fcf6`; witness `02_witness_verified.json` sha256 `d3e93a89bda239307a3af3ef2345a6761c6bf0640a19337ada3ef04189230670`).

- **Own lead independent from-scratch verification:** rank_F7=4 via elimination; brute all7⁴−1=2400 nonzero codewords hitting bad0; D=Kperp∩{0,±1}¹² via MITM exactly **153** entries. Weight hist `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}` sum153; Z `3.241831803464918`.
- **Metrics:** own prefix-trie with T.phi gives Rφ `.5650165430592486`, R2 `.34329714899082653`, RJ `.25736918678562315`, Rfull `−.1475734498964143`, Ea `4.034708077850381`, target `2.3758887122106733`, Cfull `.10770974002124675`. PodV w1/w2/w4/w5 and PodS w5 independent analytic-φ evaluators give **Rφ `.565016543052441`–`.5650165430524439`**, R2 `.34329714899081676`–`.818`, RJ `.2573691867855965`–`.609`, Rfull `−.147573449896414`, Ea/target/Cfull same. Difference ~`6.8e−12` is φ-grid/evaluator rounding; **margin to old record `.00423676515` is ~6e8× larger.**
- EC array `[.5567064338431019,.5918465348337796,.5416174782452955,.9248320761911815,.5479046517551005,.7945015207451235,1,1,1,1,1,1]`.
- **New record `.5650165430524`–`.5650165430592`, D153, rank4, hitting2400 bad0, beats old D141 n12 `.5692533082091198` by `.004236765150–157` (~0.744%).** New row space D153, not a coordinate-order permutation of D141. R2 `.343297148990817` is positive and slightly higher than old D141 R2 `.341589235681`, so lower Rφ comes from collision profile, not lower R2. Rfull `−.14757` allowed. **Still positive above n9 `.429682791149` by `.135333751903`; no Rφ≤0/no below n9/no negative R2 at best.**

## Search/provenance/limits

- PodS w2 heuristic anneal+permutations+random: **11973 distinct valid hitting subspaces/evals,3500 perms,3 random hits,52.4 s** (budget78 s). Trajectory `.565061569590974`→`.565031875670976`(evals3955)→final `.5650165430592486`(evals9879). Earlier intermediates superseded—do not cite `.565031` as best. Archive best_R2 `.02766333635717766` positive at another K (Rφ `.626078431842251` positive), not primary; no negative R2 there.
- **Finite stochastic search only; NOT exhaustive/global n12 minimum proof.** Gr(4,12)(F7) size~1.32e27,495 RREF pivot charts,12!=479m orders; GL4 row operations preserve row space/hitting/Rφ; coordinate permutations change sequential Rφ/R2/RJ but preserve hitting,D multiset,Z,target,Rfull. Expected random bad codewords ~42.33, all-hit probability ~2.8e−19; structured seeds needed. No lower bound/global optimality/all-n positivity proof.

## Other workers/root corrections

- **PodE searches no lower:** w1 evolutionary completed snapshot best old D141 `.5692533082091185` (~gen71/1108 exact evals,R2.341589235681,D141); w2 final present `outputs/01_evo_search.json`, **2206 unique valid hitting subspaces/4647 attempts/38 restarts/99.03s**, best old D141 `.5692533082091193`, R2.341589235681,D141, bestR2 `−.091654324888` at D171-like Rφ `.631184166760` positive, `below_record False`, `any_Rphi_le_0 False`; w4 80gen/1559eval best old D141 clone grid `.569258290646327` (+4.98e−6 φ-grid high artifact; exact `.569253308209124`), hillclimb no improving; w5 PASS3 early baseline only did not audit new record.
- **PodS w1** crashed/partial best old D141 `.5692533082091233` rounding not lower; w4 452 valid/438 unique best old D141 `.5692533082091193` delta−4.4e−16 float noise; its JSON `below_record True` is float-noise overclaim—disregard, README says genuine_below false; bestR2 `.000564545970349` positive at D171-like Rφ `.598746`, not target. PodS w5 updated semi-audit pass true independently verifies saved witness; provenance path report-level only not rerun. Only PodS w2 found new lower.
- **RootE is STALE:** says “NO new best/D141 record remains/w2 missing”. Globally root must update to PodS w2 new n12 record D153 `.5650165430524434`/`.5650165430592486` and record E w2 final present (E searches themselves no improvement). RootS updated accurately.
- Own lead + PodV w1/w2/w4/w5 independently validated candidate. PodV w1 final230 files manifest `3e8c5ee03805323322c89e7ceda7e8a5c083370fdedbc842bee515a18ac78ba9` (225 hashed files); w2 10,w3 6,w4 5,w5 5.

## Status

Ledger **31 entries, 0 solution claims** = 5 lead-curated + w2 10 + w3 6 + w4 5 + w5 5 (w1 audits in P60-W1-REPRO); classes VALID_FRAGMENT=19,OPEN=2,PROVED_FRAGMENT=3,CONDITIONAL=1,PRIOR_ART=2,OVERCLAIM=2,OTHER=2. All five PodV docs present/JSON validated; Pods E/S/V only,no A/L/T; no PodV pycache; no npy from us.

**NEW VALID n12 Rφ record `.5650165430524–0592` D153 positive above n9 `.429682791149`, old D141 `.569253308209` superseded for absolute n12 Rφ.** No Rφ≤0/no below n9/no new negative R2 at best/no counterexample/no proof/no Θ; no global n12 optimum proof. Rφ actual positive all tested remains sole live positive relaxation unproved uniformly; R2 positivity dead finite n12/n15 (most-negative `−.098152577055` D149 with Rφ+.643255619926; D171-like swap `−.0916543`/Rφ+.631184); negative R2 does not imply negative Rφ; H−L positive; no global/all-n positivity/no Θ; **corridor unchanged; NO complete proof.** New records: n3H `.152490662954`, n6 `.296847404346`, n9 `.429682791149`, **n12 NEW `.5650165430524–0592`**, n15 `.7217439711627711`, n18 `.8593655822982713`, n21 absolute additive `.9989360993582621` (full Base1 shear min `1.0118562452516464` negative above it). Carried Phase59 full n21 scan; Phase58 boundary tlog no finite Hessian/no lower; Phases55/56 entropy-budget/SDPI fail; Phase54 scalar bounds below Rφ finite only; α(C₇⁴)=108 never upper authority108–112 Lean114.

