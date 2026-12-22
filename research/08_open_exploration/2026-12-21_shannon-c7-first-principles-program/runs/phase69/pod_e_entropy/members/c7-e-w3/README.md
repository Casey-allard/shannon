# c7-e-w3 — Phase 69: independent exact verification of the n15 D563 and n18 D1689 records, order/invariance theory, and neighborhood guidance

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`) |
| Phase / timeline | Phase 69 under timeline `tree-6be26c8968d658d3`; no shared team task id assigned (brief/timeline scope only) |
| Status | **`baseline_records_independently_verified_theory_order_neighborhood_guidance`** — all four script suites pass (77 + 43 + 5 + 7 = 132 assertions). No new record claimed by w3. |
| Pinned Python | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |
| Write scope | only `runs/phase69/pod_e_entropy/members/c7-e-w3/` |
| Corridor | unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`; no unconditional Θ(C7) claim; EOH out of scope |

**One-line result.** Both starting records — n15 D563 rank 5 pivots `[0,1,2,5,9]` with Rφ = `0.687484956050986319391373981…` (bad 0/16806, hitting min 1) and n18 D1689 rank 6 pivots `[0,1,2,5,9,15]` with Rφ = `0.839975619004636643425494162…` (bad 0/117648) — are verified exactly from scratch (rank, RREF, projective-line hitting, D by MITM/DP/(full scan n15), Decimal-80 metrics). n18 is exactly the direct sum `K15 ⊕ line(1,2,3)` with `D18 = D15 × D3` and all five entropy metrics additive to ≤ 4.7e−78. Fourteen exact invariances and the product/interleaving theorem are confirmed; identity order is an all-transposition local minimum for both records (2000 random permutations, multi-start hillclimb and 8×300 SA found no lower order); exhaustive single-entry edits and single-column shears plus seeded sparse/multi/row moves (2410 n15 + 3184 n18 proposals) found **0 neighbors below the records** and no Rφ ≤ 0. Identity is a local minimum only for the tested neighborhoods, not globally; both Rφ remain positive; no global or all-n claim.

---

## 0. Artifacts and reproduction

Run from this member directory (`runs/phase69/pod_e_entropy/members/c7-e-w3/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_records.py    # 7.5 s, 77 checks
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_order_theory.py      # 201.4 s, 43 checks
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_neighborhood_guidance.py  # 146.4 s, 5 assertions
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_order_structure.py   # 2.5 s, 7 checks
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_build_submission.py  # builds summary + submission.json
# or: bash scripts/run_all.sh
```

- `scripts/own_lib.py` — this member's own from-scratch library (same member's Phase-67 w3 library, reused verbatim; no imports from w1/w2/w5 evaluators): GF(7) RREF/rank/nullspace, brute hitting over all nonzero codewords, projective-line hitting, D by MITM / syndrome DP / full 3^n scan, float trie and Decimal-80 trie metrics, two-valued collision entropy φ(C).
- `scripts/01_verify_records.py` → `outputs/01_verify_records.json` (77 checks).
- `scripts/02_order_theory.py` → `outputs/02_order_theory.json`, `outputs/02_order_theory.log` (43 checks).
- `scripts/03_neighborhood_guidance.py` → `outputs/03_neighborhood.json`, `outputs/03_neighborhood.log` (5 assertions).
- `scripts/04_order_structure.py` → `outputs/04_order_structure.json` (7 checks).
- `scripts/05_build_submission.py` → `outputs/00_summary.json`, `submission.json`.
- `scripts/run_all.sh` — pinned reproduction wrapper.

Only `-B` Python was used; no bytecode directory is created. No files were written outside this member directory. Inputs were the brief's n15 rows and n18 rows (the n18 rows were also asserted equal to the read-only `phase67/pod_e_entropy/members/c7-e-w2/outputs/best_known.json`).

---

## 1. Exact baseline verification (`01_verify_records.py`, 77/77)

**Inputs.**

- n15 `K15` (5×15 RREF, pivots `[0,1,2,5,9]`): the brief rows.
- n18 `K18 = K15 ⊕ line(1,2,3)` (6×18 RREF, pivots `[0,1,2,5,9,15]`): brief / w2 rows; `block_diag(K15, [[1,2,3]]) == K18` exactly (asserted). The n18 rows match Phase-67 w2 `best_known.json` exactly.
- `line(1,2,3)` is 1×3 rank 1, pivot `[0]`, D = `{(−1,−1,1),(0,0,0),(1,1,−1)}` (size 3).

**Hitting (brute over all nonzero codewords, own implementation).**

| record | nonzero codewords | bad | hit min / max / mean | projective lines | line equivalence check |
|---|---:|---:|---|---:|---|
| n15 D563 | 16,806 | **0** | 1 / 10 / 4.2859693 | 2,801 | all 2801 lines meet `{±1},{±2},{±3}`; formula = brute per line |
| n18 D1689 | 117,648 | **0** | 1 / 11 / 5.1429009 | 19,608 | all 19608 lines meet all three classes; formula = brute per line |

- Every nonzero codeword of both codes has at least one coordinate in `{3,4} = {±3}` (the `hit` count). The projective-line reformulation (all three value classes met on every line ⇔ bad count 0) is verified independently of the codeword scan.

**D = K^⊥ ∩ {0,±1}^n.**

| record | MITM | syndrome DP | full 3^n scan | D weight histogram |
|---|---:|---:|---:|---|
| n15 | **563** | 563 (hist identical) | 563 (set + hist identical, 5.2 s) | `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}` |
| n18 | **1689** | 1689 (hist identical) | not run | `{0:1,3:4,4:4,5:10,6:16,7:36,8:64,9:94,10:154,11:188,12:246,13:262,14:220,15:214,16:132,17:40,18:4}` |

D contains 0, no duplicates, is closed under negation, every row satisfies `d Kᵀ = 0 (mod 7)`, and weights equal the Hamming weights.

**Exact Decimal-80 metrics (authoritative).**

| quantity | n15 D563 | n18 D1689 | line(1,2,3) |
|---|---:|---:|---:|
| **Rφ** | **0.68748495605098631939137398114887346069579409853182** | **0.83997561900463664342549416214159662259604059232613** | 0.15249066295365032403412018099272316190024649379431 |
| **R2** | 0.42503544806341433726032863732801512171457763714488 | 0.50628665915206731949944022889340513931273773464016 | 0.081251211088652982239111591565390017598160097495276 |
| **R_J** | 0.30796384157479248330859024620276245797557420109209 | 0.38921505266344546554770183776815247557373429858737 | 0.081251211088652982239111591565390017598160097495276 |
| **R_full** | −0.27497497505775135785856983828970276767422413914326 | −0.19372376396909837561945824672431275007606404164798 | 0.081251211088652982239111591565390017598160097495276 |
| H−L | 1.4701731768522609553315710968569549391673573477208 | 1.7642078122227131463978853162283459270008288172649 | 0.29403463537045219106631421937139098783347146954415 |
| E_a | 5.2286413663360810223418734398343608777826512631256 | 5.9928893294472815174094544253616097626073319563201 | 0.76424796311120049506758098552724888482468069319448 |
| target | 3.0789513795739741300734995973181125779003103224347 | 3.5289884265796917418733843554507666331172615721070 | 0.45003704700571761179988475813265405521695124967224 |
| Z | 4.3499883931352418069693735793203320237978205353920 | 5.8369465683527393646256860332998231192781845732713 | 1.3418303776543589043331301540045444013455353276542 |
| C_full | 0.060568737339024244704406120749370881569376388552568 | 0.035605161609234873623354065081037570129444268769453 | 0.58784718277913614873700370650795740770580798409782 |

- **Recorded-value comparison.** All recorded float values (brief lines 7–8) are reproduced to within 2.5e−15 (n15) / 4.2e−15 (n18). The exact Rφ values agree with the brief's decimal prefixes to 1.4e−21 (n15) and 5.5e−21 (n18). The brief's rounded floats `.6874849560509868` / `.8399756190046381` lie 4.4e−16 / 1.4e−15 **above** their exact Decimal values; R2 recorded `.42503544806341464` / `.5062866591520687` are 3.0e−16 / 1.4e−15 above exact `.425035448063414337…` / `.506286659152067319…`. Differences are float rounding only.
- **Gibbs identity** `H−L = ln Z`: residual 3.5e−78 (n15), 1.2e−78 (n18). Float trie vs Decimal-80 max difference 4.4e−15 (n15) / 6.4e−15 (n18).
- **Proven bounds checked at both records (all true):** `Rφ ≥ R2 ≥ R_J`, `Rφ ≤ H−L = ln Z`, `Rφ ≤ n ln 7 − target`, `Rφ, R2, R_J, R_full ≥ −target`, `R_full ≤ ln|D| − target`, `Rφ > 0`, `R2 > 0`, `H−L ≤ ln|D|`. Margins below.
- **Chain warning (retained from Phase 67, no overclaim):** only `H−L ≥ Rφ ≥ R2 ≥ R_J` is proven; `R_full` is **not** universally below R2 or R_J (box bounds only), even though numerically `Rφ > R2 > R_J > R_full` holds at these two records.

| margin (Decimal-80) | n15 | n18 |
|---|---:|---:|
| Rφ − R2 | 0.262449507987571982 | 0.333688959852569324 |
| R2 − R_J | 0.117071606488621854 | 0.117071606488621854 |
| Rφ − R_full | 0.962459931108737677 | 1.033699382973735019 |
| R_J − R_full | 0.582938816632543841 | 0.582938816632543841 |
| H−L − Rφ (= ln Z − Rφ) | 0.782688220801274636 | 0.924232193218076503 |
| ln|D| − H−L | 4.863106451287429427 | 5.667684104585086927 |
| Rφ + target (≥ 0) | 3.766436335624960449 | 4.368964045584328385 |

---

## 2. Direct-sum product structure and exact additivity

`K18 = block_diag(K15, [[1,2,3]])` exactly. Because `D = K^⊥∩{0,±1}^n` is a Cartesian product for block-diagonal K and `p(d) = u^{wt(d)}/Z` factorises:

1. **D product (verified exactly):** `D18 = D15 × D3` as sets (1689 = 563×3; histograms = additive convolution; negation closure preserved).
2. **Exact additive law (Decimal-80 residuals):**

| quantity | n18 − (n15 + line) | nature |
|---|---:|---|
| Rφ | 2.67e−78 | additive |
| R2 | 1.94e−78 | additive |
| R_J | −1.62e−78 | additive |
| R_full | 4.64e−78 | additive |
| H−L | 2.10e−78 | additive |
| E_a | −1.30e−78 | additive |
| target | −7e−79 | additive |
| Z | −1.5e−78 | **multiplicative** `Z18 = Z15·Z3` |
| C_full | −1.39e−79 | **multiplicative** `Cfull18 = Cfull15·Cfull3` |

So `Rφ(n18) = Rφ(n15) + 0.152490662953650324034…` exactly. Consequence for search: **every n15 Rφ improvement lifts additively to n18** (same ΔRφ; ΔR2, ΔRJ, ΔRfull, Δ(H−L), ΔEa, Δtarget identical; Z and C_full multiplicative). Hitting is additive in the bad-count sense: `(bad15+1)(bad3+1) − 1 = 0`. The line factor is minimax-flat across its three nonzero label positions: R2 = R_J = R_full = 0.08125121108865…, while Rφ = 0.15249066295365… (the gap is the φ-vs-collision relaxation gap).
3. **Interleaving theorem (verified):** for 16 random interleavings of the 15 n15-block coordinates with the 3 line coordinates, and random internal orders of each block, the full n18 trie equals the sum of the two block tries for Rφ, R2, R_J, R_full, H−L; max abs differences 6.2e−15 / 2.4e−15 / 4.2e−15 / 1.7e−16 / 3.1e−15 (float only). The line block contributes its Rφ constant wherever it is interleaved; only order changes inside the n15 block matter.

---

## 3. Invariance / order theory (`02_order_theory.py`, 43/43; `04_order_structure.py`, 7/7)

All statements are exact for row-space/D operations; metric checks are float tolerance 1e−11 (the exact statements are algebraic).

1. **Row GL(r,7) invariance (exact).** 6 random 25-step invertible row-op products U per record: same canonical RREF key/pivots, same hitting (bad 0), same D set and weights, metrics identical (max diff 0.0). Proof: `UK` has same row space, so same K^⊥ and same D.
2. **Column sign flips ε∈{±1}^n (exact).** 6 trials per record: `D(K·diag(ε)) = ε⊙D` as sets, weights preserved, hitting unchanged (each class {±1},{±2},{±3} maps to itself), metrics unchanged (max diff 5.8e−15 n15 / 5.3e−15 n18, float). Exact algebraic symmetry.
3. **Coordinate permutations π (D equivariance + order split, exact).** 8 trials per record: `D(K[:,π]) = D[:,π]` relabel exactly; hitting unchanged; `Z, E_a, target, C_full, R_full, H−L` invariant (max diff 3.6e−15 float); and `Rφ(K[:,π], identity) = Rφ(D, order=π)` (and R2, R_J) to 6.7e−15 / 7.5e−15. So only Rφ, R2, R_J are order-dependent; rank, hitting and |D| are not.
4. **Non-sign column scalings are NOT symmetries (informational).** Random `col_j × λ`, λ∈{2,…,6}: n15 5/6 broke hitting, 5/6 changed D size and Rφ; n18 6/6 broke hitting, D and Rφ. (The one n15 unchanged case is a column whose scaling is gauge, consistent with the sign/zero structure; the point is there is no general non-sign scaling symmetry.)
5. **Fine order structure at identity (`04`).**
   - **Separating prefix length** ℓ*: smallest ℓ with all D rows having distinct length-ℓ prefixes: **ℓ* = 8 (n15)** and **ℓ* = 16 (n18)**. At identity, unique-prefix counts by length are n15 `[3,9,27,81,117,351,545,563,563,…]` and n18 `[3,9,27,81,117,351,545,563,…,563,1689,1689,1689]` (first 8 identical = the n15 prefix tree). For ℓ ≥ ℓ* every conditional is degenerate (C_i = 1, φ = 0, −ln C_i = 0).
   - **Thus only the first 8 positions of the n15 block carry Rφ/R2/R_J cost at identity:** per-level `E[φ(C_i)]` is zero from level 8 on (n15) and from level 16 on (n18; level 15 is the line factor's single nontrivial digit, Eφ = 0.6025277099, C = 0.5878471827). For n15, `E[φ(C_i)]` levels 0–7 = `0.6595684, 0.6330144, 0.6526613, 0.5967539, 0.2040859, 0.6605494, 0.3264166, 0.0333864`; their sum is `3.7664363356 = Rφ + target`.
   - **Trailing-order invariance:** any permutation of the trailing positions ≥ ℓ* (including the whole suffix reversed and 4 random suffix permutations) leaves Rφ, R2, R_J, R_full, H−L exactly unchanged (max diff 0.0) at identity. (n15 trailing positions 8–14; n18 positions 16–17 after separation; the n18 middle positions 8–14 are also Rφ-neutral by product structure.)
   - **Adjacent-swap deltas:** nonzero only for swaps i = 0…6 (i.e. inside the first 8 n15-block coordinates) for **both** records; zero for i ≥ 7 n15 (7 zero swaps) and i ≥ 7 n18 (10 zero swaps). The i = 0…6 deltas are identical between n15 and n18 to 1.3e−15 (product law). All 28 swaps within the n15 first-8 prefix change Rφ; for n18 84/120 swaps within the first 16 positions change Rφ (the remaining ones are product-neutral).
   - **Per-level values (Decimal-80)** are in `outputs/01_verify_records.json` (`trie_decimal_levels`), including the n15 record's EC/Eφ/EL/EH levels and n18's extra line level 15.

6. **Order search around the records (float trie; exhaustive only for single transpositions).** No tested order lowers Rφ below the record (tolerance 1e−12); identity is an all-transposition local minimum for both.

| move set | n15 count | n15 Rφ min / median / max | n15 below | n18 count | n18 Rφ min / median / max | n18 below |
|---|---:|---|---:|---:|---|---:|
| identity order | 1 | 0.6874849560509868 | — | 1 | 0.8399756190046341 | — |
| all adjacent transpositions | 14 | 0.6874849560509868 / 0.6875316152 / 0.7773133770 | 0 | 17 | 0.8399756190046341 / 0.8399756190046341 / 0.9298040399 | 0 |
| all transpositions | 105 | 0.6874849560509868 / 0.7356838070 / 1.0760389182 | 0 | 153 | 0.8399756190046341 / 0.8730886923 / 1.2285295811 | 0 |
| random permutations | 2000 | 0.7156719329 / 1.0234035179 / 1.2503049163 | 0 | 2000 | 0.8876131663 / 1.1763781636 / 1.4051629014 | 0 |
| greedy all-transposition hillclimb from identity | — | steps 0 (local min) | 0 | — | steps 0 (local min) | 0 |
| multi-start hillclimb (10 random starts, all-transposition polish) | — | final min 0.6874849560509868 / max 0.6999217408 | 0 | — | final min 0.8399756190046341 / max 0.8524124037 | 0 |
| SA (8 restarts × 300 random transpositions, T 0.15→0.01) | 2400 | best 0.6874849560509868; restart finals 0.70104…–0.78135… | 0 | 2400 | best 0.8399756190046341; restart finals 0.86008…–0.95782… | 0 |

- **Order is a cheap lever for R2/RJ, not for Rφ here.** Among all single transpositions: n15 R2_min = 0.1769467492 (record 0.4250354481), R_J_min = 0.0982111850 (record 0.3079638416); n18 R2_min = 0.2581979603 (record 0.5062866592), R_J_min = 0.1794623961 (record 0.3892150527). Rφ stays ≥ the record in every case. Random-permutation minima: n15 R2 0.1961678310 / R_J 0.1092704843; n18 R2 0.3231141048 / R_J 0.1689243160.
- **Honest limit:** order searches are exhaustive only over adjacent/all single transpositions (and the all-transposition greedy step). Random permutations, hillclimb restarts and SA are stochastic samples, not a proof over S15/S18. Identity is claimed local for the tested neighborhoods only.

---

## 4. Neighborhood survey and guidance (`03_neighborhood_guidance.py`, 5/5)

Every proposal is canonicalised to RREF, rank-checked, brute-hit-checked, and (if hitting) D via exact MITM + float trie (own library; FastEval caches the 7/9-trit tables and coefficient matrix and reproduces own_lib baseline D/trie to ≤1e−15). Candidates are deduplicated by canonical RREF row-space key. All ranks preserved (rank failures 0). Baseline float values in this script use the unsorted-D summation order (Rφ 0.6874849560509877 / 0.8399756190046341), differing from the sorted own_lib values by ≤9e−16; "below" uses tolerance 1e−12 and the authoritative values are Decimal-80.

| n15 class | proposals | distinct keys | hitting fail | feasible | below record | min Rφ | median Rφ (feasible) | max Rφ | wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| single-entry edits (exhaustive) | 450 | 450 | 251 | 199 | **0** | 0.6874849561 (=record) | 0.748135 | 0.961304 | 4.7 |
| column shears (exhaustive) | 1260 | 426 | 679 | 581 | **0** | 0.6874849561 (=record) | 0.766694 | 1.014089 | 4.1 |
| sparse row add k=2 (sampled 300) | 300 | 296 | 209 | 91 | **0** | 0.6874849561 (=record) | 0.791378 | 0.955563 | 3.4 |
| multi-entry k=2 (sampled 300) | 300 | 298 | 245 | 55 | **0** | 0.7017605643 | 0.862798 | 1.046281 | 2.8 |
| row replacement (sampled 100) | 100 | 100 | 94 | 6 | **0** | 0.7694838782 | 0.893786 | 0.924382 | 0.8 |
| **n15 total** | **2410** | 1570 cache keys | 1478 | **932** | **0** | — | — | — | **15.9** |

| n18 class | proposals | distinct keys | hitting fail | feasible | below record | min Rφ | median Rφ (feasible) | max Rφ | wall s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| single-entry edits (exhaustive) | 648 | 648 | 266 | 382 | **0** | 0.8399756190 (=record) | 0.902060 | 1.120396 | 52.3 |
| column shears (exhaustive) | 1836 | 516 | 709 | 1127 | **0** | 0.8399756190 (=record) | 0.912305 | 1.166580 | 36.5 |
| sparse row add k=2 (sampled 300) | 300 | 297 | 166 | 134 | **0** | 0.8399756190 (=record) | 0.937359 | 1.219471 | 19.1 |
| multi-entry k=2 (sampled 300) | 300 | 299 | 192 | 108 | **0** | 0.8585349202 | 0.996838 | 1.303461 | 17.7 |
| row replacement (sampled 100) | 100 | 100 | 92 | 8 | **0** | 0.9080353353 | 0.972559 | 1.122842 | 4.5 |
| **n18 total** | **3184** | 1860 cache keys | 1425 | **1759** | **0** | — | — | — | **130.0** |

**Findings and guidance.**

- **Both records are strict local minima at identity order for the tested union neighborhood:** 0 of 932 (n15) / 1759 (n18) hitting-feasible neighbors is below the record; the best feasible neighbor in every class equals the record to float precision (the apparent 9e−16 "dip" in n18 single-entry/shear min is the known sorted-vs-unsorted summation noise; below-record count with 1e−12 tolerance is 0). No neighbor has Rφ ≤ 0. Some best single-entry neighbors are exact gauge moves (e.g. n15 `(row0,col0,δ=5)` changes pivot entry 1→6 = column sign flip), which explains their exact equality.
- **Hit rate is the first bottleneck, and it worsens with move size.** n15 single-entry hitting fail 251/450 (56%), shears 679/1260 (54%), sparse k=2 70%, multi k=2 82%, row replacement 94%. n18: 266/648 (41%), 709/1836 (39%), sparse k=2 55%, multi k=2 64%, row replacement 92%. Random larger perturbations almost never hit; structured moves / repair remain necessary.
- **Shear duplicates matter.** 1260 n15 shears collapse to 426 distinct RREF keys (≈3× redundancy; proportional columns in K15), 1836 n18 shears to 516 distinct keys (≈3.6×). Deduplicate by canonical RREF key before exact evaluation; this reduces feasible eval calls and archive bloat. (Unlike the old D539 record, no shear around D563/D1689 improves Rφ, so the 24 improving shears from Phase 67 are not present here.)
- **Single-step greedy is stuck.** Since the union neighborhood above is exactly the tested move set, greedy descent from either record takes 0 steps (record is local for single-entry edits + shears + sampled sparse/multi/row moves). Escaping requires non-local moves: multi-restart SA/evolution with crossover/re-RREF, row replacements, repair on bad-word/line-coverage, or entirely new structured/direct-sum seeds. Per Phase 69 brief, w1/w2 own the deep search.
- **Order search after every accepted code, but expect Rφ flatness and leverage it for R2/RJ only.** At the record order, trailing coordinates ≥ ℓ* are irrelevant to all metrics (Section 3), so order search can be restricted to choosing/ordering the first 8 n15-block coordinates (n18: plus the line block interleaved anywhere, additive constant). Single transpositions can lower R2 by up to 58% (n15 0.425→0.177, n18 0.506→0.258) and R_J by up to 68% (0.308→0.098, 0.389→0.179) with Rφ unchanged or worse; this is useful if a downstream objective values R2/R_J, but it is not a path to Rφ ≤ 0 in these records.
- **Gauge normalisation is free.** Row GL(r,7) and column sign flips leave row space, D, hitting and every metric exactly unchanged; canonicalise RREF and fix the sign gauge. Coordinate permutations only relabel D and change sequential Rφ/R2/R_J; non-sign column scalings are real moves that usually break hitting (5/6 and 6/6 sampled).
- **No overclaim on local minima.** Exhaustiveness holds only for single-entry edits and single-column shears (plus all single transpositions in order space). Sparse/multi/row classes are seeded random samples (rng seeds 6903/6904); global optimality of the records over n15 rank-5 / n18 rank-6 subspaces is open and not claimed.

---

## 5. No-overclaim statement and connection to the corridor

- w3 verified **starting records only**; no new record is claimed. Both Rφ values remain **positive** (n15 0.68748…, n18 0.83997…), far above n9 0.429682791149, and no Rφ ≤ 0 candidate exists in the surveyed neighborhoods or order samples.
- These are finite additive codes. Nothing here proves a global optimum, a uniform/all-n statement, or an improved Θ(C7) bound. The certified corridor remains
  `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`.
- Rφ remains the sole live positive entropy relaxation in the program sense; the two records are finite witnesses, not solutions. **EOH is out of scope.**
- **Note (outside w3's verification scope):** at build time, Phase-69 `c7-e-w2/outputs/best_known.json` listed an n18 candidate Rφ ≈ 0.820148703660029, D 2069; that is a Phase-69 search result and was **not** verified by w3 here. w5/PTC and the parent own any audit of new candidates.
