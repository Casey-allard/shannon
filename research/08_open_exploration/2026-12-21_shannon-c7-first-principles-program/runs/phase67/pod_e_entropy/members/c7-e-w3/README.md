# c7-e-w3 — Phase 67: independent n15/n18 baseline verification, invariance/order theory, neighborhood guidance, bounds, and an exact improving column-shear candidate

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`) |
| Phase / timeline | Phase 67 under timeline `tree-6be26c8968d658d3`; **no shared team task id was assigned** (parent confirmed board full; proceed under timeline only) |
| Status | **`verified_baselines_theory_and_exact_improving_candidate`** — scripts 01–06 all assertions true (31+14+4+16+6+6 = 77 checks). Baselines of the brief verified; a strictly better finite n15/n18 candidate found and exactly verified. |
| Pinned Python | `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |
| Corridor | unchanged; no unconditional Θ(C7); EOH out of scope |

**One-line result.** The brief's n15 record (rank 5, bad 0/16806, D=539, Rφ `.7019461729036831534…`) and n18 record = n15⊕(1,2,3) (rank 6, bad 0/117648, D=1617, Rφ `.8544368358573334774…`) are independently verified exactly. Row-GL and column-sign-flip invariance are exact; coordinate permutations change only order-dependent metrics; D does **not** determine K (span(D) rank 9/10 and 10/12; explicit second n18 code `K15⊕[1,4,5]` has identical D18, metrics and hitting). Order search (14,728 n15 + 687 n18 direct evaluations) finds nothing below baseline; identity is an adjacent-swap local min, while order moves can lower R2/RJ substantially. **The neighborhood survey found that the old baseline is not a local minimum: the single column shear `col0 ← col0 + 5·col7` (mod 7) gives new exact n15 Rφ = `0.6961319706810645627…` and, with the same `⊕(1,2,3)`, new exact n18 Rφ = `0.8486226336347148868…` (Δ = −0.00581420222261859, −0.828% n15 / −0.680% n18), both verified by brute hitting, D by MITM=DP=full-3^15 scan (n15), product theorem (n18), Decimal-80, an external evaluator, and a greedy union-neighborhood check that finds no further strict improvement. All values remain positive; no Rφ≤0, no global/all-n/Θ claim.**

---

## 0. Artifacts and reproduction

Run from this member directory (`runs/phase67/pod_e_entropy/members/c7-e-w3/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baselines.py      # 4.2 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_invariance_order.py      # 40.8 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_neighborhood_guidance.py # 106.6 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_new_record_verify.py     # 10.9 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_bounds_and_stress.py     # 1.6 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_greedy_descent.py        # 9.2 s
```

- `scripts/own_lib.py` — own from-scratch GF(7), hitting, MITM/DP/full-scan D, float+Decimal trie, φ(C). No imports from other members' code (the optional external cross-check in script 04 imports phase-65 w1 `n15eval.py` read-only).
- `outputs/01_baselines.{json,log}` — baseline exact verification (31/31 assertions).
- `outputs/02_invariance_order.{json,log}` — invariance theorems + order analysis/search (14/14).
- `outputs/03_neighborhood.{json,log}`, `03_run_console.log` — neighborhood survey (4/4).
- `outputs/04_new_record.{json,log}` — exact verification of the improving shear candidate + all improving shears (16/16).
- `outputs/05_bounds.{json,log}` — bounds, margins, stress tests and counterexamples (6/6).
- `outputs/06_greedy_descent.{json,log}` — greedy union-neighborhood descent from the new candidate (6/6).
- `outputs/00_summary.json`, `submission.json` — machine-readable digest.
- `scripts/07_build_submission.py` — builds `submission.json` and `outputs/00_summary.json` from the outputs above.

Only files under `members/c7-e-w3/` were written; `-B` produces no bytecode.

---

## 1. Baseline records verified exactly (`01_verify_baselines.py`)

Inputs (brief rows, already RREF):

- **n15 K15**, 5×15, pivots `[0,1,2,4,5]`; hitting bad **0 / 16806**; hit min/max/mean 1 / 9 / 4.285969; codeword d_min = 3.
- **n18 K18 = K15 ⊕ line (1,2,3)**, 6×18, pivots `[0,1,2,4,5,15]`; hitting bad **0 / 117648**; hit min/max/mean 1 / 10 / 5.142901; d_min = 3.
- Projective-line reformulation verified on all 2801 (n15) / 19608 (n18) lines: hitting ⇔ every line meets all three value classes `{±1},{±2},{±3}` ⇔ 0 bad multiples; per-line formula equals brute count exactly.
- D computed by **MITM, syndrome DP and (n15) full 3^15 = 14,348,907 scan**: all three agree; weights and negation closure verified; n15 D=539, n18 D=1617=539·3; D18 set-equals D15 × D3 and weight histogram equals the convolution.
  - D15 histogram `{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}`.
  - D18 histogram `{0:1,3:6,4:2,5:8,6:26,7:20,8:58,9:118,10:110,11:172,12:274,13:224,14:196,15:222,16:136,17:40,18:4}`.
  - D3 = `{(-1,-1,1),(0,0,0),(1,1,-1)}` (weights 3,0,3).
- Double trie and Decimal-80 trie agree within 1.9e−15 on all metrics; φ(C) validated by 60,000 random 7-symbol distributions (0 violations of H ≥ φ), SLSQP at 14 distinct conditional collisions (max −1.1e−16…+1.1e−16), and φ(C) ≥ −ln C, φ(C) ≤ ln 7.

**Exact Decimal-80 values (authoritative):**

| Quantity | n15 record (D=539) | n18 record (D=1617) | line3 factor (D=3) |
|---|---:|---:|---:|
| **Rφ** | **0.7019461729036831534144017160183260284706** | **0.8544368358573334774485218970110491903709** | 0.1524906629536503240341201809927231619002 |
| **R2** | 0.4291714627587317702078624948205228094208 | 0.5104226738473847524469740863859128270190 | 0.0812512110886529822391115915653900175982 |
| **RJ** | 0.3182126942523414642550109031029648668772 | 0.3994639053409944464941224946683548844754 | 0.0812512110886529822391115915653900175982 |
| **Rfull** | −0.1876798872364421623001597023774430215486 | −0.1064286761477891800610481108120530039504 | 0.0812512110886529822391115915653900175982 |
| **H−L** | 1.4701731768522609553315710968569549391674 | 1.7642078122227131463978853162283459270008 | 0.2940346353704521910663142193713909878335 |
| Z | 4.3499883931352418069693735793203320237978 | 5.8369465683527393646256860332998231192782 | 1.3418303776543589043331301540045444013455 |
| Ea | 5.0267079448552887015891138236325499764527 | 5.7909559079664891966566948091597988612773 | 0.7642479631112004950675809855272488848247 |
| target | 2.9600403388104232122892538709110581826631 | 3.4100773858161408240891386290437122378801 | 0.4500370470057176117998847581326540552170 |
| C_full | 0.0625142685450956980468046574962800623917 | 0.0367488366477328724524736961085912580898 | 0.5878471827791361487370037065079574077058 |

- **H−L = ln Z exactly** (Gibbs identity H(p) = ln Z + target): residual ≤ 2e−78 for n15/n18.
- **Decimal additivity n18 = n15 + line**: |Δ| ≤ 1.6e−78 for Rφ, R2, RJ, Rfull, H−L, Ea, target; Z and C_full multiplicative.
- **Recorded comparison:** brief n15 Rφ `.7019461729036891` is 5.9e−15 **above** the exact value (float/trie rounding); n18 exact-Decimal `.8544368358573334774` matches to 4.9e−20; n18 w2/w5 float `.8544368358573498/.8544368358573444` are 1.6e−14/1.1e−14 above the exact value. All other recorded values within ~2e−14; exact Decimal values above are authoritative.

---

## 2. Invariance / order / D theory (`02_invariance_order.py`)

Let p(d)=u^{wt(d)}/Z on D=K^⊥∩{0,±1}^n. All five metrics are functionals of (D,p) and the coordinate order.

1. **Row GL(r,7) invariance — exact.** 8 random 25-step elementary row-op trials per record (row adds/scales/swaps): same RREF key/pivots, same D set and weights, same hitting bad count, max metric difference ≤1e−13 (float only). Proof: K→UK leaves row space, K^⊥ and D; only the generator basis changes.
2. **Column sign flips ε∈{±1}^n — exact.** 8 trials per record: D' = ε⊙D set-exactly, weights preserved, hitting bad unchanged (each class `{±1},{±2},{±3}` maps to itself), all metrics unchanged (float ≤1e−13); Decimal-80 check on a nontrivial sign pattern: max |Δmetric| 6e−79 (n15), 1.6e−78 (n18).
3. **Coordinate permutations π∈S_n — relabel/order split exact.** 20 trials per record: D(K[:,π]) = relabel(D) exactly; order-independent invariants Z, Ea, target, C_full, R_full, H−L invariant to ≤1e−12 (Decimal checks ≤1e−70); `Rφ(K[:,π], identity) = Rφ(D, order=π)` to ≤1e−11 (Decimal ≤1e−70), similarly R2/RJ. Thus R2, Rφ, RJ are the only order-dependent metrics; every coordinate permutation preserves rank, hitting and D-size.
4. **Non-sign column scalings are not symmetries.** Scaling one column by λ∈{2,3,4,5,6} keeps rank (invertible column op) but: n15 75 trials → 60 break hitting, 58 change D size, 60 change Rφ; n18 90 trials → 72 / 64 / 72. Example n15 col0×2: bad=10, D 539→621, Rφ .70195→1.19150. The symmetry group acting on the problem is monomial with signs only.
5. **D does not determine K.** span_F7(D) has rank **9 < 10** (n15) and **10 < 12** (n18). Explicit non-injectivity at n18: `K15 ⊕ [1,4,5]` has a different RREF row space (same pivots `[0,1,2,4,5,15]`) but the **same D18 = D15×D3 (1617 elements)**, the same all metrics, and hits with bad 0/117648. Enumerating all 57 projective lines of F7^3 gives D-size distribution `{3:32, 5:12, 7:4, 9:9}`; exactly two lines share D3: `[1,2,3]` and `[1,4,5]`, both hitting. No claim about whether D determines hitting in general; no uniqueness-from-D claim.
6. **Product / interleaving theorem for K18=K15⊕line.** D18=D15⊗D3 and p=p15⊗p3 imply C_i at each prefix depends only on the same-block prefix, so for **any interleaving** of the 18 coordinates Rφ,R2,RJ,Rfull,H−L = factor sums; hitting is additive (b(K18)=b15·b3−1=0). Direct-vs-factor-sum check over 16 random interleaved permutations: max |Δ| = 7.3e−15. All 6 internal orders of the line block give identical Rφ/R2/RJ (spread 0.0; D3 first-digit collision C=(1+2u^6)/(1+2u^3)^2, remaining digits deterministic). Hence n18 order optimisation reduces to S15 on D15 plus the constant line Rφ `.15249066295365032403`; slicing the n18 record never helps.

---

## 3. Coordinate-order analysis and search

Order evaluation cost: ≈1.75 ms (n15, D=539), ≈4.6 ms (n18, D=1617) per full trie evaluation.

**n15 old record — 14,728 evaluations, none below baseline (tolerance 1e−12):**

| Move set | count | min Rφ | median | max Rφ | below baseline |
|---|---:|---:|---:|---:|---:|
| baseline identity | 1 | 0.7019461729036824 | — | — | — |
| all adjacent transpositions | 14 | 0.7019461729036824 | 0.7019461729036824 | 0.8429696577 | 0 |
| all 105 transpositions | 105 | 0.7019461729036824 | 0.7499010606 | 1.0564559723 | 0 |
| random permutations | 3000 | 0.7361375843 | 0.9696028370 | 1.2560079809 | 0 |
| hill climb (adjacent, all transpositions) from identity | 0 steps | 0.7019461729036824 | — | — | 0 |
| multi-start hill climb (10 starts) | — | 0.7019461729036824 | — | — | 0 |
| SA (10 restarts × 250 steps + polish) | — | 0.7019461729036824 | — | — | 0 |

Identity is an adjacent-swap **and** arbitrary-transposition local minimum; several multi-start descents reach the same baseline float (0.7019461729036829, symmetry-equivalent orders), others stop at .7340/.7452. SA never goes below baseline. **Order moves dramatically lower other metrics without lowering Rφ**: adjacent-swap R2 min `.353454` (baseline .429171), RJ min `.268866` (.318213); arbitrary-transposition R2 min `.281340`, RJ min `.194769`. This is a cheap R2/RJ lever only.

**n18 old record — 687 direct evaluations, none below baseline:** adjacent transpositions min = baseline, median = baseline, max .995460; all 153 transpositions min = baseline, median .875117, max 1.208947; 500 random permutations min .888637, median 1.111016, max 1.391221. Product theorem direct-vs-factor max diff 7.3e−15. No order improvement.

**New shear candidate (n15, D=547) — additional order check:** all 14 adjacent swaps, 105 transpositions, 500 random permutations and greedy adjacent descent: min = baseline .6961319706810638, 0 below; identity is again a local minimum; random min .739159, median 1.004533. Identity is also the local minimum for n18 derived candidate.

---

## 4. Neighborhood survey and anneal guidance (`03`, `04`, `06`)

Every candidate: RREF canonicalisation → rank check → exact hitting check (early-exit scan of all nonzero codewords) → if hitting, exact D (MITM) + trie metrics. All ranks preserved (rank failures 0) for every move class. **No candidate in any class has Rφ ≤ 0.**

**n15 old record (D=539, Rφ .7019461729036824):**

| class | total | hitting fail | feasible | below base | min Rφ | median Rφ | wall s |
|---|---:|---:|---:|---:|---:|---:|---:|
| single-entry edits (exhaustive) | 450 | 251 | 199 | 0 | 0.7019461729 | 0.787412 | 1.8 |
| **column shears (exhaustive)** | **1260** | 572 | 688 | **24** | **0.6961319707** | 0.772461 | 6.4 |
| row sparse add k=2 (sampled) | 300 | 205 | 95 | 0 | 0.7019461729 | 0.823431 | 1.0 |
| row sparse add k=3 | 300 | 239 | 61 | 0 | 0.742808 | 0.908358 | 0.7 |
| row sparse add k=4 | 300 | 257 | 43 | 0 | 0.724706 | 0.952361 | 0.6 |
| multi-entry k=2 | 300 | 249 | 51 | 0 | 0.727458 | 0.858807 | 0.7 |
| multi-entry k=3 | 300 | 275 | 25 | 0 | 0.775425 | 0.981408 | 0.5 |
| multi-entry k=4 | 300 | 281 | 19 | 0 | 0.790937 | 0.968176 | 0.5 |
| row replacement (1 row random) | 300 | 282 | 18 | 0 | 0.797276 | 0.998825 | 0.5 |
| random rank-5 subspace | 200 | 200 | 0 | — | — | — | 0.2 |

Totals n15: 3810 candidates, 1199 exact feasible evaluations.

**n18 old record (D=1617, Rφ .8544368358573302):**

| class | total | hitting fail | feasible | below base | min Rφ | median Rφ | wall s |
|---|---:|---:|---:|---:|---:|---:|---:|
| single-entry edits (exhaustive) | 648 | 266 | 382 | 0 | 0.8544368359 | 0.927146 | 17.3 |
| **column shears (exhaustive)** | **1836** | 602 | 1234 | **24** | **0.8486226336** | 0.917009 | 60.7 |
| row sparse add k=2 (sampled) | 200 | 115 | 85 | 0 | 0.8544368359 | 0.985882 | 3.4 |
| row sparse add k=3 | 200 | 121 | 79 | 0 | 0.866854 | 0.996867 | 3.3 |
| row sparse add k=4 | 200 | 145 | 55 | 0 | 0.880239 | 1.059291 | 2.6 |
| multi-entry k=2 | 200 | 137 | 63 | 0 | 0.866854 | 1.018548 | 2.9 |
| multi-entry k=3 | 200 | 165 | 35 | 0 | 0.866854 | 1.126644 | 1.7 |
| multi-entry k=4 | 200 | 184 | 16 | 0 | 0.984569 | 1.176269 | 0.9 |
| row replacement (1 row random) | 200 | 185 | 15 | 0 | 0.918474 | 1.090665 | 0.9 |
| random rank-6 subspace | 100 | 100 | 0 | — | — | — | 0.1 |

Totals n18: 3884 candidates, 1964 exact feasible evaluations.

**Component: column shears around the old n15 record.** 24 of 688 feasible shears (1260 total) are below baseline; they collapse to **12 distinct row spaces** (317 distinct row spaces among all shears). Dependencies arise from proportional columns (e.g. col13 = 5·col7 in K15, so `col_j += 5 col7` ≡ `col_j += col13`). All 12 improving row spaces and best moves:

| rank | Rφ (float) | R2 | Rfull | D | representative move(s) |
|---:|---:|---:|---:|---:|---|
| 1 | **0.6961319707** | 0.4334166 | −0.2629466 | 547 | `col0 += 5·col7` (≡ `col0 += col13`) |
| 2 | 0.6978121119 | 0.4368647 | −0.2803035 | 555 | `col0 += 2·col7` |
| 3 | 0.6978681003 | 0.4328136 | −0.2657987 | 579 | `col5 += 2·col7` (also col6,col9 variants) |
| 4 | 0.6989893769 | 0.4373145 | −0.2748379 | 555 | `col3 += 2·col7` |
| 5 | 0.6995227727 | 0.4398393 | — | 571 | `col14 += 5·col7` |
| 6 | 0.6997264903 | 0.4366276 | — | 571 | `col5 += 5·col7` (also col6,col9) |
| 7 | 0.7000546593 | 0.4409308 | — | 563 | `col14 += 2·col7` |
| 8 | 0.7005850366 | 0.4405892 | — | 571 | `col3 += 5·col7` |

(12 distinct row spaces; the remaining distinct entries are the column-permutation/duplicated-col equivalents listed in `outputs/04_new_record.json`.) The n18 survey gives the same 24 shears, corresponding to the same first-block move with the line block unchanged: best n18 = best new n15 ⊕ line.

**Greedy descent from the best shear candidate (`06_greedy_descent.py`).** Union neighborhood: exhaustive single-entry edits (450), exhaustive column shears (1260), sampled sparse row additions k=2,3 (240), sampled multi-entry k=2 (150) = 2100 candidates. Round 1: 1270 distinct hitting neighbors, **0 strictly below** current Rφ; best neighbor equals current `0.6961319706810638` (no improvement). So the new candidate is a local minimum for this tested union neighborhood, and identity order is local; further gains need non-local moves/annealing/restarts.

**Guidance for w1/w2/w4.**

- **Prioritise column shears.** They are the only move class that improves the old n15/n18 baseline in this survey; all are rank-invariant and cheap (~5–7 s for all n15 shears; ~60 s n18). Deduplicate candidates by canonical RREF key before exact evaluation (proportional-column duplicates; 317 distinct keys out of 1260 n15 shears).
- **Gauge normalisation is free.** Row GL(r,7) and column sign flips leave the row space/D/metrics exactly unchanged; coordinate permutations only relabel D and change sequential metrics, so canonicalise RREF, fix sign gauge, and treat order permutations separately. Non-sign column scalings change the code and usually break hitting (80–83% in tests) — keep them only as explicit moves.
- **Hitting is the bottleneck.** Single-entry edits fail hitting 56% (n15) / 41% (n18); shears 45% / 33%; larger random perturbations fail more (n15 sparse k=4 86%, multi k=4 94%, row replacement 94%; n18 similar); random rank-r subspaces never hit (0/200, 0/100). Use exact fast hitting test with early exit; consider repair on bad-word count or projective-line coverage. Hitting-preserving structured moves (shears, sparse edits) dominate random moves; median Rφ rises with random perturbation size.
- **Order search after every accepted code, but expect Rφ flatness.** Identity is a local min for old n15, new n15 and n18; order can lower R2/RJ a lot (n15 R2 min .281340 via transposition) without lowering Rφ. Order evaluation is cheap (1.75 ms/4.6 ms) and D need not be rebuilt.
- **Annealing/restart needs non-local structure.** Single greedy step stalls at a local min; the old record's improvement came from one shear, so multi-start SA/evolution over shear+sparse+multi-entry+row-replacement moves, crossover/re-RREF and repair from hitting seeds is the right next search. Archive by canonical RREF key with (D histogram, Rφ); evaluate exact D+trie only for hitting candidates. Known best seeds: old n15/n18 records and the new shear candidates below.

---

## 5. Bounds and stress tests (`05_bounds_and_stress.py`)

**Proven for every distribution p on D (hence every code/order):**

1. `H−L = H(p) − target = ln Z` exactly (Gibbs; verified ≤2e−78 at records).
2. `Rφ ≥ R2`: H(r) ≥ −ln Σr² for all r ⇒ φ(C) ≥ −ln C at every prefix.
3. `R2 ≥ R_J`: Jensen, E[−ln C_i] ≥ −ln E[C_i] at every level.
4. `R2 ≤ H−L` and `Rφ ≤ H−L = ln Z ≤ ln |D|`: collision entropy ≤ Shannon entropy at each prefix; φ(C) ≤ H(actual conditional); Z=Σ_D u^{wt} ≤ |D|.
5. `Rφ ≤ n ln 7 − target` (φ(C) ≤ ln 7).
6. `Rφ, R2, R_J, R_full ≥ −target` (C_i, E[C_i], C_full ∈ (0,1], φ(C)≥−ln C≥0).
7. `R_full ≤ ln |D| − target` (C_full=Σp² ≥ 1/|D| by Cauchy–Schwarz).
8. Therefore the **valid chain** is `H−L=ln Z ≥ Rφ ≥ R2 ≥ R_J`; R_full only satisfies the box/lower bound above and is **not** universally ordered below R2 or R_J.

**Important correction (no overclaim).** The Phase-67 program report's parenthetical chain `R_J ≥ R_full` (and a fortiori `R2 ≥ R_full`) is **not a theorem**. Stress test over 504 random box-dual codes (n=5..10, r=1..3, D built exactly): proven inequalities above have **0 violations**, but `R_J < R_full` in **128/504** codes and `R2 < R_full` in **67/504** codes (example n=5,r=1: R2=1.4321305, RJ=1.3607148, Rfull=1.4257890). For the four records in scope the strict numeric order Rφ>R2>RJ>Rfull happens to hold, and all 500 random n15 record orders tested obey R2≥RJ and RJ≥Rfull — but only `H−L ≥ Rφ ≥ R2 ≥ R_J` is proven/used as a bound.

**Numeric margins and bounds at the records** (from `05_bounds.json`; new candidates in brackets):

| quantity | n15 old | n18 old | n15 new | n18 new |
|---|---:|---:|---:|---:|
| Rφ−R2 | 0.272775 | 0.344014 | 0.262715 | 0.333955 |
| R2−RJ | 0.110959 | 0.110959 | 0.120337 | 0.120337 |
| H−L−Rφ | 0.768227 | 0.909771 | 0.774041 | 0.915585 |
| Rφ+target (≥0) | 3.661987 | 4.264514 | — | — |
| ln Z (=H−L) | 1.470173 | 1.764208 | 1.470173 | 1.764208 |
| ln |D| | 6.289716 | 7.388257 | 6.304449 | 7.403060 |
| upper bound min(ln Z, n ln7−target) | 1.470173 | 1.764208 | 1.470173 | 1.764208 |
| headroom ln Z − Rφ | 0.768227 | 0.909771 | 0.774041 | 0.915585 |

**Observation:** the improving shear leaves Z (hence H−L = ln Z) unchanged to 50 digits (Decimal-80 |ΔZ| = 3e−79) even though |D| changes 539→547 and the D weight histogram changes; all metrics remain governed by the new (D,p). The bounds are far from tight; none is claimed sharp.

---

## 6. New exact finite candidates (`04_new_record_verify.py`, `06_greedy_descent.py`)

**Construction.** Start from old RREF K15 and apply the generator column operation `col0 ← col0 + 5·col7` (mod 7; equivalently `col0 ← col0 + col13` because col13 = 5·col7), then RREF.

**New n15 RREF rows** (rank 5, pivots `[0,1,2,4,5]`, already RREF):
```
[[1,0,0,1,0,0,1,2,0,5,0,6,0,3,4],
 [0,1,0,6,0,0,6,1,0,2,0,3,0,5,3],
 [0,0,1,4,0,0,3,3,2,4,0,2,0,1,2],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```
**New n18** = new n15 rows padded with `0,0,0` plus row `[0^15,1,2,3]`; rank 6, pivots `[0,1,2,4,5,15]`, already RREF.

| Quantity | n15 old | **n15 new** | n18 old | **n18 new** |
|---|---:|---:|---:|---:|
| rank / pivots | 5 `[0,1,2,4,5]` | 5 `[0,1,2,4,5]` | 6 `[0,1,2,4,5,15]` | 6 `[0,1,2,4,5,15]` |
| hitting bad / total | 0/16806 | **0/16806** | 0/117648 | **0/117648** |
| D | 539 | **547** (MITM=DP=full 3^15 scan) | 1617 | **1641**=547·3 (MITM=DP; product Dnew15×D3) |
| **Rφ exact** | 0.7019461729036831534… | **0.6961319706810645627…** | 0.8544368358573334774… | **0.8486226336347148868…** |
| R2 exact | 0.4291714627587317702… | 0.4334166257727094318… | 0.5104226738473847524… | 0.5146678368613624140… |
| RJ exact | 0.3182126942523414643… | 0.3130796530894388969… | 0.3994639053409944465… | 0.3943308641780918791… |
| Rfull exact | −0.1876798872364421623… | −0.2629466397340440907… | −0.1064286761477891801… | −0.1816954286453911085… |
| H−L = ln Z | 1.4701731768522609553… | 1.4701731768522609553… | 1.7642078122227131464… | 1.7642078122227131464… |
| ΔRφ vs old | — | **−0.00581420222261859068** (−0.8283%) | — | **−0.00581420222261859068** (−0.6805%) |

- Exact Decimal values and more digits in `outputs/04_new_record.json` / `06_greedy_descent.json`. D547 histogram: `{0:1,3:2,4:4,5:10,6:14,7:22,8:52,9:68,10:88,11:116,12:86,13:58,14:22,15:4}`; D1641 histogram is its convolution with D3.
- New n18 = new n15 ⊕ line: Decimal additivity residual ≤1.6e−78; its D equals Cartesian product Dnew15 × D3 exactly; hitting bad 0/117648.
- **Independent external cross-check:** phase-65 w1 `n15eval.py` (separate code) on the new n15 rows gives D=547, bad=0, Rφ=0.6961319706810651 (float), R2=0.43341662577271034, RJ=0.31307965308943864, Rfull=−0.26294663973404253 — matches own float within 1.3e−15.
- Decimal-80 vs float differences ≤4.2e−15. Assertions: 01 31/31, 02 14/14, 03 4/4, 04 16/16, 05 6/6, 06 6/6 all true.
- **Trade-off:** new R2 is higher (worse) by +0.004245 at both lengths while Rφ is lower by −0.005814; RJ lower by .005133; Rfull more negative by .075267. All remain positive Rφ/R2/RJ; Rfull is negative (allowed). The target record is Rφ.
- **Local-minimum status:** no strictly improving neighbor found in the union neighborhood (all single-entry edits, all column shears, sampled sparse/multi-entry; 2100 candidates, 1270 distinct hitting neighbors); identity coordinate order local min. **No global/all-n/Θ claim; these are finite verified candidates. Pod-level record adoption/independent w5 audit is for the pod lead.**

---

## 7. No-overclaim / corrections summary

- Baseline records are **verified finite exact values**; they are not global optima for n15/n18. The new shear candidates are finite exact improvements over the brief's recorded baselines, not proven optima.
- Stochastic/neighborhood/order searches are finite and incomplete; absence of a lower candidate is **not** a global lower bound.
- `D` does not determine `K` for these records (explicit n18 counterexample); no uniqueness-from-D claim. Metrics depend on `K` only through `(D, order)`.
- The universal chain `R_J ≥ R_full` (and `R2 ≥ R_full`) is **false**; counterexamples found. Only `H−L=ln Z ≥ Rφ ≥ R2 ≥ R_J` and the other proven bounds in §5 are used.
- Row GL / sign flips / permutations are exact gauge/order symmetries; non-sign column scalings change the code and generally break hitting.
- Product additivity is proven/verified for block-diagonal direct sums with product measure and verified for arbitrary coordinate interleavings; it is not claimed for general non-product codes.
- No Rφ ≤ 0, no negative R2/RJ for these codes, no all-n positivity proof, no unconditional Θ(C7), corridor unchanged, EOH out of scope.

---

## 8. Ledger

| Claim | Status | Evidence |
|---|---|---|
| n15 baseline rank5 piv[0,1,2,4,5], bad0/16806, D539 (MITM=DP=fullscan), exact Decimal metrics | verified | `01_baselines.json`; 31/31 |
| n18 baseline rank6 piv[0,1,2,4,5,15], bad0/117648, D1617=D15×D3, exact Decimal metrics/additivity | verified | `01_baselines.json` |
| Row GL, sign flip, permutation invariance/relabel; non-sign scaling not symmetry; D not determining K | verified/theorem | `02_invariance_order.json`; 14/14 |
| Order search no improvement; R2/RJ can drop via order; n18 interleave/product theorem | verified finite | `02_invariance_order.json` |
| Neighborhood: no Rφ≤0; column shears improve old baseline (24 shears, 12 distinct row spaces), other tested classes do not | verified finite | `03_neighborhood.json`; 4/4 |
| New n15 Rφ .6961319706810645627, n18 .8486226336347148868; rank/hitting/D/metrics exact; external cross-check | verified | `04_new_record.json`; 16/16 |
| Bounds, identities, stress tests, counterexamples to RJ≥Rfull / R2≥Rfull | verified | `05_bounds.json`; 6/6 |
| Greedy union-neighborhood descent stalls at new candidate; identity order local min | verified finite | `06_greedy_descent.json`; 6/6 |
| Any global optimum, all-n positivity, Rφ≤0, Θ(C7)/EOH claim | **not claimed** | — |
