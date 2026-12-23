# Team `Alpha-Schrijver-Global-K-Scaling` — Chunk 14 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/`  
**Primary Deliverables:**
- [`globalk_sym.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/globalk_sym.py) — exact real orthogonal symmetry transform supporting `none`, hyperoctahedral (`B_d`, `D_d`, `S_d` with coordinate reflections), and free-acting linear-subgroup (`T ⋊ H_0`, real-structure Clifford blocks with commuting `Z_2^s` splitting and shifted involutions), plus `CLARABEL` and active-set `LSE L-BFGS-B` solvers and zero-trust primal/dual verifiers
- [`spectraplex_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/spectraplex_admm.py), [`primal_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/primal_admm.py), [`tighten_lse.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/tighten_lse.py) — high-`rho` spectraplex-projected ADMM primal/dual certifiers and warm-started LSE `L-BFGS-B` polisher
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/script.py) — unified runner and verifier (`--verify-only` rebuilds all 27 transforms from scratch, independently re-verifies all 54 raw witness JSONs, and leaves `results.json` SHA-256 unchanged: `d09dacdacaed3d5d8f0eee487068bbfd86e7a902b0034179c6e98df8517a9aba`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_schrijver_globalk/results.json) — strict RFC 8259 JSON (`55/55` JSON files pass strict `parse_constant` rejection of `NaN`/`Infinity`), indexing all 27 cases and 54 raw primal/dual witness files in this directory

**Exact Reference Constants:**  
`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940958` · `ϑ(C_7)^2 = 11.006915698874393` · `ϑ(C_7)^3 = 36.51728326825551` · `ϑ(C_7)^4 = 121.15219320863992` · `ϑ(C_7)^5 = 401.9426585010709`  
`ϑ(C_5) = √5 = 2.23606797749979` · `ϑ(C_5)^3 = 5√5 = 11.180339887498949` · `ϑ(C_5)^4 = 25` · `ϑ(C_5)^5 = 25√5 = 55.90169943749474`

---

## Executive Summary

1. **Exact Symmetry Reduction Unlocked `C_7^5` up to `k = 49` and `|V| = 9,031`:**
   - Every candidate `U_k` was verified to have exact `0` internal edges, exact group closure and adjacency preservation, Frobenius isometry `< 4e-15`, round-trip `< 1e-10`, and exact `J_hat` spectrum `< 8e-12`.
   - `globalk_sym.py` matched unreduced full-matrix `CLARABEL` SDPs on `C_7^3 <(1,2,3)>` (`|V|=154`, diff `3.89e-09`), `C_5^3 <(1,2,1)>` (`3.19e-10`), `C_5^3 {0,2}^3 even` (`5.91e-11`), and `C_5^3 S_3 {000,2-w1}` (`7.50e-11`).
   - Exact real-structure Clifford + `B_5` reductions compressed `C_7^5 {0,3}^5` (`k=32, |V|=9,031, |G|=3,840`) to `max_blk = 90` (`tot_vars = 19,824`) and `C_7^5 <(1,2,3,0,0),(0,0,1,2,3)>` (`k=49, |V|=5,880, |G|=98`) to `max_blk = 120` (`tot_vars = 177,900`).

2. **Decisive Answer on `total_drop` (`ϑ'(H(U_k)) - (ϑ^d - k)`) Scaling:**
   - On **`C_7^d`**, `total_drop` grows steeply (exponentially!) with `d` and `k`:
     - Disjoint-neighborhood `{0,3}^d` (`k = 2^d`, `min_dinf = 3`, `ovlp = 0`, `B_d`): **`-1.3733 → -4.4495 → -12.8539 → -34.8735`** (`per_k: -0.3433 → -0.5562 → -0.8034 → -1.0898`, ratio `3.24× → 2.89× → 2.71×`), **while `sch_gap` remains `0` at every `d = 2..5` (`≤ 0.0056` at `d = 5`)**.
     - `C_7^5` 2D linear code `<(1,2,3,0,0),(0,0,1,2,3)>` (`k = 49`): **`total_drop ∈ [-66.0437, -65.1981]`** (`per_k ≈ -1.33 to -1.35`, `k + ϑ' ∈ [335.90, 336.74]`).
   - **However, `total_drop < 0` alone is NOT a `C_7`-specific obstruction:**
     - `C_5^4 {0,2}^4 even` (`k=8`) gives `total_drop = -9.0000` (`k + ϑ' = 16 < 25`).
     - `C_5^4 <(1,2,1,2)> + {0,22}` (`k=10`) gives `total_drop = -5.0000` (`k + ϑ' = 20 < 25`).
     - `C_5^5 <(1,0,2,1,2),(0,1,1,3,1)>` (`k=25`) gives `total_drop = -5.9017` (`= α(C_5^5) - ϑ(C_5)^5`, `per_k = 2 - √5 = -0.2361`).
     - And for `{0,3}^d` on `C_7^d`, the ratio `(k + ϑ') / ϑ(C_7)^d` **increases** toward `1` (`0.8752 → 0.8782 → 0.8939 → 0.9132`), so its exponential `total_drop ~ 2.71^d` reflects the missing `(6/7)^d` volume fraction (`(6/7)·ϑ(C_7) = 2.8437`) rather than a capacity separation!

3. **Decisive Answer on Schrijver Gap (`sch_gap = ϑ(H) - ϑ'(H)`):**
   - **Largest rigorously certified `sch_gap` observed:** `C_7^5 <(1,2,3,0,0),(0,0,1,2,3)>` (`k = 49`, `|V| = 5,880`):
     - `ϑ ∈ [290.44317, 291.53728]`, `ϑ' ∈ [286.89892, 287.74452]`
     - **`sch_gap ∈ [+2.69864, +4.63837]`** (`per_anchor ≥ +0.05507`, **`0.67%–1.15%` of `ϑ(C_7)^5`**).
   - **All 6 asymmetric/non-product `C_7^3, C_7^4` cases** also show rigorously certified positive `sch_gap` (`LB_theta > UB_thetap`):
     - `C_7^4 S_4 {0000,3-w1}` (`k=5`): `[+0.55112, +0.57924]` (`0.45%` of `ϑ^4`)
     - `C_7^4 <(1,2,3,0)>` (`k=7`): `[+0.60110, +0.66126]` (`0.50%` of `ϑ^4`)
     - `C_7^4 {0,3}^4 even` (`k=8`): `[+0.61267, +0.65503]` (`0.51%` of `ϑ^4`)
     - `C_7^4 <(1,2,3,0)>+(0003)` (`k=14`): `[+0.45718, +0.46071]` (`0.38%` of `ϑ^4`)
     - `C_7^3 S_3 {000,3-w1}` (`k=4`): `[+0.26023, +0.26037]` (`0.71%` of `ϑ^3`)
     - `C_7^3 S_3 {000,3-w1,333}` (`k=5`): `[+0.22439, +0.22531]` (`0.61%` of `ϑ^3`)
     - `C_7^3 <(1,2,1)>` (`k=7`): `[+0.20342, +0.20810]` (`0.56%` of `ϑ^3`)
     - `C_7^3 <(1,2,2)>` (`k=7`): `[+0.15472, +0.15472]` (`0.42%` of `ϑ^3`, exact `CLARABEL`!)
   - **CRITICAL `C_5^4` NEGATIVE CONTROL:**
     - `C_5^4 <(1,2,1,2)>` (`k=5`, extendable to `α(C_5^4) = 25 = ϑ^4`): **`total_drop = 0.00000`, `sch_gap ≤ 0.00016` (`ϑ' = 20.00000`)**.
     - **HOWEVER, `C_5^4 S_4 {0000, 2-w1}` (`k=5`, exact `CLARABEL`):** `ϑ ∈ [18.86236, 18.86241]`, `ϑ' ∈ [18.62993, 18.62993]` ⇒ **`sch_gap ∈ [+0.23243, +0.23248]` (`0.93%` of `ϑ(C_5)^4`!!)**.
     - Thus **`sch_gap(H(U_k)) > 0` alone occurs on `C_5^4` at a LARGER fraction of `ϑ^d` (`0.93%`) than on `C_7^4 S_4` (`0.45%`)** — only when `U_k` is **optimal-extendable** (or when `k + ϑ'(H(U_k))` beats `ϑ^d` across *every* `U_k` via global/branch-and-bound maximization!) can a single-slice Schrijver gap bound `α(C_7^d)`!

4. **Important Diagnostic Catch (Primal LB Certification):**
   - Early unconverged LSE `L-BFGS-B` runs gave an *apparent* `+1.97` gap on `C_7^5 {0,3}^5` (`338.70` vs `336.73`). High-`rho` spectraplex-projected ADMM (`rho = 30,000`) immediately refuted that artifact, pinning **both** `ϑ ∈ [335.05466, 335.07086]` and `ϑ' ∈ [335.06526, 335.06919]` (`sch_gap ≤ 0.00561`)! Every positive `sch_gap` reported above is rigorously certified with `ϑ_LB > ϑ'_UB`.

---

## 1. Goal A — Full `C_7^d` Results (`d = 2, 3, 4, 5`)

| ID | `d` | `k` | `ovlp` | `|V|` | `|G|` | `ϑ [LB, UB]` | `ϑ' [LB, UB]` | `drop_UB` (`ϑ'-(ϑ^d-k)`) | `drop/k` | `sch_gap [LB, UB]` | `sch/k_LB` | `k+ϑ'_UB` |
|---|---:|---:|---:|---:|---:|---|---|---:|---:|---|---:|---:|
| `c7_d2_k4_03sq` | 2 | 4 | 0 | 13 | 8 | `[5.63361, 5.63361]` | `[5.63361, 5.63361]` | `-1.37330` | `-0.34333` | `[0.00000, 0.00000]` | `0.00000` | `9.63361` |
| `c7_d3_k4_3w1` | 3 | 4 | 0 | 235 | 6 | `[30.54586, 30.54594]` | `[30.28556, 30.28564]` | `-2.23165` | `-0.55791` | **`[+0.26023, +0.26037]`** | `+0.06506` | `34.28564` |
| `c7_d3_k5_3w1_333` | 3 | 5 | 0 | 208 | 6 | `[29.00559, 29.00648]` | `[28.78117, 28.78120]` | `-2.73608` | `-0.54722` | **`[+0.22439, +0.22531]`** | `+0.04488` | `33.78120` |
| `c7_d3_k7_123` | 3 | 7 | 0 | 154 | 42 | `[21.00000, 21.00000]` | `[21.00000, 21.00000]` | `-8.51728` | `-1.21675` | `[0.00000, 0.00000]` | `0.00000` | `28.00000` |
| `c7_d3_k7_122` | 3 | 7 | 14 | 168 | 28 | `[25.66667, 25.66667]` | `[25.51195, 25.51195]` | `-4.00534` | `-0.57219` | **`[+0.15472, +0.15472]`** | `+0.02210` | `32.51195` |
| `c7_d3_k7_121` | 3 | 7 | 28 | 182 | 28 | `[27.00858, 27.01325]` | `[26.80515, 26.80515]` | `-2.71213` | `-0.38745` | **`[+0.20342, +0.20810]`** | `+0.02906` | `33.80515` |
| `c7_d3_k7_120`\* | 3 | 7 | 42 | 196 | 28 | `[22.01383, 22.01383]` | `[22.01383, 22.01383]` | `-7.50345` | `-1.07192` | `[0.00000, 0.00000]` | `0.00000` | `29.01383` |
| `c7_d3_k8_03cube` | 3 | 8 | 0 | 127 | 48 | `[24.06775, 24.06775]` | `[24.06775, 24.06775]` | `-4.44954` | `-0.55619` | `[0.00000, 0.00000]` | `0.00000` | `32.06775` |
| `c7_d3_k14_123_c003` | 3 | 14 | 70 | 35 | 1 | `[14.00000, 14.00000]` | `[14.00000, 14.00000]` | `-8.51728` | `-0.60838` | `[0.00000, 0.00000]` | `0.00000` | `28.00000` |
| `c7_d3_k21_123_c021` | 3 | 21 | 266 | 42 | 42 | `[7.00000, 7.00000]` | `[7.00000, 7.00000]` | `-8.51728` | `-0.40558` | `[0.00000, 0.00000]` | `0.00000` | `28.00000` |
| `c7_d4_k5_3w1` | 4 | 5 | 0 | 1,996 | 24 | `[114.47597, 114.50374]` | `[113.92450, 113.92485]` | `-2.22734` | `-0.44547` | **`[+0.55112, +0.57924]`** | `+0.11022` | `118.92485` |
| `c7_d4_k7_1230` | 4 | 7 | 0 | 1,834 | 84 | `[110.34433, 110.40442]` | `[109.74316, 109.74324]` | `-4.40896` | `-0.62985` | **`[+0.60110, +0.66126]`** | `+0.08587` | `116.74324` |
| `c7_d4_k8_03even` | 4 | 8 | 0 | 1,753 | 192 | `[110.96025, 111.00006]` | `[110.34503, 110.34758]` | `-2.80461` | `-0.35058` | **`[+0.61267, +0.65503]`** | `+0.07658` | `118.34758` |
| `c7_d4_k14_1230_c0003` | 4 | 14 | 0 | 1,267 | 84 | `[87.91507, 87.91764]` | `[87.45693, 87.45788]` | `-19.69431` | `-1.40674` | **`[+0.45718, +0.46071]`** | `+0.03266` | `101.45788` |
| `c7_d4_k16_03hyp` | 4 | 16 | 0 | 1,105 | 384 | `[92.29831, 92.29831]` | `[92.29831, 92.29831]` | `-12.85389` | `-0.80337` | `[0.00000, 0.00000]` | `0.00000` | `108.29831` |
| `c7_d4_k21_1230_c00024`\* | 4 | 21 | 378 | 1,078 | 84 | `[69.67029, 69.67157]` | `[69.67094, 69.67157]` | `-30.48062` | `-1.45146` | `[0.00000, 0.00063]` | `0.00000` | `90.67157` |
| `c7_d5_k32_03hyp` | 5 | 32 | 0 | 9,031 | 3,840 | `[335.05466, 335.07086]` | `[335.06526, 335.06919]` | **`-34.87347`** | **`-1.08980`** | `[0.00000, 0.00561]` | `0.00000` | `367.06919` |
| **`c7_d5_k49_12300_00123`** | 5 | **49** | 980 | 5,880 | 98 | `[290.44317, 291.53728]` | `[286.89892, 287.74452]` | **`-65.19814`** | **`-1.33057`** | **`[+2.69864, +4.63837]`** | **`+0.05507`** | `336.74452` |

*\*Exact closed-form identities verified structurally: `c7_d3_k7_120` is `C_7^2 ⊠ P_4` (`2 ϑ(C_7)^2 = 22.01383140`); `c7_d4_k21_1230_c00024` is `(C_7^3 \ N[<(1,2,3)>]) ⊠ C_7` (`21 ϑ(C_7) = 69.67101136`). Also note `C_7^3 <(1,2,3)>` has `k + ϑ' = 28` for `k = 7, 14, 21` (since `C_7^3 / <(1,2,3)>` has `α = 4`).*

---

## 2. Goal B — `C_5^d` Calibration Controls (`d = 3, 4, 5`)

| ID | `d` | `k` | `ovlp` | `|V|` | `|G|` | `ϑ [LB, UB]` | `ϑ' [LB, UB]` | `drop_UB` (`ϑ'-(ϑ^d-k)`) | `drop/k` | `sch_gap [LB, UB]` | `k+ϑ'_UB` |
|---|---:|---:|---:|---:|---:|---|---|---:|---:|---|---:|
| `c5_d3_k4_2w1` | 3 | 4 | 27 | 44 | 6 | `[6.00000, 6.00000]` | `[6.00000, 6.00000]` | `-1.18034` | `-0.29508` | `[0.00000, 0.00000]` | `10.00000` |
| `c5_d3_k4_02even` | 3 | 4 | 15 | 32 | 24 | `[4.00000, 4.00000]` | `[4.00000, 4.00000]` | `-3.18034` | `-0.79508` | `[0.00000, 0.00000]` | `8.00000` |
| `c5_d3_k5_121` | 3 | 5 | 30 | 20 | 20 | `[5.00000, 5.00000]` | `[5.00000, 5.00000]` | `-1.18034` | `-0.23607` | `[0.00000, 0.00000]` | `10.00000` |
| `c5_d3_k5_120`\* | 3 | 5 | 60 | 50 | 40 | `[5.00000, 5.00000]` | `[5.00000, 5.00000]` | `-1.18034` | `-0.23607` | `[0.00000, 0.00000]` | `10.00000` |
| **`c5_d4_k5_2w1`** | 4 | 5 | 108 | 328 | 24 | `[18.86236, 18.86241]` | `[18.62993, 18.62993]` | `-1.37007` | `-0.27401` | **`[+0.23243, +0.23248]`** | `23.62993` |
| **`c5_d4_k5_1212`** | 4 | 5 | 40 | 260 | 80 | `[19.99677, 20.00016]` | `[20.00000, 20.00000]` | **`+0.00000`** | **`+0.00000`** | `[0.00000, 0.00016]` | **`25.00000`** |
| `c5_d4_k8_02even` | 4 | 8 | 151 | 128 | 192 | `[8.00000, 8.00000]` | `[8.00000, 8.00000]` | `-9.00000` | `-1.12500` | `[0.00000, 0.00000]` | `16.00000` |
| `c5_d4_k10_1212_c0022` | 4 | 10 | 255 | 70 | 10 | `[10.00000, 10.00000]` | `[10.00000, 10.00000]` | `-5.00000` | `-0.50000` | `[0.00000, 0.00000]` | `20.00000` |
| `c5_d5_k25_10212_01131` | 5 | 25 | 3,450 | 500 | 50 | `[25.00000, 25.00000]` | `[25.00000, 25.00000]` | `-5.90170` | `-0.23607` | `[0.00000, 0.00000]` | `50.00000` |

*\*Note: `C_5^4 <(1,2,0,0),(0,0,1,2)>` (`k=25`) and `C_5^d {0,2}^d` (`k=2^d`) both have `H = ∅` (exact dominating sets). `c5_d3_k5_120` is `C_5^2 ⊠ P_2` (exact `5`).*

---

## 3. Scaling Comparison Across Families

### 3.1 Disjoint-Neighborhood Hypercube `{0,3}^d` (`k = 2^d`, `ovlp = 0`, `B_d`)

| `d` | `k = 2^d` | `|V| = 7^d - 6^d` | `ϑ = ϑ'` | `total_drop` | `drop(d)/drop(d-1)` | `per_anchor_drop` | `sch_gap` | `(k+ϑ')/ϑ(C_7)^d` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `4` | `13` | `5.63361` | `-1.37330` | — | `-0.34333` | `0.00000` | `0.87523` |
| `3` | `8` | `127` | `24.06775` | `-4.44954` | `3.240×` | `-0.55619` | `0.00000` | `0.87815` |
| `4` | `16` | `1,105` | `92.29831` | `-12.85389` | `2.889×` | `-0.80337` | `0.00000` | `0.89390` |
| `5` | `32` | `9,031` | `335.067 ± 0.002` | `-34.875` | `2.713×` | `-1.08986` | `≤ 0.00561` | `0.91324` |

### 3.2 `S_d` Orbit `{0^d, r-weight-1}` (`k = d + 1`): `C_7` vs `C_5`

| Graph | `d` | `k` | `ovlp` | `total_drop` | `sch_gap [LB, UB]` | `sch_gap / ϑ^d` |
|---|---:|---:|---:|---:|---|---:|
| `C_5^3 S_3` | 3 | 4 | 27 | `-1.18034` | `[0.00000, 0.00000]` | `0.00%` |
| **`C_5^4 S_4`** | **4** | **5** | **108** | **`-1.37007`** | **`[+0.23243, +0.23248]`** | **`0.93%`** |
| `C_7^3 S_3` | 3 | 4 | 0 | `-2.23165` | `[+0.26023, +0.26037]` | `0.71%` |
| `C_7^4 S_4` | 4 | 5 | 0 | `-2.22734` | `[+0.55112, +0.57924]` | `0.45%` |

### 3.3 Non-Trivial Linear Codes (`C_7` vs `C_5`)

- `C_5^4 <(1,2,1,2)>` (`k=5`): `ϑ' = 20.00000`, `total_drop = 0.00000`, `sch_gap ≤ 0.00016` (`5 + 20 = 25 = ϑ(C_5)^4`).
- `C_5^5 <(1,0,2,1,2),(0,1,1,3,1)>` (`k=25`): `ϑ = ϑ' = 25.00000`, `total_drop = -5.90170` (`per_k = -0.23607`), `sch_gap = 0.00000`.
- `C_7^4 <(1,2,3,0)>` (`k=7`, `ovlp=0`): `ϑ' ∈ [109.74316, 109.74324]`, `total_drop = -4.40896`, **`sch_gap ∈ [+0.60110, +0.66126]`** (`0.50%` of `ϑ^4`).
- **`C_7^5 <(1,2,3,0,0),(0,0,1,2,3)>` (`k=49`, `ovlp=980`):** `ϑ' ∈ [286.89892, 287.74452]`, **`total_drop ∈ [-66.04374, -65.19814]`**, **`sch_gap ∈ [+2.69864, +4.63837]`** (`0.67%–1.15%` of `ϑ^5`).

---

## 4. Verification & Reproducibility

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  script.py --verify-only
```
- **Result:** `[VERIFY OK] 27 cases re-verified from scratch; results.json SHA-256 unchanged: d09dacdacaed3d5d8f0eee487068bbfd86e7a902b0034179c6e98df8517a9aba`.
- **RFC 8259 strict JSON check:** `55/55` JSON files pass with zero `NaN`/`Infinity`.
- **Byte-compilation:** `py_compile` passes with `-B -W error` on all `.py` files; zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`/`*.stdout`, zero iCloud `* 2.*` files.
