# Team `Alpha-Schrijver-Scaling-Law` — Chunk 12 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/`  
**Primary Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/script.py) — unified entry point (`--verify-only`) rebuilding every transform from scratch and re-verifying every saved primal `Z_tilde ≽ 0` and dual `(W_e, Y_ne ≥ 0)` witness
- [`sym_lib.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/sym_lib.py) — exact real orthogonal Artin–Wedderburn + `R`-row transforms for `S_5×Z_2` (`|G|=240`), `B_4×Z_2` (`|G|=768`), `S_4×Z_2`, `B_3×Z_2`, `B_2×S_2×Z_2`, `Z_2×S_3×Z_2`, `D_4`, `S_3`, `S_2×Z_2`, `S_2`, `Z_2` (fast algebraic pair canonicalizer for `d=5`)
- [`solvers.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/solvers.py), [`run_goal_a.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/run_goal_a.py), [`run_c5_3step_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/run_c5_3step_admm.py), [`run_d2_d3_exact.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/run_d2_d3_exact.py), [`run_goal_b_d5.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/run_goal_b_d5.py), [`d5_drs_and_warm_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/d5_drs_and_warm_admm.py), [`d5_homotopy_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/d5_homotopy_admm.py)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_schrijver_scaling/results.json) — strict RFC 8259 JSON (`allow_nan=False`) referencing all full-precision IEEE-754 raw witness JSON files in this directory

**Ground Truth Constants:**  
`ϑ(C_7) = 3.317667207394096` · `ϑ(C_7)^4 = 121.15219320529195` · `ϑ(C_7)^4 - 3 = 118.15219320529195` · `ϑ(C_7)^5 = 401.9426585010709` · `ϑ(C_7)^5 - 2 = 399.9426585010709` · `ϑ(C_5)^4 - 3 = 22.00000000000000`

---

## Executive Summary

1. **Goal A — Rigorous Double-Sided Zero-Gap Separation on ALL 4/4 `C_7^4` 3-Step Triples (`k = 3`, `d = 4`):**  
   Every canonical symmetric 3-IS triple `{0, u, v}` in `C_7^4` is rigorously certified strictly below `ϑ(C_7)^4 - 3 = 118.1521932` with strictly positive `sch_gap = ϑ(H) - ϑ'(H) > 0`:
   - Peak fixed-support **`{0,(0,0,0,2),(0,0,0,5)}`** (`= (C_7^3 \ N[0]) ⊠ C_7` exact strong product): `ϑ' ≤ 117.3112018` (**`-0.8409915`** below `ϑ^4 - 3`), `rig_gap ≥ +0.3328406` (`5.03×` the 2-step `0002` drop).
   - Full-support **`{0,(2,2,2,2),(5,5,5,5)}`** (verified isomorphic to `{(2,2,2,2),(4,4,4,4)}` and `{(3,3,3,3),(5,5,5,5)}`): `ϑ' ≤ 118.0758678` (**`-0.0763254`** below `ϑ^4 - 3`), `rig_gap ≥ +0.0176189` (**`10.95×`** amplification over 2-step `(2,2,2,2)` `-0.0069736`, **`6.75×`** over `(3,3,3,3)` `-0.0113114`!).
   - **Sharp Calibration Finding (`C_5^4` 3-step controls):** Unlike `C_5^4` 2-step (which collapsed to exact `ϑ = ϑ' = 23.000000`, `sch_gap = 0`), **all 3/3 valid symmetric `C_5^4` 3-step triples exhibit nonzero Schrijver gaps** (`rig_gap ∈ [0.0236, 0.1183]`, `drop ∈ [-0.2599, -0.1597]` below `22.0`). In particular, `{0,(2,2,2,2),(0,2,2,2)}` hits exact `ϑ = 24 - √5 = 21.7639320` with `ϑ' ≤ 21.7401183`. Thus a nonzero `k = 3, d = 4` gap alone does not distinguish `C_7` from `C_5`; **2-step scaling across `d = 2..5` is the decisive discriminator.**

2. **Exact Strong-Product & Subgraph Theorems:**
   - **Exact `k = 3` Strong-Product Theorem (`{0, (0^{d-1},2), (0^{d-1},5)}`):** Because `N_1[0] ∪ N_1[2] ∪ N_1[5] = V(C_7)`,
     $$C_7^d \setminus \big(N[0] \cup N[(0^{d-1},2)] \cup N[(0^{d-1},5)]\big) = \big(C_7^{d-1} \setminus N_{d-1}[0]\big) \boxtimes C_7.$$
     Since `ϑ` is strictly multiplicative under `⊠` and `ϑ(C_7^4 \ N[0]) = 120.15221966` (Chunk 10), this gives an **exact `d = 5` proof**: `ϑ(H) = 120.15221966 · ϑ(C_7) = 398.6250791 = (ϑ^5 - 3) - 0.3175794`. As `d → ∞`, whenever `ϑ(C_7^{d-1} \ N[0]) → ϑ^{d-1} - 1`, it retains a **permanent deficit `3 - ϑ(C_7) = -0.3176672`** (exact analogue of `C_5^d` 2-step `{0,(0^{d-1},2)}`, whose permanent deficit is `2 - √5 = -0.2360680`).
   - **Exact `k = 2` Subgraph Decomposition (`{0, (0^{d-1},3)}`):** Because `N_1[0] ∪ N_1[3] = C_7 \ {5}`,
     $$H_{(0^{d-1},3)} = \big((C_7^{d-1} \setminus N_{d-1}[0]) \boxtimes C_7\big) \;\cup\; \big(N_{d-1}[0] \times \{5\}\big), \qquad |B| = 3^{d-1}.$$
     The optimal corner trace fraction decays monotonically relative to uniform density across `d = 3 → 4 → 5`: **`2.234× → 2.008× → 1.710×`** (`tr(X_B) = 0.069585 → 0.024212 → 0.008485`).

3. **Goal B — Exact `C_7^5` (`|V| = 16,321–16,402`) Symmetry Reduction, `ρ`-Homotopy ADMM & `d = 2..5` Scaling:**
   - Built and verified all **4/4** exact `C_7^5 \ (N[0] ∪ N[u])` Artin–Wedderburn + `R`-row transforms (`inv_err ≤ 4.1e-14`, `iso_err ≤ 2.2e-15`, `diff == 0`): `B_4×Z_2` (`|G|=768`, `max_blk=234`, `orbs=237k–240k`) and `S_5×Z_2` (`|G|=240`, `max_blk=480`, `orbs=668k`).
   - Discovered and verified a **`UB`-triggered `ρ`-homotopy** (`rho_0 = |V|` until `UB < 1.5·ref`, keeping `‖j_hat/ρ‖ = 1`), accelerating `ADMM` burn-in **`8–10×`** (`C_7^3` `u=(0,0,3)` hits `34.15` in `30` iters vs `200+`; `C_7^5` plunges `15,894 → 414.46` in `700` iters).
   - **Verified `C_7^5` bounds (NOT yet separated from `399.9426585` within `600–700` iters):** `DRS` (`600` iters at `t* = 399.9426585`) yields `LB = 397.850–399.005` (`0` violations) with the exact same ranking as `d = 4` (`33333 > 22222 > 00002 > 00003`), and `ρ`-homotopy `ADMM` (`700` iters) reaches rigorous `UB = 414.464` (`00003 theta`) and `421.179–422.110` (`theta'`).

---

## 1. Goal A — 3-Step `C_7^4` and `C_5^4` Results (`k = 3`, `d = 4`)

Every bound below is independently re-verified from saved raw primal `Z_tilde ≽ 0` and dual `(W_e, Y_ne ≥ 0)` witness arrays by `script.py --verify-only` (`tr = 1.0`, `e_res = 0.0`, `min_ne ≥ 0.0`, `min_eig ≥ 0.0`).

### 1.1 `C_7^4` 3-Step (`ϑ(C_7)^4 - 3 = 118.1521932`)

| Triple `{0, u, v}` | Group (`|G|`) | `|V|` | `r+/r-` | `max_blk` | `ϑ(H)` `[LB, UB]` | `ϑ'(H)` `[LB, UB]` | `rig_gap ≥` | `ϑ'_UB - (ϑ^4-3) ≤` | `all_tri0` |
|---|---|---:|---|---:|---|---|---:|---:|---:|
| **`(0,0,0,2),(0,0,0,5)`** | `B_3×Z_2` (96) | 2,212 | 64/48 | 108 | `[117.6440423, 117.6964594]` | `[117.2546179, 117.3112018]` | **`+0.3328406`** | **`-0.8409915`** | `99.60%` |
| **`(0,0,2,2),(0,0,5,5)`** | `B_2×S_2×Z_2` (32) | 2,176 | 133/126 | 174 | `[117.7441520, 117.9658122]` | `[117.6231629, 117.7091380]` | **`+0.0350140`** | **`-0.4430552`** | `95.71%` |
| **`(0,2,2,2),(0,5,5,5)`** | `Z_2×S_3×Z_2` (24) | 2,164 | 146/144 | 200 | `[118.1132089, 118.2353074]` | `[117.9377821, 117.9843186]` | **`+0.1288903`** | **`-0.1678746`** | `95.81%` |
| **`(2,2,2,2),(5,5,5,5)`** | `S_4×Z_2` (48) | 2,160 | 87/87 | 169 | `[118.0934866, 118.2955995]` | `[118.0170714, 118.0758678]` | **`+0.0176189`** | **`-0.0763254`** | `96.20%` |

- Note: `0002_0005` exact strong-product `ϑ((C_7^3\N[0])⊠C_7) = 35.47345375 · ϑ(C_7) = 117.6891142` (matches `[117.644, 117.696]`!), and product lower bound `ϑ'(C_7^3\N[0]) · ϑ(C_7) = 117.2728277` (matches `[117.255, 117.311]`!).
- Isomorphism verified: `canon((2,2,2,2),(5,5,5,5)) == canon((2,2,2,2),(4,4,4,4)) == canon((3,3,3,3),(5,5,5,5))`.
- Dual geometry: `quint0 = 100.00%` on all 4/4 (since `i3 = 0`), and **`all_tri0 = 95.71%–99.60%`** (`|N[a]∩N[w]∩N[z]| = 0` for every `a ∈ {0, u, v}`).
- **`k=3 / k=2` drop amplification at `d = 4` (`theta'` UB vs Chunk 11):**
  - `0002_0005 / 0002`: `0.8409915 / 0.1670478 =` **`5.034×`**
  - `0022_0055 / 0022`: `0.4430552 / 0.1146499 =` **`3.864×`**
  - `2222_5555 / 2222`: `0.0763254 / 0.0069736 =` **`10.945×`**
  - `2222_5555 / 3333`: `0.0763254 / 0.0113114 =` **`6.748×`**

### 1.2 `C_5^4` 3-Step Calibration Controls (`ϑ(C_5)^4 - 3 = 22.0000000`)

| Triple `{0, u, v}` | Group (`|G|`) | `|V|` | `ϑ(H)` `[LB, UB]` | `ϑ'(H)` `[LB, UB]` | `rig_gap ≥` | `ϑ'_UB - 22 ≤` |
|---|---|---:|---|---|---:|---:|
| `(2,2,0,0),(0,0,2,2)` | `D_4` (8) | 400 | `[21.9308124, 21.9595693]` | `[21.7700309, 21.8125482]` | **`+0.1182642`** | **`-0.1874518`** |
| `(2,2,2,2),(0,2,2,2)` | `S_3` (6) | 412 | `[21.7636970, 21.7639320]` | `[21.7334510, 21.7401183]` | **`+0.0235787`** | **`-0.2598817`** |
| `(2,2,2,0),(0,2,2,2)` | `S_2×Z_2` (4) | 396 | `[21.9303782, 21.9546651]` | `[21.7924329, 21.8403311]` | **`+0.0900471`** | **`-0.1596689`** |

*(Exact match: `C_5^4 {0,(2,2,2,2),(0,2,2,2)}` has `ϑ = 24 - √5 = 21.76393202`, because `N[(0,2,2,2)] ∪ N[(2,2,2,2)] = V(C_5) × N_3[(2,2,2)]`.)*

---

## 2. Goal B — 2-Step Scaling Law (`d = 2, 3, 4, 5`) and `C_7^5` Decomposition

### 2.1 Exact `C_7^5` (`|V| = 16,321–16,402`) Symmetry Blocks & Verified Bounds

| `u` (`C_7^5`) | Group (`|G|`) | `|V|` | `|E|` | `r+/r-` | `orbs (tot_vars)` | `max_blk` | `inv_err` | `iso_err` | `DRS LB` (`it=600`, `dist`) | `ADMM UB` (`it=700`) |
|---|---|---:|---:|---|---:|---:|---:|---:|---|---:|
| `(0,0,0,0,3)` `theta` | `B_4×Z_2` (768) | 16,321 | 1,935,000 | 125/124 | 237,255 | 234 | `4.1e-14` | `1.1e-16` | **`398.2488513`** (`6.02e-6`, `negM=0.358`) | **`414.4640798`** |
| `(0,0,0,0,3)` `theta'` | `B_4×Z_2` (768) | 16,321 | 1,935,000 | 125/124 | 237,255 | 234 | `4.1e-14` | `1.1e-16` | **`397.8495645`** (`6.16e-6`, `0` viol) | **`422.0968266`** |
| `(0,0,0,0,2)` `theta'` | `B_4×Z_2` (768) | 16,402 | 1,951,041 | 125/125 | 240,094 | 234 | `3.9e-14` | `1.1e-15` | **`398.7666545`** (`5.40e-6`, `0` viol) | **`421.1789000`** |
| `(3,3,3,3,3)` `theta'` | `S_5×Z_2` (240) | 16,321 | 1,932,600 | 215/214 | 667,512 | 480 | `1.3e-14` | `2.2e-15` | **`399.0053149`** (`5.06e-6`, `0` viol) | **`421.8405330`** |
| `(2,2,2,2,2)` `theta'` | `S_5×Z_2` (240) | 16,322 | 1,933,021 | 215/215 | 667,718 | 480 | `1.8e-14` | `1.5e-15` | **`398.9095978`** (`5.00e-6`, `0` viol) | **`422.1096490`** |

*(Exact dimension identity `n_diag + n_E + n_NE == tot_vars` holds with `diff == 0` on every `d = 5` build. Note: `rho`-homotopy ADMM on `C_7^5` was run to `700` iters and is still descending monotonically at `~1.5–2.0` per `25` iters; continuing solo at `~0.9s/iter` on `00003` is the direct path to push `UB` across `399.9426585`.)*

### 2.2 Scaling Law of `drop(d) = ϑ'(H_u) - (ϑ(C_7)^d - 2)` Across `d = 2, 3, 4`

*(Self-verified `d = 2` exact `CLARABEL` and `d = 3` `ADMM` baselines in `gb_d2_d3_baselines.json`; `d = 4` read-only from Chunk 11 `results.json`.)*

| `u` Family | `d = 2` | `d = 3` | `d = 4` (Chunk 11) | `d=3 / d=2` | `d=4 / d=3` | Reference |
|---|---:|---:|---:|---:|---:|---|
| **`(0^{d-1}, 3)`** `ϑ'` | `-0.947592` | `-0.964941` | `-0.498660` | `1.018×` | **`0.517×`** | near `3/7 = 0.429` |
| **`(0^{d-1}, 3)`** `ϑ` | `-0.946420` | `-0.732017` | `-0.292954` | `0.773×` | **`0.400×`** | ≈ **`3/7 = 0.429`** |
| **`(0^{d-1}, 2)`** `ϑ'` | `-0.690262` | `-0.573391` | `-0.167048` | `0.831×` | **`0.291×`** | faster than `3/7` |
| **`(3^d)`** `ϑ'` | `-1.006916` | `-0.569534` | `-0.011311` | `0.566×` | **`0.0199×`** | rapid exponential decay |
| **`(2^d)`** `ϑ'` | `-1.006916` | `-0.572500` | `-0.006974` | `0.569×` | **`0.0122×`** | rapid exponential decay |

*(Independent verification caught that Chunk 11's `c5_4_and_c7_3_clarabel.json` stopped early on `C_7^3` `u=(2,2,2)` at `33.975`; our `gb_d2_d3_baselines.json` matches Chunk 10's exact `33.944782` to 6 decimal places: `33.944783`.)*

### 2.3 Corner Trace Scaling for `u = (0^{d-1}, 3)`

For `H_{(0^{d-1}, 3)} = ((C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7) ∪ (N_{d-1}[0] × {5})`, with corner `B = N_{d-1}[0] × {5}`:
- `d = 3`: `|B| = 9`, `|B|/|V| = 0.031142`, `tr(X_B) = 0.069585` (`2.234×` uniform)
- `d = 4`: `|B| = 27`, `|B|/|V| = 0.012059`, `tr(X_B) = 0.024212` (`2.008×` uniform)
- `d = 5`: `|B| = 81`, `|B|/|V| = 0.004963`, `tr(X_B) = 0.008485` (`1.710×` uniform)

And `corner_lift = ϑ(H) - ϑ(S_1 ⊠ C_7)` for `ϑ` dropped from `+1.4457` (`d=3`) to `+1.1701` (`d=4`), already **below** the `d → ∞` threshold `ϑ(C_7) - 2 = 1.3177`!

---

## Key Next Step

Continue solo `ρ`-homotopy `ADMM` (`~0.9s/iter`) on `C_7^5` `u = (0,0,0,0,3)` (and `S_5×Z_2` `(3,3,3,3,3)`) from the saved `it=700` checkpoints (`UB = 414.464` for `theta`, `422.097` for `theta'`), and simultaneously test **`DRS` at `t* = 399.9426585`** past `it=600` on `00003` to determine definitively whether `ϑ'(C_7^5 \ (N[0] ∪ N[(0,0,0,0,3)]))` breaks below `399.9426585` (confirming the `~3/7` fixed-support scaling law) or collapses like `C_5^4` 2-step.
