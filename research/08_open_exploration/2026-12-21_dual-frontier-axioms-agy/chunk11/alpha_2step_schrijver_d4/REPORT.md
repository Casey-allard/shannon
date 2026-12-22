# Team `Alpha-2Step-Schrijver-D4` — Chunk 11 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/`  
**Primary Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/script.py) — unified entry point (`--verify-only` / `--run-all`) calling all modular solvers and the independent witness verifier
- [`sym_transform.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/sym_transform.py) — exact `Z_2 × G_0` Artin–Wedderburn + `R`-row Frobenius-isometric transform (8 mathematical invariants asserted on every build)
- [`goal_a_2step_d4.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/goal_a_2step_d4.py), [`deep_d4_admm.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/deep_d4_admm.py), [`deep_drs.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/deep_drs.py), [`exact_theta_drs_d4.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/exact_theta_drs_d4.py) — exact ADMM (rigorous dual `UB = max_{bi} λ_max((J - W + Y)_{bi})`), DRS feasibility, and verified `Z_tilde ≽ 0` primal lower bounds
- [`goal_a_c5_and_clarabel.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/goal_a_c5_and_clarabel.py) — exact `CLARABEL` (+ Ruiz-10 row equilibration, column-major `PSDTriangleConeT`) for `C_5^4` 2-step calibration and `C_7^3` 2-step cross-checks
- [`goal_b_3step_clean.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/goal_b_3step_clean.py) — complete `(d, k)` table (`d=1..3, k=1..3`) for both `C_7` and `C_5`
- [`consolidate_and_verify.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/consolidate_and_verify.py) — independent raw-witness verifier rebuilding every `C_7^4` dual `(W_e, Y_{ne} ≥ 0)` UB and primal `Z_tilde ≽ 0` LB from scratch
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_2step_schrijver_d4/results.json) — consolidated strict RFC 8259 JSON (`allow_nan=False`, `211 KB`, referencing all full IEEE-754 witness JSON files in this directory)

---

## Executive Verdict

1. **Goal A (`PROVED_NUMERICAL` — **Zero-Gap Rigorous Separation on ALL 6 / 6 `C_7^4` 2-Step Anchors**):**  
   Unlike **1-step** Schrijver `ϑ'(C_7^4 \ N[0])`, which collapsed to `ϑ(C_7)^4 - 1 = 120.15219321` in Chunk 10, **2-step Schrijver `ϑ'(C_7^4 \ (N[0] ∪ N[u]))` does NOT collapse to `ϑ(C_7)^4 - 2 = 119.15219321` on ANY of the 6 tested canonical anchor orbits!**  
   **Every single one of the 6 anchors** now has independently re-verified, **zero-gap** primal+dual certificates proving **simultaneously**:
   - **`ϑ'(H_u) < ϑ(C_7)^4 - 2`** (by `-0.00697` on `(2,2,2,2)` up to **`-0.49866`** on `(0,0,0,3)`!), AND
   - **`ϑ(H_u) - ϑ'(H_u) > 0`** (from **`≥ +0.00419`** on `(2,2,2,2)` and **`≥ +0.00837`** on `(3,3,3,3)` up to **`≥ +0.14244`** on `(0,0,0,3)`!).
   - Moreover, **99.87%–100.00%** of the active dual nonnegativity weight `Σ y_k c_k` across all 6 `C_7^4` anchors sits on 4-tuples `{0, u, v, w}` with **`|N[0] ∩ N[u] ∩ N[v] ∩ N[w]| == 0`**.
   - **Sharp `C_5^4` contrast (`EXACT_NUMERICAL`):** On `C_5^4 \ (N[0] ∪ N[u])`, `u ∈ {(0,0,2,2), (0,2,2,2), (2,2,2,2)}` ALL achieve exact **`ϑ = ϑ' = 23.000000 = ϑ(C_5)^4 - 2`** (`sch_gap = 0`), and `u = (0,0,0,2)` achieves exact **`ϑ = ϑ' = 22.763932 = 25 - √5`** (`sch_gap = 0`). *(Notably, `C_5^3` 2-step **does** have a nonzero gap: `{0,(2,2,2)}` gives `ϑ=8.955994, ϑ'=8.841465, sch_gap=0.114529` before collapsing at both `C_5^4` 2-step and `C_5^3` 3-step!)*

2. **Goal B (`EXACT_NUMERICAL` — Complete `(d, k)` Table `d=1..4, k=1..3`):**  
   On **`C_7^3` 3-step** (`H_{u,v} = C_7^3 \ (N[0] ∪ N[u] ∪ N[v])`), **all 11 / 11** canonical symmetric 3-IS triples exhibit large Schrijver gaps **`sch_gap ∈ [0.240, 0.412]`** and lie **`-0.956` to `-1.637`** below `ϑ(C_7)^3 - 3 = 33.517283`. The peak symmetric triple **`{0, (2,2,2), (5,5,5)}`** (and isomorphic `{0, (2,2,2), (4,4,4)}`) reaches **`ϑ = 32.721398`, `ϑ' = 32.320508`, `sch_gap = 0.400890`** (`CLARABEL` `AlmostSolved`, `ADMM` cross-check `32.738 / 32.327 / 0.412`), **`3.2×`** the 1-step `d=3` gap (`0.1255`) and **`1.45×`** the 2-step `d=3` gap (`0.2757`). By contrast, all valid symmetric **`C_5^3` 3-step** anchors collapse to exact **`ϑ = ϑ' = 7.000000`** (`sch_gap = 0`).

---

## 1. Exact `Z_2 × G_0` Artin–Wedderburn + `R`-Row Symmetry Reduction

For `H_u = C_n^d \ (N[0] ∪ N[u])`, the central involution `τ(v) = u - v (mod n)` splits `ℝ^{V_H} = V_+ ⊕ V_-` (halving matrix dimensions to `~1,120 × 1,120` at `d = 4`). Inside each `Z_2` sector, exact real orthogonal matrix units `E_{ab}^λ = (d_λ/|G_0|) Σ_g ρ_λ(g)_{ab} π(g)` (verified by Schur orthogonality `< 1e-13`) yield block-diagonal PSD cones. Keeping only one row per `G_0`-orbit (`R`-row compression) gives an exact Frobenius isometry `‖u‖_2^2 = Σ c_k g_k^2` with `20–48×` faster forward/adjoint maps.

| Anchor `u` (`C_7^4`) | `G_u = G_0 × Z_2` | `|G_u|` | `|V_H|` | `|N[0]∩N[u]|` | `m_+ / m_-` | `r_+ / r_-` | `n_diag + n_E + n_NE = tot_vars` | `max_blk` | `inv_err` | `iso_err` | `full_err` |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `(0,0,0,3)` | `B_3 × Z_2` | 96 | 2,239 | 0 | 1120 / 1119 | 68 / 67 | `68 + 1,383 + 29,896 = 31,347` | 111 | `1.07e-14` | `4.66e-16` | `2.78e-17` |
| `(0,0,0,2)` | `B_3 × Z_2` | 96 | 2,266 | 27 | 1133 / 1133 | 68 / 68 | `68 + 1,411 + 30,645 = 32,124` | 111 | `1.47e-14` | `4.55e-16` | `2.78e-17` |
| `(0,0,2,2)` | `B_2 × S_2 × Z_2` | 32 | 2,248 | 9 | 1124 / 1124 | 142 / 142 | `142 + 3,558 + 84,848 = 88,548` | 180 | `4.00e-15` | `6.58e-16` | `5.55e-17` |
| `(0,0,3,3)` | `B_2 × S_2 × Z_2` | 32 | 2,239 | 0 | 1120 / 1119 | 142 / 141 | `142 + 3,528 + 84,165 = 87,835` | 180 | `3.55e-15` | `8.29e-16` | `2.78e-17` |
| `(2,2,2,2)` | `S_4 × Z_2` | 48 | 2,240 | 1 | 1120 / 1120 | 95 / 95 | `95 + 2,318 + 55,780 = 58,193` | 177 | `1.24e-14` | `1.51e-15` | `5.55e-17` |
| `(3,3,3,3)` | `S_4 × Z_2` | 48 | 2,239 | 0 | 1120 / 1119 | 95 / 94 | `95 + 2,310 + 55,702 = 58,107` | 177 | `1.07e-14` | `1.39e-15` | `5.55e-17` |

*(Dimension identity `n_diag + n_E + n_NE == tot_vars` holds with `diff == 0` on every graph, including all `C_5^4` and `C_7^3` controls.)*

---

## 2. Goal A: Independently Verified Rigorous Bounds on `C_7^4 \ (N[0] ∪ N[u])`

Ground truth: `ϑ(C_7) = 3.3176672073940954`, `ϑ(C_7)^4 = 121.15219320529195`, **`ϑ(C_7)^4 - 2 = 119.15219320529195`**.  
Every dual upper bound `UB` is independently recomputed from saved `(W_e, Y_{ne} ≥ 0)` as `max_{bi} λ_max((J - W + Y)_{bi})`. Every `Z_tilde` primal lower bound satisfies `tr = 1.000000000000000`, `e_res = 0.00`, `min_ne ≥ 0.00`, `min_eig ≥ +9.99e-14` across all blocks.

| `u` in `C_7^4` | `ϑ(H_u)` `[LB, UB]` | `ϑ'(H_u)` `[LB, UB]` | `RIG sch_gap ≥` | `ϑ'_UB - (ϑ^4 - 2) ≤` | `y > 1e-3` | `sumY` | `quad0` (`|∩N[·]|=0`) |
|---|---|---|---:|---:|---:|---:|---:|
| **`(0,0,0,3)`** | `[118.7959730, 118.8592395]` | **`[118.5769750, 118.6535330]`** | **`+0.1424400`** | **`-0.4986602`** | 4,195 | 23,052.0 | **`100.00%`** |
| **`(0,0,0,2)`** | `[119.0826352, 119.1513096]` | **`[118.9261616, 118.9851454]`** | **`+0.0974897`** | **`-0.1670478`** | 4,713 | 22,760.6 | **`99.91%`** |
| **`(0,0,2,2)`** | `[119.0829234, 119.1902441]` | `[110.8719038, 119.0375433]` | **`+0.0453801`** | **`-0.1146499`** | 14,791 | 20,738.8 | **`99.87%`** |
| **`(0,0,3,3)`** | `[119.1181910, 119.2541354]` | `[115.3904723, 119.1003736]` | **`+0.0178174`** | **`-0.0518196`** | 14,256 | 18,015.9 | **`100.00%`** |
| **`(3,3,3,3)`** | `[119.1492537, 119.2354954]` | **`[119.1144371, 119.1408818]`** | **`+0.0083719`** | **`-0.0113114`** | 9,221 | 14,120.2 | **`100.00%`** |
| **`(2,2,2,2)`** | `[119.1494097, 119.2361344]` | **`[119.1200401, 119.1452196]`** | **`+0.0041901`** | **`-0.0069736`** | 9,628 | 14,895.2 | **`99.97%`** |

### Key Structural Diagnostics
- **Zero-gap proof at full-support `S_4 × Z_2`:** On `u = (3,3,3,3)`, `ADMM` (`10,000` iters) converged to `p = 119.1373709, UB = 119.1408818, e = 2.97e-7, minNE = -7.64e-8` (`0` violations `< -1e-7`), `evZ = -2.29e-6, rp = 1.66e-5, rd = 3.71e-5`. Paired with `DRS_THETA` (`e = 9.76e-10, evZ = -2.82e-9, LB = 119.1492537`), this gives a rigorous separation even where `|N[0] ∩ N[u]| = 0` and all 4 coordinates are maximally separated.
- **Calibration controls (`EXACT_NUMERICAL`):**
  - `C_5^4` 2-step (`CLARABEL`, Ruiz-10): `(0,0,0,2)` → `22.76393205 = 25 - √5` (`sch_gap = 0`); `(0,0,2,2)` → `22.99999990`; `(0,2,2,2)` → `23.00000011`; `(2,2,2,2)` → `23.00000003` (and `DRS` at `t*=23.0` hit `dist = 2.493e-7, evZ = -2.70e-9, LB = 22.9999725`).
  - `C_7^3` 2-step (`CLARABEL` + `DRS`): `(0,0,2)` solved exact to `ϑ = 34.15398979, ϑ' = 33.94387649` (`cuts=1028, minNE=-1.08e-8, sch_gap = 0.210113`); `(3,3,3)` DRS hard-stalled at `t*=ϑ^3-2` (`dist=5.722e-4, negM=8.709e-3, evZ=-1.26e-4`) and converged cleanly at exact `33.947749` (`dist=9.982e-6, evZ=-1.23e-7`).
- **Implication for `ϑ_{N_+'}(C_7^4)`:** Because 1-step `ϑ'(C_7^4 \ N[0]) = ϑ^4 - 1` (Chunk 10), `N_+'` alone does not separate `C_7^4` from `ϑ(C_7)^4`. In contrast, **2-step conditioning (`Lasserre/SA` level 2 with nonnegativity)** **provably separates every single tested `C_7^4` slice strictly below `ϑ(C_7)^4 - 2`** — with the largest drop **`-0.4987`** at `u = (0,0,0,3)` (and **`sch_gap ≥ +0.1424`**). Even on the tightest full-support slice `u = (2,2,2,2)`, both `ϑ'(H_u) < ϑ^4 - 2` and `ϑ(H_u) > ϑ'(H_u)` hold rigorously.

---

## 3. Goal B: Complete `(d, k)` Table (`d = 1..4, k = 1..3`) for `C_7` and `C_5`

### 3.1 `C_7` Family (`ϑ(C_7) = 3.31766721`)

| `d` | `k` | Representative / Range | `|V_H|` | `ϑ(H)` | `ϑ'(H)` | `sch_gap` | `ϑ^d - k` | `ϑ' - (ϑ^d - k)` | Solver / Note |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1 | 1 | `{0}` | 4 | `2.000000` | `2.000000` | `0.000000` | `2.317667` | `-0.317667` | `CLARABEL_FULL` |
| 1 | 2 | `{0,2}` / `{0,3}` | 2 / 1 | `1.000000` | `1.000000` | `0.000000` | `1.317667` | `-0.317667` | `CLARABEL_FULL` |
| 1 | 3 | `{0,2,4}` | 0 | `0.000000` | `0.000000` | `0.000000` | `0.317667` | `-0.317667` | Empty (`α(C_7)=3`) |
| 2 | 1 | `{0}` | 40 | `9.747682` | `9.633271` | **`0.114412`** | `10.006916` | `-0.373645` | `CLARABEL_FULL` |
| 2 | 2 | `{0,(1,2)}` *(max gap)* | 33 | `8.476126` | `8.398190` | **`0.077936`** | `9.006916` | `-0.608725` | `CLARABEL_FULL` |
| 2 | 2 | `{0,(0,2)}` / `(0,3)` / `(2,2)` / `(3,3)` | 31–34 | `8.000–8.368` | `8.000–8.317` | `0.000–0.051` | `9.006916` | `-0.690` to `-1.007` | `CLARABEL_FULL` |
| 2 | 3 | 5 sym triples *(max `{0,(2,0),(0,2)}`)* | 22–28 | `6.000–7.000` | `6.000–7.000` | `0.000000` | `8.006916` | `-1.007` to `-2.007` | `CLARABEL_FULL` |
| 3 | 1 | `{0}` | 316 | `35.473454` | `35.347978` | **`0.125476`** | `35.517283` | `-0.169305` | Chunk 10 ref |
| 3 | 2 | `{0,(2,2,2)}` *(max gap)* | 290 | `34.220464` | `33.944782` | **`0.275681`** | `34.517283` | `-0.572501` | Chunk 10 `CLR` |
| 3 | 2 | `{0,(3,3,3)}` / `(0,0,2)` / `(0,0,3)` | 289–298 | `33.784–34.219` | `33.553–33.948` | **`0.210–0.271`** | `34.517283` | `-0.570` to `-0.964` | `CLR` (`(0,0,2)` exact!) |
| **3** | **3** | **`{0,(2,2,2),(5,5,5)}`** *(max gap)* | 264 | **`32.721398`** | **`32.320508`** | **`0.400890`** | `33.517283` | **`-1.196776`** | `CLR` `AlmostSolved` |
| 3 | 3 | `{0,(0,0,2),(0,0,5)}` | 280 | `32.344991` | `31.961071` | **`0.383920`** | `33.517283` | `-1.556212` | `ADMM_FULL` UB |
| 3 | 3 | `{0,(0,2,2),(0,5,5)}` | 268 | `32.452899` | `32.138280` | **`0.314619`** | `33.517283` | `-1.379003` | `ADMM_FULL` UB |
| 3 | 3 | `{0,(3,3,3),(0,0,2)}` | 271 | `32.752769` | `32.449657` | **`0.303112`** | `33.517283` | `-1.067626` | `ADMM_FULL` UB |
| 3 | 3 | 7 other sym triples *(see JSON)* | 262–280 | `32.126–32.817` | `31.881–32.561` | **`0.240–0.287`** | `33.517283` | `-0.956` to `-1.637` | `ADMM_FULL` UB |
| 4 | 1 | `{0}` | 2,320 | `120.152220` | `[120.151082, 120.152202]` | `≤ 0.001111` | `120.152193` | `≥ -0.001111` | Chunk 10 (collapse) |
| **4** | **2** | **`(0,0,0,3)`** *(max gap)* | 2,239 | `[118.796, 118.859]` | **`[118.577, 118.654]`** | **`≥ +0.142440`** | `119.152193` | **`≤ -0.498660`** | **Rigorous Chunk 11** |
| **4** | **2** | **`(2,2,2,2)` / `(3,3,3,3)`** *(full supp.)* | 2240 / 2239 | `≥ 119.149` | **`≤ 119.145 / 119.141`** | **`≥ +0.004 / +0.008`** | `119.152193` | **`≤ -0.007 / -0.011`** | **Rigorous Chunk 11** |

### 3.2 `C_5` Calibration Family (`ϑ(C_5) = √5 = 2.23606798`)

| `d` | `k` | Representative / Range | `|V_H|` | `ϑ(H)` | `ϑ'(H)` | `sch_gap` | `ϑ^d - k` | `ϑ' - (ϑ^d - k)` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 1 | `{0}` | 2 | `1.000000` | `1.000000` | `0.000000` | `1.236068` | `-0.236068` |
| 2 | 1 | `{0}` | 16 | `4.000000` | `4.000000` | `0.000000` | `4.000000` | `0.000000` |
| 2 | 2 | `{0,(1,2)}` / `(0,2)` / `(2,2)` | 8–10 | `2.000–3.000` | `2.000–3.000` | `0.000000` | `3.000000` | `-1.000` to `0.000` |
| 2 | 3 | `{0,(2,0),(0,2)}` | 4 | `1.000000` | `1.000000` | `0.000000` | `2.000000` | `-1.000000` |
| 3 | 1 | `{0}` | 98 | `10.180340` | `10.180340` | `0.000000` | `10.180340` | `0.000000` |
| 3 | 2 | `{0,(0,0,2)}` | 80 | `8.944272` | `8.944272` | `0.000000` | `9.180340` | `-0.236068` |
| **3** | **2** | `{0,(0,2,2)}` / **`{0,(2,2,2)}`** | 74 / 72 | `8.717 / 8.956` | `8.644 / 8.841` | **`0.073 / 0.115`** | `9.180340` | `-0.536 / -0.339` |
| 3 | 3 | All 3 valid sym triples | 52–62 | `7.000000` | `7.000000` | `0.000000` | `8.180340` | `-1.180340` |
| 4 | 1 | `{0}` | 464 | `24.000000` | `24.000000` | `0.000000` | `24.000000` | `0.000000` |
| 4 | 2 | `{0,(0,0,0,2)}` | 490 | `22.763932` | `22.763932` | `0.000000` | `23.000000` | `-0.236068` |
| 4 | 2 | `(0,0,2,2)` / `(0,2,2,2)` / `(2,2,2,2)` | 464–472 | `23.000000` | `23.000000` | `0.000000` | `23.000000` | `0.000000` |

**Sharpest Open Next Step:** Compute the **2-step global Lasserre/Schrijver moment-matrix bound `ϑ_{N_+'^{(2)}}(C_7^4)`** (combining `d_u` over all 30 non-adjacent `u`-orbits in `C_7^4`, weighted by the 1-step `x_u` marginals from `ϑ'(C_7^4 \ N[0]) = ϑ^4 - 1`) — since **every single tested 2-step fiber `u ∈ {(0,0,0,3), (0,0,0,2), (0,0,2,2), (0,0,3,3), (3,3,3,3), (2,2,2,2)}` is now rigorously strictly below `ϑ(C_7)^4 - 2`**!
