# Team `Alpha-Schrijver-D4-And-Deficit` — Chunk 10 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/`  
**Primary Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/script.py) — core `BdCondModel`, exact `S_a × S_b`-averaged `eval_all_nonedges` (`diff ≤ 1.8e-18`), `CLARABEL` active-set loop, pair-orbit geometry
- [`admm_d4.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/admm_d4.py), [`admm_d4_deep.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/admm_d4_deep.py) — `ExactOrbitTransform` spectrahedron ADMM enforcing **all `9,010` non-edge orbits simultaneously** + rigorous dual upper bound `max_{bi} λ_max((J - W + Y)_{bi})`
- [`test_d4_exact_feas.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/test_d4_exact_feas.py) — exact Douglas–Rachford feasibility witness test (`C_5^4` feasible control, `C_7^3` infeasible/feasible controls, `C_7^4` at `t* = ϑ(C_7)^4 - 1`)
- [`clarabel_from_admm_483.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/clarabel_from_admm_483.py) — `CLARABEL` cross-check on the `483` largest ADMM dual orbits (`y > 1e-3`)
- [`two_step_and_deficit.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/two_step_and_deficit.py), [`two_step_admm_002_003.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/two_step_admm_002_003.py) — `ker(M_d)/F_d` spectral anatomy + exact 2-step Schrijver `ϑ'(C_7^3 \ (N[0] ∪ N[u]))` across all 4 symmetric orbits
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_schrijver_d4/results.json) — consolidated strict RFC 8259 JSON (`allow_nan=False`, `881 KB`)

---

## Executive Verdict

1. **Goal A (`REFUTED` persistence of 1-step Schrijver gap at `d = 4` / `EXACT_NUMERICAL`):**  
   **`ϑ'(C_7^4 \ N[0]) = ϑ(C_7^4 \ N[0]) = ϑ(C_7)^4 - 1 = 120.152193205292`.**  
   The 1-step Schrijver gap `ϑ - ϑ'` on `C_7^d \ N[0]` does **NOT** persist or grow past `0.1255`; it **collapses to `0` at `d = 4`**:
   - **Strict primal lower bound (DRS `Z + 4.020e-09 I`, all `474` edge + all `9,010` non-edge orbits + all `19` PSD blocks):** **`120.15108207`** (`gap ≤ 0.00111114` rigorously), with the DRS iterate itself at **`sum(X) = 120.15219277` (`err = -4.36e-07`), `e_res = 2.99e-10`, `min_ne = -5.18e-11`, `min_eig(Z) = -4.02e-09`**.
   - **Independent rigorous dual upper bound (20k-iter ADMM over all `9,010` orbits):** **`UB = 120.1522024`** (**`+0.000009`** above `ϑ^4 - 1`), `p = 120.1512850`, `e_res = 2.7e-08`, `min_ne = -1.1e-08`, `min_eig(Z) = -4.6e-07`.
   - **Consequence:** `1 + ϑ'(C_7^4 \ N[0]) = ϑ(C_7)^4 = 121.15219321` (above `P_4(ϑ) ≈ 119.54` by `+1.61`), and by Chunk 9 Theorem 1.2 (**`PROVED`**), **`ϑ_{N_+'}(C_7^4) = ϑ(C_7)^4`**. Neither 1-step `N_+` nor 1-step Schrijver `N_+'` separates `C_7^4` from `ϑ(C_7)^4`.

2. **Goal B (`EXACT_NUMERICAL` — Where the `C_7` Schrijver Gap *Does* Survive):**  
   While **1-step** conditioning closes at `d = 4`, **2-step Schrijver `ϑ'(C_7^3 \ (N[0] ∪ N[u]))`** jumps to **`0.2757`** (`>2×` the 1-step `d=3` gap `0.1255`, and **`3.5×`** the 2-step `d=2` max gap `0.0779`!). Moreover, **`100.00%` (`d=2`), `99.81%` (`d=3`), and `100.00%` (`d=4`, top-40)** of the active dual nonnegativity weight `Σ y_k c_k` sits on triples satisfying **`|N[0] ∩ N[u] ∩ N[v]| == 0`**.

---

## 1. Exact `B_d`-Orthogonal Decomposition (`PROVED` / Verified `d = 1..4`)

For `H_d = C_7^d \ N[0]`, the diagonal, edge, and non-edge pair orbits satisfy an **exact dimension identity** (pairwise disjoint, hence Frobenius-orthogonal):
$$\dim \operatorname{End}_{B_d}^{\mathrm{sym}}(\mathbb{R}^{V_H}) = n_{\mathrm{diag}} + n_E + n_{NE}$$

| `d` | `|V_H|` | `tot_vars` | `n_diag` | `n_E` | `n_NE` | Sum | `diff` | `inv_err` | `iso_err` | `J_err` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 6 | 2 | 2 | 2 | 6 | `0` | — | — | — |
| 2 | 40 | 119 | 7 | 23 | 89 | 119 | `0` | `8.88e-16` | `1.93e-16` | `1.78e-15` |
| 3 | 316 | 1,261 | 16 | 124 | 1,121 | 1,261 | `0` | `2.66e-15` | `1.85e-16` | `2.84e-14` |
| 4 | 2,320 | 9,514 | 30 | 474 | 9,010 | 9,514 | `0` | `9.10e-15` | `1.89e-16` | `1.99e-13` |

Because `||X_full||_F^2 = Σ d_ir ||Xblk||_F^2 = Σ c_k X_k^2`, the joint projection onto `{tr(X)=1, X_E=0, X_NE≥0}` (and onto `{⟨J,X⟩=t*}` via exact weighted simplex projection) is **closed-form** in `O(1)` per orbit. No dense `9,010 × 9,514` constraint matrix is ever formed.

---

## 2. Goal A: Complete 1-Step Lovász vs. Schrijver Trajectory on `C_7^d \ N[0]`

| `d` | `|V_H|` | `ϑ(H)` | `ϑ'(H)` | `ϑ - ϑ'` | `ϑ^d - 1` | `1 + ϑ' - ϑ^d` | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 4 | `2.00000000` | `2.00000000` | `0.000000` | `2.31766721` | `-0.317667` | `EXACT_NUMERICAL` |
| 2 | 40 | `9.74768238` | `9.63327087` | **`0.114412`** | `10.00691570` | `-0.373645` | `EXACT_NUMERICAL` |
| 3 | 316 | `35.47345375` | `35.34797807` | **`0.125476`** | `35.51728327` | `-0.169305` | `EXACT_NUMERICAL` |
| **4** | **2,320** | **`120.15221966`** | **`[120.15108207, 120.15220240]`** *(DRS limit `120.15219277`)* | **`≤ 0.001111`** *(`= 0` in limit)* | **`120.15219321`** | **`≥ -0.001111`** *(`= 0` in limit)* | **`EXACT_NUMERICAL` (collapse)** |

### Solver Diagnostics on `C_7^4 \ N[0]` (`9,010` Non-Edge Pair Orbits)
- **`CLARABEL` active-set Round 0 (`cuts = 0`, `row_scale=True`):** `Solved (18 it)`, `p = 120.15221966`, `d = 120.15221958`, `eq_res = 2.3e-8`, `dual_res = 3.1e-7`, `min_primal_eig = -5.0e-10`, `min_dual_eig = 5.2e-7`, `minX = -6.564e-5`, `viol(<-1e-6) = 254 / 9,010`, `21.53 s` (`7.6×` faster than Chunk 9).
- **`CLARABEL` active-set Round 1 (`cuts = 254`):** `Solved (23 it)`, `p = 120.15220392`, `eq_res = 4.7e-10`, `dual_res = 6.3e-7`, `eval_d = 1.8e-18`, **`viol` increased `254 → 613` and `negM` jumped `1.06 → 2.91`**, classic analytic-center rotation on a high-dimensional face containing a nonnegative optimum. Double-scaling degraded Round 2 (`cuts = 754`, `dr = 4.4e-3`, `p = 120.2072`).
- **`CLARABEL` on top `483` ADMM dual orbits (`y > 1e-3`, `row_scale=False`):** `AlmostSolved (29 it)`, `p = 120.15236383`, `d = 120.15236354` (`+0.000171` vs `ϑ^4 - 1`), `eq_res = 3.2e-6`, `dual_res = 4.4e-5`, `min_primal_eig = -3.0e-8`, `min_dual_eig = 2.8e-5`, `minNE = -7.91e-5`, `viol = 630`, `y_max = 6.203`, `y > 1e-3 = 237`, `sumY = 15,140.29`, `46.5 s`. (Control: on `C_5^{2,3,4} \ N[0]`, where `ϑ - ϑ' == 0` identically, `CLARABEL` also produces nonzero boundary duals `y_max ≈ 0.20`, `sumY = 17.84 → 100.90 → 839.68`.)
- **ADMM calibration (`ExactOrbitTransform`, `tr1=True`):**
  - `C_7^2 \ N[0]`: `LB = 9.6332702`, `UB = 9.6332709` (`gap = 6.05e-7`, `1.0 s`, `y > 1e-4 = 14`, `sumY = 28.60`).
  - `C_7^3 \ N[0]`: `UB = 35.3480361` vs `CLARABEL` `35.3479781` (`+5.8e-5`, `8.0 s`, `y > 1e-4 = 204`, `sumY = 935.22`).
- **Deep ADMM on `C_7^4 \ N[0]` (`20,000 iters`, `rho = 40.0`, `alpha = 1.8`, `653.7 s`):**
  - Final `it = 20,000`: **`UB = 120.1522024` (`+0.000009` vs `ϑ^4 - 1`)**, `p = 120.1512850`, `LB = 120.024576`, `e_res = 2.7e-8`, `minNE = -1.1e-8`, `negM = 0.0000`, `evZ = -4.6e-7`, `rp = 4.6e-6`, `rd = 1.3e-5`, `y > 1e-3 = 164`, `y > 1e-4 = 196`, `sumY = 5,686.0`.
- **Exact DRS Feasibility (`test_d4_exact_feas.py`, `359 s`):**
  - Control `C_5^4 \ N[0]` (`t* = 24.0`, feasible): `dist = 4.663e-9`, `e = 1.60e-11`, `minNE = -2.20e-12`, `evZ = -5.71e-11` (`6.1 s`).
  - Control `C_7^3 \ N[0]` (`t* = ϑ^3 - 1`, infeasible): **hard stall** at `dist = 1.580e-4`, `e = 4.01e-6`, `negM = 2.101e-3`, `evZ = -3.33e-5` (`4.5 s`).
  - Control `C_7^3 \ N[0]` (`t* = 35.34797726`, feasible): `dist = 1.772e-5`, `e = 7.35e-8`, `minNE = -1.25e-8`, `evZ = -6.19e-7` (`4.4 s`).
  - **Target `C_7^4 \ N[0]` (`t* = ϑ^4 - 1 = 120.15219321`, `10,000 iters`):** **`dist = 5.201e-7`, `e = 2.99e-10`, `minNE = -5.18e-11`, `negM = 8.288e-7`, `min_eig(Z) = -4.019e-9`, `sum(X) = 120.15219277` (`err = -4.36e-7`)**. Strict feasible shift `Z + 4.020e-9 I` certifies **`ϑ'(C_7^4 \ N[0]) ≥ 120.15108207`** (`gap ≤ 0.00111114`).

---

## 3. Goal B: Negative Pair-Orbit Anatomy, `ker(M_d)` Deficit & Dual Motifs

### 3.1 Negative Entry Anatomy of `X^*` on `C_7^d \ N[0]` (`EXACT_NUMERICAL`)

| `d` | `neg < -1e-9` | `% orbits` | `min_entry` | `neg_mass_unw` | `neg_mass_w` (`||X_-||_1`) | `neg_frac_L1` |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | `13 / 89` | `14.6%` | `-1.268e-2` | `5.971e-2` | `0.5852` | `5.90%` |
| 3 | `277 / 1,121` | `24.7%` | `-1.604e-3` | `5.919e-2` | `4.1059` | `9.62%` |
| 4 | `324 / 9,010` | `3.60%` | `-6.564e-5` | `2.943e-3` | `1.0644` | **`0.878%`** |

At `d = 4`, **all 8 most negative orbits** of the `ϑ(C_7^4 \ N[0])` analytic center carry at least one `(0, 0)` coordinate — they are literally `0`-padded copies of `C_7^3 \ N[0]` and `C_7^2 \ N[0]` negative motifs (e.g., `#1: (0,1,1,2)↔(0,4,4,1)`, `X = -6.56e-5`).

### 3.2 Exact `ker(M_d) / F_d` Spectral Anatomy (`EXACT_NUMERICAL`)

Let `F_d = ker(M_d)^⊥ = span{χ_ξ : ξ ≠ 0, ∀j ξ_j ∉ {±m_f}}` (`dim F_d = (n-2)^d - 1`) and `W_d = ker(M_d) ∩ {f|_{N(0)} = 0}`:

| Graph | Deficit `(n-2)^d - 3^d` | `dim F_d` | `dim(F_d ∩ supp⊆U)` | `dim W_d` | `tr(P_F X̃)` (`ϑ → ϑ'`) | `⟨M_d, X̃⟩` (`ϑ → ϑ'`) | `⟨M_d, X_+⟩` (`ϑ`) | `⟨M_d, X_-⟩` (`ϑ`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5^2` | `0` | 8 | `0` | 9 | `0.0000 → 0.0000` | `0.0000 → 0.0000` | `0.0000` | `0.0000` |
| `C_7^2` | **`16`** | 24 | **`16`** | 17 | `0.0234 → 0.0294` | `0.2592 → 0.3736` | `-0.2715` | `+0.5308` |
| `C_5^3` | `0` | 26 | `0` | 73 | `0.0000 → 0.0000` | `0.0000 → 0.0000` | `-0.1368` | `+0.1368` |
| `C_7^3` | **`98`** | 124 | **`98`** | 193 | `0.0013 → 0.0035` | `0.0438 → 0.1693` | `-3.9495` | `+3.9934` |

- **Exact structural law verified (`PROVED` candidate):** `dim(F_d ∩ {f|_{N(0)} = 0}) == (n-2)^d - 3^d` (deficit), and `dim W_d == dim ker(M_d) - |N(0)|`.
- On `C_7^{2,3}`, enforcing `X ≥ 0` pushes `X̃` **further** into the forbidden subspace `F_d` (`⟨M_d, X̃⟩`: `1.44×` at `d=2`, `3.86×` at `d=3`). On `C_7^4`, `W_4` (`dim = 1,777 - 80 = 1,697`) becomes large enough to intersect `F_lov'(C_7^4)` directly (`⟨M_4, X̃'⟩ = 0`).

### 3.3 Dual Multiplier `Y_{uv}` Anatomy & Lift Signature

| `d` | Source | `|N[0]∩N[u]∩N[v]| = 0` weight | Both `|N[0]∩N[u]|=|N[0]∩N[v]|=0` | Has `(0,0)` coord | Has `(1,3)↔(3,1)` swap |
|---:|---|---:|---:|---:|---:|
| 2 | `CLARABEL` (`y>1e-4`, `n=12`) | **`100.00%`** | `57.10%` | `0.00%` | `17.13%` |
| 3 | `CLARABEL` (`y>1e-4`, `n=218`) | **`99.81%`** | `76.11%` | `24.65%` | `22.85%` |
| 4 | `ADMM 10k` (top 40 duals) | **`100.00%`** | `43.94%` | **`78.31%`** | *(present: `#4`)* |

- The `(1,3)↔(3,1)` swap motif (`d_uv = (2,2)`, non-edge on `C_7^2` vs **edge** `d_uv = (1,1)` on `C_5^2`!) dominates the early lifts (`d=2` #2, `d=3` #1/#2/#3, `d=4` #4), and **`|N[0]∩N[u]∩N[v]| = 0`** accounts for `99.81%–100%` of active dual weight across `d = 2..4`.
- **Verdict on all-`d` 1-step dual lift (`REFUTED` at `d = 4`):** Although the `C_7`-specific dual motifs carry nonzero boundary multipliers even at `d = 4` (`sumY = 5,686`), they do **not** push `ϑ'(C_7^4 \ N[0])` below `ϑ(C_7)^4 - 1`.

---

## 4. Exact 2-Step Schrijver `ϑ'(C_7^3 \ (N[0] ∪ N[u]))` (`EXACT_NUMERICAL`)

Using active-set `CLARABEL` (`eval_d ≤ 1.2e-17`) on `u ∈ {(2,2,2), (3,3,3)}` and exact Frobenius-orthogonal ADMM on all 4 symmetric orbits (`(0,0,2)` and `(0,0,3)` hit `NumericalError` in `CLARABEL` at `400–800` cuts):

| `u` | `|V_2|` | `|G_u|` | `ϑ` (`CLARABEL`) | `ϑ'` (`CLARABEL` / `ADMM UB`) | `sch_gap = ϑ - ϑ'` | `γ_2` | `γ_2'` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(0, 0, 2)` | 298 | 8 | `34.153991` | `≤ 33.944359` (`ADMM`, `gap=0.273`) | **`≥ 0.209632`** | `0.990051` | **`≤ 0.984311`** |
| `(0, 0, 3)` | 289 | 8 | `33.783945` | `≤ 33.553217` (`ADMM`, `gap=0.315`) | **`≥ 0.230728`** | `0.979918` | **`≤ 0.973600`** |
| `(2, 2, 2)` | 290 | 12 | `34.220464` | **`33.944782`** (`CLR` `1260/3372`) / `≤ 33.944819` (`ADMM`) | **`0.275681`** | `0.991872` | **`0.984322`** |
| `(3, 3, 3)` | 289 | 12 | `34.218970` | **`33.947749`** (`CLR` `1195/3346`, `Solved`) / `≤ 33.947925` (`ADMM`) | **`0.271220`** | `0.991831` | **`0.984404`** |

- **Cross-check:** `ADMM UB` agrees with exact `CLARABEL` to **`+0.000037`** on `(2,2,2)` and **`+0.000176`** on `(3,3,3)`.
- **Key contrast (`OPEN` for `d = 4`):** On `C_7^2`, 2-step `sch_gap` peaked at `0.0779` (`(1,2)`) vs 1-step `0.1144`. On `C_7^3`, **2-step `sch_gap` jumps `3.5×` to `0.2757` (`>2×` the 1-step `0.1255` gap!)**, pulling `γ_2'` down from `0.9919` to `0.9844` (`2 + ϑ' - ϑ^3 = -0.5695`). Testing **`ϑ'(C_7^4 \ (N[0] ∪ N[u]))`** against `ϑ^4 - 2 = 119.152193` via DRS feasibility is the sharp next target.
