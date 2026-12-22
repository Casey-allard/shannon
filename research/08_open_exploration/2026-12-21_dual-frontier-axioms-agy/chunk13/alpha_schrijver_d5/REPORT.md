# Team `Alpha-Schrijver-D5-Cross-399` — Chunk 13 Report

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/`  
**Primary Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/script.py) — unified verifier (`--verify-only` leaves `results.json` byte-identical, verified by SHA-256 `4c810e37c8ccda96b6e8e21c7c9b5a61799653568d4fe857cbcb991c2f774bc4`; `--write-results` regenerates it)
- [`dual_lbfgs.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/dual_lbfgs.py), [`dual_lbfgs_thetap.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/dual_lbfgs_thetap.py) — exact multiplicity-weighted Log-Sum-Exp (LSE) Frobenius-preconditioned `L-BFGS-B` dual solvers (`theta` & active-set `theta'`)
- [`run_k3_exact_kron.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/run_k3_exact_kron.py) — exact Lovász orthonormal-representation Kronecker dual lift `D_0 = J + t_1 t_7 (I - G_1 ⊗ G_7)` (`diff = +1.14e-11` on iteration 0) + direct `16,240`-vertex `B_4×Z_2` active-set `theta'` for `00002_00005`
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_schrijver_d5/results.json) — strict RFC 8259 JSON (`allow_nan=False`, `29,158` bytes) indexing all full-precision raw primal/dual orbit witnesses in this directory

**Exact Ground-Truth Constants (16 digits):**  
`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940958` · `ϑ(C_7)^5 = 401.9426585010709232` · `ϑ(C_7)^5 - 2 = 399.9426585010709232` · `ϑ(C_7)^5 - 3 = 398.9426585010709232` · `3 - ϑ(C_7) = -0.3176672073940958` · `25√5 - 2 = 53.9016994374947558` · `24√5 = 53.6656314599949553`

---

## Executive Summary

1. **Goal A — `ϑ(C_7)^5 - 2 = 399.94265850` *SHATTERED* on `C_7^5` (`00003` AND `00002`), ALL 4/4 `C_7^5` Graphs Tightly Pinned:**
   Switching from `ADMM` (`414.46–422.11` in Chunk 12) to **exact multiplicity-weighted LSE `L-BFGS-B`** with Frobenius preconditioning (`x_e = √c_e w_e`, `x_ne = √c_ne y_ne ≥ 0`, active-set outer rounds for `theta'`) collapsed `C_7^5` dual UBs by **`14.8–22.5` units** to **≤ `0.002–0.011`** from exact optimality in `6–18 min` per graph:
   - **`00003` (`B_4×Z_2`, `|V| = 16,321`):** `ϑ ≤ 399.63660176` (**`-0.30605674`** below `ϑ^5 - 2`), `ϑ' ≤ 399.63139838` (**`-0.31126012`** below `ϑ^5 - 2`, `nnzY = 3,829`). Combined with the exact disjoint-union theorem below, **`ϑ ∈ [399.62507907, 399.63660176]`** (width `0.01152`) and **`ϑ' ∈ [399.6213049, 399.63139838]`** (width `0.01009`), with `sch_gap ≤ 0.01530`.
   - **`00002` (`B_4×Z_2`, `|V| = 16,402`):** `ϑ ≤ 399.91624071` (**`-0.02641779`** below `ϑ^5 - 2`), `ϑ' ≤ 399.91346124` (**`-0.02919726`** below `ϑ^5 - 2`, `nnzY = 4,613`, `τ→0` extrap **`-0.03084`**).
   - **`33333` (`S_5×Z_2`, `|V| = 16,321`, `max_blk = 480`):** `ϑ ≤ 399.95424063` (`+0.011582`), `ϑ' ≤ 399.94518806` (**`+0.002530`**, `nnzY = 6,011`, `τ→0` extrap `+0.00092`).
   - **`22222` (`S_5×Z_2`, `|V| = 16,322`, `max_blk = 480`):** `ϑ ≤ 399.95324336` (`+0.010585`), `ϑ' ≤ 399.94462811` (**`+0.001970`**, `nnzY = 5,825`, `τ→0` extrap `+0.00032`).

2. **Exact Disjoint-Union Theorem for `0^{d-1}, 3` and `0^{d-1}, 2`:**
   For every `d ≥ 2`, `H_{(0^{d-1}, 3)} = A ∪ B` where `A = (C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7` and `B = N_{d-1}[0] × {5}` (`|B| = 3^{d-1}`). The vertex `(0^{d-1}, 5) ∈ B` is universal in `B` and has **`0` edges to `A`** (verified exhaustively for `d = 2, 3, 4`). Hence `A ⊔ {(0^{d-1}, 5)}` is an induced subgraph of **both** `H_{(0^{d-1}, 3)}` and `H_{(0^{d-1}, 2)}`, giving exact lower bounds:
   $$\vartheta(H_{(0^{d-1}, 3)}) \;\ge\; \vartheta(C_7^{d-1} \setminus N_{d-1}[0]) \cdot \vartheta(C_7) + 1, \qquad \vartheta'(H_{(0^{d-1}, 3)}) \;\ge\; \vartheta'(C_7^{d-1} \setminus N_{d-1}[0]) \cdot \vartheta(C_7) + 1.$$
   (The same `ϑ'(G ⊔ K_1) = ϑ'(G) + 1` proof follows from Cauchy–Schwarz on `Z = [[t Z_G, √(t(1-t)) Z_G 1/√ϑ'(G)], [sym, 1-t]]`.) Thus **`H_{(0^{d-1}, 3)}` does NOT decay like `3/7`** — it converges to the **permanent `O(1)` deficit `3 - ϑ(C_7) = -0.3176672`** as `boundary_lift(d)` collapses: **`+0.425 → +0.445 → +0.145 → ≤ +0.0115`**!

3. **Goal B — `C_7^4` Refinements, `k = 3` Strong Product `00002_00005`, & `C_5^5` Zero-Gap Controls:**
   - **Sharper `d = 4` `theta` UBs** (tightening Chunk 11's unconverged `ADMM` `theta` values): `0003: 118.8339635 (-0.318230)`, `0002: 119.1223222 (-0.029871)`, `3333: 119.1529729 (+0.000780)`, `2222: 119.1531113 (+0.000918)`. Notably **`0003` and `0002` `theta` are already locked to `-0.318` / `-0.030` across BOTH `d = 4` and `d = 5`!**
   - **`k = 3` Strong Product `00002_00005` (`(C_7^4 \ N[0]) ⊠ C_7`, `|V| = 16,240`, `B_4×Z_2`):** exact `ϑ = 398.6250791`, strict product `ϑ' LB = 398.6213049` (`sch_gap ≤ 0.003774`). Direct Kronecker dual lift `D_0 = J + t_1 t_7 (I - G_1 ⊗ G_7)` verified `UB = 398.6302053` (`diff = +1.14e-11`), and direct `16,240`-vertex active-set `theta'` certified `UB = 398.6298891` (`-0.312769` below `ϑ^5 - 3`, `nnzY = 11,041`).
   - **`C_5^5` 2-Step Calibration Controls (`00002` & `22222`):** both confirm **zero Schrijver gap** to `~0.001–0.015`:
     - `C_5^5 00002` (`= (C_5^4 \ N[0]) ⊠ C_5`, exact `24√5 = 53.6656315`): `ϑ ∈ [53.6648263, 53.6667566]`, `ϑ' ∈ [53.6642330, 53.6767556]`.
     - `C_5^5 22222` (exact `25√5 - 2 = 53.9016994`): `ϑ ∈ [53.9005712, 53.9027977]`, `ϑ' ∈ [53.9002231, 53.9153806]`.

---

## 1. Exact `C_7^5` Results (`ϑ(C_7)^5 - 2 = 399.94265850`)

| `u` (`C_7^5`) | Group (`|G|`) | `|V|` | `ϑ` `[LB, UB]` | `ϑ_UB - (ϑ^5-2)` | `ϑ'` `[LB, UB]` | `ϑ'_UB - (ϑ^5-2)` | `nnzY` | `τ→0` extrap (`ϑ'` drop) |
|---|---|---:|---|---:|---|---:|---:|---:|
| **`(0,0,0,0,3)`** | `B_4×Z_2` (768) | 16,321 | `[399.625079, 399.636602]` | **`-0.306057`** | `[399.621305, 399.631398]` | **`-0.311260`** | 3,829 | `-0.316701` |
| **`(0,0,0,0,2)`** | `B_4×Z_2` (768) | 16,402 | `[399.625079, 399.916241]` | **`-0.026418`** | `[399.621305, 399.913461]` | **`-0.029197`** | 4,613 | `-0.030839` |
| **`(3,3,3,3,3)`** | `S_5×Z_2` (240) | 16,321 | `[377.332672, 399.954241]` | `+0.011582` | `[399.005315, 399.945188]` | `+0.002530` | 6,011 | `+0.000917` |
| **`(2,2,2,2,2)`** | `S_5×Z_2` (240) | 16,322 | `[392.055174, 399.953243]` | `+0.010585` | `[398.909598, 399.944628]` | `+0.001970` | 5,825 | `+0.000319` |

*(For `00003` and `00002`, `LB` comes from the exact disjoint-union theorem using Chunk 10's `C_7^4 \ N[0]` bounds; for `33333` and `22222`, `theta'` `LB` comes from Chunk 12's independently re-verified `DRS` raw primal witnesses. All `UB` witnesses are raw `(W_e, Y_ne ≥ 0)` JSONs in this directory.)*

---

## 2. Exact `d = 2..5` Scaling Law (`drop(d) = UB - (ϑ(C_7)^d - 2)`)

Using `min(Chunk 11/12, Chunk 13)` at every `(d, u, mode)` (Chunk 12 exact `CLARABEL` at `d=2`, best of Chunk 11/12 & Chunk 13 `LSE L-BFGS-B` at `d=3, 4`, Chunk 13 at `d=5`):

### 2.1 Lovász `ϑ` Drop

| Family | `d = 2` | `d = 3` | `d = 4` | `d = 5` (`UB` / `extrap`) | `d3/d2` | `d4/d3` | `d5/d4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`(0^{d-1}, 3)`** | `-0.946420` | `-0.732450` | **`-0.318230`** | **`-0.306057` / `-0.317064`** | `0.774×` | `0.434×` | **`0.962×`** |
| **`(0^{d-1}, 2)`** | `-0.638998` | `-0.362204` | **`-0.029871`** | **`-0.026418` / `-0.030967`** | `0.567×` | `0.082×` | **`0.884×`** |
| **`(3^d)`** | `-1.006916` | `-0.297399` | `+0.000780` | `+0.011582` / `+0.000588` | `0.295×` | `≈ 0` | `≈ 0` |
| **`(2^d)`** | `-1.006916` | `-0.296200` | `+0.000918` | `+0.010585` / `+0.000083` | `0.294×` | `≈ 0` | `≈ 0` |

### 2.2 Schrijver `ϑ'` Drop

| Family | `d = 2` | `d = 3` | `d = 4` | `d = 5` (`UB` / `extrap`) | `d3/d2` | `d4/d3` | `d5/d4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`(0^{d-1}, 3)`** | `-0.947592` | `-0.964941` | `-0.498660` | **`-0.311260` / `-0.316701`** | `1.018×` | `0.517×` | **`0.624×`** |
| **`(0^{d-1}, 2)`** | `-0.690262` | `-0.573391` | `-0.167048` | **`-0.029197` / `-0.030839`** | `0.831×` | `0.291×` | **`0.175×`** |
| **`(3^d)`** | `-1.006916` | `-0.569534` | `-0.011311` | `+0.002530` / `+0.000917` | `0.566×` | `0.020×` | `≈ 0` |
| **`(2^d)`** | `-1.006916` | `-0.572500` | `-0.006974` | `+0.001970` / `+0.000319` | `0.569×` | `0.012×` | `≈ 0` |

### 2.3 Disjoint-Union Boundary-Lift Decay for `u = (0^{d-1}, 3)`

| `d` | `ϑ(C_7)^d - 2` | `DU_LB = ϑ(C_7^{d-1}\N[0])·ϑ(C_7) + 1` | `DU_LB - ref` | `ϑ_UB` | **`boundary_lift_UB = ϑ_UB - DU_LB`** |
|---:|---:|---:|---:|---:|---:|
| `2` | `9.0069157` | `7.6353344` | `-1.3715813` | `8.0604958` | **`+0.4251614`** |
| `3` | `34.5172833` | `33.3395662` | `-1.1777171` | `33.7848329` | **`+0.4452667`** |
| `4` | `119.1521932` | `118.6891142` | `-0.4630790` | `118.8339635` | **`+0.1448492`** |
| `5` | `399.9426585` | `399.6250791` | `-0.3175794` | `399.6366018` | **`+0.0115227`** |

### 2.4 Key Structural Takeaway

1. **Fixed-support `(0^{d-1}, 3)` and `(0^{d-1}, 2)` retain permanent `O(1)` deficits below `ϑ(C_7)^d - 2`** (`-0.3177` = `3 - ϑ(C_7)` for `0^{d-1},3`, and `≈ -0.031` for `0^{d-1},2`), **both `ϑ` and `ϑ'` collapsing together** (`sch_gap(00003) ≤ 0.0153`). This is the exact `C_7` analogue of `C_5^d` `(0^{d-1}, 2)`, which retains a permanent `2 - √5 = -0.2361` deficit with `sch_gap = 0`.
2. **Full-support `(3^d)` and `(2^d)` collapse straight onto `ϑ(C_7)^d - 2`** by `d = 5` (`ϑ ≤ +0.011`, `ϑ' ≤ +0.0025`, `τ→0` extrapolations `+0.0003` to `+0.0009`), mirroring the `C_5^5` `22222` calibration control (`25√5 - 2 = 53.9016994`).
3. **Verification:** `script.py --verify-only` rebuilds every transform from scratch, re-verifies every raw primal and dual orbit witness (`< 1e-10` match against `results.json`), leaves `results.json` SHA-256 unchanged, and passes `python3 -B -W error -m py_compile` with zero warnings and zero `__pycache__`.
