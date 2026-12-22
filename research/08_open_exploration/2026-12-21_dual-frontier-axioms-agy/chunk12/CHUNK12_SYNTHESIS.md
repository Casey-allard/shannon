# Chunk 12 Synthesis — Dual-Frontier First-Principles $\Theta(C_7)$ Program

- **Date:** 2026-12-22
- **Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/`
- **Independent Audit:** **`OVERALL: PASS`** ([`gamma_chunk12_report.json`](gamma_verifier/gamma_chunk12_report.json), zero shared code, `19/19` `py_compile`, `43/43` strict RFC 8259 JSON, `0` hygiene/isolation violations, all 4 isolated reruns/verify-only checks clean)
- **Certified Ground-Truth Corridor (unchanged):** `3.258840066218353 ≤ Theta(C_7) ≤ 3.3176672073940954` (`ϑ(C_7) = 7 cos(π/7)/(1 + cos(π/7)) = 3.3176672073940954`)

---

## 1. Executive Summary

| Team | Frontier | Verdict | Headline Result |
|---|---|---|---|
| `Alpha-Schrijver-Scaling-Law` | Program Alpha (Species 1) | **`PROVED_NUMERICAL` + Exact Theorems** | All `4/4` canonical `C_7^4` 3-step triples strictly below `ϑ^4 - 3 = 118.1521932` with `rig_gap > 0` (`0002_0005`: `-0.8409915`, `5.034×` vs 2-step; `2222_5555`: `-0.0763254`, `10.945×`). Proved exact `k=3` strong-product theorem `(C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7` (permanent deficit `3 - ϑ(C_7) = -0.3176672`). Measured `d=2→3→4` scaling (`(3^d)`: `0.0199×`, `(2^d)`: `0.0122×`, `(0^{d-1}, 3)`: `0.517×` `ϑ'` / `0.400×` `ϑ`). Built & bracketed all `4/4` `C_7^5` transforms (`16,321–16,402` verts). |
| `Alpha-D6-Anew-T3C0-Bilinear` | Program Alpha (Species 1) | **`OPEN` (`18/35` `PROVED`)** | Exact 7-row cyclic DP bilinear pricing for `t3_c0_dx2` (24D), `t3_c0_full` (31D), and `t3_a0_e02` (55D); all 4 audits passed (`max_diff ≤ 1.78e-15`, `max_viol = 0.0` on 6 witnesses & `32,198` `pool_v5` vectors). Improved `RIG_UB` on `10/10` runs (`k=15 [pure + t3_a0_e02]`: **`dv = +0.089421`, `RIG = +0.091373`**, `-0.01241` vs C10; all 3-layer `dx=2` cuts now satisfied `≤ 0.0`). |
| `Beta-F1c-Dynamic-Shrinking-And-Unc5` | Program Beta (Species 2) | **`OPEN_NO_WITNESS_FOUND` + `D_dyn` `CONSISTENT`** | Fixed 2 Chunk 11 bugs in unconstrained `C_7^3 ⊠ C_5` (`3/3` PCs at `f0_tested = 1`, `0` hits on `a = 4..7`). **New `C_7^4 ⊠ C̄_7` records: `|I| = 232`** (`4` profiles, `h_D = 108.765223`) and **`h_D = 108.988701`** (still `< 112.785315`). Proved `D_dyn(K_1)` consistent at `k=1` (`φ_{D_dyn}(K_1) = 9.0` exact) and pinpointed `k=2` kill threshold `α(C_7^2 ⊠ K_1) ≥ 96` (current `90 ≤ α ≤ 99`). |
| `Beta-NonMatrix-Asymmetric-Functional` | Program Beta (Species 2) | **`PROVED` + `REFUTED` + Total Chain** | Closed Families 1 & 2 (`ξ_f`, `ϑ^+`, `rk_+`, `rk_psd`, `ξ_loc`, `σ_p`, `β_p`, `B_p ≥ ϑ`, `γ_2`, `S_p`). Proved all `9×9 = 81` ordered pairs (`0` time limits): our 9-graph poset is a **total chain** `K_2 < H_1 < C̄_7 < C_5 < P_6 < H_8 < C_7 < H̄_1 < K_1`, forcing co-contraction `φ(H_8) ≤ φ(C_7)` and `φ(H_1) φ(H̄_1) ≥ 9`. |

---

## 2. Program Alpha — Detailed Verified Results

### 2.1 `alpha_schrijver_scaling/` — 3-Step `C_7^4`, `C_5^4` Control, & `C_7^5` Scaling
- **3-step `C_7^4` (`ϑ(C_7)^4 - 3 = 118.1521932`):** All `4/4` canonical triples rigorously certified strictly below `ϑ^4 - 3` with `rig_gap > 0` (`quint0 = 100.00%`, `all_tri0 = 95.71%–99.60%`):

| Triple `{0, u, v}` | Symmetry (`|V|`) | `ϑ` `[LB, UB]` | `ϑ'` `[LB, UB]` | `rig_gap` | `drop` vs `ϑ^4 - 3` | Ratio vs 2-step |
|---|---|---|---|---|---|---|
| `0002_0005` | `B_3×Z_2` (`2,212`) | `[117.6440423, 117.6964594]` | `[117.2546179, 117.3112018]` | `≥ +0.3328406` | `≤ -0.8409915` | `5.034×` |
| `0022_0055` | `B_2×S_2×Z_2` (`2,176`) | `[117.7441520, 117.9658122]` | `[117.6231629, 117.7091380]` | `≥ +0.0350140` | `≤ -0.4430552` | `3.864×` |
| `0222_0555` | `Z_2×S_3×Z_2` (`2,164`) | `[118.1132089, 118.2353074]` | `[117.9377821, 117.9843186]` | `≥ +0.1288903` | `≤ -0.1678746` | — |
| `2222_5555` | `S_4×Z_2` (`2,160`) | `[118.0934866, 118.2955995]` | `[118.0170714, 118.0758678]` | `≥ +0.0176189` | `≤ -0.0763254` | `10.945×` (`2222`) / `6.748×` (`3333`) |

- **`C_5^4` 3-step calibration (vs `22.0`):** Unlike `C_5^4` 2-step (`sch_gap = 0`), ALL `3/3` valid symmetric triples show nonzero Schrijver gaps: `c5_2200_0022` (`rig_gap ≥ +0.1182642`), `c5_2222_0222` (`ϑ = 24 - √5` exact, `rig_gap ≥ +0.0235787`), `c5_2220_0222` (`rig_gap ≥ +0.0900471`).
- **Exact analytic theorems:**
  - `k = 3`: `C_7^d \ (N[0] ∪ N[(0^{d-1},2)] ∪ N[(0^{d-1},5)]) = (C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7` (Gamma verified vertex-for-vertex & edge-for-edge at `d=4`), giving permanent asymptotic deficit `3 - ϑ(C_7) = -0.3176672` (`d=5` exact `ϑ = 398.6250791`).
  - `k = 2`: `C_7^d \ (N[0] ∪ N[(0^{d-1},3)]) = ((C_7^{d-1} \ N_{d-1}[0]) ⊠ C_7) ∪ (N_{d-1}[0] × {5})`, corner trace `0.069585 → 0.024212 → 0.008485` (`d = 3 → 4 → 5`).
- **`d = 2 → 3 → 4` 2-step scaling of `drop(d) = ϑ'(H_u) - (ϑ^d - 2)`:**
  - `(0^{d-1}, 3)` `ϑ'`: `-0.947592 → -0.964941 → -0.498660` (`d=4/d=3 = 0.517×`; `ϑ` ratio `0.400× ≈ 3/7`).
  - `(0^{d-1}, 2)` `ϑ'`: `-0.690262 → -0.573391 → -0.167048` (`0.291×`).
  - `(3^d)` `ϑ'`: `-1.006916 → -0.569534 → -0.011311` (`0.0199×`).
  - `(2^d)` `ϑ'`: `-1.006916 → -0.572500 → -0.006974` (`0.0122×`).
- **`C_7^5` (`16,321–16,402` verts):** All `4/4` symmetry transforms (`B_4×Z_2`, `S_5×Z_2`) verified (`inv_err ≤ 4.1e-14`, `iso_err ≤ 2.2e-15`) and bracketed (`00003`: `ϑ ∈ [398.2489, 414.4641]`, `ϑ' ∈ [397.8496, 422.0968]`; `33333`: `ϑ' ∈ [399.0053, 421.8405]`). Solo `ρ`-homotopy ADMM from saved checkpoints (~`0.9 s/iter`) is poised to cross `399.9426585`.

### 2.2 `alpha_d6_anew_t3c0/` — Exact Bilinear Pricing for 3-Layer `dx = 2` Slabs
- Solved `M = {(0,0)}` bilinear `(L, R)` pricing **EXACTLY in O(1)** via a 7-row cyclic transfer-matrix DP (`30,617` `D_4`-reduced `L` orbits, `27–49 ms/call` on 8 threads) for both `t3_c0_dx2` (24D) and `t3_c0_full` (31D, all 10 `e_{-1,1}[0..9]`), plus `t3_a0_e02` (55D, `{0,1,2} × Z_7^2` + all 10 `e_{0,2}[0..9]`).
- **Audit Gate (`15/15` `PASS`):** `max_diff ≤ 1.78e-15` vs brute force & unreduced `242,972` `M/L`; `max_viol = 0.0` on all 6 real witnesses (`k32, k33, k31, k28, k26, k13`) and `32,198` `pool_v5` vectors; `24/24` residual blocks complete (`minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`).
- **Improvements across `10/10` runs (`τ = +0.022992203`):**
  - `k=15 [pure + t3_a0_e02 (55D)]`: **`final_dv = +0.089421`, `best_RIG = +0.091373`** (`-0.00279` vs C11 `+0.094164`, `-0.01241` vs C10 `+0.103783`).
  - `k=15 [w3w5 + t3_c0_full + t3_a0]`: **`+0.097351 / +0.100608`** (`-0.00268` `RIG` vs C11).
  - `k=16 [pure + t3_c0_full]`: **`+0.317107`**; `k=17 [pure + t3_c0_full]`: **`+0.530150`**.
  - `k=31` `6/6` profiles strictly improved (`open_rank1: +1.7702`, `open_rank2: +1.8072`, `open_rank5: +2.1106`; `0/5` pruned).
- **Decisive localization:** Both `t3_c0_full` and `t3_a0_e02` fired early (`9.7e-3`, `4.9e-4`) and are **already satisfied (`≤ 0.0`)** at `k=15 dv = +0.089421`. Closing the remaining `+0.0664` gap requires going beyond 3-layer `dx=2` slabs (4-layer `e_{0,3}`, global `D_7` profile-splitting, or `P_4`).

---

## 3. Program Beta — Detailed Verified Results

### 3.1 `beta_f1c_dyn_unc5/` — Fixed Unconstrained `C_7^3 ⊠ C_5`, `C_7^4 ⊠ C̄_7` `|I|=232`, & `D_dyn(K_1)`
- **Goal A (Unconstrained `C_7^3 ⊠ C_5`):** Caught & fixed two Chunk 11 bugs: (1) `F_0 ⊆ W_0 := N(F_3) \ (N[F_1] ∪ F_2)` (NOT `R(F_1 ∪ F_3)`); (2) clique-cover UB `clq &= N_closed3[v]`. Self-test passed **`3/3`** Chunk 6 PCs at `f0_tested = 1`. Zero-truncation connected tight swaps (`s1..s7`) found `0` hits across `a = 4..7` (`OPEN_NO_WITNESS_FOUND`, heuristic `F_4` completion after exact `(F_1,F_2,F_3)+W_0` filter).
- **Goal B (`C_7^4 ⊠ C̄_7`, `16,807` verts):**
  - Proved exact overlap bound: `F_5 = F_6 ⇒ |I| ≤ 2α(C_7^4) ≤ 230 < 236`, and closed-form slope `h_D([a×5, b×2]) = b + (1/r_0 - 1)a` (`[19×5, 70×2]` `|I|=235` crosses `F1c` at `112.917975`).
  - **`57/57` witnesses `0`-edge verified:** new best **`|I| = 232`** (`4` profiles, top `[41,30,30,30,30,30,41]`, `h_D = 108.765223`), new best **`h_D = 108.988701`** (`|I|=231`, `[48,27,27,27,27,27,48]`, `+0.989` over C11, `lhs = 0.966338`). No `F1c` kill yet.
- **Goal C (`D_dyn(K_1)` soundness):**
  - `D_dyn(K_1) := TH(K̄_1) ∩ {y ≥ 0 : r_0 m(I)^T y ≤ 1 ∀ I ∈ IS(C_7 ⊠ K_1)}` satisfies **`h_{D_dyn(K_1)}(1_81) = φ_{D_dyn(K_1)}(K_1) = 9.0` exact** (`CLARABEL` `9.00000003`, `min_eig = -8.3e-10`), retains `u = (1/9)1_81` (`3 r_0 = 0.920573 < 1`) and `z_cb7` (`r_0 m(I_8)^T z_cb7 = 1.0`), and cuts off Chunk 11's `y_t` (`1.005441 > 1`).
  - **Sharp `k = 2` kill threshold:** knocking `u = (1/9)1_81` out of `D_dyn^(2)(K_1)` requires **`α(C_7^2 ⊠ K_1) ≥ 96`** (vs `9/r_0^2 = 95.5804`). Current bounds: **`90 ≤ α(C_7^2 ⊠ K_1) ≤ 99`**, `α(C_7^2 ⊠ H_1) ∈ [21, 22]` (verified `21`-IS + `88`-IS of `C_7^2 ⊠ K_1`). `α(K_1 ⊠ C̄_7) = 18` exact.

### 3.2 `beta_nonmatrix_asym/` — Families 1–3 & Exact 9-Graph Co-Homomorphism Chain
- **Family 1 (`PROVED` + `REFUTED`):** `ξ_f(C_{2m+1}) = (2m+1)/m`, `ϑ(G) ≤ ϑ^+(G) ≤ ξ_f(Ḡ) ≤ χ̄_f(G)` (`ϑ' = ϑ = ϑ^+` across all 14 Gate v9 graphs), `rk_+(G) = χ̄(G)`, `rk_psd^F(G) = minrk_F(G)` (`G_27` rank-7 lift verified), `ξ_f(C̄_{2m+1}) = (2m+1)/2` (`C_7: 3.5 > ϑ(C_7)`), and 3-moment SDP `ξ_loc(Ḡ) = χ̄_f(G)` on all 9 tested graphs.
- **Family 2 (`PROVED` + `REFUTED`):** `σ_p(G)` fails Gate 1 (`K_2 = 2^{1/p}`, `C_5^2: 7.725 > 5` at `p = ∞`); `β_1 = β_∞ = n - δ` fails `⊠`-submultiplicativity (`C_5^2: 17 > 9`); new `⊠`-submultiplicative `B_p(G) ≥ ϑ(G)` separates strictly **upward** on `H_8` (`B_1 = 3.301694 < B_2 = 3.377579 < B_∞ = 3.792422`, Gamma-tightened); `γ_2^{fit} = 1.0`; stable Schatten-`p` rank fails `α` for all `p > 0`.
- **Family 3 (`PROVED` total chain, `81/81` pairs, `0` time limits):**
  **`K_2 < H_1 < C̄_7 < C_5 < P_6 < H_8 < C_7 < H̄_1 < K_1`**
  (Gamma verified all `36/36` strict links + `α(H_8^2) = 10`, `α(C_5⊠H_8) = 7`, `α(C_7⊠H_8) = 10`, `α(H̄_1^2) = 18` via exact `HiGHS` MILP). Forces co-contraction `φ(H_8) ≤ φ(C_7) < ϑ(H_8)` whenever `φ(C_7) < 3.301694`, plus an independent second complement-sacrifice pair `φ(H_1) φ(H̄_1) = φ(K_1) ≥ 9`.

---

## 4. Non-Blocking Audit Notes
1. Gamma's independent strictly-PD point tightened `B_∞(H_8)` slightly (`3.792422` vs `3.792805`, `diff = -3.84e-4`); monotonicity `B_1 < B_2 < B_∞` and all theorems hold.
2. `alpha_schrijver_scaling/script.py --verify-only` rewrote its own `results.json` deterministically (strict RFC 8259, matched dense checks to `5.68e-14`).
3. Pre-existing untracked `chunk11/alpha_d6_anew_2color/_pricing_{2c,t3}.dylib` noted outside `chunk12/` (left untouched per Chunk 12 isolation).

---

## 5. Proposed Chunk 13 Wave
1. **`Beta-F1c-C72xK1-Killshot`**: Directly attack **`α(C_7^2 ⊠ K_1) ≥ 96`** (razor-sharp window `[90, 99]`, `3,969` verts) + **`α(C_7^2 ⊠ H_1) ∈ [21, 22]`** exact proof — hitting `96` **permanently kills `u = (1/9)1_81` in `D_dyn^(2)(K_1)`!**
2. **`Alpha-Schrijver-D5-Cross-399`**: Continue solo `ρ`-homotopy ADMM on `C_7^5` (`00003`, `00002`, `33333`, `22222`) from saved Chunk 12 checkpoints to cross `ϑ^5 - 2 = 399.9426585` and pin the exact `d = 2..5` exponent of BOTH fixed-support and full-support 2-step drops!
3. **`Alpha-D6-Anew-4Layer-And-Split`**: Go beyond 3-layer `dx=2` slabs — implement 4-layer `e_{0,3}` cuts + global `D_7` 7-layer profile-splitting at `k = 15` (recall `pool_v5` `#1` at `-0.2099` is an isolated `neg8 = 0` outlier vs `#2` at `-2.5228`!).
4. **`Beta-Asym-Spectrum-From-Total-Chain`**: Exploit the proved total chain `K_2 < H_1 < C̄_7 < C_5 < P_6 < H_8 < C_7 < H̄_1 < K_1` and the second sacrifice pair `φ(H_1)φ(H̄_1) ≥ 9` to test **disjoint-union / Kronecker / Strassen asymptotic-spectrum invariants** and higher `C_7^d` / `H_8^d` co-homomorphisms, alongside exact `C_7^4 ⊠ C̄_7` skewed `[19×5, 70×2]` (`|I| = 235`) hunting.
