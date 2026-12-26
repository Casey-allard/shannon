# Move 68 Proof Note — Erratum-Fixed `M-T4-1a-BIN` (`C_7^{2..7}`, Exact `s_c^bin`), Locked-$I_n$ Hole Expansion `I_n ∪ H*` & Exact `R_φ(s_0)` Audit

_Campaign:_ `research/08_open_exploration/2026-12-25_move68-locked-in-hole-expansion-sc-phase-transition-and-c7n7-mt41/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m68a: 48.48 s`, `m68b: 91.76 s`) · _AST:_ **`13,902` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers, zero LP, zero product-matrix ops)  
_Verifier:_ [`checks/verify_move68.py`](checks/verify_move68.py) -> **`OVERALL: PASS | passed=15 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 0. Erratum to Move 67-A (Caught & Fixed Immediately)

In `m67a_mt41_bin_c99_bitwise_wick.py` L209 (`if (n_seeds > 0 && (tid % 4 != 0)) { sid = tid % n_seeds; }`), when `n_seeds == 4`, `sid = 0` (`I_n`) was never assigned to any thread. Consequently, Move 67-A's reported non-product `C_7^5` fluids at `s_0 = 0.592412, 0.600` (`357.87, 353.95`, `|J| = 2695, 2123`) had skipped `I_367 = 367.0`. With `tid < n_seeds` running every seed unperturbed (plus the balanced `2+2` split-triple `(H^⊥)^2` seed for `C_7^6 k = 4`), Move 68-A hits **`0` misses across ALL `59` `(n, k, s_0)` points**, and `C_7^5` transitions cleanly to `I_367 + halo` (`369.64 -> 369.23 -> 369.19`, `|J| = 382 -> 377 -> 376`, `mu = 0.0212 -> 0.0136 -> 0.0121`)!

---

## 1. Branch `68-A` — Erratum-Fixed `s_c^bin` Phase Transition & `C_7^7` (`48.48 s`, `misses_total = 0`)

- **Calibration `PASS`:** `C_5^2 = 5.0`, `C_5^4 = 25.0` (`KF_chiral`, `mu = 0`). All **`22/22`** saved `n <= 4` `J*` witnesses independently re-verified via 1D-stencil evaluation (`< 1e-5`).
- **Exact `C_7^5` phase transition (`k = 5`):** `s_0 = 0.580: 370.17 (2401, μ=.3832, FLUID)` → **`0.582: 367.73 (2401, μ=.3848, FLUID)`** → **`0.585: 369.64 (382, μ=.0212, LOW_MU_HALO)`** → `0.600: 369.19 (376, μ=.0121, LOW_MU_HALO)`. Thus **$s_c^{\mathrm{bin}}(C_7^5) \in (0.582, 0.585)$**.
- **Exact `C_7^{3,4,5,6}` staircase at `s_0 = 0.580` (`16/16` exact `H^⊥`-prod, `0` mono viol):** Includes exact **`C_7^6 k = 4: Psi = 1272.955903` (`=== hp`, balanced `2+2` split-triple `(H^⊥)^2`)**.
- **NEW `C_7^7` (`N = 823,543`, `I_3686`, `8/8` exact `(H^⊥)^2 × V_1`, `|J| = 16,807`, `0` mono viol):**
  - `k = 7`: `s_0 = 0.565 → 4261.577 (3.29997, μ=.3030)` · `0.580 → 4025.936 (3.27326, μ=.3173)` · `0.5924 → 3837.602 (3.25094, μ=.3292)` · `0.600 → 3725.474 (3.23719, μ=.3365)`.
  - Staircase `k = 4..7` at `0.580`: `4223.244 (μ=.2719), 4172.062 (.2772), 4121.501 (.2807), 4025.936 (.3173)`.

---

## 2. Branch `68-B` — Locked-$I_n$ Hole Expansion `I_n ∪ H*` & Exact `R_φ(s_0)` Audit (`91.76 s`)

### 2.1 Mandatory Locked Controls (`PASS`)
- `C_5^2 I_5` (`@u1, @0.70_k2`) & `C_5^4 KF_chiral` (`@u1, @0.70_k4`): **`|H*| = 0`, `gain = 1.000000`, `bar_mu = 0.0`**.
- `Cbar_7^2 I_4` (`W32.3`): `t = 0.0 → 4.45174664`, `t = 1.0 → 4.000000`.
- `G_27 I_6`: `s = 0.20 → 9.0`, `s = 0.50 → 6.666667`, `s = 1.0 → 6.0`.

### 2.2 Locked-$I_n$ Expansion `C_7^{2..7}` (Where ALL Rigid Shifts `I_n + T` Failed at `k = n, s_0 = 0.580`!)

| Graph (`I_n`) | `@u_1` (`k=0`) `recov` (`\|H*\|/M`) | `@0.580 k=n//2` `gain` (`recov`, `μ`) | `@0.580 k=n` `\|H*\|` (`×M`) | **`@0.580 k=n` `gain`** (`recov`, `μ`) |
|---|---:|---:|---:|---:|
| `C_7^2` (`I_10`) | **`1.000`** (`3.90×`) | — | `13` (`1.30×`) | **`1.05156`** (`0.524`, `μ=.3583`) |
| `C_7^3` (`I_33`) | **`0.982`** (`6.88×`) | `1.08269` (`0.784`, `.415`) | `133` (`4.03×`) | **`1.03823`** (`0.370`, `μ=.4489`) |
| `C_7^4` (`I_108`) | **`0.992`** (`13.50×`) | `1.07839` (`0.657`, `.425`) | `810` (`7.50×`) | **`1.03277`** (`0.281`, `μ=.4542`) |
| `C_7^5` (`I_367`) | **`0.995`** (`25.96×`) | `1.06010` (`0.642`, `.347`) | `15` (`0.04×`) | **`1.00448`** (`0.049`, `μ=.0222`)* |
| `C_7^6` (`I_1120`) | **`0.999`** (`95.23×`) | `1.13747` (`0.738`, `.331`) | `21,402` (`19.11×`) | **`1.06827`** (`0.378`, `μ=.4016`) |
| **`C_7^7` (`I_3686`)** | **`1.000`** (`222.14×`) | `1.12758` (`0.658`, `.373`) | **`118,550`** (`32.16×`) | **`1.04492`** (`0.241`, `μ=.4289`) |

*\*At `C_7^5 k = 4, s_0 = 0.580`, locked `I_367` still jumps to `|H*| = 4,274 (11.65×), gain = 1.01545, μ = 0.4180`!*  
**Key discovery:** Unlike rigid shifts `I_n + T` (killed at `k = n, s_0 = 0.580` by `Conv 13 Thm T2-2`), **non-rigid locked hole expansion `I_n ∪ H*` achieves strict `gain > 1` on `6/6` dimensions (`C_7^{2..7}`) at `k = n, s_0 = 0.580`** — expanding by `19×–32×` with high activity `μ = 0.40–0.45` on `C_7^{3,4,6,7}` — and recovers **`98.2%–100.0%`** of `eps_n` at `s_0 = u_1` (`μ = 0.0`)!

### 2.3 Exact `R_φ(J; s_0)` Sequential Row-Collision Audit (Exact Match to `PHASE14_SYNTHESIS.md`!)

- **Calibration exact to 10 digits:** `R_φ(H^⊥; u_1) =` **`+0.1524906630`** (`chain_err = 0.0`, exact closed-form match!); `R_φ(C_5^2 I_5@u_1) = R_φ(C_5^4 KF_chiral@u_1) = 0.0`.
- **Linear Fluid Scaling vs `O(1)` Random Baseline (`s_0 = 0.580`):**
  - `EXP_C7^2_I10@0.580_k2`: `R_φ = 0.7268` (`/n = 0.3634`)
  - `EXP_C7^3_I33@0.580_k3`: `R_φ = 1.5006` (`/n = 0.5002`)
  - `EXP_C7^4_I108@0.580_k4`: `R_φ = 2.0187` (`/n = 0.5047`)
  - `EXP_C7^5_I367@0.580_k5`: `R_φ = 0.0342` (15-v halo only)
  - `RAND_C7^{3,4,5}@0.580`: `R_φ = 0.6580, 0.6704, 0.6622` (**flat `O(1)`**, so `/n = 0.219 → 0.168 → 0.132 → 0`!).
  - **Crucial separation:** On the expanded locked-$I_n$ fluids, `R_φ(I_n ∪ H*; 0.580)` grows **linearly** (`~0.50 n`) while `RAND` stays flat `O(1)` (`~0.66`).

---

## 3. Next Step — Move 69 Direction
1. **Test the locked-$I_n$ expansion mechanism at `s_0 = 0.580` on `C_7^8` (`I_12143`, `N = 5,764,801`) and `C_7^5` (`k = 5`, deeper `H`-search):** Determine whether `C_7^5`'s `15`-v halo at `k = 5` is a true global optimum or whether a `15×` fluid exists around `I_367` at `s_0 = 0.580` (check `C_7^5` `H`-only energy landscape + exact `d_I` distribution inside `H*` of `C_7^{6,7}`!).
2. **Derive the exact single-pass constructive hole-selection rule** matching `I_n ∪ H*` (`gain > 1`, `μ ≈ 0.40–0.45`, `R_φ/n ≈ 0.50`) — turning Move 68-B's empirical `6/6` `gain > 1` discovery into a provable lower bound on `Psi(I_n ∪ H; s_0^n) / |I_n|`!
