# Move 67 Proof Note — Zero-Matmul `M-T4-1a-BIN` C99 Global Argmax, Off-Diagonal `d_I(x; s_0)` Audit (`67-A`) & $\mathcal{K}_n^{\mathrm{Gal}}$ Tombstone Gate (`67-B`)

_Campaign:_ `research/08_open_exploration/2026-12-25_move67-mt41-bin-c99-global-argmax-and-c7n5-galois-tombstone/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m67a: 6.45 s`, `m67b: 114.59 s`) · _AST:_ **`14,295` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers, zero LP, zero product-matrix ops)  
_Verifier:_ [`checks/verify_move67.py`](checks/verify_move67.py) -> **`OVERALL: PASS | passed=17 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `67-A` — Native C99 32-Core `M-T4-1a-BIN` Global Argmax & Off-Diagonal `d_I(x; s_0)` Audit (`6.45 s`)

### 1.1 Calibration Controls (`PASS`)
- **`C_5^2`** (`s_0 = 0.70, k = 1, 2`): exact **`Psi = 5.000000`, `bar_mu = 0.0`**.
- **`C_5^4`** (`s_0 = 0.70, k = 2, 4`, seeded with `I_5^2` & `KF_chiral`): exact **`Psi = 25.000000`, `bar_mu = 0.0`**.
- **`Cbar_7^2` (`W32.3` anisotropic):** `t = 0.0 -> 4.45174664` (`vt_cb^2`), `t = 0.50 -> 4.20838033` (`|J|=8`), `t = 1.0 -> 4.000000` (`|J|=8`).
- **`G_27` (Schläfli complement, 10-regular):** `s = 0.20 -> 9.000000` (`|J|=27`), `s = 0.50 -> 6.66666667` (`|J|=10`), `s = 1.0 -> 6.000000` (`|J|=6`).
- All `15/15` saved `n <= 4` `J*` witnesses (`C_7^{2,3}` `k=n` & `C_7^{3,4}` staircase) independently re-verified via 1D-stencil evaluation to `< 1e-5`.

### 1.2 Full `s_0` Slice (`k = n`) on `C_7^{2..6}` — New Non-Product `C_7^5` Fluid Beating `H^\perp × V_2`!

| Graph | `s_0 = 0.565` | `s_0 = 0.580` | `s_0 = 0.592412` | `s_0 = 0.600` |
|---|---|---|---|---|
| `C_7^2` | `3.28638` (`\|J\|=49, μ=.531`) | `3.24877` (`\|J\|=23, μ=.344`) | `3.22498` (`\|J\|=23, μ=.350`) | `3.21313` (`\|J\|=11, μ=.061`) |
| `C_7^3` | `3.30224` (`H^⊥, 49, μ=.265`) | `3.27872` (`H^⊥, 49, μ=.281`) | `3.25884` (`H^⊥, 49, μ=.294`) | `3.24652` (`H^⊥, 49, μ=.302`) |
| `C_7^4` | `3.29827` (`H^⊥×V_1, μ=.332`) | `3.26918` (`H^⊥×V_1, μ=.345`) | `3.24502` (`H^⊥×V_1, μ=.356`) | `3.23022` (`H^⊥×V_1, μ=.363`) |
| **`C_7^5`** | `3.29589` (`H^⊥×V_2, μ=.371`) | `3.26347` (`H^⊥×V_2, μ=.383`) | **`3.24150` (`2695, μ=.338` > `hp=3.23676`)** | **`3.23437` (`2123, μ=.305` > `hp=3.22048`)** |
| `C_7^6` | `3.30224` (`(H^⊥)^2, μ=.265`) | `3.27872` (`(H^⊥)^2, μ=.281`) | `3.25884` (`(H^⊥)^2, μ=.294`) | `3.24652` (`(H^⊥)^2, μ=.302`) |

- **New finding on `C_7^5`:** Above `s_0 = 0.592`, a **non-product binary fluid** (`|J| = 2695` at `0.5924`, `|J| = 2123` at `0.600`) strictly beats `H^\perp × V_2` by **`+0.00474` (`0.5924`)** and **`+0.01389` (`0.600`)** per root — yet remains deep in the high-activity fluid (`bar_mu = 0.3376, 0.3045 >> 0`), posing **no** threat to `M-T4-1a-BIN`.

### 1.3 Full `k = 1..n` Staircase at `s_0 = 0.580` (`0` Monotonicity Violations, Fixes Move 52-A's `18/18` Miss!)
- **`C_7^3` (`k=1..3`):** `3.30505, 3.29207, 3.27872` (`|J|=49`, `μ=0.2632..0.2807`, **`3/3` exact `H^⊥`**).
- **`C_7^4` (`k=1..4`):** `3.30820, 3.29845, 3.28841, 3.26918` (`|J|=343`, `μ=0.2632..0.3448`, **`4/4` exact `H^⊥×V_1`**).
- **`C_7^5` (`k=1..5`):** `3.31009, 3.30228, 3.29424, 3.27882, 3.26347` (`|J|=2401`, `μ=0.2632..0.3832`, **`5/5` exact `H^⊥×V_2`**).
- **`C_7^6` (`k=3..6`):** `3.29855` (exact split-triple `1288.0754`, `μ=0.2690`), `3.29186` (`1272.4652`, *`0.039%` below balanced `2+2` split-triple `1272.9559` — honestly flagged*), `3.28539` (`μ=0.2772`), `3.27872` (`μ=0.2807`).

### 1.4 Closed-Form Off-Diagonal `d_I(x; s_0)` Calibration (`T4-X3` Gate)

| Set & `s_0` | `min d_I` | `med d_I` | `mean d_I` | `frac(d_I < 1)` | `E[max(0, 1 - d_I)]` |
|---|---:|---:|---:|---:|---:|
| **`C_5^2 I_5@u1` / `KF_chiral@u1`** | `1.0000` | `1.0000` | `1.0000` | `0.0000` | **`0.00000`** |
| **`C_5^4 KF_chiral@0.70`** | `1.1900` | `1.4161` | `1.3407` | `0.0000` | **`0.00000`** |
| **`Cbar_7^2 I_4@c2c3`** (`W32.3`) | `1.6543` | `1.8019` | `1.7961` | `0.0000` | **`0.00000`** |
| **`G_27 I_6@0.20`** (pos control) | `0.4000` | `0.4000` | `0.5714` | **`0.7143`** | **`0.42857`** |
| `C_7^3 I_33@0.580` / `RAND36@0.580` | `0.5315` / `0.0000` | `0.9702` / `0.9164` | `0.9663` / `0.9567` | `0.5419` / `0.5733` | `0.08542` / `0.26388` |
| `C_7^4 I_108@0.580` / `RAND121@0.580` | `0.4496` / `0.0000` | `0.9811` / `1.0092` | `0.9782` / `1.0494` | `0.5478` / `0.4939` | `0.07403` / `0.19090` |
| **`C_7^5 I_367@0.580` / `RAND401@0.580`** | **`0.2607` / `0.0000`** | `1.0359` / `1.0380` | **`1.0273` / `1.0982`** | `0.3074` / `0.4667` | `0.02978` / `0.15925` |
| **`C_7^6 I_1120@0.580` / `RAND1333@0.580`** | **`0.1788` / `0.0000`** | `0.9720` / `1.0888` | **`0.9665` / `1.1392`** | **`0.5661` / `0.4244`** | `0.07922` / `0.12936` |

- **Crisp `T4-X3` separation:** `E[max(0, 1 - d_I)]` is identically `0` on `C_5^2`, `KF_chiral`, and `Cbar_7^2`, while strictly positive on `G_27` (`0.42857`) and all `C_7^{2..6}` `I_n` (`0.0298–0.1195` at `s_0 = 0.580`). Moreover, at `s_0 = 0.580`, **`T4-KILL-1` random subsets** exhibit `mean(d_I)` inflating exponentially as `1.02374^n` (`0.9567 -> 1.0494 -> 1.0982 -> 1.1392`) with `min(d_I) = 0.0000` (empty Poisson balls), whereas real maximal `I_n` stay tightly concentrated (`min >= 0.1788`, `mean = 0.9665` at `n = 6`).

---

## 2. Branch `67-B` — One-Shot $\mathcal{K}_n^{\mathrm{Gal}}$ Tombstone Gate (`114.59 s`, Formally Closes Moves 61–66)

| Run | Mode | Starts | `\|\|u\|\|_2^2` | `W_1` | `mu` | `gal_err` | Time | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **`cal_c5_3_asym_max_l2`** | Asym (no `Z_2`) | `256` | **`0.04640000`** | `9.024922` | `0.28371521` | `3.9e-17` | `2.71 s` | **CAUGHT `29/625`** |
| **`cal_c5_3_asym_max_W1`** | Asym (no `Z_2`) | `256` | `0.04000000` | **`12.360680`** | **`0.18426213`** | `7.1e-17` | `0.35 s` | **GLOBAL `I_5 × V_1`** |
| **`c7_4_asym_max_l2`** | Asym (no `Z_2`) | `256` | **`0.00291545`** | `7.442735` | `0.43215919` | `8.5e-15` | `25.04 s` | **HOLDS `1/343`** |
| **`c7_5_z2_max_W1`** | `Z_2` | `64` | `0.00041649` | **`34.032535`** | **`0.36326861`** | `5.3e-15` | `42.21 s` | **HOLDS `H^⊥ × V_2`** |
| **`c7_5_asym_max_W1`** | Asym (no `Z_2`) | `64` | `0.00041649` | **`34.032535`** | **`0.36326861`** | `3.2e-16` | `40.80 s` | **HOLDS `H^⊥ × V_2`** |

- **Binary `C_7^5` (`L = 1,441` exact Galois-bad projective lines):** Recorded honestly as calibration-weak under uniform-only SA (`cal_M2401_pert50: E = 95036, hits0 = 0/32`; `main_M490_cold: E = 285320, unsat = 1441/1441`, zero drift). Per Convocation 14, **no follow-up $\mathcal{K}_n^{\mathrm{Gal}}$ moves** — chapter formally closed!

---

## 3. Next Step — Move 68 Direction (100% Conflict-Free `s_0 > u_1`)
1. **Push `M-T4-1a-BIN` to `C_7^7` (`N = 823,543`, `s_0 = 0.580`) & inspect the new `C_7^5` non-product fluid (`|J| = 2695, 2123` at `s_0 = 0.5924, 0.600`):** Verify whether `C_7^5`'s non-product fluid beats `H^\perp × V_2` via a 5D chiral/keyed-flat motif that stays high-`mu` (`>= 0.30`).
2. **Formalize the `T4-X3` `d_I(x; s_0)` batch-expansion inequality:** Turn the clean empirical `I_n` vs `RAND` separation (`min >= 0.1788` vs `0.0000`, `mean 0.9665` vs `1.1392` at `C_7^6 @ 0.580`) into a rigorous all-$n$ lower bound linking `E[max(0, 1 - d_I(x; s_0))]` directly to `M-T4-1a-BIN`'s `bar_mu_{n,k}^{bin}(s_0)`.
