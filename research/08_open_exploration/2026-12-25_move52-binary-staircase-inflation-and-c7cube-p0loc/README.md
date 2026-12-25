# Move 52 — Binary-Subset Staircase `M-T4-1-BIN` (`52-A`), Multi-Shift Binary Inflation `I + T` (`52-B`), and `B_3`-Reduced `C_7^3 / Cbar_7^3 / C_5^3` `[EXT-CONIC]` `P_0`-Loc Audit (`52-C`)

| Field | Value |
| :--- | :--- |
| **Status** | **closed — `OVERALL: PASS | passed=22 failed=[]`** (`22,882` AST nodes, `0` zero-matmul violations, `WICK_CLEAN`) |
| **Date** | 2026-12-25 |
| **Seams** | **`S1`** (`M-T4-1-BIN` binary staircase & `I + T` hypercube inflation) · **`S1×S2`** (`B_3`-reduced `P_0`-localizing binary `m_3^{qc}(s)` scaling audit) |
| **Corridor** | **Unchanged** (both `<` and `=` remain open): `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ |
| **Compute** | `52-A` (`109.2s`) & `52-B` (`17.9s`): `wick` 32c CPU, pure zero-matmul C99/OpenMP (`uint8`/1D stencils/radix-7 DFT), zero conic solvers. `52-C` (`1096.0s`): local 1t `[EXT-CONIC]` `CLARABEL 0.11.1` (`chordal_decomposition_enable=False`, fixed-$k$ `S29-A1.5` diagnostic only). |
| **Proof note** | [`PROOF_NOTE_BIN_T41.md`](PROOF_NOTE_BIN_T41.md) |
| **Verifier** | [`checks/verify_move52.py`](checks/verify_move52.py) — **`OVERALL: PASS | passed=22 failed=[]`** |

## Broken Assumptions vs Move 51

1. **`52-A` (`M-T4-1-BIN`):** Breaks Move 51-C's `s_0 = 0.580` fractional `p_2^*` fluid mask (`3.29216 >> C23`) by restricting the 4-line kink-safe `M-T4-1a` staircase to nonempty **binary subsets** $\emptyset \neq J \subseteq V^n$ (`C_7^2(0.580)` drops to `3.24702 < C23`!).
2. **`52-B` (`I + T`):** Breaks 1-point `P_x` locality (`T1-C3-U` / `Bucket 50` / `CYCLE17 17-B3`) via exact pairwise disjointness of `{I + t : t in T}` for every $T \subseteq \{0, 1\}^n$ and exact Parseval damping decomposition.
3. **`52-C` (`B_3`-reduced `C_7^3` `P_0`-loc):** Tests whether Move 51-D's binary `P_0`-localizing relaxation (`10.7687 < 10.8383` at `d = 2, s = 0.580`) amplifies or dilutes (`S29-A1.5`) from `d = 2` to `d = 3`.

## Key Verified Results

### 1. `52-A` — Product-Monotonic Binary Staircase `M-T4-1-BIN` ([`m52a_binary_staircase_wick.py`](m52a_binary_staircase_wick.py))
- **Calibration `PASS`:** `C_5^2 I_5`, `p = 1 KF_chiral`, and `p = 1 I_3^{ch}(f)` give `Psi == vt_5^n` and `bar_mu == 0.0` identically; `Cbar_7^2`: `4.451747 -> 4.000000`; `G_27`: `9.0 -> 7.4074 (|J|=10) -> 6.0`.
- **Staircase (`0` monotonicity violations, `35/35` `M-T4-1a-BIN` `ineq_ok = True`, `16/16` independent `J*` witness checks):**
  - At `s_0 = 0.580`, **`C_7^5`** hits `|J| = 382` (`mu = 0.0204`) at `k = 5`, **yet** `k = 3, 4` sit deep in the high-activity binary fluid (`mu = 0.3436 / 0.3530`, **`B_half = 0.1434`**; **`C_7^6`**: `B_half = 0.1445`, `k = 3, 4` `mu = 0.3418 / 0.3509`, `k = 5` `mu = 0.0475`, `k = 6` `mu = 0.1266`).
  - `kappa_bin`: `C_7^{2..6} = [1.981, 1.927, 1.568, 5.225, 3.268]` vs `C_5^{3,5}` defects `[3.548, 3.673]`. (`C_7^5`'s `s_c_bin = 0.650` is a `5`-vertex halo `|J|=372, mu=0.0058`, not a bulk fluid.)

### 2. `52-B` — Exact Multi-Shift Binary Inflation `I + T` ([`m52b_binary_inflation_wick.py`](m52b_binary_inflation_wick.py))
- **Controls `PASS`:** `C_5^2`, `p = 1 KF_chiral`, `p = 1 I_3^{ch}(f)` give **`max_gain = 1.000000`** identically across all `(s_0, k, T)`. (`C_5^3 / C_5^5` defects: `max_gain = 1.0379`.)
- **`C_7^{1..8}` at `s = u_1`, `T_all = {0, 1}^n`:** `gain = [1.0390, 1.0565, 1.0735, 1.0925, 1.0813, 1.1567, 1.1443, 1.1610]`, recovering **`74%–86%`** of the full log-gap `eps_n` across `C_7^{3..8}` (`ln(g)/n = 0.0156–0.0243` vs `eps_n = 0.0182–0.0291`, vs `33%` on `C_5^5` defects!).
- **Exact radix-7 DFT split (`0.580^{n//2} T_right`):** negative-sign mixed modes (`doth`) dominate active negative modes (`daneg`) by `3×–5×` (`C_7^7: dB0=-2.30e-6, daneg=+8.85e-6, doth=-2.69e-5`; `gain = 1.0811`).

### 3. `52-C` — `[EXT-CONIC]` `B_3`-Reduced `P_0`-Localizing Binary `m_3^{qc}(s)` ([`m52c_b3_p0loc_c7cube_wick.py`](m52c_b3_p0loc_c7cube_wick.py))
*`CLARABEL 0.11.1`, `chordal_decomposition_enable=False`, fixed-$k$ `S29-A1.5` diagnostic only. `10` real orthogonal `B_3` irreps (`sum d_r^2 = 48`, `563` vars, `max_blk = 30`, `ortho = 4.44e-16`), `B_2` `C_7^2` cross-checked vs Move 51-D to `[2e-7, 5e-7, 6e-7]`.*

| Graph | `s = u_1` / `t = 0` | Midpoint | `s = 1.00` / `t = 1` | Hard-Zero `alpha_ub` |
| :--- | ---: | ---: | ---: | ---: |
| **`C_5^3`** (`alpha=10, vt^3=11.1803`) | `11.18034` | `0.65: 11.02720` | `10.91164` | `10.91234` |
| **`Cbar_7^3`** *(aniso, `alpha=8, vt^3=9.3928`)* | `9.39281` | `0.25: 9.05554` | `8.98745` | `8.94770` |
| **`C_7^3`** (`alpha=33, B49=35, core=35.55, vt^3=36.5173`) | `36.51728` | `0.58: 36.00340` (`root 3.30203`) | `35.12514` (`root 3.27496`) | **`35.12596`** |

**Honest `d = 2 -> 3` scaling verdict (`S29-A1.5` confirmed):** `C_7^3` beats `core_NPA2 = 35.5498` (`35.1251`), **yet** `Psi_3^{qc}(s)^{1/3}` rises strictly above `Psi_2^{qc}(s)^{1/2}` at every `s > u_1` (`0.56: +0.00301, r_{2->3}=0.8861`; `0.58: +0.02047, r=0.6501`; `0.60: +0.03228, r=0.5995`; `1.00: +0.07218, r=0.5602 < 1.0`). Do **not** blindly scale fixed-level binary `P_0`-loc to `d = 4`.

## Next Open Target
Prove that every binary independent set sequence $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ ($\varepsilon_n \to 0$) admits a proportional shift subset $T \subseteq \{0, 1\}^n$ (or batch invasion) yielding a non-vanishing exponential inflation rate $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \ge c > 0$ — feeding directly into the verified `M-T4-1a-BIN` staircase!
