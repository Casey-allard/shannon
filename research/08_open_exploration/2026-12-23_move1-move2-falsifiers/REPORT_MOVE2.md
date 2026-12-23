# Move 2 Report — `T2-2` 2-Block Core vs. Full 6-Block Signed-$T$ SDP Probe

**Script:** [`move2_t2_2_signed_t_probe.py`](move2_t2_2_signed_t_probe.py) · **Data:** [`results_move2.json`](results_move2.json)  
**Target Seam:** `S2` ($\times$ `S1` & `S4`)  
**Runtime:** `391.26 s` (`python3 -B -W error`, single-threaded, `CLARABEL` + `SCS` check)  
**Mathematical Verdict (honest reading):** **`S2_COLLAPSE` (strong)** — *note that the script's raw boolean flag printed `S2_BREAKOUT` solely because Variant A at `k = vartheta^3` is trivially infeasible whenever unpinned `k_6blk(C_7^3) = 35.549779 < 36.517283 = vartheta^3`! Similarly, `S4_QH_BONUS=True` reflects only **single-power** `alpha_qc(Q_H) = 4 < vartheta(Q_H)` (not a multiplicative bound on $\Theta(Q_H)$).*

---

## 1. Sub-probe 2a — Graph Sweep (`core` vs. `6-blk` vs. classical $\vartheta_3^{S_3}$)

| Graph | `N` | `m` | `alpha` | $\vartheta$ | `core` | **`6-blk`** | `cl` ($\vartheta_3^{S_3}$) | `core - 6blk` | `6blk / vt` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5` | `5` | `2` | `2` | `2.236068` | `2.000100` | `2.000100` | `2.000100` | `0.000000` | `0.894472` |
| `Cbar_7` | `7` | `2` | `2` | `2.109916` | `2.000100` | `2.000100` | `2.000100` | `0.000000` | `0.947952` |
| `C_5^2` | `25` | `16` | `5` | `5.000000` | `5.000006` | `5.000006` | `5.000006` | `0.000000` | `1.000001` |
| `Circ(45;{1,13})` | `45` | `40` | `19` | `21.432457` | `19.027876` | `19.027838` | `19.027207` | `+3.8e-5` | `0.887805` |
| `Circ(47;{1,13})` | `47` | `42` | `20` | `22.437103` | `20.017888` | `20.017888` | `20.017404` | `0.000000` | `0.892178` |
| `Q_H` | `49` | `22` | `4` | `5.216755` | `4.000214` | `4.000214` | `4.000204` | `0.000000` | `0.766801` |
| `G_27` | `27` | `16` | `6` | `9.000000` | `7.000155` | `7.000155` | `7.000155` | `0.000000` | `0.777795` |

- `P_6` (`N=6, alpha=3, vt=3.000000`) and `H_8` (`N=8, alpha=3, vt=3.301694`) verified as non-VT references.
- `F_del` baseline (`1 + vartheta(G[W])`): `Circ(45;{1,13}): 20.315078`, `Circ(47;{1,13}): 21.298464` — both strictly above `6-blk` (`19.0278`, `20.0179`), showing `6-blk` is substantially tighter than single-vertex conditioning on small circulants (yet hits nearly exact $\alpha$ because `n` is small).
- **Important `Q_H` honesty note:** `k_6blk(Q_H) = 4.000214` recovers **single-power** $\alpha_{qc}(Q_H) = 4$ (matching $\alpha(Q_H) = 4$, beating $\vartheta(Q_H) = 5.216755$ by `23.3%`). It does **NOT** bound $\Theta(Q_H)$ unless it persists multiplicatively on $Q_H^{\boxtimes k}$ (`k >= 2`, note $\alpha(Q_H^2) = 21$).

---

## 2. Sub-probe 2b — Continuous `C_7^2` & `C_7^3` Optima + Full `d=3` Dual Block Dump

*(Resolves the `exp211` summary-only caveat completely!)*

| Power | `N` | `m` | `n_p, n_t` | $\vartheta^d$ | `core` | **`6-blk`** | `cl` ($\vartheta_3^{S_3}$) | Deficit (`6-blk`) | Deficit (`cl`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`d = 2`** | `49` | `40` | `7, 35` | `11.006916` | **`10.302820`** | **`10.302820`** | `10.261135` | **`6.3968%`** | `6.7756%` |
| **`d = 3`** | `343` | `316` | `16, 406` | `36.517283` | **`35.549779`** | **`35.549779`** | `35.426476` | **`2.6494%`** | `2.9871%` |

- **Continuous deficit ratio `r_{2->3}`:**
  - `core` = `6-blk` = **`0.414179`** (decaying **faster** than `3/7 = 0.428571` and far below A1's `0.5828`!)
  - `classical theta_3^{S_3}` = **`0.440861`**
  - Difference `core - 6blk`: **`0.000000`** at both `d = 2` and `d = 3`!
- **Full `d = 3, k = 36` Dual Dump (`6-blk`, `CLARABEL`, `sum_of_dual_traces = 1.00000000027`, `full_const_check = -2.812297e-7`, `margin = -2.812302e-7`):**
  - `Z_a_L1 = 1.255644e-3`, `Y1_trace = 9.987443e-1`, `Y1_frob = 3.851474e-1`
  - `lam_sum = -1.352109e-3`, `lam_row in [-0.514537, +0.149863]` (`||lam_row||_2 = 0.666189`)
  - **`Z_b_L1 = 2.59e-9`** (ZERO), **`Y2_frob = 4.00e-9`** (ZERO), **`Y3_frob = 4.38e-11`** (ZERO), **`Y4_frob = 4.05e-12`** (ZERO)!
  - `core` margin at `k = 36` (`-2.812301e-7`) matches `6-blk` (`-2.812302e-7`) to **6+ significant digits**.
  - **Conclusion:** Both `exp206` ($d=2$) and `exp211` ($d=3$) collapse **100%** to the 2-block signed-$T$ core `(M_a, G_1, lam_sum, lam_row)` of classical $\vartheta_3^{S_3}$!
- **SCS cross-check caveat:** At `k* - 0.005`, `SCS` gave `margin = +1.904e-8` (`feas=True`); at `k* + 0.005`, `SCS` (`eps=1e-7`) returned `margin = +9.385e-9` (tolerance noise around zero — see independent verifier `checks/verify_move1_move2.py` for exact `CLARABEL` Lagrangian primal/dual residual checks at `k* ± 0.05` and `k=36`).

---

## 3. Sub-probe 2c — Variant A (`u_1`-Face Pin at $k = \vartheta^d$)

| Test | `3-blk` (`M_a, G_1, G_2, B_0=0`) | `6-blk` (`+M_b, G_3, G_4`) | Note |
|---|---|---|---|
| `ctrl C_5^2, k=5` | `feas=True (-3.060e-11)` | `feas=True` | Calibration PASS |
| `ctrl G_27, k=9` | `feas=False (-9.259e-4)` | `feas=False` | Positive control PASS |
| `C_7^2, k=vt^2` | `feas=False (-6.740e-5)` | `feas=False` | Unpinned `k_6blk = 10.303 < 11.007` |
| `C_7^3, k=vt^3` | `feas=False (-5.945e-7)` | `feas=False` | Unpinned `k_6blk = 35.550 < 36.517` |

**Honest takeaway:** Because unpinned `k_6blk` is already below $\vartheta^d$ at $d = 2, 3$, infeasibility of Variant A at $k = \vartheta^d$ does **not** prove an independent `u_1`-face obstruction — its margin decays from `-6.74e-5` (`d=2`) to `-5.95e-7` (`d=3`) (`0.0088×`!).

## 4. What Move 2 Decides for Move 3
- **Bucket 49 (`exp206` / `exp211`) is decisively a finite-power shadow of classical $\vartheta_3^{S_3}$:** `Z_b, Y_2, Y_3, Y_4` are zero at both `d=2` and `d=3`, `core == 6blk` identically on `C_7^2, C_7^3, Q_H, G_27, Circ47`, and the continuous deficit shrinks by **`r_{2->3} = 0.4142 < 3/7 = 0.4286`**.
- **Focus shifts cleanly away from `exp206`/`exp211` signed-$T$ lifts** and onto **(a) Move 1's surprising `PASS` on `T2-1` (`R_conv_J`!)**, **(b) non-periodic `JSR` / `Q_H^k` (`k >= 2`)**, and **(c) `S3` brand-new non-PSD/non-rank functionals** (while flagging a future `d=4` `C_7^4` check on `wick` only if someone needs the third ratio `r_{3->4}`).
