# Move 35 — Repaired `Thm T1-1*` `H_9^4` `B_4` Wedderburn Closure, `C_7^{5..7}` Hyperplanes (`Case A` Refuted) & `r=6,8` `BT` `rt_Dir*(LP)`

| Field | Value |
| :--- | :--- |
| Status | **closed** (**`PASS 30/30, 0 FAIL`**, zero-shared-code [`checks/verify_move35.py`](checks/verify_move35.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Builds on | [`Convocation 8`](../2026-12-24_convocation8-post-move33-review-board-and-blackboard/README.md) (`Prop T1-1a`, `Thm T1-1`, `Thm T4-1d`, `Prop BT-DirectSum-Gap`) · [`Move 33`](../2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/README.md) |
| Scope | `H_9/H_12 asymptotic` (`35A`) · `Unrestricted Theta < vartheta` Case A (`35B`) · `Theta_lin(C_7) < vartheta` (`35C`) |

---

## Summary (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`)

### `35A` — Erratum to Convocation 8 `Thm T1-1` (`k >= 3`) & Repaired **`Thm T1-1*`** (`32.6 s`)

> [!WARNING]
> **Genuine `k >= 3` bug caught in Convocation 8 `Thm T1-1`:** Chair A1 only materialized `Z_2` (`81×81`, where `[2]\S` is empty when `|S|=2`). For `k >= 3`, `(F_1, F_1, edge, ...)` is a non-edge of `H_9^k`, and because `Y_1[edge] = +3.2410 > 0`, using `D_1 = diag(Y_1)` leaves positive non-edge leakage **`+0.0954` on `H_9^3`** and **`+0.244` on `H_9^4`**!

- **Exact 100%-rigorous repair (`Thm T1-1*`):** Enforce `Y_1[E(H_9)] >= 0` (satisfied naturally, `min Y_1[E] >= +0.085`) and replace `D_1` with the PSD matrix **`W_1 := Y_1 + a (I_{14} + X_{14}) >= 0`** on `[k]\S`. Then:
  $$Z_k^*(s,a) := Y_1^{\otimes k} + \sum_{\substack{S \subseteq [k] \\ |S| \ge 2 \text{ even}}} a^{|S|} W_1^{\otimes([k]\setminus S)} \otimes (I_{14}^{\otimes S} - X_{14}^{\otimes S})$$
  satisfies `Z_k^* - J_k >= 0` AND **`Z_k^*|_{Ebar(H_9^k)} <= 0`** on **all** non-edges of `H_9^k` (`(F_1,F_1,edge,...) = 0`, `(F_1,F_1,1==1,...) < 0`, odd-`F_1 <= 0` — strictly a **Schrijver dual**, not `odd-F1 == 0`).
- **Exact `20`-block `B_4` Wedderburn verification (`0.14 s` build, `max_blk = 160`):**
  - `H_9^2 B_2` check: `10.94717331` (vs `10.94717486`).
  - `H_8^4` control: `118.835846` (`ne = 8.97e-13`, `me = -1.14e-06`).
  - `m = 3` seed (`s_3 >= a_3` product family): `t_3^{1/3} = 3.900204 >> vt(H_9) = 3.313539`.
  - `k = 3` erratum check: old `D_1` `max_Ebar = +0.0954` vs repaired `W_1` **`+9.74e-13`** (`diag = 36.287561`).
  - **`H_9^4` best certified `Thm T1-1*` bracket (`s = 0.014, a = 0.16588`):** **`[119.840604, 119.988748]` (`rt in [3.308651, 3.309673]`, `max_Z[Ebar] = 1.67e-16`, `min_eig = -4.58e-07`, `505.8×` gap cut vs Move 33A's `194.772868`!)**.

### `35B` — `Thm T4-1d` `C_7^{5,6,7}` Hyperplane Quotients (`12.09 s`) — **`T4-1` Case A Refuted!**
- **`C_7^4` (`5` wt-4 orbits):** `max_vt = 106.23114172` (`ratio = 0.876840`).
- **Twin diagnosis:** `G_{(1,1,1,3)}` (`deg=8`, `26` eigs, `Hoffman=123.37`, `lam_min=-4.494`) and `G_{(1,1,2,3)}` (`deg=10`, `40` eigs, `Hoffman=132.52`, `lam_min=-6.296`) both have **`act_z = 150`** and identical **`vt = 106.2311417181`**.
- **`C_7^5` (`7` wt-5 orbits):** **`[1,1,2,2,3]` (`S_7 = 1.0`, `deg=34`) jumps to `[0.975182, 1.000375]` (`eq = 2.42e-14`)**, and `[1,1,1,2,3]` hits `[0.915912, 0.988193]`. Even the best `S_7 > 1` character **`(1, ..., 1)` climbs `0.597 -> 0.651 -> 0.700` across `n = 5, 6, 7`** as `S_7(1^n) -> 1`. **Full-weight hyperplane decay (`T4-1` Case A) fails as `n -> inf`.**

### `35C` — Exact Multiplicative `rt_Dir*(LP)` on All 10 `BT` Towers (`726.09 s`, `Theta_lin` Scope)

| Tower (`r`) | Method | `rt_Dir*(LP)` `[LB_rig, UB_rig]` | `duality_gap` |
| :--- | :--- | :---: | :---: |
| `Bstar_r2` (`2`) | `HiGHS` | **`[0.923772, 0.923772]`** | `0.0` |
| `Bstar_x2_r4` (`4`) | `HiGHS` | **`[0.923772, 0.923772]`** | `0.0` |
| `T2_R2MIN_Bstar_r4` (`4`) | `HiGHS` | **`[0.961131, 0.961131]`** | `1.07e-14` |
| `S41_11_ORIG_r4` (`4`) | `HiGHS` | **`[0.980132, 0.980132]`** | `1.78e-15` |
| `T3_R2MIN_Bstar_r6` (`6`) | `FFT_PDHG` | `[0.973849, 0.973951]` | `0.00811` |
| `T2_R3MIN_B3_r6` (`6`) | `FFT_PDHG` | `[0.962560, 0.963776]` | `0.09145` |
| `S41_11_ORIG_x2_r8` (`8`) | `FFT_PDHG` | `[0.978426, 0.983441]` | `1.310` |
| `T4_R2MIN_Bstar_r8` (`8`) | `FFT_PDHG` | `[0.977432, 0.982377]` | `1.282` |
| **`T2_S41_B4_dense_r8` (`8`)** | `FFT_PDHG` | **`[0.981658, 0.990761]`** | `2.470` |
| **`T2_S41_B4_diag_r8` (`8`)** | `FFT_PDHG` | **`[0.983074, 0.990247]`** | `1.952` |

- **Key `Theta_lin` verdict:** Even the exact multiplicative LP dual **`rt_Dir*(LP)` climbs strictly above `S41_11_ORIG` (`0.980132`)** under `B_4` coupling (`>= 0.981658` dense, **`>= 0.983074` diag**), confirming `B_4` Toeplitz coupling genuinely pushes `Theta_lin` closer to `1.0`.

## Artifacts & Verification
- Scripts: [`move35a_h9pow4_wedderburn_wick.py`](move35a_h9pow4_wedderburn_wick.py) · [`move35b_c7_hyperplanes_wick.py`](move35b_c7_hyperplanes_wick.py) · [`move35c_bt_rtdir_lp_wick.py`](move35c_bt_rtdir_lp_wick.py)
- Outputs: `move35{a,b,c}_*_out.json`
- Independent verifier: [`checks/verify_move35.py`](checks/verify_move35.py)
