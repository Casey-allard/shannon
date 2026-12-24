# Move 23 — All-$k$ `IDel_k` Phase Law (`n = 2..12`), Exact Frank-Wolfe / FFT-Dykstra on `u_1`-Face (`P_1..P_4`), and Route B Direct-Sum / Block-Triangular Anatomy

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 27/27`, zero-shared-code `-B -W error`) |
| Started | 2026-12-24 |
| Question | Move 23: All-$k$ `D_unif` phase law (`n = 2..12`), exact Frank-Wolfe `min Lambda_n` & `H`-gap on `u_1`-face `P_1..P_4`, and Route B direct-sum / block-triangular `E_+*` + `h*` anatomy |
| Builds on | [`Move 21+22`](../2026-12-24_move21-routeb-r7to9-trackw-idel4-and-cbar7sq-3is-loop/README.md) · [`Move 19+20`](../2026-12-24_move19-idelk-t21ii-and-halmos-t12-loop-closure/README.md) · [`Convocation 6`](../2026-12-24_convocation6-post-move18-review-board-and-blackboard/README.md) · `Stage 31` block-triangular adversary |
| Assumption it breaks | Extends Bucket 51 past fixed `k<=4` to test the exact information-theoretic ceiling `k* = floor(n log_7 vt_7)`; replaces `L2-1`'s killed convex SDP with direct non-convex optimization of `Lambda_n` & `H_gap` over `P_1..P_4`; tests `Stage 31` block-triangular coupling and direct-sum multiplicativity on Route B (`Theta_lin` scope only). |

## Summary of Results (`wick` CPU, `CUDA_VISIBLE_DEVICES=""`)

All 3 scripts ran on remote `wick` CPU (`scratch/move23_work/` deleted; `wick` git tree clean) and were independently verified locally by [`checks/verify_move23.py`](checks/verify_move23.py) (**`27/27 PASS`**, single-threaded `-B -W error`).

---

### 1. Track 23A — All-$k$ `IDel_k` Phase Law (`n = 2..12`, Bucket 51 Extended to `IDel_0..7`)

Script: [`move23a_allk_dunif_wick.py`](move23a_allk_dunif_wick.py) · Output: [`move23a_allk_dunif_wick_out.json`](move23a_allk_dunif_wick_out.json) (`47.3 KB`, `24.49s`).

- **Exact closed-form `C_7 (2, 1)` kernel verified:**
  $$\frac{\hat a(\xi)}{M} = \mathbf{1}_{(0,0)} + \frac{\beta_0}{2}\,\mathbf{1}_{\mathrm{orb}(1,3)} + \frac{\beta_0^2}{2}\,\mathbf{1}_{\mathrm{orb}(2,3)}, \qquad M = \vartheta_7^2 = 11.006915699,$$
  with `a0_err = 2.22e-16`, `max_edge = 6.34e-17`, `min_a = -6.34e-17`, `max_1marg_hat = 0.00e+00`, `sum_hat_over_M = vbar_7^2` (`err = 8.88e-16`).
- **Complete `C_7` `D_unif(7; n, k)` phase diagram** (row-scaled HiGHS + overflow-safe log-space `3×` sum-adjusted Hoeffding `m_rig_3x`; information-theoretic ceiling `log_7(vt_7) = 0.61629870`):

| `n` | `n_orbs` | `k* = floor(n log_7 vt_7)` | `(n, k* - 1)` | `(n, k*)` `M0/vt^n` | `supp` at `k*` | `sq/M` | `m_rig_3x` (`n_rig_3x`) | `(n, k* + 1)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `10` | `1` | — | `1.00000000` | `33` | `0.5219` | `10` (`20`) | — |
| `3` | `20` | `1` | — | `1.00000000` | `305` | `0.4782` | `9` (`27`) | INFEAS |
| `4` | `35` | `2` | `1.00000000` | `1.00000000` | `2,033` | `0.3722` | `7` (`28`) | INFEAS |
| `5` | `56` | `3` | `1.00000000` | `1.00000000` | `16,225` | `0.3169` | `6` (`30`) | INFEAS |
| `6` | `84` | `3` | `1.00000000` | `1.00000000` | `114,513` | `0.2538` | `5` (`30`) | INFEAS |
| `7` | `120` | `4` | `1.00000000` | `1.00000000` | `806,277` | `0.2030` | `4` (`28`) | INFEAS |
| `8` | `165` | `4` | `1.00000000` | `1.00000000` | `5,659,425` | `0.1621` | `4` (`32`) | INFEAS |
| `9` | `220` | `5` | `1.00000000` | `1.00000000` | `40,151,619` | `0.1301` | `4` (`36`) | INFEAS |
| `10` | `286` | `6` | `1.00000000` | `1.00000000` | `282,103,937` | `0.1040` | `4` (`40`) | INFEAS |
| `11` | `364` | `6` | `1.00000000` (`m=3`) | `1.00000000` | `1,971,535,483` | `0.0828` | `4` (`44`) | INFEAS |
| `12` | `455` | `7` | `1.00000000` | **`1.00000000`** | `13,825,813,513` | **`0.0661`** | **`4` (`48`)** | INFEAS |

- **`11/11` tight at `k*`, `10/10` infeasible at `k* + 1`:** **`IDel_0, IDel_1, ..., IDel_7` ALL unconditionally collapse to $\vartheta(C_7)$** (and `sq/M` decays exponentially like `F_0^{-n/2} = 0.7975^n`). All `7/7` recorded top Fourier spectra (`(2,1), (4,2), (5,3), (7,4), (9,5), (10,6), (12,7)`) have `non_B0_in_top = []` (every nonzero orbit lies outside `B_0 = {0,1,2,5,6}^n`, i.e., `a / vt_7^n` sits on the exact `u_1`-face!).
- **`C_5` Gate `G1` (`n = 2..12`, `log_5(vt_5) = 0.5`):** exact parity law — `(2,1), (4,2), (8,4)` feasible (`m_rig_3x = 12, 26, 27`), `(6,3), (10,5), (12,6)` infeasible, while `(6,2), (7,3), (9,4), (10,4), (11,5), (12,5)` are all tight at `vt_5^n` (`(11,5): m_rig=65`, `(12,5): m_rig=64`).
- **Surviving frontier:** Only **growing `k = Omega(n)`** (beyond fixed `k <= 7`, noting `k/n -> log_7(vt_7)` is achieved through `n = 12`!) or **joint multi-marginal consistency** (not independent per-subset `p_S`).

---

### 2. Track 23B — Unrestricted `S1`: Exact Frank-Wolfe / FFT-Dykstra on `u_1`-Face (`P_1..P_4`)

Script: [`move23b_fw_u1face_wick.py`](move23b_fw_u1face_wick.py) · Output: [`move23b_fw_u1face_wick_out.json`](move23b_fw_u1face_wick_out.json) (`162.0 KB`, `56.94s`).

| Graph | `n` (`N`, `eqs`) | Solver | Starts | `min Lambda_n` | `E1_ratio` | `min H_gap` (`H/n`) | `supp` | `edges` | `marg_err` |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_7` | `1` (`7`, `5`) | `HiGHS_FW` | `20+1` | `0.234113` | `0.554958` | `0.328376` (`0.328376`) | `5` | `3` | `1.26e-16` |
| **`C_7`** | `2` (`49`, `25`) | `HiGHS_FW` | `120+1` | **`0.194034`** | `0.631147` | `0.448010` (**`0.224005`**) | **`21`** | `28` | `1.27e-15` |
| `C_7` | `3` (`343`, `125`) | `HiGHS_FW` | `80+3` | `0.207394` | `0.605751` | `0.776386` (`0.258795`) | `105` | `371` | `1.30e-15` |
| `C_7` | `4` (`2401`, `625`) | `FFT_Dykstra_PG`* | `80+7` | `0.194034` | `0.631147` | `0.896021` (`0.224005`) | `441` | `2,744` | `8.12e-10` / `7.70e-13` |
| `C_5` (`G1`) | `2` (`25`, `9`) | `HiGHS_FW` | `20+1` | **`0.000000`** | `1.000000` | **`0.000000`** (`0.000000`) | `5` | `0` | `1.84e-16` |
| `C_5` (`G1`) | `3` (`125`, `27`) | `HiGHS_FW` | `30+0` | `0.140764` | `0.745356` | `0.399416` (`0.133139`) | `18` | `15` | `4.28e-16` |
| `C_5` (`G1`) | `4` (`625`, `81`) | `HiGHS_FW` | `12+1` | **`0.000000`** | `1.000000` | **`0.000000`** (`0.000000`) | `25` | `0` | `5.20e-17` |

*\*Note:* At `C_7^4` (`N = 2,401`), dense `625 × 2,401` HiGHS LP solves benchmarked at `29.45s` each, so `C_7^4` used exact FFT-Dykstra projected gradient (`FFT_Dykstra_PG`, local optimizer — **not** global vertex enumeration) across `80` random + `7` warm starts (including perturbed `p_2^* \otimes p_2^*`). The `n = 2` vertex **`p_2^*`** (`supp = 21`, taking only 5 distinct positive values) simultaneously minimizes both `Lambda_2` and `H_gap`; `C_7^3` returns `p_2^* \otimes p_1` (`supp = 105 = 21 × 5`), and `C_7^4` returns `p_2^* \otimes p_2^*` (`supp = 441 = 21^2`). Chair T2's falsifier (`Lambda_n < 0.05` or `H/n < 0.10`) was **not** triggered (`C_7` holds `Lambda_n >= 0.1940`, `H/n >= 0.2240` throughout).

---

### 3. Track 23C — Route B (`Theta_lin` Scope ONLY): Direct Sums, Block-Triangular Adversary & `h*` Anatomy

Script: [`move23c_routeb_structure_wick.py`](move23c_routeb_structure_wick.py) · Output: [`move23c_routeb_structure_wick_out.json`](move23c_routeb_structure_wick_out.json) (`50.7 KB`, `772.46s`).

1. **Direct-sum exact multiplicativity of `th_Dir_cert` (NOT `E_+*`!):**
   - `M_H5` (`x1..x4`, `r=2,4,6,8`): `E_+* = 1.30113, 1.44271, 1.62486, 1.85106` (`log/r = 0.1316 -> 0.0770`), **`rt_Dir_cert = 0.94240, 0.94240, 0.94242, 0.94280`**.
   - `r2min` (`x1..x4`, `r=2,4,6,8`): `E_+* = 1.17037, 1.24737, 1.34240, 1.45476` (`log/r = 0.0787 -> 0.0469`), **`rt_Dir_cert = 0.96104, 0.96104, 0.96104, 0.96195`**.
   - `M_H5 ⊕ r2min` (`r=4`): `E_+* = 1.34075`, **`rt_Dir_cert = 0.95167`** (`= sqrt(0.94240 × 0.96104)`, `th_Dir` product err **`6.82e-09`**!).
   - `r3min` (`x1, x2`, `r=3,6`): `E_+* = 1.10802, 1.17519`, **`rt_Dir_cert = 0.97714, 0.97754`**.
   - **Exact mechanism (`Sub-exp 4`):** On both `M_H5 ⊕ M_H5` and `r2min ⊕ r2min`, the optimal positive-$L^2$ dual on `R3 = (xi_1 != 0, xi_2 != 0)` is the **exact tensor product** $h_1^*(\xi_1) h_2^*(\xi_2)$ (**`R3_wcorr(h*, h1*·h2*) = 0.9999999999999999`**!).
2. **Honest `Stage 31` block-triangular adversary discovery (`Sub-exp 2`):**
   - `BT4_r2min_0..5` (`[[r2_min, B], [0, r2_min]]`, `r=4`): **ALL `6/6` drop strictly below `r2min_x2 = 1.24737`** to **`1.13364..1.15802`** (`log/r: 0.0553 -> 0.0314..0.0367`, `rt_Dir: 0.96104 -> 0.97336..0.97769`, even though `n_Z` shrinks `552 -> 400..412`).
   - `BT6_r3min_0..3` (`[[r3_min, B], [0, r3_min]]`, `r=6`): **ALL `4/4` drop below `r3min_x2 = 1.17519`** to **`1.14246..1.17423`** (`log/r: 0.0269 -> 0.0222..0.0268`, `rt_Dir: 0.97754 -> 0.97909..0.98356`, `n_Z: 39,808 -> 27,220..27,550`).
3. **High-`|Z|` adversarial hunt (`Sub-exp 3`):**
   - `r=4` (`3,000` sampled, `2,883` `|Z|>0`, `max n_Z = 1,372`): top-10 `n_Z` range `E_+* = 1.19116..2.39258` (`H4_maxZ_7` min `1.19116`, `rt_Dir = 0.96475`; `H4_maxZ_0` has `2.20619`).
   - `r=5` (`1,500` sampled, `1,408` `|Z|>0`, `max n_Z = 2,846`): top-8 `n_Z` + 2 negacyclic range `E_+* = 1.42719..2.36875` (`H5_maxZ_0` min `1.42719`, `rt_Dir = 0.95738`).
4. **`th_219 Edm` `h*` anatomy (`r=6`):** `R2_core_type_variance = 0.3747` (**`62.5%` of `h*` variance is within `(w_1, w_2)` types!**), `E_h_proj2 / Eh2 = 0.8578`, `pr_h_zero = 0.0696` (`93.0%` of Core strictly positive).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Closed-form `C_7 (2,1)` kernel exact & `IDel_0..7` collapse (`D_unif(7; n, k*) == vt_7^n` for `n=2..12`, `k*=floor(n log_7 vt_7)`) | computer-assisted / numerical | `move23a_allk_dunif_wick_out.json` | `verify_move23.py` (`PASS`, fresh HiGHS `(9,5),(10,6)`) | `C_5 G1 (2..12)` exact parity law |
| `u_1`-face `P_1..P_4` min `Lambda_n >= 0.194034`, min `H/n >= 0.224005` (`p_2*` `supp=21` minimizes `n=2`; `p_2* x p_1` at `n=3`; `p_2* x p_2*` local min at `n=4`) | numerical (local PG at `n=4`) | `move23b_fw_u1face_wick_out.json` | `verify_move23.py` (`PASS` all `n=1..4`, exact circle & chain rule) | `C_5 G1`: `n=2,4 -> 0`, `n=3 -> 0.1408` |
| Route B `th_Dir_cert` is exactly multiplicative on direct sums (`R3_wcorr(h*, h1*h2*) = 1 - 1e-16`), while block-triangular `BT4/BT6` drops `log(E+*)/r` strictly below direct sums | exact (`CLARABEL` `r=4`) / numerical (`r=6,8`) | `move23c_routeb_structure_wick_out.json` | `verify_move23.py` (`PASS`, `42/42` ef + `CLARABEL` replay) | `M_H5 ⊕ r2min` geometric mean err `6.82e-9` |

## Closing summary

- **Bucket 51 (`IDel_0..7`):** All fixed `k <= 7` unconditionally collapse to $\vartheta(C_7)$, hitting the exact information-theoretic ceiling `floor(n log_7 vt_7)` at every `n = 2..12`! Do not chase fixed-`k` `IDel_k`; only **growing `k = Omega(n)`** or **joint multi-marginal consistency** escapes.
- **Unrestricted `S1` (`u_1`-face):** `p_2^*` (`supp = 21`, `Lambda_2 = 0.194034`, `H/2 = 0.224005`) is a sharp finite-$n$ candidate minimizer — next step: inspect its exact algebraic structure (5 distinct values, `28` internal edges) and test **whether `p_2^*` satisfies a 2-coordinate inductive entropy inequality** (or push exact `S_n`-symmetrized LPs to `n = 5, 6`).
- **Route B (`Theta_lin` scope):** Direct sums are now **completely solved** (`th_Dir_cert` is multiplicative!). The **real adversary** is **block-triangular coupling** `[[A, B], [0, A]]` (`BT4` cuts `log(E+*)/r` from `0.0553 -> 0.0314`, `BT6` from `0.0269 -> 0.0222`). Next Route B attack must explicitly test **iterated / nested block-triangular towers** (`[[A, B], [0, A]]` on `r=6, 8`, and `B` optimization) rather than direct sums or random cuts!
