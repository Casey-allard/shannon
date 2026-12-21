# `r2_p3_w11` — $d=4$ 3-Point Terwilliger + RLT-2 + $C\times C$ + Subcube-$\alpha$ Combined SDP

**Pod:** `pod3_globald` · **Status:** `numerical` · **Candidate:** `false` (`is_candidate: false`, `gate_passed: false`)  
**Scope:** Finite-dimensional $d \le 4$ measurements on $C_7^{\boxtimes d}$ ($n = 2401$ at $d=4$) and $C_5^{\boxtimes d}$ calibration. **Not** an all-$d$ $\Theta(C_7)$ upper bound.

---

## 1. Exact Symmetry Reduction & Verification (`bd_sym.py`, `solver_rlt_terw.py`)

- **Group:** Hyperoctahedral $B_4 = \{\pm 1\}^4 \rtimes S_4$ ($|B_4| = 384$, 20 real orthogonal irreps via Young's orthogonal form + Mackey induction).
- **Verified exactness:**
  - All 20 irreps satisfy $\rho(g)^T \rho(g) = I$, $\rho(gh) = \rho(g)\rho(h)$, character orthonormality, and $\sum_\rho d_\rho^2 = 384$ to `< 1e-12`.
  - Block-diagonalized spectra match brute-force full-matrix eigenvalues on $C_7^1$, $C_5^2$, and $C_7^2$ to `< 1e-11`.
- **$C_7^{\boxtimes 4}$ dimensions (`indep_only=True`, $|V|=2401$, $|\overline{N}(0)|=2320$):**
  - 2-point orbits: `35` (`30` non-edges + `4` edges + `0`).
  - $S_3 \times B_4$-symmetric independent 3-point orbits: `3,130`.
  - Nonzero $B_4$ PSD blocks: `19` (sizes `[14, 15, 6, 3, 38, 32, 4, 57, 30, 35, 18, 56, 58, 12, 30, 42, 19, 15, 1]`, max `58×58`, `total_ut = 9,514`, `total_nnz = 172,425`). Trivial block bordered by vertex `0` has size `31×31`.
- **Empirical witness check (`witness_REPAIRED_d4_108_from107_108v.json`, $M=108$):**
  - Verified 0 conflicts, `row_sum_err = 5.55e-17`, `shor_min_eig = +1.28e-4`, `z_min = 0.0`, **`min_block_eig = -2.26e-19`** across all 19 blocks (`all_blocks_psd: true`).

---

## 2. Exact `CLARABEL` 0.11.1 Results ($d \le 3$ & $d = 4$ 2-Point Baselines)

All solved via direct `clarabel.DefaultSolver` conic interface with verified receipts (`status = optimal`, `min_dual_eig >= 2.53e-12`, `max_eq_residual <= 4.77e-13`, `duality_gap <= 8.34e-10` unless noted):

| Instance | Metric / Formulation | Primal | Dual | Gap | `min_dual_eig` | `max_eq_res` | Status |
|---|---|---:|---:|---:|---:|---:|---|
| $C_5^1$ | `comb_maxT` | `2.000000` | `2.000000` | `4.81e-11` | `6.33e-12` | `4.41e-13` | `optimal` |
| $C_5^2$ | `comb_maxT` | `5.000000` | `5.000000` | `1.09e-10` | `7.57e-12` | `1.16e-14` | `optimal` |
| $C_5^2$ | `tight @ sqrt(5)` feas (`+B0=0+3pt_sum`) | `0.0` | `1.17e-10` | `1.17e-10` | `2.53e-12` | `1.08e-13` | `optimal` |
| $C_7^1$ | `comb_maxT` | `3.000000` | `3.000000` | `9.90e-11` | `7.37e-12` | `4.77e-13` | `optimal` |
| $C_7^2$ | `comb_maxT` (plain `10.301425`, `z>=0` `10.259448`) | `10.231614` | `10.231614` | `5.50e-10` | `2.66e-11` | `6.43e-14` | `optimal` |
| $C_7^3$ | `comb_maxT` (plain `35.243830`, `z>=0` `35.127507`) | `35.127507` | `35.127507` | `2.15e-10` | `7.73e-11` | `2.01e-13` | `optimal` |
| $C_7^4$ 2-pt | `base / +C×C / +e0 / +tri+sub` @ $\vartheta$ | `1.000000` | `1.000000` | `<= 2.53e-09` | — | `<= 3.82e-14` | `optimal` (`b25_b26`: `AlmostSolved`) |
| $C_7^4$ 2-pt | `base / +C×C / +e0 / +tri+sub` @ `3.30` | `1.000000` | `1.000000` | `<= 8.34e-10` | — | `<= 3.97e-13` | `optimal` |

---

## 3. $d = 4$ 3-Point Terwilliger + Bucket 25 + Bucket 26 Results (`numerical`, `SCS 3.4.0 CPU_INDIRECT`)

**Solver honesty note:** On $d=4$ 3-point SDPs (`3,166` vars, `19` PSD blocks up to `58×58`, `172k–188k` nnz), `CLARABEL 0.11.1`'s single-threaded sparse `qdldl` hit `NumericalError` on unscaled `B1_terw_plain_maxT` (`546s`, `21` iters, `p=121.171997`, `d=121.184953`, `max_dual_res=2.83e-2`) and took `2975s` for `3` iters when `z>=0` rows were added. Accordingly, all $d=4$ 3-point numbers below were computed with `SCS 3.4.0 CPU_INDIRECT` (matrix pruned at `1e-12`, objective normalized to `max|c|=1.0`, linear rows equilibrated to `||row||_inf=1`, `x_scale=c_ref` where noted) and **are classified `numerical`, not `CLARABEL`-certified**.

Benchmarks at $d=4$: $\vartheta(C_7)^4 = 121.152193$, $3.30^4 = 118.592100$, Bucket 27 lower bound $(1-(3/7)^4)\vartheta^4 = 117.065010$, staged record $\alpha(C_7^{\boxtimes 4}) \ge 108$.

| Run | Formulation | Primal | Dual | Gap | `rp / rd` | `peig / deig` | `eq_res` | Status (iters, time) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `B1_terw_plain_tight` | 19-block Terw + RLT-2 + Shor + `e0` (no `z>=0`) | **`119.939470`** | `119.939470` | `1.60e-10` | `1.21e-6 / 1.54e-7` | `-2.77e-14 / -4.04e-16` | `3.80e-13` | `max_iters` (30k, 451s) |
| `B2_terw_z0_maxT` | `B1` + `z >= 0` | **`119.643474`** | `119.640523` | `1.23e-06` | `3.20e-5 / 1.88e-5` | `-4.06e-15 / -3.70e-16` | `3.89e-09` | `max_iters` (30k, 752s) |
| `B3_b25_b26_maxT` | `B2` + `C×C` + `subcube-α(3,10,33)` (row-norm) | `119.798125` | `119.765823` | `2.67e-04` | `3.60e-3 / 1.11e-4` | `-1.70e-15 / -4.21e-16` | `6.93e-07` | `max_iters` (15k, 249s)* |
| `B4_feas_theta_3ptsum` | Boolean feas @ $\vartheta$ (`+B0=0+3pt_sum+C×C+sub`) | `-0.0` | `-7.10e-4` | `1.41e-02` | `1.31e-3 / 3.69e-4` | `-5.61e-17 / -2.50e-16` | `1.62e-06` | `time_limit` (1099, 150s) |
| **`B5_feas_330_3ptsum`** | Boolean feas @ `3.30` (`+Qraw+3pt_sum+C×C+sub`) | **`-0.0`** | `4.75e-11` | **`9.62e-10`** | `9.44e-7 / 1.79e-7` | **`+1.11e-17 / -9.32e-17`** | `2.07e-10` | **`solved` (650, 34.1s)** |
| `F0_frac_theta_no3sum` | Frac $\Phi_4(\vartheta)$, no `3pt_sum` | `1.000000` | `1.000000` | `4.08e-08` | `1.51e-7 / 8.65e-7` | `+5.52e-7 / -2.60e-18` | `8.95e-09` | `solved` (75, 0.98s) |
| `F0_frac_330_no3sum` | Frac $\Phi_4(3.30)$, no `3pt_sum` | `1.000000` | `1.000000` | `1.50e-08` | `1.31e-9 / 3.15e-7` | `+1.39e-6 / -4.09e-18` | `2.31e-11` | `solved` (125, 1.45s) |
| `F1_comb_theta` | Frac $\Phi_4(\vartheta)$ + `3pt_sum+B0=0+C×C+sub` | `0.999821` | `0.985401` | `1.44e-02` | `1.84e-3 / 1.03e-3` | `-1.97e-17 / -3.19e-16` | `3.01e-05` | `time_limit` (626, 150s) |
| `F2_comb_330` | Frac $\Phi_4(3.30)$ + `3pt_sum+Qraw+C×C+sub` | `0.999992` | `0.999987` | `4.71e-06` | `4.43e-4 / 1.07e-4` | `-1.64e-17 / -7.23e-17` | `1.88e-07` | `time_limit` (752, 150s) |
| `F4_no_subcube_330` | Frac $\Phi_4(3.30)$ + `3pt_sum+Qraw+C×C` (no `sub`) | `0.999991` | `1.000007` | `1.65e-05` | `3.42e-4 / 8.49e-5` | `-1.27e-17 / -1.87e-16` | `1.11e-07` | `time_limit` (1082, 150s) |

*\*By constraint inclusion, $\mathrm{opt}(B_3) \le \mathrm{opt}(B_2) \le 119.6435$; `B3` was still descending toward `B2` at 15k iters.*

---

## 4. Exact Separation: Proved / Exact / Numerical / Killed

- **Proved (short algebraic deductions):**
  1. On the exact `B_0 = 0` subspace at $\rho \le \vartheta(C_7)$, $K_{\text{Lov}}^{\otimes d} \ge 0$ entrywise implies $a_0 \le \frac{1}{n}\operatorname{tr}(K_{\text{Lov}}^{\otimes d} X) = \frac{\lambda_0}{\vartheta^d} = (\rho/\vartheta)^d c$, forcing $\Phi_d(\rho) \le (\rho/\vartheta)^d$ trivially (`0.97886878` at $d=4, \rho=3.30$). Therefore the true $P_d(3.30)$ optimal-face constraint is the quadratic Lovász inequality `(Qraw)` from `booleanity_epsilon.py`.
  2. At $\rho = \vartheta(C_7)$, imposing `B_0 = 0` + `edge = 0` forces $a_0 = c$ ($\Phi_d = 1$), hence $\mathbb{E}[x_0(1-x_0)] = 0$ and Boolean $x \in \{0,1\}^{7^d}$, making `F1_comb_theta` equivalent to the Boolean feasibility test at $T = \vartheta(C_7)^4 = 121.152193$.
- **Exact (`CLARABEL` `optimal`, gap $\le 8.34\times 10^{-10}$):**
  - $C_5^1 = 2.0$, $C_5^2 = 5.0$ (stays feasible at $\sqrt{5}$ with all cuts + `B_0=0` + `3pt_sum`), $C_7^1 = 3.0$, $C_7^2 = 10.231614$ (vs `10.259448` without `C×C`/tri/subcube), $C_7^3 = 35.127507$, and all 8 `d=4` 2-point baselines (`1.000000`).
  - Empirical `M=108` witness passes all 19 $B_4$ PSD blocks (`min_eig = -2.26e-19`, `row_sum_err = 5.55e-17`).
- **Numerical (`SCS CPU_INDIRECT`, `d=4` 3-point):**
  - **Ratio climb matches Bucket 27's fixed-level kill:** $\vartheta_3^+ / \vartheta^d$ climbs `0.904250 (d=1) → 0.932091 (d=2) → 0.961942 (d=3) → 0.987547 (d=4)`.
  - At **`rho = vartheta(C_7)`**: `B1 <= 119.939470` (`rho <= 3.309333`, `gap=1.60e-10`) and `B2 <= 119.643474` (`rho <= 3.307290`, `gap=1.23e-06`) both lie **strictly below** $\vartheta(C_7)^4 = 121.152193$ (numerical $\alpha(C_7^{\boxtimes 4}) \le 119$), numerically excluding the Boolean/edge-zero $P_4(\vartheta)$ face.
  - At **`rho = 3.30`** ($T = 118.592100$): **`B5_feas_330_3ptsum` is `solved` FEASIBLE** (`gap = 9.62e-10`, `34.1s`, `peig = +1.11e-17`, `deig = -9.32e-17`), so **$\Phi_4(3.30) = 1.000000$** even with all 19 Terwilliger PSD blocks + `z>=0` + `3-pt sum` + Bucket 25 + Bucket 26 combined.
- **Limitation / Killed:**
  - `CLARABEL` `qdldl` did not cleanly solve the $d=4$ 3-point SDP on this machine (`NumericalError` / extreme fill-in). An independent dense-KKT or interior-point cross-check (e.g. MOSEK/CSDP) is needed before citing $\alpha(C_7^{\boxtimes 4}) \le 119$ as solver-certified.
  - Does **not** break Bucket 27's fixed-level asymptotic barrier ($\vartheta_3(C_7^{\boxtimes d})/\vartheta^d \to 1$).
