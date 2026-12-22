# Team `Alpha-P5-P2-Fourier` — Chunk 4 Report: Restoring `p_hat >= 0` in `compact_mix`, Exact $\rho_5^*$ Bracket, Farkas Decompositions, and All-$d \ge 6$ $\mathcal{P}_2(C_7^{\boxtimes 2})$ Obstruction Theorem

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_p5_p2_fourier/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_p5_p2_fourier/script.py) (`--phase lp_and_theory`, `--phase d5_sdp`, exit `0`, zero warnings under `-W error`, zero `__pycache__`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_p5_p2_fourier/results.json) (all `CLARABEL` + Ruiz-10 receipts, `HiGHS` Farkas certificates, `d=4,5` dual decompositions, `b_k` shell ablation, exact Bernstein certificate, `k(d)` table, real-code audits)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## Executive Summary

| Objective | Key Finding | Verdict |
|---|---|---|
| **Goal A — Fix `compact_mix` + restore all 35 `p_hat >= 0` rows** | All 35 missing `p_hat(xi) >= 0` rows restored; **`0` negative Fourier shells (`b2 >= +0.0131`, `min_ph > 0`) across every single run**. Real-code validity verified (`>= -1.8e-15`) on both `d5_M367` and `d5_M343_lin`. Restoring `p_hat >= 0` alone (no $\mathcal{P}_2$) lowers `w > 32` at $\vartheta$ from `0.07769` (`Alpha-D5`) to **`0.07375`** (`optimal`, `b2=+0.2834`). | **`EXACT_NUMERICAL`** (`optimal`, unscaled Ruiz-10 audits) |
| **Goal A — Exact $\rho_5^*$ threshold (all 3 regimes)** | (1) **All-code valid (`b0_free`, `p_0=1`)** pure-2pt + `p_hat>=0` + $\mathcal{P}_2$: **`rho_5^* = 3.31734293` (`M = 401.7463`)** (identical w/ `+1D A1`). (2) **Exact `compact_mix` (`eff_only`, `b0=0`, `p_0` free, `fix_e0=False`)** + `p_hat>=0` + $\mathcal{P}_2$: **infeasible for all `rho <= vartheta`** (`L1_viol = 1.539e-4..2.437e-4`) because `p_0 = (rho/vartheta)^5 < 1` shrinks `e_00` and forces `sum_n / n_00 > 10`. (3) **`compact_mix` (`eff_only`, `fix_e0=True`)** + `p_hat>=0` + $\mathcal{P}_2$ (`+1D A1 + xyy`): **bracketed in `(3.315, 3.317)`** (`3.315` is `optimal` in `compact_mix` SDP, `w > 32 = 0.00369/0.00375`; pure-2pt LP pins `3.31618371`, `M = 401.0448`). | **`EXACT_NUMERICAL`** (`HiGHS` Farkas + `CLARABEL`) |
| **Goal B — `d=4, 5` Farkas dual decomposition** | **Clique RLT is NOT active at `d=5` (`0` rows)**, and **neither `b0=0` nor `p_0=1` is needed** (`L1_viol = 2.437183e-4` identically!). **`b0` dual multipliers match the Lovász polynomial $\hat{K}(\xi)$** (`r = 0.9973` at `d=4`, **`0.9988`** at `d=5`!). Exact `b_k` shell ablation proves infeasibility requires the **`b_0` ↔ `b_2` coupling** via `p_hat >= 0` (`only_b0`, `only_b0_b1`, `only_b_ge_1` are all feasible; `only_b0_b1_b2` jumps to `L1_viol = 1.5925e-4`). | **`EXACT_NUMERICAL`** (`||stat||_inf <= 3.51e-14`) |
| **Goal B — All-$d \ge 6$ obstruction & exact `k(d)` formula** | Closed-form 2D marginal of `Alpha-Audit`'s Lovász-optimal $s_d(\vartheta)$ is $e^{(2D)}_u(s_d) = \tau_d \delta_0(u) + \tau_d^2(1 - g_2(u))$ with $\tau_d = \frac{1}{4}(2\vartheta/7)^d$. Enters $\mathcal{P}_2(C_7^{\boxtimes 2})$ at exact `tau^* = 0.18568811` (`49*tau^* = 9.0987`, **`d_crit = 5.5586`**). **Proved `e^{(2D)}(s_d) in P_2(C_7^2)` and `b_w(s_d) <= 1` for ALL $d \ge 6$** (exact pair+singleton proof on `[0, 1/49]` + 3-interval Bernstein certificate on `[1/49, tau_6]`). Any $k$-D facet-product slice requires **$k(d) > 0.74628\,d$** ($\Theta(C_7) \ge 367^{1/5}$), and **weighted/shifted 2D slices** fail to beat this bound (`C_7^3` counterexample for transverse shifts). | **`PROVED`** (all $d \ge 6$, fixed-$k$ obstruction + `k(d)` bound; `HiGHS`-certified Bernstein LP checks) |

---

## 1. Goal A: Fixed `compact_mix` $P_5(\rho)$ SDP (`p_hat >= 0` Restored)

### 1.1 Mandatory Real-Code Validity Audit (`d5_M367` & `d5_M343_lin`)
Both codes were verified 0-conflict, `min_phat >= 0` on all `16,807` frequencies, `P2_L1_dist = 0.00e+00`, all 5 `1D A1` ($\Delta_5$) constraints, all 10 $S_4$-invariant `x0_1my1my` orbits, and all `b0_free` pure-2pt LP rows (`edge=0`, `p_0=1`, `p_hat>=0`, `clique RLT`):

| Code | $M$ | $\rho$ | `min_phat` (all 16,807) | `P2_dist` | `min_1D_A1` | `min_x0_1my1my/c` | `LP_eq` | `LP_min_slack` | `b0..b5` frac |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `d5_M367` | 367 | `3.25787` | `+2.79e-05` | `0.00e+00` | `+2.48e-01` | `+1.36e-02` | `3.3e-16` | `+2.18e-02` | `0.0599 / 0.5356 / 0.3012 / 0.0792 / 0.0145 / 0.0095` |
| `d5_M343_lin` | 343 | `3.21410` | `0.00e+00` | `0.00e+00` | `-1.36e-15` | `0.00e+00` | `1.1e-13` | `-1.78e-15` | `0.1250 / 0.5000 / 0.2083 / 0.1250 / 0.0417 / 0.0000` |

*(Note: Real codes with $M < \vartheta^5$ have `p_0 = 1` and strictly positive `b0` (`0.05993`, `0.12500`); `eff_only` (`b0 = 0`) holds for real codes only at $\rho = \vartheta$.)*

### 1.2 `compact_mix` (`[36, 75, 52, 68]`, `7,240` svec, `CLARABEL` + Ruiz-10) with All 35 `p_hat >= 0` Rows Restored
Unit build: `238.29s` (`n_vars = 9,744`, `p = 35`, `t = 9,709`); $S_4$ triple builder: `11.98s` (`1,121` reps, `12.2×` speedup). **Every run satisfies `n_negative_shells = 0` and `min_phat_eff_35 > 0`.**

| Run (all w/ 35 `p_hat>=0` rows) | `status` (`it`, `t`) | `Phi` | `E_edge` | `w > 32` | `min_ph` | **`b0 / b1 / b2 / b3 / b4 / b5`** | `P2_dist` | `deig` / `eq` / `gap` |
|---|---|---:|---:|---:|---:|---|---:|---|
| `th_base_phat_minE` *(no $\mathcal{P}_2$)* | `optimal` (`11`, `275s`) | `1.000000` | `6.3e-10` | **`0.07375`** | `3.2e-01` | `0 / 0.4554 / +0.2834 / 0.1914 / 0.0619 / 0.0079` | `1.35e-02` | `1.4e-12` / `2.8e-11` / `9.7e-09` |
| `th_base_phat_maxPhi` *(no $\mathcal{P}_2$)* | `optimal` (`11`, `364s`) | `1.000000` | `3.6e-10` | **`0.07380`** | `3.2e-01` | `0 / 0.4557 / +0.2832 / 0.1912 / 0.0619 / 0.0079` | `1.35e-02` | `1.1e-12` / `2.2e-11` / `7.5e-09` |
| `th_2D_exact_phat_minE` | `NumericalError` (`35`, `735s`)* | `0.994785` | `3.1e-03` | `0.00705` | `5.4e-05` | `0 / 0.8144 / +0.0138 / 0.0861 / 0.0650 / 0.0207` | `5.82e-04` | `2.5e-06` / `3.3e-03` / `6.3e-02` |
| `th_1D_2D_xyy_phat_minE` | `NumericalError` (`38`, `755s`)* | `0.995443` | `2.7e-03` | `0.00686` | `3.4e-05` | `0 / 0.8145 / +0.0138 / 0.0859 / 0.0651 / 0.0207` | `4.41e-04` | `1.8e-07` / `2.2e-03` / `2.4e-02` |
| `330_2D_exact_phat_minE` *(`fix_e0=F`)* | `NumericalError` (`35`, `722s`)* | `0.968466` | `3.1e-03` | `0.00611` | `2.1e-04` | `0 / 0.8144 / +0.0141 / 0.0853 / 0.0657 / 0.0205` | `3.78e-04` | `5.3e-06` / `2.8e-03` / `8.2e-02` |
| `3315_fixe0_2D_phat_minE` | `optimal` (`32`, `549s`) | `0.995987` | `1.1e-09` | **`0.00369`** | `2.2e-04` | `0 / 0.8146 / +0.0131 / 0.0861 / 0.0664 / 0.0197` | `0.00e+00` | `6.4e-14` / `5.2e-12` / `1.8e-09` |
| `3315_fixe0_1D_2D_xyy_phat_minE` | `optimal` (`34`, `743s`) | `0.995987` | `1.6e-09` | **`0.00375`** | `1.9e-04` | `0 / 0.8146 / +0.0131 / 0.0862 / 0.0665 / 0.0197` | `0.00e+00` | `8.5e-14` / `5.3e-11` / `3.5e-09` |
| `3310_fixe0_2D_phat_minE` | `optimal` (`27`, `524s`) | `0.988498` | `1.4e-09` | **`0.01022`** | `1.5e-03` | `0 / 0.8134 / +0.0148 / 0.0867 / 0.0650 / 0.0201` | `0.00e+00` | `2.6e-13` / `5.7e-11` / `5.8e-09` |
| `3310_fixe0_1D_2D_xyy_phat_minE` | `optimal` (`30`, `509s`) | `0.988498` | `2.5e-10` | **`0.01095`** | `1.3e-03` | `0 / 0.8137 / +0.0145 / 0.0863 / 0.0654 / 0.0201` | `0.00e+00` | `1.0e-13` / `2.0e-11` / `1.1e-09` |
| `3300_fixe0_2D_phat_minE` | `optimal` (`23`, `387s`) | `0.973656` | `2.4e-10` | **`0.01280`** | `3.1e-03` | `0 / 0.8104 / +0.0178 / 0.0878 / 0.0653 / 0.0186` | `0.00e+00` | `1.2e-13` / `5.8e-12` / `2.0e-09` |
| `3300_fixe0_1D_2D_xyy_phat_minE` | `optimal` (`27`, `442s`) | `0.973656` | `1.3e-10` | **`0.01326`** | `3.4e-03` | `0 / 0.8113 / +0.0158 / 0.0893 / 0.0650 / 0.0186` | `0.00e+00` | `3.3e-14` / `8.3e-12` / `6.3e-10` |

*`*` All three `NumericalError` runs are **dual-certified strictly `PrimalInfeasible` by `HiGHS`** on the embedded pure-2pt + `p_hat>=0` + $\mathcal{P}_2$ sub-LP (`L1_viol = 2.437e-4` at $\vartheta$, `1.539e-4` at `3.300`, `||stat||_inf <= 2.71e-14`); `CLARABEL` struggles to return a Farkas ray at `L1_viol ~ 2e-4` under Ruiz-10 scaling, matching Chunk 3.*

- **Baseline impact of restoring `p_hat >= 0` (no $\mathcal{P}_2$):** `w > 32` drops from `0.07769 / 0.07723` (`Alpha-D5`) to **`0.07375 / 0.07380`**, while `b2` rises from `+0.2523` to **`+0.2834`**.
- **Elimination of `b2 < 0` loophole:** Restoring the 35 `p_hat >= 0` rows closes Chunk 3's `b2 = -0.0882..-0.0901` escape completely; at `3.315/3.310/3.300` (`fix_e0=True`), `compact_mix + p_hat>=0 + P_2` reaches `optimal` with **`b2 = +0.0131..+0.0178`**, **`P2_dist = 0.00e+00`**, and `w > 32` collapsed from `~0.084` to **`0.00369–0.01326`** (lower than `d5_M367`'s `0.01766`).

### 1.3 Exact $\rho_5^*$ Threshold Table (Pure-2pt + `p_hat>=0` + `clq` + $\mathcal{P}_2$, `HiGHS`)

| $\rho$ | `b0_free` (`p_0=1`, all-code) | `eff_only` (`b0=0`, `fix_e0=F`) | `eff_only` (`b0=0`, `fix_e0=T`) | `b0_free` `w > 32` range |
|---:|---|---|---|---|
| `3.317667` ($\vartheta$) | **INFEAS** (`L1 = 2.437e-4`) | **INFEAS** (`L1 = 2.437e-4`) | **INFEAS** (`L1 = 2.437e-4`) | — |
| `3.317000` | `FEAS` (`0.0`) | **INFEAS** (`L1 = 1.950e-4`) | **INFEAS** (`L1 = 1.287e-4`) | `[0.0000, 0.0424]` |
| `3.315000` | `FEAS` (`0.0`) | **INFEAS** (`L1 = 1.611e-4`) | `FEAS` (`0.0`, **`compact_mix` `optimal`**) | `[0.0000, 0.0744]` |
| `3.310000` | `FEAS` (`0.0`) | **INFEAS** (`L1 = 1.587e-4`) | `FEAS` (`0.0`, **`compact_mix` `optimal`**) | `[0.0000, 0.1033]` |
| `3.305000` | `FEAS` (`0.0`) | **INFEAS** (`L1 = 1.563e-4`) | `FEAS` (`0.0`) | `[0.0000, 0.1242]` |
| `3.300000` | `FEAS` (`0.0`) | **INFEAS** (`L1 = 1.539e-4`) | `FEAS` (`0.0`, **`compact_mix` `optimal`**) | `[0.0000, 0.1367]` |
| **Exact $\rho_{\max}$** | **`3.31734293` (`M=401.7463`)** | **`< 2.0` (artifact of `p_0 < 1`)** | **`3.31618371` (`M=401.0448`)** | *(same w/ `+1D A1`)* |

*(At `d=4`, exact bisection gives `b0_free`: **`3.30362872` (`M=119.1146`)**; `eff_only_fix_e0`: **`3.26689141` (`M=113.9040`)**; adding `+1D A1` to `b0_free` leaves both `d=4` and `d=5` unchanged.)*

---

## 2. Goal B: Farkas Dual Decompositions (`d = 4, 5`) & All-$d \ge 6$ Obstruction Theorem

### 2.1 Complete Decomposition of the `P_4/P_5(vartheta)` Farkas Certificates (`EXACT_NUMERICAL`)

| Certificate ($\rho = \vartheta$) | `L1_viol` | `\|\|stat\|\|_inf` | Active `clq` | Active `p_hat` | `b_k` dual mass (`sum mu`) | Tight $\mathcal{P}_2$ int. vecs |
|---|---:|---:|---:|---:|---|---|
| `d4_b0free_clq_phat` | `9.886757e-03` | `1.37e-14` | `1` | `23` | `b0: 0.8042, b1: 0.0019, b2: 0.0013, b3: 0.0002` | `3` |
| `d4_b0free_noclq_phat` | `9.793774e-03` | `3.51e-14` | `0` | `25` | `b0: 0.8128, b1: 0.0018, b2: 0.0017, b3: 0.0003` | `3` |
| `d5_b0free_clq_phat` | `2.437183e-04` | `2.71e-14` | **`0`** | `39` | `b0: 0.4036, b1: 0.0001, b2: 0.0011, b3: 0.0001` | `4` |
| `d5_b0free_noclq_phat` | `2.437183e-04` | `2.71e-14` | **`0`** | `39` | `b0: 0.4036, b1: 0.0001, b2: 0.0011, b3: 0.0001` | `4` |
| **`d5_nob0_nop0_noclq_phat`** | **`2.437183e-04`** | `2.71e-14` | **`0`** | `39` | *(identical — neither `b0=0` nor `p_0=1` needed!)* | `4` |
| `d5_effonly_clq_phat` | `2.437183e-04` | `5.00e-15` | **`0`** | `20` | `b1: 0.0001, b2: 0.0011, b3: 0.0001, b4: 0.00003` | `4` |
| `d5_b0free_clq_nophat` | `0.000000e+00` | — | — | — | **FEASIBLE** (`min_ph = -43.95`, `b2 = 0.4208`) | — |

- **Exact dual mechanism:** At `d=5`, **clique RLT, `b0 = 0`, and `p_0 = 1` are all inactive.** The minimal contradiction uses only $\sum p = \vartheta^5$, `p_edge = 0`, `p_hat >= 0`, and a single $\mathcal{P}_2(C_7^{\boxtimes 2})$ facet (`a_n = [-1, 0.818505, -0.284538, 0.409253, -0.299758, -0.221844, -0.031113, 0.062020] <= 4.457832`, tight on `[8,10,8,18,0,2,16,2]`, `[8,8,0,20,8,0,12,8]`, `[9,10,2,24,12,2,14,8]`, `[10,10,2,32,20,2,14,10]`).
- **`b_0` multipliers = Lovász polynomial $\hat{K}(\xi)$:**
  - `d = 4` (`13` active `b_0` orbits, `w in [12.21, 207.81]`): `r(mu/size, w) = 0.9968`, **`r(mu/size, K_hat) = 0.9973`**.
  - `d = 5` (`19` active `b_0` orbits, `w in [18.98, 831.23]`): `r(mu/size, w) = 0.9970`, **`r(mu/size, K_hat) = 0.9988`**.
- **Exact `b_k` shell ablation at `d=5, rho=vartheta` (`no clq`, `no b0=0`, `no p0=1`):**
  - `none` (`0` rows): `FEAS` | `only_b0` (`20` rows): `FEAS` | `only_b0_b1` (`35` rows): `FEAS` | `only_b_ge_1` (`35` rows): `FEAS`
  - **`only_b0_b1_b2` (`45` rows): `INFEAS` (`L1 = 1.592502e-4`)** | `only_b0_b1_b2_b3` (`51`): `L1 = 2.021246e-4` | `all_phat` (`55`): `L1 = 2.437183e-4`.
  - Proves the contradiction is driven specifically by **coupling `b_0 >= 0` with `b_2 >= 0` (`p_hat >= 0`) against $\mathcal{P}_2(C_7^{\boxtimes 2})$**. Top active `b_2` orbits (`eff_only`): `(0,2,1,2)`, `(1,1,1,2)`, `(1,2,0,2)`, `(0,3,0,2)`, `(0,1,2,2)`.

### 2.2 All-$d \ge 6$ Analytic Obstruction Theorem (`PROVED`)
**Theorem.** *For every $d \ge 6$, `Alpha-Audit`'s Lovász-optimal $C_7^{\boxtimes d}$ 2-point pseudo-moment $s_d(u) = \delta_0(u) + \alpha_1^d(1 - g_d(u))$ ($\alpha_1 = \vartheta(C_7)/7$, $g_1(0) = g_1(\pm 1) = 1$) satisfies $\sum p = \vartheta^d$, $p_0 = 1$, $p_{\mathrm{edge}} = 0$, $b_0 = 0$, $\hat{p} \ge 0$, all clique RLT constraints $b_w(s_d) \le 1$, **and** $e^{(2D)}(s_d) \in \mathcal{P}_2(C_7^{\boxtimes 2})$.*

**Proof.**
1. *Exact marginal formula:* Because $\sum_{s \in \{-1,0,1\}} (2 - |s|) g_1(s) = 2 g_1(0) + g_1(1) + g_1(-1) = 4$, the $k$-D facet-product marginal of $s_d$ is identically
   $$e^{(kD)}_u(s_d) = \tau_d \delta_0(u) + \tau_d^2\big(1 - g_k(u)\big), \qquad \tau_d := \frac{1}{2^k}\left(\frac{2\vartheta}{7}\right)^d = \alpha_1^k \left(\frac{2\vartheta}{7}\right)^{d-k}$$
   (verified numerically at `d=4, 5, 6` to max error `2.78e-17`). Note $\tau_d$ enters $\mathcal{P}_2(C_7^{\boxtimes 2})$ at `tau^* = 0.18568811` (`49*tau^* = 9.0987`, **`d_crit = 5.5586`**); $\tau_6 = 0.18135464$ (`49*tau_6 = 8.8864`).
2. *Range $\tau \in [0, 1/49]$ (closed-form pair+singleton mixture):* For every non-edge orbit $o$, $|g_1(a)g_1(b)| < 1$ so $v_{2,o} = 49\,\mathrm{mult}_o (1 - g_1(a)g_1(b)) > 0$, with $S_{v_2} = \sum_{o \neq 0} v_{2,o} = 2182.864415$. Setting $w_o = \frac{1}{2}\tau^2 v_{2,o}$ on 2-vertex independent sets $\{0, u_o\}$, $w_{\text{sing}} = 49\tau - \tau^2 S_{v_2}$ on $\{0\}$, and $w_\emptyset = 1 - 49\tau + \frac{1}{2}\tau^2 S_{v_2}$ on $\emptyset$ gives exact nonnegative weights summing to $1$ for all $\tau \in [0, 49/S_{v_2}] \supset [0, 1/49]$ (at $\tau = 1/49$: $w_\emptyset = 0.4546$, $w_{\text{sing}} = 0.0909$, $W_{\text{pairs}} = 0.4546$).
3. *Range $\tau \in [1/49, \tau_6]$ (exact Bernstein convex-hull certificate):* On any subinterval $[t_0, t_1]$, the quadratic curve $e(\tau) = \tau e_0 + \tau^2 v_2$ lies inside $\operatorname{conv}\{P_0, P_1, P_2\}$ with $P_0 = e(t_0)$, $P_1 = \frac{t_0+t_1}{2} e_0 + t_0 t_1 v_2$, $P_2 = e(t_1)$. Covering $[1/49, \tau_6]$ with **3 subintervals** (`[1.000, 3.667]`, `[3.667, 7.001]`, `[7.001, 8.886]` in `49*tau`) gives `P2_dist = 0.00e+00` (`HiGHS`) at all 9 Bernstein control points.
4. *All-$d$ clique RLT:* $b_w(s_d) = \mathbf{1}_{w\in\{0,1\}^d} + \alpha_1^d\big(2^d - \prod_{j=1}^d (g_1(-w_j)+g_1(1-w_j))\big) \le 1$ since $g_1(0)+g_1(1)=2$ and $\min_x(g_1(-x)+g_1(1-x)) = 2-c = 0.3080 > 0$ (verified: `0.9870`, `0.9356`, `0.8868` at `d=4,5,6`). $\square$

*(No fixed-$k=2$ combination of `p_hat>=0`, `b0=0`, `p_0=1`, clique RLT, $M_1, M_0, M_{\bar{0}} \succeq 0$, and $\mathcal{P}_2(C_7^{\boxtimes 2})$ can separate $\rho_d^*$ from $\vartheta(C_7)$ at ANY $d \ge 6$!)*

### 2.3 Exact `k(d)` Scaling Formula & Bonus Weighted-Slice Check
Let $r := 2\vartheta / 7 = 0.94790492$ ($\ln(1/r) = 0.05350108$).
- **1-point bound** ($7^k e_1^{(kD)}(\vartheta) > \alpha(C_7^k)$): $d - k < \frac{\ln(\vartheta^k / \alpha(C_7^k))}{\ln(1/r)}$.
- **2-point degree-2 bound on $s_d$** ($\mathbb{E}[|I|^2]/\mathbb{E}[|I|] = 1 + r^{d-k}(\vartheta^k - 1) > \alpha(C_7^k)$): $d - k < \frac{\ln((\vartheta^k - 1)/(\alpha(C_7^k) - 1))}{\ln(1/r)}$.
- **Asymptotic linear requirement (`PROVED` via verified `d5_M367`, $\alpha(C_7^k)^{1/k} \ge 367^{1/5} = 3.257866$):**
  $$k(d) > \frac{\ln(7/(2\vartheta))}{\ln(7/(2 \cdot 367^{1/5}))}\,d = \mathbf{0.74628\,d} \qquad (\text{and } k/d \to 1 \text{ if } \Theta(C_7) \to \vartheta(C_7)).$$

| $k$ | $\alpha(C_7^k)$ | $\vartheta^k$ | $\alpha/\vartheta^k$ | `d_crit` (1-pt) | `d_crit` (`sum_n <= alpha*n_0`) | `d_crit` ($s_d$ vs exact $\mathcal{P}_k$) | Actual LP `d_max` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `3` | `3.3177` | `0.90425` | `2.8813` | `3.7553` | `5.1256` ($\Delta_5$) | `4` |
| 2 | `10` | `11.0069` | `0.90852` | `3.7932` | `3.9822` | `5.5586` ($\mathcal{P}_2$) | `5` |
| 3 | `33` | `36.5173` | `0.90368` | `4.8930` | `4.9492` | `OPEN` (needs $\mathcal{P}_3$) | $\ge 4$ (1-pt) |

- **Bonus check (weighted/non-uniform $C_7^2$ slices & `w > 2^d`):**
  1. Nonnegative basepoint weighting $\sum_a h(a) e(F_{S,a})$ collapses to uniform by translation invariance; sub-cube weights ($r < d-2$) strictly lower $49 e_1$ (`1.17, 2.34, 4.69` vs `9.37` at `d=5`).
  2. Cross-correlating shifted slices $F_{S,a}(t) F_{S,a+\delta}(t+u)$ ($\delta \neq 0$) **breaks independence in $C_7^2$**: explicit `C_7^3` counterexample `v1=(0,0,0), v2=(1,0,2)` ($\ell_\infty = 2$, non-adjacent) produces `F_{a=0}(0,0) = F_{a=1}(1,0) = 1` on edge `u=(1,0)`.
  3. Under `b0_free + p_hat>=0 + clq + P_2`, the `w > 2^d` energy share stays unconstrained from below (`0.0000`) and reaches **`0.19778`** at `d=6, rho=vartheta` (`0.23174` at `3.310`), so `w > 2^d` alone does not shift `k(d)`.
