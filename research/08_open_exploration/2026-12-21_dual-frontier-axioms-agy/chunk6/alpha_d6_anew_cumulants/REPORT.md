# Team `Alpha-D6-Anew-And-P4-M108` — Chunk 6 Report: `a_new` Stress-Test (`c7_3_pool_v4`), 3-Point Bispectrum Cauchy–Schwarz Theorem, and 4-Point Cumulants

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_d6_anew_cumulants/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_d6_anew_cumulants/script.py) — clean, self-contained, `-B -W error` zero-warning reproduction (`124.88 s`, exit `0`)
- [`break_anew.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_d6_anew_cumulants/break_anew.cpp) — targeted C++ SA + Tabu + ILS + `1-for-k` + `2-for-k` + memetic/symmetry relinking solver (all compiled binaries deleted; zero `__pycache__`)
- [`c7_3_pool_v4.npz`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_d6_anew_cumulants/c7_3_pool_v4.npz) — `31,235` unique verified exact $C_7^{\boxtimes 3}$ 2-point integer vectors (`+174` over Chunk 5's `31,061`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk6/alpha_d6_anew_cumulants/results.json)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## Executive Summary

| Objective | Core Result | Verdict |
|---|---|---|
| **Goal A: Stress-test `a_new` on $C_7^{\boxtimes 3}$ & expand pool to `v4`** | **`a_new` (`pure` & `w3+w5`) survived every assault** across all 14 fixed sizes `k = 20..33`, unconstrained sweeps, 41 Fourier-mode starts, and 6 tilted face perturbations (`max <= +7.11e-15` vs `LP_min = +0.022992`). **Cracked Chunk 5's `k = 30` blind spot** (`-0.052068162`, matched twice identically via 2-vertex deletions of `k = 32` tight-face witnesses). Adding `+174` new verified vectors (`c7_3_pool_v4.npz`, `31,235` total) leaves `d = 6` inner-pool LB at **`3.317618` (`M >= 1333.3937`)** and `a_new` at `L1 = 1.8407e-05` (`pure`) / `1.8296e-05` (`w3+w5`). | **`OPEN`** (undefeated, NOT proved — `P_3(C_7^3)` barrier) |
| **Goal B1: Mixture-valid bispectrum Cauchy–Schwarz theorem** | For every distribution over size-$M$ subsets of $\mathbb{Z}_q^d$ ($\xi_3 = -\xi_1-\xi_2$), $\|B_{\text{norm}}(\xi_1,\xi_2)\| \le \frac{1}{M}\min_{i<j}\sqrt{\hat p(\xi_i)\hat p(\xi_j)}$. **Sharp** on `C5_4_kf` (`1.000000`, `max_viol = +3.42e-49`). **Closed-form all-$d$ refutation of `s_d(ϑ)` (`β=1`)**: `P3_hat((3,0..0),(3,0..0)) ~ c·1.148291^d` (`+0.906` at `d=1` $\to$ `+11.630` at `d=30`) against an **exact bound of `0`** (since $\hat p(1,0,\dots,0)=0$ on $B_0$). | **`PROVED`** (theorem & `s_d` all-$d$ violation) |
| **Goal B2: `q_3` ($\beta_3=1/c$), `q_4` ($\beta_4=1/c^2$), & `P_4(3.30)` `M*`** | `q_3` escapes the `B_0` zero-mode trap because $\hat p = 1-\beta_3 = 0.4090 > 0$ on $B_0$, so its bispectrum CS ratio **decays exponentially** as `0.3461^d -> 0` (`0.120` at `d=3`, `0.037` at `d=4`). `M*` (`P_4(3.30)`) passes the true $\sqrt{\hat p_i \hat p_j}$ bound (`0.3355` `maxPhi`, `0.3291` `minE`; note naive $\min \hat p_i$ gives `1.5034`, which is **NOT** valid even for a single set). | **`EXACT_NUMERICAL`** (`NO` zero-decay separation of `q_3` at large $d$) |
| **Goal B3: 3-AP, `b=1` triad, and 4-point `r_{I-I}` cumulants** | `AP_3/M`, `triad_b1_nL2`, `r_ne_exkurt`, and `intM = sum_{u!=0} r(u)(r(u)-1)/M^2` all fail to separate `q_3` from real independent sets (`d4_M108`, `d5_M367`, `rand_IS_d4_M82`, `C5_4_kf`) asymptotically. Finite-$d$ integrality violations (`intM < 0`) appear on `q3_C5_d4` (`-0.380`), `q4_C7_d3` (`-0.430`), and `q4_C7_d4` (`-0.172`), turning positive for all $d \ge 3$ (`q_3` on $C_7$) and $d \ge 5$ (`q_4` on $C_7$). | **`EXACT_NUMERICAL`** / **`REFUTED`** as asymptotic separator of `q_3` |

---

## 1. Goal A — Closing `a_new` on $C_7^{\boxtimes 3}$ (`OPEN`)

### 1.1 Exact `break_anew.cpp` Sweep Across `k = 20..33` & Unconstrained Sizes
Built `break_anew.cpp` combining random + guided-best `1-1` swaps, `1-for-k` ($k \le 4$), **simultaneous `2-for-k` pair insertion**, vertex tabu tenure, ruin-and-recreate, random $B_3 \ltimes \mathbb{Z}_7^3$ symmetry actions, and memetic elite crossover.

| Size `k` | `pool_v3` max (`pure`) | `break_anew` max (`pure`) | `break_anew` max (`w3+w5`) | Match vs `pool_v3` |
|---:|---:|---:|---:|---|
| 20 | `-0.165219365` | `-0.165219365` | — | exact (9 dec.) |
| 21 | `-0.159078068` | `-0.159078068` | — | exact |
| 22 | `-0.088996452` | `-0.088996452` | — | exact |
| 23 | `-0.144769721` | `-0.144769721` | — | exact |
| 24 | `-0.146380217` | `-0.146380217` | — | exact |
| 25 | `-0.051090649` | `-0.051090649` | — | exact |
| **26** | `-0.000000000` | `-6.16e-15` | `+3.97e-15` | exact (tight face) |
| **27** | `+0.000000000` | `-8.18e-15` | `+3.65e-15` | exact (tight face) |
| **28** | `+0.000000000` | `-5.85e-15` | `+1.09e-15` | exact (tight face) |
| 29 | `-0.026058574` | `-0.026058574` | — | exact |
| **30** | **`-0.052068162`** | **`-0.052068162`** *(sw2)* | **`-0.049029031`** | **exact after `k=32` seeding!** |
| 31 | `-0.022204696` | `-0.022204696` | `-0.022320903` | exact |
| **32** | `-0.000000000` | `-8.84e-15` | `+5.03e-15` | exact (tight face) |
| 33 | `-0.103759130` | `-0.103759130` | `-0.104983095` | exact |
| *free* | `0.000000000` | `0.000000000` | `+7.11e-15` | tight face (`LP_min = +0.022992`) |

**Key `k = 30` blind-spot diagnosis:** Both Chunk 5's `break_sz` (`-0.112`) and our unseeded `break_anew` run (`-0.112384`) missed `pool_v3`'s `#1 k=30` vector (`-0.052068162`: `002=18, 003=6, 022=12, 122=36, 133=96, 333=28`). Observing that this vector shares the exact orbit signature of `a_new`'s `k=32` tight-face vertex (`002=18, 003=6, 022=12, 122=36, 133=84, 333=26`), seeding `break_anew` with 2-vertex deletions of `k=32` tight-face sets immediately hit **`-0.052068162` twice independently**, closing all 14/14 sizes `k = 20..33`!

**Six tilted face perturbations & 41 Fourier-mode starts:** Tilts along `±003`, `+133`, `+012`, `+333`, `-002` and greedy waves on `a_new`'s 5 nonzero positive $B_3$-orbits `(0,0,1), (0,0,3), (0,1,1), (0,1,3), (1,1,3)` all plateaued at **`pure = +0.000000000`, `w3+w5 = +7.11e-15`**.

### 1.2 Enlarged `c7_3_pool_v4.npz` & Re-Separation
- Pool expanded from `31,061` (`pool_v3`) to **`31,235` unique verified exact vectors (`+174`)**.
- `d = 6 @ vartheta` re-separation on `pool_v4`:
  - `pure`: **`L1 = 1.840738e-05`**, `pseudo = +0.023978`, `pool_max = +1.07e-14`
  - `w3+w5`: **`L1 = 1.829622e-05`**, `pseudo = +0.023847`, `pool_max = +7.11e-15`
- `d = 6` inner-pool `rho_max` lower bound: **`rho_max >= 3.317618` (`M >= 1333.3937`)**, unchanged from `pool_v3` to 6 decimals.
- **Verdict:** **`OPEN`** — `a_new` is strongly stress-tested and undefeated, but remains unproved (Chunk 5 proved full `P_3(C_7^3)` SDP contains `d = 6 @ vartheta` with `L1 = 1.72e-10`).

---

## 2. Goal B — 3-Point Physical Cumulants, Bispectrum, & 4-Point Additive Energy

### 2.1 Brute-Force Normalization Check (`C7_d3_M33`, `M = 33, N = 343`)
With $\tilde f(\xi) = \hat f(\xi) / M$ (so $\tilde f(0) = 1$):
- **`T_3(I)` normalization correction:** Brute force gives `t3_cnt = 469`, **`T_3(I) = 469 / 33^2 = 0.430670340`**, and `sum_xi f_tilde(xi)^3 = 4.476361410 = (N / M) * T_3(I)` (**NOT** `N^2 * T_3 / M`, which is off by factor `N`).
- **`AP_3(I)` (translation-invariant!):** Brute force gives `128` triples, `AP_3(I) = 128/33 = 3.878787879`, matching `(M^2/N) sum_xi Re(B(xi, xi)) - 1` identically.
- **`E_+(I)`:** Brute force gives `11,281`, matching `(M^2/N) sum_xi p_hat(xi)^2` identically.
- **`M*` (`z_330_minE`) note:** Because `s(0,0) = 0.998094` (not `1.0`), exact `AP_3 = sum_xi P3_hat(xi, xi)/N - s(0,0)` matches physical `sum_{u!=0} P_3(u, 2u)` with `diff = 0.0` (`8.043433098`).

### 2.2 Master Comparison Table (`Real Codes` vs `q_3` / `q_4` / `s_d` vs `P_4(3.30)` `M*`)

| Object | $d$ | $M$ (`M_m`) | `AP_3` (`÷M`) | `triad_b1` (`nL2`) | `cos_pk` | `E_+/M^2` | `r_ne_exk` | `intM` | `max\|B\|/√bnd` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C7_d3_M33`** | 3 | 33 | `3.88` (`0.118`) | `+41.72` (`+1.985`) | `+1.000` | `10.359` | `+2.62` | `+8.389` | `0.6977` |
| **`d4_M108`** | 4 | 108 | `6.15` (`0.057`) | `+107.2` (`+2.169`) | `+0.986` | `21.432` | `+10.55` | `+19.441` | `0.6846` |
| **`d5_M367`** | 5 | 367 | `11.23` (`0.031`) | `+303.3` (`+2.581`) | `+1.000` | `49.553` | `+24.20` | `+47.556` | *(n/a)* |
| **`d6_M1120`** | 6 | 1120 | `13.33` (`0.012`) | `+618.5` (`+2.579`) | `+1.000` | `44.903` | `+33.42` | `+42.904` | *(n/a)* |
| **`C5_4_kf`** | 4 | 25 | `4.00` (`0.160`) | `+55.20` (`+1.473`) | `+1.000` | `9.000` | `+35.39` | `+7.040` | **`1.0000`** *(sharp)* |
| **`rand_IS_d4_M82`** | 4 | 82 | `2.85` (`0.035`) | `+113.3` (`+1.939`) | — | `4.915` | `+1.03` | `+2.927` | `0.3474` |
| **`M*` (`3.30 maxPhi`)** | 4 | 118.59 | `8.01` (`0.068`) | `+148.9` (`+2.701`) | `+0.742` | `7.421` | `+1.79` | `+5.430` | `0.3355` |
| **`M*` (`3.30 minE`)** | 4 | 118.59 | `8.04` (`0.068`) | `+151.4` (`+2.725`) | `+0.736` | `7.428` | `+1.77` | `+5.438` | `0.3291` |
| **`q3_C7_d3`** (`β3=1/c`) | 3 | 21.58 | `1.52` (`0.070`) | `+67.04` (`+1.997`) | — | `2.552` | `-0.55` | `+0.580` | `0.1197` |
| **`q3_C7_d4`** (`β3=1/c`) | 4 | 71.60 | `2.33` (`0.033`) | `+262.6` (`+2.746`) | — | `3.346` | `+0.62` | `+1.355` | `0.0369` |
| **`q3_C7_d5`** (`β3=1/c`) | 5 | 237.55 | `3.56` (`0.015`) | *(d=5)* | — | `4.567` | `+2.29` | `+2.569` | *(decays)* |
| **`q3_C5_d4`** (`β3=1/c5`) | 4 | 18.09 | `0.56` (`0.031`) | `+97.91` (`+1.646`) | — | `1.580` | `-1.76` | **`-0.380`** | `0.1120` |
| **`q4_C7_d3`** (`β4=1/c^2`) | 3 | 12.76 | `0.53` (`0.041`) | `+126.1` (`+2.125`) | — | `1.542` | `-0.55` | **`-0.430`** | `0.1431` |
| **`q4_C7_d4`** (`β4=1/c^2`) | 4 | 42.32 | `0.81` (`0.019`) | `+494.3` (`+2.924`) | — | `1.820` | `+0.62` | **`-0.172`** | `0.0437` |
| **`s3_C7_th`** (`β=1`) | 3 | 36.52 | `4.34` (`0.119`) | `+41.32` (`+1.987`) | — | `5.445` | `-0.55` | `+3.472` | **`∞` (`7.5e26`)** |
| **`s4_C7_th`** (`β=1`) | 4 | 121.15 | `6.67` (`0.055`) | `+161.7` (`+2.729`) | — | `7.718` | `+0.62` | `+5.726` | **`∞` (`1.0e26`)** |

*(All `max|B|/√bnd` values above use the exact mixture-valid Cauchy–Schwarz bound $\frac{1}{M}\min_{i<j}\sqrt{\hat p(\xi_i)\hat p(\xi_j)}$ computed directly in `results.json`.)*

### 2.3 Exact All-$d$ Mixture-Valid Bispectrum Cauchy–Schwarz Theorem (`PROVED`)
For any distribution $\mu$ supported on subsets $I \subset \mathbb{Z}_q^d$ of size $\le M$, since $|\hat f(\xi)| \le M$ pointwise, applying Cauchy–Schwarz to $\mathbb{E}[\hat f(\xi_1)\hat f(\xi_2)\hat f(\xi_3)]$ ($\xi_3 = -\xi_1-\xi_2$) gives:
$$|B_{\text{norm}}(\xi_1,\xi_2)| \le \frac{1}{M}\min\!\Big(\sqrt{\hat p(\xi_1)\hat p(\xi_2)},\ \sqrt{\hat p(\xi_1)\hat p(\xi_3)},\ \sqrt{\hat p(\xi_2)\hat p(\xi_3)}\Big).$$
*(Note: the stronger-looking $\frac{1}{M}\min(\hat p(\xi_1),\hat p(\xi_2),\hat p(\xi_3))$ is **false** even for a single set; it produced the spurious `1.5034` on `M*`, whereas the valid $\sqrt{\hat p_i \hat p_j}$ bound gives `0.3355` / `0.3291` on `M*` and is **exact sharp (`1.000000`)** on `C5_4_kf`!)*

Using the exact decomposition $\hat s_d(\xi) = \vartheta^d \delta_0(\xi) + 1 - \prod_j f_1(\xi_j)$ ($f_1 = [1,1,1,-\gamma,-\gamma,1,1]$), we obtain a closed-form formula for $\hat P_3((3,0,\dots,0), (3,0,\dots,0))$ valid for **all $d \ge 1$** (verified to `< 1e-11` against direct 2D FFT at $d = 1, 2, 3$):

| $d$ | `s_d(ϑ)` ($\beta=1$) $\hat P_3$ | Exact Bound | `q_3` ($\beta_3=1/c$) $\hat P_3$ | `q_3` Bound $M\sqrt{\hat p_1 \hat p_3}$ | `q_3` Ratio |
|---:|---:|---:|---:|---:|---:|
| 1 | `+0.905623` | **`0`** | `+1.131967` | `1.534e+00` | `0.7378` |
| 3 | `+0.968720` | **`0`** | `+1.154006` | `1.689e+01` | `0.0683` |
| 4 | `+1.007448` | **`0`** | `+1.167533` | `5.603e+01` | `0.0208` |
| 5 | `+1.051918` | **`0`** | `+1.183066` | `1.859e+02` | `0.0064` |
| 10 | `+1.395055` | **`0`** | `+1.302921` | `7.472e+04` | `1.74e-05` |
| 20 | `+3.447799` | **`0`** | `+2.019928` | `1.207e+10` | `1.67e-10` |
| 30 | **`+11.629696`** | **`0`** | — | — | — |

**Key answer to Goal B:**
1. **`s_d(ϑ)` ($\beta = 1$) IS refuted for ALL $d \ge 1$ with zero decay (in fact exponential divergence `~ 1.148291^d` against exact bound `0`!)** — proving no $s_d(\vartheta)$-matching distribution can have the pointwise product `s_d(u)s_d(v)s_d(u-v)/α_1^d` as its 3-point moment!
2. **Alpha-D5's `q_3` ($\beta_3 = 1/c < 1$) ESCAPES this and ALL tested global 3-point / bispectrum / 4-point inequalities asymptotically** because:
   - $\hat p(\xi) = 1 - \beta_3 = 0.40899 > 0$ on $B_0$ eliminates the zero-mode trap (ratio decays as `0.3461^d -> 0`);
   - `intM` grows as $\beta_3^2(\vartheta^2/7)^d = 0.3493\cdot 1.57242^d > 0$ for all $d \ge 3$ (only finite-$d$ `q3_C5_d4` and `q4_C7_{d=3,4}` fail);
   - `AP_3/M ~ (ϑ/7)^d`, `triad_b1_nL2`, and `r_ne_exkurt` all track real independent sets without separating `q_3` asymptotically;
   - `cos_phase_peak` is `+0.986..+1.000` on structured high-density codes (`C7_d3_M33`, `d4_M108`, `d5_M367`, `d6_M1120`, `C5_4_kf`), and `+0.74` on `M*`, reflecting phase-locking of peak Fourier modes (not a universal law for arbitrary mixtures of IS).
