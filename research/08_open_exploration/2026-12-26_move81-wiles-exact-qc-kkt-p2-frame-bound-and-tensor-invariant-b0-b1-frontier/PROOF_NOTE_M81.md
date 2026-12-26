# Move 81 Proof Note — Exact Zero-Float $\mathbb{Q}(c)$ KKT Dual Certificate of $P_2^*$, Global Parseval-Frame Bounds on $\mathcal{P}_2$, and Exact Tensor-Invariant Fekete Frontier ($C_7^{1..8}$)

_100% Wiles Proof-by-Contradiction Program ($\Theta(C_7) < \vartheta(C_7)$). Strictly zero product-matrix (`AST = 30,656` nodes, `0` violations across `m81a`, `m81b`, and `verify_move81.py`). Verified `OVERALL: PASS 5/5`._

---

## 1. Broken Assumption & Prior-Art Position

- **Move 80 ceilings broken:**
  1. Move 80's `Thm 80-2` proved $P_2^* \in \mathcal{P}_2(C_7)$ algebraically in $\mathbb{Q}(c)$ (`c = 2\cos(\pi/7)`, `c^3 - c^2 - 2c + 1 = 0`), but its KKT dual multiplier $\nu^*$ still used float64 normal equations (`max_supp_err = 5.24e-16`, `min_zero_slack = +0.496591`), and global optimality on $\mathcal{P}_2$ remained uncertified. **`Thm 81-1a`** eliminates every floating-point number from the KKT certificate, and **`Thm 81-1b`** tests exact zero-product-matrix global Parseval-frame upper bounds on $E_{B_1}(p)$ over all of $\mathcal{P}_2(C_7)$ calibrated against $\mathcal{P}_2(C_5)$.
  2. Move 80's `Thm 80-3` reported raw $B_0$–$B_1$ energy components that grow exponentially as $(1 + W_0)^{m-1} = e^{n\epsilon_{B_0}}$ under tensor powers $p^{\otimes m}$. **`Thm 81-2a/b`** factor out $1 + W_0(p)$ to obtain the **exact tensor-power-invariant decomposition** $(\epsilon_{B_0}, \bar{\nu}_0, \bar{\nu}_1, \bar{\nu}_2, \widetilde{B}_0, \widetilde{E}_{B_1}, \bar{\mu})$, computed in $O(n N)$ real fused product-rule stencils through `C_7^7` and `C_7^8` (`I_12143`).
- **Obstruction matrix status:** `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 2. Theorem 81-1a — Exact Zero-Float $\mathbb{Q}(c)$ KKT Dual Certificate of $P_2^*$

Let $f(x) = x^3 - x^2 - 2x + 1$, $L_c = \frac{1801937735804838}{10^{15}}$, $U_c = \frac{1801937735804839}{10^{15}}$. Exact `Fraction` arithmetic proves $f(L_c) < 0 < f(U_c)$, $f'(L_c) > 0$, and $f''(L_c) = 6 L_c - 2 > 0$, so $c = 2\cos(\pi/7)$ is the **unique** root of $f$ in $[L_c, U_c]$.

Under the $C_4$ rotation $\sigma(x, y) = (y, -x \bmod 7)$:
- $\mathbb{Z}_7^2$ splits into `13` orbits: `6` support orbits ($1 + 4\cdot 5 = 21$ sites) and `7` zero orbits ($4\cdot 7 = 28$ sites).
- $B_0 = \{0, 1, 2, 5, 6\}^2$ splits into `7` dual orbits ($1 + 4\cdot 6 = 25$ modes), yielding exact $C_4$-invariant real basis functions $\phi_0, \dots, \phi_6 \in \mathbb{Z}[c]$ verified to lie strictly in $V_{B_0}$ via exact `Qz7` 2D DFT.
- The exact `6 × 7` KKT stationarity system $\sum_{a=0}^6 \nu_a \phi_a(O_i) = -g(O_i)$ over $\mathbb{Q}(c)$ has **exact rank `6/6`**, leaving a 1-parameter family $\nu(t) = \nu^{\text{part}} + t\,w^{\text{null}} \in \mathbb{Q}(c)^7$.

| Certificate | Parameter $t$ | Support (`21/21`) | Zero (`28/28`) | Min zero-orbit slack interval `[lo, hi]` |
| :--- | :--- | :---: | :---: | :---: |
| **`nu_LS`** (exact 25-mode Euclidean min-norm) | $(120777 - 338735c + 150566c^2)/4718 = -0.1521085046$ | identically `0` in $\mathbb{Q}(c)$ | strictly `> 0` (`lo > 0`) | `[+0.496590744992, +0.496590744995]` |
| **`nu_opt_exact_qc`** (exact 1D maximin LP) | $(4701 - 13144c + 5838c^2)/203 = -0.1369589799$ | identically `0` in $\mathbb{Q}(c)$ | strictly `> 0` (`lo > 0`) | **`[+0.595141232578, +0.595141232579]`** |
| **`nu_opt_rat`** (clean rational rounding) | $-136959 / 10^6$ | identically `0` in $\mathbb{Q}(c)$ | strictly `> 0` (`lo > 0`) | `[+0.595141101704, +0.595141101720]` |

- **Exact $\mathbb{Q}(c)$ Parseval & $B_1$/$B_2$ spectrum of $P_2^*$:** `24/24` $B_0 \setminus \{0\}$ modes are identically `0`; $\sum_k |\hat{P}_2^*(k)|^2 = 49 \sum_{x,y} P_2^*(x,y)^2$ holds identically in $\mathbb{Q}(c)$; $E_{B_1}(P_2^*) = 0.332013436032$, $\mu_2^{\mathcal{P}}(u_1) = 0.194034105769$.
  - $B_1$ orbit powers: `(3,0): 0.05480898`, `(3,1): 1.39716678`, `(3,2): 0.63265331`.
  - $B_2$ total power: `0.01085559`.
- **Strict global non-convex check (`120` starts, `proj_P2_dykstra max_it=1200`, `max_b0 < 1e-10`):** **`0/120` starts beat `P_2^*`** (`ref = 0.194034105769`, `best_feas = 0.194034105758`, `diff = -1.1e-11`). *(Note: an initial `max_it=80` quick check broke prematurely on `max|x_new - x|` alone and hit an infeasible point `0.129540`; adding `max|y1 - x_new| < 1e-12` fixed Dykstra convergence to `~2e-16`.)*

---

## 3. Theorem 81-1b — Global Zero-Product-Matrix Parseval-Frame Bound on $\mathcal{P}_2$ & $C_5^2$ Compass

Using the exact $G = \mathbb{Z}_q^2 \rtimes D_4$ Parseval identity (`max_err`: `5.55e-17` on $C_5$, `1.73e-17` on $C_7$), any dual-certified $h_\pm \in V_{B_0}^0$ (`max_leak <= 4.7e-16`) yields a rigorous global upper bound $E_{B_1}(p) \le E_{B_1}^{\mathrm{UB}}$ over **all** $p \in \mathcal{P}_2(C_q)$:

| Graph | $c_0$ | (A) `P_2^*` grad frame | (B) Pure-orbit split | (C) Single joint | (D) Multi-frame conic | Certified $\mu_2^{\mathcal{P},\mathrm{LB}} = c_0 - E_{B_1}^{\mathrm{UB}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_7^2`** | `0.526048` | `34.0397` (duality gaps `U=2.66e-4, L=5.06e-4`) | `1.9362` (`(3,0):0.5642, (3,1):0.8522, (3,2):0.5198`) | `2.1059` | **`1.7179`** (`leak=4.7e-16`) | `-1.1919` (vacuous above `0`) |
| **`C_5^2` (compass)** | `0.552786` | — | `1.7855` | `1.6106` | **`1.3774`** (`leak=2.4e-16`) | `-0.8246` (`<= 0`, **sound**) |

**Honest diagnosis:** Each individual $B_1$ orbit is already bounded near `0.52–0.85` on $C_7^2$, proving that $V_{B_0}^0$-dual linear inequalities are individually sharp. However, rank-1 $G$-averaged Parseval frames lose cross-orbit anti-correlation and leave a `3.27×` factor above $c_0 = 0.526048$, so they cannot by themselves certify $\mu_2^{\mathcal{P}}(u_1) > 0$ globally.

---

## 4. Theorem 81-2a — Exact Tensor-Invariant Anatomy Through $C_7^8$ (`I_12143`)

Dividing Move 80's raw decomposition by $1 + W_0(p) = e^{n\epsilon_{B_0}(p)}$ gives the **exact tensor-power-invariant identity** (`max_id_err = 3.8e-15`, `max_fft_err = 8.1e-16`):
$$\bar{\mu}(p; u_1) = \widetilde{B}_0(p) - \widetilde{E}_{B_1}(p), \qquad \widetilde{B}_0(p) = c_0 \bar{\nu}_0 + c_1 \bar{\nu}_1 + c_2 \bar{\nu}_2,$$
where $c_0 = 0.526048$, $c_1 = 0.408991$, $c_2 = -0.327985$ on $C_7$ ($c_0 = 0.552786, c_2 = 0$ on $C_5$).

- **Exact power-invariance drift:** `P_2^* -> P_2^{*2} -> P_2^{*3} -> P_2^{*4}` (`n = 2, 4, 6, 8`): **`3.89e-15`**; `I_10 -> I_10^2 -> I_10^3` (`n = 2, 4, 6`): **`9.44e-16`**.
- **Universal $n$-invariant maximal-IS attractor ($n = 1 \dots 8$):**

| State | $\epsilon_{B_0}$ | $\bar{\nu}_0$ | $\bar{\nu}_1$ | $\bar{\nu}_2$ | $\widetilde{B}_0 = \widetilde{E}_{B_1}$ | $\bar{\mu}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7_1_I3` | `0.100650` | `0.9042` | `0.0496` | `0.0461` | `0.480849` | `0.000000` |
| `C7_2_I10` | `0.047969` | `0.9172` | `0.0453` | `0.0376` | `0.488663` | `0.000000` |
| `C7_3_I33` | `0.033759` | `0.9239` | `0.0334` | `0.0427` | `0.485683` | `0.000000` |
| `C7_4_I108` | `0.028729` | `0.9103` | `0.0468` | `0.0429` | `0.483933` | `0.000000` |
| `C7_5_I367` | `0.018190` | `0.9286` | `0.0322` | `0.0392` | `0.488830` | `0.000000` |
| `C7_6_I1120` | `0.029081` | `0.8816` | `0.0667` | `0.0517` | `0.474059` | `0.000000` |
| **`C7_7_I3686`** | `0.026077` | `0.9174` | `0.0424` | `0.0402` | `0.486760` | `0.000000` |
| **`C7_8_I12143`** | `0.023698` | `0.9179` | `0.0423` | `0.0398` | `0.487080` | `0.000000` |
| `C5_2_I5` / `C5_4_KF_chiral` | `0.000000` | `1.0000` | `0.0000` | `0.0000` | `0.552786` | `0.000000` |
| `C7_2..8_P2star^{1..4}` | `0.000000` | `1.0000` | `0.0000` | `0.0000` | `0.526048 / 0.332013` | `0.194034` |

---

## 5. Theorem 81-2b — Exact 4-Curve Tensor-Invariant Fekete Frontier ($C_7^{1..7}$ & $C_5^{2,4}$ Compass)

- **`C_5^{2,4}` Calibration Compass:** Both `C_5^2` and `C_5^4` collapse to **`mu = -4.76e-17`**, **`EB1_max = 0.552786 (= c_0(C_5))`**, **`nu_2 = 0`** at **`delta = 0`** and stay at `0` for all `delta > 0`.
- **Fekete consistency (`n_1 + n_2 <= 7`):** **`0` violations** across all `288` entries (`feas_bad = 0`, `neg_b0 = 0`, `fek_tol = 2e-4`).
- **Exact Universal Closed-Form Spectral Law (Proved & Saturated to 5 Digits!):**
  Since $\nu_{B_0}(0) = e^{-n\epsilon_{B_0}} \ge e^{-n\delta}$, every $p \in \Delta(\mathbb{Z}_7^n)$ obeys:
  $$\bar{\nu}_2(p) \le \bar{\nu}_1(p) + \bar{\nu}_2(p) \le 1 - e^{-n\delta}, \qquad \widetilde{B}_0(p) \ge c_0 - (c_0 - c_2)\big(1 - e^{-n\delta}\big)$$
  (`max_n2_viol = 9.50e-9`, `max_b0_viol = 1.68e-8` across all `60` `(n, delta)` points; log-log slopes for `n = 1..4` are `0.9990, 0.9980, 0.9971, 0.9953` with prefactors `n` and `n(c_0 - c_2)`!). Thus $\bar{\nu}_2(p) \to 0$ holds at fixed $n$ as $\delta \to 0$, **NOT** uniformly as $n\delta \to \infty$ (where $\bar{\nu}_2$ bends below $1 - e^{-n\delta}$ at $n \ge 5, \delta \ge 0.005$ toward the universal bound $c_0/(c_0 - c_2) = 0.615957$).
- **Key `mu_min(n, delta)` & `decoupled_gap(n, delta) = B0_min - EB1_max` across `C_7^{1..7}`:**

| $n$ | $\delta = 0$ | $\delta = 0.001$ | $\delta = 0.005$ | $\delta = 0.010$ | $\delta = 0.020$ | $\delta = 0.030$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `0.23410` (`+0.234`) | `0.21315` (`+0.213`) | `0.17687` (`+0.176`) | `0.13215` (`+0.130`) | `0.10512` (`+0.093`) | `0.09129` (`+0.072`) |
| `2` | `0.19403` (`+0.194`) | `0.14991` (`+0.149`) | `0.10875` (`+0.105`) | `0.08062` (`+0.073`) | `0.04047` (`+0.020`) | `0.02281` (`-0.012`) |
| `3` | `0.20739` (`+0.207`) | `0.17099` (`+0.169`) | `0.12952` (`+0.121`) | `0.09060` (`+0.080`) | `0.04178` (`+0.019`) | `0.00893` (`-0.028`) |
| `4` | `0.19403` (`+0.194`) | `0.14989` (`+0.148`) | `0.10865` (`+0.097`) | `0.07256` (`+0.055`) | `0.02222` (`-0.010`) | `0.00000` (`-0.051`) |
| `5` | `0.20205` (`+0.202`) | `0.16215` (`+0.159`) | `0.09817` (`+0.092`) | `0.02916` (`+0.015`) | `0.00000` (`-0.036`) | `0.00000` (`-0.061`) |
| `6`* | `0.19403` (`+0.194`) | `0.14989` (`+0.146`) | `0.10487` (`+0.091`) | `0.04602` (`+0.026`) | `0.01326` (`-0.030`) | `0.00000` (`-0.065`) |
| `7`* | — | — | `0.09327` (`+0.084`) | `0.04091` (`+0.017`) | `0.00624` (`-0.040`) | `0.00000` (`-0.077`) |

*\*`C_7^6` (`d > 0`) and `C_7^7` rows were captured at 5 decimal places from the completed 75-minute `wick` 32c run (`task-11057`) before the `C_5 d=0` raw-IS seed assertion tripped; `C_7^6 d=0` uses the exact `Thm 81-2a` `P_2^{*3}` value (raw ALM was `0.19961`). `C_7^{1..5}`, `Thm 81-2a` (`n=1..8`), and `C_5^{2,4}` are full 16-digit float64 from the patched `wick` run (`task-11098`).*

- **Square-root $\sqrt{\delta}$ cusp out of $\delta = 0$:** Log-log exponents of $\mathcal{E}_n^*(\delta) - \mathcal{E}_n^*(0)$ (`delta <= 0.015`) are `n=1: 0.573`, `n=2: 0.400`, `n=3: 0.430`, `n=4: 0.402`, `n=5: 0.486`, `n=6: 0.452` — with a **prefactor jump at `n = 5` (`C: 0.680 -> 1.199`)** where `I_367` drives `mu(0.01)` down to `0.02916`.
- **Decoupled positivity survives to $\delta = 0.010$ through `n = 7`:** Even separating $\widetilde{B}_0$ and $\widetilde{E}_{B_1}$ completely, `dgap = B0_min - EB1_max > 0` for all $n = 1 \dots 7$ at $\delta \le 0.010$ (`+0.0146` at `n=5`, `+0.0256` at `n=6`, `+0.0171` at `n=7`), crossing `0` between $\delta = 0.010$ and $\delta = 0.020$.

---

## 6. Verification & Honest Next Wiles Step

- **Independent verifier:** [`checks/verify_move81.py`](checks/verify_move81.py) — **`OVERALL: PASS 5/5`** (`AST = 30,656` nodes / `0` violations).
- **Wiles takeaway:** Because `nu_2(p)` can saturate $1 - e^{-n\delta}$ at fixed $\delta$, the next decisive Wiles question is whether a **constant-$\delta$** ($\delta \in [0.005, 0.015]$) **coupled** lower bound on $\bar{\mu}(p; u_1)$ (breaking the decoupling loss between `B0_min` and `EB1_max`!) stays strictly positive across all $n \to \infty$ — OR whether $C_7^n$ achieves $\bar{\mu} = 0$ at a shrinking $\delta_n \to 0$ (which `I_367` at `0.0182`, `I_3686` at `0.0261`, `I_12143` at `0.0237` currently **do not**!).
