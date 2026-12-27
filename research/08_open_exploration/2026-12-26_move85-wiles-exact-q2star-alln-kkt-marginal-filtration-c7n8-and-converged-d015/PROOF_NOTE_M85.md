# Move 85 — Proof Note: Exact Zero-Float $\mathbb{Q}(c)[\mu]$ All-Even-$n$ KKT for $q_2^*$ (`R_2 = 1.469396`), Exact Marginal $F$-Drop Filtration Through $C_7^8$ (`I_{12143}`), and Converged $n = 1..8$ Coupled Pareto at `δ = 0.015`

**Campaign:** `2026-12-26_move85-wiles-exact-q2star-alln-kkt-marginal-filtration-c7n8-and-converged-d015`  
**Status:** `PASS 5/5` (`AST = 17,948` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)  
**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)  
**Broken Assumption:** Move 84 showed unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2$ plateaus at `n = 2` (`1.469396`) and all 9 record $C_7$ IS satisfy $\max_{\Delta(I)} \bar{\nu}_0 \le 0.929519 < 1$, but did not yet (1) prove the exact algebraic KKT of the 12-point 3-orbit $q_2^*$ for all even $n$, (2) compute the full $2^n$ marginal log-gap filtration to distinguish one-step $\bar{\nu}_0 < 1$ from the exponential criterion $\Phi_n(1; \delta) > 0$, nor (3) establish the converged apples-to-apples $n = 1..8$ coupled Pareto curve strictly inside the true Wiles gap (`δ = 0.015 < 0.01789`).

---

## 1. Theorem 85-1a — Exact Zero-Float $\mathbb{Q}(c)[\mu]$ All-Even-$n$ KKT for $q_2^*$ & Marginal $F$-Drop Identity

The 12-point support on $\mathbb{Z}_7^2$ partitions into 3 exact equitable orbits of size 4:
- $O_0 = \{(1,4),(2,4),(5,0),(5,1)\}$ (`p = 0.055231`, ratio `1.000000`)
- $O_1 = \{(0,1),(1,6),(2,2),(3,0)\}$ (`p = 0.081369`, ratio `1.473248`)
- $O_2 = \{(4,3),(4,5),(6,3),(6,5)\}$ (`p = 0.113400`, ratio `2.053180`)

Exact reduced cubic $M(\mu) = \det(A_{\mathrm{orb}} - \mu K_{\mathrm{orb}}) / (-\det K_{\mathrm{orb}}) = \mu^3 + p_2 \mu^2 + p_1 \mu + p_0 \in \mathbb{Q}(c)[\mu]$ ($\mu = 2 R_2$):
- $p_0 = 10 + 14c - 10c^2$ (`2.7573322641`)
- $p_1 = -8 + 6c - c^2$ (`-0.4353531889`)
- $p_2 = -6 - 2c + 2c^2$ (`-3.1099162642`)

Certified in pure `Fraction` arithmetic over $[L_c, U_c]$ (width $8.08 \times 10^{-43}$):
- **Unique root:** $\mu^* \in [L_\mu, U_\mu]$, $\mu^* = 2.9387912553002957$, **`R_2(q_2^*) = 1.4693956276501479`** ($M'(\mu^*) = 7.195339 > 0$).
- **Exact KKT in $\mathbb{Q}(c)[\mu]/(M(\mu))$:**
  - `12/12` on-support residuals identically **`0`** in `QcMu`,
  - `37/37` off-support residuals strictly **`< 0`** (`max_hi_norm = -0.014824`),
  - `49/49` $(K^{\otimes 2} q_2^*)_x > 0$ (`min_lo_norm = +0.070217`),
  - **11D tangent-space Hessian strictly PD** (`min_pivot = 2.288304`, all 11 LDL$^\top$ pivots $> 2.28$).
- **Corollary (All-Even-$n$ KKT):** $q_2^{*\otimes k}$ satisfies strict KKT (`12^k` zero on-support, `49^k - 12^k` strictly negative off-support) on $\Delta(\mathbb{Z}_7^{2k})$ for **all $k \ge 1$**. If $R_2 \le R_2(q_2^*)$ holds globally on independent sets, `Thm 84-1a` immediately gives $\bar{\nu}_0(I) \le 0.969477 < 1$.
- **Exact Marginal $F$-Drop Identity & $C_5$ Calibration:**
  - $\bar{\nu}_0(p) = \frac{1}{n}\sum_{j=1}^n \exp(F(p_{-j}) - F(p))$ verified to `2.2e-16` on `I_3, I_{10}, I_{33}, C_5^2 I_5`.
  - Random half-subset calibration on $C_5$: $J_{12} \subset I_5^{\otimes 2}$ gives $\epsilon_{B_0} = 0.18349$, $\bar{\nu}_0 = 0.79271$, $F_{n-1}/F_n = 0.6515$; 10 draws of $J_{62} \subset I_5^{\otimes 3}$ give $\epsilon_{B_0} = 0.11686$, mean $\bar{\nu}_0 = 0.72019$, mean $F_{n-1}/F_n = 0.5312$. Thus a one-step bound $\bar{\nu}_0 \le 1 - \eta$ alone only yields $|I| \le (1-\eta)\vartheta_7^n$, whereas the exponential contradiction requires the multi-level criterion $\Phi_n(1; \delta) > 0$.

---

## 2. Theorem 85-1b — 220-Start Adversarial $R_2$ Stress-Test on $C_7^{3,4}$

- `C_7^3` (`N = 343`, `160` starts): `max_R2 = 1.46127771` (`supp = 48 = 12×4`, exact $q_2^* \otimes q_1^*$), **`0/160` breaches** above `R_2(q_2^*)`.
- `C_7^4` (`N = 2,401`, `60` starts): `max_R2 = 1.46939563` (`supp = 144 = 12^2`, exact $q_2^{*\otimes 2}$, `diff = +8.88e-16`), **`0/60` breaches**.

---

## 3. Theorem 85-2a — Exact All-$2^n$ Ternary-Packed Marginal Log-Gap Filtration Through $C_7^8$ (`I_{12143}`)

Exact $O(M^2 n + n 3^n)$ ternary-packed DP (`0` conflicts, `tele_err = 0.0e+00`, `pf_err = 9.3e-13`, `naive_ref max_err = 4.5e-15`, `I_{12143}` in `0.056s`):

| Set | $M$ | $\epsilon_{B_0}$ | $\bar{\nu}_0$ | `F_{n-1}/F_n` | Level increments $\Delta_k = \bar{F}_k - \bar{F}_{k-1}$ (`k = 1..n`) |
|---|---:|---:|---:|---:|---|
| `C7_1_I3` | 3 | `0.10065` | `0.90425` | `0.0000` | `[0.10065]` |
| `C7_2_I10` | 10 | `0.04797` | `0.91718` | `0.0989` | `[0.00948, 0.08645]` |
| `C7_3_I33` | 33 | `0.03376` | `0.92388` | `0.2183` | `[0.00445, 0.01766, 0.07917]` |
| `C7_4_I108` | 108 | `0.02873` | `0.91026` | `0.1816` | `[0.00010, 0.00233, 0.01845, 0.09404]` |
| `C7_5_I367` | 367 | `0.01819` | `0.92862` | `0.1858` | `[0.00025, 0.00061, 0.00238, 0.01365, 0.07405]` |
| `C7_6_I1120` | 1,120 | `0.02908` | `0.88157` | `0.2776` | `[0.00087, 0.00124, 0.00264, 0.00895, 0.03474, 0.12605]` |
| `C7_7_I3686` | 3,686 | `0.02608` | `0.91745` | **`0.5277`** | `[0.00241, 0.00573, 0.00934, 0.01414, 0.02286, 0.04185, 0.08622]` |
| **`C7_8_I12143`** | **12,143** | **`0.02370`** | **`0.91790`** | **`0.5480`** | `[0.00127, 0.00218, 0.00431, 0.00811, 0.01473, 0.02631, 0.04698, 0.08570]` |
| `C5_2_I5` | 5 | `0.00000` | `1.00000` | `0.0000` | `[0.0, 0.0]` |
| `C5_4_KF_chiral` | 25 | `0.00000` | `1.00000` | `0.0000` | `[0.0, 0.0, 0.0, 0.0]` |
| `C5_6_J62_rand` | 62 | `0.11686` | `0.70280` | `0.4966` | `[0.00794, 0.01709, 0.03939, 0.09066, 0.19311, 0.35299]` |

---

## 4. Theorem 85-2b — Converged $n = 1..8$ Coupled Pareto Scaling at `δ = 0.015`

Strictly inside the true Wiles gap (`0.015 < 0.01789`), **`max_fek_viol = 0.0e+00`** across all pairwise splits `a + b = n`, all feasible, exact duality satisfied:

| $n$ | `phi0` | `EB1M` | `dgap` | **`phi1`** | **`d_couple`** | `phi1_nu` $(\bar{\nu}_0, \bar{\nu}_1, \bar{\nu}_2)$ |
|---:|---:|---:|---:|---:|---:|---|
| 1 | `0.513333` | `0.406706` | `+0.106627` | **`+0.114445`** | `+0.007818` | `(0.9851, 0.0106, 0.0043)` |
| 2 | `0.500807` | `0.454269` | `+0.046538` | **`+0.062907`** | `+0.016368` | `(0.9720, 0.0097, 0.0182)` |
| 3 | `0.488468` | `0.442045` | `+0.046423` | **`+0.062913`** | `+0.016490` | `(0.9620, 0.0148, 0.0232)` |
| 4 | `0.477645` | `0.457041` | `+0.020604` | **`+0.044418`** | `+0.023814` | `(0.9507, 0.0226, 0.0267)` |
| **5** | `0.469652` | **`0.488442`** | **`-0.018790`** | **`+0.004996`** | `+0.023786` | `(0.9394, 0.0254, 0.0353)` |
| 6 | `0.466864` | `0.475030` | `-0.008166` | **`+0.023140`** | `+0.031306` | `(0.9462, 0.0232, 0.0306)` |
| 7 | `0.466126` | `0.478678` | `-0.012552` | **`+0.021542`** | **`+0.034094`** | `(0.9487, 0.0209, 0.0304)` |
| **8** | **`0.465260`** | **`0.476454`** | **`-0.011194`** | **`+0.020323`** | **`+0.031517`** | `(0.9436, 0.0257, 0.0307)` |

- **Key structural discovery:** `C_7^5` (driven by the near-tight `I_{367}` code, $\epsilon_{B_0} = 0.01819$) already hits **`phi1(5, 0.015) = +0.004996`** — **4× lower than `C_7^{6,7,8}`** — while **`d_couple` rescues `phi1 > 0` past a negative `dgap` across every single dimension `n = 5, 6, 7, 8`**!
- **Next Wiles target (Move 86):** Inspect the **exact `C_7^5` (`δ = 0.015`) `phi1` minimizer** (`0.004996`!) and test `δ = 0.010, 0.012, 0.015` on `C_7^5` & `C_7^{10}` (`I_{367}^{\otimes 2}`-seeded!) — checking the exact **2-level / $k$-level marginal curve $\Delta_k$** on the `phi1` minimizer vs `I_{367}` and `I_{12143}`, AND testing whether a **global 1-step-plus-marginal copositive certificate** beats `phi1(5, 0.015) = +0.0050` toward an all-$n$ proof of $\Phi_n(1; \delta) > 0$!
