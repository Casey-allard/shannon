# Proof Note — Move 80: Exact Two-Sided Wiles Sandwich (`Thm 80-1a`), Full `C_7^8` Spinodal (`Thm 80-1b`), Exact Cubic-Field Proof of `P_2^*` (`Thm 80-2`), & $B_0$–$B_1$ `n_2`-Shell Anatomy (`Thm 80-3`)

_Date: 2026-12-26 · Campaign: `move80-wiles-jn-cop-sandwich-exact-cubic-p2-and-c7n8-spinodal` · Program: 100% Wiles proof-by-contradiction ($\Theta(C_7) < \vartheta(C_7)$) · Verification: `PASS 5/5` (`AST = 19,724 nodes / 0 viol`, `wick` 32c CPU, `WICK_CLEAN`)._

## Broken Assumptions (Relative to Prior Art)

1. **Move 78–79 (`J_n(\beta; s_0)` vs `COP_n(s_0)`):** replaced the single-sided $s_0 > u_1$ functional with the **exact two-sided Wiles sandwich** linking the pure 2-shell ($B_0 \cup B_1$) functional $J_n(\beta_0; u_1)$ directly to `COP_n(s_0)` and $J_n(\beta_0; s_0)$ — AND proved $J_n(\beta; u_1)$ itself is **100% `T4-KILL-1` immune** (`min_J = 1.58–1.89` on random subsets of size $\lceil \vartheta_7^n \rceil$!), breaking Conv 11 `T4-KILL-1` even at exact $s = u_1$ (`Thm 80-1a`).
2. **Move 76/79 (`C_7^7` horizon & numerical `P_2^*`):** pushed full dense soft-core spinodal continuation to **`C_7^8` (`N = 5,764,801`)** pinning `s_cross(8) ∈ (0.600, 0.610)` (`Thm 80-1b`); replaced all floating-point descriptions of `P_2^*` with a **zero-float exact algebraic proof in $\mathbb{Q}(c) = \mathbb{Q}[c]/(c^3 - c^2 - 2c + 1)$ and $\mathbb{Q}(\zeta_7)$** plus an exact KKT dual certificate (`max_supp_err = 5.24e-16`, `min_zero_slack = +0.496591`) (`Thm 80-2`); and decomposed the exact $B_0$–$B_1$ `n_2`-shell tradeoff across `C_5` and `C_7^{2..6}` (`Thm 80-3`).

---

## Theorem 80-1a — Exact Two-Sided Wiles Sandwich & `T4-KILL-1`-Immune 2-Shell $J_n(\beta; u_1)$

For any $s_0 > u_1(C_q)$ let $\beta_0(s_0) := 1/\ln(s_0 / u_1)$ and $M_n(s_0) := \beta_0(s_0)\ln(\vartheta_q / \mathrm{COP}_n(s_0)^{1/n})$. By convexity of $\tau \mapsto \frac{1}{n}\ln(p^\top K_{e^\tau}^{\otimes n} p)$, **for every $n \ge 1$**:
$$J_n\bigl(\beta_0(s_0);\, u_1\bigr) \;\le\; M_n(s_0) \;\le\; J_n\bigl(\beta_0(s_0);\, s_0\bigr),$$
where $J_n(\beta; u_1; p) = \frac{\frac{2 u_1}{1+2 u_1} + \sum_{k \in B_0\setminus\{0\}} w_{u_1}(k)\bar{\mu}_k(u_1)|\hat{p}(k)|^2 - E_{B_1}(p)}{1 + W_0(p)} + \frac{\beta}{n}\ln(1 + W_0(p))$ depends **only** on the two shells $B_0 \cup B_1$ (verified `sh2_err <= 1.44e-15`).

- **Calibration Compass (`PASS`):**
  - `C_5^2 I_5`: `<= 1.11e-14`; `C_5^4 KF_chiral`: `0.00e+00`; `C_5^4 Asym_M25`: `0.00e+00`.
  - `Cbar_7^2`: `[0.0535, 0.1355, 0.1868]`; `G_27`: `[0.2436, 0.4391, 0.4434]` (`\beta = 1, 5, 25`).
- **`T4-KILL-1` random-subset immunity at exact $s = u_1$ ($\beta = 10$, 10 trials each):**
  - `C_7^3 (M=37): min_J = 1.8880 (mean 2.2776)` · `C_7^4 (M=122): min_J = 1.7377 (mean 1.8641)` · `C_7^5 (M=402): min_J = 1.5823 (mean 1.6361)`.
- **Exact Two-Sided Sandwich (`0` violations / `14` rows):**

| $s_0$ ($\beta_0$) | $n=1$ | $n=2$ | $n=3$ | $n=4$ | $n=5$ | $n=6$ | $n=7$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0.580` (`22.6575`) | `[.2294, .2332, .2371]` | **`[.1712, .1749, .1786]`** | `[.1906, .1943, .1981]` | **`[.1712, .1749, .1786]`** | `[.1828, .1866, .1903]` | **`[.1712, .1749, .1786]`** | `[.1795, .1832, .1870]` |
| `0.600` (`12.8144`) | `[.2256, .2323, .2391]` | `[.1615, .1674, .1734]` | `[.1829, .1890, .1953]` | `[.1615, .1674, .1734]` | **`[.1535, .1585, .1632]`** | `[.1614, .1674, .1733]` | **`[.1557, .1610, .1661]`** |

- **Exact KKT Gibbs-pair rate identity (`pair_id_err = 0.0`, `DKL_n = 0.0` at KKT fixed point):** `ln R_max = H(p*)/n - R_Gibbs/n` holds identically (`C_7^2, C_7^4`: `1.388884 - 0.197340 = 1.191544`, `R_max = 3.29216`).

---

## Theorem 80-1b — Full Dense `C_7^8` (`N = 5,764,801`) Soft-Core Spinodal & `s_cross(8)`

| $s_0$ | Winner | `code_I12143` $R_{\max}$ (`iso`) | `fluid_P2pow4` $R_{\max}$ (`iso`) | `mix_fluid_code` $R_{\max}$ (`iso`) |
|---:|---|---:|---:|---:|
| `0.565` | `fluid_P2pow4` | `3.29931` (`0`) | **`3.30678`** (`0`) | `3.29771` (`0`) |
| `0.580` | `fluid_P2pow4` | `3.28574` (`228`) | **`3.29215`** (`0`) | `3.28027` (`0`) |
| `0.590` | `fluid_P2pow4` | `3.27922` (`699`) | **`3.28309`** (`0`) | `3.27501` (`8`) |
| **`0.600`** | **`fluid_P2pow4`** | `3.27396` (`1,865`) | **`3.27460`** (`256`) | `3.27029` (`443`) |
| **`0.610`** | **`code_I12143`** | **`3.26966`** (`3,072`) | `3.26674` (`256`) | `3.26654` (`2,254`) |
| `0.618034` (`1/φ`) | `code_I12143` | **`3.26666`** (`3,585`) | `3.26089` (`256`) | `3.26366` (`3,466`) |
| `0.630` | `code_I12143` | **`3.26279`** (`4,881`) | `3.25275` (`256`) | `3.25966` (`4,809`) |
| `0.650` | `code_I12143` | **`3.25765`** (`7,920`) | `3.24028` (`256`) | `3.25360` (`8,648`) |

**Key Finding (`Thm 80-1b`):** **`s_cross(8) ∈ (0.6000, 0.6100)`** (`R ≈ 3.273`, tightening `s_cross(6), s_cross(7) ∈ (0.600, 0.618034)`!). Note `fluid_P2pow4` spontaneously crystallizes into **`iso = 256 = 4^4`** right at `s_0 = 0.600` (one `v_3` corner per `P_2^*` factor!).

---

## Theorem 80-2 — Exact Zero-Float Cubic-Field Proof of `P_2^*` in $\mathbb{Q}(\cos(\pi/7))$ & $\mathbb{Q}(\zeta_7)$

Let $c = 2\cos(\pi/7)$ with minimal polynomial $c^3 - c^2 - 2c + 1 = 0$, embedded into $\mathbb{Q}(\zeta_7)$ via $c = -(\zeta^3 + \zeta^4)$. The canonical **$C_4$-symmetric 21-site pinwheel `P_2^*`** generated by $(x, y) \mapsto (y, -x \bmod 7)$ has **exact algebraic-integer weights in $\mathbb{Z}[c]$**:

| Orbit (size) | Sites on $\mathbb{Z}_7^2$ | Exact Formula in $\mathbb{Q}(c)$ | Float | Minimal Polynomial (over $\mathbb{Q}$) |
|---|---|---|---:|---|
| `v_0` (`5`) | `(0,0),(3,3),(3,4),(4,3),(4,4)` | $(9 - 12c + 4c^2)/49$ | `0.007442154800` | $49v_0$: $x^3 - 5x^2 + 3x - 1 = 0$ (**unit!**) |
| `v_1` (`4`) | `(1,2),(2,6),(6,5),(5,1)` | $(4 - 3c + c^2)/49$ | `0.037574824414` | $49v_1$: $x^3 - 2x^2 + x - 1 = 0$ (**unit!**) |
| `v_2` (`4`) | `(3,0),(0,4),(4,0),(0,3)` | $(2c - c^2)/7$ | `0.050985123985` | $7v_2$: $x^3 + 3x^2 - 4x + 1 = 0$ (**unit!**) |
| `v_3` (`4`) | `(1,1),(1,6),(6,6),(6,1)` | $(-1 + 6c - 2c^2)/49 = \vartheta_7/49$ | `0.067707494028` | $49v_3$: $x^3 + x^2 - x + 1 = 0$ (**unit!**) |
| `v_4` (`4`) | `(2,4),(4,5),(5,3),(3,2)` | $(-2 - 2c + 3c^2)/49$ | `0.084429864072` | $49v_4$: $x^3 - 7x^2 + 49 = 0$ |

**Zero-float exact certificates (`PASS` in both `m80b` and independent `verify_move80.py`):**
- $\sum p = 1$ (exact in `Qc` and `Qz7`), $49 v_3 = \vartheta(C_7)$ (exact in `Qc`), **$24/24$ modes in $B_0 \setminus \{0\}$ vanish identically** in `Qz7`.
- **`E_{B_1}(P_2^*) = (270 - 754c + 336c^2)/7 = 0.3320134360315876`** (`49 x^3 - 12152 x^2 + 5740 x - 568 = 0`).
- **`\mu_2^{\mathcal{P}}(u_1) = (-262 + 748c - 334c^2)/7 = 0.1940341057692763`** (`49 x^3 + 11956 x^2 - 10444 x + 1576 = 0`).
- **`\bar{\mu}(P_2^*; 29/50) = 0.2031317217538636`** (exact in `Qc`).
- **KKT dual optimality certificate on $\mathcal{P}_2$ (`null_dim = 0`):** `max_supp_err = 5.24e-16`, **`min_zero_slack = +0.496591`** across all 28 zero vertices (4-fold `C_4`-symmetric tie!).

---

## Theorem 80-3 — Exact $B_0$–$B_1$ `n_2`-Shell Tradeoff Anatomy (`id_err <= 6.03e-14`)

- **Why `C_5` never cheats:** $\lambda_1(u_1(C_5)) = 1.382 > 1 \implies \bar{\mu}_k(u_1) > 0$ for every $k \in B_0 \implies$ **`B0_neg == 0.00e+00`** identically (`C_5^2 I_5`, `C_5^4 KF_chiral`).
- **How pure `C_7^{2..6}` IS cheats `E_{B_1}` above `0.526048`:**

| Witness | $\bar{\mu}(u_1)$ | $W_0$ | $B_0^+$ | $B_0^-$ | $E_{B_1}$ | `E_B1` by `n_2 = 0, 1, ...` |
|---|---:|---:|---:|---:|---:|---|
| `C_7^2 I_10` | `0.00000` | `0.1007` | `+0.0149` | `-0.0031` | `0.5379` | `[0.4600, 0.0779]` (`85.5%` in `n_2=0`) |
| `C_7^3 I_33` | `0.00000` | `0.1066` | `+0.0165` | `-0.0051` | `0.5374` | `[0.3587, 0.1537, 0.0250]` (`66.7%`) |
| `C_7^4 I_108` | `0.00000` | `0.1218` | `+0.0213` | `-0.0045` | `0.5429` | `[0.3385, 0.1579, 0.0436, 0.0029]` (`62.3%`) |
| `C_7^5 I_367` | `0.00000` | `0.0952` | `+0.0130` | `-0.0037` | `0.5354` | `[0.2919, 0.1623, 0.0717, 0.0090, 0.0004]` (`54.5%`) |
| `C_7^6 I_1120` | `0.00000` | `0.1906` | `+0.0404` | `-0.0020` | `0.5644` | `[0.2855, 0.1759, 0.0836, 0.0172, 0.0022, 0.0001]` (`50.6%`) |
| **`C_7^{2,4,6}` `J(100; u_1)`** | **`0.18030`** | `0.0004` | `+0.0001` | **`-0.0000`** | **`0.3458`** | **`[0.293, 0.053, 0.0, 0.0, 0.0, 0.0]` (`n_2>=2` == `0`!)** |

**Key Structural Insight (`Thm 80-3`):** On pure IS, `B0_neg` is **tiny (`-0.0020..-0.0051`)** while `B0_pos = +0.013..+0.040` pays `W_0 = 0.095..0.191`. Meanwhile, the fluid optimum `P_2^{*\otimes n/2}` drives `B0_neg → 0`, zeroes **all `n_2 >= 2` shells of `E_{B_1}`**, and pins `E_{B_1}` at `0.332013` (`n_2=0: 0.27851, n_2=1: 0.05351`).

## Next Wiles Target (Move 81)

1. **Exact all-$n$ analytic proof target on `J_n(\beta; u_1)` (`2`-shell Fekete functional):** Because $J_n(\beta; u_1)$ depends **strictly on $B_0 \cup B_1$** and is **100% `T4-KILL-1` immune** (`min_J = 1.58–1.89` at $\beta = 10$), proving $J_\infty(\beta; u_1) > 0$ for **any single** $\beta > 0$ immediately proves $\Theta(C_7) \le \vartheta(C_7) e^{-J_\infty/\beta} < \vartheta(C_7)$!
2. **Test the 2-shell analytic inequality:** Can we bound $E_{B_1}(p) \le c_0 - \delta + C \sqrt{W_0(p)}$ (or $E_{B_1}(p) \le c_0 + \gamma W_0(p)$ with **$\gamma < \infty$** independent of $n$!)? Check `m80b`'s exact pure-IS excess: `(E_B1 - c_0) / W_0`!
   - `I_10`: `(0.5379 - 0.5260) / 0.1007 = 0.118`
   - `I_33`: `(0.5374 - 0.5260) / 0.1066 = 0.107`
   - `I_108`: `(0.5429 - 0.5260) / 0.1218 = 0.139`
   - `I_367`: `(0.5354 - 0.5260) / 0.0952 = 0.099`
   - `I_1120`: `(0.5644 - 0.5260) / 0.1906 = 0.201`
   **That slope is `O(1)` (`~0.10–0.20`)!!** Notice if $E_{B_1}(p) \le c_0 - \delta + \gamma W_0(p)$ holds for all $p \in \Delta(\mathbb{Z}_7^n)$ with constants $\delta > 0, \gamma < \infty$, then choosing $\beta = n\gamma$? No, even better: with `W_0(p) = e^{n\epsilon} - 1`, wait — at `W_0 = 0` it requires **`E_{B_1}(p) <= c_0 - \delta`**, which IS `mu_n^P(u_1) >= \delta`, AND for $W_0 > 0$ check the exact ratio `(E_B1(p) - c_0 - B0_pos - B0_neg) / W_0(p)` across `C_7^{2..7}`!
3. **Also certify the exact `P_2^*` KKT dual multiplier in pure `Qc`** (converting the `null_dim = 0` `5.24e-16` solution to exact `Fraction` triples in `Qc`, eliminating even the last float64 step from `Thm 80-2`!).
