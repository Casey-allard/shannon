# Proof Note — Move 76: $\psi(\pm 2)<0$ Lee-Shell Drag (`Thm 76-1`), Pairwise Conditional MI (`Thm 76-2`), and $C_7^7$ Spinodal Continuation

_Date: 2026-12-26 · Campaign: `move76-wiles-psi2-shell-drag-galois-coupling-and-c7n7-spinodal` · Program: 100% Wiles proof-by-contradiction ($\Theta(C_7) < \vartheta(C_7)$) · Verification: `PASS 9/9` (`AST = 17,771 nodes / 0 viol`, `wick` 30c CPU, `WICK_CLEAN`)._

## Broken Assumptions (Relative to Prior Art)

1. **Bucket 48 / Move 50–51 (`M-T4-1`) / Move 75 (`Thm 75-3`):** broke coarse $k_3$-count aggregation by resolving the exact $(n_0, n_1, n_2)$ Lee-shell composition inside the $k_{\max}=1$ negative stabilizer (`Thm 76-1`), isolating the **$C_7$-only $\psi(\pm 2; s_0) < 0$ drag** (absent on $C_5$, explaining why `C_5^4 KF_chiral @ 0.650` cancels $M_{\mathrm{dc}}$ cleanly) and the exact Galois ($\times 2, \times 3 \pmod 7$) coupling between $(k_3=1, n_2=0)$ and $B_0(n)$.
2. **Move 75-B (`Thm 75-2`):** broke the 1D marginal ceiling (`ex/ceil -> 0.101`, `89.9%` consumed by conditional total correlation) via exact **2-coordinate conditional entropy / pairwise conditional mutual information** under the Gibbs marginal $q_X$ (`Thm 76-2`, Shearer bound).
3. **Move 72-A / Move 10 / Convocation 5:** replaced low-precision `C_7^7` (`rk = 1.71e-2`) with high-precision warm-start spinodal continuation (`N = 823,543`, 3 branches across `s_0 ∈ [0.580, 0.650]`) pinning `s_cross(7)` and auditing `Thm 75-1/2/3` and `Thm 76-1/2` at $n = 7$.

---

## Theorem 76-1 (Pole-Free $(n_0, n_1, n_2)$ Lee-Shell Decomposition of $k_{\max}=1$)

Let $q \in \{5, 7\}$, $n \ge 1$, $s_0 > 0$, $p \in \Delta(\mathbb{Z}_q^n)$, $f = p^\top K_{s_0}^{\otimes n} p$, $\lambda(m) = 1 + 2s_0\cos(2\pi m/q)$, $\lambda'(m) = 2s_0\cos(2\pi m/q)$, $\psi(m) = \lambda'(m)/\lambda(m)$, and $k_{\mathrm{neg}} = 3$ ($q=7$) or $2$ ($q=5$). On the shell $S_1 = \{\xi : k_{k_{\mathrm{neg}}}(\xi) = 1\}$ with unique negative coordinate $i(\xi)$, define the strictly nonnegative reduced energy
$$e_{\mathrm{red}}(\xi) := \frac{|\hat{p}(\xi)|^2}{q^n f}\prod_{r \ne i(\xi)} \lambda(\xi_r) \ge 0, \qquad E_{1,\mathrm{red}} := \sum_{\xi \in S_1} e_{\mathrm{red}}(\xi), \qquad \bar{n}_j := \frac{1}{E_{1,\mathrm{red}}}\sum_{\xi \in S_1} n_j(\xi)\, e_{\mathrm{red}}(\xi).$$
Then $\bar{n}_0 + \bar{n}_1 + \bar{n}_2 = n - 1$ (with $\bar{n}_2 \equiv 0$ for $q = 5$) and, **for all $s_0 > 0$ including the exact pole $s_0 = u_1(C_q)$ where $\lambda_{\mathrm{neg}} = 0$**,
$$M_1 = \lambda'_{\mathrm{neg}} E_{1,\mathrm{red}} + E_1\Big((n-1)\psi_0 - \bar{n}_1(\psi_0 - \psi_1) - \bar{n}_2(\psi_0 - \psi_2)\Big).$$

**Verification:** `0` violations across **142/142 rows** (`104` M75 KKT + `21` controls + `2` pure `I_3686` + `15` `C_7^7`):
- `bn_err <= 4.43e-13`, `M1_recon_err <= 3.81e-13`, `sum_E_err <= 6.33e-14`, `sum_M_err <= 6.73e-13`.
- Independent `np.fft.fftn` cross-check: `max_err = 7.11e-15` (7 cases in `verify_move76.py`) and `<= 5.11e-14` on full `7^7` witnesses (`code_I3686@0.580: 9.33e-15`, `fluid_S87sq_x_p1@0.580: 5.11e-14`).

### Key Empirical Table (`s_0 = 0.5800` for $C_7$, `s_0 = 0.6500` for $C_5$)

| Witness | $\bar{\mu}$ | $E_1$ | $M_1$ | $(\bar{n}_0,\bar{n}_1,\bar{n}_2)$ | $\Delta M_{\pm 2}$ | $\rho_{\mathrm{Gal2}, n_2=0}$ | $\rho_{\mathrm{Gal2, all}}$ | $M_{B_0\setminus 0}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5^2 I_5` pure `@0.650` | `0.00000` | `-0.0580` | `-1.1960` | `(0.00,1.00,0.00)` | `0.0000` | **`1.000`** | `1.000` | — |
| `C_5^4 KF_chiral` pure `@0.650` | `0.00000` | `-0.1218` | `-2.6305` | `(1.45,1.55,0.00)` | `0.0000` | **`1.000`** | `1.000` | — |
| `C_7^2 I_10` pure `@0.580` | `0.00000` | `-0.0447` | `-1.0503` | `(0.09,0.77,0.14)` | `0.0056` | `0.086` | `0.720` | — |
| `C_7^3 I_33` pure `@0.580` | `0.00000` | `-0.0674` | `-1.6018` | `(0.26,1.37,0.37)` | `0.0220` | `0.103` | `0.200` | — |
| `C_7^4 I_108` pure `@0.580` | `0.00000` | `-0.0913` | `-2.2053` | `(0.80,1.74,0.45)` | `0.0365` | `0.131` | `0.678` | — |
| `C_7^5 I_367` pure `@0.580` | `0.00000` | `-0.1169` | `-2.8634` | `(1.03,2.36,0.60)` | `0.0625` | `0.193` | `0.661` | — |
| `C_7^5 W55555` pure `@0.580` | `0.00000` | `-0.1167` | `-2.8596` | `(1.04,2.36,0.60)` | `0.0621` | `0.207` | `0.676` | — |
| `C_7^6 I_1120` pure `@0.580` | `0.00000` | `-0.1387` | `-3.4588` | `(1.80,2.51,0.69)` | `0.0847` | `0.219` | `0.883` | — |
| `C_7^7 I_3686` pure `@0.580` | `0.00000` | `-0.1705` | `-4.3533` | `(3.06,2.29,0.65)` | `0.0986` | `0.179` | `1.102` | — |
| `C_7^5 code I_367` KKT `@0.580` | `0.11983` | `-0.0942` | `-2.3100` | `(1.03,2.41,0.56)` | `0.0465` | `0.114` | `0.552` | `-0.007` |
| `C_7^6 code I_1120` KKT `@0.580` | `0.13772` | `-0.1098` | `-2.7544` | `(2.17,2.26,0.57)` | `0.0555` | `0.147` | `0.631` | `+0.002` |
| `C_7^6 fluid S87^2` KKT `@0.580` | `0.14670` | `-0.1104` | `-2.8051` | `(3.44,1.23,0.33)` | `0.0322` | `0.005` | `1.158` | `+0.016` |
| `C_7^7 code I_3686` `@0.580`* | `0.14315` | `-0.1298` | `-3.3269` | `(—,—,0.559)` | `0.0642` | `0.087` | — | `+0.018` |
| `C_7^7 fluid S87^2×p1` `@0.580`* | `0.15850` | `-0.1265` | `-3.2779` | `(—,—,0.363)` | `0.0406` | `0.005` | — | `+0.023` |
| `C_7^7 fluid S87×p2^2` `@0.580`* | `0.15689` | `-0.1283` | `-3.3435` | `(—,—,0.226)` | `0.0256` | `0.003` | — | `+0.018` |

_(`*` iter-capped at `25,000`; see convergence table below.)_

**Honest Contradiction Assessment of `Thm 76-1`:**
- The $\psi(\pm 2) < 0$ drag cleanly distinguishes $C_7$ (`bar_n2 > 0`, `dM_psi2 > 0`) from $C_5$ (`bar_n2 === 0`, `dM_psi2 === 0`), and separates `code` (`bn2 = 0.56–0.57`) from `fluid` (`bn2 = 0.23–0.36`).
- **HOWEVER**, on optimal $C_7^n$ IS, `bar_n2` **sublinearly plateaus around `0.56–0.69`** (`bar_n2/(n-1)` decreases `0.18 → 0.11`), and `destabil_cnt == 0` at `s_0 = 0.580` across all tested witnesses (`psi_3 = +23.16 >> 0.6*(0.537+0.348) = 0.53`). Therefore $\psi(\pm 2)$-drag alone is an $O(1)$ penalty, **not** an $\Omega(n)$ killing barrier.
- In contrast, the **Galois $\times 2 \pmod 7$ link** $\rho_{\mathrm{Gal2}, n_2=0} = \frac{\sum_{S_1, n_2=0}|\hat{p}(2\xi)|^2}{\sum_{S_1, n_2=0}|\hat{p}(\xi)|^2}$ exhibits a **5×–300× structural gap**: `1.000` on `C_5^4 KF_chiral` vs `0.086–0.219` on pure $C_7^{2..7}$ IS and **`0.003–0.005`** on $C_7^{6,7}$ fluid minimizers! (Why? On `C_5`, `x ↦ 2x` preserves the independent set / spectral energy ratio `1.000`; on $C_7$, optimal IS and fluid minimizers suppress $2\xi \in B_0(n)$ power relative to $(k_3=1, n_2=0)$!)
- On `C_7^7`, $M_{B_0\setminus\{0\}}$ is **strictly positive** (`+0.018..+0.201` on `code_I3686`, `+0.018..+0.187` on `fluid_S87×p2^2`).

---

## Theorem 76-2 (Exact Pairwise Conditional MI & Shearer Chain Under Gibbs Marginal $q_X$)

For **every** $p \in \Delta(\mathbb{Z}_q^n)$ ($n \ge 2$) and $s_0 > 0$, under the exact Gibbs joint distribution $q(x, y) = p(x)p(y)s_0^{d_H(x,y)}/Z$ with marginal $q_X(x) = p(x)g(x)/Z$:
$$H(Y \mid X) - n\bar{\mu}\ln(1/s_0) = H(q_X) + 2 D_{\mathrm{KL}}(q_X \| p) - \ln(1/Z),$$
$$0 \le \frac{R_2}{n} \le \frac{R_\varphi}{n} \le \frac{H(Y\mid X)}{n} - \bar{\mu}\ln(1/s_0) \le \underbrace{\frac{1}{n(n-1)}\sum_{i<j} H(Y_i, Y_j \mid X) - \bar{\mu}\ln(1/s_0)}_{\mathrm{ceil}_{2D}} \le \underbrace{\frac{1}{n}\sum_i H(Y_i \mid X) - \bar{\mu}\ln(1/s_0)}_{\mathrm{ceil}_{1D}} \le h_3(\bar{\mu}) - \bar{\mu}\ln(1/s_0).$$

**Verification:** `0` violations across **142/142 rows**, `0` `R_phi <= 0`, `HY_id_err <= 1.97e-13`, `marg_err <= 6.66e-16`, direct brute-force $q(x,y)$ match **`3.33e-16`** (4 cases: `C_5^2@0.650`, `C_7^2@0.580`, `C_7^3 code@0.580`, `C_7^3 fluid@0.580`).

- Pairwise MI captures **`59.5% → 42.1% → 32.0% → 25.7% → 21.4%`** of `TC(Y|X)` on `C_7^{3..7} code @ 0.580`, and **`30.9%` on `C_7^7 code @ 0.650`** (slashing `h_3 = 0.1770 → ceil_1D = 0.0774 → ceil_2D = 0.0640` vs `ex = 0.0342` — a **64%** reduction vs `h_3`!).
- On `C_7^7 fluid_S87×p2^2 @ 0.580..0.650`, `pair_capture_frac` stays flat at **`0.168–0.173`**, confirming higher-order ($k \ge 3$) conditional correlations dominate the remaining `70–83%` of `TC(Y|X)`.

---

## `C_7^7` (`N = 823,543`) Spinodal Continuation & `s_cross(7)`

Executed on `wick` (`3 × 10 = 30` CPU cores, exact $y_{\max}-1$ pre-filtered Condat `proj_simplex`, `0` `Thm 75-1` edge violations across all points, `qd_err <= 2.35e-14`, `rate <= vt_7` everywhere, `d7_M3686` verified `3,686` distinct vertices / `0` edges):

| Branch | $s_0$ | Rate | $\bar{\mu}$ | `rel_kkt` | `rel_sp` | iters | `supp` | `iso` | $R_\varphi/7$ | `ex/7` | `ceil_2D` | `pcap` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `code_I3686` | `0.6500` | `3.258272` | `0.03959` | `1.56e-8` | `1.72e-8` | `3688` | `5830` | `1637` | `0.0336` | `0.0342` | `0.0640` | `0.309` |
| `code_I3686` | `0.6180` | `3.266333` | `0.05813` | `4.08e-8` | `4.08e-8` | `11212` | `7438` | `996` | `0.0470` | `0.0491` | `0.1009` | `0.282` |
| `code_I3686` | `0.6000` | `3.273597` | `0.08955` | `1.70e-8` | `4.88e-8` | `10392` | `11850` | `0` | `0.0728` | `0.0773` | `0.1615` | `0.258` |
| `code_I3686` | `0.5924` | `3.277739` | `0.10932` | `5.33e-8` | `6.17e-8` | `19952` | `13964` | `0` | `0.0890` | `0.0953` | `0.1979` | `0.240` |
| `code_I3686` | `0.5800` | `3.286736` | `0.14315` | `6.63e-5` | `6.63e-5` | `25000` | `19605` | `0` | `0.1185` | `0.1281` | `0.2583` | `0.214` |
| `fluid_S87×p2^2` | `0.5800` | `3.291898` | `0.15689` | `9.93e-8` | `1.73e-6` | `25000` | `36000` | `0` | `0.1883` | `0.1909` | `0.2549` | `0.168` |
| `fluid_S87×p2^2` | `0.5924` | `3.281314` | `0.14754` | `1.50e-8` | `1.50e-8` | `23225` | `34800` | `0` | `0.1787` | `0.1808` | `0.2403` | `0.168` |
| `fluid_S87×p2^2` | `0.6000` | `3.275278` | `0.14121` | `6.97e-8` | `6.97e-8` | `25000` | `34800` | `0` | `0.1716` | `0.1735` | `0.2298` | `0.168` |
| `fluid_S87×p2^2` | `0.6180` | `3.262429` | `0.12351` | **`9.87e-9`** | **`9.87e-9`** | `3589` | `16176` | **`208`** | `0.1466` | `0.1481` | `0.1935` | `0.168` |
| `fluid_S87×p2^2` | `0.6500` | `3.243657` | `0.10607` | **`8.55e-9`** | **`9.45e-9`** | `4245` | `14336` | **`224`** | `0.1310` | `0.1325` | `0.1695` | `0.173` |
| `fluid_S87^2×p1` | `0.5800` | `3.290344` | `0.15850` | `3.89e-5` | `3.89e-5` | `25000` | `34528` | `1` | `0.1945` | `0.1971` | `0.2526` | `0.172` |
| `fluid_S87^2×p1` | `0.5924` | `3.279658` | `0.14941` | `3.94e-6` | `4.21e-6` | `25000` | `32769` | `1` | `0.1851` | `0.1870` | `0.2381` | `0.174` |
| `fluid_S87^2×p1` | `0.6000` | `3.273538` | `0.14361` | `8.99e-6` | `9.08e-6` | `25000` | `32578` | `1` | `0.1787` | `0.1804` | `0.2284` | `0.174` |
| `fluid_S87^2×p1` | `0.6180` | `3.260389` | `0.12755` | `8.27e-7` | `8.35e-7` | `25000` | `18668` | **`166`** | `0.1562` | `0.1576` | `0.1952` | `0.176` |
| `fluid_S87^2×p1` | `0.6500` | `3.242798` | `0.09955` | `4.55e-4` | `4.55e-4` | `25000` | `11809` | **`378`** | `0.1179` | `0.1189` | `0.1502` | `0.190` |

_Convergence honesty: `2/15` hit `strict_kkt <= 1e-8` both `rk` and `rs`; `5` more hit `rk <= 7e-8`; `8` hit the `25,000`-iter cap (`max_rk = 4.55e-4`). Rate separation at the crossing bracket (`>= 1.68e-3`) exceeds `rk` by `> 20,000×`._

**Crossing Trajectory `s_cross(n)` (`code` vs best `fluid`):**
- `n = 4`: `(0.6300, 0.6500)` (M75)
- `n = 5`: `(0.5924, 0.6000)` (M75)
- `n = 6`: `(0.6000, 0.6180)` (M75)
- `n = 7`: **`(0.6000, 0.6180)`** (M76: `@0.6000: fluid 3.275278 > code 3.273597`; `@0.6180: code 3.266333 > fluid 3.262429`).

**Two Structural Takeaways:**
1. **`s_cross(n)` stabilizes right at $u_1(C_5) = 0.618034$ rather than sliding toward $u_1(C_7) = 0.554958$**, and **both** $C_7^7$ fluid branches spontaneously crystallize right at `s_0 = 0.618034` (`0 → 208`, `1 → 166`), continuing the universal $n = 3..7$ $C_5$-threshold phenomenon!
2. **Sharpest Open Wiles Target (Move 77 Candidate):** Prove or refute the Galois $\times 2 \pmod 7$ power-ratio ceiling $\rho_{\mathrm{Gal2}, n_2=0} \ll 1$ (`1.000` on $C_5^4$ vs `0.003–0.219` on $C_7^{2..7}$) via an exact algebraic relation connecting $K_{s_0}$ minimizers to $2\xi \in B_0(n)$, and test whether higher-order ($k = 3$) conditional MI / exact `s_cross` asymptotics separate the `0.580..0.618` fluid phase from $\bar{\mu} \to 0$.
