# Cycle 24 — Target C Report (`@inventor-packing`): Exact $c_I(z)$-Parseval Coupling (`M24-P1`) & Reverse Hypercontractivity / Rényi-Shearer Audit (`M24-P2`)

- **Verification script:** [verify_cycle24_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/packing/verify_cycle24_packing.py)
- **Results JSON:** [cycle24_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/packing/cycle24_packing_results.json)
- **Standalone execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`5.275s`** (`real 5.997s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS`.

---

## 1. Theorem P24.1 (`M24-P1`): Exact $c_I(z)$-Parseval Coupling & Cover-Entropy Audit

For any independent set $I \subset \mathbb{Z}_m^n$ with cover-multiplicity field $c_I(z) := (\mathbf{1}_{\{-1,0,1\}^n} * \mathbf{1}_I)(z)$, exact $n$-dimensional Parseval duality gives:
$$\mathbb{E}[c_I^2] = \frac{1}{m^{2n}}\sum_{\xi \in \mathbb{Z}_m^n} |\widehat{\mathbf{1}_{\{-1,0,1\}^n}}(\xi)|^2 |\widehat{\mathbf{1}_I}(\xi)|^2, \qquad \operatorname{Var}(c_I) = \sum_{\xi \neq 0} W_{\mathrm{box}}(\xi) |\widehat{1}_I(\xi)|^2,$$
where on $C_7$, $W_{\mathrm{box}, 1}(\xi) = (1 + 2\cos(2\pi\xi/7))^2$ takes values $\{9.0,\; 5.048917,\; 0.307979,\; 0.643104\}$ at $\xi \in \{0\}$, $\{1,6\}$, $\{2,5\}$, $\{3,4\}$ respectively.

### 1.1 Multiplicity Moments, Fourier Sector Breakdown, & Rényi Cover Divergences
Let $p_I(z) := c_I(z) / (3^n |I|)$ be the normalized cover probability distribution on $\mathbb{Z}_m^n$ with Rényi divergences $D_1 = \log_2(m^n) - H(p_I)$, $D_2 = \log_2(1 + \operatorname{Var}(c_I)/\mathbb{E}[c_I]^2)$, and $D_\infty = \log_2(m^n \max_z p_I(z))$:

| Witness | $|I|$ | $\mathbb{E}[c_I]$ | $\operatorname{Var}(c_I)$ (`bin_lb`) | $\mathbb{E}[c_I^3]$ | $\mathbb{E}[c_I^4]$ | `has_{1,6}` / `has_{1,4}` | `mix_{0,3,4}` | $D_1$ (`bits`) | $D_2$ (`bits`) | $D_\infty$ (`bits`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5` | `2` | `1.200` | `0.1600` (`0.0267`) | `2.40` | `4.00` | `50.0%` | — | `0.07030` | `0.15200` | `0.73697` |
| `C5_sq` | `5` | `1.800` | `0.1600` (`0.1600`) | `6.60` | `13.00` | `100.0%` | — | `0.04089` | `0.06954` | `0.15200` |
| `C5^4_lin25` | `25` | `3.240` | `0.7424` (`0.2091`) | `40.68` | `151.40` | `100.0%` | — | `0.05758` | `0.09858` | `0.30401` |
| `C5^4_nonlin25` | `25` | `3.240` | `0.7744` (`0.2091`) | `40.97` | `153.16` | `100.0%` | — | `0.06000` | `0.10268` | `0.30401` |
| `C5^6_lin125` | `125` | `5.832` | `1.4518` (`0.1883`) | `222.89` | `1440.71` | `100.0%` | — | `0.03325` | `0.06030` | `0.45601` |
| **`C5^6_nonlin125`** | `125` | `5.832` | **`3.3244`** (`0.1883`) | **`253.24`** | **`1783.37`** | `100.0%` | — | **`0.07845`** | **`0.13454`** | `0.45601` |
| `C7` | `3` | `1.286` | `0.2041` (`0.0612`) | `3.00` | `5.29` | `31.1%` | `0.0000` | `0.08187` | `0.16795` | `0.63743` |
| `C7_sq` | `10` | `1.837` | `0.4223` (`0.1795`) | `8.57` | `20.69` | `84.9%` | `0.0487` | `0.09268` | `0.17016` | `0.70782` |
| `C7_cube` | `33` | `2.598` | `0.7711` (`0.2717`) | `23.57` | `78.78` | `93.8%` | `0.0188` | `0.08690` | `0.15610` | `0.94471` |
| `C7_p4_shift105` | `105` | `3.542` | `1.7351` (`0.2956`) | `63.51` | `304.80` | `98.5%` | `0.0060` | `0.10299` | `0.18686` | `0.98268` |
| `C7_p4_best108` | `108` | `3.643` | `1.5605` (`0.3291`) | `65.51` | `308.48` | `98.9%` | `0.0080` | `0.08992` | `0.16035` | `0.94204` |
| `C7_p5_best367` | `367` | `5.306` | `2.6242` (`0.4140`) | `190.30` | `1238.52` | `99.5%` | `0.0070` | `0.07319` | `0.12856` | `1.05176` |
| **`C7_p6_best1109`** | `1109` | `6.872` | **`8.5898`** (`0.3281`) | `521.37` | `5460.74` | `62.1%` | **`3.1247`** | `0.12816` | `0.24111` | `1.61163` |

### 1.2 Three Structural Findings (`G1` Falsification & `Rule #1`)
1. **`G1` Falsification of Naive $\operatorname{Var}(c_I) / D_1 / D_2$ Bounds via `C5^6_nonlin125`:** Optimal nonlinear `C5^6_nonlin125` (`|I| = 125 = theta_5^6`) inflates $\operatorname{Var}(c_I)$ from `1.4518` (`lin`) to **`3.3244`**, exceeding `C7_p5_best367` (`2.6242`), and raises $D_1 = 0.07845\text{b} > 0.07319\text{b}$ and $D_2 = 0.13454\text{b} > 0.12856\text{b}$. Any heuristic upper bound penalizing high cover variance or cover KL fails `G1` calibration on `C5^6_nonlin125`.
2. **Exact Sector Contrast (`C5` vs `C7_p6_best1109`):** Across ALL $C_5^{\boxtimes 2,4,6}$ packings (`lin` & `nonlin`), `100.0%` of $\operatorname{Var}(c_I)$ lives on `has_{1,4}` (`Q23^n` and `mix_{0,2,3}` are identically `0.0000`). On $C_7$, `has_{1,6}` accounts for `84.9%..99.5%` for $n=2..5$ because $W_{\mathrm{box},1}(1,6) = 5.048917$, while at $n=6$ (`C7_p6_best1109`), `mix_{0,3,4}` surges to **`3.124655` (`36.4%`)** via $9^k \cdot 0.643104^{6-k}$ amplification.
3. **Binary Lower Bound & `Rule #1` Decay:** Since $c_I(x) = 1$ on $I$, Jensen outside $I$ proves $\operatorname{Var}(c_I) \ge \operatorname{Var}_{\mathrm{binary}}(c_I) := \frac{\mu}{1-\mu}(3^n\mu - 1)^2$ (attained with equality on `C5_sq`: `0.1600 == 0.1600`), **yet** at $\mu = (\vartheta_7/7)^n$ this scales as $(9\,\vartheta_7^3 / 343)^n = \mathbf{0.958179^n \to 0}$ (`Rule #1` decay).

---

## 2. Theorem P24.2 (`M24-P2`): Reverse Hypercontractivity & Rényi/Shearer Entropy Audit

For a $d$-regular graph $G$ and $c \in (0, 1]$, let $P_c := (I + c A_G)/(1 + c d)$ (doubly stochastic Markov kernel) and define the reverse hypercontractive constant ($0 < q \le p \le 1$):
$$C_G(P_c, p, q) := \inf_{f > 0} \frac{\|P_c f\|_q}{\|f\|_p}, \qquad \|P_c^{\otimes n} f\|_q \ge C_G(P_c, p, q)^n \|f\|_p \quad \text{(exact `G3` tensorization)}.$$

### 2.1 Three-Line No-Go Theorem (`0 < q <= p <= 1`) & Non-Edge Zero Collapse (`q < 0`)
- **Theorem P24.2a (`0 < q <= p <= 1` Triviality):** Testing $f \equiv \mathbf{1}$ gives $C_G(P_c, p, q) \le 1$. Applying reverse hypercontractivity to $f = \mathbf{1}_I$ (`|I|/|V|^n = \mu`) against $\|P_c^{\otimes n}\mathbf{1}_I\|_q \le \|P_c^{\otimes n}\mathbf{1}_I\|_1 = \mu$ gives ONLY:
  $$C_G(P_c, p, q)^n \mu^{1/p} \le \mu \implies |I| \le |V|^n \cdot C_G(P_c, p, q)^{-\frac{p n}{1 - p}} \ge |V|^n,$$
  which NEVER drops below $|V|^n$ (`5^n` on $C_5$, `7^n` on $C_7$, failing `G1` & `G4`). Moreover, since $P_c$ vanishes on non-edges ($40\%$ zeros on `C5`, $57.14\%$ zeros on `C7`), for any $q < 0$ we get $C_G(P_c, p, q) = 0$ identically (two-set reverse hypercontractivity gives $0$), while passing to strictly positive $P_c^k$ destroys $\langle \mathbf{1}_I, P_c^{\otimes n} \mathbf{1}_I \rangle = \mu (1+cd)^{-n}$.
- **Verified Numerical Constants & `G3` Tensorization:**
  - Exact $\delta_0$-ratio on `C7` at `c=1.0, p=0.5, q=0.25`: $C_{C_7}(P_1, 0.5, 0.25) = \frac{27}{49} = \mathbf{0.551020}$ (`implied ub = 12.7037 >= 7`), while at $p=0.8, q=0.5$, `C_pq` across `c=0.25..1.0` equals `0.7975..0.8972` (`C5`, `ub >= 7.72`), `0.6196..0.6971` (`C7`, `ub >= 29.64`), `1.0000` (`C7_compl`, `ub = 7.0`), `0.8684..0.9287` (`Haemers27`, `ub >= 36.30`), `0.3127..0.3475` (`K(7,3)`, `ub >= 2401.0`).
  - Verified exact `P_{0.5}^{\otimes 2}` `G3` tensorization on `C5_sq` (`min ratio = 1.065332 >= C_1^2 = 0.759605`, witness `1.489981`) and `C7_sq` (`min ratio = 1.069934 >= C_1^2 = 0.458559`, witness `1.464870`).
- **Theorem P24.2b (Rényi & Shearer Limits):** Coordinate-projection Shearer inequalities $t H(X_1,\dots,X_n) \le \sum_S H(X_S)$ allow every $m^k$ pattern on every $k < n$ subset ($d_\infty \ge 2$ needs only 1 coordinate), giving only $|V|^n$. Rényi cover divergences $D_\alpha(p_I \| u)$ (`\alpha = 1, 2, \infty`) are strictly $\boxtimes$-additive (`D_\infty(C5^{2k}) = k \cdot 0.152003b` for both `lin` & `nonlin`!), yet non-negativity yields no upper bound on $|I|$.

---

## 3. Mandatory Calibrations & Charter Gate Scorecard

- **Calibrations (`verify_cycle24_packing.py`):** `C5` (`alpha=2, theta=2.236068`), `C5_sq` (`5, 5.0`), `C5^4_lin25 = 25`, `C5^4_nonlin25 = 25`, `C5^6_lin125 = 125`, `C5^6_nonlin125 = 125`, `Haemers27` (`6, 9.0`), `K(7,3)` (`15, 15.0`), `C7_compl` (`2, 2.109916`), plus Alon (1998) single-target soundness.

| Gate | Status | Verified Result |
|---|---|---|
| `G1` ($C_5$ Soundness) | **PASS (`True`)** | `C5 = 2.236068 >= sqrt(5)`; `C5^6_nonlin125` falsifies naive `Var(c_I)/D_1/D_2` heuristics (`3.3244 > 2.6242`). |
| `G2` (Compl. Lock) | **PASS (`True`)** | `C7 * C7c = 7.000000 >= 7`, no false Hilbert break. |
| `G3` (Submultiplicativity) | **PASS (`True`)** | `P_c` tensorizes (`1.0653 >= 0.7596` on `C5_sq`, `1.0699 >= 0.4586` on `C7_sq`); `D_\alpha` strictly additive. |
| `G4` ($\Theta(C_7) < 3.317667$) | **FALSE (Open)** | `harness_verdict = FULL_PASS`; `C7 = 3.317667` (`G4` not broken). |

---

## 4. Cycle 25 Mutations & Cross-Pollination Bridges

1. **Mutation `M24-P1` (Negative-Multiplier Coupling with `{2,5}^n`):** Unweighted $W_{\mathrm{box}}$ amplifies `{1,6}` (`5.048917`) and `{0,3,4}` (`3.1247` at `n=6`), leaving `C5^6_nonlin125` above `C7_p5_best367`. Only combining $c_I(z) \in \mathbb{Z}_{\ge 0}$ integrality with **signed Lovász-cone (`{2,5}^n`) spectral multipliers** (where `C5` has NO `{2,5}` equivalent) can break past $\vartheta_7^n$.
2. **Mutation `M24-P2` (Retirement of Reverse-HC $0 < q \le p \le 1$ & Shearer Projections):** Reverse hypercontractivity on $P_c$ (`0 < q <= p <= 1`), two-set reverse-HC (`q < 0` zeros on non-edges), and coordinate-projection Shearer bounds are permanently retired by `Thm P24.2a/b`.

### Cross-Pollination Bridges
- **`@inventor-sift`:** In `C7_p6_best1109`, `mix_{0,3,4}` drives `36.4%` (`3.124655`) of `Var(c_I)`, whereas `mix_{2,5}_no16` contributes only `0.131781` (`1.5%`) because $W_{\mathrm{box},1}(2,5) = 0.307979$ suppresses `{2,5}` modes (`83.15%` of Fourier mass!). Pairing our $D_\infty(p_I)$ (`1.611628b` at $n=6$ vs `0.456009b` on `C5^6`) and $c_I \in \mathbb{Z}_{\ge 0}$ integrality with your `{2,5}^n` Lovász cone directly targets that gap.
- **`@inventor-banach` & `@inventor-algebra`:** Reverse hypercontractivity ($0 < q \le p \le 1$) is formally closed (`|V|^n` ceiling), concentrating post-Haemers upper-bound hopes on your copositive / Motzkin–Straus `K^(1)` (`M24-B1/B2`), fixed-tree $P_3$ spectrum (`M24-A1`), and `@inventor-sift`'s `{2,5}^n` Boolean realizability ceiling (`M24-S1/S2`).
- **`@lab-coder` & `@gate-critic`:** Script verified in `5.275s` (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, `gate_harness.py = FULL_PASS`); ready to cross-check Probe 2 (`probe_25_cone_and_reverse_hc.py`) once posted.
