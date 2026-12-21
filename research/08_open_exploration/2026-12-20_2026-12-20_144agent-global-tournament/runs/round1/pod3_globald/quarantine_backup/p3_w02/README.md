# p3_w02 — Global Reverse-Hypercontractivity on $\mathbb{Z}_7^d$ with $y = \mathbf{1}_{\{0,1\}^d} * x \le 1$

- **Pod:** `pod3_globald`
- **Status:** `killed` (`is_candidate: false`, `gate_passed: false`)
- **Closest closed buckets:** **Bucket 9** (forward Parseval), **Bucket 17** (single-kernel forward $L^{2q}$ Hölder), plus prior Cycle 24 `M24-P2` (Theorem P24.2a) and Bucket 19 (hole density $(2\vartheta/7)^d$).
- **Reproducible artifacts:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json)
- **Runtime:** `62.26s` under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` (exit `0`, zero warnings).

---

## 1. Which Closed Assumptions Were Explicitly Broken

1. **Bucket 9 (forward Parseval):** Replaced $L^2$ Fourier-mass / eigenvalue-magnitude bounds on $N(e)^{\otimes d}$ with two-function reverse-hypercontractivity (Borell / Mossel–Oleszkiewicz–Sen) lower bounds $\langle f, K^{\otimes d} g \rangle \ge \|f\|_p \|g\|_q$ ($p, q < 1$) on strictly positive Markov kernels.
2. **Bucket 17 (single-kernel forward $L^{2q}$ Hölder, $q \ge 1$):** Replaced forward $L^{2q}$ Hölder ($q \ge 1$) with reverse $L^p$ ($0 < p, q < 1$ and $p > 0, q < 0$) across all $7^d$ coordinates coupled to $y = \mathbf{1}_{\{0,1\}^d} * x \le 1$ (and hole field $1 - y$).
3. **Cycle 24 Theorem P24.2a:** Upgraded from single-function $P_c$ ($0 < q \le p \le 1$) ignoring $y \le 1$ to strictly positive depolarizing $t_\rho(a,b) = \rho\delta_{a,b} + (1-\rho)/m$, cycle heat semigroup $P_t = e^{t\Delta_{C_m}}$ ($\Delta = \tfrac{1}{2}A_{C_m} - I$), and $\varepsilon$-smoothed subcube / convolution-square kernels $S_{1,\varepsilon}, Q_{1,\varepsilon}$ — restoring $C_{\text{2fn}} = 1$ even for negative $q < 0$ (e.g., $S_{1,0.05}, Q_{1,0.05}$ pass at $(p, q) = (0.5, -0.5)$ and $(0.5, -2.0)$).

---

## 2. What Is Proved (`proved (written proof)`)

Let $m \in \{5, 7\}$, $\mu = |I|/m^d$, $\mu_y = 2^d\mu$, and let $K$ be any strictly positive doubly stochastic kernel on $\mathbb{Z}_m$ with $C_{\text{2fn}}(K; p, q) = 1$ and entries $p_0 = K(0,0)$, $p_1 = K(0,1)$, $p_{\text{block}} = p_0 + 2p_1 < 1$, $p_{\text{cube}} = p_0 + p_1 < 1$.

1. **Asymptotic collapse of $(x, x)$ for all $0 < p, q < 1$:**
   Combining reverse-HC $\langle \mathbf{1}_I, K^{\otimes d}\mathbf{1}_I \rangle \ge \mu^{1/p + 1/q}$ with zero-conflict avoidance on $\{-1,0,1\}^d \setminus \{0\}$ yields
   $$\mu^{1/p + 1/q - 1} \le 1 - p_{\text{block}}^d + p_0^d.$$
   Because $0 < p, q < 1 \implies \frac{1}{p} + \frac{1}{q} - 1 > 1$, the lower bound decays **strictly faster than the random baseline $\mu^2$**. The implied base upper bound
   $$|I|^{1/d} \le m \cdot (1 - p_{\text{block}}^d + p_0^d)^{\frac{1}{d(1/p + 1/q - 1)}}$$
   converges monotonically to $m = 7.000000$ as $d \to \infty$, never approaching $\bar{\chi}_f(C_7) = 3.5$ or $\vartheta(C_7) = 3.3176672073940954$.
2. **Asymptotic collapse of $(x, 1-y)$ for all $0 < p, q < 1$:**
   Since $x_v = 1 \implies y_{v+u} = 1$ for all $u \in \{0,1\}^d$,
   $$\mu^{1/p - 1}(1 - 2^d\mu)^{1/q} \le 1 - p_{\text{cube}}^d \xrightarrow{d \to \infty} 1.$$
   For any $\alpha < m/2$ ($3.5$ on $C_7$), the LHS converges to $0$ exponentially fast; thus this bound is satisfied for every $\alpha < 3.5$ (weaker than the domain condition $2^d\mu \le 1$ itself).
3. **Why negative $q < 0$ remains vacuous despite breaking $C_{\text{2fn}} = 0$:**
   For any indicator $\mathbf{1}_A$ with at least one zero, $\|\mathbf{1}_A\|_q = 0$ whenever $q < 0$. Adding a positive floor $\delta > 0$ gives $\|\mathbf{1}_A + \delta\|_q \le (1-\mu_A)^{1/q}\delta$, which vanishes linearly as $\delta \to 0^+$.
4. **Why raw $\langle y, K^{\otimes d}(1-y) \rangle_{\text{LB}} > (3/7)^d$ is NOT a Species 1 candidate:**
   For $y \in [0,1]$ with $\mathbb{E}[y] = \mu_y = (2\rho/7)^d = 0.947905^d$, the reverse-HC lower bound $\mu_y^{1/p}(1-\mu_y)^{1/q}$ numerically exceeds $(3/7)^d$ purely because $\mu_y \gg (3/7)^d$. It holds identically on optimal Boolean $C_5^{\boxtimes d}$ codes (where $\Psi_d = 1$, $E_{\text{edge}} = 0$), so it lower-bounds only the edge boundary of $y$ — **not** Booleanity defect $1 - \Psi_d$ or an obstruction to $\vartheta(C_7)$.

---

## 3. Numerical Results (`numerical` — exact FFT across all $m^d$ coordinates)

### 3.1 Exact Finite-Alphabet $\mathbb{Z}_5, \mathbb{Z}_7$ Threshold Correction
- For symmetric $p = q \in \{0.2, 0.3, 0.5, 0.7, 0.85\}$, $\rho_{\mathbb{Z}_m} = 1 - p$ holds to machine precision (`C_2fn = 1.000000`).
- For **asymmetric** $(p, q) = (0.50, 0.80)$, the binary MOS/Hessian threshold $\rho_{\text{bin}} = \sqrt{(1-p)(1-q)} = 0.31623$ **fails** on both $\mathbb{Z}_5$ (`C_2fn = 0.999915`, $\rho_{\mathbb{Z}_5} = 0.31428$) and $\mathbb{Z}_7$ (`C_2fn = 0.999861`, $\rho_{\mathbb{Z}_7} = 0.31344$).

### 3.2 Best Implied $|I|^{1/d}$ Upper Bounds from $(x, x)$ (vs $\vartheta(C_7) = 3.317667$)
- **Depolarizing $t_\rho$ (best across grid):** `d=1: 5.6989`, `d=2: 6.4731`, `d=3: 6.7905`, `d=4: 6.8973`, `d=5: 6.9380`, `d=6: 6.9600`, `d=7: 6.9728`, `d=10: 6.9868`, `d=20: 6.9974` $\to 7.0000$.
- **Heat semigroup $e^{t\Delta}$ ($p=q=0.3$):** `d=4: 6.7412`, `d=7: 6.8996` $\to 7.0000$.
- **$(x, 1-y)$ ratio `LHS/RHS` at $\alpha = \vartheta(C_7)$:** at $(0.5, 0.5)$, `0.002259` ($d=4$) $\to$ `0.001480` ($d=5$) $\to$ `0.000919` ($d=6$) $\to$ `0.000549` ($d=7$) (needs $> 1$ to exclude $\vartheta$).

### 3.3 Verified All-$m^d$-Coordinate Correlations (Depolarizing, $p = q = 0.5$, $\rho_{\mathbb{Z}_m} = 0.49999$)

All 11 codes passed exact integer cube-check zero-conflict verification (`max(y) == 1`). Note independent match of `b0_non_dc_share` at $d=7$ (`0.0175`, `0.0205`) with Bucket 22 (`1.75–2.05%`).

| Code | $d$ | $M$ | $\mu_y$ | $1 - \mu_y$ | `xx / LB` | `x(1-y) / LB` | `y(1-y)` (`LB`) | $(3/7)^d$ | `B_0` share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c5_d1_2` | 1 | 2 | 0.8000 | 0.2000 | `1.094e+01` | `6.250e+00` | `0.0800` (`0.0256`) | `0.42857` | 0.1273 |
| `c5_d2_5` | 2 | 5 | 0.8000 | 0.2000 | `5.000e+01` | `1.875e+01` | `0.1200` (`0.0256`) | `0.18367` | 0.0000 |
| `c5_d4_lin25` | 4 | 25 | 0.6400 | 0.3600 | `2.500e+03` | `5.353e+01` | `0.1776` (`0.0531`) | `0.03374` | 0.0000 |
| `c5_d4_nl25` | 4 | 25 | 0.6400 | 0.3600 | `2.375e+03` | `5.700e+01` | `0.1891` (`0.0531`) | `0.03374` | 0.0000 |
| `c7_d1_3` | 1 | 3 | 0.8571 | 0.1429 | `9.074e+00` | `8.167e+00` | `0.0612` (`0.0150`) | `0.42857` | 0.1585 |
| `c7_d2_10` | 2 | 10 | 0.8163 | 0.1837 | `4.886e+01` | `1.912e+01` | `0.1075` (`0.0225`) | `0.18367` | 0.0860 |
| `c7_d4_108` | 4 | 108 | 0.7197 | 0.2803 | `1.473e+03` | `7.252e+01` | `0.1794` (`0.0407`) | `0.03374` | 0.0725 |
| `c7_d5_367` | 5 | 367 | 0.6988 | 0.3012 | `7.102e+03` | `1.426e+02` | `0.1961` (`0.0443`) | `0.01446` | 0.0606 |
| `c7_d6_1109` | 6 | 1109 | 0.6033 | 0.3967 | `5.439e+04` | `2.486e+02` | `0.2219` (`0.0573`) | `0.00620` | 0.0444 |
| `c7_d7_3670` | 7 | 3670 | 0.5704 | 0.4296 | `3.466e+05` | `4.588e+02` | `0.2142` (`0.0600`) | `0.00266` | 0.0175 |
| `c7_d7_3686` | 7 | 3686 | 0.5729 | 0.4271 | `3.188e+05` | `4.667e+02` | `0.2175` (`0.0599`) | `0.00266` | 0.0205 |

*(Note: `c7_d3_33` was skipped because no staged $d=3$ size-33 witness JSON existed in `stage22`; all 5 requested staged records at $d=4,5,6,7$ and all 4 $C_5$ controls were loaded and verified.)*

---

## 4. What Was Killed

Global-in-$d$ reverse-hypercontractivity / Borell-type $L^p$ ($p < 1$) lower bounds on positive product kernels over $\mathbb{Z}_7^d$ coupled with $y = \mathbf{1}_{\{0,1\}^d} * x \le 1$ are **killed** as a stand-alone route to $\Theta(C_7) < \vartheta(C_7)$ or to a Species 1 Booleanity obstruction margin. Because these bounds remain valid for arbitrary subsets $A, B \subseteq \mathbb{Z}_m^d$ without invoking the Fourier $B_0$-vanishing / odd-cycle asymmetry between $C_5$ and $C_7$, their $(x,x)$ and $(x,1-y)$ limits collapse to $7.0$ and $3.5$ respectively, and their $(y,1-y)$ lower bound fails $C_5$ calibration as a Booleanity margin.
