# `p1_sm_w1` — Hard-Core Polymer Cluster Expansion (`KP` / `Dobrushin` / `FP` / High-Fugacity)

**Verdict:** `killed` as a route to $\Theta(C_7) < \vartheta(C_7) = 3.3176672073940954$ (`is_candidate = false`, `gate_passed = false`).  
**Closest obstruction buckets:** **Bucket 28** (Lee–Yang real-rootedness giving only lower bounds), **Bucket 1** (fractional clique cover $\bar{\chi}_f(C_7) = 3.5$), **Bucket 7** (fixed-$k$ slice/induced-subgraph bounds).  
**Reproduction:**
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Outputs [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/p1_sm_w1/output.json) in `4.44s` with zero warnings.

---

## What Is Proved vs. Numerical vs. Killed

### 1. Proved / Exact Arithmetic Results
- **Exact negative-real rootedness (`computer-assisted (exact arithmetic)`):** Using exact integer transfer matrices and exact rational Sturm sequences in `script.py`, all 7 tested independence polynomials are square-free with 100% negative real roots:
  - `C5`: deg 2, `R_lam = 0.276393`, `R_u = 1.381966`
  - `C7`: deg 3, `R_lam = 0.263024`, `R_u = 0.753020`
  - `Cbar7`: deg 2, `R_lam = 0.172673`, `R_u = 1.208712`
  - `C5_sq`: deg 5 (`i_5 = 10, i_4 = 575, Z(-1) = 141`), `R_lam = 0.078926`, `R_u = 0.017717`
  - `C7_sq`: deg 10 (`i_10 = 980, i_9 = 81095, Z(-1) = 267`), `R_lam = 0.073150`, `R_u = 0.012766`
  - `C5_x_C7`: deg 7 (`i_7 = 70, i_6 = 5145, Z(-1) = 1`), `R_lam = 0.075806`, `R_u = 0.014017`
  - `C7_x_Cbar7`: deg 7 (`i_7 = 14, i_6 = 11515, Z(-1) = -307`), `R_lam = 0.046856`, `R_u = 0.001219`
  - Confirms Bucket 28's `min|r| = 0.073150` on `C7_sq` and Cycle 29's `R_u` values to full precision.

- **Exact local blindness & separating $c_5$ theorem (`proved (written proof)` + `computer-assisted (exact arithmetic)`):**  
  For $f_d(\lambda) = |V|^{-1}\ln Z(C_n^{\boxtimes d}, \lambda) = \sum_{k\ge 1} c_k^{(d)} \lambda^k$, every induced subgraph on $\le 4$ vertices of $C_5^{\boxtimes d}$ is isomorphic to that of $C_7^{\boxtimes d}$, so $c_1^{(d)}, c_2^{(d)}, c_3^{(d)}, c_4^{(d)}$ are **identical** for all $d \ge 1$ (verified exactly at $d=1$: `(1, -3/2, 10/3, -35/4)`, and $d=2$: `(1, -9/2, 97/3, -1133/4)`).  
  The first separating coefficient counts chordless wrapping 5-cycles in $\mathbb{Z}_5^d$ (2 wrapping vs. 51 non-wrapping closed 5-walks in $\{-1,0,1\}$ per coordinate, divided by $5 \cdot 2 = 10$ cyclic/reversal symmetries):
  $$c_5^{(d)}(C_5^{\boxtimes d}) - c_5^{(d)}(C_7^{\boxtimes d}) = -\frac{53^d - 51^d}{10}.$$
  Verified exactly against 4 independent transfer-matrix pairs: `C5 vs C7 (-1/5)`, `C5^2 vs C7^2 (-104/5)`, `C5 x C7 vs C7^2 (-51/5)`, and `C5 x K2 vs C7 x K2 (-16/5)`. At $\lambda = \lambda_{\mathrm{FP}}(d) = \Theta(3^{-d})$, the separating signal decays as $\Theta((53/243)^d) \to 0$ (`6.40e-5` at $d=1$ down to `3.89e-9` at $d=7$).

- **Exact convergence radii for $d = 1..7$ (`computer-assisted (exact arithmetic)`):**  
  Because $N[v] \cong P_3^{\boxtimes d}$ for both $C_5^{\boxtimes d}$ and $C_7^{\boxtimes d}$ ($\Delta_d = 3^d - 1$), **KP, Dobrushin, Fernández–Procacci (FP), Shearer, and Peters–Regts give identical convergence criteria on $C_5^{\boxtimes d}$ and $C_7^{\boxtimes d}$ for all $d \ge 1$**:

| $d$ | $\Delta_d$ | $\lambda_{\mathrm{KP}}$ | $\lambda_{\mathrm{Dob}}$ | $\lambda_{\mathrm{Shearer}}$ | $\lambda_{\mathrm{FP}}$ (exact $d \le 3$; certified `[lb, ub]` $d \ge 4$) | $\lambda_c$ (Peters–Regts) | $3^d \lambda_{\mathrm{FP}}$ |
|---:|---:|---:|---:|---:|---|---:|---:|
| 1 | 2 | `0.122626` | `0.148148` | `0.250000` | `0.200000` | $\infty$ | `0.600000` |
| 2 | 8 | `0.040875` | `0.043305` | `0.049087` | **`0.057271`** (`1.323x` Dob, `1.167x` Shearer) | `0.490316` | `0.515439` |
| 3 | 26 | `0.013625` | `0.013883` | `0.014428` | **`0.017435`** (`1.256x` Dob, `1.208x` Shearer) | `0.115613` | `0.470732` |
| 4 | 80 | `0.004542` | `0.004570` | `0.004627` | `[0.004765, 0.005807]` | `0.035073` | `[0.3860, 0.4703]` |
| 5 | 242 | `0.001514` | `0.001517` | `0.001523` | `[0.001555, 0.001874]` | `0.011350` | `[0.3778, 0.4553]` |
| 6 | 728 | `0.000505` | `0.000505` | `0.000506` | `[0.000512, 0.000610]` | `0.003747` | `[0.3733, 0.4449]` |
| 7 | 2186 | `0.000168` | `0.000168` | `0.000168` | `[0.000170, 0.000200]` | `0.001245` | `[0.3709, 0.4373]` |

  FP strictly beats Dobrushin and Shearer for $d \ge 2$ (exact $Z(P_3^{\boxtimes 3})$ computed via transfer matrix), yet $3^d \lambda_{\mathrm{FP}}(d) \to 1/e = 0.367879$ because the non-edge fraction $1 - (7/9)^d \to 1$.

- **Explicitly breaking Bucket 28 (`proved (written proof)`):** Four rigorous routes turn cluster expansions and zero-free regions into global **upper bounds** on $\alpha(G)$ (not just Turán-type lower bounds):
  1. **Route 1 (KP/Dob/FP pinning):** $\alpha(G) \le \frac{\ln Z(G,\lambda)}{\ln(1+\lambda)} \le \frac{N\ln(1+\mu(\lambda))}{\ln(1+\lambda)}$ (or $N a(\lambda)/\ln(1+\lambda)$ for KP).
  2. **Route 2 (Global odd-order cumulant truncations):** Because exact Sturm certifies all roots of $Z(G,\lambda)$ are strictly negative real, $\ln(1+\lambda/r_j) \le \sum_{k=1}^{2m-1} \frac{(-1)^{k-1}}{k}(\lambda/r_j)^k$ holds for **all** $\lambda > 0$, giving $\alpha(G) \le U_{2m-1}(G) := \inf_{\lambda > 0} \frac{\sum_{k=1}^{2m-1} c_k \lambda^k}{\ln(1+\lambda)}$.
  3. **Route 3 (High-fugacity Vieta & $F_\lambda$):** $\alpha(G) \le N/R_u(G)$ (for real-rooted $Z_G$) and $\alpha(G) \le F_\lambda(G) = \frac{\ln Z(G,\lambda)}{\ln(1+\lambda)}$ ($\forall \lambda > 0$).
  4. **Route 4 (Clique-cover Shearer & Galvin–Tetali–Zhao):** $Z(G_d,\lambda) \le (1+2^d\lambda)^{(n/2)^d}$ and $Z(G_d,\lambda) \le (2(1+\lambda)^{\Delta_d}-1)^{n^d/(2\Delta_d)}$.

### 2. What Was Killed (Exact Quantitative Barriers)
- **Route 1 (`killed`):** At $\lambda = \lambda_{\mathrm{FP}}(d)$, $\mu(\lambda_{\mathrm{FP}}) > \lambda_{\mathrm{FP}}$, so the pinning factor $\frac{\ln(1+\mu)}{\ln(1+\lambda)}$ is strictly $> 1$ (`3.802` at $d=1$ down to `2.740` at $d=7$), giving bounds worse than trivial $N = 7^d$ (`26.61/dim` at $d=1$, `8.08/dim` at $d=7$).
- **Route 2 (`killed`):** Because the alternating series diverges for $\lambda > R_\lambda$, $U_{2m-1}(G)$ hits the floor $F_{R_\lambda}(G) > N/2$:
  - `C5`: `order_39 = 4.1973` vs. floor `4.165962` (`1.666 * N/2`, $\alpha=2$).
  - `C7`: `order_39 = 5.9070` vs. floor `5.868904` (`1.677 * N/2`, $\alpha=3$).
  - `C7_sq`: `order_39 = 39.6946` vs. floor `39.515734` (`1.613 * N/2`, $\alpha=10$).
- **Route 3 (`killed`):**
  - High-fugacity Pirogov–Sinai radius collapses `59x` from `C7` (`R_u = 0.753020`) to `C7_sq` (`R_u = 0.012766`) due to single-vacancy degeneracy $\kappa_1 = 81095/980 = 82.75$, giving Vieta bound `N/R_u = 3838.30`.
  - `F_lam(G)` passes Gate 1 on `C5_sq` only for $\lambda \le 57.911386$ (where `F_lam(C7) = 3.473203 > vartheta(C7)`). At `lam_c7 = 453.268090` (`F_lam(C7) = vartheta`), it fails Gate 1 on `C5_sq` (`+0.274376`) and `C7_sq` (`+0.142785`). At `lam* = 908.622716` (`F_lam(C5) = sqrt(5)`), it clears Gate 3 (`3.285455`) but fails Gate 1 on `C5_sq` (`+0.346177`) and `C7_sq` (`+0.227963`).
- **Route 4 & 5 (`killed`):** Clique-cover Shearer and multivariate edge-clique fugacity limits collapse to Bucket 1 ($n/2 = 3.5$ on $C_7$, $2.5$ on $C_5$). Galvin–Tetali–Zhao scales as $(7^d/2)^{1/d} \to 7$.

### 3. Only Numerical Checks
- Multivariate non-uniform FP sampling on $C_5$ (`5,000` log-normal samples): best geometric mean `0.199833 < 0.200000` and best min `0.186946 < 0.200000` (consistent with uniform optimality by symmetry).
- Cyclic-averaged non-uniform fugacity sweep on $C_5$ at $\lambda=10$: strictly worse than uniform `2.632198` for all tested ratios $r \in \{2, 5, 20, 100\}$.
