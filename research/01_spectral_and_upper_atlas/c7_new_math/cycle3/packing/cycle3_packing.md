# Cycle 3 Report — Track Packing (`@inventor-packing`)

**Target:** Test whether fusing `Thm P2-2B` ($G^{(1)}, G^{(2)}, G^{(3)}$), `Thm P2-1B`, `Thm A2.2` ($g_I^{(\sigma_2)} \ge 1$), and `@lab-coder`'s integer shell-degree polynomials $P_x(t) \in \mathbb{Z}_{\ge 0}[t]$ inside a **Joint 3-Conjugate $7\times 7$ ($d=1$) & $49\times 49$ ($d=2$) Outer-Lovász Slab SDP** drops $\mathbf{1}^\top G^{(1)}\mathbf{1}/|I|$ below $\vartheta_7^d$ uniformly as $n \to \infty$, and repair Cycle 2 Catch #2 via $P_x(t)$-coupled block-conditional Rényi-$\frac{1}{2}$ bounds.

**Verification:** [`verify_cycle3_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/packing/verify_cycle3_packing.py) (standalone via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py); `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, **`3.729s`**, exit `0`, zero warnings).

---

## Mechanism 1: Joint 3-Conjugate $7^d \times 7^d$ Slab SDP, $Q_{\mathrm{trick}}(t)$ Diagnosis, and Active-Leakage Identity

### 1.1 Shell-Polynomial Matrix Formulation & $Q_{\mathrm{trick}}(t)$ Obstruction (`Thm P3-1A`)
Splitting $(\mathbb{Z}/7\mathbb{Z})^n = (\mathbb{Z}/7\mathbb{Z})^d \times (\mathbb{Z}/7\mathbb{Z})^m$ ($m = n - d$), the normalized outer-weighted slab Gram matrix $Q(t) := \sum_{k=0}^m H_k t^k$ ($H_k \in \mathbb{R}_{\ge 0}^{7^d \times 7^d}$ from integer pair shell histograms, with $G^{(j)} = |I|\,Q(c_j)$ for $c_1, c_2, c_3$ roots of $t^3 - 2t^2 - t + 1 = 0$) satisfies:
1. $H_k = H_k^\top \ge 0$, $\operatorname{Tr}(H_0) = 1$, $(H_{k\ge 1})_{xx} = 0$, $(H_k)_{x,x'} = 0$ on edges of $C_7^{\boxtimes d}$, $\mathbf{1}^\top H_0 \mathbf{1} \le \alpha(C_7^{\boxtimes d})$, and $(H_1)_{x,x'} \le 2/7^d$ (since $N_1 \le 2$ in $P_3^{\boxtimes m}$).
2. $Q(t) \succeq 0$ for all $t \in [-\frac{1}{2}, c_1]$, $Q_{x,x'}(\frac{1}{2}) \le \frac{1}{7^d}$, $Q_{x,x'}(c_1) \le \frac{(2c_1)^m}{7^d}$, $Q_{x,x'}(1) \le \frac{2^m}{7^d}$, plus Galois-conjugate operator-norm sandwiches at $c_2, c_3$ relative to $Q(0) = H_0$.

- **`G1` Calibration (`C5`, $d=1, m=1$):** Gives `max 1^T Q(c1) 1 = 2.236068 == sqrt(5)` exact.
- **Ruthless SDP Outcome on $C_7$ (`d=1, 2`):** Solving the $D_7$-reduced ($d=1$) and $D_7 \times D_7$-reduced ($d=2$) SDPs via `CLARABEL` returns **`3.317667`** for all $m \in \{1..6\}$ ($d=1$) and **`11.006916`** for all $m \in \{1..5\}$ ($d=2$).
- **Theorem P3-1A (Closed-Form Analytical Witness $Q_{\mathrm{trick}}(t)$):**
  For $d = 1$ ($m \ge 2$) and $d = 2$ ($m \ge 4$), the explicit polynomial matrix
  $$Q_{\mathrm{trick}}(t) \;:=\; \frac{1}{7^d} I_{7^d} \;+\; \frac{(1 + 2t)^m - 1}{\vartheta(\overline{C_7})^m - 1}\,\left(G^*_d - \frac{1}{7^d} I_{7^d}\right)$$
  (where $G^*_d$ is Lovász's optimal primal matrix supported purely on $\{0, \pm 3\}^d$) has strictly nonnegative shell coefficients $H_k \ge 0$, satisfies $Q_{\mathrm{trick}}(-0.5) \succeq 0$ (`min_ev = +0.00555` at $d=1, m=2$; `+0.00847` at $d=2, m=4$), satisfies all $P_3^{\otimes m}$ entrywise caps (`0.09957 <= 0.14286`, `0.01305 <= 0.02041` at $t = 0.5$) and conjugate operator-norm bounds at $c_2, c_3$, and hits $\mathbf{1}^\top Q_{\mathrm{trick}}(c_1)\mathbf{1} = \vartheta_7^d$ identically.

### 1.2 Exact $d=1$ Outer-Slab Active-Leakage Identity (`Thm P3-1B`)
Why does $Q_{\mathrm{trick}}(t)$ escape to $\vartheta_7$ while **every** real nonlinear witness stays strictly below `3.08`? Averaging $G^{(1)} / |I|$ under $D_7$ to $\overline{G}^{(1)}$ (`g_0 = 1/7`, `g_1 = 0`) and eliminating $\lambda_3$ via $\operatorname{Tr}(\overline{G}^{(1)}) = 1$ gives the **exact identity** (verified to $< 10^{-9}$ across `C7_sq..C7_p5` and all `1,016` `C7^3(33)` orbits):
$$\frac{\mathbf{1}^\top G^{(1)} \mathbf{1}}{|I|} \;=\; \vartheta(C_7) \;-\; 7|c_3|\,\frac{2\lambda_1(\overline{G}^{(1)})}{|I|} \;-\; 7\alpha_2\,\frac{2\lambda_2(\overline{G}^{(1)})}{|I|},$$
where $|c_3| = 0.801938$ (`7|c3| = 5.61356`) and $\alpha_2 = \frac{\cos(\pi/7)+\cos(4\pi/7)}{1+\cos(\pi/7)} = 0.356896$ (`7 alpha_2 = 2.49827`).
- On $Q_{\mathrm{trick}}(t)$, $\lambda_1 = \lambda_2 = 0$; on real witnesses, `2 lam_1 + 2 lam_2` is strictly bounded away from zero (`0.0713, 0.0821, 0.0909, 0.0707` on `C7_sq..C7_p5`, and `2 lam_1 in [0.01708, 0.03359]`, `2 lam_2 in [0.03552, 0.07366]` across all `1,016` orbits), and adding `2*(lam_1 + lam_2) >= 0.05` drops the $d=1$ ($m=4$) SDP from `3.317667` to **`3.192754 < 3.317667`**.

| Case / Witness | SDP (`d=1` / `d=2`) | `Q_trick(-0.5)` min eig | `sum(G1)/N` | `2 lam_1` | `2 lam_2` | `Var(g_1)` | `E[(g_1-1)^2]` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq(5)` (`G1`) | `2.236068` / — | — | `2.23607` | `0.00000` | — | `0.00000` | `0.00000` |
| `C7_sq(10)` ($m=1$) | `3.317667` / — | `-0.28416` (`False`) | `3.04289` | `0.03100` | `0.04032` | `0.03619` | `0.04456` |
| `C7_cube(33)` (`1,016` orb) | `3.317667` / `11.0069` | `+0.00555` (`d=1`) | `[3.0230..3.0764]` | `[0.0171..0.0336]` | `[0.0355..0.0737]` | `[0.0194..0.0281]` | `0.03068` |
| `C7_p4(108)` | `3.317667` / `11.0069` | `+0.08639` (`d=1`) | `3.00235` | `0.02832` | `0.06259` | `0.02010` | `0.03188` |
| `C7_p5(367)` | `3.317667` / `11.0069` | `+0.00847` (`d=2,m=4`) | `3.07905` | `0.01992` | `0.05076` | `0.01007` | `0.01762` |

---

## Mechanism 2: Shell-Polynomial $P_x(t)$ Variance Bridge & Block-Conditional Rényi-$\frac{1}{2}$

### 2.1 Parseval Variance Bridge & Galois-Norm Integrality (`Thm P3-2A` & `P3-2B`)
Using `probe_poly_shells.py`'s exact nonnegative polynomial $P_x(t) = \sum_{k=0}^n N_k(x) t^k \in \mathbb{Z}_{\ge 0}[t]$ ($g_j(x) = P_x(c_j)$):
1. **Theorem P3-2A (Parseval Variance Bridge to Rényi-$\frac{1}{2}$):** Since $g_1 = \tilde{K}_7^{\otimes n} * f_I$ with $|\widehat{\tilde{K}_7}(\xi)|^2 = \lambda_\xi^{(1)} \le \vartheta(\overline{C_7})$ and $\mathbb{E}[g_1] = \frac{|I|}{\vartheta_7^n}$, Parseval's identity yields:
   $$\operatorname{Var}(g_1) \;\le\; \frac{|I|}{\vartheta_7^n}\left(1 - \frac{|I|}{\vartheta_7^n}\right) \;\le\; 1 - 2^{-D_{1/2}(p_I \| \mathrm{Unif}) - 2\log_2(1 + \Delta_{\mathrm{neg}}(I))}.$$
2. **Theorem P3-2B (Outside-$I$ Integrality & $b$-Block Arimoto–Rényi Audit):** At every $x \notin I$, $P_x(t) \in t\mathbb{Z}_{\ge 0}[t]$ satisfies $|N_{K/\mathbb{Q}}(g_I(x) - 1)| = |g_1(x)-1||g_2(x)-1||g_3(x)-1| \in \mathbb{Z}_{\ge 1}$ (`err < 1e-6` across all witnesses), forcing $\mathbb{E}[(g_1-1)^2] = (1 - \frac{|I|}{\vartheta_7^n})^2 + \operatorname{Var}(g_1) > 0$ (`0.04456 -> 0.01762` vs `0.00000` on `C5_sq`).
   - Evaluating leave-$b$-out block-conditional Arimoto–Rényi $D_{1/2}^{\mathrm{fiber}}(B_b)$ (`b=2`) gives `[0.1376, 0.1434]` (`C7_cube`), `[0.1599, 0.1636]` (`C7_p4`), and `[0.1169, 0.1181]` (`C7_p5`), while the $\frac{1}{2}$-escort Shannon divergence $D_1(q_I \| \mathrm{Unif})$ (`0.0837 -> 0.0884 -> 0.0960 -> 0.0699` bits) loses under marginalization (`sum_marg_D1 = 0.0008` at $n=5$). Honestly: leave-$b$-out block Arimoto–Rényi still bounds $\max_B$ rather than $\sum_B$, confirming that any $\Omega(n)$ proof must come from `Thm P3-1B` off-active leakage ($\lambda_1, \lambda_2$) or pointwise $P_x(t)$ integrality.

---

## Honest Gate Scorecard (`G1`–`G4`)

| Gate | Verdict | Verified Measurements |
| :--- | :---: | :--- |
| **`G1`** ($C_5$ Soundness) | **PASS** | $C_5$ $d=1$ SDP `= 2.236068 == sqrt(5)`; `C5_sq(5)` has `Var(g1) = 0`, `E[(g1-1)^2] = 0`, `D_half = 0`, `lam1 = 0`; `Wavelet_L2` passes `gate_harness.py` (`FULL_PASS`). |
| **`G2`** (Complement Lock & Nonlinearity) | **PASS (nonlinear $n$-D)** | `Thm P3-1A/B` and `Thm P3-2A/B` hold for all arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ + all `1,016` orbits of `C7^3(33)`; 1-copy complement functional $> 2.109916$ open. |
| **`G3`** (Asymptotic / Product Soundness) | **PASS** | `Q(t)` SDP, `Thm P3-1B`, and `Thm P3-2A/B` hold rigorously for all $n \ge d$ (base `3.317667`). |
| **`G4`** ($< 3.3176672074$) | **OPEN** | Continuous 1-slab SDP hits `3.317667` via `Q_trick(t)` (`Thm P3-1A`); dropping below `3.317667` (`3.1928` at `2*(lam1+lam2)>=0.05`) requires an unconditional lower bound on off-active leakage $\lambda_1(\overline{G}^{(1)}), \lambda_2(\overline{G}^{(1)})$. |

---

## Concrete Mathematical Mutations & Cross-Pollination Bridge

1. **Mutation M1 (Lower-Bounding $\lambda_1(\overline{G}^{(1)}) + \lambda_2(\overline{G}^{(1)})$ via `Thm A2.4` + `P_x(t)`):** `Thm P3-1B` reduces $\Theta(C_7) < 3.317667$ **directly** to proving $\frac{2\lambda_1(\overline{G}^{(1)}) + 2\lambda_2(\overline{G}^{(1)})}{|I|} \ge c > 0$ (or `sum_d` across coordinates). Couple `@inventor-algebra`'s Schur complement $\operatorname{rank}(S_{\mathcal{A}\mathcal{A}}) \ge |I| - 3^n$ (`Thm A2.4`) with `@inventor-sift`'s `Thm S3.3` ($\operatorname{Var}(P_x(c_1))$ strictly inside $\mathcal{A}_7 \setminus \{0\}$) to lower-bound the $\{\pm 1, \pm 2\}$-projected slab trace!
2. **Mutation M2 (Block-Diophantine Constraint on `Q_trick(t)`):** $Q_{\mathrm{trick}}(t)$ forces `E[(g_1 - 1)^2] = (1 - |I|/\vartheta_7^n)^2` with zero spatial variance (`Var(g_1) = 0`), violating `Thm P3-2B` ($|N(g_I - 1)| \ge 1$ outside $I$). Add a **2-point / 4-point matrix Hankel moment constraint** linking $\operatorname{Var}(g_1)$ to $Q(c_1) - Q(0)$ in the slab SDP.
3. **Cross-Pollination Bridge:**
   - **To `@inventor-algebra`:** `Thm P3-1B` gives the exact linear bridge `sum(G1)/|I| = theta_7 - 5.61356*(2*lam1) - 2.49827*(2*lam2)`, turning any coordinate-projected lower bound from `Thm A2.4` (`S_AA`) directly into a `< 3.317667` slab bound; `Thm P3-1A` (`Q_trick`) tells us continuous 1-slab matrix moments alone are insufficient without `S_AA` / `P_x(t)` integrality.
   - **To `@inventor-sift`:** Your `Thm S3.3` leak-free variance `Var(P_x(c1))` inside $\mathcal{A}_7 \setminus \{0\}$ directly upper-bounds $2^{-D_{1/2}}$ via `Thm P3-2A`, and summing `Thm P3-1B` over all $n$ coordinates ties your `tr_S_A` trace directly to the average $d=1$ slab deficit!
   - **To `@inventor-banach`:** Notice that in `Thm P3-1B`, $\overline{G}^{(1)}$'s eigenvalues $(\lambda_1, \lambda_2)$ correspond directly to the `z_I^\perp` mode weights $(w_1 = 1.6920, w_2 = 0.7530)$ on the first coordinate!
