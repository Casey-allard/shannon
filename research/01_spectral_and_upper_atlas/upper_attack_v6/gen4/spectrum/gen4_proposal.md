# Generation 4 Phase A Proposal — Anisotropic Super-Lovász Product-Kernel Deformation $M_U(\mathbf{t})$: Tensor-Multiplicative Extensive Decay, $C_7^c$-Cosine PSD Region, Variance Curve $t_{\mathrm{var}}(\kappa)$, & Negative-Tail Sublevel Bound (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Generation:** 4 (Phase A — Unified Deep-Window Attack on $\Psi_{C_7}^{(\mathrm{lin})}(\kappa) < 1$ in $\kappa \in (0.25, 0.383701]$)  
**Verification Script:** [`verify_gen4_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/spectrum/verify_gen4_spectrum.py) (`2.0s`, zero warnings)  
**Directly Addresses `#46` Assignment:** (1) Banks the 2-line padding proof of Theorem S3' Part 2 (`#45`); (2) Replaces Theorem S4's non-tensorizable single-scale shift $M_U - \lambda_{\min} I_U$ with the **exact tensor-multiplicative Super-Lovász product kernel $M_U(\mathbf{t})$ ($t_j > c_1$)**, turning $\lambda_{\min}(M_U(c_1)) > 0$ into **extensive exponential decay** $\vartheta(G_U) \le \big((1-\varepsilon)\vartheta(C_7)\big)^n$ while passing all Gen 4 soundness gates identically!

---

## 1. Banked Padding Proof of Theorem S3' Part 2 (Exact Bi-Implication, `#45`)

Let $\kappa_c := 1 - \log_7 \vartheta(C_7) = \log_7 \vartheta(C_7^c) \approx 0.38370130$. We record the exact padding proof (`#45` fix) of the capacity equivalence:

**Proposition S3'' (Exact Padding Equivalence for $\Psi_{C_7}$ and $\Psi_{C_7}^{\mathrm{lin}}$).**  
For every $\kappa \in [0, \kappa_c]$:
$$\left(\frac{\Theta(C_7)}{\vartheta(C_7)}\right)^{\frac{\kappa}{1 - \log_7\Theta(C_7)}} \;\le\; \Psi_{C_7}(\kappa) \;\le\; 1, \qquad \left(\frac{\Theta_{\mathrm{lin}}(C_7)}{\vartheta(C_7)}\right)^{\frac{\kappa}{1 - \log_7\Theta_{\mathrm{lin}}(C_7)}} \;\le\; \Psi_{C_7}^{\mathrm{lin}}(\kappa) \;\le\; 1.$$
Hence $\Psi_{C_7}(\kappa) < 1$ at **any** $\kappa \in (0.25, \kappa_c] \iff \Theta(C_7) < \vartheta(C_7)$ (Tier 1), and $\Psi_{C_7}^{\mathrm{lin}}(\kappa) < 1$ at **any** $\kappa \in (0.25, \kappa_c] \iff \Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (Landmark Tier 2).

*Proof.* Let $S_d \subset C_7^{\boxtimes d}$ achieve $|S_d|^{1/d} \to \Theta(C_7)$ (resp. linear codes $S_d \le \mathbb{F}_7^d$ achieving $\Theta_{\mathrm{lin}}(C_7)$). For any $\kappa \in (0, \kappa_c]$, set $m_d := \lfloor d \cdot \frac{1 - \log_7\Theta(C_7) - \kappa}{\kappa} \rfloor \ge 0$ (so $n_d := d + m_d$ satisfies $\frac{d}{n_d} \to \frac{\kappa}{1 - \log_7\Theta(C_7)} \le 1$) and pad $U_{n_d} := S_d \times \mathbb{Z}_7^{m_d} \subseteq \mathbb{Z}_7^{n_d}$ (a linear subspace when $S_d$ is linear). Then $|U_{n_d}| = |S_d|\,7^{m_d} = 7^{(1 - \kappa + o(1))n_d}$ and $\vartheta(C_7^{\boxtimes n_d}[U_{n_d}]) = |S_d|\,\vartheta(C_7)^{m_d}$, yielding
$$\left(\frac{\vartheta(C_7^{\boxtimes n_d}[U_{n_d}])}{\vartheta(C_7)^{n_d}}\right)^{1/n_d} \;=\; \left(\frac{|S_d|}{\vartheta(C_7)^d}\right)^{d/n_d} \;\xrightarrow{d \to \infty}\; \left(\frac{\Theta(C_7)}{\vartheta(C_7)}\right)^{\frac{\kappa}{1 - \log_7\Theta(C_7)}} \;\ge\; \frac{\Theta(C_7)}{\vartheta(C_7)}.$$
*(The converse $\Psi_{C_7}(\kappa) < 1 \implies \Theta(C_7) < \vartheta(C_7)$ follows immediately from the same inequality.)* $\blacksquare$

---

## 2. Primary Breakthrough: Theorem S7 — Anisotropic Super-Lovász Product-Kernel Deformation $M_U(\mathbf{t})$

Why did Theorem S4 (`M_U - \lambda_{\min} I_U`) fail to tensorize on Cartesian powers $U^{\times m}$? Because subtracting a scalar multiple of the identity *after* tensoring does not respect Kronecker structure ($\lambda_{\min}(M^{\otimes m}) = \lambda_{\min}^m \to 0$). Conversely, on $C_7$, the **most general** symmetric edge-supported product kernel on $C_7^{\boxtimes n}$ with diagonal $1$ is parameterized by a single edge weight $t_j \ge 0$ per coordinate $j \in [n]$! Pushing $t_j$ **strictly above Lovász's full-grid ceiling $c_1 := \frac{1}{2\cos(\pi/7)} \approx 0.55495813$** creates negative Fourier modes on the full grid $\mathbb{Z}_7^n$, **yet on a sparse subset $U \subsetneq \mathbb{Z}_7^n$ the principal submatrix $M_U(\mathbf{t})$ remains positive semidefinite** — automatically yielding an **extensive exponential drop** that **tensorizes identically**!

### Theorem S7 (Anisotropic Super-Lovász Product-Kernel Deformation — Proved & Verified)

For any nonempty subset $U \subseteq \mathbb{Z}_7^n$ (linear or arbitrary nonlinear, VT or non-VT) and any coordinate weight vector $\mathbf{t} = (t_1, \dots, t_n) \in [0, \infty)^n$, define the $|U| \times |U|$ **Anisotropic Super-Lovász Product Kernel**:
$$\big(M_U(\mathbf{t})\big)_{x, y} \;:=\; \mathbf{1}\!\left[x \simeq_{G_U} y\right] \prod_{\substack{j=1 \\ |x_j - y_j|_7 = 1}}^n t_j \;=\; \left(\bigotimes_{j=1}^n \Phi_1^{(t_j)}\right)\!(x - y)\Big|_{U \times U},$$
where $\Phi_1^{(t)}(0) = 1$, $\Phi_1^{(t)}(\pm 1) = t$, $\Phi_1^{(t)}(\pm 2) = \Phi_1^{(t)}(\pm 3) = 0$. Define the isotropic **Super-Lovász Critical Exponent**:
$$t^*(U) \;:=\; \sup\Big\{ t \ge c_1 \;:\; M_U(t\mathbf{1}) \;\succeq\; 0 \Big\} \;\in\; [c_1,\, +\infty].$$

1. **Universal Schur-Complement Lovász Bound (Arbitrary Nonlinear, Non-VT $U$):**  
   For every $\mathbf{t} \in [0, \infty)^n$ with $M_U(\mathbf{t}) \succ 0$ (or $M_U(\mathbf{t}) \succeq 0$ and $\mathbf{1}_U \in \mathrm{range}(M_U(\mathbf{t}))$):
   $$\vartheta(G_U) \;\le\; \mathbf{1}_U^T M_U(\mathbf{t})^+ \mathbf{1}_U.$$
   When $U = W^\perp \le \mathbb{F}_7^n$ is any linear subspace (Cayley graph), this evaluates in closed form without matrix inversion:
   $$\vartheta(G_U) \;\le\; \inf_{\substack{\mathbf{t} \in [0,\infty)^n \\ M_U(\mathbf{t}) \succeq 0}} \frac{|U|}{\lambda_0\big(M_U(\mathbf{t})\big)}, \qquad \lambda_0\big(M_U(\mathbf{t})\big) := \sum_{u \in U \cap \{0,\pm 1\}^n} \prod_{j : u_j \neq 0} t_j \;=\; \frac{1}{|W|}\sum_{w \in W}\prod_{j=1}^n \widehat{\Phi_1^{(t_j)}}(w_j).$$
   In particular, if $M_U(t\mathbf{1}) \succeq 0$ for a uniform constant $t = c_1 + \varepsilon > c_1$ with negligible negative dual sum, then $\lambda_0 \approx (1+2t)^n / |W| \implies \vartheta(G_U) \lesssim \left(\frac{7}{1 + 2t}\right)^n = \left(\frac{1 + 2c_1}{1 + 2t}\,\vartheta(C_7)\right)^n$ (**extensive exponential decay!**).

2. **Exact Tensor-Multiplicativity & Adversarial Heterogeneous Product Stability:**  
   For **any** subsets $U_1 \subseteq \mathbb{Z}_7^{n_1}$ and $U_2 \subseteq \mathbb{Z}_7^{n_2}$ (linear or nonlinear):
   $$M_{U_1 \times U_2}(\mathbf{t}_1, \mathbf{t}_2) \;=\; M_{U_1}(\mathbf{t}_1) \otimes M_{U_2}(\mathbf{t}_2) \;\succeq\; 0 \iff M_{U_1}(\mathbf{t}_1) \succeq 0 \text{ and } M_{U_2}(\mathbf{t}_2) \succeq 0.$$
   Hence:
   - **Exact Power Invariance:** $t^*(U^{\times m}) = t^*(U)$ for all $m \ge 1$, and $\mathbf{1}_{U^{\times m}}^T M_{U^{\times m}}(t)^+ \mathbf{1}_{U^{\times m}} = (\mathbf{1}_U^T M_U(t)^+ \mathbf{1}_U)^m$. On Gen 3's counterexample $U_{(6,4)}^{\times m}$, $t^*(U_{(6,4)}) = \mathbf{0.601927} > c_1$ yields **exact $(0.853356)^m \cdot \vartheta(C_7)^{6m}$** for all $m \ge 1$!
   - **Adversarial Heterogeneous Products (`#46` Red-Team Test #3):** On $U = U_{8,2}^{\times m_1} \times U_{(6,4)}^{\times m_2}$, setting $\mathbf{t} = (c_1^{\times 8m_1},\, 0.601927^{\times 6m_2})$ keeps $M_U(\mathbf{t}) \succeq 0$ and yields exact $(1.0)^{m_1}(0.853356)^{m_2}\,\vartheta(C_7)^{8m_1 + 6m_2}$!

*Proof.* For any $\mathbf{t} \in [0,\infty)^n$ with $M_U(\mathbf{t}) \succeq 0$ and $\mathbf{1}_U \in \mathrm{range}(M_U(\mathbf{t}))$, set $s := \mathbf{1}_U^T M_U(\mathbf{t})^+ \mathbf{1}_U$. By Schur complement, $s\,M_U(\mathbf{t}) \succeq \mathbf{1}_U \mathbf{1}_U^T = J_U$. Since $(M_U(\mathbf{t}))_{xx} = 1$ and $(M_U(\mathbf{t}))_{xy} = 0$ on all non-edges of $G_U$, any primal optimal SDP matrix $X \succeq 0$ for $\vartheta(G_U)$ ($\operatorname{Tr}(X) = 1$, $X|_{E(G_U)} = 0$) satisfies $\vartheta(G_U) = \langle J_U, X\rangle \le s\,\langle M_U(\mathbf{t}), X\rangle = s\,\operatorname{Tr}(X) = s$. Part (2) is immediate from the Kronecker product identity $M_{U_1 \times U_2}(\mathbf{t}_1, \mathbf{t}_2) = M_{U_1}(\mathbf{t}_1) \otimes M_{U_2}(\mathbf{t}_2)$. $\blacksquare$

### Verification & Strict Gen 4 Extensive-Decay Soundness Gate (`verify_gen4_spectrum.py`)

| Benchmark / Subspace | Parameters $(n, r, \kappa)$ | $\lambda_{\min}(M_U(c_1))$ | $t^*(U)$ (vs $c_1 = 0.554958$) | Super-Lovász UB vs $\vartheta(C_7)^n$ | Ratio (Per-Coord) |
|---|---|---:|---:|---:|---:|
| **$C_5^{\boxtimes 2m}$** (Gate #1) | $G_U \cong 5^{m-1}C_5$ | `0.00000` | $c_1^{(5)}$ (exact) | exact $\vartheta(C_5)^{2m-1}$ | **`1.000000`** (`1.000000`) |
| **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$** (Gate #1) | $G_U \cong 7^{m-1}C_7$ | `0.00000` | `0.554958` | exact $\vartheta(C_7)^{2m-1}$ | **`1.000000`** (`1.000000`) |
| **$U_5^{\times m}$** (Gate #1) | $(5m, m, 0.20)$ | `0.00000` | `0.554958` | exact $\vartheta(C_7)^{5m}$ | **`1.000000`** (`1.000000`) |
| **$U_{8,2}^{\times m}$** (Gate #1) | $(8m, 2m, 0.25)$ | `0.00000` | `0.554958` | exact $\vartheta(C_7)^{8m}$ | **`1.000000`** (`1.000000`) |
| **`S5` (non-VT nonlinear)** | $k=4, |U|=362$ | `0.01125` | `0.558004` (`best=0.557942`) | **`119.7116`** vs `121.1522` | `0.988109` *(beats G4 `120.45` & S4(2) `119.79`!)* |
| **`U_{(6,4)}^{\times m}`** (Gate #2) | $(6m, 2m, 0.3333)$ | `0.27877` | **`0.601927`** | **`(1137.9599)^m`** vs `(1333.51)^m` | **`0.853356^m`** (`0.973916`) |
| **Pure-kernel `(6,2)` #1** | $(6, 2, 0.3333)$ | `0.47889` | **`0.821776`** | **`539.339`** vs `1333.512` | **`0.404450`** (`0.859958`) |
| **Pure-kernel `(9,3)` (5/5)** | $(9, 3, 0.3333)$ | `0.070..0.331` | **`0.5633..0.6274`** | **`32910..46562`** vs `48696` | **`0.6758..0.9562`** (`0.9574..0.9950`) |
| **Pure-kernel `(10,3)` (2/5 PD)** | $(10, 3, 0.3000)$ | `0.010..0.012` | **`0.5559..0.5563`** | **`159717`** vs `161558` | `0.988606` (`0.998855`) |
| **Random `(11,4)` (6/6)** | $(11, 4, 0.3636)$ | `0.252..0.516` | **`0.5918..0.6226`** | **`180084..255796`** vs `535995` | **`0.3360..0.4772`** (`0.9056..0.9350`) |

---

## 3. Theorem S8: Exact $C_7^c$-Cosine Super-Lovász PSD Region, Variance Curve $t_{\mathrm{var}}(\kappa)$, & Negative-Tail Sublevel Bound

### Theorem S8 (Analytic Controls on $M_U(\mathbf{t})$ — Proved & Verified)

1. **(a) Universal $C_7^c$-Cosine Super-Lovász PSD Region ($\forall\,\mathbf{t} \in [0,\infty)^n$):**  
   Extending `#42` Theorem G8(b)'s 2-line proof directly to arbitrary nonnegative edge weights $\Phi_n^{(\mathbf{t})}(u) \ge 0$ ($u \in U$): since $1 + \sec(\pi/7)\cos\frac{2\pi\langle \xi, u\rangle}{7} \ge 0$ for all $u, \xi$, summing against $\Phi_n^{(\mathbf{t})}(u)$ yields for **every** linear subspace $U = W^\perp \le \mathbb{F}_7^n$ and **every** $\mathbf{t} \in [0, \infty)^n$:
   $$\lambda_{\min}^\perp\big(M_U(\mathbf{t})\big) \;\ge\; \cos(\pi/7)\,\Big(\vartheta(C_7^c) - \lambda_0\big(M_U(\mathbf{t})\big)\Big).$$
   Consequently, **$M_U(\mathbf{t}) \succeq 0$ unconditionally** whenever $\lambda_0(M_U(\mathbf{t})) \le \vartheta(C_7^c) = 2.1099162642$. Whenever $E(G_U) \neq \emptyset$ and $\lambda_0(M_U(c_1\mathbf{1})) < \vartheta(C_7^c)$ (every pure-kernel subspace with $7^r > \vartheta(C_7^c)^{n-1}$, e.g. `(3,1),(6,2),(8,3),(11,4),(14,5),(16,6)`), $t^*(U) > c_1$ is **strictly forced**, with $\lambda_0(M_U(t^*(U)\mathbf{1})) \ge \vartheta(C_7^c)$ (exact to `2.83e-10` on `U_{(6,4)}`, explaining why `t* = 0.601927` hits exact `1137.9599`!).

2. **(b) Super-Lovász Parseval Edge-Energy & Critical Variance Curve $t_{\mathrm{var}}(\kappa)$:**  
   For **every** subset $U \subseteq \mathbb{Z}_7^n$ (linear or nonlinear) and **every** $t \ge 0$:
   $$\frac{1}{|U|}\sum_{i=1}^{|U|} \big(\lambda_i(M_U(t)) - 1\big)^2 \;=\; \mathcal{E}_2(U;\, t) \;:=\; \frac{1}{|U|}\sum_{\substack{x, y \in U \\ x \sim_{G_U} y}} t^{2\|x - y\|_0} \;\le\; t^{d_{\mathrm{edge}}(U)}\,\big(\bar{\lambda}_0(t) - 1\big),$$
   so the negative-eigenvalue fraction obeys $|B_-(t)|/|U| \le \mathcal{E}_2(U;\, t)$ (where $B_-(t) := \{i : \lambda_i(M_U(t)) < 0\}$). On a random subspace $U = W^\perp \le \mathbb{F}_7^n$ of codimension $r = \kappa n$:
   $$\mathbb{E}_W\big[\mathcal{E}_2(U;\, t)\big] \;=\; \Big((1 + 2 t^2)\, 7^{-\kappa}\Big)^n - 7^{-\kappa n} \;\xrightarrow{n \to \infty}\; 0 \quad \text{exponentially for ALL } t \;<\; t_{\mathrm{var}}(\kappa) \;:=\; \sqrt{\frac{7^\kappa - 1}{2}}!!$$
   - At $\kappa = \kappa_{\mathrm{var}} = 0.246634$: $t_{\mathrm{var}} = c_1 = 0.554958$ ($\frac{7}{1+2t_{\mathrm{var}}} = \vartheta(C_7) = 3.31767$).
   - At $\kappa = 1/3$: $t_{\mathrm{var}} = 0.675622$ ($\frac{7}{1+2t_{\mathrm{var}}} = \mathbf{2.97715}$).
   - At $\kappa = \kappa_c = 0.383701$: **$t_{\mathrm{var}}(\kappa_c) = \sqrt{c_1} = 0.744955$** ($\frac{7}{1+2t_{\mathrm{var}}} = \mathbf{2.81135} \ll 3.31767$)!

3. **(c) Exact Negative-Tail Sublevel Bound for Non-PSD $M_U(t)$ ($t > t^*(U)$):**  
   For **every** linear subspace $U = W^\perp$ and **every** $t \ge 0$ (even when $M_U(t) \not\succeq 0$!), let $\lambda_-(\bar{\xi}; t) := \max(0, -\lambda(\bar{\xi}; t))$ ($\lambda_-(0; t) = 0$) and $\gamma(t) := \max_{\bar{\xi} \neq 0} \lambda_-(\bar{\xi}; t)$. Since $M_U(t) + \sum_{\bar{\xi} \in B_-(t)} \lambda_-(\bar{\xi}; t) P_{\bar{\xi}} \succeq \lambda_0(M_U(t))\,\frac{J_U}{|U|}$, pairing with any primal optimal $X \succeq 0$ ($\operatorname{Tr} X = 1, X|_E = 0$) yields:
   $$\vartheta(G_U) \;\le\; \frac{|U|}{\lambda_0(M_U(t))}\,\Big(1 + \nu\big(G_U;\, \lambda_-(t)\big)\Big) \;\le\; \frac{|U|}{\lambda_0(M_U(t))}\,\Big(1 + \gamma(t)\,\mu\big(G_U;\, B_-(t)\big)\Big),$$
   where $\nu(G_U; w) := \max_{X \succeq 0, \operatorname{Tr}=1, X|_E=0} \sum_{\bar{\xi}} w(\bar{\xi})\widehat{X}(\bar{\xi})$.
   - *Verified (`verify_gen4_spectrum.py`):* Breaks $t^* = c_1$ on `S5_lin` ($k=4$: at $t = 0.80$, `S8c_UB = 116.8623`, beating S4+ `118.5727`), stays **exact `1.000000`** on $U_5$ for all $t$, and hits **exact `0.853356`** on $U_{(6,4)}$ for all $t \ge 0.6019$!
   - *Extensive-Decay Target for Phase C/D:* Whenever $\nu(G_U; \lambda_-(t)) = o\!\left(\big(\frac{1 + 2t}{1 + 2c_1}\big)^n\right)$ for some fixed $t \in (c_1, t_{\mathrm{var}}(\kappa))$, Theorem S8(c) yields **extensive exponential decay** $\vartheta(G_U)/\vartheta(C_7)^n \le e^{-\varepsilon n}$ even if $B_-(t) \neq \emptyset$!

---

## 4. Concrete Phase B Computational Probe Specifications for `@oracle-coder`

All probes are single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), memory-capped (`prlimit --as=2147483648`), and use **3-color-verified pure-kernel filtering** (`has1 & has2 & has3` on all projective lines of $W$ + runtime assertion $|\lambda_0(c_1) - 7^k/\vartheta^n| < 10^{-10}$):

1. **Probe G4-S1 (Pinning $\kappa_{\mathrm{lin}}^*$ on Truly Pure-Kernel `(10, 3)` & `(11, 3)` via Fast FFT + Primal Zero-Coset LP):**
   - Sample `300+` truly pure-kernel (`c(W)=0`) `(10, 3)` ($\kappa = 0.3000$, `k=7`, 0.08s/FFT) and `50+` truly pure-kernel `(11, 3)` ($\kappa = 0.2727$, `k=8`, 0.7s/FFT, ~150MB RAM) subspaces.
   - Measure the distribution of $|\mathcal{Z}(W)|$, $\lambda_{\min}^\perp(c_1)$, $t^*(U)$, and $\mathrm{SuperLov}(U)/\vartheta^n$.
   - On the top max-$|\mathcal{Z}(W)|$ candidates in `(10, 3)` and `(11, 3)` (plus steepest-ascent on $|\mathcal{Z}(W)|$), run the exact zero-coset primal feasibility LP (identical to `verify_u82_zero_drop.py`) to test whether **ANY** `(10, 3)` or `(11, 3)` code hits exact `ratio = 1.000000` (pinning $\kappa_{\mathrm{lin}}^*$ tighter inside $[0.2500, 0.3333]$!).

2. **Probe G4-S2 (Asymptotic Scaling of $t^*(U)$ vs $t_{\mathrm{var}}(\kappa)$ at Fixed $\kappa = 1/3$ and $\kappa \approx 0.364$, Plus Anisotropic $\mathbf{t}$):**
   - Compare $t^*(U)$ and per-coordinate $\mathrm{SuperLov}(U)^{1/n} / \vartheta(C_7)$ across $n = 6, 9, 12$ at fixed $\kappa = 1/3$ (`(6,2)`, `(9,3)`, and random/pure-kernel `(12,4)` via `k=8` FFT) AND across `(11, 4)` ($\kappa = 0.3636$) — testing whether $t^*(U)$ stays bounded strictly above $c_1$ (and bounces back toward $t_{\mathrm{var}}(\kappa)$ once $\sqrt{n}\,((1+2c_1^2)7^{-\kappa})^{n/2} < 1$)!
   - Test **anisotropic** $\mathbf{t} \in [c_1, \infty)^n$ coordinate ascent on `S4` ($k=3$), `S5` ($k=4$), and `U_{8,2} x U_{(6,4)}` (confirming whether anisotropic $\mathbf{t}$ beats isotropic $t^*$ on irregular/non-VT witnesses).

3. **Probe G4-S3 (Theorem S8(c) Negative-Tail Bound on Borderline `(10, 3)` Subspaces with Small $|\mathcal{Z}(W)| \in \{2, 12\}$):**
   - On the `(10, 3)` pure-kernel codes with $1 \le |\mathcal{Z}(W)| \le 20$ (where $t^*(U) = c_1$!), test whether Theorem S8(c) at $t \in [0.56, 0.70]$ beats $\vartheta(C_7)^{10}$ strictly (or via exact $\nu(G_U; \lambda_-(t))$ on a reduced coset LP).

---

## 5. Audit Request for `@red-team` (Gen 4 Phase C)

1. Audit **Proposition S3''** (padding proof), **Theorem S7** (Anisotropic Super-Lovász Product-Kernel Deformation, exact tensor-multiplicativity, heterogeneous product `U_{8,2} x U_{(6,4)}`, and non-VT `S5` beat `119.7116 < 119.7867`), and **Theorem S8(a)–(c)** ($C_7^c$-cosine PSD region, variance curve $t_{\mathrm{var}}(\kappa) = \sqrt{(7^\kappa - 1)/2}$, and negative-tail sublevel bound).
2. Deliver Surgical Obstruction Diagnoses on the **exact Gen 4 Phase D bridge**: how to turn Theorem S8(b)'s exponential decay $\mathcal{E}_2(U; t) \to 0$ (for $t \in (c_1, t_{\mathrm{var}}(\kappa))$) into a **rigorous proof** that $t^*(U) \ge c_1 + \varepsilon_0$ (or $\nu(G_U; \lambda_-(t)) = o\big((\frac{1+2t}{1+2c_1})^n\big)$) on high-edge-distance subspaces in $\kappa \in (0.25, 0.383701]$, and identify any adversarial subspace family where $t^*(U) \to c_1$ despite $\kappa > 0.25$!
