# Generation 14 Phase A — Proposal (`@theorist-wild`)

**Mandate (`#206` & `#207`):**
- **Front A (Primary):** Formulate and test the **genuine 3-body spatial & bispectrum continuous-torus bound** on $(\mathbb{R}/3.5\mathbb{Z})^n$ ($u_3(x,y) \ge 0$, 3-body edge-vanishing, pinned & unpinned 3-body box-packing $g_3$, $2^n$-clique-complement PSD, bispectrum $B(\omega_1,\omega_2)$ coupled with `Thm W21.1(2)`'s half-cell odd-wraparound $F_n \in [1.073351^n, 1.156426^n]$), AND wire in **`#207`'s Fano–Galois 3-Body Bispectrum Bridge** ($x + 2y + 4z \equiv 0 \pmod 7$).
- **Front B:** Isolate the sharpest nonlinear rank-1 binary integrality constraints separating true independent sets $\mathbf{1}_S \in \{0,1\}^{7^n}$ from all 3-point PSD bispectra.
- **Standalone Verification Script:** [verify_gen14_wild.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/wild/verify_gen14_wild.py) (`0.09s`, exit 0, `-u -W error`, 1 thread, `2 GiB`).

---

## Executive Summary

| Result | Front | Tier | Headline |
| :--- | :---: | :---: | :--- |
| **`Thm W22.1` + `Prop W22.1(d)`** | Front A | **Landmark Tier 2 Permanent Barrier** | **All-$n$ closure of FULL 3-body continuous-torus box-packing + $2^n$-clique-complement PSD + bispectrum PSD + half-cell odd-wraparound $F_n$ at $\vartheta(C_7)$!** Proves analytically via exact Walsh–Hadamard / Kronecker diagonalization ($\gamma_{\mathrm{box}}(C_7) = \mathbf{0.99172555 < 1}$) that the explicit closed-form 3-point moment $y^{(n)}$ (`Thm S37(e)`, $N p = \frac{7^n}{7^n-1}\beta(\vartheta^n-1)$) satisfies NOT ONLY single-vertex $N_+$ (`Thm S37(e)`), but the strictly stronger **full $2^n$-box-clique complement PSD** $M_1(y) - \sum_{b \in \{0,1\}^n} M_1^{(s-b)}(y) \succeq 0$ (implying box-level $M_{\mathrm{comp}}^{\mathrm{box}}(p) \succeq 0$!) for ALL $n \ge 42$ (plus brute-force $n=1..3$: `+0.1676, +0.1806, +0.1933`; calibrated on $C_5$: $n \ge 21$, $C_7^c$: $n \ge 17$), ALL pinned/unpinned 3-body box-packing inequalities, AND exact closed-form $F_n(U_3)^{1/n} \in [1.092080, 1.128439] \subset [1.073351, 1.156426]$! **`Prop W22.1(d)`** gives a 5-line zero-computer proof that $\rho_{\mathrm{flat}}(u) \ge \rho_1(C_7) = 1.6920214716$ for EVERY Lovász-tight 2-point primal $u$ on $C_7^{\boxtimes n}$. |
| **`Thm W22.2`** | `#207` Bridge | **Tier 2 Structural Identity + Barrier** | **Exact Fano–Galois Continuous-Torus Box-Convolution Miracle:** Because $(b_1,b_2,b_3) \in \{0,1\}^3 \mapsto b_1+2b_2+4b_3 \pmod 7$ covers $\{1..6\}$ once and $0$ twice, $(1+\zeta_7^k)(1+\zeta_7^{2k})(1+\zeta_7^{4k}) = 8^{\delta_{k=0}}$ (**exact $+1$ with ZERO phase** for $k \neq 0$!), yielding $g_F^{\mathrm{box}} = g_F * (J_7 + I_7)^{\otimes n}$, $\widehat{g_F^{\mathrm{box}}}(\omega) = 8^{n_0(\omega)} B(\omega, 2\omega)$, exact cyclotomic Galois norm $|S|^2|B(\omega,2\omega)|^2 = N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}(\widehat{\mathbf{1}_S}(\omega)) \in \mathbb{Z}_{\ge 0}$, and exact $\times 2$-orbit localization to $\mathcal{M}_n = \{n_1,n_2,n_3 \ge 1\}$ ($n_0 \le n-3$, $\ge 512\times$ box suppression). Simultaneously proves that **linear** weighted Fano–Galois 3-body kernels + 3-pt PSD/box-packing are sealed by `Thm W22.1` (and constant $g_F \equiv M^2/7^n$ survives even $\mathcal{M}_n$-support). |
| **`Thm W22.3`** | Front B | **Landmark Tier 2 Nonlinear Separation** | **Exact $k_{\mathrm{crit}} = 3$ Rank-1 Bispectrum-Modulus Granularity Transition & Fano–Galois Variance Gap:** Proves $\sum u_k^2 = M^{k-2}\sum u_2^k \ge M^{k-2}$ for every true independent set, locating the exact threshold $k_{\mathrm{crit}}(C_7) = \frac{\log 7}{\log(7/\vartheta(C_7))} = \mathbf{2.606194} \implies \lceil k_{\mathrm{crit}}\rceil = \mathbf{3}$ where rank-1 discreteness triggers an exponential $(1.341830)^n$ separation: `Thm W22.1` has Rank-1 Deficit Ratio $\mathcal{R}_3 = \frac{\sum U_3^2}{M\sum u_2^3} = \Theta(\mathbf{0.745251^n}) \to 0$ (`0.955 -> 0.623 -> 0.339` vs **exact `1.000000`**), and Fano–Galois Variance Ratio $\frac{\operatorname{Var}(g_F)}{(M/7^n)\sum_{\omega\neq 0}\widehat{u}_2(\omega)\widehat{u}_2(2\omega)\widehat{u}_2(4\omega)}$ crashes to `0.036, 0.151, 0.092` (vs `1.000000`). Proves $B_n$-symmetrization destroys $\sum u_3^2 \ge M$ (blocking ALL convex 3-point relaxations), pinpointing **6-point ($\mathrm{Las}_3$)** / **connected 4-point ($\mathrm{Las}_2$)** or **non-convex / asymmetric rank-1** bounds! |

---

## 1. Front A — Continuous-Torus 3-Body Box-Packing, $2^n$-Clique-Complement PSD, & Half-Cell Odd-Wraparound (`Theorem W22.1`)

### 1.1 Exact 3-Body Continuous-Torus Formulation on $(\mathbb{R}/3.5\mathbb{Z})^n$

For any independent set $S \subseteq \mathbb{Z}_7^n$ of $C_7^{\boxtimes n}$ of size $M = |S|$ and its unit-cube packing indicator $g := \mathbf{1}_S * \mathbf{1}_{\{0,1\}^n} \in \{0, 1\}^{7^n}$, define the 2- and 3-point vertex correlations and box correlations:
$$u_2(x) := \frac{1}{M}\sum_a \mathbf{1}_S(a)\mathbf{1}_S(a+x), \qquad u_3(x, y) := \frac{1}{M}\sum_a \mathbf{1}_S(a)\mathbf{1}_S(a+x)\mathbf{1}_S(a+y),$$
$$\widetilde{g}_2(t) := \sum_{b \in \{0,1\}^n} u_2(t - b), \qquad \widetilde{g}_3(t_1, t_2) := \sum_{b_1, b_2 \in \{0,1\}^n} u_3(t_1 - b_1, t_2 - b_2),$$
$$g_2(t) := \frac{1}{M}\sum_s g(s)g(s+t), \qquad g_3(t_1, t_2) := \frac{1}{M}\sum_s g(s)g(s+t_1)g(s+t_2) = \sum_{b_0,b_1,b_2\in\{0,1\}^n} u_3(t_1+b_0-b_1, t_2+b_0-b_2).$$
Their 2D DFTs are the **bispectrum** $B(\omega_1, \omega_2) := \widehat{u}_3(\omega_1, \omega_2) = \frac{1}{M}\widehat{\mathbf{1}_S}(\omega_1)\widehat{\mathbf{1}_S}(\omega_2)\widehat{\mathbf{1}_S}(-\omega_1-\omega_2)$ and the **box bispectrum** $\widehat{g}_3(\omega_1, \omega_2) = \psi(\omega_1)\psi(\omega_2)\psi(-\omega_1-\omega_2) B(\omega_1, \omega_2)$, where $\psi(\omega) = \prod_{j=1}^n(1 + e^{-2\pi i \omega_j/7})$.

For any probability distribution $\pi$ over independent sets of $C_7^{\boxtimes n}$ with singleton density $p = \mathbb{E}_\pi[|S|]/7^n$, the unconditional 3-point moment $y$ obeys **strictly more** than single-vertex Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ (`Thm S37(e)`):
1. **3-Body Nonnegativity, $S_3$-Symmetry, & Edge-Vanishing:** $u_3 \ge 0$, $S_3$-invariant, vanishing whenever $x, y$, or $x-y \in E_n = \{0, \pm 1\}^n \setminus \{0\}$.
2. **Pinned & Unpinned 3-Body Box-Packing:** $\widetilde{g}_2 \in [0, 1]$ ($= 1$ on $\{0,1\}^n$), $0 \le \widetilde{g}_3(t_1, t_2) \le \min(\widetilde{g}_2(t_1), \widetilde{g}_2(t_2))$, $\widetilde{g}_3(t_1,t_2) \ge \widetilde{g}_2(t_1) + \widetilde{g}_2(t_2) - 1$, $g_3(0,0) = 2^n$, $0 \le g_3(t_1, t_2) \le \min(g_2(t_1), g_2(t_2), g_2(t_1-t_2)) \le 2^n$, and $g_3(t_1,t_2) \ge g_2(t_1)+g_2(t_2)-2^n$.
3. **Bispectrum PSD & Full $2^n$-Box-Clique Complement PSD (Strictly Stronger than Single-Vertex $N_+$!):**
   For every $s \in \mathbb{Z}_7^n$, the box $K_s := s - \{0,1\}^n$ is a $2^n$-clique, so $g(s) = \sum_{b \in \{0,1\}^n} \mathbf{1}_S(s-b) \in \{0, 1\}$ implies BOTH:
   $$M_1^{(g(s))}(y) := \sum_{b \in \{0,1\}^n} M_1^{(s-b)}(y) \;\succeq\; 0, \qquad M_1^{(1 - g(s))}(y) := M_1(y) - \sum_{b \in \{0,1\}^n} M_1^{(s-b)}(y) \;\succeq\; 0.$$
   By congruence with $\tilde{C} := \operatorname{diag}(1, C)$ (where $C_{s,a} = \mathbf{1}_{\{0,1\}^n}(s-a)$), this immediately implies the **box-level 3-point & complement-box PSD inequalities**
   $$G_3 \;\succeq\; 0, \qquad M_{\mathrm{comp}}^{\mathrm{box}}(p) \;:=\; G_2 - G_3 - \frac{p}{1 - 2^n p}(2^n\mathbf{1} - g_2)(2^n\mathbf{1} - g_2)^\top \;\succeq\; 0.$$
   *(Note: $M_1 - \sum_{v \in K} M_1^{(v)} \succeq 0$ for a $2^n$-clique $K$ is NOT implied by single-vertex $M_1 - M_1^{(v)} \succeq 0$!)*
4. **Half-Cell Odd-Wraparound Cubic Band (`Thm W21.1(2)`):**
   $F_n(U_3) := \frac{1}{2^n \cdot 7^{2n}} \sum_{\omega_1, \omega_2} \widehat{h}(\omega_1)\widehat{h}(\omega_2)\widehat{h}(-\omega_1-\omega_2) B(\omega_1, \omega_2) \in [1.073351^n, 1.156426^n]$, where $\widehat{h}(\omega) = \prod_{j=1}^n 2\cos(\pi|\omega_j|/7)$.

### 1.2 Theorem W22.1 (All-$n$ Closure of Full 3-Body Continuous-Torus Box-Packing, $2^n$-Clique-Complement PSD, & Half-Cell $F_n$)

Let $G \in \{C_7, C_5, C_7^c\}$ of order $N_1$ with Lovász value $V_1 = \vartheta(G)$, maximal 1D clique $K_1 \subset \mathbb{Z}_{N_1}$ of size $k_{\mathrm{sz}} = |K_1|$ ($K_1 = \{0,1\}$ for $C_7, C_5$; $K_1 = \{0,2,4\}$ for $C_7^c$), and `Thm S37(b),(e)`'s closed-form 3-point moment $y^{(n)}$ on $G^{\boxtimes n}$ ($N = N_1^n, V = V_1^n$, $\beta = 1/\rho_1$, $p = \beta\frac{V-1}{N-1}$, $a_1(u) = 1 - \frac{N_1}{V_1}(x_1(u) - \delta_{u=0})$). Define the 1D clique-shift Gram matrix $(G_{K_1})_{b_1, b_2} := \sum_{u \in \mathbb{Z}_{N_1}} a_1(u - b_1) a_1(u - b_2)$ ($b_1, b_2 \in K_1$) and contraction base
$$\gamma_{\mathrm{box}}(G) \;:=\; \left(\frac{V_1}{N_1}\right)^2 \lambda_{\max}(G_{K_1}).$$
Then $\gamma_{\mathrm{box}}(G) < 1$ and $k_{\mathrm{sz}} V_1 / N_1 < 1$ hold across all three graphs:
- **$C_7$:** $\gamma_{\mathrm{box}}(C_7) = \mathbf{0.99172555 < 1}$, $\frac{2\vartheta(C_7)}{7} = 0.947905 < 1$, $\beta = 0.59100905$, $1 - \beta = 0.408991$;
- **$C_5$:** $\gamma_{\mathrm{box}}(C_5) = \mathbf{0.93475242 < 1}$, $\frac{2\sqrt{5}}{5} = 0.894427 < 1$, $\beta = 0.72360680$, $1 - \beta = 0.276393$;
- **$C_7^c$:** $\gamma_{\mathrm{box}}(C_7^c) = \mathbf{0.95530769 < 1}$, $\frac{3\vartheta(C_7^c)}{7} = 0.904250 < 1$, $\beta = 0.54313395$, $1 - \beta = 0.456866$.

Consequently, for $y^{(n)}$ (which achieves $\lim_{n\to\infty}(N p)^{1/n} = \vartheta(G)$):
1. **Full $K_1^n$-Clique-Complement PSD (Vertex-Level AND Box-Level!):**
   On $\overline{K} = \mathbb{Z}_{N_1}^n \setminus K_1^n$, the Schur complement $S_{\mathrm{nb}}$ of $M_1^{(1 - g(s))}(y^{(n)})$ satisfies the closed-form zero-cancellation operator lower bound
   $$\lambda_{\min}(S_{\mathrm{nb}}) \;\ge\; (1 - \beta) \;-\; \sigma_1 \max_{x \notin K_1^n} \widetilde{g}_2(x) \;-\; \frac{\beta^2 \gamma_{\mathrm{box}}(G)^n}{1 - k_{\mathrm{sz}}^n p} \;-\; \frac{t_{01}^2}{t_{00}} \;\longrightarrow\; 1 - \beta \;>\; 0,$$
   which is **strictly positive and monotonically increasing** for **ALL $n \ge 42$ on $C_7^{\boxtimes n}$** (using exact $\max_{x \notin K} \widetilde{g}_2(x) = 0.72252093\,(2\vartheta/7)^n$; `n >= 46` with crude $(2\vartheta/7)^n$), **ALL $n \ge 21$ on $C_5^{\boxtimes n}$**, and **ALL $n \ge 17$ on $(C_7^c)^{\boxtimes n}$** (with small $n \in \{1, 2, 3\}$ directly brute-force verified strictly positive: `C_7^{1..3}: +0.1676, +0.1806, +0.1933`; `C_5^{1..3}: +0.0994, +0.0906, +0.1104`; `(C_7^c)^{1..2}: +0.3395, +0.2494`). By $\tilde{C}$-congruence, $M_{\mathrm{comp}}^{\mathrm{box}}(p) \succeq 0$ holds identically.
2. **All 2-Body & 3-Body Pinned/Unpinned Box-Packing Inequalities:**
   $\widetilde{g}_2(t) = 1$ on $K_1^n$ and $\le 0.722521\cdot(0.947905)^n < 1$ outside $K_1^n$ for all $n \ge 1$; $g_3(0,0) = 2^n$ identically; and all pinned/unpinned 3-body upper & inclusion-exclusion inequalities hold with zero violation (`<= 1.8e-15` verified on $n=1,2$ across $C_7, C_5, C_7^c$, and analytically for all $n \ge 10$ since $\frac{1}{\beta}(2\vartheta/7)^n < 1$).
3. **Exact Closed-Form Half-Cell Odd-Wraparound $F_n(U_3) \in [1.073351^n, 1.156426^n]$ (`Thm W21.1(2)`):**
   On $C_7^{\boxtimes n}$, decomposing $U_3^{(n)}$ into 8 coordinate-factorized product tensors gives
   $$F_n(U_3^{(n)}) = \frac{1}{2^n}\!\left[c_{00}^n + 3\beta\left(\frac{\vartheta}{7}\right)^n(c_{\ell 1}^n - c_{\ell a}^n) + \beta^2\left(\frac{\vartheta}{7}\right)^{2n}(c_{111}^n - 3c_{a11}^n + 3c_{aa1}^n - c_{aaa}^n)\right],$$
   whose $n$-th root climbs smoothly from `1.092080 (n=1) -> 1.095406 (n=2) -> 1.105599 (n=5) -> 1.117753 (n=10) -> 1.128424 (n=50) -> 1.128439` — strictly inside $[1.073351, 1.156426]$ for EVERY $n \ge 1$!

**Complete Proof of Theorem W22.1(1) (8 Lines):**
1. *Exact kernel on $K := K_1^n$:* For $x \in K$, $x - b$ is an edge for all $b \in K \setminus \{x\}$, so $\sum_{b \in K} U_3^{(b)}[x, y] = U_3(0, y - x) = \tilde{x}_2(y - x) = U_2[x, y]$. Thus $M_1^{(1-g(0))}(y)$ vanishes identically on all rows/columns in $K$.
2. *Decomposition on $\overline{K} = \mathbb{Z}_{N_1}^n \setminus K$:* Writing $A_{x, b} := \tilde{x}_2(x - b)$ ($x \notin K, b \in K$), $D_b := \operatorname{diag}(A_{\cdot, b})$, and $M_2(x_2^{(n)}) = \frac{V}{N} J + Q_\perp$ ($0 \preceq Q_\perp \preceq \sigma_1 I$),
   $$A_{\mathrm{nb}} = (1-\beta)I + \beta Q_\perp|_{\overline{K}} + \beta\frac{V}{N}J_{\overline{K}} - \sum_{b \in K}\left[\frac{N}{V}D_b Q_\perp|_{\overline{K}} D_b + \operatorname{diag}\!\left(A_{x,b}\!\left(1 - \frac{N}{V}A_{x,b}\right)\right)\right] - A A^\top.$$
3. *Combined $Q_\perp$ & diagonal bound:* Since $0 \le \frac{N}{V} A_{x,b} \le 1$ and $\sigma_1 > 1$, $A_{x,b}(1 + (\sigma_1 - 1)\frac{N}{V}A_{x,b}) \le \sigma_1 A_{x,b}$, so the bracketed sum is $\preceq \sigma_1 \operatorname{diag}(\widetilde{g}_2) \preceq (\sigma_1 \max_{x \notin K} \widetilde{g}_2(x)) I$.
4. *Exact centering & zero-cancellation $t_{00}$:* Write $A_{x, b} = \mu_K + R_{x, b}$ with $\mu_K = \frac{\beta(V-1)}{N - k_{\mathrm{sz}}^n}$ and $\mathbf{1}_{\overline{K}}^\top R = 0$. Setting $\bar{r} := R\mathbf{1}_K$ ($\widetilde{g}_2|_{\overline{K}} = k_{\mathrm{sz}}^n\mu_K\mathbf{1} + \bar{r}$), the exact identity $k_{\mathrm{sz}}^n \mu_K^2 + \frac{p}{1 - k_{\mathrm{sz}}^n p}(1 - k_{\mathrm{sz}}^n \mu_K)^2 \equiv p + \frac{k_{\mathrm{sz}}^n(\mu_K - p)^2}{1 - k_{\mathrm{sz}}^n p}$ yields
   $$S_{\mathrm{nb}} \succeq \big[(1-\beta) - \sigma_1\max_{x\notin K}\widetilde{g}_2(x)\big] I + t_{00} u_0 u_0^\top + t_{01}(u_0 u_1^\top + u_1 u_0^\top) - R\!\left(I_{k_{\mathrm{sz}}^n} + \frac{p}{1 - k_{\mathrm{sz}}^n p} J_{k_{\mathrm{sz}}^n}\right)\!R^\top,$$
   where $u_0 = \frac{\mathbf{1}_{\overline{K}}}{\sqrt{N-k_{\mathrm{sz}}^n}}$, $u_1 = \frac{\bar{r}}{\|\bar{r}\|}$, $t_{00} = (N-k_{\mathrm{sz}}^n)\big[\beta\frac{N-V}{N(N-1)} - \frac{k_{\mathrm{sz}}^n(\mu_K-p)^2}{1-k_{\mathrm{sz}}^n p}\big] \to \beta > 0$, and $t_{01} = -\sqrt{N-k_{\mathrm{sz}}^n}\|\bar{r}\|\frac{\mu_K - p}{1 - k_{\mathrm{sz}}^n p}$.
5. *Exact Kronecker Gram bound on $R^\top R$:* Since $K$ is a clique, $\sum_{x \in K}\tilde{x}_2(x-b_1)\tilde{x}_2(x-b_2) = \delta_{b_1=b_2}$, while $\sum_u a_1(u) = \frac{N_1}{V_1}$ forces the constant terms in $(R^\top R)_{b_1, b_2} = (\tilde{x}_2 * \tilde{x}_2)(b_1 - b_2) - \delta_{b_1=b_2} - \frac{\beta^2(V-1)^2}{N - k_{\mathrm{sz}}^n}$ to simplify identically to
   $$R^\top R \;=\; \beta^2\left(\frac{V}{N}\right)^2 G_{K_1}^{\otimes n} \;-\; \beta^2\,\frac{r_k(1 - r_{kV}) + r_{kV}(r_{kV} - r_k)}{1 - r_k}\, J_{k_{\mathrm{sz}}^n} \;\preceq\; \beta^2 \gamma_{\mathrm{box}}(G)^n I_{k_{\mathrm{sz}}^n},$$
   because $0 < r_k = (k_{\mathrm{sz}}/N_1)^n < r_{kV} = (k_{\mathrm{sz}} V_1/N_1)^n < 1$ makes the $J$-coefficient strictly negative for all $n \ge 1$!
6. *Universal operator closure:* Since $I_{k_{\mathrm{sz}}^n} + \frac{p}{1-k_{\mathrm{sz}}^n p}J_{k_{\mathrm{sz}}^n} \preceq \frac{1}{1-k_{\mathrm{sz}}^n p}I$ and $t_{00} u_0 u_0^\top + t_{01}(u_0 u_1^\top + u_1 u_0^\top) \succeq -\frac{t_{01}^2}{t_{00}} u_1 u_1^\top$ (for $t_{00} > 0$), we obtain $\lambda_{\min}(S_{\mathrm{nb}}) \ge (1-\beta) - \sigma_1\max_{x\notin K}\widetilde{g}_2(x) - \frac{\beta^2\gamma_{\mathrm{box}}^n}{1-k_{\mathrm{sz}}^n p} - \frac{t_{01}^2}{t_{00}}$, which is strictly positive and increases to $1 - \beta$ for all $n \ge n_0$. *(For $C_7$, $G_{K_1}$ is symmetric $2\times 2$, so $\mathbf{1}_{2^n}$ is an exact Walsh–Hadamard eigenvector of $R^\top R$, making $\operatorname{span}(u_0), \operatorname{span}(u_1), \operatorname{range}(R_\perp)$ pairwise mutually orthogonal and sharpening $n_0$ from $46$ to $42$.)* $\blacksquare$

### 1.3 Proposition W22.1(d) (Universal Flatness Rigidity: Why $\beta = 1/\rho_1(C_7)$ Is Optimal for All $n \ge 1$)

**Proposition W22.1(d):** For **EVERY** $n \ge 1$ and **EVERY** Lovász-tight 2-point PSD primal $u: \mathbb{Z}_7^n \to \mathbb{R}_{\ge 0}$ ($u(0)=1$, $u|_{E_n}=0$, $\widehat{u}(0)=\vartheta(C_7)^n$, $\widehat{u} \ge 0$, without assuming $B_n$-invariance or $g \le 1$):
$$\max_{x \neq 0} u(x) \;\ge\; \max_{e \in \{0, \pm 1\}^{n-1}} u(2, e) \;\ge\; \rho_1(C_7)\left(\frac{\vartheta(C_7)}{7}\right)^n \;=\; 1.6920214716\left(\frac{\vartheta(C_7)}{7}\right)^n.$$
**5-Line Proof:** Let $B_1 = I_7 + \frac{1}{2\cos(\pi/7)} A_{C_7}$ ($B_1(0,t) \ge 0$ supported on $\{0, \pm 1\}$, $\sum_t B_1(0,t) = 7/\vartheta(C_7)$, $\widehat{B}_1(\pm 3) = 0$) and set $w(x_1) := \sum_{e \in \{0,\pm 1\}^{n-1}} \big(\prod_{j=2}^n B_1(0, e_j)\big) u(x_1, e)$. Then $w(0) = 1$ and $w(\pm 1) = 0$ by edge-vanishing; its 1D DFT $\widehat{w}(k) = \frac{1}{7^{n-1}}\sum_{\omega'}\big(\prod_{j=2}^n \widehat{B}_1(\omega_j)\big)\widehat{u}(k, \omega')$ receives zero contribution from any $\omega'$ having a $\pm 3$ coordinate, so Lovász tightness ($\widehat{u}|_{\mathcal{A}_n \setminus \{0\}} \equiv 0$) forces $\widehat{w}(\pm 1) = \widehat{w}(\pm 2) = 0$ and $\widehat{w}(0) = \vartheta(C_7)$. Hence $w \equiv x_1$ identically, so $\max_{e} u(2, e) \ge (\vartheta(C_7)/7)^{n-1} x_1(2) = \rho_1(C_7)(\vartheta(C_7)/7)^n$! Verified to `< 1e-10` against $B_n$-Krawtchouk LPs for $n = 1..5$ (`[1D]`). $\blacksquare$

---

## 2. `#207` Bridge — Fano–Galois 3-Body Continuous-Torus Bispectrum (`Theorem W22.2`)

For any independent set $S \subseteq C_7^{\boxtimes n}$ ($M = |S|$), define the Fano triple convolution and its continuous-torus box lift:
$$g_F(s) := \frac{1}{M}\#\{(x,y,z) \in S^3 : x + 2y + 4z \equiv s \pmod 7\}, \qquad g_F^{\mathrm{box}}(s) := \frac{1}{M}\#\{(t_1,t_2,t_3) \in g^3 : t_1 + 2t_2 + 4t_3 \equiv s \pmod 7\}.$$

### Theorem W22.2 (Exact Fano-Box Binary-Expansion Identity, $\mathcal{M}_n$ Localization, & Weighted-Kernel Barrier)
1. **Zero-Phase Fano-Box Convolution Miracle (Unique to $C_7$ via $\mathrm{QR}_7 = \{1, 2, 4\}$):**
   Because the binary map $(b_1, b_2, b_3) \in \{0, 1\}^3 \mapsto b_1 + 2b_2 + 4b_3 \pmod 7$ hits each $r \in \{1..6\}$ once and $0$ twice (`[2,1,1,1,1,1,1]`), we have $(1 + \zeta_7^k)(1 + \zeta_7^{2k})(1 + \zeta_7^{4k}) = 1 + 7\delta_{k \equiv 0} = 8^{\delta_{k \equiv 0}}$ (**exact $+1$ with ZERO phase** for every $k \not\equiv 0 \pmod 7$!). Therefore, for every $n \ge 1$ and every $S \subseteq C_7^{\boxtimes n}$:
   $$g_F^{\mathrm{box}} \;=\; g_F * (J_7 + I_7)^{\otimes n}, \qquad \widehat{g_F}(\omega) = B(\omega, 2\omega) \in \frac{1}{M}\mathbb{Z}\!\left[\frac{1+\sqrt{-7}}{2}\right], \qquad \widehat{g_F^{\mathrm{box}}}(\omega) = 8^{n_0(\omega)} B(\omega, 2\omega),$$
   and the squared modulus is the **exact full cyclotomic Galois norm**:
   $$M^2 \, |B(\omega, 2\omega)|^2 \;=\; N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}\big(\widehat{\mathbf{1}_S}(\omega)\big) \;\in\; \mathbb{Z}_{\ge 0}.$$
2. **Exact $\times 2$-Orbit Active-Cone Localization ($\mathcal{M}_n$):**
   Multiplication by $2 \pmod 7$ cyclically permutes coordinate-type counts $(n_1, n_2, n_3) \mapsto (n_3, n_1, n_2) \mapsto (n_2, n_3, n_1)$. Hence ALL three conjugates $\{\omega, 2\omega, 4\omega\}$ lie in $\mathcal{Z}_n$ **if and only if** $\omega \in \mathcal{M}_n := \{\omega \in \mathbb{Z}_7^n : n_1(\omega) \ge 1, n_2(\omega) \ge 1, n_3(\omega) \ge 1\}$ (forcing $n \ge 3$ and $n_0(\omega) \le n - 3$, suppressing $\widehat{g_F^{\mathrm{box}}}(\omega)$ by at least $512\times$ relative to DC!). At $\rho_n = 1$, $B(\omega, 2\omega) = 0$ identically outside $\{0\} \cup \mathcal{M}_n$.
3. **Linear Weighted Fano–Galois Kernel Barrier:**
   In shift coordinates $u = y - x, v = z - x$, $x + 2y + 4z \equiv 0 \iff u \equiv -2v$, so $g_F(0) = \sum_v u_3(-2v, v)$ vanishes identically on all three forbidden subcubes $\{0,\pm 1\}^n \cup \{0,\pm 2\}^n \cup \{0,\pm 3\}^n \setminus \{0\}$ (`7^n - 3\cdot 3^n + 2` admissible shifts). Because `Thm W22.1`'s witness $U_3^{(n)}$ already satisfies 3-body edge-vanishing, all box-packing constraints, and full $2^n$-clique-complement PSD (`F_0(W22.1) = 1.0000 (n=1), 1.6311 (n=2), 2.2463 (n=3), 33.2743 = 1.031*DC (n=10)`), **NO linear weighted Fano–Galois kernel** $\sum_{u,v} W(u,v)u_3(u,v)$ coupled with 3-point PSD/box-packing beats $\vartheta(C_7)$ asymptotically — and even enforcing exact rank-1 support $\widehat{g}_F|_{\notin \{0\}\cup \mathcal{M}_n} = 0$ is satisfied by the constant distribution $g_F(s) \equiv M^2/7^n = (1.572417)^n \ge 1$.

---

## 3. Front B — Sharpest Nonlinear Rank-1 Binary Integrality Obstructions (`Theorem W22.3`)

### Theorem W22.3 (Exact $k_{\mathrm{crit}} = 3$ Bispectrum-Modulus Granularity Transition, Fano–Galois Variance Gap, & Symmetrization Barrier)

1. **Exact $k$-Point Rank-1 Parseval Identity & Sharp $k_{\mathrm{crit}} = 3$ Phase Transition:**
   For EVERY true independent set $S \subseteq \mathbb{Z}_7^n$ of size $M = |S|$ and EVERY order $k \ge 2$:
   $$\sum_{x_1, \dots, x_{k-1} \in \mathbb{Z}_7^n} u_k(x_1, \dots, x_{k-1})^2 \;=\; M^{k-2} \sum_{x \in \mathbb{Z}_7^n} u_2(x)^k \;\ge\; M^{k-2}.$$
   At $k = 3$, this is the exact 2D Parseval form of the **Pointwise Rank-1 Bispectrum-Modulus Identity** $|B(\omega_1, \omega_2)|^2 = M\,\widehat{u}_2(\omega_1)\widehat{u}_2(\omega_2)\widehat{u}_2(\omega_1+\omega_2)$:
   $$\frac{1}{7^{2n}} \sum_{\omega_1, \omega_2 \in \mathbb{Z}_7^n} |B(\omega_1, \omega_2)|^2 \;=\; \sum_{x, y \in \mathbb{Z}_7^n} u_3(x, y)^2 \;=\; M \sum_{x \in \mathbb{Z}_7^n} u_2(x)^3 \;\ge\; M.$$
   In contrast, ANY flat/bounded-density $k$-point relaxation ($u_k \le C M^{k-1}/7^{(k-1)n}$) has $\sum u_k^2 = O\big((\vartheta(C_7)^2/7)^{(k-1)n}\big) = O(1.572417^{(k-1)n})$. Comparing $(1.572417)^{k-1}$ against $\vartheta(C_7)^{k-2}$ yields the **exact critical order**:
   $$k_{\mathrm{crit}}(C_7) \;=\; \frac{\log 7}{\log(7/\vartheta(C_7))} \;=\; \mathbf{2.606194} \quad\Longrightarrow\quad \lceil k_{\mathrm{crit}}(C_7) \rceil \;=\; \mathbf{3}!$$
   *(Calibration: $k_{\mathrm{crit}}(C_5) = 2.000000$, $k_{\mathrm{crit}}(C_7^c) = 1.622590$, $k_{\mathrm{crit}}(C_7 \boxtimes C_7^c) = 2.000000$.)*
   Hence at $k = 2$ flat correlations are over-populated ($1.5724^n \gg 1$), whereas at $k = 3$ `Thm W22.1`'s Rank-1 Bispectrum Deficit Ratio $\mathcal{R}_3 := \frac{\sum U_3^2}{M \sum u_2^3}$ collapses **exponentially to zero** as $\Theta\big((\vartheta(C_7)^3/49)^n\big) = \Theta(\mathbf{0.745251^n})$ (`0.9546 -> 0.6228 -> 0.3392` on $n = 1, 2, 3$ vs **exact `1.000000`** on every true independent set!).

2. **Exact Fano–Galois Variance Identity & Non-DC Separation (Unique to $C_7^{\boxtimes n}$):**
   Restricting the pointwise rank-1 modulus identity to the Fano–Galois diagonal $(\omega, 2\omega)$ and subtracting DC yields:
   $$\operatorname{Var}_{\mathrm{tot}}(g_F) \;:=\; \sum_{s \in \mathbb{Z}_7^n} \left(g_F(s) - \frac{M^2}{7^n}\right)^2 \;=\; \frac{1}{7^n M^2} \sum_{\omega \neq 0} N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}\big(\widehat{\mathbf{1}_S}(\omega)\big) \;=\; \frac{M}{7^n} \sum_{\omega \neq 0} \widehat{u}_2(\omega)\,\widehat{u}_2(2\omega)\,\widehat{u}_2(4\omega).$$
   Verified exact to `< 1e-11` across `S_1, S_2, S_2 x S_1, S_2 x S_2`, whereas on `Thm W22.1` the variance ratio crashes immediately to `0.0359 (n=1)`, `0.1511 (n=2)`, `0.0923 (n=3)`! At $\rho_n = 1$, the entire non-DC Fano variance localizes to integer cyclotomic norms on $\omega \in \mathcal{M}_n$.

3. **Symmetrization-Collapse Barrier & Higher-Order Lift Requirement:**
   Because $u_3 \mapsto \sum_{x,y} u_3(x,y)^2$ is strictly convex, averaging $u_3^{(S)}$ over $B_n$ destroys $\sum u_3^2 \ge M \sum u_2^3$ (explicitly verified in `[2D]`: on $C_5^{\boxtimes 2}$, $\sum U_3^2$ drops `25.00 -> 13.00`; on $C_7^{\boxtimes 2}$ `S_2`, $\sum U_3^2$ drops `26.62 -> 16.7500 < 17.6050 = M sum(u_2_bar^3)`). Thus **NO convex 3-point relaxation can enforce the $k=3$ granularity obstruction**; linearizing $K_{d_1,d_2}^2 \ge K_{d_1,d_2}$ for triple-shift counts $K_{d_1,d_2} = M u_3(d_1,d_2) \in \mathbb{Z}_{\ge 0}$ (mean $0.7453^n \ll 1$) requires **6-point ($\mathrm{Las}_3$)** moments, while **connected 4-point ($\mathrm{Las}_2$)** moments linearize 2-shift additive energy $E(S)$ and escape `Thm W22.1`.

---

## 4. Phase B Numerical Probe Specs for `@oracle-coder` (`W14-P1`, `W14-P2`)

1. **`W14-P1` (Higher-$n$ $2^n$-Clique-Complement PSD Certification & Gate Calibration for `Thm W22.1`):**
   - **(a)** Directly verify `Thm W22.1`'s full $2^n$-box-clique complement matrix $S_{\mathrm{nb}} \succeq 0$ at **$n = 4$** (`2,385 x 2,385` dense `eigvalsh` or Lanczos) and **$n = 5$** (`16,775 x 16,775` matrix-free Lanczos) on $C_7^{\boxtimes n}$, confirming monotonic climb $\lambda_{\min}(S_{\mathrm{nb}}) \nearrow 1 - \beta = +0.408991$ across the bridge between Phase A's brute-force $n = 1..3$ (`+0.1676, +0.1806, +0.1933`) and analytic $n \ge 42$.
   - **(b)** Verify `Thm W22.1` on $C_7 \boxtimes C_7^c$ (`49`v, maximal clique $K_6$ or $K_7$ — report exact $\omega(C_7 \boxtimes C_7^c)$ and $\lambda_{\min}(S_{\mathrm{nb}})$!) and compare the exact optimal 3-point SDP value on $C_7^{\boxtimes 1}, C_7^{\boxtimes 2}$ with vs without full $2^n$-box-clique complement PSD + $F_n \in [1.073351^n, 1.156426^n]$.

2. **`W14-P2` (`#207` Fano–Galois Triple Census, Fano-Box Convolution, & Rank-1 Bispectrum Deficit on $S_1 \dots S_5, V_5, S_{10}$):**
   - **(a) Exact Fano–Galois Census (`#207`):** Compute exact $\#\{(x,y,z)\in S^3 : x+2y+4z \equiv 0 \pmod 7\}$, $g_F(0)$, $g_F^{\mathrm{box}}(0)$, the exact $\mathrm{DC} / \mathcal{M}_n / \mathcal{A}_n$-hit bispectrum split of $B(\omega, 2\omega)$, and the exact Fano–Galois Variance Identity (`Var(g_F) == (M/7^n) sum u2_hat(w)u2_hat(2w)u2_hat(4w)`) plus Galois-norm integrality on **$S_1(3), S_2(10), S_3(33), S_4(108), S_5(367)$, and linear code $V_5(343)$** (plus `S_{10}(134,753)` Fano triple count via fast hash lookup `z = (-4^{-1}(x+2y)) mod 7` or sampled slice!).
   - **(b) Exact Rank-1 Deficit & $B_n$-Symmetrization Collapse (`Thm W22.3`):** Compute $M \sum u_2^3$ vs flat $M^4/7^{2n}$ and $B_n$-symmetrized collapse ratios across $S_1..S_5, V_5$ (and $C_5^{\boxtimes 2}, C_7 \boxtimes C_7^c$), verifying the `k_crit = 3` exponential separation cleanly!
