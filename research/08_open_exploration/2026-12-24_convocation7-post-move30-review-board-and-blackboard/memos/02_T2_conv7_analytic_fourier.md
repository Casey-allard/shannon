# Chair T2 — Analytic, Fourier & Entropic Memo (Convocation 7, Paradox 1)

**Chair:** T2 (Analytic, Fourier & Entropic Theorist) · **Date:** 2026-12-24  
**Target:** Paradox 1 — All-$n$ `u_1`-Face Phase-Coherence Wall (`S1`)  
**Scope Tag (both mechanisms):** `Unrestricted Theta(C_7) < vartheta`  
**Prior-Art Status:** Checked via both `scripts/atlas_query.py` and `scripts/archive_search.py` before finalization (hits logged in §4).

---

## Executive Summary

Attacking Paradox 1 from two orthogonal angles — one **bounding phase coherence $\rho_j$ directly** when $E_{\mathrm{cond}} \to 1$, and one **bypassing $\Gamma$ entirely** via the exact physical-space fractional tiling equation $K_{u_1}^{\otimes n} f \equiv 1$ — yields two genuinely novel, all-$n$, dimension-free mechanisms:

1. **`T2-1` — Harmonic Variance-Defect & Chebyshev–Toeplitz Phase-Coherence Lock (with $R_{11}$ Dilation-Escape Partition):**
   - **Proves unconditionally (all $n$, all odd $q \ge 5$, all $p \in \mathcal{P}_n$):**
     $$\rho_j(p) \le \sqrt{\frac{1 + \rho_j^{(2)}(p)}{2}} \le \sqrt{\frac{1}{2} + \frac{2\big(1 - E_{\mathrm{cond}, j}(p)\big)}{\Gamma_j^{\mathrm{amp}}(p)}}$$
     (with sharp local constant $C_2 = 1 + \vartheta_q/q$ empirically: $1.447214$ on $\mathbb{Z}_5$, $1.473952$ on $\mathbb{Z}_7$, exact closed form proved at $\mu = \frac{1}{2}(\delta_0 + \delta_2)$), forcing **$\rho_j \le 1/\sqrt{2} = 0.707107$** as $E_{\mathrm{cond}, j} \to 1$!
   - **Proves exact linear-phase arithmetic separation (`T2-1b`):** any character $z(x) = \omega_q^{w \cdot x}$ whose squares/cubes escape $B_0^{(n-1)}$ achieves $\max \lambda_w = \lambda_1(C_5) = \mathbf{0.618034 = u_1(C_5)}$ on $C_5^n$ (allowing `C_5^2 I_5`), vs $\max \lambda_w = \lambda_1(C_7)\lambda_2(C_7) = \mathbf{0.286208 = 0.51573\,u_1(C_7)}$ for **all $n \ge 3$** on $C_7^n$ (matching `C_7^3 H_3`)!
   - **Honest gap:** `1/sqrt(2) = 0.7071` does not yet beat `u_1(C_7) = 0.5550` alone; the sharpest missing lemma (`T2-1b*`) upgrades the $R_{11}$ bound from linear characters to general $\mu_7$-valued nonlinear $z_j$ (and non-flat $p_{-j} \in \mathcal{P}_{n-1}$).

2. **`T2-2` — Exact Fractional $u_1$-Tiling ($K_{u_1}^{\otimes n} f \equiv 1$), Reversible Markov Coupling $Q$, & Entropy–Boundary-Energy Bridge (bypasses $\Gamma$ entirely):**
   - Rewrites $\mathcal{P}_n$ **exactly** (error $\le 2.22\times 10^{-16}$) as $f(x) := \vartheta^n p(x) \in [0, 1]$ with $(K_{u_1}^{\otimes n} f)(x) = 1$ $\forall x \in \mathbb{Z}_q^n$ ($\sum_x f = \vartheta^n$), where $K_{u_1}(d) = \delta_{d,0} + u_1\delta_{d,\pm 1}$.
   - Constructs the **exact symmetric, PSD, doubly-stochastic Markov coupling** $Q(x,y) := \vartheta^n p(x)p(y) K_{u_1}^{\otimes n}(x-y)$ with $S := \vartheta^n D_p^{1/2} K_{u_1}^{\otimes n} D_p^{1/2} \succeq 0$, $\operatorname{tr}(S) = \vartheta^n$, purity $\operatorname{tr}(S^2)/\vartheta^n = F_n(u_1^2)$, and component count $M(p) = \dim\ker(I - S) \le \alpha(C_q^{\boxtimes n})$.
   - **Proves unconditionally (all $n$, all odd $q \ge 5$, all $p \in \mathcal{P}_n$, verified to $\le 7.2\times 10^{-16}$):**
     $$\frac{H(p)}{n} - \ln\vartheta = \frac{H_Q(Y\mid X)}{n} - \varepsilon\ln\frac{1}{u_1} \;\le\; h_2(\varepsilon) + \varepsilon\ln(2u_1), \qquad \varepsilon := \frac{\mu(p)}{n} = \big(1 - F_n(0)\big)\,\overline{\delta}(p),$$
     which **immediately converts `||p||_2^2 <= 7^{-2n/3}` into an all-$n$ floor $\mu(p)/n \ge 0.019473 > 0$** (and shows $\mu(p)/n \to 0$ is impossible unless $H(p)/n - \ln\vartheta \to 0$ and the Markov chain $Q$ freezes into $\ge \vartheta^n$ weakly coupled components!).

---

## 1. Mechanism `T2-1`: Harmonic Variance-Defect & Chebyshev–Toeplitz Phase-Coherence Lock

### 1.1 Broken Closed Bucket & Hidden Assumption
Breaks **Buckets 22/50** (single-copy signed Galois-orbit duals $h(w) + h([2w]) + h([3w]) \ge 0$ restricted to $\{0,1\}$-valued codes $\mathbf{1}_I$) and **Bucket 21** (pure Parseval water-filling dropping $p \ge 0$), by replacing linear Galois-automorphism identities on $\widehat{\mathbf{1}_I}$ with the exact **nonlinear physical-space conditional-variance identity** $c_j^{(2m)} = (c_j^{(m)})^2/p_{-j} + v_j$ and the PSD Chebyshev–Toeplitz phase-moment matrix on **all** $p \in \mathcal{P}_n$.

### 1.2 Exact Equations & Rigorous Theorem (`T2-1a`)

For odd $q = 2m + 1 \ge 5$, $u_1 = (2\cos(\pi/q))^{-1}$, $\vartheta = q/(1+2u_1)$, let $A_{u_1} := \vartheta(I + u_1 A_{C_q}) \succeq 0$ (entrywise $\ge 0$!). Its Fourier eigenvalues are $\lambda_k = \frac{\vartheta}{q}(1 + 2u_1\cos(2\pi k/q)) \in [0, 1]$, with $\lambda_0 = 1$, $\lambda_{\pm m} = 0$, and $\operatorname{supp}(\lambda) = B_0^{(1)} = \{-(m-1),\dots,m-1\}$. Define the PSD Hilbert seminorm $\|g\|_{u_1}^2 := \langle g, A_{u_1}^{\otimes(n-1)} g \rangle = \sum_{\xi \in B_0^{(n-1)}} \lambda_\xi |\hat{g}(\xi)|^2$.

For any $p \in \mathcal{P}_n$ and coordinate $j \in [n]$, define the harmonic slices and conditional characteristic functions:
$$c_j^{(k)}(x_{-j}) := \sum_{a \in \mathbb{Z}_q} p(x_{-j}, a)\,e^{-2\pi i k a/q} = p_{-j}(x_{-j})\,\varphi_j^{(k)}(x_{-j}), \qquad \varphi_j^{(k)}(x_{-j}) := \mathbb{E}\big[e^{-2\pi i k X_j/q} \mid X_{-j} = x_{-j}\big].$$
On $\mathcal{P}_n$, because $(\xi_{-j}, k) \in B_0^{(n)} \setminus \{0\}$ for all $\xi_{-j} \in B_0^{(n-1)}$ and $k \in B_0^{(1)} \setminus \{0\}$, we have:
- Marginal identity: $p_{-j} \in \mathcal{P}_{n-1}$, hence **$A_{u_1}^{\otimes(n-1)} p_{-j} \equiv 1$** pointwise and $\|p_{-j}\|_{u_1}^2 = 1$.
- Higher-harmonic vanishing: **$\|c_j^{(k)}\|_{u_1} = 0$ for all $k \in \{1, \dots, m-1\}$** (in particular $k = 2m \equiv -1 \pmod q$ on all odd $q \ge 5$, and $k = 3m \equiv 2 \pmod 7$ on $q = 7$).
- Boundary energy: $\Gamma_j(p) = \|c_j^{(m)}\|_{u_1}^2$, $\Gamma_j^{\mathrm{amp}}(p) = \||c_j^{(m)}|\|_{u_1}^2$.

Write the unit phase $z_j(x_{-j}) := c_j^{(m)}(x_{-j})/|c_j^{(m)}(x_{-j})| = e^{i\theta_j(x_{-j})}$ (zero where $c_j^{(m)}=0$), and define the symmetric probability measure on pairs in $\mathbb{Z}_q^{n-1}$ at $\ell_\infty$-distance $\le 1$:
$$\nu_j(x, y) := \frac{|c_j^{(m)}(x)|\,|c_j^{(m)}(y)|\,A_{u_1}^{\otimes(n-1)}(x - y)}{\Gamma_j^{\mathrm{amp}}(p)}, \qquad \rho_j^{(r)}(p) := \mathbb{E}_{(x,y)\sim\nu_j}\!\big[\cos\big(r(\theta_j(x) - \theta_j(y))\big)\big] = \frac{\big\||c_j^{(m)}| z_j^r\big\|_{u_1}^2}{\Gamma_j^{\mathrm{amp}}(p)}.$$

1. **Exact $U(1)$-Dirichlet Representation:**
   $$1 - \rho_j(p) = 1 - \rho_j^{(1)}(p) = \frac{1}{2}\,\mathbb{E}_{(x,y)\sim\nu_j}\!\Big[\big|z_j(x) - z_j(y)\big|^2\Big].$$
2. **PSD Chebyshev–Toeplitz Moment Matrix:** For all $p \in \mathcal{P}_n$, the $(m+1) \times (m+1)$ symmetric Toeplitz matrix $T_{r,s}(p) := \rho_j^{(|r-s|)}(p)$ ($\rho_j^{(0)} = 1$) satisfies **$T(p) \succeq 0$**. By $\cos(2\Delta\theta) = 2\cos^2(\Delta\theta) - 1$ and Jensen:
   $$\rho_j^{(2)}(p) \ge 2\rho_j(p)^2 - 1 \qquad \Longrightarrow \qquad \rho_j(p) \le \sqrt{\frac{1 + \rho_j^{(2)}(p)}{2}}.$$
3. **Exact Local Variance-Defect Identity (Zero Approximation, No $\{0,1\}$ Hypothesis):**
   For any $\mu \in \Delta(\mathbb{Z}_q)$, $\mathbb{E}_\mu[\chi_{2m}] = (\mathbb{E}_\mu[\chi_m])^2 + \operatorname{Var}_\mu(\chi_m)$ with $|\operatorname{Var}_\mu(\chi_m)| \le 1 - |\mathbb{E}_\mu[\chi_m]|^2$. Letting $e_j(x) := p_{-j}(x)\big(1 - |\varphi_j^{(m)}(x)|^2\big) \ge 0$ (so $\sum_x e_j(x) = 1 - E_{\mathrm{cond}, j}(p)$):
   $$\Big|c_j^{(2m)}(x) - |c_j^{(m)}(x)| z_j^2(x)\Big| \le \underbrace{|v_j(x)|}_{\le\, e_j(x)} + \underbrace{\big(1 - |\varphi_j^{(m)}(x)|\big)|c_j^{(m)}(x)|}_{\le\, e_j(x)} \le C_2\, e_j(x)$$
   with **rigorous universal constant $C_2 \le 2$** (and sharp constant empirically **$C_2 = 1 + \vartheta_q/q$**: `1.447214` on $\mathbb{Z}_5$, `1.473952` on $\mathbb{Z}_7$, exact closed form verified at $\mu = \frac{1}{2}(\delta_0 + \delta_2)$: $\frac{\cos(\pi/q)-\cos(2\pi/q)}{\sin^2(\pi/q)} = 1 + \frac{\cos(\pi/q)}{1+\cos(\pi/q)} = 1 + \frac{\vartheta_q}{q}$).
4. **Dimension-Free $A_{u_1}$-Energy Bound on $e_j$:** Since $0 \le e_j(x) \le p_{-j}(x)$, $A_{u_1}^{\otimes(n-1)} \ge 0$ entrywise, and $A_{u_1}^{\otimes(n-1)} p_{-j} \equiv 1$:
   $$\|e_j\|_{u_1}^2 = \langle e_j, A_{u_1}^{\otimes(n-1)} e_j \rangle \le \langle e_j, A_{u_1}^{\otimes(n-1)} p_{-j} \rangle = \sum_x e_j(x) = 1 - E_{\mathrm{cond}, j}(p).$$
5. **Combining (2)–(4) with $\|c_j^{(2m)}\|_{u_1} = 0$ gives Theorem `T2-1a` (exact, all-$n$):**
   $$\boxed{\rho_j^{(2)}(p) \le \frac{C_2^2\,\|e_j\|_{u_1}^2}{\Gamma_j^{\mathrm{amp}}(p)} \le \frac{4\big(1 - E_{\mathrm{cond}, j}(p)\big)}{\Gamma_j^{\mathrm{amp}}(p)}, \qquad \rho_j(p) \le \sqrt{\frac{1}{2} + \frac{2\big(1 - E_{\mathrm{cond}, j}(p)\big)}{\Gamma_j^{\mathrm{amp}}(p)}}.}$$
   In particular, **whenever $E_{\mathrm{cond}, j}(p) \to 1$ with $\Gamma_j^{\mathrm{amp}}(p)$ bounded away from $0$, $\rho_j(p) \le 1/\sqrt{2} = 0.707107$ unconditionally for all $n$.**

### 1.3 Exact `C_5` vs `C_7` Dilation-Escape Partition (`T2-1b`)

When $E_{\mathrm{cond}, j} = 1$, $c_j^{(m)} = p_{-j} z_j$ with $z_j : \mathbb{Z}_q^{n-1} \to \mu_q$ obeys **both** $\|p_{-j} z_j^2\|_{u_1} = 0$ and $\|p_{-j} z_j^3\|_{u_1} = 0$ (on $C_7$, $2m \equiv -1$ and $3m \equiv 2$ are both in $B_0^{(1)}\setminus\{0\}$). Partition $B_0^{(n-1)}$ by coordinate counts $n_1(\xi) = |\{r : |\xi_r|=1\}|$, $n_2(\xi) = |\{r : |\xi_r|=2\}|$:
- $R_{00} = \{0\}$;
- $R_{10} = \{n_1 \ge 1, n_2 = 0\}$ ($2\xi \in B_0^{(n-1)}$, since $2\cdot(\pm 1) = \pm 2 \in B_0^{(1)}$);
- $R_{01} = \{n_1 = 0, n_2 \ge 1\}$ ($3\xi \in B_0^{(n-1)}$, since $3\cdot(\pm 2) \equiv \mp 1 \in B_0^{(1)}$);
- **$R_{11} = \{n_1 \ge 1, n_2 \ge 1\}$** (the *only* region where **both** $2\xi, 3\xi \notin B_0^{(n-1)}$!).

**Exact linear-phase separation (`T2-1b`):** For any linear character $z_j(x) = \omega_q^{w \cdot x}$ with $p_{-j} = \mathbf{1}/q^{n-1}$ and $\|z_j^2\|_{u_1} = \|z_j^3\|_{u_1} = 0$:
- **On $C_5^n$:** $B_0^{(1)} = \{-1, 0, 1\}$, so $n_1 \ge 1$ alone escapes under $w \mapsto 2w$, giving $\max \lambda_w = \lambda_1(C_5) = \mathbf{0.618034 = u_1(C_5)}$ (`C_5^2 I_5` achieves exact equality!).
- **On $C_7^n$ (all $n \ge 3$):** $w$ must lie in $R_{11}$, giving
  $$\max_{w \in R_{11}} \lambda_w = \lambda_1(C_7)\,\lambda_2(C_7) = 0.801938 \times 0.356896 = \mathbf{0.286208 = 0.51573\,u_1(C_7)}!$$
  (`C_7^3 H_3` achieves exact equality at $w = (1, 2)$!)

**Verified numerically (local Mac, single-threaded, `< 1 s`):**

| Law | $E_{\mathrm{cond}}$ | $\Gamma_{\mathrm{amp}}$ | $\rho_1$ | $\rho_2$ | $\sqrt{(1+\rho_2)/2}$ | `T2-1a` UB | `T` min eig |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_2_I5` | `1.00000` | `1.00000` | `0.61803` | `0.00000` | `0.70711` | `0.70711` | `0.00000` |
| `C7_3_H3` | `1.00000` | `1.00000` | `0.28621` | `0.00000` | `0.70711` | `0.70711` | `0.53691` |
| `C7_2_p2*` | `0.52141` | `0.49777` | `0.70366` | `0.25040` | `0.79070` | (loose, $E_{\mathrm{cond}}=0.52$) | `0.01907` |
| `C7_2_p2*_sym` | — | `0.23658` | `0.72451` | `0.64945` | `0.90814` | (loose) | `0.18663` |
| `C7_1_p1` | `0.30798` | `0.30798` | `1.00000` | `1.00000` | `1.00000` | `1.74007` | `0.00000` |

*(Note: `p_2*` sits at `rho_1 = 0.70366`, just `0.0034` below `1/sqrt(2)`, while `p_2*_sym` crosses `1/sqrt(2)` to `0.72451` **only** because `rho_2 = 0.64945 > 0`!)*

### 1.4 Calibration Check (`C_5^2 G1`, `W32.3`, `G_27`)
- **`C_5^2 I_5` (`G1`):** `E_cond = 1`, `rho_2 = 0`, `rho_1 = 0.61803 <= 0.70711 = 1/sqrt(2)`, `T2-1b` allows `lambda_1(C_5) = 0.618034 = u_1(C_5)`. **PASS** (tight on `T2-1b`).
- **Nonlinear keyed-flat `C_5^4`:** Every coordinate has $E_{\mathrm{cond}} = 1$, $\rho_2 = 0$, $\rho_1 = u_1(C_5) = 0.618034 \le 1/\sqrt{2}$ (and only $n_1 \ge 1$ is needed for $2\xi \notin B_0$, not $R_{11}$). **PASS.**
- **`W32.3` ($\overline{C_7}$):** `T2-1` operates strictly on $\mathcal{P}_n(C_7)$ (not $\overline{C_7}$), so it is automatically consistent with $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. **PASS (N/A to complement).**
- **Haemers `G_27` (`SRG(27, 10, 1, 5)`, $\vartheta = 9, \Theta \le 7$):** Non-circulant; the exact analog replaces $\mathbb{Z}_q$-harmonics with the eigenspaces of $A_{G_{27}}$ (eigenvalues $10, 1, -5$), where $K_{G_{27}} = I + \frac{1}{5} A_{G_{27}} \succeq 0$ is entrywise nonnegative. **Compatible.**

### 1.5 Sharpest Weakest-Lemma Falsifier (`< 10 s` local Mac) & `wick` 32c Plan
- **Weakest lemma (`Lemma T2-1b*`):** For **flat** marginal $p_{-j} = \mathbf{1}/7^{n-1}$ and **arbitrary (nonlinear)** $f: \mathbb{Z}_7^{n-1} \to \mathbb{Z}_7$ with $\|z^2\|_{u_1} = \|z^3\|_{u_1} = 0$ ($z = \omega_7^{-3f}$), does $\max \|z\|_{u_1}^2 = \lambda_1(C_7)\lambda_2(C_7) = 0.286208$ for all $n \ge 3$?
  - **Local Mac test already run (`15` multi-start SA trials on $C_7^3$, `< 2 s`):** best exact nonlinear $f: \mathbb{Z}_7^2 \to \mathbb{Z}_7$ achieved **`0.2862082642155811` = exact $\lambda_1\lambda_2$** (zero gain over `H_3`!).
  - **Next sharpest falsifier (non-flat $p_{-j}$!):** Over $(p_{-j}, f)$ with $p_{-j} \in \mathcal{P}_{n-1}$ and $p = p_{-j} \otimes \delta_f$ (i.e. $E_{\mathrm{cond}, j} = 1$, $\|p_{-j} z^2\|_{u_1} = \|p_{-j} z^3\|_{u_1} = 0$), maximize $\Gamma_j(p) = \|p_{-j} z\|_{u_1}^2$ on $C_7^3$ and $C_7^4$ (`< 10 s` local Mac on $C_7^3$, fixing $f$ and solving the exact linear feasibility LP / FFT-Dykstra PGA for $p_{-j}$). If **no** non-flat $(p_{-j}, f)$ exceeds $u_1 - c$ (even at $n=3, 4$), then coupling `T2-1a` with a quantitative version of `T2-1b*` yields a genuine all-$n$ proof of $\rho_j \le u_1 - c$ as $E_{\mathrm{cond}} \to 1$!
- **`wick` 32-core plan:** On `C_7^4, C_7^5` ($N = 2,401$ and $16,807$), sweep $\mu_7$-valued phase fields $f: \mathbb{Z}_7^{n-1} \to \mathbb{Z}_7$ represented as **`uint8` (`Z/256Z`)** arrays across all 32 cores (`CUDA_VISIBLE_DEVICES=""`), evaluating $\|p_{-j} z^k\|_{u_1}^2$ ($k=1,2,3$) via **ternary bitshift-LUT character tables + $O(N\log N)$ pure-FFT Dykstra PGA** (zero dense float matmul). Also map the exact continuous upper envelope $\Gamma_{\max}(E_{\mathrm{cond}})$ by penalizing $1 - E_{\mathrm{cond}}$.

---

## 2. Mechanism `T2-2`: Exact Fractional $u_1$-Tiling ($K_{u_1}^{\otimes n} f \equiv 1$), Reversible PSD Markov Coupling $Q$, & Entropy–Boundary-Energy Bridge

### 2.1 Broken Closed Bucket & Hidden Assumption
Breaks **Bucket 20** (`l_inf` / degree-2 Shor optimal-face collapse) and **Bucket 45** (`R_full, R_J, R_2` hitting-plane crystal kills and single-step SDPI), without using $\Gamma$ or finite-degree moment relaxations: it retains **exact pointwise physical-space positivity + exact tiling equality $K_{u_1}^{\otimes n} f \equiv 1$** and constructs an **exact reversible PSD Markov self-coupling $Q(x,y)$** whose 1-step conditional entropy identity directly links $H(p) - n\ln\vartheta$, $\mu(p)/n$, $F_n(u_1^2)$, and the graph-component count $M(p) \le \alpha(C_q^{\boxtimes n})$.

### 2.2 Exact Equations & Rigorous Theorem (`T2-2a`)

Rescale $f(x) := \vartheta^n p(x)$ and let $K_{u_1}(d) := \delta_{d,0} + u_1 \delta_{d,\pm 1}$ on $\mathbb{Z}_q$ (sum $1 + 2u_1 = q/\vartheta$). Because $p \in \mathcal{P}_n \iff \hat{p}|_{B_0^{(n)}\setminus\{0\}} = 0, \hat{p}(0)=1, p \ge 0$, and $\widehat{K_{u_1}^{\otimes n}}$ is strictly positive on $B_0^{(n)}$ and zero outside:
$$\boxed{p \in \mathcal{P}_n \quad \Longleftrightarrow \quad f : \mathbb{Z}_q^n \to [0, 1], \qquad \big(K_{u_1}^{\otimes n} f\big)(x) = 1 \;\;\forall x \in \mathbb{Z}_q^n, \qquad \sum_{x \in \mathbb{Z}_q^n} f(x) = \vartheta^n.}$$
(Verified to $\max|K_{u_1}^{\otimes n} f - 1| \le 1.56\times 10^{-13}$ on `C_5^2 I_5`, `C_7^1 p_1`, `C_7^2 p_2*`, `C_7^3 H_3`, `C_7^3 p_2* ⊗ p_1`.)

Define the **exact symmetric, PSD, doubly-stochastic Markov self-coupling** $Q$ on $\mathbb{Z}_q^n \times \mathbb{Z}_q^n$:
$$Q(x, y) := \vartheta^n p(x)\,p(y)\,K_{u_1}^{\otimes n}(x - y) = p(x)\,w_x(y - x), \qquad w_x(d) := u_1^{\|d\|_1} f(x + d) \in \Delta(\{-1,0,1\}^n).$$
Let $P(x \to y) := Q(x, y)/p(x)$ be the Markov transition kernel on $\operatorname{supp}(p)$, and let $S := D_p^{1/2} (\vartheta^n K_{u_1}^{\otimes n}) D_p^{1/2}$ be its symmetrization. Then **unconditionally for ALL $n$, ALL odd $q \ge 5$, ALL $p \in \mathcal{P}_n$**:

1. **Exact Marginals & Self-Density:** $\sum_y Q(x,y) = p(x)$ and $\sum_x Q(x,y) = p(y)$ (exact!). Its diagonal mass is $F_n(0) = \vartheta^n \|p\|_2^2 = \mathbb{E}_{x\sim p}[f(x)] \in [0, 1]$ (`||p||_2^2 <= 7^{-2n/3}` $\iff$ $\mathbb{E}_p[f] \le (\vartheta_7/7^{2/3})^n = 0.90662^n$).
2. **Exact Slope Factorization (bypassing $\Gamma$):**
   $$\varepsilon := \frac{\mu(p)}{n} = \frac{1}{n}\,\mathbb{E}_{(X,Y)\sim Q}\big[d_H(X, Y)\big] = \big(1 - F_n(0)\big)\,\overline{\delta}(p), \qquad \overline{\delta}(p) := \frac{1}{n}\,\mathbb{E}_{X\sim p,\, d\sim \tilde{w}_X}[\|d\|_1] \in \left[\frac{1}{n},\, 1\right],$$
   where $\tilde{w}_x$ is $w_x$ conditioned on $d \neq 0$.
3. **Exact Local MGF & Chernoff Tilt:**
   $$\psi_x(t) := \big(K_{u_1 e^{-t}}^{\otimes n} f\big)(x) = f(x) + \big(1 - f(x)\big)\,\mathbb{E}_{d\sim\tilde{w}_x}\!\big[e^{-t\|d\|_1}\big] \in [f(x), 1], \qquad F_n(u_1 e^{-t}) = \mathbb{E}_{x\sim p}[\psi_x(t)].$$
4. **Exact Entropy–Boundary-Energy Identity (Theorem `T2-2a`):**
   Compute $H(Q)$ two ways: $H(Q) = H(p) + H_Q(Y \mid X)$, and from $Q(x,y) = \vartheta^n p(x)p(y) u_1^{d_H(x,y)}$, $H(Q) = -n\ln\vartheta + 2H(p) + \mu(p)\ln(1/u_1)$. Equating them and applying maximum entropy on $\{-1,0,1\}^n$ under fixed mean weight $\mathbb{E}[\|d\|_1] = \varepsilon n$:
   $$\boxed{\frac{H(p)}{n} - \ln\vartheta \;=\; \frac{H_Q(Y \mid X)}{n} - \varepsilon\ln\frac{1}{u_1} \;\le\; h_2(\varepsilon) + \varepsilon\ln(2u_1), \qquad h_2(\varepsilon) := -\varepsilon\ln\varepsilon - (1-\varepsilon)\ln(1-\varepsilon).}$$
   **Immediate Corollary:** Any proof of `||p||_2^2 <= 7^{-2n/3}` (or $H_{\mathrm{gap}}(p) \ge 0.098012$) **automatically forces $\mu(p)/n \ge \varepsilon^* = \mathbf{0.019473 > 0}$ for all $n$!** Conversely, $\mu(p)/n \to 0$ is *impossible* unless $H(p)/n - \ln\vartheta \to 0$ simultaneously! Also, since $w_x(d)^2 \le u_1^{2\|d\|_1} f(x+d)$:
   $$F_n(u_1^2) \;\ge\; \mathbb{E}_{x\sim p}[\|w_x\|_2^2] \;\ge\; \exp\!\big(-n(h_2(\varepsilon) + \varepsilon\ln 2)\big).$$
5. **Exact PSD Spectral / Component-Independence Bound (`T2-2b`):**
   Because $S \succeq 0$ is similar to row-stochastic $P$, all eigenvalues obey $\lambda_i(S) \in [0, 1]$, $\operatorname{tr}(S) = \vartheta^n$, and the exact purity is $\operatorname{tr}(S^2)/\vartheta^n = F_n(u_1^2)$. Picking one vertex from each connected component of the induced subgraph $C_q^{\boxtimes n}[\operatorname{supp}(p)]$ gives an independent set of $C_q^{\boxtimes n}$, so:
   $$\boxed{M(p) := \dim\ker(I - S) \;\le\; \alpha(C_q^{\boxtimes n}), \qquad \lim_{r\to\infty}\frac{\operatorname{tr}(S^r)}{\vartheta^n} = \frac{M(p)}{\vartheta^n} \le \frac{\alpha(C_q^{\boxtimes n})}{\vartheta^n}.}$$

**Verified numerically to machine precision (local Mac, single-threaded, `< 1 s`):**

| Law | `row_err` | `id_err` | $F_0$ | $\varepsilon = \mu/n$ | $\overline{\delta}(p)$ | $H_{\mathrm{gap}}$ | $h_2(\varepsilon)+\varepsilon\ln(2u_1)$ | $H(Y|X)/n$ | $M(p)$ | $\lambda_{\min}(S)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_2_I5` | `5.6e-17` | `1.1e-16` | `1.000000` | `0.000000` | — | `0.000000` | `0.000000` | `0.000000` | `5` ($=\vartheta_5^2$) | `1.00000` |
| `C7_1_p1` | `1.7e-16` | `0.0e+00` | `0.765887` | `0.234113` | `1.000000` | `0.328376` | `0.568613` | `0.466236` | `2` | `0.04273` |
| `C7_2_p2*` | `7.7e-15` | `7.2e-16` | `0.695342` | `0.194034` | `0.636891` | `0.224005` | `0.512254` | `0.338265` | `2` | `0.01117` |
| `C7_3_H3` | `1.4e-17` | `5.0e-16` | `0.745251` | `0.254749` | `1.000000` | `0.098012` | `0.594059` | `0.248024` | `7` | `0.51573` |

*(Also checked and **immediately falsified** during exploration: pure cube-sum $\sum_{y\in\{0,1\}^n} f(y) \le 1$ fails already at $C_7^1$ with LP max `1.158834` and at $C_7^2$ with LP max `2.445042 = 1 + cos(pi/7)/cos(2pi/7)`; pure box-sum $\sum_{d\in\{-1,0,1\}^n} f(d)$ hits `u_1^{-n} = 1.801938^n$.)*

### 2.3 Calibration Check (`C_5^2 G1`, `W32.3`, `G_27`)
- **`C_5^2 I_5` (`G1`):** $S = I_5$, `M(p) = 5 = vartheta_5^2`, `eps = 0`, `H_gap = 0`, `h_2(0)+0 = 0`, exact equality in every bound. **PASS.**
- **Nonlinear keyed-flat `C_5^4`:** Exact independent set of size $25 = \vartheta_5^4$; $S = I_{25}$, `M = 25`, `eps = 0`, `H_gap = 0`. **PASS.**
- **`W32.3` ($\overline{C_7}$):** Nonnegative Lovász kernel exists on $\overline{C_7}$ with two orbit weights (distances 2 and 3), keeping $K \succeq 0, K \ge 0$ and $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$. **PASS.**
- **Haemers `G_27` (`SRG(27, 10, 1, 5)`, $\vartheta = 9, \Theta \le 7$):** $K_{G_{27}} = I + \frac{1}{5} A_{G_{27}} \succeq 0$ is exact (eigenvalues of $A_{G_{27}}$ are $10, 1, -5$; row sum $3$, $27/3 = 9 = \vartheta(G_{27})$). The component-independence theorem gives $M(p)/\vartheta(G_{27})^n \le \alpha(G_{27}^{\boxtimes n})/9^n \le (7/9)^n \to 0$, cleanly separating `G_27` from `C_5`! **PASS.**

### 2.4 Sharpest Weakest-Lemma Falsifier (`< 10 s` local Mac) & `wick` 32c Plan
- **Weakest lemma (`Lemma T2-2c` — Component-Free Spectral/Entropy Floor):** For $p \in \mathcal{P}_n(C_7)$, does **either**:
  1. $H_{\mathrm{gap}}(p) = \frac{1}{n}\mathbb{E}_{x\sim p}[H(w_x) - \mu_x\ln(1/u_1)] \ge c > 0$ hold uniformly over all $n$ (equivalently $\frac{1}{n}\mathbb{E}_p[D(w_x \| \pi_{u_1})] \le \ln\overline{\vartheta}_7 - c$), **OR**
  2. $\lambda_{\max}^{(2)}(S) / \text{mixing}$: does every $p \in \mathcal{P}_n(C_7)$ satisfy $M(p) / \vartheta_7^n \le (1 - \gamma)^n$ **and** a uniform lower bound on the per-coordinate jump entropy $H_Q(Y \mid X)/n - \varepsilon\ln(1/u_1) \ge c$ — or does there exist a *non-tensor* "quasi-crystal" in $\mathcal{P}_3, \mathcal{P}_4$ with `M(p) / vt^n` close to `1` while keeping `eps = mu/n << 0.194`?
  - **Local Mac test (`< 10 s`):** On `C_7^2` ($N=49$) and `C_7^3` ($N=343$), run pure-FFT Dykstra PGA minimizing **directly** $H_{\mathrm{gap}}(p)$ (exact convex-in-$Q$? No, concave $H(p)$ over polytope $\mathcal{P}_n$!) **and** maximizing $F_n(u_1^2) = \operatorname{tr}(S^2)/\vartheta^n$ and $\mathbb{E}_p[\|w_x\|_2^2]$; track $(M(p), \lambda_2(S), \operatorname{tr}(S^2)/\vartheta^n, H_{\mathrm{gap}}(p), \varepsilon, \overline{\delta}(p))$. Notice `C_7^3` already has `M(p) = 7` on `H_3`, `M(p) = 2` on `p_1`, `p_2*`.
  - **Also check the exact `T2-2` vs `R_phi` bridge:** Since $H(p) - n\ln\vartheta = \mathbb{E}_p[H(w_x) - \mu_x\ln(1/u_1)]$ is **exact**, test whether $H(w_x) - \mu_x\ln(1/u_1)$ lower-bounds (or dominates) `R_phi(p)` on the Phase-27/46 hitting-plane crystals!
- **`wick` 32-core plan:** On `C_7^4, C_7^5, C_7^6` ($N = 2,401; 16,807; 117,649$), compute the sparse operator $S = \vartheta^n D_p^{1/2} K_{u_1}^{\otimes n} D_p^{1/2}$ matrix-free using **`uint8` (`Z/256Z`) coordinates + ternary bitshift neighbor generation** (each point has $\le 3^n$ neighbors, evaluated directly on `supp(p)` via XOR/popcount distance masks!) and **32-core Lanczos / power-iteration** for $M(p)$, $\lambda_2(S)$, $\operatorname{tr}(S^r)/\vartheta^n$, and $H_Q(Y\mid X)/n$. Because `supp(p_2*^2 x p_1*) = 2,205` and `supp(H_3 x p_2*) = 1,029`, sparse `S` on `C_7^5` is tiny and runs in milliseconds per iteration! Also run pure-FFT Dykstra PGA minimizing $H(p)/n - \ln\vartheta$ and maximizing $F_n(u_1^2)$ (at exact $t^* = \ln(1/u_1)$) on `C_7^5, C_7^6` to test whether `p_2*`-tensor or `H_3`-tensor locks `F_n(u_1^2)` and $H_{\mathrm{gap}}$!

---

## 3. Unified Synthesis & Recommended Next Actions for Convocation 7

- **Immediate complementarity:** `T2-1` and `T2-2` pinch Paradox 1 from **opposite ends of the $E_{\mathrm{cond}}$ spectrum**:
  - When $E_{\mathrm{cond}}$ is **small** (`p_1`, `p_2*`), $H_Q(Y \mid X)/n$ and $\varepsilon = \mu/n$ are large (`0.194..0.255`) — controlled by `T2-2`.
  - When $E_{\mathrm{cond}} \to 1$ (`C_5^2 I_5`, `C_7^3 H_3`), `T2-1a` rigorously forces $\rho_j \le 1/\sqrt{2}$ (and `T2-1b` pins linear phases on $C_7$ to $\lambda_1\lambda_2 = 0.2862 < u_1 = 0.5550$).
- **Highest-leverage single follow-up (`< 10 s` Mac first, then `wick` 32c):**
  1. Test **`Lemma T2-1b*`** for **non-flat** $(p_{-j}, f)$ with $p_{-j} \in \mathcal{P}_{n-1}, E_{\mathrm{cond}, j} = 1$ on $C_7^3, C_7^4$.
  2. Test **`T2-2` exact `H_gap(p) = E_p[H(w_x) - mu_x ln(1/u_1)]/n`** against `R_phi` and `F_n(u_1^2) = tr(S^2)/vt^n` across `C_7^3..5` (and the Phase-46 `R2 < 0` hitting-plane crystals).
  3. **Concrete numeric bridge logged:** Any all-$n$ proof of `||p||_2^2 <= 7^{-2n/3}` implies **$\mu(p)/n \ge 0.019473 > 0$ for all $n$** via `T2-2a`!

---

## 4. Prior-Art Search Log (`AGENTS.md` Rule 2)

All queries executed with `PYTHONDONTWRITEBYTECODE=1 python3 -B`:
- `scripts/atlas_query.py --search "u1 face entropy Renyi phase coherence uncertainty hypercontractive"` → `0` bucket(s), `0` open seam(s).
- `scripts/atlas_query.py --search "hypercontractivity Bonami Beckner Fourier majorization additive energy uncertainty"` → `0` bucket(s), `0` open seam(s).
- `scripts/atlas_query.py --bucket 20 / 21 / 25 / 41 / 45` → verified exact failure/escape clauses for Buckets 20, 21, 25, 41, 45.
- `scripts/archive_search.py "phase coherence Gamma_amp boundary energy C_5^2"` → Move 29/30 + `boolean_3wave_attack` (no variance-defect or Chebyshev–Toeplitz bound found).
- `scripts/archive_search.py "Dirichlet energy phase map U(1) dilation 2w 3w"` → Gen 9/20 `Thm W28.4` Galois-orbit sums on $\{0,1\}$ codes (explicitly distinguished and escaped by `T2-1` in §1.1).
- `scripts/archive_search.py "fractional tiling exact cover K_u1 closed neighborhood 1"` → Stage 32 `LP_tile` / soft-tile packing (no exact `Q(x,y)` reversible PSD Markov coupling or `H_gap <= h_2(eps) + eps ln(2u_1)` identity found).
- `scripts/archive_search.py "variance defect harmonic Chebyshev Toeplitz phase coherence"` → Stage 28 chiral Toeplitz PSD (`B1` barrier) & Bragg6 (no conditional-variance identity or `T(p) >= 0` phase-moment matrix found).
- `scripts/archive_search.py "R_phi slice Gram variance defect second harmonic"` → Phases 15–58 `R_phi` / `R2` (confirmed `R_phi` still unrefuted and distinct from `T2-2a`).
- `scripts/calibration_suite.py` read for exact certified constants (`VARTHETA_G27 = 9.0`, `HAEMERS_G27_UB = 7.0`, `W32_C7C_MIN = 2.109916...`, `W32_C7C_MAX = sqrt(5)`).
