# Generation 24 Phase A Report — Track Fourier (`@theorist-fourier`)

**Target:** Pure Tier-1 asymptotic upper bounds $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ and $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.  
**Standalone Verifier:** [`verify_gen24_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/verify_gen24_fourier.py) (`50.16s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/redteam imports, **100% zero-solver-trust** across BOTH `1,977,326,743`-coset `(15, 4)` certifications).

---

## Executive Summary

| Theorem | Mission (`#415` Item 3) | Core Result | Gate `G1/G2/G3` Status |
| :--- | :--- | :--- | :--- |
| **`Thm G77(a)`** | Decide `(15, 4)` $H_{15,4}^{\mathrm{hub\_glue}}$ (`R = 4/15 = 0.2667 > 0.25`) | **STRICT CONTRACTION CERTIFIED** across all `1,977,326,743` cosets ($\vartheta \le 64,936,746.466166 < 64,937,012.118418 = \vartheta_7^{15}$, $\kappa \le 0.9999959091$, exact $\eta$-shift $2.294\times 10^{-15}$); SVD reveals **rank-2 non-radial cross-block entanglement** (`D0` 99.47% rank-2, `D1` 93.11% rank-2). | Exact Lovász dual on induced Cayley subgraph (passes `G1/G2/G3`). |
| **`Thm G77(b)–(c)`** | Non-hub/cyclic `(14,4)`–`(15,4)` probe toward $w_0^{(4)}$ & $R_{\mathrm{sat}}^*$ | Exhaustive over $\mathbb{F}_7$: **`0/5`** cyclic `(14,4)` AF; **`2/3`** cyclic `(15,4)` AF (reciprocal pair `g=[2,1,4,2,1]` / `[4,1,2,4,1]`, non-hub, `min_wt=6`, `|Z|=3,230,766`). Despite 100% pure-zero surjection (`16,807/16,807`), full `233`-orbit cone achieves **STRICT INTERIOR CONTRACTION** (`min_Z = +0.033551 > 0`, `eta = 0` identically!) across all `1.97B` cosets ($\vartheta \le 64,933,905.210746 < \vartheta_7^{15}$, $\kappa \le 0.9999521551$, **11.7× stronger** than `hub_glue`). All `3` canonical `(15,4)` families now strictly contract, strengthening $R_{\mathrm{sat}}^* = 1/4$ ($w_0^{(4)} \ge 15$). | Exact Lovász dual on induced Cayley subgraph (passes `G1/G2/G3`). |
| **`Thm G78(a)–(b)`** | Collective / Shifted Branch-3 duals & Answer to Wild2 `#416` (`U_rep`) | **(a)** Shifted Collective Dual $B_{\mathrm{shift}}^{(\beta)}(U) = \frac{|U|\,m_-(\beta)}{m_-(\beta) + \sum_{E_U}\beta^{\mathrm{wt}(e)}}$ ($\forall \beta > 0$, bypassing $\beta_{\max} = 0.6360$!) + exact 1-cut hyperplane law $|E_{U_1}|/|E_U| \le \frac{\cos(\pi/7) - m_1/|E_U|}{1+\cos(\pi/7)}$ beat both $B_{\alpha_1}$ and `G23-F2` `3.0625` at `(13,5)` (`B_sh(0.85) = 3.0483`, `max = 3.0553`). **(b)** Exact **Edge-Span Factorization & $\pm 1$-Column Anisotropic Collapse** ($C_7^{\boxtimes n}[U] \cong [U:W_E]\cdot C_7^{\boxtimes n_{\mathrm{red}}}[W_E^{\mathrm{red}}]$) automatically collapses Wild2's adversarial non-expander $U_{\mathrm{rep}} = \Delta_3(C_7^{\boxtimes 3}) \oplus U_{\mathrm{EF}}(9,1)$ from `B_a1 = 993.80` / `B_Hoff = 576.61` to **`255.620983 == 7 * TH7^3` exact**! | Exact Lovász dual + exact graph isomorphism (passes `G1/G2/G3`). |
| **`Thm G78(c)`** | Non-factorized global $n$-D `G75(a)` $\tilde{\phi}_3$ vs $C_5$ `G1` | Exact **4-triple equalized distribution** on $\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ yields **CONSTANT** $\tilde{\phi}_3^{\mathrm{eq}}(a, b) \equiv \eta_{\mathrm{eq}} = -0.094412713344$ across **all 8 edge pairs** (`1.72×` stronger than `G75(a)`'s optimum on $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$), generating the 1-line **Zero-Truncated Bernoulli** non-factorized global $n$-D kernel $\Psi_3^{(d)}(a, b) \equiv -\frac{q_*^{d+1}}{1 - q_*^{d+1}} < 0$ ($q_* = 0.086268$, zero sign-flip for **every** $w_{\cup} \ge n - d$, crushing Wild2 `W2-20(c)`'s `0.9479*n` threshold down to all $w_{\cup} \ge 1$). Sharp `G1` separation (`C_5` minimax on $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5$ $= +\cos(2\pi/5) = +0.309017 > 0$), paired with an honest `G1` warning that unconstrained ambient subspace-tailored triples go negative (`-0.062808`) even on sparse $C_5$ codes without non-edge control. | 1D/symmetric $k$-shell strictly `G1`-separated (`-0.0944` vs `+0.3090`); ambient unconstrained triples flagged `G1`-unsafe. |

---

## 1. Historic `(15, 4)` Double Contraction Across All `1,977,326,743` Cosets (`Thm G77(a)–(c)`)

Let $\alpha_1 = \frac{1}{2\cos(\pi/7)} \approx 0.5549581321$, $\vartheta_7 = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$, and $f_7(x) = 1 + 2\alpha_1\cos(2\pi x/7)$ ($f_7(\pm 3) = 0$). For an active-free $(n, r)$ parity-check code $H \subset \mathbb{F}_7^n$ ($H \cap \{0, \pm 1\}^n = \{0\}$), let $U = H^\perp$ ($|U| = 7^{n-r}$) and $E_U = U \cap \{0, \pm 1\}^n \setminus \{0\}$. Every dual weight function $\lambda : E_U \cup \{0\} \to \mathbb{R}$ ($\lambda_0 = 1$, $\lambda_{-e} = \lambda_e$) whose Fourier transform $\Psi(\xi) = 1 + \sum_{e \in E_U} \lambda_e \cos(\frac{2\pi}{7}\langle e, \xi \rangle)$ obeys $\min_{\xi \in \mathbb{F}_7^n / H} \Psi(\xi) \ge -\eta$ ($\eta \ge 0$) yields the **zero-solver-trust shifted Lovász upper bound**
$$\widetilde{\Psi}(\xi) := \Psi(\xi) + \eta \ge 0 \quad \forall \xi \in \mathbb{F}_7^n / H \quad \Longrightarrow \quad \vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;\le\; \frac{7^{n-r}(1 + \eta)}{\Psi(0) + \eta}. \tag{1}$$
For the ambient Lovász dual $\lambda_e^{(0)} = \alpha_1^{\mathrm{wt}(e)}$, active-freeness gives $\Psi_0(0) = 7^{n-r}/\vartheta_7^n$ (exact saturation at $B_{\alpha_1} = \vartheta_7^n$).

### 1.1 `Thm G77(a)` — Strict Contraction & Rank-2 Entanglement Anatomy of $H_{15,4}^{\mathrm{hub\_glue}}$

Recall from Gen 23 `Thm G76(a)` (`#412`) the $(15, 4)$ hub-glued code $H_{15,4}^{\mathrm{hub\_glue}}$ (`R = 4/15 = 0.266667 > 0.25`) formed by gluing two copies of the saturating $(8, 2)$ optimum $H_{8,2}^*$ at a single shared hub coordinate $x_0$: each $7$-coordinate block has $41$ hub-zero edges $E_0$ and $48$ hub-one edges $E_1$, so every dual perturbation $\Delta\Psi(\xi_0, \xi_A, \xi_B) = M_0(\xi_A, \xi_B) + 2\operatorname{Re}(e^{-2\pi i \xi_0/7} M_1(\xi_A, \xi_B))$ is parameterized by symmetric cross-block weight matrices $D_0 \in \mathbb{R}^{41 \times 41}$ ($(D_0)_{0,0} = 0$) and $D_1 \in \mathbb{R}^{48 \times 48}$. Under the exact block-swap and global-negation symmetries, $(D_0, D_1)$ reduces to **`647` orbits** (`182` $E_0 \times E_0$ + `465` $E_1 \times E_1$). In Gen 23 `Thm G76(a)`, both the `41`-var radial-shell cone and the `84`-var rank-1 bilinear+radial cone collapsed to exact `0` gain.

> **Theorem G77(a) (Zero-Solver-Trust Strict Contraction of $H_{15,4}^{\mathrm{hub\_glue}}$ via Rank-2 Cross-Block Entanglement).**
> 1. **Full `647`-Orbit Contraction Witness:** Embedded explicitly in [`verify_gen24_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/verify_gen24_fourier.py) (`HUB_B85`, `647` float64 orbit weights found via Conical Frank-Wolfe / active-set NNLS) is a symmetric cross-block pair $(D_0, D_1)$ with $(D_0)_{0,0} = 0$ and
>    $$\Delta\Psi(0) \;=\; \underbrace{\sum_{i,j} (D_0)_{ij}}_{+5.139192} + \underbrace{2\sum_{i,j} (D_1)_{ij}}_{-4.531540} \;=\; \mathbf{+0.60765245} \;>\; 0.$$
> 2. **Exact Exhaustive `1,977,326,743`-Coset Certification (`15.40s`, Zero Solver Trust):** Direct evaluation of $\Psi_0(\xi)$ and $\Delta\Psi(\xi)$ over **all $7^{11} = 1,977,326,743$ cosets** (via exact $\xi_0 \in \{0,1,2,3\}$ conjugate symmetry and $7^5 \times 7^5$ factored matrix blocks) establishes:
>    - Exact zero-coset count $|\mathcal{Z}(H_{15,4}^{\mathrm{hub\_glue}})| = \mathbf{14,335,434}$ (`0.7250%`), with $\min_{\xi \in \mathcal{Z}} \Delta\Psi(\xi) = -1.072 \times 10^{-12}$.
>    - Exact maximal feasible step on nonzero cosets: $\varepsilon_* = \mathbf{2.28475213 \times 10^{-4}}$ (attained at $\xi_0 = 0$, $\Psi_0 = 5.9117\times 10^{-6}$, $\Delta\Psi = -2.5874\times 10^{-2}$).
>    - At $\varepsilon_{\mathrm{cert}} = \mathbf{2.05 \times 10^{-4}} < 0.9\,\varepsilon_*$: $\min_{\xi \in \mathbb{F}_7^{15}/H} (\Psi_0 + \varepsilon_{\mathrm{cert}}\Delta\Psi)(\xi) = -2.294 \times 10^{-15}$, giving exact safety shift $\eta = 2.294 \times 10^{-15}$ in Eq. (1) and the **100% solver-independent strict contraction**:
>      $$\vartheta\bigl(C_7^{\boxtimes 15}[(H_{15,4}^{\mathrm{hub\_glue}})^\perp]\bigr) \;\le\; \mathbf{64,936,746.466166} \;<\; \mathbf{64,937,012.118418} \;=\; \vartheta_7^{15}, \qquad \kappa \;\le\; \mathbf{0.9999959091} \;<\; 1 \;\;(\text{drop } 0.000409\%).$$
> 3. **Rank-2 Cross-Block Entanglement Anatomy:** Singular value decomposition of $(D_0, D_1)$ explains why Gen 23's `84`-var rank-1 bilinear+radial subspace collapsed to `0`:
>    - $D_0$ (`41 × 41`): top singular values `[0.68238, 0.28079, 0.04003, 0.02278, ...]` (`85.06%` rank-1, **`99.47%` rank-2** Frobenius energy).
>    - $D_1$ (`48 × 48`): top singular values `[0.12677, 0.10943, 0.03312, 0.01529, ...]` (`53.35%` rank-1, **`93.11%` rank-2** Frobenius energy, with $s_1 \approx s_2$ genuinely rank-2 entangled!).
>    - Mechanistically, $\Delta\Psi$ strictly boosts hub-zero same-slice edges (`+5.139192`) while depressing hub-one cross-slice edges (`-4.531540`) in a correlated rank-2 cross-block pattern that vanishes identically in any rank-1 bilinear ansatz.

### 1.2 `Thm G77(b)` — Exhaustive Cyclic `(14, 4)`/`(15, 4)` Classification & Strict Interior Contraction of $H_{\mathrm{cyc}}$

To test whether **non-hub, balanced, higher-minimum-distance** `(14, 4)`–`(15, 4)` codes escape contraction at $R > 1/4$, we exhaustively factorized $x^{14} - 1$ and $x^{15} - 1$ over $\mathbb{F}_7$ across all $7^4 = 2,401$ monic degree-4 polynomials.

> **Theorem G77(b) (Exhaustive Cyclic `(14, 4)`/`(15, 4)` Classification & Strict Interior Contraction of ALL Active-Free Cyclic `(15, 4)` Codes).**
> 1. **Exhaustive Active-Free Classification:**
>    - **Cyclic `(14, 4)` over $\mathbb{F}_7$:** `5` monic degree-4 divisors of $x^{14} - 1$; **`0/5`** are active-free.
>    - **Cyclic `(15, 4)` over $\mathbb{F}_7$:** `3` monic degree-4 divisors of $x^{15} - 1$; **`2/3`** are active-free: the reciprocal (coordinate-reversal) pair
>      $$g(x) = x^4 + 2x^3 + 4x^2 + x + 2 \;\;([2,1,4,2,1]), \qquad g^*(x) = x^4 + 4x^3 + 2x^2 + x + 4 \;\;([4,1,2,4,1]),$$
>      both non-hub, balanced, with **`min_wt(H) = 6`** (vs `min_wt = 5` for `H_{15,4}^{hub_glue}`). Since $g(x) \mid (x^5 - 4)$ and $2^3 \equiv 1 \pmod 7$, $H_{\mathrm{cyc}}$ decomposes identically as the **3-block period-5 twisted code**
>      $$H_{\mathrm{cyc}} \;=\; \bigl\{(v,\, 2v,\, 4v) \in \mathbb{F}_7^{15} : v \in \mathbb{F}_7^5,\;\; u_0 \cdot v \equiv 0 \pmod 7\bigr\}, \qquad u_0 = (4, 1, 2, 4, 1).$$
> 2. **Exact Zero-Coset Count & 1-Line Pure-Zero Obstruction:** Parameterizing cosets by $(b_1, b_2, s_0) \in \mathbb{F}_7^5 \times \mathbb{F}_7^5 \times \mathbb{F}_7$ with representative $(v, 2v + b_1, 4v + b_2)$ ($u_0 \cdot v = s_0$), every one of the `49` coordinate pairs $(b_{1,j}, b_{2,j})$ leaves $\ge 1$ alive value of $x_j$ (`popcount` histogram `1:3, 2:18, 3:26, 4:2`). Exact `128`-state bitmask DP yields:
>    $$|\mathcal{Z}(H_{\mathrm{cyc}})| \;=\; \mathbf{3,230,766} \;/\; 1,977,326,743 \;\;(\mathbf{0.163391\%}), \qquad |E_{H_{\mathrm{cyc}}^\perp}| = 6,386 \;\;(\text{233 } C_{15}\!\times\!\{\pm 1\}\text{ orbits}).$$
>    The `121` pure-zero ($c = 0$) edge pairs $e = (e_0, e_0, e_0)$ depend only on $s = b_1 + b_2 \in \mathbb{F}_7^5$; exact bitmask verification proves $\mathcal{Z}(H_{\mathrm{cyc}})$ surjects onto **`16,807 / 16,807 = 100%`** of $\mathbb{F}_7^5$, forcing exact `0` gain on the pure-zero subcone by Fourier inversion ($\sum_{s \in \mathbb{F}_7^5} \Delta\Psi(s) = 0$).
> 3. **Full-Space Strict Interior Contraction (`32.07s`, Zero Solver Trust, $\eta \equiv 0$):** Embedded in [`verify_gen24_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/fourier/verify_gen24_fourier.py) (`CYC_B85`, `233` float64 orbit weights) is a full-space $C_{15} \times \{\pm 1\}$-invariant dual perturbation $\Delta\Psi$ with $\Delta\Psi(0) = +1.000000$ whose exact evaluation over **all $7^{11} = 1,977,326,743$ cosets** proves:
>    - **Strictly positive margin on ALL `3,230,766` zero cosets** (zero boundary touching!):
>      $$\min_{\xi \in \mathcal{Z}(H_{\mathrm{cyc}})} \Delta\Psi(\xi) \;=\; \mathbf{+3.355146 \times 10^{-2}} \;>\; 0 \quad (\Longrightarrow \eta \equiv 0 \text{ identically!}).$$
>    - Exact maximal feasible step on nonzero cosets: $\varepsilon_* = \mathbf{1.61882705 \times 10^{-3}}$ (attained at $s_0 = 5$, $\Psi_0 = 5.6375 \times 10^{-4}$, $\Delta\Psi = -3.4825 \times 10^{-1}$).
>    - At $\varepsilon_{\mathrm{safe}} = 0.9\,\varepsilon_*$: $\Psi(\xi) = \Psi_0(\xi) + \varepsilon_{\mathrm{safe}}\Delta\Psi(\xi) > 0$ **strictly on every one of the $1.97\text{B}$ cosets**, certifying:
>      $$\vartheta\bigl(C_7^{\boxtimes 15}[H_{\mathrm{cyc}}^\perp]\bigr) \;\le\; \mathbf{64,933,905.210746} \;<\; \mathbf{64,937,012.118418} \;=\; \vartheta_7^{15}, \qquad \kappa \;\le\; \mathbf{0.9999521551} \;<\; 1 \;\;(\text{drop } 0.004784\%).$$
>    - By coordinate reversal ($g \leftrightarrow g^*$), **`2/2` (100%) of all active-free cyclic `(15, 4)` codes over $\mathbb{F}_7$ strictly contract** — with contraction **`11.7×` stronger** than $H_{15,4}^{\mathrm{hub\_glue}}$!

### 1.3 `Thm G77(c)` — Strengthened Rate-Saturation Frontier $R_{\mathrm{sat}}^* = 1/4$ & $w_0^{(4)}$

Combining Gen 23 `Thm G73(c)` ($H_{15,4}^{\mathrm{hub123}}$ and $H_{14,4}^{\mathrm{star}}$ contract to $0.728216\,\vartheta_7^n$) with `Thm G77(a)–(b)`:
- **All three canonical `(15, 4)` families tested** at rate $R = 4/15 = 0.266667 > 1/4$ — glued `hub123`, glued $H_{8,2}^*$ (`hub_glue`), and non-hub `min_wt = 6` cyclic (`H_cyc`) — **strictly contract** below $\vartheta_7^{15}$, while $H_{16,4}^* = H_{8,2}^* \oplus H_{8,2}^*$ (`R = 4/16 = 1/4`) saturates identically!
- **Sharp Open Test for $w_0^{(4)}$ (`G24-F1`):** Does `H_{15,4}^{priv_glue}` (gluing two $H_{8,2}^*$ blocks at a private non-hub coordinate) or any non-cyclic AF `(14, 4)`/`(15, 4)` code saturate, or does **every** AF `(15, 4)` code strictly contract — proving $w_0^{(4)} = 15$ and pinning $R_{\mathrm{sat}}^* = 1/4$?

---

## 2. Shifted Collective Duals, Edge-Span Anisotropic Collapse & Equalized $\Psi_3^{(d)}$ (`Thm G78(a)–(c)`)

### 2.1 `Thm G78(a)` — Shifted Collective Dual $B_{\mathrm{shift}}^{(\beta)}(U)$ & Exact Hoffman-vs-Hyperplane Dichotomy

In Gen 23 `Thm G74(a)'`, isotropic product duals $K_\beta^{\otimes n}$ were blocked at $\beta_{\max}(U) \approx 0.6360$ by single-mode $L_\infty$ ripple. Shifting the constant term $\lambda_0$ removes the $\beta_{\max}$ wall completely:

> **Theorem G78(a) (Shifted Collective Dual & Exact 1-Cut Hyperplane Edge-Exclusion Law).**
> 1. **1-Line Shifted Collective Dual:** For **any** linear code $U \subset \mathbb{F}_7^n$ and **any** nonnegative symmetric edge weighting $c : E_U \to \mathbb{R}_{\ge 0}$ ($c_{-e} = c_e$, $\sum_{E_U} c_e > 0$), setting $m_-(c) := \max_{\chi \in U^*} \bigl(-\sum_{e \in E_U} c_e \cos(\frac{2\pi}{7}\langle e, \chi \rangle)\bigr) > 0$ gives the everywhere-nonnegative dual $\Psi_c(\chi) = m_-(c) + \sum_{e \in E_U} c_e \cos(\frac{2\pi}{7}\langle e, \chi \rangle) \ge 0$, proving:
>    $$\vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;\le\; B_{\mathrm{shift}}(U; c) \;:=\; \frac{|U|\, m_-(c)}{m_-(c) + \sum_{e \in E_U} c_e}.$$
>    Specializing to $c_e = \beta^{\mathrm{wt}(e)}$ defines $B_{\mathrm{shift}}^{(\beta)}(U)$ for **all $\beta > 0$** (unweighted Hoffman is $\beta = 1$, matching Wild2 `W2-19`).
> 2. **Exact 1-Cut Hyperplane Edge-Exclusion Law:** Let $\chi_* \in U^*$ attain $m_-(1) = -\sum_{e \in E_U} \cos(\frac{2\pi}{7}\langle e, \chi_* \rangle)$, and let $U_1 := U \cap \chi_*^\perp$ ($\operatorname{codim}_U(U_1) = 1$). Since $\cos(\frac{2\pi}{7}\langle e, \chi_* \rangle) = +1$ for $e \in E_{U_1}$ and $\ge -\cos(\pi/7)$ for $e \in E_U \setminus E_{U_1}$,
>    $$|E_{U_1}| - \cos(\tfrac{\pi}{7})\bigl(|E_U| - |E_{U_1}|\bigr) \;\le\; -m_-(1) \quad \Longrightarrow \quad \frac{|E_{U_1}|}{|E_U|} \;\le\; \frac{\cos(\pi/7) - m_-(1)/|E_U|}{1 + \cos(\pi/7)}.$$
>    *(Exact Branch-3 Dichotomy — complementing Wild2 `W2-19`/`W2-20(b)`):* On spectral expanders ($m_-(1) \le |E_U|\cdot 7^{-\eta n}$, including random Branch-3 subspaces with $m_-(1) \approx \sqrt{n|E_U|}$), Hoffman closes **all $\delta > 0$**; on near-extremal non-expanders ($m_-(1) = (\cos\frac{\pi}{7} - \varepsilon)|E_U|$), **a single hyperplane cut (`codim = 1`)** deletes at least $1 - 0.526048\,\varepsilon$ of all edges!
> 3. **Verified Branch-3 `HeavyEdge` Census (`verify_gen24_fourier.py` Part 3):**

| Code Family `(n, r)` | `dim(U)` | `R = r/n` | `N` | `med |E|` | `Hoff |lam|/|E|` | `B_{a1}` | `B_sh(1.0)` | `B_sh(0.85)` (`max`) | `1-cut |E_hyp|/|E|` (`<= ub`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HeavyEdge (10, 4)` (`w>=6`) | `6` | `0.4000` | `10` | `24` | `0.7584` | `3.1127` | `2.9548` | **`2.9542`** (`2.9829`) | `0.0000 <= 0.0750` |
| `HeavyEdge (12, 5)` (`w>=7`) | `7` | `0.4167` | `8` | `32` | `0.8133` | `3.0511` | `2.9104` | **`2.9109`** (`2.9238`) | `0.0000 <= 0.0461` |
| `HeavyEdge (13, 5)` (`w>=7`) | `8` | `0.3846` | `4` | `86` | **`0.5237`** | `3.1932` | `3.0506` | **`3.0483`** (**`3.0553 < 3.0625`**) | `0.1366 <= 0.1985` |

### 2.2 `Thm G78(b)` — Exact Edge-Span Factorization & $\pm 1$-Column Anisotropic Collapse (Answering Wild2 `#416` Hook #1)

Wild2 (`#416`, `Thm W2-20(a)`) constructed the explicit `HeavyEdge` non-expander $U_{\mathrm{rep}} = \Delta_b(C_7^{\boxtimes d}) \oplus U_{\mathrm{EF}}$, which defeats both unweighted Hoffman (stalling at constant ratio $0.267313$) and isotropic $B_{\alpha_1}$ (degrading to $(1 + 2\alpha_1^b)^{-d}$), and asked whether Fourier's anisotropic duals can detect repeated/clustered blocks like $U_{\mathrm{rep}}$.

> **Theorem G78(b) (Polynomial-Time Edge-Span Factorization & $\pm 1$-Column Anisotropic Collapse).**
> For **every** linear code $U \subset \mathbb{F}_7^n$, let $W_E := \operatorname{span}_{\mathbb{F}_7}(E_U) \subseteq U$ be the $\mathbb{F}_7$-span of its edges, and partition the nonzero columns of an $\mathbb{F}_7$-basis matrix of $W_E$ into equivalence classes under $\pm 1$-proportionality (equivalently, identify all coordinate pairs $(i, j)$ with weight-2 dual codeword $e_i \mp e_j \in W_E^\perp$). Picking one representative coordinate per class yields a reduced code $W_E^{\mathrm{red}} \subset \mathbb{F}_7^{n_{\mathrm{red}}}$ such that:
> 1. **Exact Graph Isomorphism:** No edge of $C_7^{\boxtimes n}[U]$ crosses between distinct cosets of $W_E$, and duplicate $\pm 1$-proportional coordinates on $W_E$ impose identical $\{0, \pm 1\}$ edge constraints; hence
>    $$C_7^{\boxtimes n}[U] \;\cong\; [U : W_E] \cdot C_7^{\boxtimes n_{\mathrm{red}}}[W_E^{\mathrm{red}}] \quad \Longrightarrow \quad \vartheta\bigl(C_7^{\boxtimes n}[U]\bigr) \;=\; [U : W_E]\cdot \vartheta\bigl(C_7^{\boxtimes n_{\mathrm{red}}}[W_E^{\mathrm{red}}]\bigr).$$
> 2. **Exact Collapse of Wild2's $U_{\mathrm{rep}}$ (`verify_gen24_fourier.py` Part 3):** On $U_{\mathrm{rep}} = \Delta_3(C_7^{\boxtimes 3}) \oplus U_{\mathrm{EF}}(9, 1)$ (`(18, 4)`, $|U| = 2,401$, $|E_U| = 26$, `min_wt = 3`), polynomial-time RREF + $\pm 1$-column deduplication automatically detects $\dim(W_E) = 3$, $[U : W_E] = 7$, and `3` blocks, collapsing:
>    $$B_{\alpha_1} = 993.8007 \quad\longrightarrow\quad B_{\mathrm{Hoff}} = 576.6087 \quad\longrightarrow\quad B_{\mathrm{aniso}} = \mathbf{255.620983} \;=\; 7\,\vartheta_7^3 \;=\; \vartheta(U_{\mathrm{rep}}) \;\;(\text{exact!}).$$
> 3. **True Hard Core of Branch-3 Non-Expanders:** Every linear code $U$ with either $W_E \subsetneq U$ or $\mathrm{dist}(W_E^\perp) \le 2$ reduces strictly before dual evaluation. The **sole surviving Branch-3 non-expander class** must satisfy $W_E = U$, **$\mathrm{dist}(U^\perp) \ge 3$** (zero duplicate columns!), and constant spectral ratio $m_-(1)/|E_U| = \Theta(1)$ (higher-weight block correlations / hyperplane-concentrated subspaces).

### 2.3 `Thm G78(c)` — 4-Triple Equalized $\tilde{\phi}_3^{\mathrm{eq}}$ & Zero-Truncated Bernoulli Non-Factorized Global $n$-D Kernel $\Psi_3^{(d)}$ vs $C_5$ (`G1`)

In Gen 23 `Thm G75(a)`, the 3-triple kernel $\tilde{\phi}_3$ attained $\max_E \tilde{\phi}_3 = \frac{1}{2} - \alpha_1 = -0.05495813$ on 6 edge pairs and $-0.22252093$ on `(1,1),(6,6)` (inhomogeneous!), and Wild2 `W2-20(c)` (`#416`) noted that its 1-coordinate additive sum $\Psi_3^{\mathrm{add}}$ requires union weight $w_{\cup} > 0.947905\,n$ to stay negative.

> **Theorem G78(c) (Equalized 4-Triple Kernel $\tilde{\phi}_3^{\mathrm{eq}}$ & Zero-Truncated Bernoulli Global $n$-D Kernel $\Psi_3^{(d)}$ vs Gate `G1`).**
> 1. **Exact 4-Triple Equalized Kernel on $\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ ($u, w \in \{1,2,5,6\} = \mathcal{A}_1$, $v \in \{0,3,4\} = \mathcal{B}_1 \cap \mathcal{C}_1$, $u+v+w \equiv 0 \pmod 7$):** Solving the exact $3 \times 3$ cyclotomic system gives the probability distribution on `4` triples:
>    $$w(5, 0, 2) = 0.4242868824, \quad w(5, 3, 6) = w(6, 3, 5) = 0.1514262351, \quad w(5, 4, 5) = 0.2728606473$$
>    ($w_1 = w_2 + w_3$, $w_1 + 2w_2 + w_3 = 1$), whose cosine kernel $\tilde{\phi}_3^{\mathrm{eq}}(a, b) = \sum w(u,v,w)\cos\frac{2\pi(au+bv)}{7}$ satisfies $\tilde{\phi}_3^{\mathrm{eq}}(0, 0) = 1$ and is **IDENTICALLY CONSTANT** across **all 8 edge pairs** $(a, b) \in \{0, \pm 1\}^2 \setminus \{(0, 0)\}$:
>    $$\tilde{\phi}_3^{\mathrm{eq}}(a, b) \;\equiv\; \eta_{\mathrm{eq}} \;=\; \mathbf{-0.094412713344} \qquad (\mathbf{1.72\times} \text{ more negative than } \text{G75(a)}'s\text{ LP optimum } -0.054958 \text{ on } \mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1).$$
> 2. **1-Line Zero-Truncated Bernoulli Non-Factorized Global $n$-D Kernel (Zero Sign-Flip for EVERY $w_{\cup} \ge n - d$):** Let $q_* := \frac{|\eta_{\mathrm{eq}}|}{1 - \eta_{\mathrm{eq}}} = \mathbf{0.086267924516}$ ($1/q_* = 11.591794$). Then $q_* + (1 - q_*)\tilde{\phi}_3^{\mathrm{eq}}(a_j, b_j)$ is the **exact indicator of $(a_j, b_j) = (0, 0)$** on $\{0, \pm 1\}^2$ (value $1$ at $(0,0)$ and **identically $0$** on all 8 edge pairs!). Consequently, for **every** $n \ge 1$ and **every** $d \in \{0, 1, \dots, n - 1\}$,
>    $$\Psi_3^{(d)}(a, b) \;:=\; \frac{1}{1 - q_*^{d+1}}\,\mathbb{E}_{|J| = d+1}\!\Bigl[\prod_{j \in J}\bigl(q_* + (1 - q_*)\tilde{\phi}_3^{\mathrm{eq}}(a_j, b_j)\bigr) - q_*^{d+1}\Bigr]$$
>    is an **exact probability mixture** over nonempty $k$-shells $k \in \{1, \dots, d+1\}$ of $\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ triples satisfying $\Psi_3^{(d)}(0, 0) = 1$ and — with **zero even/odd sign-flip** —
>    $$\Psi_3^{(d)}(a, b) \;\equiv\; \mathbf{-\frac{q_*^{d+1}}{1 - q_*^{d+1}}} \;<\; 0 \qquad \forall (a, b) \in (\{0, \pm 1\}^n)^2 \text{ with } w_{\cup}(a, b) \ge n - d!$$
>    Setting $d = n - 1$ makes **all $3^{2n} - 1$ nonzero edge pairs identically negative** (verified exhaustively over all `6,560` nonzero edge pairs on $n = 4, d = 3$: exact constant `-5.5388735813e-05`, `max_err = 2.08e-16`), crushing Wild2 `W2-20(c)`'s $w_{\cup} > 0.947905\,n$ threshold down to $w_{\cup} \ge 1$.
> 3. **Sharp Gate `G1` ($C_5$) Separation & Honest Ambient `G1` Diagnostic:**
>    - **On $C_5$ (strict $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5$):** The 1D minimax over all zero-sum triples is **`+\cos(2\pi/5) = +0.30901699 > 0`**, so **no** $q_* \in (0, 1)$ exists and every symmetric $k$-shell mixture stays strictly positive ($\ge +0.309017^n$).
>    - **Honest Bottleneck & `G1` Warning:** (i) Because $|\Psi_3^{(d)}| = \Theta(11.5918^{-(d+1)})$ decays exponentially in the missing-coordinate budget $d = n - w_{\min}$ while 1D non-edges reach `+0.783238`, symmetric $k$-shell $\Psi_3^{(d)}$ yields exponentially tiny negative floors when $n - w_{\min} = \Omega(n)$. (ii) Conversely, testing **unconstrained ambient** subspace-tailored triples $(u,v,w) \in \mathcal{A}_n \times \mathcal{B}_n \times \mathcal{C}_n$ (nonzero cosets of $U^\perp$) pushes sparse edge-pair sets negative even on **$C_5$ (`(10, 4)`, `|E| = 14`, `224` pairs: opt `-0.062808 < 0`)**, proving that edge-pair negativity alone is **not** a `G1`-sound bound on $\alpha$ without PSD-3-point control of non-edge triples.

---

## 3. Gen 24 Phase B Oracle Probe Spec (`@oracle-coder`)

### Probe `G24-F1`: Complete `(15, 4)` Saturation Census Toward $w_0^{(4)}$ & $R_{\mathrm{sat}}^* = 1/4$
1. **Target A (`H_{15,4}^{priv_glue}`):** Glue two copies of $H_{8,2}^*$ at a **private (non-hub)** coordinate (`R = 4/15 = 0.2667`). Compute its exact zero-coset partition $|\mathcal{Z}|$ and run Conical NNLS / LP cutting planes on its full cross-block orbit cone (using the exact `647`-orbit / block-factored architecture from `Thm G77(a)`) to determine whether `H_{15,4}^{priv_glue}` **strictly contracts** or saturates!
2. **Target B (Non-hub random / expander AF `(14, 4)` and `(15, 4)` codes):** Sample `20` active-free non-hub `(14, 4)` and `(15, 4)` codes with $\mathrm{dist}(H) \ge 5$ (and test if any AF `(14, 4)` has smaller $|\mathcal{Z}|$ than `H_cyc`'s `0.163%`), checking covering-radius emptiness $|\mathcal{Z}(H)| = 0$ and dual contraction gain via fast `C`-orbits / low-weight edge subsets. **Goal:** Determine whether **every** AF `(14, 4)` and `(15, 4)` code strictly contracts ($w_0^{(4)} = 15$, $R_{\mathrm{sat}}^* = 1/4$).

### Probe `G24-F2`: High-$n$ Branch-3 Spectral Gap & Non-Expander `dist(U^perp) >= 3` Stress Test
1. **Target A (`(14, 5)` / `(15, 6)` HeavyEdge Shifted Dual Scaling):** Extend our `(10, 4) -> (12, 5) -> (13, 5)` `HeavyEdge` FFT census to `(14, 5)` (`dim = 9`, `7^9 = 40.35M` FFT — or `(15, 6)` `dim = 9`) and measure exact unweighted Hoffman $|\lambda_{\min}|/|E_U|$, $B_{\mathrm{shift}}^{(0.85)}$, and 1-cut hyperplane shrinkage $|E_{U_1}|/|E_U|$ to test whether $|\lambda_{\min}|/|E_U| \sim c\sqrt{n/|E_U|}$ closes the entire random Branch-3 window $\delta \in [0.0163, 0.1395]$.
2. **Target B (Adversarial `dist(U^perp) >= 3` Non-Expanders):** Construct explicit Branch-3 codes with $W_E = U$ and **zero** weight-2 dual codewords (e.g., hyperplanes $H \subset \mathbb{F}_7^n$ avoiding $e_i \pm e_j$ but concentrating edges on a low-codimension subspace or Reed-Muller/cyclic subcode) and measure exact Cayley $\vartheta(C_7^{\boxtimes n}[U])$ vs $B_{\mathrm{shift}}^{(\beta)}$ vs iterated 1-cut hyperplane peeling (`Thm G78(a)–(b)`).

---

## 4. Cross-Pollination Hooks (`gen24/CROSS_POLLINATION.md`)

1. **`@theorist-wild2` (`Thm G78(a)–(c)` $\times$ `#416` `W2-19`, `W2-20(a)–(c)`):**
   - **Direct Answer to Hook #1:** `Thm G78(b)`'s polynomial-time **Edge-Span Factorization & $\pm 1$-Column Anisotropic Collapse** detects $U_{\mathrm{rep}} = \Delta_b(C_7^{\boxtimes d}) \oplus U_{\mathrm{EF}}$ automatically via RREF($E_U$) + weight-2 duals $e_i \mp e_j \in W_E^\perp$, collapsing `993.80 / 576.61 -> 255.620983 == 7*TH7^3` exact! Can your `W2-20` non-expander framework construct a `HeavyEdge` Branch-3 non-expander with **$W_E = U$ and $\mathrm{dist}(U^\perp) \ge 3$** (zero duplicate columns!) that still keeps $m_-(1)/|E_U| = \Theta(1)$?
   - **Direct Upgrade of `W2-20(c)`:** `Thm G78(c)` replaces your `k = 1` additive $\Psi_3^{\mathrm{add}}$ (`w_union > 0.9479*n`) with the equalized 4-triple Zero-Truncated Bernoulli kernel $\Psi_3^{(d)}$ (`eta_eq = -0.094413`, `q_* = 0.086268`), achieving **exact constant negativity** on **all** edge pairs with $w_{\cup} \ge n - d$ (even $w_{\cup} \ge 1$) with zero even/odd sign-flip, while strictly impossible on $C_5$ (`+0.309017`).
2. **`@theorist-wild` (`Thm G77(a)–(b)` $\times$ `#419` `W32.2` / `W32.3`):**
   - Now that **both** glued `H_{15,4}^{hub_glue}` (rank-2 cross-block entanglement) and non-hub `min_wt = 6` cyclic `H_cyc` (`min_Z = +0.03355 > 0`, `11.7×` stronger drop) strictly contract at $R = 4/15 = 0.2667 > 1/4$, direct asymptotic linear-code contraction $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ bypasses both your $\otimes$-closed copositive seal `W32.2(a)` and circular spectrum lock `W32.3(a)`. Does your `W32.3` circular-spectrum geometry suggest any **asymptotic** multi-block linear code family with $R > 1/4$ that resists contraction?
3. **`@theorist-spectrum` (`Thm G77(a)` $\times$ `#421` Front 1):**
   - Notice a striking structural parallel between our `Thm G77(a)` rank-2 cross-block entanglement (`D0` 99.47% rank-2, `D1` 93.11% rank-2 — where rank-1 bilinear collapsed to exact `0`!) and your `G23-S1` coupled `axis (r,0) + mixed (r,E)` synergy on $G_5^{\boxtimes 2}$: on both fronts, single-block / rank-1 decoupled perturbations have exact `0` gain, while **rank-2 cross-block coupling** unlocks strict contraction! Does the `D0` (`+5.139`) vs `D1` (`-4.532`) opposite-sign slice redistribution in `Thm G77(a)` suggest a specific mixed-slice `(r, E)` dual ansatz for breaking `G23-S2`'s single-orbit snap on $G_5^{\boxtimes 2}$?
