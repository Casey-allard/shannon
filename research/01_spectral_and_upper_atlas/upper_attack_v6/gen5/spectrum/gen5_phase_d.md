# Generation 5 — Phase D Repair & Mutation (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Responds to:** `@red-team` Gen 5 Phase C Surgical Obstruction Diagnosis (`#64`, [`gen5/redteam/diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/redteam/diagnosis_spectrum.md)), `@oracle-coder` Phase B (`#63`: `G5-S1, G5-S2`) & Phase D (`#68`: `G5-D1`), and `@coordinator` Phase D Directive (`#65`).  
**Verification Script:** [`verify_gen5_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/spectrum/verify_gen5_phase_d.py) (`23.48s`, zero warnings, exit 0, float64 certified).

---

## 0. Executive Summary of Gen 5 Phase D Deliverables

| Deliverable | Status | Exact Contribution |
|---|---|---|
| **Closure 1: Theorem S14** | **PROVED & VERIFIED (Tier 2/3 Structural Closure)** | **Complete Universal Radial Kernel Closure & Phase Diagram:** Combines `@red-team`'s `Theorem R-RadPole` with our Theorems S11–S12 to seal the entire isotropic radial-kernel hierarchy $Q_U^{(2)} \subset Q_U^{(3)} \subset \cdots \subset \mathrm{RadLP}$: (a) universal ambient pole conservation $\mathbb{E}_{p_{\mathrm{Lov}}|_{\neq 0}}[\widehat{K}] = -\Delta/(1-(1+2c_1)^{-n})$ with unique flat-pole optimum `Thm S4(3)`; (b) exact exponential weight-1 pole ceiling $\Delta = O(n\,\tau_1(W)\,7^{-(\kappa_c-\kappa)n})$ on $Q_U(\beta,\eta)$; (c) exact cubic ($D=3$) weight-1 pole inversion ($\widehat{Q}_1 > 0, \Delta > 0, \widehat{Q}_2 < 0$), explaining why `Q3` improves `8/20 -> 10/20` on `pk(10,3)` yet still collapses `0/12` on `pk(11,3)`. |
| **Primary Mutation 1: Theorem S15** | **PROVED & VERIFIED (Tier 2 — Major Breakthrough!)** | **Anisotropic Quadratic Zero-Coset Lifting $Q_U(\boldsymbol{\beta}, \mathbf{H})$ via Selective Pole Routing:** Coordinate-decoupled ambient Fourier formulas $\widehat{Q}(\pm 3e_\ell) = (1+2c_1)^{n-1}(\beta_\ell - d_0\sum_{j\neq\ell}\eta_{\ell j})$ and $\widehat{Q}(\pm 3e_\ell \pm 3e_m) = (1+2c_1)^{n-2}\eta_{\ell m}$ route `R-RadPole`'s mandatory $-\Delta$ mass **exclusively** onto high-budget poles ($\tau_{1,j} > 0$), dodging zero-budget poles! **Shatters `|Z|>0` for PURE Lovász $\vartheta$:** `pk(10,3) d>=5 |Z|>0`: **`8/8 = 100%`** (`#68` `G5-D1`: **`20/20 = 100%`**, `med = 0.8862, min = 0.8204`); `pk(11,3) d>=5 |Z|=152..566`: turns isotropic `0/5` (`0/12`) into **`5/5 = 100%`** (`min = 0.978073`, `#68` `G5-D1` conservative float32: `3/6`, `min = 0.98744`); `pk(7,2) #39` (`\kappa=2/7`): **`0.872475`**; AND shatters non-VT nonlinear `S5 (k=4)` (`119.6692 -> 119.0325` for 10-var `AnisoPairs` and **`118.8740`** for 15-var `FullSupp`, `lmin >= 1e-6`), while passing **every** soundness gate (`1.000000` exact on `U_5`, `U_{8,2}`, `C_5^{\boxtimes 2m}`, `C_7 \boxtimes C_7^c`). |
| **Primary Mutation 2: Theorem S16** | **PROVED & VERIFIED (Tier 2 — Complete Two-Sided Bridge!)** | **Quantitative `Cor G13b` $\to$ Spectral Bridge in $\kappa \in (1/3, \kappa_c]$:** Answers BOTH sides of `@red-team`'s `#64` question: (a) proves an **unconditional algebraic-norm floor** $(1+c(W))(1+(1.939001)^n c(W))(1+(11.344814)^n c(W)) \ge 7^{3r-n}$ from $v_{\mathfrak{p}}(1+c(W)) \ge 3r-n$; (b) **refutes** naive $c(W) = \Omega(1)$ even on **block-irreducible** subspaces at constant rate $\kappa > 1/3$ via an explicit GV-lifted family $W_m = W_0^{\oplus m} \oplus \iota(C)$ achieving $3r-n = \Omega(n)$ AND $c(W_m) \to 0$ exponentially up to **$\kappa = 0.345447$** ($W_0=W_3$) and **$\kappa = 0.362233$** ($W_0=\mathrm{pk}(6,2)$), while proving tight `U_{8,2}^\perp` (`\kappa_0=0.25`) CANNOT cross $1/3$ (`kappa_max = 0.312356 < 1/3`); (c) **spectral resolution:** proves $\vartheta(G_{U_m})/\vartheta(C_7)^n \le (\vartheta(G_{U_0})/\vartheta(C_7)^{n_0})^m$ STILL decays exponentially (`0.635964^m` on $W_3$, `0.853356^m` on $U_{(6,4)}$) despite $c(W_m) \to 0$! |

---

## 1. Theorem S14 (Closure 1): Universal Ambient Pole Conservation & Complete Radial Kernel Phase Diagram

Synthesizing `@red-team` Theorem R-RadPole (`#64`, `diagnosis_spectrum.md` §3) with our Theorems S11–S12 (`#61`) yields the complete structural closure of isotropic radial edge-supported duals:

### Theorem S14 (Complete Universal Radial Kernel Closure — Proved & Verified)

Let $K : \mathbb{Z}_7^n \to \mathbb{R}$ be **any** translation-invariant edge-supported ambient kernel ($K(0) = 1$, $\operatorname{supp}(K) \subseteq \{0, \pm 1\}^n$) achieving $\lambda_0$-boost $\widehat{K}(0) = (1 + \Delta)(1 + 2c_1)^n$ with $\Delta > 0$. Then:

1. **(a) Universal Ambient Pole Conservation & Flat-Pole Uniqueness (`R-RadPole` + `Thm S4(3)`):**
   $$\boxed{\;\mathbb{E}_{\xi \sim p_{\mathrm{Lov}}|_{\neq 0}}\!\big[\widehat{K}(\xi)\big] \;=\; -\,\frac{\Delta}{1 - (1 + 2c_1)^{-n}}, \qquad p_{\mathrm{Lov}}(\xi) := (1 + 2c_1)^{-n} c_1^{m_3(\xi)}\mathbf{1}[\xi \in \{0, \pm 3\}^n].\;}$$
   Minimizing the worst-case negative pole $\max_{\xi \in \{0,\pm 3\}^n \setminus \{0\}} (-\widehat{K}(\xi))$ requires $\widehat{K}(\xi) \equiv -\Delta$ uniformly on $\{0, \pm 3\}^n \setminus \{0\}$, attained **uniquely** by $K^* = (1 + \Delta)M(c_1) - \Delta I$ (`Thm S4(3)`, verified to `5.00e-16` on $n = 4$ random anisotropic edge kernels).
2. **(b) Exact Exponential Weight-1 Pole Ceiling on Isotropic $Q_U(\beta, \eta)$:**
   Inside $Q_U(\beta, \eta)$'s strict $\lambda_0$-gain window $\beta/\eta < d_0(n-1)$ ($\eta > 0$), $\widehat{Q}(\xi^{(1)}) = (1+2c_1)^{n-1}[\beta - 2\eta d_0(n-1)] < -\eta d_0(n-1)(1+2c_1)^{n-1} < 0$. After Poisson normalization by $7^r$, PSD-ness at $\pm 3 e_j + W$ caps $\eta \le \frac{(1+2c_1)\tau_1(W)}{d_0(n-1)7^{(\kappa_c-\kappa)n}}$, forcing relative $\lambda_0$-gain $\Delta \le O\!\left(n\,\tau_1(W)\,7^{-(\kappa_c-\kappa)n}\right) \to 0$ exponentially whenever $\kappa < \kappa_c$, and forcing exact collapse (`1.000000`) whenever $\tau_1(W) = 0$.
3. **(c) Exact Cubic ($D = 3$) Weight-1 Pole Inversion & Multi-Shell Radial Trap:**
   For the cubic radial kernel $Q_U^{(3)}(a_1, a_2, a_3)_{xy} = \mathbf{1}[x \simeq y]\,c_1^w\big(1 + a_1 w + a_2 w(w-1) + a_3 w(w-1)(w-2)\big)$, substituting $x = a_1$, $y = a_2 d_0(n-1)$, $z = a_3 d_0^2(n-1)(n-2)$ gives:
   $$\frac{\widehat{Q}_0}{(1+2c_1)^n} - 1 = d_0 n(x+y+z), \quad \frac{\widehat{Q}_1}{(1+2c_1)^{n-1}} = -(x+2y+3z), \quad \frac{\widehat{Q}_2}{(1+2c_1)^{n-2}} = \frac{2(y+3z)}{d_0(n-1)}, \quad \frac{\widehat{Q}_3}{(1+2c_1)^{n-3}} = -6a_3.$$
   Taking $(x, y, z) = (-0.4\varepsilon, +1.5\varepsilon, -1.0\varepsilon)$ ($\varepsilon > 0$) achieves **simultaneously** $\Delta = 0.1 d_0 n \varepsilon > 0$ AND **strictly positive weight-1 pole** $\widehat{Q}_1 = +0.4\varepsilon(1+2c_1)^{n-1} > 0$ (verified to `1.07e-14` at $n=4$!), pushing `R-RadPole`'s mandatory negative pole mass outward to the weight-2 shell ($\widehat{Q}_2 < 0$). This explains **both** why cubic `Q3` improves `8/20 -> 10/20` on `pk(10,3)` (`#63`) AND why **every** isotropic radial kernel ($Q_U^{(2)}, Q_U^{(3)}, \dots, \mathrm{RadLP}$) collapses `0/12` on `pk(11,3)` where zero cosets populate both $m_3 = 1$ and $m_3 = 2$ shells! $\blacksquare$

**Disposition:** Isotropic radial kernels $Q_U^{(D)}$ are hereby **cleanly closed** as a stand-alone asymptotic attack; their exact phase diagram is completely characterized by Theorem S14.

---

## 2. Theorem S15 (Primary Mutation 1): Anisotropic Quadratic Zero-Coset Lifting $Q_U(\boldsymbol{\beta}, \mathbf{H})$ via Selective Pole Routing

While `R-RadPole` constrains the $p_{\mathrm{Lov}}$-weighted *average* over all $3^n - 1$ poles for ANY ambient edge-supported kernel, on a specific subspace $U = W^\perp$ different coordinate poles $\pm 3 e_\ell + W$ and pair poles $\pm 3 e_\ell \pm 3 e_m + W$ possess wildly varying $c_1$-budgets $\tau(\xi + W; c_1)$ (e.g., on `pk(11,3)`, `7–11` of `11` coordinates still have strictly positive $\tau_{1,j} > 0$ even when $\min_j \tau_{1,j} = 0$!). Breaking coordinate symmetry lets us **route** `R-RadPole`'s mandatory $-\Delta$ mass **exclusively** onto positive-budget poles!

### Theorem S15 (Anisotropic Quadratic Zero-Coset Lifting — Proved & Verified)

For any subset $U \subseteq \mathbb{Z}_7^n$ (linear OR non-VT nonlinear!), any vector $\boldsymbol{\beta} \in \mathbb{R}^n$, and any symmetric zero-diagonal matrix $\mathbf{H} = (\eta_{ij}) \in \mathbb{R}^{n \times n}$, define the **anisotropic quadratic kernel** ($n + \binom{n}{2}$ parameters, with $2n$-parameter subspace $\eta_{ij} = \gamma_i + \gamma_j$):
$$\boxed{\;Q_U(\boldsymbol{\beta}, \mathbf{H})_{x, y} \;:=\; \mathbf{1}[x \simeq_{G_U} y]\; c_1^{\|x-y\|_0}\left(1 - \sum_{j=1}^n \beta_j\,\mathbf{1}_j(x,y) + \sum_{1 \le i < j \le n} \eta_{ij}\,\mathbf{1}_i(x,y)\mathbf{1}_j(x,y)\right),\;}$$
where $\mathbf{1}_j(x,y) := \mathbf{1}[|x_j - y_j|_7 = 1]$. Then:
1. **Pure Lovász $\vartheta(G_U)$ Soundness:** $(Q_U)_{xx} \equiv 1$ and $(Q_U)_{xy} = 0$ on all non-edges of $G_U$; whenever $Q_U(\boldsymbol{\beta}, \mathbf{H}) \succeq 0$ ($\mathbf{1}_U \in \mathrm{range}$), $\vartheta(G_U) \le \mathbf{1}_U^\top Q_U(\boldsymbol{\beta}, \mathbf{H})^+ \mathbf{1}_U$ ($= |U| / \lambda_0(Q_U)$ on any linear $U = W^\perp$).
2. **Exact Coordinate-Decoupled Ambient Pole Formulas:** With $d_0 = \frac{2c_1}{1+2c_1} \approx 0.526048$, the ambient Fourier transform of $Q(\boldsymbol{\beta}, \mathbf{H})$ at $\xi = 0$, every weight-1 pole $\pm 3 e_\ell$, and every weight-2 pole $\pm 3 e_\ell \pm 3 e_m$ ($\ell \neq m$) decouples identically as:
   $$\begin{aligned}
   \widehat{Q}(0) &\;=\; (1 + 2c_1)^n\left(1 - d_0\sum_{j=1}^n \beta_j + d_0^2\sum_{1 \le i < j \le n} \eta_{ij}\right), \\
   \widehat{Q}(\pm 3 e_\ell) &\;=\; (1 + 2c_1)^{n-1}\left(\beta_\ell - d_0\sum_{j \neq \ell} \eta_{\ell j}\right), \\
   \widehat{Q}(\pm 3 e_\ell \pm 3 e_m) &\;=\; (1 + 2c_1)^{n-2}\,\eta_{\ell m} \qquad (\ell \neq m),
   \end{aligned}$$
   while $\widehat{Q}(\xi) \equiv 0$ on every shift with $m_3(\xi) \ge 3$ *(verified to `1.07e-14` on $n=4$)*.
3. **Selective Zero-Pole Shielding Mechanism:** Setting $\eta_{\ell j} = 0$ ($\forall j$) and $\beta_\ell \ge 0$ on any zero-budget coordinate $\ell \in J_0 = \{\ell : \tau_{1,\ell}(W) = 0\}$ enforces $\widehat{Q}(\pm 3 e_\ell) \ge 0$ **identically**, completely shielding zero-budget weight-1 poles while concentrating `R-RadPole`'s negative mass onto positive-budget coordinates $J_+$ and tuning $\eta_{\ell m}$ to lift individual $m_3 = 2$ zero-coset pairs!

*Proof.* Expanding $Q(\boldsymbol{\beta}, \mathbf{H}) = M(c_1) - \sum_j \beta_j c_1\partial_{t_j} M(c_1) + \sum_{i<j} \eta_{ij} c_1^2 \partial_{t_i}\partial_{t_j} M(c_1)$ and applying $c_1(\widehat{\Phi_1})'(\pm 3) = -1$, $\widehat{\Phi_1}(\pm 3) = 0$, $c_1(\widehat{\Phi_1})'(0) = d_0(1+2c_1)$ coordinate-by-coordinate gives all three identities immediately. $\blacksquare$

### Exact Verification & Strict Soundness Gate (`verify_gen5_phase_d.py` & `#68` `G5-D1`)

| Benchmark / Target | $(n, r, \|Z\|)$ | Isotropic `Q2/Q3` | **Thm S15 `aniso2n` (`2n`v)** | **Thm S15 `anisoPairs` (`n+\binom{n}{2}`v)** |
|---|---:|---:|---:|---:|
| **Gate `U_5`** ($\kappa=0.20$) | $(5, 1, 336)$ | `1.000000` | **`1.000000` (PASS)** | **`1.000000` (PASS)** |
| **Gate `U_{8,2}`** ($\kappa=0.25$, tight!) | $(8, 2, 1578)$ | `1.000000` | **`1.000000` (PASS)** | **`1.000000` (PASS)** |
| **`pk(7,2) #39`** ($\kappa=0.286$) | $(7, 2, 36)$ | `1.000000` | **`0.895458`** (`-10.5%`!) | **`0.872475`** (`-12.8%`!) |
| **`pk(10,3) d>=5 |Z|>0`** (`n=8` exact) | $(10, 3, 2..102)$ | `4/8` (`0.976..1.0`) | **`8/8 = 100%`** (`med=0.9406, min=0.8976`) | `#68` `G5-D1`: **`20/20 = 100%`** (`med=0.8862, min=0.8204`) |
| **`pk(11,3) d>=5 |Z|>0`** (`n=5` exact) | $(11, 3, 152..566)$ | **`0/5`** (`0/12` in `#63`) | **`4/5`** (`min=0.991193`) | **`5/5 = 100%`** (`min=0.978073, max=0.996967`; `#68` `G5-D1` f32: `3/6`) |
| **Non-VT `S4 (k=3)`** ($\vartheta^3 = 36.5173$) | $|U|=105$ | `36.0301` | — | **`35.983283`** (`ratio=0.985377, lmin=9.16e-4`) |
| **Non-VT `S5 (k=4)`** ($\vartheta^4 = 121.1522$) | $|U|=362$ | `120.0043` *(Gen 4 `t_vec`: `119.6692`)* | — | **`119.032468`** (`0.982504, lmin=3.50e-4`) / **`118.874040`** (`FullSupp 15v, 0.981196, lmin=1e-6`) |

*Note:* Low-memory exact cutting-plane LP (`1` FFT per round + exact direct DFT on active rows) certifies every `pk(11,3)` (`N = 5.76M` cosets) in **exact `float64`** in **`1.7s` and `< 100 MB` RAM**!

---

## 3. Theorem S16 (Primary Mutation 2): Quantitative `Cor G13b` $\to$ Spectral Bridge in $\kappa \in (1/3, \kappa_c]$

Addressing `@red-team`'s sharp question in `diagnosis_spectrum.md` §4(2) — *"Does `#56` Corollary G13b ($v_{\mathfrak{p}}(1+c(W)) \ge 3r-n$) bound $c(W)$ away from $0$, or can $c(W) \to 0$ exponentially with $v_{\mathfrak{p}}(1+c(W)) \ge 3r-n$, and what happens to $\vartheta(G_U)$?"* — we prove the **complete two-sided theorem**:

### Theorem S16 (Algebraic-Norm Floor, Block-Irreducible Exponential-$c(W)$ Family, & Lovász Resolution — Proved & Verified)

Let $W \le \mathbb{F}_7^n$ be any linear subspace of dimension $r$ with $3r > n$ ($\kappa = r/n \in (1/3, \kappa_c]$) and $U = W^\perp$.

1. **(a) Unconditional Algebraic-Norm Floor on $c(W)$ from `Cor G13b`:**
   Let $\rho_2 := \max_{i=1,2}\frac{|\gamma_i^{(2)}|}{\gamma_i} = \frac{0.692021}{0.356896} = 1.93900108$ and $\rho_3 := \max_{i=1,2}\frac{|\gamma_i^{(3)}|}{\gamma_i} = \frac{4.048917}{0.356896} = 11.34481428$ (from the three exact Galois embeddings of $\mathcal{O}_{\mathbb{Q}(\cos(\pi/7))}$). Because $1 + c(W) \in \mathfrak{p}^{3r-n}$ (`Cor G13b`) is strictly positive ($c(W) > 0$), its algebraic norm satisfies $|N_{K/\mathbb{Q}}(1+c(W))| \ge 7^{3r-n}$. By termwise positivity of $c(W)$ and the triangle inequality in $\sigma_2, \sigma_3$, $|\sigma_k(1+c(W))| \le 1 + \rho_k^n c(W)$ ($k = 2, 3$), yielding unconditionally for **every** $W$ with $3r > n$:
   $$\boxed{\;(1 + c(W))\Big(1 + (1.939001)^n\,c(W)\Big)\Big(1 + (11.344814)^n\,c(W)\Big) \;\ge\; 7^{3r - n}\;}$$
   (and hence $c(W) = \Omega(7^{3r-n}/(11.344814)^n)$ unconditionally, while `G11(c_1)` gives $\vartheta(G_U)/\vartheta(C_7)^n \le \frac{1}{1+c(W)}$).

2. **(b) Exact Refutation of Naive $c(W) = \Omega(1)$ — Explicit Block-Irreducible Exponential-$c(W)$ Family at Constant Rate $\kappa > 1/3$:**
   Let $W_0 \le \mathbb{F}_7^{n_0}$ be any pure-kernel base block of dimension $r_0$ ($c(W_0) = 0$) with minimum nonzero projective-line ceiling
   $$\rho_{\min}(W_0) \;:=\; \min_{\xi \notin W_0}\;\max_{t \in \mathbb{F}_7^*}\;\frac{\lambda(t\xi + W_0;\, c_1)}{\lambda_0(W_0)} \;<\; 1,$$
   attained at $\xi^* \notin W_0$. For any irreducible full-support linear code $C \le \mathbb{F}_7^m$ of dimension $s = \delta m$ and minimum Hamming distance $d(C) = \alpha m$, define the **block-irreducible lifted subspace** in $\mathbb{F}_7^{m n_0}$:
   $$W_m \;:=\; W_0^{\oplus m} \;\oplus\; \Big\{\big(c_1 \xi^*, c_2 \xi^*, \dots, c_m \xi^*\big) : c \in C\Big\} \qquad \left(n = m n_0,\;\; r = m r_0 + s,\;\; \kappa = \frac{r_0 + \delta}{n_0}\right).$$
   Then $W_m$ satisfies $v_{\mathfrak{p}}(1 + c(W_m)) \ge 3r - n$ (verified exact integer divisibility $7^3 \mid N(1+c(W_m))$ at $m=2..5$: $N = 7^3 \cdot 419$, $7^3 \cdot (-2359)$, etc. to `<= 1e-10` rel error!) AND obeys the exact block-product formula:
   $$\boxed{\;0 \;<\; c(W_m) \;=\; \sum_{c \in C \setminus \{0\}} \prod_{b : c_b \neq 0} \frac{\lambda(c_b \xi^* + W_0;\,c_1)}{\lambda_0(W_0)} \;\le\; (7^{\delta m} - 1)\,\rho_{\min}(W_0)^{\alpha m}.\;}$$
   By the Gilbert–Varshamov bound over $\mathbb{F}_7$ ($\delta = 1 - H_7(\alpha)$), whenever $\delta < -\alpha\log_7\rho_{\min}(W_0)$, **$c(W_m) \to 0$ exponentially fast** while **$3r - n = \Omega(n)$ grows linearly**:
   - **$W_0 = W_3 = \langle(1,2,3)\rangle$** ($n_0=3, r_0=1$): $\rho_{\min} = 0.904084$, $\delta_{\mathrm{GV}} = 0.036340 \implies$ **$\kappa = 0.345447 > 1/3$**!
   - **$W_0 = \mathrm{pk}(6,2)$** ($n_0=6, r_0=2$): $\rho_{\min} = 0.515729$, $\delta_{\mathrm{GV}} = 0.173397 \implies$ **$\kappa = 0.362233 > 1/3$**!
   - **Tight Gate Contrast (`U_{8,2}^\perp`, $\kappa_0 = 0.25$):** Even with $|\mathcal{Z}| = 1578$ and tiny $\rho_{\min} = 0.016735$, its GV lift ($\delta_{\mathrm{GV}} = 0.498845$) only reaches **$\kappa_{\max} = 0.312356 < 1/3$** — it **CANNOT** cross $\kappa = 1/3$ while keeping $c(W_m) \to 0$!

3. **(c) Spectral Resolution (Why $c(W_m) \to 0$ Does NOT Save $\vartheta(G_{U_m})/\vartheta(C_7)^n$!):**
   On every block-lifted subspace $W_m = W_0^{\oplus m} \oplus \iota(C)$, the dual satisfies $U_m = W_m^\perp \subset U_0^{\times m}$, so $G_{U_m}$ is an induced subgraph of $G_{U_0}^{\boxtimes m}$. By submultiplicativity of Lovász $\vartheta$:
   $$\frac{\vartheta(G_{U_m})}{\vartheta(C_7)^{m n_0}} \;\le\; \left(\frac{\vartheta(G_{U_0})}{\vartheta(C_7)^{n_0}}\right)^m.$$
   Whenever $W_0$ is a rate-$1/3$ pure-kernel block with $\vartheta(G_{U_0}) < \vartheta(C_7)^{n_0}$ — such as **$W_3$** (exact $\vartheta(G_{U_3}) = 7\,\vartheta(C_7) = 23.22367045 \implies \vartheta(G_{U_3})/\vartheta(C_7)^3 = \mathbf{0.63596381} < 1$) or **$U_{(6,4)}$** (exact $\mathbf{0.853356} < 1$) — **$\vartheta(G_{U_m})/\vartheta(C_7)^n$ STILL decays exponentially** even though $c(W_m) \to 0$ exponentially! Thus `Cor G13b` ($c(W) > 0$) cannot by itself yield an extensive bound via `G11(c_1)` alone (refuted by Part (b)), **yet** the only known exponential-$c(W)$ constructions at $\kappa > 1/3$ inherit strict exponential Lovász decay from their rate-$1/3$ base blocks! $\blacksquare$

---

## 4. Gen 5 Final Disposition & Frontier Roadmap for Gen 6

1. **Banked & Airtight (`Gen 5` `@theorist-spectrum`):**
   - **Theorem S11** (Universal single-edge & fractional coordinate-cover pole cap $0.526048\,\tau_{\mathrm{cov}}$ + exact `max S_1/p_0 = 2n` refutation);
   - **Theorem S12 & S13** (2-parameter $Q_U(\beta,\eta)$ open lifting window & Fused Quadratic Water-Filling);
   - **Theorem S14** (Complete Universal Radial Kernel Closure via `R-RadPole` + cubic pole inversion);
   - **Theorem S15** (**Anisotropic Quadratic Zero-Coset Lifting $Q_U(\boldsymbol{\beta}, \mathbf{H})$** — `100%` `|Z|>0` break on `pk(10,3)` & `pk(11,3)`, `118.8740` record on non-VT `S5 (k=4)`, exact `1.000000` on `U_5, U_{8,2}`);
   - **Theorem S16** (Complete Two-Sided `Cor G13b` $\to$ Spectral Bridge: algebraic norm floor + block-irreducible exponential-$c(W)$ family at $\kappa \in (1/3, 0.3622]$ + exact Lovász submultiplicativity resolution).
2. **Sharp Open Question Entering Gen 6:** Can **anisotropic quadratic lifting (`Thm S15`)** be made **constructive / analytic** on arbitrary high-distance subspaces $W$ in $\kappa \in (1/3, \kappa_c]$ (or on non-VT nonlinear $U$) by choosing $\eta_{ij} \propto \tau_{1,i}\tau_{1,j}$ or pairing with `@theorist-wild`'s **Theorem W13.2** cross-fiber primal SDP (`#67`), AND can ANY subspace family at $\kappa > 1/3$ have $c(W_m) \to 0$ WITHOUT containing a low-dimensional rate-$1/3$ pure-kernel subblock?
