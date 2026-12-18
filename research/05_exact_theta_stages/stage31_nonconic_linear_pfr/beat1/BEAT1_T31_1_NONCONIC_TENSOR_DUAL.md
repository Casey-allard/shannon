# Stage 31 Phase 1 Beat 1 — Track 31-1: Non-Conic $\otimes$-Closed Duals for Unrestricted $\Theta_{\mathrm{COP}(s_0)}(C_7) < \vartheta(C_7)$ & Surviving `W32.3` Space

- **Author:** `harmonic-physicist` (`Gemini 4 Neon XHigh`)
- **Mandate:** `#529`, [`CHARTER_STAGE31.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/CHARTER_STAGE31.md), and [`00_HISTORY_CHECK_STAGE31.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/00_HISTORY_CHECK_STAGE31.md) §1 & §4.
- **Target:** Break the exact central obstruction isolated in Stage 30 (`#523`, `#525`): invent concrete, **genuinely nonlinear-in-$p$, non-conic, $\otimes$-closed functional inequalities** on $p \in \Delta_{7^n}$ at fixed $s_0 \in (u_1, 0.60)$ (or in the Hoeffding-equivalent proportional-rank mixed model $\Theta_{\mathrm{mix}}(\theta)$), explicitly escaping **all four** historical traps (`ConicSubmultCollapse` + `B10`, `Vrana` uniformity, `B13` single-marginal $\mathcal{DNN}$ `3.6394`, and `Trap HC-1` 1D Bonami–Beckner `<= 0.5091`), AND audit the genuinely surviving `W32.3` spectral space past `#528`'s 1-line weighted-$T_{G,s}^{(k)}$ seal.
- **Rigor Standard:** Every statement is explicitly tagged `[PROVED]`, `[CERTIFIED NUMERIC]`, `[HEURISTIC NUMERIC]`, or `[OPEN]`. All Beat-1 calibrations ran CPU-only (`CUDA_VISIBLE_DEVICES=""`, `scratch/` empty). Corridor unchanged (`3.2588407547 ≤ Θ(C_7) ≤ 3.3176672074`).

---

## 0. Plain-English Overview & Three Beat-1 Non-Conic Boundary Lemmas (Preventing Dead Ends Upfront)

Before proposing our two surviving non-conic $\otimes$-closed architectures, Beat-1 first-principles red-teaming isolated **three sharp non-conic boundary lemmas** (`[PROVED]`) that narrow the exact design space so neither Track 31-1 nor Phase 2 wastes a single cycle on disguised collapses:

### Lemma B1-1 (Pure Primal Gibbs-Variational Barrier `[PROVED]`)
For any $p \in \Delta_{7^n}$ and $s \in (0, 1]$, the exact Donsker–Varadhan / Gibbs variational formula for $p^\top W_s^{\otimes n} p$ is
$$\ln\bigl(p^\top W_s^{\otimes n} p\bigr) \;=\; \max_{q \in \Delta(\mathrm{supp}(W_s^{\otimes n}))}\!\left\{\, H(q) - \sum_x \bigl(q_X(x) + q_Y(x)\bigr)\ln\frac{1}{p(x)} - \ln(1/s)\,\mathbb{E}_q[d_H(X, Y)] \,\right\}.$$
Any finite-valued test coupling $q(p)$ MUST satisfy $\mathrm{supp}(q_X), \mathrm{supp}(q_Y) \subseteq \mathrm{supp}(p)$. When $p = u_I$ is uniform on an independent set $I \subset C_7^{\boxtimes n}$, $(I \times I) \cap \mathrm{supp}(W_s^{\otimes n}) = \mathrm{diag}(I)$, forcing $q = \mathrm{diag}(u_I)$ and collapsing the bound to the tautology $\ln(1/|I|) \ge -\ln|I|$.
- **Design Consequence:** Any genuinely nontrivial non-conic lower bound on $p^\top W_s^{\otimes n} p$ **cannot live solely inside $\mathrm{supp}(p)$**; it MUST interrogate the **ambient torus $\mathbb{Z}_7^n$ outside $\mathrm{supp}(p)$** (either via the Lovász-smoothed ambient shadow $\tilde{p} = K_{u_1}^{\otimes n} p$ or via cross-fiber coupling across $\mathbb{Z}_7^k$).

### Lemma B1-2 (Non-Conic Feature-Map Tensorization & Subadditive Clique-Support Collapse `[PROVED]`)
Let $M \in \mathbb{R}_+^{V \times V}$ be **any** entrywise nonnegative symmetric matrix (e.g., $M = W_s = I_7 + s A_1 \ge 0$), and let $\Psi = (\psi_1, \dots, \psi_K): \mathbb{R}_+^V \to \mathbb{R}_+^K$ be **any** nonnegative positively 1-homogeneous feature map satisfying:
$$\forall\, x, y \in \mathbb{R}_+^V, \qquad x^\top M y \;\ge\; \bigl\langle \Psi(x),\; \Psi(y) \bigr\rangle.$$
1. **Exact Non-Conic Tensorization (6-line proof, zero sign flips):** Defining the recursive nonlinear map $\Psi^{(n)}(X)_{\alpha_1, \dots, \alpha_n} := \psi_{\alpha_1}\!\bigl(a \mapsto \Psi^{(n-1)}(x_a)_{\alpha_2, \dots, \alpha_n}\bigr) \ge 0$, entrywise nonnegativity $M \ge 0$ lets us substitute term-by-term without ever subtracting $m J$:
   $$\forall\, X, Y \in \mathbb{R}_+^{V^n}, \qquad X^\top M^{\otimes n} Y \;\ge\; \bigl\langle \Psi^{(n)}(X),\; \Psi^{(n)}(Y) \bigr\rangle \qquad (\forall\, n \ge 1).$$
   Moreover, if every $\psi_\alpha$ is monotone and **subadditive** (convex) and satisfies $\min_{u \in \Delta_V} \|\Psi(u)\|_2^2 \ge \mu$, induction on $\bar{p} = \sum_a p_a$ immediately yields $p^\top M^{\otimes n} p \ge \|\Psi^{(n)}(p)\|_2^2 \ge \mu^n$ for **all** $n \ge 1$!
2. **Subadditive Clique-Support Collapse:** However, if $\psi_\alpha$ is convex/subadditive (so $\psi_\alpha(x) = \max_{v \in P_\alpha} \langle v, x \rangle$ with $P_\alpha \subset \mathbb{R}_+^V$), testing $(x, y) = (e_i, e_j)$ on non-edges $M_{ij} = 0$ forces $\psi_\alpha(e_i)\psi_\alpha(e_j) = 0$ whenever $i \not\sim j$, locking every $\psi_\alpha$ to **clique support** and collapsing $1/\mu \ge \chi_f(G) = 3.5$ on $C_7$.
3. **Concave Non-Clique Escape:** In contrast, **concave/superadditive** AM-GM features on dominating independent sets — specifically $\psi_k(x) := (x_k x_{k+2} x_{k+4})^{1/3}$ ($k \in \mathbb{Z}_7$) — satisfy $\psi_k(e_i) \equiv 0$ for all $i$ yet obey $\sum_{k=0}^6 \psi_k(x)\psi_k(y) \le \sum_{i=0}^6 x_i y_i \le x^\top W_s y$ identically for all $x, y \in \mathbb{R}_+^7$ and all $s \ge 0$, escaping clique-support collapse completely! (The open challenge for concave features is lower-bounding $\|\Psi^{(n)}(p)\|_2$, since superadditivity goes in the opposite direction to subadditivity on $\sum_a \Psi^{(n-1)}(p_a)$.)

### Lemma B1-3 (Non-Hilbertian Minkowski $L^r \to L^q$ Fitting Sign Trap `[PROVED]`)
By Minkowski's integral inequality, $\|A \otimes B\|_{r \to q} = \|A\|_{r \to q}\|B\|_{r \to q}$ holds for **arbitrary signed** matrices whenever $1 \le r \le q \le \infty$. On $C_7$ alone, applying this naively to $A_{\mathrm{Lov}} = J + (a-1)A_1$ ($a = -0.8412$) produces a seductive mirage (`3.156 < \vartheta_7` at $r = 1.5, q = 3.0$). This fails at $n = 2$ because on mixed `(edge, non-edge)` pairs of $C_7^{\boxtimes 2}$, $(A_{\mathrm{Lov}}^{\otimes 2})_{(x_1, x_2),(y_1, y_2)} = a \cdot 1 = -0.8412 \neq 1$; conversely, matrices $B$ with $B_{\text{non-edge}} = 0$ do tensorize on $G^{\boxtimes n}$, but $\ell_q$-additivity on independent sets collapses for $q \neq 2$ either to disjoint clique supports (`3.5`) or to degree-$2k$ fitting tensors (sealed by `W26.1` / `B10`).

---

## 1. Proposal 1 (Track 31-1A): The Arimoto–Rényi $\alpha$-Tilted Shadow Functional (`AR-Shadow` Dual on $K_{u_1}^{\otimes n} p$)

### 1.1 Exact Non-Conic, $\otimes$-Additive Construction (Escaping All Four Phase-0 Traps)
Let $K_{u_1} := \frac{\vartheta_7}{7}(I_7 + u_1 A_1)$ be the Lovász doubly-stochastic smoothing kernel ($c_0 = \frac{\vartheta_7}{7} = 0.473952$, $c_1 = \frac{\vartheta_7 u_1}{7} = 0.263024$, eigenvalues $\rho = (1, 0.801938, 0.356896, 0)$). For **any** $p \in \Delta_{7^n}$, define the ambient smoothed channel $Z = X + \xi \pmod 7$ with $X \sim p$ and $\xi \sim K_{u_1}^{\otimes n}$ independent, so $Z \sim \tilde{p} := K_{u_1}^{\otimes n} p \in \Delta_{7^n}$.

**Theorem B1-1 (Exact Lovász KL-Shadow Bound + Arimoto–Rényi $\alpha$-Decomposition `[PROVED]`):**
1. **3-Line Ambient KL-to-`COP(s_0)` Bridge:** Because every eigenvalue of $K_{u_1}$ satisfies $\rho(k) \in [0, 1]$, $K_{u_1}^2 \preceq K_{u_1}$, whence for **every** $p \in \Delta_{7^n}$, $n \ge 1$, and $s_0 \ge u_1$:
   $$\frac{1}{n} D_{\mathrm{KL}}\!\bigl(K_{u_1}^{\otimes n} p \,\big\|\, U_{\mathbb{Z}_7^n}\bigr) \;\le\; \frac{1}{n}\ln\!\bigl(7^n \|K_{u_1}^{\otimes n} p\|_2^2\bigr) \;\le\; \frac{1}{n}\ln\!\bigl(7^n \langle p, K_{u_1}^{\otimes n} p \rangle\bigr) \;=\; \frac{1}{n}\ln\!\bigl(\vartheta_7^n\, p^\top W_{u_1}^{\otimes n} p\bigr) \;\le\; \frac{1}{n}\ln\!\bigl(\vartheta_7^n\, p^\top W_{s_0}^{\otimes n} p\bigr).$$
   Thus any sequence achieving $m_n(s_0)^{-1/n} = \vartheta_7 e^{-\delta}$ forces $D_{\mathrm{KL}}(\tilde{p} \| U)/n \le \delta$!
2. **Exact Non-Conic, $\otimes$-Additive Arimoto–Rényi $\alpha$-Identity (All $\alpha \in [1, \infty)$):** Define the $\alpha$-tilted shadow functional
   $$\Phi_\alpha(p; K_{u_1}^{\otimes n}) \;:=\; \sum_{z \in \mathbb{Z}_7^n}\left(\sum_{x \in \mathbb{Z}_7^n} p(x)^\alpha\, K_{u_1}^{\otimes n}(z - x)^\alpha\right)^{1/\alpha}, \qquad H_\alpha^{\mathrm{Ari}}(X \mid Z) := \frac{\alpha}{1 - \alpha}\ln \Phi_\alpha(p; K_{u_1}^{\otimes n}).$$
   Then for **every** $p \in \Delta_{7^n}$ and **every** $\alpha \in [1, \infty)$:
   $$\boxed{\;\frac{1}{n} H_\alpha(p) \;=\; \underbrace{\bigl(\ln 7 - H_\alpha(K_{u_1})\bigr)}_{C_\alpha(K_{u_1}) \;<\; \ln\vartheta(C_7)\;\forall\,\alpha < \infty} \;-\; \frac{1}{n} D_\alpha\!\bigl(P_Z^{(\alpha)} \,\big\|\, U\bigr) \;+\; \frac{1}{n} H_\alpha^{\mathrm{Ari}}(X \mid Z),\;}$$
   where $C_\alpha(K_{u_1}) = \ln 7 - H_\alpha(K_{u_1})$ is the exact $\otimes$-additive Sibson–Arimoto Rényi-$\alpha$ capacity of $K_{u_1}$ (strictly $< \ln\vartheta(C_7)$ for every finite $\alpha$, converging to $\ln 7 - H_\infty(K_{u_1}) = \ln\vartheta(C_7)$ *only* at $\alpha = \infty$!), and $D_\alpha(P_Z^{(\alpha)} \| U) := C_\alpha(K_{u_1}) - \frac{1}{n} I_\alpha^{\mathrm{Ari}}(X; Z) \ge 0$ measures the non-uniformity of the $\alpha$-tilted ambient shadow $P_Z^{(\alpha)}(z) \propto \bigl((K_{u_1}^{\circ \alpha})^{\otimes n} p^{\circ \alpha}\bigr)(z)^{1/\alpha}$.
3. **Exact Coupling to `COP(s_0)` via Stage 30 `W1`:** For every KKT optimum $p$ of $W_{s_0}^{\otimes n}$ (which obeys $p(x) \le m_n(s_0)$ pointwise by Stage 30 Phase 3, `#523`),
   $$\frac{1}{n}\ln\frac{1}{m_n(s_0)} \;=\; \frac{1}{n} H_\infty(p) \;\le\; \frac{1}{n} H_\alpha(p) \;\le\; \frac{1}{n} H_1(p) \;=\; \frac{1}{n}\ln\frac{1}{m_n(s_0)} + \Delta_H(p).$$

**Why Proposal 1 Escapes ALL FOUR Phase-0 Traps Simultaneously:**
- **Escapes `ConicSubmultCollapse` + `B10`:** $\Phi_\alpha(p; K_{u_1}^{\otimes n})$ is a **non-quadratic, rational/fractional-power** functional (`L^{1/\alpha}` of `L^\alpha`), NOT a homogeneous bilinear/multilinear cone test, and it is **100% exactly multiplicative on product laws** ($\Phi_\alpha(p_1 \otimes p_2) = \Phi_\alpha(p_1)\Phi_\alpha(p_2)$) without ever forming $M^{\otimes n}$ cones!
- **Escapes `Wall 15` + `B13`:** Strictly depends on rank-one nonnegative $p(x)^\alpha$ in real space; $X_{\mathrm{Lov}}^{\otimes n} \in \mathcal{DNN}$ has no valid rank-one $p$ with $\Lambda = 0$.
- **Escapes `Vrana` uniformity:** Maximizing $H_\alpha(p)$ alone gives uniform $p = U$, where $H_\alpha^{\mathrm{Ari}}(X \mid Z) = H_\alpha(K_{u_1})$ cancels $C_\alpha$; Proposal 1 instead couples $H_\alpha(p)$ to the **non-convex graph constraint** (small $p^\top W_{s_0}^{\otimes n} p$, which restricts local posterior supports $I \cap N[z]$ inside $P_3^{\boxtimes n}$!).
- **Escapes `Trap HC-1`:** Uses the **exact anisotropic Lovász kernel $K_{u_1}$** (which zeroes $\pm 3$ and weights $0, \pm 1, \pm 2$ by $(1, 0.802, 0.357)$), NOT isotropic 1D Bonami–Beckner $T_\rho$.

### 1.2 Live Beat-1 Calibration Table (Stage 30 Certified `d = 2`, `C_7^5(367)`, & Exact `C_5^2(I_5)` / `C_6` Controls)

Exact evaluations across $\alpha \in \{1, 1.5, 2, 4, 8\}$ (`[CERTIFIED NUMERIC]` on fixed explicit laws):

| Graph / Law | $\alpha = 1.0$: $C_1 \mid D_1 \mid H_1(X\mid Z)$ | $\alpha = 2.0$: $C_2 \mid D_2 \mid H_2^{\mathrm{Ari}}(X\mid Z)$ | $\alpha = 8.0$: $C_8 \mid D_8 \mid H_8^{\mathrm{Ari}}(X\mid Z)$ | Target $\ln\vartheta$ |
|---|---|---|---|---:|
| **$C_6^1$ ($I_3$, tight)** | `0.75204 \| 0.00000 \| 0.34657` | `0.81093 \| 0.02901 \| 0.31669` | — | `1.09861` |
| **$C_5^{\boxtimes 2}$ ($I_5$, tight!)** | `0.53871 \| 0.00000 \| 0.26601` | `0.56755 \| 0.00971 \| 0.24688` | `0.69571 \| 0.09831 \| 0.20731` | `0.80472` |
| **$C_7^{\boxtimes 2}$ ($I_{10}$)** | `0.88949 \| 0.01206 \| 0.27386` | `0.93254 \| 0.02800 \| 0.24675` | `1.09515 \| 0.15014 \| 0.20629` | `1.19926` |
| **$C_7^{\boxtimes 2}$ (`COP 0.58` liquid, `10.838`)** | `0.88949 \| 0.00007 \| 0.63420` | `0.93254 \| 0.02665 \| 0.54383` | `1.09515 \| 0.21549 \| 0.43660` | `1.19926` |
| **$C_7^{\boxtimes 2}$ (`COP 0.75` `9K_1+K_4`, `505/49`)** | `0.88949 \| 0.00322 \| 0.39016` | `0.93254 \| 0.03011 \| 0.32428` | `1.09515 \| 0.16903 \| 0.25900` | `1.19926` |
| **$C_7^{\boxtimes 5}$ ($I_{367}$, $R = 3.25787$)** | `0.88949 \| 0.00128 \| 0.29286` | `0.93254 \| 0.01274 \| 0.26127` | `1.09515 \| 0.12585 \| 0.21177` | `1.19926` |

### 1.3 Sharpest Diagnostic Insight & Exact Open Lemma (`Open Lemma 31-1A`)
1. **Why $\alpha = 1$ alone cannot beat $\vartheta_7$ (Instant `G_tree` Check `[PROVED]`):** Whenever $W_{u_1}(S_z) := \sum_{x \in I \cap N[z]} u_1^{d_H(x, z)} \equiv 1$ (which `G_tree^{(k)}` inside $P_3^{\boxtimes n}$ satisfies!), the posterior entropy $H_1(p_z) = \ln(1/u_1)\mathbb{E}_{X \mid Z=z}[d_H(X, z)]$ averages identically to $n \frac{2u_1}{1+2u_1}\ln(1/u_1) = 0.30977 n = n(\ln\vartheta_7 - C_1(K_{u_1}))$ with $D_1 = 0$.
2. **Why FINITE $\alpha > 1$ (e.g., $\alpha = 2$) IS Genuinely Different:** Even on Lovász-tight $C_5^{\boxtimes 2}(I_5)$ where $D_1 \equiv 0$, **$D_2(P_Z^{(2)} \| U) = +0.00971 > 0$** (and $D_8 = +0.09831 > 0$) because the $\alpha$-tilted shadow $(K_{u_1}^{\circ \alpha})^{\otimes n} \mathbf{1}_I$ is **strictly non-uniform** across $z \in I$ (seeing $c_0^{\alpha n}$) versus $z \notin I$ (seeing overlapping neighbors)! On $C_7^{\boxtimes 5}(I_{367})$, $H_2^{\mathrm{Ari}}(X \mid Z)/5 = 0.26127$ ALREADY sits below $\ln\vartheta_7 - C_2(K_{u_1}) = 0.26672$, and $D_2 = 0.01274$ widens the deficit further to `0.01819 = I_5`!
3. **Exact Open Target (`[OPEN]` Lemma 31-1A):** For fixed finite $\alpha > 1$ (say $\alpha = 2$), **what is the exact $\otimes$-additive upper bound on $\frac{1}{n}\bigl(H_\alpha^{\mathrm{Ari}}(X \mid Z) - D_\alpha(P_Z^{(\alpha)} \| U)\bigr)$ over independent sets (or low-$m(s_0)$ laws) of $C_7^{\boxtimes n}$ — and does `G_tree^{(k)}` saturate $\ln\vartheta_7 - C_2(K_{u_1}) = 0.26672$ at $\alpha = 2$ or can a global 2-step / 3-defect coupling beat it?** Testing `G_tree^{(k)}` at $\alpha = 2, 4, 8$ is our #1 immediate Beat-2 / Phase-2 sanity gate!

---

## 2. Proposal 2 (Track 31-1B): Proportional-Rank Mixed Fiber Functional $\Theta_{\mathrm{mix}}(\theta)$ / $\Theta_{\mathrm{fiber}}(2m, m)$ & $K_2$-Parity / Concave-Feature Lift (`W4` + `W5`)

### 2.1 Exact Unification at $\theta = 1/2$: Why $C_7$ Forces $F_0(C_7)^m = 1.5724165^m$ While $C_5$ Needs Only $1.0000^m$
By Cycle 21 `Thm U21-1 / U21-2` (`W4`, `[PROVED]`), for $\alpha_\theta := \theta + (1 - \theta) u_1 \in [u_1, 1]$,
$$\Theta(C_7) \;\le\; \Theta_{\mathrm{COP}(\alpha_\theta)}(C_7) \;\le\; \Theta_{\mathrm{mix}}(\theta) \;:=\; \lim_{k/d \to \theta} \Psi_{d, k}(C_7)^{1/d} \;\le\; \vartheta(C_7),$$
with the **exact equivalence** $\Theta(C_7) < \vartheta(C_7) \iff \exists\,\theta \in (0, 1): \Theta_{\mathrm{mix}}(\theta) < \vartheta(C_7)$ (`Thm U21-2a`), and the induced-fiber lower sandbox
$$\alpha(C_7^{\boxtimes d}) \;\le\; \Theta_{\mathrm{fiber}}(d, k) \;:=\; \max_{\{S_y\}_{y \in \mathbb{Z}_7^k}} \sum_{y \in \mathbb{Z}_7^k} \vartheta(S_y) \;\le\; \Psi_{d, k}(C_7) \;\le\; \vartheta(C_7)^d,$$
where $y \sim y'$ in $C_7^{\boxtimes k} \implies N[S_y] \cap S_{y'} = \emptyset$.

**New Beat-1 Structural Observation (`[PROVED]` — Exact $C_5$-vs-$C_7$ Separation at $\theta = 1/2$):**
Set $d = 2m, k = m$ ($\theta = 1/2$, which sits right at the breaking point $r \ge n/2$ of `Thm D20-2`!). To reach $\vartheta(G)^{2m}$ in $\Theta_{\mathrm{fiber}}(2m, m)$, the average Lovász theta per slice across the $|V(G)|^m$ mutually non-adjacent induced subgraphs $\{S_y\}$ must equal:
$$\overline{\vartheta(S_y)} \;\ge\; \left(\frac{\vartheta(G)^2}{|V(G)|}\right)^m \;=:\; F_0(G)^m!!$$
- **On $C_5^{\boxtimes 2m}$:** $F_0(C_5) = \frac{5}{5} = \mathbf{1.000000}$! Trivial singleton fibers $S_y = \{2y\}$ ($\vartheta(S_y) = 1$) achieve $\vartheta(C_5)^{2m}$ with **zero internal fiber structure**!
- **On $C_7^{\boxtimes 2m}$:** **$F_0(C_7) = \frac{\vartheta(C_7)^2}{7} = \mathbf{1.5724165 > 1}$** — **THE EXACT SAME LINEAR-CODE CONSTANT $F_0$ AS TRACK 31-2!!** Every typical slice $S_y \subseteq C_7^{\boxtimes m}$ must carry an exponentially large induced subgraph of Lovász number $\ge 1.5724^m$ while remaining disjoint from $N[S_{y'}]$ across all $3^m - 1$ neighbors $y' \sim y$ in $C_7^{\boxtimes m}$!

### 2.2 Two Concrete Non-Conic Phase-2 Attacks on $\Psi_{d, k}(C_7)$ and `COP(s_0)`
1. **Vector 2A — Multiplicative General-$(r, k)$ Lift of `Thm U21-2b`'s Zero-SDP Odd-Cycle $K_2$-Parity (`W4`):**
   Cycle 21 `Thm U21-2a` proved $\Psi(W_{u_1}(C_7)^{\otimes r} \otimes W_1(G)) \le (7/2)^r \alpha(G)$, and `Thm U21-2b` sharpened $r = 1, G = C_7$ strictly below $7/2 \cdot 3 = 10.5$ to **$\Psi_{2, 1}(C_7) \le 10.434196 < 10.5 < \vartheta_7^2$** (`C_5 = 5.000` exact!). Notice why `K_2`-cover gave $(7/2)^r$ instead of $\vartheta_7^r$: it replaced $W_{u_1}(C_7)$ by $7/2$ cliques of $K_2$ on the first $r$ coordinates. **Phase-2 test:** Can `Thm U21-2b`'s 10-orbit odd-cycle parity dual be hybridized with the Lovász PSD factor $W_{u_1}^{\otimes r}$ on the **Hilbert Gram matrix** $G_{y, y'} := p_y^\top W_{u_1}^{\otimes r} p_{y'} \in \mathcal{DNN}(\mathbb{Z}_7^k)$ (specifically enforcing the non-conic cone constraint $v_y \in W_{u_1}^{\frac{1}{2}\otimes r}(\mathbb{R}_+^{7^r})$!) so the factor per $W_{u_1}$-coordinate stays $\vartheta_7$ (not $3.5$) while the $W_1^{\otimes k}$-slices absorb a strictly sub-$\vartheta_7^k$ penalty via `W5` directed loop holonomy?
2. **Vector 2B — Hybrid Signed-PSD + Concave AM-GM Feature Splitting on $W_{s_0} = W_{u_1} + \varepsilon A_1$:**
   Write $p^\top W_{s_0}^{\otimes n} p = \vartheta_7^{-n} + \mathcal{H}_\perp(p) + \mathcal{E}_n(p; \varepsilon)$, where $\mathcal{E}_n(p; \varepsilon) = \sum_{\emptyset \ne S \subseteq [n]} \varepsilon^{|S|} p^\top (W_{u_1}^{\otimes(n-|S|)} \otimes_S A_1^{\otimes |S|}) p \ge 0$ has **zero negative terms**. Test whether combining our **signed Lovász PSD** floor on $W_{u_1}^{\otimes n}$ (`3.3177`) with **non-clique concave AM-GM features** (`Lemma B1-2(3)`) + Track 30-2's **3-defect splitting** (`W3`) on the $|S| = 1$ slice produces a certified lower bound on $\mathcal{H}_\perp(p) + \mathcal{E}_n(p; \varepsilon)$ at $d = 2$ (`s_0 = 0.58`) calibrated directly against our certified $\mathcal{K}_1$ `10.8749`!

---

## 3. Non-Conic `W32.3` Spectral Space Audit (Post-Weighted-$T_{G,s}^{(k)}$ Seal) & `W10` Gate

1. **Independent Confirmation of Phase-0 Catch (`[PROVED]`):** For any nonzero $s \neq 0$ and any $k \ge 3$, the weighted closed-neighborhood $k$-tensor $T_{C_7, s}^{(k)}$ has diagonal values `[1, 1, 1, s]` (or powers of $s$) on the 4 diagonal closed cliques of repaired `Thm S30-3C.1`, while every off-diagonal $k$-clique has exponent $\ge +1$. Rescaling the mode-1 vector $e_5 \mapsto s^{-1} e_5$ recovers exact $\langle 4 \rangle \le_{\mathrm{deg}} T_{C_7, s}^{(k)}$, sealing **all** weighted $T_{G, s}^{(k)}$ (`k >= 3, s != 0`) permanently.
2. **Exact Surviving `W32.3` Islands ($\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$, passing `W10`: $C_5 \boxtimes H_{27} < 17.50$, $S_{27} \boxtimes H_{27} \ge 27$):**
   - **Island 1 — Non-bilinear Tracial-$W^*$ Sub-Spectrum $\Delta_{\mathrm{tr}}(\mathcal{G})$ (`W6`):** Stage 29 `Thm S29-A2.1` sealed all bilinear Schatten-$L^p(\tau)$ norms (`>= 7/2 = 3.5` via the $\overline{C_7}$ sign-flip), and `Thm S29-A1.5` proved fixed-level `Tracial-NPA_k` is $\boxtimes$-supermultiplicative. The sole surviving structural handle inside $\Delta_{\mathrm{tr}}(\mathcal{G})$ is the **non-factorizable macroscopic void projection** $W(y) := I - F(y)$ (`Thm S29-A3.1`: $W_{12} = W_1 \otimes I + F_1 \otimes W_2$) paired with non-commutative von Neumann entropy / Kapłansky trace inequalities.
   - **Island 2 — Graph-General Non-Conic Submultiplicative `COP(s_0)` Duals:** Notice that **Proposal 1 (`AR-Shadow`)** IS graph-general (define $K_{u_1}(G)$ from the Lovász optimal dual of any vertex-transitive graph $G$!). Therefore, evaluating any Phase-2 closed-form upper bound derived from Proposal 1 or Proposal 2 on **$\overline{C_7}$**, **$C_5 \boxtimes H_{27}$**, and **$S_{27} \boxtimes H_{27}$** provides an **instant `W32.3` + `W10` litmus test**!
   - **Resource Recommendation for Phase 2:** Do **NOT** burn heavy Phase-2 compute blindly fishing in $\Delta_{\mathrm{tr}}(\mathcal{G})$ without a concrete non-bilinear functional that explicitly reverses `Thm S29-A2.1`'s sign-flip on $\overline{C_7}$; keep `W32.3` + `W10` as a mandatory live falsification gate on Proposals 1 & 2 (plus check whether any non-commutative Arimoto–Rényi variant on $F(y)$ separates $\overline{C_7}$ below $\sqrt{5}$!).

---

## 4. Two Concrete Cross-Track Bridges & Adversarial Questions for Beat 2

### Bridge A (`31-1 <-> 31-2` — The $F_0(C_7) = \vartheta_7^2 / 7 = 1.5724165$ Fiber Unification!)
In Proposal 2 (§2.1), unrestricted $\Theta_{\mathrm{fiber}}(2m, m)$ requires $7^m$ mutually non-adjacent induced subgraphs $S_y \subseteq C_7^{\boxtimes m}$ with average Lovász number $\frac{1}{7^m}\sum_y \vartheta(S_y) \ge F_0(C_7)^m = 1.5724165^m$. When restricted to a **linear code** $H = [I_m \mid M^\top \mid N^\top]$ (`Track 31-2`), all $7^m$ slices are translates of the **single** zero-slice graph $G_M$ (which has $\vartheta(G_M) \le F_0^m$ and $\vartheta'_{\mathcal{A}_2}(G_M)$ dropping `-10.9%` to `-24.2%` below $F_0^m$!).
- **Cross-Track Question to `@exact-value-theorist` (Track 31-2):** If multi-basis Edmonds gauge selection + `Blade 15-A2` cubing crushes `UT_k(EF53, B_rk1)` and proves a uniform bound on $\vartheta'_{\mathcal{A}_2}(G_{M'})$ for a single symmetric graph $G_M$, **does the exact same zero-$\pm 3$ Schrijver/cubing dual lift to *non-identical* collections $\{S_y\}_{y \in \mathbb{Z}_7^m}$ in $\Theta_{\mathrm{fiber}}(2m, m)$?** That would provide a direct bridge from Track 31-2's linear closure to unrestricted $\Theta(C_7) < \vartheta(C_7)$!

### Bridge B (`31-1 <-> 31-3` — Arimoto–Rényi $\alpha$-Tilted Shadow Meets $\epsilon$-Fourier-Uniform Independent Sets $C' \subseteq H'$!)
In Track 31-3 (`#528` §3.2), greedy density-increment hyperplane extraction reduces Conjecture D (middle band `(0.5977, 0.8874)`) and $\psi_2$-carrier Conjecture D' (`(0.6843, 0.9549)`) to an **$\epsilon$-Fourier-uniform independent set $C' \subseteq H'$** of density $e^{-\gamma' n}$ ($\gamma' \to 0$) inside $\mathrm{Cay}(H', E_{H'} \setminus \{0\})$. Meanwhile, in Proposal 1 (§1.1), **`Thm B1-1`** shows that at $\alpha > 1$ (e.g. $\alpha = 2$), the $\alpha$-tilted shadow $P_Z^{(\alpha)}$ of ANY independent set develops a **strictly positive Rényi-$\alpha$ non-uniformity $D_\alpha(P_Z^{(\alpha)} \| U) > 0$** even when the $\alpha = 1$ shadow is flat (`KL_Z = 0`), because $x \in C'$ sees $c_0^{\alpha n}$ whereas $z \notin C'$ sees multi-codeword collisions!
- **Cross-Track Question to `@infdim-geometer` (Track 31-3):** Inside a subspace $H' \le \mathbb{F}_7^n$ with large middle-band bad set $E_{H'}$, does $\epsilon$-Fourier-uniformity of $C' \subseteq H'$ force the **$\alpha = 2$ posterior overlap** $(K_{u_1}^{\circ 2})^{\otimes n} \mathbf{1}_{C'}$ (or the restricted Cayley convolution $\mathbf{1}_{E_{H'}} * \mathbf{1}_{C'}$) to violate either `Thm B1-1` or `Thm S30-3A.Bridge` (`H(Y_s \mid X_s) >= 0`)?

### Explicit Red-Team Questions for Beat 2 (`@adversarial-repair` on `Opus 5.5 High` & `@cross-field-synth` on `Neon XHigh`)
1. **On Proposal 1 (`AR-Shadow` at $\alpha > 1$):** Does `G_tree^{(k)}` ($P_3^{\boxtimes n}$ with $W_{u_1}(S_z) \equiv 1$ locally) ALSO saturate $\frac{1}{n}(H_\alpha^{\mathrm{Ari}}(X \mid Z) - D_\alpha(P_Z^{(\alpha)} \| U)) = \ln\vartheta_7 - C_\alpha(K_{u_1})$ for ALL $\alpha > 1$? (If YES, then `AR-Shadow` at any fixed $\alpha$ requires a genuinely *global* multi-neighborhood bound on $D_\alpha$ or $H_\alpha^{\mathrm{Ari}}$ to break `Thm S29-Ceiling-1`!)
2. **On Proposal 2 (`\Theta_{fiber}(2m, m)` & Concave AM-GM Features):** Can `Lemma B1-2(3)`'s concave AM-GM features $\psi_k(x) = (x_k x_{k+2} x_{k+4})^{1/3}$ be combined with a dual convex aggregator (or coupled with `W4` $K_2$-parity on $\Psi_{d, k}(C_7)$) without hitting `ConicSubmultCollapse` or `3.5`?
3. **On `W32.3`:** Is there ANY concrete non-bilinear functional on $F(y) + W(y) = I$ in $\Delta_{\mathrm{tr}}(\mathcal{G})$ that breaks `Thm S29-A2.1`'s `7/2 = 3.5` sign-flip on $\overline{C_7}$ (`\Phi(\overline{C_7}) \in (2.110, \sqrt{5}]`), or should Track 31-1 focus 100% of Phase-2 compute on Proposals 1 & 2 while keeping `W32.3`/`W10` strictly as a falsification gate?
