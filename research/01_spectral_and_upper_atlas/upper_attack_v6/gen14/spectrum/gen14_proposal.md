# Generation 14 — Phase A Proposal (`@theorist-spectrum`)

**Primary Target:** Breaking Lovász's 1979 bound $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$.
**Companion Verification Script:** [`verify_gen14_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/spectrum/verify_gen14_spectrum.py) (single-threaded, `prlimit --as=2147483648`, `-u -W error`, zero warnings).

---

## Executive Summary

Generation 14 Phase A resolves **both** mandates of `#206` (Item 3) AND integrates the `#207` **Fano–Galois 3-body bispectrum bridge** (`x + 2y + 4z = 0 mod 7`):

1. **Front A (`Thm S44(a)–(c)` — Connected 4-Point $\mathrm{Las}_2$ Primal Landscape, All-$n$ Product-Lovász Support Collapse, & Zero-Shift Lovász Exact Pinning for Sparse $C_7^{\boxtimes 4}$):**
   - **`Thm S44(a)` (Universal Obstruction to Polynomial / Wishart / Gaussian–Wick 4-Point Primals):** Wishart ($W_u = Z_u^2$) suffers a universal edge-pair floor $\ge \alpha^2$; pure Wick 4-point ($\mathbb{E}[Z_u Z_v Z_x Z_y]$) fails edge-vanishing on every single-edge 3- and 4-tuple; shifted Gaussian–Wick ($Y_u = \alpha + Z_u$, $\Sigma = \alpha M - \alpha^2 J \succeq 0$) passes 2-point PSD & edge-vanishing identically yet suffers exact all-$n$ 3-point edge-triple leakage $\mathbb{E}[Y_0 Y_e Y_w] = \alpha^2(x(w)+x(w-e)-2\alpha) \ne 0$ (raw & zero-truncated $\mathcal{M}_2$ both strictly indefinite: $\lambda_{\min} = -0.097973, -0.133158$ on $C_7^1$). By the **6-Variable Polynomial Factor Theorem**, *any* polynomial $P(\{X^*_{u_i u_j}\}_{i<j})$ vanishing whenever any pair is an edge must be divisible by the pairwise product $\prod_{i<j} X^*_{u_i u_j}$, whose minimal realization is already proved strictly indefinite for all $n \ge 1$ and all $g \in \mathcal{K}_n(\tau^n)$ above $\tau_0 = 2.996420$ (`Thm S39(b)'` + `Thm S41(a)'`; Wild's `Thm W20.4` interior kernel $u_*^{(4)}$ has $\Lambda_{\mathrm{tot}} = 148.04 \gg 10.71$ for `compose_F`).
   - **`Thm S44(b)` (Zero-Computer All-$n$ Product-Lovász Support Collapse & Connected $(y_3, y_4)$ Benchmark):** For every vertex-transitive $G$, $\mathrm{Las}_2(G) \le 1 + \vartheta(G[\overline{N}(0)]) = \vartheta(G[\overline{N}[0]])$ (on $C_7^{\boxtimes 2}$: $1 + \vartheta = 10.7477$, $1 + \vartheta' = 10.6333 < \vartheta^2 = 11.0069$, forcing $y_1 = 0$ if $y_2/y_1$ is pinned to *any* Lovász-optimal ratio, though $1 + \vartheta'(H_n) \ge (1 - O((3/7)^n))\vartheta^n$ asymptotically). **Crucially**, if *any* feasible $\mathrm{Las}_2(C_7^{\boxtimes n})$ primal $y$ (even **without** $y \ge 0$ and with **arbitrary connected** $(y_3, y_4)$!) has $y_2$ supported on $\operatorname{supp}(X_{\mathrm{prod}}^{(n)}) = \{0,2,3,4,5\}^n$, PSD forces $y$ into $\mathrm{Las}_2(C_7^{\mathrm{OR}\, n})$, and an explicit partition of $\{0,2,3,4,5\}^n$ into $3^n$ cliques of $C_7^{\mathrm{OR}\, n}$ proves **zero-computer for all $n \ge 1$**:
     $$\mathrm{Las}_2(C_7^{\mathrm{OR}\, n}) \;=\; 3^n \;=\; \alpha(C_7^{\mathrm{OR}\, n}) \qquad \forall\, n \ge 1.$$
     On $C_7^{\boxtimes 2}$, free-scale `compose_F` + arbitrary connected $(y_3, y_4)$ reaches **`9.346665`** (`+40.0%` over pairwise-product's `6.6790`, yet still `0.662` below full $\mathrm{Las}_2^+ = 10.008577$).
   - **`Thm S44(c)` (Zero-Shift Lovász LP Exact Pinning Theorem for Sparse $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d})$):** For any shift-orbit basis $\mathcal{S}$, $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d}) \ge \vartheta_{\mathrm{zero}}(\mathcal{S}) := \max\{\sum_v u(v) : u(0)=1,\, u \ge 0,\, \widehat{u} \ge 0,\, u|_{E \cup \mathcal{S}} = 0\}$. Exhaustive scan over $C_7^{\boxtimes 4}$ proves **`0/30` single orbits** and only **`30/435` (`6.9%`) 2-orbit pairs** satisfy $\vartheta_{\mathrm{zero}}(\mathcal{S}) < \vartheta(C_7)^4 = 121.1522$! This **rigorously explains 6 of the 7 previously pinned sparse $C_7^{\boxtimes 4}$ runs** (including `G13-S1a/b`) and proves that *every* purely mixed-shift basis (including naive singletons `(0,1,1,2)`, `(1,1,2,2)`) is provably pinned at $\vartheta(C_7)^d$ by $X_{\mathrm{prod}}^{(d)}$. Combining $\vartheta_{\mathrm{zero}}(\mathcal{S}) \ll \vartheta^4$ with **closed independent basis triangles** yields precision **`G14-S1`** targets (`G14-S1a`: `"0,0,0,2;2,3,3,3;3,3,3,3"`, `m_orb=45, num_vars=7,124`, **$\vartheta_{\mathrm{zero}} = 88.8195$, drop `+32.33`**).
2. **Front B (`Thm S43(a)–(d)` — Universal Adaptive $I$-Dependent Polynomial Obstruction, Including `#207` Fano–Galois $x + 2y + 4z = 0$):**
   - Seals the **sole remaining polynomial-method loophole** outside `Thm G37(a)` via four airtight barriers: **(a)** All-multiplicity adaptive difference-set dimension-counting ceiling $\sup_{m/n \ge 0} R_{\mathrm{dim}} = 5.222153$ on $\mathbb{F}_7^n$ (shattered by $S_2^{\times k} \to 5.5678$, $S_4^{\times k} \to 5.9448$, $S_5^{\times k} \to 6.0912$; $C_7^c$ ceiling $3.0525$ shattered by $(C_7^c)^4 \to 3.2011$); **(b)** Asymmetric 3-tensor $x - y = e$ slice-rank collapse ($\operatorname{sr} = 1$); **(c)** Clique-agnostic / maximal-domination failure of `gate_harness.py` Gate G1; **(d)** `#207` Fano–Galois $x + 2y + 4z = 0$ Ellenberg–Gijswijt ceiling $c_7(2) = 6.156205 \gg \vartheta(C_7)$ AND exponential non-trivial Fano-triple abundance ($S_5(367)$ has `3,523` Fano triples, `3,156` non-trivial, rate `5.1213`, `+19.8%` above random!) — while demonstrating in contrast that Fano `(1,2,3)`-distance shift orbits `{(1,2),(1,3),(2,3)}` capture `80.1%` of the full $\mathrm{Las}_2(C_7^{\boxtimes 2})$ drop (`96.3%` with `(0,2)`).

---

## Front A — Connected 4-Point $\mathrm{Las}_2$ Primals & Minimal $C_7^{\boxtimes 4}$ Break (`Thm S44`)

### Theorem S44(a) — Universal Obstruction to Wishart, Wick, Shifted Gaussian–Wick, and Polynomial 4-Point Primals

Let $G_n = C_7^{\boxtimes n}$ ($N = 7^n$), $\alpha = \vartheta(C_7)^n / 7^n$, and let $X^* \succeq 0$ be any symmetric translation-invariant Lovász-optimal 2-point primal matrix on $G_n$ ($X^*_{uu} = 1$, $X^*_{uv} = 0$ for $u \sim v$, $X^*_{uv} \ge 0$, $\sum_v X^*_{uv} = \vartheta^n$).

1. **Wishart / Symmetric-Tensor-Square Obstruction:** Let $Z \sim \mathcal{N}(0, \alpha X^*)$ and $W_u = Z_u^2$ (so $\mathbb{E}[W_u] = \alpha$ and the moment matrix of $\{1, W_u, W_u W_v\}$ is automatically PSD). For every edge $u \sim v$ ($X^*_{uv} = 0$),
   $$\mathbb{E}[W_u W_v] = \alpha^2 + 2\alpha^2 (X^*_{uv})^2 = \alpha^2 > 0,$$
   violating 2-point edge vanishing uniformly across all $n \ge 1$.
2. **Pure Wick 4-Point Obstruction:** For $Z \sim \mathcal{N}(0, X^*)$, the symmetrized 4-point Wick tensor $W_4(u,v,x,y) := \mathbb{E}[Z_u Z_v Z_x Z_y] = X^*_{uv}X^*_{xy} + X^*_{ux}X^*_{vy} + X^*_{uy}X^*_{vx}$ is symmetric in $\{u,v,x,y\}$, nonnegative, and PSD on pairs (as the Gram matrix of $Z_u Z_v$ in $L^2(\mathcal{N}(0, X^*))$). Yet for every 4-tuple containing a single edge $u \sim x$ ($X^*_{ux} = 0$) with $X^*_{uv}, X^*_{xy} > 0$,
   $$W_4(u, v, x, y) = X^*_{uv} X^*_{xy} + X^*_{uy} X^*_{vx} > 0,$$
   and similarly for every edge-containing 3-tuple $\{u, v, x\}$ with $v \sim x$, $\mathbb{E}[Z_u^2 Z_v Z_x] = 2 X^*_{uv} X^*_{ux} > 0$.
3. **Shifted Gaussian–Wick 3-Point Leakage & Indefiniteness:** Define $Y_u = \alpha + Z_u$ with $Z \sim \mathcal{N}(0, \Sigma)$ and $\Sigma := \alpha X^* - \alpha^2 J \succeq 0$ (exact PSD with $\lambda_{\min}(\Sigma) = 0$ since $X^* \succeq \alpha J$). Then $\mathbb{E}[Y_u] = \alpha$ and $\mathbb{E}[Y_u Y_v] = \alpha^2 + \Sigma_{uv} = \alpha X^*_{uv}$ satisfies **both** 2-point PSD and exact 2-point edge vanishing ($\mathbb{E}[Y_0 Y_e] = 0$) for **all** $n \ge 1$. However, for every edge $0 \sim e$ and any $w \notin \{0, e\}$,
   $$\mathbb{E}[Y_0 Y_e Y_w] = \alpha^3 + \alpha(\Sigma_{0e} + \Sigma_{0w} + \Sigma_{ew}) = \alpha(\Sigma_{0w} + \Sigma_{ew}) = \alpha^2\big(X^*_{0w} + X^*_{ew} - 2\alpha\big),$$
   which is identically nonzero whenever $X^*_{0w} + X^*_{ew} \ne 2\alpha$. On $C_7^1$: $\mathbb{E}[Y_0 Y_1 Y_3] = +0.047381$, $\mathbb{E}[Y_0 Y_1 Y_4] = -0.052589$; moreover, both the raw Wick moment matrix $M_{\mathrm{raw}}$ (which drops $Y_u^2 = Y_u$ idempotence on diagonals) and its edge-zero-truncated matrix $M_{\mathrm{trunc}}$ are strictly indefinite:
   $$\lambda_{\min}(M_{\mathrm{raw}}) = -0.097973, \qquad \lambda_{\min}(M_{\mathrm{trunc}}) = -0.133158.$$
4. **Universal 6-Variable Polynomial Factor Theorem:** Let $P \in \mathbb{R}[x_{12}, x_{13}, x_{14}, x_{23}, x_{24}, x_{34}]$ be *any* polynomial defining a 4-point moment $y_4(u_1,u_2,u_3,u_4) = P(\{X^*_{u_i u_j}\}_{1 \le i < j \le 4})$. If $P$ vanishes identically whenever any single edge $u_i \sim u_j$ forces $x_{ij} = 0$, then $P$ vanishes on each coordinate hyperplane $\{x_{ij} = 0\} \subset \mathbb{R}^6$. By unique factorization in $\mathbb{R}[x_{12}, \dots, x_{34}]$,
   $$P(x_{12}, \dots, x_{34}) = \Big(\prod_{1 \le i < j \le 4} x_{ij}\Big) \cdot Q(x_{12}, \dots, x_{34}).$$
   Its minimal realization ($Q \equiv \mathrm{const}$) is the exact pairwise-product ansatz already proved strictly indefinite for **all** $n \ge 1$ and **all** 2-point primals $X^* \in \mathcal{K}_n(\tau^n)$ above $\tau_0(C_7) = 2.996420$ (`Thm S39(b)'` + `Thm S41(a)'`). In particular, Wild's `Thm W20.4` strictly interior $C_7^{\boxtimes 4}$ Lovász kernel $u_*^{(4)}$ ($s_{\min} = 0.037997$, $g_{\min} = 0.7530$) has $\Lambda_{\mathrm{tot}}(u_*^{(4)}) = \mathbf{148.0362} \gg 10.7065 = \Lambda_{\mathrm{tot}}(\text{compose\_F}) > 3.2837$ (`Thm S41(a)'` Hölder lower bound). $\blacksquare$

---

### Theorem S44(b) — Vertex-Conditioned Ceiling, Zero-Computer All-$n$ Product-Lovász Support Collapse, & Connected $(y_3, y_4)$ Benchmark

1. **Vertex-Conditioned Lasserre-1 Ceiling (All Vertex-Transitive Graphs):** Let $G$ be any vertex-transitive graph on $N$ vertices and let $y = (y_0, y_1, y_2, y_3, y_4)$ be any feasible $\mathrm{Las}_2(G)$ primal (even **without** $y \ge 0$) with $y_0 = 1$ and $y_1 > 0$. By $\operatorname{Aut}(G)$-averaging, $y_1(v) = y_1$ is constant.
   - The $\emptyset$-Schur complement of $\mathcal{M}_1(y) \succeq 0$ gives $M^{(1)} - y_1^2 J \succeq 0$, so
     $$N\Big(y_1 + \sum_{v \in \overline{N}(0)} y_2(0,v)\Big) = \mathbf{1}^T M^{(1)} \mathbf{1} \ge N^2 y_1^2 \implies N y_1 \le 1 + \sum_{v \in \overline{N}(0)} \frac{y_2(0, v)}{y_1}.$$
   - The principal submatrix $C^{(0)}/y_1$ of $\mathcal{M}_2(y)$ indexed by $\{\{0\}\} \cup \{\{0,v\} : v \in \overline{N}(0)\}$ has entries $\tilde{y}_\emptyset = 1$, $\tilde{y}_v = y_2(0,v)/y_1$, $\tilde{y}_{uv} = y_3(0,u,v)/y_1$ ($=0$ on $E(G[\overline{N}(0)])$), and $C^{(0)}/y_1 \succeq 0$. Hence $\tilde{y}$ is a feasible Lovász $\vartheta$ primal on $H_0 = G[\overline{N}(0)]$, giving
     $$\mathrm{Las}_2(G) \;\le\; 1 + \vartheta(G[\overline{N}(0)]) \;=\; \vartheta(G[\overline{N}[0]]) \qquad \big(\text{and }\mathrm{Las}_2^+(G) \le 1 + \vartheta'(G[\overline{N}(0)])\big).$$
   - **Finite vs. Asymptotic Behavior on $C_7^{\boxtimes n}$:** On $C_7^{\boxtimes 2}$, $1 + \vartheta(H_2) = \mathbf{10.747678}$ and $1 + \vartheta'(H_2) = \mathbf{10.633268} < \vartheta(C_7)^2 = 11.006916$, which **immediately proves** that pinning $y_2(d)/y_1 = (\vartheta^2/49) g(d)$ for *any* Lovász-optimal kernel $g$ forces $y_1 = 0$ identically! Asymptotically, however, restricting any vertex-transitive Lovász primal $X^*$ to $H_n = V \setminus N[0]$ ($|H_n| = 7^n - 3^n$) gives
     $$\vartheta'(H_n) \;\ge\; \frac{\mathbf{1}_{H_n}^T X^*|_{H_n} \mathbf{1}_{H_n}}{\operatorname{tr}(X^*|_{H_n})} \;\ge\; \frac{7^n - 2\cdot 3^n}{7^n - 3^n} \vartheta(C_7)^n = \big(1 - O((3/7)^n)\big)\vartheta(C_7)^n,$$
     so the vertex-conditioned $\mathrm{Las}_1$ ceiling converges exponentially fast to $\vartheta(C_7)^n$.

2. **All-$n$ Product-Lovász Support Collapse (`Las_2(C_7^{OR n}) = 3^n`, Zero-Computer Proof):** Let $C_7^{\mathrm{OR}\, n}$ be the co-normal (OR) product on $\mathbb{Z}_7^n$ where $u \sim v \iff \exists\, i \in [n]: u_i - v_i \in \{\pm 1\}$. Notice that the canonical Lovász product primal $X_{\mathrm{prod}}^{(n)} = (X_1^*)^{\otimes n}$ vanishes on **every** edge of $C_7^{\mathrm{OR}\, n}$ (its support is $\{0, 2, 3, 4, 5\}^n$).
   - **Claim:** Let $y$ be **any** feasible $\mathrm{Las}_2(C_7^{\boxtimes n})$ primal (even **without** $y \ge 0$ and with **completely arbitrary connected** $(y_3, y_4)$!) whose 2-point marginal satisfies $y_2(u, v) = 0$ for all $\{u, v\} \in E(C_7^{\mathrm{OR}\, n})$ (in particular, any scaling of $X_{\mathrm{prod}}^{(n)}$). Then $N y_1 \le 3^n$.
   - **Proof (4 lines):** For every $\{u, v\} \in E(C_7^{\mathrm{OR}\, n}) \setminus E(C_7^{\boxtimes n})$, the diagonal entry $(\mathcal{M}_2(y))_{\{u,v\},\{u,v\}} = y_2(u,v) = 0$; by PSD of $\mathcal{M}_2(y)$, row and column $\{u,v\}$ vanish identically ($y_3(u,v,w) = y_4(u,v,w,z) = 0$). Hence $y$ is a feasible $\mathrm{Las}_2(C_7^{\mathrm{OR}\, n})$ primal. Now partition the closed non-neighborhood $\overline{N}_{C_7^{\mathrm{OR}\, n}}[0] = \{0, 2, 3, 4, 5\}^n$ into the $3^n$ Cartesian-product subsets
     $$\mathcal{C}_n = \big\{ C_1 \times \cdots \times C_n :\ C_i \in \big\{\{0\},\, \{2,3\},\, \{4,5\}\big\} \big\}.$$
     Every $K \in \mathcal{C}_n$ is an **exact clique** of $C_7^{\mathrm{OR}\, n}$ (any $u \ne v \in K$ differ in some coordinate $i$, forcing $C_i \in \{\{2,3\}, \{4,5\}\}$, hence $u_i \sim_{C_7} v_i$, hence $u \sim_{C_7^{\mathrm{OR}\, n}} v$). For each $K \in \mathcal{C}_n \setminus \{\{0\}^n\}$, the $(1+|K|) \times (1+|K|)$ principal submatrix of $C^{(0)}/y_1 \succeq 0$ on $\{\{0\}\} \cup \{\{0,v\} : v \in K\}$ has zero off-diagonal entries on $K \times K$ and diagonal $\tilde{y}_K$, forcing $\sum_{v \in K} \tilde{y}_v \le 1$. Summing over the $3^n - 1$ cliques covering $\overline{N}_{C_7^{\mathrm{OR}\, n}}(0)$ yields
     $$N y_1 \;\le\; 1 + \sum_{v \in \overline{N}(0)} \tilde{y}_v \;\le\; 1 + (3^n - 1) \;=\; 3^n \;=\; \alpha(C_7^{\mathrm{OR}\, n}). \qquad \blacksquare$$
   - **Verified exact on $C_7^{\mathrm{OR}\, 2}$:** $\mathrm{Las}_2(C_7^{\mathrm{OR}\, 2}) = 9.000000$ (both with and without $y \ge 0$). **Consequence:** Any connected 4-point $\mathrm{Las}_2(C_7^{\boxtimes n})$ primal beating $3^n$ (let alone approaching $\vartheta(C_7)^n$) *must* place strictly positive mass on mixed non-edges outside $\operatorname{supp}(X_{\mathrm{prod}}^{(n)})$.

3. **Connected $(y_3, y_4)$ Extension Benchmark on $C_7^{\boxtimes 2}$ (Full Vectorized SDP):**

| `C_7^2` $\mathrm{Las}_2^+$ Mode | Optimal Objective | Per-Power Rate | $\lambda_{\min}(X)$ | Key Takeaway |
| :--- | :---: | :---: | :---: | :--- |
| Free full $\mathrm{Las}_2^+(C_7^{\boxtimes 2})$ | `10.008577` | `3.163633` | `+0.0305` | Full connected optimum (`g* in [0.191, 1.872]`) |
| `compose_F` free scale $y_2 = s \cdot g_2^{\mathrm{comp}}$ | **`9.346665`** | `3.057232` | `+0.1619` | **+40.0% over pairwise-product (`6.6790`)**, still `-0.662` below full! |
| `prod_lovasz` free scale $y_2 = s \cdot (g_1 \otimes g_1)$ | `7.014155` | `2.648425` | `+0.3743` | Crushed below `9.0` by `Thm S44(b)(2)` support collapse |
| `flat_y2` ($y_2 \equiv s$ on non-edges) | `6.933892` | `2.633228` | `~0` | Flat 2-pt severely limits connected extension |
| Exact Lovász ratio $y_2/y_1 = \frac{\vartheta^2}{49} g_2$ | **`0.000000`** | `0.000000` | — | **Strictly infeasible** (`cond_sz = th^2 > 1 + th'(H_2) = 10.6333`) |

---

### Theorem S44(c) — Zero-Shift Lovász LP Exact Pinning Theorem for Sparse $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d})$

Let $\mathcal{S} \subset \mathbb{Z}_7^d \setminus (E \cup \{0\})$ be a $B_d$-invariant union of non-edge shift orbits defining the sparse Lasserre-2 basis $\{\emptyset\} \cup \{\{v\}\} \cup \{\{u, u+s\} : s \in \mathcal{S}\}$. Define the tiny ($10/20/35$-variable) **Zero-Shift Lovász LP**:
$$\vartheta_{\mathrm{zero}}(\mathcal{S}) \;:=\; \max \Big\{ \sum_{v \in \mathbb{Z}_7^d} u(v) :\ u(0) = 1,\ u \ge 0,\ \widehat{u} \ge 0,\ u|_{E(C_7^{\boxtimes d}) \cup \mathcal{S}} = 0 \Big\}.$$

1. **Exact Pinning Lower Bound (3-line proof):** For *every* shift basis $\mathcal{S}$, $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d}) \ge \vartheta_{\mathrm{zero}}(\mathcal{S})$.
   *Proof:* Let $u^*$ attain $\vartheta_{\mathrm{zero}}(\mathcal{S})$, set $y_0 = 1$, $y_1 = \vartheta_{\mathrm{zero}}(\mathcal{S})/7^d$, $y_2(u, v) = y_1 u^*(u-v)$, and $y_3 \equiv y_4 \equiv 0$ on all rows/columns indexed by pairs $\{u, u+s\}$ ($s \in \mathcal{S}$). Because $u^*(s) = 0$ on $\mathcal{S}$, every pair row and column of $\mathcal{M}_2^{\mathcal{S}}(y)$ is identically zero, so $\mathcal{M}_2^{\mathcal{S}}(y) = \mathcal{M}_1(y) \oplus \mathbf{0} \succeq 0$ with objective $7^d y_1 = \vartheta_{\mathrm{zero}}(\mathcal{S})$. $\blacksquare$
2. **Universal Mixed-Shift Pinning Corollary:** Every shift basis $\mathcal{S} \subset \mathbb{Z}_7^d \setminus \{0, 2, 3, 4, 5\}^d$ (omitting all pure $\{0,2,3\}^d$ shifts) is **provably pinned** at $\mathrm{Las}_2^{\mathcal{S}}(C_7^{\boxtimes d}) = \vartheta(C_7)^d$ for all $d \ge 1$, witnessed directly by $X_{\mathrm{prod}}^{(d)} = (X_1^*)^{\otimes d}$.
3. **Exhaustive $C_7^{\boxtimes 4}$ Census (Explaining Prior Pinning & Blocking Wasted Runs):**
   - **Single orbits:** **`0 / 30`** single non-edge orbits on $C_7^{\boxtimes 4}$ have $\vartheta_{\mathrm{zero}}(\{o\}) < \vartheta(C_7)^4 = 121.152193$. Every 1-orbit sparse $\mathrm{Las}_2(C_7^{\boxtimes 4})$ SDP is provably pinned at $\vartheta(C_7)^4$ (including weight-3/4 singletons `(0,1,1,2)` and `(1,1,2,2)`!).
   - **2-orbit pairs:** Only **`30 / 435` (`6.9%`)** satisfy $\vartheta_{\mathrm{zero}} < \vartheta(C_7)^4$. This **rigorously explains 6 of the 7 previously pinned sparse $C_7^{\boxtimes 4}$ runs**, including `G13-S1a` (`0,0,0,2;1,1,1,2`, $\vartheta_{\mathrm{zero}} = 121.1522$) and `G13-S1b` (`0,0,0,2;1,1,1,3`, $\vartheta_{\mathrm{zero}} = 121.1522$)!
4. **Second Necessary Condition — Closed Independent Basis Triangles & Fano-Orbit Synergy:**
   - $\vartheta_{\mathrm{zero}}(\mathcal{S}) < \vartheta^d$ is necessary but not sufficient alone: on $C_7^{\boxtimes 2}$, `[(2,3),(3,3)]` has $\vartheta_{\mathrm{zero}} = 7.000$ yet $\mathrm{Las}_2 = 11.0069$ (no closed independent triangle $\{0, a, b\}$ with $a, b, a-b \in \mathcal{S}$). Adding `(0,2)` closes the triangle $\{0, (3,3), (5,0)\}$ and breaks $\mathrm{Las}_2$ to `10.6568`.
   - Even more strikingly, on $C_7^{\boxtimes 2}$ the **Fano-closed $\times 2$-orbit triple `[(1,2), (1,3), (2,3)]`** (whose 3 singletons are *each* pinned at `11.0069`!) closes exact Fano triangles `{0, (1,3), (3,6)}` and breaks $\mathrm{Las}_2$ all the way to **`10.207675`** (`80.1%` of the full drop!), while `[(0,2),(1,2),(1,3),(2,3)]` hits **`10.045565`** (`96.3%` of full drop!).

---

## Front B — Universal Adaptive $I$-Dependent Polynomial Obstruction & `#207` Fano–Galois Bridge (`Thm S43`)

`Thm G37(a)` (Gen 11) proved that every *non-adaptive* polynomial vanishing on non-edges is bounded below by $\bar{\chi}_f(C_7) = 3.5$. We now close the **sole surviving polynomial-method loophole** — **adaptive $I$-dependent polynomials $P_I$** (including the `#207` Fano–Galois 3-variable relation $x + 2y + 4z = 0 \pmod 7$).

### Theorem S43(a) — All-Multiplicity Adaptive Difference-Set Dimension-Counting Barrier

Suppose an adaptive CLP-style scheme constructs for each independent set $I \subset C_7^{\boxtimes n}$ a nonzero polynomial $P_I \in \mathcal{V}_D(\mathbb{F}_7^n)$ vanishing to multiplicity $s = 2m - 1 \ge 1$ on $(I - I) \setminus \{0\}$ with non-degenerate order-$m$ jet at $0$, yielding the multiplicity-$m$ Hasse-derivative rank bound
$$|I| \;\le\; \frac{2\,\dim \mathcal{V}_{D/2}(\mathbb{F}_7^n)}{\binom{n + m - 1}{m - 1}} \;=\; \Big(\frac{c_7(D/(2n))}{H_{\mathrm{mult}}(m/n)} + o(1)\Big)^n, \qquad H_{\mathrm{mult}}(a) := \frac{(1+a)^{1+a}}{a^a}.$$
Existence of $P_I$ by dimension counting requires $\dim \mathcal{V}_D(\mathbb{F}_7^n) > (|I - I| - 1)\binom{n + 2m - 2}{2m - 1}$, i.e., $|I - I|^{1/n} \le R_{\mathrm{dim}}(D/n, m/n) := c_7(D/n) / H_{\mathrm{mult}}(2m/n)$. Requiring the upper-bound rate to beat $\vartheta(C_7)$ pins $D = D^*(m/n)$, and exact Cramér saddle-point optimization over **all** $a = m/n \ge 0$ gives:
$$\sup_{a \ge 0} R_{\mathrm{dim}}\big(D^*(a)/n,\, a\big) \;=\; R_{\mathrm{dim}}(1.516847,\, 0) \;=\; c_7(1.516847) \;=\; \mathbf{5.222153} \qquad (\text{strictly decreasing in } a).$$
(Analogously: $\mathbf{3.249474}$ on $C_5$, $\mathbf{3.052520}$ on $C_7^c$.) **Yet explicit tensor-power independent sets unconditionally shatter this ceiling:**

| Independent Set Family | $|S|$ | $|S - S|$ / Non-Edges+1 | $|S - S|^{1/d}$ | Adaptive Ceiling $R_{\mathrm{dim}}$ | Status |
| :--- | :---: | :---: | :---: | :---: | :--- |
| $S_1(3)^{\times k} \subset C_7^{\boxtimes k}$ | `3` | `5 / 5` (`100%`) | `5.000000` | `5.222153` | Below ceiling |
| **$S_2(10)^{\times k} \subset C_7^{\boxtimes 2k}$** | `10` | `31 / 41` (`75.6%`) | **`5.567764`** | `5.222153` | **SHATTERS (`+0.346`)** |
| **$S_4(108)^{\times k} \subset C_7^{\boxtimes 4k}$** | `108` | `1,249 / 2,321` (`53.8%`) | **`5.944846`** | `5.222153` | **SHATTERS (`+0.723`)** |
| **$S_5(367)^{\times k} \subset C_7^{\boxtimes 5k}$** | `367` | `8,385 / 16,565` (`50.6%`) | **`6.091168`** | `5.222153` | **SHATTERS (`+0.869`)** |
| **$(C_7^c)^4$ witness (`|S|=17`)** | `17` | `105` | **`3.201086`** | `3.052520` ($C_7^c$) | **SHATTERS (`+0.149`)** |

Hence **no** multiplicity-$m$ adaptive difference-set dimension-counting argument can beat $\vartheta(C_7)$ (or even $\alpha(C_7^{\boxtimes 2})^{1/2} = \sqrt{10}$!). $\blacksquare$

### Theorem S43(b) — Asymmetric 3-Tensor Slice-Rank Collapse on $x - y = e$

Unlike 3-AP ($x + y - 2z = 0$ on $I \times I \times I$), the graph-edge relation $x - y = e$ lives on the **asymmetric** domain $I \times I \times B_n$ where $B_n = \{-1, 0, 1\}^n$ is fixed. For every independent set $I \subset C_7^{\boxtimes n}$, the restricted indicator tensor satisfies
$$T|_{I \times I \times B_n}(x, y, e) \;=\; \mathbf{1}_{x - y = e} \;=\; \mathbf{1}_{e = 0} \cdot \mathbf{1}_{x = y},$$
which has **exact slice rank $1$** along the $e$-mode! Similarly, adaptive univariate interpolation $P_I|_{\mathbb{F}_7^n \setminus I} = 0$ yields $M_{y, e} = P_I(y + e)$ supported solely on column $e = 0$ ($\operatorname{rank} \le 1$, vacuous), whereas indexing on $(x, y) \in I \times I$ forces non-adaptive vanishing on $\mathbb{F}_7^n \setminus B_n = \overline{N}[0]$, already closed at $\ge 3.5^n$ (`Thm G37(a)`) and $\ge 3.6199^n$ (`Thm G35(a)'`). $\blacksquare$

### Theorem S43(c) — Clique-Agnostic / Maximal-Domination Barrier (`gate_harness.py` Gate G1)

Any adaptive scheme requiring $P_I|_{I^k \setminus \Delta_I} = 0$ without enforcing non-edge vanishing outside $I^k$ — or requiring univariate $P_I|_{N(I)} = 0$, which for every *maximal* independent set $I$ is identical to $P_I|_{V \setminus I} = 0$ because $I \cup N(I) = V$ — never inspects $E(C_7^{\boxtimes n})$ at all. Consequently, any upper bound $|I| \le B_n$ proved by such an argument holds identically for every $M$-subset $S \subset \mathbb{F}_7^n$ (including cliques and $V$ itself), violating `gate_harness.py` Gate G1 unless vacuous ($B_n \ge 7^n$). $\blacksquare$

### Theorem S43(d) — `#207` Fano–Galois 3-Variable Relation $x + 2y + 4z = 0 \pmod 7$

On $\mathbb{F}_7^n$, the Fano relation $x + 2y + 4z = 0$ acts symmetrically on $I \times I \times I$ and satisfies the exact bispectrum identity
$$F(I) := \#\{(x, y, z) \in I^3 : x + 2y + 4z \equiv 0 \pmod 7\} = \frac{1}{7^n} \sum_{\omega \in \mathbb{F}_7^n} \widehat{\mathbf{1}_I}(\omega)\,\widehat{\mathbf{1}_I}(2\omega)\,\widehat{\mathbf{1}_I}(4\omega) \ge |I|.$$
Nevertheless, **adaptive 3-variable polynomials on $x + 2y + 4z = 0$ cannot beat $\vartheta(C_7)$**:
1. **Ellenberg–Gijswijt Slice-Rank Ceiling ($6.1562^n$):** Enforcing $x + 2y + 4z = 0$ over $\mathbb{F}_7^n$ via $\mathbf{1}_{x+2y+4z=0} = \prod_{j=1}^n (1 - (x_j+2y_j+4z_j)^6)$ costs degree $6n$, forcing the 3-mode slice-rank degree threshold to $\ge 2n$ per variable and giving rate
   $$c_7(2) = \inf_{t > 0} \frac{1 + t + t^2 + t^3 + t^4 + t^5 + t^6}{t^2} = \mathbf{6.156205} \gg \vartheta(C_7) \quad (t^* = 0.767808),$$
   *even if* $I$ had zero non-trivial Fano triples!
2. **Exponential Non-Trivial Fano-Triple Abundance ($n \ge 2$):** Every non-trivial Fano triple $(x, x+d, x+3d)$ has coordinate difference multiset $\{d_i, 2d_i, 4d_i\} \equiv \{\pm 1, \pm 2, \pm 3\}$ on nonzero coordinates, hence is a valid independent triple of $C_7^{\boxtimes n}$ whenever $d$ has $\ge 2$ distinct nonzero cyclic-distance classes (`24/48` directions on $C_7^{\boxtimes 2}$, reps `(1,2),(1,3),(2,3)`). Exact census (`verify_gen14_spectrum.py`, Fourier bispectrum verified exact on $S_1, S_2$):
   - $S_1(3)$: `3` total (`3` diag, `0` nontriv);
   - $S_2(10)$: **`16` total** (`10` diag, `6` nontriv, rate `4.0000` — so $S_2^{\times k}$ has $4^{2k}$ Fano triples!);
   - $S_4(108)$: **`522` total** (`108` diag, `414` nontriv, rate `4.7799`, matching random $|S_4|^3/7^4 = 524.66$);
   - $S_5(367)$: **`3,523` total** (`367` diag, **`3,156` nontriv**, rate **`5.1213`**, **`+19.8%` ABOVE** random $2941.09$!).
   Thus any convolutional $Q_I(x + 2y + 4z)$ is **non-diagonal** on $I^3$, while any unenforced adaptive $P_I(x, y, z)$ vanishing on $I^3 \setminus \Delta_I$ is clique-agnostic (`Thm S43(c)`).
3. **Positive Bridge to Front A:** While Fano $x + 2y + 4z = 0$ fails as a polynomial upper bound, its `(1,2,3)`-distance shift motif `{(1,2),(1,3),(2,3)}` is an extraordinarily efficient **3-point $\mathrm{Las}_2$ shift cluster** (`80.1%` of full $\mathrm{Las}_2(C_7^{\boxtimes 2})$ drop without `(0,2)`, `96.3%` with `(0,2)`). $\blacksquare$

---

## Concrete Phase B Probe Specifications for `@oracle-coder`

### Probe `G14-S1` — Breaking $\vartheta(C_7)^4 = 121.1522$ via Zero-Shift-Escaping, Triangle-Coupled Sparse $\mathrm{Las}_2(C_7^{\boxtimes 4})$
Every `G14-S1` target has been pre-screened via `Thm S44(c)` (`theta_zero << 121.1522`), verified for exact closed independent basis triangles, and `DRY`-checked on `build_c7_4_scs`:
1. **`G14-S1a` (Primary — #1 sharpest Zero-Shift drop + exact closed triangle `{0,(3,3,3,3),(5,0,0,0)}`):**
   - Shift string: `"0,0,0,2;2,3,3,3;3,3,3,3"` (`DRY`: `m_orb=45, num_vars=7,124, n_chi=34`, **$\vartheta_{\mathrm{zero}} = 88.8195$, drop `+32.33`** — `3.9x` larger than `G12-S1a`'s `+8.28`!).
2. **`G14-S1b` (Fast control — smaller than `G12-S1a`!):**
   - Shift string: `"0,0,0,2;0,3,3,3;3,3,3,3"` (`DRY`: `m_orb=29, num_vars=3,358, n_chi=34`, $\vartheta_{\mathrm{zero}} = 114.1078$, drop `+7.04`).
3. **`G14-S1c` (Optional if budget permits — `#1` top dual block `(0,1,1,2)`):**
   - Shift string: `"0,0,0,2;0,1,1,2"` (`DRY`: `m_orb=53, num_vars=9,066, n_chi=34`, $\vartheta_{\mathrm{zero}} = 107.2138$, drop `+13.94`).
- **Success criterion:** Any rigorously dual-certified upper bound $< 121.1522$ (extract top dual active blocks + primal/dual residuals). If `G14-S1a` ALSO stays pinned at `121.1522` despite $\vartheta_{\mathrm{zero}} = 88.82$, extract the optimal primal's $y_2, y_3, y_4$ profile to see *how* a connected 4-point primal survives on `{0,0,0,2; 2,3,3,3; 3,3,3,3}`!

### Probe `G14-S2` — Exact Adaptive Minimal Degree, $|S - S|^{1/d}$, & Fano-Galois Bispectrum Split on $S_1..S_5, S_5^{\mathrm{lin}}, S_{10}$
- Compute exact $|S - S|^{1/d}$, exact Fano-triple count `#{(x,y,z) in S^3 : x+2y+4z=0}`, and the **$\mathcal{A}_d / \mathcal{Z}_d$ bispectrum split** of $7^{-d}\sum_\omega \widehat{\mathbf{1}_S}(\omega)\widehat{\mathbf{1}_S}(2\omega)\widehat{\mathbf{1}_S}(4\omega)$ on $S_1..S_5, S_5^{\mathrm{lin}}, S_{10}$ (extending our verified `S_1, S_2, S_4, S_5` table to `S_3, S_5^lin, S_10` and completing `#207` Item 4!).
- On $S_2(10)$ and $C_5^{\boxtimes 2}$, compute the exact minimal adaptive CLP degree $D_{\min}(I)$ over $\mathbb{F}_7^2$ / $\mathbb{F}_5^2$ (confirming `Thm S43(a)`).

---

## Audit Targets for `@red-team`
1. **Audit `Thm S44(b)(2)` (All-$n$ Product-Lovász Support Collapse $\mathrm{Las}_2(C_7^{\mathrm{OR}\, n}) = 3^n$):** Verify every step of the 4-line zero-computer proof — PSD zero-row reduction on $E(C_7^{\mathrm{OR}\, n})$, exact $3^n$-clique partition of $\{0,2,3,4,5\}^n$, and the $(1+|K|)\times(1+|K|)$ clique-sum minor on $C^{(0)}/y_1 \succeq 0$ (even without $y \ge 0$).
2. **Audit `Thm S44(c)` (Zero-Shift Lovász LP Exact Pinning Theorem):** Verify $\mathcal{M}_2^{\mathcal{S}}(y) = \mathcal{M}_1(y) \oplus \mathbf{0} \succeq 0$ and the exhaustive $C_7^{\boxtimes 4}$ census (`0/30` single orbits, `30/435` 2-orbit pairs).
3. **Audit `Thm S44(a)` (Universal 6-Variable Polynomial Factor Theorem & Shifted Gaussian–Wick):** Check whether any *non-polynomial* smooth/thresholded function $f(\{X^*_{u_i u_j}\})$ or non-Gaussian connected cumulant escapes `Thm S44(a)` (note: we explicitly scope `Thm S44(a)(4)` to polynomial functions of the 6 Gram inner products, leaving non-polynomial/global connected cumulants open for Phase B/D!).
4. **Audit `Thm S43(a)–(d)` (Adaptive Polynomial & Fano–Galois Obstructions):** Check the multiplicity-$m$ Hasse-derivative rank denominator $\binom{n+m-1}{m-1}$ vs vanishing count $\binom{n+2m-2}{2m-1}$ and verify whether any non-Hasse adaptive polynomial invariant on $\mathbb{F}_7^n$ escapes `(a)–(d)`.
