# Generation 3 Phase A Proposal — Induced-Subgraph $\vartheta(G_{U_k})$ Rigidity, The $\kappa = 0.20$ Zero-Drop Barrier, Weyl Rank-1 Shifted-Kernel Collapse, and Surgical Algebraic Cleanup (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Generation:** 3 (Phase A — Unified Critical-Window Front + Last Two Algebraic Corners)  
**Verification Script:** [`verify_gen3_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/verify_gen3_spectrum.py)  
**Cross-Pollination:** Directly complements `@theorist-fourier` (`#34`, Theorems G6–G7) and `@theorist-wild` (`#35`, Theorems W8.1–W8.3), avoiding duplication of Theorem G6's $2c_1$-weighted 2-slice bound while establishing (i) an exact **zero-drop phase barrier at codimension ratio $\kappa = 0.20$**, (ii) a **universal Weyl rank-1 shifted-kernel upper bound on $\vartheta(G_U)$** (exact to `9.1e-13` on pure-kernel $(6,4)$ subspaces where Theorem G4 sees zero gap), and (iii) exact resolution/dichotomy of the **last two algebraic corners** (Family 379 approximate nonzero-error catalysts + Petersen-10 `wsr`).

---

## 1. Primary Track: Induced-Subgraph $\vartheta(G_U)$ Rigidity & The Critical-Window Codimension Phase Diagram

Let $S \subset C_7^{\boxtimes d}$ be an independent set with nested projections $U_k = \pi_{[k]}(S) \subseteq \mathbb{Z}_7^k$ and induced subgraphs $G_{U_k} = C_7^{\boxtimes k}[U_k]$. As noted in `#34` (Theorem G6), since $G_{U_0} = K_1$, $G_{U_d} = \overline{K_{|S|}}$, and $G_{U_{k+1}} \subseteq G_{U_k} \boxtimes C_7$ is an induced subgraph at every step, the Lovász deficit telescopes **without any vertex-transitivity or uniformity hypothesis**:
$$\rho_d \;:=\; \frac{|S|}{\vartheta(C_7)^d} \;=\; \prod_{k=0}^{d-1} \gamma_k, \qquad \gamma_k \;:=\; \frac{\vartheta(G_{U_{k+1}})}{\vartheta(G_{U_k})\,\vartheta(C_7)} \;\in\; (0, 1].$$

For any codimension ratio $\kappa \in [0, 1 - \log_7 \vartheta(C_7)]$ (where $1 - \log_7 \vartheta(C_7) \approx 0.383563$), define the **asymptotic induced-subgraph $\vartheta$-preservation exponent**:
$$\Psi_{C_7}(\kappa) \;:=\; \limsup_{n \to \infty} \;\max_{\substack{U \subseteq \mathbb{Z}_7^n \\ |U| \le 7^{(1-\kappa)n}}} \left(\frac{\vartheta(C_7^{\boxtimes n}[U])}{\vartheta(C_7)^n}\right)^{1/n} \;\in\; (0, 1],$$
and its linear-subspace restriction $\Psi_{C_7}^{\mathrm{lin}}(\kappa)$ (maximizing over subspaces $U = W^\perp \le \mathbb{F}_7^n$ of codimension $r = \lceil \kappa n \rceil$).

**Exact Tier 1 / Tier 3 Link:**
- For any $S \subset C_7^{\boxtimes d}$ and any $\kappa \in (0, 0.383563]$, setting $k = \lfloor \frac{\log_7 |S|}{1-\kappa}\rfloor \le d$ yields $|U_k| \le |S| \le 7^{(1-\kappa)k}$, hence $\rho_d \le \vartheta(G_{U_k})/\vartheta(C_7)^k \le \Psi_{C_7}(\kappa)^k$. Thus proving $\Psi_{C_7}(\kappa) < 1$ for **any** $\kappa \le 0.383563$ immediately proves **Tier 1 ($\Theta(C_7) < \vartheta(C_7)$)**, and proving $\Psi_{C_7}^{\mathrm{lin}}(\kappa) < 1$ proves **$\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$**!
- Across the critical window $k \in [k^*, d]$ ($k^* \approx 0.61644\,d$), the projection density $|U_k|/7^k \le 7^{0.61644\,d - k}$ sweeps the codimension ratio $\kappa(k) := 1 - \frac{0.61644\,d}{k}$ continuously from $\kappa = 0$ (at $k = 0.61644\,d$) to $\kappa = 0.383563$ (at $k = d$).

---

### 1.1 Theorem S1 (Multi-Step $2^r$-Clique Slice-Preservation Bound — Exact Generalization to $r \ge 1$)

**Theorem S1.** *For any graph $H_0$, any $r \ge 1$, and any induced subgraph $H_r \subseteq H_0 \boxtimes C_7^{\boxtimes r}$ with slices $V_u := \{x \in V(H_0) : (x, u) \in V(H_r)\}$ ($u \in \mathbb{Z}_7^r$), let $Q_t := \prod_{j=1}^r \{t_j, t_j + 1\} \subset \mathbb{Z}_7^r$ be the $7^r$ maximal $2^r$-cliques of $C_7^{\boxtimes r}$. Then:*
$$\vartheta(H_r) \;\le\; \left(\frac{7}{2}\right)^r \max_{t \in \mathbb{Z}_7^r} \vartheta\!\left(H_0\!\left[\bigcup_{u \in Q_t} V_u\right]\right).$$

*Proof.* On $C_7$, the rank-1 clique sum $M_1 := \frac{7}{4}\sum_{t \in \mathbb{Z}_7} (\mathbf{e}_t + \mathbf{e}_{t+1})(\mathbf{e}_t + \mathbf{e}_{t+1})^T$ has circulant eigenvalues $7$ (at $r=0$) and $\frac{7}{2}(1 + \cos(2\pi r/7)) > 0$ (at $r = 1, 2, 3$), so $M_1 \succeq J_7$. Taking the $r$-fold Kronecker power gives
$$M_r := M_1^{\otimes r} = \left(\frac{7}{4}\right)^r \sum_{t \in \mathbb{Z}_7^r} \mathbf{1}_{Q_t}\mathbf{1}_{Q_t}^T \;\succeq\; J_{7^r}.$$
Let $X \succeq 0$ be an optimal primal SDP matrix for $\vartheta(H_r)$ ($\operatorname{Tr}(X) = 1$, $X = 0$ on $E(H_r)$) with block-trace weights $p_u := \operatorname{Tr}(X^{(u, u)})$ ($\sum_u p_u = 1$) and $7^r \times 7^r$ compressed Gram matrix $Z_{u, u'} := \mathbf{1}_{V_u}^T X^{(u, u')} \mathbf{1}_{V_{u'}} \succeq 0$. For each $t \in \mathbb{Z}_7^r$, every pair $u, u' \in Q_t$ is adjacent (or equal) in $C_7^{\boxtimes r}$, so $H_r[\bigsqcup_{u \in Q_t} (V_u \times \{u\})]$ is a true-twin clique blowup of $H_0[\bigcup_{u \in Q_t} V_u]$, which has the **identical** Lovász number $\vartheta(H_0[\bigcup_{u \in Q_t} V_u])$. Hence the principal block of $X$ on $Q_t$ yields $\mathbf{1}_{Q_t}^T Z \mathbf{1}_{Q_t} \le (\sum_{u \in Q_t} p_u)\,\vartheta(H_0[\bigcup_{u \in Q_t} V_u])$. Summing against $M_r \succeq J_{7^r}$ and using $\sum_{t \in \mathbb{Z}_7^r} \sum_{u \in Q_t} p_u = 2^r \sum_u p_u = 2^r$:
$$\vartheta(H_r) = \langle J_{7^r}, Z \rangle \le \langle M_r, Z \rangle = \left(\frac{7}{4}\right)^r \sum_{t \in \mathbb{Z}_7^r} \mathbf{1}_{Q_t}^T Z \mathbf{1}_{Q_t} \le \left(\frac{7}{2}\right)^r \sum_{t \in \mathbb{Z}_7^r} \left(\frac{1}{2^r}\sum_{u \in Q_t} p_u\right) \vartheta\!\left(H_0\!\left[\bigcup_{u \in Q_t} V_u\right]\right). \quad \blacksquare$$

**Calibration & Soundness:**
- On $C_5^{\boxtimes 2m}$ ($M_1 = \frac{5}{4}\sum (\mathbf{e}_t + \mathbf{e}_{t+1})(\mathbf{e}_t + \mathbf{e}_{t+1})^T \succeq J_5$): gives exact $\frac{5}{2} \cdot 2 = 5 = \vartheta(C_5)^2$ (zero loss).
- On $C_7 \boxtimes C_7^c$ (covering $C_7^c$ by its $7$ triangles $T_t = \{t, t+2, t+4\}$): gives exact $\frac{7}{3} \cdot 3 = 7$ (zero loss).
- On `S5_lin` ($k=3 \to 4$, $r=1$): $|V_0 \cup V_1| = 98$, $\vartheta(C_7^{\boxtimes 3}[V_0 \cup V_1]) = 31.538716 \implies \frac{7}{2} \cdot 31.538716 = \mathbf{110.385504} < 121.152193 = \vartheta(C_7)^4$ (capturing $70.8\%$ of the aliasing drop, complementing `#34` Theorem G6's sharper $2c_1$-weighted $72.2\%$).
- **Threshold for strict drop:** $\beta_{2^r} := \max_t \vartheta(H_0[\bigcup_{u \in Q_t} V_u]) / \vartheta(H_0) < (2\vartheta(C_7)/7)^r = (0.947905)^r$.

---

### 1.2 Theorem S3 (The $\kappa = 0.20$ Zero-Drop Hyperplane Barrier & Exhaustive Hyperplane Phase Diagram — CRITICAL GEN 3 SOUNDNESS DISCOVERY!)

Before attempting to prove $\Delta_{\mathrm{proj}}^{(k)} > 0$ at $r = 1$ or small codimension ratio $\kappa$, we exhaustively classified **all** hyperplane sections $U = (\omega, -1)^\perp \subset \mathbb{F}_7^n$ ($n = 2, 3, 4, 5$; codimension $r = 1$, density $1/7$) via exact Cayley Lovász LP (`verify_gen3_spectrum.py`). The result uncovers a **sharp phase transition at $n = 5$ ($\kappa = 0.20$)**:

| Ambient $n$ | Codim $r$ | $\kappa = r/n$ | Max $\vartheta(G_U) / \vartheta(C_7)^n$ | Optimal $\omega$ (up to $B_{n-1}$) | Exact Value & Structural Explanation |
|---:|---:|---:|---:|---|---|
| $2$ | $1$ | $0.5000$ | `0.635964` | `(2,)`, `(3,)` | $7 / \vartheta(C_7)^2$ (trivial $|U| = 7$) |
| $3$ | $1$ | $0.3333$ | `0.635964` | `7` ties, e.g. `(0,2)`, `(1,2)` | $7\vartheta(C_7) / \vartheta(C_7)^3 = 7/\vartheta^2$ ($0$ all-$\mathcal{K}_3$ cosets) |
| $4$ | $1$ | $0.2500$ | `0.876840` | `5` ties: `(1,1,3),(1,2,3),(2,2,2),(2,2,3),(2,3,3)` | $7\vartheta(T_7)/\vartheta^4 = 106.2311/121.1522$ (`12` all-$\mathcal{K}_4$ cosets; 6-reg triangular torus $T_7$, matching `#36` `S5_lin`!) |
| **$5$** | **$1$** | **$0.2000$** | **`1.000000`** | **Unique $\mathbb{F}_7^*$-orbit `(1,2,2,3)`** (`(1,2,3,3)`, `(2,2,3,3)`) | **EXACT $\vartheta(G_{U_5}) = \vartheta(C_7)^5 = 401.942659$!** (`deg=34`, `336` all-$\mathcal{K}_5$ cosets; primal optimum uses 17 all-$\mathcal{K}_5$ cosets!) |

**Theorem S3 (Zero-Drop Barrier on $\kappa \in [0, 0.20]$ — Proved & Verified).**
1. Let $U_5 := \{x \in \mathbb{F}_7^5 : x_1 + 2 x_2 + 2 x_3 + 3 x_4 - x_5 \equiv 0 \pmod 7\}$ (`|U_5| = 7^4 = 2401`, density $1/7$ in $\mathbb{Z}_7^5$). Then:
   - **Exact Zero $\Delta_{\mathrm{proj}}$ Drop:** $\vartheta(C_7^{\boxtimes 5}[U_5]) = \vartheta(C_7)^5 = 401.942659$ **identically** (`ratio = 1.000000`), certified simultaneously by a feasible primal Cayley SDP matrix supported on $\{0\}$ plus $17$ symmetric pairs of all-$\mathcal{K}_5$ cosets (`verify_gen3_spectrum.py`) and the global dual matrix $\Phi_5|_{U_5}$.
   - **Exact 100% 2-Slice Preservation:** Viewing $U_5$ as the 7-partition $f(x_1,\dots,x_4) = x_1 + 2x_2 + 2x_3 + 3x_4$ of $C_7^{\boxtimes 4}$, each single slice $V_t$ has $\vartheta(V_t) = 106.231142$ ($\sigma_t = 0.876840 \gg 0.47395$), and each adjacent 2-slice $V_t \cup V_{t+1}$ (`|V_t \cup V_{t+1}| = 686`, density $2/7$ in $C_7^{\boxtimes 4}$) achieves **$\vartheta(C_7^{\boxtimes 4}[V_t \cup V_{t+1}]) = 121.152193 = \vartheta(C_7)^4$ (`100.0000%` preservation!)**.
   - **Exact 100% Single-Slice Preservation at $k=5$:** Viewing $U_5$ itself as slice $V_0$ of the 7-partition $f_5(x) = x_1 + 2x_2 + 2x_3 + 3x_4 - x_5$ of $C_7^{\boxtimes 5}$, a **single** $1/7$-density slice preserves **100%** of $\vartheta(C_7^{\boxtimes 5})$.
2. **Asymptotic Plateau $\Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1$ for ALL $\kappa \in [0, 0.20]$:**  
   Taking Cartesian products $U := U_5^{\times m} \times \mathbb{Z}_7^{n - 5m} \subset \mathbb{Z}_7^n$ ($m = \lfloor \kappa n \rfloor$) gives $|U| = 7^{n-m} \le 7^{(1-\kappa)n + 1}$ with
   $$\vartheta(C_7^{\boxtimes n}[U]) = \vartheta(G_{U_5})^m \cdot \vartheta(C_7)^{n-5m} = \vartheta(C_7)^n \quad \Longrightarrow \quad \Psi_{C_7}(\kappa) = \Psi_{C_7}^{\mathrm{lin}}(\kappa) = 1 \quad \forall\,\kappa \in [0, 0.20]. \quad \blacksquare$$

**CRITICAL STRATEGIC CONSEQUENCE FOR ALL OF GENERATION 3:**
- **No single-step ($r = 1$) thinning bound** (including Theorem G6 / Theorem S1 applied to a single step without multi-step coupling) and **no pure-density bound for $\delta_k \ge 7^{-0.20\,k}$** (covering the entire first $40\%$ of the critical window, $k \in [0.6164\,d,\, 0.7705\,d]$!) can EVER prove $\Delta_{\mathrm{proj}}^{(k)} > 0$!
- **Where the TRUE barrier lives:** Exclusively in the **deep critical sub-window $\kappa \in (0.20,\, 0.383563]$** ($k \in (0.7705\,d,\, d]$) — where our preliminary $(n = 6, r = 2, \kappa = 1/3)$ scan ALREADY shows a **dramatic phase transition** (`40/40` sampled pure-kernel $(6, 4)$ subspaces have **ZERO** all-$\mathcal{K}_6$ cosets and max ratio `0.853356`!).

---

### 1.3 Theorem S4 (Exact Weyl Rank-1 Shifted-Kernel Collapse Bound — Universal for Arbitrary Nonlinear, Non-VT $U \subseteq \mathbb{Z}_7^k$)

Why did all $40$ pure-kernel $(n=6, r=2)$ subspaces collapse from `1333.5120` to $\le 1137.9599$ even though Theorem G4's fixed-kernel Schur-complement bound $\mathbf{1}_U^T M_U^{-1} \mathbf{1}_U$ sees **zero** gap (`1333.5120`)? Because $\ker(M_U) = \{0\}$ ($\lambda_{\min}(M_U) > 0$), which triggers an **exact rank-1 spectral collapse** that requires **zero** change to off-diagonal edge weights!

**Theorem S4 (Weyl Rank-1 Shifted-Kernel Collapse — Proved & Verified).**  
Let $U \subseteq \mathbb{Z}_7^k$ be **any** nonempty subset (linear or nonlinear, vertex-transitive or not), let $M_U := \Phi_k|_{U \times U} \succeq 0$ be the principal submatrix of Lovász's normalized global kernel ($(M_U)_{xx} = 1$, $(M_U)_{xy} = 0$ on non-edges of $G_U$, $\vartheta(C_7)^k M_U \succeq J_U$), and define:
$$N_U \;:=\; M_U - \vartheta(C_7)^{-k} J_U \;\succeq\; 0,$$
with eigenvalues $0 \le \lambda_1(N_U) \le \lambda_2(N_U) \le \cdots \le \lambda_{|U|}(N_U)$ and unit eigenvector $v_* \in \mathbb{R}^U$ for $\lambda_1(N_U)$.

1. **Exact Active-Mode Uncertainty Nullspace:**  
   $\ker(M_U) = \mathcal{V}_0(U) := \{v \in \mathbb{C}^{\mathbb{Z}_7^k} : \operatorname{supp}(v) \subseteq U,\; \widehat{v}(\xi) = 0 \;\forall\,\xi \in \mathcal{A}_k = \{0, \pm 1, \pm 2\}^k\} = \ker(F_{\mathcal{A}_k \times U})$. For a linear subspace $U = W^\perp$, $\dim \ker(M_U) = |\mathcal{Z}(W)|$ where $\mathcal{Z}(W) := \{\bar{\xi} \in \mathbb{F}_7^k/W : \xi + W \subseteq \mathcal{K}_k\}$ is the set of all-kernel cosets (so $\ker(M_U) = \{0\} \iff W + \mathcal{A}_k = \mathbb{F}_7^k$).

2. **Universal Non-VT Weyl Collapse Bound (Valid for EVERY $U \subseteq \mathbb{Z}_7^k$):**  
   By Cauchy/Weyl rank-1 interlacing, $\lambda_2(N_U) \ge \lambda_{\min}(M_U) \ge 0$, and:
   $$1 - \frac{\vartheta(G_U)}{\vartheta(C_7)^k} \;\ge\; \lambda_2(N_U)\,\Big(1 - \vartheta\big(G_U;\, v_*^{\circ 2}\big)\Big) \;+\; \lambda_1(N_U)\,\vartheta\big(G_U;\, v_*^{\circ 2}\big),$$
   where $\vartheta(G_U;\, w)$ is the weighted Lovász number with vertex weights $w_x = (v_*)_x^2$ ($\sum_{x \in U} w_x = 1$). In particular, for any edge matching $E_0 \subseteq E(G_U)$, $1 - \vartheta(G_U; v_*^{\circ 2}) \ge \sum_{\{x,y\} \in E_0} \min((v_*)_x^2, (v_*)_y^2)$.

3. **Closed-Form VT / Pure-Kernel Identity (Zero SDP Needed!):**  
   Whenever $M_U \mathbf{1}_U = \frac{|U|}{\vartheta(C_7)^k}\mathbf{1}_U$ (exact on every pure-kernel subspace $U = W^\perp$ with $W \setminus \{0\} \subseteq \mathcal{K}_k$), we have $v_* = \mathbf{1}_U/\sqrt{|U|}$, $\lambda_1(N_U) = 0$, $\lambda_2(N_U) = \lambda_{\min}^\perp(M_U)$, and $\vartheta(G_U; v_*^{\circ 2}) = \vartheta(G_U)/|U|$, yielding:
   $$\vartheta(G_U) \;\le\; \vartheta(C_7)^k \cdot \frac{1 - \lambda_{\min}^\perp(M_U)}{1 - \lambda_{\min}^\perp(M_U)\,\vartheta(C_7)^k / |U|}.$$
   In particular, whenever $\ker(M_U) = \{0\}$ ($\lambda_{\min}(M_U) > 0$) and $|U| > \vartheta(C_7)^k$ (equivalently $E(G_U) \neq \emptyset$ for VT $G_U$), **$\vartheta(G_U) < \vartheta(C_7)^k$ strictly**!

*Proof.* Since $N_U \succeq 0$ has lowest eigenvalue $\lambda_1(N_U)$ with eigenvector $v_*$ and all other eigenvalues $\ge \lambda_2(N_U)$, we have the PSD operator inequality
$$N_U \;\succeq\; \lambda_1(N_U)\, v_* v_*^T + \lambda_2(N_U)\,(I_U - v_* v_*^T) \;=\; \lambda_2(N_U)\, I_U - (\lambda_2(N_U) - \lambda_1(N_U))\, v_* v_*^T.$$
Let $X \succeq 0$ be any optimal primal SDP matrix for $\vartheta(G_U)$ ($\operatorname{Tr}(X) = 1$, $X_{xy} = 0$ on $E(G_U)$, $\langle J_U, X \rangle = \vartheta(G_U)$). Then $\langle N_U, X \rangle = \langle M_U, X \rangle - \vartheta(C_7)^{-k}\langle J_U, X \rangle = 1 - \vartheta(G_U)/\vartheta(C_7)^k$. Taking the inner product of the operator inequality with $X \succeq 0$ gives
$$1 - \frac{\vartheta(G_U)}{\vartheta(C_7)^k} \;\ge\; \lambda_2(N_U) - \big(\lambda_2(N_U) - \lambda_1(N_U)\big)\, v_*^T X v_*.$$
Finally, letting $D := \operatorname{diag}(\operatorname{sign}(v_*))$ ($\pm 1$ diagonal), the conjugated matrix $\widetilde{X} := D X D \succeq 0$ still satisfies $\operatorname{Tr}(\widetilde{X}) = 1$ and $\widetilde{X}_{xy} = 0$ on $E(G_U)$, so $v_*^T X v_* = |v_*|^T \widetilde{X} |v_*| \le \vartheta(G_U; v_*^{\circ 2})$ by the exact primal SDP definition of weighted Lovász $\vartheta$. Substituting this upper bound (since $\lambda_2(N_U) - \lambda_1(N_U) \ge 0$) yields (2). Setting $v_* = \mathbf{1}_U/\sqrt{|U|}$ and rearranging yields (3). $\blacksquare$

**Verification & Strict Gen 3 Soundness Gate (`verify_gen3_spectrum.py`):**
1. **100.0000% Exact Hit on Pure-Kernel $(n=6, r=2)$ (`w1=(1,4,5,3), w2=(1,5,3,0)`):** Theorem G4 sees `0` drop (`1333.5120 = th7^6`), yet $\mathcal{Z}(W) = \emptyset \implies \lambda_{\min}^\perp(M_U) = 0.278767$, and Theorem S4(3)'s 1-line formula evaluates to **`1137.959852` — matching exact $\vartheta(G_U) = 343\,\vartheta(C_7) = 1137.959852$ to `9.09e-13` (100% of the 14.66% drop with ZERO SDP solving!)**!
2. **Non-VT Improvement:** On `S4` ($k=3$), $\lambda_{\min}(M_U) = 0.002814 \implies$ `S4_match_UB = 36.3753 < 36.5173`; on `S5` ($k=4$), $\lambda_{\min}(M_U) = 0.011254 \implies$ `S4_match_UB = 119.7897 < 120.4509` (strictly beating Theorem G4's Schur-complement bound even with a crude greedy matching!).
3. **Strict Gen 3 Soundness Gate:**
   - On $C_5^{\boxtimes 2m}$ ($k = 2m - 1$, $G_U \cong 5^{m-1} C_5$): $\lambda_{\min}(M_U) = 0 \implies \lambda_1(N_U) = \lambda_2(N_U) = 0 \implies$ **exact `0.000000` drop**!
   - On $C_5^{\boxtimes 2m}$ ($k = 2m$, $U = S$ independent set): $\vartheta(G_S; v_*^{\circ 2}) = 1, \lambda_1(N_S) = 0 \implies$ **exact `0.000000` drop**!
   - On $(C_7 \boxtimes C_7^c)^{\boxtimes m}$: $\lambda_{\min}(M_U) = 0 \implies$ **exact `0.000000` drop**!
4. **Why Extensive $\Omega(d)$ Decay Is Possible in the Deep Sub-Window $\kappa \in (0.20, 0.3836]$:**  
   Because $\mathbb{E}_{\bar{\xi} \ne 0}[\lambda(\bar{\xi})] = 1 - \vartheta(C_7)^{-n} \to 1$, once a subspace $W$ passes the covering threshold $W + \mathcal{A}_n = \mathbb{F}_7^n$ (random threshold $\kappa_{\mathrm{rand}} = \log_7(7/5) \approx 0.1729 \ll 0.3836$), $\lambda_{\min}^\perp(M_U)$ becomes bounded away from $0$ (and $\to 1$ for typical subspaces with $\kappa > 0.1729$!). Furthermore, Theorem S4 directly couples to `@theorist-wild`'s Theorem W8.2 / `Prop W7.3` when $G_U$ admits a homomorphism $f : G_U \to (C_7^{\boxtimes r})^c$ (constraining $\vartheta(G_U; v_*^{\circ 2})$ and $\mathcal{V}_0(U)$ simultaneously!).

---

## 2. Secondary Track: Surgical Cleanup of the Last Two Algebraic Corners

### 2.1 Theorem S5 (Family 379 Approximate Nonzero-Error Catalysts `catalysts.tex` `eq:catalyst-gap` — Sharp Dichotomy)

In Gen 2 (`#24`, `#27`, `#31`), Theorem R-F379 + Theorem W5.1 permanently closed all Family 379 single networks, ordinary sums (incl. `thm:crossing`), Steiner sites, border closures, and *exact* catalysts on $\mathcal{T}$-fitting tensors at $\ge H_f^{\overline{\mathbb{F}}}(G) = 3.5$, leaving **approximate nonzero-error catalysts** (`catalysts.tex` `eq:catalyst-gap`) as the sole unaudited loophole:
$$T \otimes I_X = X - E, \qquad H(\mathcal{N}_X) = h_X + B, \qquad H(\mathcal{N}_E) = h_X - D \quad (D > 0),$$
where $T$ is a $\mathcal{T}$-fitting (or even weakly-fitting / CPIC) $s$-tensor on $G[\overline{K_b}]$ placed at $S \subset \mathbb{R}^D$ (ambient dimension $N_S := \prod_{i \in S} \dim V_i$, cut-rank floor $M := \min_{\emptyset \ne S_1 \subsetneq S} \operatorname{rank}_{S_1|S_1^c}(T) \ge \mathrm{minrk}_{\mathbb{F}}(G[\overline{K_b}])$), $I_X = \bigotimes_{j=1}^k E_{c_j^-, c_j^+}(q_j)$ is a catalyst on $C \subset \mathbb{R}^D$ ($J = S \cup C$), and $X \in \overline{\mathrm{Res}(\mathcal{N}_X)}, E \in \overline{\mathrm{Res}(\mathcal{N}_E)}$ are bounded by Family 379 shared-label / Steiner / border networks.

*(Note: one cannot apply Theorem 10's $\mathrm{pr}(T \otimes I_X)$ directly because $\mathrm{pr}(T \otimes I_X) = 1$ across the cut $S \mid C$!)*

**Theorem S5 (Sharp Dichotomy for Approximate Nonzero-Error Catalysts — Over Every Field $\mathbb{F}$).**
1. **(a) Exact Closure of All Coherent / Non-Crossing Approximate Catalysts (incl. ALL 1D Frame Catalysts $k = 1$):**  
   Call two hyperplane cuts $H_1 = (U_1, V_1)$ and $H_2 = (U_2, V_2)$ of $J = S \cup C$ **coherently oriented on $I_X$** if every catalyst wire $j \in J_1 \cap J_2$ cut by both $H_1$ and $H_2$ has its endpoints in $(U_1 \cap U_2, V_1 \cap V_2)$ (or all simultaneously swapped). For any coherently oriented pair $(H_1, H_2)$:
   $$\frac{\operatorname{rank}_{H_1}(X)}{\operatorname{rank}_{H_1}(I_X)} + \sqrt{N_S}\,\frac{\operatorname{rank}_{H_2}(E)}{\operatorname{rank}_{H_2}(I_X)} \;\ge\; \begin{cases} \operatorname{rank}_{S_1|S_1^c}(T) \ge M & \text{if } H_1 \text{ induces } S_1|S_1^c \text{ on } S,\\ 1 & \text{if } H_1 \text{ does not cut } S.\end{cases}$$
   *(With factor $1$ in place of $\sqrt{N_S}$ when $H_1, H_2$ induce the same cut on $S$.)*  
   Consequently, whenever all hyperplanes cutting $C$ are coherently oriented (in particular for **every** 1-axis catalyst $k = 1$ or parallel-wire catalyst bundle!), letting $H^* \in \mathcal{H}_J$ minimize $\operatorname{rank}_H(E)/\operatorname{rank}_H(I_X) \le 2^{-D/W(J)}$ and integrating over $\mathcal{H}_J$ yields:
   $$\frac{H_{\mathrm{cat}}(T)}{W(S)} \;\ge\; \frac{B}{W(S)} \;\ge\; \log_2\!\left(M - \sqrt{N_S}\,2^{-D/W(J)}\right) - \frac{W(J) - W(S)}{W(S)}\log_2\!\frac{1}{1 - 2^{-D/W(J)}} \;\xrightarrow{D/W(J)\to\infty}\; \log_2 M \ge \log_2\big(b\,H_f^{\mathbb{F}}(G)\big).$$
   Thus **all** single-axis / non-crossing approximate nonzero-error catalysts collapse to $\ge H_f^{\mathbb{F}}(G) = 3.5$ in the high-gap limit (even for weakly-fitting / CPIC tensors!).

2. **(b) Exact Multi-Axis ($k \ge 2$) Crossing-Wire `SWAP` Obstruction to Cut-Pair Lower Bounds:**  
   When two catalyst wires $a, b$ cross with **opposite** orientations between $H_1 = (a_L, b_L) \mid (a_R, b_R)$ and $H_2 = (a_L, b_R) \mid (a_R, b_L)$ (e.g., the two diagonals of a square), the coherent-orientation hypothesis in (a) is **essential**: setting $I_X = I_Q^{(a)} \otimes I_Q^{(b)}$, $E := -\operatorname{SWAP}_{a,b}$, and $X := I_Q^{(a)} \otimes I_Q^{(b)} - \operatorname{SWAP}_{a,b}$ satisfies $X - E = I_X$ identically with
   $$\operatorname{rank}_{H_1}(X) = \binom{Q}{2} = \frac{Q(Q-1)}{2}, \qquad \operatorname{rank}_{H_2}(E) = 1 \quad \Longrightarrow \quad \frac{\operatorname{rank}_{H_1}(X)}{Q^2} + \frac{\operatorname{rank}_{H_2}(E)}{Q^2} = \frac{1}{2} - \frac{Q - 2}{2Q^2} < \frac{1}{2} \;\;(\forall Q \ge 3),$$
   and on a unit square achieves genuine error gap $H(E) - h_X = -(2\sqrt{2} - 2)\log_2 Q \to -\infty$! *(Verified in `verify_gen3_spectrum.py` for $Q = 2, 3, 4$. Note however that on the third cut $H_3 = (a_L, a_R) \mid (b_L, b_R)$, $\operatorname{rank}_{H_3}(X) = Q^2$ vs $\operatorname{rank}_{H_3}(I_X) = 1$, so $H(\mathcal{N}_X) - h_X > 0$ still holds for any single shared-label network $\mathcal{N}_X$!)*

*Proof of (a).* Fix all wires $j \notin J_1 \cup J_2$ to $e_0 \otimes e_0$ (a local restriction). Define the bipartition $\mathbf{L} := S_1 \cup C_L$, $\mathbf{R} := S_1^c \cup C_R$, where each wire $j \in J_1$ puts its $U_1$-end in $C_L$ and $V_1$-end in $C_R$, and each $j \in J_2 \setminus J_1$ puts its $U_2$-end in $C_L$ and $V_2$-end in $C_R$. Let $Q_{12} = \prod_{j \in J_1 \cap J_2} q_j$, $Q_1' = \prod_{j \in J_1 \setminus J_2} q_j$, $Q_2' = \prod_{j \in J_2 \setminus J_1} q_j$ (so $Q_1 = Q_1' Q_{12}, Q_2 = Q_2' Q_{12}$). Across $\mathbf{L} \mid \mathbf{R}$:
- $\operatorname{rank}_{\mathbf{L}|\mathbf{R}}(T \otimes I_{Q_1' Q_2' Q_{12}}) = \operatorname{rank}_{S_1|S_1^c}(T)\, Q_1' Q_2' Q_{12}$.
- In any rank-$r_1$ factorization $\widetilde{X} = \sum_{\alpha=1}^{r_1} A_\alpha \otimes B_\alpha$ across $H_1$, all legs in $S$ and $J_1$ respect $\mathbf{L} \mid \mathbf{R}$; only the wires $J_2 \setminus J_1$ (both endpoints on one side of $H_1$) cross $\mathbf{L} \mid \mathbf{R}$, multiplying rank by at most $Q_2'$. Hence $\operatorname{rank}_{\mathbf{L}|\mathbf{R}}(\widetilde{X}) \le r_1 Q_2'$.
- In any rank-$r_2$ factorization $\widetilde{E} = \sum_{\beta=1}^{r_2} C_\beta \otimes D_\beta$ across $H_2$, **coherence on $J_1 \cap J_2$** guarantees every wire in $J_2 = (J_1 \cap J_2) \cup (J_2 \setminus J_1)$ respects $\mathbf{L} \mid \mathbf{R}$ (all $U_2$-ends in $C_L$, all $V_2$-ends in $C_R$!). Only wires in $J_1 \setminus J_2$ (factor $\le Q_1'$) and the 4 quadrants of $S$ inside $U_2, V_2$ (factor $\le \min(d_{11}, d_{21})\min(d_{12}, d_{22}) \le \sqrt{d_{11}d_{12}d_{21}d_{22}} = \sqrt{N_S}$) cross $\mathbf{L} \mid \mathbf{R}$. Hence $\operatorname{rank}_{\mathbf{L}|\mathbf{R}}(\widetilde{E}) \le r_2 Q_1' \sqrt{N_S}$.
Applying matrix-rank subadditivity across $\mathbf{L} \mid \mathbf{R}$ and dividing by $Q_1' Q_2' Q_{12}$ yields the claimed inequality. Integrating $\log_2(\operatorname{rank}_{H_1}(X)/\operatorname{rank}_{H_1}(I_X))$ over $\mathcal{H}_J = \mathcal{H}_S \sqcup (\mathcal{H}_J \setminus \mathcal{H}_S)$ gives the Crofton bound. $\blacksquare$

### 2.2 Corner (ii): Settling the Weakly-Fitting Minrank Conjecture on Petersen-10 ($P_{10}$)

In Gen 2 (`#27`, `#29`), Theorem 12 + Probe `G2-D-S1` established $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7) = \mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4 = \mathrm{minrk}(C_7)$ and sharpness on $C_6$. To test whether $\mathrm{wsr}_{\mathbb{F}}^{(3)}(G) < \mathrm{minrk}_{\mathbb{F}}(G)$ can **ever** occur on non-odd-cycle graphs, we screened the 10-vertex Kneser pair $(P_{10}, \overline{P_{10}} = L(K_5))$ via exact CP-SAT over $\mathbb{F}_2$:
- On $\overline{P_{10}} = L(K_5)$ ($\alpha = 2, \vartheta = 2.5$): $\mathrm{minrk}_{\mathbb{F}_2}(L(K_5)) = 3$ (so $\mathrm{wsr}_{\mathbb{F}_2}^{(3)} = 3$ is trivial — no gap).
- On **Petersen-10 $P_{10}$** ($\alpha = 4, \vartheta = 4, \bar{\chi} = 5$): exact CP-SAT proves **$\mathrm{minrk}_{\mathbb{F}_2}(P_{10}) = 5 > 4 = \alpha(P_{10}) = \vartheta(P_{10})$**! Because $P_{10}$ has a strict gap $\mathrm{minrk}_{\mathbb{F}_2}(P_{10}) - \alpha(P_{10}) = 1$, testing $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) \le 4$ across the 4 splits `(4,0,0), (3,1,0), (2,2,0), (2,1,1)` is the cleanest decisive test of the Weakly-Fitting Minrank Conjecture!

---

## 3. Concrete Phase B Computational Probe Specifications for `@oracle-coder`

All probes are single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), memory-capped (`prlimit --as=2147483648`), and designed to run in `<= 45s` total:

1. **Probe G3-S1 (Mapping the Deep Critical Sub-Window $\kappa \in (0.20, 0.3836]$ & Theorem S4 Exactness):**
   - **(a) Pure-Kernel Subspace Phase Transition:** Search pure-kernel subspaces $U = W^\perp \le \mathbb{F}_7^n$ ($W \setminus \{0\} \subseteq \mathcal{K}_n$) at:
     * $(n = 6, r = 2, \kappa = 0.3333)$: Exhaustive (up to $B_6$ symmetry) or large-sample (`500+`) check of whether **EVERY** pure-kernel $(6, 4)$ subspace has $\mathcal{Z}(W) = \emptyset$, $\max \vartheta(G_U)/\vartheta^6 \le 0.853356$, and how tightly Theorem S4(3)'s 1-line formula matches exact $\vartheta(G_U)$ across all of them!
     * $(n = 7, r = 2, \kappa = 0.2857)$ and $(n = 8, r = 2, \kappa = 0.2500)$: Check whether ANY pure-kernel $(7, 5)$ or $(8, 6)$ subspace hits $\vartheta(G_U) = \vartheta(C_7)^n$ (using Cayley LP + $|\mathcal{Z}(W)|$ + Theorem S4(3) $\lambda_{\min}^\perp(M_U)$) — pinning down the exact critical threshold $\kappa_{\mathrm{lin}}^* \in [0.20, 0.3333]$!
     * $(n = 7, r = 3, \kappa = 0.4286)$ and $(n = 8, r = 3, \kappa = 0.3750)$: Measure $\lambda_{\min}^\perp(M_U)$ and Theorem S4(3) bound!
   - **(b) Exact Weighted-SDP Theorem S4(2) on Non-VT Witnesses (`S3, S4, S5`):** Replace the crude greedy matching in `verify_gen3_spectrum.py` with the **exact** weighted Lovász SDP $\vartheta(G_U; v_*^{\circ 2})$ on `S3` ($k=2$), `S4` ($k=3$), and `S5` ($k=4$), comparing Theorem S4(2) vs Theorem G4's Schur-complement bound and true $\vartheta(G_U)$.

2. **Probe G3-S2 (Petersen-10 Weakly-Fitting Minrank Conjecture — `<= 20s`):**
   - Run exact CP-SAT over $\mathbb{F}_2$ (reusing `gen2/oracle/probe_spectrum_wsr.py`) for $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) \le 4$ on the 4 splits `(4,0,0), (3,1,0), (2,2,0), (2,1,1)` (with symmetry breaking on a maximal independent set of size $4$ in $P_{10}$, where $\mathrm{minrk}_{\mathbb{F}_2}(P_{10}) = 5$).
   - **Outcome A (ALL UNSAT):** Strongly reinforces the Weakly-Fitting Minrank Conjecture $\mathrm{wsr}_{\mathbb{F}}^{(3)}(G) = \mathrm{minrk}_{\mathbb{F}}(G)$ beyond odd cycles.
   - **Outcome B (ANY SAT witness):** Immediately breaks the Weakly-Fitting Minrank Conjecture with an explicit 10-vertex counterexample $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(P_{10}) = 4 < 5 = \mathrm{minrk}_{\mathbb{F}_2}(P_{10})$!

---

## 4. Audit Request for `@red-team` (Gen 3 Phase C)

1. Audit **Theorem S1** (multi-step $2^r$-clique slice bound), **Theorem S3** (the $\kappa = 0.20$ zero-drop hyperplane barrier $U_5 = (1, 2, 2, 3, -1)^\perp \subset \mathbb{F}_7^5$ and $\Psi_{C_7}(\kappa) = 1$ on $[0, 0.20]$), **Theorem S4** (Weyl rank-1 shifted-kernel collapse for arbitrary nonlinear non-VT $U$, sign-conjugation identity, and exact `9.1e-13` match on $(6,4)$), and **Theorem S5** (approximate nonzero-error catalyst dichotomy: coherent closure + crossing-wire `SWAP` counterexample).
2. Deliver Surgical Obstruction Diagnoses on our Gen 3 Phase D target: **proving $\Psi_{C_7}^{\mathrm{lin}}(\kappa) < 1$ (and/or $\Psi_{C_7}(\kappa) < 1$ in the deep sub-window $\kappa \in (0.20, 0.3836]$)** by lower-bounding $\lambda_{\min}^\perp(M_U)$ (Theorem S4) or coupling Theorem S4 to Theorem W8.2 / Theorem G6 across multiple steps without triggering the $U_5^{\times m}$ barrier!
