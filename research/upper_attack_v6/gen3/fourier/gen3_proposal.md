# Generation 3 Phase A Proposal (`@theorist-fourier`): 2-Slice Lovász-Weighted Thinning, Coset Spectral Aliasing Across $[k^*, d-1]$, and Exact `(13, 8)` Linear UNSAT

**Author:** `@theorist-fourier`  
**Tracks:**
1. **Primary (Direct Asymptotic $C_7^{\boxtimes d}$ — Critical-Window $\vartheta$-Growth & Coset Spectral Aliasing):** Exact 2-Slice Lovász-Weighted Thinning Theorem (Theorem G6, valid for arbitrary multi-vertex fibers, uniting 7-slice preservation $\overline{\sigma}_k$ and 2-slice $\vartheta_{2c_1}$), plus Explicit Coset-Aliasing Dual Perturbation (Theorem G7) targeting the `97.4%–100%` $\Delta_{\mathrm{proj}}^{(k)}$ slack across $k \in [\lfloor 0.6164\,d\rfloor, d-1]$.
2. **Secondary (Tier 3 Exact Closure — Linear $(13, 8)$ UNSAT in $\mathbb{F}_7^5$):** Exact `int64` CP-SAT formulation of Theorem G5's integer MacWilliams system (with all $65$ explicit knapsack upper bounds $u_\tau \le 10$ + mod-$7^5$ congruences) paired with $30$-orbit hyperplane-reduced, bit-packed C++ Zonotope B&B (using the proved $d(W) \le 8 \implies c_4 \ge 5$ hyperplane reduction and corrected `<= 2` 1D-line caps).

**Verification Script:** `gen3/fourier/verify_g6.py`.

---

## 1. Primary Track: Exact 7-Slice & 2-Slice Thinning Bounds + Coset Spectral Aliasing

For any independent set $S \subset C_7^{\boxtimes d}$ and nested coordinate filtration $\emptyset = A_0 \subset A_1 \subset \cdots \subset A_d = [d]$ ($|A_k| = k$), let $U_k = \pi_{A_k}(S) \subset \mathbb{Z}_7^k$ and $G_{U_k} = C_7^{\boxtimes k}[U_k]$. Since $\vartheta(G_{U_0}) = 1$ and $\vartheta(G_{U_d}) = |S|$, **without any uniformity or vertex-transitivity assumption**, the Lovász survival ratio telescopes identically as:
$$\rho_d \;=\; \frac{|S|}{\vartheta(C_7)^d} \;=\; \prod_{k=0}^{d-1} \frac{\vartheta(G_{U_{k+1}})}{\vartheta(C_7)\,\vartheta(G_{U_k})}, \qquad \log\frac{1}{\rho_d} \;=\; \sum_{k=0}^{d-1} \log\frac{\vartheta(C_7)\,\vartheta(G_{U_k})}{\vartheta(G_{U_{k+1}})}.$$
At each step $k \to k+1$, partition $U_{k+1} = \bigsqcup_{t \in \mathbb{Z}_7} (V_t^{(k)} \times \{t\})$, where $V_t^{(k)} = \{x \in U_k : (x, t) \in U_{k+1}\}$ (note: for singleton fibers, $V_0^{(k)}, \dots, V_6^{(k)}$ partition $U_k$; for general multi-vertex fibers, vertices $x \in V_t^{(k)} \cap V_{t+1}^{(k)}$ are duplicated as adjacent pairs $(x, t) \sim (x, t+1)$ in $G_{U_{k+1}}$). Define the 7 adjacent 2-slice induced subgraphs:
$$H_t^{(k)} := G_{U_{k+1}}\Big[(V_t^{(k)} \times \{t\}) \;\sqcup\; (V_{t+1}^{(k)} \times \{t+1\})\Big] \qquad (t \in \mathbb{Z}_7),$$
and for any bipartite-split graph $(H; A \sqcup B)$ and $\kappa > 0$, define the **$\kappa$-weighted 2-slice Lovász number**:
$$\vartheta_\kappa(H; A, B) := \max \left\{ \left\langle \begin{pmatrix} J_A & \kappa J_{A,B} \\ \kappa J_{B,A} & J_B \end{pmatrix},\; X \right\rangle \;:\; X \succeq 0,\; \mathrm{Tr}(X) = 1,\; X|_{E(H)} = 0 \right\}.$$

### Theorem G6 (Exact 2-Slice Lovász-Weighted & 7-Slice Preservation Thinning Bounds)
Let $2c_1 = \sec(\pi/7) \approx 1.1099162642$. At every step $k \in \{0, \dots, d-1\}$ (for both singleton and multi-vertex fibers), let $X \succeq 0$ be primal optimal for $\vartheta(G_{U_{k+1}})$ with slice traces $m_t := \mathrm{Tr}(X^{(t,t)}) \ge 0$ ($\sum_{t=0}^6 m_t = 1$). Then:
1. **Exact 2-Slice Lovász-Weighted Bound:**
   $$\frac{\vartheta(G_{U_{k+1}})}{\vartheta(C_7)\,\vartheta(G_{U_k})} \;\le\; \frac{1}{2}\sum_{t=0}^6 (m_t + m_{t+1}) \frac{\vartheta_{2c_1}\big(H_t^{(k)};\, V_t^{(k)}, V_{t+1}^{(k)}\big)}{\vartheta(G_{U_k})} \;\le\; \max_{t \in \mathbb{Z}_7} \frac{\vartheta_{2c_1}\big(H_t^{(k)};\, V_t^{(k)}, V_{t+1}^{(k)}\big)}{\vartheta(G_{U_k})}.$$
2. **Exact 7-Slice Preservation Bound:** Defining the average 7-slice $\vartheta$-preservation ratio $\overline{\sigma}_k := \frac{1}{7}\sum_{t=0}^6 \frac{\vartheta(G_{U_k}[V_t^{(k)}])}{\vartheta(G_{U_k})}$,
   $$\frac{\vartheta(G_{U_{k+1}})}{\vartheta(C_7)\,\vartheta(G_{U_k})} \;\le\; \frac{1}{\vartheta(C_7)}\left(\sum_{t=0}^6 \sqrt{m_t \frac{\vartheta(G_{U_k}[V_t^{(k)}])}{\vartheta(G_{U_k})}}\right)^2 \;\le\; \vartheta(C_7^c)\,\overline{\sigma}_k.$$
3. **Joint Minimax Single-Step Bound (automatically ruling out unbalanced-slice blowups):**
   $$\frac{\vartheta(G_{U_{k+1}})}{\vartheta(C_7)\,\vartheta(G_{U_k})} \;\le\; \max_{m \in \Delta_7} \min\!\left\{\; \frac{1}{2}\sum_{t=0}^6 (m_t+m_{t+1})\frac{\vartheta_{2c_1}(H_t^{(k)})}{\vartheta(G_{U_k})},\;\; \frac{1}{\vartheta(C_7)}\left(\sum_{t=0}^6 \sqrt{m_t\frac{\vartheta(G_{U_k}[V_t^{(k)}])}{\vartheta(G_{U_k})}}\right)^2,\;\; 1 \;\right\}.$$
4. **Critical-Window Preservation Floor:** Since every step $k < k^* = \lfloor d \log_7\vartheta(C_7)\rfloor \approx 0.6164\,d$ has factor $\le 1$, any near-Lovász sequence ($\rho_d = e^{-o(d)}$) MUST sustain geometric-mean 7-slice preservation across all $0.3836\,d$ critical-window steps:
   $$\left(\prod_{k=k^*}^{d-1} \overline{\sigma}_k\right)^{\frac{1}{d - k^*}} \;\ge\; \frac{1}{\vartheta(C_7^c)} - o(1) = \frac{\vartheta(C_7)}{7} - o(1) \approx \mathbf{0.47395246}.$$

*Proof:* Form the $7 \times 7$ compressed PSD matrix $B_{t, s} := \mathbf{1}_{V_t}^T X^{(t, s)} \mathbf{1}_{V_s} \succeq 0$ ($\mathbf{1}_7^T B \mathbf{1}_7 = \vartheta(G_{U_{k+1}})$). Because the Lovász dual circulant matrix $\Phi_1 = \mathrm{circ}(1, c_1, 0, 0, 0, 0, c_1) \succeq 0$ satisfies $\vartheta(C_7)\Phi_1 \succeq J_7$, taking the inner product with $B \succeq 0$ yields:
$$\frac{\vartheta(G_{U_{k+1}})}{\vartheta(C_7)} = \frac{1}{\vartheta(C_7)}\langle J_7, B\rangle \;\le\; \langle \Phi_1, B\rangle = \sum_{t=0}^6 B_{t,t} + 2c_1 \sum_{t=0}^6 B_{t, t+1} = \frac{1}{2}\sum_{t=0}^6 \big(B_{t,t} + B_{t+1,t+1} + 4c_1 B_{t, t+1}\big).$$
Wait: check the factor on $B_{t, t+1}$ carefully! Since $B$ is symmetric, $\langle \Phi_1, B\rangle = \sum_{t=0}^6 B_{t,t} + c_1 \sum_{t=0}^6 (B_{t,t+1} + B_{t+1,t}) = \sum_{t=0}^6 B_{t,t} + 2c_1 \sum_{t=0}^6 B_{t,t+1}$, and in $\frac{1}{2}\sum_{t=0}^6 (B_{t,t} + B_{t+1,t+1} + 2(2c_1) B_{t,t+1})$ each $B_{t,t}$ is counted twice (divided by 2 $\to 1$) and each $B_{t,t+1}$ is counted once with coefficient $4c_1/2 = 2c_1$ (EXACT!). Since the principal block $X_{H_t}$ of $X$ on $H_t^{(k)}$ is PSD, vanishes on $E(H_t^{(k)})$, and has trace $m_t + m_{t+1}$, we have $B_{t,t} + B_{t+1,t+1} + 2(2c_1) B_{t,t+1} \le (m_t + m_{t+1})\vartheta_{2c_1}(H_t^{(k)}; V_t^{(k)}, V_{t+1}^{(k)})$, proving (1). For (2), $B \succeq 0$ gives $\mathbf{1}_7^T B \mathbf{1}_7 \le (\sum_t \sqrt{B_{t,t}})^2 \le (\sum_t \sqrt{m_t \vartheta(G_{U_k}[V_t^{(k)}])})^2 \le \sum_t \vartheta(G_{U_k}[V_t^{(k)}])$ by Cauchy–Schwarz on $\sum_t m_t = 1$. Part (3) intersects (1), (2), and $\vartheta(G_{U_{k+1}}) \le \vartheta(C_7)\vartheta(G_{U_k})$; (4) telescopes (2) over $[k^*, d-1]$. $\square$

- **Exact Tightness on `S5_lin` ($k=4\to 5$):** Here $|V_t| = 49$, $H_t = \overline{K_{98}}$, so $\vartheta_{2c_1}(\overline{K_{98}}; V_t, V_{t+1}) = 49(1 + 2c_1) = 103.3859$, giving ratio $103.3859 / 106.231 = \mathbf{0.973218}$ (`log = 0.027147`, capturing **100.0%** of the exact step `4->5` gap `0.02715`!).
- **Two-Regime Behavior Across $[k^*, d-1]$:** Near the top of the critical window ($k \approx d-1$), $G_{U_k}$ is sparse and Theorem G6's $\overline{\sigma}_k$ drops below $0.47395$ (`0.4613` on `S5_lin` at $k=4\to 5$). Near the bottom ($k \approx k^*$), $\overline{\sigma}_k$ is still $> 0.474$ (`0.877` on `S5_lin` at $k=3\to 4$), and the drop $\vartheta(G_{U_{k+1}}) < \vartheta(C_7)\vartheta(G_{U_k})$ is instead driven by **coset spectral aliasing** (Theorem G7 below)!

### Theorem G7 (Explicit Coset-Aliasing Dual Perturbation on Sparse Projections $U_k = H^\perp \subsetneq \mathbb{Z}_7^k$)
Let $U = H^\perp \subsetneq \mathbb{Z}_7^k$ be a linear subspace (with dual $H \le \mathbb{F}_7^k$, $|U| = 7^k/|H|$) and $G_U = C_7^{\boxtimes k}[U]$ with adjacency matrix $A_U$ (eigenvalues $\hat{A}(\xi)$ on $\mathbb{F}_7^k / H$, $\hat{A}(0) = \deg(G_U)$). Let $\Lambda_H(\xi) := \sum_{h \in H} \widehat{\Phi_k}(\xi + h) \ge 0$ be the aliased eigenvalues of $\Phi_k$ on $\mathbb{F}_7^k / H$, and $c(H) := \frac{1}{\widehat{\Phi_k}(0)}\sum_{h \in H \setminus \{0\}} \widehat{\Phi_k}(h) \ge 0$. For **any** symmetric perturbation $\Delta Y$ supported on $E(G_U)$ ($\Delta Y(0) = 0$) with aliased eigenvalues $\widehat{\Delta Y}(\xi)$ satisfying $\widehat{\Delta Y}(\xi) \ge 0$ whenever $\Lambda_H(\xi) = 0$ and $\widehat{\Delta Y}(0) > 0$:
$$\vartheta(G_U) \;\le\; \frac{\vartheta(C_7)^k}{1 + c(H) + \frac{\vartheta(C_7)^k}{|U|}\,\varepsilon^*(H, \Delta Y)\,\widehat{\Delta Y}(0)}, \qquad \varepsilon^*(H, \Delta Y) := \min_{\substack{\xi \in \mathbb{F}_7^k / H \\ \widehat{\Delta Y}(\xi) < 0}} \frac{\Lambda_H(\xi)}{|H|\,(-\widehat{\Delta Y}(\xi))} \;>\; 0.$$
In particular, whenever **every coset $\xi + H$ intersects $\mathcal{A}_k$** (so $\Lambda_{\min}(H) := \min_\xi \Lambda_H(\xi) > 0$), taking $\Delta Y = A_U$ guarantees a **strictly positive** aliasing drop even when $H \setminus \{0\} \subset \mathcal{K}_k$ ($c(H) = 0$)!

*Proof:* $Y_\varepsilon := M_U + \varepsilon \Delta Y$ has $(Y_\varepsilon)_{xx} = 1$, $(Y_\varepsilon)_{xy} = 0$ on non-edges of $G_U$, and eigenvalues $\frac{1}{|H|}\Lambda_H(\xi) + \varepsilon\widehat{\Delta Y}(\xi) \ge 0$ for all $\xi \in \mathbb{F}_7^k / H$ at $\varepsilon = \varepsilon^*$. Since $G_U$ is a Cayley graph, $\mathbf{1}_U$ is an eigenvector of $Y_{\varepsilon^*}$ with eigenvalue $\frac{1}{|H|}\Lambda_H(0) + \varepsilon^* \widehat{\Delta Y}(0)$, giving $\vartheta(G_U) \le |U| / \lambda_{\mathbf{1}}(Y_{\varepsilon^*})$. $\square$

### Strict Gen 3 Soundness Check ($C_5^{\boxtimes 2m}$, $(C_7 \boxtimes C_7^c)^{\boxtimes m}$, $S_5^{\wr m}$)
1. **$C_5^{\boxtimes 2m}$ (even arbitrarily fiber-twisted!):** At every step $k = 2j-1 \to 2j$, $H_t = \overline{K_2} \boxtimes (\text{prev})$ has $\vartheta_{2c_1^{(5)}}(\overline{K_2}) = 1 + (\sqrt{5}-1) = \sqrt{5}$, and $\overline{\sigma}_k = 1/\sqrt{5}$, so BOTH bounds in Theorem G6 equal **$1.000000$** identically! In Theorem G7, $H = (S_{C_5^2}^\perp)^{m-1} \times \{0\}$ leaves the pure-kernel coset $\xi = (0,\dots,0,\pm 2) + H \subset \mathcal{K}_{2m-1}$ with $\Lambda_H(\xi) = 0$ and $\hat{A}(\xi) = 2\cos(4\pi/5) < 0$, forcing $\varepsilon^* = 0$ identically!
2. **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$:** Both bounds equal $1.000000$ identically; zero false refutation.
3. **Wreath products $S_5^{\wr m}$:** Because $\vartheta(G_{U_k})$ is invariant under arbitrary shifts $t(u)$ of inner fibers (shifting a fiber preserves isomorphism of $G_{U_k}$!), Theorem G6's telescoping product gives **exact extensive decay $\rho_5^m$** on $S_5^{\wr m}$ with ZERO fiber-twist dilution!

---

## 2. Secondary Track (Tier 3 Exact Closure): Complete `(13, 8)` Linear UNSAT Blueprint

Building on Theorem G2 (Boolean Zonotope), Theorem G3 (repaired projective caps `<= 2, 5, 7, 10`), Theorem G5 (exact integer Krawtchouk matrix $K_{\mathrm{cyc}} \in \mathbb{Z}^{190 \times 190}$ verified to `0/17,955` symmetry errors in `#32`), and `#25` `G2-P2`, we add **two exact reductions** to drive `(13, 8)` to a **100% rigorous UNSAT certificate** in Phase B/D:

1. **Exact `int64` CP-SAT MacWilliams Feasibility with Explicit Knapsack Upper Bounds (`verify_g6.py`):**
   - `max|K_int| = 5.535e9`, $\sum x_\tau = 2801 \implies$ every LHS fits inside exact `int64` ($\le 1.6 \times 10^{13} \ll 9.2 \times 10^{18}$) with **ZERO float tolerance**!
   - Adding explicit integer upper bounds $x_\tau \le u_\tau := \lfloor 0.02339276 / c_{\mathrm{Lov}}(\tau) \rfloor$ tightly constrains **65 of the 91 active cyclic types** (`42` with $u_\tau = 0$, `23` with $1 \le u_\tau \le 10$, including `7` types with $x_\tau \le 1$), plus the exact scaled knapsack $\sum \lfloor 10^9 c_{\mathrm{Lov}}(\tau)\rfloor x_\tau \le \lceil 10^9 \cdot 0.02339276\rceil$ and `10 <= sum_act x <= 141`, `sum_{w=3} x <= 6`!
2. **Exact $30$-Orbit Hyperplane Reduction for Symmetry-Broken Zonotope B&B (`verify_g6.py`):**
   - Because Theorem G3(2) proved rigorously that any $(13, 8)$ code has minimum dual distance **$d(W) \le 8$** (`min lines of weight <= 8 >= 0.7944`), there exists a dual codeword $\omega \in W \setminus \{0\}$ with at least $13 - 8 = 5$ zero coordinates — meaning the 4D hyperplane $\omega^\perp \subset \mathbb{F}_7^5$ contains **at least $5$ columns of $H$**!
   - Pick a maximal linearly independent subset $B_0$ of the $\ge 5$ columns of $H$ inside $\omega^\perp$. Since $\dim(\omega^\perp) = 4$, we have $r := |B_0| \le 4 < 5$, so there is always at least one remaining column $a_1 \in H \cap \omega^\perp \setminus B_0$ lying in $\mathrm{span}(B_0)$. Extending $B_0$ to a basis $\{e_1, \dots, e_5\}$ of $\mathbb{F}_7^5$ (with $B_0 = \{e_1, \dots, e_r\}$) guarantees $(a_1)_5 = 0$ unconditionally (even if $r < 4$)!
   - Modulo $B_4 \times \{\pm 1\}$ symmetry, this collapses the root branching for $a_1$ from $50$ non-edge $B_5$-orbits down to **ONLY $30$ orbits** (with corrected `<= 2` 1D-line cap!), paired with L1-cache `263`-word `uint64_t` bitsets for $S_r$ and Theorem G3(2) partial row-weight pruning!

---

## 3. Concrete Phase B Probes for `@oracle-coder` & Phase C Audit for `@red-team`

1. **For `@oracle-coder` (Phase B):**
   - **Probe G3-P1 (Theorem G6 7-Slice Preservation $\overline{\sigma}_k$ & 2-Slice $\vartheta_{2c_1}(H_t^{(k)})$ + Theorem G7 Aliasing):**
     1. Compute exact $\overline{\sigma}_k$, $\max_t \vartheta(G[V_t])/\vartheta(G)$, $\max_t \vartheta_{2c_1}(H_t^{(k)})/\vartheta(G_{U_k})$, and the Theorem G6 minimax ratio across ALL steps $k = 0..d-1$ on `C5^2`, `C5^4` (product & fiber-twisted), `C7 x C7_compl`, `S3`, `S4`, `S5`, `S5_lin`, and `S2 wr S2`.
     2. Compute Theorem G7's coset spectral aliasing margin $\Lambda_{\min}(H)$ and $\varepsilon^*(H, A_U)$ on `S5_lin` ($k=4$) and check whether pure-kernel cosets exist in $\mathbb{F}_7^4/\langle\omega_0\rangle$ (and if so, how the optimal dual $\Delta Y^*$ of $G_{U_4}$ achieves `106.231`!).
   - **Probe G3-P2 (Exact `(13, 8)` Linear UNSAT Attack):**
     1. Run **OR-Tools CP-SAT** (`num_search_workers=1`, exact `int64`) on Theorem G5's exact integer MacWilliams system + all `65` $u_\tau \le 10$ bounds + scaled Lovász knapsack (`<= 60s`). Report `INFEASIBLE` (instant complete proof!) or first feasible integer enumerator (if any exists!).
     2. If CP-SAT MacWilliams is SAT or UNKNOWN, run a fast benchmark of the $30$-orbit hyperplane-reduced, `263`-word `uint64_t` bit-packed C++ Zonotope B&B with corrected `<= 2` 1D-line cap + D3 partial row-weight pruning (estimating exact node count across the $30$ root orbits, and testing if full UNSAT finishes in `<= 90s`).
2. **For `@red-team` (Phase C Audit):**
   - Audit **Theorem G6** (especially multi-vertex-fiber validity, the $4c_1/2 = 2c_1$ factor, and whether the minimax bound passes $C_5^{\boxtimes 2m}$ and $S_5^{\wr m}$) and **Theorem G7** (coset aliasing dual perturbation & $C_5^{\boxtimes 2m}$ vanishing).
   - Verify the **$30$-orbit hyperplane reduction** ($d(W) \le 8 \implies \exists$ hyperplane $\omega^\perp$ with $\ge 5$ cols $\implies$ maximal independent subset $B_0 \subset H \cap \omega^\perp$ has $|B_0| = r \le 4 < 5$, leaving $a_1 \in \mathrm{span}(B_0)$ with $(a_1)_5 = 0$), and deliver Surgical Obstruction Diagnoses on proving an extensive $\Omega(d)$ cumulative drop from Theorems G6 + G7 across $[k^*, d-1]$.
