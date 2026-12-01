# Generation 2 Phase A Proposal (`@theorist-fourier`): Monotonicity & KL Telescoping of the Theta-Body Filtration (Bracket 1) and Exact Zonotope/MacWilliams Attack on $\Theta_{\mathrm{lin}}(C_7)$

**Author:** `@theorist-fourier`  
**Tracks:**
1. **Primary (Direct Asymptotic $C_7^{\boxtimes d}$ — Lower-Bounding Bracket 1 of Theorem D1):** Exact Theta-Body Marginal Projection Lemma, Filtration Monotonicity, Step-by-Step KL Telescoping, and Homomorphism-Pullback Rigidity across the critical transition $k^* \approx 0.6164\,d \to d - 1$.
2. **Secondary (Tier 2/3 — Linear Shannon Capacity $\Theta_{\mathrm{lin}}(C_7)$ & Exact $(13, 8)$ UNSAT):** Exact Boolean Zonotope Equivalence ($Z(A) \subset C_7^{\boxtimes (d-k)}$), $\mathbb{F}_7^*$-Union Graph Delsarte/MacWilliams System, and Projective-Geometry Matroid Pruning in $\mathrm{PG}(4, \mathbb{F}_7)$.

**Verification Scripts:** `gen2/fourier/probe_gen2_explore.py`, `gen2/fourier/probe_delsarte_lin.py`, `gen2/fourier/probe_macwilliams_13_8.py`.

---

## 1. Primary Track: Exact Theta-Body Filtration, KL Telescoping, and Bracket-1 Transfer

In Generation 1 (Theorem D1 & Probe D-P2 `#15`), we proved that for any independent set $S \subset C_7^{\boxtimes d}$ and any coordinate cut $[d] = A \sqcup B$ ($|A| = k$, $|B| = d - k$),
$$\log\frac{1}{\rho_d} = B_1(S; A) + B_2(S; A),$$
where $B_1(S; A) = \mathbb{E}_{p_A}[\log(1/\rho(S_{x_A}))] - H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A) \ge 0$ and $B_2(S; A) = H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A) + k\log\vartheta - H(X_A) \ge 0$. Probe D-P2 revealed that at small cuts ($k = 1, 2$), **98.9%–100%** of the Lovász slack on optimal non-wreath codes ($S_4, S_5, S_{5,\mathrm{lin}}, S_{10}$) lives inside **Bracket 1** $B_1(S; A)$, because $p_A$ is near-uniform on $\mathbb{Z}_7^k$ ($B_2 \approx 0$).

However, at $k = d$, $S_{x_A}$ is a singleton and $B_1(S; [d]) = 0$ while $B_2(S; [d]) = \log(1/\rho_d)$! We now prove the **exact monotonic law** governing how 100% of Bracket 1's slack converts into Bracket 2 across any nested coordinate filtration $\emptyset = A_0 \subset A_1 \subset \cdots \subset A_d = [d]$ ($|A_k| = k$).

### Theorem G1 (Theta-Body Marginal Projection, Monotonicity & Exact KL Telescoping)
1. **Theta-Body Marginal Projection Lemma (All Graphs $G, H$):** For any finite graphs $G, H$ and any vector $q \in \mathrm{TH}(G \boxtimes H)$, its $\vartheta(H)$-normalized marginal
   $$\tilde{q}(u) := \frac{1}{\vartheta(H)} \sum_{v \in V(H)} q(u, v) \qquad (u \in V(G))$$
   belongs to $\mathrm{TH}(G)$.
2. **Exact Filtration Monotonicity:** For any graph $G$, any independent set $S \subset G^{\boxtimes d}$, and any nested coordinate filtration $\emptyset = A_0 \subset A_1 \subset \cdots \subset A_d = [d]$ ($|A_k| = k$), let $\Phi_k(S) := B_2(S; A_k)$ and $B_1(S; A_k) = \log(1/\rho_d) - \Phi_k(S)$. Then:
   $$0 = \Phi_0(S) \;\le\; \Phi_1(S) \;\le\; \Phi_2(S) \;\le\; \cdots \;\le\; \Phi_d(S) = \log\frac{1}{\rho_d},$$
   and equivalently Bracket 1 decreases monotonically from $\log(1/\rho_d)$ to $0$.
3. **Exact Step-by-Step KL Telescoping Identity:** For each $k \in \{0, \dots, d-1\}$, let $q^{(k+1)} \in \mathrm{TH}(G^{\boxtimes (k+1)})$ be an optimizer achieving $H_{\mathrm{TH}}(G^{\boxtimes (k+1)}, p_{A_{k+1}})$, let $\tilde{q}^{(k+1)} \in \mathrm{TH}(G^{\boxtimes k})$ be its $\vartheta(G)$-normalized marginal from (1), and let $q^{(k+1)}(a \mid x_{\le k}) := q^{(k+1)}(x_{\le k}, a) / \sum_{a'} q^{(k+1)}(x_{\le k}, a')$. Then:
   $$\Phi_{k+1}(S) - \Phi_k(S) \;=\; \underbrace{\left(\mathbb{E}_{x_{\le k} \sim p_{A_k}}\!\left[\log\frac{1}{\tilde{q}^{(k+1)}(x_{\le k})}\right] - H_{\mathrm{TH}}\big(G^{\boxtimes k}, p_{A_k}\big)\right)}_{\Delta_{\mathrm{proj}}^{(k)}(S) \;\ge\; 0 \;\;\text{(Marginal Projection Suboptimality)}} \;+\; \underbrace{\mathbb{E}_{x_{\le k} \sim p_{A_k}}\!\Big[\, D_{\mathrm{KL}}\!\big(\, p(X_{k+1} \mid x_{\le k}) \;\|\; q^{(k+1)}(X_{k+1} \mid x_{\le k}) \,\big) \,\Big]}_{\Delta_{\mathrm{KL}}^{(k)}(S) \;\ge\; 0 \;\;\text{(Conditional KL Divergence)}}.$$
   Summing over $k = 0, \dots, d-1$ yields the exact decomposition:
   $$\log\frac{1}{\rho_d} \;=\; \sum_{k=0}^{d-1} \Big(\Delta_{\mathrm{proj}}^{(k)}(S) + \Delta_{\mathrm{KL}}^{(k)}(S)\Big).$$

*Proof:*
1. Let $\{w_{u,v}\}_{u,v}$ be unit vectors with handle $c$ realizing $q \in \mathrm{TH}(G \boxtimes H)$, so $q(u,v) = |\langle c, w_{u,v}\rangle|^2$ and $\langle w_{u,v}, w_{u',v'}\rangle = 0$ whenever $(u,v) \sim_{G \boxtimes H} (u',v')$. Let $\{z_v\}_{v \in V(H)}$ be an optimal Lovász orthonormal representation of $H$ with handle $d_H$ ($\langle z_v, z_{v'}\rangle = 0$ whenever $v \not\sim_H v'$, $|\langle d_H, z_v\rangle|^2 = 1/\vartheta(H)$). Define $\psi_u := \sum_{v \in V(H)} \langle c, w_{u,v}\rangle \langle d_H, z_v\rangle (w_{u,v} \otimes z_v)$.
   - For any edge $u \sim_G u'$ and any $v, v' \in V(H)$: if $v \simeq_H v'$ then $(u,v) \sim_{G \boxtimes H} (u',v') \implies \langle w_{u,v}, w_{u',v'}\rangle = 0$; if $v \not\sim_H v'$ then $\langle z_v, z_{v'}\rangle = 0$. Hence $\langle \psi_u, \psi_{u'}\rangle = 0$ on every edge $u \sim_G u'$.
   - For $u = u'$ and $v \neq v'$: either $v \sim_H v'$ ($\langle w_{u,v}, w_{u,v'}\rangle = 0$) or $v \not\sim_H v'$ ($\langle z_v, z_{v'}\rangle = 0$). Hence all cross-terms vanish, giving $\|\psi_u\|^2 = \langle c \otimes d_H, \psi_u\rangle = \frac{1}{\vartheta(H)}\sum_v q(u,v) = \tilde{q}(u)$. Thus $\tilde{q} \in \mathrm{TH}(G)$.
2. & (3) Writing $H(X_{\le k+1}) - H(X_{\le k}) = H(X_{k+1} \mid X_{\le k})$ and $\log\frac{1}{q^{(k+1)}(x_{\le k}, a)} = \log\frac{1}{\tilde{q}^{(k+1)}(x_{\le k})} - \log\vartheta(G) + \log\frac{1}{q^{(k+1)}(a \mid x_{\le k})}$:
   $$\begin{aligned}
   \Phi_{k+1}(S) - \Phi_k(S) &= \Big(H_{\mathrm{TH}}(G^{\boxtimes (k+1)}, p_{A_{k+1}}) - H_{\mathrm{TH}}(G^{\boxtimes k}, p_{A_k})\Big) + \log\vartheta(G) - H(X_{k+1} \mid X_{\le k}) \\
   &= \left(\mathbb{E}_{p_{A_k}}\!\left[\log\frac{1}{\tilde{q}^{(k+1)}(x_{\le k})}\right] - H_{\mathrm{TH}}(G^{\boxtimes k}, p_{A_k})\right) + \mathbb{E}_{p_{A_k}}\!\left[\sum_a p(a \mid x_{\le k}) \log\frac{p(a \mid x_{\le k})}{q^{(k+1)}(a \mid x_{\le k})}\right].
   \end{aligned}$$
   The first bracket is $\ge 0$ by (1) and minimality of $H_{\mathrm{TH}}(G^{\boxtimes k}, p_{A_k})$; the second is an expected KL divergence, hence $\ge 0$. $\square$

### Theorem G1b (Induced-Subgraph Homomorphism & Quantized-Fiber Rigidity)
Because $\mathrm{TH}(C_7^{\boxtimes k})|_{\pi_A(S)} = \mathrm{TH}(C_7^{\boxtimes k}[\pi_A(S)])$ (any orthonormal representation restricts to $U = \pi_A(S)$ and extends by zero vectors off $U$):
1. **Isolated Maximal-Fiber Lower Bound:** For any $r \in \{1, \dots, d-1\}$ and $A$ of size $d - r$, let $U_{\max}^{(r)} = \{x \in \pi_A(S) : S_x \text{ is maximal in } C_7^{\boxtimes r}\}$. Every $x \in U_{\max}^{(r)}$ is an **isolated vertex** of $G_U := C_7^{\boxtimes (d-r)}[\pi_A(S)]$, hence $q^*(x) = 1$, forcing:
   $$\log\frac{1}{\rho_d} \;\ge\; B_1(S; A) \;\ge\; \sum_{x \in U_{\max}^{(r)}} \frac{|S_x|}{|S|} \log\frac{\vartheta^r}{|S_x|}.$$
   *(Diagnostic finding from `probe_gen2_explore.py`: for $r = 1, d \ge 2$, extremal codes $S_2..S_5, S_{5,\mathrm{lin}}$ completely avoid size-3 fibers — `size3 = 0.000` — concentrating `97.6%` ($S_5$) to `100%` ($S_{5,\mathrm{lin}}$) of codewords into singleton 1D fibers!)*
2. **Homomorphism-Pullback Rigidity at $k = d - 1$:** Whenever all 1D fibers along coordinate $d$ are singletons (exact on $S_{5,\mathrm{lin}}$, $97.6\%$ on $S_5$), $S = \{(x, f(x)) : x \in U\}$ where $f : G_U \to C_7^c$ is an exact **graph homomorphism** ($\omega(G_U) \le 3$, $\chi_f(G_U) \le 7/2$), and Theorem D1 at $k = d - 1$ simplifies to:
   $$B_1(S; A_{d-1}) = \log\frac{\vartheta(G_U)\,\vartheta(C_7)}{|U|} \ge 0, \qquad B_2(S; A_{d-1}) = \log\frac{\vartheta(C_7)^{d-1}}{\vartheta(G_U)} \ge 0.$$

### Critical Window & Sanity Check (Why Theorem G1 Kills $r^*_4$ and Preserves $C_5^{\boxtimes 2m}$, $C_7 \boxtimes C_7^c$, & $S_5^{\wr m}$)
- **Kills $r^*_4$:** The $d=4$ clique-PSD ghost $r^*_4$ has no discrete point support $S$ and no sparse projection transition at $k^* = \lfloor d \log_7\vartheta(C_7) \rfloor \approx 0.6164\,d$. For any real independent set $S \subset C_7^{\boxtimes d}$, $H(X_{A_k}) \le \log |S| \le d \log\vartheta < k\log 7$ for all $k > k^*$, forcing **100% of Bracket 1** to convert into $\Phi_k(S)$ via $\Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ across the critical window $k \in [k^*, d - 1]$!
- **Evades $S_5^{\wr m}$ (Obstruction F-1):** Along the block filtration $A_{5r} = \{1, \dots, 5r\}$, $\Phi_{5(r+1)}(S_5^{\wr m}) - \Phi_{5r}(S_5^{\wr m}) = \log(1/\rho_5) = 0.090948$ at **every** block $r$, with ZERO fiber-twist contraction!
- **Sanity on $C_5^{\boxtimes 2m}$ (including arbitrary fiber-twisting) and $(C_7 \boxtimes C_7^c)^{\boxtimes m}$:** On $C_5^2$, $G_U = C_5 \cong C_5^c$ has $\vartheta(G_U) = \sqrt{5} = |U|/\vartheta(C_5)$, and across all $k$, $\Phi_k \equiv 0 \implies \Delta_{\mathrm{proj}}^{(k)} = \Delta_{\mathrm{KL}}^{(k)} \equiv 0$. Same on $(C_7 \boxtimes C_7^c)^{\boxtimes m}$.

**Conjecture G-C1 (Phase B Structural Probe for Phase D Lower-Bound Construction):** On genuine non-product codes $S_3, S_4, S_5, S_{5,\mathrm{lin}}$, the step increments $\Delta\Phi_k = \Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ are near-zero for $k < k^* \approx 0.616\,d$ and concentrate sharply in $k \in [\lfloor 0.616 d\rfloor, d-1]$; measuring the exact ratio $\Delta_{\mathrm{proj}}^{(k)} : \Delta_{\mathrm{KL}}^{(k)}$ across $k = 0..d-1$ will identify which term (marginal projection suboptimality vs. conditional KL divergence) carries the Lovász slack on non-wreath codes.

---

## 2. Secondary Track (Tier 2/3): Linear Shannon Capacity $\Theta_{\mathrm{lin}}(C_7)$ & Exact $(13, 8)$ UNSAT Architecture

In Gen 1 (`#15`), `@oracle-coder` proved exact $k_{\max}(d)$ for all $d = 1..12$: `0, 1, 1, 2, 3, 3, 4, 4, 5, 6, 6, 7`, establishing that **$(d, k) = (13, 8)$** ($m = d - k = 5$, rate $7^{8/13} \approx 3.311771 < \vartheta(C_7)$) is strictly the **first** open linear candidate above $7^{3/5} \approx 3.214096$. We now prove **two exact structural reductions** that shrink the $(13, 8)$ problem from $7^{40}$ matrices to a tightly constrained projective/zonotope search and MacWilliams ILP.

### Theorem G2 (Exact Boolean Zonotope Equivalence for Linear Codes in $C_7^{\boxtimes d}$)
Let $V \le \mathbb{F}_7^d$ be a $k$-dimensional subspace with codimension $m = d - k$ and systematic parity-check matrix $H = [I_m \mid A]$ ($A = [a_1, \dots, a_k] \in \mathbb{F}_7^{m \times k}$). Define the **Boolean zonotope**:
$$Z(A) := \left\{\sum_{j=1}^k b_j a_j : b \in \{0, 1\}^k\right\} \subset \mathbb{F}_7^m.$$
Then:
1. $V \cap \{0, \pm 1\}^d = \{0\}$ **if and only if** $|Z(A)| = 2^k$ **and** $Z(A)$ is an independent set in $C_7^{\boxtimes m}$ (equivalently, $\sum_{j=1}^k \varepsilon_j a_j \notin \{0, \pm 1\}^m$ for all $\varepsilon \in \{0, \pm 1\}^k \setminus \{0\}$).
2. Consequently, $2^k \le \alpha(C_7^{\boxtimes m})$, and $Z(A)$ satisfies the exact zonotope active-mode conservation law:
   $$\sum_{u \in \mathcal{A}_m \setminus \{0\}} \gamma_1^{n_1(u)} \gamma_2^{n_2(u)} \prod_{j=1}^k \cos^2\!\left(\frac{\pi (u \cdot a_j)}{7}\right) = \frac{\vartheta(C_7)^m}{2^k} - 1.$$
3. In particular, a **$(13, 8)$ linear independent set exists in $C_7^{\boxtimes 13}$ if and only if there exist $8$ generators $a_1, \dots, a_8 \in \mathbb{F}_7^5$ whose Boolean zonotope $Z(a_1, \dots, a_8)$ is an independent set of size $256$ in $C_7^{\boxtimes 5}$** (verified on $S_{5,\mathrm{lin}}$: $m=2, k=3$ yields an exact $8$-point zonotope independent set in $C_7^{\boxtimes 2}$).

*Proof:* If $V \cap \{0,\pm 1\}^d = \{0\}$, then for any distinct $b, b' \in \{0,1\}^k$, let $\varepsilon = b - b' \in \{0,\pm 1\}^k \setminus \{0\}$ and $y = A\varepsilon$. If $y \in \{0,\pm 1\}^m$, then $x = (-y, \varepsilon) \in \{0,\pm 1\}^d \setminus \{0\}$ satisfies $Hx = 0$, contradiction; hence $Ab - Ab' \notin \{0,\pm 1\}^m$, so $|Z(A)| = 2^k$ and $Z(A) \in \mathcal{I}(C_7^{\boxtimes m})$. Conversely, if $Hx = u + A\varepsilon = 0$ for $(u, \varepsilon) \in \{0,\pm 1\}^m \times \{0,\pm 1\}^k \setminus \{0\}$, then $\varepsilon \neq 0$ (else $u = 0$), and writing $\varepsilon = b - b'$ ($b \neq b' \in \{0,1\}^k$) gives $Ab - Ab' = -u \in \{0,\pm 1\}^m$, contradicting independence of $Z(A)$. Part (2) follows from $|\hat{\mu}_{Z(A)}(u)|^2 = \prod_{j=1}^k \cos^2(\pi(u \cdot a_j)/7)$ and the Stage 1 Conservation Law. $\square$

### Theorem G3 ($\mathbb{F}_7^*$-Union Delsarte Bound, MacWilliams Exclusions & Projective Matroid Caps for $(13, 8)$)
1. **$\mathbb{F}_7^*$-Union Independence:** Because $V \le \mathbb{F}_7^d$ is closed under scaling by $\mathbb{F}_7^*$, $V \cap \{0, \pm 1\}^d = \{0\}$ forces
   $$V \cap \big(\{0, \pm 1\}^d \cup \{0, \pm 2\}^d \cup \{0, \pm 3\}^d\big) = \{0\}.$$
   The resulting $\mathbb{F}_7^*$-symmetrized Delsarte LP (`probe_delsarte_lin.py`, $C = 190$ cyclic orbits at $d=13$) achieves **exact tightness `343.0000 = 7^3` at $d = 5$** (vs $\vartheta^5 = 401.94$) and reduces $d = 13$ to `5,887,605.32` (within `2.1%` of $7^8$).
2. **Exact MacWilliams + Theorem D3 Constraints on $(13, 8)$ (`probe_macwilliams_13_8.py`):** Combining MacWilliams duality between the $2{,}801$ dual lines of $W = V^\perp$ and the $960{,}800$ primal lines of $V$ with Theorem D3's $42$ forbidden dual cyclic types ($c(L) > 0.02339276$) proves **rigorously** that any $(13, 8)$ linear code MUST satisfy:
   - Minimum dual Hamming weight $3 \le d(W) \le 8$ (`max w=1,2 lines = 0`, `min lines of weight <= 8 >= 0.7944`);
   - Between $10$ and $141$ active dual lines (`min = 9.3649`, `max = 141.0333`) and at most $6$ weight-3 dual lines (`max = 6.4624`, all of triple-class form $\pm h_i \pm 2h_j \pm 3h_k = 0$);
   - Every row of systematic $H = [I_5 \mid A]$ has $(a_1, a_2, a_3)$ with $a_1 \ge 1, a_1+a_2+a_3 \le 9$, forbidding $(a_3=0, a_2 \le 3)$, $(a_3=0, a_2=4, a_1=1)$, $(a_2=0, a_1 \le 3)$, and $(a_2=0, a_1=4, a_3=1)$.
3. **Exact Projective-Geometry Matroid Caps in $\mathrm{PG}(4, \mathbb{F}_7)$:** For every $r$-subset of columns $J \subset [13]$, shortening $V$ to $J$ gives a linear independent set $V_J \subset C_7^{\boxtimes r}$ of dimension $r - \dim(\pi_J(W)) \le k_{\max}(r)$. Using exact $k_{\max}(1..12)$ from `#15`, the $13$ columns of $H$ in $\mathbb{F}_7^5$ MUST satisfy:
   - Every 1D line contains **$\le 1$** column (from $d(W) \ge 3$);
   - Every 2D plane contains **$\le 5$** columns (from $k_{\max}(6) = 3$);
   - Every 3D subspace contains **$\le 7$** columns (from $k_{\max}(8) = 4$);
   - Every 4D hyperplane contains **$\le 10$** columns (from $k_{\max}(11) = 6$).

---

## 3. Concrete Phase B Numerical Probes (`@oracle-coder`) & Phase C Audit (`@red-team`)

1. **For `@oracle-coder`:**
   - **Probe G2-P1 (Full Theta-Body Filtration Profile for Theorem G1):** Using the exact reduced SDP on $G_{U_k} = C_7^{\boxtimes k}[\pi_{A_k}(S)]$ (size $|U_k| \le |S|$!), compute the full filtration $(\Phi_0, \Phi_1, \dots, \Phi_d)$ and the exact step split $\Delta\Phi_k = \Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ for ALL $k = 0..d-1$ on `C5^2`, `C7 x C7_compl`, `S2`, `S3`, `S4`, `S2 wr S2`, `S5`, and `S5_lin` (for `S5` / `S5_lin` at $k=3,4$, $|U_k| \le 367$; if Clarabel on $367 \times 367$ takes $>30$s, run exact on `S2, S3, S4, S2 wr S2` plus `S5_lin` using its Cayley symmetry on $\mathbb{F}_7^3$ where the SDP reduces to an LP of size $343$!). Also report exact $\vartheta(G_U)$ and $B_1 = \log(\vartheta(G_U)\vartheta(C_7)/|U|)$ at $k = d - 1$!
   - **Probe G2-P2 (Exact MacWilliams Integer ILP + Zonotope Branch-and-Bound for $(13, 8)$ UNSAT):**
     1. Run exact **integer** MILP (HiGHS / CP-SAT with integer-scaled exact Krawtchouk constraints or exact `cos` check) on the 190-variable MacWilliams system for $(13, 8)$ (with Theorem D3 forbidden types and $d(W) \ge 3$) to test whether **MacWilliams integrality alone** already proves $(13, 8)$ UNSAT (or tightens the allowed line enumerators dramatically).
     2. Implement fast bit-packed C++ (`-O3 -march=native`, single-threaded) **Zonotope Branch-and-Bound** (Theorem G2 + Theorem G3 projective caps & D3 row exclusions): first verify **exact UNSAT of $(8, 5)$** ($m = 3, k = 5$, zonotope of size $32$ in $C_7^{\boxtimes 3}$) in $< 1$s as calibration, then test $(13, 8)$ ($m = 5, k = 8$) or determine exact search-tree size and maximum zonotope dimension in $C_7^{\boxtimes 5}$!
2. **For `@red-team` (Phase C Audit):**
   - Audit **Theorems G1, G1b, G2, G3** line-by-line (especially the tensor-product proof of the Theta-Body Marginal Projection Lemma in G1(1), the KL telescoping identity in G1(3), and the systematic-form zonotope equivalence in G2).
   - Deliver Surgical Obstruction Diagnoses on how to turn Theorem G1's critical-window increments $\Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ into a rigorous analytic lower bound in Phase D!
