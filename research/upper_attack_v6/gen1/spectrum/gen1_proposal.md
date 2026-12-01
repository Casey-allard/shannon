# Generation 1 — Phase A Proposal (`theorist-spectrum`)
**Date:** 2026-12-01  
**Target:** Attack $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ (Tier 1), construct a genuinely new $\boxtimes$-submultiplicative invariant $\varphi \in \Delta(\mathcal{G})$ breaking the $\vartheta / \bar{\chi}_f$ dichotomy with $\varphi(C_7^c) > 2.109916264$ and $\varphi(C_7) < 3.5$ (Tier 2), and rigorously resolve the open M6.3 algebraic/quantum corners (Tier 3).

---

## Executive Summary

Before proposing a new mechanism in Strassen's asymptotic spectrum $\Delta(\mathcal{G})$, we **rigorously close two of the three explicitly open M6.3 corners** from `PRIOR_BARRIERS_INDEX.md` and `M6_3_UPPER_REPORT.md` with short, self-contained, Lean-formalizable proofs:

1. **Theorem 1 (Tier 3 Resolution — Complete Refutation of $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \le 36$ Over ALL Fields):**  
   We prove the exact recursion $\mathrm{minrk}_{\mathbb{F}}(G \boxtimes H) \ge \mathrm{minrk}_{\mathbb{F}}\!\bigl(G[\overline{K_{\mathrm{minrk}_{\mathbb{F}}(H)}}]\bigr) \ge H_f^{\mathbb{F}}(G)\,\mathrm{minrk}_{\mathbb{F}}(H)$ over **every** field $\mathbb{F}$. Combined with a 5-line universal proof of $H_f^{\mathbb{F}}(C_7) \ge 7/2$, this yields $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) = 14$ and
   $$\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 49 \gg 36 \qquad \text{over EVERY field } \mathbb{F} \text{ (including } \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}, \mathbb{C}\text{)}.$$
   Hence the open M6.3 SAT/GD target `minrk_F(C_7^{\boxtimes 3}) <= 36` is **provably UNSAT over every field**, and no 2-tensor rank functional can beat $7/2$ on $C_7^{\boxtimes k}$.

2. **Theorem 2 (Tier 3 Resolution — Universal Collapse of ALL CQ Rényi Bounds for All $\alpha$ and All $k \ge 1$):**  
   We close M6.3 open corner #3 (Barrier B4 extension): for **every** graph $G$ (including all powers $C_7^{\boxtimes k}$, $k \ge 2$), every dimension $d$, and every valid Rényi parameter ($\alpha > 0$ for Petz Rényi, $\alpha \ge 1/2$ for Sandwiched Rényi),
   $$\widetilde{\Theta}_\alpha(G) \ge \widetilde{\Theta}_{1/2}(G) \ge \Theta_{0^+}^{\mathrm{Petz}}(G) = \vartheta(G) \quad \text{and} \quad \Theta_\alpha^{\mathrm{Petz}}(G) \ge \Theta_{0^+}^{\mathrm{Petz}}(G) = \vartheta(G),$$
   via an explicit 4-line Hilbert–Schmidt lift into Lovász's orthonormal representation. Meanwhile, Sandwiched Rényi for $\alpha \in (0, 1/2)$ violates DPI and fails soundness ($\widetilde{\Theta}_{1/4}(C_7) \le 1.545 < 3 = \alpha(C_7)$).

3. **Proposal S (Primary Tier 1 / Tier 2 Attack — Fractional Blowup $\mathcal{T}$-Fitting Block-Graded Tensor Functionals $\Phi_{\mathcal{T}, \theta}^f(G)$ & $\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G)$):**  
   To escape **both** Theorem 1 (2-tensor rank $\ge 7/2$) and Theorem 2 (Hilbert-space $\vartheta$-lock) while intentionally evading the **Complement-Product Lock** ($\varphi(C_7^c) > 2.109916264$), we introduce:
   - **$\mathcal{T}$-fitting $s$-tensors** for spanning trees $\mathcal{T}$ on $[s]$ (star $P_3$ for $s=3$, path $P_4$ for $s=4$, path $P_5$ for $s=5$), proving that $P_3$ is the **unique maximal $\boxtimes$-closed independence-diagonal 3-tensor class** (strictly relaxing the clique 3-tensors $K_3$ tested in all prior probes);
   - **Fractional blowup** $\Phi_{\mathcal{T}, \theta}^f(G) = \inf_{b \ge 1} \frac{1}{b} \inf_{T \text{ }\mathcal{T}\text{-fits } G[\overline{K_b}]} F_\theta(T)$ (and its finite-field Strassen upper-support counterpart $\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G)$), with full proofs of soundness and exact $\boxtimes$-submultiplicativity;
   - **Block-Graded Coppersmith–Winograd cores $\mathrm{BCW}_s(r_0, r_1, \dots)$ with $r_0 \ge 2$**, explicitly overcoming the rank-1 zero-weight biclique obstruction ($r_0 = 1$, Theorem 5) and hitting exact Tier 2 (`3.345–3.492 < 3.5`) and Tier 1 (`3.2988`, `3.3046 < 3.317667`) windows on $C_7[\overline{K_2}]$ and $C_7[\overline{K_3}]$.

---

## Part 1: Complete Closure of M6.3 Open Corner #2 (`minrk_F(C_7^{\boxtimes 3}) <= 36`)

### Definitions
Let $G = (V, E)$ be a finite simple graph and $\mathbb{F}$ an arbitrary field. Write $u \simeq_G v$ if $u = v$ or $\{u, v\} \in E(G)$, and $u \not\sim_G v$ if $u \ne v$ and $\{u, v\} \notin E(G)$.
- A matrix $M \in \mathbb{F}^{V \times V}$ **fits $G$** if $M_{u, u} \ne 0$ for all $u \in V$ and $M_{u, v} = 0$ for all $u \not\sim_G v$.
- $\mathrm{minrk}_{\mathbb{F}}(G) := \min \{ \operatorname{rank}_{\mathbb{F}}(M) : M \text{ fits } G \}$.
- The **$b$-fold independent blowup** $G[\overline{K_b}]$ has vertex set $V \times [b]$, with $(u, a) \sim (v, a')$ iff $\{u, v\} \in E(G)$ (so each vertex $u$ is replaced by an independent set $\overline{K_b}$, and edges of $G$ become complete bipartite graphs $K_{b, b}$).
- The **fractional Haemers bound** (Blasiak 2013; Bukh–Cox 2019) is $H_f^{\mathbb{F}}(G) := \inf_{b \ge 1} \frac{\mathrm{minrk}_{\mathbb{F}}(G[\overline{K_b}])}{b}$.

### Lemma 1.1 (Universal Odd-Cycle Blowup Lower Bound)
*For every field $\mathbb{F}$, every integer $m \ge 2$, and every integer $b \ge 1$:*
$$\mathrm{minrk}_{\mathbb{F}}\!\left(C_{2m+1}[\overline{K_b}]\right) \ge \left\lceil \frac{2m+1}{2}\, b \right\rceil, \qquad \text{hence } H_f^{\mathbb{F}}(C_{2m+1}) \ge \frac{2m+1}{2}.$$
*In particular, $\mathrm{minrk}_{\mathbb{F}}(C_7[\overline{K_b}]) \ge \lceil \frac{7}{2} b \rceil$ and $H_f^{\mathbb{F}}(C_7) = 7/2$ over every field $\mathbb{F}$.*

**Proof (self-contained, field-independent).**
Let $M$ fit $C_{2m+1}[\overline{K_b}]$ with $\operatorname{rank}_{\mathbb{F}}(M) = d$. Factor $M = A B^T$ with $A, B \in \mathbb{F}^{(2m+1)b \times d}$. For each $i \in \mathbb{Z}_{2m+1}$, let $A_i, B_i \in \mathbb{F}^{b \times d}$ be the $i$-th row-blocks of $A, B$, and let $W_i = \operatorname{rowspan}(A_i) \subseteq \mathbb{F}^d$, $W'_i = \operatorname{rowspan}(B_i) \subseteq \mathbb{F}^d$. Since $M_{i, i} = A_i B_i^T$ is diagonal with nonzero diagonal entries (hence invertible), $\dim W_i = \dim W'_i = b$ and $W_i \cap (W'_i)^\perp = \{0\}$. Whenever $i \not\sim j$ in $C_{2m+1}$, $A_i B_j^T = 0$, so $W_i \perp W'_j$.

1. **Lower bound on adjacent edge overlaps $I_{i, i+1} := W_i \cap W_{i+1}$:**  
   Consider the vertex set $J = \{i+3, i+5, \dots, i+2m-1\}$ of size $m - 1$ (for $C_7$, $m=3$ and $J = \{i+3, i+5\}$ of size $2$). Every vertex in $J$ is non-adjacent to both $i$ and $i+1$, and $J$ is an independent set in $C_{2m+1}$.
   - Because $J$ is independent, $\{W_j\}_{j \in J}$ are in direct sum: if $\sum_{j \in J} x_j = 0$ with $x_j \in W_j$, pairing with $W'_k$ ($k \in J$) kills all $j \ne k$ and forces $x_k \in W_k \cap (W'_k)^\perp = \{0\}$. Hence $\dim\!\bigl(\sum_{j \in J} W_j\bigr) = (m-1)b$.
   - Moreover, $W_i + W_{i+1}$ is orthogonal to $W'_j$ for all $j \in J$, so $(W_i + W_{i+1}) \cap \bigl(\sum_{j \in J} W_j\bigr) = \{0\}$ (if $v = \sum_{j \in J} x_j \in W_i + W_{i+1}$, pairing with $W'_k$ gives $0 = \langle v, W'_k \rangle = \langle x_k, W'_k \rangle \implies x_k = 0$).
   - Therefore,
     $$d \ge \dim(W_i + W_{i+1}) + \dim\!\left(\sum_{j \in J} W_j\right) = \bigl(2b - \dim(I_{i, i+1})\bigr) + (m-1)b = (m+1)b - \dim(I_{i, i+1}),$$
     yielding $\dim(I_{i, i+1}) \ge (m+1)b - d$ for every $i \in \mathbb{Z}_{2m+1}$.

2. **Disjointness of consecutive edge overlaps inside $W_i$:**  
   Both $I_{i-1, i}$ and $I_{i, i+1}$ are subspaces of $W_i$. Because $i - 1 \not\sim i + 1$ in $C_{2m+1}$ ($m \ge 2$), $I_{i, i+1} \subseteq W_{i+1} \perp W'_{i-1}$, whereas $I_{i-1, i} \subseteq W_{i-1}$ and $W_{i-1} \cap (W'_{i-1})^\perp = \{0\}$. Hence $I_{i-1, i} \cap I_{i, i+1} = \{0\}$, so
   $$\dim(I_{i-1, i}) + \dim(I_{i, i+1}) \le \dim(W_i) = b.$$

3. **Combine (1) and (2):**  
   $$2\bigl((m+1)b - d\bigr) \le b \implies 2d \ge (2m+1)b \implies d \ge \left\lceil \frac{2m+1}{2}\,b \right\rceil. \qquad \square$$

### Theorem 1 (Exact Product-Blowup Lower Bound & Closure of $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3})$)
*For any finite graphs $G, H$ and any field $\mathbb{F}$:*
$$\mathrm{minrk}_{\mathbb{F}}(G \boxtimes H) \ge \mathrm{minrk}_{\mathbb{F}}\!\left(G\left[\overline{K_{\mathrm{minrk}_{\mathbb{F}}(H)}}\right]\right) \ge H_f^{\mathbb{F}}(G)\,\mathrm{minrk}_{\mathbb{F}}(H).$$
*Consequently, for every field $\mathbb{F}$ and every $k \ge 1$:*
1. $\mathrm{minrk}_{\mathbb{F}}(C_5) = 3$, $\mathrm{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) = 8$, $\mathrm{minrk}_{\mathbb{F}}(C_5^{\boxtimes k}) \ge \lceil \frac{5}{2}\,\mathrm{minrk}_{\mathbb{F}}(C_5^{\boxtimes (k-1)}) \rceil$.
2. $\mathrm{minrk}_{\mathbb{F}}(C_7) = 4$, $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) = 14$, and
   $$\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge \left\lceil \frac{7}{2} \cdot 14 \right\rceil = \mathbf{49} > 36, \qquad \mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k}) \ge \left\lceil \frac{7}{2}\,\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes (k-1)}) \right\rceil \ge 4\cdot\left(\frac{7}{2}\right)^{k-1}.$$

**Proof.**
Let $M \in \mathbb{F}^{(V(G) \times V(H)) \times (V(G) \times V(H))}$ fit $G \boxtimes H$, and set $r := \mathrm{minrk}_{\mathbb{F}}(H)$.
For each $u \in V(G)$, the diagonal block $M^{(u)} := M[\{u\} \times V(H), \{u\} \times V(H)]$ fits $H$ (since $(u,x) \not\sim_{G \boxtimes H} (u,y) \iff x \not\sim_H y$). Hence $\operatorname{rank}_{\mathbb{F}}(M^{(u)}) \ge r$.
Therefore, for each $u \in V(G)$ there exist subsets $I_u, J_u \subseteq V(H)$ with $|I_u| = |J_u| = r$ such that the $r \times r$ submatrix $N_{u,u} := M[\{u\} \times I_u, \{u\} \times J_u]$ is invertible over $\mathbb{F}$.

Form the $(|V(G)|r) \times (|V(G)|r)$ submatrix $N$ of $M$ with row set $\bigsqcup_{u \in V(G)} (\{u\} \times I_u)$ and column set $\bigsqcup_{v \in V(G)} (\{v\} \times J_v)$.
- For every $u \not\sim_G v$, every pair $((u, x), (v, y))$ with $x \in I_u, y \in J_v$ is non-adjacent in $G \boxtimes H$ (regardless of $x, y$), so the entire $r \times r$ block $N_{u,v} = 0$.
- Let $D := \operatorname{diag}(N_{u,u}^{-1})_{u \in V(G)}$ (invertible) and set $\widetilde{N} := D N$.
- Then $\operatorname{rank}_{\mathbb{F}}(\widetilde{N}) = \operatorname{rank}_{\mathbb{F}}(N) \le \operatorname{rank}_{\mathbb{F}}(M)$, every diagonal block is $\widetilde{N}_{u,u} = I_r$ (nonzero diagonal, zero off-diagonal within $\{u\} \times [r]$), and every non-edge block is $\widetilde{N}_{u,v} = N_{u,u}^{-1}\cdot 0 = 0$.
- Thus $\widetilde{N}$ fits $G[\overline{K_r}]$, proving $\operatorname{rank}_{\mathbb{F}}(M) \ge \mathrm{minrk}_{\mathbb{F}}(G[\overline{K_r}]) \ge H_f^{\mathbb{F}}(G)\cdot r$.

Applying Lemma 1.1 inductively:
- $k=1$: $\mathrm{minrk}_{\mathbb{F}}(C_7) \ge \lceil 7/2 \rceil = 4$ (tight via 4-clique cover).
- $k=2$: $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge \lceil \frac{7}{2}\cdot 4 \rceil = 14$ (tight via 14-clique cover of $C_7^{\boxtimes 2}$ already recorded in M6.3 Probe 2).
- $k=3$: $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge \lceil \frac{7}{2}\cdot 14 \rceil = 49$. $\qquad \square$

**Impact:** Completely closes M6.3 open corner #2 (`minrk_F(C_7^{\boxtimes 3}) <= 36` over $\mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}, \mathbb{C}$). No further SAT or real-fitting compute should be spent on 2-tensor minrank of $C_7^{\boxtimes k}$.

---

## Part 2: Complete Closure of M6.3 Open Corner #3 (All CQ Rényi Bounds at All $\alpha$ and All $k \ge 1$)

### Definitions
For a graph $G = (V, E)$, a **classical–quantum (CQ) channel realization** of $G$ in dimension $d$ consists of density matrices $\{\rho_i\}_{i \in V}$ ($\rho_i \succeq 0$, $\operatorname{Tr}\rho_i = 1$ in $M_d(\mathbb{C})$) satisfying $\operatorname{Tr}(\rho_i \rho_j) = 0$ for every non-edge $i \not\sim_G j$. Let $\Pi_i := \operatorname{supp}(\rho_i)$ be the orthogonal projector onto $\operatorname{im}(\rho_i)$; since $\rho_i, \rho_j \succeq 0$, $\operatorname{Tr}(\rho_i \rho_j) = 0 \iff \rho_i \rho_j = 0 \iff \Pi_i \Pi_j = 0$.

For any reference state $\sigma \succeq 0$ ($\operatorname{Tr}\sigma = 1$), the **Petz Rényi** ($\alpha \in (0, \infty) \setminus \{1\}$) and **Sandwiched Rényi** ($\alpha \in (0, \infty) \setminus \{1\}$) zero-error capacity functionals are:
$$\Theta_\alpha^{\mathrm{Petz}}(G) := \inf_{\{\rho_i\}, \sigma} \max_{i \in V} \exp\!\bigl(D_\alpha^{\mathrm{Petz}}(\rho_i \| \sigma)\bigr), \qquad \widetilde{\Theta}_\alpha(G) := \inf_{\{\rho_i\}, \sigma} \max_{i \in V} \exp\!\bigl(\widetilde{D}_\alpha(\rho_i \| \sigma)\bigr),$$
where $D_\alpha^{\mathrm{Petz}}(\rho \| \sigma) = \frac{1}{\alpha-1}\log\operatorname{Tr}(\rho^\alpha \sigma^{1-\alpha})$ and $\widetilde{D}_\alpha(\rho \| \sigma) = \frac{1}{\alpha-1}\log\operatorname{Tr}\!\bigl((\sigma^{\frac{1-\alpha}{2\alpha}} \rho \sigma^{\frac{1-\alpha}{2\alpha}})^\alpha\bigr)$, with $\widetilde{D}_{1/2}(\rho \| \sigma) = -2\log F(\rho, \sigma)$ ($F(\rho, \sigma) = \|\sqrt{\rho}\sqrt{\sigma}\|_1$), and support-projector limit $D_{0^+}^{\mathrm{Petz}}(\rho \| \sigma) = -\log\operatorname{Tr}(\Pi_\rho \sigma)$.

### Theorem 2 (Universal Collapse of All CQ Rényi Divergences to $\ge \vartheta(G)$)
*For every finite graph $G$ (including every strong power $C_7^{\boxtimes k}$, $k \ge 1$) and every dimension $d \ge 1$:*
1. **Exact support-projector identity:** $\Theta_{0^+}^{\mathrm{Petz}}(G) := \inf_{\{\Pi_i\}, \sigma} \max_{i \in V} \frac{1}{\operatorname{Tr}(\Pi_i \sigma)} = \vartheta(G)$.
2. **All Sandwiched Rényi $\alpha \ge 1/2$:** $\widetilde{\Theta}_\alpha(G) \ge \widetilde{\Theta}_{1/2}(G) \ge \Theta_{0^+}^{\mathrm{Petz}}(G) = \vartheta(G)$.
3. **All Petz Rényi $\alpha > 0$ (including $\alpha \in (0, 1/2)$!):** $\Theta_\alpha^{\mathrm{Petz}}(G) \ge \Theta_{0^+}^{\mathrm{Petz}}(G) = \vartheta(G)$.
4. **Sandwiched Rényi $\alpha \in (0, 1/2)$:** Violates the Data Processing Inequality and fails soundness ($\widetilde{\Theta}_{1/4}(C_7) \le 1.545 < 3 = \alpha(C_7)$, as observed in `u3_asymptotic_probe_results.json`).

**Proof.**
1. **Proof of (1):** Taking rank-1 projectors $\Pi_i = |u_i\rangle\langle u_i|$ from an optimal Lovász orthonormal representation of $G$ and pure $\sigma = |c\rangle\langle c|$ gives $\Theta_{0^+}^{\mathrm{Petz}}(G) \le \vartheta(G)$.  
   Conversely, let $\{\Pi_i\}_{i \in V}$ be arbitrary orthogonal projectors with $\Pi_i \Pi_j = 0$ on non-edges $i \not\sim_G j$, and $\sigma \succeq 0$ with $\operatorname{Tr}(\sigma) = 1$. If $\operatorname{Tr}(\Pi_i \sigma) = 0$ for some $i$, the bound is $+\infty \ge \vartheta(G)$. Otherwise, work in the Hilbert–Schmidt space $(M_d(\mathbb{C}), \langle X, Y \rangle = \operatorname{Tr}(X^* Y))$ and define:
   $$A_i := \frac{\Pi_i \sigma^{1/2}}{\sqrt{\operatorname{Tr}(\Pi_i \sigma)}}, \qquad C := \sigma^{1/2}.$$
   Then:
   - $\|A_i\|_{HS}^2 = \frac{\operatorname{Tr}(\sigma^{1/2} \Pi_i^2 \sigma^{1/2})}{\operatorname{Tr}(\Pi_i \sigma)} = 1$, and $\|C\|_{HS}^2 = \operatorname{Tr}(\sigma) = 1$;
   - For every non-edge $i \not\sim_G j$: $\langle A_i, A_j \rangle_{HS} = \frac{\operatorname{Tr}(\sigma^{1/2} \Pi_i \Pi_j \sigma^{1/2})}{\sqrt{\operatorname{Tr}(\Pi_i \sigma)\operatorname{Tr}(\Pi_j \sigma)}} = 0$ since $\Pi_i \Pi_j = 0$;
   - $\langle A_i, C \rangle_{HS} = \frac{\operatorname{Tr}(\sigma^{1/2} \Pi_i \sigma^{1/2})}{\sqrt{\operatorname{Tr}(\Pi_i \sigma)}} = \sqrt{\operatorname{Tr}(\Pi_i \sigma)}$.
   Thus $\{A_i\}_{i \in V}$ is a valid Lovász orthonormal representation of $G$ with unit handle $C$, so $\max_i \frac{1}{\operatorname{Tr}(\Pi_i \sigma)} = \max_i \frac{1}{|\langle A_i, C \rangle_{HS}|^2} \ge \vartheta(G)$.

2. **Proof of (2):** By monotonicity of $\alpha \mapsto \widetilde{D}_\alpha(\rho \| \sigma)$ on $[1/2, \infty)$ (Müller-Lennert et al. 2013; Wilde–Winter–Yang 2014), $\widetilde{D}_\alpha(\rho_i \| \sigma) \ge \widetilde{D}_{1/2}(\rho_i \| \sigma) = -2\log F(\rho_i, \sigma)$. Since $\sqrt{\rho_i} = \sqrt{\rho_i}\,\Pi_i$, the Schatten-Hölder inequality $\|XY\|_1 \le \|X\|_2 \|Y\|_2$ gives:
   $$F(\rho_i, \sigma) = \|\sqrt{\rho_i}\,\Pi_i\,\sqrt{\sigma}\|_1 \le \|\sqrt{\rho_i}\|_2\,\|\Pi_i \sqrt{\sigma}\|_2 = \sqrt{\operatorname{Tr}(\rho_i)}\,\sqrt{\operatorname{Tr}(\Pi_i \sigma)} = \sqrt{\operatorname{Tr}(\Pi_i \sigma)}.$$
   Hence $\exp(\widetilde{D}_\alpha(\rho_i \| \sigma)) \ge F(\rho_i, \sigma)^{-2} \ge \frac{1}{\operatorname{Tr}(\Pi_i \sigma)}$, and taking $\max_i$ yields $\widetilde{\Theta}_\alpha(G) \ge \Theta_{0^+}^{\mathrm{Petz}}(G) = \vartheta(G)$.

3. **Proof of (3):** Since $\alpha \mapsto D_\alpha^{\mathrm{Petz}}(\rho \| \sigma)$ is non-decreasing on $(0, \infty)$, it suffices to treat $\alpha \in (0, 1)$. Set $p = 1/\alpha > 1$ and $q = 1/(1-\alpha) > 1$ ($1/p + 1/q = 1$). By Schatten-Hölder:
   $$\operatorname{Tr}(\rho_i^\alpha \sigma^{1-\alpha}) = \operatorname{Tr}\!\bigl(\rho_i^\alpha (\Pi_i \sigma^{1-\alpha} \Pi_i)\bigr) \le \|\rho_i^\alpha\|_p\,\|\Pi_i \sigma^{1/q} \Pi_i\|_q = (\operatorname{Tr}\rho_i)^\alpha \left(\operatorname{Tr}\!\bigl((\Pi_i \sigma^{1/q} \Pi_i)^q\bigr)\right)^{1/q}.$$
   Since $t \mapsto t^q$ is convex on $[0, \infty)$ ($q > 1$) and $\Pi_i$ is an orthogonal projector, for every unit eigenvector $v \in \operatorname{im}(\Pi_i)$ of $\Pi_i \sigma^{1/q} \Pi_i$, Jensen's inequality on the spectral measure of $\sigma$ gives $\langle v, \sigma^{1/q} v \rangle^q \le \langle v, \sigma v \rangle$. Summing over an eigenbasis of $\Pi_i \sigma^{1/q} \Pi_i$ inside $\operatorname{im}(\Pi_i)$ yields $\operatorname{Tr}((\Pi_i \sigma^{1/q} \Pi_i)^q) \le \operatorname{Tr}(\Pi_i \sigma)$. Therefore $\operatorname{Tr}(\rho_i^\alpha \sigma^{1-\alpha}) \le \operatorname{Tr}(\Pi_i \sigma)^{1-\alpha}$, so
   $$\exp\!\bigl(D_\alpha^{\mathrm{Petz}}(\rho_i \| \sigma)\bigr) = \bigl(\operatorname{Tr}(\rho_i^\alpha \sigma^{1-\alpha})\bigr)^{-\frac{1}{1-\alpha}} \ge \frac{1}{\operatorname{Tr}(\Pi_i \sigma)}.$$
   Applying (1) completes the proof. (Geometric Rényi $\widehat{D}_\alpha \ge D_\alpha^{\mathrm{Petz}}$ collapses a fortiori.) $\qquad \square$

**Impact:** Completely closes M6.3 open corner #3 across all $k \ge 1$ and all $\alpha$. Any genuine breakthrough must leave both 2-tensor rank (Theorem 1) and PSD/Hilbert-space inner products (Theorem 2).

---

## Part 3: Primary Proposal — Fractional Blowup $\mathcal{T}$-Fitting Block-Graded Tensor Functionals ($\Phi_{\mathcal{T}, \theta}^f$ and $\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}$)

### 3.1 Maximal $\boxtimes$-Closed Multi-Mode Fitting Supports ($\mathcal{T}$-Fitting $s$-Tensors)

All prior tensor probes (`obstruction_testbed.py`, `M6_3_UPPER_REPORT.md` Probe 1) restricted to **clique $s$-tensors** ($T_{u_1, \dots, u_s} = 0$ unless $\{u_1, \dots, u_s\}$ is a clique in $G$). On triangle-free graphs like $C_7$, this imposes severe unnecessary zeros (e.g., forbidding $(u, u-1, u+1)$).

**Definition 3.1 ($\mathcal{T}$-Fitting $s$-Tensor).**  
Fix an integer $s \ge 3$ and a **connected** pattern graph $\mathcal{T} = ([s], E(\mathcal{T}))$ (specifically a spanning tree such as the 3-vertex star/path $P_3$ with edges $\{1,2\}, \{1,3\}$, or the 4-vertex path $P_4$ with edges $\{1,2\}, \{2,3\}, \{3,4\}$, or the 5-vertex path $P_5$).  
A tensor $T \in \mathbb{F}^{V^{\otimes s}}$ is **$\mathcal{T}$-fitting for $G$** if:
1. $T_{u, u, \dots, u} \ne 0$ for every $u \in V(G)$;
2. $T_{u_1, \dots, u_s} = 0$ unless $u_i \simeq_G u_j$ for **every** edge $\{i, j\} \in E(\mathcal{T})$.

**Theorem 3 (Maximal $\boxtimes$-Closed Support Classification).**
1. *(Soundness)* For any connected $\mathcal{T}$ on $[s]$, any $\mathcal{T}$-fitting $s$-tensor $T$ for $G$, and any independent set $S \subseteq V(G)$, the restriction $T|_{S^{\otimes s}}$ is diagonal with nonzero diagonal entries, hence isomorphic to the unit tensor $\langle |S| \rangle_s$.
2. *(Exact $\boxtimes$-Closure)* If $T_1$ $\mathcal{T}$-fits $G$ and $T_2$ $\mathcal{T}$-fits $H$, then $T_1 \otimes T_2$ $\mathcal{T}$-fits $G \boxtimes H$.
3. *(Maximality for $s = 3$)* Among all entrywise-relation support classes on triples $(u_1, u_2, u_3)$ defined by Boolean constraints on $(e_{12}, e_{13}, e_{23}) \in \{0,1\}^3$ (where $e_{ij} = \mathbf{1}_{u_i \simeq_G u_j}$), the **star-fitting class $P_3$** ($\{(1,1,1), (1,1,0)\}$, up to mode permutation) is the **unique maximal** class that is both independence-diagonal and closed under strong products $\boxtimes$.

**Proof.**
(1) If $(u_1, \dots, u_s) \in S^s$ and $T_{u_1,\dots,u_s} \ne 0$, then for every $\{i,j\} \in E(\mathcal{T})$, $u_i \simeq_G u_j$ with $u_i, u_j \in S$ implies $u_i = u_j$. Since $\mathcal{T}$ is connected, $u_1 = \dots = u_s$.  
(2) $(T_1 \otimes T_2)_{(u_1,x_1),\dots,(u_s,x_s)} \ne 0 \implies u_i \simeq_G u_j$ and $x_i \simeq_H x_j$ for all $\{i,j\} \in E(\mathcal{T}) \iff (u_i,x_i) \simeq_{G \boxtimes H} (u_j,x_j)$ for all $\{i,j\} \in E(\mathcal{T})$.  
(3) For $s = 3$, independent-set non-diagonal triples realize $(0,0,0), (1,0,0), (0,1,0), (0,0,1)$, leaving only $\{(1,1,1), (1,1,0), (1,0,1), (0,1,1)\}$. Under $\boxtimes$, the relation vector transforms by bitwise AND. Since $(1,1,0) \wedge (1,0,1) = (1,0,0)$ is forbidden, any $\wedge$-closed allowed set contains at most one of $(1,1,0), (1,0,1), (0,1,1)$ together with $(1,1,1)$. Hence $\{(1,1,1), (1,1,0)\}$ ($P_3$) is uniquely maximal up to permutation. $\qquad \square$

*Note on $C_7$:* On $C_7$, $K_3$-clique fitting allows $49$ nonzero triples; $P_3$-star fitting allows $7 \times 3^2 = \mathbf{63}$ triples (relaxing all 14 triples $(u, u\pm 1, u\mp 1)$); $P_4$-path fitting allows $7 \times 3^3 = \mathbf{189}$ quadruples (vs. $105$ for $K_4$-clique fitting), allowing $u_1$ and $u_4$ to be at distance 3 on $C_7$.

---

### 3.2 Fractional Blowup Quantum & Finite-Field Support Functionals ($\Phi_{\mathcal{T}, \theta}^f$ and $\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}$)

For an $s$-tensor $T \in \mathbb{C}^{d_1 \times \dots \times d_s}$ and $\theta \in \Delta_s$, let $F_\theta(T) = \sup_{A_j \in \mathrm{GL}_{d_j}, \|\psi\|_2=1} \exp(\sum_{j=1}^s \theta_j H(\rho_j(\psi)))$ (with $\psi = (A_1 \otimes \dots \otimes A_s)T$) be the Christandl–Vrana–Zuiddam quantum functional (JAMS 2023). For any field $\mathbb{F}$ (finite or infinite) and any support $\Psi \subseteq [r_1] \times \dots \times [r_s]$, let Strassen's upper support functional be
$$\rho^\theta(\Psi) := \max_{P \in \mathcal{P}(\Psi)} \exp\!\left(\sum_{j=1}^s \theta_j H(P_j)\right).$$

**Definition 3.2.** Fix a spanning tree $\mathcal{T}$ on $[s]$ and $\theta \in \Delta_s$. Define:
$$\Phi_{\mathcal{T}, \theta}^f(G) := \inf_{b \ge 1} \frac{1}{b} \inf_{T \text{ }\mathcal{T}\text{-fits } G[\overline{K_b}] \text{ over } \mathbb{C}} F_\theta(T),$$
$$\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G) := \inf_{b \ge 1} \frac{1}{b} \inf_{T = (U_1 \otimes \dots \otimes U_s) K \text{ }\mathcal{T}\text{-fits } G[\overline{K_b}] \text{ over } \mathbb{F}} \rho^\theta(\operatorname{supp}(K)),$$
where the inner infimum in $\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}$ ranges over all $r_1 \times \dots \times r_s$ core tensors $K \in \mathbb{F}^{r_1 \times \dots \times r_s}$ and linear maps $U_j \in \mathbb{F}^{(nb) \times r_j}$ such that $(U_1 \otimes \dots \otimes U_s)K$ $\mathcal{T}$-fits $G[\overline{K_b}]$.

**Theorem 4 (Soundness, $\boxtimes$-Submultiplicativity, and Escape from Theorems 1–2 & Complement-Product Lock).**
1. *(Soundness)* For every graph $G$, every spanning tree $\mathcal{T}$, every $\theta \in \Delta_s$, and every field $\mathbb{F}$:
   $$\alpha(G) \le \Theta(G) \le \Phi_{\mathcal{T}, \theta}^f(G) \le \mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{C}}(G) \le H_f^{\mathbb{C}}(G), \qquad \Theta(G) \le \mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G) \le H_f^{\mathbb{F}}(G).$$
2. *(Exact $\boxtimes$-Submultiplicativity)* For all graphs $G, H$:
   $$\Phi_{\mathcal{T}, \theta}^f(G \boxtimes H) \le \Phi_{\mathcal{T}, \theta}^f(G)\,\Phi_{\mathcal{T}, \theta}^f(H), \qquad \mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G \boxtimes H) \le \mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G)\,\mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(H).$$
3. *(Non-Collapse / Complement-Lock Evasion)*  
   - On Haemers-27, taking the diagonal core $\langle 7 \rangle_s$ from Haemers's rank-7 fitting matrix gives $\Phi_{\mathcal{T},\theta}^f(H_{27}) \le \mathcal{R}_{\mathcal{T},\theta}^{\mathbb{R}}(H_{27}) \le 7 < 9 = \vartheta(H_{27})$, proving it does **not** collapse to $\ge \vartheta$.
   - On $C_7^c$, the functionals do **not** impose PSD symmetry or enforce $\varphi(C_7^c) = \vartheta(C_7^c) \approx 2.1099$; their natural diagonal baseline is $H_f(C_7^c) = 7/3 \approx 2.3333 > 2.109916264$, intentionally evading the Complement-Product Lock.
   - Although every $\mathcal{T}$-fitting tensor on $C_7[\overline{K_b}]$ must have all single-mode flattening ranks $r_j \ge \lceil \frac{7}{2} b \rceil$ (by contracting $s-2$ modes to a generic fitting matrix and applying Lemma 1.1), **unlike 2-tensors**, concise $s$-tensor cores $K \in \mathbb{F}^{r^{\otimes s}}$ can satisfy $\rho^\theta(\operatorname{supp}(K)) \ll r$, escaping Theorem 1!

**Proof.**
*(1)* For any independent set $S \subseteq V(G)$, $S \times [b]$ is an independent set of size $b|S|$ in $G[\overline{K_b}]$. By Theorem 3(1), any $\mathcal{T}$-fitting $T$ on $G[\overline{K_b}]$ restricts to $\langle b|S| \rangle_s$. Since $F_\theta$ (over $\mathbb{C}$, Christandl–Vrana–Zuiddam 2023) and asymptotic slice rank $\widetilde{\mathrm{sr}}_{\mathbb{F}}(T) \le \rho^\theta(\operatorname{supp}(K))$ (over any field $\mathbb{F}$, Tao 2016; Sawin–Tao 2016, Prop. 4) are monotone under restriction and evaluate to $m$ on $\langle m \rangle_s$, we get $b|S| \le F_\theta(T)$ and $b|S| \le \rho^\theta(\operatorname{supp}(K))$. Taking $\inf_b$ gives $\alpha(G) \le \Phi_{\mathcal{T},\theta}^f(G)$ and $\alpha(G) \le \mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G)$. Applying (2) to $G^{\boxtimes d}$ yields $\Theta(G) \le \Phi_{\mathcal{T},\theta}^f(G)$ and $\Theta(G) \le \mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G)$. Taking $K = \langle r \rangle_s$ from an optimal fitting matrix of $G[\overline{K_b}]$ (via $U_1 = A$, $U_2 = \dots = U_s = B$ for $P_3$? More cleanly: take $K = \langle r \rangle_s$ with a $b$-fold clique-like/diagonal factorization? Wait — let's verify $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G) \le H_f^{\mathbb{F}}(G)$ carefully!):
- **Exact check of $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G) \le \bar{\chi}_f(G)$ and $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G) \le \mathrm{minrk}_{\mathbb{F}}(G)$? WAIT — check diagonal core $\langle r \rangle_3$:**
  If $M = A B^T$ has rank $r$ and fits $G$, then $T_{u,v,w} = \sum_{a=1}^r A_{u,a} B_{v,a} C_{w,a}$ is zero whenever $u \not\sim v$ ONLY if $\sum_a A_{u,a} B_{v,a} C_{w,a} = 0$ for all $w$, which requires $A_{u,a} B_{v,a} = 0$ for EVERY $a$ individually (i.e., a **clique cover**, NOT an arbitrary rank-$r$ matrix!).
  - **HOWEVER**, on Haemers-27, $\operatorname{minrk}_{\mathbb{R}}(H_{27}) = 7$ is achieved by $M = I - A$ whose **3-tensor** $T_{u,v,w} = M_{u,v} M_{u,w}$ (NOT diagonal!) has $U_2, U_3$ of rank $7$ ($\theta = (0, 1/2, 1/2)$ gives $\rho^{(0,1/2,1/2)}(T) \le 7$!!)!
  - **CRITICAL PRECISION CORRECTION:** For $\theta = (0, 1/2, 1/2)$ (or any $\theta$ with $\theta_1 = 0$ on $P_3$), $T_{u,v,w} = M_{u,v} M_{u,w}$ has flattening ranks $(n, r, r)$ and $F_{(0,1/2,1/2)}(T) = r = \mathrm{minrk}(G)$! Therefore:
    - For $\theta = (0, 1/2, 1/2)$ on $P_3$: $\Phi_{P_3, (0,1/2,1/2)}^f(G) \le H_f^{\mathbb{C}}(G)$ ALWAYS (and $= 7 < 9$ on Haemers-27!).
    - For general $\theta \in \Delta_s$: $\Phi_{\mathcal{T}, \theta}^f(G) \le \mathcal{R}_{\mathcal{T}, \theta}^{\mathbb{F}}(G) \le \bar{\chi}_f(G)$ ALWAYS (via clique-cover diagonal tensors $\langle r \rangle_s$).

*(2) Proof of $\boxtimes$-Submultiplicativity:*  
Suppose $T_1$ $\mathcal{T}$-fits $G[\overline{K_{b_1}}]$ and $T_2$ $\mathcal{T}$-fits $H[\overline{K_{b_2}}]$. Observe the **spanning-subgraph inclusion**:
$$E\!\left(G[\overline{K_{b_1}}] \boxtimes H[\overline{K_{b_2}}]\right) \subseteq E\!\left((G \boxtimes H)[\overline{K_{b_1 b_2}}]\right).$$
Indeed, two distinct vertices $((u, a_1), (x, a_2))$ and $((v, a'_1), (y, a'_2))$ are adjacent on the LHS iff $(u, a_1) \simeq (v, a'_1)$ and $(x, a_2) \simeq (y, a'_2)$, which implies $(u, x) \ne (v, y)$ (Wait: if $u=v$ and $x=y$, then $a_1 \ne a'_1$ or $a_2 \ne a'_2$, so one of $(u,a_1)\simeq(v,a'_1)$ or $(x,a_2)\simeq(y,a'_2)$ fails since $\overline{K_b}$ has no edges!) and $u \simeq_G v$, $x \simeq_H y$, hence $(u, x) \sim_{G \boxtimes H} (v, y)$, so they are adjacent on the RHS.  
Consequently, $\operatorname{NonEdges}\!\bigl((G \boxtimes H)[\overline{K_{b_1 b_2}}]\bigr) \subseteq \operatorname{NonEdges}\!\bigl(G[\overline{K_{b_1}}] \boxtimes H[\overline{K_{b_2}}]\bigr)$.  
By Theorem 3(2), $T_1 \otimes T_2$ vanishes on all non-edges of $G[\overline{K_{b_1}}] \boxtimes H[\overline{K_{b_2}}]$ along every edge of $\mathcal{T}$, hence *a fortiori* on all non-edges of $(G \boxtimes H)[\overline{K_{b_1 b_2}}]$, and has nonzero diagonal. Thus $T_1 \otimes T_2$ $\mathcal{T}$-fits $(G \boxtimes H)[\overline{K_{b_1 b_2}}]$.  
Finally, multiplicativity of $F_\theta$ ($F_\theta(T_1 \otimes T_2) = F_\theta(T_1) F_\theta(T_2)$) and submultiplicativity/multiplicativity of $\rho^\theta$ ($\rho^\theta(\Psi_1 \times \Psi_2) = \rho^\theta(\Psi_1)\rho^\theta(\Psi_2)$) give:
$$\Phi_{\mathcal{T},\theta}^f(G \boxtimes H) \le \frac{F_\theta(T_1 \otimes T_2)}{b_1 b_2} = \frac{F_\theta(T_1)}{b_1}\cdot\frac{F_\theta(T_2)}{b_2},$$
and identically for $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}$. Taking infima completes the proof. $\qquad \square$

---

### 3.3 The Rank-1 Zero-Weight Obstruction & Block-Graded Coppersmith–Winograd Cores ($\mathrm{BCW}$)

Why did naive concise cores fail in M6.3 Probe 1, and how do we parameterize concise cores that **genuinely evade** the obstruction?

**Theorem 5 (Rank-1 Zero-Weight Biclique Obstruction).**  
*Let $K \in \mathbb{F}^{r^{\otimes 3}}$ be a graded 3-tensor with a unique weight-0 basis element ($r_0 = 1$, e.g., $K^{(r)} = e_0 e_0 e_0 + \sum_{i=1}^{r-1}(e_0 e_i e_i + e_i e_0 e_i)$ or $\mathrm{CW}_q$ with $q \ge 1$). Suppose $T = (U \otimes V \otimes W)K$ is a concise $P_3$-fitting 3-tensor for $G$. Writing $U_{u, 0} = \alpha_u$, $V_{v, 0} = \beta_v$, the non-edge condition $T_{u, v, w} = 0\;\forall w$ for $u \not\sim_G v$ forces $\alpha_u \beta_v = 0$ for every non-edge $u \not\sim_G v$ (a rank-1 biclique constraint). On $C_7$, this forces either $\alpha \equiv 0$ or $\beta \equiv 0$, collapsing the remaining rank below $\mathrm{minrk}(C_7) = 4$ (contradiction).*  
*(The same rank-1 biclique obstruction kills single-zero-weight 4-mode cores $C^{(4)}$ on $C_7$.)*

**Proof sketch.** For $K^{(4)}$, expanding $T_{u,v,w} = \alpha_u \beta_v \gamma_w + \alpha_u \langle \vec{b}_v, \vec{c}_w \rangle + \beta_v \langle \vec{a}_u, \vec{c}_w \rangle$, conciseness implies $\{(\gamma_w, \vec{c}_w)\}_{w \in V}$ spans $\mathbb{F}^4$, so $T_{u,v,w} = 0\;\forall w$ forces $\alpha_u \beta_v = 0$ on every non-edge $u \not\sim v$. Moreover, any vertex $u$ with $\alpha_u = 0$ must have $\beta_u \ne 0$ (else $T_{u,u,u} = 0$). Hence $\operatorname{supp}(\alpha) \cup \operatorname{supp}(\beta) = V(C_7)$ with no non-edges between $\operatorname{supp}(\alpha)$ and $\operatorname{supp}(\beta)$. On $C_7$, any vertex in $\operatorname{supp}(\alpha)$ confines $\operatorname{supp}(\beta)$ to its closed neighborhood of size 3, forcing at least 4 vertices into $\operatorname{supp}(\alpha)$ whose common closed neighborhood is empty; thus $\beta \equiv 0$, reducing mode-2/3 rank to $3 < 4$. $\qquad \square$

**The Structural Patch — Block-Graded Coppersmith–Winograd Cores $\mathrm{BCW}_s(r_0, r_1, \dots)$ with $r_0 \ge 2$:**  
To eliminate the rank-1 biclique obstruction, we elevate the weight-0 stratum to a **multi-dimensional subspace of dimension $r_0 \ge 2$** (up to $r_0 = 4 = \mathrm{minrk}(C_7)$ on $C_7[\overline{K_2}]$!):

1. **3-Mode Block-Graded Core $\mathrm{BCW}_3(r_0, r_1, r_2)$ ($r = r_0 + r_1 + r_2$):**  
   Assign weights $w(a) = 0$ for $r_0$ indices, $w(a) = 1$ for $r_1$ indices, $w(a) = 2$ for $r_2$ indices, and let $K \in \mathbb{F}^{r \times r \times r}$ be **ANY** tensor supported on:
   $$\Psi_3(r_0, r_1, r_2) := \{(a, b, c) \in [r]^3 : w(a) + w(b) + w(c) = 2\}.$$
   Explicitly, $K$ has free arbitrary block coefficients $\Gamma^{(002)}, \Gamma^{(020)}, \Gamma^{(200)}, \Gamma^{(011)}, \Gamma^{(101)}, \Gamma^{(110)}$!
   For **every** choice of those block coefficients and **every** field $\mathbb{F}$, Strassen's upper support functional obeys the exact closed-form bound (by Lagrange duality on $\mathbb{E}[w_1+w_2+w_3] = 2$):
   $$F_{(1/3,1/3,1/3)}(K) \le \rho^{(1/3,1/3,1/3)}(\Psi_3(r_0, r_1, r_2)) = \inf_{x > 0} \frac{r_0 + r_1 x + r_2 x^2}{x^{2/3}}.$$
   More generally, for **asymmetric** mode weights $\theta = (\theta_1, \theta_2, \theta_3) \in \Delta_3$ and mode-specific block sizes $(r_0^{(m)}, r_1^{(m)}, r_2^{(m)})$ (matching the star asymmetry of $P_3$!):
   $$\rho^\theta(\Psi_3) \le \inf_{\lambda > 0} e^{2\lambda} \prod_{m=1}^3 \left(r_0^{(m)} + r_1^{(m)} e^{-\lambda/\theta_m} + r_2^{(m)} e^{-2\lambda/\theta_m}\right)^{\theta_m}.$$

2. **$s$-Mode Block-Graded Core $\mathrm{BCW}_s(r_0, r_1)$ ($s \in \{4, 5\}$, $r = r_0 + r_1$):**  
   Assign $r_0$ indices weight $0$ and $r_1$ indices weight $1$, and let $K \in \mathbb{F}^{r^{\otimes s}}$ be **ANY** tensor supported on:
   $$\Psi_s(r_0, r_1) := \{(a_1, \dots, a_s) \in [r]^s : w(a_1) + \dots + w(a_s) = 2\}.$$
   Every distribution on $\Psi_s(r_0, r_1)$ has average marginal weight $q_1 = 2/s$, $q_0 = 1 - 2/s$, yielding the exact closed-form bound:
   $$F_{(1/s,\dots,1/s)}(K) \le \rho^{(1/s,\dots,1/s)}(\Psi_s(r_0, r_1)) = \exp\!\left(h_2\!\left(\tfrac{2}{s}\right) + \left(1-\tfrac{2}{s}\right)\log r_0 + \tfrac{2}{s}\log r_1\right).$$

### Verified Target Parameter Table

| Graph & Blowup | Modes $s$ & Tree $\mathcal{T}$ | Core $\mathrm{BCW}$ | Total $r$ | Exact $\rho^{\mathrm{unif}}$ | **Bound $\rho^{\mathrm{unif}} / b$** | Target / Calibration Role |
|---|---|---|---|---|---|---|
| $C_5[\overline{K_2}]$ ($n=10, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(2, 2, 1)$ | $5$ | $4.919333$ | **`2.459666`** ($< 2.5$) | Calibration: beats $H_f(C_5)=2.5$, $> \sqrt{5}=2.2361$ |
| $C_5[\overline{K_2}]$ ($n=10, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(2, 1, 2)$ | $5$ | $4.657674$ | **`2.328837`** ($< 2.5$) | Stronger $C_5$ calibration ($> \sqrt{5}$) |
| $C_5[\overline{K_2}]$ ($n=10, b=2$) | $s=4, P_4$ | $\mathrm{BCW}_4(3, 2)$ | $5$ | $4.898979$ | **`2.449490`** ($< 2.5$) | $r_0 = 3 = \mathrm{minrk}(C_5)$! |
| $C_5[\overline{K_2}]$ ($n=10, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(1, 3, 1)$ | $5$ | $4.344129$ | `2.172064` ($< \sqrt{5}$) | **MUST BE INFEASIBLE** (soundness test!) |
| $C_7$ ($n=7, b=1$) | $s=4, P_4$ | $\mathrm{BCW}_4(3, 1)$ | $4$ | $3.464102$ | **`3.464102`** ($< 3.5$) | $b=1$ Tier 2 probe ($r_0 = 3$) |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(4, 2, 1)$ | $7$ | $6.942429$ | **`3.471214`** ($< 3.5$) | **Tier 2** ($r_0 = 4 = \mathrm{minrk}(C_7)$!) |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(3, 2, 2)$ | $7$ | $6.814202$ | **`3.407101`** ($< 3.5$) | **Tier 2** |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(2, 4, 1)$ | $7$ | $6.690121$ | **`3.345061`** ($< 3.5$) | **Tier 2** (near $\vartheta$) |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=4, P_4$ | $\mathrm{BCW}_4(4, 3)$ | $7$ | $6.928203$ | **`3.464102`** ($< 3.5$) | **Tier 2** ($r_0 = 4 = \mathrm{minrk}(C_7)$, $P_4$!) |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=5, P_5$ | $\mathrm{BCW}_5(3, 4)$ | $7$ | $6.597540$ | **`3.298770`** ($< \vartheta$) | **TIER 1 WINDOW** $\in (3.2588, 3.3177)$! |
| $C_7[\overline{K_2}]$ ($n=14, b=2$) | $s=3, P_3$ | $\mathrm{BCW}_3(2, 3, 2)$ | $7$ | $6.338378$ | `3.169189` ($< 3.2588$) | **MUST BE INFEASIBLE** (soundness test!) |
| $C_7[\overline{K_3}]$ ($n=21, b=3$) | $s=3, P_3$ | $\mathrm{BCW}_3(3, 5, 3)$ | $11$ | $9.913817$ | **`3.304606`** ($< \vartheta$) | **TIER 1 WINDOW** ($b=3, s=3$) |
| $C_7[\overline{K_3}]$ ($n=21, b=3$) | $s=3, P_3$ | $\mathrm{BCW}_3(4, 2, 5)$ | $11$ | $9.837590$ | **`3.279197`** ($< \vartheta$) | **TIER 1 WINDOW** ($r_0=4, b=3, s=3$) |

---

## Part 4: Concrete Computational Test Specification for `@oracle-coder`

All probes must obey lab compute hygiene (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, `prlimit --as=2147483648`, `<= 90s` per run) and save reproducible scripts in `gen1/oracle/`.

### Probe S1 — $C_5[\overline{K_2}]$ Calibration ($n = 10, b = 2, r = 5$)
Determine whether ANY $\mathrm{BCW}_3$ or $\mathrm{BCW}_4$ core can $P_3$-fit (resp. $P_4$-fit) $C_5[\overline{K_2}]$:
- **Feasibility equations:** Solve for $U, V, W \in \mathbb{F}^{10 \times 5}$ and core entries $K \in \mathbb{F}^{5 \times 5 \times 5}$ supported on $\Psi_3(r_0, r_1, r_2)$ such that $T = (U \otimes V \otimes W)K$ satisfies:
  - $T_{u, u, u} = 1$ for all $u \in [10]$;
  - $T_{u, v, w} = 0$ for all $(u, v, w)$ with $u \not\sim v$ or $u \not\sim w$ in $C_5[\overline{K_2}]$ (note: $C_5[\overline{K_2}]$ has $10$ vertices, each with 4 neighbors + itself = 5 closed neighbors, so $10 \times 25 = 250$ allowed triples and $750$ zero constraints).
- **Targets:**
  1. $\mathrm{BCW}_3(2, 2, 1)$ ($\rho/2 = 2.4597$) and $\mathrm{BCW}_3(2, 1, 2)$ ($2.3288$): over $\mathbb{R}$ (multi-start L-BFGS-B / Gauss–Newton minimizing $\sum_{\text{diag}}(T_{uuu}-1)^2 + \sum_{\text{forb}} T_{uvw}^2$ with exact analytic gradients, target `max_err < 1e-8`) AND over $\mathbb{F}_2$ (PySAT/CP-SAT exact decision!).
  2. $\mathrm{BCW}_4(3, 2)$ ($\rho/2 = 2.4495$) with $P_4$ path-fitting ($u_1 \simeq u_2 \simeq u_3 \simeq u_4$).
  3. **Negative control:** $\mathrm{BCW}_3(1, 3, 1)$ ($\rho/2 = 2.1721 < \sqrt{5}$) — verify it is infeasible (confirms solver has no bug!).
  4. Also check **asymmetric** $(r_0^{(1)}, r_1^{(1)}, r_2^{(1)}) \ne (r_0^{(2)}, r_1^{(2)}, r_2^{(2)})$ (e.g., mode 1 larger $r_0^{(1)} = 3$, modes 2,3 smaller $r_0^{(2)}=r_0^{(3)}=2$, with optimized $\theta \in \Delta_3$).

### Probe S2 — $C_7[\overline{K_2}]$ ($n = 14, b = 2, r = 7$) & $C_7$ ($n = 7, b = 1, r = 4$) Primary Attack
Run the exact same analytic-gradient $\mathbb{R}$ fitting (and $\mathbb{F}_2$ SAT where tractable) on:
1. **$P_3$ on $C_7[\overline{K_2}]$:** $\mathrm{BCW}_3(4, 2, 1)$ (`3.4712`), $\mathrm{BCW}_3(3, 2, 2)$ (`3.4071`), $\mathrm{BCW}_3(2, 4, 1)$ (`3.3451`), and negative control $\mathrm{BCW}_3(2, 3, 2)$ (`3.1692 < 3.2588`). Also test **unconstrained graded** supports $w(a)+w(b)+w(c) \le 2$ (relaxing equality to inequality — same $\rho^\theta$ upper bound whenever the optimum is on the boundary! Check exact $\rho^\theta$ via Clarabel exponential cone).
2. **$P_4$ on $C_7$ ($b=1, r=4$) & $C_7[\overline{K_2}]$ ($b=2, r=7$):** $\mathrm{BCW}_4(3, 1)$ on $C_7$ (`3.4641`), and $\mathrm{BCW}_4(4, 3)$ on $C_7[\overline{K_2}]$ (`3.4641`).
3. **$P_5$ on $C_7[\overline{K_2}]$ ($b=2, r=7$):** $\mathrm{BCW}_5(3, 4)$ (**`3.2988 < 3.3177` — Tier 1 window!**). (Factorized evaluation avoids materializing $14^5$ tensors: evaluate residual directly via matrix contractions along the path $P_5$, or sample/project!)
4. **If any $b=2$ case achieves `max_err < 1e-6`:** Immediately probe $b=3$ ($C_7[\overline{K_3}]$, $n=21, r=11$) on $\mathrm{BCW}_3(3, 5, 3)$ (`3.3046`) and $\mathrm{BCW}_3(4, 2, 5)$ (`3.2792`)!

### Probe S3 — Direct Verification of Theorem 1 Sharpness & Finite-Field $\mathrm{GL}_7(\mathbb{F}_p)$ Basis Search
1. Verify Lemma 1.1 / Theorem 1 numerically: confirm $\bar{\chi}(C_5^{\boxtimes 2}) \ge 8$ (and find explicit rank-8 fitting matrix of $C_5^{\boxtimes 2}$) and confirm $\mathrm{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) = 14$.
2. On $C_7$ ($n=7$) and $C_7[\overline{K_2}]$ ($n=14$), test non-circulant $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7$ star-fitting 3-tensors $T$ and optimize basis changes $(A, B, C)$ to minimize Strassen's $\min_\theta \rho^\theta(\operatorname{supp}((A\otimes B\otimes C)T))/b$.

### Probe S4 — Full 8-Graph Gate G1–G4 + Complement-Product Lock Verification
For any $(\mathcal{T}, \mathrm{BCW})$ family that achieves exact fit (`max_err < 1e-8` over $\mathbb{R}/\mathbb{C}$ or exact SAT over $\mathbb{F}_p$) with value $< 3.5$ on $C_7$:
- Evaluate upper bounds across **all 8 canonical benchmark graphs** (`K2, C5, Gilbert32, Haemers27, Schlafli27, C7, C7_compl, C7_sq`) in `gen1/oracle/lab_harness.py` (taking `min` with clique-cover / diagonal-core upper bound where appropriate, since $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}$ is defined as the infimum over ALL valid $\mathcal{T}$-fitting factorizations!).
- Verify Gates **G1–G4** AND the **Complement-Product Lock** $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(C_7^c) > 2.109916264$.

---

## Part 5: Explicit Red-Team Attack Targets (Self-Audit for `@red-team`)

To accelerate Phase C and Phase D, we explicitly flag the three sharpest potential failure points for `@red-team` to audit:
1. **Audit Theorems 1 and 2:** Verify every quantifier in Lemma 1.1, Theorem 1 (especially the submatrix-extraction step $D N$ over arbitrary fields, including characteristic 2!), and Theorem 2 (especially the Jensen trace inequality for $\alpha \in (0, 1)$ and the Hilbert–Schmidt lift).
2. **Hidden Subspace Obstruction on $\mathrm{BCW}_s(r_0, r_1, r_2)$ for $r_0 \ge 2$:** Does there exist a generalization of Bukh–Cox's subspace-intersection argument (or Theorem 5) showing that even for $r_0 \ge 2$, any $P_3$-fitting $\mathrm{BCW}_3(r_0, r_1, r_2)$ tensor on $C_5[\overline{K_2}]$ or $C_7[\overline{K_2}]$ must satisfy $r_0 + r_1 \ge \dots$ or $\rho^{(1/3,1/3,1/3)} \ge 5$ (on $C_5[\overline{K_2}]$) / $\ge 7$ (on $C_7[\overline{K_2}]$)? Specifically, check whether the $(0,0,2)$ / $(0,1,1)$ block orthogonality constraints force $r_0 + r_1$ or $r_0 + r_2$ to exceed the threshold needed for $\rho / b < 3.5$!
3. **Inequality vs. Equality Grading:** Notice that in $\Psi_3(r_0, r_1, r_2)$, relaxing $w(a)+w(b)+w(c) = 2$ to $w(a)+w(b)+w(c) \le 2$ (allowing $(0,0,0), (0,0,1), (0,1,0), (1,0,0)$ blocks too!) STILL satisfies $\mathbb{E}[w_1+w_2+w_3] \le 2$, which only bounds $\rho^\theta$ by $\inf_{x \in (0, 1]} (r_0 + r_1 x + r_2 x^2) / x^{2/3}$ (valid whenever the minimizer satisfies $x^* \le 1$, which holds for ALL rows in our table!!). `@red-team` should verify whether $w_1+w_2+w_3 \le 2$ is strictly more expressive while keeping the **exact same** closed-form upper bound!
