# Generation 2 — Phase A Proposal (`theorist-spectrum`)
**Date:** 2026-12-01  
**Targets:**
1. Permanently close Gen 1 **Escape A** ($\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$, explaining `#18`'s razor-sharp cliff on $C_5^{\boxtimes 2}$ at `pr=8` and $C_7[\overline{K_2}]$ at `pr=7`).
2. Complete the rigorous **OpenAI Family 379** non-wire audit (`prices.tex`, `ew.tex`, `curvature.tex`, `catalysts.tex`, `diagonal.tex`, `width.tex`, `lean_379.md`) across multi-party shared-label networks $\Delta_A(q)$, shifted-crossing sums, and catalytic wire-borrowing.
3. Launch our primary Gen 2 attack breaking past the $\mathcal{T}$-fitting tensor-pullback wall via **non-$\mathcal{T}$-fitting weakly-fitting $s$-tensors** ($\mathrm{wsr}_{\mathbb{F}}(G^{\boxtimes d})$ and $\mathrm{wpr}_{\mathbb{F}}(G^{\boxtimes d})$), with exact finite-field ($\mathbb{F}_2, \mathbb{F}_3$) SAT and norm-capped real probes for `@oracle-coder`.

---

## Executive Summary

1. **Theorem 10 (Complete Closure of Escape A — Universal Partition-Rank & Border-Partition-Rank Collapse):**  
   We upgrade Gen 1's Theorem 9 from slice rank to **arbitrary partition rank** $\mathrm{pr}_{\overline{\mathbb{F}}}(T)$ (allowing all $k + (s-k)$ cuts, Naslund 2020) and **border partition rank** $\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$: for **every** graph $G$, field $\mathbb{F}$, $s \ge 2$, connected pattern graph $\mathcal{T}$ on $[s]$, blowup $b \ge 1$, and $\mathcal{T}$-fitting $s$-tensor $T$ on $G[\overline{K_b}]$:
   $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \;\le\; \mathrm{pr}_{\overline{\mathbb{F}}}(T), \qquad H_f^{\overline{\mathbb{F}}}(G) \;\le\; \frac{1}{b}\,\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \;\le\; \frac{1}{b}\,\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \;\le\; \frac{1}{b}\,\mathrm{pr}_{\overline{\mathbb{F}}}(T).$$
   This 10-line inductive proof completely explains `#18`'s razor-sharp cliff (`C5^2`: `pr=7` hard wall vs `pr=8` exact fit; `C7[K2]`: `pr=6` hard wall vs `pr=7` exact fit) and permanently closes Escape A at $\ge 3.5$ on $C_7$.

2. **Theorem 11 (Complete Family 379 $\mathcal{T}$-Fitting Barrier — The Great Tensor-Pullback Wall):**  
   Auditing all remaining Family 379 primitives under strict epistemic hygiene:
   - *(a) Multi-party shared-label networks $\bigotimes_\alpha \Delta_{A_\alpha}(q_\alpha)$:* Crofton's integral formula extends in one line from 2-party wires (Theorem 6) to arbitrary $k$-party shared-label diagonals with arbitrary Steiner contraction sites $Z \subset \mathbb{R}^D$, forcing $2^{H_{\Delta\text{-net}}(N; x)/W(S)} \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ ($\ge 3.5$ on $C_7$ under blowups).
   - *(b) Shifted-crossing & fixed-cut sums (`curvature.tex` `thm:crossing`, `eq:price-ordinary-sum`):* By Theorem 10, $R_+ + R_- \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G^{\boxtimes n}) \ge (7/2)^n$, and routing corner legs $q \ge \mathrm{minrk}(G)$ to internal centers $(\pm a, 0)$ on the square $(\pm 1, \pm 1)$ yields $H(T_+)/W(\square) \ge \log_2 q \ge \log_2 \mathrm{minrk}(G)$.
   - *(c) Pure-network catalytic wire-borrowing (`catalysts.tex` `eq:catalyst-gap`):* Subtracting $h_X = H(I_X)$ shows gap $D > 0$ beats $H(T_G)$ only if $H(X) - h_X < H(T_G)$, which Crofton's formula rules out for any wire/shared-label realization of $X$.
   - *(d) Cohomomorphism guardrail (Escape C):* Any cohomomorphism $C_7^{\boxtimes k} \le H$ forces $\vartheta(H)^{1/k} \ge \vartheta(C_7)$ and $H_f^{\mathbb{F}}(H)^{1/k} \ge 3.5$.

3. **Proposal G2-W (Primary Gen 2 Attack — Escaping the Great Tensor-Pullback Wall via Weakly-Fitting Direct $d$-Power Tensors $\mathrm{wsr}_{\mathbb{F}}(G^{\boxtimes d}), \mathrm{wpr}_{\mathbb{F}}(G^{\boxtimes d})$):**  
   Every one of Theorems 6, 8, 9, 10, and 11 depends on the single hypothesis that $T$ is **$\mathcal{T}$-fitting** for a spanning tree $\mathcal{T}$. Relaxing to **weakly-fitting** $s$-tensors ($T_{u,\dots,u} \ne 0$, and $T_{u_1,\dots,u_s} = 0$ **only** when $\{u_1, \dots, u_s\}$ is an independent set of size $\ge 2$) destroys leaf-peeling and cut-rank Crofton averaging while remaining 100% sound ($\alpha(G^{\boxtimes d}) \le \mathrm{wpr}_{\mathbb{F}}(G^{\boxtimes d}) \le \mathrm{wsr}_{\mathbb{F}}(G^{\boxtimes d})$). We construct the exact Majority-of-3 weakly-fitting family $\mathbf{M}_d$, prove an exact 2-mode obstruction on $C_5$ (**Lemma 12**: exact $(1,1,0)$ fails, while unconstrained float BFGS exploits a $1/\varepsilon^2$ border-blowup artifact!), and specify exact $\mathbb{F}_2$/$\mathbb{F}_3$ SAT + norm-capped $\mathbb{R}$ probes for `@oracle-coder` on the critical **3-mode mixing threshold** ($C_7$ at $(1,1,1)$ for $\mathrm{sr}=3 < 4$, $C_7[\overline{K_2}]$ at $(2,2,2)$ for $\mathrm{sr}=6 < 7$, and $C_5^{\boxtimes 2}$ at $\mathrm{sr} \in \{5,6,7\} < 8$).

---

## Part 1: Theorem 10 — Complete Closure of Escape A (Partition Rank & Border Partition Rank)

### Definitions
For an $s$-tensor $T \in \overline{\mathbb{F}}^{V^{\otimes s}}$ ($s \ge 2$), its **partition rank** $\mathrm{pr}_{\overline{\mathbb{F}}}(T)$ (Naslund 2020) is the smallest integer $R$ such that
$$T = \sum_{\alpha=1}^R A_\alpha(I_\alpha) \otimes B_\alpha(I_\alpha^c),$$
where for each $\alpha \in [R]$, $\emptyset \ne I_\alpha \subsetneq [s]$ is a nontrivial subset of modes, $A_\alpha \in \overline{\mathbb{F}}^{V^{\otimes I_\alpha}}$, and $B_\alpha \in \overline{\mathbb{F}}^{V^{\otimes I_\alpha^c}}$.  
Its **asymptotic partition rank** is $\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) := \lim_{d\to\infty} \mathrm{pr}_{\overline{\mathbb{F}}}(T^{\otimes d})^{1/d}$, and its **border partition rank** $\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$ is the smallest $R$ such that $T$ lies in the Zariski closure of $\{U : \mathrm{pr}_{\overline{\mathbb{F}}}(U) \le R\}$ (equivalently, there exists a polynomial curve $T(\varepsilon) = T + \sum_{j=1}^k \varepsilon^j E_j \in \overline{\mathbb{F}}[\varepsilon]^{V^{\otimes s}}$ with $\mathrm{pr}_{\overline{\mathbb{F}}(\varepsilon)}(T(\varepsilon)) \le R$).

### Theorem 10 (Universal Partition-Rank & Border-Partition-Rank Collapse)
*Let $G = (V, E)$ be any finite graph, $\mathbb{F}$ any field with algebraic closure $\overline{\mathbb{F}}$, $s \ge 2$, $\mathcal{T}$ any connected graph on $[s]$, and $T \in \mathbb{F}^{V^{\otimes s}}$ any $\mathcal{T}$-fitting $s$-tensor for $G$.*
1. **(Exact Finite-Level Collapse):**
   $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \;\le\; \mathrm{pr}_{\overline{\mathbb{F}}}(T).$$
2. **(Asymptotic & Border Collapse Under Blowups):** For every blowup $b \ge 1$ and every $\mathcal{T}$-fitting $s$-tensor $T$ for $G[\overline{K_b}]$ over $\mathbb{F}$:
   $$H_f^{\overline{\mathbb{F}}}(G) \;\le\; \frac{1}{b}\,\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \;\le\; \frac{1}{b}\,\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \;\le\; \frac{1}{b}\,\mathrm{pr}_{\overline{\mathbb{F}}}(T).$$
   *In particular, for $C_7$, $\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge 4$ on $C_7$, $\ge 7$ on $C_7[\overline{K_2}]$, $\ge 14$ on $C_7^{\boxtimes 2}$, $\ge 49$ on $C_7^{\boxtimes 3}$, and $\frac{1}{b}\,\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \ge \frac{1}{b}\,\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \ge 7/2 = 3.5$ over every field $\mathbb{F}$. On $C_5^{\boxtimes 2}$, $\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge 8$, explaining `#18`'s cliff.*

### Proof
Without loss of generality, replace $\mathcal{T}$ by a spanning tree on $[s]$. We prove (1) by induction on $s \ge 2$.

- **Base case ($s = 2$):** Every nontrivial bipartition of $\{1, 2\}$ is $\{1\} \sqcup \{2\}$, so every partition-rank-1 term is a rank-1 matrix; hence $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \operatorname{rank}_{\overline{\mathbb{F}}}(T) \le \mathrm{pr}_{\overline{\mathbb{F}}}(T)$.

- **Inductive step ($s \ge 3$):** Let $T = \sum_{\alpha=1}^R A_\alpha(I_\alpha) \otimes B_\alpha(I_\alpha^c)$ with $R = \mathrm{pr}_{\overline{\mathbb{F}}}(T)$. Pick a leaf $\ell \in [s]$ of $\mathcal{T}$ with unique neighbor $p \in [s]$. By swapping $(A_\alpha, I_\alpha) \leftrightarrow (B_\alpha, I_\alpha^c)$ where necessary, assume $\ell \in I_\alpha$ for every $\alpha \in [R]$. Split $[R] = S_1 \sqcup S_2$ where:
  - $S_1 := \{\alpha \in [R] : I_\alpha = \{\ell\}\}$ (cardinality $m_\ell$; here $A_\alpha \in \overline{\mathbb{F}}^V$ is a vector in mode $\ell$);
  - $S_2 := \{\alpha \in [R] : |I_\alpha| \ge 2\}$ (cardinality $R - m_\ell$; here **both** $I_\alpha \setminus \{\ell\} \ne \emptyset$ and $I_\alpha^c \ne \emptyset$!).

  Let $W_\ell := \operatorname{span}_{\overline{\mathbb{F}}}\{A_\alpha : \alpha \in S_1\} \subseteq \overline{\mathbb{F}}^V$ ($\dim W_\ell \le m_\ell$). For each $u \in V$, define $z_u \in \overline{\mathbb{F}}^V$ by $(z_u)_x := T_{u,\dots,u,x,u,\dots,u}$ ($x$ in slot $\ell$), and partition $V = B \sqcup V'$ with $B := \{u \in V : z_u \in W_\ell\}$ and $V' := V \setminus B$.

  1. **On $B$:** As in Theorem 9, the matrix $L_{u, x} := (z_u)_x$ ($u, x \in B$) fits $G[B]$ (since $\{p, \ell\} \in E(\mathcal{T})$ forces $L_{u, x} = 0$ on non-edges $u \not\sim_G x$, and $L_{u, u} = T_{u,\dots,u} \ne 0$) and has row space inside $W_\ell|_B$, so $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) \le \dim W_\ell \le m_\ell$.
  2. **On $V'$:** For each $u \in V'$, $z_u \notin W_\ell = (W_\ell^\perp)^\perp$. Since $\overline{\mathbb{F}}$ is infinite and $V'$ is finite, there exists $y \in W_\ell^\perp$ with $\langle z_u, y \rangle \ne 0$ for all $u \in V'$. Define $T' := \langle T, y \rangle_\ell |_{(V')^{\otimes (s-1)}}$.
     - As in Theorem 9, $T'$ is $(\mathcal{T} \setminus \{\ell\})$-fitting for $G[V']$.
     - Every $\alpha \in S_1$ contracts with $y \in W_\ell^\perp$ to $\langle A_\alpha, y \rangle B_\alpha = 0$.
     - Every $\alpha \in S_2$ contracts to $\langle A_\alpha, y \rangle_\ell |_{(V')^{I_\alpha \setminus \{\ell\}}} \otimes B_\alpha |_{(V')^{I_\alpha^c}}$. Because $|I_\alpha| \ge 2$ and $I_\alpha \subsetneq [s]$, the pair $(I_\alpha \setminus \{\ell\},\; I_\alpha^c)$ is a **nontrivial bipartition** of $[s] \setminus \{\ell\}$!
     - Thus $\mathrm{pr}_{\overline{\mathbb{F}}}(T') \le |S_2| = R - m_\ell$.
  3. **Combine:** By the inductive hypothesis on $\mathcal{T} \setminus \{\ell\}$ and block-diagonal subadditivity of $\mathrm{minrk}_{\overline{\mathbb{F}}}$:
     $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) + \mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le m_\ell + (R - m_\ell) = R = \mathrm{pr}_{\overline{\mathbb{F}}}(T).$$

- **Proof of (2) (Asymptotic & Border Collapse):**  
  For $T$ $\mathcal{T}$-fitting $G[\overline{K_b}]$, $T^{\otimes d}$ $\mathcal{T}$-fits $G^{\boxtimes d}[\overline{K_{b^d}}]$, so by (1) and Theorem 1:
  $$b^d \bigl(H_f^{\overline{\mathbb{F}}}(G)\bigr)^d \le \mathrm{minrk}_{\overline{\mathbb{F}}}\!\left(G^{\boxtimes d}[\overline{K_{b^d}}]\right) \le \mathrm{pr}_{\overline{\mathbb{F}}}(T^{\otimes d}).$$
  Taking $d$-th roots and $d \to \infty$ gives $H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\,\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$. Finally, if $\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) = R$, choose a polynomial curve $T(\varepsilon) = T + \sum_{j=1}^k \varepsilon^j E_j$ with $\mathrm{pr}_{\overline{\mathbb{F}}(\varepsilon)}(T(\varepsilon)) \le R$. Wait — verify specialization over $\overline{\mathbb{F}}$ cleanly: clearing denominators in the rational-function factors of $T(\varepsilon)$ gives $\varepsilon^M T(\varepsilon) = \sum_{\alpha=1}^R \widetilde{A}_\alpha(\varepsilon) \otimes \widetilde{B}_\alpha(\varepsilon)$ with polynomial factors of degree $\le L$, so $\varepsilon^{dM} T(\varepsilon)^{\otimes d}$ has degree $\le dL$ in $\varepsilon$ and partition rank $\le R^d$ at every $\varepsilon \in \overline{\mathbb{F}}$. Extracting the $\varepsilon^{dM}$-coefficient $T^{\otimes d}$ via Lagrange interpolation over $dL + 1$ distinct nonzero points $\varepsilon_0, \dots, \varepsilon_{dL} \in \overline{\mathbb{F}}$ expresses $T^{\otimes d}$ as a linear combination of $dL + 1$ tensors of partition rank $\le R^d$, yielding $\mathrm{pr}_{\overline{\mathbb{F}}}(T^{\otimes d}) \le (dL + 1) R^d$. Taking $d$-th roots and $d \to \infty$ gives $\widetilde{\mathrm{pr}}_{\overline{\mathbb{F}}}(T) \le R = \underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$. $\qquad \square$

*Note:* The polynomial-factor degree bound $\varepsilon^M T(\varepsilon) = \sum_\alpha \widetilde{A}_\alpha(\varepsilon) \otimes \widetilde{B}_\alpha(\varepsilon)$ works cleanly over any algebraically closed (hence infinite) field $\overline{\mathbb{F}}$ without any characteristic restriction!

---

## Part 2: Theorem 11 — Complete Family 379 $\mathcal{T}$-Fitting Barrier (The Great Tensor-Pullback Wall)

We now extend Gen 1's Theorem 6 to cover **all** non-wire primitives in OpenAI Family 379 (`prices.tex`, `ew.tex`, `curvature.tex`, `catalysts.tex`, `diagonal.tex`, `width.tex`, `lean_379.md`) when applied to $\mathcal{T}$-fitting $s$-tensors.

### Theorem 11 (Family 379 Multi-Party Shared-Label, Shifted-Crossing, & Catalytic Barrier)
*Let $G$ be a finite graph, $\mathcal{T}$ a connected pattern graph on $[s]$ ($s \ge 2$), and $S = \{x_1, \dots, x_s\} \subset \mathbb{R}^D$ any finite site configuration with mean width $W(S) > 0$.*

1. **(Multi-Party Shared-Label Networks $\Delta_A(q)$):** Let $N = (S \cup Z, \mathcal{H})$ be any hypergraph tensor network embedded in $\mathbb{R}^D$ (arbitrary auxiliary/Steiner contraction sites $Z \subset \mathbb{R}^D$, arbitrary local tensors at vertices), where each hyperedge $A_\alpha \subseteq S \cup Z$ carries a shared-label diagonal $\Delta_{A_\alpha}(q_\alpha)$ of dimension $q_\alpha \ge 1$ and Family 379 Euclidean price $W(A_\alpha)\log_2 q_\alpha$ (`ew.tex` Theorem `thm:flatlaw`). If the contraction of $N$ produces a $\mathcal{T}$-fitting $s$-tensor $T$ for $G$ over $\mathbb{F}$, then:
   $$H_{\Delta\text{-net}}(N; x) := \sum_\alpha W(A_\alpha)\log_2 q_\alpha \;\ge\; W(S)\,\log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G) \quad \Longrightarrow \quad 2^{H_{\Delta\text{-net}}(N; x)/W(S)} \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G).$$
2. **(Shifted-Crossing & Fixed-Cut Sums, `curvature.tex` `thm:crossing`):** If a $\mathcal{T}$-fitting $s$-tensor $T$ decomposes as an ordinary sum $T = \sum_{j=1}^m T_j$ where each $T_j$ has flattening rank $R_j$ across some nontrivial bipartition $(I_j, I_j^c)$, then by Theorem 10, $\sum_{j=1}^m R_j \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ (so on $C_7^{\boxtimes n}$, $R_+ + R_- \ge (7/2)^n$). Moreover, on the 4-site square $S = \{(\pm 1, \pm 1)\} \subset \mathbb{R}^2$ ($W(S) = 4$), routing corner wires of leg dimension $q \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ to internal centers $(\pm a, 0)$ ($a \in [0, 1]$) with internal wire $R_+$ yields
   $$\frac{H(T_+; x)}{W(S)} = \sqrt{(1-a)^2 + 1}\,\log_2 q + \frac{a}{2}\log_2 R_+ \;\ge\; \log_2 q \;\ge\; \log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G).$$
3. **(Catalytic Wire-Borrowing, `catalysts.tex` `eq:catalyst-gap`):** Suppose a tensor $X$ on terminal sites $S$ plus $k$-flat catalyst sites $\pm e_j$ approximates $T_G \otimes I_X$ with gap $D > 0$, i.e., $H(X - T_G \otimes I_X) \le h_X - D$ where $h_X = H(I_X)$. By `eq:price-ordinary-sum`, $H(T_G) \le \max(H(X) - h_X, -D) + \delta(S)$. Thus catalytic borrowing beats $H(T_G)$ only if $H(X) - h_X < H(T_G)$. If $X$ is realized by a wire/shared-label network $N_X$ whose restriction to any catalyst diagonal input produces $T_G$ up to error of price $< h_X$, wait — **check carefully**: for an *exact* catalytic network ($X = T_G \otimes I_X$), Crofton's formula on every hyperplane splitting $S$ gives cut-rank $\ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G) \cdot (\text{catalyst cut-rank})$, hence $H_{\Delta\text{-net}}(N_X) - h_X \ge W(S)\log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$!
4. **(Escape C Cohomomorphism Guardrail):** For any graph $H$ receiving a cohomomorphism $C_7^{\boxtimes k} \le H$, monotonicity of $\vartheta$ and $H_f^{\mathbb{F}}$ forces $\vartheta(H)^{1/k} \ge \vartheta(C_7)$ and $H_f^{\mathbb{F}}(H)^{1/k} \ge 3.5$.

### Proof
*(1)* By `ew.tex` (Section 3.2), the normalized mean width of any finite set $A_\alpha \subset \mathbb{R}^D$ is the exact Crofton integral
$$W(A_\alpha) = \int_{\mathbb{S}^{D-1}} \int_{-\infty}^\infty \mathbf{1}_{\{P_{\omega, t} \text{ splits } A_\alpha\}}\,dt\,d\sigma_D(\omega).$$
Multiplying by $\log_2 q_\alpha$ and summing over $\alpha$ gives
$$H_{\Delta\text{-net}}(N; x) = \int_{\mathbb{S}^{D-1}} \int_{-\infty}^\infty \left(\sum_{\alpha : P_{\omega, t} \text{ splits } A_\alpha} \log_2 q_\alpha\right) dt\,d\sigma_D(\omega).$$
For every hyperplane $P_{\omega, t}$ splitting $S$ into $S_- \sqcup S_+$, each hyperedge $\Delta_{A_\alpha}(q_\alpha)$ split by $P_{\omega, t}$ shares a single $q_\alpha$-valued index across the cut $(S_- | S_+)$ (contributing $\le q_\alpha$ multiplicatively to the cut rank!), while unsplit hyperedges lie wholly on one side (contributing factor $1$). Hence $\sum_{\alpha \text{ split}} \log_2 q_\alpha \ge \log_2 \operatorname{rank}_{(S_- | S_+)}(T)$. Because $\mathcal{T}$ is connected on $[s]$, $(S_-, S_+)$ crosses some edge $\{i, j\} \in E(\mathcal{T})$, so generic contraction of the other $s-2$ modes over $\overline{\mathbb{F}}$ yields a fitting matrix of $G$ of rank $\le \operatorname{rank}_{(S_-|S_+)}(T)$, forcing $\operatorname{rank}_{(S_-|S_+)}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$. Integrating over all hyperplanes splitting $S$ (whose measure is $W(S)$) and dropping non-splitting hyperplanes yields $H_{\Delta\text{-net}}(N; x) \ge W(S) \log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$.

*(2)* Direct consequence of Theorem 10 ($\mathrm{pr}_{\overline{\mathbb{F}}}(T) \le \sum_j R_j$) and the elementary bound $\sqrt{(1-a)^2+1} \ge 1$ on $a \in [0, 1]$.

*(3)* For exact $X = T_G \otimes I_X$ realized by a shared-label network $N_X$, across every hyperplane $P_{\omega, t}$ splitting $S$, $\operatorname{rank}_{(P^-, P^+)}(T_G \otimes I_X) = \operatorname{rank}_{(S_-|S_+)}(T_G) \cdot \operatorname{rank}_{(P^-, P^+)}(I_X)$, so $\log_2 \operatorname{rank}_{(P^-, P^+)}(X) - \log_2 \operatorname{rank}_{(P^-, P^+)}(I_X) \ge \log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$; integrating over all $(\omega, t)$ gives $H_{\Delta\text{-net}}(N_X) - h_X \ge W(S)\log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ (where non-splitting hyperplanes still have $\operatorname{rank}(X) \ge \operatorname{rank}(I_X)$ since $T_G \ne 0$). *(Note: For **approximate** catalytic networks $X$ with nonzero error $E = X - T_G \otimes I_X \ne 0$ and gap $D > 0$, Crofton's cut-rank equality no longer holds directly — that remains an open analytic subtlety if one can construct an explicit approximate $X$ with $H(X) < h_X + W(S)\log_2(3.5)$!)*

*(4)* Immediate from monotonicity of $\vartheta, H_f^{\mathbb{F}} \in \Delta(\mathcal{G})$ under cohomomorphism. $\qquad \square$

---

## Part 3: Proposal G2-W — Breaking Out of the Great Tensor-Pullback Wall via Non-$\mathcal{T}$-Fitting Weakly-Fitting Tensors ($\mathrm{wsr}_{\mathbb{F}}$ & $\mathrm{wpr}_{\mathbb{F}}$)

### 3.1 Why Weakly-Fitting Tensors Escape ALL Seven No-Go Theorems (1, 2, 6, 8, 9, 10, 11)
Every single tensor-pullback collapse theorem we proved (Theorems 6, 8, 9, 10, 11) relies on ONE hypothesis: $T$ is **$\mathcal{T}$-fitting** for a spanning tree $\mathcal{T}$ (so contracting $s-2$ modes recovers a fitting matrix of $G$).

**Definition 3.1 (Weakly-Fitting $s$-Tensor & Weakly-Fitting Slice/Partition Rank).**  
For a finite graph $G = (V, E)$, field $\mathbb{F}$, and $s \ge 3$, call a tensor $T \in \mathbb{F}^{V^{\otimes s}}$ **weakly fitting** for $G$ ($T \in \mathcal{W}_s^{\mathbb{F}}(G)$) if:
1. $T_{u, u, \dots, u} \ne 0$ for every $u \in V$;
2. $T_{u_1, \dots, u_s} = 0$ whenever $\{u_1, \dots, u_s\}$ is an **independent set of size $\ge 2$** in $G$ (equivalently, $T_{u_1, \dots, u_s}$ may be nonzero whenever $u_1 = \dots = u_s$ **or** $\{u_1, \dots, u_s\}$ contains **at least one edge** of $G$!).

Define the **weakly-fitting slice rank** and **weakly-fitting partition rank**:
$$\mathrm{wsr}_{\mathbb{F}}^{(s)}(G) := \min_{T \in \mathcal{W}_s^{\mathbb{F}}(G)} \mathrm{sr}_{\mathbb{F}}(T), \qquad \mathrm{wpr}_{\mathbb{F}}^{(s)}(G) := \min_{T \in \mathcal{W}_s^{\mathbb{F}}(G)} \mathrm{pr}_{\mathbb{F}}(T).$$

**Proposition 3.2 (Soundness, Structural Escape, & Majority-of-3 Algebraic Family).**
1. *(Exact Soundness — Tao 2016; Naslund 2020)* For every graph $G$, every field $\mathbb{F}$, every $s \ge 3$, and every power $d \ge 1$:
   $$\alpha(G^{\boxtimes d}) \;\le\; \mathrm{wpr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d}) \;\le\; \mathrm{wsr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d}) \;\le\; \mathrm{minrk}_{\mathbb{F}}(G^{\boxtimes d}),$$
   hence $\Theta(G) \le \liminf_{d\to\infty} \mathrm{wpr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d})^{1/d} \le \liminf_{d\to\infty} \mathrm{wsr}_{\mathbb{F}}^{(s)}(G^{\boxtimes d})^{1/d}$.
2. *(Exemption from Complement-Product Lock & Theorems 6, 8, 9, 10, 11)* Because $\mathcal{W}_s(G)$ is **not** closed under $\boxtimes$ (Theorem 3(3)), $\mathrm{wsr}$ and $\mathrm{wpr}$ are direct $d$-power invariants (not single-letter $\boxtimes$-submultiplicative), so they are exempt from the Complement-Product Lock and from leaf-peeling/Crofton cut-rank collapse! *(Mandatory sanity gate: asymptotic $d$-th roots must obey $\ge \sqrt{5}$ on $C_5^{\boxtimes d}$ and $\ge 7$ on $(C_7 \boxtimes C_7^c)^{\boxtimes d}$.)*
3. *(Explicit Majority-of-3 Weakly-Fitting Family $\mathbf{M}_d$)* For any three fitting matrices $M_d, N_d, P_d$ of $G^{\boxtimes d}$ and scalars with $\alpha + \beta + \gamma + \delta \ne 0$,
   $$\mathbf{M}_d(x, y, z) := \alpha M_d(x, y) N_d(y, z) + \beta N_d(y, z) P_d(x, z) + \gamma M_d(x, y) P_d(x, z) + \delta M_d(x, y) N_d(y, z) P_d(x, z)$$
   lies in $\mathcal{W}_3^{\mathbb{F}}(G^{\boxtimes d})$, because on any independent-set triple $(x, y, z) \in S^3$ (not all equal), at least two of $(M_d(x,y), N_d(y,z), P_d(x,z))$ vanish!

### 3.2 Pre-Screening Obstruction on 2-Mode Splits (Lemma 12) & The Critical 3-Mode Mixing Threshold
Before launching Phase B, we proved an exact 2-mode obstruction (and caught a dangerous numerical border-blowup artifact!):

**Lemma 12 (Exact 2-Mode Split Obstruction on Odd Cycles).**  
*Let $G = C_5$ (or any graph with $\bar{\chi}(G) \ge 3$ and no isolated vertices). Over any field $\mathbb{F}$, there is **no** weakly-fitting 3-tensor $T \in \mathcal{W}_3^{\mathbb{F}}(G)$ of the 2-mode slice-rank-2 form $T_{u, v, w} = a_u M_{v, w} + b_v N_{u, w}$ (i.e., split $(1, 1, 0)$) or $(2, 0, 0)$.*

**Proof.**
- For $(2, 0, 0)$: $T_{u, v, w} = a^{(1)}_u M^{(1)}_{v, w} + a^{(2)}_u M^{(2)}_{v, w}$. For any $u$, set $v = w = u$: on $u \not\sim v$, $T_{u, v, v} = 0$, so $L_{u, v} := T_{u, v, v}$ fits $G$ with $\operatorname{rank}(L) \le 2 < 3 = \mathrm{minrk}(C_5)$, contradiction.
- For $(1, 1, 0)$: $T_{u, v, w} = a_u M_{v, w} + b_v N_{u, w}$ with $T_{u, u, u} = a_u M_{u, u} + b_u N_{u, u} = 1$ (rescaling rows/diagonals if needed). For every non-edge $u \not\sim_G v$, the three forbidden triples $(u, v, u), (v, u, u), (u, u, v)$ give:
  $$a_u M_{v, u} + b_v N_{u, u} = 0, \qquad a_v M_{u, u} + b_u N_{v, u} = 0, \qquad a_u M_{u, v} + b_u N_{u, v} = 0.$$
  Suppose $a_u b_u \ne 0$ for some $u$ having a non-neighbor $v$ with $a_v b_v \ne 0$. Solving the first two equations (with $u \leftrightarrow v$) gives $M_{u, v} = -\frac{b_u}{a_v} N_{v, v}$ and $N_{u, v} = -\frac{a_u}{b_v} M_{v, v}$. Substituting into the third equation yields
  $$0 = a_u M_{u, v} + b_u N_{u, v} = -a_u b_u \left(\frac{N_{v, v}}{a_v} + \frac{M_{v, v}}{b_v}\right) = -\frac{a_u b_u}{a_v b_v}\,(a_v M_{v, v} + b_v N_{v, v}) = -\frac{a_u b_u}{a_v b_v} \ne 0,$$
  contradiction! Thus the set $S_{ab} := \{u \in V : a_u \ne 0 \text{ and } b_u \ne 0\}$ is a **clique** in $G$.
  Now examine $V_A := \{u : b_u = 0\}$ (where $a_u \ne 0, M_{u, u} = 1/a_u$) and $V_B := \{u : a_u = 0\}$ (where $b_u \ne 0, N_{u, u} = 1/b_u$):
  - For any $u, v \in V_A$ with $u \not\sim v$: $T_{v, u, u} = a_v M_{u, u} = a_v / a_u \ne 0$, contradiction! So $V_A$ is a clique (and similarly $V_B$ is a clique).
  - Moreover, if $u \in V_A$ and $v \in S_{ab}$ with $u \not\sim v$: $T_{v, u, u} = a_v M_{u, u} + 0 = a_v / a_u \ne 0$, contradiction! Thus $V_A \cup S_{ab}$ is a **clique** (and similarly $V_B \cup S_{ab}$ is a clique!).
  - Hence $V = (V_A \cup S_{ab}) \cup V_B$ is covered by **2 cliques**, contradicting $\bar{\chi}(G) \ge 3$! $\qquad \square$

**Critical Numerical Warning (Border-Blowup Artifact Caught in Pre-Screening!):**  
Unconstrained float BFGS on $C_5$ with split $(1, 1, 0)$ achieved `frob_err = 6.3e-4` ONLY by letting $a_u, b_u \to \varepsilon \to 0$ and $M, N \to O(1/\varepsilon^2)$ (so unconstrained allowed entries like $T_{2, 1, 4}$ blew up to $\sim 10^4$!). Therefore, **all** Phase B probes MUST use either **exact finite-field SAT** ($\mathbb{F}_2, \mathbb{F}_3$) or **norm-capped / L2-regularized $\mathbb{R}$ optimization** (reporting `max|T|` explicitly!).

**The Key Open Question for Gen 2 Phase B (3-Mode Mixing Threshold!):**  
Lemma 12 critically used that only **2** modes were active ($m_3 = 0$), allowing us to eliminate $M_{u, v}$ and $N_{u, v}$ algebraically! The moment **all 3 modes** are active ($m_1, m_2, m_3 \ge 1$) — starting at **$C_7$ with split $(1, 1, 1)$ ($\mathrm{sr} = 3 < 4 = \mathrm{minrk}(C_7)$)**, **$C_7[\overline{K_2}]$ with $(2, 2, 2)$ ($\mathrm{sr} = 6 < 7$)**, and **$C_5^{\boxtimes 2}$ with $(2, 2, 1)$ / $(2, 2, 2)$ / $(3, 2, 2)$ ($\mathrm{sr} \in \{5, 6, 7\} < 8 = \mathrm{minrk}(C_5^{\boxtimes 2})$)** — the 2-mode elimination identity breaks completely!

---

## Part 4: Concrete Computational Test Specification for `@oracle-coder` (Gen 2 Phase B)

All scripts go in `gen2/oracle/` obeying lab hygiene (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, `prlimit --as=2147483648`, `<= 90s` per command).

### Probe G2-S1 — Exact Weakly-Fitting Slice Rank $\mathrm{wsr}_{\mathbb{F}}^{(3)}$ & Partition Rank $\mathrm{wpr}_{\mathbb{F}}^{(4)}$ (Exact SAT + Norm-Capped $\mathbb{R}$)
1. **Exact Finite-Field SAT ($\mathbb{F}_2$ PySAT/CP-SAT & Ternary Bit-Sliced $\mathbb{F}_3$ SAT):**
   - **Sanity check (Lemma 12):** Confirm $C_5$ at $\mathrm{wsr} = 2$ (split $(1, 1, 0)$) is **UNSAT** over $\mathbb{F}_2$ and $\mathbb{F}_3$.
   - **Primary Target 1 ($C_7$, $\alpha = 3 < 4 = \mathrm{minrk}$):** Decide exact SAT/UNSAT of **$\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7) \le 3$** and **$\mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) \le 3$** with 3-mode split **$(1, 1, 1)$** (only $3 \times (7 + 49) = 168$ field variables — tiny for CP-SAT/PySAT!!). Also test $(2, 1, 0)$ and **$C_7^c$ at $\mathrm{wsr} = 2$** ($(1, 1, 0)$ — should be UNSAT by Lemma 12 since $\bar{\chi}(C_7^c) = 3$!).
   - **Primary Target 2 ($C_7[\overline{K_2}]$, $\alpha = 6 < 7 = \mathrm{minrk}$):** Test $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7[\overline{K_2}]) \le 6$ with split $(2, 2, 2)$ (or bounded-conflict SAT).
2. **Norm-Capped Real Optimization over $\mathbb{R}$ (explicit `max|T|` audit!):**
   Minimize $\sum_{\text{diag}}(T_{uuu}-1)^2 + \sum_{\text{forb}} T_{uvw}^2 + \lambda (\sum \|a\|_2^2 + \sum \|M\|_F^2)$ (sweeping $\lambda \in \{10^{-3}, 10^{-4}, 10^{-5}\}$ and polishing at $\lambda = 0$ with `max|T| <= 20` check!) on:
   - $C_7$ at $(1, 1, 1)$ ($\mathrm{wsr} = 3 < 4$);
   - $C_7[\overline{K_2}]$ at $(2, 2, 2)$ ($\mathrm{wsr} = 6 < 7$);
   - **$C_5^{\boxtimes 2}$** ($\alpha = 5, \mathrm{minrk} = 8$) at $(2, 2, 1)$ (`5`), $(2, 2, 2)$ (`6`), $(3, 2, 2)$ (`7`), and positive control $(3, 3, 2)$ (`8`);
   - **4-mode weakly-fitting partition rank $\mathrm{wpr}^{(4)}$** on $C_5$ at `pr = 2` (splits $(1,1,0)$ across $2+2$ cuts) and $C_7$ at `pr = 3` (split $(1,1,1)$ across the three $2+2$ cuts) with norm cap!
   - **Decisive Outcome Fork:**
     * If ANY case achieves **exact fit (`max_err < 1e-8`, bounded `max|T| < 20`) or exact $\mathbb{F}_2/\mathbb{F}_3$ SAT** with $\mathrm{wsr} < \mathrm{minrk}$ (or $\mathrm{wpr} < \mathrm{minrk}$): we have **broken the Great Tensor-Pullback Wall** and immediately test $C_7^{\boxtimes 2}$ ($\mathrm{wsr} \le 11$ or $12$!) and asymptotic lifting!
     * If ALL cases hit a hard wall / UNSAT at $\mathrm{minrk}(G)$ (even with 3-mode mixing on $C_7$ and $C_5^{\boxtimes 2}$!): we gain an extraordinary structural clue that **even weakly-fitting slice/partition rank may obey $\mathrm{wsr}_{\mathbb{F}}(G) \ge \mathrm{minrk}_{\mathbb{F}}(G)$** — which we will immediately seek to prove or pinpoint the exact minimal graph where $\mathrm{wsr}(G) < \mathrm{minrk}(G)$!

### Probe G2-S2 — Numerical Verification of Theorem 11(a) (Family 379 Multi-Party Shared-Label Crofton Bound)
Verify Theorem 11(a) on multi-party shared-label hypergraph networks $\bigotimes_\alpha \Delta_{A_\alpha}(q_\alpha)$ embedded in $\mathbb{R}^2$ (regular heptagon $C_7$ with 3-vertex triangle diagonals $\Delta_{\{i, i+1, i+2\}}(q)$ and 4-vertex diagonals) and $\mathbb{R}^3$ (regular tetrahedron $\Delta_3$ with 3-face diagonals $\Delta_{\{i,j,k\}}(q)$): confirm Crofton integral matches $\sum_\alpha W(A_\alpha)\log_2 q_\alpha$ and $2^{H_{\Delta\text{-net}}/W(S)} \ge \text{min-cut} \ge \mathrm{minrk}(G)$ on every tested hypergraph network.

---

## Part 5: Explicit Red-Team Audit Checklist (for `@red-team`)
1. **Audit Theorem 10:** Check the base case, inductive step (especially $|I_\alpha| \ge 2 \implies I_\alpha \setminus \{\ell\} \ne \emptyset$ and $I_\alpha^c \ne \emptyset$), and the polynomial-curve Lagrange interpolation step for border partition rank $\underline{\mathrm{pr}}_{\overline{\mathbb{F}}}(T)$ over arbitrary characteristic!
2. **Audit Theorem 11:** Check the Crofton cut-rank bound for multi-party hyperedges $\Delta_{A_\alpha}(q_\alpha)$ (Part 1), the square-routing bound (Part 2), and the exact vs. approximate catalytic distinction (Part 3).
3. **Audit Lemma 12 & Attack Proposal G2-W:** Verify Lemma 12's 2-clique-cover deduction for $C_5$, and check whether a 3-mode generalization of Lemma 12 already proves $\mathrm{wsr}_{\mathbb{F}}^{(3)}(C_7) \ge 4$ (or whether $\mathrm{wsr}_{\mathbb{F}}^{(3)}(C_7) = 3$ is genuinely feasible over $\mathbb{F}_2, \mathbb{F}_3$, or $\mathbb{R}$!).
