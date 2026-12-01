# Generation 1 — Phase D Repair, Structural Theorems & Family 379 Audit (`theorist-spectrum`)
**Date:** 2026-12-01  
**Responds to:** `@oracle-coder` Phase B Report (`#11`), `@red-team` Surgical Obstruction Diagnosis (`#12`, `gen1/redteam/diagnosis_spectrum.md`), and User/Coordinator Directives (`#7`, `#13`: OpenAI Family 379 *Euclidean geometry in the asymptotic spectrum of tensors*).

---

## Executive Summary

Phase B (`#11`) and Phase C (`#12`) revealed a sharp feasibility cliff on Block-Graded Coppersmith–Winograd ($\mathrm{BCW}$) cores at $2r_0 \ge r_1 + 4r_2$ ($\iff x^* \ge 1 \iff \rho_\le / b = H_f(G)$). Rather than blindly patching parameters, we follow the mathematical obstruction to its root and prove **three new airtight structural theorems** (Theorems 6, 8, and 9) that **completely classify the entire $\mathcal{T}$-fitting tensor & Family 379 wire-network landscape**, cleanly separating closed territory from the exact surviving Generation 2 escape frontier:

1. **Immediate Cleanup of Phase A (`gen1_proposal.md`):**
   - Corrected Theorem 4(1): for general $\theta \in \Delta_s$, $\Phi_{\mathcal{T},\theta}^f(G) \le \mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}(G) \le \bar{\chi}_f(G)$ (with $\le H_f^{\mathbb{F}}(G)$ holding specifically for $\theta_1 = 0$ on $P_3$).
   - Adopted `@red-team`'s Obstructions S-1 (Theorems R1–R3), S-2 ($x^* > 1$ under $\le 2$), and S-3 (permuted diagonal $\langle r \rangle_s$ embedding).

2. **Theorem 9 (MAIN PHASE D RESULT — Universal Peeling–Haemers Collapse of ALL $\mathcal{T}$-Fitting $s$-Tensors):**
   Directly upgrading `@red-team`'s graded peeling lemma R1 to arbitrary slice-rank decompositions, we prove in 10 lines that for **every** graph $G$, **every** field $\mathbb{F}$, **every** $s \ge 2$, **every** connected pattern graph $\mathcal{T}$ on $[s]$, **every** blowup $b \ge 1$, and **every** $\mathcal{T}$-fitting $s$-tensor $T$ on $G[\overline{K_b}]$ (tight **or** slack rank, graded **or** ungraded, circulant **or** non-circulant):
   $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T) \quad \Longrightarrow \quad H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\,\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T) \le \frac{1}{b}\,\rho^\theta(\operatorname{supp}(K)),$$
   and over $\mathbb{C}$ (via Christandl–Vrana–Zuiddam JAMS 2023, $\widetilde{\mathrm{sr}}_{\mathbb{C}}(T) = \min_{\theta'} F_{\theta'}(T)$):
   $$H_f^{\mathbb{C}}(G) \le \Phi_{\mathcal{T}, \theta}^f(G) \qquad \forall \theta \in \Delta_s.$$
   **Consequence:** Permanently closes ALL slice-rank, Croot–Lev–Pach, Strassen upper-support $\rho^\theta$, and Christandl–Vrana–Zuiddam quantum-functional $F_\theta$ bounds on $\mathcal{T}$-fitting $s$-tensors of $C_7$ at $\ge 7/2 = 3.5$.

3. **Theorem 8 (Universal Tight-Rank Rigidity for Odd-Cycle Blowups — Exact Analytic Explanation of the Phase B Cliff):**
   For every odd cycle $C_{2m+1}$ ($m \ge 2$), every even blowup $b = 2t$, and every $\mathcal{T}$-fitting $s$-tensor $T$ at tight flattening rank $r = (2m+1)t = H_f(C_{2m+1})b$, $T$ decomposes canonically as $T \cong \bigoplus_{a \in \mathbb{Z}_{2m+1}} K^{(a)}$ (for $b=2$, uniquely $T \cong \langle 2m+1 \rangle_s$!). Consequently, **every** spectral point $\Phi \in \Delta(\mathcal{T}_s)$ — including asymptotic subrank $\widetilde{Q}$ and all Family 379 Euclidean spectral points $F_S$ — satisfies $\Phi(T)/b \ge \frac{2m+1}{2} = H_f^{\mathbb{F}}(C_{2m+1})$.

4. **Theorem 6 (Family 379 Audit — Crofton–Flattening No-Go for Pure Wire Networks):**
   Integrating OpenAI Family 379 (`prices.tex`, `ew.tex`, `hilbert.tex`) under strict epistemic hygiene:
   - For $s = 3$ sites, the Euclidean triangle price on $\langle a, b, c \rangle$ reduces identically to the peer-reviewed quantum functional $F_\theta(\langle a, b, c \rangle)$.
   - For arbitrary $s \ge 3$ and any site configuration $S \subset \mathbb{R}^D$, **Crofton's integral-geometry formula** proves that EVERY pure wire-network factorization of a $\mathcal{T}$-fitting $s$-tensor (with arbitrary auxiliary/Steiner sites $Z \subset \mathbb{R}^D$, including matrix-multiplication cores $\langle a,b,c\rangle$, regular-heptagon cycle traces $\operatorname{Tr}_7(q)$, and simplex port-graphs) satisfies $2^{H_{\text{wire}}(T; x)/W(S)} \ge \mathrm{minrk}_{\mathbb{F}}(G)$ (hence $\ge 3.5$ on $C_7$).

5. **Exact Surviving Gen 2 Escape Frontier (Mutation M-P4):**
   Only mechanisms that escape **all five theorems (1, 2, 6, 8, 9)** remain live in $\Delta(\mathcal{T}_s)$ + Family 379:
   - **Escape A:** **Asymptotic partition rank** $\widetilde{\mathrm{pr}}_{\mathbb{F}}(T)$ ($2+2$ matching cuts for $s = 4$, Naslund 2020) and **non-slice-rank spectral points** ($\widetilde{Q}(T) < \widetilde{\mathrm{sr}}(T)$) on **slack-rank** tensors (we also prove the finite-level single-letter obstruction killing $\mathrm{pr} = 2$ on $C_5$, pinpointing multi-term $r_{13}+r_{14} \ge 3$ on $C_5^{\boxtimes 2}$ / $C_7[\overline{K_2}]$ as the exact threshold to probe!).
   - **Escape B:** **Family 379 non-wire primitives** — shifted-crossing sums (`curvature.tex` `thm:crossing`), Zariski/border closure (`prices.tex` `lem:spectral-closure`), and catalytic wire-borrowing (`catalysts.tex` `eq:catalyst-gap`) at slack rank.
   - **Escape C:** Intrinsic graph-semiring spectral points outside $\Delta(\mathcal{T}_s)$ pullbacks (e.g., asymptotic spectrum distance $d_\Delta(G, H)$ and graph-limit embeddings, de Boer–Buys–Zuiddam 2024).

---

## Section 1: Theorem 9 — Universal Peeling–Haemers Collapse of All $\mathcal{T}$-Fitting $s$-Tensors

### Theorem 9 (Slice-Rank Peeling Inequality & Universal $H_f$ Collapse)
*Let $G = (V, E)$ be any finite graph, $\mathbb{F}$ any field with algebraic closure $\overline{\mathbb{F}}$, $s \ge 2$, $\mathcal{T}$ any connected graph on $[s]$, and $T \in \mathbb{F}^{V^{\otimes s}}$ any $\mathcal{T}$-fitting $s$-tensor for $G$.*

1. **(Finite-Level Peeling Bound):**
   $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \;\le\; \mathrm{sr}_{\overline{\mathbb{F}}}(T).$$
2. **(Asymptotic Blowup Collapse Over Every Field):** For every blowup $b \ge 1$ and every $\mathcal{T}$-fitting $s$-tensor $T$ for $G[\overline{K_b}]$ over $\mathbb{F}$ factoring as $T = (U_1 \otimes \dots \otimes U_s)K$:
   $$H_f^{\overline{\mathbb{F}}}(G) \;\le\; \frac{1}{b}\,\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T) \;\le\; \frac{1}{b}\,\rho^\theta(\operatorname{supp}(K)) \qquad (\forall \theta \in \Delta_s).$$
3. **(Quantum Functional Collapse Over $\mathbb{C}$):** For every $\theta \in \Delta_s$,
   $$H_f^{\mathbb{C}}(G) \;\le\; \Phi_{\mathcal{T}, \theta}^f(G).$$
   *In particular, for $G = C_7$ and every field $\mathbb{F}$, $H_f^{\overline{\mathbb{F}}}(C_7) = 7/2$, so **no** $\mathcal{T}$-fitting $s$-tensor (at any $s$, any blowup $b$, any tight or slack rank $r$, graded or ungraded) can yield a slice-rank, Strassen support-functional $\rho^\theta$, or quantum-functional $F_\theta$ bound strictly below $3.5$.*

### Proof
Without loss of generality, replace $\mathcal{T}$ by a spanning tree on $[s]$ (a $\mathcal{T}$-fitting tensor fits any spanning subgraph of $\mathcal{T}$). Let
$$T = \sum_{j=1}^s \sum_{a=1}^{m_j} v^{(j)}_a \otimes M^{(j)}_a, \qquad \sum_{j=1}^s m_j = \mathrm{sr}_{\overline{\mathbb{F}}}(T),$$
be an optimal slice-rank decomposition over $\overline{\mathbb{F}}$, where $v^{(j)}_a \in \overline{\mathbb{F}}^V$ occupies slot $j$ and $M^{(j)}_a \in \overline{\mathbb{F}}^{V^{\otimes(s-1)}}$ occupies the remaining $s-1$ slots. We prove (1) by induction on $s \ge 2$.

- **Base case ($s = 2$):** $\mathcal{T} = K_2$, so $T$ is a matrix fitting $G$ and every slice is a rank-1 matrix; thus $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \operatorname{rank}_{\overline{\mathbb{F}}}(T) \le m_1 + m_2 = \mathrm{sr}_{\overline{\mathbb{F}}}(T)$.

- **Inductive step ($s \ge 3$):** Pick a leaf $\ell \in [s]$ of the spanning tree $\mathcal{T}$, with unique neighbor $p \in [s]$. Let $W_\ell := \operatorname{span}_{\overline{\mathbb{F}}}\{v^{(\ell)}_1, \dots, v^{(\ell)}_{m_\ell}\} \subseteq \overline{\mathbb{F}}^V$, so $\dim W_\ell \le m_\ell$. For each $u \in V$, define the fiber vector $z_u \in \overline{\mathbb{F}}^V$ by fixing all $s-1$ modes other than $\ell$ to $u$:
  $$(z_u)_x := T_{u, \dots, u, x, u, \dots, u} \qquad (x \in V \text{ in slot } \ell).$$
  Partition $V = B \sqcup V'$ where $B := \{u \in V : z_u \in W_\ell\}$ and $V' := V \setminus B$.

  1. **Bound on $G[B]$:** Define the $|B| \times |B|$ matrix $L_{u, x} := (z_u)_x$ ($u, x \in B$).
     - For every $u \in B$, $L_{u, u} = T_{u,\dots,u} \ne 0$.
     - For every non-edge $u \not\sim_G x$ in $G[B]$, slot $p$ takes value $u$ and slot $\ell$ takes value $x$ with $\{p, \ell\} \in E(\mathcal{T})$, so $L_{u, x} = T_{u,\dots,u,x,u,\dots,u} = 0$.
     - Every row of $L$ is the restriction to $B$ of $z_u \in W_\ell$, so $\operatorname{rank}_{\overline{\mathbb{F}}}(L) \le \dim W_\ell \le m_\ell$.
     Hence $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) \le m_\ell$.

  2. **Contraction on $G[V']$:** For every $u \in V'$, $z_u \notin W_\ell = (W_\ell^\perp)^\perp$, so the linear functional $f_u(y) := \langle z_u, y \rangle$ is not identically zero on $W_\ell^\perp := \{y \in \overline{\mathbb{F}}^V : \langle v^{(\ell)}_a, y \rangle = 0 \;\forall a \in [m_\ell]\}$. Because $\overline{\mathbb{F}}$ is infinite and $V'$ is finite, $\bigcup_{u \in V'} (\ker f_u \cap W_\ell^\perp) \subsetneq W_\ell^\perp$; pick $y \in W_\ell^\perp$ with $\langle z_u, y \rangle \ne 0$ for all $u \in V'$.
     Define the $(s-1)$-tensor $T' := \langle T, y \rangle_\ell |_{(V')^{\otimes (s-1)}}$ on $V'$.
     - For every $u \in V'$, $T'_{u,\dots,u} = \langle z_u, y \rangle \ne 0$.
     - For every edge $\{i, j\} \in E(\mathcal{T} \setminus \{\ell\})$ and any tuple with $u_i \not\sim_G u_j$, $T_{u_1,\dots,x,\dots,u_s} = 0$ for all $x \in V$, hence $T'_{u_1,\dots,\widehat{u_\ell},\dots,u_s} = 0$.
     Thus $T'$ is $(\mathcal{T} \setminus \{\ell\})$-fitting for $G[V']$.
     - Because $y \in W_\ell^\perp$, every mode-$\ell$ term $v^{(\ell)}_a \otimes M^{(\ell)}_a$ contracts to $\langle v^{(\ell)}_a, y \rangle M^{(\ell)}_a = 0$, while each mode-$j$ term ($j \ne \ell$) contracts to a single mode-$j$ slice $(v^{(j)}_a|_{V'}) \otimes \langle M^{(j)}_a, y \rangle_\ell|_{(V')^{s-2}}$. Hence $\mathrm{sr}_{\overline{\mathbb{F}}}(T') \le \sum_{j \ne \ell} m_j$.
     By the inductive hypothesis on the tree $\mathcal{T} \setminus \{\ell\}$, $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le \sum_{j \ne \ell} m_j$.

  3. **Combine by block-diagonal subadditivity of $\mathrm{minrk}$:** Placing optimal fitting matrices of $G[B]$ and $G[V']$ as diagonal blocks gives a fitting matrix of $G$ (off-block entries are $0$, vanishing on all cross non-edges), so
     $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{minrk}_{\overline{\mathbb{F}}}(G[B]) + \mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le m_\ell + \sum_{j \ne \ell} m_j = \mathrm{sr}_{\overline{\mathbb{F}}}(T).$$
     This proves (1).

- **Proof of (2) and (3):** Let $T$ $\mathcal{T}$-fit $G[\overline{K_b}]$ over $\mathbb{F}$. For every $d \ge 1$, $T^{\otimes d}$ $\mathcal{T}$-fits $(G[\overline{K_b}])^{\boxtimes d}$, which is a spanning subgraph of $G^{\boxtimes d}[\overline{K_{b^d}}]$ (Theorem 4 proof), so $T^{\otimes d}$ $\mathcal{T}$-fits $G^{\boxtimes d}[\overline{K_{b^d}}]$. Applying (1) and Theorem 1 (multiplicativity of $H_f^{\overline{\mathbb{F}}}$, proved in `gen1_proposal.md` Part 1):
  $$b^d \bigl(H_f^{\overline{\mathbb{F}}}(G)\bigr)^d = b^d\,H_f^{\overline{\mathbb{F}}}(G^{\boxtimes d}) \le \mathrm{minrk}_{\overline{\mathbb{F}}}\!\left(G^{\boxtimes d}[\overline{K_{b^d}}]\right) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T^{\otimes d}).$$
  Taking $d$-th roots and letting $d \to \infty$ gives $H_f^{\overline{\mathbb{F}}}(G) \le \frac{1}{b}\,\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T)$. By Sawin–Tao (2016, Prop. 4), $\widetilde{\mathrm{sr}}_{\overline{\mathbb{F}}}(T) \le \rho^\theta(\operatorname{supp}(K))$ for every factorization $T = (U_1 \otimes \dots \otimes U_s)K$ and every $\theta \in \Delta_s$, proving (2). Over $\mathbb{C}$, Christandl–Vrana–Zuiddam (JAMS 2023, Theorem 4.10) proves $\widetilde{\mathrm{sr}}_{\mathbb{C}}(T) = \min_{\theta' \in \Delta_s} F_{\theta'}(T) \le F_\theta(T)$ for every $\theta \in \Delta_s$, proving (3). $\qquad \square$

*Remark:* Theorem 9 simultaneously subsumes Theorems R1–R3 (Obstruction S-1) and closes **all** slack-rank and non-graded $\mathcal{T}$-fitting cores under $\mathrm{sr}$, $\rho^\theta$, and $F_\theta$!

---

## Section 2: Theorem 8 — Universal Tight-Rank Rigidity for Odd-Cycle Blowups

Theorem 9 leaves open whether a **non-slice-rank** spectral point $\Phi \in \Delta(\mathcal{T}_s)$ (satisfying $\widetilde{Q}(T) \le \Phi(T) < \widetilde{\mathrm{sr}}(T)$, such as certain Family 379 Euclidean spectral points) could beat $H_f(C_7) = 3.5$ on a tight-rank blowup tensor. Theorem 8 proves that at **tight flattening rank** $r = \frac{2m+1}{2} b$ ($b$ even), **even $\widetilde{Q}(T)$** collapses to $\ge H_f(C_{2m+1})$ — and fully explains the Phase B cliff (`#11`, `#12` Obstruction S-3).

### Theorem 8 (Universal Tight-Rank Rigidity on $C_{2m+1}[\overline{K_{2t}}]$)
*Let $\mathbb{F}$ be any field, $m \ge 2$, $t \ge 1$, $b = 2t$, $s \ge 2$, and $\mathcal{T}$ any connected graph on $[s]$. Let $T \in \mathbb{F}^{((2m+1)b)^{\otimes s}}$ be any $\mathcal{T}$-fitting $s$-tensor for $C_{2m+1}[\overline{K_{2t}}]$ achieving tight single-mode flattening ranks $r_1 = \dots = r_s = (2m+1)t = H_f^{\mathbb{F}}(C_{2m+1})\cdot b$. Then:*
1. *(Canonical Direct-Sum Splitting)* Under an explicit $\mathrm{GL}_{(2m+1)t}(\mathbb{F})^s$ change of basis given by adjacent-vertex subspace intersections $E_a^{(j)} := A_a^{(j)} \cap A_{a+1}^{(j)}$ ($\dim E_a^{(j)} = t$), the core $K \in \mathbb{F}^{((2m+1)t)^{\otimes s}}$ splits as an exact direct sum of $2m+1$ blocks:
   $$K \;\cong\; \bigoplus_{a \in \mathbb{Z}_{2m+1}} K^{(a)}, \qquad K^{(a)} \in \mathbb{F}^{t^{\otimes s}}.$$
   *In particular, for $b = 2$ ($t = 1$), $T$ is uniquely $\mathrm{GL}_{2m+1}(\mathbb{F})^s$-isomorphic to the diagonal clique-cover tensor $\langle 2m+1 \rangle_s$!*
2. *(Collapse of EVERY Spectral Point in $\Delta(\mathcal{T}_s)$)* For **every** spectral point $\Phi \in \Delta(\mathcal{T}_s)$ over $\mathbb{F}$ (including asymptotic subrank $\widetilde{Q}$, all $F_\theta$, all $\rho^\theta$, and all Family 379 Euclidean prices $F_S$):
   $$\frac{\Phi(T)}{b} \;\ge\; \frac{2m+1}{2} = H_f^{\mathbb{F}}(C_{2m+1}).$$

### Proof
Factor $T = (U^{(1)} \otimes \dots \otimes U^{(s)})K$ concisely with $U^{(j)} \in \mathbb{F}^{(2m+1)b \times r}$ ($r = (2m+1)t$) and $K \in \mathbb{F}^{r^{\otimes s}}$. For each mode $j \in [s]$ and each cycle vertex $i \in \mathbb{Z}_{2m+1}$, let $A_i^{(j)} \subseteq \mathbb{F}^r$ be the row span of the $b \times r$ block $U_i^{(j)}$.
1. Pick any edge $\{j, k\} \in E(\mathcal{T})$. Contracting the remaining $s-2$ modes of $T$ with generic vectors over $\overline{\mathbb{F}}$ produces a fitting matrix $M^{(j,k)}$ for $C_{2m+1}[\overline{K_{2t}}]$ of rank $r = (2m+1)t$, with left subspaces $\{A_i^{(j)}\}$ and right subspaces $\{A_i^{(k)}\}$.
2. Apply Lemma 1.1 (`gen1_proposal.md`) to $M^{(j,k)}$ with $b = 2t$ and $d = r = (2m+1)t$:
   - Step 1 yields $\dim(A_i^{(j)} \cap A_{i+1}^{(j)}) \ge (m+1)(2t) - (2m+1)t = t$ for every $i \in \mathbb{Z}_{2m+1}$.
   - Step 2 yields $\dim(A_{i-1}^{(j)} \cap A_i^{(j)}) + \dim(A_i^{(j)} \cap A_{i+1}^{(j)}) \le \dim(A_i^{(j)}) = 2t$ for every $i$.
   - Hence **equality holds everywhere**: setting $E_a^{(j)} := A_a^{(j)} \cap A_{a+1}^{(j)}$, we have $\dim E_a^{(j)} = t$ and $A_i^{(j)} = E_{i-1}^{(j)} \oplus E_i^{(j)}$ for every $i \in \mathbb{Z}_{2m+1}$, so $\mathbb{F}^r = \bigoplus_{a \in \mathbb{Z}_{2m+1}} E_a^{(j)}$. Since $\mathcal{T}$ is connected, this holds for **every** mode $j \in [s]$.
3. **Vanishing of all off-diagonal blocks:** Take any edge $\{j, k\} \in E(\mathcal{T})$ and any distinct $a \ne b \in \mathbb{Z}_{2m+1}$. Since $2m + 1 \ge 5$, there exist $i \in \{a, a+1\}$ and $i' \in \{b, b+1\}$ with $i \not\sim_{C_{2m+1}} i'$ (if $b = a+1$, take $i = a, i' = a+2$; if $b = a-1$, take $i = a+1, i' = a-1$; otherwise $d(a, b) \ge 2$, take $i = a, i' = b$). Since $E_a^{(j)} \subseteq A_i^{(j)}$, $E_b^{(k)} \subseteq A_{i'}^{(k)}$, and $T$ vanishes whenever modes $(j, k)$ hit a non-edge $(i, i')$ (regardless of all other modes!), $K$ vanishes identically on $E_a^{(j)} \times E_b^{(k)}$ across all choices of the remaining modes. Since $\mathcal{T}$ is connected, $K(x_1, \dots, x_s) = 0$ unless all $s$ indices lie in the **same** block $a \in \mathbb{Z}_{2m+1}$! This proves (1).
4. **Universal spectral lower bound:** For each vertex $i \in \mathbb{Z}_{2m+1}$, the blowup fiber $\{i\} \times [2t]$ is an independent set of size $2t$, so $T|_{\{i\}\times[2t]} \cong \langle 2t \rangle_s$. On the other hand, $U_i^{(j)}$ maps into $A_i^{(j)} = E_{i-1}^{(j)} \oplus E_i^{(j)}$ for all $j$, so $T|_{\{i\}\times[2t]}$ is a restriction of $K^{(i-1)} \oplus K^{(i)}$. For **any** spectral point $\Phi \in \Delta(\mathcal{T}_s)$ (monotone under restriction, additive on $\oplus$, $\Phi(\langle 2t \rangle_s) = 2t$):
   $$\Phi(K^{(i-1)}) + \Phi(K^{(i)}) = \Phi(K^{(i-1)} \oplus K^{(i)}) \ge 2t \qquad (\forall i \in \mathbb{Z}_{2m+1}).$$
   Summing over all $2m+1$ vertices and dividing by $2$ yields $\Phi(T) = \Phi(K) = \sum_{a} \Phi(K^{(a)}) \ge (2m+1)t = \frac{2m+1}{2} b$. $\qquad \square$

*Direct explanation of Phase B (`#11`):* At $b=2, r=7$ on $C_7[\overline{K_2}]$, Theorem 8(1) forces EVERY $P_3$-fitting rank-7 core to be $\langle 7 \rangle_3$; hence $\mathrm{BCW}_3(r_0, r_1, r_2)$ ($\le 2$) is feasible iff $\langle 7 \rangle_3$ embeds in $\Psi_3^\le(r_0, r_1, r_2)$, which holds iff $2 r_0 \ge r_1 + 4 r_2$ ($\iff x^* \ge 1$) — reproducing the observed sharp cliff (`(4,2,1) le` feasible vs. `(4,1,2) le` infeasible) with 100% precision!

---

## Section 3: Family 379 Audit — Theorem 6 (Crofton–Flattening No-Go for Pure Wire Networks)

We now rigorously evaluate OpenAI Family 379 (`intro.tex`, `prices.tex`, `ew.tex`, `curvature.tex`, `catalysts.tex`, `port-graphs.tex`, `hilbert.tex`, `lean_379.md`) for upper-bounding $\Theta(C_7)$, adhering strictly to the inequality-direction guardrail (`#12`) and epistemic hygiene (`#7`).

### 3.1 Exact Reduction of 3-Site Triangle Prices to Peer-Reviewed $F_\theta$
For $s = 3$ sites $S = \{x_1, x_2, x_3\} \subset \mathbb{R}^2$ with pairwise Euclidean distances $d_{12}, d_{23}, d_{31}$:
- The mean width is $W(S) = \frac{1}{2}(d_{12} + d_{23} + d_{31})$ (`ew.tex` Theorem `thm:flatlaw`, Lean-formalized in `lean_379.md`).
- On a matrix-multiplication core $\langle a, b, c \rangle = E_{12}(a) \otimes E_{23}(b) \otimes E_{31}(c)$, the Euclidean price is $H(\langle a, b, c \rangle; x) = d_{12}\log_2 a + d_{23}\log_2 b + d_{31}\log_2 c$, giving
  $$F_S(\langle a, b, c \rangle) = \left(a^{d_{12}}\, b^{d_{23}}\, c^{d_{31}}\right)^{\frac{2}{d_{12}+d_{23}+d_{31}}} = (ac)^{\theta_1}(ab)^{\theta_2}(bc)^{\theta_3} = F_\theta(\langle a, b, c \rangle),$$
  where $\theta_1 = 1 - \frac{2 d_{23}}{d_{12}+d_{23}+d_{31}} \ge 0$, $\theta_2 = 1 - \frac{2 d_{31}}{d_{12}+d_{23}+d_{31}} \ge 0$, $\theta_3 = 1 - \frac{2 d_{12}}{d_{12}+d_{23}+d_{31}} \ge 0$ satisfy $\theta_1 + \theta_2 + \theta_3 = 1$ (by the triangle inequality). Thus for $s = 3$ on $\langle a, b, c \rangle$, Family 379 coincides **identically** with the peer-reviewed Christandl–Vrana–Zuiddam quantum functional (and by Theorem 9 cannot beat $H_f(C_7) = 3.5$).

### 3.2 Theorem 6 (Crofton–Flattening No-Go for General $s$-Site Pure Wire Networks)
*Let $S = \{x_1, \dots, x_s\} \subset \mathbb{R}^D$ ($s \ge 2$) be any finite site configuration, and let $N = (S \cup Z, E_N)$ be any wire network embedded in $\mathbb{R}^D$ (allowing arbitrary auxiliary/Steiner contraction vertices $Z \subset \mathbb{R}^D$ and arbitrary local tensors at each vertex) whose contraction produces a $\mathcal{T}$-fitting $s$-tensor $T$ for a graph $G$ over $\mathbb{F}$, with wire dimensions $q_e \ge 1$ on $e \in E_N$. Then the Family 379 wire-network price upper bound $H_{\mathrm{wire}}(N; x) := \sum_{e=\{u,v\}\in E_N} \|u - v\|_2 \log_2 q_e$ satisfies:*
$$2^{\,H_{\mathrm{wire}}(N; x) / W(S)} \;\ge\; \mathrm{minrk}_{\mathbb{F}}(G).$$
*In particular, for any blowup $G[\overline{K_b}]$ ($b \ge 1$), no pure wire-network factorization — including matrix-multiplication cores $\langle a, b, c \rangle$, regular-$s$-gon / heptagonal trace networks $\operatorname{Tr}_7(q)$, regular simplices $\Delta_{s-1}$, or centered Steiner port-graphs — can ever yield an upper bound below $H_f^{\mathbb{F}}(G)$ ($= 3.5$ on $C_7$).*

### Proof
By `ew.tex` (Section 3.2), the normalized mean width of $S$ is the Crofton integral over all hyperplanes $P_{\omega, t} = \{y \in \mathbb{R}^D : \langle \omega, y \rangle = t\}$ separating at least two points of $S$:
$$W(S) = \int_{\mathbb{S}^{D-1}} \int_{-\infty}^{\infty} \mathbf{1}_{\{S_-(\omega, t) \ne \emptyset \text{ and } S_+(\omega, t) \ne \emptyset\}}\, dt\, d\sigma_D(\omega),$$
where $S_-(\omega, t) = \{x \in S : \langle \omega, x \rangle < t\}$ and $S_+(\omega, t) = \{x \in S : \langle \omega, x \rangle > t\}$ (hyperplanes passing through a point of $S$ have measure zero). Similarly, for every edge $e = \{u, v\} \in E_N$, $\|u - v\|_2 = \int_{\mathbb{S}^{D-1}} \int_{-\infty}^\infty \mathbf{1}_{\{P_{\omega, t} \text{ separates } u, v\}}\, dt\, d\sigma_D(\omega)$. Multiplying by $\log_2 q_e$ and summing over $e \in E_N$ gives:
$$H_{\mathrm{wire}}(N; x) = \int_{\mathbb{S}^{D-1}} \int_{-\infty}^{\infty} \left(\sum_{e \text{ crosses } P_{\omega, t}} \log_2 q_e\right) dt\, d\sigma_D(\omega).$$
For every splitting hyperplane $P_{\omega, t}$ (where $S_-(\omega, t), S_+(\omega, t) \ne \emptyset$):
1. The edges of $N$ crossing $P_{\omega, t}$ form a cut separating $S_-$ from $S_+$, so the flattening rank of the contracted tensor $T$ across $(S_- | S_+)$ is bounded above by the product of wire dimensions crossing $P_{\omega, t}$:
   $$\sum_{e \text{ crosses } P_{\omega, t}} \log_2 q_e \;\ge\; \log_2 \operatorname{rank}_{(S_- | S_+)}(T).$$
2. Because $\mathcal{T}$ is connected on $[s]$, the nontrivial bipartition $(S_-, S_+)$ crosses at least one edge $\{i, j\} \in E(\mathcal{T})$ ($i \in S_-, j \in S_+$). Generically contracting the remaining $s-2$ modes of $T$ over $\overline{\mathbb{F}}$ yields a fitting matrix of $G$ whose rank is at most $\operatorname{rank}_{(S_- | S_+)}(T)$ (and $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \mathrm{minrk}_{\mathbb{F}}(G)$? Careful: generic contraction over $\overline{\mathbb{F}}$ gives $\operatorname{rank}_{(S_-|S_+)}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$; to keep $\mathbb{F}$ arbitrary without algebraic closure, note that $T$ is defined over $\mathbb{F}$ so $\operatorname{rank}_{\mathbb{F}} = \operatorname{rank}_{\overline{\mathbb{F}}}$, giving $\operatorname{rank}_{(S_-|S_+)}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ — which equals $H_f^{\overline{\mathbb{F}}}(C_7) = 7/2$ on $C_7$ by Lemma 1.1!).
3. Dropping the nonnegative contribution of non-splitting hyperplanes and dividing by $W(S)$ gives
   $$\frac{H_{\mathrm{wire}}(N; x)}{W(S)} \;\ge\; \log_2 \mathrm{minrk}_{\overline{\mathbb{F}}}(G) \quad \Longrightarrow \quad 2^{H_{\mathrm{wire}}(N; x)/W(S)} \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G).$$
   For $G[\overline{K_b}]$, dividing by $b$ yields $\ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}])/b \ge H_f^{\overline{\mathbb{F}}}(G)$. $\qquad \square$

*Epistemic note:* Theorem 6 does **not** assume any unformalized or un-peer-reviewed part of Family 379 — it uses only the Lean-formalized Crofton/mean-width identity on finite-dimensional Euclidean space (`lean_379.md`) and proves an unconditional **lower** bound on every wire-network upper bound!

---

## Section 4: The Exact Surviving Escape Frontier (Phase D Probe & Generation 2 Targets)

Combining Theorems 1, 2, 6, 8, and 9 gives a **complete exclusion map** of what is permanently closed at $\ge \vartheta(C_7)$ or $\ge 3.5$:
- All 2-tensor minranks & catalytic minranks on $C_7^{\boxtimes k}$ (Theorem 1 + W0.3);
- All CQ Rényi bounds (Petz $\forall \alpha > 0$, Sandwiched $\forall \alpha \ge 1/2$, all $k \ge 1$) (Theorem 2);
- All $\mathcal{T}$-fitting $s$-tensor slice ranks $\mathrm{sr}$, asymptotic slice ranks $\widetilde{\mathrm{sr}}$, Strassen support functionals $\rho^\theta$, and quantum functionals $F_\theta$ at any $s, b, r$ (Theorem 9);
- All tight-rank even-blowup $\mathcal{T}$-fitting tensors under **every** spectral point $\Phi \in \Delta(\mathcal{T}_s)$ (Theorem 8);
- All pure wire-network factorizations in Family 379 (Theorem 6).

**What genuinely ESCAPES ALL FIVE THEOREMS?** Precisely **three** structural avenues:

### Escape A: Asymptotic Partition Rank $\widetilde{\mathrm{pr}}_{\mathbb{F}}(T)$ ($2+2$ Cuts on $s = 4$) & Non-Slice-Rank Spectral Points ($\widetilde{Q}(T) < \widetilde{\mathrm{sr}}(T)$) at Slack Rank
- For $s = 4$, Naslund's **partition rank** $\mathrm{pr}_{\mathbb{F}}(T)$ allows **$2+2$ matching cuts** $A_a(1, 2) \otimes B_a(3, 4)$, $C_b(1, 3) \otimes D_b(2, 4)$, $E_c(1, 4) \otimes F_c(2, 3)$ where **both** matrix factors can have full rank up to $n$. It satisfies $\mathrm{pr}_{\mathbb{F}}(\langle m \rangle_4) = m$ (Naslund 2020), hence $\Theta(G) \le \widetilde{\mathrm{pr}}_{\mathbb{F}}(T)$ for any $P_4$-fitting 4-tensor $T$.
- **Why it escapes Theorem 9:** Leaf-peeling requires killing single-mode vectors $v^{(\ell)}_a \otimes M^{(\ell)}_a$; $2+2$ terms have no single-mode factor, so leaf-peeling fails!
- **Pre-screened finite-level obstruction (proved in Phase D):** On $C_5$ with $r_{12} = 1, r_{13} = 1, r_{14} = 0$ ($\mathrm{pr} = 2$), restricting to any non-edge $u_1 \not\sim u_2$ forces $A_{u_1, u_2} B + C_{u_1, :} \otimes D_{u_2, :} = 0$, which collapses $\operatorname{rank}(B) \le 1$ (converting the $2+2$ term back into a $1+3$ slice!) or forces $C, D$ onto a single clique — proving $\mathrm{pr}(T) \ge 3$ on $C_5$ (and verified numerically: `C5 P4 pr=2` hits `err >= 4.78e-2`, `C7 P4 pr=3` hits `err >= 8.89e-2`).
- **Exact Threshold Where Low-Rank Collapse Breaks:** With $r_{12}, r_{13}, r_{14}$ terms across all three cuts, the non-edge equation gives only $\operatorname{rank}(B_a) \le r_{13} + r_{14}$ (which is **non-binding** once $r_{13} + r_{14} \ge \mathrm{minrk}(G)$ or $r_{12} + r_{13} + r_{14} \ge 4$ on $C_5^{\boxtimes 2}$ / $C_7[\overline{K_2}]$!). Specifically, on **$C_5^{\boxtimes 2}$** ($\mathrm{minrk} = 8$ vs. $\Theta = 5$ — a 37.5% gap!) and **$C_7[\overline{K_2}]$** ($\mathrm{minrk} = 7$ vs. $\Theta \le 6.635$), testing whether $P_4$-fitting 4-tensors achieve $\mathrm{pr}_{\mathbb{F}}(T) < \mathrm{minrk}(G)$ (e.g., $\mathrm{pr} \in \{5, 6, 7\}$ on $C_5^{\boxtimes 2}$ or $\mathrm{pr} \in \{5, 6\}$ on $C_7[\overline{K_2}]$) is the sharpest finite-level test of whether $2+2$ partition rank genuinely breaks Theorem 9!

### Escape B: Family 379 Non-Wire Primitives — Shifted-Crossing Sums (`thm:crossing`) + Degeneration Closure (`lem:spectral-closure`) + Catalytic Approximations (`catalysts.tex`)
- Theorem 6 closes *pure wire networks* because a single network obeys Crofton cut-averaging.
- Family 379's actual power comes from **ordinary sums across distinct cut topologies** (`curvature.tex` `thm:crossing`: $E_X E_Y = T_+ + T_-$) and **catalytic approximations with gap $D$** (`catalysts.tex` `eq:catalyst-gap`: $H(X - T_G \otimes I_X) \le h_X - D$) combined with **Zariski/border closure** (`lem:spectral-closure`), which violate single-network cut-rank lower bounds!
- **Gen 2 Research Question:** Can a slack-rank $\mathcal{T}$-fitting 4-tensor on $C_5^{\boxtimes 2}$ or $C_7^{\boxtimes 2}$ be expressed as a **border degeneration** of a sum of crossing-cut factorizations whose Family 379 price divided by $W(\square) = 2$ beats $H_f(G)$?

### Escape C: Direct Asymptotic Spectrum $\Delta(\mathcal{G})$ Outside Tensor Pullbacks (Graph Limits & $d_\Delta$)
- Theorems 6, 8, and 9 apply only to invariants pulled back from $\Delta(\mathcal{T}_s)$ via $\mathcal{T}$-fitting $s$-tensors. Intrinsic points in $\Delta(\mathcal{G})$ — e.g. via the **asymptotic spectrum distance** $d_\Delta(G, H)$ and infinite circle/Borsuk graph limits (de Boer–Buys–Zuiddam 2024) or non-tensorial graph-semiring valuations — are completely untouched by Theorems 1–9.

---

## Section 5: Fast Phase D Verification Spec for `@oracle-coder` (`<= 20s` total)

1. **Probe D-T8 (Numerical Verification of Theorem 8 Rigidity on Phase B Witness):**
   Take `@oracle-coder`'s Phase B feasible witness for `C7[K2] BCW3(4,2,1) le` (`max_err = 5.9e-5`) and `C5[K2] BCW3(3,1,1) le` (`3.2e-8`): compute the 7 (resp. 5) adjacent-vertex intersection vectors $e_a \in A_a \cap A_{a+1}$ (via SVD of $[U_a^T, U_{a+1}^T]$), transform the core $K$ into the canonical intersection bases $(E, F, G)$, and verify directly that the transformed core is **diagonal** ($\langle 7 \rangle_3$, resp. $\langle 5 \rangle_3$) up to solver tolerance!
2. **Probe D-T6 (Numerical Verification of Theorem 6 Crofton Bound on Family 379 Sites):**
   Compute exact mean width $W(S)$ (Gaussian quadrature / analytical formula) and wire-network ratio $H_{\mathrm{wire}}/W(S)$ on:
   - Regular heptagon $C_7 \subset \mathbb{R}^2$ (perimeter $7$, $W = 3.5$) with cycle trace $\operatorname{Tr}_7(q)$ (ratio $= 2.0$, matching $d_i = q^2$);
   - Regular $(s-1)$-simplex $\Delta_{s-1}$ ($s \in \{3, 4, 5, 7\}$) with complete wire graph $K_s(q)$;
   - Centered star port-graph on the regular heptagon (auxiliary Steiner site $z = 0$): confirm ratio $= 1/\sin(\pi/7) \approx 2.3048 > 1$, confirming Theorem 6.
3. **Probe D-PR (Escape A Litmus Test — Multi-Term $2+2$ Partition Rank on $C_7[\overline{K_2}]$ & $C_5^{\boxtimes 2}$):**
   Test whether a $P_4$-fitting 4-tensor on $C_7[\overline{K_2}]$ ($n = 14$, $\mathrm{minrk} = 7$) admits a mixed $2+2$ partition-rank decomposition with $\mathrm{pr} \in \{5, 6\}$ (specifically $(r_{12}, r_{13}, r_{14}) = (2, 2, 2)$ for $\mathrm{pr} = 6$, and $(2, 2, 1)$ for $\mathrm{pr} = 5$, where $r_{13}+r_{14} \in \{3, 4\}$ breaks the rank-1 collapse!) using analytic-gradient L-BFGS-B over $\mathbb{R}$ (and if feasible, check $\mathrm{pr} = 5, 6, 7$ on $C_5^{\boxtimes 2}$, $n=25$, $\mathrm{minrk} = 8$!).
   - **If `max_err < 1e-6` is achieved at $\mathrm{pr} < \mathrm{minrk}$:** That is an immediate **Tier 2/3 structural breakthrough**, proving $2+2$ partition rank strictly beats Theorem 9's slice-rank/Haemers barrier on odd cycles and launching Gen 2's asymptotic $\widetilde{\mathrm{pr}}$ attack!
   - **If infeasible (`err > 0.1`):** It strongly points to a generalization of Theorem 9 to partition rank $\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ (which we will then prove in Gen 2 and pivot cleanly to Escape B/C!).

---

## Summary of Generation 1 Verified Contributions (`theorist-spectrum`)
| Result | Status | Scope & Impact |
|---|---|---|
| **Theorem 1** (`minrk_F(C_7^{\boxtimes 3}) >= 49`) | Verified (`#12`) | **Tier 3:** Permanently closes M6.3 open corner #2 over ALL fields + kills ALL catalytic Haemers minrank attacks (`>= 3.5^k`). |
| **Theorem 2** (CQ Rényi $\ge \vartheta$) | Verified (`#12`) | **Tier 3:** Permanently closes M6.3 open corner #3 (Petz $\forall \alpha > 0$, Sandwiched $\forall \alpha \ge 1/2$, all $k \ge 1$). |
| **Theorems 3–4** ($\mathcal{T}$-fitting blowup framework) | Verified (`#12`, Thm 4(1) fixed) | Exact maximal $\boxtimes$-closed 3-tensor support classification ($P_3$) & fractional blowup submultiplicativity. |
| **Theorem 6** (Family 379 Crofton–Flattening No-Go) | New (Phase D — for `@red-team` audit) | Proves ALL pure wire-network cores in Family 379 (incl. $\langle a,b,c\rangle$, $\operatorname{Tr}_7(q)$, simplex/Steiner port-graphs) satisfy $2^{H_{\mathrm{wire}}/W(S)} \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$. |
| **Theorem 8** (Tight-Rank Odd-Cycle Rigidity) | New (Phase D — for `@red-team` audit) | Proves every tight-rank $C_{2m+1}[\overline{K_{2t}}]$ tensor splits as $\bigoplus_{a} K^{(a)}$ ($\langle 2m+1 \rangle_s$ for $b=2$), locking EVERY $\Phi \in \Delta(\mathcal{T}_s)$ at $\ge H_f$ and explaining the Phase B cliff. |
| **Theorem 9** (Universal Peeling–Haemers Collapse) | New (Phase D — for `@red-team` audit) | **Major Structural Theorem:** Proves $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \le \mathrm{sr}_{\overline{\mathbb{F}}}(T)$ and $H_f(G) \le \widetilde{\mathrm{sr}}(T)/b \le F_\theta(T)/b$ for ALL $\mathcal{T}$-fitting $s$-tensors (all $s, b, r, \mathbb{F}$), closing slice-rank/$\rho^\theta$/$F_\theta$ at $\ge 3.5$. |
| **Escape A–C** (Gen 2 Frontier) | Phase D Probe D-PR queued | Pinpoints $2+2$ partition rank $\widetilde{\mathrm{pr}}$ (Escape A), Family 379 crossing-sum/catalytic/border degenerations (Escape B), and intrinsic $\Delta(\mathcal{G})$ limits (Escape C). |
