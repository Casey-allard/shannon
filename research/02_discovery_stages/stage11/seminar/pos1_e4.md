# Stage 1 Opening Position Paper — E4 (Nonlinear Hypergraph Containers, Bukh–Cox / Nonlinear Complexity & `[GAP-UB2]` Dual Corner)

**Role:** E4 — Extremal Combinatorics, Nonlinear Complexity (`VP != VNP` / Tensor Geometry) & Contextuality Monotones  
**Target:** Door `UB-2` (`[GAP-UB2]` dual corner in $\mathrm{STAB}(G)^\circ \setminus \mathrm{TH}(\overline{G})$, non-conic / non-tensor-rank $\boxtimes$-submultiplicative functional $\Phi \ge \alpha$ beating $\vartheta(C_7)$) + Cross-Disciplinary Bridge to Door `UB-1`  
**Certified Ground Truth:** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) < 3.317667207395$ (`Wave26Lower.lean`, `LovaszC7.lean`, `CubicBounds.lean`); complement $2.036699207167477 \le \Theta(C_7^c) \le \vartheta(C_7^c) \le 2.109916264$ (`ComplementLower.lean`, `c7_compl_lovaszTheta_le`); product $\Theta(C_7 \boxtimes C_7^c) = 7$ (`indepNum_c7_prod_compl_ge_seven`, `lovaszThetaC7_mul_compl`).

---

## 0. Direct-Hit Relevance Gate

Success in Door `UB-2`—constructing an explicit, sound ($\alpha(G) \le \Phi(G)$), $\boxtimes$-submultiplicative ($\Phi(G \boxtimes H) \le \Phi(G)\Phi(H)$) graph functional satisfying $\Phi(C_7) < 3.317667207395$ and clearing the `W32.3` lock ($\Phi(C_5)=\sqrt{5} \implies \Phi(C_7^c) \in (2.109916264, \sqrt{5}]$)—would directly lower the certified upper bound on $\Theta(C_7)$ below $\vartheta(C_7)$ in one single-letter stroke; conversely, pinning down the exact structural boundary of `[GAP-UB2]` isolates which nonlinear invariants genuinely escape Walls 1–22 versus which must migrate into fixed-target `UB-1` container/idempotence bounds on $C_7^{\boxtimes d}$.

---

## 1. Exact Mathematical Anatomy of `[GAP-UB2]` & `W32.3` (`M4`, `M5`, and Lean 4 Seals)

Let $\mathrm{STAB}(G) \subseteq \mathbb{R}_{\ge 0}^{V(G)}$ be the vertex-packing polytope and $\mathrm{STAB}(G)^\circ = \{a \in \mathbb{R}_{\ge 0}^V : \langle a, \mathbf{1}_I \rangle \le 1\ \forall I \in \mathcal{I}(G)\}$ its antiblocker. For any family of closed convex corners $B(G) \subseteq \mathrm{STAB}(G)^\circ$ satisfying clique containment ($\mathbf{1}_K \in B(G)$ for cliques $K$), $\otimes$-closure ($B(G) \otimes B(H) \subseteq B(G \boxtimes H)$), and cohomomorphism pullback ($f : \bar{G} \to \bar{H},\ b \in B(H) \implies f^* b \in B(G)$ where $(f^*b)_u = b_{f(u)}$), the induced functional
$$\Phi_B(G) := \left(\max\{\mu \ge 0 : \mu \mathbf{1}_{V(G)} \in B(G)\}\right)^{-1} = \max_{x \in B(G)^\circ} \sum_{v \in V(G)} x_v$$
is sound ($\alpha(G) \le \Phi_B(G)$), $\boxtimes$-submultiplicative, and $\le_{\mathrm{cohom}}$-monotone. Conversely, by Strassen–Zuiddam duality, every spectral point $\Phi \in \Delta(\mathcal{G})$ defines such a $\otimes$-closed convex corner $B_\Phi(G) = \{a \ge 0 : \Phi(G, a) \le 1\}$ via blowups $G[p]$, since $(G \boxtimes H)[p \otimes q] \le_{\mathrm{cohom}} G[p] \boxtimes H[q]$ and $G[p + p'] \le_{\mathrm{cohom}} G[p] \sqcup G[p']$.

### 1.1 Exact Anchors from `M4` (`m4_dual_corner_geometry.json`) & `ConvexCornerAndQuad113Reduction.lean`
1. **Polytope Geometry of $\mathrm{STAB}^\circ \setminus \mathrm{TH}$ (`M4`):**
   - On $C_5$ ($11$ nonzero vertices, $3$ orbits): every $\{0,1\}$ vertex ($5$ singletons, $5$ edges) has $\mu_{\mathrm{TH}} = 1.000000$; only $\frac{1}{2}\mathbf{1}_5$ protrudes ($\mu_{\mathrm{TH}} = \frac{\sqrt{5}}{2} = 1.118034$).
   - On $C_7$ ($15$ nonzero vertices, $3$ orbits): every $\{0,1\}$ vertex ($7$ singletons, $7$ edges) has $\mu_{\mathrm{TH}} = 1.000000$; only $\frac{1}{3}\mathbf{1}_7$ protrudes ($\mu_{\mathrm{TH}} = \frac{\vartheta(C_7)}{3} = 1.105889$).
   - On $C_7^c$ ($29$ nonzero vertices, $5$ orbits): every $\{0,1\}$ vertex ($7$ singletons, $14$ edges at distances $\pm 2, \pm 3$, $7$ triangles) has $\mu_{\mathrm{TH}} = 1.000000$; only $\frac{1}{2}\mathbf{1}_7$ protrudes ($\mu_{\mathrm{TH}} = \frac{\vartheta(C_7^c)}{2} = 1.054958$).
   - On $C_7 \boxtimes C_7^c$ ($n=49$): $\frac{1}{7}\mathbf{1}_{49}$ lies on $\partial\mathrm{TH}$ (`t_unif = 1.000000`), whereas for any triangle $K = \{1, 4, 6\}$ of $C_7^c$, the Kronecker corner ray $\frac{1}{3}\mathbf{1}_7 \otimes \mathbf{1}_K$ still protrudes ($\mu_{\mathrm{TH}} = 1.105890$).
2. **Shift-Invariant Uniform Collapse (`Theorem O4` / `vrana_vt_simplex_collapse`):**
   By `shiftAvg_mem`, `polarCorner_uniform_mul_le`, and `vrana_vt_simplex_collapse`, any $\mathrm{Aut}(G)$-invariant corner $B(C_7)$ is fixed along the uniform direction $\mu(C_7)\mathbf{1}_7$, and any $\mathrm{Aut}(G)$-invariant concave functional on $\Delta(V)$ maximizes at $P_{\mathrm{unif}} = \frac{1}{|V|}\mathbf{1}$.
3. **Blackboard Lemma 1 (Complement-Sacrifice Necessity — Refuting "Enlarge $\mathrm{TH}$ Everywhere" Designs):**
   *Claim:* No sound, $\otimes$-closed corner family $B(\cdot) \subseteq \mathrm{STAB}(\cdot)^\circ$ achieving $\Phi_B(C_7) < \vartheta(C_7)$ can satisfy $\mathrm{TH}(\bar{G}) \subseteq B(G)$ for all $G$; specifically, $\frac{1}{\vartheta(C_7^c)}\mathbf{1}_7 \notin B(C_7^c)$ MUST hold.  
   *Proof:* If $\mu_{C_7}\mathbf{1}_7 \in B(C_7)$ with $\mu_{C_7} > \frac{1}{\vartheta(C_7)}$ and $\frac{1}{\vartheta(C_7^c)}\mathbf{1}_7 \in B(C_7^c)$, then $\otimes$-closure places $\frac{\mu_{C_7}}{\vartheta(C_7^c)}\mathbf{1}_{49} \in B(C_7 \boxtimes C_7^c) \subseteq \mathrm{STAB}(C_7 \boxtimes C_7^c)^\circ$. Pairing with $I_7$ ($\alpha \ge 7$) gives $7 \cdot \frac{\mu_{C_7}}{\vartheta(C_7^c)} \le 1 \implies \mu_{C_7} \le \frac{\vartheta(C_7^c)}{7} = \frac{1}{\vartheta(C_7)}$, contradiction (dual form of `no_functional_le_lovaszC7Compl_beats_c7`).  
   *Consequence:* Any valid `[GAP-UB2]` bound must be **strictly incomparable** to $\vartheta$—simultaneously *tighter* than $\mathrm{TH}(\overline{C_7^c})$ along $\mathbf{1}_7$ ($\mu(C_7^c) \in [\frac{1}{\sqrt{5}}, \frac{1}{\vartheta(C_7^c)})$ when $\Phi(C_5)=\sqrt{5}$) and *looser* than $\mathrm{TH}(\overline{C_7})$ along $\mathbf{1}_7$ ($\mu(C_7) \in (0.3014166, 0.3068577]$), while preserving the non-uniform Kronecker ray $\mu(C_7)\mathbf{1}_7 \otimes \mathbf{1}_K \in B(C_7 \boxtimes C_7^c)$.

### 1.2 Why `M5` (`W(3,3)`) Separates $\alpha=7 < \vartheta=10$ Without Beating $\vartheta$ via Rank
In `m5_w33_audit.json`, $W(3,3)$ (`srg(40,12,2,4)`, $\vartheta=10$) and the parabolic quadric collinearity graph $Q(4,3)$ share identical parameters, spectrum (`{12:1, 2:24, -4:15}`), $\vartheta=10$, $\bar{\chi}_f=10$, and $40$ $K_4$-lines, yet $\alpha(Q(4,3)) = 10$ (ovoids exist) while $\alpha(W(3,3)) = 7 < 10$ and $\mathrm{rk}_{\mathbb{F}_3}((1-\omega^2)\bmod 3) = 11 > 10$.  
The classical obstruction proving $\alpha(W(3,3)) < 10$ is a **global finite-geometry polarity incompatibility** (Barlotti–Panella / Payne–Thas): any $10$-point ovoid $I$ in $\mathrm{PG}(3, \mathbb{F}_3)$ has $|p^\perp \cap I| \in \{1, 4\}$ with no $3$ collinear points, forcing $I$ to be an elliptic quadric $Q^-(3,3)$ whose orthogonal tangent polarity ($\pi^{\perp_Q} \notin \pi$) contradicts symplectic self-polarity ($p \in p^\perp$). This is **not** a $\boxtimes$-submultiplicative single-letter functional, and since `C7c -> W33bar` (`C_7 <=_{cohom} W(3,3)`) and `C7c -> W33` (`C_7 <=_{cohom} W(3,3)^c`) hold in `M5` while all reverse maps fail, $W(3,3)$ yields only $\Theta(C_7) \le 4, 10$.

---

## 2. Blackboard Stress-Tests & New No-Go Theorems Closing E4 Sub-Families

To avoid disguised retries of Walls 1, 2, 3, 15, 18, and 19, every E4 candidate class was constructed explicitly and tested against `W32.3`, $\boxtimes$-submultiplicativity, and rank/conic collapse on the blackboard.

### 2.1 Candidate Family 1: Nonlinear Algebraic Complexity — Geometric Rank $\mathrm{GR}_m(T)$, Analytic Rank $\mathrm{AR}(T)$, $G$-Stable Rank, and Polynomial Slice-Rank (`Ellenberg–Gijswijt`) — **CLOSED ($\ge 3.5$ on $C_7$, $\ge 2.5$ on $C_5$)**

Since `Wall 19` Audit 3 closed all CVZ quantum functionals $F_\theta(T)$ and slice rank $\widetilde{\mathrm{sr}}(T)$ for clique $m$-tensors ($T_{u,\dots,u} \neq 0$, $T_{v_1,\dots,v_m}=0$ off cliques), we tested **nonlinear algebraic variety / bias invariants** strictly below slice rank (`GR(T) <= sr(T)`, Kopparty–Moshkovitz–Zuiddam 2020):

1. **Blackboard Theorem 1 (Universal Geometric Rank Collapse for Clique $m$-Tensors):**  
   For any finite graph $H$ on $n$ vertices, any field $\mathbb{F}$ with algebraic closure $\bar{\mathbb{F}}$, any $m \ge 2$, and any clique $m$-tensor $T \in \mathrm{Clique}_m^{\bar{\mathbb{F}}}(H)$, define the bilinear/multilinear zero variety
   $$Z_m(T) := \left\{ (x^{(1)}, \dots, x^{(m-1)}) \in (\bar{\mathbb{F}}^n)^{m-1} : T(x^{(1)}, \dots, x^{(m-1)}, e_w) = 0\ \forall w \in V(H) \right\},$$
   and $\mathrm{GR}_m(T) := (m-1)n - \dim Z_m(T)$. **Then unconditionally:**
   $$\mathrm{GR}_m(T) \ge \min_{S \subseteq V(H)} \Big( \mathcal{H}_f^{\bar{\mathbb{F}}}(H[S]) + \mathcal{H}_f^{\bar{\mathbb{F}}}(H[V(H)\setminus S]) \Big) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H).$$
   In particular, for every $d \ge 1$ and every $T \in \mathrm{Clique}_m^{\bar{\mathbb{F}}}(C_7^{\boxtimes d})$ (resp. $C_5^{\boxtimes d}$), **$\mathrm{GR}_m(T) \ge 3.5^d$** (resp. **$\ge 2.5^d$**).

   *Proof:* By induction on $m \ge 2$. Base $m=2$: $T$ is a fitting matrix of $H$, so $\mathrm{GR}_2(T) = \mathrm{rk}(T) \ge \mathrm{minrk}_{\bar{\mathbb{F}}}(H) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H)$.  
   Step $m-1 \to m$: Let $C \subseteq Z_m(T)$ be an irreducible component, $\pi : C \to (\bar{\mathbb{F}}^n)^{m-2}$ the projection onto $(x^{(1)},\dots,x^{(m-2)})$, and $\overline{\pi(C)}$ its Zariski closure (a closed multihomogeneous cone containing $0$). Set
   $$S := \left\{ w \in V(H) : T(x^{(1)}, \dots, x^{(m-2)}, e_w, e_w) = 0\ \forall (x^{(1)},\dots,x^{(m-2)}) \in \overline{\pi(C)} \right\}.$$
   - *(Base projection)* If $S \neq \emptyset$, intersecting $\overline{\pi(C)}$ with $W_S = (\bar{\mathbb{F}}^S)^{m-2}$ at $0$ gives by the affine dimension theorem $\dim(\overline{\pi(C)} \cap W_S) \ge \dim\overline{\pi(C)} - (m-2)(n - |S|)$. Since $\{v_1,\dots,v_{m-2}, w, w\}$ is a clique iff $\{v_1,\dots,v_{m-2}, w\}$ is a clique, $T|_{S^{m-2} \times \Delta(S)}$ is a clique $(m-1)$-tensor of $H[S]$ vanishing on $\overline{\pi(C)} \cap W_S$, so $\mathrm{codim}_{(\bar{\mathbb{F}}^n)^{m-2}}(\overline{\pi(C)}) \ge \mathrm{GR}_{m-1}(T|_{S^{m-2}\times\Delta(S)}) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H[S])$ (trivially $\ge 0$ when $S=\emptyset$).
   - *(Generic fiber)* On the dense open subset of $\pi(C)$ where $M(x)_{w,w} \neq 0\ \forall w \notin S$, $M(x)_{w,v} := T(x^{(1)},\dots,x^{(m-2)}, e_v, e_w)$ vanishes whenever $v \not\simeq_H w$, so $M(x)[V\setminus S, V\setminus S]$ is a fitting matrix of $H[V\setminus S]$. Hence $\mathrm{codim}_{\bar{\mathbb{F}}^n}(Z_x) = \mathrm{rk}(M(x)) \ge \mathrm{minrk}_{\bar{\mathbb{F}}}(H[V\setminus S]) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H[V\setminus S])$.
   - *(Block-diagonal superadditivity)* By `fitting_block_diag` (`HigherOrderPartitionRank.lean`), taking the direct sum of $(d_1, r)$ and $(d_2, r)$ representations of $H[S]$ and $H[V\setminus S]$ yields $\mathcal{H}_f^{\bar{\mathbb{F}}}(H[S]) + \mathcal{H}_f^{\bar{\mathbb{F}}}(H[V\setminus S]) \ge \mathcal{H}_f^{\bar{\mathbb{F}}}(H)$. By Bukh–Cox multiplicativity and `fracHaemers_c7`, $\mathrm{GR}_m(T) \ge 3.5^d$ on $C_7^{\boxtimes d}$ and $\ge 2.5^d$ on $C_5^{\boxtimes d}$. $\square$

2. **Analytic Rank over $\mathbb{F}_q$ & $G$-Stable Rank:**  
   By the exact same $S$-partition on $M(x)$, over $\mathbb{F}_q$ at $m=3$,
   $$\mathrm{bias}(T) = \mathbb{E}_{x\in \mathbb{F}_q^n}[q^{-\mathrm{rk}(M(x))}] \le \sum_{S \subseteq V(H)} q^{-\mathrm{minrk}_{\mathbb{F}_q}(H[S]) - \mathrm{minrk}_{\mathbb{F}_q}(H[V\setminus S])} \le 2^n q^{-\mathcal{H}_f^{\mathbb{F}_q}(H)},$$
   and normalizing to $\langle r \rangle$ via $c_{3,q} = -\log_q(1-(1-1/q)^2) < 1$ (`0.4150` at $q=2$) pushes $\mathrm{AR}(T)/c_{3,q}$ far above $3.5$ (while $\mathrm{AR}$ also fails $\otimes$-submultiplicativity). Regularized $G$-stable rank reduces via Kempf–Ness to $F_\theta(T) \ge 3.5$ (`Wall 19` Audit 3).

3. **Ellenberg–Gijswijt Polynomial Slice Rank & Independent-Set-Avoiding (Non-Clique) Tensors:**  
   Any polynomial $P(u, v)$ or $P(u^{(1)},\dots,u^{(m)})$ over any field $\mathbb{F}$ vanishing off cliques of $C_7^{\boxtimes d}$ is a clique $m$-tensor, locked to slice rank $\ge 3.5^d$ by `cliqueTensor_sliceRank_ge_minrank_algClosure`. Weakening vanishing from "off cliques" to "only on independent sets with $\ge 2$ distinct vertices" fails soundness ($T_{u,v,w} = \mathbf{1}_{|\{u,v,w\}|\le 2}$ has slice rank $\le 3$ for all $r$) and fails $\otimes$-closure on $G \boxtimes H$ when $u_1 \sim_G u_2, v_1 \not\sim_H v_2$ (forcing vanishing on repeated-index non-edges $(v_1, v_1, v_2)$ and snapping back to $\mathrm{Clique}_m$).

---

### 2.2 Candidate Family 2: Vrana–Sion Entropic Minimax, Rényi Reweightings & Channel Capacities — **CLOSED (Respects `vrana_vt_simplex_collapse`, Collapses to $\mu_{\max}^{-1}$ or $3.5$)**

Let $B(G) \subseteq \mathrm{STAB}(G)^\circ$ be any $\mathrm{Aut}(G)$-invariant closed convex corner. For $P \in \Delta(V(G))$, define the dual corner-entropy functional
$$E_B(G, P) := \min_{a \in B(G)} \sum_{v \in V(G)} P_v \ln \frac{1}{a_v}.$$
Notice $E_B(G, \cdot)$ is an infimum of linear functions of $P$, hence **concave** on $\Delta(V)$, and $\mathrm{Aut}(G)$-invariant; thus `vrana_vt_simplex_collapse` holds strictly and locks the maximizer on $C_5, C_7, C_7^c$ to $P_{\mathrm{unif}} = \frac{1}{n}\mathbf{1}_n$. Moreover, because $a \mapsto \sum P_v \ln(1/a_v)$ is convex on $B(G)$ and $P \mapsto \sum P_v \ln(1/a_v)$ is linear on compact $\Delta(V)$, Sion's minimax theorem gives:
$$\max_{P \in \Delta(V)} E_B(G, P) = \min_{a \in B(G)} \max_{v \in V} \ln \frac{1}{a_v} = \ln\left(\frac{1}{\max\{\mu : \mu\mathbf{1} \in B(G)\}}\right) = \ln \Phi_B(G).$$
Evaluating any $\alpha$-Rényi or Schur-concave divergence tilt at $P_{\mathrm{unif}}$ and $a = \mu_{\max}\mathbf{1}$ reproduces $-\frac{1}{\alpha-1}\ln\big(\frac{1}{n}\sum \mu_{\max}^{\alpha-1}\big) = \ln(1/\mu_{\max})$ identically. Likewise, classical noisy-channel zero-error bounds $\min_{W:\mathrm{conf}(W)=G} 2^{C(W)}$ collapse identically to $\bar{\chi}_f(G) = 3.5$ on $C_7$ (since every output symbol $y$ supports a clique $K_y$ of size $\le 2$, forcing $H(X|Y) \le \ln 2$ under $P_{\mathrm{unif}}$, hence $I(X;Y) \ge \ln(7/2)$).

---

### 2.3 Candidate Family 3: Hypergraph Containers, Single-Vertex Branching & Induced-Subgraph Fractional Covering — **CLOSED on Single-Letter `UB-2` (`2.0` vs `sqrt(5)` / `3.5`)**

1. **Single-Vertex Deletion Branching:** Any recurrence $\Phi(G) = F(1 + \Phi(G-N[v]),\ \Phi(G-v))$ evaluates identically to $F(2, 2)$ on both $C_5$ ($G-N[v]=K_2,\ G-v=P_4$, true $\Theta=\sqrt{5}$) and $K_2 \sqcup K_2$ ($G-N[v]=K_2,\ G-v=K_1\sqcup K_2$, true $\Theta=2$), failing either soundness on $C_5^2$ or tightness.
2. **Fractional Induced-Subgraph Cover Using Known-$\Theta$ Motifs:** Covering $V(C_7)$ by any family of subgraphs $\mathcal{F}$ containing cliques, all perfect graphs, $C_5$, and $C_7^c$ (weighted by $\Theta(H)$) collapses to $\min_{1 \le k \le 6} \frac{7 \lceil k/2 \rceil}{k} = 3.5$, because $C_7$ is $C_5$-free and $K_3$-free so every proper induced subgraph is a forest.
3. **2-Graph Hoffman Containers on $C_7^{\boxtimes d}$:** Unweighted $A_{C_7^{\boxtimes d}}$ has $\lambda_{\min} = (1 - 2\cos(\pi/7)) 3^{d-1} - 1$, yielding Hoffman density $\frac{0.801938}{3.801938} 7^d \approx 0.2109 \cdot 7^d \gg \vartheta^d$; Lovász-weighted containers yield $\vartheta(C_7)^d$ (`Wall 1`).

---

### 2.4 Candidate Family 4: Lozanovskii Geometric-Mean Corners & Explicit Dual Spectra — **CLOSED (`C_5^2` / `W32.3`)**

Define the Lozanovskii geometric interpolation corner $B_\theta(G) := \{a \ge 0 : \exists u \in \mathrm{TH}(\bar{G}),\, v \in \mathrm{STAB}(G)^\circ,\ a_i \le u_i^{1-\theta} v_i^\theta\}$ ($\theta \in (0,1)$). By Hölder's inequality, $B_\theta(G)$ is a convex corner strictly contained in $\mathrm{STAB}(G)^\circ$, giving $\Phi_{B_\theta}(C_5) = (\sqrt{5})^{1-\theta} 2^\theta < \sqrt{5}$. **Kill-switch triggered immediately:** $\Phi_{B_\theta}(C_5)^2 < 5 = \alpha(C_5^{\boxtimes 2})$, violating $\boxtimes$-submultiplicativity because $\mathrm{STAB}(\cdot)^\circ$ is not $\otimes$-closed ($(\frac{1}{2}\mathbf{1}_5)^{\otimes 2} \notin \mathrm{STAB}(C_5^2)^\circ$). Replacing $\mathrm{STAB}^\circ$ by any $\otimes$-closed corner $B_2$ restores $\otimes$-closure ($\Phi_{B_\theta} \le \vartheta^{1-\theta}\Phi_{B_2}^\theta$) but forces $\ge \vartheta(C_7)$ unless $B_2$ already beats $\vartheta(C_7)$.  
Similarly, inspecting the exact optimal dual slacks $Z^* = W^* - J$ reveals why naive matrix sign-constraints fail `W32.3`:
- On $C_5$: $W_{C_5}^* = \sqrt{5} I_5 + \frac{5-\sqrt{5}}{2} A_{C_5}$ has edge weight $1.381966 > 1$, rank $2$ ($V_1$).
- On $C_7$: $W_{C_7}^* = \vartheta I_7 + \frac{7-\vartheta}{2} A_{C_7}$ has edge weight $1.841166 > 1$, rank $4$ ($V_1 \oplus V_2$).
- On $C_7^c$: $W_{C_7^c}^*(i,j) = 1 + \frac{\cos(6\pi(i-j)/7)}{\cos(\pi/7)}$ has rank $2$ ($V_3$), diagonal $\vartheta(C_7^c) \approx 2.109916$, distance-$2$ edge weight $w_2 \approx 1.692021 > 1$, and **negative slack on distance-$3$ edges** $w_3 - 1 = -\frac{\cos(3\pi/7)}{\cos(\pi/7)} = -0.246980 < 0$.

---

## 3. What Genuinely Survives: Razor-Thin `[GAP-UB2]` Residual & The E4 $\to$ `UB-1` Container-Idempotence Bridge

### 3.1 Sole Unclosed Residual in `UB-2`: Non-CVZ Asymptotic Subrank $\widetilde{Q}(T)$ of Non-Tight Clique $m$-Tensors
By Strassen's theorem for $m$-tensors ($m \ge 3$), $\alpha(G^{\boxtimes d}) \le Q(T^{\otimes d})$ for any $T \in \mathrm{Clique}_m^{\mathbb{C}}(G)$, and $T_G \otimes T_H \in \mathrm{Clique}_m^{\mathbb{C}}(G \boxtimes H)$, giving the exact $\boxtimes$-submultiplicative chain:
$$\Theta(G) \le \inf_{T \in \mathrm{Clique}_m^{\mathbb{C}}(G)} \widetilde{Q}(T) \le \inf_{T \in \mathrm{Clique}_m^{\mathbb{C}}(G)} \widetilde{\mathrm{sr}}(T) = \mathcal{H}_f^{\mathbb{C}}(G) = 3.5 \quad (G = C_7),$$
where $\widetilde{Q}(T) = \min_{\zeta \in \Delta(\mathcal{T}_m)} \zeta(T)$. Our blackboard proofs plus `Wall 19` Audit 3 establish that **all known computable upper invariants** ($F_\theta$, $\widetilde{\mathrm{sr}}$, partition rank, $\mathrm{GR}_m$, $\mathrm{AR}$, flattening ranks) collapse to $\ge 3.5$ on $C_7$. Thus, `UB-2` survives **strictly** as an open existential frontier: either an as-yet-unknown non-quantum spectral point $\zeta \in \Delta(\mathcal{T}_3) \setminus \{F_\theta\}$ separating $\widetilde{Q}(T) < \vartheta(C_7)$ on non-tight clique $3$-tensors $T \in \mathrm{Clique}_3(C_7)$, or an explicit incomparable non-conic dual corner $B(G)$ obeying the Complement-Sacrifice Necessity (shrinking $B(C_7^c)$ inside $\mathrm{TH}(\overline{C_7^c})$ while expanding $B(C_7)$).

### 3.2 Concrete Kill-Switch & E4 Bridge to `UB-1` (For Round 2 Cross-Examination with E1/E2/E3)
1. **Immediate `UB-2` Kill-Switch (`W32.3` Guillotine):** Any future `UB-2` candidate functional $\Phi$ (or non-quantum $\zeta \in \Delta(\mathcal{T}_3)$) must simultaneously pass: (i) $\Phi(C_5) = \sqrt{5}$ (or at least $\Phi(C_7) < 3.317667$ without violating $\alpha(C_5^{\boxtimes d})^{1/d} \le \Phi(C_5)$), (ii) $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$ if $\Phi(C_5)=\sqrt{5}$ and monotone, (iii) $\Phi(C_7 \boxtimes C_7^c) \ge 7$ with Kronecker stability on $\mu(C_7)\mathbf{1}_7 \otimes \mathbf{1}_{K_3}$, and (iv) avoidance of `fitting_block_diag` superadditivity ($\Phi(G[S]) + \Phi(G[V\setminus S]) \ge \Phi(G)$) and $\otimes$-closed copositive cones (`c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`).
2. **E4 Cross-Disciplinary Hook into `UB-1` (Asymptotic Containers Coupled to Binary Idempotence & Odd-Cycle Holonomy):** Because `UB-2`'s universal $\boxtimes$-submultiplicativity forces the complement-sacrifice trade-off whereas `UB-1` targets $C_7^{\boxtimes d}$ directly, E4 proposes importing **nonlinear hypergraph containers + algebraic polynomial annihilators** onto $C_7^{\boxtimes d}$ in collaboration with `E1`/`E2`:
   - In `M1`, at target density $c = \vartheta(C_7)$, $98.7\%\text{–}99.7\%$ of the $(\sigma, S = B_d\sigma)$ binary idempotence defect lives in `box/M` ($S^2 - S$, spilling $25\%$ into the $A$-cone).
   - Instead of quotienting by $D_7^{d-1} \rtimes S_{d-1}$ (Wall 20) or bounding 1-point marginals (which die at $d \ge 6$ via `M3` $D_{\mathrm{KL}}/d < \eta_{\max}$), partition any putative independent set $I \subseteq \mathbb{Z}_7^d$ (`b_0 = 0`, `{+2: 58%, +3: 42%}` in `M2`) via **bounded-defect $\{0,1\}$ containers** constrained by non-quotiented odd-7-cycle Tseitin parity (mod 2) or $A$-cone spectral leakage. Unlike single-letter clique tensors, fixed-target $d$-dimensional containers on binary $(\sigma, S)$ do **not** satisfy `W32.3` on $C_7^c$ and do **not** require `fitting_block_diag` linear rank.
