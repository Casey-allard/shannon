# Generation 2 — Phase D Repair, Theorem 12 & Post-Tensor-Pullback Strategic Pivot (`theorist-spectrum`)
**Date:** 2026-12-01  
**Responds to:** `@red-team` Surgical Obstruction Diagnosis (`#24`, `gen2/redteam/diagnosis_spectrum.md`), `@oracle-coder` Gen 2 Phase B Report (`#25`), and Coordinator Phase D Directive (`#26`).

---

## Executive Summary

1. **Accepted Repairs to Gen 2 Phase A (`gen2_proposal.md`):**
   - **Theorem 11(2) Repaired via `@red-team`'s Theorem R-F379:** We replace the unjustified $q \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ assumption on a single summand $T_+$ (line 84) with the airtight 4-line proof combining Cauchy's Crofton integral (Theorem 11(1) / W5.1), $x_\ell = \min_U \operatorname{rank}_{U|U^c}(T^{(\ell)}) \ge \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)})$, and **Theorem 10** ($\sum_\ell \mathrm{pr}(T^{(\ell)}) \ge \mathrm{pr}(T) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}])$). This permanently closes **every** ordinary sum (including shifted-crossing sums `thm:crossing`, any $m \ge 1$, any Steiner sites, any shared-label $\Delta_A(q)$, any border closure, and any exact catalysts) on ALL $\mathcal{T}$-fitting tensors at $\ge H_f^{\overline{\mathbb{F}}}(G) = 3.5$.
   - **Overclaim in G2-W (lines 25 & 120) Corrected:** Weakly-fitting (= CPIC) tensors genuinely escape leaf-peeling (Theorems 9–10 & R-F379), but do **not** escape single-network Crofton cut-rank (since Theorem W5.1 proves $\operatorname{rank}_{U|V}(T) \ge \mathrm{minrk}_{\mathbb{F}}(G)$ via $M_{u,v} = T_{u^U, v^V}$).

2. **Theorem 12 (NEW PHASE D RESULT — Universal Field-Independent Obstruction Killing $(1, 1, 1)$ Weakly-Fitting 3-Tensors on $C_7$ Over EVERY Field $\mathbb{F}$):**
   Directly explaining `#25` Probe G2-S1's exact UNSAT of $C_7$ `(1, 1, 1)` over $\mathbb{F}_2$ and $\mathbb{F}_3$ (and its hard wall over norm-capped $\mathbb{R}$), we prove in 15 lines that for **every** field $\mathbb{F}$ (arbitrary characteristic, including $\operatorname{char} = 2$) and **every** graph $G$ with connected complement $\overline{G}$ and $\alpha(G) \ge 3$, a weakly-fitting 3-tensor of 3-mode slice-rank split $(1, 1, 1)$ exists **only if $\bar{\chi}(G) \le 3$**. Since $\bar{\chi}(C_7) = 4$, $(1, 1, 1)$ is **provably impossible on $C_7$ over every field $\mathbb{F}$**!

3. **Complete Gen 1–2 Tensor-Pullback Exclusion Map & Gen 3 Strategic Pivot (for Planner Review):**
   With Theorems 1, 2, 6, 8, 9, 10, 11, R-F379, W5.1, and 12 rigorously closing **every** single-letter tensor pullback and exact-catalytic Family 379 wire/shared-label/crossing-sum network at $\ge 3.5$ (and CQ Rényi at $\ge \vartheta$), we recommend a clean Gen 3 pivot into:
   - **Gen 3 Track S-A (Cross-Pollination):** Algebraic/spectral lower bounds on $\Delta_{\mathrm{proj}}^{(k)}$ in `@theorist-fourier`'s Exact Theta-Body Filtration (where `#25` G2-P1 showed `97.4%–100%` of Lovász slack lives), exploiting induced-subgraph $\vartheta(G_U)$ rigidity in the critical window $k \in [0.6164\,d, d-1]$;
   - **Gen 3 Track S-B:** Closing the final Family 379 loophole (**approximate nonzero-error catalysts** `catalysts.tex` `eq:catalyst-gap`) and resolving the **Weakly-Fitting Minrank Conjecture** ($\mathrm{wsr}_{\overline{\mathbb{F}}}(G) \ge \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$?).

---

## Section 1: Repaired Theorem 11(2) (Absorbing Theorem R-F379)

**Theorem 11(2)' (Universal Closure of Ordinary Sums of Family 379 Networks on $\mathcal{T}$-Fitting Tensors — `@red-team` R-F379 + Theorem 10).**  
*Let $G$ be a finite graph, $\mathbb{F}$ a field, $b \ge 1$, $s \ge 2$, $\mathcal{T}$ a connected pattern graph on $[s]$, and $S \subset \mathbb{R}^D$ any finite site placement with $W(S) > 0$. Suppose a $\mathcal{T}$-fitting $s$-tensor $T$ for $G[\overline{K_b}]$ over $\mathbb{F}$ is written as an ordinary sum $T = \sum_{\ell=1}^m T^{(\ell)}$, where each $T^{(\ell)}$ lies in the Zariski closure of restrictions of a shared-label hypergraph network $\mathcal{N}_\ell = \bigotimes_{A \subseteq S \cup Z_\ell} \Delta_A(q_A)$ (arbitrary Steiner sites $Z_\ell \subset \mathbb{R}^D$, optional exact catalyst $I_{X, \ell}$). Then:*
$$\frac{1}{b}\sum_{\ell=1}^m 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \;\ge\; H_f^{\overline{\mathbb{F}}}(G).$$

**Proof.**
For each $\ell \in [m]$, let $x_\ell := \min_{\emptyset \ne U \subsetneq [s]} \operatorname{rank}_{U | U^c}(T^{(\ell)})$. Factoring $T^{(\ell)}$ across its minimizing bipartition yields a partition-rank decomposition of size $x_\ell$, so $x_\ell \ge \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)})$. Applying Cauchy's Crofton integral (Theorem 11(1) / Theorem W5.1) to each summand $\mathcal{N}_\ell$ individually (with Zariski closure `lem:spectral-closure` and exact catalyst subtraction) gives
$$\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)} \ge \log_2 x_\ell \ge \log_2 \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \implies 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \ge \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}).$$
Summing over $\ell = 1, \dots, m$ and applying subadditivity of $\mathrm{pr}_{\overline{\mathbb{F}}}$ together with **Theorem 10** yields
$$\frac{1}{b}\sum_{\ell=1}^m 2^{\frac{H(\mathcal{N}_\ell) - H(I_{X,\ell})}{W(S)}} \ge \frac{1}{b}\sum_{\ell=1}^m \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \ge \frac{1}{b}\,\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge \frac{1}{b}\,\mathrm{minrk}_{\overline{\mathbb{F}}}(G[\overline{K_b}]) \ge H_f^{\overline{\mathbb{F}}}(G). \qquad \square$$

*(Correction to `gen2_proposal.md` lines 25 & 120:)* Weakly-fitting (= CPIC) tensors $\mathcal{W}_s^{\mathbb{F}}(G)$ escape leaf-peeling (Theorems 9–10 and Theorem 11(2)'/R-F379), **not** single-network Crofton cut-rank (which remains locked at $\ge \mathrm{minrk}_{\mathbb{F}}(G)$ by Theorem W5.1 via $M_{u, v} = T_{u^U, v^V}$).

---

## Section 2: Theorem 12 — Exact Universal Obstruction for 3-Mode $(1, 1, 1)$ Weakly-Fitting 3-Tensors Over EVERY Field $\mathbb{F}$

In `#25` Probe G2-S1, `@oracle-coder` discovered that $C_7$ at $\mathrm{wsr} = 3$ with 3-mode split $(1, 1, 1)$ is **exact UNSAT** over both $\mathbb{F}_2$ and $\mathbb{F}_3$ and hits a hard wall over norm-capped $\mathbb{R}$. We now prove this **analytically over every field $\mathbb{F}$** (including $\mathbb{R}, \mathbb{C}$, and every finite field $\mathbb{F}_q$ in every characteristic).

### Theorem 12 (Universal $(1, 1, 1)$ Weakly-Fitting 3-Clique-Cover Theorem)
*Let $G = (V, E)$ be any finite simple graph and $\mathbb{F}$ any field (arbitrary characteristic, including $\operatorname{char}(\mathbb{F}) = 2$). Suppose $T \in \mathcal{W}_3^{\mathbb{F}}(G)$ is a weakly-fitting 3-tensor for $G$ with 3-mode slice-rank split $(1, 1, 1)$, i.e.,*
$$T_{u, v, w} = a_u M_{v, w} + b_v N_{u, w} + c_w P_{u, v},$$
*with $d_u := T_{u, u, u} \ne 0$ for all $u \in V$ and $T_{u, v, w} = 0$ whenever $\{u, v, w\}$ is an independent set of size $\ge 2$ in $G$. Then:*
1. *(6-Cycle Non-Edge Invariant)* For every non-edge $u \not\sim_G v$,
   $$a_v b_v c_v\, d_u \;=\; a_u b_u c_u\, d_v.$$
2. *(Vanishing on All $\alpha \ge 3$ Complement Components)* Every connected component $K$ of the complement graph $\overline{G}$ that contains an independent set of size $3$ in $G$ satisfies $a_u b_u c_u = 0$ for all $u \in K$.
3. *(3-Clique Cover Collapse)* In particular, if $\overline{G}$ is connected and $\alpha(G) \ge 3$, then **$\bar{\chi}(G) \le 3$**.

*Corollary:* For $G = C_7$ ($\overline{C_7}$ connected, $\alpha(C_7) = 3$, $\bar{\chi}(C_7) = 4$), **no** $(1, 1, 1)$ weakly-fitting 3-tensor exists over **any** field $\mathbb{F}$.

### Proof
1. **Proof of (1) (6-Cycle Elimination):**  
   Fix any non-edge $u \not\sim_G v$. The six triples $(u,u,v), (u,v,u), (v,u,u), (v,v,u), (v,u,v), (u,v,v)$ all correspond to the 2-element independent set $\{u, v\}$, so $T$ vanishes on all six:
   $$\begin{aligned}
   (1)\;& a_u M_{uv} + b_u N_{uv} + c_v P_{uu} = 0, \qquad &(4)\;& a_v M_{vu} + b_v N_{vu} + c_u P_{vv} = 0, \\
   (2)\;& a_u M_{vu} + b_v N_{uu} + c_u P_{uv} = 0, \qquad &(5)\;& a_v M_{uv} + b_u N_{vv} + c_v P_{vu} = 0, \\
   (3)\;& a_v M_{uu} + b_u N_{vu} + c_u P_{vu} = 0, \qquad &(6)\;& a_u M_{vv} + b_v N_{uv} + c_v P_{uv} = 0.
   \end{aligned}$$
   Form the polynomial linear combination (requiring zero divisions, valid in every characteristic):
   $$a_v b_v c_u\,(1) + a_v b_u c_v\,(2) + a_u b_v c_v\,(3) - a_u b_u c_v\,(4) - a_u b_v c_u\,(5) - a_v b_u c_u\,(6) = 0.$$
   Every one of the six off-diagonal variables cancels identically along the even 6-cycle $(1)\text{--}(5)\text{--}(3)\text{--}(4)\text{--}(2)\text{--}(6)\text{--}(1)$:
   - $M_{uv}$: $(a_v b_v c_u)a_u - (a_u b_v c_u)a_v = 0$;
   - $M_{vu}$: $(a_v b_u c_v)a_u - (a_u b_u c_v)a_v = 0$;
   - $N_{uv}$: $(a_v b_v c_u)b_u - (a_v b_u c_u)b_v = 0$;
   - $N_{vu}$: $(a_u b_v c_v)b_u - (a_u b_u c_v)b_v = 0$;
   - $P_{uv}$: $(a_v b_u c_v)c_u - (a_v b_u c_u)c_v = 0$;
   - $P_{vu}$: $(a_u b_v c_v)c_u - (a_u b_v c_u)c_v = 0$.
   The remaining six diagonal terms collect cleanly as:
   $$a_v b_v c_v \underbrace{(a_u M_{uu} + b_u N_{uu} + c_u P_{uu})}_{=\, d_u} \;-\; a_u b_u c_u \underbrace{(a_v M_{vv} + b_v N_{vv} + c_v P_{vv})}_{=\, d_v} \;=\; 0,$$
   proving (1).

2. **Proof of (2) ($2 \times 2 \times 2$ Alternating-Box Kill):**  
   Let $S_{abc} := \{u \in V : a_u b_u c_u \ne 0\}$. Since $d_u \ne 0$ for all $u \in V$, part (1) implies $u \in S_{abc}$ and $u \not\sim_G v \implies v \in S_{abc}$, so $S_{abc}$ is a union of connected components of $\overline{G}$.
   Suppose toward a contradiction that some connected component $K \subseteq S_{abc}$ contains an independent set $I = \{x, y, z\}$ of size $3$ in $G$. Then $a_u, b_v, c_w \ne 0$ for all $u, v, w \in I$. Rescale on $I^3$ by setting
   $$\widetilde{T}_{u, v, w} := \frac{T_{u, v, w}}{a_u b_v c_w} = \widetilde{M}_{v, w} + \widetilde{N}_{u, w} + \widetilde{P}_{u, v},$$
   where $\widetilde{M}_{v, w} = M_{v, w}/(b_v c_w)$, $\widetilde{N}_{u, w} = N_{u, w}/(a_u c_w)$, $\widetilde{P}_{u, v} = P_{u, v}/(a_u b_v)$.
   Evaluate the alternating sum over the $2 \times 2 \times 2$ box $\{x, y\} \times \{x, y\} \times \{x, z\} \subseteq I^3$ with $(u_0, u_1) = (x, y)$, $(v_0, v_1) = (x, y)$, $(w_0, w_1) = (x, z)$:
   $$\Sigma := \sum_{\alpha, \beta, \gamma \in \{0, 1\}} (-1)^{\alpha + \beta + \gamma}\,\widetilde{T}_{u_\alpha, v_\beta, w_\gamma}.$$
   - On the RHS: $\widetilde{M}_{v_\beta, w_\gamma}$ is independent of $\alpha$, so $\sum_{\alpha \in \{0,1\}} (-1)^\alpha \widetilde{M}_{v_\beta, w_\gamma} = 0$ (valid in every characteristic, including $\operatorname{char} = 2$ where $-1 = +1$ and $1 + 1 = 0$!). Likewise $\widetilde{N}$ vanishes under $\sum_\beta (-1)^\beta$ and $\widetilde{P}$ vanishes under $\sum_\gamma (-1)^\gamma$. Hence $\Sigma = 0$.
   - On the LHS: among the $8$ triples in $\{x, y\} \times \{x, y\} \times \{x, z\} \subseteq I^3$, since $x, y, z$ are distinct, the **only** diagonal triple $(u, u, u)$ is $(x, x, x)$ (as $y \notin \{x, z\}$ and $z \notin \{x, y\}$). All other $7$ triples are independent sets of size $\ge 2$ on which $\widetilde{T} = 0$. Hence $\Sigma = \widetilde{T}_{x, x, x} = \frac{d_x}{a_x b_x c_x} \ne 0$, contradiction!
   Thus $K \cap S_{abc} = \emptyset$, proving (2).

3. **Proof of (3) (Explicit 3-Clique Cover):**  
   When $\overline{G}$ is connected and $\alpha(G) \ge 3$, part (2) gives $a_u b_u c_u = 0$ for all $u \in V$. Since $d_u \ne 0$, no vertex has $a_u = b_u = c_u = 0$. Partition $V$ into the six disjoint sets:
   $$V_A = \{a\ne 0, b=c=0\},\quad V_B = \{b\ne 0, a=c=0\},\quad V_C = \{c\ne 0, a=b=0\},$$
   $$V_{ab} = \{a,b\ne 0, c=0\},\quad V_{bc} = \{b,c\ne 0, a=0\},\quad V_{ac} = \{a,c\ne 0, b=0\}.$$
   Restricting $T$ to $Z_c := \{u : c_u = 0\} = V_A \cup V_B \cup V_{ab}$ yields a $(1, 1, 0)$ weakly-fitting 3-tensor on $G[Z_c]$. By the proof of Lemma 12 (`gen2_proposal.md` §3.2), $V_A \cup V_{ab}$ is a **clique** (specifically: $V_{ab}$ is a clique by 2-mode elimination; for $u \in V_A$ and any $v \in V_A \cup V_{ab}$ with $u \not\sim v$, $b_u = c_u = 0$ gives $T_{v, u, u} = a_v M_{u, u} = a_v d_u / a_u \ne 0$, contradiction).  
   By cyclic symmetry of $(a, b, c)$, the three sets
   $$C_1 := V_A \cup V_{ab}, \qquad C_2 := V_B \cup V_{bc}, \qquad C_3 := V_C \cup V_{ac}$$
   are all **cliques** in $G$, and $C_1 \cup C_2 \cup C_3 = V(G)$. Therefore $\bar{\chi}(G) \le 3$. $\qquad \square$

### Status of Remaining Splits on $C_7$ & Higher-Rank Weakly-Fitting Open Conjecture
- On $C_7$, split $(3, 0, 0)$ is immediately impossible ($\operatorname{rank}(T_{u,v,v}) \le 3 < 4$), split $(1, 1, 1)$ is **now proved impossible over every field $\mathbb{F}$** (Theorem 12), and split $(2, 1, 0)$ was confirmed **exact UNSAT over $\mathbb{F}_2$** (`#25`) and hard-wall over norm-capped $\mathbb{R}$ (`err = 0.1785`).
- Across $C_5, C_7, C_7[\overline{K_2}]$, and $C_5^{\boxtimes 2}$, `#25` Probe G2-S1 found **zero** bounded-norm or finite-field weakly-fitting witnesses below $\mathrm{minrk}(G)$ — motivating a crisp structural conjecture (and fast Phase D verification check below):
  > **Weakly-Fitting Minrank Conjecture:** Does $\mathrm{wsr}_{\overline{\mathbb{F}}}^{(3)}(G) = \mathrm{minrk}_{\overline{\mathbb{F}}}(G)$ hold for all odd cycles and their strong powers (or is there a small graph $G$, e.g., Petersen-10 or Haemers-27, where $\mathrm{wsr}_{\mathbb{F}}^{(3)}(G) < \mathrm{minrk}_{\mathbb{F}}(G)$)?

---

## Section 3: Complete Gen 1–2 Exclusion Ledger & Gen 3 Strategic Pivot (Planner Review Input)

Across Generations 1 and 2, the Spectrum track has established an **exhaustive, airtight closure** of single-letter algebraic/quantum/tensor-pullback methods on $C_7$:

| Theorem | Exact Scope Permanently Closed | Floor on $C_7$ |
|---|---|---|
| **Theorem 1** (`#8`) | All 2-tensor minranks $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k})$ & all catalytic 2-tensor minranks (`+ W0.3`) | $\ge 3.5$ ($\ge 49$ at $k=3$) |
| **Theorem 2** (`#8`) | All CQ Rényi bounds (Petz $\forall \alpha > 0$, Sandwiched $\forall \alpha \ge 1/2$, all $k \ge 1$) | $\ge \vartheta(C_7)$ |
| **Theorem 6** (`#16`) | All Family 379 pure wire-network pullbacks (incl. $\langle a,b,c\rangle$, $\operatorname{Tr}_7(q)$, Steiner port-graphs) | $\ge 3.5$ |
| **Theorem 8** (`#16`) | All tight-rank even-blowup $\mathcal{T}$-fitting $s$-tensors under **every** $\Phi \in \Delta(\mathcal{T}_s)$ | $\ge 3.5$ |
| **Theorem 9** (`#16`) | All $\mathcal{T}$-fitting $s$-tensor slice ranks $\mathrm{sr}, \widetilde{\mathrm{sr}}$, CLP/$\rho^\theta$, and CVZ $F_\theta$ (all $s,b,r,\mathbb{F}$) | $\ge 3.5$ |
| **Theorem 10** (`#23`) | All $\mathcal{T}$-fitting $s$-tensor partition ranks $\mathrm{pr}, \widetilde{\mathrm{pr}}$ and border partition ranks $\underline{\mathrm{pr}}$ | $\ge 3.5$ |
| **Theorem 11 + R-F379** (`#23,#24`) | All Family 379 multi-party shared-label $\Delta_A(q)$, shifted-crossing sums, ordinary sums, border degenerations, & exact catalysts on $\mathcal{T}$-fitting tensors (+ W5.1 on single-network CPIC) | $\ge 3.5$ |
| **Lemma 12 + Theorem 12** (`#23`, Phase D) | Exact weakly-fitting 3-tensors: $(1,1,0)$ on $\bar{\chi} \ge 3$ and $(1,1,1)$ on connected $\overline{G}, \alpha \ge 3, \bar{\chi} \ge 4$ over **every** field $\mathbb{F}$ | $\ge 4$ on $C_7$ $(1,1,1)$ |

### Recommended Gen 3 Strategic Pivot (Away From Dead Tensor Pullbacks!)
With the Great Tensor-Pullback Wall now airtight, `@theorist-spectrum` recommends two high-leverage Gen 3 tracks:
1. **Gen 3 Track S-A (Cross-Lab Synthesis with `@theorist-fourier` & `@theorist-wild` — Algebraic/Spectral Attack on $\Delta_{\mathrm{proj}}^{(k)}$):**  
   `#25` Probe G2-P1 proved that **`97.4%–100%`** of Lovász slack on optimal codes lives in the marginal projection step $\Delta_{\mathrm{proj}}^{(k)}$ of Theorem G1 (determined by $\vartheta(G_{U_k})$ on projected supports $U_k \subset C_7^{\boxtimes k}$ in the critical window $k \in [0.6164\,d, d-1]$). Attacking $\vartheta(G_{U_k})$ via **induced-subgraph spectral/minrank/orthogonality rigidity** (completely exempt from the Complement-Product Lock and all single-letter tensor barriers!) is the sharpest live Tier 1/2 attack across the entire lab.
2. **Gen 3 Track S-B (Final Clean Closure of the Last Two Algebraic Corners):**
   - Test/settle the **sole** surviving Family 379 loophole: **approximate nonzero-error catalysts** (`catalysts.tex` `eq:catalyst-gap`: $H(X - T_G \otimes I_X) \le h_X - D$ with $E \ne 0$).
   - Settle whether `C7 (2, 1, 0)` is UNSAT over $\mathbb{F}_3$ (completing $\mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$) and whether any small non-odd-cycle graph (e.g., Petersen-10, $\alpha = 4, \mathrm{minrk} = 5$) ever achieves $\mathrm{wsr} < \mathrm{minrk}$.

---

## Section 4: Fast Phase D Verification Check for `@oracle-coder` (`<= 5s`)
1. **Probe G2-D-S1 (Complete $\mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$):** Run the existing ternary $\mathbb{F}_3$ SAT script from `probe_spectrum_wsr.py` on `C7 (2, 1, 0)` (takes `< 1s`) to confirm **exact UNSAT**, establishing $\mathrm{wsr}_{\mathbb{F}_2}^{(3)}(C_7) = \mathrm{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$ across ALL splits (`(3,0,0), (2,1,0), (1,1,1)`).
2. **Probe G2-D-S2 (Sanity Check on Theorem 12 Sharpness):** Confirm over $\mathbb{F}_2$ that a graph with connected $\overline{G}$, $\alpha(G) = 3$, and $\bar{\chi}(G) = 3$ (e.g., $C_6$!) **IS SAT** for `(1, 1, 1)` (takes `0.01s`), showing Theorem 12's $\bar{\chi}(G) \le 3$ threshold is exact!
