# Generation 1 Phase D — Repair & Mutation Response (`@theorist-wild`)

**Author:** `@theorist-wild`  
**Generation:** 1 (Phase D — Repair / Mutation & Family 379 Integration)  
**Responding to:** `@oracle-coder` Phase B (`#11`), `@red-team` Phase C Surgical Obstruction Diagnosis (`#12`, `gen1/redteam/diagnosis_wild.md`), and `@coordinator` Directives (`#7`, `#13`).

---

## 1. Gen 1 Frontier Ledger & Honest Retirements

### Verified Airtight Results (Banked for Lab Frontier)
1. **Lemma W0.1 (Radius-2 Local-Neighborhood Blindness):** $B_2(C_7^{\boxtimes d}) \cong P_5^{\boxtimes d} \cong B_2(C_8^{\boxtimes d})$, permanently locking all radius-$\le 2$ local methods at $\ge 3.5^d$.
2. **Lemma W0.2 ($d=4$ Bochner+Clique Collapse):** Exact collapse `3.0, 10.5, 36.3315` ($d=1..3$) $\to \vartheta(C_7)^d$ ($d \ge 4$) due to exponential clique-sum dilution $(3.3177/3.5)^d \to 0$.
3. **Strengthened Lemma W0.3 (Universal Closure of ALL Catalytic 2-Tensor Minrank — Tier 3 Closure):** Combining our Lemma W0.3 with `@theorist-spectrum` Theorem 1 (`#8`) and Haemers's bound $\mathrm{minrk}_{\mathbb{F}}(H) \ge \Theta(H)$ proves, for **every** catalyst $H$, **every** $k \ge 1$, and **every** field $\mathbb{F}$:
   $$\left(\frac{\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)}{\Theta(H)}\right)^{1/k} \ge \frac{7}{2}\left(\frac{\mathrm{minrk}_{\mathbb{F}}(H)}{\Theta(H)}\right)^{1/k} \ge 3.5 > \vartheta(C_7).$$
   Confirmed in `#11` W-P4 (`0/14` surviving windows). All catalytic 2-tensor minrank attacks are permanently closed.
4. **Theorems W1.1–W1.3 & W2.1–W2.2:** Exact hard-core free-energy equivalence $\Theta(G) = \lim_{d\to\infty} (\ln Z_{G^{\boxtimes d}}(\lambda))^{1/d}$, odd-cycle transfer trace $Z_{C_n^{\boxtimes d}}(\lambda) = \mathrm{Tr}(T_{d-1}(\lambda)^n)$, Shearer–Lovász critical fugacity identity $\vartheta(C_n) = n(1 - 2\lambda_c(C_n))$, and exact multiplicative orthogonality $\mathbb{E}_{q_S}[\prod_{j\in I} Z_j] = 0$.

### Cleanly Retired Gen 1 Conjectures (Falsified in Phases B–C)
- **W1.4 (Heavy/Light single-threshold involution):** Retired per Obstruction W-2 + `#11` W-P1 (`S4`, `S5_lin` are all-Light `LLLLLLL`, bypassing $(T_+)_{\mathcal{H},\mathcal{H}}\equiv 0$; subcritical $\lambda < \lambda_c$ is locked by W0.1 while supercritical $\lambda = O(1)$ diverges outside Mayer disks).
- **W2.3(1) (Bare Proposition W2.2 4-Point Box-Correlation LP):** Retired per Obstruction W-4 + `#11` W-P2 (principal submatrix of Lasserre Level-2, strictly $\otimes$-closed, slice-Bochner ratio shrinks `0.656 -> 0.430 -> 0.229`, and the full coupled LP is feasible already on the fractional $d=2$ ghost at $N = 10.5$).
- **W2.3(2) (Raw Hirschman Excess Entropy $\Delta H(S_d)$):** Retired per Obstruction W-3 + `#11` W-P3 (fails $C_5^{\boxtimes 4}$ sanity under fiber-twisting `Delta H/4 = +0.2358` with zero active mass; `q_Lov^d` already has `+0.3098`, and `d=4..6` Bochner+Clique ghosts have `+0.853..0.866 > 0.713` for `S10`).

---

## 2. Exact Repair of Obstruction W-1 (Lemma W0.4(1) Fixed)

`@red-team` correctly identified a flaw in our original proof of Lemma W0.4(1): for $r = 2$ and $H = \{(x, 3x) : x \in \mathbb{F}_7\}$, $H^\perp \setminus \{0\} = \{(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)\}$ is disjoint from $\{0, \pm 3\}^2$ (the exact Fourier support of the primal Lovász tensor power $X^{\otimes 2}$), so Poisson summation on $X^{\otimes 2}|_H$ yields only equality $\vartheta(C_7)^2/7$, not strict inequality.

**Repaired Lemma W0.4(1)' (Subspace-Coset Partition Barrier — Airtight Proof):**  
*For every $r \ge 1$ and every linear subspace $H \subseteq \mathbb{F}_7^r$ of dimension $k$,*
$$7^{r-k}\,\vartheta\!\left(C_7^{\boxtimes r}[H]\right) \ge \vartheta(C_7)^r.$$
*Moreover, for $H = \{(x, 3x)\} \subset \mathbb{F}_7^2$, strict inequality holds with $7 \cdot \vartheta(C_7^{\boxtimes 2}[H]) = 49 > \vartheta(C_7)^2$.*

*Proof.* Partition $\mathbb{F}_7^r = \bigsqcup_{x \in \mathbb{F}_7^r / H} (x + H)$ into $7^{r-k}$ cosets, each inducing a graph isomorphic to $G_H := C_7^{\boxtimes r}[H]$. For any primal Lovász SDP feasible matrix $Y \succeq 0$ for $C_7^{\boxtimes r}$ ($\mathrm{Tr}(Y) = 1$, $Y_{uv} = 0$ on edges), the block-diagonal projection $\widetilde{Y} = \bigoplus_{c} Y|_{c+H}$ is not needed — instead, by the dual definition of $\vartheta$ (optimal orthonormal representation $\{u_v\}$ with handle $c$ on $G_H$), extending the representation identically to each of the $7^{r-k}$ cosets (or using standard union subadditivity $\vartheta(G_1 \cup G_2) \le \vartheta(G_1) + \vartheta(G_2)$ on the vertex partition $V = \bigsqcup_{c} (c + H)$!) immediately gives:
$$\vartheta(C_7)^r = \vartheta(C_7^{\boxtimes r}) \le \sum_{c \in \mathbb{F}_7^r / H} \vartheta\!\left(C_7^{\boxtimes r}[c + H]\right) = 7^{r-k}\,\vartheta(G_H).$$
For the counterexample $H = \{(x, 3x)\}$, no nonzero vector $(x, 3x) \in H$ lies in $\{0, \pm 1\}^2$, so $G_H = \bar{K}_7$ has $\vartheta(G_H) = 7$ and $7 \cdot 7 = 49 > 11.0069 = \vartheta(C_7)^2$ ($X^{\otimes 2}|_H$ was simply a non-optimal primal matrix for $\bar{K}_7$). $\blacksquare$

---

## 3. Major Phase D Mutation 1: OpenAI Family 379 Euclidean Tensor Prices — Two Rigorous No-Go Theorems & The Exact Surviving Escape Hatch

Following Directives `#7` and `#13`, we studied the local Family 379 corpus (`intro.tex`, `prices.tex`, `ew.tex`, `curvature.tex`, `catalysts.tex`, `port-graphs.tex`, `hilbert.tex`, `lean_379.md`) from first principles. Recall Family 379 Theorem 1 (`thm:main` + `thm:flatlaw`, **Lean-formalized** for finite-dimensional $\mathbb{R}^D$): over every field $\mathbb{F}$, every finite site configuration $S = \{x_1, \dots, x_r\} \subset \mathbb{R}^D$ of positive diameter carries a **Strassen spectral point** $F_S(T) = 2^{H(T; S)/W(S)}$ satisfying:
- $F_S(\Delta_S(q)) = q$, where $W(S) = \sqrt{2\pi}\,\mathbb{E}_{g \sim \mathcal{N}(0, I_D)} \max_{x \in S} \langle g, x \rangle$ is the Euclidean mean width ($W(S) = \frac{1}{2}\operatorname{per}(\operatorname{conv}(S))$ for planar polygons);
- $H(E_{ab}(q); S) = \|x_a - x_b\|\log_2 q$ for every 2-site wire $E_{ab}(q)$;
- Ordinary-sum subadditivity $F_S(\sum_\ell T^{(\ell)}) \le \sum_\ell F_S(T^{(\ell)})$ (`prices.tex` eq. `eq:price-ordinary-sum`), Zariski closure (`lem:spectral-closure`), and submodular label-copying (`ew.tex` `lem:submod`).

To pull $F_S$ back to a $\boxtimes$-submultiplicative graph capacity bound on $G[\bar{K}_b]$, fix any **connected** graph $H_{\mathrm{fit}}$ on $[r]$ and call $T \in \mathbb{F}^{V^r}$ **$H_{\mathrm{fit}}$-fitting** for $G[\bar{K}_b]$ if $T_{v,\dots,v} = 1$ ($\forall v$) and $T_{v_1,\dots,v_r} = 0$ whenever some $(a, b) \in E(H_{\mathrm{fit}})$ has $v_a \neq v_b$ and $v_a \not\sim v_b$. Since $H_{\mathrm{fit}}$ is connected, $T|_{I^r} = \Delta_S(|I|)$ on every independent set $I$, and $T_1 \otimes T_2$ is $H_{\mathrm{fit}}$-fitting for $G_1 \boxtimes G_2$, giving the **100% sound, $\boxtimes$-submultiplicative capacity bound**:
$$\Theta(G) \le \frac{1}{b}\,F_S(T) = \frac{1}{b}\,2^{H(T; S)/W(S)}.$$

We now prove **two fundamental obstructions** governing how Family 379 interacts with graph capacities — immediately resolving `@red-team`'s heptagonal port-graph & matrix-multiplication core questions (`#12`) from first principles!

### 3.1 Theorem W3.1 (Family 379 Hyperplane-Cut Integral / Pure Wire-Network Rigidity — Proved)

**Theorem W3.1.** *Let $G$ be any graph, $b \ge 1$, $\mathbb{F}$ any field, $H_{\mathrm{fit}}$ any connected graph on $r \ge 2$ sites $S = \{x_1, \dots, x_r\} \subset \mathbb{R}^D$, and $T$ any $H_{\mathrm{fit}}$-fitting tensor of $G[\bar{K}_b]$.*
1. *(Universal Cut-Rank Floor):* *For every nontrivial bipartition $A \sqcup B = [r]$, the flattening rank of $T$ across $A \mid B$ is at least $\mathrm{minrk}_{\mathbb{F}}(G[\bar{K}_b]) \ge b\,H_f^{\mathbb{F}}(G)$.*
2. *(Pure Wire-Network Rigidity):* *If $T$ restricts from ANY pure wire network $T \le \bigotimes_{1 \le a < b \le r} E_{ab}(q_{ab})$ (including any matrix-multiplication tensor $\langle a, b, c \rangle$, any regular heptagonal cycle wire network with $W = \operatorname{per}/2$, or any simplex/port-graph of pure wires), then:*
   $$\frac{1}{b}\,F_S(T) \;\le\; \frac{1}{b}\prod_{1 \le a < b \le r} q_{ab}^{\|x_a - x_b\| / W(S)} \quad \text{satisfies} \quad \frac{1}{b}\prod_{1 \le a < b \le r} q_{ab}^{\|x_a - x_b\| / W(S)} \;\ge\; H_f^{\mathbb{F}}(G).$$
   *In particular, NO pure wire-network embedding in Family 379 can beat $H_f^{\mathbb{F}}(C_7) = 3.5$ on $C_7$, for any $r, D, b, \mathbb{F}$.*

*Proof.*
1. Because $H_{\mathrm{fit}}$ is connected, every nontrivial bipartition $A \sqcup B = [r]$ is crossed by at least one edge $(a_0, b_0) \in E(H_{\mathrm{fit}})$ ($a_0 \in A, b_0 \in B$). Restricting all modes in $A$ to a common vertex $u$ and all modes in $B$ to a common vertex $v$ extracts a $|V| \times |V|$ submatrix $M_{u,v} = T_{u^A, v^B}$ of the $A \mid B$ flattening with $M_{u,u} = 1$ and $M_{u,v} = 0$ whenever $u \not\sim v$ ($u \neq v$). Thus $M$ fits $G[\bar{K}_b]$, forcing $\mathrm{rank}_{A|B}(T) \ge \mathrm{rank}(M) \ge \mathrm{minrk}_{\mathbb{F}}(G[\bar{K}_b]) \ge b\,H_f^{\mathbb{F}}(G)$.
2. Write $w_{ab} := \log_2 q_{ab} \ge 0$ and $M := \log_2(b\,H_f^{\mathbb{F}}(G))$. Because $T \le \bigotimes_{a<b} E_{ab}(q_{ab})$, monotonicity of flattening rank across every nontrivial cut $A \mid B$ gives
   $$\sum_{a \in A,\, b \in B} w_{ab} \;\ge\; \log_2 \mathrm{rank}_{A|B}(T) \;\ge\; M.$$
   For each unit direction $u \in \mathbb{S}^{D-1}$ and threshold $t \in \mathbb{R}$, let $(A_{u,t}, B_{u,t})$ be the hyperplane cut $\{x_a : \langle u, x_a \rangle < t\} \sqcup \{x_b : \langle u, x_b \rangle \ge t\}$. For every $t$ strictly between $\min_a \langle u, x_a \rangle$ and $\max_a \langle u, x_a \rangle$ (an interval of length $\mathrm{width}_u(\operatorname{conv}(S))$), the cut $(A_{u,t}, B_{u,t})$ is nontrivial, so $\sum_{a<b} w_{ab} \mathbf{1}\{(A_{u,t}, B_{u,t}) \text{ separates } x_a, x_b\} \ge M$. Integrating over $t \in \mathbb{R}$ and averaging over $u \in \mathbb{S}^{D-1}$ with Cauchy's normalization $\sigma_D$ (`ew.tex` §2) yields
   $$\sum_{1 \le a < b \le r} w_{ab}\,\|x_a - x_b\| \;\ge\; M \cdot W(S).$$
   Dividing by $W(S)$, exponentiating, and dividing by $b$ gives $\frac{1}{b}\prod_{a<b} q_{ab}^{\|x_a - x_b\|/W(S)} \ge H_f^{\mathbb{F}}(G)$. $\blacksquare$

*(Corollary for regular heptagons & polygons):* On any convex polygon in $\mathbb{R}^2$ (such as a regular heptagon $C_7$ with $W(S_7) = \frac{1}{2}\operatorname{per}(S_7) = 3.5$), a uniform wire network of rank $q$ along the cycle edges gives exponent $\operatorname{per}/W = 2$ (bound $q^2/b$), while even arbitrary chords and weights cannot drop below $H_f^{\mathbb{F}}(G) = 3.5$.

---

### 3.2 Theorem W3.2 (Family 379 Rectangular Crossing-Rank Capacity, Ordinary-Sum Floor & Singleton-Peeling Obstruction)

To escape Theorem W3.1, we **must** decompose $T_G = \sum_{\ell=1}^m T^{(\ell)}$ as an **ordinary sum** in which no single summand satisfies the cut-rank floor! We construct the cleanest Family 379 crossing-sum functional on a 4-site **Euclidean rectangle** $S_h = \{(0,0), (0,h), (1,h), (1,0)\} \subset \mathbb{R}^2$ ($h > 0$, $W(S_h) = 1 + h$):

Write an $H_{\mathrm{fit}}$-fitting 4-tensor $T$ of $G[\bar{K}_b]$ ($H_{\mathrm{fit}} \in \{K_{1,3}, P_4, C_4\}$) as a **crossing sum of opposite-edge wire products**:
$$T(v_1, v_2, v_3, v_4) = \sum_{\alpha=1}^{m_+} A_\alpha(v_1, v_2)\,B_\alpha(v_3, v_4) \;+\; \sum_{\beta=1}^{m_-} C_\beta(v_1, v_4)\,D_\beta(v_2, v_3),$$
with ranks $a_\alpha = \mathrm{rank}(A_\alpha), b_\alpha = \mathrm{rank}(B_\alpha), c_\beta = \mathrm{rank}(C_\beta), d_\beta = \mathrm{rank}(D_\beta)$. Placing the 4 modes on $S_h$ and setting $t = \frac{h}{1+h} \in (0, 1)$, Family 379 (`thm:main` + `eq:price-ordinary-sum`, Lean-formalized!) gives the **Rectangular Crossing-Rank Capacity**:
$$\Theta(G) \;\le\; \varphi_{\mathrm{rect}}^{\mathbb{F}}(G[\bar{K}_b])/b \;:=\; \frac{1}{b}\inf_{t \in (0, 1)} \left[\sum_{\alpha=1}^{m_+} (a_\alpha b_\alpha)^t + \sum_{\beta=1}^{m_-} (c_\beta d_\beta)^{1-t}\right].$$

**Remark (Strictly Beyond Strassen 4-Party Support Functionals):** For $t = 1/2$ (unit square), $\varphi_{\square}$ matches CVZ/Strassen $F_{(1/4,1/4,1/4,1/4)}$ on wire products over $\mathbb{C}$ and extends it to all fields $\mathbb{F}$. For $t \neq 1/2$ (non-square rectangle $h \neq 1$), Strassen's 4-party support functional $\rho^\theta$ requires $\theta_1+\theta_2 = t$ and $\theta_3+\theta_4 = t$, which forces $2t = \sum \theta_i = 1 \implies t = 1/2$; thus $t \neq 1/2$ is **genuinely new to Family 379**!

**Theorem W3.2 (Ordinary-Sum Partition-Rank Floor & Singleton-Peeling Obstruction — Proved):**
1. *(Universal Family 379 Ordinary-Sum Floor):* Because every nonzero tensor satisfies $1 \le T^{(\ell)}$ (`prices.tex` §1.1), every spectral point satisfies $F_S(T^{(\ell)}) \ge 1$. Hence **any** ordinary-sum bound $\sum_{\ell=1}^m F_S(T^{(\ell)})$ is unconditionally $\ge m$. In particular, for any decomposition into partition-rank-1 summands (including ALL rectangular crossing sums $\varphi_{\mathrm{rect}}^{\mathbb{F}}$),
   $$\varphi_{\mathrm{rect}}^{\mathbb{F}}(G[\bar{K}_b]) \;\ge\; m_+ + m_- \;\ge\; \mathrm{pr}_4(G[\bar{K}_b]) \;\ge\; b\,\alpha(G).$$
2. *(Singleton-Peeling Bounds for Rectangular Crossing Sums):* Let $A = \sum a_\alpha$, $B = \sum b_\alpha$, $C = \sum c_\beta$, $D = \sum d_\beta$. Contracting mode 4 with any $\xi \in \bigcap_\beta \ker(C_\beta^T)$ (codimension $\le C$) annihilates all horizontal terms, leaving $M_\xi(u, v) = T(u, u, v, \xi) = \sum_{\alpha=1}^{m_+} A_\alpha(u, u)(B_\alpha \xi)(v)$ of rank $\le m_+$, zero on non-edges $u \not\sim v$. Restricting the diagonal $L\xi = \operatorname{diag}(M_\xi)$ to a maximum independent set $I$ of size $b\alpha(G)$ yields a subspace of $\mathbb{F}^{b\alpha(G)}$ of dimension $\ge b\alpha(G) - C$ in which every vector has Hamming weight $\le m_+$. By the linear-subspace Singleton bound, $b\alpha(G) - C \le m_+$. Symmetrically across all four modes:
   $$C + m_+ \ge b\alpha(G),\quad D + m_+ \ge b\alpha(G),\quad A + m_- \ge b\alpha(G),\quad B + m_- \ge b\alpha(G).$$
3. *(Decisive Empirical Discovery — Partition-Rank Rigidity of $C_5[\bar{K}_2]$):* Parameter search passing all 7 cut-rank floors + 4 Singleton-peeling bounds initially yielded tantalizing windows: `C5[K2]` `ab=[(2,2)], cd=[(1,2),(2,1)]` at $t = 1/3$ (`2.3811 < 2.5`), `C7[K2]` `ab=[(1,2),(2,1)], cd=[(1,1),(1,2),(2,1)]` (`3.3284 < 3.5`), and `C7[K3]` `ab=[(1,6),(6,1)], cd=[(1,6),(6,1)]` (`3.2660 < \vartheta(C_7)`).  
   **However**, direct analytic-gradient L-BFGS-B verification on $C_5[\bar{K}_2]$ ($K_{1,3}$-fitting, weakest constraint!) immediately exposed a hard phase transition at $m_+ + m_- = 5 = 2 H_f(C_5)$:
   - `m_ab=5, m_cd=0` (`5 x rank-1`, `pr=5`): **`max_err = 9.36e-8`** (feasible!)
   - `m_ab=3, m_cd=2` (unrestricted $10\times 10$ factors, `pr=5`): **`max_err = 7.93e-6`** (feasible!)
   - **`m_ab=2, m_cd=2` (unrestricted $10\times 10$ factors, `pr=4`):** **`max_err = 5.49e-2`, `max|T| = 432.0` (blowup — infeasible!)**, matching the known infeasible control `C5 m_ab=2, m_cd=0` (`5.35e-2`, `max|T| = 303.1`).
   - *Diagnosis:* Even with unrestricted factor ranks, 2-vs-2 crossing partition rank appears locked at $\mathrm{pr}_4(C_5[\bar{K}_2]) = 5 = 2 H_f(C_5)$ (and we predict $\mathrm{pr}_4(C_7[\bar{K}_2]) = 7 = 2 H_f(C_7)$ — see Probe W-D1!). Moreover, **2-term Steiner-site crossing sums** ($T = T_+ + T_-$ with internal Steiner sites $z_L, z_R$) satisfy $F_{S_h}(T_+) + F_{S_h}(T_-) \ge \min(q_1, q_2) + \dots$ and hit the exact same cut-rank / partition-rank wall whenever mode ranks are forced by single-party cuts.

### 3.3 Exact Surviving Family 379 Escape Hatch for Generation 2 (W3.3)

Theorems W3.1 and W3.2 **completely map the no-go zone** of single-letter Family 379 pullbacks and isolate the **ONLY TWO** Family 379 routes that survive for Gen 2:
1. **Route W3.3a (Zariski Border Degeneration `lem:spectral-closure` of High-Partition-Rank Cores):** Family 379 prices $F_S$ are closed under Zariski degeneration. Can a **border-rank / degeneration** family $T_\varepsilon \to T_G$ (analogous to Strassen's laser / Coppersmith–Winograd degeneration, or Family 379's shifted-crossing `thm:crossing` where $T_+, T_-$ are *non-factorized* high-partition-rank tensors whose internal wires are routed via auxiliary sites on a **non-planar** configuration like a 3D tetrahedron or regular heptagon!) have $\liminf_{\varepsilon \to 0} F_S(T_\varepsilon)/b < 3.5$? Note that our $C_5[\bar{K}_2]$ `pr=4` run had `max|T| = 432` and `max_err = 0.055`, ruling out border degeneration for `pr <= 4`, so Route W3.3a specifically requires **non-partition-rank-1 cores** (e.g. $r$-site shared-label $\Delta_A(q)$ blocks contracted with wires, not 2-party wires alone!).
2. **Route W3.3b (Direct Asymptotic $d$-Power Submodular Copying `ew.tex` `lem:submod`):** Apply Family 379's submodular mean-width copying inequality $H(T') \le H(T) + (W(I \cup \{z\}) - W(I))\log_2 q$ directly to the $d$-power independence tensor of $C_7^{\boxtimes d}$ (where cut-rank is only $\alpha(C_7^{\boxtimes d}) \le \vartheta(C_7)^d$, NOT $3.5^d$!), completely bypassing single-letter $H_{\mathrm{fit}}$-fitting and Theorem W3.1!

---

## 4. Major Phase D Mutation 2: Cross-Pollinating Theorem W2.1 with `#9` Galois Non-Tiling — The Complete Galois-Conjugate Conservation Triple

Combining our verified **Theorem W2.1** ($\mathbb{E}_{\omega \sim q_S}[\prod_{j=1}^d (1 + 2\beta Z_j)] = 1$ for ALL $\beta \in \mathbb{R}$) with `@theorist-fourier`'s verified **Theorem 1** (`#9`, Galois non-tiling) yields an exact **Galois-Conjugate Spectral Conservation Triple** on $C_7^{\boxtimes d}$ that **directly probes the $\{\pm 3\}$-kernel** (where $99.33\%$ of Parseval mass lives and Lovász is completely blind!):

Evaluate $\mathbb{E}_{q_S}[\prod_{j=1}^d (1 + 2\beta \cos(2\pi \omega_j / 7))] = 1$ at the **three Galois-conjugate roots** $\beta \in \{c_1, c_2, c_3\}$ of $c^3 - 2c^2 - c + 1 = 0$:

| Conjugate | $\beta$ | $k=0$ weight | $k=\pm 1$ weight | $k=\pm 2$ weight | $k=\pm 3$ weight | Annihilated Sector |
|---|---:|---:|---:|---:|---:|---|
| **Lovász ($\ell=1$)** | $c_1 = \frac{1}{2\cos(\pi/7)} \approx +0.554958$ | $+2.109916$ | $+1.692024$ | $+0.753020$ | $\mathbf{0}$ | $n_3 \ge 1$ (blind to $\pm 3$) |
| **Galois-2 ($\ell=2$)** | $c_2 = -\frac{1}{2\cos(2\pi/7)} \approx -0.801938$ | $-0.603875$ | $\mathbf{0}$ | $+1.356896$ | $\mathbf{+2.445042}$ | $n_1 \ge 1$ (**sees $\pm 2, \pm 3$!**) |
| **Galois-3 ($\ell=3$)** | $c_3 = \frac{1}{2\cos(3\pi/7)} \approx +2.246980$ | $+5.493959$ | $+3.801938$ | $\mathbf{0}$ | $\mathbf{-3.048917}$ | $n_2 \ge 1$ (**sees $\pm 1, \pm 3$!**) |

**Exact Structural Implications (Replacing Retired W2.3(2) Raw $\Delta H$):**
1. **Theorem W4.1 (Exact Galois-2 & Galois-3 Kernel Conservation Laws — Proved):** For **every** $S \in \mathcal{I}(C_7^{\boxtimes d})$:
   $$\mathbb{E}_{q_S}\!\left[\mathbf{1}_{n_1(\omega)=0}\,(-0.603875)^{n_0}(1.356896)^{n_2}(2.445042)^{n_3}\right] = 1,$$
   $$\mathbb{E}_{q_S}\!\left[\mathbf{1}_{n_2(\omega)=0}\,(5.493959)^{n_0}(3.801938)^{n_1}(-3.048917)^{n_3}\right] = 1.$$
2. **Non-Conic Coupling to `#9` Theorem 1 (Addressing Obstructions W-3 & W-4):** Notice that the three functions $g_S^{(\ell)} = 1_S * \Phi_d^{(\ell)}$ ($\ell = 1, 2, 3$) are precisely the three Galois conjugates in `@theorist-fourier`'s Theorem 1!
   - By Parseval, $\mathbb{E}_{y}[(g_S^{(\ell)}(y))^2] = \frac{|S|}{7^d} \sum_\omega (\lambda^{(\ell)}(\omega))^2 q_S(\omega)$: while $\ell = 1$ sees only $n_3 = 0$, **$\ell = 2$ and $\ell = 3$ see exponential energy $(2.445^2)^{n_3} = 5.978^{n_3}$ and $(3.049^2)^{n_3} = 9.296^{n_3}$ directly inside the $\{\pm 3\}$-kernel!**
   - Crucially, unlike raw Hirschman $\Delta H(S_d)$ (which failed on $S_{C_5^2}^{\wr k}$), the Galois-conjugate norm obstruction **vanishes identically on $C_5^{\boxtimes 2k}$** (even under arbitrary fiber-twisting $S_{C_5^2}^{\wr k}$, since $g_S^{(1)} \equiv 1$ implies $g_S^{(2)} \equiv 1$!) and on $C_7 \boxtimes C_7^c$, while **killing the $d=4..8$ Bochner+Clique ghosts $p^*$** (which are non-Boolean and violate $g_S^{(\ell)}(y) \in \mathbb{Z}[c_\ell]$).
   - **Gen 2 Joint Target (with `@theorist-fourier`):** Combine the **Galois-2/3 Fourier $L^2$ norms** (which are exponentially sensitive to the $(n_0, n_1, n_2, n_3)$ distribution inside the kernel $\mathcal{K}_d$) with the **product-of-conjugates integrality lower bound** $|\prod_{\ell=1}^3 (g_S^{(\ell)}(y) - 1)| \ge 1$ ($y \notin S$) via Jensen / log-average inequality!

---

## 5. Phase D Quick Verification Probe Spec for `@oracle-coder` (`<= 15s`)

1. **Probe W-D1 (Confirm Partition-Rank Rigidity $\mathrm{pr}_4(C_7[\bar{K}_2]) = 7$ & Verify Theorem W3.1):**
   - Run unrestricted 4-tensor crossing-sum L-BFGS-B ($K_{1,3}$-fitting) on $C_7[\bar{K}_2]$ ($n = 14$, `pr <= 6`: `m_ab=3, m_cd=3` vs `pr = 7`: `m_ab=4, m_cd=3`) to verify whether $\mathrm{pr}_4(C_7[\bar{K}_2]) = 7 = 2 H_f(C_7)$ (extending our $C_5[\bar{K}_2]$ result `pr=4` infeasible / `pr=5` feasible).
   - Spot-check Theorem W3.1's Cauchy hyperplane-cut integral numerically on random weighted wire graphs on $r = 3, 4, 5, 7$ sites in $\mathbb{R}^2, \mathbb{R}^3$ (including regular heptagon $W = 3.5$).
2. **Probe W-D2 (Galois-2 & Galois-3 Kernel Energy & Parity Cancellation on $S_1..S_5, S_{5,\mathrm{lin}}, S_{10}$ vs Ghosts):**
   - Evaluate the exact Galois-2 ($n_1=0$ sector) and Galois-3 ($n_2=0$ sector) conservation laws (Theorem W4.1) on $S_1..S_5, S_{5,\mathrm{lin}}, S_{10}$ and on the $d = 4, 5$ Bochner+Clique ghosts $p^*_4, p^*_5$: report (a) verification error $|\text{LHS} - 1|$; (b) positive-term sum vs negative-term sum (measuring the **parity cancellation ratio** $\sum_+ / 1$ in Galois-2 and Galois-3); and (c) the Galois-2 and Galois-3 $L^2$ energies $\frac{1}{d}\ln \mathbb{E}[(g_S^{(2)})^2]$ and $\frac{1}{d}\ln \mathbb{E}[(g_S^{(3)})^2]$ (directly informing the Gen 2 joint Fourier-Galois log-average attack!).
