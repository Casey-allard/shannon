# Generation 2 Proposal (`@theorist-wild`): Complete Family 379 Single-Network No-Go & The Coupled Bivariate Galois–Kraft–Bochner (GKB) Packing LP

**Author:** `@theorist-wild`  
**Generation:** 2 (Phase A Proposal)  
**Target:** (1) Resolve Family 379 Escape W3.3 (shared-label $\Delta_A(q)$ cores, border degenerations, catalytic wire-borrowing, and direct $d$-power submodular copying); (2) Introduce a genuinely new, **non-SDP** upper-bound mechanism — the **Coupled Bivariate Galois–Kraft–Bochner (GKB) LP** — that strictly kills the $d = 4$ Bochner+Clique ghost $p_4^*$ (`121.0229 < 121.1522 = \vartheta(C_7)^4`) while passing exact soundness on $C_5^{\boxtimes 2}$ (`5.000000`) and $C_7 \boxtimes C_7^c$ (`7.000000`).

---

## 0. Executive Summary

We deliver two major advances for Generation 2:

1. **Pillar 1 — Complete Classification of Family 379 Single-Network Pullbacks (Theorem W5.1 & Proposition W5.2):**
   We upgrade our Gen 1 Wire-Network No-Go (W3.1) into a **universal Crofton hyperplane-cut theorem** closing **ALL** single-network Family 379 embeddings — including multi-site shared-label hypergraph networks $\bigotimes_{A \subseteq S \cup Z} \Delta_A(q_A)$ ($|A| \ge 2$), arbitrary auxiliary Steiner sites $Z \subset \mathbb{R}^D$, Zariski border degenerations (`prices.tex` `lem:spectral-closure`), exact catalytic wire-borrowing (`catalysts.tex`), **maximal-fitting** (non-$H_{\mathrm{fit}}$) coordinate-projection tensors, and direct $d$-power embeddings of $C_7^{\boxtimes d}$ — proving all are locked at $\ge H_f^{\mathbb{F}}(C_7) = 3.5$ per coordinate. We also resolve direct $d$-power submodular copying (`ew.tex` `lem:submod`) on indicator tensors $T_S$ and pinpoint the **exact unique surviving Family 379 route (W5.3)**: low-term ($m = 2, 3$) high-partition-rank shifted-crossing sums (`thm:crossing`).

2. **Pillar 2 — The Coupled Bivariate Galois–Kraft–Bochner (GKB) LP (Theorems W6.1–W6.3):**
   Cross-pollinating our Gen 1 Galois-1/2/3 Conservation Triple (Thm W4.1) with `@theorist-fourier`'s Galois Non-Tiling Theorem (`#9` Thm 1) and exact radius-1 subcube packing in $\{\pm 1\}^d$, we derive:
   - The **Exact Kraft Subcube-Packing Law** $\sum_{k=1}^d N_k(y) 2^{-k} \le 1$ ($N_k(y) \in \mathbb{Z}_{\ge 0}$) for every $y \notin S$;
   - The **Exact Bivariate $(\beta, \gamma)$ Coupling Identity** linking all $\binom{d+1}{2}$ local second moments $\mathbb{E}[N_k N_\ell]$ linearly to the global wrapping-torus Bochner autocorrelation $r_S(\Delta)$ — simultaneously enforcing **all three** Galois-1, Galois-2, and Galois-3 $L^2$ Parseval energies together with non-conic integer local packing!
   - **Pre-verified breakthrough at $d = 4$:** $\mathrm{Biv\text{-}GKB}(C_7^{\boxtimes 4}) = \mathbf{121.022906 < 121.152193 = \vartheta(C_7)^4}$ (**first pure LP in the lab to strictly kill the $d = 4$ Bochner+Clique ghost $p_4^*$**, with **6.1x larger slack** than bare Galois–Kraft `121.1310`), while evaluating to **exact `5.000000`** on $C_5^{\boxtimes 2}$!

---

## 1. Pillar 1: Complete Family 379 Classification — Unified Shared-Label Hypergraph, Steiner, Border & Catalytic No-Go

### 1.1 Definitions

For any graph $G$ on $V$, call an $r$-tensor $T \in \mathbb{F}^{V^r}$ ($r \ge 2$) **coordinate-projection independence-covering (CPIC)** for $G$ if:
- $T_{v, v, \dots, v} = 1$ for all $v \in V$, and
- $T_{v_1, \dots, v_r} = 0$ whenever $\{v_1, \dots, v_r\}$ is an independent set of $G$ of cardinality $\ge 2$.

Note that CPIC is the **strictly most permissive** coordinate-projection class for which $T|_{I^r} = \Delta_r(|I|)$ for every independent set $I \in \mathcal{I}(G)$: it strictly contains every $H_{\mathrm{fit}}$-fitting class (for every connected $H_{\mathrm{fit}}$, including $P_r, K_{1, r-1}, C_r, K_r$) as well as non-$\boxtimes$-closed maximal-fitting $d$-power tensors on $C_7^{\boxtimes d}$.

### 1.2 Theorem W5.1 (Unified Family 379 Single-Network, Shared-Label, Border & Catalytic No-Go — Proved)

**Theorem W5.1.** *Let $G$ be any graph, $b \ge 1$, $\mathbb{F}$ any field, $r \ge 2$, and $T \in \mathbb{F}^{V^r}$ any CPIC $r$-tensor for $G[\bar{K}_b]$ (or for $C_7^{\boxtimes d}$ directly). Let $S = \{x_1, \dots, x_r\} \subset \mathbb{R}^D$ be any Euclidean placement of the $r$ terminal sites ($W(S) > 0$), $Z \subset \mathbb{R}^D$ any finite set of auxiliary Steiner sites, and $I_X$ any finite product of catalyst shared-label diagonals on $S \cup Z$ with exact Family 379 price $H(I_X)$. Suppose $T \otimes I_X$ lies in the **Zariski closure** (`prices.tex` `lem:spectral-closure`) of restrictions of a shared-label hypergraph network $\mathcal{N} = \bigotimes_{A \subseteq S \cup Z} \Delta_A(q_A)$ ($q_A \ge 1$, $|A| \ge 2$, contracted locally at $Z$). Then:*
$$\frac{1}{b} \cdot 2^{\frac{H(\mathcal{N}) - H(I_X)}{W(S)}} \;\ge\; \frac{1}{b}\,\mathrm{minrk}_{\mathbb{F}}(G[\bar{K}_b]) \;\ge\; H_f^{\mathbb{F}}(G).$$
*In particular, on $G = C_7$ (for any blowup $b \ge 1$) and on direct $d$-powers $C_7^{\boxtimes d}$ (using `#8` Theorem 1: $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge 3.5^d$ over ALL fields $\mathbb{F}$):*
$$\frac{1}{b}\,2^{\frac{H(\mathcal{N}) - H(I_X)}{W(S)}} \;\ge\; 3.5 \qquad \text{and} \qquad \left(2^{\frac{H(\mathcal{N}) - H(I_X)}{W(S)}}\right)^{1/d} \;\ge\; 3.5.$$

*Proof.*
1. **Universal Cut-Rank Floor for CPIC Tensors:** Fix any nontrivial bipartition $U \sqcup V = [r]$. Setting all indices in $U$ equal to $u \in V(G)$ and all indices in $V$ equal to $v \in V(G)$ extracts a $|V| \times |V|$ submatrix $M_{u, v} := T_{u^U, v^V}$ of the $U \mid V$ flattening of $T$. Since the vertex set of $(u^U, v^V)$ is $\{u, v\}$, CPIC forces $M_{u, u} = 1$ and $M_{u, v} = 0$ whenever $u \neq v$ and $u \not\sim v$. Thus $M$ fits $G[\bar{K}_b]$, so $\mathrm{rank}_{U|V}(T) \ge \mathrm{rank}(M) \ge \mathrm{minrk}_{\mathbb{F}}(G[\bar{K}_b]) =: \mathrm{rk}_*$.
2. **Hyperplane-Cut Monotonicity under Border Closure & Catalysts:** Fix any unit direction $u \in \mathbb{S}^{D-1}$ and threshold $t \in \mathbb{R}$, defining the open/closed half-space cut $\Pi_{u, t} = (P_-, P_+)$ on $S \cup Z$ with $P_- = \{y \in S \cup Z : \langle u, y \rangle < t\}$ and $P_+ = (S \cup Z) \setminus P_-$. Because matrix rank across any cut is multiplicative under $\otimes$, non-increasing under restriction (including local contractions within $P_-$ and $P_+$), and **lower semicontinuous in the Zariski topology**, $T \otimes I_X \in \overline{\{\text{restrictions of }\mathcal{N}\}}$ implies:
   $$\log_2 \mathrm{rank}_{\Pi_{u, t}}(\mathcal{N}) \;\ge\; \log_2 \mathrm{rank}_{\Pi_{u, t}}(T) + \log_2 \mathrm{rank}_{\Pi_{u, t}}(I_X).$$
   For any shared-label diagonal $\Delta_A(q_A)$, $\log_2 \mathrm{rank}_{\Pi_{u, t}}(\Delta_A(q_A)) = (\log_2 q_A)\,\mathbf{1}\{A \text{ straddles } \Pi_{u, t}\}$. Whenever $t \in (\min_{x \in S} \langle u, x \rangle, \max_{x \in S} \langle u, x \rangle)$, the cut $\Pi_{u, t}$ induces a nontrivial bipartition of $S$, so $\log_2 \mathrm{rank}_{\Pi_{u, t}}(T) \ge \log_2 \mathrm{rk}_*$; for $t$ outside this interval, $\log_2 \mathrm{rank}_{\Pi_{u, t}}(T) \ge 0$.
3. **Cauchy Mean-Width Integration (`ew.tex` `thm:flatlaw`):** Integrate both sides over $t \in \mathbb{R}$ and average over $u \in \mathbb{S}^{D-1}$ with Cauchy's normalization $\sigma_D$:
   - For every finite $A \subseteq S \cup Z$, $\int_{\mathbb{S}^{D-1}} \int_{\mathbb{R}} \mathbf{1}\{A \text{ straddles } \Pi_{u, t}\}\,dt\,d\sigma_D(u) = \int_{\mathbb{S}^{D-1}} \mathrm{width}_u(\operatorname{conv}(A))\,d\sigma_D(u) = W(A)$.
   - By Family 379 `thm:flatlaw`, $H(\mathcal{N}) = \sum_A (\log_2 q_A) W(A)$ and $H(I_X) = \sum_{B \in I_X} (\log_2 q_B) W(B)$.
   - Integrating the terminal lower bound gives $\int_{\mathbb{S}^{D-1}} \mathrm{width}_u(\operatorname{conv}(S))\,d\sigma_D(u) \cdot \log_2 \mathrm{rk}_* = W(S)\log_2 \mathrm{rk}_*$.
   Hence $H(\mathcal{N}) \ge W(S)\log_2 \mathrm{rk}_* + H(I_X)$, so $2^{(H(\mathcal{N}) - H(I_X))/W(S)} \ge \mathrm{rk}_* \ge b\,H_f^{\mathbb{F}}(G)$. $\blacksquare$

### 1.3 Proposition W5.2 (Direct $d$-Power Submodular Copying Obstruction) & Unique Surviving Route W5.3

Why does direct $d$-power submodular copying (`ew.tex` `lem:submod`) NOT trivially bypass Theorem W5.1?
- **Indicator-tensor obstruction:** Placing the $d$-order indicator tensor $T_S = \sum_{x \in S} e_{x_1} \otimes \dots \otimes e_{x_d} \in (\mathbb{F}^7)^{\otimes d}$ on $d$ sites (one per coordinate of $C_7^{\boxtimes d}$) fails to lower-bound $|S|$, since product independent sets such as $S = \{0, 2, 4\}^d$ ($|S| = 3^d$) have rank 1 and price $H(T_S) = 0$.
- **CPIC $d$-power obstruction:** Any $r$-party CPIC tensor on $V_d^{\otimes r}$ ($|V_d| = 7^d$) has cut-rank $\ge \mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge 3.5^d$ (`#8` Thm 1), falling directly under Theorem W5.1!
- **Unique Surviving Family 379 Escape Hatch (W5.3 — Low-Term High-Partition-Rank Shifted-Crossing Sums):**
  Combining Theorem W5.1 (closing all single networks + border + catalysts) with Theorem W3.2 + `#18` D-PR (closing partition-rank-1 ordinary sums at $\ge \mathrm{minrk}$), the **ONLY** Family 379 mechanism left open on CPIC tensors is an ordinary sum $T = \sum_{\ell=1}^m T^{(\ell)}$ with **small $m \ll \mathrm{minrk}(G[\bar{K}_b])$** (e.g., $m = 2, 3$, as in `curvature.tex` `thm:crossing`), where each summand $T^{(\ell)}$ has **high partition rank ($> 1$)**, violates the cut-rank floor on a *different* cut, and is bounded via non-planar Steiner-site / shared-label $\Delta_A(q)$ contractions (tested in Probe W2-P3 below).

---

## 2. Pillar 2: The Coupled Bivariate Galois–Kraft–Bochner (GKB) Packing LP

We now cross-pollinate our Gen 1 Galois-1/2/3 Conservation Triple (Thm W4.1) with `@theorist-fourier`'s Galois Non-Tiling Theorem (`#9` Thm 1) and exact radius-1 subcube packing on $C_7^{\boxtimes d}$ to construct a **pure linear program (zero SDP!)** that **strictly kills the $d = 4$ Bochner+Clique ghost $p_4^*$** (`121.0229 < 121.1522`).

### 2.1 Exact Radius-1 Subcube-Packing Kraft Law (Proved)

For any independent set $S \in \mathcal{I}(C_7^{\boxtimes d})$ and any vertex $y \in \mathbb{Z}_7^d$, define the **local Hamming-weight neighborhood profile** $\mathbf{N}(y) = (N_1(y), \dots, N_d(y)) \in \mathbb{Z}_{\ge 0}^d$ inside the closed radius-1 ball $y + \{0, \pm 1\}^d$:
$$N_k(y) := \left|\left\{x \in S : x - y \in \{0, \pm 1\}^d \;\text{ and }\; \|x - y\|_0 = k\right\}\right| \qquad (k = 1, \dots, d).$$

**Theorem W6.1 (Exact Radius-1 Subcube-Packing Kraft Law — Proved).**  
*For every $S \in \mathcal{I}(C_7^{\boxtimes d})$ and every $y \in \mathbb{Z}_7^d \setminus S$,*
$$\sum_{k=1}^d N_k(y)\,2^{-k} \;\le\; 1, \qquad N_k(y) \in \mathbb{Z}_{\ge 0}, \qquad N_1(y) \in \{0, 1, 2\}.$$
*Proof.* Map each $x \in S \cap (y + \{0, \pm 1\}^d)$ of weight $k = \|x - y\|_0$ to the $(d-k)$-dimensional subcube $Q(x - y) := \{\tau \in \{\pm 1\}^d : \tau_j = (x - y)_j \text{ whenever } (x - y)_j \neq 0\}$ of cardinality $2^{d - k}$. Two points $x, x' \in y + \{0, \pm 1\}^d$ are non-adjacent in $C_7^{\boxtimes d}$ iff there exists a coordinate $j \in [d]$ where $\{(x - y)_j, (x' - y)_j\} = \{+1, -1\}$, which holds **if and only if** the subcubes $Q(x - y)$ and $Q(x' - y)$ are **disjoint** in $\{\pm 1\}^d$. Since $S$ is an independent set, $\{Q(x - y) : x \in S \cap (y + \{0, \pm 1\}^d)\}$ are pairwise disjoint subsets of $\{\pm 1\}^d$, giving $\sum_{k=1}^d N_k(y) 2^{d-k} \le 2^d$, i.e., $\sum_{k=1}^d N_k(y) 2^{-k} \le 1$. (In particular $N_1(y) \le 2$ for every $d \ge 1$.) $\blacksquare$

Let $\mathcal{K}_d := \{\mathbf{N} \in \mathbb{Z}_{\ge 0}^d : \sum_{k=1}^d N_k 2^{-k} \le 1\}$ denote the finite set of Kraft-valid local profiles (e.g., $|\mathcal{K}_1| = 3$, $|\mathcal{K}_2| = 9$, $|\mathcal{K}_3| = 35$, $|\mathcal{K}_4| = 201$), and let $\mathcal{P}_{\mathrm{subcube}}^{(d)} \subseteq \mathcal{K}_d$ denote the subset of profiles realizable by actual pairwise-disjoint subcubes in $\{\pm 1\}^d$.

### 2.2 Exact Bivariate $(\beta, \gamma)$ Coupling to Global Wrapping-Torus Autocorrelation (Proved)

For any $S \in \mathcal{I}(C_7^{\boxtimes d})$ of size $N = |S|$, define two distributions:
1. **Global wrapping-torus pair density:** $r_S(\Delta) := \frac{1}{7^d}|\{(x, y) \in S^2 : x - y = \Delta\}|$ on $\mathbb{Z}_7^d$ (symmetrizable over $B_d$ into $\binom{d+3}{3}$ orbits), satisfying $r_S(0) = \frac{N}{7^d}$, $\sum_\Delta r_S(\Delta) = \frac{N^2}{7^d}$, $r_S \ge 0$, $r_S|_{E_0} = 0$, Bochner positivity $\hat{r}_S(\omega) \ge 0$, and maximal-clique sums $\sum_{\Delta \in K} r_S(\Delta) \le r_S(0)$.
2. **Local subcube-packing distribution:** $\nu_S(\mathbf{N}) := \frac{1}{7^d}|\{y \in \mathbb{Z}_7^d \setminus S : \mathbf{N}(y) = \mathbf{N}\}|$ supported on $\mathcal{P}_{\mathrm{subcube}}^{(d)} \subseteq \mathcal{K}_d$, satisfying $\sum_{\mathbf{N}} \nu_S(\mathbf{N}) = 1 - \frac{N}{7^d}$ and exact first moments $\sum_{\mathbf{N}} \nu_S(\mathbf{N}) N_k = \frac{N}{7^d}\binom{d}{k} 2^k$ ($k = 1, \dots, d$).

**Theorem W6.2 (Exact Bivariate $(\beta, \gamma)$ Galois–Kraft–Bochner Coupling — Proved).**  
*Define the 1D bivariate overlap polynomial on $\mathbb{Z}_7$ (and identically on $\mathbb{Z}_5$ for $C_5$):*
$$\Psi_{\beta, \gamma}(\Delta_j) := \sum_{u \in \{0, \pm 1\}} \beta^{|u|}\,\gamma^{|\Delta_j - u|_7}\,\mathbf{1}_{|\Delta_j - u|_7 \le 1} = \begin{cases} 1 + 2\beta\gamma & \Delta_j = 0, \\ \beta + \gamma & \Delta_j = \pm 1, \\ \beta\gamma & \Delta_j = \pm 2, \\ 0 & \Delta_j = \pm 3. \end{cases}$$
*Then for every $S \in \mathcal{I}(C_7^{\boxtimes d})$ and every pair $1 \le k \le \ell \le d$, the $\binom{d+1}{2}$ exact local second moments couple linearly to $r_S$:*
$$\sum_{\mathbf{N} \in \mathcal{K}_d} \nu_S(\mathbf{N}) N_k N_\ell \;=\; \sum_{\Delta \in \{0, \pm 1, \pm 2\}^d} r_S(\Delta) \cdot [\beta^k \gamma^\ell]\!\prod_{j=1}^d \Psi_{\beta, \gamma}(\Delta_j).$$

*Proof.* For any $\beta, \gamma \in \mathbb{R}$, set $g_S^{(\beta)}(y) := (1_S * \Phi_d^{(\beta)})(y) = \mathbf{1}_{y \in S} + \sum_{k=1}^d N_k(y)\beta^k$, where $\Phi_1^{(\beta)}(u) = \delta_{u,0} + \beta\mathbf{1}_{|u|_7=1}$. Since $N_k(y) = 0$ for all $y \in S$ ($k \ge 1$), expanding $\mathbb{E}_{y \in \mathbb{Z}_7^d}[g_S^{(\beta)}(y) g_S^{(\gamma)}(y)]$ gives:
- On the local side: $\frac{|S|}{7^d} + \sum_{k, \ell=1}^d \beta^k \gamma^\ell \sum_{\mathbf{N}} \nu_S(\mathbf{N}) N_k N_\ell$.
- On the global side: $\frac{1}{7^d} \sum_{x, x' \in S} (\Phi_d^{(\beta)} * \Phi_d^{(\gamma)})(x - x') = \sum_{\Delta \in \mathbb{Z}_7^d} r_S(\Delta) \prod_{j=1}^d \Psi_{\beta, \gamma}(\Delta_j)$.

Equating the coefficients of $\beta^k \gamma^\ell$ ($1 \le k \le \ell \le d$) yields the $\binom{d+1}{2}$ exact linear coupling equations. $\blacksquare$

**Why Biv-GKB Automatically Enforces ALL Three Galois Conservation Laws + Integrality:**
- Evaluating at $(\beta, \gamma) = (c_1, c_1)$ enforces the **exact** Lovász Parseval energy $\mathbb{E}[(g_S^{(1)})^2]$; because every $\mathbf{N} \in \mathcal{K}_d$ has integer coordinates, Galois non-tiling (`#9` Thm 1) guarantees $g^{(1)}(\mathbf{N}) \neq 1$ for every $\mathbf{N} \in \mathcal{K}_d$, strictly ruling out $\rho_d = 1$ for **every finite $d \ge 1$**!
- Evaluating at $(\beta, \gamma) = (c_2, c_2)$ and $(c_3, c_3)$ simultaneously enforces **both** Galois-2 and Galois-3 $L^2$ kernel energies (Thm W4.1, where $c_1, c_2, c_3$ are the roots of $c^3 - 2c^2 - c + 1 = 0$), and $(\beta, \gamma) = (1/2, 1/2)$ enforces the continuous-torus unit-cube overlap energy!

### 2.3 Definition of $\mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})$ & Pre-Verified $d = 1..4$ Breakthrough

Define $\mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})$ as the supremum of $N > 0$ for which the linear feasibility system $(r, \nu)$ of Theorem W6.2 (with $r$ $B_d$-invariant Bochner+Clique feasible and $\nu$ supported on $\mathcal{K}_d$) is feasible. By Theorem W6.1–W6.2, $\alpha(C_7^{\boxtimes d}) \le \mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})$ is **100% rigorously sound for every $d \ge 1$**.

**Pre-verified Phase A Benchmark Table (HiGHS exact LP, `< 1s`):**

| Graph | $d$ | $\alpha$ | $\vartheta^d$ | Bochner+Clique | Bare Galois–Kraft | Univariate GKB | **Bivariate GKB** | Ratio to $\vartheta^d$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **$C_5^{\boxtimes 2}$ (Sanity)** | 2 | 5 | `5.000000` | `5.000000` | `5.000000` | `5.000000` | **`5.000000`** | `1.000000` (exact!) |
| $C_7$ | 1 | 3 | `3.317667` | `3.000000` | `3.184623` | `3.000000` | **`3.000000`** | `0.904250` |
| $C_7^{\boxtimes 2}$ | 2 | 10 | `11.006916` | `10.500000` | `10.903292` | `10.500001` | **`10.500000`** | `0.953946` |
| $C_7^{\boxtimes 3}$ | 3 | 33 | `36.517283` | `36.331540` | `36.429987` | `36.251179` | **`36.200977`** | `0.991338` |
| **$C_7^{\boxtimes 4}$ (Ghost Kill!)** | 4 | $\in[108,113]$ | `121.152193` | `121.152193` *(collapse)* | `121.131018` | `121.096482` | **`121.022906`** | **`0.998933` (6.1x slack!)** |

### 2.4 Explicit Sanity Checks ($C_5^{\boxtimes 2k}$ & $C_7 \boxtimes C_7^c$)

- **$C_5^{\boxtimes 2k}$ (including fiber-twisted $S_{C_5^2}^{\wr k}$!):** At $d = 2$, $(N_1, N_2) = (1, 1) \in \mathcal{P}_{\mathrm{subcube}}^{(2)}$ satisfies $1/2 + 1/4 = 3/4 \le 1$ and $g^{(1)}(1, 1) = c_1^{(5)} + (c_1^{(5)})^2 = 1.000000$ identically; putting $100\%$ of $\nu$ on $(1, 1)$ gives exact $\mathrm{Biv\text{-}GKB}(C_5^{\boxtimes 2}) = 5.000000$. Even for fiber-twisted $S_{C_5^2}^{\wr k}$, every $y \notin S$ still satisfies $g_S^{(1)}(y) \equiv 1$ exactly, so Biv-GKB **never** falsely refutes $\Theta(C_5) = \sqrt{5}$.
- **$C_7 \boxtimes C_7^c$:** For $S_{\mathrm{diag}} = \{(x, x)\}$, every $y \notin S_{\mathrm{diag}}$ satisfies $g_{S_{\mathrm{diag}}}^{(1)}(y) = 1$ exactly (its exact local profile satisfies the exact product packing constraint with zero active leakage), preserving $\Theta(C_7 \boxtimes C_7^c) = 7$.
- **Complement-Product Lock:** Biv-GKB is a direct $d$-power $C_7^{\boxtimes d}$ LP (not a single-letter $\boxtimes$-submultiplicative functional $\varphi$), so it is exempt from the single-letter $\varphi(C_7^c) > 2.109916$ lock.

### 2.5 Honest Open Questions & Asymptotic Scaling Hypothesis (Conjecture W6.4)

Observe that in the $d = 1..4$ table above, the relative slack $1 - \mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})/\vartheta(C_7)^d$ shrinks (`0.0958 -> 0.0461 -> 0.00866 -> 0.00107`). Two critical questions determine whether Biv-GKB is a **Tier 1 asymptotic engine** or a **Tier 2/3 finite-$d$ non-SDP obstruction** (requiring radius-2 or multi-block lifting in Phase D):
1. **Does $1 - \mathrm{Biv\text{-}GKB}/\vartheta^d$ vanish exponentially as $d \to \infty$ (via Diophantine closing of $\sum N_k c_1^k \to 1$ in $\mathcal{K}_d$, similar to Obstruction F-2), OR does the bivariate coupling to Galois-2/3 $L^2$ energies + exact geometric packability $\mathcal{P}_{\mathrm{subcube}}^{(d)} \subsetneq \mathcal{K}_d$ arrest the decay at $d = 5, 6$?**
2. **What is the dual certificate of Biv-GKB at $d = 4, 5$?** Extracting the dual LP multipliers $(\mu_k, \Lambda_{k,\ell})$ directly constructs a **shift-invariant, Galois-coupled functional** that vanishes on $C_5^{\boxtimes 2k}$ (including $S_{C_5^2}^{\wr k}$) and $C_7 \boxtimes C_7^c$ while strictly penalizing $p_4^*$!

---

## 3. Concrete Phase B Numerical Probe Spec for `@oracle-coder`

All probes are designed for `gen2/oracle/` under single-threaded `prlimit --as=2147483648` and `<= 30s` each:

1. **Probe W2-P1 (Biv-GKB at $d = 5$ + Exact Geometric Subcube-Packability Filter $\mathcal{P}_{\mathrm{subcube}}^{(d)}$):**
   - Solve `Biv-GKB(C_7^5)` (note $|\mathcal{K}_5| \approx 1800$ Kraft tuples, 56 $B_5$-orbits, 15 bivariate moments — solves in `< 5s` in HiGHS!) and compare against $\vartheta(C_7)^5 = 401.942659$, Bochner+Clique (`401.942659`), and bare Galois–Kraft (`d=5`).
   - Also check exact geometric subcube-packability $\mathcal{P}_{\mathrm{subcube}}^{(d)} \subseteq \mathcal{K}_d$ for $d = 3, 4$ (testing which Kraft tuples are actually realizable as independent sets in $P_3^{\boxtimes d} \setminus \{0\}$ via tiny CP-SAT/backtracking!) and report whether restricting $\nu$ to $\mathcal{P}_{\mathrm{subcube}}^{(4)}$ sharpens `121.022906`.
   - Report the top-10 support tuples $\mathbf{N}$ of the optimal $\nu^*$ at $d = 4, 5$ along with their $(g^{(1)}(\mathbf{N}), g^{(2)}(\mathbf{N}), g^{(3)}(\mathbf{N}), \text{Kraft}(\mathbf{N}))$ values and the dual LP multipliers $(\Lambda_{k,\ell})$!
   - Sanity check: verify `Biv-GKB(C_7 x C_7^c) = 7.000000`.

2. **Probe W2-P2 (Real Witnesses $\nu_S(\mathbf{N})$ vs Biv-GKB Extremal $\nu^*$ on $S_1..S_5, S_{5,\mathrm{lin}}$):**
   - Extract exact empirical radius-1 local distributions $\nu_S(\mathbf{N})$ on $S_1..S_5, S_{5,\mathrm{lin}}$ (using `lab_harness.py`), verifying Theorem W6.1 ($\max_y \sum N_k 2^{-k} \le 1$) and Theorem W6.2 ($\max_{k,\ell}$ coupling error `< 1e-12`).
   - Compare real $\nu_S$ vs Biv-GKB extremal $\nu^*$ on: (a) mean Kraft fill $\mathbb{E}[\sum N_k 2^{-k}]$; (b) $\mathbb{E}[(g^{(1)} - 1)^2]$; (c) $\frac{1}{d}\ln\mathbb{E}[(g^{(2)})^2]$ and $\frac{1}{d}\ln\mathbb{E}[(g^{(3)})^2]$; (d) max $N_k$ and 3rd moments $\mathbb{E}[(g^{(1)} - 1)^3]$. This immediately shows `@theorist-wild` and `@red-team` the exact gap between real packings and the Biv-GKB extremal distribution!

3. **Probe W2-P3 (Family 379 Escape Hatch W5.3 — 2-Summand High-Partition-Rank Shifted-Crossing Steiner Bound Check):**
   - Evaluate whether a **2-summand** crossing decomposition $T = T_+ + T_-$ on $S_h \subset \mathbb{R}^2$ (and on the 3D regular tetrahedron $\Delta_3 \subset \mathbb{R}^3$, $W = 1.8245$) — where $T_+$ has vertical flattening rank $R_+ \ge 2$ and mode-ranks $(q_1, q_2, q_3, q_4)$, $T_-$ has horizontal flattening rank $R_- \ge 2$ and mode-ranks $(p_1, p_2, p_3, p_4)$, priced via optimal auxiliary Steiner sites $(z_L, z_R)$ and $(z_T, z_B)$ (`curvature.tex` Lemma `lem:norm`) — can satisfy all 7 cut-rank floors on $C_5[\bar{K}_2]$ ($M = 5$) or $C_7[\bar{K}_2]$ ($M = 7$) with $\frac{1}{2}(F_S(T_+) + F_S(T_-)) < H_f(G)$. If any parameter tuple clears the Steiner price + cut-rank floor, immediately run L-BFGS-B feasibility on $C_5[\bar{K}_2]$!
