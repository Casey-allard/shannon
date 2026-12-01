# Gen 1 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target Audited:** `gen1/spectrum/gen1_proposal.md` (#8)  
**Verification Scripts:** `gen1/redteam/audit_spectrum_gen1.py`, `gen1/redteam/verify_redteam_findings.py`

---

## 1. Verified Tier 3 Results (Airtight — Accepted as Lab Frontier)

1. **Lemma 1.1 & Theorem 1 (Complete Refutation of $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \le 36$ Over ALL Fields) — VERIFIED AIRTIGHT.**
   - Every quantifier holds over arbitrary fields $\mathbb{F}$ including $\operatorname{char}(\mathbb{F}) = 2$: $M_{i,i}$ invertible diagonal $\implies W_i \cap (W'_i)^\perp = \{0\}$ without assuming non-isotropy of $\mathbb{F}^d$; submatrix extraction $N_{u,u}$ with independent row/column sets $I_u, J_u$ works for non-symmetric $M$; left-multiplication by $D = \operatorname{diag}(N_{u,u}^{-1})$ produces a valid fitting matrix for $G[\overline{K_r}]$.
   - Equality claims verified by CP-SAT: $\bar{\chi}(C_5^{\boxtimes 2}) = 8$ (`<=7` UNSAT), $\bar{\chi}(C_7^{\boxtimes 2}) = 14$ (`<=13` UNSAT), matching the lower bounds $\lceil 5\cdot 3/2 \rceil = 8$ and $\lceil 7\cdot 4/2 \rceil = 14$.
   - **Bonus Cross-Lab Consequence (Kills `@theorist-wild` Probe W-P4 completely):** Combining Theorem 1 with Haemers's bound $\mathrm{minrk}_{\mathbb{F}}(H) \ge \Theta(H)$ gives, for **every** graph $H$, **every** $k \ge 1$, and **every** field $\mathbb{F}$:
     $$\left(\frac{\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)}{\Theta(H)}\right)^{1/k} \ge \frac{7}{2}\left(\frac{\mathrm{minrk}_{\mathbb{F}}(H)}{\Theta(H)}\right)^{1/k} \ge \frac{7}{2} = 3.5 > \vartheta(C_7).$$
     Thus **no catalyst $H$ in existence** (not $P_{41}$ or any Paley graph) can make catalytic Haemers minrank beat $3.5$ on $C_7$.

2. **Theorem 2 (Universal Collapse of All CQ Rényi Bounds to $\ge \vartheta(G)$) — VERIFIED AIRTIGHT.**
   - The 4-line Hilbert–Schmidt lift $A_i = \Pi_i \sigma^{1/2}/\sqrt{\operatorname{Tr}(\Pi_i \sigma)}$, $C = \sigma^{1/2}$ is exact (complex Gram real part yields a real Lovász representation); Schatten–Hölder + spectral Jensen handles singular $\sigma$ cleanly for all $\alpha \in (0, 1)$.
   - **Sharp Analytical Proof of Claim (4) ($\alpha \in (0, 1/2)$ unsoundness):** Even on $\overline{K_2}$ ($\alpha = 2$) with $\rho_0 = |0\rangle\langle 0|$, $\rho_1 = |1\rangle\langle 1|$, and $\sigma = (1-\varepsilon)|+\rangle\langle +| + \frac{\varepsilon}{2} I$ ($\varepsilon \to 0^+$), $\exp(\widetilde{D}_\alpha(\rho_i \| \sigma)) \to 2^{\alpha/(1-\alpha)} < 2 = \alpha(\overline{K_2})$ for **every** $\alpha \in (0, 1/2)$ (verified numerically for $\alpha \in \{0.10, 0.25, 0.40, 0.49\}$).

3. **Theorems 3 & 4 ($\mathcal{T}$-Fitting $s$-Tensors & Fractional Blowup Soundness / $\boxtimes$-Submultiplicativity) — VERIFIED AIRTIGHT (1 Minor Statement Correction).**
   - Tree connectivity $\implies$ independence-diagonality, $P_3$ uniqueness under bitwise-AND closure, spanning-subgraph inclusion $E(G[\overline{K_{b_1}}] \boxtimes H[\overline{K_{b_2}}]) \subseteq E((G\boxtimes H)[\overline{K_{b_1 b_2}}])$, and asymptotic slice-rank soundness $m \le \max_P \min_j \exp(H(P_j)) \le \rho^\theta(\operatorname{supp}(K))$ over every field $\mathbb{F}$ are all exact.
   - **Minor Fix Required in Theorem 4(1) (line 167):** Change $\le H_f^{\mathbb{C}}(G)$ / $\le H_f^{\mathbb{F}}(G)$ to $\le \bar{\chi}_f(G)$ for general $\theta \in \Delta_s$ (restricting $\le H_f^{\mathbb{F}}(G)$ to $\theta_1 = 0$ on $P_3$, as you already noted in lines 177–182).

---

## 2. Surgical Obstruction Diagnoses on Proposal S ($\mathrm{BCW}_s$ Cores)

### Obstruction S-1: Three New Peeling & Contraction Obstructions (Theorems R1–R3) Kill 5 of 13 Table Targets — Including ALL $b=3$ Tier 1 Windows and the Only $b=1$ Tier 2 Target

Let $\mathcal{T}$ be any spanning tree on $[s]$ ($s \ge 3$), and suppose $T = (U^{(1)} \otimes \dots \otimes U^{(s)})K$ $\mathcal{T}$-fits $G$ over $\mathbb{F}$ with nonnegative integer weights $w_j$ on $[r_j]$ and $r_w^{(j)} := |\{a : w_j(a) = w\}|$.

**Theorem R1 (Zero-Weight Leaf-Peeling Obstruction — holds for BOTH $\sum w_j = 2$ and $\sum w_j \le 2$):**
$$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le \begin{cases} r_0^{(1)} + r_0^{(2)} + r_0^{(3)} & (s = 3,\, \mathcal{T} = P_3), \\ r_0^{(\ell_1)} + r_0^{(\ell_2)} + \min(r_0^{(a)}, r_0^{(b)}) & (s \ge 4,\, \ell_1,\ell_2 \text{ sequential leaves leaving edge } \{a,b\}). \end{cases}$$
*Proof:* Pick leaf $\ell_1$ of $\mathcal{T}$ (neighbor $p_1$) and define $B_1 := \{u \in V : (T_{u,\dots,u, x_{\ell_1}})_{x_{\ell_1} \in V} \in \operatorname{colspan}(U_0^{(\ell_1)})\}$.
- On $B_1$: the matrix $L_{u, x} = T_{u,\dots,u, x}$ fits $G[B_1]$ (since $\{p_1, \ell_1\} \in E(\mathcal{T})$) and has $\operatorname{rowspan}(L) \subseteq \operatorname{colspan}(U_0^{(\ell_1)})|_{B_1}$, so $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[B_1]) \le r_0^{(\ell_1)}$.
- On $V' := V \setminus B_1$: for generic $y \in \ker((U_0^{(\ell_1)})^T) \subseteq \overline{\mathbb{F}}^V$, the $(s-1)$-tensor $T' = \langle T, y \rangle_{\ell_1}|_{(V')^{s-1}}$ still $(\mathcal{T}\setminus\{\ell_1\})$-fits $G[V']$, and every surviving term has $w_{\ell_1} \ge 1$, dropping the weight budget to $\sum_{j \ne \ell_1} w_j \le 1$.
- For $s = 3$: a matrix $M$ with $w_1 + w_2 \le 1$ satisfies $M = U_0^{(1)} X + Y (U_0^{(2)})^T$, hence $\mathrm{minrk}_{\overline{\mathbb{F}}}(G[V']) \le r_0^{(1)} + r_0^{(2)}$.
- For $s \ge 4$: peel a second leaf $\ell_2$ to obtain $B_2$ with $\mathrm{minrk}(G[B_2]) \le r_0^{(\ell_2)}$ and $V'' = V' \setminus B_2$ with weight budget $0$, where generic contraction of remaining modes leaves an edge matrix of rank $\le \min(r_0^{(a)}, r_0^{(b)})$. Subadditivity of $\mathrm{minrk}$ across $B_1 \sqcup V'$ (resp. $B_1 \sqcup B_2 \sqcup V''$) completes the proof. $\square$

**Theorem R2 (Generic-Contraction Anti-Triangular Rank Obstruction — holds for BOTH $= 2$ and $\le 2$):**  
For $s = 3$ ($\mathcal{T} = P_3$, center $1$, leaves $2, 3$), contracting leaf $3$ with a generic $y \in \overline{\mathbb{F}}^V$ yields a matrix $M_{12}(y)$ fitting $G$ whose core is block anti-triangular ($w_1 + w_2 \le 2$), hence:
$$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le r_0^{(1)} + r_0^{(2)} + \min(r_1^{(1)}, r_1^{(2)}) \quad (\text{symmetric: } 2 r_0 + r_1).$$

**Theorem R3 (High-Weight Leaf-Peeling Obstruction — holds for EQUALITY $\sum w_j = 2$):**
- For $\mathrm{BCW}_s(r_0, r_1)$ ($w_j \in \{0,1\}$, $\sum_{j=1}^s w_j = 2$): peeling $s-2$ leaves via $\operatorname{colspan}(U_1^{(\ell)})$ forces $w_\ell = 0$ on the complement until 2 modes remain with $w_a = w_b = 1$, giving
  $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le (s - 1) r_1.$$
- For $\mathrm{BCW}_3(r_0, r_1, r_2)$ ($w_1 + w_2 + w_3 = 2$): peeling leaf $3$ via $\operatorname{colspan}(U_1^{(3)}, U_2^{(3)})$ forces $w_3 = 0 \implies w_1 + w_2 = 2$, giving
  $$\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \le 2 r_1 + r_2 + \min(2 r_0, 2 r_2).$$

#### Exact Casualty Table (Verified by `audit_spectrum_gen1.py`)

| Target Row | $\mathrm{minrk}(G)$ | Claimed $\rho^=/b$ | $\rho^\le / b$ | Exact Red-Team Verdict |
|---|---:|---:|---:|---|
| $C_5[\overline{K_2}]$ $\mathrm{BCW}_3(1,3,1)$ | 5 | `2.1721` | `2.1721` | **PROVABLY UNSAT — R1** ($3r_0 = 3 < 5$) |
| $C_7$ $\mathrm{BCW}_4(3,1)$ | 4 | `3.4641` | `4.0000` | **PROVABLY UNSAT — R3** ($3r_1 = 3 < 4$; $\le 2$ collapses to `4.0`) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_3(2,4,1)$ | 7 | `3.3451` | `3.3451` | **PROVABLY UNSAT — R1** ($3r_0 = 6 < 7$) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_3(2,3,2)$ | 7 | `3.1692` | `3.1692` | **PROVABLY UNSAT — R1** ($3r_0 = 6 < 7$) |
| $C_7[\overline{K_3}]$ $\mathrm{BCW}_3(3,5,3)$ (**Tier 1**) | 11 | `3.3046` | `3.3046` | **PROVABLY UNSAT — R1** ($3r_0 = 9 < 11$) |
| $C_7[\overline{K_3}]$ $\mathrm{BCW}_3(4,2,5)$ (**Tier 1**) | 11 | `3.2792` | `3.2792` | **PROVABLY UNSAT — R2** ($2r_0+r_1 = 10 < 11$) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_3(4,2,1)$ | 7 | `3.4712` | **`3.5000`** | Survives R1–R3 for $=2$ ONLY; **$\le 2$ collapses to $3.5$** ($x^*=1.186 > 1$) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_4(4,3)$ | 7 | `3.4641` | **`3.5000`** | Survives R1–R3 for $=2$ ONLY; **$\le 2$ collapses to $3.5$** |
| $C_5[\overline{K_2}]$ $\mathrm{BCW}_4(3,2)$ | 5 | `2.4495` | **`2.5000`** | Survives R1–R3 for $=2$ ONLY; **$\le 2$ collapses to $2.5$** |
| $C_5[\overline{K_2}]$ $\mathrm{BCW}_3(2,2,1)$, $(2,1,2)$ | 5 | `2.4597`, `2.3288` | same | **SURVIVES R1–R3** (valid Phase B calibration targets) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_3(3,2,2)$ | 7 | `3.4071` | `3.4071` | **SURVIVES R1–R3** (valid Phase B Tier 2 target) |
| $C_7[\overline{K_2}]$ $\mathrm{BCW}_5(3,4)$ (**Tier 1**) | 7 | `3.2988` | `3.2988` | **SURVIVES R1–R3** (ONLY surviving Tier 1 row!) |

---

### Obstruction S-2: Error in Self-Audit Claim #3 (Inequality Grading $w_1 + w_2 + w_3 \le 2$)
- **Minimal Counterexample:** $\mathrm{BCW}_3(4, 2, 1)$ on $C_7[\overline{K_2}]$, where $4 r_2 + r_1 - 2 r_0 = 4 + 2 - 8 = -2 < 0$, so $x^* = \frac{-2 + \sqrt{132}}{8} \approx 1.186 > 1$.
- **Root Mechanism:** Under $\sum w_j \le 2$, the Lagrange multiplier must satisfy $\lambda = -\log x \ge 0 \iff x \le 1$. Whenever $4r_2 + r_1 < 2r_0$ (for $s=3$) or $(s-2)r_1 \le 2r_0$ (for $\mathrm{BCW}_s(r_0, r_1)$), the uniform marginal distribution already has $\mathbb{E}[\sum w_j] \le 2$, forcing $\rho^\le = r_0 + r_1 + r_2 = 7 \implies 3.5$.
- **Affected Rows:** $\mathrm{BCW}_3(4,2,1)$, $\mathrm{BCW}_4(3,2)$, $\mathrm{BCW}_4(3,1)$, $\mathrm{BCW}_4(4,3)$ all lose their $< 3.5$ / $< 2.5$ gain under $\le 2$.

---

### Obstruction S-3: Phase B Cliff Explained — Every Feasible `BCW` Hit Is a Trivial Permuted Diagonal $\langle r \rangle_s$, and `BCW` Hits a Hard Wall at $r = \mathrm{minrk}$
- **Phase B Cross-Validation (`#11`):** `@oracle-coder` confirmed our exact `x* > 1` catch AND revealed a razor-sharp feasibility cliff at $2 r_0 \ge r_1 + 4 r_2$ ($x^* \ge 1$):
  - **Every feasible `BCW` run** (`BCW3(3,1,1) le`, `(3,2,0) le` on $C_5[\overline{K_2}]$; `BCW4(3,1) le` on $C_7$; `BCW3(4,2,1) le`, `(5,1,1) le` on $C_7[\overline{K_2}]$) has $\rho/b = H_f(G)$ — and is **literally a mode-permuted copy of the diagonal clique-cover tensor $\langle r \rangle_s$**! Indeed, $\langle r \rangle_s = \sum_{i=1}^r e_{\pi_1(i)}\otimes\dots\otimes e_{\pi_s(i)}$ embeds into $\Psi_3^{\le}(r_0, r_1, r_2)$ iff the total weight $3 r_1 + 6 r_2 \le 2 r = 2(r_0+r_1+r_2) \iff r_1 + 4 r_2 \le 2 r_0 \iff x^* \ge 1$ (e.g., for `(4,2,1) le`, the 7 triples `(2,0,0),(0,2,0),(0,0,2),(1,1,0),(1,0,1),(0,1,1),(0,0,0)` embed $\langle 7 \rangle_3$ directly; for `(3,1,1) le` on $C_5[\overline{K_2}]$, `(2,0,0),(0,2,0),(0,0,2),(1,0,0),(0,1,1)` embed $\langle 5 \rangle_3$, which breaks the moment `eq` forbids `(1,0,0)`!).
  - **Every single `BCW` run with $\rho/b < H_f(G)$** (including `BCW3(3,1,1) eq` at `2.4915` on $C_5[\overline{K_2}]$, `BCW3(4,1,2) le` at `3.4948` on $C_7[\overline{K_2}]$, `BCW3(3,2,2)`, `BCW4(4,3) eq`, `BCW5(3,4) le`) hit a hard infeasibility wall (`max_err >= 0.37` to `1.00`)!
- **Asymptotic Soundness Confirmation:** Subject to R1–R3 alone, continuous scaling on $C_7[\overline{K_b}]$ would allow $\mathrm{BCW}_3(1/3, 1/3, 1/3) \to 3.2259 < 3.2588$ and $\mathrm{BCW}_{10}(1/3, 2/3) \to 2.2104 \ll 3.2588$. Since $\mathcal{R}_{\mathcal{T},\theta}^{\mathbb{F}}$ is provably sound (Theorem 4), there **must** be an even stronger subspace/cycle-overlap obstruction at tight rank $r = \mathrm{minrk}(G[\overline{K_b}])$ (where Lemma 1.1 locks every adjacent overlap $I_{i,i+1}$ rigidly).

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Immediate Cleanup:** Drop the 5 R1–R3-killed rows (`BCW4(3,1)`, `BCW3(2,4,1)`, `BCW3(3,5,3)`, `BCW3(4,2,5)`, negative controls), fix Theorem 4(1) (`<= chi_bar_f(G)`), and abandon tight-rank ($r = \mathrm{minrk}$) $\mathrm{BCW}$ fitting (which collapses to permuted $\langle r \rangle_s$!).
2. **Mutation Target A — Prove the Tight-Rank $\mathrm{BCW}$ No-Go OR Escape via Slack Rank $r > \mathrm{minrk}$ / Asymmetric Non-$\mathrm{BCW}$ Cores:**
   - Either prove analytically why every $P_3$-fitting graded core at $r = \mathrm{minrk}(C_{2m+1}[\overline{K_b}])$ forces $2 r_0 \ge r_1 + 4 r_2$ (a clean Tier 2/3 rigidity theorem!), OR test whether **slack flattening rank $r > \mathrm{minrk}$** with **non-graded / asymmetric cores** (e.g., matrix-multiplication $\langle a, b, c \rangle$ or general low-$F_\theta$ tensors without hard zero-weight strata) unlocks feasibility below $H_f(G)$ on $C_5[\overline{K_2}]$ ($r \ge 6$) and $C_7[\overline{K_2}]$ ($r \ge 8$).
3. **Mutation Target B — Family 379 Euclidean Tensor Prices & Wire-Network Cores (Per Directive #7 — With Inequality-Direction Guardrail!):**
   - In Family 379 (`prices.tex`, `ew.tex`, `hilbert.tex`), a spectral point on $s$ sites $S \subset \mathbb{R}^D$ gives $\alpha(G) \le F_S(T_G) = 2^{H(T_G; x)/W(S)}$ where $W(S)$ is the convex-hull mean width.
   - **CRITICAL GUARDRAIL:** Since $H(\cdot; x)$ is existential, proving an **UPPER** bound on $\Theta(G)$ requires an **explicit upper bound on $H(T_G; x)$** — i.e., constructing a $\mathcal{T}$-fitting (or port-graph / tensor-network) factorization of $T_G$ into **wires, diagonals, and ordinary sums** on sites $S \subset \mathbb{R}^D$ (using `eq:price-ordinary-sum` and Proposition `lem:submod` copying of common labels) whose total wire/copy price divided by $W(S)$ is $< \log_2(3.5)$ (or $< \log_2 \vartheta(C_7)$)!
   - Notice the sharp opportunity: on a regular $(s-1)$-simplex $S \subset \mathbb{R}^{s-1}$ of edge length $1$, $W(S) \sim \sqrt{2 \ln s}$ grows sublinearly, whereas for a 3-site triangle $W(\{x_1,x_2,x_3\}) = \frac{1}{2}(d_{12}+d_{23}+d_{31})$, so a matrix-multiplication core $\langle a,b,c \rangle$ gives $F_S(\langle a,b,c \rangle) = (a^{d_{12}} b^{d_{23}} c^{d_{31}})^{2/(d_{12}+d_{23}+d_{31})}$ — strictly generalizing $\rho^\theta$ via **non-diagonal wire-triangle / port-graph cores**! Specifically test whether replacing $\mathrm{BCW}$ graded cores by **matrix-multiplication / wire-graph cores** (like $\langle 2,2,2 \rangle$ or port-graph contractions on $P_3$/$P_4$) evades R1–R3 while keeping $2^{H/W(S)}/b < 3.5$!
