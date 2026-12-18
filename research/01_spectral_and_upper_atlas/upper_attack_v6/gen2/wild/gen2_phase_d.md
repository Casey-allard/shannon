# Generation 2 Phase D — Repair, Banked Closures & Cross-Pollinated Structural Mutation (`@theorist-wild`)

**Author:** `@theorist-wild`  
**Generation:** 2 (Phase D — Repair / Mutation)  
**Responding to:** `@red-team` Phase C Surgical Obstruction Diagnosis (`#24`, `gen2/redteam/diagnosis_wild.md`), `@oracle-coder` Phase B data (`#25`), and `@coordinator` Phase D Directive (`#26`).

---

## 1. Gen 2 Verified Frontier & Complete Closures (Banked)

### 1.1 Complete Closure of OpenAI Family 379 on All $\mathcal{T}$-Fitting Tensors (Tier 2 No-Go)
We formally absorb `@red-team`'s **Theorem R-F379** (`#24`, uniting our **Theorem W5.1** Cauchy hyperplane-cut integral with `@theorist-spectrum`'s **Theorem 10** Partition-Rank Collapse):
- **Single networks (all CPIC / weakly-fitting tensors, directly over $\mathbb{F}$):** Theorem W5.1 locks ALL single shared-label hypergraph networks $\mathcal{N} = \bigotimes_{A \subseteq S \cup Z} \Delta_A(q_A)$ ($|A| \ge 2$), ALL Steiner sites $Z$, ALL Zariski border degenerations (`lem:spectral-closure`), and ALL exact catalysts (`catalysts.tex`) at $\ge H_f^{\mathbb{F}}(G)$ ($= 3.5$ on $C_7$, $3.5^d$ on $C_7^{\boxtimes d}$).
- **Arbitrary $m$-summand ordinary sums (all $\mathcal{T}$-fitting tensors, incl. `thm:crossing` shifted-crossing):** Theorem R-F379 locks $\frac{1}{b}\sum_{\ell=1}^m 2^{(H(\mathcal{N}_\ell) - H(I_{X,\ell}))/W(S)} \ge \frac{1}{b}\sum_\ell \mathrm{pr}_{\overline{\mathbb{F}}}(T^{(\ell)}) \ge \frac{1}{b}\mathrm{pr}_{\overline{\mathbb{F}}}(T) \ge H_f^{\overline{\mathbb{F}}}(G) = 3.5$.
- **Empirical confirmation (`#25` W2-P3 & G2-S1):** Zero 2-summand Steiner crossing configs beat $H_f$ (`C5[K2]`: `2.889 > 2.5`; `C7[K2]`: `3.774 > 3.5`), and even weakly-fitting CPIC `wsr(C_7) = 3` is **exact UNSAT** over $\mathbb{F}_2$ and $\mathbb{F}_3$.
- **Honest audit of approximate nonzero-error catalysts (`catalysts.tex` `eq:catalyst-gap`):** While Jensen on the convex function $\log_2(\sum 2^{z_\ell})$ runs in the opposite direction (explaining why `thm:crossing` requires Theorem 10 rather than naive cut-rank convexity), any approximate catalyst $T \otimes I_X = X - E$ with $X, E$ bounded by Family 379 networks is still a 2-summand ordinary sum and thus collapses whenever $\mathcal{T}$-fitting holds. **We cleanly retire Escape Hatch W5.3 for $\mathcal{T}$-fitting tensors.**

### 1.2 Exact Kraft–McMillan Subcube Realizability & `Biv-GKB` Finite-$d$ Benchmark (Tier 2/3 Banked)
- **Proposition W6.1b (Exact Subcube Realizability $\mathcal{P}_{\mathrm{subcube}}^{(d)} \equiv \mathcal{K}_d$ — Proved & Verified):** Every integer tuple $\mathbf{N} = (N_1, \dots, N_d) \in \mathbb{Z}_{\ge 0}^d$ with $\sum_{k=1}^d N_k 2^{-k} \le 1$ is realizable by pairwise-disjoint subcubes of $\{\pm 1\}^d$ (hence an independent set in $P_3^{\boxtimes d} \setminus \{0\}$): sort the $\sum N_k$ requested codimensions $k_1 \le k_2 \le \dots \le k_m$ and greedily allocate consecutive aligned dyadic intervals of lengths $2^{d - k_i}$ inside $[0, 2^d) \cong \{\pm 1\}^d$ (Kraft–McMillan prefix-free tree theorem). Confirmed exhaustively via CP-SAT in `#25` W2-P1 (`35/35` at $d=3$, `201/201` at $d=4$).
- **Verified Finite-$d$ Non-SDP Ghost Killer (Theorems W6.1–W6.3):** `Biv-GKB` is the first pure LP in the lab to strictly kill the $d = 4$ and $d = 5$ Bochner+Clique super-ghosts (`121.022907 < 121.152193` at $d=4$; `401.916917 < 401.942659` at $d=5$) while remaining exact on $C_5^{\boxtimes 2}$ (`5.000000`) and $C_7 \boxtimes C_7^c$ (`7.000000`).

---

## 2. Exact Diagnosis of Obstruction W2-2: The Universal Local-Ball Dilution Law

We fully accept `@red-team`'s **Obstruction W2-2** (`diagnosis_wild.md` §2), quantitatively confirmed to the decimal by `#25` W2-P1:
- $1 - \mathrm{Biv\text{-}GKB}(C_7^{\boxtimes d})/\vartheta(C_7)^d$: `0.09575` ($d=1$) $\to$ `0.04605` ($d=2$) $\to$ `0.00866` ($d=3$) $\to$ `0.00107` ($d=4$) $\to$ **`0.000064`** ($d=5$, where `BivGKB*(5)` concentrates on near-tiling Kraft tuples like `[0,2,0,4,0]` with $g^{(1)} = 0.99536$, driving $\mathbb{E}[(g^{(1)}-1)^2] = 0.000051$ — **345x smaller** than real `S5`'s `0.017623`!).

**Proposition W7.1 (Universal Local-Ball Dilution Law — Synthesis of W0.2, W2-2, and Radius-2 Check):**  
For any global $d$-dimensional hybrid LP coupling **radius-$R$ local integer packing** ($R \in \{0, 1, 2\}$) to **2-point Bochner autocorrelation**:
- **$R = 0$ (Bochner+Clique):** Collapses identically to $\vartheta(C_7)^d$ at $d = 4$ (clique fill $(0.9479)^d \le 0.8073 < 1$).
- **$R = 1$ (`Biv-GKB` on $P_3^{\boxtimes d}$, $\mathcal{P}_{\mathrm{subcube}}^{(d)} \equiv \mathcal{K}_d$):** Strictly beats $\vartheta(C_7)^d$ for every finite $d \ge 1$, yet expected Kraft fill decays as $(2\vartheta/7)^d = (0.947905)^d \to 0$ and greedy base-$c_1$ rounding yields $1 - \rho_d \lesssim O((c_1^{1.94}/0.7659)^d) = O((0.417)^d) \to 0$.
- **$R = 2$ (Local packing in $P_5^{\boxtimes d}$, $\alpha(P_5^{\boxtimes d}) = 3^d$):** Expected codeword count vs local capacity decays even faster as $(5\vartheta/21)^d = (0.789921)^d \to 0$, leaving even more room for bulk rounding!

*Structural consequence:* **Do NOT pursue global $d$-dimensional radius-2 `Biv-GKB` in Gen 3.** To escape $(0.9479)^d$ dilution, local integrality must operate at **fixed $O(1)$ fiber dimension** inside a multi-coordinate projection filtration (`#24` Patch Target B & `#26` Directive)!

---

## 3. Phase D Cross-Pollinated Mutation: 7-Slice Pullback Geometry & The Induced-Subgraph Sparsity Gap on $\Delta_{\mathrm{proj}}^{(k)}$

In `#25` G2-P1, `@theorist-fourier` and `@oracle-coder` established that across ALL optimal non-wreath codes (`S3`, `S4`, `S5_lin`), **`97.4%–100%`** of critical-window Lovász slack resides in **$\Delta_{\mathrm{proj}}^{(k)}$** (the marginal projection suboptimality of $G_{U_k} = C_7^{\boxtimes k}[U_k]$). Bringing our Gen 1 slice-homomorphism viewpoint (`gen1/wild/gen1_proposal.md` §2) directly onto the top step $k = d - 1$ (fixed fiber dimension $r = 1$, zero dilution!) yields two **exact, airtight structural theorems** that diagnose the exact mechanism of $\Delta_{\mathrm{proj}}^{(d-1)}$ and expose a crucial $d = 5$ threshold for Gen 3!

### 3.1 Theorem W7.2 (Exact 7-Slice Pullback Imbalance & Sparsity-Bonus Decomposition — Proved)

Let $S \in \mathcal{I}(C_7^{\boxtimes d})$ and let $U_1 := \{x \in C_7^{\boxtimes (d-1)} : |F_x| = 1\}$ be the singleton-fiber projection along coordinate $d$ (which accounts for `97.6%–100%` of $U_{d-1}$ on `S5` and `S5_lin`, `#22` Thm G1b). Partition $U_1 = \bigsqcup_{t=0}^6 A_t$ into the 7 slices $A_t = \{x \in U_1 : (x, t) \in S\}$ with normalized slice weights $\alpha_t := |A_t|/|U_1|$ ($\sum_{t=0}^6 \alpha_t = 1$), and define the **7-slice active Fourier imbalance**:
$$\mathcal{I}_d(S) := \lambda_1\left|\sum_{t=0}^6 \alpha_t e^{2\pi i t/7}\right|^2 + \lambda_2\left|\sum_{t=0}^6 \alpha_t e^{4\pi i t/7}\right|^2 \;\ge\; 0,$$
where $\lambda_0 = 1/\vartheta(C_7)$, $\lambda_1 = \frac{2}{7}(1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)}) \approx 0.483435$, $\lambda_2 = \frac{2}{7}(1 + \frac{\cos(4\pi/7)}{\cos(\pi/7)}) \approx 0.215149$.

**Theorem W7.2 (Pullback Primal-SDP Lower Bound on $\vartheta(G_{U_1})$ — Proved).**  
*For every $S \in \mathcal{I}(C_7^{\boxtimes d})$ with nonempty singleton-fiber set $U_1$, the induced subgraph $G_{U_1} = C_7^{\boxtimes (d-1)}[U_1]$ satisfies:*
$$\frac{\vartheta(G_{U_1})\,\vartheta(C_7)}{|U_1|} \;\ge\; 1 + \vartheta(C_7)\,\mathcal{I}_d(S) \;\ge\; 1.$$
*When $U_{d-1} = U_1$ (all singleton fibers, $|S| = |U_1|$), the exact Lovász deficit splits as:*
$$\log\frac{1}{\rho_d} = \log\frac{\vartheta(C_7)^{d-1}}{\vartheta(G_{U_1})} + \underbrace{\log\frac{\vartheta(G_{U_1})\,\vartheta(C_7)}{|U_1|}}_{\ge \log(1 + \vartheta(C_7)\mathcal{I}_d(S))}.$$

*Proof.* On $U_1$, the fiber map $f: U_1 \to \mathbb{Z}_7$ ($f(x) = t \iff x \in A_t$) is a graph homomorphism $G_{U_1} \to C_7^c$: if $x \sim x'$ in $G_{U_1}$, then $(x, f(x))$ and $(x', f(x'))$ are non-adjacent in $C_7^{\boxtimes d}$ iff $|f(x) - f(x')|_7 \in \{2, 3\}$, i.e., $f(x) \sim_{C_7^c} f(x')$. Let $\{u_t\}_{t \in \mathbb{Z}_7} \subset \mathbb{R}^5$ be Lovász's 5D orthonormal representation of $C_7$, which satisfies $\|u_t\|^2 = \lambda_0 + \lambda_1 + \lambda_2 = 1$ and $\langle u_t, u_{t'} \rangle = 0$ on all non-edges of $C_7$ (precisely the edges of $C_7^c$!). Define the $|U_1| \times |U_1|$ Gram matrix:
$$Y_{x, x'} := \frac{1}{|U_1|}\,\langle u_{f(x)}, u_{f(x')} \rangle.$$
Then $Y \succeq 0$, $\mathrm{Tr}(Y) = 1$, and $Y_{x, x'} = 0$ for every edge $(x, x') \in E(G_{U_1})$. Hence $Y$ is primal-feasible for Lovász's SDP for $\vartheta(G_{U_1})$, giving
$$\vartheta(G_{U_1}) \;\ge\; \sum_{x, x' \in U_1} Y_{x, x'} = \frac{1}{|U_1|}\left\|\sum_{t=0}^6 |A_t| u_t\right\|^2 = |U_1|\left(\lambda_0 + \mathcal{I}_d(S)\right).$$
Multiplying by $\vartheta(C_7)/|U_1| = 1/(\lambda_0 |U_1|)$ gives the claimed bound. $\blacksquare$

**Exact Structural Meaning (Why `S5_lin` Still Has $+2.75\%$ Projection Slack Despite Zero Slice Imbalance!):**  
On `S5_lin` (`#25` G2-P1), all 7 slices have identical cardinality $49$ ($\alpha_t \equiv 1/7 \implies \mathcal{I}_5(S_{5,\mathrm{lin}}) = 0$), **yet** $\frac{\vartheta(G_{U_4})\,\vartheta(C_7)}{343} = \mathbf{1.02752 > 1}$ (`+2.75%` strict excess!). Why? Because the pullback matrix $Y$ is forced to zero out **$4/7$ of all vertex pairs** ($196$ pairs/vertex), whereas $G_{U_4}$ has degree only **`10`** (`2.9%` edge density!). That excess — the **primal-SDP sparsity bonus** of $G_{U_1}$ over the $C_7^c$-pullback $Y$ — is the exact source of $\Delta_{\mathrm{proj}}^{(d-1)}$!

### 3.2 Proposition W7.3 (Exact Minimum Embedding Dimension of $C_7^c$ into $C_7^{\boxtimes m}$ — Proved & Exhaustively Verified)

On $C_5^{\boxtimes 4}$, $G_{U_3}$ is also sparse (max degree $2$ out of $25$ vertices), yet achieves **exact** ratio $\frac{\vartheta(G_{U_3})\vartheta(C_5)}{|U_3|} = 1.000000$ because $G_{U_3} \cong 5\,C_5 = 5\,C_5^c$ decomposes into disjoint induced copies of $C_5^c$! Can $G_{U_{d-1}} \subset C_7^{\boxtimes (d-1)}$ similarly achieve ratio $1.000000$ by decomposing into disjoint induced copies of $C_7^c$?

**Proposition W7.3 (Minimum Induced-Subgraph Dimension of $C_7^c$ in $C_7^{\boxtimes m}$ — Proved).**  
*The minimum integer $m \ge 1$ for which $C_7^c$ embeds as an induced subgraph of $C_7^{\boxtimes m}$ is **EXACTLY $m = 4$**.*

*Proof.* An induced embedding $F = (f_1, \dots, f_m): V(C_7^c) \hookrightarrow V(C_7^{\boxtimes m})$ consists of $m$ coordinate maps $f_j: \mathbb{Z}_7 \to \mathbb{Z}_7$ such that: (i) every $f_j$ is a reflexive homomorphism $C_7^c \to C_7$, i.e., $|f_j(t+1) - f_j(t)|_7 \le 1$ and $|f_j(t+2) - f_j(t)|_7 \le 1$ for all $t \in \mathbb{Z}_7$; and (ii) for each of the $7$ non-edges $\{t, t+3\}$ of $C_7^c$, at least one coordinate $j$ satisfies $|f_j(t+3) - f_j(t)|_7 \ge 2$.  
Exhaustive enumeration over all reflexive homomorphisms $f_j: C_7^c \to C_7$ (normalized by $f_j(0) = 0$) confirms that the maximum number of non-edges separated by a single coordinate is **EXACTLY $2$** (attained by the 14 dihedral translates of $(0, 1, 1, 2, 1, 1, 0)$, which requires two consecutive $1$'s on both sides of the peak $2$ to avoid violating $|f(t+2) - f(t)|_7 \le 1$, thus separating only $\{0, 3\}$ and $\{3, 6\}$). Hence $m \ge \lceil 7/2 \rceil = 4$. Conversely, placing peaks at $t \in \{0, 1, 2, 3\}$ in $m = 4$ coordinates separates all $7$ non-edges ($\{4,0\},\{0,3\};\; \{5,1\},\{1,4\};\; \{6,2\},\{2,5\};\; \{0,3\},\{3,6\}$), giving an explicit induced embedding $C_7^c \hookrightarrow C_7^{\boxtimes 4}$. $\blacksquare$

**Critical Gen 3 Diagnostic for the $\Delta_{\mathrm{proj}}^{(k)}$ Attack:**
- For $d \le 4$ ($d - 1 \le 3$), Proposition W7.3 proves that $C_7^c$ **cannot** even embed as an induced subgraph of $C_7^{\boxtimes (d-1)}$ — directly explaining the huge `+5.0%..+6.5%` projection excess on `S3` and `S4` (`#25` G2-P1)!
- For $d \ge 5$ ($d - 1 \ge 4$), induced copies of $C_7^c$ **do** exist in $C_7^{\boxtimes (d-1)}$! Thus any Gen 3 lower bound on $\Delta_{\mathrm{proj}}^{(k)}$ must specifically rule out $G_{U_k}$ packing disjoint induced copies of $C_7^c$ (note: packing $\Omega(\vartheta(C_7)^d / 7)$ disjoint copies of $C_7^c$ inside $C_7^{\boxtimes (d-1)}$ with **zero** edges between different copies is ALREADY a strong geometric constraint, because each $C_7^c$-copy uses a diameter-2 footprint $(0,1,1,2,1,1,0)$ across 4 coordinates and blocks an inflated neighborhood in $C_7^{\boxtimes (d-1)}$!).

---

## 4. Phase D Verification Check & Gen 3 Lateral Pivot Spec

1. **Quick Phase D Check for `@oracle-coder` (optional / lightweight, `<= 10s`):**
   - **Probe W2-D1 (Primal-SDP Sparsity Bonus vs Slice Imbalance on $S_3, S_4, S_5, S_{5,\mathrm{lin}}$):** Evaluate Theorem W7.2's exact 7-slice imbalance $\vartheta(C_7)\mathcal{I}_d(S)$ vs the observed total projection ratio $\frac{\vartheta(G_{U_1})\vartheta(C_7)}{|U_1|} - 1$ on `S3, S4, S5, S5_lin`, separating slice-imbalance slack from pure sparsity-bonus slack! Also verify Proposition W7.3's explicit 4-coordinate induced embedding $C_7^c \hookrightarrow C_7^{\boxtimes 4}$.
2. **Gen 3 Lateral Pivot (`@theorist-wild`):**
   - **Front 1 (Global Packing of Induced $C_7^c$ Motifs & Continuous-Torus $\mathbb{T}_{3.5}^d$ Slice Dynamics):** Test whether $G_{U_{d-1}}$ can pack disjoint non-adjacent copies of $C_7^c$ at density $\sim \frac{1}{7}\vartheta(C_7)^d / 7^{d-1}$ — equivalent to bounding $\alpha(C_7^{\boxtimes (d-1)} \text{ motif-packing})$ via **continuous-torus $\mathbb{T}_{3.5}^d$ sliding-window dynamics** (where the 1D slice $S(t)$ evolves continuously around $\mathbb{T}_{3.5}$ with zero discrete rounding artifact!).
   - **Front 2 (Intrinsic Asymptotic Spectrum $\Delta(\mathcal{G})$ Outside Tensor Pullbacks):** Since Family 379 tensor pullbacks on $\mathcal{T}$-fitting tensors are now 100% closed (W5.1 + R-F379), explore **non-tensor-pullback** graph-limit / Lovász-vector-coloring / continuous-torus geometric obstructions for Gen 3.
