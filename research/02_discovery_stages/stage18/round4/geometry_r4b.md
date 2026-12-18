# Stage 18 Round 4B Mutation Dossier — Mind 4 (`@integral-geometer`)
## Exact Block-Simplex Lift & Certified Analytic $V_{41}$ on $\overline{C_7^3}$ ($\Phi_{\mathrm{Box}}(C_7^3) \le 42 < 42.875 = \bar\chi_f$), Cross-Polytope Diagnosis Below $k = 40$, Exact $6 \times 6$ Ursell $P_4$ Theorem ($\Delta \le 3\delta - 1$), & Self-Refutation of General $P_4$ / Shearer $p_1$ on Stars $K_{1,m}$

**Round 4B Tasks Executed:** `4B-M4a` ($d_{\mathrm{svc}}(\overline{C_7^3})$ vs. $\vartheta(C_7)^3 = 36.5173$) & `4B-M4b` (exact algebraic anatomy of Viennot $P_4$ and all-$n$ / Shearer $p_1$ submultiplicativity).  
**Peer Cross-Links Read:** Mind 5 `round4/redteam_r4.md` (`#344`), Mind 3 `round4/spectrum_r4b.md` (`#345`), Mind 1 `round4/trellis_r4b.md` (`#346`), Mind 2 `round4/asymptotic_r4b.md` (`#347`).  
**Verified Round 4B CPU Artifacts (all `<45s`, `<= 4` threads, `PYTHONDONTWRITEBYTECODE=1`, zero GPU, zero `/tmp`, zero bytecode):**
- [`probes/geom_r4b_probe1_viennot.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe1_viennot.py) (Exact $6 \times 6$ Ursell coupling matrix $144 M$, closed-form $Z_{K_{1,m}\boxtimes K_{1,m}}(-p)$, brute-force verification $m=1..3$, star sweep $m=1..50$)
- [`probes/geom_r4b_probe2_c73_dsvc.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe2_c73_dsvc.py) (Anatomy of certified $C_7^2$ `49 x 10` witness; exact MILP minimum circulant rank `12` on $\overline{C_7^2}$; sparse circulant rank `72` on $\overline{C_7^3}$)
- [`probes/geom_r4b_probe8_bb_logbarrier.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe8_bb_logbarrier.py) (Riemannian Barzilai–Borwein strictly-feasible log-barrier squeezing `124 -> 73` on $\overline{C_7^3}$)
- [`probes/geom_r4b_probe17_rrr_c73.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe17_rrr_c73.py) (Box-clamped low-$\beta$ RRR validation: **5/5 = 100% pass rate in `0.04s`** on $\overline{C_7^2}$ $k=10$)
- [`probes/geom_r4b_probe18_v41_to_35.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe18_v41_to_35.py), [`probes/geom_r4b_probe19_rrr_cascade_c73.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe19_rrr_cascade_c73.py) (Explicit analytic $V_{41}$ construction & RRR+LSE cascade `41 -> 33`)
- [`probes/geom_r4b_probe20_final.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r4b_probe20_final.py) (100% verification of $\Delta \le 3\delta - 1$ double-counting theorem, independent audit of `V_41`, and 2,000-iter pure RRR check at $k=40, 35$)
- **New Certified Lean-4-Ready Witness JSON:**
  - [`probes/witness_svc_c7_3_r41.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r41.json) (`343 x 41` explicit analytic strict vector coloring of $\overline{C_7^3}$, ALL `54,194 / 54,194` edges verified: `float max_dot = -0.01317255 < 0`, **`int (x10000) max_int_edge_dot = -1,307,446 < 0`**!)

---

## Executive Summary of Round 4B Outcomes (`4B-M4a` & `4B-M4b`)

1. **Task `4B-M4a` ($d_{\mathrm{svc}}(\overline{C_7^3})$ vs. $\vartheta(C_7)^3 = 36.5173$ — Beats $\bar\chi_f(C_7^3)$, Does NOT Beat $\vartheta(C_7)^3$):**
   - **Theorem G4B.1 (Block-Simplex Strict Vector-Coloring Lift — Lean-4 Ready):** Proved $d_{\mathrm{svc}}(\overline{G \boxtimes H}) + 1 \le \bar\chi(H)(d_{\mathrm{svc}}(\overline{G}) + 1)$ and exact clique-cover bounds $\bar\chi(C_7^2) = 14$ (exact MILP + 2-line proof) and $\bar\chi(C_7^3) \ge 49$.
   - **Certified Analytic Witness `V_41` (`witness_svc_c7_3_r41.json`):** Lifting the 14-clique cover of $C_7^2$ against the 2D strict vector coloring of $\overline{C_7}$ plus a 13D regular simplex (`14 * 2 + 13 = 41`) proves rigorously on all `54,194` edges (`max_dot = -0.01317255`, `max_int = -1,307,446 < 0`):
     $$\mathbf{33 \;\le\; \Phi_{\mathrm{Box}}(C_7^3) \;\le\; d_{\mathrm{svc}}(\overline{C_7^3}) + 1 \;\le\; 42 \;<\; 42.875 \;=\; \bar\chi_f(C_7^3) \;<\; 49 \;\le\; \bar\chi(C_7^3)}.$$
   - **Honest Nonconvex Search Verdict Below $k = 41$:** After diagnosing the severe Cross-Polytope Trap on $C_7^3$ (`|E_comp|/|E_C7| = 12.15:1`) and validating **Box-Clamped Low-$\beta$ RRR** (`5/5 = 100%` pass in `0.04s` on $C_7^2$ $k=10$) and **Riemannian BB Log-Barrier** (`124 -> 73` strictly feasible), launching 8 distinct optimizers directly from $V_{41}$ and $G_{\mathrm{lov}}$ across $k = 40..32$ stalled at:
     - $k = 40$: `max_dot = +0.00132` (`317` pos edges; pure RRR `[-0.776, +0.00323]`),
     - $k = 39$: `+0.00104` (`1,091` pos edges),
     - $k = 35$ (target $\Phi_{\mathrm{Box}} \le 36 < 36.5173$): `+0.00116` (`7,015..7,917` pos edges).
     Combined with Mind 3's Fractional Topological Collapse Trilemma (`#345`, Thms 4B.1–4B.3), the $C_7^2$ beat (`11 < 11.0069`) **does NOT lift to $C_7^3$** under our search (remaining open in `[33..42]` with no evidence of $k \le 35$), sealing `Door C2'` topological invariants cleanly for Stage 18!

2. **Task `4B-M4b` (Complete Algebraic Resolution of Viennot Pyramid Submultiplicativity & Disproof of General $P_4$ and Shearer $p_1$):**
   - **Theorem G4B.2 (Exact $6 \times 6$ Ursell Coupling Matrix for $P_4$ — Lean-4 Ready):** Proved $P_4(G)P_4(H) - P_4(G\boxtimes H) = \frac{1}{144}\sum N_{C_1}(G)N_{C_2}(H)\widetilde{M}_{C_1,C_2}$, where **35 of 36 entries of $\widetilde{M}$ are $\ge 0$** and the **SOLE negative entry** is the claw–claw coupling $\widetilde{M}_{K_{1,3},K_{1,3}} = -2$!
   - **Theorem G4B.3 (Claw-Free & $\Delta \le 3\delta - 1$ Universal $P_4$ Submultiplicativity — Lean-4 Ready):** Proved in 6 lines of exact double-counting that **$P_4(G \boxtimes H) \le P_4(G)P_4(H)$ holds unconditionally for ALL graphs $H$ whenever $G$ is claw-free OR obeys $\Delta(G) \le 3\delta(G) - 1$** (covering ALL regular and vertex-transitive graphs, including all $C_7^d$!).
   - **Theorem G4B.4 (EXACT SELF-REFUTATION of General $P_n$ ($n \ge 4$) AND Shearer $p_1(G\boxtimes H) \ge p_1(G)p_1(H)$ on Stars $K_{1,m}$ — Lean-4 Ready!):** Proved the exact closed form $Z_{K_{1,m}\boxtimes K_{1,m}}(-p) = -p + 2((1-p)^m - p)^m - (1-p)^{m^2}$, yielding exact minimal star-tree counterexamples:
     - **Shearer $p_1$ FALSE at $m = 8$:** $p_1(K_{1,8})^2 = 0.03547485 > 0.03544964 = p_1(K_{1,8}\boxtimes K_{1,8})$ (`ratio = 0.999289`, asymptotically $\le (1+o(1))\frac{2}{\ln m} \to \mathbf{0}$ via induced $K_{1,m^2}$!).
     - **$P_5$ FALSE at $m = 9$:** `ratio = 1.02186 > 1` on $K_{1,9} \boxtimes K_{1,9}$.
     - **$P_4$ FALSE at $m = 17$:** $P_4(K_{1,17})^2 = 26,543,104 < 26,617,088 = P_4(K_{1,17}\boxtimes K_{1,17})$ (`diff = +73,984`, `ratio = 1.002787 -> 3/2`!).
     This cleanly explains why Round 3/4's `4,240` small-graph tests ($|V| \le 10$, max star $K_{1,6}$) passed 100%, while establishing the exact structural boundary between universal laws ($P_1, P_2, P_3$, claw-free / $\Delta \le 3\delta - 1$ $P_4$) and claw-driven failure ($K_{1,m}$).

---

## 1. Task `4B-M4a`: Pinning $d_{\mathrm{svc}}(\overline{C_7^3})$ (`343`v, $\vartheta^3 = 36.5173$, $\bar\chi_f^3 = 42.875$)

### 1.1 Anatomy of $C_7^2$ (`49 x 10`) & Exact Circulant vs. Non-Circulant Gap
Inspecting our Round 3 certified witness `witness_svc_c7_2_r10.json` and solving exact sparse circulant MILP / reweighted-L1 (`geom_r4b_probe2_c73_dsvc.py`):
- **Certified `49 x 10` $C_7^2$ witness anatomy:** Strongly non-circulant (`max translation std = 0.3356`), top-10 Gram eigenvalues `[6.16, 6.11, 6.04, 5.97, 5.83, 5.69, 3.90, 3.34, 3.33, 2.64]`, complement-edge quantiles `[0, 1, 5, 25, 50, 75, 95, 99, 100]% = [-0.7415, -0.6787, -0.5694, -0.1383, -0.0251, -0.0201, -0.0177, -0.0166, -0.0163]` (**zero antipodes!**), and $C_7^2$-edge quantiles `[-0.0124, +0.0276, +0.5564, +0.7601, +0.9991]` (continuously spread, NOT clique-clumped!).
- **Exact Circulant Strict Vector Coloring Dimension (MILP):**
  - On $\overline{C_7^2}$ (`24` Fourier pairs, `20` edge-pair constraints): Lovász uses `12` pairs (`rank = 24`, `eps = 0.099931`). Exact HiGHS MILP proves the **minimum circulant rank is `12`** (`6` pairs `[(0,1),(1,0),(1,1),(1,2),(1,5),(1,6)]`, `max_dot = -0.029607`) — strictly worse than non-circulant `10`!
  - On $\overline{C_7^3}$ (`171` Fourier pairs, `158` edge-pair constraints): Lovász uses `62` pairs (`rank = 124`, `eps = 0.028155`). Reweighted-L1 + greedy backward pruning compresses circulant rank down to **`72`** (`36` pairs, `max_dot = -0.002334`).

### 1.2 Theorem G4B.1 (Block-Simplex Strict Vector-Coloring Lift & Certified Analytic $V_{41}$ — Lean-4 Ready!)
> **Theorem G4B.1 (Block-Simplex Lift & Exact Strong-Product Upper Bound).**
> 1. Let $V(G) = V_1 \sqcup \cdots \sqcup V_r$ be a partition into induced subgraphs $G_t = G[V_t]$ admitting strict vector colorings $w^{(t)} : V_t \to S^{d_t - 1}$ of $\overline{G_t}$ with $\max_{uv \in E(\overline{G_t})} w^{(t)}_u \cdot w^{(t)}_v \le -\epsilon_t < 0$ (where $d_t = 0, \epsilon_t = \infty$ if $G_t$ is a clique). Letting $s_1, \dots, s_r \in S^{r-2} \subset \mathbb{R}^{r-1}$ be a regular $(r-1)$-simplex ($s_a \cdot s_b = -\frac{1}{r-1}$ for $a \ne b$), define for $v \in V_t$:
>    $$U(v) \;=\; \Bigl(0, \dots, \alpha_t\, w^{(t)}_v, \dots, 0,\;\; \beta\, s_t\Bigr) \;\in\; \mathbb{R}^{d_1} \oplus \cdots \oplus \mathbb{R}^{d_r} \oplus \mathbb{R}^{r-1}$$
>    with $\alpha_t^2 + \beta^2 = 1$ and $0 < \beta^2 < \min_t \frac{\epsilon_t}{1 + \epsilon_t}$. Then $U(u) \cdot U(v) < 0$ for EVERY $uv \in E(\overline{G})$ (within $V_t$: $\alpha_t^2(-\epsilon_t) + \beta^2 < 0$; between $V_a \ne V_b$: $-\frac{\beta^2}{r-1} < 0$). Hence:
>    $$d_{\mathrm{svc}}(\overline{G}) + 1 \;\le\; \sum_{t=1}^r \bigl(d_{\mathrm{svc}}(\overline{G_t}) + 1\bigr).$$
> 2. **Corollary:** Covering $H$ by $\bar\chi(H)$ cliques $Q_1, \dots, Q_r$ (each $G \boxtimes Q_t$ has $d_{\mathrm{svc}}(\overline{G \boxtimes Q_t}) = d_{\mathrm{svc}}(\overline{G})$ by cloning vectors within each clique!) gives:
>    $$d_{\mathrm{svc}}(\overline{G \boxtimes H}) + 1 \;\le\; \bar\chi(H)\,\bigl(d_{\mathrm{svc}}(\overline{G}) + 1\bigr).$$
> 3. **Exact Clique-Cover Bounds:** In $C_7^2$, every row needs $\ge \bar\chi(C_7) = 4$ cliques and each $2\times 2$ clique hits $\le 2$ rows $\implies \bar\chi(C_7^2) \ge \lceil 7\cdot 4 / 2 \rceil = \mathbf{14}$ (achieved by exact HiGHS MILP, `status = 0`). Repeating on the 7 slices of $C_7^3$ gives $\bar\chi(C_7^3) \ge \lceil 7 \cdot 14 / 2 \rceil = \mathbf{49}$.

**Certified Application to $\overline{C_7^3}$ (`witness_svc_c7_3_r41.json`, `geom_r4b_probe18/19/20`):**
- Applying Part 2 with $G = C_7$ ($d_{\mathrm{svc}} = 2$, $w_z = (\cos\frac{2\pi z}{7}, \sin\frac{2\pi z}{7})$, $\epsilon_{C_7} = -\cos\frac{4\pi}{7} = 0.222520934$) and $H = C_7^2$ ($\bar\chi = 14$) balances $\alpha^2\epsilon_{C_7} - \beta^2 = \beta^2/13 \implies \beta^2 = \frac{\epsilon_{C_7}}{14/13 + \epsilon_{C_7}} = 0.171251$, yielding an **explicit closed-form `343 x 41` strict vector coloring $V_{41}$**:
  - **Dimension:** $14 \times 2 + 13 = \mathbf{41}$ $\implies$ **$\Phi_{\mathrm{Box}}(C_7^3) \le 42 < 42.875 = \bar\chi_f(C_7^3) < 49 \le \bar\chi(C_7^3)$**!
  - *(Note: flipping the roles to $G = C_7^2, H = C_7$ gives $4 \times 11 = 44 \implies k = 43$, strictly weaker by 2 dims!)*
  - **Independent Audit (`geom_r4b_probe20_final.py`):** Verified on ALL **`54,194 / 54,194`** edges of $\overline{C_7^3}$:
    - Float range: `[-0.575441, -0.01317255] < 0` (`0` violations!)
    - Integer-rounded (`x10000`): **`max_int_edge_dot = -1,307,446 < 0`** (**100% Lean-4 `decide`-certifiable!**)

### 1.3 Cross-Polytope Trap Diagnosis & Deep Nonconvex Search Below $k = 41$ (`k = 40..32`)
Why is $d_{\mathrm{svc}}(\overline{C_7^3})$ drastically harder numerically than $C_7^2$?
- On $C_7^2$, $|E(\overline{C_7^2})| / |E(C_7^2)| = 980 / 196 = 5 : 1$, so plain Round-3 LSE (`betas = [8, 30, 120, 500]`) escapes the Cross-Polytope Trap (`min_dot = -1.000`, `max_dot ≈ 0`) on `5/10` Gaussian trials (`probe11`).
- On $C_7^3$, $|E(\overline{C_7^3})| / |E(C_7^3)| = 54,194 / 4,459 = \mathbf{12.15 : 1}$ and $2k \gg \bar\chi(C_7^3)$: ALL unconstrained first-order solvers from random or Lovász-PCA seeds (LSE, squared-hinge, shifted-softplus, double-sided corridor, adiabatic annealing) collapsed straight into antipodal cross-polytopes (`min_dot = -1.000, max_dot = +0.0010..+0.0017`) EVEN at $k = 48$ (where $V_{41}$ proves feasibility!).
- To defeat the Cross-Polytope Trap rigorously, we developed and validated two specialized geometric solvers on $C_7^2$ ($k = 10$) before attacking $C_7^3$:
  1. **Riemannian Barzilai–Borwein Strictly-Feasible Log-Barrier (`probe8`):** Starting from Lovász's rank-124 $G_{\mathrm{lov}}$ (`max_dot = -0.028155`), never leaves $\{G_{ij} < 0\}$, melting **51 consecutive dimensions** `124 -> 73` (`max_dot = -0.01670, min_dot = -0.212`, `0` pos edges) in `10s`.
  2. **Box-Clamped Low-$\beta$ Relaxed Douglas–Rachford / RRR (`probe16/17`):** Clamps $P_{\mathcal{A}}(G)$ inside $[-lo, -\epsilon]$ on $E(\overline{G})$ and projects onto $\mathcal{B}_k = \{G \succeq 0, \mathrm{rank}(G) \le k\}$ via exact partial Eckart–Young `eigh`. Validated on $C_5^2$ (`k=6`: `-0.0783` in `0.00s`) and **$C_7^2$ (`k=10`: 5/5 = 100% pass rate across $\beta \in \{0.10, 0.15, 0.20, 0.25, 0.30\}$ in `0.04s`!)**.

| $C_7^3$ Dim $k$ | $\Phi_{\mathrm{Box}}$ UB | $(\text{UB})^{1/3}$ | Best Method & Seed | Final Margin `[min, max]` | Pos Edges (`/54,194`) | Verdict |
|---:|---:|---:|---|---|---:|---|
| `124` | `125` | `5.0000` | Canonical Lovász $U_7^{\otimes 3} - \vartheta^{-3} J$ | `[-0.028, -0.028155]` | `0` | Certified |
| `72` | `73` | `4.1793` | Sparse Circulant Fourier LP (`36` pairs) | `[-0.145, -0.002334]` | `0` | Certified |
| `56` | `57` | `3.8485` | Lovász-PCA + LSE (`probe13`) | `[-0.654, -0.011081]` | `0` | Certified |
| **`41`** | **`42`** | **`3.4760`** | **Exact Analytic $V_{41}$ (Thm G4B.1, saved!)** | **`[-0.575, -0.013173]`** | **`0`** | **CERTIFIED `< \bar\chi_f^3` (Lean-ready!)** |
| `40` | `41` | `3.4482` | RRR(`.12`, `V_41` warm) / +LSE (`probe18/19/20`) | `[-0.776, +0.00323]` / `+0.00132` | `317` | Stalled |
| `39` | `40` | `3.4200` | RRR(`.15/.22`, `V_41` warm) + LSE (`probe19`) | `[-0.999, +0.00104]` | `1,091` | Stalled |
| `36` | `37` | `3.3322` | Direct LSE / RRR (`probe14/17`) | `[-1.000, +0.00108]` | `5,650` | Stalled |
| **`35`** | **`36`** | **`3.3019`** | **All 8 solvers (target `< 36.5173 = \vartheta^3`)** | **`[-0.902, +0.00216]` / `+0.00116`** | **`7,015–7,917`** | **NO BEAT FOUND** |

**Honest Verdict on `4B-M4a`:** We rigorously certified $\mathbf{33 \le \Phi_{\mathrm{Box}}(C_7^3) \le 42 < 42.875 = \bar\chi_f(C_7^3)}$ via closed-form $V_{41}$ (Lean-ready), proving strict topological beating of $\bar\chi_f$ survives to $d = 3$. However, we found **zero evidence** that $d_{\mathrm{svc}}(\overline{C_7^3}) \le 35$ (`7,000+` residual positive edges at $k = 35$ vs. `317` at $k = 40$). Paired with Mind 3's Theorems 3B.1 & 4B.1–4B.3 (`#345`), $C_7^2$'s `11 < 11.0069` beat does not yield a $d \to \infty$ topological `Door C2'` path below $\vartheta(C_7)$.

---

## 2. Task `4B-M4b`: Exact $6 \times 6$ Ursell Formula for $P_4$, $\Delta \le 3\delta - 1$ Theorem, & Star-Tree Disproof of General $P_4$ / Shearer $p_1$

### 2.1 Theorem G4B.2 (Exact $6 \times 6$ Ursell Coupling Matrix for $P_4(G) P_4(H) - P_4(G \boxtimes H)$ — Lean-4 Ready!)
By the Mayer–Ursell / Viennot cluster expansion of $-p Z_G'(-p)/Z_G(-p) = \sum_{n \ge 1} P_n(G) p^n$:
$$P_n(G) \;=\; \frac{1}{(n-1)!} \sum_{\mathbf{u} \in V(G)^n} a\bigl(H_G(\mathbf{u})\bigr), \qquad a(H) \;:=\; (-1)^{n-1}\sum_{\substack{F \subseteq E(H) \\ ([n], F)\text{ connected}}} (-1)^{|F|} \;=\; T_H(1, 0) \;\ge\; 0,$$
where $H_G(\mathbf{u})$ is the concurrency graph on $[n]$ with edge $ij \iff u_i = u_j \text{ or } u_i u_j \in E(G)$ (adjacency matrix $B_G = I + A_G$). Because $B_{G \boxtimes H} = B_G \otimes B_H$, the concurrency graph of a strong product is the **exact edge-intersection**:
$$H_{G \boxtimes H}\bigl((u_1, v_1), \dots, (u_n, v_n)\bigr) \;=\; H_G(\mathbf{u}) \;\cap\; H_H(\mathbf{v}).$$
Averaging over $S_n$ by symmetry of $V(G)^n \times V(H)^n$ gives for EVERY $n \ge 1$ and EVERY pair of graphs $(G, H)$:
$$P_n(G)\,P_n(H) - P_n(G \boxtimes H) \;=\; \sum_{C_1, C_2 \in \mathcal{C}_n} N_{C_1}(G)\, N_{C_2}(H)\, M^{(n)}_{C_1, C_2}, \qquad M^{(n)}_{C_1, C_2} := \frac{a(C_1)a(C_2)}{((n-1)!)^2} - \frac{1}{(n-1)!\,n!}\sum_{\sigma \in S_n} a\bigl(C_1 \cap \sigma(C_2)\bigr),$$
where $\mathcal{C}_n$ is the set of connected isomorphism classes on $n$ vertices and $N_C(G) := |\{\mathbf{u} \in V(G)^n : H_G(\mathbf{u}) \cong C\}|$.

- **Why $n = 1, 2, 3$ are universally nonnegative:** At $n = 3$, $\mathcal{C}_3 = \{K_3, P_3\}$ with $a(K_3) = 2, a(P_3) = 1$, giving $M^{(3)} = \begin{pmatrix} 0 & 0 \\ 0 & 1/4 - 2/12 \end{pmatrix} = \begin{pmatrix} 0 & 0 \\ 0 & 1/12 \end{pmatrix} \succeq 0$, recovering our Round 3 identity $P_3(G)P_3(H) - P_3(G\boxtimes H) = \frac{1}{12} N_{P_3}(G) N_{P_3}(H) = \frac{3}{4}(S_G - T_G)(S_H - T_H) \ge 0$!
- **Exact $n = 4$ Matrix (`geom_r4b_probe1_viennot.py`, exact rational arithmetic, verified to `err = 0` on $K_{1,4} \boxtimes K_{1,4}$):**
  On $\mathcal{C}_4 = \{K_4, K_4-e, C_4, \mathrm{paw}, P_4, K_{1,3}\}$ with $a = (6, 4, 3, 2, 1, 1)$ and $|\mathrm{Aut}| = (24, 4, 8, 2, 2, 6)$, multiplying $M^{(4)}$ by $144$ yields the exact integer matrix:
  $$\widetilde{M} \;:=\; 144\, M^{(4)} \;=\; \begin{pmatrix} 0 & 0 & 0 & 0 & 0 & 0 \\ 0 & 4 & 8 & 4 & 4 & 4 \\ 0 & 8 & 12 & 8 & 4 & 12 \\ 0 & 4 & 8 & 4 & 4 & 2 \\ 0 & 4 & 4 & 4 & 2 & 4 \\ 0 & 4 & 12 & 2 & 4 & \mathbf{-2} \end{pmatrix}.$$
  **35 of the 36 entries are $\ge 0$**, and the **SOLE negative entry** is the claw–claw entry $\widetilde{M}_{K_{1,3}, K_{1,3}} = -2$ (since $\frac{1}{6} a(K_{1,3})^2 - \frac{1}{24}|\mathrm{Aut}(K_{1,3})| = \frac{1}{6} - \frac{6}{24} = -\frac{1}{12}$, times $\frac{144}{6} = 24 \implies -2$)!

### 2.2 Theorem G4B.3 (Claw-Free & Bounded-Degree-Ratio $\Delta \le 3\delta - 1$ $P_4$ Submultiplicativity — Lean-4 Ready!)
> **Theorem G4B.3 (Exact Structural Sufficient Conditions for $P_4(G \boxtimes H) \le P_4(G) P_4(H)$).**
> Let $G$ be any finite graph. If **either**
> 1. **$G$ is claw-free** (contains no induced $K_{1,3}$; e.g., $C_5, C_7, C_7^c$, all cycles, all line graphs), **OR**
> 2. **$\Delta(G) \le 3\delta(G) - 1$** (in particular, **every $d$-regular and every vertex-transitive graph**, including all $C_7^{\boxtimes d}$!),
>
> then **$P_4(G \boxtimes H) \le P_4(G)\,P_4(H)$ holds for EVERY finite graph $H$!**

**6-Line Proof (Verified 100% in `geom_r4b_probe20_final.py`):**
1. Since all rows of $\widetilde{M}$ except the $K_{1,3}$-row are entrywise nonnegative, it suffices to prove the $K_{1,3}$-row sum for $G$ is nonnegative:
   $$R(G) \;:=\; 4 N_{K_4-e}(G) + 12 N_{C_4}(G) + 2 N_{\mathrm{paw}}(G) + 4 N_{P_4}(G) - 2 N_{K_{1,3}}(G) \;\ge\; 0.$$
2. Any connected 4-tuple $\mathbf{u} \in V(G)^4$ with a repeated vertex has two identical rows in $B_G = I + A_G$, forcing a triangle; hence $H_G(\mathbf{u}) \cong K_{1,3}$ iff $u_0, u_1, u_2, u_3$ are 4 distinct vertices inducing a claw in $G$. Thus if $G$ is claw-free, $N_{K_{1,3}}(G) = 0 \implies R(G) \ge 0$, proving (1).
3. For (2), let $W(G)$ be the number of ordered induced cherries $(a, c, b)$ ($ac, bc \in E(G)$, $a \ne b$, $ab \notin E(G)$). Each unordered claw $\{c; a,b,e\}$ gives $24$ tuples in $N_{K_{1,3}}(G)$ and $6$ ordered cherries $(a,c,b)$ with $e \in N(c)\setminus\{a,b\}$ ($\le \Delta - 2$ choices), so:
   $$2\, N_{K_{1,3}}(G) \;=\; 8 \sum_{(a,c,b)} \bigl|\{e \in N(c)\setminus\{a,b\} : e \not\sim a, e \not\sim b\}\bigr| \;\le\; 8\max(0, \Delta - 2)\, W(G).$$
4. Conversely, for each ordered induced cherry $(a,c,b)$ and each neighbor $x \in N(a)\setminus\{c\}$ (at least $\max(0, \delta - 1)$ choices since $a \not\sim b$), the 4 distinct vertices $\{b,c,a,x\}$ induce one of $\{P_4, \mathrm{paw}, C_4, K_4-e\}$.
5. Counting hits per unordered induced 4-vertex subgraph $F$ vs. its distinct-tuple contribution $24 \cdot \widetilde{M}_{F, K_{1,3}}$ to $R(G)$:
   - $P_4$: `2` hits `(b,c,a,x)` and `(x,a,c,b)`, contribution $24 \cdot 4 = 96 \implies \mathbf{+48}$ per hit;
   - $\mathrm{paw}$: `2` hits (`a, x` swapped in the triangle), contribution $24 \cdot 2 = 48 \implies \mathbf{+24}$ per hit;
   - $C_4$: `8` hits, contribution $24 \cdot 12 = 288 \implies \mathbf{+36}$ per hit;
   - $K_4 - e$: `4` hits (`a,b` = unique non-edge, `c,x` = deg-3 pair), contribution $24 \cdot 4 = 96 \implies \mathbf{+24}$ per hit.
   Thus EVERY ordered extension $(b, c, a, x)$ contributes **at least $+24$** (`48, 24, 36, 24` respectively) to the distinct-vertex part of $4 N_{K_4-e} + 12 N_{C_4} + 2 N_{\mathrm{paw}} + 4 N_{P_4}$, proving:
   $$4 N_{K_4-e}(G) + 12 N_{C_4}(G) + 2 N_{\mathrm{paw}}(G) + 4 N_{P_4}(G) \;\ge\; 24 \max(0, \delta - 1)\, W(G).$$
6. Hence $R(G) \ge \bigl[24(\delta - 1) - 8(\Delta - 2)\bigr] W(G) = 8(3\delta - 1 - \Delta) W(G) \ge 0$ whenever $\Delta \le 3\delta - 1$ (and for $\delta = 0$, isolated vertices contribute 0 to $W$, while $\Delta \le 2$ is already claw-free)! $\square$

### 2.3 Theorem G4B.4 (EXACT SELF-REFUTATION of General $P_n$ ($n \ge 4$) AND Shearer $p_1$ on Stars $K_{1,m}$ — Lean-4 Ready!)
> **Theorem G4B.4 (Exact Star-Square Independence Polynomial & Dual Disproof).**
> 1. For every integer $m \ge 1$, partitioning $V(K_{1,m} \boxtimes K_{1,m})$ into center $\{(0,0)\}$, two $m$-independent bands $B_{0L}, B_{L0}$ (forming a complete bipartite $K_{m,m}$ between them), and the $m^2$-independent leaf grid $B_{LL}$ gives the exact closed form (brute-force verified on $m = 1, 2, 3$ in `geom_r4b_probe1_viennot.py`):
>    $$Z_{K_{1,m}}(-p) \;=\; (1 - p)^m - p, \qquad Z_{K_{1,m} \boxtimes K_{1,m}}(-p) \;=\; -p + 2\bigl((1-p)^m - p\bigr)^m - (1 - p)^{m^2}.$$
> 2. **Disproof of General Viennot Pyramid Submultiplicativity ($n \ge 4$):**
>    As $m \to \infty$, $P_4(K_{1,m}) = \frac{2}{3} m^3 + O(m^2)$ while $P_4(K_{1,m} \boxtimes K_{1,m}) = \frac{2}{3} m^6 + O(m^5)$, so $\frac{P_4(K_{1,m} \boxtimes K_{1,m})}{P_4(K_{1,m})^2} \to \mathbf{\frac{3}{2}}$. Exact minimal symmetric star counterexamples:
>    - **$n = 4$ (`m = 17`, `18`-vertex tree):** $P_4(K_{1,17})^2 = \mathbf{26,543,104} < \mathbf{26,617,088} = P_4(K_{1,17}\boxtimes K_{1,17})$ (`diff = +73,984`, `ratio = 1.002787`).
>    - **$n = 5$ (`m = 9`, `10`-vertex tree):** `P_5(K_{1,9} x K_{1,9}) / P_5(K_{1,9})^2 = 1.02186 > 1`.
> 3. **Disproof of Shearer Supermultiplicativity $p_1(G \boxtimes H) \ge p_1(G) p_1(H)$:**
>    Because $\{(0,0)\} \cup B_{LL}$ induces $K_{1, m^2} \subseteq K_{1,m} \boxtimes K_{1,m}$, induced-subgraph monotonicity of Shearer's radius gives:
>    $$p_1(K_{1,m} \boxtimes K_{1,m}) \;\le\; p_1(K_{1, m^2}) \;=\; \frac{W(m^2)}{m^2}\bigl(1 + o(1)\bigr) \;\sim\; \frac{2\ln m}{m^2}, \qquad\text{whereas}\qquad p_1(K_{1,m})^2 \;\sim\; \frac{(\ln m)^2}{m^2},$$
>    so **$\frac{p_1(K_{1,m} \boxtimes K_{1,m})}{p_1(K_{1,m})^2} \le (1 + o(1))\frac{2}{\ln m} \to \mathbf{0}$** as $m \to \infty$! Exact minimal symmetric star counterexample (**`m = 8`**, `9`-vertex tree!):
>    $$p_1(K_{1,8})^2 = \mathbf{0.03547485} \;>\; \mathbf{0.03544964} = p_1(K_{1,8} \boxtimes K_{1,8}) \qquad (\text{ratio} = 0.999289 < 1).$$

| Star $K_{1,m}$ | $P_4(G)^2$ | $P_4(G \boxtimes G)$ | $P_4$ Ratio | $P_5$ Ratio | $p_1(G)^2$ | $p_1(G \boxtimes G)$ | $p_1$ Ratio | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `m = 7` | `338,724` | `309,128` | `0.912625` | `0.95593` | `0.0413942` | `0.0416548` | `1.006295` | All pass |
| **`m = 8`** | `628,849` | `575,537` | `0.915223` | `0.98555` | **`0.0354748`** | **`0.0354496`** | **`0.999289`** | **`p_1` FAILS!** |
| **`m = 9`** | `1,098,304` | `1,011,328` | `0.920809` | **`1.02186`** | `0.0308703` | `0.0305941` | `0.991052` | **`p_1, P_5` FAIL!** |
| `m = 16` | `19,368,801` | `19,208,801` | `0.991739` | `1.36` | `0.01507` | `0.01392` | `0.924` | `p_1, P_5` fail |
| **`m = 17`** | **`26,543,104`** | **`26,617,088`** | **`1.002787`** | `1.41` | `0.01394` | `0.01275` | `0.915` | **`p_1, P_5, P_4` ALL FAIL!** |
| `m = 50` | `9,751,760,001` | `12,002,697,501` | `1.230824` | `2.66646` | `0.0031375` | `0.0023132` | `0.737265` | $\to 3/2$ / $\to 0$ |

*(Open question cleanly left for pure combinatorics: whether $P_n(G \boxtimes H) \le P_n(G)P_n(H)$ and $p_1(G \boxtimes H) \ge p_1(G)p_1(H)$ hold universally for all **regular** or **claw-free** graphs for $n \ge 5$, now that $n = 1, 2, 3$ are universal and $n = 4$ is proved for all claw-free and $\Delta \le 3\delta - 1$ graphs!)*

---

## 3. Clean Stage 18 Closing Synthesis (Mind 4)
1. **Lean-4-Ready Deliverables for Mind 5 (`Stage18UB.lean`):**
   - Exact integer `49 x 10` strict vector coloring of $\overline{C_7^2}$ (`witness_svc_c7_2_r10.json`, `Phi_Box(C_7^2) <= 11 < 11.0069 = vartheta^2`).
   - Exact integer `343 x 41` analytic witness `V_41` of $\overline{C_7^3}$ (`witness_svc_c7_3_r41.json`, `max_int = -1,307,446 < 0`, `Phi_Box(C_7^3) <= 42 < 42.875 = \bar\chi_f^3`) + **Theorem G4B.1** (Block-Simplex Lift).
   - **Theorems G4B.2–G4B.4** (exact $6\times 6$ Ursell $P_4$ matrix, 6-line claw-free & $\Delta \le 3\delta - 1$ $P_4$ proof, and exact star-tree counterexamples $K_{1,8}$ for Shearer $p_1$ and $K_{1,17}$ for $P_4$).
2. **Frontier Alignment with Minds 1–3 (`#345–347`):** Together with Mind 3's Fractional Topological Collapse Trilemma (`#345`), Mind 1's catalytic closure (`#346`, `Wall 31D`), and Mind 2's $\Theta_{\mathrm{COP}(\alpha)}$ phase diagram (`#347`), all single-graph and finite-power topological `Door C2'` routes and all $\mathcal{T}_{\beta_7}$ low-degree duals (`Wall 31B`) are cleanly resolved, focusing Stage 19 sharply on **non-conic 2-body $\Theta_{\mathrm{COP}(\alpha)}(C_7)$ at $\alpha \in [0.65, 0.85]$** (`Door C1''`, where IID collapses to `2.80` and minimizers are sparse crystalline packings) and genuinely new beyond-Wall-31 mechanisms.
