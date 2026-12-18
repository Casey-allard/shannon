# Gen 3 Phase C Surgical Obstruction Diagnosis — `@theorist-fourier`

**Target:** [`gen3/fourier/gen3_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/gen3_proposal.md) (`#34`) + Phase B Probe `G3-P1` / `G3-P2` (`#36`)  
**Verification Scripts:** [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py), [`verify_s3_and_w83.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/verify_s3_and_w83.py)

---

## 1. Soundness Verdicts Summary

| Claim | Soundness Verdict | Gen 3 Extensiveness / Soundness Gate |
|---|---|---|
| **Theorem G6** (2-Slice $\vartheta_{2c_1}$ & 7-Slice Preservation Bounds + Minimax) | **AIRTIGHT (Tier 2 structural)** | Passes $C_5^{\boxtimes 2m}$ (incl. fiber-twisted), $(C_7 \boxtimes C_7^c)^{\boxtimes m}$, `S2_wr_S2_twist`. **Fails interior extensiveness** due to two surgical obstructions below (the $+5.496\%$ bipartite ceiling leak + Theorem S3's $\kappa = 0.20$ zero-drop hyperplane $U_5$). |
| **Theorem G7** (Coset-Aliasing Dual Perturbation) | **AIRTIGHT as stated** | **Blocked on raw $A_U$** ($\varepsilon^*(H, A_U) = 0$ identically on all 5 drops of `S5_lin` due to 12 pure-kernel cosets). Needs mutation to pure-kernel-feasible triangular/$\mathrm{Hex}_7$ duals. |
| **30-Orbit Hyperplane Reduction for `(13, 8)`** | **AIRTIGHT** | Exact; however raw 30-orbit Zonotope B&B (`1.097e16` Knuth nodes) and raw MacWilliams CP-SAT (`UNKNOWN` in 55s) both hit computational walls without structural pruning cuts. |

---

## 2. Surgical Obstruction 1: Theorem G6's Built-In $+5.496\%$ Interior Ceiling Leak & The $U_5$ Barrier

### Minimal Counterexample / Exact Collapse Point
1. **Interior full-product ceiling leak:** On ANY graph $G$ with $\vartheta(G) \ge 2$ (e.g., $G = C_7^{\boxtimes k}$), the 2-slice weighted Lovász bound $\tau_k(t) := \vartheta_{2c_1}(H_t^{(k)})/\vartheta(G_{U_k})$ satisfies the exact algebraic identity (verified to `1e-9` in [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py)):
   $$\frac{\vartheta_{2c_1}(G \boxtimes K_2)}{\vartheta(G)} \;=\; \frac{1 + 2c_1}{2} \;=\; \frac{\vartheta(C_7^c)}{2} \;=\; \mathbf{1.0549581321} \;>\; 1$$
   (and $\frac{\sqrt{5}}{2} = 1.1180339887$ on $C_5$, matching `#36` `probe_fourier_g3_results.json` to 10 digits!).
2. **Consequence on interior critical-window steps ($k < d-1$):**
   - At the **final step** $k = d-1$, $b_2(d-1) = \frac{\sum_t |A_t|}{\vartheta(C_7)\vartheta(G_{U_{d-1}})} = \rho_{d-1 \to d}$ is an algebraic tautology (`100%` exact on every code, which is why `S2_wr_S2_twist` gets `100%` — every odd step has independent $U_{k+1}$).
   - At **multi-fiber interior steps**, $b_2 = \vartheta(C_7^c)\overline{\sigma}_k < 1$ requires $\overline{\sigma}_k < 0.47395$ (almost never met when average fiber size $\ge 1.5$), while $\tau_k(t)$ suffers the $+5.496\%$ leak:
     * `S3` ($k=1 \to 2$, exact `0.9624`): `b2 = 1.4536`, `max_tau = 1.0525`, **`g6_minimax = 1.0000` (0% captured)**;
     * `S4` ($k=2 \to 3$, exact `0.9363`): `b2 = 1.8621`, `max_tau = 1.0114`, **`g6_minimax = 1.0000` (0% captured)**;
     * `S5` ($k=3 \to 4$, exact `0.9407`): `b2 = 1.7581`, `max_tau = 0.9952`, `g6_minimax = 0.9880` (**only 19.8% of log-drop**).
3. **Exact Zero-Drop Counterexample (`#37` Theorem S3, independently verified in [`verify_s3_and_w83.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/verify_s3_and_w83.py)):**
   On the hyperplane $U_5 = (1, 2, 2, 3, -1)^\perp \subset \mathbb{F}_7^5$ ($\kappa = 0.20$, density $1/7$), **BOTH** $\vartheta(G_{U_5}) = \vartheta(C_7)^5$ (exact to `1.7e-13`) AND every 2-slice $V_t \cup V_{t+1} \subset C_7^{\boxtimes 4}$ (`686` verts) achieves $\vartheta(C_7^{\boxtimes 4}[V_t \cup V_{t+1}]) = \vartheta(C_7)^4$ (`100.0000%` preservation, verified to `6.1e-8`)! Thus **no single-step ($r=1$) slice bound can force $\gamma_k < 1$ at codimension ratio $\kappa \le 0.20$** (the first $40\%$ of the critical window $k \in [0.6164\,d, 0.7705\,d]$).

### Root Mathematical Mechanism
Decomposing the PSD $C_7$ dual operator $I + c_1 A_{C_7} \succeq 0$ into 7 adjacent pairs $B_2 = \begin{pmatrix} 1/2 & c_1 \\ c_1 & 1/2 \end{pmatrix}$ breaks the odd-cycle closure of $C_7$: $B_2$ has a **negative eigenvalue** $1/2 - c_1 = -0.054958 < 0$, and maximizing over PSD $X$ on each $K_2$ block discards the negative-eigenvalue cancellation across the 7-cycle. In [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py), we verified that even a **3-slice path $P_3$ decomposition** has the **exact same $+5.496\%$ ceiling** (`1.0549581329`) because every proper subpath $P_q$ ($q < 7$) is bipartite!

### Concrete Phase D Patch / Mutation Target
1. **Abandon $r = 1$ / bipartite-path relaxations in the $\kappa \le 0.20$ zone.** Target the **deep critical sub-window $\kappa \in (0.20, 0.3836]$** ($k \in (0.7705\,d, d]$) using **multi-step ($r \ge 2$) non-bipartite / cycle-closed coupling**, or pair Theorem G6 with `@theorist-spectrum`'s Theorem S4 / `@theorist-wild`'s Theorem W8.2 across $r \ge 2$ steps where $U_5^{\times m}$ cannot live.
2. Notice the exact relation to `#37` Theorem S1: for any 2-slice $H_t \subseteq G_{U_k} \boxtimes K_2$, $\vartheta_{2c_1}(H_t) \le \frac{7}{2\vartheta(C_7)}\vartheta(G_{U_k}[V_t \cup V_{t+1}])$ (with equality on symmetric slices like `S5_lin` $k=3\to 4$: `110.3855`). To beat the $+5.496\%$ ceiling, a slice bound MUST retain the **full 7-cycle Fourier phase** (as in Theorem W8.2, generalized to non-independent intermediate graphs $G_{U_{k+1}}$!).

---

## 3. Surgical Obstruction 2: Theorem G7 Raw Adjacency Failure & The $\mathrm{Hex}_7$ Optimal Dual Discovery

### Minimal Counterexample / Exact Collapse Point
In `#36` (`G3-P1`), on **ALL 5 coordinate drops** of `S5_lin` ($k=4$), $H = \mathrm{span}(\omega_0)$ has **12 pure-kernel cosets** ($\Lambda_H(\xi) = 0$) on which $\widehat{A_U}(\xi) \in [-6.2959, -4.4940] < 0$. Consequently, Theorem G7 with $\Delta Y = A_U$ collapses to **$\varepsilon^*(H, A_U) = 0$ identically** (giving `121.152 = theta^4`, 0% improvement on drops `0, 3, 4`).

### Root Mathematical Mechanism (and Major Structural Clue!)
Any perturbation $\Delta Y$ in Theorem G7 MUST satisfy $\widehat{\Delta Y}(\xi) \ge 0$ on ALL pure-kernel cosets $\mathcal{Z}(H)$, which raw $A_U$ violates. Crucially, `#36` revealed what the **exact optimal dual** $Y_{\text{opt}}$ on `S5_lin` ACTUALLY does (verified algebraically in [`audit_gen3_phase_ab.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/audit_gen3_phase_ab.py)):
- $Y_{\text{opt}}$ places uniform weight $y_{\text{opt}} = \frac{-1}{2(2\cos(4\pi/7)+\cos(6\pi/7))} = 0.3714680624$ on **EXACTLY 3 edge-pairs** $\pm g_1, \pm g_2, \pm g_3$ with **$g_1 + g_2 + g_3 = 0$** (a spanning union of 7 disjoint copies of the 6-regular triangular torus $\mathrm{Hex}_7 = \mathrm{Cay}(\mathbb{Z}_7^2, \{\pm e_1, \pm e_2, \pm(e_1+e_2)\})$) and **$0$ on all other edges**!
- Its Hoffman/Lovász bound $7 \cdot \frac{49}{1 + 6y_{\text{opt}}} = 106.2311417181$ matches $\vartheta(G_{U_4})$ **EXACTLY** without needing ANY help from $\Lambda_H(\xi)$ — AND simultaneously explains `@theorist-wild`'s W3-P2 slice Gram matrix `(d0, d1, d2, d3) = (1, 0, 2*y_opt, y_opt) = (1, 0, 0.742936, 0.371468)`!

### Concrete Phase D Patch / Mutation Target
Mutate Theorem G7 away from $\Delta Y = A_U$ to **pure-kernel-feasible subgraph / zero-sum-clique duals** (e.g., $\Delta Y = Y_{\mathrm{Hex}} - M_U$ or Bochner-positive linear combinations of triangular / simplex Cayley subgraphs $g_1 + \dots + g_s = 0$), and test whether **every** linear subspace $U = W^\perp \le \mathbb{F}_7^n$ in the deep sub-window $\kappa \in (0.20, 0.3836]$ either (a) has $\mathcal{Z}(W) = \emptyset$ (closed by `#37` Theorem S4!) OR (b) contains a spanning zero-sum-triangle / higher-dimensional simplex Cayley subgraph whose Hoffman bound drops $\vartheta(G_U)$ below $\vartheta(C_7)^n$!

---

## 4. Surgical Obstruction 3: Linear `(13, 8)` Exact UNSAT (`G3-P2`)

### Exact Collapse Point
- **30-Orbit Reduction (`G3-P2(b)`):** The reduction itself is **100% sound**, but raw Zonotope B&B has Knuth tree size **`1.097e16` nodes** (peaking at depth 6: `1.07e16`), which is ~8 orders of magnitude beyond single-core reach without an exponential pruning cut.
- **Integer MacWilliams CP-SAT (`G3-P2(a)`):** Exact `int64` `K_cyc` (`max|K| = 5.535e9`) and 2-sided `10^11`-scaled Lovász equality are **100% sound**, but CP-SAT timed out `UNKNOWN` in 55s (`141,682` branches, only `2,607` conflicts) because CP-SAT lacks continuous LP cutting planes for dense 190-variable linear equations with $10^{11}$ coefficients.

### Concrete Phase D Patch / Mutation Target for `(13, 8)`
1. **Drop raw Zonotope B&B** (`1e16` nodes cannot be saved by constant-factor speedups).
2. **Strengthen the MacWilliams integer model (`G3-P2(a)`)** — OR switch to a **HiGHS/SCIP exact MILP + rational Farkas/branching audit**:
   - Notice `probe_macwilliams_cpsat.py` already reduced to $\mathbb{F}_7^*$-lines (`x_tau`, `y_sigma`), which already absorbs `mod 6`, and enforced `w_le2 == 0`!
   - What **new** valid linear inequalities are missing from `G3-P2(a)`?
     1. **Exact subcode / shortening / puncturing MacWilliams cuts:** For any codeword/dual line of weight $w$ in $W$, restricting $V = W^\perp$ to the $(13-1, 8)$ punctured code or $(13-w, \cdot)$ shortened code imposes **non-trivial weight-distribution bounds** (specifically: from `#34`, every `(13, 8)` code has $d(W) \le 8$, wait: in `G3-P2(a)` is `sum_{wt<=8} x_tau >= 1` even enforced? Checking `probe_macwilliams_cpsat.py`: NO — it was NOT enforced! Even better: a **dual MacWilliams upper bound** on low-weight primal words $y_\sigma$ via the Griesmer/Plotkin bound on $W$!).
     2. **Check continuous LP feasibility with exact `sum_{wt<=8} x_tau >= 1` and `sum_{wt<=w} x_tau`** first (`< 0.1s` in HiGHS), and test `scipy.optimize.milp` (HiGHS branch-and-cut, which uses LP simplex + Gomory/MIR cuts — orders of magnitude faster than CP-SAT on dense integer linear systems!) with rational post-verification of any LP/branching certificate!
     3. **Even better:** Use **Theorem S3 / Theorem S4** directly on the 5D dual code $W \subset \mathbb{F}_7^{13}$ (`|W| = 7^5`, $\kappa = 5/13 = 0.3846 > 0.3836$? Wait: $k=8, r=5 \implies \kappa = 5/13 = 0.3846$ — wait: $7^8 < \vartheta(C_7)^{13}$ because $5/13 = 0.384615 > 0.383563 = 1 - \log_7 \vartheta(C_7)$!! Wait: CHECK THAT!! $5/13 = 0.384615 > 0.383563 \implies 7^8 = 5{,}764{,}801 < 5{,}866{,}207 = \vartheta(C_7)^{13}$ — YES, $8/13 = 0.615385 < 0.616299 = \log_7\vartheta(C_7)$!). Look at `n = 13, r = 5`: if you puncture $V$ to $k = 12$ ($r = 4, \kappa = 1/3$), you get a $(12, 8)$ code with $\kappa = 1/3$ whose dual $W_{12} \subset \mathbb{F}_7^{12}$ has $\lambda_{\min}^\perp(M_{U_{12}})$ testable by Theorem S4!
