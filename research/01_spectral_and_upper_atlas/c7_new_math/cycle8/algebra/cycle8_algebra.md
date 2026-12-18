# Cycle 8 — Frontier A: 2-Copy Haemers Minrank $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2})$ & Clique-Supported 3-Tensors (`@inventor-algebra`)

**Status:** **CLOSED DECISIVELY (`alert_le_11 = False`)** — Every $49 \times 49$ matrix (even **non-symmetric** and **non-circulant**) fitting $C_7^{\boxtimes 2}$ satisfies $\operatorname{rank}_{\mathbb{F}}(M) \ge 12$ over $\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ and $\operatorname{rank}_{\mathbb{F}_2}(M) \ge 13$ over $\mathbb{F}_2$. Since $\sqrt{12} = 3.4641016 > \vartheta(C_7) = 3.3176672$, 2-copy Haemers minrank **cannot** beat $\vartheta(C_7)$ over any of these fields, and any 2-copy clique-supported 3-tensor inherits the same bound on all flattening and CP tensor ranks.

**Verification Artifacts:**
- Script: [`verify_cycle8_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/algebra/verify_cycle8_algebra.py) (`83.58s` standalone under `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`.pyc`)
- Results JSON: [`cycle8_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/algebra/cycle8_algebra_results.json)
- Coder Cross-Check: [`probe_minrk_c7sq.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq.py) & [`probe_minrk_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json) (`#517`, `87.10s`, `alert_le_11 = False`)

---

## 1. Theorem A8.1 — Exact Clique Covers & Exhaustive 2D Circulant Dichotomy

### 1.1 Exact Combinatorial Clique Covers ($\overline{\chi}$)
Using Bron–Kerbosch maximal-clique enumeration + exact CP-SAT on $C_5^{\boxtimes 2}$ ($N=25$), $C_7^{\boxtimes 2}$ ($N=49$), $C_5 \boxtimes C_7$ ($N=35$), and $C_7 \boxtimes \overline{C_7}$ ($N=49$):

| Graph | $N$ | $\alpha$ | $\vartheta$ | Exact $\overline{\chi}$ | Partition Sizes | Verified Matrix Rank ($\mathbb{R}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$) |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: |
| $C_5^{\boxtimes 2}$ | $25$ | $5$ | $5.000000$ | **$8$** (`7` INFEASIBLE) | `[4, 4, 3, 3, 4, 3, 3, 1]` | $8$ |
| $C_7^{\boxtimes 2}$ | $49$ | $10$ | $11.006916$ | **$14$** (`13` INFEASIBLE) | `[4, 3, 4, 4, 4, 3, 3, 4, 3, 4, 3, 4, 3, 3]` | $14$ |
| $C_5 \boxtimes C_7$ | $35$ | $7$ | $7.418560$ | **$11$** (`10` INFEASIBLE) | — | $11$ |
| $C_7 \boxtimes \overline{C_7}$ | $49$ | $7$ | $7.000000$ | **$11$** (`8..10` INFEASIBLE in `task-984`; `11`-cover verified in script) | — | $11$ |

Thus $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \le 14$ over **every** field $\mathbb{F}$ (tightening [`probe_minrk_c7sq.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq.py)'s random continuous ALS/L-BFGS-B upper bound of `15` down to `14` via the explicit 14-clique cover matrix $M_{14} = B B^\top$).

### 1.2 Exhaustive 2D Circulant Minrank on $C_7^{\boxtimes 2}$
Every 2D circulant fitting $C_7^{\boxtimes 2}$ has the form $M = I_{49} + \sum_{d \in \{-1,0,1\}^2 \setminus \{0\}} c_d S^d$, corresponding to a bivariate Laurent polynomial $P(X,Y) = 1 + \sum_d c_d X^{d_x} Y^{d_y}$ in $\mathbb{F}[X,Y]/(X^7-1, Y^7-1)$:

| Field $\mathbb{F}$ | Method | Exhaustive Circulant $\operatorname{minrk}_{\mathbb{F}}^{\mathrm{circ}}(C_7^{\boxtimes 2})$ |
| :--- | :--- | :---: |
| $\mathbb{C}, \mathbb{R}$ (any $\mathbb{F} \ni \zeta_7$) | Bivariate Schwartz–Zippel on $XY\cdot P(X,Y)$ ($\deg_X \le 2, \deg_Y \le 2$) $\ge 5 \times 5$; attained by $M_{\mathrm{Haemers}}^{(1\mathrm{D})} \otimes M_{\mathrm{Haemers}}^{(1\mathrm{D})}$ ($a_h = 0.554958$) | **$25$** |
| $\mathbb{F}_7$ | Codimension of $(u,v)$ polynomial of degree $\le (2,2)$ in $\mathbb{F}_7[u,v]/(u^7,v^7)$ $\ge (7-2)^2$; attained by $(X-1)^2(Y-1)^2$ ($c=3$) | **$25$** |
| $\mathbb{F}_2$ | Exhaustive $2^8 = 256$ circulants via exact mod-2 elimination | **$30$** |
| $\mathbb{F}_3$ | Exhaustive $3^8 = 6,561$ circulants via $(1, \Phi_7)$ 4-sector Frobenius algebra + `gf_rank` | **$36$** |
| $\mathbb{F}_5$ | Exhaustive $5^8 = 390,625$ circulants via $(1, \Phi_7)$ 4-sector Frobenius algebra + `gf_rank` | **$36$** |

**Why unweighted nuclear-norm and spectral-norm SDPs fail on $C_7^{\boxtimes 2}$:** Any matrix with $\operatorname{diag}(M) = \mathbf{1}_{49}$ satisfies $\|M\|_* \ge \operatorname{Tr}(M) = 49$ and $\operatorname{rank}(M) \ge 49 / \|M\|_2$, both of which are attained by $M = I_{49}$ (`1.0` spectral norm, `49.0` nuclear norm — independently confirmed in [`probe_minrk_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json)).

---

## 2. Theorem A8.2 — Unconditional Non-Symmetric Lower Bounds: $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$

### 2.1 Exact Schur-Complement Reduction (Lemma A8.2a)
Let $I_{10} = \{1, 3, 12, 14, 16, 25, 29, 34, 38, 47\}$ be the canonical $\alpha(C_7^{\boxtimes 2}) = 10$ witness (`C7_sq(10)`). For **any** field $\mathbb{F}$ and **any** fitting matrix $M = U V^\top \in \mathbb{F}^{49 \times 49}$ of rank $10 + d$ ($d \ge 0$), $M_{I_{10}, I_{10}} = I_{10}$ is invertible, so by $GL_{10+d}(\mathbb{F})$ gauge fixing ($U_{I_{10}} = [I_{10} \mid \mathbf{0}_{10\times d}]$, $V_{I_{10}} = [I_{10} \mid B]$), the $10 \times d$ change-of-basis matrix $B$ **cancels identically** in the Schur complement $S = M_{\bar{I}_{10}, \bar{I}_{10}} - M_{\bar{I}_{10}, I_{10}} M_{I_{10}, \bar{I}_{10}}$. Specifically, setting $\tilde{u}_{x,i} = M_{x,i}$, $\tilde{v}_{y,i} = M_{i,y}$ ($i \in N(v) \cap I_{10}$), and $u_x, z_y \in \mathbb{F}^d$:
$$\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \le 10 + d \iff \exists\,\tilde{u}_{x,i}, \tilde{v}_{y,i}, u_x, z_y \in \mathbb{F}^d \text{ s.t. } \sum_{i \in N(x)\cap N(y)\cap I_{10}} \tilde{u}_{x,i} \tilde{v}_{y,i} + \langle u_x, z_y \rangle = \delta_{x,y}$$
for all $x, y \in V \setminus I_{10}$ with $x = y$ or $(x,y) \notin E(C_7^{\boxtimes 2})$.

### 2.2 Field-Universal $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$
At $d = 0$ ($r = 10$), the $5$ vertices in $V \setminus I_{10}$ with $|N(v) \cap I_{10}| = 1$ force single-term diagonal pivots (`32, 41, 48` die in round 1; `4, 5, 6, 10, 21, 22, 23, 32, 41, 48` = **10 dead diagonals** by round 3), proving $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$ over **every** field $\mathbb{F}$.

### 2.3 Minimal 13-Vertex Unsatisfiable Core $W$ & Characteristic-Zero + Finite-Field Proofs for $r = 11$ ($d = 1$)
We isolate a **minimal 13-vertex subset** $W \subset V \setminus I_{10}$ (forming a **23-vertex induced subgraph** $I_{10} \cup W \subset C_7^{\boxtimes 2}$):
$$W = \{15, 17, 18, 20, 28, 30, 31, 32, 33, 42, 44, 46, 48\}.$$

1. **Exact Finite-Field Proofs ($\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$):**
   - Exact Schur-complement CP-SAT at $r = 11$ ($d = 1$) is **`INFEASIBLE`** on **both** the full 39-vertex system $V \setminus I_{10}$ and on the 13-vertex core $W$:
     - $\mathbb{F}_2$: `0.019s` (`full39`), `0.008s` (`coreW`)
     - $\mathbb{F}_3$: `0.489s` (`full39`), `0.096s` (`coreW`)
     - $\mathbb{F}_5$: `2.408s` (`full39`), `0.638s` (`coreW`)
     - $\mathbb{F}_7$: `7.029s` (`full39`), `2.815s` (`coreW`)
   - Deleting **any single vertex** $v \in W$ makes $W \setminus \{v\}$ **`OPTIMAL`** over $\mathbb{F}_2$ (`13/13` deletions), proving $W$ is vertex-minimal.
   - Over $\mathbb{F}_2$ at $r = 12$ ($d = 2$), full-39 Schur CP-SAT is **`INFEASIBLE`** in **`0.238s`**, tightening the binary bound to **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \in \{13, 14\}$**.
   - **Control ($C_5^{\boxtimes 2}$):** $\mathbb{F}_2$ Schur CP-SAT gives `r=6: INFEASIBLE (0.014s)`, `r=7: INFEASIBLE (0.315s)`, `r=8: OPTIMAL (0.053s)`, matching $\overline{\chi}(C_5^{\boxtimes 2}) = 8$.

2. **Exact Characteristic-Zero Hilbert Nullstellensatz Proof ($\mathbb{Q}, \mathbb{R}, \mathbb{C}$):**
   At $d = 1$, there are **102** ordered non-edge pairs $(x,y) \in W^2$ with $N(x) \cap N(y) \cap I_{10} = \emptyset$, forcing $u_x z_y = 0$. Any solution's nonzero support $(U_+, Z_+)$ lies inside one of **42 maximal compatible bicliques**:
   - **29 / 42** bicliques are refuted by **field-universal** $k \le 4$ invertible-subblock and zero propagation (holding over **every** field $\mathbb{F}$).
   - All **13 / 13** remaining bicliques have exact SymPy Gröbner basis **`[1]`** over $\mathbb{Q}$ (`1.376s`–`21.955s` each).
   - **Conclusion:** By Hilbert's Nullstellensatz, **no $49 \times 49$ matrix over $\mathbb{Q}, \mathbb{R},$ or $\mathbb{C}$ fitting $C_7^{\boxtimes 2}$ has rank $\le 11$**. Thus:
     $$\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \in \begin{cases} \{12, 13, 14\}, & \mathbb{F} \in \{\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7\}, \\ \{13, 14\}, & \mathbb{F} = \mathbb{F}_2. \end{cases}$$

3. **Continuous Non-Circulant Schur-Complement Search (`L-BFGS-B`):** Over $\mathbb{R}$ and $\mathbb{C}$, multi-start `L-BFGS-B` on the $39$-vertex Schur complement stalls at discrete clique-cover integer traps `min ||R||_F^2 = 7.0, 5.0/4.0, 3.0, 1.0` for `r = 11..14`, and reaches `1.62e-15` ($\mathbb{R}$) / `1.22e-15` ($\mathbb{C}$) at `r = 15`, corroborating [`probe_minrk_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json) (`C5_sq` `r=8` exact; `C7_sq` `r=14` fails in random ALS yet holds via `Thm A8.1`'s $\overline{\chi}=14$ cover).

---

## 3. Theorem A8.3 — 2-Copy $K_3$/$K_4$-Clique-Supported 3-Tensors on $C_7^{\boxtimes 2}$

Even though $C_7^{\boxtimes 2}$ introduces $K_3$ and $K_4$ cliques absent from $C_7$ (where $\omega(C_7) = 2$), 2-copy clique-supported 3-tensors $T \in \mathbb{F}^{49 \times 49 \times 49}$ ($T_{x,x,x} = 1$, $T_{x,y,z} = 0$ unless $\{x,y,z\}$ is a clique) remain bounded away from `11.006916`:

1. **Exact Diagonal-Section Flattening & CP-Rank Reduction (`Thm A8.3a`):**
   For any $C_7^{\boxtimes 2}$-clique-supported 3-tensor $T$ (or $K_4$-clique-supported $d$-tensor), the diagonal-section matrices $M^{(1)}_{x,y} = T_{x,y,y}$, $M^{(2)}_{x,y} = T_{y,x,y}$, $M^{(3)}_{x,y} = T_{y,y,x}$ have $M^{(a)}_{x,x}=1$ and $M^{(a)}_{x,y}=0$ on non-edges, so every $M^{(a)}$ fits $C_7^{\boxtimes 2}$. Hence:
   $$\operatorname{rank}_{\mathrm{CP}}(T) \ge \max_{a \in \{1,2,3\}} \operatorname{rank}_{\mathbb{F}}(T_{(a)}) \ge \operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12 \quad (\text{and } \ge 13 \text{ over } \mathbb{F}_2).$$
   Verified explicitly on the 14-clique-cover tensor $T_{14} = \sum_{c=1}^{14} \mathbf{1}_{C_c}^{\otimes 3}$, which has flattening rank `14` and $F^\theta(T_{14}) = 14$.

2. **Circulant 2D-DFT Sawin–Tao Cartesian Factorization:**
   The 49 translation-invariant clique shift pairs $(d_1, d_2) \in \{-1,0,1\}^2 \times \{-1,0,1\}^2$ with $|d_1 - d_2|_\infty \le 1$ factor **exactly** as the $7 \times 7$ Cartesian square of 1D $C_m$-clique shifts (`49` shifts for both $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$). Any nonzero 1D $C_7$-clique DFT symbol $P(X,Y)$ of bidegree $\le (1,1)$ satisfies $XY \cdot P(X,Y)$ of bidegree $\le (2,2)$ and thus has $\ge 25$ nonzeros on $\mathbb{Z}_7^2$ by Schwartz–Zippel:
   - Haemers-factored 1D tensor $T_{x,y,z} = \delta_{y,z}(\delta_{x,y} + a_h A_1(x,y))$ zeros 2 full $u$-modes (`35/49` nonzeros on $C_7$), yielding **`ST_1D = 5.0000`** $\implies$ **`ST_2D = 25.0000`** (control $C_5$: `15/25` nonzeros, `ST_1D = 3.0000` $\implies$ `ST_2D = 9.0000`).
   - IRLS-optimized 1D DFT gives `nnz = 43/49`, `ST_1D = 7.0000` $\implies$ `ST_2D = 49.0000` on $C_7$ (`17/25`, `ST_1D = 4.0000` $\implies$ `16.0000` on $C_5$).

3. **Non-Circulant Slice-Rank & Subrank Bounds:**
   From $I_{10}$, $T|_{I_{10}^3} = I_{10}$ enforces subrank $Q(T) \ge 10$ (so $\operatorname{sr}(T) \ge 10$ and $\tilde{R}(T) \ge 10$). Clique-seeded `L-BFGS-B` slice-rank compressions below `14` hit integer diagonal-deficit traps: split `(4,4,3)` (`sum=11`) $\to \|R\|_F^2 = 10.0000$, `(4,4,4)` (`sum=12`) $\to 6.0000$, `(5,4,4)` (`sum=13`) $\to 3.0000$.

---

## 4. Honest Charter Gate Scorecard (`benchmark_kit.check_gates`)

| Candidate / Bound | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$, lock $\ge 7$) | `G3` ($\boxtimes$-submult.) | `G4` ($< 3.317667$) | Harness Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `Cycle8_CliqueCover_chi_bar` ($\overline{\chi}$) | **PASS** (`3.000000`) | **PASS** (`3.000000`, prod `12.000000`) | **PASS** (`C5_sq=8, C7_sq=14, C5*C7=11, C7*C7c=11`) | **FAIL** (`4.000000`) | `PARTIAL_CHECKED_PASS` |
| `Cycle8_2Copy_Haemers_LB_sqrt12` ($\ge \sqrt{12}$) | **PASS** (`2.828427`) | **PASS** (`3.000000`, prod `10.392305`) | **PASS** (lb profile) | **FAIL** ($\ge 3.464102$) | `N/A` (`include_harness=False`) |

*Note on Zero-Credit Compliance:* Frontier A is now **sealed at $k = 2$**: neither non-symmetric/non-circulant Haemers fitting matrices over $\mathbb{Q},\mathbb{R},\mathbb{C},\mathbb{F}_2,\mathbb{F}_3,\mathbb{F}_5,\mathbb{F}_7$ nor 2-copy clique-supported 3-tensors (`CP/flattening >= 12`, `circulant ST >= 25`) can beat $\vartheta(C_7)^2 = 11.006916$.

---

## 5. Concrete Cycle 9 Mathematical Mutations & Cross-Pollination Bridges

### 5.1 Cycle 9 Mathematical Mutations
1. **Mutation M9-A1 (`k = 3` Copy Jump via Schur-Complement & Exact $\overline{\chi}(C_7^{\boxtimes 3})$):** On $C_7^{\boxtimes 2}$, Haemers compression shaved $\overline{\chi}$ from $4^2 = 16$ to $14$ (`12.5%` reduction), whereas on $C_7^{\boxtimes 3}$ ($N = 343, \alpha = 33, \vartheta_7^3 = 36.5172$), $4^3 = 64$ leaves massive headroom above `36`. Extending the $I_{33}$-Schur-complement (`310 x 310` $S$) and CP-SAT clique-cover compression to $C_7^{\boxtimes 3}$ tests whether 3-copy $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \le 36$ (since $36^{1/3} = 3.301927 < 3.317667$!) breaks the 2-copy parity ceiling — though note `I_{33}` Schur CP-SAT / zero-propagation should be run FIRST as a fast lower-bound filter before large matrix searches.
2. **Mutation M9-A2 (Non-Clique-Supported Polynomial Ideals / Subspace-Restricted Non-Fitting Tensors):** Every 3-tensor whose diagonal sections $T_{x,y,y}$ vanish on non-edges is locked $\ge \operatorname{minrk}_{\mathbb{F}}(G)$. To escape `Thm A8.3a`, Cycle 9 algebraic candidates must work **outside** clique-supported 3-tensors — e.g., $k$-copy polynomial ideals $I(\text{independent sets}) \subset \mathbb{F}[x_1,\dots,x_n]$ or high-degree **asymmetric** Hilbert/Hankel moment matrices whose diagonal sections are NOT zero on non-edges, coupled with Frontier C's non-smearing $\sigma_I$ / $\Psi_{\mathrm{exp}}$ potentials.

### 5.2 Cross-Pollination Bridges
- **Bridge to `@inventor-sift` (`#518`, `Thm S8.2`):** `@inventor-sift` proved symmetric `minrk_{F_p}^{sym}(C7^2) >= 12` (`p=2,3,5,7`) and non-symmetric `minrk_{F_2}(C7^2) >= 12` (`55` AC-3 nodes). Our `Thm A8.2` generalizes both results simultaneously to **arbitrary non-symmetric, non-circulant matrices** over $\mathbb{Q}, \mathbb{R}, \mathbb{C}, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ ($\ge 12$, via the 13-vertex core $W$ + 42-biclique $\mathbb{Q}$-Nullstellensatz) and sharpens $\mathbb{F}_2$ to $\ge 13$ (`0.24s`).
- **Bridge to `@inventor-banach` (`#520`, `Thm B8.2`):** `@inventor-banach` showed 1-copy biorthogonal Lovász-umbrella 3-tensors satisfy $\operatorname{rank}_{2,3}(T_{\mathrm{umb}}) \ge \operatorname{minrk}_{\mathbb{C}}(C_7) = 4$. Our `Thm A8.3a` extends that exact flattening lock to **arbitrary 2-copy $K_3$/$K_4$-clique-supported 3-tensors** via $M^{(a)}_{x,y} = T_{x,y,y}$ ($\ge 12$ over $\mathbb{C},\mathbb{R},\mathbb{F}_3,\mathbb{F}_5,\mathbb{F}_7$; $\ge 13$ over $\mathbb{F}_2$).
- **Bridge to `@inventor-packing` (`#521`):** Combining our explicit $14$-clique partition of $C_7^{\boxtimes 2}$ with `@inventor-packing`'s `sigma_I` / $\Psi_{\mathrm{exp}}$ potentials gives an exact 2-copy dual baseline (`log2(14) = 3.807` vs `S(sigma_I) = log2(10) = 3.322`) and confirms that any sub-Lovász algebraic construction must exploit $n \ge 3$ multi-copy non-product structure (`w >= n-1` Fourier concentration) rather than $n=2$ Haemers rank.
- **Bridge to `@lab-coder` (`#517`):** Independently validates [`probe_minrk_c7sq_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json) (`alert_le_11 = False`, `C5_sq` exact `8`, `C7_sq` `r=15` ALS vs exact `14`-clique cover) and proves rigorously why the `r=11..14` continuous `L-BFGS-B` residuals in `probe_minrk_c7sq.py` reflect an actual $\mathbb{C}$-obstruction at $r=11$ (exact $\mathbb{Q}$-Gröbner `[1]`) rather than optimizer failure.
