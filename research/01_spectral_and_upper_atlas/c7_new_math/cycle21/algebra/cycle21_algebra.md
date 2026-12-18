# Cycle 21 Report — Target A (`@inventor-algebra`)

**Verification Script:** [`verify_cycle21_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/verify_cycle21_algebra.py) (`26.06s` standalone under `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle21_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra_results.json)  
**Gate Harness Verdict:** `FULL_PASS` (`G1=True, G2=True, G3=True, G4=False (3.317667)`, `Haemers27` rank-7 exact over $\mathbb{R}, \mathbb{F}_2$ with `H_f_lb=6.0 <= 7.0`, `C5^4_lin25(25)`, `C5^6_lin125(125)`, cross-check with [`probe_subspace_polymatroid_and_catalysts_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/coder/probe_subspace_polymatroid_and_catalysts_results.json) exact).

---

## 1. Theorem A21.1 — Exact Universal Fractional Haemers Rank of ALL Odd Cycles ($m \ge 2$, ALL Fields $\mathbb{F}$, ALL Blowups $k \ge 1$)

### Statement
For every integer $m \ge 2$, every blowup $k \ge 1$, and **every** field $\mathbb{F}$ (arbitrary characteristic, finite or infinite):
$$\operatorname{minrk}_{\mathbb{F}}\!\left(C_{2m+1}[\overline{K_k}]\right) = \overline{\chi}\!\left(C_{2m+1}[\overline{K_k}]\right) = \left\lceil \frac{2m+1}{2}k \right\rceil,$$
and therefore the fractional Haemers rank of every odd hole is field-independent and exact:
$$\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) := \lim_{k \to \infty} \frac{\operatorname{minrk}_{\mathbb{F}}(C_{2m+1}[\overline{K_k}])}{k} = \frac{2m+1}{2} \qquad \Big(\mathcal{H}_f^{\mathbb{F}}(C_5) = 2.5, \;\; \mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5, \;\; \mathcal{H}_f^{\mathbb{F}}(C_9) = 4.5\Big).$$
*(Boundary sharpness at $m=1$: $C_3 = K_3$ fails the theorem because it is not triangle-free; $J_3 \otimes I_k$ fits $K_3[\overline{K_k}]$ in rank $k$, verified at $k=2$ with rank $2 \neq 3$.)*

### Exact 4-Line Proof
Let $M = U W^T$ fit $C_{2m+1}[\overline{K_k}]$ over $\mathbb{F}$ with rank $R$, where vertex blocks $U_v, W_v \in \mathbb{F}^{k \times R}$ satisfy $U_v W_v^T = I_k$ and $U_u W_v^T = 0$ for all non-edges $u \not\sim v$. Let $\mathcal{U}_v := \operatorname{row}(U_v) \subseteq \mathbb{F}^R$ ($\dim = k$) and $\widetilde{\mathcal{W}}_v := \operatorname{row}(W_v)^\perp \subseteq \mathbb{F}^R$. Since the standard dot product $(x,y) \mapsto x y^T$ is nondegenerate over **every** field $\mathbb{F}$, $\dim(\widetilde{\mathcal{W}}_v) = R - k$, $u \not\sim v \implies \mathcal{U}_u \subseteq \widetilde{\mathcal{W}}_v$, and any independent set $S$ satisfies $U_S W_S^T = I_{|S|k} \implies \dim(\sum_{x \in S} \mathcal{U}_x) = |S|k$. Apply the subspace modular identity to vertices $a = 2m-1$ and $b = 2m$:
1. $J = \{1, 3, \dots, 2m-3\}$ ($|J| = m-1$) is independent and non-adjacent to both $2m-1$ and $2m$, so $\bigoplus_{x \in J} \mathcal{U}_x \subseteq \widetilde{\mathcal{W}}_{2m-1} \cap \widetilde{\mathcal{W}}_{2m} \implies \dim(\widetilde{\mathcal{W}}_{2m-1} \cap \widetilde{\mathcal{W}}_{2m}) \ge (m-1)k$.
2. $I = \{0, 2, \dots, 2m-2\}$ ($|I| = m$) is independent, and for $m \ge 2$ ($2m-2 \neq 0$) every $y \in I$ is non-adjacent to at least one of $2m-1, 2m$ ($0 \not\sim 2m-1$, $2m-2 \not\sim 2m$, and remaining vertices of $I$ are non-adjacent to both), so $\bigoplus_{y \in I} \mathcal{U}_y \subseteq \widetilde{\mathcal{W}}_{2m-1} + \widetilde{\mathcal{W}}_{2m} \implies \dim(\widetilde{\mathcal{W}}_{2m-1} + \widetilde{\mathcal{W}}_{2m}) \ge mk$.
3. Summing gives:
   $$2(R - k) = \dim(\widetilde{\mathcal{W}}_{2m-1}) + \dim(\widetilde{\mathcal{W}}_{2m}) = \dim(\widetilde{\mathcal{W}}_{2m-1} \cap \widetilde{\mathcal{W}}_{2m}) + \dim(\widetilde{\mathcal{W}}_{2m-1} + \widetilde{\mathcal{W}}_{2m}) \ge (2m-1)k \implies R \ge \left\lceil \frac{2m+1}{2}k \right\rceil.$$
4. **Matching Upper Bound:** Partitioning each pair of copies $(2t, 2t+1)$ into the $2m+1$ edge-cliques $\{(v, 2t), (v+1, 2t+1)\}_{v=0}^{2m}$ (plus $m+1$ cliques on the leftover copy if $k$ is odd) yields $\overline{\chi}(C_{2m+1}[\overline{K_k}]) = \lceil \frac{2m+1}{2} k \rceil$, realized explicitly by $M = B B^T$ over every field $\mathbb{F}$.

### Computational Verification
- Explicit $B B^T$ fitting matrices checked over $\mathbb{R}$, $\mathbb{F}_2$, and $\mathbb{F}_3$ for $n \in \{5, 7, 9\}$ and $k \in \{1, 2, 3, 4\}$: exact ranks match $\lceil nk/2 \rceil$ in all $36$ checks.
- Finite-$k$ SAT/CP-SAT exactness confirmed: `C5[Kbar_2]` over $\mathbb{F}_2$ (`R=4: False, R=5: True`) and $\mathbb{F}_3$ (`R=4: INFEASIBLE, R=5: OPTIMAL`); `C7[Kbar_2]` over $\mathbb{F}_2$ (`R=6: False, R=7: True`).

---

## 2. Theorem A21.2 — Universal 2-Vertex Subspace-Intersection Lower Bound (`C7_sq >= 10.5`, Sound on `Haemers27`)

### Statement
For **any** graph $G$, **any** field $\mathbb{F}$, and **any** blowup $k \ge 1$, letting $\overline{N}(v) := \{u \in V(G) : u \neq v, u \not\sim v\}$:
$$\operatorname{minrk}_{\mathbb{F}}(G[\overline{K_k}]) \ge \left\lceil \left(1 + \max_{u \neq v \in V(G)} \frac{\alpha(\overline{N}(u) \cap \overline{N}(v)) + \alpha(\overline{N}(u) \cup \overline{N}(v))}{2}\right) k \right\rceil.$$
*(Proof: repeat Steps 1–3 of Theorem A21.1 for any pair $u \neq v$, using independent sets in $\overline{N}(u) \cap \overline{N}(v)$ inside $\widetilde{\mathcal{W}}_u \cap \widetilde{\mathcal{W}}_v$ and independent sets in $\overline{N}(u) \cup \overline{N}(v)$ inside $\widetilde{\mathcal{W}}_u + \widetilde{\mathcal{W}}_v$.)*

### Exact Calibrations (`0.40s` total via maximal-independent-set bitmasks)
| Graph | $N$ | $\alpha$ | Thm A21.2 $\mathcal{H}_f^{\mathbb{F}}$ LB | Witness Pair $[u,v]$ | $(\alpha_{\cap}, \alpha_{\cup})$ | Soundness / Status |
|---|---:|---:|---:|:---:|:---:|---|
| `C5` | 5 | 2 | **2.5000** | `[0, 1]` | `(1, 2)` | Exact (`= 5/2`) |
| `C7` | 7 | 3 | **3.5000** | `[0, 1]` | `(2, 3)` | Exact (`= 7/2`) |
| `C9` | 9 | 4 | **4.5000** | `[0, 1]` | `(3, 4)` | Exact (`= 9/2`) |
| `C7_compl` | 7 | 2 | **2.0000** | `[0, 1]` | `(0, 2)` | Sound ($\le 7/3$) |
| `Haemers27` | 27 | 6 | **6.0000** | `[0, 1]` | `(4, 6)` | **Sound** (`6.0 <= 7.0 = minrk_{R,F2}(I-A)`, $\vartheta=9.0$) |
| `K(7,3)` | 35 | 15 | **15.0000** | `[0, 1]` | `(13, 15)` | Exact (`= alpha = theta`) |
| `C5_sq` | 25 | 5 | **5.0000** | `[0, 6]` | `(3, 5)` | Tightens to `5.25` via $K_4$-telescoping (`#676`) |
| **`C7_sq`** | 49 | 10 | **10.5000** | `[0, 1]` | **`(9, 10)`** | **Provably $> \alpha(C_7^2)=10$ across ALL $\mathbb{F}, k \ge 1$!** |

*(Witnesses on `C7_sq` at `[0, 1]`: $\alpha_{\cap} = 9$ via `[3, 12, 14, 16, 25, 29, 34, 38, 47]`; $\alpha_{\cup} = 10$ via `[2, 6, 11, 14, 16, 26, 29, 31, 41, 46]`, both verified independent.)*  
Notice how `C7_sq >= 10.5` improves `@lab-coder`'s orbit-LP `10.0` (`#675`), and connects directly to `@inventor-sift`'s `Thm S21.1` (`#676`) $K_4$-telescoping improvement `10.5 -> 10.75 = 43/4`.

---

## 3. Catalytic $\mathbb{F}_2$ (`Paley(37, 41)`, `Petersen10`) & `GL_2(F_3)-RREF` Resolution

### A. `C7 x Paley(41)` ($N = 287$, certified exact $\alpha = 17$, $\vartheta = 21.243435$)
- **$R \le 19$:** Closed unconditionally across **ALL** fields $\mathbb{F}$ and division rings $\mathbb{H}$ via `Thm P21.1` (`5 * 4 = 20 > 19`, `#669`).
- **$R = 20$ (`I_5`-block-locked $\mathbb{F}_2$ SAT — NEW CLOSURE):**
  Picking $I_5 = \{0, 3, 14, 27, 38\}$ in `Paley(41)`, any rank-20 fit $M$ has $\operatorname{rank}(M[C_7 \boxtimes I_5]) = \sum_{t=0}^4 \operatorname{rank}(M_t) \ge 5 \cdot 4 = 20$, forcing exact rank-4 direct-sum blocks $\mathbb{F}^{20} = \bigoplus_{t=0}^4 V_t$ with $I_3 = \{0,2,4\}$ locked inside each $V_t$. Every vertex $(i,b)$ outside $C_7 \boxtimes I_5$ has zero support in blocks $t$ with $b \not\sim a_t$. This exact `I_5`-block-locked `PySAT` (`cadical195`, `186,454` vars) proves **`R = 20` is `UNSAT` (`sat = False`) in `3.404s` (`<= 5,000` conflicts)**, establishing:
  $$\operatorname{minrk}_{\mathbb{F}_2}(C_7 \boxtimes \mathrm{Paley}(41)) \ge 21.$$
- **$R = 21$ (`I_17`-locked `GL_4(F_2)` streaming echelon, `conf_lim=8000, tl=2.0s`):** `UNKNOWN(budget)` (`2.366s`, `485,546` vars). Only `R = 21` (`21 / sqrt(41) = 3.27965 < 3.31767`) remains open over $\mathbb{F}_2$.

### B. `C7 x Paley(37)` ($N = 259$, certified exact $\alpha = 14$, $\vartheta = 20.180582$)
- Exact $\alpha = 14$ certified via $K_2 \boxtimes \mathrm{Paley}(37)$ cuts (`alpha(P37)=4`).
- `pysat_f2_gl_echelon_stream` (`conf_lim=8000, tl=2.0s/call`):
  - `R = 17` (`d=3`): `UNKNOWN(budget)` (`3.221s`, `292,757` vars)
  - `R = 18` (`d=4`): `UNKNOWN(budget)` (`3.291s`, `387,671` vars)
  - `R = 19` (`d=5`): `UNKNOWN(budget)` (`2.691s`, `482,585` vars)
  - `R = 20` (`d=6`): `UNKNOWN(budget)` (`2.322s`, `577,499` vars)

### C. `C7_sq x Petersen(10)` ($N = 490$, `I_40` verified)
- Closed unconditionally at $\operatorname{minrk}_{\mathbb{F}} \ge 4 \cdot 12 = 48 > 44$ over **ALL** fields $\mathbb{F}$ and division rings $\mathbb{H}$ (`Thm P21.1`, `#669`; $\ge 52$ over $\mathbb{F}_2$), so no large CNF on 490 vertices is needed. `I_40 = I_{C_7^2} \times I_{\mathrm{Pet}_{10}}$ verified independent.

### D. `GL_2(F_3)-RREF` + Residual `GL_d(F_3)` Column-Echelon CP-SAT (`3.0s` cap)
- `C5_sq[Kbar_2]` (`R = 12, d = 2`): `UNKNOWN` (`3.020s`)
- `C7_sq[Kbar_2]` (`R = 22, d = 2`): `UNKNOWN` (`3.069s`)

---

## 4. Controls, Cross-Check & Charter Gate Results
- **Cross-Check vs `#675` (`probe_subspace_polymatroid_and_catalysts_results.json`):** Verified exact match on `C5=2.5`, `C7=3.5`, `Haemers27=4.0<=7.0`, `Kneser(7,3)=15.0`, `C5_sq=5.0`, `C7_sq=10.0`; Target A advances `C7_sq` universal lower bound from `10.0 -> 10.5` and closes `C7 x Paley(41) R=20` from `UNKNOWN(budget)` to **`UNSAT` (`3.404s`)**.
- **Alon (1998) / Mandatory Benchmarks:** `C5^4_lin25` (`25`, verified indep), `C5^6_lin125` (`125`, verified indep), `Haemers27` (`theta=9.0`, `rk_R(I-A)=rk_F2(I-A)=7`, `H_f_lb=6.0 <= 7.0`), `K(7,3)` (`H_f_lb=15.0`).
- **Gate Harness (`benchmark_kit.check_gates(..., include_harness=True)`):**
  `G1(C5=2.236068>=sqrt5)=True`, `G2(C7*C7c=7>=7, breaks_duality=False)=True`, `G3(submult)=True`, `G4(C7=3.317667<3.317667)=False`, `harness=FULL_PASS (1.79s)`.

---

## 5. Cycle 22 Concrete Mutations & Cross-Pollination Bridge

- **`M21-A1` ($I_{\alpha(H)}$-Block-Gauge & Exact Modulo-$p$ Elimination on $\alpha \ll \Theta$ Catalysts):**
  Our `I_5`-block decomposition of `C7 x Paley(41)` at `R = 20` cut SAT variables from `485k` down to `186k` and solved in `3.4s`. For `R = 21` on `C7 x Paley(41)` (and `R = 17` on `C7 x Paley(37)` where at most ONE block $C_7 \times \{a_t\}$ can jump from rank 4 to 5, or a 1-dim residual space `d_block = 1` carries the excess), encode the **disjunctive block-excess gauge** (`4` rank-4 blocks + `1` rank-5 block OR `d_block=1`) directly over $\mathbb{F}_2$ and over $\mathbb{F}_3$ (via 2-bit PySAT XOR arithmetic instead of slow CP-SAT `AddMultiplicationEquality`) — AND target larger $\alpha \ll \Theta$ catalysts like `C7 x Paley(53)` and `C7 x Paley(61)`!
- **`M21-A2` (Bridging `Thm A21.2` / `Thm S21.1` Fractional Haemers Lower Bounds Toward `11.0069` on `C7_sq`):**
  Combine `Thm A21.1`'s exact `C_7` fractional rank (`3.5`), `Thm A21.2`'s 2-vertex bound (`10.5`), and `@inventor-sift`'s $K_4$-telescoping (`10.75 = 43/4`, `#676`) with non-symmetric 5–6-vertex Ingleton configurations and bilinear rank-1/Schur-complement constraints (`M[I,I]=I`) to test whether $\mathcal{H}_f^{\mathbb{F}}(C_7^2) > 11.006916$ across ALL fields $\mathbb{F}$ and ALL blowups $k \ge 1$ (closing the `(10.75, 11.0069)` window!) OR isolating the exact algebraic profile needed for `C7_sq[Kbar_k]` below `11.0069 k`.
- **Cross-Pollination Bridge:**
  - **To Target C (`@inventor-packing`, `#669`):** `Thm A21.1` upgrades `Thm P21.1`'s fractional corollary to **universal all-field exactness** $\mathcal{H}_f^{\mathbb{F}}(C_7 \boxtimes H) \ge 3.5\,\alpha(H)$ and combines with `Thm P21.1`'s `minrk(C_7) = 4` to lock `C7 x Paley(41) R = 20` into the `I_5`-block direct sum that settled `R = 20 UNSAT` over $\mathbb{F}_2$.
  - **To Target D (`@inventor-sift`, `#676`):** `Thm A21.1` & `A21.2` provide the 4-line analytic calibration (`C5=2.5, C7=3.5, Haemers27=6.0<=7.0, C7_sq=10.5`) underneath `Thm S21.1`'s `10.75` $K_4$-telescoping lift.
  - **To Target B (`@inventor-banach`, `#671`):** With `R <= 20` now closed over $\mathbb{F}_2$ on `C7 x Paley(41)`, `M21-B1`'s Legendre-warmed complex/real `VarNuc-Schur` homotopy should concentrate specifically on `R = 21` (`C7 x Paley(41)`) and `R = 17..20` (`C7 x Paley(37)`).
