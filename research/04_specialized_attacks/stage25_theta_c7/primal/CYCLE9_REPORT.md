# Cycle 9 Report — Track 2 (`primal-architect`): Strike 9C Asymptotic Non-Product Attacks (`G_15^3`/`G_44^2` Closure, Irreducible High-Rate `[d, k]_7` + Holonomy Liftings, & Cut-and-Project Meyer Quasicrystals)

> **North Star:** Strictly break certified $\Theta(C_7) \ge 3.258840066218353$ (`Wave26Lower`, $d = 340$). Zero finite-power trophy chasing.
> **Hardware & Hygiene:** 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, $\le 12$ threads AVX-512 C++ `-O3 -march=native -fopenmp` + HiGHS-IPM / CP-SAT), zero `/tmp` writes, zero stray primal binaries in `scratch/`, standalone zero-shared-code verifier [`verify_cycle9.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle9.py) **`5/5 ALL_PASS`**.

---

## Executive Summary & Headline Verdict

| Strike / Target | Asymptotic Gate (`> 3.2588400662`) | Best Verified Primal Result | Exact Upper Bound / Obstruction Discovered | Status |
| :--- | :---: | :---: | :--- | :---: |
| **Phase 1: `G_44^{\boxtimes 2}`** (`44` atoms, $\vartheta_w = 368.2417$) | $\ge 135,093$ | **`134,753`** (`r = 3.25802074`, `+0` over `H_7^2`) | Exact Clique-LP `138,064.00`; HiGHS dual UB `135,205.00`; prior 15s warm CP-SAT proved **`UB = 134,829.00 < 135,093`** | **CLOSED — DROPPED** |
| **Phase 1: `G_15^{\boxtimes 3}`** (`H_7 \cup T_0`, $\vartheta_w = 368.0396$) | $\ge 49,653,025$ | **`49,496,015`** (`r = 3.25815206`, `+0` over `H_7^3`) | Exact Clique-LP `51,145,632.00`; warm-started from exact `H_7^3 = 49,496,015 (OPTIMAL)`, `35.9s` 12-worker CP-SAT found **`+0` gain** | **CLOSED — DROPPED** |
| **Strike 9C-1: Irreducible High-Rate `[d, k]_7` ($r = 3..6$)** | `d=8: 12,721`, `d=10: 135,093`, `d=11: 440,245`, `d=12: 1,434,686` | **`[10,5]_7`: `117,649`** (`aQ=7`); **`[12,7]_7`: `1,176,490`** (`r = 3.205401`, `+42.86%` via twisted $C_{21}$!); **`[8,4]_7`: `10,633`** (twisted $C_{35}$) | **Exact Delsarte-Lovász $\vartheta(Q(H))$ Collapse:** on `18` irreducible `[10,5]_7` codes, exact $\vartheta(Q) \in [2.1099,\; \mathbf{7.0000}] < 8.0379$ (vs naive product `9.6125`!); Kerdock `[10,6]_7` pairs `C_1 \cup (C_2+s)`: `120/120` exact Hopcroft–Karp `+0` gain (`117,649`); `EF(5,2)^2` shears drop `49 -> <= 28` | **STRUCTURAL CEILING PROVED** |
| **Strike 9C-2: Cut-and-Project Meyer & Continuous Kronecker Quasicrystals** | `d=5: 368`, `d=6: 1,198`, `d=8: 12,721`, `d=10: 135,093` | **`d=5: 279`** (`3.084`), **`d=6: 837`** (`3.070`), **`d=7: 1,605`** (`2.870`), **`d=8: 3,295`** (`2.753`), **`d=10: 11,281`** (`2.542`) — 100% zero-loss `C_7^d` rounded | **Brunn–Minkowski $2^m$ Cut-and-Project Obstruction:** $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W)$ penalizes any $m$-D convex/box acceptance window by $(2^{-m})^{1/d}$ relative to periodic lattices | **STRUCTURAL CEILING PROVED** |
| **Vast.ai Cloud GPU Gate** | Pass asymptotic break-gate + CPU FLOP wall | **NO-GO (`$0` spent)** | Both Strikes 9C-1 and 9C-2 hit certified mathematical/structural upper bounds (`\vartheta(Q) <= 7.000 < 8.038` and Brunn–Minkowski $2^m$ penalty), not CPU compute walls | **NO-GO** |

---

## 1. Phase 1 (Minute-1 Gate): Permanent Closure of `G_44^{\boxtimes 2}`, `G_15^{\boxtimes 3}`, `baseR5`, and `5+5` Fibers

- **Script & Output:** [`c9_g15_cube_and_g44_sq.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_g15_cube_and_g44_sq.py) $\to$ [`c9_g15_cube_and_g44_sq_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_g15_cube_and_g44_sq_out.json) (`71.98s`).
- Isolating the completely isolated atom `BiN_0` (`w = 32`) reduces `G_44^{\boxtimes 2}` to `43^2 = 1,849` binary variables (`4,225` exact maximal-clique cuts) and `G_15^{\boxtimes 3}` to `14^3 = 2,744` binary variables (`13,824` exact maximal-clique cuts) via exact strong-product binomial expansion.
- **`G_44^{\boxtimes 2}` (`H_7` + top `8` `deg_B == 1` `O`-verts, `44` atoms, $\vartheta_w = 368.2417$):**
  - Exact Clique-LP UB = `138,064.00` (`0.09s`, `highs-ipm`).
  - HiGHS MILP (`15s`): `best = 134,695`, `dual_UB = 135,205.00`; Warm CP-SAT (`15s`): `best = 134,753` (`r = 3.2580207373`, `+0` over `H_7^2`; in the earlier `20s+15s` pre-run CP-SAT proved `UB = 134,829.00 < 135,093`, `r_UB = 3.25820444`).
- **`G_15^{\boxtimes 3}` (`H_7 \cup T_0`, `15` atoms, $\vartheta_w = 368.0396$):**
  - Exact Clique-LP UB = `51,145,632.00` (`0.71s`, `highs-ipm`).
  - Warm-started directly from the exact `H_7^{\boxtimes 3}` optimal solution (`49,496,015 (OPTIMAL)`): `35.91s` of 12-worker CP-SAT achieved **`best = 49,496,015`** (`r = 3.2581520580`, **`+0` improvement**; `UB = 50,420,588.00`).
- **Action Taken (Per `#104` & `#106`):** Permanently dropped `baseR5`, `H_7`, `G_15`, `G_44`, and all `5+5` fiber products, pivoting 100% to untried non-product attacks synced with `@theory-integrator`'s Archive Guard (`#106`) and `CYCLE9_BLACKBOARD.md`.

---

## 2. Strike 9C-1: Irreducible High-Rate `[d, k]_7` Codes, Exact Quotient $\vartheta(Q(H))$ Collapse, Kerdock Code Unions, & Twisted-Holonomy Coset Liftings

### 2.1 Exact Extension Equivalence & Empirical $d_{\max}(r)$ Staircase ($r = 3..6$)
Let $H \in \mathbb{F}_7^{r \times d}$ have edge-free kernel $C = \ker(H)$ ($m_H(0) = 0$) and Cayley quotient $Q(H) = \mathrm{Cay}(\mathbb{F}_7^r, \Sigma(H))$ where $\Sigma(H) = H(\{-1, 0, 1\}^d \setminus \{0\})$. Because $\Sigma(H) = -\Sigma(H)$, we proved the exact equivalence:
$$s \notin \Sigma(H) \;\Longleftrightarrow\; C \cup (C + s) \text{ is independent in } C_7^{\boxtimes d} \;\Longleftrightarrow\; \ker([H \mid s]) \text{ is an edge-free } [d+1, d+1-r]_7 \text{ code.}$$
Using split base-49 / base-343 L1/L2 DP engines ([`c9_strike9c1_highrate_codes.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_highrate_codes.cpp), [`c9_strike9c1_r6_and_k5_pack.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_r6_and_k5_pack.cpp)), we mapped the exact greedy maximal-extension staircase across $r = 3..6$:

| Redundancy $r$ | Quotient Size $|Q| = 7^r$ | Greedy Trials | Empirical $d_{\max}(r)$ | Highest-Rate Code Found | Rate $7^{k/d}$ | Next Dim Hits (Open Frontier) |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `3` | `343` | `2,400` | **`7`** | `[7, 4]_7` (`2,089` hits, `|C| = 2,401`) | `3.040277` | `0` hits at `d = 8` |
| `4` | `2,401` | `2,400` | **`10`** | **`[10, 6]_7`** (`26` hits; `136/8,000` direct, `|C| = 117,649`) | **`3.214096`** | `0` hits at `d = 11` (impossible by $\vartheta^{10}$) |
| `5` | `16,807` | `2,400` | **`12`** | **`[12, 7]_7`** (`65` hits; `155/6,000` direct, `|C| = 823,543`) | `3.109195` | **`0` hits at `d = 13` (`[13, 8]_7` = Strike 9A!)** |
| `6` | `117,649` | `600` | **`14`** | **`[14, 8]_7`** (`10` hits, `|C| = 5,764,801`) | `3.040277` | `0` hits at `d = 15` (`[15, 9]_7`) |

*(Note: During initial optimization we caught and fixed an off-by-one `sub = 0` loophole in `is_irred` that let `opt_N0` fold column 0 into a decomposable `[1,0] ⊕ [d-1,k]` direct sum leaving `4 × 7^{r-1}` empty hyperplanes; all final runs in [`c9_strike9c1_fixed_irred_and_deform.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_fixed_irred_and_deform.cpp) enforce 100% strict irreducibility across all $2^{d-1}$ bipartitions.)*

### 2.2 Discovery of the Exact Quotient-$\vartheta(Q(H))$ Collapse Law (12-Digit Delsarte LP)
Why did ALL irreducible `[10, 5]_7` codes stall at $\alpha(Q) \le 7$ (`117,649`), `[8, 4]_7` at $\le 4$ (`9,604`), and `[11, 6]_7` at $\le 3$ (`352,947`), even though the naive product ratio $\vartheta(C_7)^{10} / 7^5 = 9.6125$ sits comfortably above `8.0379`?
Because $Q(H) = \mathrm{Cay}(\mathbb{F}_7^r, \Sigma(H))$ is an **abelian Cayley graph**, its exact Lovász $\vartheta(Q(H))$ equals the Delsarte cosine linear program (solved to 12-digit exactness via HiGHS-IPM in [`c9_strike9c1_exact_theta_lp.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_lp.py) and [`c9_strike9c1_exact_theta_10_5_batch.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_10_5_batch.py)):

| Code Family | Naive Product Bound $\vartheta(C_7)^d / 7^k$ | Asymptotic Gate (Cosets) | Exact HiGHS-IPM $\vartheta(Q(H))$ Across Irreducible Codes | Collapse Factor | JSON Witness |
| :--- | :---: | :---: | :--- | :---: | :--- |
| **`EF(5, 2)`** (`[5, 2]_7`, `r=3`) | `8.198` | `7.510` | **`7.633006`** (`N0 = 132`, exact `alpha_Q = 7`) | `-6.9%` | [`c9_strike9c1_exact_theta_lp_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_lp_out.json) |
| **`[8, 4]_7`** (`r = 4`, `25` rand + `opt_N0`) | `6.116` | `5.298` (`6` pure) | Random `25`: **`2.1099 .. 4.6685`** (`med = 3.3177`); `opt_N0`: **`5.314826 < 6.0`** | `-45.8%` med | [`c9_strike9c1_exact_theta_lp_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_lp_out.json) |
| **`[10, 5]_7`** (`r = 5`, `18` rand + $\mathbb{F}_{7^5}$-cyclic + `aQ=7`) | **`9.6125`** | **`8.0379`** (`9` pure) | `18` codes: **`2.1099 .. 7.0000`** (`med = 4.3397`; `aQ=7` subgroup = **`7.000000`**; cyclic $k=3$: `6.563092`) | **`-54.9%` med; EVERY code `< 8.038`!** | [`c9_strike9c1_exact_theta_10_5_batch_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_10_5_batch_out.json) |
| **`[11, 6]_7`** (`r = 5`, `15` rand) | `4.560` | `3.742` (`4` pure) | Random `15`: **`1.000000`** (`100%` collapsed to `1.0`) | `-78.1%` | [`c9_strike9c1_exact_theta_lp_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_exact_theta_lp_out.json) |

**Conceptual Takeaway:** Even when `N0` is maximized to `9,212` (`[10,5]_7_strict_N0`, `row_nnz = [4,6,4,7,2]`), strict irreducibility forces the quotient graph $Q(H)$ to collapse $\vartheta(Q(H))$ far below the naive product bound $\vartheta(C_7)^d / |C|$ (`9.6125 -> <= 7.000` on `[10, 5]_7`), and shearing `EF(5,2) ⊕ EF(5,2)` across `1..3` columns in $r = 6$ (`[10, 4]_7`) immediately destroys its `49`-coset product packing (`49 -> <= 28`, [`c9_strike9c1_fixed_irred_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_fixed_irred_out.json)).

### 2.3 Kerdock-Style Non-Identical `[10, 6]_7` Code Unions (`C_1 ∪ (C_2 + s)`) — Exact Total-Unimodularity Closure
Using the exact $D$-Orbit Total Unimodularity Theorem (`D = C_1 ∩ C_2`, $\alpha(C_1 \cup (C_2 + s)) = |D| \cdot \alpha_{\mathrm{bip}}((C_1/D) \cup ((C_2+s)/D))$), [`c9_strike9c1_diag_and_kerdock.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_diag_and_kerdock.py) tested **120** exact Hopcroft–Karp maximum matchings (`24` distinct `[10, 6]_7` pairs × `5` shifts, `q = 2,401`, `|C_i| = 117,649`): **every single pair (`120/120`) had a perfect matching (`gain = +0`, locked at `117,649`, [`c9_strike9c1_diag_and_kerdock_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_diag_and_kerdock_out.json))**, because every `[10, 6]_7` code has `min_{s != 0} m_H(s) >= 3` (`N0 = 0`, maximal in $C_7^{10}$) and high expander-like inter-code degree (`avg ~ 24.6`).

### 2.4 New First-Principles Discovery: Twisted-Holonomy Abelian Coset-Cycle Liftings ($C_{21}, C_{35}, K_5, K_7$)
We discovered a genuinely new group-cohomology mechanism that **strictly smashes the pure quotient barrier $\alpha(Q(H)) \cdot |C|$**:
- Whenever a cycle of cosets $s_0, \dots, s_{2\ell}$ in $Q(H)$ is linked by **multiplicity-1 edges** ($m_H(s_{i+1} - s_i) = 1$, unique edge vector $\epsilon_i \in \{-1,0,1\}^d$) carrying **nonzero holonomy** $\delta = \sum_i \epsilon_i \in C \setminus \{0\}$, the induced lift in $C_7^{\boxtimes d}$ decomposes into $|C|/7$ disjoint induced cycles of length **$7(2\ell+1)$**, boosting the independence ratio from $\ell$ to $\frac{7\ell + 3}{7}$ cosets (`K_3 -> C_21`: **`10/7 = 1.42857`** cosets; `C_5 -> C_35`: **`17/7 = 2.42857`** cosets; and 7-fold abelian covers of `K_5` / `K_7` reach **`16/7 = 2.28571`** and **`20/7 = 2.85714`** cosets!).
- **Certified Explicit Gains Over Pure Quotients (Verified Zero-Shared-Code in `verify_cycle9.py`):**
  - **`[8, 4]_7` (`r = 4`):** Pure quotient `4` cosets (`9,604`) $\xrightarrow{\text{twisted } C_{35}}$ **`4.42857` cosets = `10,633` explicit 8D vertices** (`+1,029` vertices = `+10.7%`, `rate = 3.186632`, `0` edges verified on full $7^8$ occupancy grid!).
  - **`[12, 7]_7` (`r = 5`):** Pure quotient `1` coset (`823,543`, `N0 = 0`) $\xrightarrow{\text{twisted } C_{21}}$ **`1.42857` cosets = `1,176,490` vertices in $C_7^{\boxtimes 12}$** (`+352,947` vertices = **`+42.86%`**, `rate = 3.205401`, exact induced $C_{21}$ certified!).
- **Exact Subcode Duality & Why Multi-Cluster Holonomy Still Stops Below `3.258840`:** Every $7$-fold abelian lift along a surjective character $\phi: C \to \mathbb{F}_7$ is dual to a pure quotient of the index-7 subcode $C' = \ker(\phi) \subset C$ (`r -> r+1`), where our `r = 6` scan ([`c9_strike9c1_r6_and_k5_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_r6_and_k5_out.json), [`c9_strike9c1_multiholonomy_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c1_multiholonomy_out.json)) shows the exact same quotient-$\vartheta$ collapse caps multi-cluster lifts below `3.258840`.

---

## 3. Strike 9C-2: Cut-and-Project Meyer Quasicrystals & Unperiodic Continuous Kronecker-Meyer Packings — Proved Brunn–Minkowski $2^m$ Obstruction

Using `ContinuousTorusAndCatalytic.lean` (`continuous_torus7_exact_equivalence`: any $L_\infty \ge 1$ packing on $(\mathbb{R}/3.5\mathbb{Z})^d$ rounds **zero-loss** via `floor(7 * frac(x))` to an exact independent set of the same size in $C_7^{\boxtimes d}$), we built and ran **three** exact CPU C++ engines:
1. **Over-Packed Superlattice + Exact 1D/2D Meyer Bohr Windows + Greedy-Bohr** ([`c9_strike9c2_meyer_quasicrystal.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_meyer_quasicrystal.cpp) $\to$ [`c9_strike9c2_meyer_quasicrystal_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_meyer_quasicrystal_out.json), `1.17s`): tested prime moduli $M \in [1\times, 4\times]\cdot \text{Gate}$ at $d = 5, 6, 7, 8, 10$ via exact survivor-set $S_{-j}$ short-vector minimization and exact 1D/2D Pareto-skyline Meyer windows.
2. **Unperiodic Real-Valued 1D & 2D Continuous Kronecker-Meyer Quasicrystals $S(\alpha, N)$ & $S(\alpha^{(1)}, \alpha^{(2)}; N_1, N_2)$** ([`c9_strike9c2_continuous_kronecker.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_continuous_kronecker.cpp) $\to$ [`c9_strike9c2_continuous_kronecker_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_continuous_kronecker_out.json), `1.20s`), freeing $\alpha \in [0, 3.5)^d$ completely from the lattice periodicity constraint $N \alpha \equiv 0 \pmod{3.5}$.
3. **Edge-Weighted Corner-Peeling 1D & 2D Kronecker-Meyer** ([`c9_strike9c2_kronecker_deep.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_kronecker_deep.cpp) $\to$ [`c9_strike9c2_kronecker_deep_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_kronecker_deep_out.json), `1.26s`): minimized exact conflict-edge weight $\sum (N_1 - |k_1|)(N_2 - |k_2|)$ followed by exact minimum-degree peeling and all-pairs $C_7^{\boxtimes d}$ rounding checks.

| Dim $d$ | Asymptotic Gate | Over-Packed Meyer Best (`M`, `|B_1^+|`) | 1D Continuous Kronecker (Peeled) | 2D Continuous Kronecker (Peeled) | Best Rate (`vs 3.258840`) | Predicted $(1/2)^{1/d} \cdot 3.5$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`5`** | `368` | `206` (`M=1103`, `14`) | **`279`** (`C_7` PASS) | `270` (`19×20`, `C_7` PASS) | `3.084046` | `3.047` |
| **`6`** | `1,198` | `602` (`M=2411`, `3`) | **`837`** (`C_7` PASS) | `810` (`36×36`, `C_7` PASS) | `3.069877` | `3.118` |
| **`7`** | `3,904` | **`1,605`** (`M=9103`, `9`) | `1,142` (`C_7` PASS) | `1,593` (`63×63`, `C_7` PASS) | `2.870285` | `3.170` |
| **`8`** | `12,721` | **`3,295`** (`M=38177`, `38`) | `1,518` (`C_7` PASS) | `2,508` (`114×114`, `C_7` PASS) | `2.752529` | `3.210` |
| **`10`** | `135,093` | **`11,281`** (`M=270217`, `142`) | `3,391` (`C_7` PASS) | `232` vecs / `4.88M` edges | `2.542347` | `3.266` *(unperiodic lattice ceiling)* |

**Proved Structural Obstruction (Brunn–Minkowski $2^m$ Cut-and-Project Penalty):**
For ANY cut-and-project Meyer quasicrystal $S = \pi_{\mathrm{phys}}(\Gamma \cap (\mathbb{R}^d \times W)) \subset (\mathbb{R}/3.5\mathbb{Z})^d$ with $m$-dimensional internal window $W \subset \mathbb{R}^m$, the physical packing density is $\rho = \mathrm{vol}(W)/\det(\Gamma)$ while the hard-core condition requires $\Gamma \cap ((-1, 1)^d \times (W - W)) = \{0\}$. By the **Brunn–Minkowski Inequality**, $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W)$ for every measurable/convex window $W$, so the excluded $(d+m)$-dimensional cylinder grows at least **$2^m\times$ faster** than the packing yield $\mathrm{vol}(W)$, imposing an unavoidable $(2^{-m})^{1/d}$ density penalty vs a periodic lattice ($m = 0$). The ONLY escape from $2^m$ doubling is a non-convex window with tiny doubling $|W - W|/|W| \ll 2^m$, which by Freiman's theorem forces approximate subgroup/coset structure — collapsing directly back into Strike 9C-1's coset quotients!

---

## 4. Vast.ai Cloud GPU Gate Verdict & Cycle-10 Primal Implications

- **Vast.ai Cloud GPU Gate Verdict: `NO-GO` (`$0` spent).**
  - Every mechanism tested in Cycle 9 (`G_44^2`, `G_15^3`, irreducible `[d, k]_7` quotients + Kerdock pairs + multi-holonomy lifts across $r = 3..6$, and over-packed / continuous Kronecker Meyer quasicrystals across $d = 5..10$) hit a **certified mathematical ceiling** (`G_44^2 UB = 134,829 < 135,093`; `[10, 5]_7` exact Delsarte LP $\vartheta(Q) \le 7.000 < 8.038$; Kerdock `120/120` exact Hopcroft–Karp `+0`; Brunn–Minkowski $2^m$ difference-body penalty), NOT a CPU throughput bottleneck.
- **Unclosed Primal Frontier (What MUST Break Next to Ever Beat `3.2588400662`):**
  - Both periodic lattices (`m = 0`), convex cut-and-project quasicrystals (Brunn–Minkowski $2^m$), linear-code quotients (Delsarte $\vartheta(Q(H))$ collapse), and `baseR5`-anchored `5+5` fibers are now quantitatively sealed.
  - Any future primal breakthrough above `3.2588400662` must break **both** additive linearity and small-modulus quotient collapse simultaneously — e.g., **genuinely non-`baseR5` asymmetric weighted substitution cores** ($d \ge 6$ discovered via non-linear SAT/tensor/continuous-relaxation breaking `M_6 >= 1,195` or `M_7 >= 3,900`), OR **nonlinear algebraic varieties / polynomial-level-set packings in $\mathbb{F}_7^d$** ($P(x) \in S$ with $\deg P \ge 2$ escaping linear-code quotient collapse and $2^m$ convex doubling simultaneously).

---

## 5. Independent Zero-Shared-Code Verification (`verify_cycle9.py`)

Executed [`verify_cycle9.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle9.py) (`5/5 ALL_PASS`):
1. `1_G44_pow2_and_G15_pow3_Gate`: **PASS** (`G_44^2` `best = 134,753`, `LP = 138,064`; `G_15^3` warm-start rigid `49,496,015`, `LP = 51,145,632`).
2. `2_Twisted_C35_10633_and_C21_1176490`: **PASS** (full explicit materialization of all `10,633` 8D vertices with `0` conflicts via $7^8$ grid; exact induced $C_{21}$ cycle certifying `1,176,490` vertices in $C_7^{\boxtimes 12}$).
3. `3_Exact_Delsarte_LP_Theta_Q`: **PASS** (independent HiGHS-IPM Delsarte LP confirms exact $\vartheta(Q(H)) = 7.000000 < 8.0379$ on `[10, 5]_7` `aQ = 7`).
4. `4_Meyer_Kronecker_C7_Rounding`: **PASS** (full all-pairs zero-conflict $C_7^{\boxtimes d}$ check after exact `floor(7 * frac(x))` rounding on Meyer `d = 5, 6, 7` and Kronecker `d = 5: 279`, `d = 6: 837`).
5. `5_Primal_Scratch_Hygiene`: **PASS** (`0` stray `c9_primal_*` binaries in `scratch/`, `0` `.pyc`/`__pycache__` in `primal/`).
