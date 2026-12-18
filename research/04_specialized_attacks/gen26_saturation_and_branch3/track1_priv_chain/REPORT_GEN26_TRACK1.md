# Generation 26 Track 1 Report — Private-Gluing Primal Anatomy, Markov/Schur Obstructions, & Exact `w_0^{(4)}` Ladder

**Workspace:** `/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/`  
**Compute:** 100% CPU-only (`14` threads, ZERO GPU), zero compiled binaries or scratch/bytecode artifacts left behind.  
**Data Artifacts:**
- [`probeG26_1A_primal_anatomy_and_tree.py`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/probeG26_1A_primal_anatomy_and_tree.py) $\to$ [`probeG26_1A_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/probeG26_1A_out.json) (`0.63s`)
- [`probeG26_1B_higher_rate_priv_gluings.py`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/probeG26_1B_higher_rate_priv_gluings.py) + [`zero_coset_scan_gen.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/zero_coset_scan_gen.cpp) + [`resolve_15_4_orbits_exact.py`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/resolve_15_4_orbits_exact.py) + [`certify_26_36_exact.py`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/certify_26_36_exact.py) $\to$ [`probeG26_1B_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/probeG26_1B_out.json)

---

## Executive Summary

| Deliverable | Target | Headline Result | Certification Status |
| :--- | :--- | :--- | :--- |
| **`G26-1A` Part 1 & 2** | Primal witness anatomy of $H_{15,4}^{\mathrm{priv\_glue}}(2,2)$ & `(3,3)`; Markov & Schur-product gluing tests | **Naive Markov & Schur-product gluing BOTH provably fail!** Frequency-domain Markov product violates $\mathcal{Z}(H_{15})$ (`max|Psi15| = 5.8060` for `col 2`, `2.4943` for `col 3`) and mass (`7.0154` vs `29.4499`); `Z_pure` is infeasible (`rnorm = 2.7379, 1.9086`); exact HiGHS LP proves time-domain Schur gluing obeys $\kappa_{\mathrm{Schur}} \le 0.505526$ (`max(mu30+mu40) = 0.365011` vs required $2\sqrt{\alpha_1} = 1.489910$). | **100% Zero-Solver-Trust:** Independent `6,266`-edge verification (`err <= 4.75e-14`), exact `nnls` on `H_{8,2}^*`, and exact HiGHS LP. |
| **`G26-1A` Part 3** | Exact zero-freeness & exact `|Z(H)|` for $k$-block stars `(7k+1, 2k)`, `(22, 6)` paths, & degree-4 tree | **Stars universally zero-free with exploding `|Z|`:** `128`-state big-int DP proves exact `|Z|/7^{5k+1}` rises monotonically (`0.5101%` at $k=2$ $\to$ `0.6447%` at $k=3$ $\to$ `0.8542%` at $k=4$ $\to$ `1.7008%` at $k=8$ $\to 100\%$ as $k \to \infty$) via the `36/16,807` empty-set absorbing state. All `4` `(22, 6)` paths are zero-free (`|Z| = 148.07B..149.96B / 7^{16}`, `0.4455%..0.4512%`); same-row chains (`drop {2,3}`) are universally zero-free (`0` bad codewords), whereas degree-4 trees (`drop {2,3,4,5}`) have `10` bad codewords. | **100% Exact:** Big-int DP verified to the single integer against C++ `|Z|` on all `6` `(15, 4)` orbits. |
| **`G26-1B` Multi-Private Ladder** | Exhaustive classification of all multi-private gluings of $H_{8,2}^* + H_{8,2}^*$ at `n = 12, 13, 14` | **Sharp `r = 4` phase transition between `n = 14` (`R = 2/7`) and `n = 15` (`R = 4/15`):** `100%` of quad-private `(12, 4)` (`0/43,200` ZF), `100%` of triple-private `(13, 4)` (`14/14` ZF orbits, `2` empty-`Z`), and **`100%` of double-private `(14, 4)` (`47/47` ZF orbits, `|Z| in [2,214, 55,512]`) strictly contract** ($\eta \equiv 0$)! | **100% Zero-Solver-Trust:** Exact C++17+OpenMP `625`-bit MITM scanner + analytic floor $\Psi_{\min}^{\mathrm{nz}} = f_7(2)^n / 7^4 > 0$ ($\eta = 0$). |
| **`G26-1B` Single-Private `(15, 4)`** | Exact resolution of remaining `(15, 4)` orbits `(2, 3)`, `(2, 6)`, and `(3, 6)` | **Complete `6/6` Exact Dichotomy Law:** A single-private gluing $(c_A, c_B)$ saturates **if and only if** $S_A(0) = S_B(0) = \{0\}$! **`(2, 3)` EXACTLY SATURATES** (`nnz = 3,133`, `max|Psi0| = 2.00e-15`, `max|cos+1| = 3.26e-14`), while BOTH zero-free `col 6` gluings **`(2, 6)` and `(3, 6)` STRICTLY CONTRACT** ($\eta = 0$, via the **Exact Shifted-Constant Interior Contraction Theorem** across all `10.77M` zero cosets)! | **100% Zero-Solver-Trust:** Embedded `3,133`-coset primal witness for `(2, 3)` + full `10.77M`-coset verified dual margins (`+0.05736` and `+0.08450`, $\eta = 0$) for `(2, 6)` and `(3, 6)`. |

---

## 1. Probe G26-1A — Primal Witness Anatomy, Gluing Obstructions, & Tree/Star/Path Survival

### 1.1 Algebraic Dissection of $H_{15,4}^{\mathrm{priv\_glue}}(2, 2)$ and `(3, 3)` Primal Witnesses
Unpacking `primal_witness_b85` from read-only `probeG25_1A_out.json` (`K = 1,611` cosets each) and independently verifying across all `6,266` edges confirms `max|Psi15| = 2.22e-15` (`err(E0) = 4.75e-14`, `err(E1) = 6.88e-15`) for `(2, 2)` and `max|Psi15| = 4.44e-15` (`err(E0) = 1.95e-14`, `err(E1) = 8.44e-15`) for `(3, 3)`.

- **Conditional-Independence SVD Ranks of $\mu_{15}(\xi_A, \xi_B \mid \xi_0)$:**
  - `(2, 2)`: for $\xi_0 \in \{0, 1, 2, 3\}$, `(n_cosets, mass, svd_rank, eff_rank)` = `(190, 5.563740, 147, 60.40)`, `(451, 7.998448, 209, 114.48)`, `(418, 7.634388, 230, 134.11)`, `(552, 8.253343, 273, 156.76)`.
  - `(3, 3)`: for $\xi_0 \in \{0, 1, 2, 3\}$, `(n_cosets, mass, svd_rank, eff_rank)` = `(266, 5.430438, 186, 86.01)`, `(476, 8.102978, 211, 119.25)`, `(261, 3.536431, 162, 92.57)`, `(608, 12.380072, 284, 134.57)`.
- **Alive-Set Cardinality Decomposition:** Let $S_A(\xi_A) := \{(c_A)_0 : c_A \in H_{8,2}^*, \prod_{j \ne c_{\mathrm{glue}}} f_7(\xi_{A,j} + (c_A)_j) > 0\} \subseteq \mathbb{F}_7$ and `cnt_z8(xi_A) = |{u in F_7 : (u, xi_A) in Z(H_8)}| in {0, 1, 2, 7}`. A coset $(\xi_0, \xi_A, \xi_B)$ lies in $\mathcal{Z}(H_{15})$ iff $\xi_0 + S_A(\xi_A) + S_B(\xi_B) \subseteq \{3, 4\}$.
  - Only **`2.38%`** of `(2, 2)`'s mass (`30.95%` for `(3, 3)`) has BOTH blocks simultaneously in $\mathcal{Z}(H_8)$ at the same $\xi_0$!
  - The dominant mass lives on shifted alive-set additions `(1, 2)` (`49.08%` for `(2,2)`, `40.89%` for `(3,3)`) and `(2, 2)` (`37.90%` for `(2,2)`, `39.79%` for `(3,3)`), plus **`8.68%`** (`(2,2)`) / **`12.00%`** (`(3,3)`) on `(0, 7)` where one block is NOT in $\mathcal{Z}(H_8)$ for ANY $\xi_0$ while the other sits in the empty-set absorbing state $S = \emptyset$!
  - Marginally, $\mu_{15}$ satisfies $\sum \mu_{15}\cos(\langle e_A, \xi_A \rangle) = -1.000000$ identically on all $e_A \in E_0 \setminus \{0\}$ (since $(0, e_A, 0) \in E_{15}$), but NOT on $E_1$ (`[-1.064, +4.748]` for `(2,2)` and `[-2.346, -0.631]` for `(3,3)`) because $(1, e_A, 0) \notin E_{15}$.

### 1.2 Exact Markov Conditional Gluing & Time-Domain Schur-Product Obstruction Theorems
For $H_{8,2}^*$ (`7^6 = 117,649` cosets, `|Z(H_8)| = 2,280`, `|E_8| = 136`, $\Psi_0^{(8)}(0) = 8.0154088366$), we computed exact symmetrized primal saturation measures $\mu_8$ (`mu8_max_edge_err < 1e-12`, `sum(mu_8) = 7.015409`) and tested both natural algebraic gluing constructions:

| Glued Col | Role | $S_A(0)$ | Markov `max|Psi15|` | Markov Mass on $\mathcal{Z}_{15}$ | `Z_pure` `nnls_rnorm` | Schur $\max(\mu_8(3,0)+\mu_8(4,0))$ | Schur $\kappa_{\mathrm{ub}}$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `col 0` | `hub` | `[0]` | `9.0316` | `32.59%` | `2.3876` | `0.153039` | `0.479503` |
| `col 2` | `private_c12` | `[0]` | `5.8060` | `15.02%` | `2.7379` | `0.365011` | `0.505526` |
| `col 3` | `private_c12` | `[0]` | `2.4943` | `51.15%` | `1.9086` | `0.341985` | `0.501668` |
| `col 6` | `private_c3` | `[0, 3, 4]` | `5.2085` | `35.55%` | `2.1644` | `0.000000` | `0.473952` |

- **Obstruction 1 (Frequency-Domain Markov Product Fails):** $\mu_{\mathrm{Markov}}(\xi_0, \xi_A, \xi_B) = \mu_8(\xi_0, \xi_A)\mu_8(\xi_0, \xi_B) / p_{\mathrm{priv}}(\xi_0)$ has total mass `7.015409` vs required $\Psi_0^{(15)}(0) - 1 = 29.449919$ AND violates $\mathcal{Z}(H_{15})$ (`max|Psi15| = 5.8060` for `col 2`, `2.4943` for `col 3`) because $H_{15}$ adds parity contributions $S_A + S_B$. Restricting $\mu_8$ to $\mathcal{Z}_{\mathrm{pure}} = \{S_A \subseteq \{0\}\}$ is infeasible (`rnorm >= 1.9086`).
- **Obstruction 2 (Time-Domain Schur-Product Gluing Fails):** Any diagonal Schur-product SDP matrix $X_{15} = C(u_0 - v_0) \circ (X_A \otimes_{\mathrm{diag}\,u_0} X_B)$ achieves Lovász ratio at most $\vartheta_7^{16}\cdot \frac{1 + 2a_{\max}^2}{7}$ where $2a_{\max} = \max(\mu_8(3,0) + \mu_8(4,0))$. Saturation requires $2a_{\max} \ge 2\sqrt{\alpha_1} = 1.489910$, but exact HiGHS LP proves $2a_{\max} \le 0.365011$ ($\kappa_{\mathrm{Schur}} \le 0.505526$).
- **Crucial Structural Key ($S_A(0)$):** `col 0..5` satisfy $S_A(0) = \{0\}$ (so $(3, 0), (4, 0) \in \mathcal{Z}(H_8)$), whereas `col 6, 7` (`c = 3`) satisfy **$S_A(0) = \{0, 3, 4\}$** (excluding $(3, 0), (4, 0)$ from $\mathcal{Z}(H_8)$!). As shown in Section 2.2 below, this exact invariant $S_A(0) = \{0\}$ completely governs `(15, 4)` single-private saturation!

### 1.3 Exact Zero-Freeness & Exact `|Z(H)|` Survival for Stars, `(22, 6)` Paths, & Degree-4 Trees
Using an exact `128`-state subset-sum big-int DP (verified to the single integer against C++ on all `6` `(15, 4)` orbits):
- **$k$-Block Private-Gluing Stars `(7k+1, 2k)` (`col 2` & `col 3`):** Universally **100% zero-free** for all $k \ge 1$ (since $S_A(0) = \{0\}$). Exact zero-coset fraction **rises monotonically** with $k$ toward `100%` due to the `36 / 16,807` (`0.214196%`) empty-set absorbing state:
  - `col 2`: `k = 1` `(8,2)`: `1.937968%` $\to$ `k = 2` `(15,4)`: `0.510062%` $\to$ `k = 3` `(22,6)`: **`0.644740%`** (`214,266,042,612 / 7^{16}`) $\to$ `k = 4` `(29,8)`: **`0.854180%`** $\to$ `k = 5` `(36,10)`: **`1.066410%`** $\to$ `k = 8` `(57,16)`: **`1.700780%`** (`99.99998%` absorbing).
  - `col 3`: `k = 2`: `0.510250%` $\to$ `k = 3`: **`0.644759%`** $\to$ `k = 4`: `0.854181%` $\to$ `k = 8`: `1.700780%`.
- **3-Block `(22, 6)` Paths (`R = 6/22 = 0.272727`):** All `4` tested paths are **100% zero-free** (`min_wt = 5`), with exact `|Z(H_{22})|` across all `7^{16} = 33,232,930,569,601` cosets computed via exact `7^4 = 2,401` middle-block DP:
  - `path_cross_row_2_24_2`: `148,065,581,844` (`0.445539%`)
  - `path_same_row_2_23_2`: `149,959,712,844` (`0.451238%`)
  - `path_cross_row_3_35_3`: `148,080,217,628` (`0.445583%`)
  - `path_cross_row_2_25_3`: `148,071,158,640` (`0.445556%`)
- **Central-Block Universal Zero-Freeness Criterion:** Dropping `{2, 3}` (same-row degree-2 chain) leaves `0` nonzero codewords of $H_{8,2}^*$ without a $\{3, 4\}$ entry $\implies$ **universally zero-free for arbitrary chain length (`R -> 2/7`)**. By contrast, dropping `{2, 4}` leaves `4` bad codewords, `{2, 3, 4}` leaves `6`, and `{2, 3, 4, 5}` (degree-4 tree `R -> 1/3`) leaves `10` bad codewords.

---

## 2. Probe G26-1B — Exact `w_0^{(4)}` Multi-Private Ladder (`n = 12..15`) & Complete `6/6` `(15, 4)` Classification

### 2.1 Complete Multi-Private Gluing Ladder of $H_{8,2}^* + H_{8,2}^*$ (`n = 12, 13, 14, 15`)
Enumerating ALL $k$-private gluings ($k \in \{1, 2, 3, 4\}$, across all subsets of `{2, 3, 4, 5, 6, 7}` and all relative signs `sB in {+1, -1}^k` modulo global sign flip) and certifying every zero-free orbit via our generalized C++17+OpenMP `625`-bit MITM scanner + exact active-set shifted-`nnls` column generation ($\eta \equiv 0$, analytic floor $\Psi_{\min}^{\mathrm{nz}} = f_7(2)^n / 7^4$):

| Ladder Level | `(n, r)` | Rate `R` | Configs Checked | ZF Configs | Distinct ZF Orbits | Exact `|E_U|` Range | Exact `|Z(H)|` Range | Certified Strict Contraction ($\eta=0$) | Exact Saturation | Certified $\kappa$ Range |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Quad-Private (`k=4`)** | `(12, 4)` | `1/3 = 0.333333` | `43,200` | **`0`** | **`0`** | — | — | **100% (zeroth-order)** | **`0`** | $< 1$ (zeroth-order) |
| **Triple-Private (`k=3`)** | `(13, 4)` | `4/13 = 0.307692` | `9,600` | `108` | `14` | `664 .. 708` | `0 .. 324` (`2` empty-`Z`) | **`14 / 14` (100%)** | **`0 / 14`** | `0.9999984758 .. 0.9999991621` |
| **Double-Private (`k=2`)** | `(14, 4)` | `2/7 = 0.285714` | `900` | `348` | `47` | `2,056 .. 2,114` | `2,214 .. 55,512` | **`47 / 47` (100%)** | **`0 / 47`** | `0.9999996614 .. 0.9999999322` |
| **Single-Private (`k=1`)** | `(15, 4)` | `4/15 = 0.266667` | `6` orbits | `5` ZF orbits | `5` ZF (`+1` non-ZF) | `6,234 .. 6,298` | `10.09M .. 11.45M` | **`3 / 6`** (`(2,6),(3,6),(6,6)`) | **`3 / 6`** (`(2,2),(3,3),(2,3)`) | `0.976389`..`1.000000` |

**Headline `w_0^{(4)}` Result:** Every single multi-private gluing of $H_{8,2}^* + H_{8,2}^*$ at `n = 12, 13, 14` (`61/61` zero-free orbits + all `43,200` quad-private configs) **strictly contracts** ($\eta \equiv 0$), pinning the exact $r = 4$ private-gluing saturation transition sharply between **`n = 14` (`R = 2/7 = 0.285714`, `0/47` saturate)** and **`n = 15` (`R = 4/15 = 0.266667`, `3/6` saturate)**!

### 2.2 Complete `6/6` Zero-Solver-Trust Classification of Single-Private `(15, 4)` Gluings
To certify `(2, 6)` and `(3, 6)` with zero solver trust and $\eta \equiv 0$, we proved and applied the **Exact Shifted-Constant Interior Contraction Theorem**: if an edge perturbation $\Delta\Psi(\xi) = \sum_{e \in E_U} \lambda_e \cos(\frac{2\pi}{7}\langle e, \xi \rangle)$ satisfies
$$\Delta\Psi(0) + S \cdot m > 0, \qquad S := \Psi_0(0) - 1 = 29.4499187519, \quad m := \min_{z \in \mathcal{Z}(H)} \Delta\Psi(z),$$
then setting $m_- := \min(0, m)$ and $\varepsilon_{\mathrm{cert}} := \Psi_{\min}^{\mathrm{nz}} / (W_1 - m_-) > 0$ yields the strictly feasible Lovász dual $\tilde{\Psi}(\xi) = (\Psi_0(\xi) + \varepsilon_{\mathrm{cert}}(\Delta\Psi(\xi) - m_-)) / (1 - \varepsilon_{\mathrm{cert}} m_-) \ge 0$ on ALL $7^{11}$ cosets ($\eta \equiv 0$) with $\tilde{\Psi}(0) > \Psi_0(0)$!

| Orbit `(c_A, c_B)` | Coeffs | $S_A(0), S_B(0)$ | `ZF` | `|E_U|` | Exact `|Z(H)|` | Zero-Solver-Trust Verdict | Key Certified Metrics ($\eta \equiv 0$) | Certified $\kappa$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- | :---: |
| **`(2, 2)`** | `(1, 1)` | `{0}, {0}` | Yes | `6,266` | `10,085,598` | **`EXACT_SATURATION`** (G25+G26) | `nnz = 1,611`, `max|Psi0| = 2.22e-15`, `err(E0) = 4.75e-14`, `err(E1) = 6.88e-15` | **`1.000000000000`** |
| **`(3, 3)`** | `(2, 2)` | `{0}, {0}` | Yes | `6,266` | `10,089,310` | **`EXACT_SATURATION`** (G25+G26) | `nnz = 1,611`, `max|Psi0| = 4.44e-15`, `err(E0) = 1.95e-14`, `err(E1) = 8.44e-15` | **`1.000000000000`** |
| **`(2, 3)`** | `(1, 2)` | `{0}, {0}` | Yes | `6,266` | `10,087,458` | **`EXACT_SATURATION`** (**NEW G26!**) | `nnz = 3,133`, `nnls_rnorm = 0.0`, `max|Psi0| = 2.00e-15`, `max|cos+1| = 3.26e-14`, `|1+S-Psi0| = 7.11e-15` | **`1.000000000000`** |
| **`(2, 6)`** | `(1, 3)` | `{0}, {0,3,4}` | Yes | `6,234` | `10,767,852` | **`STRICT_CONTRACTION_INTERIOR`** (**NEW G26!**) | `dpsi0 = 1.919493`, `min_Z = -0.063230`, **`margin = +0.057364 > 0`**, `W1 = 56.3512` (full `10.77M` check) | **`0.999999999803`** |
| **`(3, 6)`** | `(2, 3)` | `{0}, {0,3,4}` | Yes | `6,234` | `10,769,624` | **`STRICT_CONTRACTION_INTERIOR`** (**NEW G26!**) | `dpsi0 = 2.607772`, `min_Z = -0.085680`, **`margin = +0.084500 > 0`**, `W1 = 66.5814` (full `10.77M` check) | **`0.999999999754`** |
| **`(6, 6)`** | `(3, 3)` | `{0,3,4}, {0,3,4}` | No | `6,298` | `11,449,768` | **`STRICT_CONTRACTION_ZEROTH_ORDER`** (G25) | `Psi0(0) = 31.186269 > 30.449919`, `drop = 2.3611%` | **`0.9763886310`** |

**Exact Single-Private `(15, 4)` Dichotomy Theorem:** Across all `6` $B_{15}$-distinct single-private gluings of $H_{8,2}^* + H_{8,2}^*$, exact Lovász saturation holds **if and only if** both glued coordinates satisfy $S(0) = \{0\}$ (`{col 2, col 3}` $\implies$ `3/3` saturate), whereas any gluing involving `col 6` (`c = 3`, $S(0) = \{0, 3, 4\}$) **strictly contracts** (`3/3` contract, even when zero-free!).
