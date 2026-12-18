# Stage 25 — Track 2 (`primal-architect`) Cycle 1 Report

**Owner:** `primal-architect`  
**Directory:** `/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/`  
**Hardware:** AMD Ryzen 9 9950X CPU only (`CUDA_VISIBLE_DEVICES=""`, `<= 12` threads, AVX-512 `vpopcntdq`, zero `/tmp` writes, all scratch binaries deleted).

---

## 1. Executive Summary & Pre-Flight Gate Verdict

**Cycle-1 Pre-Flight Gate: PASSED (Strictly beats the `d = 7` chiral baseline `3,430` by `+140` vertices with ZERO `baseR5`, ZERO $5^d$ waveguide walls, and strict raw + translation-invariant chirality).**

### Certified Non-`baseR5` Flagship Witnesses (All in `primal/`, Verified Conflict-Free)

| Witness File | $d$ | Size $|S|$ | Rate $|S|^{1/d}$ | Raw $|S \cap (-S)|$ | $\max_c |S \cap (c - S)|$ | Min 1D Slice | Structural Class / Non-Product Proof |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: | :--- |
| `d7_h6_3x4_champion.json` | **7** | **`3,570`** | `3.217541` | **`0`** | `2,064` (`57.8%`) | `327` | **Non-product `H_6(3) ⊠ H_6(4)` port-coupled (`+140` over chiral `3,430`, `+6` over `33 × 108`); `proj = 68 × 219`.** |
| `d7_chiral_twisted_best.json` | **7** | **`3,564`** | `3.216767` | **`0`** | **`268` (`7.5%`)** | `324` | **Twisted chiral fiber bundle `33 ⋉ {108_u}` (`+134` over chiral `3,430`); ultra-low `7.5%` translation-invariant inversion symmetry; `proj = 33 × 1,859`.** |
| `d7_ladder_chiral_best.json` | 7 | `3,430` | `3.199205` | `0` | `3,087` (`90.0%`) | `490` | Full-support `[7,3]_7` quotient (`10 × 343`, ties prior chiral `3,430`). |
| `d6_h6_3x3_champion.json` | **6** | **`1,095`** | `3.210473` | **`0`** | `444` (`40.5%`) | `102` | **Non-product `H_6(3) ⊠ H_6(3)` port-coupled (`+6` over `33^2 = 1,089`, `+21` over sliver ceiling `1,074`); `proj = 68 × 68`.** |
| `d6_chiral_twisted_best.json` | 6 | `1,089` | `3.207534` | `0` | `142` (`13.0%`) | `99` | Twisted chiral fiber bundle `33 ⋉ {33_u}` (`proj = 33 × 327`). |
| `d6_ladder_best.json` | 6 | `1,078` | `3.202112` | `0` | `490` (`45.5%`) | `154` | Full-support 2D quotient `C_7^6 / H_49` (`22 × 49`, strictly beats `3 × 343 = 1,029` by `+49` and all sliver lattices `1,074`). |
| `euler_d4_108.json` | 4 | `108` | `3.223710` | `0` | `90` (`83.3%`) | `15` | Fresh non-`baseR5` strictly chiral `108` from overpacked continuous Korobov `m = 109` floor-peel + Full-Torus DLS. |
| `c7_d3_chiral_best.json` | 3 | `33` | `3.207534` | `0` | `26` (`78.8%`) | `3` | Exact strictly chiral `33` in $C_7^3$ (CP-SAT `2^3`-cube clique encoding). |

### Non-`baseR5` Port-Rich `H_6` Core Witnesses (Exact CLARABEL SDP Verified)

| Port Core File | $d$ | Counts `[B, N, A, D, H, V]` | Exact $\vartheta_w(H_6)$ | Port Rate $\vartheta_w^{1/d}$ | Exact $H_6^{\boxtimes 2}$ Lower Bound |
| :--- | :---: | :--- | :---: | :---: | :--- |
| `h6_d3_champion.json` | 3 | `[31, 27, 4, 2, 2, 2]` | **`33.393115`** | `3.220221` *(vs `33^(1/3) = 3.2075`)* | `1,093` (and cross with `[26,17,6,6,7,7]` gives **`1,095`**) |
| `h6_d4_champion.json` | 4 | `[104, 95, 9, 3, 4, 4]` | **`108.489260`** | `3.227355` *(vs `108^(1/4) = 3.2237`)* | `11,672` (and `[105,98,5,5,3,3]` gives **`11,673`**) |

---

## 2. Cycle-1 Mechanisms Tested & Hidden Assumptions Broken

### Mechanism 1 — Universal FFT 3-Set `H_6` Port Extractor + Restricted-DLS Repair + Chiral Twisted Fiber Bundles
- **Hidden assumptions broken:** (i) Reusing `baseR5`'s 5D orbit (`359, 322, 19, 26, 8, 8`); (ii) $D_7$ reversal symmetry; (iii) $5^d$ hard waveguide walls; (iv) Cartesian fiber alignment.
- **Mathematical formulation:**
  1. For ANY pair of size-$M$ independent sets $(I_1, I_2)$ in $C_7^{\boxtimes d}$, setting $B = I_1 \cap I_2$, $H = I_1 \setminus I_2$, $V = I_2 \setminus I_1$ leaves a forbidden set $F = N[H] \cap N[V]$ for $I_3$. Evaluating $|(T + s) \cap F|$ over all $7^d$ shifts $s$ via $d$-dimensional FFT cross-correlation (`0.2 ms` per template) + restricted DLS repair on $C_7^{\boxtimes d} \setminus F$ automatically yields exact valid `H_6` realizations (`B, N, A, D, H, V`) without ever collapsing into the degenerate $P_B = P_N = I$ fixed point that traps unconstrained $\overline{H_6} \boxtimes C_7^{\boxtimes d}$ MWIS.
  2. Coupling non-`baseR5` `H_6(3)` and `H_6(4)` via the optimal 7-term $H_6^{\boxtimes 2}$ support `{(B,B), (N,V), (D,V), (A,H), (H,N), (H,D), (V,A)}` gives exact size $B_1 B_2 + (H_1 + V_1)(N_2 + A_2 + D_2) + \text{cross}$ — strictly exceeding product bounds (`1,095 > 1,089` at $d=6$; `3,570 > 3,564` at $d=7$), and shifting by the FFT-exact minimum-autocorrelation shift $t = 3 c_{\min} \bmod 7$ guarantees $|S \cap (-S)| = 0$.
  3. Independently, twisting the `108`-fibers over our strictly chiral `33`-base (`S_7 = \bigcup_{u \in S_3} \{u\} \times \phi_u(S_4)`) keeps `|S ∩ (-S)| = 0` automatically while crushing global translation-invariant inversion symmetry $\max_c |S \cap (c - S)|$ down to **`7.5%`** (`268 / 3,564`) at $d = 7$ and **`13.0%`** (`142 / 1,089`) at $d = 6$.

### Mechanism 2 — Free Full-Support Translation & Non-Symmorphic Chiral Screw-Axis Space-Group Quotients + Subgroup-Descent Ladder
- **Hidden assumptions broken:** Pure-permutation diagonal fixed-point self-conflicts (`strike4`) and single-lattice periodicity.
- **Key findings:**
  - **Full-support 2D translation quotients $C_7^{\boxtimes 6} / H_{49}$ (`|Q| = 2,401`):** `55 / 160` dense subspaces hit **`22 × 49 = 1,078`** (`|S ∩ (-S)| = 0`, `max_inv = 45.5%`), strictly beating $C_7 \boxtimes [5,3]_7 = 1,029$ by `+49` and beating every sliver lattice (`1,074`).
  - **Subgroup-descent at $d = 8$ (`|H| = 2,401 -> 343`):** Jumped `9,604 -> 11,319 = 33 × 343` (`+283` over sliver ceiling `11,036`).
  - **Non-symmorphic chiral screw axes** ($T(x) = \varepsilon \cdot \pi(x) + b \pmod 7$ with zero fixed points, e.g. `d6_frob21_z7xz3` order `21`, `d7_screw42_322` order `42`): strictly beat `strike4` pure-permutation quotients (`990 -> 1,064` at $d=6$; `2,439 -> 3,157` at $d=7$, all `|S ∩ (-S)| = 0`), while diagnosing that enforcing rigid space-group order $\ge 10$ still trails full-torus multi-port packings.

---

## 3. Diagnostic Findings (What Stalled & Exact Mathematical Causes for Cycle 2)

1. **Continuous-Torus Soft-$L_\infty$ FIRE MD (`euler_torus_md.cpp`, `multibasis_torus_crystal.cpp`, `multibasis_melt_md.cpp`):**
   - Starting from random or low-$r_{\min}$ continuous clouds at $d = 5, 6$ jams in an amorphous liquid (~55% volume fraction, `325` at $d=5$).
   - **Success at $d=4$:** Overpacked continuous Korobov (`m = 109`, $r_{\min} = 1.9266$) $\to$ floor-peel (`105`) $\to$ Full-Torus DLS immediately yields **strictly chiral `108`** (`euler_d4_108.json`).
   - **Multi-basis continuous crystals $\bigcup_{c=0}^{r-1}(\Lambda_m + s_c)$:** Reached $r_{\min} = 1.9444$ at $d=4, M=108$ and $r_{\min} = 1.8990$ at $d=6, M=1,120$ (`r=4, m=280`), proving close continuous proximity to $2.0$, but rigid flat $\Lambda_m$ prevents the final `5%` shear clearance.
2. **Unconstrained $\overline{H_6} \boxtimes C_7^{\boxtimes d}$ MWIS (`h6_port_forge.cpp`):**
   - Because `sep(B, N) = false` and every boundary vector $g \in \mathrm{TH}(H_6)$ satisfies $g_B + g_N = 1$, random-start MWIS degenerates into the trivial equal-copy fixed point $P_B = P_N = I$, $A = D = H = V = \emptyset$ ($\vartheta_w = |I|$). Our **FFT 3-Set Extractor** completely breaks this degeneracy!
3. **Internal Disjoint $C_5$-Tile Packing ($p \cdot C_5 \sqcup q \cdot K_1 \hookrightarrow C_7^{\boxtimes d}$, `c5_tile_packer.py`):**
   - Proved exact surface-area halo obstruction: minimum closed-neighborhood footprint of a $C_5$-tile is `21 > 20.12 = sqrt(5)·9` at $d=2$ (CP-SAT proves `p=0, q=10` optimal) and `82 > 60.37 = sqrt(5)·27` at $d=3$. Hence non-trivial port gains MUST come from **large overlapping interior cores** (`H_6` or higher-order port graphs), not tiny isolated $C_5$ tiles.
4. **AVX-512 `VPOPCNTQ` Fixed-$M$ Min-Conflicts (`avx512_minconf_forge.cpp`):**
   - Achieved blazing L1-cached AVX-512 throughput (~8s for millions of full-set evaluations across $d=5, 6, 7$), but restricting candidate moves exclusively to `conf_list` froze all `deg == 0` neighbor cubes in place (`d=5 M=367 -> min_conf=42`).

---

## 4. Sharp Cycle-2 Breakthrough Vectors (Ready to Execute)

1. **Direct Non-`baseR5` High-Dimensional Port Cores at $d = 5$ and $d = 6$ (Target $\vartheta_w^{1/d} > 3.259317$ and $d=6 > 1,109$):**
   - Apply our **FFT 3-Set `H_6` Extractor + Restricted-DLS Repair** directly to:
     - **Fresh non-`baseR5` $d = 5$ cores** (discovering a genuinely non-`baseR5` $d=5$ independent set of size `360..368` via **All-Mobile Billiard-Ball AVX-512 Min-Conflicts**, where `deg == 0` cubes surrounding a conflicting cube slide out of the way, plus circular-partition simulated annealing!), and
     - **Non-`baseR5` $d = 6$ cores** (`1,095` and `1,078` in $Q_6(H_{49})$) + **generalized port graphs beyond `H_6`** (e.g., 8-to-12-vertex split-port Venn refinements of 3–4 independent sets $(I_1, I_2, I_3, I_4)$ whose $\vartheta_w(G_{\mathrm{port}})$ strictly exceeds $\vartheta_w(H_6)$!).
2. **All-Mobile Billiard-Ball AVX-512 `VPOPCNTQ` Solver + Exact Circular-Partition Optimization:**
   - Unfreeze `deg == 0` cubes in `avx512_minconf_forge.cpp` (billiard-ball chain moves) + test **nonlinear circular $K_{7/2}$ coverings** $f_0, \dots, f_{d-1} : \mathbb{Z}_M \to \mathbb{Z}_7$ directly at $M = 368$ ($d=5$), $M = 1,115..1,200$ ($d=6$), and $M = 3,700..3,900$ ($d=7$).
3. **Deepen `H_6(3)` & `H_6(4)` $\to$ Push $d = 7$ Chiral Past `3,600+` (Toward `3,686`) and $d = 6$ Past `1,109`:**
   - Run C++ multi-threaded restricted-DLS + CP-SAT on $C_7^3 \setminus F$ and $C_7^4 \setminus F$ to push `H_6(3)` (`h >= 5, hits = 0` $\implies H_6(3)^2 \ge 1,114 > 1,109$!) and `H_6(4)` (`h >= 12, hits = 0` $\implies H_6(3) \boxtimes H_6(4) > 3,620$!).
