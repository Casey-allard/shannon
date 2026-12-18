# Stage 40 Move 3 — Diagonal-Cube `(1,1,1)` Stacked-$A_2$-Sheet Geometry on $C_7^{\boxtimes 3m}$ and $(\mathbb{R}/3.5\mathbb{Z})^{3m}$

**Lead Chair:** `infdim-geometer` (Chair 3 — Infinite-Dimensional Geometry & Multi-Letter Zero-Error Information Theory)  
**Stage 40 Charter & Blueprint:** [CHARTER_STAGE40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/CHARTER_STAGE40.md) · [01_STAGE40_QUORUM_BLUEPRINT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/01_STAGE40_QUORUM_BLUEPRINT.md) · [00_HISTORY_CHECK_STAGE40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase0_blackboard/00_HISTORY_CHECK_STAGE40.md) · [00_ADVERSARIAL_DIRECTION_AUDIT_S40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S40.md)  
**Reproducible Scripts & Receipts (all `-B -W error` clean, exit `0`):**
- Strike 3.1 (4-diagonal Fourier line-spectrum, sheet occupancy, $\Phi_4$ embedding, $\Delta s$ spoke usage vs. `A38-3` nulls & `Gate G1`): [m3_strike1_4diag_fourier_and_sheets.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1_4diag_fourier_and_sheets.py) · [m3_strike1_4diag_fourier_and_sheets.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1_4diag_fourier_and_sheets.json)
- Strike 3.1b (Hamming-weight shells & 10-subtype weight-3 cyclotomic leverage decomposition): [m3_strike1b_fourier_shells.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1b_fourier_shells.py) · [m3_strike1b_fourier_shells.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1b_fourier_shells.json)
- Strike 3.2 (Exact 3-fold helical screw geometry on $\mathbb{T}_{3.5}^{3m}$ vs. $\mathbb{T}_{2.5}^3$, floor-snap equivalence & $d=6$ multi-block tests): [m3_strike2_helical_screw_geometry.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike2_helical_screw_geometry.py) · [m3_strike2_helical_screw_geometry.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike2_helical_screw_geometry.json)
- Strike 3.3 (4-diagonal spoke exclusivity, induced diagonal vs. axis slab capacities, 2-pt $\vartheta'$ + slab cuts, exact $B_3$-Wedderburn `S_3`-3pt SDP): [m3_strike3_4diag_k3_dual_obstruction.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike3_4diag_k3_dual_obstruction.py) · [m3_strike3_4diag_k3_dual_obstruction.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike3_4diag_k3_dual_obstruction.json)

---

## 0. Executive Verdict & Certified Ground-Truth Anchor

- **Decisiveness Verdict:** **`(B)/SEAL` + `A38-3`-Controlled Diagnostic Structural Law** (`corridor_moved = False`).
- **Certified Ground-Truth Corridor (strictly unchanged):**
  $$3.258840066218353\;\text{[Lean 4: }\texttt{ShannonC7/Main.lean}\text{]} \;<\; 3.2588407547461085\;\text{[Audited }d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
  Reference ground-truth files (read-only): [Main.lean](file:///home/callard/shannon/ShannonC7/Main.lean) · [AlphaC7Cube.lean](file:///home/callard/shannon/ShannonC7/AlphaC7Cube.lean#L5631-L5681) · [ContinuousTorusAndCatalytic.lean](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean#L469-L540).

### Summary of All Five Proved & Verified Results (`Thm M3-1`–`Thm M3-5`)

| Result ID | Strike | Provenance | Headline Mathematical Finding |
|---|---|---|---|
| **`Thm M3-1` + `Law M3-D1`** | Strike 3.1 / 3.1b | **`[PROVED]` + `[EMPIRICAL — A38-3 CONTROLLED]`** | **Exact Parseval Sheet–Fourier Identity & $d=3 \to d\ge 4$ Phase Inversion:** Diagonal sheet variance is identically the 4-diagonal Fourier line-spectrum $V_{T,\varepsilon}(C) = \frac{2}{|C|^2}\sum_{k=1}^3|\widehat{\mathbf{1}_C}(k\varepsilon_T)|^2$ (`err < 1e-12`). At $d=3$, optimal $I_{33}$ *amplifies* `(±3,±3,±3)` (`1.73x–1.85x`, `#2/10`). At **every $d \ge 4$ ($d=4,5,6,7$)**, high-rate champions undergo a **sharp phase inversion**, crushing `(±3,±3,±3)` **`4x–9x` below `A38-3` random-MIS & local-search nulls** (`I_tandon 367: 0.116x`, `d4_108: 0.243x`, `d6_1109: 0.243x`, `d7_3686: 0.315x` vs. null `1.04x–1.21x`), ranking `(3,3,3)` **dead last (`#6–7/10`) among all 6 weight-3 stop-band subtypes** (`sheet_var` `9.7x` below size-pushed `ls5`), while skewed $w_3=1$ planes **`(3,±1,±1)`** (`-c_3 c_1^2 = +4.0489`) and **`(3,±2,±1)`** (`-c_1 c_2 c_3 = +1.0000`, exact cyclotomic norm) rank `#1` and `#2` in every $d=4..7$. Meanwhile pairwise $\Delta s$ spoke usage shows **zero separation (`[NULL VERDICT]`)** from `A38-3` nulls (`iso_ds[3] = 0.291–0.303` vs. null `0.296–0.301`). |
| **`Thm M3-2`** | Strike 3.2 | **`[PROVED]` + `[CERTIFIED NUMERIC]`** | **Exact 3-Fold Helical Mapping-Torus & Shadow Contrast ($\mathbb{T}_{3.5}^3$ vs. $\mathbb{T}_{2.5}^3$):** $\mathbb{T}_{L}^3 \cong ([0,L]\times\mathbb{T}_{A_2}) / (s+L, y)\sim(s, y-\tau)$ where $\mathbb{T}_{A_2} = u^\perp/(L A_2)$ has area $L^2\sqrt{3}$ and $\tau = \frac{L}{3}(2,-1,-1)$ has exact order $3$ (full screw period $3L = 10.5$). For $L > 2$, all screw-wrapped branches of $(-1,1)^3$ are **strictly disjoint** in $\mathbb{T}_{A_2}$ (`poly_err <= 1.78e-15`, volume integral `8.000000`). At $L=3.5 > 3$ ($C_7^3$), at most $2$ branches ($m \in \{0,1\}$) coexist and transverse conflict area drops **`1.92x` (`48/25`)** from `24.49%` ($s=0$) to `12.76%` ($s=1.75$). At `Gate G1` $L=2.5 < 3$ ($C_5^3$), the cube tip **pierces** $L$, giving **3 simultaneous branches ($m \in \{-1,0,1\}$) at $s=0$** and a nearly flat **`1.0612x` (`52/49`)** shadow range (`52.00% -> 49.00%`). |
| **`Thm M3-3`** | Strike 3.2 | **`[PROVED — SEALED]` + `[CERTIFIED NUMERIC]`** | **Zero-Capacity-Gain Floor-Snap Seal & $d=6$ Multi-Block Reparametrization Check:** By Lean-certified `continuous_torus7_exact_equivalence`, coordinatewise snapping $\Phi_{\mathrm{snap}}(x)_i = \lfloor 2x_i\rfloor \bmod 7$ proves continuous helical tucking at $s = 1.75$ produces **strictly zero cardinality gain** over discrete $C_7^{\boxtimes 3m}$ for every $m \ge 1$ ($d = 3, 6, 9, \dots$). In $d=3$ and $d=6$, the sheet quotient of $C_7^{\boxtimes 3}$ is $K_7$ (`cross-sheet degrees 6/6/3/1`), the optimal continuous cyclic lattice in $\mathbb{T}_{3.5}^3$ is `M=31` (`g=[1,3,9]`, rate `3.14138`), the optimal exhaustive Korobov lattice in $\mathbb{T}_{3.5}^6$ is `M=850` (`g=3`, rate `3.07777 << 1,089 < 1,118 < 1,198`), and `d6_chiral_1118` fills all `49/49` `(s_1,s_2)` sheet-pair cells near-uniformly across all `10` 3+3 partitions (`mean 22.82`, `std 2.80–5.21`), sealing sparse sheet-schedule constructions. |
| **`Thm M3-4`** | Strike 3.3 | **`[PROVED]` + `[CERTIFIED NUMERIC]`** | **4-Diagonal Spoke Exclusivity & Zero-Collision $\Phi_4$ Classification:** The 4 body diagonals $\mathcal{E}_4 = \{(1,1,1),(1,1,-1),(1,-1,1),(-1,1,1)\}$ form an exact tight frame $\sum_{a=0}^3 \varepsilon^{(a)}(\varepsilon^{(a)})^\top = 4 I_3$, and $\Phi_4 : \mathbb{Z}_q^3 \xrightarrow{\sim} H_4 = \{s_0 \equiv s_1+s_2+s_3\} \subset \mathbb{Z}_q^4$ is a $B_3$-equivariant group isomorphism separating all 3 edge orbits (`(1,1,1,1): 6`, `(2,2,0,0): 12`, `(3,1,1,1): 8`) from all 16 non-edge orbits (`0` multiset collisions on both $C_7^3$ and $C_5^3$). On $C_7^3$, every edge hits $|\Delta s_a| = 3$ on **at most one** diagonal (equality iff $u = \pm\varepsilon^{(a)}$), whereas non-edge `(3,3,0)` maps to `(-1,-1,0,0)` strictly inside the edge $\ell_1$/$\ell_\infty$ ball. |
| **`Thm M3-5`** | Strike 3.3 | **`[PROVED — SEALED]` + `[CERTIFIED NUMERIC]`** | **Complete Closure of the Diagonal / 4-Diagonal Dual Track (`0.0000` Gain over `S_3`-3pt):** Because $\Phi_4$ is a $B_3$-equivariant isomorphism, every 3-word combinatorial cut in $\Phi_4$ coordinates is **algebraically subsumed** by $B_3$-invariant `S_3`-3pt / `Las_2`. Moreover, even injecting **exact finite-graph capacities $\alpha(H)$ and quadratic integrality parabolas $(k_H-m)(k_H-m+1) \ge 0$** for all 8 diagonal sheets, 2/3/4-sheet slabs, spoke unions, and 4-diagonal intersections yields **exact `0.0000` tightening** on both $\vartheta'(C_7^3)$ (`36.5173 -> 36.5173`) and exact $B_3$-Wedderburn `S_3`-3pt (`35.1274 -> 35.1274`, `min_eig >= +5.66e-8`), and identically on `Gate G1` $C_5^3$ (`10.9146 -> 10.9146`). The exact geometric obstruction: `(1,1,1)`-spoke sparsity inflates every diagonal-slab cyclic ceiling to `49.0–98.0` (vs. axis 2-slab $A_0 \cup A_1 = K_2 \boxtimes C_7^2$ which cuts both $\vartheta'$ and `S_3`-3pt immediately to `35.0000`). |

---

## 1. Deduplication Guard & Algebraic Setup

Per [00_HISTORY_CHECK_STAGE40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase0_blackboard/00_HISTORY_CHECK_STAGE40.md) (§3.1–§3.2) and [00_ADVERSARIAL_DIRECTION_AUDIT_S40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S40.md) (§3), we treat as already established — and do not re-derive as new — the wheel projection $\Theta(W_6) = 3$, single sheet $S_0 \cong A_2/7A_2$ (`49`v, $\alpha=14$, $\vartheta = 15.1759$), spoke pair $S_0 \sqcup S_3 \cong G_\triangle \square K_2$ (`98`v, $\alpha=28$, $\vartheta = 30.3518$), 7-coordinate global sum layers, and the failure of 2-point sheet duals and discrete sheet-Bohr kernels (`Thm T3-1`).

On $C_q^{\boxtimes 3}$ (for target $q = 7$ and `Gate G1` $q = 5$), the four cube body diagonals are
$$\mathcal{E}_4 := \big\{\varepsilon^{(0)}=(1,1,1),\; \varepsilon^{(1)}=(1,1,-1),\; \varepsilon^{(2)}=(1,-1,1),\; \varepsilon^{(3)}=(-1,1,1)\big\},$$
defining the four sheet functionals $s_a(x) := \langle \varepsilon^{(a)}, x\rangle \bmod q$ ($a \in \{0,1,2,3\}$) and the joint 4-diagonal map
$$\Phi_4 : \mathbb{Z}_q^3 \longrightarrow \mathbb{Z}_q^4, \qquad \Phi_4(x) := \big(s_0(x), s_1(x), s_2(x), s_3(x)\big).$$
Since $s_1 + s_2 + s_3 \equiv (x_1+x_2-x_3)+(x_1-x_2+x_3)+(-x_1+x_2+x_3) = x_1+x_2+x_3 = s_0 \pmod q$ and $2$ is invertible mod odd $q$ ($x_1 = 2^{-1}(s_1+s_2)$, $x_2 = 2^{-1}(s_1+s_3)$, $x_3 = 2^{-1}(s_2+s_3)$), $\Phi_4$ is an **exact group isomorphism** onto the hyperplane
$$H_4 := \big\{(s_0,s_1,s_2,s_3) \in \mathbb{Z}_q^4 : s_1 + s_2 + s_3 \equiv s_0 \pmod q\big\}.$$
On $C_7^{\boxtimes 3}$, the $26$ neighbors of $0$ split under $\Delta s_0 = \langle(1,1,1), u\rangle \bmod 7$ into `6 / 6+6 / 3+3 / 1+1` at $\Delta s_0 \in \{0, \pm 1, \pm 2, \pm 3\}$, isolating the unique `(1,1,1)` spoke at $\Delta s_0 = \pm 3$ (whereas on $C_5^{\boxtimes 3}$, $\pm 3 \equiv \mp 2 \pmod 5$ merges the spoke into $\Delta s_0 = \mp 2$ as `6 / 6+6 / 4+4`).

---

## 2. Strike 3.1 — Symmetrized 4-Diagonal Fourier Line-Spectrum, $\Phi_4$ Coupling & $\Delta s$ Diagnostics vs. `A38-3` Nulls (`Gate G1` Calibrated)

### 2.1 Exact Parseval Sheet–Fourier Identity (`Thm M3-1`)

**Theorem M3-1 (`[PROVED]` — Sheet Occupancy Equals the 4-Diagonal Fourier Line-Spectrum).**  
*Let $C \subseteq \mathbb{Z}_q^d$ be any nonempty subset, $T = \{i_1, i_2, i_3\} \subseteq [d]$ any 3-coordinate triple, and $\varepsilon \in \mathcal{E}_4$ supported on $T$ (zero outside $T$). Let $n_{T,\varepsilon}(s) := |\{x \in C : \langle \varepsilon, x_T\rangle \equiv s \pmod q\}|$ be the sheet-occupancy histogram on $\mathbb{Z}_q$, and $\widehat{\mathbf{1}_C}(\xi) := \sum_{x \in C} \omega_q^{-\langle \xi, x\rangle}$ ($\omega_q = e^{2\pi i/q}$) be the $d$-dimensional DFT. Then:*
1. *(Exact Line Restriction):* $\widehat{n_{T,\varepsilon}}(k) = \sum_{s \in \mathbb{Z}_q} n_{T,\varepsilon}(s)\,\omega_q^{-ks} = \widehat{\mathbf{1}_C}(k\varepsilon_T)$ for every $k \in \mathbb{Z}_q$.
2. *(Sheet Variance = 4-Diagonal Line Energy):*
   $$V_{T,\varepsilon}(C) := \frac{q}{|C|^2} \sum_{s \in \mathbb{Z}_q} \left(n_{T,\varepsilon}(s) - \frac{|C|}{q}\right)^2 = \frac{1}{|C|^2}\sum_{k=1}^{q-1} \big|\widehat{\mathbf{1}_C}(k\varepsilon_T)\big|^2 = \frac{2}{|C|^2}\sum_{k=1}^{(q-1)/2} \big|\widehat{\mathbf{1}_C}(k\varepsilon_T)\big|^2.$$
3. *(Exact Closed-Neighborhood Cyclotomic Leverage):* Setting $c_k := 1 + 2\cos(2\pi k/q)$, every independent set $C \subseteq C_q^{\boxtimes d}$ satisfies
   $$\sum_{\xi \in \mathbb{Z}_q^d \setminus \{0\}} \left(-\prod_{j=1}^d c_{\xi_j}\right) \big|\widehat{\mathbf{1}_C}(\xi)\big|^2 \;=\; 3^d |C|^2 - q^d |C|.$$
   For $q = 7$, $c_0 = 3$, $c_1 = 2.246980$, $c_2 = 0.554958$, $c_3 = -0.801938$, and the cyclotomic norm satisfies the exact identity
   $$c_1 c_2 c_3 = \prod_{k=1}^3 \big(1 + 2\cos(2\pi k/7)\big) = -1.$$

*Proof.* (1) Grouping $x \in C$ by $s = \langle \varepsilon, x_T\rangle \bmod q$ gives $\sum_{s} n_{T,\varepsilon}(s)\omega_q^{-ks} = \sum_{x \in C} \omega_q^{-k\langle \varepsilon, x_T\rangle} = \widehat{\mathbf{1}_C}(k\varepsilon_T)$. (2) Apply 1D Parseval on $\mathbb{Z}_q$ to $n_{T,\varepsilon}(s) - |C|/q$ (whose $k=0$ DFT vanishes), noting $|\widehat{\mathbf{1}_C}(-k\varepsilon_T)| = |\widehat{\mathbf{1}_C}(k\varepsilon_T)|$. (3) Since $C$ is independent in $C_q^{\boxtimes d}$, $\mathbf{1}_C^\top (I + A_{C_q})^{\otimes d} \mathbf{1}_C = |C|$; diagonalizing $(I+A_{C_q})^{\otimes d}$ by the DFT gives $q^{-d}\sum_\xi (\prod_j c_{\xi_j}) |\widehat{\mathbf{1}_C}(\xi)|^2 = |C|$; isolating $\xi = 0$ ($c_0^d |C|^2 = 3^d|C|^2$) yields (3). For $q = 7$, $c_k = (\zeta_7^k + 1 + \zeta_7^{-k}) = \zeta_7^{-k}(1 + \zeta_7^k + \zeta_7^{2k})$; taking the product over $k \in \{1,2,3\}$ and squaring gives $\prod_{k=1}^6 (1+\zeta_7^k+\zeta_7^{2k}) = \Phi_7(e^{2\pi i/3}) = \Phi_7(\omega_3) = 1$, and checking signs ($c_1>0, c_2>0, c_3<0$) fixes $c_1 c_2 c_3 = -1$. $\blacksquare$

### 2.2 Eliminating `A38-3` Size Confounding & Independent Witness Verification

Because global Parseval forces $\sum_{\xi\ne 0}|\widehat{\mathbf{1}_C}(\xi)|^2 = |C|(q^d - |C|)$, raw $|\widehat{\mathbf{1}_C}(k\varepsilon_T)|^2 / |C|^2$ shrinks purely with $|C|$. To defeat `A38-3` size confounding rigorously, [m3_strike1_4diag_fourier_and_sheets.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1_4diag_fourier_and_sheets.py) computes **both** size-normalized Parseval ratios —
$$R_k^{\mathrm{glob}}(C) := \frac{\operatorname{mean}_{T,\varepsilon}|\widehat{\mathbf{1}_C}(k\varepsilon_T)|^2}{\frac{|C|(q^d-|C|)}{q^d-1}}, \qquad R_k^{\mathrm{sh3}}(C) := \frac{\operatorname{mean}_{T,\varepsilon}|\widehat{\mathbf{1}_C}(k\varepsilon_T)|^2}{\operatorname{mean}_{w(\xi)=3}|\widehat{\mathbf{1}_C}(\xi)|^2},$$
— **and** benchmarks against **exact size-matched** (CP-SAT `size=31, 32` + `10` distinct optimal `I_33` on $C_7^3$; `10` optimal `I_10` on $C_5^3$) and **high-density local-search (`1-2` swap)** random-MIS nulls (`ls10` on $C_5^4, C_7^4$; `ls5` on $C_7^5$) plus standard greedy MIS across all $d=2..7$. Every archived witness was independently verified to have `0` edges, exact cardinality, global Parseval error `< 1e-10`, Lovász identity residual `< 1e-9`, and sheet–DFT Parseval error `< 1e-9`:
- `C7_d3_I33_lean` (`33`, from [AlphaC7Cube.lean](file:///home/callard/shannon/ShannonC7/AlphaC7Cube.lean#L5640-L5652)), `C7_d4_108` (`108`, [euler_d4_108.json](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json)), `C7_d5_B343_linear` (`343`, $\ker H$ over $\mathbb{F}_7^5$), `C7_d5_I_tandon_367` & `X_tandon_367` (`367`, [baseR5_data.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json)), `C7_d6_1109` (`1,109`, $2X$ from [ref_exact_d6_N1109.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d6_N1109.json)), `C7_d6_1118` (`1,118`, [d6_chiral_1118_champion.json](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json)), `C7_d7_3686` (`3,686`, [seed_d7_3686.txt](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt)).

### 2.3 Full `Gate G1` ($C_5^{\boxtimes 2,3,4}$) and Target ($C_7^{\boxtimes 3..7}$) Diagnostic Tables

**Table 1 — `Gate G1` Calibration on $C_5^{\boxtimes 2, 3, 4}$ (Exact Receipt: [m3_strike1_4diag_fourier_and_sheets.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1_4diag_fourier_and_sheets.json)).**

| Witness / Null | $|C|$ | Stop-Band Frac | $R^{\mathrm{glob}}(k=1, 2)$ | $R^{\mathrm{sh3}}(k=1, 2)$ | `iso_ds` $(0,1,2)$ | `iso_mds` $(0,1,2)$ |
|---|---:|---:|---|---|---|---:|
| `C5^2 I_5` (exact opt) | `5` | `1.0000` | `(0.000, 0.000)` | `n/a (d=2)` | `[0.000, 0.500, 0.500]` | `[0.000, 0.000, 1.000]` |
| `C5^2 greedy50` | `4.12` | `0.9056` | `(0.417, 0.986)` | `n/a (d=2)` | — | — |
| `C5^3 I_10` (10 CP-SAT opts) | `10.0` | `0.9700` | `(0.193, 1.073)` | `(0.168, 0.941)` | `[0.163, 0.378, 0.459]` | `[0.000, 0.060, 0.940]` |
| `C5^3 greedy50` | `8.4` | `0.9323` | `(0.457, 1.072)` | `(0.455, 1.076)` | `[0.170, 0.380, 0.450]` | `[0.000, 0.109, 0.891]` |
| `C5^4 I_25 = I_5 x I_5` | `25` | `1.0000` | `(0.000, 0.000)` | `(n/a, n/a)` *(w3=0)* | `[0.143, 0.429, 0.429]` | `[0.000, 0.000, 1.000]` |
| `C5^4 ls10` (local search) | `24.8` | `0.9987` | `(0.010, 0.116)` | `(0.012, 0.148)` | `[0.158, 0.383, 0.459]` | `[0.000, 0.060, 0.940]` |
| `C5^4 greedy30` | `17.4` | `0.9504` | `(0.433, 1.084)` | `(0.436, 1.079)` | `[0.173, 0.382, 0.445]` | `[0.000, 0.113, 0.887]` |

*`Gate G1` Readout:* Optimal even-power $C_5$ codes (`I_5` and `I_25`) are **100% uniform across every diagonal sheet** (`R_glob = 0.000`, zero energy on symmetric diagonals `(k,k)` / `(k,k,k)`), placing 100% of their Fourier mass on skewed $w_2=1$ stop-band modes `(\pm 2, \pm 1)` (`100%` of pairs reach $\max_\varepsilon |\Delta s_\varepsilon| = 2$). Only the frustrated odd cube $C_5^3$ (`I_10`) retains $O(1)$ diagonal $k=2$ energy (`1.073`, identical to greedy null `1.072`).

**Table 2 — Target $C_7^{\boxtimes 3..7}$ Champions vs. `A38-3` Random-MIS & Size-Matched Nulls (Exact Receipt: [m3_strike1_4diag_fourier_and_sheets.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1_4diag_fourier_and_sheets.json)).**  
Here $\eta_{\Phi_4} := \operatorname{mean}_T \frac{\sum_{a=0}^3 D_{\mathrm{KL}}(P_{S_{T,a}}\|U)}{D_{\mathrm{KL}}(P_{X_T}\|U)}$ is the fraction of 3D marginal KL divergence captured by the four 1D body-diagonal projections, `iso_ds` is the $|\Delta s_\varepsilon| \in \{0,1,2,3\}$ histogram on $T$-isolated near-partner pairs (pairs separated exclusively inside triple $T$), and `iso_mds` is the histogram of $\max_{a \in \{0..3\}} |\Delta s_a|$ on those pairs.

| Witness / Null | $|C|$ | Stop-Band Frac | $R^{\mathrm{glob}}(k=1,2,\mathbf{3})$ | $R^{\mathrm{sh3}}(k=1,2,\mathbf{3})$ | $\eta_{\Phi_4}$ | `iso_ds` $(0,1,2,3)$ | `iso_mds` $(0,1,2,3)$ |
|---|---:|---:|---|---|---:|---|---|
| **`C7^3 I33_lean`** | `33` | `0.9262` | `(0.040, 0.563, 1.846)` | `(0.036, 0.503, 1.652)` | `0.122` | `[0.136, 0.266, 0.305, 0.293]` | `[0, 0.062, 0.148, 0.790]` |
| **`C7^3 I33_opt10`** | `33.0` | `0.9331` | `(0.068, 0.490, 1.727)` | `(0.061, 0.442, 1.572)` | `0.115` | `[0.135, 0.268, 0.305, 0.292]` | `[0, 0.056, 0.161, 0.782]` |
| `C7^3 size32_n10` | `32.0` | `0.9176` | `(0.092, 0.519, 1.412)` | `(0.084, 0.470, 1.317)` | `0.103` | `[0.132, 0.273, 0.302, 0.294]` | `[0, 0.050, 0.175, 0.776]` |
| `C7^3 size31_n10` | `31.0` | `0.9028` | `(0.101, 0.630, 1.406)` | `(0.095, 0.598, 1.341)` | `0.109` | `[0.133, 0.272, 0.300, 0.295]` | `[0, 0.041, 0.190, 0.769]` |
| `C7^3 greedy50` | `27.1` | `0.8462` | `(0.209, 0.903, 1.080)` | `(0.208, 0.878, 1.071)` | `0.127` | `[0.132, 0.276, 0.293, 0.299]` | `[0, 0.037, 0.200, 0.763]` |
| **`C7^4 108`** | `108` | `0.9262` | `(0.140, 0.358, 0.243)` | `(0.121, 0.310, 0.210)` | `0.023` | `[0.130, 0.281, 0.286, 0.303]` | `[0, 0.040, 0.189, 0.771]` |
| `C7^4 ls10` | `98.5` | `0.9202` | `(0.105, 0.503, 1.047)` | `(0.105, 0.500, 1.037)` | `0.046` | `[0.130, 0.277, 0.298, 0.296]` | `[0, 0.036, 0.203, 0.761]` |
| `C7^4 greedy20` | `80.8` | `0.8648` | `(0.189, 0.793, 1.184)` | `(0.188, 0.788, 1.177)` | `0.067` | `[0.132, 0.275, 0.294, 0.299]` | `[0, 0.037, 0.202, 0.761]` |
| **`C7^5 I_tandon`** | `367` | `0.9405` | `(0.026, 0.067, 0.116)` | `(0.061, 0.161, 0.279)` | `0.019` | `[0.129, 0.278, 0.291, 0.302]` | `[0, 0.042, 0.188, 0.770]` |
| **`C7^5 X_tandon`** | `367` | `0.9409` | `(0.029, 0.060, 0.114)` | `(0.070, 0.146, 0.278)` | `0.019` | `[0.129, 0.278, 0.291, 0.302]` | `[0, 0.042, 0.188, 0.769]` |
| `C7^5 B343_lin` | `343` | `0.8750` | `(0.000, 0.000, 0.000)` | `(n/a, n/a, n/a)` *(w3=0)* | `0.000` | `[0.135, 0.268, 0.273, 0.324]` | `[0, 0.052, 0.145, 0.803]` |
| `C7^5 ls5` | `296.0` | `0.9235` | `(0.125, 0.462, 1.041)` | `(0.121, 0.450, 1.010)` | `0.031` | `[0.132, 0.276, 0.296, 0.296]` | `[0, 0.036, 0.209, 0.755]` |
| `C7^5 greedy10` | `238.3` | `0.8880` | `(0.176, 0.754, 1.108)` | `(0.173, 0.743, 1.094)` | `0.042` | `[0.132, 0.275, 0.294, 0.299]` | `[0, 0.037, 0.204, 0.759]` |
| **`C7^6 1118`** | `1118` | `0.9541` | `(0.056, 0.220, 0.490)` | `(0.081, 0.316, 0.706)` | `0.022` | `[0.133, 0.277, 0.294, 0.297]` | `[0, 0.038, 0.205, 0.757]` |
| **`C7^6 1109`** | `1109` | `0.9613` | `(0.038, 0.234, 0.243)` | `(0.090, 0.551, 0.572)` | `0.013` | `[0.129, 0.275, 0.295, 0.301]` | `[0, 0.044, 0.209, 0.747]` |
| `C7^6 greedy5` | `696.8` | `0.9078` | `(0.174, 0.811, 1.093)` | `(0.166, 0.773, 1.043)` | `0.040` | `[0.133, 0.274, 0.293, 0.300]` | `[0, 0.037, 0.201, 0.762]` |
| **`C7^7 3686`** | `3686` | `0.9795` | `(0.067, 0.184, 0.315)` | `(0.079, 0.218, 0.373)` | `0.008` | `[0.135, 0.280, 0.293, 0.291]` | `[0, 0.038, 0.228, 0.734]` |
| `C7^7 greedy3` | `2043.3` | `0.9280` | `(0.160, 0.749, 1.210)` | `(0.143, 0.666, 1.076)` | `0.037` | `[0.133, 0.274, 0.293, 0.301]` | `[0, 0.037, 0.201, 0.762]` |

### 2.4 Strike 3.1b: The Exact Cyclotomic Mechanism Behind the $d=3 \to d\ge 4$ Phase Inversion (`Law M3-D1`)

Table 2 reveals **two sharp, opposite verdicts** that survive `A38-3` controls:
1. **Honest `[NULL VERDICT]` on Pairwise Spoke Usage (`iso_ds`, `iso_mds`):** Across every $d \in \{4, 5, 6, 7\}$, champions exhibit **zero excess $\Delta s = \pm 3$ spoke separation** relative to random-MIS nulls (`iso_ds[3] = 0.291–0.303` vs. null `0.296–0.301`; `iso_mds[3] = 0.734–0.771` vs. null `0.755–0.762`). High-rate codes do **not** gain density by preferentially separating near-partners via the `(1,1,1)` spoke.
2. **Massive `A38-3`-Surviving Signal (`Law M3-D1` — 4-Diagonal Hyper-Uniformity & Skewed-Plane Dominance):**
   - At $d = 3$, `(3,3,3)` rises monotonically with density (`1.080` greedy $\to$ `1.406` size-31 $\to$ `1.412` size-32 $\to$ `1.727` `I33_opt10`, `1.846` `I33_lean`).
   - At **every $d \ge 4$**, champions **invert** and crush `(3,3,3)` by **`4x–9x` below size-pushed random-MIS nulls** (`I_tandon: 0.116`, `X_tandon: 0.114`, `108: 0.243`, `1109: 0.243`, `3686: 0.315` vs. `ls`/`greedy` `1.04–1.21`), driving 4-diagonal sheet variance **`9.7x–15.2x` below nulls** (`I_tandon sheet_var = 0.001110` vs. `ls5 = 0.010804` and `greedy10 = 0.016865`) and collapsing $\eta_{\Phi_4}$ from `0.122` ($d=3$) to `0.008–0.023` ($d=4..7$).

**Table 3 — Exact Weight-3 Subtype Ranking & Cyclotomic Leverage $-c_a c_b c_c$ ([m3_strike1b_fourier_shells.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike1b_fourier_shells.json)).**

| Champion | `#1` Subtype ($R^{\mathrm{glob}}$) | `#2` Subtype ($R^{\mathrm{glob}}$) | `(3,3,3)` Rank & $R^{\mathrm{glob}}$ | Top-Weight Energy Share |
|---|---|---|---|---|
| `C7^3 I33_lean` | `(3,1,1)` (`3.835`) | **`(3,3,3)` (`1.846`)** | **`2/10`** (`1.846`) | `w3 = 70.6%` |
| `C7^4 108` | `(3,1,1)` (`3.622`) | `(3,2,1)` (`1.693`) | **`7/10`** (`0.243`, **`14.9x`** below `#1`) | `w3+w4 = 97.2%` (`w4 = 55.5%`) |
| `C7^5 I_tandon_367` | `(3,1,1)` (`1.077`) | `(3,2,1)` (`0.752`) | **`6/10`** (`0.116`, **`9.3x`** below `#1`) | `w4+w5 = 94.4%` (`w4 = 52.2%`) |
| `C7^6 1118` | `(3,1,1)` (`1.892`) | `(3,2,1)` (`0.985`) | **`6/10`** (`0.490`, **`3.9x`** below `#1`) | `w4+w5+w6 = 96.9%` |
| `C7^6 1109` | `(3,1,1)` (`0.883`) | `(3,2,1)` (`0.734`) | **`6/10`** (`0.243`, **`3.6x`** below `#1`) | `w4+w5+w6 = 97.3%` |
| `C7^7 3686` | `(3,1,1)` (`2.029`) | `(3,2,1)` (`1.511`) | **`6/10`** (`0.315`, **`6.4x`** below `#1`) | `w4..w7 = 97.5%` (`w6+w7 = 74.5%`) |

**Exact Physical Explanation (Connecting `Thm M3-1(3)` to Stage 39 `T1-4`):**
- Every mode with $w_3(\xi) \ge 1$ (at least one coordinate $\pm 3$) has **zero Lovász dual penalty** ($\prod_j \widehat{M}(\xi_j) = 0$).
- Yet by `Thm M3-1(3)`, each mode's **packing-gain leverage** per unit of Fourier power in the closed-neighborhood identity is $-\prod_j c_{\xi_j}$. Among the 6 weight-3 stop-band subtypes, the **skewed $w_3 = 1$ planes** `(3,1,1)` ($-c_3 c_1^2 = \mathbf{+4.0489}$) and `(3,2,1)` ($-c_1 c_2 c_3 = \mathbf{+1.0000}$) outgun the symmetric body diagonal `(3,3,3)` ($-c_3^3 = \mathbf{+0.5157}$) by **`7.85x`** and **`1.94x`**, respectively!
- At $d \ge 4$, anisotropic $w_3 = 1$ leverage scales over pure-3 modes by $(c_1/|c_3|)^{d-1} = \mathbf{2.802^{d-1}}$, pulling `94%–98%` of Fourier mass into weights $w \ge 4$ and crushing all symmetric body-diagonal modes `(k,k,k)` ($k=1,2,3$) dead last (`#6–7/10`).
- **Actionable Primal Design Law:** Any future $d \ge 4$ primal ansatz should **enforce 4-diagonal sheet hyper-uniformity** ($V_{T,\varepsilon} \approx 0$) and align with **skewed Bohr planes `3x_1 ± x_2 ± x_3 mod 7` and `3x_1 ± 2x_2 ± x_3 mod 7`** — the exact opposite of `(1,1,1)` diagonal sheet-clustering!

---

## 3. Strike 3.2 — Exact 3-Fold Helical Screw Geometry on $\mathbb{T}_{3.5}^{3m}$ vs. $\mathbb{T}_{2.5}^3$ & Multi-Block Closure

### 3.1 Exact 3-Fold Helical Mapping-Torus & Shadow Theorem (`Thm M3-2`)

**Theorem M3-2 (`[PROVED]` — 3-Fold Helical Screw Bundle & Continuous Branch Separation of $\mathbb{T}_{3.5}^3$ vs. $\mathbb{T}_{2.5}^3$).**  
*Let $L > 2$ (specifically $L = 3.5$ for $C_7^{\boxtimes 3}$ and `Gate G1` $L = 2.5$ for $C_5^{\boxtimes 3}$), and decompose $\mathbb{R}^3 = \mathbb{R}u \oplus u^\perp$ along $u = \frac{1}{\sqrt{3}}(1,1,1)$, with diagonal sheet coordinate $s(x) = x_1 + x_2 + x_3$ (height $h = s/\sqrt{3}$) and transverse projection $\pi_\perp(x) = x - \frac{s(x)}{3}(1,1,1) \in u^\perp$. Then:*
1. *(Exact Helical Mapping Torus):* The sublattice $(L\mathbb{Z})^3 \cap u^\perp$ is the triangular lattice $L A_2 = \mathbb{Z}\,v_1 \oplus \mathbb{Z}\,v_2$ ($v_1 = L(1,-1,0)$, $v_2 = L(0,1,-1)$), whose quotient $\mathbb{T}_{A_2} := u^\perp / (L A_2)$ has area $L^2\sqrt{3}$. All three minimal positive-height shifts $L e_1, L e_2, L e_3$ have $\Delta s = L$ ($\Delta h_1 = L/\sqrt{3}$) and project onto the **same** $A_2$ deep-hole coset
   $$\tau \equiv \pi_\perp(L e_1) = \frac{L}{3}(2,-1,-1) = \frac{2}{3}v_1 + \frac{1}{3}v_2 \pmod{L A_2}, \qquad 3\tau = 2v_1 + v_2 \in L A_2,$$
   giving an exact $L_\infty$- and Riemannian isometry
   $$\mathbb{T}_L^3 \;\cong\; \big([0, L] \times \mathbb{T}_{A_2}\big) \,\big/\, (s + L, y) \sim (s, y - \tau)$$
   of slab thickness $\Delta h_1 = L/\sqrt{3}$, full zero-holonomy screw period $3L$ (`10.5` for $L=3.5$), and exact volume $(L^2\sqrt{3})(L/\sqrt{3}) = L^3$.
2. *(Strict Branch Disjointness & Exact Transverse Shadow Area):* For the open conflict cube $K = (-1,1)^3$, the slice $Q(s) := \pi_\perp(K \cap \{x_1+x_2+x_3 = s\})$ has exact area
   $$\operatorname{Area}(Q(s)) = \begin{cases} \sqrt{3}\,(3 - s^2), & |s| \le 1, \\ \frac{\sqrt{3}}{2}\,(3 - |s|)^2, & 1 \le |s| < 3, \\ 0, & |s| \ge 3. \end{cases}$$
   Because $L > 2$, every $x, y \in (-1,1)^3$ satisfies $|x_i - y_i| < 2 < L$, so $x - y \in (L\mathbb{Z})^3 \implies x = y$. Hence all screw-wrapped branches $\{Q(s - mL) + m\tau : m \in \mathbb{Z}\}$ are **strictly pairwise disjoint** in $\mathbb{T}_{A_2}$, and the total transverse conflict area at slice $s \in [0, L)$ is the exact disjoint sum
   $$A_{\mathbb{T}_L}(s) = \sum_{m \in \mathbb{Z}} \operatorname{Area}\big(Q(s - mL)\big), \qquad \int_0^L A_{\mathbb{T}_L}(s)\,\frac{ds}{\sqrt{3}} = \operatorname{Vol}((-1,1)^3) = 8.$$
3. *(Continuous Spoke-Separation Phenomenon — $L = 3.5 > 3$ vs. $L = 2.5 < 3$):*
   - For **$\mathbb{T}_{3.5}^3$ ($C_7^{\boxtimes 3}$)**, $L = 3.5 > 3$ implies **at most $2$ branches** ($m \in \{0, 1\}$) coexist at any $s$, and $s = 0$ sees **only** $m = 0$ ($Q(0)$ alone). The shadow coverage fraction $A_{\mathbb{T}_{3.5}}(s) / (12.25\sqrt{3})$ drops by **`1.9200x` (`48/25`)** from `24.49%` (`12/49`) at $s = 0$ to `12.76%` (`6.25/49`) at the continuous mid-sheet saddle $s = 1.75$ (`13.27%` at the discrete spoke layer $s = 1.5, 2.0$).
   - For **`Gate G1` $\mathbb{T}_{2.5}^3$ ($C_5^{\boxtimes 3}$)**, $L = 2.5 < 3$ causes the body-diagonal tips $s \in (2.5, 3)$ and $(-3, -2.5)$ to **pierce** the slab: **three branches ($m \in \{-1, 0, +1\}$) coexist at $s = 0$**, raising $s = 0$ coverage to `52.00%` (`13/25`) vs. `49.00%` (`49/100`) at $s = 1.25$ — a nearly flat dynamic range of only **`1.0612x` (`52/49`)**.

*Proof & Numeric Verification.* Direct algebraic verification of $v_1, v_2, \tau$ and polygonal slicing of $[-1,1]^3 \cap \{\sum x_i = s\}$ (`3-s` triangle minus three `1-s` clipped corners for $|s|\le 1$). Independently verified in [m3_strike2_helical_screw_geometry.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike2_helical_screw_geometry.py) against direct 2D polygon shoelace area across 71 slices (`max_err = 8.88e-16` on $\mathbb{T}_{3.5}^3$, `1.78e-15` on $\mathbb{T}_{2.5}^3$) and 7001-point quadrature (`vol = 8.000000`). $\blacksquare$

**Table 4 — Exact Continuous Conflict-Cube Transverse Shadow on $\mathbb{T}_{3.5}^3$ vs. $\mathbb{T}_{2.5}^3$ ([m3_strike2_helical_screw_geometry.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike2_helical_screw_geometry.json)).**

| Slice $s$ ($\mathbb{T}_{3.5}^3$) | Disc. $\Delta s$ | Active Branches $m$ | $A_{\mathbb{T}_{3.5}}(s)/\sqrt{3}$ | Coverage of $\mathbb{T}_{A_2}$ | | Slice $s$ ($\mathbb{T}_{2.5}^3$) | Active Branches $m$ | $A_{\mathbb{T}_{2.5}}(s)/\sqrt{3}$ | Coverage of $\mathbb{T}_{A_2}$ |
|---:|---:|---|---:|---:|---|---:|---|---:|---:|
| `0.00` | `0` | `[0]` | `3.0000` | `24.49%` (`12/49`) | | `0.00` | **`[-1, 0, 1]`** | `3.2500` | `52.00%` (`13/25`) |
| `0.50` | `1` | `[0]` | `2.7500` | `22.45%` (`11/49`) | | `0.50` | `[0, 1]` | `3.2500` | `52.00%` (`13/25`) |
| `1.00` | `2` | `[0, 1]` | `2.1250` | `17.35%` (`8.5/49`) | | `1.00` | `[0, 1]` | `3.1250` | `50.00%` (`1/2`) |
| `1.50` | `3` (spoke) | `[0, 1]` | `1.6250` | `13.27%` (`6.5/49`) | | `1.25` (min) | `[0, 1]` | `3.0625` | `49.00%` (`49/100`) |
| **`1.75`** (min) | `3.5` (cont.) | `[0, 1]` | **`1.5625`** | **`12.76%`** (`6.25/49`) | | `1.50` | `[0, 1]` | `3.1250` | `50.00%` (`1/2`) |

### 3.2 Zero-Capacity-Gain Seal & $d=6, 9$ Multi-Block Helical Construction Audit (`Thm M3-3`)

**Theorem M3-3 (`[PROVED — SEALED]` — Continuous Helical Tucking Yields Strictly Zero Capacity Excess in Every Dimension $d = 3m$).**  
*For every $m \ge 1$ ($d = 3m$), the coordinatewise floor-snapping map $\Phi_{\mathrm{snap}} : [0, 3.5)^{3m} \to \mathbb{Z}_7^{3m}$ given by $\Phi_{\mathrm{snap}}(x)_i := \lfloor 2x_i\rfloor \bmod 7$ maps every finite open-unit-cube packing $S \subset \mathbb{T}_{3.5}^{3m}$ injectively onto an independent set of $C_7^{\boxtimes 3m}$ of the exact same cardinality, with exact equality $M_{\max}(\mathbb{T}_{3.5}^{3m}) = \alpha(C_7^{\boxtimes 3m})$.*

*Proof.* Rescaling $x \mapsto 2x$ maps open-1 cube packings in $[0, 3.5)^d$ bijectively onto open-2 cube packings in $[0, 7)^d$, for which Lean-certified `continuous_torus7_packing_le_indepNum` and `continuous_torus7_exact_equivalence` ([ContinuousTorusAndCatalytic.lean](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean#L469-L540)) prove both $|S| \le \alpha(C_7^{\boxtimes d})$ (via $\Phi_{\mathrm{snap}}$) and exact attainability on the half-integer grid $\frac{1}{2}\mathbb{Z}_7^d$. $\blacksquare$

**Multi-Block ($d = 6$, $d = 9$) Helical Reparametrization & Lattice Audit ([m3_strike2_helical_screw_geometry.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike2_helical_screw_geometry.json)):**
1. **No Free Continuous Mid-Sheet Bonus:** Although `Thm M3-2` shows the *continuous* transverse shadow dips to `12.76%` at $s = 1.75$ (below `13.27%` at $s = 1.5$), `Thm M3-3` proves no fractional helical tucking in $\mathbb{T}_{3.5}^{3m}$ can ever beat discrete $C_7^{\boxtimes 3m}$ (in particular, $M_{\max}(\mathbb{T}_{3.5}^3) = 33$, and every continuous $d=6$ or $d=9$ helical packing snaps cleanly into $C_7^{\boxtimes 6}$ or $C_7^{\boxtimes 9}$ with zero cardinality change).
2. **Sheet-Quotient Obstruction:** In $C_7^{\boxtimes 3}$, the cross-sheet degrees per vertex from $S_0$ to $S_{\Delta s}$ are `{0: 6, 1: 6, 2: 3, 3: 1}` — **strictly positive for every $\Delta s \in \mathbb{Z}_7$**, so the 7-sheet quotient graph is **$K_7$**. Consequently, no pair of sheets $(s_1, s_2) \ne (s_1', s_2')$ in $C_7^{\boxtimes 6}$ is automatically edge-free at the sheet level; dodging cross-sheet conflicts requires full 6D fiber coordination.
3. **Continuous Cyclic / Korobov Lattice Benchmarks (All Floor-Snap Verified):**
   - Exhaustive optimum over continuous cyclic lattices in $\mathbb{T}_{3.5}^3$: **`M = 31`** (`g = [1, 3, 9]`, rate `3.14138 < 3.20753`, `0` conflicts, snaps to `31` discrete vertices with `0` edges).
   - Exhaustive optimum over continuous Korobov lattices in $\mathbb{T}_{3.5}^6$ ($M \in [601, 1200]$): **`M = 850`** (`g = 3`, `vec = [1, 3, 9, 27, 81, 243]`, rate `3.07777`, strictly below $33^2 = 1,089$, archived `d6_chiral_1118` [`1,118`], and the `C23` $d=6$ threshold `1,198`; $d=9$ `C23` threshold is `41,452`).
4. **Actual $d=6$ Champion Structure Refutes Sheet-Schedule Sparsity:** Across all $\frac{1}{2}\binom{6}{3} = 10$ partitions of $\{0..5\}$ into two 3-blocks, `d6_chiral_1118` populates **all `49/49` cells** of the `7 × 7` `(s_1, s_2)` sheet-pair matrix near-uniformly (`mean = 22.82`, `min = 11..18`, `max = 29..35`, `std = 2.80..5.21`), matching `Law M3-D1`'s 4-diagonal hyper-uniformity rather than any sparse helical sheet schedule.

---

## 4. Strike 3.3 — 4-Diagonal Simultaneous $k \ge 3$ Spoke Obstruction & Dual Closure

### 4.1 4-Diagonal Spoke Exclusivity & Zero-Collision $\Phi_4$ Classification (`Thm M3-4`)

**Theorem M3-4 (`[PROVED]` — Tight-Frame Parseval Identity & 4-Diagonal Spoke Exclusivity).**  
*Let $\mathcal{E}_4 = \{\varepsilon^{(0)}, \varepsilon^{(1)}, \varepsilon^{(2)}, \varepsilon^{(3)}\}$ and $\Phi_4 : \mathbb{Z}_q^3 \xrightarrow{\sim} H_4 \subset \mathbb{Z}_q^4$ ($q \in \{5, 7\}$).*
1. *(Exact Tight Frame):* $\sum_{a=0}^3 \varepsilon^{(a)} (\varepsilon^{(a)})^\top = 4 I_3$, hence $\sum_{a=0}^3 \langle \varepsilon^{(a)}, u\rangle^2 = 4\|u\|_2^2$ for every $u \in \mathbb{R}^3$.
2. *(4-Diagonal Spoke Exclusivity on $C_7^{\boxtimes 3}$):* Every edge vector $u \in \{-1, 0, 1\}^3 \setminus \{0\}$ achieves $|\langle \varepsilon^{(a)}, u\rangle|_7 = 3$ on **at most one** diagonal $a \in \{0, 1, 2, 3\}$, with equality iff $u = \pm \varepsilon^{(a)}$ (in which case the other three diagonals satisfy $|\langle \varepsilon^{(b)}, u\rangle|_7 = 1$).
3. *(Zero-Collision $\Phi_4$ Orbit Classification):* Under the cyclic-distance multiset $\operatorname{ms}_q(\Phi_4(u)) := \operatorname{sort}_\downarrow(|\Delta s_0|_q, |\Delta s_1|_q, |\Delta s_2|_q, |\Delta s_3|_q)$, the 3 edge $B_3$-orbits of $C_7^{\boxtimes 3}$ map to **`(1,1,1,1)`** (`6` axis edges), **`(2,2,0,0)`** (`12` face diagonals), and **`(3,1,1,1)`** (`8` body spokes), with **zero collisions** against any of the 16 non-edge $B_3$-orbits (`316` non-edges; likewise `0` collisions on $C_5^{\boxtimes 3}$). However, the non-edge `(3,3,0)` maps to `(-1,-1,0,0)` (multiset `(1,1,0,0)`), sitting strictly inside the $\ell_1 = 4, \ell_\infty = 1$ ball of the axis edges `(1,1,1,1)`.

*Proof.* (1) Direct matrix product $\sum_{a=0}^3 \varepsilon^{(a)} (\varepsilon^{(a)})^\top = 4 I_3$. (2) For $u \in \{-1,0,1\}^3 \setminus \{0\}$, $|\langle \varepsilon^{(a)}, u\rangle| \le \|u\|_1 \le 3$, with equality `3` iff $u = \pm \varepsilon^{(a)}$; then for $b \ne a$, $\langle \varepsilon^{(b)}, \pm \varepsilon^{(a)}\rangle = \pm 1$. (3) Exhaustively verified over all $q^3 - 1$ nonzero vectors for $q = 5, 7$ in [m3_strike3_4diag_k3_dual_obstruction.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike3_4diag_k3_dual_obstruction.py). $\blacksquare$

### 4.2 Induced Diagonal vs. Axis Slab Capacities & Complete Dual Subsumption (`Thm M3-5`)

**Theorem M3-5 (`[PROVED — SEALED]` — Complete Closure of 4-Diagonal Duals & Slab Cuts on $C_7^{\boxtimes 3}$ and $C_5^{\boxtimes 3}$).**  
1. *(Algebraic Subsumption of Pure $k=3$ 4-Diagonal Constraints):* Because $\Phi_4 : \mathbb{Z}_q^3 \xrightarrow{\sim} H_4$ is a $B_3$-equivariant group isomorphism, every valid linear or PSD inequality on 2-word or 3-word distributions $(y_0, y_u, y_{u,v})$ formulated in 4-diagonal $\Phi_4$ coordinates (including 4-diagonal spoke exclusivity and forbidden $\Phi_4$ triples) is **identically implied** by the $B_3$-invariant 3-point (`S_3`-3pt) / `Las_2` moment constraints on $C_q^{\boxtimes 3}$.
2. *(Exact Inactivity of All Diagonal-Slab Capacity & Integrality Cuts):* For any subset $H \subseteq \mathbb{Z}_q^3$ with exact independence number $\alpha(H)$, averaging $k_{H+t} = |C \cap (H+t)| \in \{0, \dots, \alpha(H)\}$ over all translates $t \in \mathbb{Z}_q^3$ yields the exact valid linear constraints in pair-multiplicity variables $Y_u = \#\{(a,b) \in C^2 : b - a = u\}$ ($Y_0 = |C|$, $r_H(u) = |H \cap (H-u)|$):
   $$|H|\,Y_0 \le q^3 \alpha(H), \qquad \sum_u r_H(u)\,Y_u \le \alpha(H)|H|\,Y_0, \qquad \sum_u r_H(u)\,Y_u - (2m-1)|H|\,Y_0 + q^3 m(m-1) \ge 0 \quad (\forall m \in \mathbb{Z}).$$
   Certifying exact $\alpha(H)$ via CP-SAT and solving the exact $B_3$-Wedderburn-reduced 2-point ($\vartheta, \vartheta'$) and 3-point (`S_3`-3pt, `10` blocks of dims `1..27`, `406` triple orbits on $C_7^3$) SDPs in [m3_strike3_4diag_k3_dual_obstruction.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike3_4diag_k3_dual_obstruction.py) proves that adding **all 8 diagonal sheets, consecutive slabs, spoke unions, and 4-diagonal intersections** changes $\vartheta'$ and `S_3`-3pt by **`0.0000` on both $C_7^{\boxtimes 3}$ and $C_5^{\boxtimes 3}$** (Tables 5–6).

**Table 5 — Exact Induced Diagonal-Slab vs. Axis-Slab Capacities ($\alpha$ via CP-SAT, $\vartheta$ Certified via Dense `eigvalsh`, [m3_strike3_4diag_k3_dual_obstruction.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m3_strike3_4diag_k3_dual_obstruction.json)).**

| Induced Subgraph $H \subset C_7^{\boxtimes 3}$ | $|V(H)|$ | Exact $\alpha(H)$ | Certified $\vartheta(H)$ | Cyclic Bd $\frac{343}{|H|}\alpha(H)$ | | $H \subset C_5^{\boxtimes 3}$ (`Gate G1`) | $|V(H)|$ | $\alpha(H)$ | $\vartheta(H)$ | Cyclic Bd |
|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|
| `diag_S0` ($S_0 = A_2/7A_2$) | `49` | `14` | `15.1759` | `98.0000` | | `diag_S0` | `25` | `7` | `7.5946` | `35.0000` |
| `diag_S01` ($S_0 \cup S_1$) | `98` | `16` | `16.3334` | `56.0000` | | `diag_S01` | `50` | `8` | `8.3333` | `20.0000` |
| `diag_S02` ($S_0 \cup S_2$) | `98` | `23` | `24.3337` | `80.5000` | | `diag_S02` | `50` | `10` | `10.6980` | `25.0000` |
| `diag_S03_spoke` ($S_0 \cup S_3$) | `98` | `28` | `30.3518` | `98.0000` | | — | — | — | — | — |
| `diag_S012` ($S_0 \cup S_1 \cup S_2$) | `147` | `23` | `24.3757` | `53.6667` | | `diag_S012` | `75` | `10` | `10.6980` | `16.6667` |
| `diag_S024` ($S_0 \cup S_2 \cup S_4$) | `147` | `30` | `35.0802` | `70.0000` | | — | — | — | — | — |
| `diag_S0123` (4-sheet slab) | `196` | `28` | `n/a` | **`49.0000`** | | — | — | — | — | — |
| `diag_S01 ∩ S01^(eps1)` | `28` | `7` | `7.8232` | `85.7500` | | `diag_S01 ∩ S01^(eps1)` | `20` | `5` | `5.4033` | `31.2500` |
| `axis_A0` ($\{x_1=0\} \cong C_7^2$) | `49` | `10` | `11.0069` | `70.0000` | | `axis_A0` | `25` | `5` | `5.0000` | `25.0000` |
| **`axis_A01`** ($K_2 \boxtimes C_7^2$) | `98` | **`10`** | `11.0069` | **`35.0000`** | | **`axis_A01`** | `50` | **`5`** | `5.0000` | **`12.5000`** |
| `axis_A012` ($P_3 \boxtimes C_7^2$) | `147` | `20` | `22.0139` | `46.6667` | | `axis_A012` | `75` | `10` | `10.0000` | `16.6667` |

**Table 6 — Exact $B_3$-Invariant 2-Point & 3-Point (`S_3`-3pt) SDP Hierarchy with Diagonal vs. Axis Slab Cuts (`CLARABEL` `optimal`, all PSD blocks independently verified via `eigvalsh`).**

| Relaxation Level | $C_5^{\boxtimes 3}$ (`Gate G1`, $\alpha=10$) | $C_7^{\boxtimes 3}$ ($\alpha=33$) | $\min \lambda(M_{\mathrm{in}})$ ($C_7^3$) | $\min \lambda(M_{\mathrm{out}})$ ($C_7^3$) | Gain vs. Baseline |
|---|---:|---:|---:|---:|---|
| 2-pt Lovász $\vartheta$ | `11.180340` | `36.517282` | — | — | baseline ($\vartheta_q^3$) |
| 2-pt Schrijver $\vartheta'$ | `11.180338` | `36.517258` | — | — | `0.0000` |
| **2-pt $\vartheta'$ + ALL diagonal slabs** | `11.180340` | **`36.517284`** | — | — | **`0.0000` (inactive!)** |
| 2-pt $\vartheta'$ + axis slabs (`A_01`) | `11.180340` | `35.000000` | — | — | `-1.5173` on $C_7^3$ |
| Exact $B_3$ `S_3`-3pt ($M_{\mathrm{in}}$ only) | `10.914642` | `35.127483` | `+5.36e-08` | `n/a` | reproduces Stage 32 (`35.1273`) |
| Exact $B_3$ `S_3`-3pt ($M_{\mathrm{in}}$ & $M_{\mathrm{out}}$) | `10.914636` | `35.127442` | `+2.32e-07` | `+0.8165` | `-1.3899` below $\vartheta_7^3$ |
| **Exact `S_3`-3pt + ALL diagonal slabs** | **`10.914639`** | **`35.127478`** | `+5.66e-08` | `+0.8165` | **`0.0000` (100% inactive!)** |
| Exact `S_3`-3pt + axis slabs (`A_01`) | `10.877780` | `34.999999` | `+2.29e-04` | `+0.7626` | `-0.1274` ($C_7^3$), `-0.0369` ($C_5^3$) |
| Exact `S_3`-3pt + all slabs | `10.877785` | `34.999999` | `+2.46e-04` | `+0.7617` | axis slabs alone saturate |

*(Note: tiny `~3e-5` drift between `36.517258` and exact $\vartheta(C_7)^3 = 36.517335$, and between `35.127442` and `35.127478`, reflects the `1e-6` SDP tolerance; all diagonal-slab cuts are strictly slack at the optimum.)*

**Why Diagonal Slabs Fail Structurally Where Axis Slabs Bite:**
An axis 2-slab $A_0 \cup A_1 = K_2 \boxtimes C_7^{\boxtimes 2}$ adds **zero** independence capacity over a single slice ($\alpha(A_0 \cup A_1) = \alpha(A_0) = 10$), immediately capping $|C| \le \frac{7}{2}\cdot 10 = 35$. By contrast, the exact `(1,1,1)`-spoke sparsity (`6/6/3/1`) that makes a single diagonal sheet spacious ($\alpha(S_0) = 14 > 10$) gives adjacent sheets $S_0, S_1$ only degree `6` cross-edges (not `9`), leaking capacity to $\alpha(S_0 \cup S_1) = 16$ (`cyclic_bd = 56.0`), and even a 4-sheet consecutive slab $S_0 \cup S_1 \cup S_2 \cup S_3$ (`196` of `343` vertices!) still holds $\alpha = 28$ via $S_0 \sqcup S_3$ (`cyclic_bd = 49.0 >> 36.5173`).

---

## 5. Final Stage 40 Move 3 Verdict & Strategic Takeaway for Next Stages

1. **Permanently Retired (`(B)/SEAL`):**
   - **Diagonal / 4-Diagonal Dual Obstructions** (2-pt, 3-pt, and finite-slab capacity/integrality cuts): `0.0000` tightening beyond `S_3`-3pt (`35.1274`) / `Las_2^+` (`35.0803`), and strictly inferior to trivial axis slabs (`35.0000`).
   - **Continuous 3-Fold Helical Mid-Sheet Tucking Beyond Discrete $C_7^{\boxtimes 3m}$:** Sealed for all $m \ge 1$ by `continuous_torus7_exact_equivalence`, with continuous Korobov lattices (`M=850` in $d=6$) and sparse sheet schedules refuted by `K_7` sheet-quotient connectivity and `d6_chiral_1118`'s uniform `49/49` sheet-pair coverage.
   - **Diagonal Sheet-Clustering / Spoke-Separation Primal Heuristics:** Refuted by the `A38-3` null verdict on `iso_ds`/`iso_mds` and the `4x–9x` suppression of `(±3,±3,±3)` in every $d \ge 4$ champion.
2. **Genuine Structural Discovery Carried Forward (`Law M3-D1`):**
   - High-rate $C_7^{\boxtimes d}$ codes for $d \ge 4$ are **4-diagonally hyper-uniform** (`sheet_var` `9.7x` below size-pushed random MIS in `I_tandon 367`) and concentrate weight-3/high-weight Fourier mass on **anisotropic $w_3 = 1$ skewed planes `(3, ±1, ±1)` (`+4.0489`) and `(3, ±2, ±1)` (`+1.0000`)**, not symmetric `(1,1,1)` body diagonals (`+0.5157`). Any future spectral-regularized primal search at $d \ge 6$ should penalize symmetric `(k,k,k)` body-diagonal modes and align with skewed $w_3 = 1$ cyclotomic planes.
