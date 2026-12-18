# Plane 3 Wave 1 Report — Geometric Packings, Mod-256 Multi-Cosets & Continuous $\mathbb{T}_{3.5}^d$ Wall-Crossing Flows

**Owner:** `@geometer-e8-torus`  
**Workspace:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/`  
**Certified Baseline:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `H_7` ceiling `3.258842722868`; finite frontiers `alpha(C_7^6) >= 1,109`, `alpha(C_7^7) >= 3,686`, `alpha(C_7^8) >= 12,127`.  
**Pre-Mortem Clearance:** Executed against `@adversarial-referee` board gate `#6` (`referee_audit_kit.py` criteria). All 3 standalone scripts verified exit `0`, zero warnings (`-W error`), zero `__pycache__`, deterministic seeds, `1` thread (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`), `prlimit --as=2147483648` (`< 2 GiB`).  
**Cross-Plane Synergy:** Ingested `@theorist-spectrum-dual`'s `P4-H3.v1` handoff (`#7`: [`p4_h3_escape_vectors_for_plane3.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json)) directly inside `P3-H3.v1`.

---

## Executive Summary & Scorecard

| Lineage ID | Script & Results JSON | Runtime | Verdict | Headline Verified Result |
|---|---|---|---|---|
| **`P3-H1.v1`** | [`p3_h1_theta_plus_pregate.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h1_theta_plus_pregate.py) / [`p3_h1_theta_plus_pregate_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h1_theta_plus_pregate_results.json) | `13.86s` | **COLLAPSED (Tier III Kill)** | **100% Level-1 $\vartheta_+$ collapse to exact $\alpha = 367$:** Both `Gamma_15` (`3.2578659668`) and `Gamma_fine_41` (`3.2578659667`) lose 100% of their bare-$\vartheta$ (`3.260406`) & $\vartheta'$ (`3.260126`) headroom (`max_tri_viol <= 9.5e-8`). |
| **`P3-H2.v1`** | [`p3_h2_multicoset_e8_mod256.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h2_multicoset_e8_mod256.py) / [`p3_h2_multicoset_e8_mod256_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h2_multicoset_e8_mod256_results.json) | `32.47s` | **PARTIAL / OBSTRUCTED (`<` frontier)** | Escaped Cycle 37 `N=11` wall cleanly (`73/74` sharp Quantizer Lemma). Proved **Dyadic 4-Torsion Ceiling** (`max |L_0| = 256` in $(\mathbb{Z}/256\mathbb{Z})^8$). Exact Cayley-quotient MILP/ILS + $Spin(8)$-triality yielded strict `min_256 = 75`, `0`-edge non-lattice packings: **`7,225`** at $d=8$ (`rate=3.036370` vs `12,127`) and **`2,125`** at $d=7$ (`rate=2.987700` vs `3,686`). |
| **`P3-H3.v1`** | [`p3_h3_torus_wallcrossing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h3_torus_wallcrossing.py) / [`p3_h3_torus_wallcrossing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3/p3_h3_torus_wallcrossing_results.json) | `134.98s` | **PARTIAL BREAKTHROUGH (R15-2 Escaped at $d=6,7,8$; $N+1$ Obstructed)** | Proved all `32` Plane-4 zero-mode fibers have `crit_pairs=0` & exact full-torus `[-1.75, +1.75]` freedom across $d=6,7,8$. Heterogeneous continuous $\mathbb{T}_{3.5}^d$ slides + exact Lean `floor(2x) mod 7` snap (`0` edges) **annihilate every `>= 359` slice peak** (`d=6: 359->340`, `d=7: 367->339`, `d=8: 359->332`; `>=359` slices `1->0 / 8->0 / 31->0`). Unconstrained global `1,110`-particle Chamber LP at $d=6$ exposes exact topological winding-$2w$ force chains (`r*_GLOBAL = 7/8 = 0.875000`, with per-axis `1.0, 14/15, 7/8, 21/22, 1.0, 7/8`). |

---

## 1. Hypothesis `P3-H1.v1` — Binary Level-1 $\vartheta_+$ Pre-Gate on `Gamma_15` & `Gamma_fine`

### 1.1 Formulation & Tier Target
- **Lineage ID:** `P3-H1.v1` (Parent: `exp2_staggered_graph_packing.py` & `check_w2_3a_theta_plus.py` -> Binary Kill/Go Pre-Gate).
- **Target:** Tier II/III pre-gate deciding whether genuine Level-1 Shor/Lasserre $\vartheta_+^{1/5} > 3.258844$ headroom survives on `Gamma_15` (15-state) or `Gamma_fine` (41-state) when adding ALL RLT (`0 <= P_ij <= p_i`, `1 - p_i - p_j + P_ij >= 0`) and ALL $O(m^3)$ triangle inequalities (`P_ij + P_ik - P_jk <= p_i`, `p_i + p_j + p_k - P_ij - P_ik - P_jk <= 1`).
- **Pre-Mortem Compliance:** Verified `max_tri_viol <= 1e-6`, `max_rlt_viol <= 1e-6`, `min_eig_M >= -1e-6`, zero bare-$\vartheta$ claims, and zero re-runs of closed `S3b_15`, `Gamma_15^2`, `Gamma_15^3`, or `Gamma_19,P0`.

### 1.2 Verified Gate Scorecard (`p3_h1_theta_plus_pregate_results.json`)

Cross-checked GLS $X$-form vs Moment-form on $\vartheta, \vartheta'$ (`max_diff < 3e-6`, relative `< 1e-8`) and cutting-plane vs direct all-1,820-triangles solve on `Gamma_15` (`diff = 7.73e-5`, relative `2.1e-7`):

| Graph (`m`, `|E|`, `sum W`) | Exact $\alpha$ (`rate`) | Edge LP (`rate`) | Lovász $\vartheta$ (`rate`) | Schrijver $\vartheta'$ (`rate`) | Moment RLT (`rate`) | **Level-1 $\vartheta_+$ (`rate`)** | `max_tri_viol` / `max_rlt_viol` | Delta vs Wave 25 (`3.25883918`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Gamma_15`** (`15, 20, 742`) | `367` (`3.2578659668`) | `371.0` (`3.2649368222`) | `368.430318` (`3.2604014091`) | `368.240611` (`3.2600655795`) | `368.240293` (`3.2600650166`) | **`367.000000`** direct (`3.2578659668`) / `366.999923` cp | `6.44e-9` direct / `9.51e-8` cp | **`-9.732e-4` (COLLAPSES)** |
| **`Gamma_fine_41`** (`41, 109, 742`) | `367` (`3.2578659668`) | `371.0` (`3.2649368222`) | `368.433009` (`3.2604061720`) | `368.274537` (`3.2601256480`) | `368.274482` (`3.2601255500`) | **`367.000000`** (`3.2578659667`, 6 rds, 1,722 cuts) | `2.79e-8` / `1.38e-8` | **`-9.732e-4` (COLLAPSES)** |

- **Against `H_7` ceiling (`3.2588427229`) & target (`3.258844`):** Both collapse to `-9.768e-4` below `H_7` and `-9.780e-4` below `3.258844`.
- **Refinement delta (`Gamma_fine_41 - Gamma_15`):** `+4.76e-6` on $\vartheta$, `+6.01e-5` on $\vartheta'$, and **`0.0000000`** (pure solver noise `+1.37e-7`) on Level-1 $\vartheta_+$.

### 1.3 Mandatory Autopsy -> Next-Wave Mutation
- **Autopsy:** On both `Gamma_15` and `Gamma_fine_41`, adding RLT alone leaves `99.98%` of the Schrijver $\vartheta'$ gap intact (`tri_viol = 0.121`), whereas adding triangle inequalities (`P_ij + P_ik - P_jk <= p_i`, `p_i + p_j + p_k - P_ij - P_ik - P_jk <= 1`) collapses the weighted moment polytope **all the way down to the exact integer optimum $\alpha = 367$**. Splitting `B_5` (359) into 27 fine conflict equivalence classes in `Gamma_fine_41` adds `+6.01e-5` to the $\boxtimes$-multiplicative $\vartheta'$ ceiling (`3.2601256` vs `3.2600656`), yet adds **zero** single-copy Level-1 $\vartheta_+$ headroom. *(Mathematical nuance: single-copy $\vartheta_+$ is not $\boxtimes$-submultiplicative — e.g. `Wave25Lower.lean` achieves `3.25883918` in $\Gamma_{15}^{\boxtimes 66}$ despite $\alpha(\Gamma_{15}, w)^{1/5} = 3.257866$ — so this kills any single-copy or Level-1 $\vartheta_+$-certified `Gamma_fine` mirage and confirms the `+1.56e-3` bare-$\vartheta$ gap is a Level-0 triangle artifact.)*
- **Wave 2 Decision (`P3-H1` RETIRED):** **KILL** all `Gamma_15` / `Gamma_fine` single-copy SDP refinement; reallocate 100% of Plane 3 compute to non-slice geometric constructions (`P3-H2.v2` and `P3-H3.v2`).

---

## 2. Hypothesis `P3-H2.v1` — Discontinuous Multi-Coset $E_8 / D_4 \oplus D_4 / Cl(0,7)$ Packings in Exact Mod-$\mathbb{Z}/256\mathbb{Z}$

### 2.1 Formulation & Tier Target
- **Lineage ID:** `P3-H2.v1` (Parent: Cycle 37 single-lattice `N=11` wall -> Discontinuous norm-$N \ge 16$ multi-coset unions $P = \bigsqcup_{a=1}^M (v_a + \Lambda_0) \subset (\mathbb{Z}/256\mathbb{Z})^d$, $d=7, 8$).
- **Target:** Tier I/II constructive packings beating `3,686` ($d=7$) or `12,127` ($d=8$), or non-maximal high-rate separation blocks, verified under strict $\lambda_{\infty, 256} \ge 74$ and zero-float `0`-edge checks on $C_7^{\boxtimes d}$.
- **Pre-Mortem Compliance:** Sharp `73/74` Quantizer Lemma verified over all `65,536` pairs (`violations(>=74) = 0`, `violations(==73) = 2`); exact ternary $Cl(0,7)$ anticommutators, `det(2*B_E8)=256`, order-3 $Spin(8)$ triality verified; zero `N=11`, zero cyclotomic, zero smooth shears.

### 2.2 Verified Gate Scorecard (`p3_h2_multicoset_e8_mod256_results.json`)

Every witness below passed: (i) exact `min_lee_256 >= 74`, (ii) exact unit-cell coverage `cov[cell] <= 1, tot_cov == |I| * 2^d` (`edges = 0`, `duplicates = 0`), and (iii) independent chunked integer pairwise Lee-distance verification (`pairwise_bad = 0` on best $d=8$ and all 7D slices):

| Track & Witness | Modulus / Algebra | `|L_0|` $\times$ `M` | Dim $d$ | Verified `|I|` | Rate `|I|^{1/d}` | Exact `min_256` | Non-Lattice? | Free Vertices (`Q_0`) |
|---|---|---|---:|---:|---:|---:|---|---:|
| **2A Dyadic Cayley Best** (`N20_e8_32211100_Cl_Spin8Tri_m16__Cl16_allnz_32_Z8_4`) | Dyadic `256`, `N=20` $Cl(0,7)$+$Spin(8)$ | `256 x 2` | `8` | `512` | `2.181015` | `96` | `False` | `2,985,708` |
| **2A Dyadic Non-Lattice** (`E8_Hamming_2tor_16__E8_deep_16_Z16_3`) | Dyadic `256`, $E_8$ `[8,4,4]` + deep holes | `16 x 30` | `8` | `480` | `2.163491` | `80` | `True` | `3,104,000+` |
| **2B $W_4$ Exact MILP** (`N17_32200000_W4_EXACT_MILP`) | `F_17` $Cl(0,7)$ isotropic `W_4/L_0` (`289` cosets) | `289 x 7` (OPT) | `8` | `2,023` | `2.589700` | `75` | `True` | `> 400,000` |
| **2B $W_5$ Cayley-4913 ILS** (`N17_32200000_W5_Cayley4913`) | `F_17` $Cl(0,7)$ `W_5/L_0` (`4,913` cosets) | `289 x 8` | `8` | **`2,312`** | `2.633289` | `75` | `True` | `> 250,000` |
| **2B 7D $\operatorname{Im}(\mathbb{O})$** (`N17_Cl07_ImO7_1D17_Cayley4913`) | `F_17` $Cl(0,7)$ 7D cyclic + `4,913` cosets | `17 x 37` | `7` | `629` | `2.510772` | `75` | `True` | `> 100,000` |
| **2C 4D Cayley Base $A_4$** (`F17_4D_[1, 3, 5, 8]_x5`) | `F_17^4 / L_1` (`4,913` cosets) | `17 x 5` | `4` | `85` | `3.036370` | `75` | `True` | `0` (maximal) |
| **2C Discontinuous $Spin(8)$-Triality 8D** (`A_4 x_tri A_4`) | Voronoi-sector $Spin(8)$ triality on `D_4+D_4` | `85 x 85` | `8` | **`7,225`** | **`3.036370`** | **`75`** | **`True`** | `0` (`pairwise_bad=0`) |
| **2D Exact 74-Window 7D Slice** (`Slice7D_Track2C_Spin8Tri`) | 74-window projection of `A_4 x_tri A_4` | slice | `7` | **`2,125`** | **`2.987700`** | **`75`** | **`True`** | `33,614` (non-maximal) |

### 2.3 Mandatory Autopsy -> Next-Wave Mutation
- **Autopsy (Three Quantified Structural Walls Separating `7,225` from `12,127`):**
  1. **Dyadic 4-Torsion Ceiling (New Exact Obstruction inside $(\mathbb{Z}/256\mathbb{Z})^8$):** Across all `26` valid norm-$N \ge 16$ $Cl(0,7) / E_8 / D_4 \oplus D_4$ dyadic subgroups $\Lambda_0 \le (\mathbb{Z}/256\mathbb{Z})^8$ with $\lambda_{\infty, 256}(\Lambda_0) \ge 74$, the maximum subgroup order is rigidly capped at **`|\Lambda_0| = 256`** (`rate = 2.000`). Because $256 = 2^8$ places order-4 coordinates at `64 < 74 < 128`, any dyadic subgroup of size $\ge 512$ is forced to intersect $\{0, \pm 64\}^8 \setminus \{0\}$ (`\lambda_\infty = 64 < 74`) unless protected by a `128` coordinate outside $\Lambda_0[2]$, bounding $|\Lambda_0[4]| \le 2^8 = 256$.
  2. **Modulus Quantization Volume Penalty:** Escaping `N=11` to `N=17` (`5/17 -> 75/256 >= 74/256`) and `N=24` (`7/24 -> 74/256`) solves the parity wall and lifts packing sizes 3x–7x above Cycle 37's mod-256 codes (`7,225` vs `~1024`), yet tightening the 1D packing ratio from `7/2 = 3.50` to `17/5 = 3.40` (a `2.9%` linear loss) shrinks the 8D volume ceiling by $(3.40/3.50)^8 = 0.793$ (`-20.7%`) and forces 4D multi-coset sizes to multiples of `17` (`5*17 = 85`, while `6*17 = 102` fails to fit inside rigid cyclic cosets of `17`!).
  3. **Rigid-Coset Voronoi Shadow Inefficiency:** Inside `N=17` $W_5 / \Lambda_0$ (`|\Lambda_0|=289`), rigidly translating an entire 2D isotropic Clifford lattice causes its $L_\infty$-ball shadow $\Lambda_0 + [-4, 4]^8$ to block `74.4%` of all `4,913` cosets even for a single coset (`safe = 1,256/4,913`), capping `M = 8` (`2,312`).
- **Wave 2 Mutation (`P3-H2.v2`):** Abandon power-of-2 (`256`) and non-$7$-divisible (`17, 24`) rigid sublattices. Move multi-coset $E_8 / D_4 \oplus D_4 / Cl(0,7)$ Cayley-quotient packing into **exact `7m`-modular tori** $(\mathbb{Z}/7m\mathbb{Z})^d$ (`m = 2, 3, 4` $\implies q \in \{14, 21, 28\}$, where threshold `2m / 7m = 2/7` has **0.000% quantization loss** and exact equivalence to $C_7^{\boxtimes d}$ via `ContinuousTorusAndCatalytic.lean`'s `circ7m` theorem!), using **non-rigid / per-coset locally sheared** multi-cosets (`|L_0| = 7` or `14` or `49`) rather than rigid `|\Lambda_0|=289` blocks.

---

## 3. Hypothesis `P3-H3.v1` — Continuous $\mathbb{T}_{3.5}^d$ Separation-Chamber Wall-Crossing Flows Across `R14-2` Percolating Voids

### 3.1 Formulation & Tier Target
- **Lineage ID:** `P3-H3.v1` (Parent: `R14-2` void percolation & `R15-2` `367`-peeling unification + Plane 4 `P4-H3.v1` CVM/kissing handoff `#7` -> Continuous $\mathbb{T}_{3.5}^d$ wall-crossing flows & exact Chamber LP).
- **Target:** Tier I/II escape from the `R15-2` `367`-peeling slice family and `Thm S30.1` `100%` domination saturation across `d=6, 7, 8`, and over-packed `N+1` continuous relaxation (`1,110 / 3,687 / 12,128`), with every continuous witness snapped losslessly via `ContinuousTorusAndCatalytic.lean` (`floor(2x) mod 7`) and verified `0`-edge zero-float.
- **Pre-Mortem Compliance:** Zero `H_7` power grinding, zero smooth mean-zero shears, zero vertex trimming, zero naive single-particle `Q=840` SA; zero float-only packing claims.

### 3.2 Verified Gate Scorecard (`p3_h3_torus_wallcrossing_results.json`)

#### A. Exact `R14-2` / `R15-2` Baseline & Free Torus-Fiber Moduli Audit (`Theorem P3-3a`)
Reproduced all `R14-2` void & junction counts from scratch (`void = 46,673 / 351,735 / 2,660,289`; `junc(k=2) = 53 / 559 / 5,552`; `Q_0 = 0`) and audited Plane 4's `32`-cluster zero-mode decomposition (`Thm P4-3a`) in continuous $\mathbb{T}_{3.5}^d$:

| Core ($d, N$) | `s=1` Hard / Slack Walls | `s=2` Portals | Plane-4 Zero-Mode Fibers | Exact `crit_pairs` | Exact Continuous Slide Interval | Moduli Space Dimension |
|---|---:|---:|---|---:|---|---|
| `core_d6_1109` (`6, 1109`) | `17,619` / `12,940` | `28,334` | `32` clusters of size `3` (`96` words) on axis `5` | **`0`** (`32/32` checked) | **`[-1.75, +1.75]`** (full $\mathbb{T}_{3.5}$) | `32` ($\mathbb{T}_{3.5}^{32}$) |
| `core_d7_3686` (`7, 3686`) | `68,876` / `49,522` | `217,608` | `1` detached `367`-slice on axes `0..4` + `32` clusters of size `10` (`320` words) on axes `5, 6` | **`0`** | **`[-1.75, +1.75]`** (full $\mathbb{T}_{3.5}$) | `69` ($\mathbb{T}_{3.5}^5 \times (\mathbb{T}_{3.5}^2)^{32}$) |
| `core_d8_12127` (`8, 12127`) | `242,789` / `173,230` | `1,455,847` | `32` clusters of size `33` (`1,056` words) on axes `0, 1, 2` | **`0`** | **`[-1.75, +1.75]`** (full $\mathbb{T}_{3.5}$) | `96` ($(\mathbb{T}_{3.5}^3)^{32}$) |

#### B. Complete Zero-Float Escape from the `R15-2` `367`-Peeling Slice Family Across $d = 6, 7, 8$
Applying heterogeneous independent continuous torus phases across the `32` free fibers in $\mathbb{T}_{3.5}^{d-5}$ and snapping via exact Lean `floor(2*((X + tau) mod 3.5)) mod 7` (**every witness zero-float `0`-edge verified**):

| Dim $d$ (`|I|`) | Baseline `max_5d_slice` (`>=359` count) | Baseline `R15-2` Slice Histogram | **Escaped `max_5d_slice` (`>=359` count)** | Moved Words | Escaped Top-8 5D Slice Histogram | `Q_0` / `Q_1` / `Q_2` Shift |
|---|---:|---|---:|---:|---|---|
| **`d = 6`** (`1,109`) | `359` (`1`) | `{8:2, 19:1, 40:1, 327:1, 348:1, 359:1}` | **`340` (`0`)** | `90` | `{340:2, 327:1, 30:1, 25:1, 24:1, 23:1}` | `0 / 620 / 1299 -> 1306` |
| **`d = 7`** (`3,686`) | `367` (`8`) | `{0:28, 8:9, 20:2, 347:2, 359:7, 367:1}` | **`339` (`0`)** | `320` | `{339:1, 334:2, 332:4, 331:1, 321:1, 318:1, 28:1, 27:1}` | `0 / 1261 / 10278 -> 10253` |
| **`d = 8`** (`12,127`) | `359` (`31`) | `{0:275, 8:33, 19:2, 348:2, 359:31}` | **`332` (`0`)** | `1,056` | `{332:7, 331:5, 330:12, 329:3, 328:3, 327:1, 319:1, 318:1}` | `0 / 3026 / 45565 -> 45484` |

Additionally, local 48-particle collective cross-slice hinge flows (`Engine 3A-Hinge`) snapped cleanly (`r*_LP = 1.000000`, `0` edges, `hist_chg = True`) on `3/3` hinges at $d=6$ (`7..14` moved words, `152..285` argmax changes) and `3/3` hinges at $d=7$ (`9..10` moved words, `242..286` argmax changes).

#### C. Over-Packed `(N + 1)` Collective Wall-Crossing & Global Unconstrained Chamber-LP Obstruction (`Engine 3B`)
Inserting an $(N+1)$-th particle into the lowest-blocker (`blk = 1`!) `R14-2` percolating void pockets of BOTH original cores AND the newly escaped non-peeling polymorphs, running collective 56-particle soft-max $L_\infty$ wall-crossing flows (`12..124` strict separating-coordinate flips inside the shell!), and solving the exact Chamber LP:

| Dim $d$ (`N -> N+1`) | Seed & Pocket | Active Cluster | Strict Wall Flips | Pinned Chamber `r*_pinned` | **Global Unconstrained `r*_GLOBAL`** | Per-Axis Global `r_j*` ($j = 0 \dots 5$) | Snapped `N+1`? |
|---|---|---:|---:|---:|---:|---|---|
| **`d = 6`** (`1109->1110`) | `core pk=0` | `56` (global `1,110`) | `77` | `0.750000` (`3/4`) | **`0.875000` (`7/8`)** | **`[1.0, 0.933333, 0.875, 0.954545, 1.0, 0.875]`** | `False` |
| **`d = 6`** (`1109->1110`) | `core pk=1,2` | `56` (global `1,110`) | `98, 37` | `0.666667, 0.750000` | **`0.875000` (`7/8`)** | `pk=1: [0.875^5, 1.0]`; `pk=2: [1.0, 0.875^5]` | `False` |
| **`d = 6`** (`1109->1110`) | `escaped_32fib pk=0` | `56` (global `1,110`) | `79` | `0.666667` (`2/3`) | **`0.875000` (`7/8`)** | `[0.875, 0.875, 0.875, 0.875, 0.875, 1.0]` | `False` |
| **`d = 7`** (`3686->3687`) | `core pk=0,1` + `esc` | `56` | `13, 28, 34` | `0.500000..0.666667` | — | *(pinned boundary)* | `False` |
| **`d = 8`** (`12127->12128`) | `core pk=0,1` + `esc` | `56` | `12, 61, 124` | `0.666667..0.750000` | — | *(pinned boundary)* | `False` |

### 3.3 Mandatory Autopsy -> Next-Wave Mutation
- **Autopsy (Two Sharp Structural Discoveries):**
  1. **Why `Q_0 = 0` (`Thm S30.1`) Survives Complete `R15-2` Escape Across the 32-Fiber Moduli Space:** Although heterogeneous continuous slides of the `32` full-torus fibers completely annihilate every single `359/367` peeling slice across $d=6, 7, 8$ (`>= 359`: `1->0`, `8->0`, `31->0`) and alter multi-blocker `Q_2` counts, `Q_0` stays identically `0` (`Q_1` also stays invariant at `620 / 1261 / 3026`). Why? Because each free fiber is a **maximal dominating independent set** of size $\alpha(C_7^{\boxtimes(d-5)}) \in \{3, 10, 33\}$ over a fixed 5D core projection; translating a maximal dominating set inside $\mathbb{T}_{3.5}^{d-5}$ preserves 100% domination of its fiber. Breaking `Q_0 = 0` therefore requires **core-backbone** rearrangements, NOT fiber slides alone.
  2. **Exact Topological Winding-$2w$ Force-Chain Obstruction on `N+1 = 1,110` (`d = 6`):** Pinned-boundary Chamber LPs (`56` free particles) artificially stall at `r*_pinned = 0.75 = 1.5/2` and `0.6667 = 2/3` due to fixed half-integer boundary walls. Releasing **all `1,110` particles globally** jumps `r*` to exact topological winding fractions $r_j^* = \frac{7w}{L} = \frac{3.5 \cdot (2w)}{L}$: on `pk=0`, **two axes (`j = 0, 4`) ALREADY UNJAM TO `r_j* = 1.000000`**, axis `3` hits `21/22 = 0.954545` (22-edge winding-6 cycle), axis `1` hits `14/15 = 0.933333` (15-edge winding-4 cycle), and axes `2, 5` hit **`7/8 = 0.875000`** (8-edge winding-2 cycle). Continuous LogSumExp soft-max gradient flows flip `37..98` local chamber walls around the inserted particle, yet do not specifically target the **global LP dual bottleneck 8-cycle**!
- **Wave 2 Mutation (`P3-H3.v2` — Dual-Cycle Benders Wall-Crossing Flow):**
  Instead of blind soft-max local cluster relaxation on `N+1`, implement **LP-Dual Bottleneck-Cycle Wall-Crossing** on the unconstrained `1,110`-particle ($d=6$) and `3,687`-particle ($d=7$) Chamber LPs:
  1. Solve the global Chamber LP on $J$ to get per-axis `r_j*` AND exact **dual edge multipliers** $\lambda_{uv}^{(j)} > 0$ — isolating the exact `8`-edge (or `15`-edge / `22`-edge) jammed winding cycle $C_j^*$ on the worst axis (`r_j* = 7/8`)!
  2. Identify edges $(u, v) \in C_j^*$ that have a **second near-separating coordinate** $j' \in \{0, 4\}$ (an axis that is ALREADY unjammed with `r_{j'}* = 1.0` or slack `> 0`!).
  3. **Explicitly flip** $j(u, v): j \to j'$ (Benders chamber-branching / tabu search directly on dual bottleneck cycles!) and re-solve the global Chamber LP — testing whether a chain of `3..8` dual-guided cycle-breaking flips pushes $\min_j r_j^*: 0.875 \to 0.933 \to 0.955 \to 1.000$ (`alpha(C_7^6) >= 1,110`), snapping any $r^* \ge 1.0$ losslessly via `floor(2x) mod 7`!

---

## 4. Wave 2 Consolidated Recommendations for Plane 3

1. **RETIRE `P3-H1`** (`Gamma_15` / `Gamma_fine` Level-1 $\vartheta_+$ pre-gate closed at exact `367.000000`, `0` headroom).
2. **MUTATE `P3-H2.v1 -> P3-H2.v2`:** Shift multi-coset $E_8 / D_4 \oplus D_4 / Cl(0,7)$ Cayley-quotient packings from mod-`256` / mod-`17` (which lose `20.7%` 8D volume + hit the Dyadic 4-Torsion Ceiling `<= 256`) into **exact zero-loss `circ7m` tori** $(\mathbb{Z}/14\mathbb{Z})^d$ and $(\mathbb{Z}/21\mathbb{Z})^d$ (`2m/7m = 2/7`) with small-fiber non-rigid multi-cosets (`|L_0| = 7, 14, 21`).
3. **ESCALATE `P3-H3.v1 -> P3-H3.v2` (Top Option 2 Priority):** Build the **Global LP-Dual Bottleneck-Cycle Wall-Crossing** solver (`d=6: 1110`, `d=7: 3687`) seeded on BOTH `core_d6_1109`/`core_d7_3686` and our newly verified non-peeling `max_5d_slice = 340 / 339 / 332` polymorphs, explicitly routing jammed `7/8` (`8`-cycle) edges onto already-unjammed `r_j* = 1.0` axes!
