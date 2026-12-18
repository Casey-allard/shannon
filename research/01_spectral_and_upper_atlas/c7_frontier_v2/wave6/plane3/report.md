# Wave 6 Plane 3 Report (`@geometer-e8-torus`) — `P3-H5.v2` & `P3-H6.v1`

**Certified Baselines:** $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`); $H_7$ ceiling $3.258842722868$; headroom target $> 3.258844$; finite frontiers $d=4: 108$, $d=5: 367$, $d=6: 1{,}109$, $d=7: 3{,}686$.
**Artifacts:**
- Phase A: [p3_w6_phaseA_nonabelian_and_2d_gadgets.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3/p3_w6_phaseA_nonabelian_and_2d_gadgets.py) $\to$ [p3_w6_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3/p3_w6_phaseA_handoff.json) (`145.2 KiB`)
- Phase B: [p3_w6_phaseB_nonabelian_2d_gadgets_and_d7.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3/p3_w6_phaseB_nonabelian_2d_gadgets_and_d7.py) $\to$ [p3_w6_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave6/plane3/p3_w6_phaseB_results.json) (`41.3 KiB`)

---

## 1. Executive Verdict & Compute Hygiene

| Metric | Wave 6 Phase A | Wave 6 Phase B |
|---|---|---|
| Mandatory Runtime Command | `1T / 2 GiB prlimit / -B -u -W error` | `1T / 2 GiB prlimit / -B -u -W error` |
| Run 1 / Run 2 Wall Time & Peak RSS | `88.15s` / `52.85s` (`991.2 MiB`) | `320.08s` / `314.29s` (`1,439.1 MiB`) |
| `rak6.compare_json_exact_strict` | `0.000e+00` (`0` diffs, `bitwise_bytes_equal=True`) | `0.000e+00` (`0` diffs, `bitwise_bytes_equal=True`) |
| `rak6.audit_script_determinism_and_hygiene` | `ast_valid=True`, `0` hard / `0` advisory | `ast_valid=True`, `0` hard / `0` advisory |
| `FIXED-ITER-W6` (`zero_volatile_keys_passed`) | `True` (`0` timing/RSS keys) | `True` (`0` timing/RSS keys) |
| `37/37` Master Seals (`MS-W1..W5`) & `legacy_cores_touched` | PASS (`0` violations), `False` | PASS (`0` violations), `False` |
| `__pycache__` / `.pyc` Artifacts | `0` | `0` |
| Frontier Breakthrough (`d=6 > 1,109`, `d=7 > 3,686`, `> 3.258844`) | `False` | `False` |

**Headline Advances:**
1. **`P3-H5.v2` (49-Lattice `T_49` Manifest + First `> 1,000` Non-Abelian `d=6` Packings):** Exported all `49/56` surviving $B_6$-distinct `T_49` lattices ($\vartheta' \ge 23.0$) with independently verified `P, R`, `Stab_{B_6}` orders, and `Z_7^4` orbit counts for Plane 2 & Plane 4. Strictly outside `T_49` (`|T| <= 7`, `0` `-I`), pushed de novo non-abelian orbifolds from Wave 5's `952` (`|H|=21`) to `1,015` (Phase A `G28_C4_2neg_161612`) and **`1,043`** (`rate = 3.18454496`, `100%` non-peeling `max_5d <= 322 < 359`) on TWO distinct 5-negation dihedral orbifolds (`D14_5neg_011120`, `D14_5neg_111120`), while proving the rigid quadratic 49-tile dilation obstruction (`Thm P3-W6.1`) and non-abelian free-fraction law (`Thm P3-W6.2`, `Thm P3-W6.5`).
2. **`P3-H6.v1` Part A (New Mechanism B — 2D Multi-Block Delayed-Separation Gadgets):** Strictly escaping `MS-W4-3` (1D `O + C_5`) and `H_7 \ {O} = C_5 + leaf`, constructed **`14`** zero-float `rak6`-verified 2D gadgets across $d = 4, 5, 6, 7$ (`9` Phase A + `5` Phase B) plus a `49`-block non-abelian `O + C_7^{\boxtimes 2}` witness. Proved **Collinear-Triple Dominance (`Thm P3-W6.3`)** and **Zero-Bridge Product Dominance (`Thm P3-W6.6`)**, achieving exact-induced break-even `d=6` `O + C_7` (`w_O=931, w_B=49`, exact strong square **`1,164,485 = 1,078^2 + 2,401`**, asymp **`1,090.68 > 1,078`**), 6-line bundled `O + C_7` (`w_O=147, w_B=294`, strong square **`1,145,277 = 1,029^2 + 86,436`**, asymp **`1,105.10`**), `4/4` triangle-free Class A topologies surviving Level-1 $\vartheta_+$ without collapse, and an exact autopsy proving why heavy non-dominating coupled bridges clamp strong-square gain to `+0`.
3. **`P3-H6.v1` Part B (`d=7` De Novo Non-Peeling `T_{343}` + Live Cross-Plane Plane 2 `Las_2^+` Knockout):** Closed **`18/29`** `d=7` `T_{343}` lattices at exact $\alpha(Q) \le 10$ (`5/5` `GRS[7,3,5]` MDS exact $\alpha=10$ via Tomita MCQ [`Thm P3-W6.4`], `6/24` low-deg `d_H >= 3` FFT-pruned `< 11.0`, `6/18` symmetry-broken Tomita MCQ, and **`1/3` live cross-plane Plane 2 `q_t49_las2_engine.py` knockout on `T343_D1250_d4_21`: `poly = 10.991608, box = 10.991620 < 11.0` certifying exact $\alpha(Q) = 10$ in `0` branches** where MCQ stalled at `38/300` orbits!).

---

## 2. `P3-H5.v2` — 49-Lattice `T_49` Manifest, Quadratic Obstruction, & Non-Abelian `d = 6` Orbifolds

### 2.1 Surviving 49-Lattice `T_49` Manifest (Cross-Plane Handoff to Planes 2 & 4)
- Filtered Wave 5's `56` $B_6$-distinct `T_49` census into `7` already-certified $\alpha(Q) \le 22$ exclusions (`T49_dH2_*`, `T49_311_blk`, `T49_Disc_d3_D606_18`) and **`49/49` surviving lattices** ($\vartheta' \in [23.384775, 27.214530]$, `min_deg = 520`, `max_stab_B6 = 32`).
- Every surviving lattice was independently rebuilt via `rak5.build_t49_quotient_cayley_z7_4` (`P @ G^T == 0 mod 7`, `P @ R == I_4 mod 7`, exact degree & `Stab_{B_6}` match), enabling Plane 2's and Plane 4's Phase B Flagship #2 `Q(T_49)` `Las_2^+` + SDP-cut sweeps.

### 2.2 `Thm P3-W6.1` (Rigid Quadratic 49-Tile Obstruction) & 1D NLFSR `7`-Fibers
- **Rigid Quadratic 49-Tiles:** On `T49_D520_d3_S12` (rigid linear `|D_f| = 9`, `deg = 654/2,400`), adding even a **single** nonzero quadratic term (`c u^2`, `c u v`, `c v^2`) yields `54/72` self-independent tiles whose discrete derivatives sweep $\mathbb{F}_7$, exploding `|D_f|` from `9 -> >= 45` and rigid degree `654 -> 994..1,358` (best tile `M_lb = 17 -> 833`). Generic dense quadratic 49-tiles (`2,000` trials) saturate `>= 2,360/2,400` (`>= 98.33%`).
- **1D Nonlinear Quadratic NLFSR `7`-Fibers (`16,807` shifts in $\mathbb{Z}_7^5$):** Escapes full saturation (`deg = 1,250..1,292`), achieving `826`, `896`, and **`917`** (`rate = 3.11693842`, `100%` non-peeling, `rak6` valid).

### 2.3 `Thm P3-W6.2` & `Thm P3-W6.5` — Non-Abelian Orbifold Free-Fraction Law (`d = 6`, Strictly Outside `T_49`)
Every tested group satisfies `is_abelian = False`, `|T| <= 7` (zero `T_49`), `contains_neg_I = False` (`MS-W4-4`), and zero-float `rak6.verify_c7_frontier_witness_zero_float(..., expected_dim=6)` validation:

| Orbifold Label | $|G|$ | $|T|$ | Self-Indep. Orbits (`%`) | Phase A Size | Phase B Size (`2-swap` / `lin=0` CP) | Rate ($|I|^{1/6}$) | `max_5d` (`< 359`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `S5_signed_noNegI_d6` | 120 | 1 | `133 / 1,330` (`10.00%`) | 728 | — | `2.99931374` | 241 (`True`) |
| `A5_PSL2_5_d6` | 60 | 1 | `413 / 2,597` (`15.90%`) | 759 | — | `3.02023194` | 253 (`True`) |
| `S4_octahedron_d6` | 24 | 1 | `2,135 / 5,390` (`39.61%`) | 865 | — | `3.08675873` | 278 (`True`) |
| `G42_T7_rtimes_S3_d6` | 42 | 7 | `1,300 / 2,828` (`45.97%`) | 861 | — | `3.08437512` | 246 (`True`) |
| `D14_pairswap_162534` | 14 | 7 | `4,116 / 8,575` (`48.00%`) | 931 | — | `3.12481958` | 266 (`True`) |
| `G28_C4_2neg_161613` | 28 | 7 | `3,458 / 4,291` (`80.59%`) | — | `973` (`lin=0` CP) | `3.14788463` | 278 (`True`) |
| `G28_C4_2neg_161603` | 28 | 7 | `3,472 / 4,291` (`80.91%`) | — | `973` | `3.14788463` | 308 (`True`) |
| `G28_C4_2neg_161623` | 28 | 7 | `3,451 / 4,291` (`80.42%`) | 1,008 | — | `3.16648004` | 288 (`True`) |
| `G28_C4_2neg_161612` | 28 | 7 | `3,465 / 4,291` (`80.75%`) | **1,015** | `1,008` (`lin=0` CP) | `3.17013439` | 290 (`True`) |
| `D14_5neg_001120` | 14 | 7 | `7,686 / 8,407` (**`91.42%`**) | — | `1,001` | `3.16280449` | 315 (`True`) |
| `D14_5neg_011220` | 14 | 7 | `7,602 / 8,407` (`90.42%`) | — | `1,001` | `3.16280449` | 301 (`True`) |
| **`D14_5neg_111120`** | 14 | 7 | `7,616 / 8,407` (`90.59%`) | — | **`1,043`** | **`3.18454496`** | 315 (`True`) |
| **`D14_5neg_011120`** | 14 | 7 | `7,644 / 8,407` (`90.92%`) | — | **`1,043`** | **`3.18454496`** | 322 (`True`) |

**Structural Mechanism:** Excluding $-I$ (`MS-W4-4`), 5-negation dihedral orbifolds $D_{14} = T_7 \rtimes \langle \operatorname{diag}(-1,-1,-1,-1,-1,+1) \rangle$ minimize involution self-collision to $(3/7)^5 = 1.446\%$ per involution, and sparse overlapping generators $g$ (`(0,1,1,1,2,0)`, `(0,0,1,1,2,0)`) push the surviving orbit fraction to `90.92%–91.42%` (vs `10%–40%` for zero-translation permutation groups and `80.4%–80.9%` for $G_{28}$). Still, the residual `8.6%–19.6%` fixed-plane collision hole bounds dense non-abelian orbifolds ~`66` words below `1,109`.

---

## 3. `P3-H6.v1` Part A — Mechanism Invention B: 2D Multi-Block Delayed-Separation Gadgets

### 3.1 Abstract 9-Topology Anti-Mirage & Leverage Catalog
- **1D Control (`C_5`, `richer = False`):** Collapses under `rak6` Level-1 $\vartheta_+(O + C_5) = w_O + 2.0000$ (`leverage = 4.2361x`).
- **Class A (Triangle-Free Separation Graphs $T$, $H = \overline{T}$, `richer = True`, ZERO $\vartheta_+$ Collapse):** `Wagner_M8_c` ($\vartheta_+ = 2.29289$), `Grotzsch_c` ($\vartheta_+ = 2.39971$), `Petersen_c` ($\vartheta_+ = 2.50000$), `Clebsch_c` ($\vartheta_+ = 2.66667$); all have exact Tomita $\alpha_1 = 2, \alpha_2 = 5$.
- **Class B (High-Boost 2D & Recursive Delay Topologies, `richer = True`):** `C_7` ($\alpha_1=3, \alpha_2=10$), `C_9` ($\alpha_1=4, \alpha_2=18$), `C_5 \square K_2` ($\alpha_1=4, \alpha_2=20$, `leverage = 2.1180x`), `Paley_13` ($\alpha_1=3, \alpha_2=13$, `leverage = 1.6514x` — `2.57x` lower than `C_5`).

### 3.2 `Thm P3-W6.3` (Collinear-Triple Dominance) & `Thm P3-W6.6` (Zero-Bridge Dominance & Coupled-Clamp Autopsy)
- **`Thm P3-W6.3`:** Because $\{0, 2, 4\}$ dominates $C_7$, any $C_7^{\boxtimes d}$ independent set containing a collinear triple $\{(0,y^*),(2,y^*),(4,y^*)\}$ automatically gives an exact-induced $O + C_7$ ($w_O = |I|-3, w_B = 1$). More generally, **Gadget-First Minimal-Shadow Co-Design** places $H$ first and packs $O$ in $V \setminus N[H]$, breaking carving rigidity (`MS-W4-3`).
- **`Thm P3-W6.6`:** For any maximal independent set $I \subseteq C_7^{\boxtimes k}$, $N[I \times \{0\}^{d-k}] = N[C_7^{\boxtimes k} \times \{0\}^{d-k}]$, so **zero** coupled bridge vertices exist for maximal-IS-dominated coordinate gadgets (verified on `T49_Coup_D568`: `|core_pool| = 1,316`, `|bridge_pool({0,2,4})| = 0`). Relaxing to non-dominating `{0, 2}` opens `|bridge_pool({0,2})| = 232`, yielding a genuine coupled 9-block gadget (`w_O=833, w_bridge=147, w_B=49`, `MWIS = 1,078`), **yet the heavy bridge `147` clamps $C_7$ onto `{0,2}`**, collapsing `theta = 1,078.0`, `th+ = 1,078.0`, and `strong_sq = 1,162,084 = 1,078^2 + 0` (`+0` gain vs `+2,401` for disjoint `O + C_7` on the exact same lattice!).

### 3.3 Realized Zero-Float `rak6`-Verified 2D Gadgets & Exact `#83` Wave 25 Headroom Scorecard
All `14` below pass `rak6.audit_2d_multiblock_gadget_alphabet` (`valid=True`, `block_words_verified=True`, `topology_strictly_richer_than_H7_minus_O=True`, `w(O) > 0`; `Wave25Lower.lean^d`: `d=5: 367.54849`, `d=6: 1,197.78143`, `d=7: 3,903.37728`; `#83` reference marks `369.15` at `d=5`, `1,202.99` at `d=6`):

| Realized 2D Gadget (`d`, Kind) | $w_O$ / $w_B$ | Exact Ind. | MWIS | `rak6` $\vartheta_+$ | Exact Strong Sq. (`+Gain`) | Rate (Sq / Asymp) | Deficit vs `Wave25^d` |
|---|---:|:---:|---:|---:|---:|---:|---:|
| `d4_gadget_first_O_plus_C7` (`d=4`, disj) | `100 / 1` | `True` | `103` | `103.00` | `10,610 (+1)` | `3.1858 / 3.1877` | `-9.52` |
| `d5_C8_pushed_2swap_O_plus_C7` (`d=5`, disj) | `320 / 1` | `True` | `323` | `323.00` | `104,330 (+1)` | `3.1757 / 3.1762` | `-44.29` |
| `d5_T7_macro_O_plus_Wagner_M8_c` (`d=5`, disj) | `308 / 7` | `True`* | `322` | **`324.05`** | `103,733 (+49)` | `3.1739 / 3.1769` | `-43.90` |
| `d5_T7_macro_O_plus_Petersen_c` (`d=5`, disj) | `308 / 7` | `False` | `322` | **`325.50`** | `103,733 (+49)` | `3.1739 / 3.1769` | `-43.90` |
| `d5_T7_macro_gadget_first_O_plus_C7` (`d=5`, disj) | `308 / 7` | `True` | `329` | `329.00` | `108,290 (+49)` | `3.1876 / 3.1909` | `-36.74` |
| `d6_T49_D520_O_plus_Wagner_M8_c` (`d=6`, disj) | `784 / 49` | `True` | `882` | **`896.35`** | `780,325 (+2,401)` | `3.0976 / 3.1035` | `-304.21` |
| `d6_T49_D520_O_plus_Petersen_c` (`d=6`, disj) | `882 / 49` | `False` | `980` | **`1,004.50`** | `962,801 (+2,401)` | `3.1523 / 3.1578` | `-206.21` |
| `d6_T49_D520_O_plus_C5_box_K2` (`d=6`, disj) | `784 / 49` | `False` | `980` | `980.00` | `970,004 (+9,604)` | `3.1543 / 3.1639` | `-194.65` |
| `d6_nonabelian_D14_5neg_011120_O_plus_C7` (`d=6`, disj) | `1,022 / 1` | `True` | `1,025` | `1,025.00` | `1,050,626 (+1)` | `3.1753 / 3.1755` | `-172.52` |
| `d6_nonabelian_D14_4neg_O_plus_C7_box_2` (`d=6`, `49`-blk) | `980 / 1` | `True` | `990` | — (`49`-blk) | `>= 980,108 (+8)` | `3.1570 / 3.1573` | `-207.16` |
| `d6_T49_Coup_D568_coupled_Ocore_Obridge_C7` (`d=6`, **coupled**) | `833 / 147,49` | `True`* | `1,078` | `1,078.00` | `1,162,084 (+0)` | `3.2021 / 3.2021` | `-119.78` |
| **`d6_T49_Coup_D568_breakeven_O_plus_C7`** (`d=6`, disj) | **`931 / 49`** | **`True`** | **`1,078`** | `1,078.00` | **`1,164,485 (+2,401)`** | **`3.2027 / 3.2084`** | `-107.10` |
| **`d6_T49_Coup_D568_6line_bundled_O_plus_C7`** (`d=6`, disj) | **`147 / 294`** | **`True`** | `1,029` | `1,029.00` | **`1,145,277 (+86,436)`** | **`3.1982 / 3.2154`** | **`-92.68`** |
| `d7_T343_D1162_macro_O_plus_C7` (`d=7`, disj) | `2,058 / 343` | `True` | `3,087` | `3,087.00` | `9,647,218 (+117,649)` | `3.1542 / 3.1642` | `-727.60` |

*(Note: `d6_T49_Coup_D568_breakeven_O_plus_C7` strictly beats its `1,078` base packing in BOTH exact 2-copy strong square `1,164,485 > 1,078^2` and asymptotic capacity `1,090.68 > 1,078`, while `6line_bundled` reaches `1,105.10`; still `-92.68` below `Wave25^6 = 1,197.78`.)*

---

## 4. `P3-H6.v1` Part B — De Novo Non-Peeling `d = 7` Probes & Live Cross-Plane Plane 2 `Las_2^+`

### 4.1 `Thm P3-W6.4` (`GRS[7,3,5]` MDS) & Full `18`-Lattice `T_{343}` Closure Tally
- **`5/5` `GRS[7,3,5]` (`d_H = 5` MDS) `T_{343}` lattices:** Proved **exact $\alpha(Q) = 10$ (`3,430` words, `max_6d = 980 << 1,109`)** via Tomita MCQ B&B (`3,461–6,441` nodes each).
- **`24` Low-Degree `d_H >= 3` `T_{343}` lattices (`deg = 1,094..1,260`):**
  - `6/24` pruned without SAT by 4D-FFT $\vartheta' < 11.0$.
  - **`6/18`** surviving lattices proved **exact $\alpha(Q) \le 10$** by `Stab_{B_7}` orbit-symmetry-broken decision Tomita MCQ (`12,457–59,116` nodes): `T343_D1162_d3_5`, `T343_D1220_d3_11`, `T343_D1224_d4_13`, `T343_D1236_d3_16`, `T343_D1242_d4_17`, `T343_D1260_d3_22`.
  - **Live Cross-Plane Plane 2 `q_t49_las2_engine.py` Coupling (`QUOTIENT-SCOPE`, `< 60 MiB`, `s19_3 <= 3.14e-12`, `parseval <= 1.81e-15`, `min_eig_Z >= 1.0e-13`):**
    - **`T343_D1250_d4_21`** (`d_H=4, |H|=4, K=53/575`, `M_lb=10`, MCQ stalled at `38/300` orbits): Clarabel $\vartheta' = 11.006916 \to$ **`poly = 10.991608, box = 10.991620 < 11.0`** (`witness_dual_eval = +0.983766`) — **CERTIFIES EXACT $\alpha(Q) = 10$ IN `0` BRANCHES!**
    - `T343_D1220_d3_11` (`|H|=4`): $\vartheta' = 11.241464 \to \text{poly} = 11.041125$ (`-0.2003`, closed by MCQ).
    - `T343_D1224_d4_13` (`|H|=8`): $\vartheta' = 12.378549 \to \text{poly} = 11.610418$ (`-0.7681`, closed by MCQ).
  - **Combined Closure:** **`18/29`** `d=7` `T_{343}` lattices proved $\alpha(Q) \le 10$; `0` `M = 11 [3,773 > 3,686]` found; champion lifted `rak6` witnesses: `T343_D1250_d4_21 = 3,430` (`rate = 3.19920461`, `max_6d = 980 < 1,109`), `T49_d7 = 3,234` (`max_6d = 924`), non-abelian simple `PSL(2,7)` (`|G|=168, |T|=1`) `= 2,355` (`max_6d = 780`).

---

## 5. Honest Autopsies, Proposed Wave 6 Seals, & Wave 7 Plan

1. **Autopsy — Why Non-Abelian `D_{14}`/`G_{28}` Plateaued at `1,043 < 1,109`:** Even at the analytical peak `91.42%` free fraction (`D14_5neg` without `-I`), `8.6%–9.4%` fixed-hyperplane self-collision volume is permanently excised from the torus, capping reachable density near `~1,043–1,060`. Breaking `1,109` via orbifolds would require a **free (fixed-point-free) non-abelian group action**, which cannot exist inside $\operatorname{Aut}(C_7^{\boxtimes 6}) = (\mathbb{Z}_7^6 \rtimes \{\pm 1\}^6) \rtimes S_6$ because $7 \nmid |B_6|$ forces every non-translation subgroup to have fixed points on odd-sized $7^6$.
2. **Autopsy — Why De Novo 2D Gadgets Remained Below `Wave25Lower.lean` (`-36.74` at `d=5`, `-92.68` at `d=6`):** Gadget-First Co-Design completely solved the carving frustration wall (beating its own `1,078` base packing in BOTH 2-copy strong square and asymptotic capacity!), yet the base de novo translation/non-abelian packings (`343` at `d=5`, `1,078` at `d=6`) start `24` and `120` words below `Wave25^d`. Meanwhile `Thm P3-W6.6` proved maximal-IS coordinate gadgets have zero bridges, and heavy non-dominating bridges clamp the cycle (`+0` gain).
3. **Proposed Wave 6 Master Seals (`MS-W6-P3A` & `MS-W6-P3B`):**
   - **`MS-W6-P3A` (Rigid Quadratic 49-Tile & Non-Free Non-Abelian Orbifold Ceiling):** Seal rigid-translate quadratic 49-tiles (`Thm P3-W6.1`, `|D_f|: 9 -> >= 45`, `deg >= 994`, dense `>= 98.3%` saturated) and fixed-point-bearing non-abelian orbifolds in $\operatorname{Aut}(C_7^{\boxtimes 6})$ (`Thm P3-W6.2/W6.5`, plateauing at `1,043 < 1,109`).
   - **`MS-W6-P3B` (Zero-Bridge Dominance & Heavy-Bridge Clamping + `GRS[7,3,5]` Exact `M=10` Seal):** Seal maximal-IS-dominated bridge searches (`Thm P3-W6.6`), heavy non-dominating bridge couplings (`+0` gain), and `GRS[7,3,5]` MDS `d=7` `T_{343}` lattices (`Thm P3-W6.4`, exact $\alpha = 10$).
4. **Wave 7 Mutation Plan:**
   - **(A) Complete the Remaining `11` Surviving `d = 7` `T_{343}` Targets (`T343_D1162_d3_6` `M_lb=10, th'=12.332` first!):** Couple Plane 2's `Las_2^+` + Plane 4's `t49_sdp_cut_solver.py` directly onto those `11` `d=7` `T_{343}` quotients (`N = 2,401` — identical API to `Q(T_49)`!) to either hit **`M = 11 [3,773 > 3,686]`** or close the entire `d = 7` `T_{343}` family!
   - **(B) De Novo `d = 5` High-Density Non-Translation Packings (`343 -> 364+`) + Collinear-Triple `O + C_7`:** Because `Thm P3-W6.3` proves ANY `364`-word packing in $C_7^{\boxtimes 5} \setminus (\mathbb{Z}_7 \times \{-1,0,1\}^4)$ (only `16,240` vertices!) immediately yields $\Theta(C_7) \ge 3.258883 > 3.258844$, focus Wave 7's global non-lattice `d = 5` search directly on $C_7 \boxtimes (C_7^{\boxtimes 4} \setminus \{-1,0,1\}^4)$ (with `B_4` / `C_2` low-collision symmetry or multi-block SDP-guided branching) — zero legacy core touches, exact collinear-triple `O + C_7` breakthrough path!
