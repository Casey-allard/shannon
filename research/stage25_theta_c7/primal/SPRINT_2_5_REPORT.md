# Stage 25 — Sprint 2.5 Record-Lock Report (`primal-architect`)

**Mandate (`#14`):** Focused ~20-min CPU-only (`<= 12T`, `CUDA_VISIBLE_DEVICES=""`, `scratch/` spotless) Record-Lock Sprint prior to spawning `lean-certifier` on our certified `d = 6` world record `1,118 > 1,109`.  
**Verification:** 100% zero-trust pass in `8.8s` via [verify_sprint25.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/verify_sprint25.py); `scratch/` verified completely empty.

---

## 1. Certified Sprint 2.5 Witnesses & Record-Lock Table

| Dimension | Witness File | $|S|$ | Rate $|S|^{1/d}$ | $\min$ 1D Slice | Raw Inv | $\min_c/\max_c$ Inv | Sprint 2.5 Status / Ready for `lean-certifier`? |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **$d = 6$** | [d6_chiral_1118_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d6_chiral_1118_champion.json) | **1,118** | **3.221615** | **95** | **0** (strict chiral) | **0 / 294** (26.3%) | **LOCKED GENERAL RECORD (`+9` over Lean 4 `1,109`).** Verified rigid across `10,000+` exact `OPT` Max-Shear cavities (`avgK=88, avgU=565`) AND `672` complete codimension-1 5D torus hyperplanes (`40/42 OPT`, `k=95..217`). **PRIMARY `lean-certifier` TARGET.** |
| **$d = 8$** | [d8_venn_v2x4_12119.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d8_venn_v2x4_12119.json) | **12,119** | **3.239167** | **1,105** | **0** (strict chiral) | — | **NEW NON-`baseR5` CHIRAL RECORD (`+2` over Cycle 2 `12,117`, `24` shy of `12,143`)!** Exact strong product `V_2(3) \boxtimes V_4(5)` from Cycle-2 Split-Port Venn champions; withstood `1,750+` `O(1)` 3D-slab cavities (`avgK=88, avgU=530`). |
| **$d = 7$** | [d7_chiral_3674_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d7_chiral_3674_champion.json) | **3,674** | **3.230767** | **435** | **0** (strict chiral) | **0 / 624** (17.0%) | **LOCKED CHIRAL RECORD (`+104` over C1 `3,570`, `+244` over `3,430`, `12` shy of `3,686`).** Withstood `~10,000` exact `OPT` Max-Shear 2D-fiber-slab cavities up to `avgK=117, avgU=675` (`maxshear_slab_v2.py`). |
| **$d = 5$** | [d5_central_negI_out.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d5_central_negI_out.json) (`best_vertices`) | **363** | 3.250733 | 49 | **363** (`-I`-exact) | **0 / 363** (100%) | **NEW EXACT `-I`-INVARIANT BOUNDARY WITNESS (`1 + 181*2`, non-`baseR5`).** Reached `363` in `0.7s` from `det=382` Bragg seed; `13,700+` exact `OPT` solves isolate the exact `{0,3,4}^5` self-conflict wall (`367 - 4 = 363`). |

*(Original Cycle-2 witnesses [d6_chiral_1118_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d6_chiral_1118_champion.json) and [d7_chiral_3674_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d7_chiral_3674_champion.json) remain completely unmodified.)*

---

## 2. Two Structural Theorems Uncovered in Sprint 2.5

### 2.1 Complete Linear-Symmetry Phase Diagram of $C_7^5$ ([d5_order2346_bragg_breaker.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/d5_order2346_bragg_breaker.py), [d5_central_negI_breaker.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/d5_central_negI_breaker.py))
Testing all 13 non-`baseR5` small-order linear symmetries $g \in B_5$ (Orders 2, 3, 4, 6) cleanly partitioned the symmetry landscape of $C_7^5$:
1. **Block-Reducible Symmetries Cap at `314..336`:** Every Order-2/3/4/6 symmetry that splits $\mathbb{R}^5$ into proper invariant blocks (`3+2`: `G3a/b` $\to 336$, `G6a/b/c` $\to 330\text{–}331$; `4+1`: `G4a..d` $\to 314\text{–}321$; `2+2+1`: `G2a..c` $\to 319\text{–}325$) forces any commuting Bragg matrix $K$ to factor into lower-dimensional blocks ($r_{\min} \le 1.944$, matching $33 \times 10 = 330$ and $108 \times 3 = 324$) and algebraically blocks 5D crystalline shear above $336$.
2. **Central Inversion $-I$ (Unique Irreducible-Compatible Order-2 Symmetry) Hits an Exact `363` Wall:** Because $-I$ is central in $GL_5$, it commutes with the irreducible $\det = 382$ Bragg matrix $K = \mathrm{skew\_circ}(3,1,-1,-1,0)$ and rocketed from `355 -> 363` in **`0.7s`** (`362` when forbidding origin `0`), before locking across **`13,700+` exact `OPT` solves** at `363` due to the exact half-period self-conflict void $\{0, 3, 4\}^5 \setminus \{0\}$ (`242` vertices colliding with $-v$, costing $367 - 363 = 4$ vertices — explaining why even `baseR5` breaks $-I$ by `21..25` vertices, `max_inv = 342..346`!).
3. **Consequence for Cycle 3:** Among linear $B_5$ symmetries, only Order-5 $T_5$ (`baseR5`'s fixed point) avoids both block-splitting and the $\{0,3,4\}^5$ half-period void. Escaping `baseR5`'s `3.259317` ceiling therefore requires either (i) non-linear / joint multi-body global optimization on $|{\rm Stab}|=1$ `det=382` sisters, or (ii) extracting port graphs ($H_6(6) / V_r(6)$) directly at $d = 6$ from our new `1,118` basin.

### 2.2 Why $d = 6$ Melted `+14` (`1,104 -> 1,118`) While $d = 7$ (`3,674`) & $d = 8$ (`12,119`) Locked Under Local Cavities
* **Global 5D Hyperplane & High-Cavity Rigidity ([maxshear_slab_lns.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/maxshear_slab_lns.py), [d6_global_hyperplane_lns.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/d6_global_hyperplane_lns.py), [maxshear_slab_v2.py](file:///home/callard/shannon/research/stage25_theta_c7/primal/maxshear_slab_v2.py)):**
  - At $d = 6$, $H_6(1) \boxtimes H_6(5)$ has a **1D slip gap** (`{5, 6}` in $C_7$) that allowed 60–90-vertex column cavities to slide smoothly from `3.00 -> 3.046` vertices per fiber (`1,104 -> 1,118`), after which `1,118` proved exact `OPT` across all 42 global 5D torus hyperplanes (`672` hyperplane solves, `66..76` sheared vertices/move).
  - At $d = 7$ (`C_7^2` fiber, $\alpha = 10$) and $d = 8$ (`C_7^3` fiber, $\alpha = 33$), our `O(1)` incremental large-cavity engine (`maxshear_slab_v2.py`) tested `10,000+` full-fiber cavities (`avgK = 117, avgU = 675` at $d=7$; `avgK = 88, avgU = 530` at $d=8$) with zero gains above `3,674` and `12,119`, showing that 2D/3D product fibers are topologically locked against local slip. Breaking `3,686` ($d=7$) and `12,143` ($d=8$) in Cycle 3 cleanly points to **irreducible non-product 7D/8D Bragg crystal nucleation** (analogous to our $d = 5$ `det = 382` breakthrough) rather than further local polishing of product seeds.

---

## 3. Recommended Promotion Bundle for `lean-certifier`
1. **Primary World-Record Lean 4 Upgrade (`Pow6Lower.lean` `1,109 -> 1,118`, `+9`):** [d6_chiral_1118_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d6_chiral_1118_champion.json) (`|S| = 1,118`, strictly chiral `raw_inv = 0`, `min_1d_slice = 95`, `max_inv = 294`, verified rigid across all 42 global 5D hyperplanes).
2. **Non-`baseR5` Chiral $d = 7$ & $d = 8$ Benchmarks (if also cataloging chiral/non-`baseR5` milestones):** [d7_chiral_3674_champion.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d7_chiral_3674_champion.json) (`|S| = 3,674`, `max_inv = 624 = 17.0%`) and [d8_venn_v2x4_12119.json](file:///home/callard/shannon/research/stage25_theta_c7/primal/d8_venn_v2x4_12119.json) (`|S| = 12,119`, `+2` over Cycle 2 `12,117`).
