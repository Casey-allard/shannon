# Stage 25 — Cycle 8 Report (Track 2 — Primal Lower Bound: Pivot C)

**Agent:** `primal-architect`  
**Mandate (`#89`, pivoted per `#91` + `#92` + `#93` + `#94`):** 100% asymptotic focus on strictly breaking certified $\Theta(C_7) \ge 3.258840066218353$ (`Wave26Lower`, $d = 340$). Synchronized immediately with the `#91`/`#92`/`#93` arithmetic catch (retiring $d = 6, 7$ `|V_excess| = 12..16` as $20\times$–$95\times$ below break-gate) and pivoting directly to **$d = 5$ multi-crystal non-bipartite base graphs $H = \bigcup_{i=1}^k I_i \subset C_7^{\boxtimes 5}$** under the exact realizable **Maximal-Clique + $C_5 (\le 759)$ + $C_7 (\le 1,118)$ LP break-gate (`>= 135,093`)** and explicit 10D fiber construction.  
**Hardware / Hygiene:** 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`), $\le 12$ threads on Ryzen 9 9950X, zero primal files left in `scratch/`, zero edits outside `primal/`, independent verifier [`verify_cycle8.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle8.py) **`ALL_PASS` (`5/5` checks in `0.64s`)**.

---

## Executive Verdict

- **Certified Asymptotic Record (`3.258840066218353`) Broken?** **NO.**
- **Key Positive Structural Discovery (`G_15 = H_7 ∪ T_0` & `O`-Boundary Refinements):**
  - Found the **EXACT `2` triangle-free extenders** $T_0 = \{[5,0,5,3,6], [5,3,6,4,2]\}$ (`vids = [12277, 13358]`) of `baseR5`'s 710-vertex `H_7` support out of all `16,097` vertices in $O = C_7^{\boxtimes 5} \setminus H_7$.
  - Forming the exact zero-loss `15`-atom quotient $G_{15} = H_7 \cup T_0$ (`712`v, `2,020` edges, **`0` triangles**) **strictly pierces `baseR5`'s `H_7` weighted Lovász ceiling** from `367.81775424` (`rate = 3.25931652`) to **`368.03956619` (`rate = 3.25970953`, `+0.221812`)**; adding the top `8` `deg_B == 1` `O`-vertices (`44` atoms) lifts $\vartheta_w$ further to **`368.24171380` (`rate = 3.26006753 > 3.260`)**.
  - **Honest Concrete-Capacity Reality Check:** Exact CP-SAT proves $\alpha_w(G_{15}^{\boxtimes 2}) = \mathbf{134,753}$ (`OPTIMAL`, `0.30s`) and $\alpha_w(G_{23}^{\boxtimes 2}) = \mathbf{134,753}$ (`OPTIMAL`, `1.28s`), while the converged exact odd-cycle LP on $H_7 \cup T_0$ (`712`v) and $H_7 \cup O_{\deg_B=1}$ (`760`v) caps ALL arbitrary non-constant fibers at **`134,859.00`** (`= 134,689 + 10 \times 17 < 135,093`).
- **Multi-Crystal Generators P1–P4 & Explicit 10D Fiber Realization:**
  - **Generators P1 (Order-5 $\pi$-orbits) & P2 (Short-Shift Order-7 $C_7$-orbits) CLEAR the full cross-orbit Maximal-Clique + $C_5 (\le 759)$ + $C_7 (\le 1,118)$ LP break-gate** (`P1_base_tr21`: `OPT = 139,733.68`, `a* = 380.75`; `P2_base_w5_11111`: `OPT = 151,016.54`, `a* = 411.49`), whereas **P3 (Cross-Continent)** (`<= 135,047`) and **P4 (Triangle-Free Evolution)** (`134,859` -> `133,959` -> `125,540`) fail the LP gate — exposing a sharp **odd-cycle backbone-drag law**.
  - Running BOTH a **12-thread 10D L3-cache C++ fiber forge (`81M` moves, `130k+` `(2,1)`-swaps in `121s`)** across diagonal quotients $Q_5(P_1)$ (`5.5M–6.1M`v), $Q_7(P_2)$ (`6.0M`v), and unquotiented `P1` / `H_7 ∪ P1` (`27.5M–38.5M`v, warm-started at `134,689` and `134,753`), **AND** a **45-fiber coherent 5D library CP-SAT (`LibCP`)**, isolated the exact **Multi-Crystal Realizability Gap**:
    - Cold `Q_5(P1)` froze at **`84,090`** (`62.25%`), cold `Q_7(P2)` froze at **`74,774`** (`55.35%`), coherent `LibCP` peaked at **`99,090`** (`73.35%`), and unquotiented warm runs stayed `0`-gain rigid at `134,689` / `134,753`.
- **Cloud GPU / Vast.ai Gate:** **`NO-GO` (`DO NOT RENT`).** The gap (`99,090` / `84,090` cold and `+0`-gain warm rigidity) is a fundamental structural realizability & glassy-assembly chasm — realizing `y_med ≈ 80` across `358` coupled `K_5`-containing orbits requires a coherent 10D non-product quasicrystal gauge field, not extra local-search FLOPs.

---

## 1. Pre-Flight Port & Floppiness Diagnostics (`d = 5, 6, 7`)

Code & JSON: [`c8_preflight_port_diagnostics.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_preflight_port_diagnostics.py), [`c8_preflight_port_diagnostics_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_preflight_port_diagnostics_out.json).

| Witness | $d$ | `|S|` (`rate`) | `deg-1` Boundary (`floppy_S`) | Simultaneous Pairwise-Indep 1-for-1 Ports | `deg-2` | Max Self-Shift Overlap (`b_sh`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `baseR5_367` | `5` | `367` (`3.257866`) | `7` (`7`) | `5` (`1.4%`) | `251` | `196` (`171`) |
| `det381_366` | `5` | `366` (`3.256089`) | `7` (`7`) | `7` (`1.9%`) | `248` | `207` (`159`) |
| `d6_chiral_1118` | `6` | `1,118` (`3.221615`) | `219` (`214`) | **`161`** (`14.4%`) | `1,524` | `389` (`729`) |
| `d6_ball_1114` | `6` | `1,114` (`3.219691`) | `266` (`259`) | **`199`** (`17.9%`) | `1,411` | `407` (`707`) |
| `d7_chiral_3674` | `7` | `3,674` (`3.230767`) | `1,097` (`936`) | **`607`** (`16.5%`) | `10,009` | `1,411` (`2,263`) |
| `d7_forged_3682` | `7` | `3,682` (`3.231771`) | `689` (`591`) | **`460`** (`12.5%`) | `3,669` | `2,111` (`1,571`) |

*(Note: Although $d = 6, 7$ crystals are remarkably floppy — `12.5%–17.9%` simultaneous 1-for-1 ports vs `1.4%` at $d=5$ — `#91` and `#92` proved $d = 6, 7$ require `|V_excess| >= 331..557` and `896..1,521` to overcome their `-6.66%` / `-5.57%` single-crystal deficit, so Pivot C cleanly focused 100% on $d = 5$.)*

---

## 2. Exact `baseR5` Zero-Loss Refinements & `G_15 = H_7 ∪ T_0`

Code & witness: [`c8_g15_h7_plus_t0_witness.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_g15_h7_plus_t0_witness.json), [`c8_multicrystal_d5_probe.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_multicrystal_d5_probe.py), [`c8_multicrystal_d5_probe_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_multicrystal_d5_probe_out.json).

- **Monolithic `BN` Rigidity:** Adding ALL `22` degree-$\le 4$ `O`-signature classes (`1,100+` vertices) to `baseR5`'s monolithic `7`-atom graph $H_7$ yields **`+0.000000`** gain in $\vartheta_w$ (`367.81775424`), because EVERY vertex in $O = C_7^{\boxtimes 5} \setminus H_7$ touches `BN` (`327`).
- **Breaking Monolithic `BN` via Zero-Loss Atom Refinement:**
  - Out of all `16,097` vertices in $O$, **EXACTLY `2`** vertices $T_0 = \{[5,0,5,3,6], [5,3,6,4,2]\}$ create `0` triangles with $H_7$ (each touching `1` vertex each of `BN`, `NB`, `V` in an independent $K_{1,3}$ claw).
  - Refining $H_7$ by $T_0$ yields the `15`-atom graph **`G_15`**: **`theta_w(G_15) = 368.03956619` (`rate = 3.25970953`, `+0.221812` over `baseR5`)**; refining $H_7$ by the top `4` and `8` `deg_B == 1` `O`-vertices yields **`368.06759293` (`23` atoms)** and **`368.24171380` (`44` atoms, `rate = 3.26006753 > 3.260`)**.
  - **Concrete Powers & Odd-Cycle LP:** Exact CP-SAT proves $\alpha_w(G_{15}^{\boxtimes 2}) = \mathbf{134,753}$ (`OPTIMAL`) and $\alpha_w(G_{23}^{\boxtimes 2}) = \mathbf{134,753}$ (`OPTIMAL`); converged exact `Clique + C_5 (<= 759) + C_7 (<= 1,118)` LP proves `OPT_real(H_7 ∪ T_0) = OPT_real(H_7 ∪ O_{deg_B=1}) = 134,859.00 < 135,093`.

---

## 3. Multi-Crystal Generators P1–P4 & Strict Cross-Orbit Break-Gate LP

Code & JSONs: [`c8_pivot_c_v2_fixed_and_deep.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_pivot_c_v2_fixed_and_deep.py), [`c8_pivot_c_v2_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_pivot_c_v2_out.json), [`c8_p1_p2_strict_gate.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_p1_p2_strict_gate.py), [`c8_p1_p2_strict_gate_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_p1_p2_strict_gate_out.json).

All candidates were evaluated under **full maximal-clique cuts ($\sum_{v \in K} w_v \le 367$, catching $K_3..K_7$, per `#96`) + cross-orbit $C_5 \le 759$ + cross-orbit $C_7 \le 1,118$** (target `OPT >= 135,093`, `a* >= 368.101`):

| Generator / Candidate | `|V(H)|` | `avg_deg` (`w_clq`) | Cuts (`clq / C5 / C7`) | Strict `OPT_real` (`a*`) | Gate (`>= 135,093`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`P1_base_tr21`** (Order-5 $\pi$-orbit) | `1,810` | `22.3` ($\ge 5$) | `1,232 / 42 / 18` | **`139,733.68` (`380.75`)** | **PASS** (`y_med = 80.2`) |
| **`P1_base_s0`** (Order-5 $\pi$-orbit) | `1,775` | `21.3` ($\ge 5$) | `1,202 / 41 / 28` | **`139,185.71` (`379.25`)** | **PASS** (`y_med = 80.5`) |
| **`P1_381_tr41`** (Order-5 `det=381`) | `1,755` | `21.4` ($\ge 5$) | `1,184 / 37 / 20` | **`137,965.69` (`375.93`)** | **PASS** (`y_med = 81.1`) |
| **`P1_base_tr68`** (Order-5 $\pi$-orbit) | `1,637` | `18.5` ($\ge 5$) | `1,015 / 48 / 33` | **`136,893.03` (`373.01`)** | **PASS** (`y_med = 82.6`) |
| **`P2_base_w5_11111`** (Order-7 $C_7$-orbit) | `2,499` | `34.1` ($\ge 7$) | `1,255 / 28 / 0` | **`151,016.54` (`411.49`)** | **PASS** (`y_med = 60.4`) |
| **`P2_base_w1_10000`** (`K_O ⊠ C_7` strict) | `2,534` | `29.1` ($\ge 6$) | `504 v + 599 p` | **`136,768.67` (`372.67`)** | **PASS** |
| **`P3_baseH7_plus_381al`** (Cross-Cont) | `798` | `6.8` (`tri=570`) | `0 / 6 / 33` | `135,047.00` (`367.98`) | FAIL (`-46`) |
| **`TF_from_H7uT0_V712`** (Tri-Free) | `712` | `5.7` (`tri=0`) | `0 / 7 / 45` | `134,859.00` (`367.46`) | FAIL (`-234`) |
| **`TF_from_disj734_V740`** (Tri-Free) | `740` | `3.7` (`tri=0`) | `0 / 0 / 32` | `133,958.50` (`365.01`) | FAIL (`-1,135`) |
| **`TF_from_C5_759_V759`** (Tri-Free) | `759` | `2.8` (`tri=0`) | `0 / 0 / 475` | `125,540.25` (`342.07`) | FAIL (`-9,553`) |

**Key Structural Law (Triangle-Free Backbone-Drag Obstruction):** Growing triangle-free odd-cycle excess without `H_6`-type void separation weaves $C_5$/$C_7$ cycles through the `367`-backbone, dragging bulk weights toward `759/5 = 151.8` or `1,118/7 = 159.7` (`712v: 134,859` $\to$ `740v: 133,959` $\to$ `759v: 125,540`).

---

## 4. Explicit 10D Fiber Realization on Passing P1 & P2 Base Graphs

Code & JSONs: [`c8_p1_p2_10d_fiber_forge.cpp`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_p1_p2_10d_fiber_forge.cpp), [`c8_p1_p2_prepare.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_p1_p2_prepare.py), [`c8_p1_p2_10d_fiber_forge_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_p1_p2_10d_fiber_forge_out.json), [`c8_coherent_fiber_and_trifree.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_coherent_fiber_and_trifree.py), [`c8_coherent_fiber_and_trifree_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c8_coherent_fiber_and_trifree_out.json).

### 4.1 12-Thread L3-Cache C++ 10D Forge (`121.08s`, `80.8M` Moves, `131,040` `(2,1)`-Swaps)

| Worker | Instance (`order`, `M` base orbits/verts) | `|V(Q_g)|` | Start `|S_10D|` | Best `|S_10D|` (`%` of `135,093`) | `r_10` | `(2,1)`-Swaps / Moves |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `w0..w2` | `Q_5(P1_tr21)` (`ord=5, M=362`, cold & `b5`-seed) | `6.08M` | `46,480..54,320` | `78,000` (`57.74%`) | `3.084675` | `40,603` / `23.9M` |
| `w3` | `Q_5(P1_381_tr41)` (`ord=5, M=351`, `det=381`) | `5.90M` | `47,840` | `79,175` (`58.61%`) | `3.089291` | `13,721` / `8.0M` |
| `w4..w5` | `Q_5(P1_tr68)` (`ord=5, M=327`, `avg_deg=18.5`) | `5.50M` | `41,345..46,435` | **`84,090`** (`62.25%`) | `3.107953` | `31,388` / `18.9M` |
| `w6..w8` | `Q_7(P2_base_w5)` (`ord=7, M=357`, 3 long shifts `t`) | `6.00M` | `42,588..43,358` | **`74,774`** (`55.35%`) | `3.071674` | `32,969` / `19.3M` |
| `w9` | `Q_7(P2_381_w5)` (`ord=7, M=359`, `det=381`) | `6.03M` | `41,713` | `71,099` (`52.63%`) | `3.056232` | `10,523` / `5.7M` |
| `w10` | Unquotiented `P1_tr68` (`ord=1, M=1,637`) | `27.51M` | `134,689` | `134,689` (`99.70%`) | `3.257866` | `43` / `2.9M` |
| `w11` | Unquotiented `H_7 ∪ P1_tr68` (`ord=1, M=2,291`) | `38.50M` | `134,753` | `134,753` (`99.75%`) | `3.258021` | `25` / `1.8M` |

### 4.2 Coherent 45-Fiber Library CP-SAT (`LibCP`)
Assigning each orbit a coherent 5D fiber from a 45-fiber library (`baseR5` atoms, 2/3/4/5/7-way separated partitions of `BH` & `NAD`, `C_5 ⊠ C_7^5` `759`-slices, `C_7^6` `1,118`-slices):
- `P1_tr68_Q5`: **`99,090`** (`73.35%` of `135,093`, `+15,000` over cold forge, driven by `42 × NAD_367 + 7 × BH_367 + 4 × B_359`).
- `P1_tr21_Q5`: **`89,915`** (`66.56%`).
- `P2_base_w5_Q7`: **`4,816`** (`UB = 5,096`, shift self-collision kills large rigid fibers).

**Diagnosis of the Realizability Gap & Vast.ai `NO-GO`:** While `P1` and `P2` clear the local Clique+$C_5$+$C_7$ LP by `+1,800` to `+15,900`, their LP optima require `~60..82`-vertex fibers packed across all `327..362` densely coupled $K_5..K_7$ orbits (`avg_deg = 18.5..34.1`) simultaneously — which neither finite coherent 5D crystal partitions (`<= 367^2` by our Bipartite/Coloring Ceiling) nor local search (`84,090` cold / `+0` warm) can assemble. **Vast.ai Cloud GPU Gate = `NO-GO`.**

---

## 5. Verification Summary

[`verify_cycle8.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/verify_cycle8.py) passed **`5/5` standalone zero-shared-code checks in `0.64s`**:
1. Pre-flight port diagnostics (`d6_1118`: `161` simultaneous ports; `d7_3682`: `460` simultaneous ports) (`PASS`).
2. Exact `G_15 = H_7 ∪ T_0`: verified `T_0 = [12277, 13358]` are the sole `2` triangle-free extenders in all `16,807` vertices, `15` atoms, `theta_w = 368.03956619` (`r = 3.25970953`) (`PASS`).
3. Full 10D witness decoding & zero-conflict verification: `w4_P1_tr68_Q5_cold` (`84,090` 10D points, `0` conflicts) and `w8_P2_base_w5_Q7_t20312` (`74,774` 10D points, `0` conflicts) (`PASS`).
4. Strict break-gate & Probe 1/2 JSON consistency (`P1_max = 139,733.68`, `P2_max = 157,137.17`) (`PASS`).
5. Primal `scratch/` hygiene: `0` primal stray files (`PASS`).
