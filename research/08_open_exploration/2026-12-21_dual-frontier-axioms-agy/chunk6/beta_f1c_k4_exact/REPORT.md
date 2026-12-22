# Team `Beta-F1c-K4-Z2-Exact` — Chunk 6 Report

**Program:** Beta (Exact `HiGHS` MILP / Fiber-Cut LP + `CLARABEL` Audit of Shrunk-Polar `F1c` on `Z_2` Quotients of `C_7^3 ⊠ Cbar_7` and `C_7^3 ⊠ C_5`)  
**Deliverables:** [script.py](script.py) (`36.94 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json) · zero `__pycache__`, zero compiled binaries  
**Shrunk-Polar `F1c` Definition (`H_8 <= C_7 => r_0' = r_0`):**
- $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^T y \le 1/r_0\}$, evaluated at $r_0 = 1/\Theta_{\mathrm{LB}}(C_7) = 0.3068575838$
- $D(C_5) = \operatorname{TH}(\overline{C_5})$

---

## Executive Verdict

**Zero `F1c` violations found across all tested `Z_2` quotients of `C_7^3 ⊠ Cbar_7` and `C_7^3 ⊠ C_5`.** On the primary `882`-orbit `Z_2` quotient of `C_7^3 ⊠ Cbar_7`, strong-product fiber cuts + exact `I_{10}` classification of `C_7^2` **prove** two of the three counterfactual kill vectors (`[9,9,9,9,9,15,15]` and `[8,8,8,8,8,17,17]`) **infeasible**, tighten the exact maximum size to **`71 ≤ max |I| ≤ 73`**, prove Chunk 5's `[9,9,9,9,9,13,13]` optimal for `a = 9`, and eliminate **`18` of the `23`** `sum = 73` `Z_2`-symmetric `F1c` violators (including `[9,8,9,8,9,15,15]`). Only **`5`** `sum = 73` patterns on `cb7 (1,1,-1)` — led by `[7,7,7,7,7,19,19]` (`lhs = 1.005861`) — remain `OPEN`.

---

## 1. Auxiliary Exact Theorems (`PROVED` in [script.py](script.py))

- **Small strong-product independence numbers (exact `HiGHS`):**
  $\alpha(C_7 \boxtimes \overline{C_7}) = 7$, $\alpha(C_7 \boxtimes C_5) = 7$, $\alpha(C_7^2 \boxtimes C_5) = 23$, $\alpha(C_7 \boxtimes \overline{C_7}[\{0,1,2,3,4\}]) = 6$, $\alpha(C_7 \boxtimes C_5[\{0,1,2,3\}]) = 6$.
  (In an auxiliary LP probe, $\alpha(C_7^2 \boxtimes \overline{C_7}[\{0,1,2,3,4\}]) \le 20$.)
- **Complete classification of `10`-IS of `C_7^2` (exact bitset DFS):**
  Exactly **`200`** maximum independent sets contain $(0,0)$ (**`980`** total), forming exactly **`3` `Aut(C_7^2)`-orbits**:
  - Orbit `0`: `[0, 2, 11, 14, 16, 25, 29, 34, 38, 47]`
  - Orbit `1`: `[0, 2, 11, 14, 23, 25, 34, 36, 38, 47]`
  - Orbit `2`: `[0, 2, 11, 15, 20, 24, 28, 33, 37, 46]`
- **Valid fiber cuts for both products:** Lifting maximal cliques `(2×2×2 cube) × K_r` ($\le 1$, verified to cover every quotient edge), `(2×7×7) × K_r` ($\le \alpha(C_7^2) = 10$), and `(7×7×7) × K_r` ($\le \alpha(C_7^3) = 33$). For `cb7 (1,1,-1)`, adding the `(2×7×7)×K_3 ≤ 10` cuts drops the LP relaxation from **`93.916667`** (cliques only) to **`77.000000`** (`+ K_3 ≤ 33`) to **`74.000000`**.

---

## 2. Exact `Z_2` Orbit Decompositions & Fiber-Cut LP Bounds (`PROVED`)

Every involution satisfies `n_size1 + 2*(n_size2 + n_self_conf) = |V|` (`2,401` for `C_7^3 ⊠ Cbar_7`, `1,715` for `C_7^3 ⊠ C_5`), with `w -> (4-w) mod 7` (`Cbar_7`) or `w -> (1-w) mod 5` (`C_5`).

| Product | Signs `(a,b,c)` | `swap_ab` | `n_orb` | `sz=1` | `sz=2` | `self-conf` | `\|E_Q\|` | `clq` | `cuts` | Fiber-Cut LP `max \|I\|` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_7^3 ⊠ Cbar_7` | `(1, 1, 1)` | 0 | 686 | 343 | 343 | 686 | 18,179 | 1,029 | 1,095 | `66.000000` |
| **`C_7^3 ⊠ Cbar_7`** | **`(1, 1, -1)`** | **0** | **882** | **49** | **833** | **343** | **41,895** | **1,078** | **1,160** | **`74.000000`** |
| `C_7^3 ⊠ Cbar_7` | `(1, 1, 1)` | 1 | 882 | 49 | 833 | 343 | 44,394 | 1,176 | 1,257 | `77.000000` |
| `C_7^3 ⊠ Cbar_7` | `(1, -1, -1)` | 0 | 1,050 | 7 | 1,043 | 154 | 60,648 | 1,183 | 1,265 | `77.000000` |
| `C_7^3 ⊠ Cbar_7` | `(1, 1, -1)` | 1 | 1,050 | 7 | 1,043 | 154 | 61,845 | 1,183 | 1,261 | `77.000000` |
| `C_7^3 ⊠ Cbar_7` | `(-1, -1, -1)` | 0 | 1,134 | 1 | 1,133 | 67 | 71,100 | 1,198 | 1,277 | `77.000000` |
| `C_7^3 ⊠ C_5` | `(1, 1, 1)` | 0 | 686 | 343 | 343 | 343 | 18,179 | 686 | 730 | `66.000000` |
| `C_7^3 ⊠ C_5` | `(1, 1, -1)` | 0 | 686 | 49 | 637 | 196 | 20,825 | 784 | 845 | `76.000000` |
| `C_7^3 ⊠ C_5` | `(1, 1, 1)` | 1 | 686 | 49 | 637 | 196 | 21,560 | 833 | 892 | `80.700000` |
| **`C_7^3 ⊠ C_5`** | **`(1, -1, -1)`** | **0** | **770** | **7** | **763** | **91** | **27,188** | **847** | **907** | **`82.500000`** |
| `C_7^3 ⊠ C_5` | `(1, 1, -1)` | 1 | 770 | 7 | 763 | 91 | 27,573 | 847 | 903 | `82.500000` |
| `C_7^3 ⊠ C_5` | `(-1, -1, -1)` | 0 | 818 | 1 | 817 | 40 | 30,938 | 856 | 913 | `82.500000` |

*Structural note:* In `cb7 (1,1,-1)`, `c = 0` self-conflicts for all `w ∈ {0,1,3,4}` and `c ∈ {3,4}` self-conflicts for all `w ∈ {0,1,2,3,4}`. That coordinate alignment is why `(2×7×7)×K_3 ≤ 10` forces `2 m_0 + m_2 ≤ 30` and cuts the LP to `74.0` (whereas `swap_ab = 1` kills the diagonal `a = b`, leaving the LP at `77.0`).

---

## 3. `C_7^3 ⊠ Cbar_7` — Exact `882`-Orbit Checks `1A`, `1B`, `1C`

### Check 1A & 1B (`cb7 (1,1,-1)`, `n = 882`)

| Target | `sum` | Crossing `r_0` | Status | Proof / Evidence |
|---|---:|---:|:---:|---|
| **`[9,9,9,9,9,15,15]`** | 75 | `0.303961` | **`REFUTED` (`PROVED`)** | `LP max \|I\| = 74.0 < 75`; for `a=9`, `LP max m_5 = 13.5` (proving **`[9,9,9,9,9,13,13]` optimal for `a=9`**); `HiGHS` status `2` in `0.244 s`. |
| **`[8,8,8,8,8,17,17]`** | 74 | `0.305060` | **`REFUTED` (`PROVED`)** | LP uniquely forces `x_5(3,4) = 10`, so `S_5(3) ∪ S_5(4)` is a `10`-IS of `C_7^2` (commutes with `Aut(C_7^2)`; `τ: c -> -c` gives `\|S_5(3)\| ≥ 5`). All **`3`** `I_{10}` orbits give `HiGHS` status `2` in **`0.267 s`, `0.249 s`, `0.193 s`**. |
| **`[7,7,7,7,7,19,19]`** | 73 | `0.306094` | `OPEN` | Parity forces `x_2(0) ∈ {1, 3}` (since `m_2 = x_2(0) + 2 A_2 = 7` is odd). Case `1` (`x_2(0)=1, A_2=3`): `S_{0,2,4}(1,2) = I_{10}`; all 3 orbits timed out (`30 s`). Case `2` (`x_2(0)=3, A_2=2`): LP forces `x_5(0) ∈ [3,4], x_5(3,4) ∈ [9,10], a_5, a_6 ∈ [2,3]`, leaving 3 non-isomorphic sub-tuples `(4,10,3,2), (3,10,3,3), (4,9,3,3)`; all timed out (`25 s/orb`). |
| **`max \|I\|` on `n = 882`** | — | — | **`71 ≤ α_Z2 ≤ 73` (`PROVED`)** | Lower bound `71` from certified `0`-edge `[9,8,9,8,9,14,14]` and `[9,9,9,9,9,13,13]`. Upper bound `73` follows from `LP = 74.0` uniquely forcing `m = [8,8,8,8,8,17,17]` and `x_5(3,4) = 10`, refuted above. |

### Check 1C — Exhaustive `sum ≤ 73` Violator Classification & Dual LP Bounds (`cb7 (1,1,-1)`)

Every `Z_2`-symmetric `m = [m_0, m_1, m_2, m_1, m_0, m_5, m_5]` on `cb7 (1,1,-1)` obeys `2 m_0 + m_2 ≤ 30`, `2 m_1 + m_5 ≤ 33`, `m_0 + m_2 + m_5 ≤ 33`, `m_0 + m_1 + m_5 ≤ 33`, and `sum ≤ 73` (`PROVED`):
- **All `84` `sum = 72` vectors (no `m_5` cutoff):** **Zero violators** at `r_0 = 0.306858`; worst is **`[6,6,6,6,6,21,21]`** with `h = 34.553046`, **`lhs = 0.998382 < 1.0`** (diagonal `[a,a,a,a,a,33-2a,33-2a]` rises linearly at `+0.007479` per step from `0.953508` at `a=0` to `0.998382` at `a=6`, crossing `1.0` at `a=7`).
- **All `sum = 73` vectors with `r_0^3 h(0.306858) ≥ 1.0`: `23` total:**
  - **`15` `PROVED_INFEASIBLE_LP`:** `[10,10,7,10,10,13,13]`, `[11,11,7,11,11,11,11]`, `[7,9,11,9,7,15,15]`, `[9,7,7,7,9,17,17]`, `[7,10,13,10,7,13,13]`, `[10,7,7,7,10,16,16]`, `[7,11,15,11,7,11,11]`, `[11,7,7,7,11,15,15]`, `[9,10,9,10,9,13,13]`, `[8,10,11,10,8,13,13]`, `[10,11,9,11,10,11,11]`, **`[9,8,9,8,9,15,15]`** (so Chunk 5's `[9,8,9,8,9,14,14]` cannot extend by `+1` in `S_5, S_6`!), `[10,9,7,9,10,14,14]`, `[8,11,13,11,8,11,11]`, `[8,9,11,9,8,14,14]`.
  - **`3` `PROVED_INFEASIBLE_MILP_I10` (all 3 `I_{10}` orbits refuted via forced `x_5(3,4) = 10`):**
    `[9,9,7,9,9,15,15]` (`lhs = 1.004728`), `[8,9,9,9,8,15,15]` (`1.002231`), `[9,8,7,8,9,16,16]` (`1.001524`).
  - **`5` `OPEN_LP_FEASIBLE`:**
    `[7,7,7,7,7,19,19]` (`1.005861`), `[8,8,7,8,8,17,17]` (`1.005222`), `[7,8,9,8,7,17,17]` (`1.004880`; exploratory run proved `S_{0,2,4}(1,2) = I_{10}` orbit `1` infeasible in `19.6 s`), `[8,7,7,7,8,18,18]` (`1.004822`), `[8,8,9,8,8,16,16]` (`1.001594`; forced `x_5(3,4)=10, x_2(0)=5, x_5(0)=2, a_2=a_5=a_6=2`).

- **Sharp `CLARABEL` extreme-point LP upper bounds on `cb7 (1,1,-1)` with proved `|I| ≤ 73` cut (`PROVED`):**

| Weight `y* ∈ D(Cbar_7)` | `th_gauge` | `sum_y` | `LP max y*^T m` | `r_0^3 * LP` | LP Argmax `m` |
|---|---:|---:|---:|---:|---|
| `y_flat` | `0.982268726` | `3.25884076` | `33.985054` | **`0.981971`** (`< 1`!) | `[8,8,9,8,8,16,16]` |
| `y([9,8,9,8,9,14,14])` | `1.000000021` | `3.25884075` | `34.744466` | `1.003913` | `[7,7,7,7,7,19,19]` |
| `y([3,2,2,2,3,28,28])` | `1.000000009` | `3.25884071` | `34.810886` | `1.005832` | `[7,7,7,7,7,19,19]` |
| `y([2,2,2,2,2,29,29])` | `0.999999999` | `3.25884074` | `34.811885` | `1.005861` | `[7,7,7,7,7,19,19]` |
| `y([7,7,7,7,7,19,19])` | `1.000000001` | `3.25884076` | `34.811885` | `1.005861` | `[7,7,7,7,7,19,19]` |

---

## 4. `C_7^3 ⊠ C_5` — Exact `Z_2` Quotients & `TH(Cbar_5)` Thresholds

- **Exact `TH(Cbar_5)` kill thresholds for tight-`K_2` vectors `[a, a, 33-a, a, 33-a]` (`EXACT_NUMERICAL`):**
  `a=3`: `h=33.527625` (`max_r0 = 0.310122`, certified!) · `a=5`: `33.897325` (`0.308990`, beats `k=3` `P_22`) · `a=7`: `34.287049` (`0.307815`) · `a=8`: `34.491680` (`0.307205`) · **`a=9` (`[9,9,24,9,24]`): `34.704509` (`lhs = 1.002759`, `max_r0 = 0.306576 < 0.306858`)**.
- **Fiber-cut LP dual bounds on `C_7^3 ⊠ C_5` (`PROVED`):**
  - `c5 (1,-1,-1)` (`n = 770`): `y_flat` LP = `36.895122` (`lhs = 1.066055`), `y([3,3,30,3,30])` = `35.968012` (`1.039267`), `y([9,9,24,9,24])` = `36.335421` (`1.049883`).
  - `c5 (1,1,-1)` (`n = 686`): `y_flat` LP = `33.988233` (**`lhs = 0.982063 < 1`!**), `y([3,3,30,3,30])` = `34.793011` (`1.005316`), `y([9,9,24,9,24])` = `34.921964` (`1.009042`).
- **Time-limited `HiGHS` probes (`25 s` limit, `OPEN`):**
  - `c5 (1,1,-1)` (`n = 686`): primal `|I| = 66`, dual bound `76.0`; `[9,9,24,9,24]` timed out.
  - `c5 (1,-1,-1)` (`n = 770`): primal `|I| = 62`, dual bound `82.0`; `[9,9,24,9,24]` timed out.

---

## 5. Certified Full-Graph `0`-Edge Witnesses (`CLARABEL` `th_gauge ≤ 1 + 1e-6`, `sum_y ≤ 1/r_0 + 1e-6`)

| Product | Quotient Source | `m` | `\|I\|` | `h(0.306858)` | `lhs(0.306858)` | Exact `max_r0` | Tag |
|---|---|---|---:|---:|---:|---:|:---:|
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,-1) n=882` | `[9,8,9,8,9,14,14]` | 71 | **`33.627337`** | **`0.971635`** | `0.310429` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,-1) n=882` | `[9,9,9,9,9,13,13]` | 71 | `33.329567` | `0.963031` | `0.312356` | **`PROVED` opt (`a=9`)** |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,-1) n=882` | `[7,7,6,7,7,18,18]` | 70 | `33.530568` | `0.968839` | `0.310819` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,-1) n=882` | `[3,2,2,2,3,28,28]` | 68 | `33.479018` | `0.967349` | `0.310412` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (-1,-1,-1) n=1134` | `[2,2,2,2,2,29,29]` | 68 | `33.517682` | `0.968466` | **`0.310381`** | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,-1,-1) n=1050` | `[1,1,1,1,1,31,31]` | 67 | `33.258841` | `0.960987` | `0.311093` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,1) sw n=882` | `[0,0,0,0,0,33,33]` | 66 | `33.000000` | `0.953508` | `0.311766` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | `cb7 (1,1,1) sw n=882` | `[6,3,3,3,6,23,23]` | 67 | `32.676595` | `0.944164` | `0.313110` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,-1,-1) n=770` | `[3,3,30,3,30]` | 69 | **`33.527625`** | **`0.968754`** | **`0.310122`** | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,-1,-1) n=770` | `[2,2,31,2,31]` | 68 | `33.348632` | `0.963582` | `0.310676` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,-1,-1) n=770` | `[15,15,14,15,14]` | 73 | `32.660497` | `0.943699` | `0.312842` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,1,-1) n=686` | `[10,10,20,12,20]` | 72 | `33.165235` | `0.958283` | `0.311247` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,1,-1) n=686` | `[1,1,32,1,32]` | 67 | `33.172887` | `0.958504` | `0.311223` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (1,1,1) sw n=686` | `[2,2,31,2,31]` | 68 | `33.348632` | `0.963582` | `0.310676` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | `c5 (-1,-1,-1) n=818` | `[6,6,26,6,26]` | 70 | `33.091774` | `0.956160` | `0.311477` | `EXACT_NUMERICAL` |

---

## 6. What Remains `OPEN`

1. **The `5` unrefuted `sum = 73` patterns on `cb7 (1,1,-1)`:** `[7,7,7,7,7,19,19]`, `[8,8,7,8,8,17,17]`, `[7,8,9,8,7,17,17]`, `[8,7,7,7,8,18,18]`, and `[8,8,9,8,8,16,16]`. Refuting these 5 patterns closes **every** `Z_2`-symmetric `F1c` attack on the `882`-orbit quotient `cb7 (1,1,-1)` (together with a quick check on `sum ≤ 71` non-diagonal vectors; `[5,5,5,5,5,23,23]` is `0.990903`).
2. **Exact maxima on the larger `Z_2` quotients:** `cb7 (-1,-1,-1)` (`n=1,134`, `LP=77.0`), `cb7 (1,-1,-1)` (`n=1,050`, `LP=77.0`), `cb7 (1,1,1) sw` (`n=882`, `LP=77.0`), and all `C_7^3 ⊠ C_5` quotients (`n=686..818`, especially `[5,5,28,5,28]` and `[9,9,24,9,24]` on `c5 (1,-1,-1)` and `c5 (1,1,-1)`).
