# Team `Beta-F1c-K4-Pinch` — Chunk 5 Report

**Program:** Beta (Species 2 — `k = 4` Kronecker-Product Pinch Hunt Against Dynamically Shrunk-Polar `F1c`)  
**Deliverables:** [script.py](script.py) (`5.30 s`, Python 3.15, exit `0`, **zero warnings under `-W error`**) · [results.json](results.json) · C++20 sources (`k4_search.cpp`, `k4_minconf.cpp`, `z2_sa.cpp`, `z2_custom.cpp`; **zero compiled binaries**, zero `__pycache__`)  
**Shrunk-Polar `F1c` Definition (`H_8 <= C_7` via `[0,4,6,3,1,5,5,2]` gives `r_0'(H_8) = r_0`):**
- $D(C_7) = \operatorname{conv}(\operatorname{TH}(\overline{C_7}) \cup \{r_0 \mathbf{1}_7\})^\downarrow$, $\quad D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^T y \le 1/r_0\}$
- $D(H_8) = \operatorname{conv}(\operatorname{TH}(\overline{H_8}) \cup \{r_0 \mathbf{1}_8\})^\downarrow$, $\quad D(\overline{H_8}) = \operatorname{TH}(H_8) \cap \{y \ge 0 : \mathbf{1}_8^T y \le 1/r_0\}$
- $D(G) = \operatorname{TH}(\overline{G})$ for $G \in \{C_5, C_5^2\}$

**Reference Anchors:** $1/\vartheta(C_7) = 0.301417$, $1/\vartheta(H_8) = 0.302875$, $1/\Theta_{\mathrm{LB}}(C_7) = 0.306858$, `k = 3` best witness `C_7^2 ⊠ Hbar_8` (`0.309865`) and `P_22` bound (`0.309017`).

---

## Executive Verdict

**`F1c` SURVIVES ALL `5` TESTED `k = 4` KRONECKER PRODUCTS ACROSS `r_0 ∈ [0.3015, 0.306858]` — ZERO VIOLATIONS (`EXACT_NUMERICAL` + `PROVED` bounds).**

Key `k = 4` discoveries (every witness verified `0` edges in the exact strong product and every dual vector `y ∈ D(G)` certified by `CLARABEL` with `th_gauge <= 1 + 1e-5`, `min_y >= -1e-9`, `sum_y <= 1/r_0 + 1e-6`):
1. **First strict break above the trivial `7 · α(C_7^{k-2})` diagonal lift (`EXACT_NUMERICAL`):** On **`C_7^3 ⊠ Cbar_7`** (`2,401` verts), `Z_2`-involution quotient SA under $(a,b,c,w) \mapsto (a,b,-c,4-w)$ (`882` orbits) found **`|I| = 71 > 7 · 10 = 70`**, with **`m = [9,8,9,8,9,14,14]`** (`K_3` sums `[27,30,32,31,31,32,30]`, **not** tight at `33`!), giving **`h(0.306858) = 33.627315`**, **`r_0^3 h = 0.971638`**, exact crossing **`max_r0 = 0.310429`** (and **`m = [3,2,2,2,3,28,28]`**, `|I| = 68`, crosses at **`0.310412`**; both strictly beat `I_10 × J_7` (`0.316228`) and `I_33 × {5,6}` (`0.311766`)).
2. **Tightest certified `k = 4` witness overall (`EXACT_NUMERICAL`):** **`C_7^3 ⊠ C_5`** (`1,715` verts) with **`m = [3,3,30,3,30]`** (`|I| = 69`, `Z_2`-symmetric under $(a,b,c,w) \mapsto (a,-b,-c,1-w)$, all four `C_5`-edge unions are exact `33`-IS of `C_7^3`) achieves **`h = 33.527625`** (**`max_r0 = 0.310122`**, `lhs(0.306858) = 0.968758`).
3. **New `C_7^3 ⊠ Hbar_8` record (`EXACT_NUMERICAL`):** Using the unique involution of `Aut(H_8)` (`(3,2,1,0,7,6,5,4)`, `|Aut(H_8)| = 2`), **`m = [15,15,15,15,3,2,2,3]`** (`|I| = 70`, `sum_y = 3.2306 < 3.2588`) achieves **`h(0.306858) = 33.419977`**, **`r_0^3 h = 0.965647`**, exact crossing **`max_r0 = 0.310465`**.
4. **Exact `C_7^2 ⊠ Cbar_7^2` determination (`PROVED`):** $\alpha(C_7^2 \boxtimes \overline{C_7}^2) = 49 = \vartheta(C_7)^2 \vartheta(\overline{C_7})^2$; explicit `I_7 × I_7` achieves `r_0^2 y_1^T M y_2 = 1.000000` identically across the full `r_0` sweep (and alternating bilinear SDP+SA found no violation).
5. **Exact `5`-chain residual table on `C_7^3 ⊠ Cbar_7` (`PROVED` for fixed `x_0 = 4`, `T ⊆ I_10`):** Across all `959/967` solved `C(10, a)` subsets (`a = 3..9`, `0` timeouts for `a >= 4`), `a = 5` attains **`max s_5 = s_6 = 22`** (`m = [5,5,5,5,5,22,22]`, `|I| = 69`, `h(0.306858) = 33.294182`, `max_r0 = 0.311625`), and `a = 8` attains `s_5 = 15` (`|I| = 70`).

*Note on `r_0`-dependent crossing order:* Because $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{\mathbf{1}_7^T y \le 1/r_0\}$ expands as $r_0$ decreases, ranking flips between `r_0 = 0.306858` and the crossing root `r_0^3 h(r_0) = 1`: e.g. `[9,8,9,8,9,14,14]` (`0.971638` at `0.306858`, crossing `0.310429`) vs `[3,2,2,2,3,28,28]` (`0.967353` at `0.306858`, crossing `0.310412`). In an additional `4s` `z2_sa` sweep (`task-159`), `m=[2,2,2,2,2,29,29]` (`|I|=68`, not embedded in `script.py`) also reached exact crossing `0.310381`.

---

## Certified `k = 4` Product Audit Table

| Product | `\|V\|` | `alpha` (`status`) | `vartheta` | Best Certified Witness(es) | `\|I\|` | `h(0.306858)` | `lhs(0.306858)` | Exact `max_r0` | Tag |
|---|---:|---|---:|---|---:|---:|---:|---:|:---:|
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[9,8,9,8,9,14,14]` (`Z_2 (1,1,-1)`) | 71 | **`33.627315`** | **`0.971638`** | `0.310429` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[3,2,2,2,3,28,28]` (`Z_2 (1,1,-1)`) | 68 | `33.479015` | `0.967353` | **`0.310412`** | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[6,6,6,6,6,20,20]` (`Z_2 (1,1,-1)`) | 70 | `33.553018` | `0.969491` | `0.310814` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[9,9,9,9,9,13,13]` (`Z_2 (1,1,-1)`) | 71 | `33.329527` | `0.963034` | `0.312356` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[5,5,5,5,5,22,22]` (`5`-chain, `HiGHS st=0`) | 69 | `33.294182` | `0.962012` | `0.311625` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `m=[1,1,1,1,1,31,31]` (`k4_search`) | 67 | `33.258836` | `0.960991` | `0.311093` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Cbar_7`** | 2,401 | `71 ≤ α ≤ 77` | `77.0484` | `I_10 × J_7` (baseline lift) | 70 | `32.588363` | `0.941618` | `0.316228` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Hbar_8`** | 2,744 | `≥ 99` (`I_33 × I_3`) | `109.552` | `m=[15,15,15,15,3,2,2,3]` (`Aut(H_8) Z_2`) | 70 | **`33.419977`** | **`0.965647`** | **`0.310465`** | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Hbar_8`** | 2,744 | `≥ 99` | `109.552` | `m=[31,1,16,1,16,1,0,1]` (`k4_search`) | 67 | `33.236068` | `0.960333` | `0.311093` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ Hbar_8`** | 2,744 | `≥ 99` | `109.552` | `I_99` (`m=[0,14,19,0,0,33,33,0]`) | 99 | `33.000000` | `0.953512` | `0.311766` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | 1,715 | `≥ 73` | `81.6552` | `m=[3,3,30,3,30]` (`Z_2 (1,-1,-1)`) | 69 | **`33.527625`** | **`0.968758`** | **`0.310122`** | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | 1,715 | `≥ 73` | `81.6552` | `m=[7,7,25,7,25]` (`Z_2 (1,1,-1)`) | 71 | `33.290846` | `0.961916` | `0.310855` | `EXACT_NUMERICAL` |
| **`C_7^3 ⊠ C_5`** | 1,715 | `≥ 73` | `81.6552` | `I_73` (`m=[16,14,14,15,14]`) | 73 | `32.692421` | `0.944625` | `0.312741` | `EXACT_NUMERICAL` |
| **`C_7^2 ⊠ Cbar_7^2`** | 2,401 | **`49`** (`= vt`) | `49.0000` | `I_7 × I_7` (shrunk exact) | 49 | `10.620396` | `1.000000` | `> 0.306858` | **`PROVED` (`α=49`)** |
| **`C_7^2 ⊠ C_5^2`** | 1,225 | `≥ 50` (`I_10 × I_5`) | `55.0346` | `I_22 × {2,4}` (lifted `k=3`) | 44 | `10.365813` | `0.976064` | `0.310598` | `EXACT_NUMERICAL` |

---

## Asymptotic `C_7^{k-1} ⊠ Cbar_7` Theorem & `k = 4` Kill Thresholds

**Theorem (`PROVED`):** For every $k \ge 2$, since $J_7 = \{(i,i) : i \in \mathbb{Z}_7\}$ is an independent set of size $7$ in $C_7 \boxtimes \overline{C_7}$, taking $I_{k-2} \times J_7$ gives $\alpha(C_7^{\boxtimes (k-1)} \boxtimes \overline{C_7}) \ge 7\,\alpha(C_7^{\boxtimes (k-2)})$. Evaluating shrunk-polar `F1c` at $(r_0 \mathbf{1}_7)^{\otimes (k-1)} \otimes y_{\mathrm{flat}}$ with $y_{\mathrm{flat}} = \frac{1}{7 r_0} \mathbf{1}_7 \in D(\overline{C_7})$ (valid whenever $r_0 \ge 1/\vartheta(C_7) = 0.301417$) yields:
$$r_0^{k-2} \cdot \frac{\alpha(C_7^{\boxtimes (k-1)} \boxtimes \overline{C_7})}{7} \le 1 \implies r_0 \le \left(\frac{7}{\alpha(C_7^{\boxtimes (k-1)} \boxtimes \overline{C_7})}\right)^{1/(k-2)} \le \alpha(C_7^{\boxtimes (k-2)})^{-1/(k-2)} \xrightarrow{k \to \infty} \frac{1}{\Theta(C_7)}.$$

- **Progression vs. diagonal lift `7 · α(C_7^{k-2})`:** `k = 1`: `2` · `k = 2`: `7 (= 7·1)` · `k = 3`: `21..22` (lift `7·3 = 21`) · **`k = 4`: `71..77` (strictly beats lift `7·10 = 70`!)**.
- **Exact counterfactual `k = 4` kill thresholds on `C_7^3 ⊠ Cbar_7` (`EXACT_NUMERICAL`):**

| Counterfactual Pattern | `sum` | `h(0.306858)` | `r_0^3 h(0.306858)` | Exact Crossing `r_0` | Flat Bound `sqrt(7/sum)` |
|---|---:|---:|---:|---:|---:|
| `[7,7,7,7,7,19,19]` (`a=7`) | 73 | `34.811885` | **`1.005861`** | **`0.306094`** | `0.309662` |
| `[8,8,8,8,8,17,17]` (`a=8`) | 74 | `35.070726` | **`1.013340`** | **`0.305060`** | `0.307562` |
| `[10,10,11,11,11,11,11]` | 75 | `35.150833` | **`1.015655`** | **`0.304773`** | `0.305505` |
| `[9,9,9,9,9,15,15]` (`a=9`) | 75 | `35.329567` | **`1.020819`** | **`0.303961`** | `0.305505` |
| `[10,11,11,11,11,11,11]` | 76 | `35.574392` | **`1.027893`** | **`0.303019`** | `0.303488` |
| `[11,11,11,11,11,11,11]` | 77 | `35.847248` | **`1.035777`** | **`0.301511`** | `0.301511` |

*(For `C_7^3 ⊠ Cbar_7`, all 13 orbit-independent `Z_7` shift quotients of size `343` topped out at `α = 10` (`|I| = 70`) under ARW-ILS.)*

---

## What Remains `OPEN`

1. **Gap between our certified `k = 4` witnesses and `0.306858`:** All 5 products remain safe (`max lhs = 0.976064` on `C_7^2 ⊠ C_5^2`, `0.971638` on `C_7^3 ⊠ Cbar_7`, `0.968758` on `C_7^3 ⊠ C_5`, `0.965647` on `C_7^3 ⊠ Hbar_8`; exact `max_r0 = 0.310122`, still `+0.003264` above `0.306858` and `+0.001105` above `k = 3`'s `P_22` bound `0.309017`).
2. **Exact integer values** `alpha(C_7^3 ⊠ Cbar_7) ∈ {71..77}` (and whether `[9,8,9,8,9,14,14]` extends to `[9,9,9,9,9,15,15]` or `[7,7,7,7,7,19,19]`), `alpha(C_7^3 ⊠ Hbar_8) >= 99` (and whether `[15,15,15,15,3,2,2,3]` extends to `[13,13,13,13,7,7,7,7]`, which gives `r_0^3 h = 1.004872`), `alpha(C_7^3 ⊠ C_5) >= 73` (and whether `[3,3,30,3,30]` extends to `[9,9,24,9,24]`), and `alpha(C_7^2 ⊠ C_5^2) >= 50`.
3. **Proved MILP optimality / non-existence** for `k = 4` kill patterns (`73..77` on `C_7^3 ⊠ Cbar_7`) remains `OPEN`; all `k = 4` witness values reported here are certified feasible IS lower bounds on `h` (hence valid upper bounds on `max_r0`), **not** proved optima.
4. **Why `k >= 5` or larger MILP solvers are the next lever:** `Z_2`-quotient reduction halved `C_7^3 ⊠ Cbar_7` to `882` orbits and immediately broke `70 -> 71`. Larger-scale branch-and-bound / SAT on the `882`-orbit `Z_2` quotient targeting `m = [9,9,9,9,9,15,15]` or `[7,7,7,7,7,19,19]` (and `C_7^3 ⊠ C_5` targeting `[9,9,24,9,24]`) is the sharpest open finite-`k` kill shot against `F1c`.
