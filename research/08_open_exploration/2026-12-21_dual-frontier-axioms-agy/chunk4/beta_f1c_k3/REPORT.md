# Team `Beta-F1c-K3-Test` — Chunk 4 Report

**Program:** Beta (Species 2 — `k = 3` Kronecker-Product Closure Audit of Dynamically Shrunk-Polar `F1c`)  
**Deliverables:** [script.py](script.py) (`227.91 s`, Python 3.15, exit `0`, **zero warnings under `-W error`**) · [results.json](results.json)  
**Shrunk-Polar `F1c` Definition (`H_8 <= C_7` pulls `r_0 1_7 -> r_0 1_8`, so `r_0' = r_0` identically):**
- $D(C_7) = \operatorname{conv}(\operatorname{TH}(\overline{C_7}) \cup \{r_0 \mathbf{1}_7\})^\downarrow$, $\quad D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^T y \le 1/r_0\}$
- $D(H_8) = \operatorname{conv}(\operatorname{TH}(\overline{H_8}) \cup \{r_0 \mathbf{1}_8\})^\downarrow$, $\quad D(\overline{H_8}) = \operatorname{TH}(H_8) \cap \{y \ge 0 : \mathbf{1}_8^T y \le 1/r_0\}$
- $D(G) = \operatorname{TH}(\overline{G})$ for $G \in \{C_5, C_5^2, \overline{\mathrm{Pet}}\}$

**Reference Anchors:** $1/\vartheta(C_7) = 0.301417$, $1/\vartheta(H_8) = 0.302875$, $1/\Theta_{\mathrm{LB}}(C_7) = 0.306858$, $(\sqrt{5}-1)/4 = 0.309017$.

---

## Executive Verdict

**`F1c` SURVIVES ALL `9` TESTED `k = 3` KRONECKER PRODUCTS ACROSS `r_0 ∈ [0.3015, 0.306858]` — ZERO VIOLATIONS (`EXACT_NUMERICAL` + `PROVED` bounds).**

The sharpest `k = 3` boundary discovered is **`0.309017 = (sqrt(5) - 1) / 4`** (still **`+0.002159` above `0.306858`**):
- **`PROVED` exact non-existence of the `alpha = 23` kill pattern:** In both **`C_7^2 ⊠ Cbar_7`** (`343` verts) and **`H_8 ⊠ C_7 ⊠ Cbar_7`** (`392` verts), the unique $D_7$-canonical multiplicity vector with $\sum m = 23$ and $m_w + m_{w+2} + m_{w+4} \le 10$ is $m^* = (3,3,3,3,3,4,4)$. HiGHS **proves `Status 8: Infeasible`** for $m^*$ in both graphs (`61.48 s` and `82.63 s`), proving **$\alpha \le 22$** for both! *(Had $m^*$ existed, it would have killed shrunk `F1c` all the way down to $r_0 \le (-3 + \sqrt{13})/2 = 0.302776 < 1/\vartheta(H_8)$!)*
- **`EXACT_NUMERICAL` `P_22` ceiling:** Across all `20` $D_7$-canonical integer patterns of `sum = 22` (and continuous LP-SDP checks over the full polytope $P_{22} = \{m \ge 0 : m_w + m_{w+2} + m_{w+4} \le 10, \sum m \le 22\}$), $\max m^T y = 2/r_0 + 4$ (attained at `[2,2,2,2,2,6,6]`), giving $r_0^2 m^T y \le 2 r_0 + 4 r_0^2 = \mathbf{0.990363 < 1}$ at `r_0 = 0.306858`, crossing `1.000000` at $r_0 = \mathbf{0.309017}$.
- **Tightest genuinely new `k = 3` IS witness:** **`C_7^2 ⊠ Hbar_8`** with `m = [5,2,1,2,7,2,1,3]` (`sum = 23`, **proved feasible** in `24.87 s`, `opt_sum_y = 3.22314 < 3.258841`) achieves `h = 10.414885` (**`max_r0 = 0.309865`**), beating `C_7^2 ⊠ Petbar` (`0.310190`), `C_7^2 ⊠ C_5` (`0.310598`), `C_7 ⊠ H_8 ⊠ Hbar_8` (`0.310598`), and `C_7^3` (`0.311766`).

---

## Complete `k = 3` Product Audit Table

| Product | `|V|` | `alpha` (`status`) | `vartheta` | Worst Tested Case & Witness | `h` or `val` | `max_r0` | At `0.306858` | Tag |
|---|---:|---|---:|---|---:|---:|---:|:---:|
| **`C_7^3`** | 343 | `33` (`M33` verified; Baumert 1971) | `36.5173` | `(r_0 1)^⊗3` on `seed_C7_d3_M33` | `33.0` | `0.311766` | `0.953430` | `EXACT_NUMERICAL` |
| **`C_7^3`** | 343 | `33` | `36.5173` | `(r_0 1)^⊗2 ⊗ x_TH`, `m=[5,4,6,4,4,6,4]` | `10.146666` | `0.313934` | `0.955425` | `EXACT_NUMERICAL` |
| **`C_7^3`** | 343 | `33` | `36.5173` | `(r_0 1) ⊗ x_1 ⊗ x_2` on `M33` | `3.095162` | `0.323085` | `0.949774` | `EXACT_NUMERICAL` |
| **`C_7^2 ⊠ Cbar_7`** | 343 | **`21 ≤ α ≤ 22`** (`m*` infeasible) | `23.2237` | `P_22` bound `m=[2,2,2,2,2,6,6]` | `10.517673` | **`0.309017`** | **`0.990363`** | **`PROVED` (`α≤22`)** + `EXACT_NUMERICAL` (`P_22`) |
| **`C_7^2 ⊠ Cbar_7`** | 343 | `21 ≤ α ≤ 22` | `23.2237` | `(r_0 1) ⊗ x_TH ⊗ y` (shrunk) | `3.258836` | `> 0.306858` | `1.000000` | `EXACT_NUMERICAL` |
| **`C_7 ⊠ Cbar_7^2`** | 343 | **`14`** (`= floor(vt)`) | `14.7694` | `(r_0 1) ⊗ y_1 ⊗ y_2` (shrunk, `I_14`) | `3.258836` | `> 0.306858` | `1.000000` | **`PROVED` (`α=14`)** |
| **`C_7 ⊠ C_5^2`** | 175 | **`15`** (`HiGHS Status 7`) | `16.5883` | `(r_0 1) ⊗ z` (`script.py` `I_14` lift; `task-21` `I_15`*) | `3.196558` (`3.236068`*) | `0.312837` (`0.309017`*) | `0.980889` (`0.993013`*) | **`PROVED` (`α=15`)** |
| **`H_8 ⊠ C_7 ⊠ Cbar_7`** | 392† | **`21 ≤ α ≤ 22`** (`m*` infeasible) | `23.1119` | `P_22` bound (`K_3 ≤ α(C_7⊠H_8)=10`) | `10.517673` | **`0.309017`** | **`0.990363`** | **`PROVED` (`α≤22`)** + `EXACT_NUMERICAL` (`P_22`) |
| **`C_7^2 ⊠ C_5`** | 245 | **`23`** (`HiGHS Status 7`) | `24.6122` | `(r_0 1)^⊗2 ⊗ y`, `m=[2,2,8,2,8]` | `10.365813` | `0.310598` | `0.976058` | **`PROVED` (`α=23`)** |
| **`C_7^2 ⊠ Petbar`** | 490 | **`23`** (`HiGHS Status 7`) | `27.5173` | `(r_0 1)^⊗2 ⊗ y`, `m=[4,0,2,2,2,4,0,0,8,0]` | `10.393115` | `0.310190` | `0.978629` | **`PROVED` (`α=23`)** |
| **`C_7^2 ⊠ Hbar_8`** | 392 | `≥ 30` (`I_10 × I_3`) | `33.0207` | `(r_0 1)^⊗2 ⊗ y`, `m=[5,2,1,2,7,2,1,3]` | **`10.414885`** | **`0.309865`** | `0.980679` | `EXACT_NUMERICAL` |
| **`C_7 ⊠ H_8 ⊠ Hbar_8`** | 448 | **`30`** (`HiGHS Status 7`) | `32.8618` | `(r_0 1)^⊗2 ⊗ y`, `m=[0,2,0,8,2,2,0,8]` | `10.365813` | `0.310598` | `0.976058` | **`PROVED` (`α=30`)** |

*\* In `C_7 ⊠ C_5^2`, `script.py` directly certifies the `I_14` lift `sol_35 × {0,2}` (`h = 3.196558`, `max_r0 = 0.312837`), while the exploratory alternating MILP+SDP run (`task-21`) also reached an `I_15` witness with `h = 1 + sqrt(5) = 3.236068` (`max_r0 = 0.309017`, matching `k = 2` `C_7 ⊠ Petbar`).*  
*† Note on vertex count: `H_8 = comp(Paley(17))[S_8]` has `8` vertices, so `H_8 ⊠ C_7 ⊠ Cbar_7` has `8 × 7 × 7 = 392` vertices (the `833 = 17 × 7 × 7` figure in the prompt corresponds to full `Paley(17)bar`).*

---

## `r_0` Sweep Summary (Max Value Across All 10 Certified `k = 3` Checks)

Every witness `y ∈ D(G)` in [script.py](script.py) was directly certified via `CLARABEL` (`th_gauge <= 1 + 1e-5`, `min_y >= -1e-9`, and `sum_y <= 1/r_0 + 1e-6` when shrunk), and every IS witness was verified `0`-edge via `verify_is`.

| `r_0` | `C_7^3` (`r_0^3` / `r_0^2 x`) | `C_7^2 ⊠ Cbar_7` (`P_22`) | `C_7 ⊠ Cbar_7^2` (shr) | `C_7 ⊠ C_5^2` (`I_14`) | `C_7^2 ⊠ C_5` | `C_7^2 ⊠ Petbar` | `C_7^2 ⊠ Hbar_8` | `C_7 ⊠ H_8 ⊠ Hbar_8` | Violation? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `0.301500` | `0.9044 / 0.9224` | `0.967518` | `1.000000` | `0.963762` | `0.942275` | `0.944757` | `0.946736` | `0.942275` | NO |
| `0.302000` | `0.9089 / 0.9254` | `0.969630` | `1.000000` | `0.965360` | `0.945403` | `0.947893` | `0.949879` | `0.945403` | NO |
| `0.302500` | `0.9134 / 0.9285` | `0.971750` | `1.000000` | `0.966959` | `0.948536` | `0.951034` | `0.953027` | `0.948536` | NO |
| `0.304000` | `0.9271 / 0.9377` | `0.978159` | `1.000000` | `0.971754` | `0.957967` | `0.960490` | `0.962502` | `0.957967` | NO |
| `0.306000` | `0.9455 / 0.9501` | `0.986819` | `1.000000` | `0.978147` | `0.970613` | `0.973169` | `0.975208` | `0.970613` | NO |
| `0.306858` | `0.9534 / 0.9554` | **`0.990363`** | `1.000000` | `0.980889` | `0.976058` | `0.978629` | `0.980679` | `0.976058` | NO |

---

## Key Structural Findings & Open Questions

1. **Why `C_7^2 ⊠ Cbar_7` and `H_8 ⊠ C_7 ⊠ Cbar_7` stop at `alpha <= 22`:**  
   Every maximal `K_3` clique of $\overline{C_7}$ enforces $m_w + m_{w+2} + m_{w+4} \le \alpha(C_7^2) = \alpha(C_7 \boxtimes H_8) = 10$, capping $\sum m \le \lfloor 70/3 \rfloor = 23$. The **unique** $D_7$-canonical pattern attaining `sum = 23` is $m^* = (3,3,3,3,3,4,4)$, which forces **6 of the 7 `K_3` slices to be exact size-`10` independent sets simultaneously** — and HiGHS proves this system infeasible in both graphs.
2. **Coordinate-indexing warning for self-complementary `C_5`:**  
   As in Chunk 3, $D(C_5) = \operatorname{TH}(\overline{C_5})$ requires passing `adj_comp(C_5)` (not `C_5` directly) to `CLARABEL`; mixing coordinates changes `h([4,5,4,5,5])` between `10.344701` (exact) and `10.441814` (wrong indexing). All entries in [script.py](script.py) and [results.json](results.json) use `adj_comp(A_factor)`.
3. **What remains `OPEN`:**  
   - Exact integer value `alpha(C_7^2 ⊠ Cbar_7) ∈ {21, 22}`, `alpha(H_8 ⊠ C_7 ⊠ Cbar_7) ∈ {21, 22}`, and `alpha(C_7^2 ⊠ Hbar_8) ≥ 30` (note: even `alpha = 22` cannot beat `r_0 = 0.309017` on the `Cbar_7` products).
   - Rigorous optimality proofs for the **weighted** `h`-maximization problems on `C_7^2 ⊠ Hbar_8`, `C_7^2 ⊠ Petbar`, `C_7^2 ⊠ C_5`, and `C_7 ⊠ H_8 ⊠ Hbar_8` (all current winners are verified feasible IS witnesses = valid lower bounds on `h`, i.e., valid upper bounds on `max_r0`, though none hit provable MILP optimality within the 15–20 s alternating budget).
   - **Higher powers `k >= 4`:** The first non-trivial **`C_7^{k-1} ⊠ Cbar_7`** pinch below `0.306858` requires $\alpha(C_7^{k-1} \boxtimes \overline{C_7}) > 7 \cdot \Theta_{\mathrm{LB}}(C_7)^{k-2}$ (e.g. `alpha(C_7^3 ⊠ Cbar_7) >= 75` for `k = 4`, since `7 * 3.258841^2 = 74.34`), or a sharper **`C_7^{k-1} ⊠ Hbar_8`** / **`C_7^{k-1} ⊠ Petbar`** witness. Note that even if `F1c` survives `k = 3`, its all-`k` soundness on $C_7^{\boxtimes k}$ remains equivalent to $\Theta(C_7) \le 1/r_0$.
