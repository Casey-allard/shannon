# Team `Beta-F1c-K4-Close-Final5` — Chunk 7 Report

**Program:** Beta (Exact `HiGHS` MILP / `Aut(C_7^2)`-Orbit Slab Disjunctions + `CLARABEL` Exhaustive Audit of Shrunk-Polar `F1c` at `k = 4`)  
**Deliverables:** [script.py](script.py) (`23.69 s`, Python 3.15, exit `0`, **zero warnings under `-B -W error`**) · [results.json](results.json) · [sa_c5_9924924.cpp](sa_c5_9924924.cpp) · zero `__pycache__`, zero compiled binaries  
**Shrunk-Polar `F1c` Definition (`H_8 <= C_7 => r_0' = r_0`):**
- $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^T y \le 1/r_0\}$ at $r_0 = 1/\Theta_{\mathrm{LB}}(C_7) = 0.3068575838$
- $D(C_5) = \operatorname{TH}(\overline{C_5})$

---

## Executive Verdict

**Both primary `k = 4` `Z_2` quotients are completely closed with zero `F1c` violations (`18,001` exact `status = 2` receipts, `0` timeouts, `0` feasible solutions):**

1. **`C_7^3 ⊠ Cbar_7` (`cb7 (1,1,-1)`, `n = 882` orbits) — `PROVED` CLOSED:**  
   All **`5`** remaining `OPEN` `sum = 73` violators from Chunk 6 are **`PROVED INFEASIBLE`** (`5,330 / 5,330` `HiGHS` `status = 2` receipts). Together with Chunk 6 (`LP = 74.0` uniquely forcing refuted `[8,8,8,8,8,17,17]`, `15` LP-infeasible + `3` forced-`I_{10}` `sum = 73` violators) and our exhaustive `CLARABEL` verification of all **`397`** Pareto-maximal valid `sum <= 72` vectors (`max lhs = 0.998382 < 1.0`), **no `Z_2`-symmetric independent set on `cb7 (1,1,-1)` violates shrunk-polar `F1c` at `r_0 = 0.3068575838`.**
2. **`C_7^3 ⊠ C_5` `m = [9,9,24,9,24]` (`0.306576 < 0.306858`):**  
   - **`c5 (1,1,1) sw=0` (`n = 686`):** **`PROVED INFEASIBLE`** (`LP status = 2`).
   - **`c5 (1,1,-1) sw=0` (`n = 686`):** **`PROVED INFEASIBLE`** (`12,671 / 12,671` exact receipts, `0` timeouts, `0` feasible) using the new valid `(2×7×7) × C_5 <= 23` fiber cuts and `Aut(C_7^2)+τ`-reduced `c ∈ {3,4}` splitting (`split34`).
   - **`c5 (1,1,1) sw=1` (`n = 686`), `(1,-1,-1)` (`n = 770`), `(1,1,-1) sw=1` (`n = 770`), `(-1,-1,-1)` (`n = 818`):** **`OPEN`** for exact MILP closure; `(2×7×7) × C_5 <= 23` cuts drop LP bounds by **`2.0–2.1`** (`80.7 -> 78.6`, `82.5 -> 80.5`), and `3,969` C++ SA restarts found **zero** witnesses (best `L_1` error `9–12`).

---

## 1. Exact `Aut(C_7^2)`-Orbit Classifications Used (`PROVED`)

All enumerations use exact bitset DFS with row-pair and column-pair packing bounds (`α(C_7) = 3`):
- **`I_{10}(C_7^2)`:** `200` containing `(0,0)` (`980` total) → **`3` `Aut(C_7^2)`-orbits** (matches Chunk 6 exactly)
- **`I_9(C_7^2)`:** `14,895` containing `(0,0)` → **`219` `Aut(C_7^2)`-orbits**
- **`I_8(C_7^2)`:** `56,552` containing `(0,0)` → **`924` `Aut(C_7^2)`-orbits**
- **`(S_5(0)=6, S_{135}(1)=4) ⊂ I_{10}`:** **`530` `Aut(C_7^2)`-orbits** (vs `3 × C(10,4) = 630` raw)
- **`(S_2(3), S_2(4)) ⊂ I_{10}` with `|S_2(3)| >= 5` modulo `Aut(C_7^2) + τ`:** **`1,296` orbits** (`{5: 323, 6: 530, 7: 300, 8: 115, 9: 25, 10: 3}`)
- **Stabilizer `I_{10}` orbit counts on `C_7^3 ⊠ C_5`:** `36` orbits for `c5 (1,1,1) sw=1` (`diag-trans + neg + swap`); `123` orbits for `c5 (1,-1,-1)` (`sign-flips + swap`).

---

## 2. `cb7 (1,1,-1)` (`n = 882`) — Exact Closure of All 5 Remaining `sum = 73` Violators (`PROVED`)

Rebuilt and verified exact match to Chunk 6: `882` orbits (`49` size-1 + `833` size-2, `343` self-conflicting), `41,895` edges, fiber-cut `LP = 74.000000`.  
All four exact orbit-level linear identities hold with zero error across all `882` orbits:
- `m_2 = x_2(0) + 2 a_2`
- `2 m_0 + m_2 = x_2(0) + 2 A_{024}`
- `2 m_1 + m_5 = x_5(0) + x_5(3,4) + A_{135} + A_{136}`
- `m_5 = x_5(0) + x_5(3,4) + a_5 + a_6`

Symmetry `τ(a,b,c,w) = (a,b,-c,w)` commutes with `σ(a,b,c,w) = (a,b,-c,4-w)`, preserves `m_w`, fixes `x_2(0), x_5(0), x_5(3,4), A_{024}, a_2`, swaps `(A_{135}, a_5) <-> (A_{136}, a_6)`, and swaps `x_5(3) <-> x_5(4)`. (We apply `x_5(3) >= ceil(k/2)` **only** when `(A_{135}, a_5) == (A_{136}, a_6)`.)

| Target `m` | `lhs(0.306858)` | LP-Exhaustive Tuples | `I_{10}` (`x_5(3,4)=10`) | `I_9` (`x_5(3,4)=9`) | `I_8` (`x_5(3,4)=8`) | Special (`x_5(3,4)=7`) | Status |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `[7,7,7,7,7,19,19]` | `1.005861` | `16` | `24/24` (`0.15–86.47s`) | `1,095/1,095` (`13.71–51.36s`) | `1,848/1,848` (`251.98, 116.35s`) | `530/530` (`40.06s`, `m4_t08`*) | **`PROVED_INFEASIBLE`** |
| `[8,8,7,8,8,17,17]` | `1.005222` | `8` | `15/15` (`0.16–0.46s`) | `438/438` (`31.09, 43.70s`) | `924/924` (`158.97s`) | — | **`PROVED_INFEASIBLE`** |
| `[7,8,9,8,7,17,17]` | `1.004880` | `3` | `6/6` (`0.11–0.16s`) | `219/219` (`21.84s`) | — | — | **`PROVED_INFEASIBLE`** |
| `[8,7,7,7,8,18,18]` | `1.004822` | `4` | `9/9` (`0.11–27.03s`) | `219/219` (`86.89s`) | — | — | **`PROVED_INFEASIBLE`** |
| `[8,8,9,8,8,16,16]` | `1.001594` | `1` | `3/3` (`23.92–39.69s`) | — | — | — | **`PROVED_INFEASIBLE`** |
| **Total** | — | **`32`** | **`57/57`** | **`1,971/1,971`** | **`2,772/2,772`** | **`530/530`** | **`5,330/5,330` `st=2`** |

*\*`m4_t08` proof (`x_2(0)=1, x_5(0)=6, x_5(3,4)=7, A_{135}=A_{136}=10, a_5=a_6=3`):* The four remaining cyclic `c`-slabs of `K_3={1,3,5}` sum to `66 - 27 = 39`, each `<= 10`, so at least one of `{s_{01}, s_{60}}` equals `10`. By `τ`-symmetry (handling both `(10,9)` and `(10,10)`), WLOG `s_{01} = 10` and `x_5(3) = 4`, so `S_5(0) ∪ S_{135}(1) ∈ I_{10}` yields `530` exact `Aut(C_7^2)`-orbits (`LP-inf = 238`, `MILP-inf = 292`, `0` timeouts).

**Exhaustive `sum <= 72` audit (`PROVED` via `CLARABEL` in `script.py`):**  
Every valid `Z_2`-symmetric vector with `sum <= 72` (`2m_0+m_2 <= 30`, `2m_1+m_5 <= 33`, `m_0+m_2+m_5 <= 33`, `m_0+m_1+m_5 <= 33`) is dominated coordinatewise by one of **`397`** Pareto-maximal vectors. By monotonicity of $h_D(m)$ (`y >= 0`), checking all `397` gives worst **`[6,6,6,6,6,21,21]`** (`h = 34.553045`, **`lhs = 0.998382 < 1.0`**, **`0` violators**).

**Theorem (`PROVED`):** No `Z_2`-symmetric independent set on the `882`-orbit `cb7 (1,1,-1)` quotient of `C_7^3 ⊠ Cbar_7` violates shrunk-polar `F1c` at `r_0 = 1/Theta_LB(C_7) = 0.3068575838`.

---

## 3. `C_7^3 ⊠ C_5` — `m = [9,9,24,9,24]` Across All 6 `Z_2` Quotients

### Strengthened Fiber-Cut LP Bounds (`(2×7×7) × C_5 <= alpha(C_7^2 ⊠ C_5) = 23`, `PROVED`)

| Signs `(a,b,c)` | `swap_ab` | `n_orb` | Extra `C_5<=23` Cuts | Chunk 6 LP | New LP | LP `m=[9,9,24,9,24]` | C++ SA (`best L_1 err`, restarts) | Exact Status |
|---|---|---:|---:|---:|---:|---:|---|:---:|
| `(1,1,1)` | 0 | 686 | 21 | `66.0` | `66.0` | `st=2` | — | **`PROVED_INFEASIBLE` (LP)** |
| **`(1,1,-1)`** | **0** | **686** | **21** | **`76.0`** | **`76.0`** | **`st=0`** | `err=9` (`794`, `[9,9,21,6,21]`) | **`PROVED_INFEASIBLE` (`12,671` rcpts)** |
| `(1,1,1)` | 1 | 686 | 14 | `80.7` | **`78.6`** | `st=0` | `err=12` (`748`, `[7,7,21,7,21]`) | `OPEN` (`36` `I_{10}` orbs; raw pin `>10s`) |
| `(1,-1,-1)` | 0 | 770 | 21 | `82.5` | **`80.5`** | `st=0` | `err=9` (`982`, `[8,8,23,4,23]`) | `OPEN` (`123` `I_{10}` orbs) |
| `(1,1,-1)` | 1 | 770 | 14 | `82.5` | **`80.5`** | `st=0` | `err=11` (`730`, `[9,9,19,8,19]`) | `OPEN` |
| `(-1,-1,-1)` | 0 | 818 | 14 | `82.5` | **`80.5`** | `st=0` | `err=11` (`715`, `[9,9,19,8,19]`) | `OPEN` |

### Exact Proof of `m = [9,9,24,9,24]` Infeasibility on `c5 (1,1,-1)` (`n = 686`, `PROVED`)

With `(2×7×7) × C_5 <= 23` cuts and exact parity `m_3 = 9 = x_3(0) + 2 x_3(1,2)` (`x_3(0)` odd), **only `9`** `(x_3(0), x_2(0), x_2(3,4))` tuples are LP-feasible (eliminating `x_2(3,4) <= 7` completely!):

| `(x_3(0), x_2(0), x_2(3,4))` | Exact Method | Receipts (`status = 2`) | Time | Status |
|---|---|---:|---:|:---:|
| `(1, 4, 10)` | `Aut(C_7^2)+τ` `(S_2(3),S_2(4)) ⊂ I_{10}` | `1,296/1,296` (`598 LP + 698 MILP`) | `229.40s` | **`PROVED_INFEASIBLE`** |
| `(1, 5, 10)` | `3` `I_{10}` orbits | `3/3` | `0.70s` | **`PROVED_INFEASIBLE`** |
| `(1, 6, 10)` | `3` `I_{10}` orbits | `3/3` | `0.21s` | **`PROVED_INFEASIBLE`** |
| `(3, 3, 10)` | `Aut(C_7^2)+τ` `(S_2(3),S_2(4)) ⊂ I_{10}` | `1,296/1,296` (`933 LP + 363 MILP`) | `77.52s` | **`PROVED_INFEASIBLE`** |
| `(3, 4, 10)` | `3` `I_{10}` orbits | `3/3` | `0.75s` | **`PROVED_INFEASIBLE`** |
| `(1, 6, 9)` | `219` `I_9` orbits | `219/219` | `24.51s` | **`PROVED_INFEASIBLE`** |
| `(1, 5, 9)` | `198` `I_9` + `90/105` `x_2(3)` + `12` TO orbs via `split34` | `198 + 90 + 2,366` (`0 TO`) | `~110s` | **`PROVED_INFEASIBLE`** |
| `(3, 4, 9)` | `198` `I_9` + `87/105` `x_2(3)` + `12` TO orbs via `split34` | `198 + 87 + 2,366` (`0 TO`) | `~110s` | **`PROVED_INFEASIBLE`** |
| `(1, 6, 8)` | `881` `I_8` + `43` TO orbs via `split34` | `881 + 3,665` (`3,663 LP + 2 MILP`, `0 TO`) | `1,333.3s` | **`PROVED_INFEASIBLE`** |
| **Total** | — | **`12,671 / 12,671` (`0 TO`, `0 FEAS`)** | — | **`PROVED_INFEASIBLE`** |

*(Exact key insight: pinning the `c ∈ {3,4}` assignment of `S_2(3,4)` turns hard MILPs into instant LP contradictions — e.g. `3,663 / 3,665` splits of the 43 hardest `I_8` orbits died at the LP root in `41.53 s` total!)*

---

## 4. What Remains `OPEN`

- `C_7^3 ⊠ C_5` `m = [9,9,24,9,24]` on the 4 remaining `Z_2` quotients: `c5 (1,1,1) sw=1` (`n=686`), `c5 (1,-1,-1)` (`n=770`), `c5 (1,1,-1) sw=1` (`n=770`), and `c5 (-1,-1,-1)` (`n=818`). Apply the same `c`/`w`-level `split34` coordinate-partitioning idea (which turns hard `I_k` MILPs into instant LP contradictions) plus `C_7^3` `33`-IS constraints.
- Non-primary `Z_2` quotients of `C_7^3 ⊠ Cbar_7` (`n = 882` `sw=1`, `1,050`, `1,134`).
