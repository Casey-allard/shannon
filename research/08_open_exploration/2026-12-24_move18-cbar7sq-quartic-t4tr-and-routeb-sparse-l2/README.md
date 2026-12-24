# Move 18 — Quartic $T_4^{\mathrm{tr}}$ Commutator Attack on $\overline{C_7}^{\boxtimes 2}$ & Route B Honest `zh_sub` Audit, `core_type_L2` (`r=2..8`), and Exhaustive `r=3` Census

- **Date:** 2026-12-24
- **Status:** `CLOSED — PASS 38/38` (independent zero-shared-code verifier [`checks/verify_move18.py`](checks/verify_move18.py))
- **Prior-art & broken assumptions:** `atlas_query.py` and `archive_search.py` returned zero closed buckets for quartic `pal4`/`4IS` `T_4^tr` cuts on $\overline{C_7}^{\boxtimes 2}$, sparse zero-hole subspace covers, analytic `core_type_L2` duals, or an exhaustive `r=3` $E_+^*(M)$ census.
  - **Track 2 (`Cbar_7^2`):** Move 17 saturated all `30/30` `3IS` orbits in $T_3^{\mathrm{tr}}$ at `4.017111` while `delta_comm` climbed to `0.0085`. Adding `pal4 = (0,a,0,a)` (24 words, 4 orbits) and `4IS = (0,a,b,c)` (840 words, 105 orbits) breaks the degree-3 moment-order barrier.
  - **Track 1 (Route B) & honest Move 17 audit catch:** Pre-run audit revealed Move 17's `zh_sub` union covered **`5/5` (100%)** of Core on `M_H5`, **`65/71` (91.5%)** on `S41-11 ORIG`, and **`79/79` (100%)** on `S41-11 Edm`. Move 17's `100.0%` `zh_sub` exactness was therefore **full-Core coverage, NOT sparsity**. Move 18 audits sparse `k`-subspace covers honestly, tests `core_type_L2` and 4 low-parameter analytic families across `r = 2..8` (including `Y8_neg`), and completes an **exhaustive `r = 3` edge-free census** (`7^9 = 40,353,607` matrices on `wick` CPU).

---

## 1. Track 2 — Quartic $T_4^{\mathrm{tr}}$ on $\overline{C_7}^{\boxtimes 2}$ (`wick` 10-worker `Pool`, `14m42s`)

Data: [`cbar7sq_t4tr_wick_out.json`](cbar7sq_t4tr_wick_out.json) (`7.84 MB`; script [`cbar7sq_t4tr_wick.py`](cbar7sq_t4tr_wick.py)). All 3 exported Hermitian PSD dual SOS certificates replayed independently (`min_eig >= -9.81e-7`, `max_err <= 1.06e-3`).

| Graph | Basis | `comm` | `m` | `n_vars` | `val` | `const_M` | `d_err` | `d_min` | `pal4` / `4IS` share | `delta_comm` (4 orbits) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `C_5^2` | `T2_pal4` (G1 ctrl) | 0 | 33 | 406 | **`4.999901`** | `4.999832` | `2.78e-4` | — | `5.79%` / — | `[0.0, 0.0, 0.0]` |
| `Cbar_7^2` | `T2_pal4` | 0 | 49 | 1,002 | `4.055130` | `4.054905` | `4.58e-3` | — | **`0.01%`** / — | `[.00635, .00274, .00728, .00674]` |
| `Cbar_7^2` | `T2_pal3_pal4` | 0 | 73 | 2,508 | `4.053684` | `4.053597` | `5.34e-4` | `19` | `1.23%` / — | `[.00642, .00251, .00730, .00678]` |
| `Cbar_7^2` | `T2_4IS_8` | 0 | 89 | 5,858 | `4.055639` | `4.055595` | `3.53e-4` | `18` | — / **`2.06%`** | `[.00633, .00248, .00746, .00707]` |
| `Cbar_7^2` | `T2_3IS_8_pal4_las` | 1 | 113 | 20 | **`4.001459`** | `4.001449` | `1.17e-3` | `686` | **`16.31%`** / — | `[0.0, 0.0, 0.0, 0.0]` |
| `Cbar_7^2` | `T2_3IS_8_pal4` | 0 | 113 | 6,995 | `4.035544` | `4.035430` | `1.72e-3` | `29` | **`0.20%`** / — | `[.00610, .00274, .00751, .00731]` |
| `Cbar_7^2` | `T2_3IS_8_4IS_4` | 0 | 121 | 9,881 | `4.036103` | `4.036020` | `1.07e-3` | `28` | — / **`1.10%`** | `[.00616, .00275, .00759, .00743]` |
| `Cbar_7^2` | `T2_3IS_8_pal3_pal4` | 0 | 137 | 9,418 | `4.036159` | `4.036100` | `2.76e-4` | `28` | `1.17%` / — | `[.00648, .00298, .00763, .00733]` |
| `Cbar_7^2` | `T2_3IS_8_pal4_4IS_4` | 0 | 145 | 13,822 | `4.035489` | `4.035410` | `1.39e-3` | `29` | **`0.20%` / `1.10%`** | `[.00610, .00274, .00750, .00730]` |
| `Cbar_7^2` | `T2_3IS_16_pal4` | 0 | 177 | 12,656 | `4.027378` | `4.027308` | `1.06e-3` | `37` | **`0.13%`** / — | `[.00713, .00281, .00787, .00771]` |

**Verdict:** Both `pal4` (`(0,a,0,a)`) and `4IS` (`(0,a,b,c)`) are **inert** on the non-commutative $\overline{C_7}^{\boxtimes 2}$ hierarchy (`<= 0.0004` movement vs Move 15–16 baselines `4.05556 / 4.03563 / 4.02657`). While the commutative control puts **`16.31%`** of its dual trace on `pal4` and hits **`4.001459`**, the tracial dual puts only **`0.01%–0.20%`** on `pal4` and **`1.1%–2.1%`** on `4IS` while keeping `77%–80%` on `deg2 + 3IS` and leaving `delta_comm` rigidly at `0.0061–0.0079`.

---

## 2. Track 1A — Honest `zh_sub` Coverage Audit & Sparse `k`-Subspace Covers

Data: [`route_b_sparse_and_analytic_l2_out.json`](route_b_sparse_and_analytic_l2_out.json) (script [`route_b_sparse_and_analytic_l2.py`](route_b_sparse_and_analytic_l2.py)).

| Benchmark (`r`) | `c1` lines | `c2` pairs | Move 17 union (`n_act / n_cp`) | `p`-mass | `k=1` | `k=4` | `k=8` | `k=16` |
|---|---:|---:|---|---:|---|---|---|---|
| `M_H5` (`2`) | `3` | `4` | **`5/5` (`100.0%`)** | `100.0%` | `5/5` (`rt=0.9626`) | — | — | — |
| `S41-11 ORIG` (`4`) | `0` | `394` | **`65/71` (`91.5%`)** | `97.3%` | `6/71` (`1.920`) | `18/71` (`1.111`) | `29/71` (`1.031`) | **`51/71` (`93.7%` mass, `0.9979`)** |
| `S41-11 Edm` (`4`) | `2` | `960` | **`79/79` (`100.0%`)** | `100.0%` | `4/79` (`1.160`) | `13/79` (`1.007`) | **`28/79` (`78.8%` mass, `0.9799`)** | `53/79` (`94.1%` mass, `0.9655`) |
| `Y6_neg` (`6`) | `0` | `3,834` | **`958/1080` (`88.7%`)** | `95.3%` | `3/1080` (infeas) | `12/1080` (infeas) | `24/1080` (infeas) | `48/1080` (`21.0%` mass, `1.264`) |

**Correction recorded:** Move 17's `100%` `zh_sub` exactness on `M_H5` and `S41-11 Edm` resulted from covering `100%` of Core pairs, not sparse zero-hole structure; on `Y6_neg`, sparse covers up to `k=8` are infeasible and `k=16` gives `rt=1.264`.

---

## 3. Track 1B — `core_type_L2` Scaling (`r=2..8`) & Analytic Duals

`core_type_L2` (`h(xi) = g(w_1, w_2) >= 0`) beats `1.0` on **all `6/6` benchmarks through `Y8_neg` (`r=8`, `13,640 -> 82` types — `166x` compression!)**:

| Benchmark (`r`) | `n_cp -> n_types` | `core_type_L2` `E_lb` | `rt_CS_ub` | Beats `1.0`? | Best monotone/product analytic tilt |
|---|---:|---:|---:|---|---|
| `M_H5` (`2`) | `5 -> 4` | `1.301127` | **`0.962578`** | **Yes** | `affine_pos`: `0.962786` (`prod_exp`: `0.965793`) |
| `S41-11 ORIG` (`4`) | `71 -> 28` | `1.005241` | **`0.999454`** | **Yes** | `const` (`1.000000`) |
| `S41-11 Edm` (`4`) | `79 -> 23` | `1.240405` | **`0.977926`** | **Yes** | `const` (`1.000000`) |
| `Y6_neg` (`6`) | `1,080 -> 42` | `1.129957` | **`0.990556`** | **Yes** | `const` (`1.000000`) |
| `th_219 Edm` (`6`) | `1,084 -> 57` | `1.001381` | **`0.999893`** | **Yes** | `const` (`1.000000`) |
| **`Y8_neg` (`8`)** | **`13,640 -> 82`** | **`1.110576`** | **`0.993645`** | **Yes** | `const` (`1.000000`) |

**Key structural observation:** All 4 monotone/exponential 2–3-parameter families (`max(0, 1+a w_1+b w_2)`, `max(0, c_0+a w_1+b w_2)`, `exp(a w_1+b w_2)`, `max(0, c_0+exp(a w_1+b w_2))`) collapse to `const` on `r >= 4`, because optimal `g*(w_1, w_2)` is **non-monotone**: it zeroes small-`w_1`/high-`w_2` types (e.g., `(1,4), (1,7), (3,9)` on `Y6_neg`; `13` such types on `Y8_neg`) while putting large weights on rare high-`w_2` even-`w_1` types (e.g., `(2,10), (2,8)` on `Y8_neg`) and high-`w_1` bulk types.

*(Note: initial `route_b_sparse_and_analytic_l2.py` run double-multiplied `C_type` by `p_type`; fixed immediately and re-run with `preweighted=True`.)*

---

## 4. Track 1C — Exhaustive `r=3` Edge-Free Census (`wick` 16-thread C++ + `CLARABEL`)

Data: [`r3_census_out.json`](r3_census_out.json) (sources: [`r3_census_wick.cpp`](r3_census_wick.cpp), [`r3_census_solve.py`](r3_census_solve.py)). Zero-loss 13-vector ternary equivalence (`P=[I_3|M]` edge-free iff `M y mod 7 not in {0,1,6}^3` for all `13` canonical nonzero `y in {-1,0,1}^3`) checked against brute-force `3^6 - 1 = 728` vectors. *(Initial C++ run had `mod7_lut[64]` out-of-bounds for sums up to `108`; fixed to `mod7_lut[128]` with an exact `assert len(Z_idx) == cls["n_Z"]` cross-check.)*

- **Total scanned:** **`40,353,607`** (`7^9`) in `10.65 s` · **Edge-free:** `12,799,392` · **With `|Z|>0`:** **`11,193,792`**
- **Distinct spectral classes:** **`603`** (`sum(count) == 11,193,792`, all `603` solved exactly in `0.88 s`)
- **Global min `E_2*(M)`:** `1.110302` · **Global min `E_+*(M)`:** **`1.108022`** (`rep_M=[[1,0,6],[3,1,5],[3,2,1]]`, `count=21,888`, `n_Z=64`, `n_core=40`, `R2=0.7061`, `rt_CS=0.987465`)
- **Global max `E_+*(M)`:** `3.779640` (`n_Z=4`)
- **`core_type_L2` beats `1.0`:** **`603 / 603` (`100.0%` of ALL `r=3` edge-free `|Z|>0` classes!)** — worst `rt_CS = 0.995682` (`rep_M=[[0,2,5],[1,0,3],[3,2,2]]`, `n_Z=8`, `n_core=50`), best `rt_CS = 0.877427`.

---

## 5. Verification & Next Directions

- **Independent replay:** `verify_move18.py` passed **`38/38`** checks with zero imports from Move 12–18 scripts (`Y8_neg` checked algebraically locally to preserve macOS RAM hygiene; all `r<=6` duals certified directly by FFT from scratch).
- **Remote cleanup:** `/home/callard/shannon/scratch/move18_work/` deleted on `wick`; `wick` git tree clean.
- **High-leverage next moves:**
  1. **Route B (`core_type_L2` all-$r$ proof):** Attack the exact **non-monotone `g*(w_1, w_2)`** mechanism — test `Y10_neg` (`r=10`?) or structured `r=8..10` cuts, check whether a **non-monotone low-parameter `g`** (e.g., indicator/bump on `w_1` parity or `w_2 <= c` / `w_1 >= c` / quadratic in `(w_1, w_2)`) beats `1.0` across `r=2,3,4,6,8`, and inspect the structure of the `r=3` global min `[[1,0,6],[3,1,5],[3,2,1]]` (`n_Z=64`, `R2=0.7061`) vs `M_H5` (`r=2`, `n_Z=8`, `R2=0.5623`).
  2. **`Cbar_7^2` non-commutativity:** Since `pal4` and `4IS` are inert (`<= 0.20%` and `<= 2.1%` dual trace) while `delta_comm` persists at `0.006–0.0085`, either test **non-`0`-anchored / asymmetric commutator words** (or degree-5 `3IS` chains) or pivot from finite-graph `Cbar_7^2` directly toward whether `alpha_tr(Cbar_7^2) > 4` has a constructive finite-dimensional `d >= 59` witness.
