# Team `Alpha-D6-Anew-4Layer-And-Split` — Chunk 13 Report: Global `D_7` Profile-Splitting (`k = 15, 16`), `E2_01` Symmetrization Bug Fix, and Exact 4-Layer Distance-3 `t4_cond03` Slab Cut

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk13/alpha_d6_anew_4layer/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries retained (all C/C++ compiled inside `tempfile.TemporaryDirectory()`), zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`/`*.stdout`, zero iCloud `* 2.*`, strict RFC 8259 JSON (`allow_nan=False`).

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (`18 / 35` sizes `PROVED`: `k ∈ {1..14} ∪ {32, 33, 34, 35}`; `k ∈ {15..31}` remain `OPEN`).  
**Target Threshold:** `τ = +0.022992203`.

1. **Critical Soundness Bug Found & Fixed Locally (`E2_01` in read-only `chunk8/alpha_d6_anew_k31/k31_profiles.py:153-156`):**
   - The original `E2_01` mapped `(dx = a, dy = b, dz ∈ {0, 1})` to `D_4`-symmetric `V7` **without averaging `(a, b)` and `(b, a)`** when `a ≠ b`.
   - On the realizable `k = 15` IS `(0,0,0,0,5,0,10)`, original `E2_01` had error **`1.17e-02`** and falsely declared the LP **`INFEAS`** (and had error `1.5e-03` to `1.5e-02` across all 6 real witnesses `k32, k33, k31, k28, k26, k13`).
   - Our local fix `E2_01_sym` (averaging `(a, b)` and `(b, a)`) achieves **`<= 2.8e-16` error across all 7 real ISs** (`k15_00005010`: `2.78e-17`, LP `ub = -1.2903`). Read-only `chunk8/`–`chunk12/` were left untouched; this bug should be audited against `k = 31` profile results from `chunk8`–`chunk12`.

2. **Attack 1 — Global `D_7` 7-Layer Profile-Splitting (`k = 15` & `k = 16`):**
   - **`k = 15` (`3,276` `D_7`-canonical profiles, `3,257` unique `(s2, a1, a2, a3, dist_p, dist_s)` keys):**
     - **`2,323 / 3,276` (`70.9%`)** rigorously **`PROVED < τ`** by the fixed `E2_01_sym` 40-orbit `Z_2 × D_4` LP alone (`0` errors, `0` infeasibilities; `lt_neg1: 854`, `neg1_to_0: 1387`, `0_to_tau: 82`).
     - **`+6 / 6`** LP-open `n_10 ≥ 1` profiles rigorously **`PROVED < τ`** by exact C++ `bnb_anew.cpp` (`393,079,956` independent sets enumerated, **all `<= -2.730677`** in `17.9s`).
     - **`+4 / 4`** LP-open 3-layer profiles rigorously **`PROVED < τ`** by exact C++ `D_4`-reduced enumeration / `J_4` branch-and-bound (**all `<= -0.740395`** in `1.5s`).
     - **Total `k = 15` profiles `PROVED < τ`:** **`2,333 / 3,276` (`71.2%`)**; **`943`** profiles remain `OPEN` (all bounded `<= +0.091373` by Chunk 12's `t3_a0_e02` cut, and `<= +0.494461` by the 40-orbit LP alone).
     - `benders_fast_k15.py` confirmed that un-cut base `P_3(k=15)` (`0` 3pt cuts) gives `RIG_UB = +0.38980`, so it cannot separate `n_17` points already bounded by Chunk 12's `+0.091373` cut.
   - **`k = 16` (`4,116` `D_7`-canonical profiles):**
     - **`2,222 / 4,116` (`54.0%`)** rigorously **`PROVED < τ`** by the fixed `E2_01_sym` 40-orbit LP alone (`0` errors, `0` infeasibilities; `max_ub = +0.700367`, `1,894` open).

3. **Attack 2 — Exact 4-Layer Distance-3 Slab Polytope `t4_cond03` (`15D`, targeting `n_2 = (0,0,3)`):**
   - Conditioned on `{(0,0,0), (3,0,0)} ⊆ I_w` (`p_{03} = n_2 / (6 k)`), tracking `(p_{03}, q_{03}[1..7], q_{12}[1..7])` on `{0, 1, 2, 3} × Z_7^2` (`100%` exact 3-point linear map from `P_3(C_7^3)`).
   - Exact C99 pricing oracle via `D_4` orbit reduction on `J_1` (`30,617` orbits covering all `242,972` sets in `IS(U_0)`) + exact 7-row cyclic `P_4–C_7` 1-layer (`8/29` states) and 2-layer (`21/127` states; `65/347/701` transitions) transfer-matrix DPs (`42.5 ms/call` exact on 8 cores).
   - **All 4 mandatory audits passed (`<= 1e-12`, `safety = 0.0`):** `dp1 = 1.78e-15`, `dp2 = 8.88e-16`, `sym vs nosym = 8.88e-16`, all 6 real witnesses `map_err <= 1.56e-16`, `max_viol <= +1.39e-17`, and all `32,198` nonzero `pool_v5` vectors (`50` exact 15D dirs on `p_{03}`) `max_viol = -0.000e+00`.
   - **Global `k = 15 [pure]` result (`P_3 + 3pt + tc_a0..a3 + t4_cond03`):** fired **3 real cuts** in `0.0s` each (`r=0: +9.1e-03`, `r=3: +1.7e-04`, `r=5: +2.6e-04`), then converged strictly satisfied (`vt4 = -3.4e-07 <= 0.0`) at `final_dv = +0.089840`, `best_strict_rig = +0.097062` (`r=9: dv = +0.089744`, `err_bnd = 7.32e-03`, `minZ_raw = +1.48e-07`, `miny_raw = +4.98e-08`, `n_proj = 0`, `AlmostSolved`).

---

## 1. `E2_01` Symmetrization Audit (7 Real `C_7^3` Independent Sets)

| Witness | `k` | Axis-0 Profile | True `Q(I)` | Fixed LP `ub` | `e01_sym_err` | `e01_orig_err` (`chunk8`) |
|---|---:|---|---:|---:|---:|---:|
| `k32` | 32 | `[5,5,5,4,4,5,4]` | `+0.0000` | `+3.2805` | `2.2e-16` | **`1.5e-03`** |
| `k33` | 33 | `[6,4,6,4,4,5,4]` | `-0.1038` | `+3.1590` | `2.5e-16` | **`4.4e-03`** |
| `k31` | 31 | `[3,7,3,5,5,3,5]` | `-0.0222` | `+3.0705` | `1.9e-16` | **`7.7e-03`** |
| `k28` | 28 | `[4,4,3,6,2,6,3]` | `-0.0000` | `+2.8851` | `1.1e-16` | **`1.5e-02`** |
| `k26` | 26 | `[7,2,7,1,4,3,2]` | `-0.0000` | `+2.4277` | `9.0e-17` | **`9.5e-03`** |
| `k13` | 13 | `[2,5,2,3,0,0,1]` | `-1.0642` | `-0.2091` | `1.4e-17` | **`2.9e-03`** |
| `k15_00005010` | 15 | `[0,0,0,0,5,0,10]` | `-3.2461` | `-1.2903` | `2.8e-17` | **`1.2e-02` (false `INFEAS`)** |

---

## 2. Attack 1: `D_7` Profile-Splitting Breakdown

### 2.1 `k = 15` (`3,276` profiles) & `k = 16` (`4,116` profiles) — Fixed 40-Orbit LP

| Size | Total | `infeas` | `< -1` | `[-1, 0)` | `[0, τ)` | `[τ, 0.1)` | `[0.1, 0.3)` | `[0.3, 0.5)` | `[0.5, 1)` | LP `PROVED` | LP `OPEN` | LP `max_ub` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k = 15` | `3,276` | `0` | `854` | `1,387` | `82` | `254` | `608` | `91` | `0` | **`2,323` (`70.9%`)** | `953` | `+0.494461` |
| `k = 16` | `4,116` | `0` | `907` | `1,250` | `65` | `202` | `703` | `777` | `212` | **`2,222` (`54.0%`)** | `1,894` | `+0.700367` |

### 2.2 10 Special LP-Open `k = 15` Profiles Rigorously `PROVED < τ` in Exact C++

| Profile | Method | Count / Work | Exact / Checked Max `Q(I)` | `PROVED < τ`? |
|---|---|---:|---:|---|
| `[0,0,0,1,4,3,7]` (`idx=15`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `14,635,851` ISs (`0.76s`) | **`-2.730677`** | **YES** |
| `[0,0,0,2,3,4,6]` (`idx=43`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `54,740,963` ISs (`2.45s`) | **`-2.866637`** | **YES** |
| `[0,0,0,2,3,5,5]` (`idx=44`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `20,331,432` ISs (`0.90s`) | **`-2.968509`** | **YES** |
| `[0,0,0,3,2,5,5]` (`idx=77`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `116,755,014` ISs (`5.40s`) | **`-2.974539`** | **YES** |
| `[0,0,0,3,2,6,4]` (`idx=78`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `42,572,296` ISs (`2.17s`) | **`-2.860219`** | **YES** |
| `[0,0,0,4,1,6,4]` (`idx=108`) | `bnb_anew.cpp` (`n_10 ≥ 1`) | `144,044,400` ISs (`6.18s`) | **`-2.842947`** | **YES** |
| `[0,0,0,0,7,1,7]` | Exact all-pairs `D_4` (`J_5={(0,0)}`) | `401,632,304` pairs (`0.29s`) | **`-1.429112`** | **YES** |
| `[0,0,4,0,7,0,4]` | Exact `J_4` BnB | `1,462/1,510` skipped, `4,332` checked | **`-0.740395`** | **YES** |
| `[0,0,4,0,6,0,5]` | Exact `J_4` BnB | `1,281/1,306` skipped, `8,510` checked | **`-1.180124`** | **YES** |
| `[0,0,4,0,5,0,6]` | Exact `J_4` BnB | `611/621` skipped, `3,199` checked | **`-1.592256`** | **YES** |

**Net `k = 15` status:** **`2,333 / 3,276` (`71.2%`) `PROVED < τ`**, **`943` `OPEN`** (all `<= +0.091373` via Chunk 12's `t3_a0_e02`).

---

## 3. Attack 2: Exact 4-Layer `t4_cond03` (`15D`, `n_2 = (0,0,3)`) Results

| Run | `final_dv` | `best_strict_rig` | `err_bnd` | `minZ_raw` / `miny_raw` | `n_proj` | `solver_status` | Cuts |
|---|---:|---:|---:|---:|---:|---|---|
| C12 `k=15 [pure + t3_a0_e02]` (ref) | `+0.089421` | `+0.091373` | `1.71e-03` | `+5.43e-08` / `+1.83e-08` | `0` | `AlmostSolved` | `tc + t3_a0_e02` |
| **C13 `k=15 [pure + tc + t4_cond03]`** | **`+0.089840`** | **`+0.097062`** (`r=9: dv=+0.089744`) | `7.32e-03` | `+1.48e-07` / `+4.98e-08` | `0` | `AlmostSolved` | `tc_a0:9, tc_a3:9, tc_a2:7, tc_a1:5, t4_cond03:3` |

*(Full 10 required residual fields verified on all SDP blocks in `results.json`.)*

---

## 4. Remaining Gap & Sharpest Next Attack

- Every 2-layer, 3-layer (`t3_c0_full`, `t3_a0_e02`), and 15D 4-layer `{(0,0,0),(3,0,0)}`-conditioned slab (`t4_cond03`) is now satisfied `<= 0.0` at `k = 15` (`dv = +0.089421` vs `τ = +0.022992`, gap `+0.0664`).
- To finish the **`943` remaining `OPEN` `k = 15` profiles** (`19 / 35`!):
  1. **Fastest exact route:** extend the exact C++ `J_4`/pairwise BnB pattern that crushed all `4/4` 3-layer profiles (`1.5s`, `<= -0.74`) and `6/6` `n_10 ≥ 1` profiles (`17.9s`, `<= -2.73`) to the **`106` 4-layer** and **multi-component (`>= 1` empty layer, `795` remaining)** `k = 15` profiles, plus a **valid `Z_2 × D_4` `P_2` / `P_3` Terwilliger SDP** (adding `T_0` localizer directly onto the 40-orbit profile polytope — closing the `+0.40` gap between the LP and `P_3`!).
  2. **Stronger cut route:** build **`t7_cond03` (`32D`, all 7 layers conditioned on `(0,0,0), (3,0,0)`)** and/or **4-layer `e_{0,3}` bilinear pricing** with `J_0–J_3` cross-layer pairs, plus audit `chunk8`–`chunk12` `k = 31` profile results with our fixed `E2_01_sym`.
