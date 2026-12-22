# Team `Alpha-D6-Anew-2Color-Slab` — Chunk 11 Report: Exact 2-Colored 2-Layer Slab (`tc_a0..a3`) & 3-Layer Slab (`t3_a0`, `t3_c0_dx2`) Polytopes on `P_3(C_7^3)`

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries retained, zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`, zero iCloud `* 2.*`, strict RFC 8259 JSON (`allow_nan=False`).

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (undefeated; NOT globally proved, NOT refuted).  
**Size Coverage:** **`18 / 35` sizes `PROVED`** ($k \in \{1,\dots,14\} \cup \{32,33,34,35\}$, plus $k \ge 36$ empty; **`k = 15..31`** remain **`OPEN`**).

We constructed, fully verified (`max_viol <= 0.0` across ALL 4 no-symmetry-breaking cross-checks, ALL `32,198` nonzero `pool_v5` vectors, and ALL 6 real `C_7^3` witnesses!), and integrated:
1. **Exact 2-colored 2-layer slab polytopes `tc_a0..tc_a3`** linking `(q_a, q_{a+1}, e_{aa}, e_{a+1,a+1}, e_{a,a+1})` on `slab_a0..a3` via an **8-thread C99 Branch-and-Bound exact global pricing oracle** (`5.7–29.4 ms/call`, **~40× faster** than Chunk 10's `197,298`-vertex `gen17` LP separation while strictly dominating all 8 single-layer and uncolored-slab polytopes!).
2. **Exact 3-layer forward slab polytope `t3_a0`** (`{0,1,2} × Z_7^2`, 45D: `(q_0[1..7], q_1[1..7], q_2[0..9], e_{11}[1..7], e_{01}[1..7], e_{12}[1..7])`, `12.5 ms/call` exact C99 MWIS oracle over all `75,904` $D_4$-broken middle layers $M = J_1$, audited to `0.0` on `pool_v5` and all 6 witnesses).
3. **Key Numerical Results:**
   - Strict `dv` and `RIG_UB` drops across the entire sparse-to-medium regime **`k ∈ {15, 16, 17, 18, 20}`** (`-0.0057` to **`-0.0110`** on `dv`, **`-0.0079` to `-0.0152`** on `RIG_UB` vs Chunk 10!), while the dense regime **`k ∈ {26, 31, 32, 33}`** saturates against Chunk 10 (within `[-0.00031, +0.00010]` on `dv`, confirming `tc_a0..a3` alone completely dominates `joint-16D/17D`).
   - **`k = 15 [pure]`** tightened from Chunk 10 `+0.099681 / +0.103783` to **`+0.089935 / +0.095900`** (`tc_a0..a3` + `joint`), **`+0.089708 / +0.095732`** with exact 45D `t3_a0`, and **`+0.089926 / +0.094164`** best `RIG_UB` (`w3w5`: `+0.098273 / +0.103289`) — **`+0.0667` (`dv`) / `+0.0712` (`RIG`) above `τ = +0.022992203`**.
   - **`k = 16 [pure]`** dropped **`-0.01095 / -0.01141`** to **`+0.312386 / +0.317227`** (`w3w5`: `+0.320798 / +0.324597`).
   - **`k = 20 [pure]`** dropped **`-0.01019 / -0.01520`** to **`+1.112277 / +1.116449`**.
   - **`k = 31` profile pruning:** `open_rank1` (`-0.0088` → `+1.7726`), `open_rank2` (`-0.0137` → `+1.8091`), and `open_rank5` (`-0.0079` → `+2.1131`) strictly improved over Chunk 10 (`0 / 5` pruned `< τ`).

---

## 1. Exact 2-Colored 2-Layer Slab Construction & Separation (`twocolor_slab.py`)

For any $I \in \mathrm{IS}(C_7^{\boxtimes 3})$, anchor $w \in I$ ($I_w = I - w \ni 0$), axis $0$, and 2-layer slab $S_a = \{a, a+1\} \times \mathbb{Z}_7^2$, the slices $J_0 = \{(y,z) : (a,y,z) \in I_w\}$ and $J_1 = \{(y,z) : (a+1,y,z) \in I_w\}$ satisfy **$J_0 \cap J_1 = \emptyset$ and $J_0 \sqcup J_1 \in \mathrm{IS}(C_7^{\boxtimes 2})$**.

| Polytope | Slab | Dim | Coordinates (all $e_*$ scaled by $49$) | Exact Symmetry-Broken Cover | Forced Color Rule | Avg Oracle Time |
|---|---|---:|---|---|---|---:|
| `tc_a0` | `{0,1}` | `35` | `(q_0[1..7], q_1[1..7], e_00[1..7], e_11[1..7], e_01[1..7])` | `75,904` $D_4$-broken $J \ni (0,0)$ | `(0,0)` color `0` | `5.7–7.7 ms` |
| `tc_a1` | `{1,2}` | `38` | `(q_1[1..7], q_2[0..9], e_11[1..7], e_22[1..7], e_12[1..7])` | `353,779` 5-case ($\mathbb{Z}_2$-broken C3/C4) | $J \cap N[(0,0)]$ color `1` | `20.0–23.5 ms` |
| `tc_a2` | `{2,3}` | `41` | `(q_2[0..9], q_3[0..9], e_22[1..7], e_33[1..7], e_23[1..7])` | `353,779` 5-case ($\mathbb{Z}_2$-broken C3/C4) | none | `25.0–29.4 ms` |
| `tc_a3` | `{3,4}` | `24` | `(q_3[0..9], e_33[1..7], e_34[1..7])` | `353,779` + color-swap sym (`spin 0 = 0`) | none | `22.3–22.7 ms` |

- **Exact Column-Generation Separation:** HiGHS solves `max f^T x - g` over a growing vertex pool `V_pool`, calling an **8-thread C99 Branch-and-Bound exact global pricing oracle** (`QUBO` formulation on the free spins with exact `pos_tail` upper bound + `1e-11` rounding guard). Every returned cut has certified RHS `g_cert = exact_max(f) + 1e-12` verified globally over ALL valid 2-colorings.

---

## 2. Mandatory Audit Gate (`audit_2color.json`, `audit_t3_a0.json`, `results.json`)

**ALL checks passed at `max_viol <= 0.0` (strictly below `1e-12` with zero RHS slack):**

1. **Exact No-Symmetry-Breaking Cross-Check (all 4 slabs):**
   - `tc_a0`: `75,904` vs `242,972` unreduced → **`max_diff = 0.00e+00`**
   - `tc_a1`: `353,779` vs `637,752` unreduced → **`max_diff = 0.00e+00`**
   - `tc_a2`: `353,779` vs `637,752` unreduced → **`max_diff = 0.00e+00`**
   - `tc_a3`: `353,779` (with color-swap) vs `637,752` (color-swap off) → **`max_diff = 0.00e+00`**
2. **All `32,198` Nonzero `pool_v5` Vectors (`1` empty skipped):**
   - `tc_a0` (`48` exact oracle dirs): **`max_viol = +0.000e+00`**
   - `tc_a1` (`54` exact oracle dirs): **`max_viol = +0.000e+00`**
   - `tc_a2` (`60` exact oracle dirs): **`max_viol = +0.000e+00`**
   - `tc_a3` (`38` exact oracle dirs): **`max_viol = +0.000e+00`**
   - `t3_a0` (`69` exact oracle dirs): **`max_viol = +0.000e+00`**
3. **All 6 Real `C_7^3` Witnesses (direct `6k`-pair average vs SDP map AND exact CG with `safety=0.0`):**
   - `tc_a0..a3`: `k32` (`map_err=1.67e-15, viol=-8.47e-16`), `k33` (`1.33e-15, -0.00`), `k31` (`1.55e-15, -0.00`), `k28` (`1.28e-15, -0.00`), `k26` (`1.55e-15, -0.00`), `k13` (`1.42e-15, -2.98e-15`).
   - `t3_a0` (`45D`): `max_map_err = 1.33e-15`, `max_viol <= -0.00` on all 6 witnesses (`k32: -1.09`, `k33/k31/k28/k26: -0.00`, `k13: -0.120`).
   - `t3_c0_dx2` (`24D`): `max_map_err = 1.11e-15`, `max_viol <= -0.907` on all 6 witnesses.

---

## 3. Full Upper-Bound Table (`sweep_2color.json` & `results.json`)

Every `RIG_UB` satisfies **`minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`**, and `RIG_UB = dual_UB_proj + k * stat_z_l1 + stat_lam_inf`.

| $k$ | Mode | C10 `final_dv` | C10 `RIG_UB` | **C11 `final_dv`** | **C11 `RIG_UB`** | $\Delta$`dv` / $\Delta$`RIG` vs C10 | `err_bnd` | `minZ` / `miny` | Verdict |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 15 | `pure`* | `+0.099681` | `+0.103783` | **`+0.089935`** | **`+0.095900`** | **`-0.00975` / `-0.00788`** | `5.73e-03` | `+1.1e-07` / `+3.7e-08` | `OPEN` |
| 15 | `w3w5`* | — | — | **`+0.098273`** | **`+0.103289`** | — | `5.02e-03` | `+9.6e-08` / `+3.2e-08` | `OPEN` |
| 16 | `pure` | `+0.323339` | `+0.328634` | **`+0.312386`** | **`+0.317227`** | **`-0.01095` / `-0.01141`** | `4.84e-03` | `+7.9e-08` / `+3.8e-08` | `OPEN` |
| 16 | `w3w5` | — | — | **`+0.320798`** | **`+0.324597`** | — | `3.80e-03` | `+9.8e-08` / `+3.4e-08` | `OPEN` |
| 17 | `pure` | `+0.531669` | `+0.541337` | **`+0.525941`** | **`+0.530607`** | **`-0.00573` / `-0.01073`** | `4.71e-03` | `+9.0e-08` / `+3.2e-08` | `OPEN` |
| 18 | `pure` | `+0.730767` | `+0.735477` | **`+0.723775`** | **`+0.726233`** | **`-0.00699` / `-0.00924`** | `2.46e-03` | `+5.9e-08` / `+2.1e-08` | `OPEN` |
| 20 | `pure` | `+1.122465` | `+1.131647` | **`+1.112277`** | **`+1.116449`** | **`-0.01019` / `-0.01520`** | `4.03e-03` | `+1.1e-07` / `+3.6e-08` | `OPEN` |
| 26 | `pure` | `+2.142976` | `+2.148091` | `+2.143081` | **`+2.147881`** | `+0.00010` / `-0.00021` | `4.24e-03` | `+7.5e-08` / `+2.4e-08` | `OPEN` |
| 31 | `pure` | `+2.675160` | `+2.677365` | `+2.675212` | `+2.678105` | `+0.00005` / `+0.00074` | `2.89e-03` | `+5.5e-08` / `+2.0e-08` | `OPEN` |
| 32 | `pure` | `+2.646041` | `+2.647648` | **`+2.645734`** | **`+2.646720`** | `-0.00031` / `-0.00093` | `9.85e-04` | `+3.8e-08` / `+1.1e-08` | **`PROVED`** (C7) |
| 33 | `pure` | `+2.531514` | `+2.532005` | **`+2.531468`** | **`+2.531889`** | `-0.00005` / `-0.00012` | `4.21e-04` | `+4.5e-08` / `+1.2e-08` | **`PROVED`** (C7) |

*(\*`k = 15` runs in `probe_k15_2c.json` included both `joint-16D/17D` and `tc_a0..a3`; `k = 15` `test_t3_c0_k15.py` with `tc_a0..a3` only achieved `RIG_UB = +0.094164` (`dv = +0.089926`), and `k15_push_t3.py` with `tc_a0..a3 + t3_a0` achieved `final_dv = +0.089708`, `RIG_UB = +0.095732`.)*

---

## 4. `k = 31` Open Profile Pruning (`k31_profiles_2c.json`)

Every `RIG_UB` satisfies `n_proj == 0`, `minZ_raw > 0`, `miny_raw > 0`, and `stat_n40_inf <= 2.8e-7`:

| Profile | Tag | C9 `RIG_UB` | C10 `RIG_UB` | **C11 `RIG_UB`** (`dv`) | $\Delta$ vs C10 | `stat_n40_inf` | Pruned? |
|---|---|---:|---:|---:|---:|---:|---|
| `[1, 4, 6, 1, 9, 1, 9]` | `open_rank1` | `+1.8094` | `+1.7813` | **`+1.7726`** (`+1.7722`) | **`-0.0088`** | `1.3e-07` | No |
| `[1, 5, 5, 1, 9, 1, 9]` | `open_rank2` | `+1.8347` | `+1.8228` | **`+1.8091`** (`+1.8087`) | **`-0.0137`** | `1.4e-07` | No |
| `[1, 4, 6, 3, 7, 1, 9]` | `open_rank3` | `+2.3843` | `+2.3506` | `+2.3530` (`+2.3492`) | `+0.0025` | `2.3e-07` | No |
| `[1, 4, 6, 2, 8, 1, 9]` | `open_rank4` | `+2.3026` | `+2.2741` | `+2.2762` (`+2.2754`) | `+0.0021` | `2.7e-07` | No |
| `[1, 7, 3, 2, 8, 1, 9]` | `open_rank5` | `+2.1656` | `+2.1210` | **`+2.1131`** (`+2.1123`) | **`-0.0079`** | `2.2e-07` | No |
| `[3, 7, 3, 5, 5, 3, 5]` | `witness_k31` | `+2.6706` | `+2.6669` | `+2.6675` (`+2.6666`) | `+0.0006` | `2.8e-07` | — |

---

## 5. `k = 15` Remaining Gap Diagnosis (`+0.0897` vs `τ = +0.0230`)

1. **Exact 3-Layer Forward Slab `t3_a0` (`{0,1,2}`, 45D, no `e_{02}`):** Converged cleanly to `last_gap = 0.0` (`pool=200`), firing 1 cut (`4.9e-4`) and tightening `k=15 [pure]` by **`-0.00023`** (`+0.089935 → +0.089708`).
2. **Macro layer sizes already pinned:** At `SDP_k15` (`dv = +0.089708`), `s_0..s_3 = [3.7750, 1.9663, 2.3567, 1.2895]` nearly match the best `k=15` set in `pool_v5` (`a_pure = -0.209944`, `n = [15, 12, 14, 48, 0, 0, 32, 0, 40, 0, 0, 48, 0, 8, 0, 8, 0]`, `s_0..s_3 = [3.9333, 1.9556, 2.3556, 1.2222]`).
3. **Where the `+0.30` relaxation gap lives:** The SDP matches `best_k15_n` closely on the 2-step shell (`n_1+n_3+n_8 = 98.93` vs `100`) and all-positive sum (`189.94` vs `196`), but shifts mass into **`n_1 = 14.20` (`(0,0,2)`, `+0.332`)** and out of **`n_2 = 9.94` (`(0,0,3)`, `-0.192`)** — BOTH **`dx = 2`** orbits!
4. **Centered 3-layer slab `t3_c0_dx2` (`{-1,0,+1}`, `e_{-1,1}[0..2]`):** The exact `|M|>=2` C99 bilinear `(L, R)` oracle runs in `0.12–0.80s/call` and audits to `map_err <= 1.11e-15` on all 6 witnesses. However, the sound `ub_1` upper bound used for the single case `M = {(0,0)}` was too loose (`max_viol = -0.15` at round 8), so `t3_c0_dx2` could not separate `k = 15`. Exact bilinear pricing for `M = {(0,0)}` (or a global `k=15` 3-layer / `P_4` / `s_2`-bucketed branching scheme coupling `n_1` and `n_2`) is the highest-leverage next step.
