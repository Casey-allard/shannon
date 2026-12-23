# Team `Alpha-D6-Anew-Reaudit-E201-And-K15` — Chunk 14 Report: Full `E2_01_sym` Re-Audit of `k = 31` (`chunk8`–`chunk12`) and `k = 15` Profile Closures (`2,941 / 3,276 = 89.77%` `PROVED < τ`, 100% of `≤ 5`-Layer Profiles Closed)

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk14/alpha_d6_anew_k15_reaudit/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero retained compiled binaries (all C/C++ compiled inside `tempfile.TemporaryDirectory()`), zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`/`*.stdout`, zero iCloud `* 2.*`, strict RFC 8259 JSON (`allow_nan=False`).

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (`18 / 35` sizes `PROVED`: `k ∈ {1..14} ∪ {32, 33, 34, 35}`; `k ∈ {15..31}` remain `OPEN`).  
**Target Threshold:** `τ = +0.022992203`.

1. **Goal A — Mandatory `E2_01_sym` Re-Audit of `chunk8`–`chunk12` `k = 31` Profiles (`reaudit_k31.json`):**
   - **Zero `PROVED` `k = 31` profiles reverted to `OPEN`:** Chunk 8's `59 / 232` `PROVED` list came exclusively from exact C++ `bnb_anew.cpp` (zero `E2_01` dependency), `0 / 232` profiles were LP-pruned under either `E2_01_orig` or `E2_01_sym`, and `0 / 5` `open_rank1..5` were pruned in Chunks 9–12. Global `k` sweeps (`k = 12, 13, 14` certs, `k = 15..33` sweeps) did **not** import `k31_profiles.py` / `E2_01`.
   - **HOWEVER, ALL `E2_01_orig`-based `k = 31` profile upper bounds in Chunks 8–12 were substantially inaccurate** (`E2_01_sym` witness error `<= 2.50e-16` vs `E2_01_orig` up to `1.46e-02`):
     - Across all `232` `k = 31` LP profiles, `E2_01_sym − E2_01_orig` ranged from **`-1.240483`** to **`+1.055216`** (median `-0.990955`).
     - At Chunk 12 strength (`P_3 + 3pt + tc_a0..a3 + t3_c0_full`, Ruiz-10, `tol=1e-7`, `n_proj=0`), Chunk 9's `c8_proved_bench` `[1,1,9,1,9,1,9]` jumped **`+0.8974`** (`+0.4791 → +1.376464`), `open_rank1` jumped **`+0.4298`** (`+1.7702 → +2.200030`), `open_rank2` jumped **`+0.3608`** (`+1.8072 → +2.168034`, now lower than `open_rank1`!), and `witness_k31` dropped **`-0.0390`** (`+2.6669 → +2.627927`).

2. **Goal B — `k = 15` Profile Closures Pushed from `71.21%` to **`89.77%`** (`+608` Newly `PROVED`!):**
   - Chunk 13 input: **`2,333 / 3,276` (`71.21%`)** `PROVED < τ`, **`943` `OPEN`**.
   - **Tier 1 (`tier1_t3_k15.py`):** Exact `N[u]` neighborhood bounds (`row_n2`, `row_n3`) + exact 3-layer `T_3` active-triple decomposition (`782` unique queries, `22.1s`, Python brute-force cross-check `3.33e-16`) → **`+555 / 943` newly `PROVED < τ`** (`2,888 / 3,276`, `88.16%`).
   - **Tier 2 (`tier2_t4_k15.py`):** Exact `T_4` (`Python` brute-force diff `2.00e-15`) + exact C++ B&B → **`+1 / 1`** last 4-layer `[0,3,4,0,4,0,4]` (`max_checked = -1.778800`), **`+13 / 13`** consecutive 5-layer, **`+3 / 39`** `1+4` 5-layer (`+17` newly `PROVED`, `2,905 / 3,276`, `88.68%`).
   - **Tier 3 (`tier3_1p4_k15.py` + reversed 8-core `[0,2,0,2,3,3,5]`):** **`+36 / 36`** remaining `1+4` 5-layer profiles `PROVED < τ` (`35/36` via `fix J_1` exact 4-layer B&B, `[0,2,0,2,3,3,5]` via reversed `[2,5,3,3,2]` 8-core B&B in `3.19s`, `68,297/72,716` skipped, `0` survivors).
   - **Net `k = 15` status:** **`2,941 / 3,276` (`89.77%`) `PROVED < τ`**, **`335` `OPEN`**.
   - **Complete structural milestones at `k = 15`:**
     - **100%** of `≤ 5`-layer profiles (`0, 1, 2, 3, 4, 5` nonzero layers) **`PROVED < τ`** (`100/100` 4-layer, `320/320` 5-layer!).
     - **100%** of `n_10 ≥ 1` profiles **`PROVED < τ`**.
     - **100%** of `max_s ≥ 7` profiles **`PROVED < τ`** (`25/25`).
     - Remaining **`335` `OPEN`** profiles consist exclusively of **`205` 6-layer** (`1` zero) and **`130` 7-layer** (`0` zeros), all with `max_s ∈ {3, 4, 5, 6}`.

---

## 1. Goal A — `k = 31` `E2_01_sym` Reconciliation

### 1.1 `E2_01_sym` vs `E2_01_orig` Audit (7 Real `C_7^3` Witnesses)
- Max `e01_sym_err`: **`2.50e-16`** (`<= 1e-14` PASS on all 7 witnesses: `k32: 2.22e-16`, `k33: 2.50e-16`, `k31: 1.94e-16`, `k28: 1.11e-16`, `k26: 9.02e-17`, `k13: 1.39e-17`, `k15_00005010: 2.78e-17`).
- Max `e01_orig_err`: **`1.46e-02`** (`k28`).

### 1.2 All `232` `D_7`-Canonical `k = 31` Profiles LP (`orig` vs `sym`)
- `E2_01_orig`: `infeas = 0`, `pruned < τ = 0`, `min = +0.318757`, `max = +4.408714`.
- `E2_01_sym`: `infeas = 0`, `pruned < τ = 0`, `min = +1.373973`, `max = +3.336586`.
- Shift (`sym − orig`): `min = -1.240483`, `median = -0.990955`, `max = +1.055216`.

### 1.3 Chunk 12-Strength (`P_3 + 3pt + tc_a0..a3 + t3_c0_full`) `E2_01_sym` Reconciliation Table

Every `C14_sym` solve satisfies `minZ_raw > 0`, `miny_raw > 0`, `n_proj = 0`, `stat_n40_inf <= 1.5e-06`, and all 10 required residual fields are stored in `results.json` and `reaudit_k31.json`.

| Tag | Profile | C8 `orig` LP | C14 `sym` LP | C9 `orig` RIG | C12 `orig` RIG | **C14 `sym` RIG** | `Δ` (`sym − C12`) | `minZ` / `miny` | `stat_n40_inf` | Status |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `c8_proved_bench` | `[1,1,9,1,9,1,9]` | `+0.3188` | `+1.3740` | `+0.4791` | *(n/a)* | **`+1.376464`** | *(+0.8974 vs C9)* | `+1.5e-08 / +1.4e-11` | `4.5e-07` | `AlmostSolved` |
| `witness_k31` | `[3,7,3,5,5,3,5]` | `+4.2526` | `+3.0705` | `+2.6706` | `+2.666893` | **`+2.627927`** | **`-0.038965`** | `+4.0e-08 / +3.8e-11` | `2.4e-07` | `AlmostSolved` |
| `open_rank1` | `[1,4,6,1,9,1,9]` | `+2.7122` | `+2.2853` | `+1.8094` | `+1.770186` | **`+2.200030`** | **`+0.429844`** | `+2.3e-08 / +2.2e-11` | `2.1e-07` | `AlmostSolved` |
| `open_rank2` | `[1,5,5,1,9,1,9]` | `+2.8143` | `+2.2245` | `+1.8347` | `+1.807187` | **`+2.168034`** | **`+0.360847`** | `+7.8e-08 / +1.8e-10` | `1.5e-06` | `AlmostSolved` |
| `open_rank3` | `[1,4,6,3,7,1,9]` | `+3.0261` | `+2.5218` | `+2.3843` | `+2.352743` | **`+2.339852`** | **`-0.012892`** | `+2.5e-08 / +2.4e-11` | `4.6e-07` | `AlmostSolved` |
| `open_rank4` | `[1,4,6,2,8,1,9]` | `+3.0777` | `+2.5299` | `+2.3026` | `+2.275564` | **`+2.359266`** | **`+0.083702`** | `+2.9e-08 / +2.8e-11` | `4.4e-07` | `AlmostSolved` |
| `open_rank5` | `[1,7,3,2,8,1,9]` | `+3.0822` | `+2.4551` | `+2.1656` | `+2.110597` | **`+2.301496`** | **`+0.190898`** | `+7.6e-09 / +7.2e-12` | `1.3e-07` | `AlmostSolved` |
| `sym_open_rank5` | `[3,3,7,3,5,3,7]` | `+3.2350` | `+2.5299` | *(n/a)* | *(n/a)* | **`+2.297963`** | *(new top-5 sym)* | `+2.4e-08 / +2.3e-11` | `6.2e-07` | `AlmostSolved` |

*(Note: `c8_proved_bench` `[1,1,9,1,9,1,9]` remains `PROVED` via Chunk 8's exact C++ enumeration `max_pure = -1.485637`; only Chunk 9's SDP bound `+0.4791` was corrupted by `E2_01_orig`. Under `E2_01_sym`, the 5 lowest LP `OPEN` profiles are `[1,5,5,1,9,1,9]`, `[1,4,6,1,9,1,9]`, `[1,7,3,2,8,1,9]`, `[1,4,6,3,7,1,9]`, `[3,3,7,3,5,3,7]`.)*

---

## 2. Goal B — `k = 15` Profile-Splitting Closure Ladder (`3,276` Total)

| Stage | Method | Newly `PROVED < τ` | Cumulative `PROVED` | Remaining `OPEN` |
|---|---|---:|---:|---:|
| Chunk 13 (baseline) | Fixed `E2_01_sym` LP + `6` `n_10≥1` + `4` 3-layer | — | `2,333 / 3,276` (`71.21%`) | `943` |
| **Chunk 14 Tier 1** | Exact `N[u]` (`row_n2`, `row_n3`) + exact `T_3` active-triple bound | **`+555`** | `2,888 / 3,276` (`88.16%`) | `388` |
| **Chunk 14 Tier 2** | Exact `T_4` + exact C++ B&B (`1` 4-layer + `13` consec-5 + `3` 1+4) | **`+17`** | `2,905 / 3,276` (`88.68%`) | `371` |
| **Chunk 14 Tier 3** | Exact C++ `fix J_1` 4-layer B&B on remaining `36` `1+4` 5-layer | **`+36`** | **`2,941 / 3,276` (`89.77%`)** | **`335`** |

### Remaining `335` `OPEN` `k = 15` Profiles & Sharpest Next Attack
- **By nonzero layers:** `0–5: 0`, **`6: 205`**, **`7: 130`**.
- **By `max_s`:** `max_s ≥ 7: 0`, `max_s ∈ {3, 4, 5, 6}` only.
- **Hardest remaining `tier1_ub`:** `[2,2,2,2,2,2,3]` (`+0.4761`), `[1,3,2,2,2,2,3]` (`+0.4676`), `[1,3,1,3,2,2,3]` (`+0.4663`), `[1,3,1,3,1,3,3]` (`+0.4319`), `[1,2,2,2,3,2,3]` (`+0.3782`).
- **Key lesson on exact `k = 15` 6/7-layer B&B:** Always orient layers so the **smallest** layer sits in the innermost loop (`[2,5,3,3,2]` ran in `3.19s` vs hours for `[2,2,3,3,5]`), and combine with exact 2-color / `T_4` / `P_3` bounds to attack the final `335` profiles (`205` 6-layer, `130` 7-layer) toward `19 / 35`!

---

## 3. Deliverables & Verification
- `script.py` — aggregates receipt JSONs into `results.json`; `--verify-only` checks strict RFC 8259 JSON, `e01_sym_err <= 1e-14`, all 10 required residual fields across all 8 `k = 31` SDP blocks, exact `2,941 + 335 = 3,276` accounting, and zero forbidden files.
- `results.json`, `REPORT.md`, `reaudit_k31.py`/`reaudit_k31.json`, `tier1_t3_k15.py`/`tier1_t3_k15.json`/`t3_cache_k15.json`, `tier2_t4_k15.py`/`tier2_t4_k15.json`, `tier3_1p4_k15.py`/`tier3_1p4_k15.json`.
