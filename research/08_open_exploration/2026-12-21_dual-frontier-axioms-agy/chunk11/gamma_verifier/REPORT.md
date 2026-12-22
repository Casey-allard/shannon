# Team `Gamma-Verifier` — Chunk 11 Independent Audit Report

**Overall Verdict:** **`PASS`** (`overall_pass: true`, `failed_sections: []`, total runtime `53.474 s`)  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`  
**Zero-Shared-Code Guarantee:** No module from any of the 4 Chunk 11 team directories was imported by [verify_chunk11.py](verify_chunk11.py). All isolated `script.py` re-runs executed in `TemporaryDirectory` copies (zero writes to any team folder).  
**Outputs:** [verify_chunk11.py](verify_chunk11.py) · [gamma_chunk11_report.json](gamma_chunk11_report.json) (strict RFC 8259 JSON, `allow_nan=False`) · [REPORT.md](REPORT.md)

---

## 1. Hygiene, Isolation & Static Audit (`PASS`, `1.019 s`)

| Check | Result | Count |
|---|---:|---:|
| `__pycache__` directories under `chunk11/` | PASS | `0` |
| Banned extensions (`.pyc`, `.pyo`, `.dylib`, `.so`, `.o`, `.a`, `.npz`, `.npy`, `.log`, `.stdout`, `.stderr`) | PASS | `0` |
| iCloud conflict files (`* 2.*`, `* 3.*`) | PASS | `0` |
| Compiled ELF / Mach-O binaries (magic-byte scan) | PASS | `0` |
| `git status --short` hits in `chunk1/`–`chunk10/`, `research/campaigns.json`, `ShannonC7/`, `papers/`, `RESULTS.md`, `02_discovery_stages/`, `05_exact_theta_stages/` | PASS | `0` (`28` unrelated concurrent repo entries noted separately) |
| `py_compile` across all `.py` files (compiled to temp dir) | PASS | `22 / 22` |
| Strict RFC 8259 JSON (`parse_constant` rejects `NaN`/`Infinity`/`-Infinity`) | PASS | `47 / 47` |
| AST scan: `allow_nan=True` | PASS | `0` |
| AST scan: `time_limit` caps | PASS | `0` |
| AST scan: `subprocess`/compiler invocations (informational) | OK | `6` (transient `clang`/`clang++` + `--fresh` runner; zero leftovers) |

---

## 2. Isolated `script.py` Re-Runs (`PASS`, zero warnings under `-W error`)

| Team | Args | `rc` | `max_diff` vs saved `results.json` | Runtime |
|---|---|---:|---:|---:|
| `alpha_2step_schrijver_d4` | `--verify-only` | `0` | `0.0` | `10.463 s` |
| `alpha_d6_anew_2color` | *(default)* | `0` | `0.0` | `0.053 s` |
| `beta_beyond_matrix` | *(default)* | `0` | `0.0` | `13.683 s` |
| `beta_f1c_k5_unc5` | *(default)* | `0` | `0.0` | `4.651 s` |

---

## 3. Independent Mathematical Audits (Zero Shared Code)

### 3.1 `alpha_2step_schrijver_d4` — `PASS` (`18.262 s`)
- Recomputed constants from scratch: `ϑ(C_7) = 3.3176672074`, `ϑ(C_7)^4 - 2 = 119.1521932053`, `ϑ(C_7)^3 - 3 = 33.5172827975`, `ϑ(C_5)^4 - 2 = 23.0`.
- **Full-matrix (`2239×2239` / `2240×2240`, NO Artin–Wedderburn transform!) verification of saved `C_7^4` raw primal (`Z_tilde` from `d4_*_drs*.json`) and dual (`W_e, Y_ne ≥ 0` from `d4_*_deep.json`) witnesses:**
  - `u = (0,0,0,3)`: `|V|=2239`, exact orbit counts match; `UB = 118.6535330` (`-0.4986602` vs `ϑ^4 - 2`, exact match to reported truncated UB); `LB = 118.5769750`, `tr = 1.0`, `e_res = 0.0`, `min_ne = 0.0`, `min_eig = +9.995e-14`; `RIG sch_gap ≥ +0.1424400`.
  - `u = (3,3,3,3)`: `|V|=2239`, exact orbit counts match; `UB = 119.1408818` (`-0.0113114`); `LB = 119.1144371`, `tr = 1.0`, `e_res = 0.0`, `min_ne = 0.0`, `min_eig = +9.997e-14`; `RIG sch_gap ≥ +0.0083719`.
  - `u = (2,2,2,2)`: `|V|=2240`, exact orbit counts match; `UB = 119.1452196` (`-0.0069736`); `LB = 119.1200401`, `tr = 1.0`, `e_res = 0.0`, `min_ne = 0.0`, `min_eig = +9.997e-14`; `RIG sch_gap ≥ +0.0041901`.
- **`C_5^4` 2-step `u = (2,2,2,2)` control:** Exact closed-form Lovász umbrella dual `M = 23 I - 23 P P^T` (`|V|=464`, `diag_err = 1.42e-14`, `ne_err = 1.04e-14`, `λ_max = 23.000000000000146`) proves `ϑ(H_u) ≤ 23.0` to machine precision; saved `DRS` receipt gives `LB = 22.9999725` (`dist = 2.49e-7`).
- **`C_7^3` 3-step `{0, (2,2,2), (5,5,5)}`:** Verified `0`-edge independent set and `|V|=264`; independent `S_3 × Z_2` `CLARABEL` solved `ϑ = 32.7213988`, `ϑ' = 32.3205052`, `sch_gap = 0.4008935` (matching `REPORT.md` `32.721398 / 32.320508 / 0.400890` to `≤ 3.5e-6`, strictly bounded above by `goal_b_complete_table` `ADMM_FULL_RIGOROUS_UB` `32.738218 / 32.326671`).

### 3.2 `alpha_d6_anew_2color` — `PASS` (`0.073 s`)
- Zero leftover `.c`/`.dylib`/`.so`/`.o` artifacts.
- **All `38` residual blocks** across `sweep_2color_summary` (`22`), `k15_push_t3_a0` (`2`), `k15_t3_c0_dx2_probe` (`2`), and `k31_profile_pruning_2color` (`12`) contain ALL 10 required fields, all finite, `RIG_UB ≥ dual_UB_proj - 1e-12`, and `RIG_UB == dual_UB_proj + err_bnd` (to `1e-9`). All `best_strict_rig` AND all `final` blocks satisfy `minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`.
- Mandatory audit gate receipts verified: `audit_2color.json` (`nosym max_diff ≤ 1e-12`, `32,198` `pool_v5` vectors `max_viol = 0.0`, all 6 witnesses `max_viol ≤ 1e-12`, `max_map_err ≤ 1e-12`); `audit_t3_a0.json` (`32,198` `pool_v5` vectors `max_viol = 0.0`, all 6 witnesses `cg_max_viol ≤ 1e-12`, `map_err ≤ 1e-12`).
- Independently verified all 6 real `C_7^3` witnesses (`k32, k33, k31, k28, k26, k13`) from `chunk7`/`chunk8`: `0` edges in `C_7^3`, and `0` failures of the 2-color & 3-layer slab disjointness/IS axioms across all `3,912` `(w, axis, sgn, slab)` instances (`k32: 768, k33: 792, k31: 744, k28: 672, k26: 624, k13: 312`).

### 3.3 `beta_beyond_matrix` — `PASS` (`4.686 s`)
- Verified `C̄_9 ≅ H_1` via `i ↦ 4i mod 9` (exact matrix match).
- **`C_7 ⊠ K_1` (`567` verts):** saved `27`-IS witness verified (`27` distinct vertices, `0` edges).
- **Induced `C̄_7` embedding:** `emb = [0, 9, 18, 27, 36, 46, 80]` matches `C̄_7` on `21/21` pairs.
- **`I_8` + `y_t ∈ TH(K1bar)` pullback-defeating witness:** `I_8` has `8` distinct vertices and `0` edges in `C_7 ⊠ K_1`; independent `CLARABEL` confirmed `h_{TH(K1bar)}(m_emb) = 3.3176672079 = ϑ(C_7)`, `y_emb` matches saved `y_emb_nonzero` to `8.34e-10`; direct PSD checks certify `M_emb, M_{e02}, M_t ≽ 0` (`min_eig ≥ -6.2e-10`, `edge_err ≤ 5.7e-12`). At all 5 tested `r_0` (`1/ϑ(C_7)`, `0.3015`, `0.302`, `0.304`, `0.3068575818`), all `324` `D_9 × D_9` pullback cuts satisfy `y_t(g(emb)) ≤ 1/r_0`, `1^T y_t ≤ 9`, and `r_0 m(I_8)^T y_t = 1 + r_0 t > 1` for every `r_0 > 1/ϑ(C_7)`.
- **`H̄_2 = K_{16/7}` circulant `I + A_8`:** fits `H̄_2` over all `q ∈ {2,3,5,7}` and has exact mod-`q` rank `8` over `GF(2), GF(3), GF(5), GF(7)`.

### 3.4 `beta_f1c_k5_unc5` — `PASS` (`0.518 s`)
- All `15 / 15` saved `C_7^3 ⊠ C_5` witnesses (`1,715` verts, incl. `|I|=73` and best `h_D` `[2,2,31,2,31]`): verified `0` edges and exact fiber profile `m` (encoding `w = v % 5`).
- All `21 / 21` saved `C_7^4 ⊠ C̄_7` witnesses (`16,807` verts, incl. `|I|=231` and `|I|=216` with `h_D=108.0`): verified `0` edges and exact fiber profile `m` (encoding `w = v % 7`).
- All `20 / 20` saved lifted `Z_7^2` witnesses in `k5_cb7_z72_ystar_results.json`: verified `0` edges and exact size `196 ≤ 196`.
- Independent `CLARABEL` `h_D(m)` spot-checks (all `abs_diff < 5e-6`):
  - `[9,9,24,9,24]`: `34.70450764` vs saved `34.70450851` (`diff = 8.70e-7`)
  - `[2,2,31,2,31]`: `33.34863157` vs saved `33.34863221` (`diff = 6.40e-7`)
  - `[15,14,15,14,15]`: `32.66049696` vs saved `32.66049708` (`diff = 1.20e-7`)
  - `[34,36,39,34,35,18,20]`: `108.00000003` vs saved `108.00000473` (`diff = 4.70e-6`)
  - `[33]*7`: `107.54174492` vs saved `107.54174492` (`diff = 6.20e-11`)
  - `[28]*7`: `91.24754114` vs saved `91.24754114` (`diff = 3.08e-11`)

---

## 4. Non-Blocking Audit Notes (Minor Observations)
1. **`alpha_2step_schrijver_d4` `theta_LB` raw-orbit persistence:** The 3 DRS Lovász `theta_LB` receipt files (`d4_0003_theta_lb_118_80.json`, `d4_3333_theta_lb_119_150.json`, `d4_2222_theta_lb_119_150_10k.json`) save summary scalars (`best_rigorous_LB`, `best_info.min_eig_z`, `history`) rather than raw `Z_tilde` orbit vectors (unlike `d4_*_drs*.json`, which save full `witness_z_tilde_orbits`, and `d4_*_deep.json`, which save full `witness_w_e` and `witness_y_ne_nonzero`).
2. **`alpha_2step_schrijver_d4` `C_5^4` `CLARABEL` final-round status:** All 4 `goal_a_C5_4_2step_clarabel` rows encountered `NumericalError` on their last cut-addition round (round `6` on `(0,0,0,2)`, round `1` on `(0,0,2,2)` and `(0,2,2,2)`, round `2` on `(2,2,2,2)`), retaining the preceding `Solved` round with small non-edge negativity (`tp_min_ne ∈ [-1.77e-3, -1.04e-4]`). Exact `ϑ = 23.0` on `(2,2,2,2)` is independently certified above via our closed-form Lovász umbrella dual (`1e-14`) and saved `DRS` primal (`LB = 22.9999725`).
3. **Runtime compiler notes:** `alpha_d6_anew_2color` compiles transient C99 `.dylib`s via `clang` inside `twocolor_slab.py`, `threelayer_slab.py`, and `threelayer_c0.py`; `beta_beyond_matrix/script.py` compiles a transient C++20 binary via `clang++`. Zero compiled binaries or source stubs remain anywhere under `chunk11/`.
