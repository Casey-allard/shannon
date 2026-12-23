# Team `Gamma-Verifier` — Chunk 14 Independent Audit Report

**Verdict:** **`OVERALL: PASS`** (`0` failures, `103.36 s`, exit `0`, `0` warnings under `-B -W error`)  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`  
**Deliverables:** [verify_chunk14.py](verify_chunk14.py) · [gamma_chunk14_report.json](gamma_chunk14_report.json) · [REPORT.md](REPORT.md) (strictly zero shared code imported from any of the 4 audited teams)

---

## 1. Hygiene & Isolation Audit (`PASS`)
- **Files checked:** `71/71` `.json` files pass strict RFC 8259 parsing (`parse_constant` rejects `NaN`/`Infinity`); `14/14` `.py` files pass `py_compile` to a temp dir under `-B -W error`.
- **Forbidden leftovers under `chunk14/`:** `0` `__pycache__` dirs, `0` `.pyc`, `0` iCloud `* 2.*`–`* 9.*` conflict files, `0` ELF/Mach-O/`.dylib`/`.so`/`.o`/`.a`/`.exe`/`.c` files, `0` `.npz`/`.npy`/`.log`/`.stdout` files.
- **AST audit (4 teams):** `0` `allow_nan=True`, `0` `time_limit` kwargs/dict keys. Noted `clang++` `subprocess.run`/`Popen` invocations in `alpha_d6_anew_k15_reaudit/tier{1,2,3}*.py` and `beta_asym_new_axiom/script.py` (all compiled cleanly in temp dirs; zero retained binaries under `chunk14/`).
- **Repository isolation (`git status --short`):** `0` tracked modifications inside `chunk1/`–`chunk13/`, `research/campaigns.json`, `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`. Reported separately: `3` pre-existing untracked `.dylib` files in `chunk11`/`chunk12` (`_pricing_2c.dylib`, `_pricing_t3.dylib`, `_pricing_t3a0_e02.dylib`) and `28` unrelated concurrent repo entries.

## 2. Isolated `--verify-only` Runs (`4/4 PASS`, `rc=0`, `0` Warnings, SHA-256 Unchanged)

| Team | Runtime | `results.json` SHA-256 (unchanged) | Status |
|---|---:|---|---|
| `beta_f1c_c73xk1` | `0.55 s` | `e1bab2ea007ca9391e8238d8e4b5156f1a499d9c40ca345370354aa9f732e5d1` | `PASS` |
| `alpha_d6_anew_k15_reaudit` | `0.04 s` | `b7d50b3fddff6fcad575581c391146cb62dc918fb183e44e21a0f865065e7abf` | `PASS` |
| `alpha_schrijver_globalk` | `55.41 s` | `d09dacdacaed3d5d8f0eee487068bbfd86e7a902b0034179c6e98df8517a9aba` | `PASS` |
| `beta_asym_new_axiom` | `0.67 s` | `03c6d4443e72d678886f76867bcd68db1fe7a1f22095298e8cfc00cceea2e923` | `PASS` |

## 3. Independent Zero-Shared-Code Mathematical Spot-Checks (`4/4 PASS`)

### `beta_f1c_c73xk1` (`0.062 s`)
- **Exact `Q^-1` identity:** Verified all `9` rows of `Q` are `K_4` cliques in `H_1 = C̄_9`, `det(Q) = 4`, and exact integer `Q @ (4 Q^-1) == 4 I_9`.
- **Independent `CLARABEL` `h_{TH(C_9)}`:** `N=70` (`[21,21,4^7]`): **`34.37680582`** (`r_0^3 h = 0.993290 < 1`); `N=71` (`[18,18,5^7]`): **`34.72666728`** (`r_0^3 h = 1.003399 > 1`). Confirmed `N=71` is exact minimum killing `|I|`.
- **Witnesses (`0` edges independently verified):** `ys_skew70` (`C_7^3 ⊠ H_1`, `67` verts, `0` edges, `h = 33.22979448`, diff `1.76e-08`), `c73c9_dls_2` (`C_7^3 ⊠ C_9`, `133` verts, `0` edges), and all `4` `C_7^3 ⊠ K_1` `297`-IS witnesses (`product_297`, `k1_warm297_rev`, `z3_k1_d1`, `z3_k1_d2`, all `0` edges).

### `alpha_d6_anew_k15_reaudit` (`0.092 s`)
- **`E2_01_sym` vs `E2_01_orig`:** Independently verified against true 2-layer slab `D_4`-symmetrized `C_7^2` pair vectors on all `5` `chunk8` witnesses: max `E2_01_sym` error **`4.72e-16`** (`<= 1e-14`), vs `E2_01_orig` error **`1.46e-02`**.
- **Chunk 8 `PROVED` `k=31`:** Confirmed `59/59` distinct `D_7` profiles in `chunk8/alpha_d6_anew_k31/k31_proved_59.json` carry exact B&B `max_pure < τ` and `is_count`, `0/232` LP-pruned under either `orig` or `sym`, and `any_chunk8_to_12_proved_k31_reverted = false`.
- **Residuals:** `8/8` `k=31` SDP reconciliation blocks contain all `10` required fields with `minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`, and `|RIG_UB - (dual_UB_proj + err_bnd)| == 0.0`.
- **Exact `k=15` accounting:** Independently enumerated all `3,276` `D_7`-canonical `k=15` profiles (`s_i ∈ 0..10`, `s_i + s_{i+1} ≤ 10`); verified `2,333 + 555 + 17 + 36 = 2,941` `PROVED`, `335` `OPEN` (`205` 6-layer, `130` 7-layer, `max_s = 6`), zero overlaps/duplicates across tier lists, and exact set equality `tier1_open - tier2 - tier3 == still_open_profiles`.

### `alpha_schrijver_globalk` (`35.463 s`)
- **`U_k` & `|V(H(U_k))|`:** Independently verified `0` internal edges and exact `|V|` on `c7_d5_k49_12300_00123` (`k=49, |V|=5,880`), `c7_d4_k16_03hyp` (`k=16, |V|=1,105`), `c5_d4_k5_2w1` (`k=5, |V|=328`), and `c5_d4_k5_1212` (`k=5, |V|=260`).
- **Unreduced full-matrix SDP note:** Unreduced `328x328` `CLARABEL` exceeded `4 min` on the `53,628`-pair dense KKT system; substituted **unreduced full-matrix `SCS` (`eps=1e-7`) + exact zero-symmetry primal/dual spectral certification** (`LB ≤ optimum ≤ UB`):
  - `c5_d4_k5_2w1`: `ϑ ∈ [18.860824, 18.862400]`, `ϑ' ∈ [18.629768, 18.629933]`, **`sch_gap ∈ [+0.230891, +0.232632]`** (matches reported `CLARABEL` `[+0.23243, +0.23248]`).
  - `c5_d4_k5_1212`: `ϑ' ∈ [19.999175, 20.000000]` (`total_drop ≈ -2.1e-07`), plus explicit valid `20`-IS verified.
- **Isomorphism & `k=49` witness spot-check:** Verified exact vertex/adjacency isomorphism `c7_d4_k21_1230_c00024 ≅ (C_7^3 \ N[<(1,2,3)>]) ⊠ C_7` (`|V|=1,078`). Both `c7_d5_k49_12300_00123_{theta,thetap}.json` pass schema, finiteness, `trace_err=0`, `e_max_abs=0`, `lam_min >= 0`, `y_min >= 0`, `min_ne >= 0` (`thetap`), `LB`/`UB` consistency, and `sch_gap_LB = +2.698645`.

### `beta_asym_new_axiom` (`10.070 s`)
- **Co-homomorphism & pushforward:** Verified `f = [0,4,6,3,1,5,5,2]` has `0` violations as `H̄_8 → C̄_7`; verified `y_1 = [0,0.5,0.5,0,0,1,1,0] ∈ STAB(H̄_8) ⊆ TH(H̄_8)` via exact algebraic PSD certificate `0.5(v_A v_A^T + v_B v_B^T)` on `K_3` cliques `{1,5,6}, {2,5,6}` of `H_8`, with `f_*(y_1)_5 = 2.0 > 1.0`. Independent `CLARABEL` gave `h_{TH(H̄_8)}(1_8) = 3.0000000001`.
- **Saved IS witnesses (`0` edges independently verified):** `H_8^3` (`33`), `H_8 ⊠ C_7^2` (`33`), `H_8^2 ⊠ C_7` (`33`), `H_8^2 ⊠ C_5` (`23`), `H_8 ⊠ K_1` (`27`).
- **Exact `HiGHS` MILP (zero `time_limit` cap):** `H_8 ⊠ C_7^2` target `m = [0,3,0,7,7,3,4,3]` (`294` vars, `301` rows, `6` `H_8` cliques) proved **`Infeasible` (`status=2`) in `10.055 s`**.
- **Theorem 2F & `C_7` polynomial rank:** `B = [[1,√2,1],[-√2,1,1],[1,1,1]]` has `‖(B - I)^3‖_F = 1.29e-15`, `ρ(B) = 1.000009 < 2`; `P(t) = ∏_{s∈{2,3,4,5}} (t - s)` over `F_7` is valid on `C_7` with `rank_{F_7}(P(x-y)) = 5`.
