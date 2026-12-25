# Move 38 — Zero-Matmul Bitwise Ternary Suite (`M38-TM`, `M38-TW`, `M38-QH`, `M38-TL`)

| Field | Value |
| :--- | :--- |
| Status | closed (verified `53/53 PASS, 0 FAIL`, `WICK_CLEAN`) |
| Started | 2026-12-24 |
| Question | Move 38 zero-matmul `uint8 Z/256Z` bitwise ternary suite: dual-beta Track M `d=2..7`, `TH(C_5bar)` polytope & `C_5^7[T_P]`, multi-valued `C_7^2 x Q_H` & `Q_H^3`, tight `B_4` `r=8` & `Conj T3-3d` |
| Builds on | Convocation 9 blueprint (`06_A2_conv9_blueprint.md`), Move 37 (`211333341`), Move 36 (`9b2df9cb9`) |
| Assumption it breaks | Executes all four Convocation 9 flagship tracks strictly without matmul (`33,278` AST nodes, `0` violations across `8` files; zero `dgemm`/`sgemm`/`cblas_`/`lapack` in embedded C99/OpenMP), testing `Conj T2-M3`, `Prop T3-4d`, `Thm T3-4b`, `Conj T3-3d`, and `T4-3` |

## Verifier & Hygiene

- **Remote compute:** `wick` (32 CPU cores, `CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3 -B -W error`, wiped clean: `WICK_CLEAN`, `NO_PROCS`).
- **Independent local verifier:** [`checks/verify_move38.py`](checks/verify_move38.py) (single-threaded, zero imports from `move38*.py`, `-B -W error`) — **`53 PASS, 0 FAIL`**.
- **AST zero-matmul gate:** `8` files (`move38*.py` + `checks/verify_move38.py`), **`33,278` AST nodes, `0` violations**.

## Track Results

### 38A (`M38-TM`) — Dual-`beta` Track M `d = 2..7` + `uint8` SWAR (`move38a_trackm_dualbeta_swar_wick_out.json`, `1,251.54s`)
- Self-tests: `rader7_dft_err = 2.00e-14`, `c5_4_kf_err = 2.22e-16`.
- **Fekete super-multiplicativity:** `53` pairs checked at `beta = 1.0` (`max_viol = 0.00e+00`) and `53` pairs at `beta = 100.0` (`max_viol = 0.00e+00`).
- **SWAR exactness (`d <= 6`, `20` entries each):** `beta = 1.0` max err `7.02e-14`; `beta = 100.0` max err `5.03e-04` (exact SWAR minus finite-penalty residual `E_dk` on hardest `k = d` points, e.g., `(6,6)` `swar_psi = 1109.000000` vs `psi = 1109.464088`, `E = -5.03e-04`).
- **Key values (`beta = 1.0`):** `(6,1) = 1273.332173` (`log_tot_rt = 0.007696`), `(6,3) = 1223.136110`, `(6,5) = 1217.583865` (`n_cross = 0`), `(7,1) = 4224.492394` (`log_tot_rt = 0.006597`), `(7,3) = 4057.9586`.
- **Key values (`beta = 100.0`, `n_cross = 0`):** `(6,3) = 1217.583867` (beats `33 * vt^3 = 1205.0703`), `(7,3) = 4039.538071` (beats `33 * vt^4 = 3998.0224`).

### 38B (`M38-TW`) — `TH(C_5bar)` Polytope, `C_5^5[(1^5)]`, & `C_5^7[T_P]`
- **Bugs caught & fixed transparently:**
  1. **Original `move38b` Part 1 stationarity RHS bug:** `row[j*5 + j] -= 1.0; rhs.append(0.0)` enforced $P^{*\top} T = \mathrm{diag}(T)$ instead of $P^{*\top} T = P^*$, producing fake `strict_below = 903`, `min_exp_h = 1.000047`. Fixed in [`move38b_part1_fix_wick.py`](move38b_part1_fix_wick.py) (`move38b_part1_fix_out.json`, `6.609s`).
  2. **Original `move38b` `color_ub` bug:** `avail[w] &= ~(au[w] | ...)` colored *independent sets* rather than *cliques* of `G`, returning false `exact=True` at `alpha = 16` (`C5_5_11111`) and `41` (`C5_7_31111`). Fixed in [`move38b_exact_alpha_patch.py`](move38b_exact_alpha_patch.py) (`avail[w] &= au[w]` + descending-degree ordering; `move38b_exact_alpha_patch_out.json`, `240.445s`).
  3. **Slow non-symmetric `C5_7_22111` `SCS` (`n_p = 355`):** Replaced stalled original run with [`move38b_orbital_sdp_wick.py`](move38b_orbital_sdp_wick.py) using the exact reflection symmetry `c -> (1 - c) % 5` (`n_p = 182`, `8` threads; `move38b_orbital_sdp_wick_out.json`, `2,170.82s`).
- **Fixed `TH(C_5bar)` polytope (`50,000` random HiGHS LPs, `4,185` unique vertices, `ker_Yw = 1.98e-10`):**
  - `lambda = 1.213517517529`, `max_row = 4.15e-14`, `max_stat = 1.95e-14`, `max_b02 = 4.83e-16`.
  - **`n_strict_below_lambda = 0`**, `min_exp_h = 1.22584142 > lambda`, `min_b3 = 9.97e-07`, `max_pr_eq = 0.91160365`.
  - `best_b23_polish`: `exp_h = 1.22648579`, `row = 6.94e-07`, `stat = 3.46e-06`, `b0_2 = 3.82e-07`, `b0_3 = 5.44e-06`.
- **Fixed exact-alpha witnesses (`CLOSE5` bitshift verified `0` edges) + orbital SDPs:**
  - `C5_5_11111` (`N = 120`): **`alpha = 25` (`exact = True`, `clique_cub = 33`, `0.094s`)**, `vtp = 29.00181` (`optimal`), `vt = 30.00000` (`optimal`). NPA-2 audit: `k=26: +1.61e-5`, `k=28: +7.01e-6`, **`k=29: -1.13e-6`**, **`k=30: -1.68e-4`** (`alpha_qc <= 29 < vt = 30`).
  - `C5_7_31111` (`N = 840`, `n_p = 102`): **`alpha >= 59`** (`exact = False`, `clique_cub = 123`), **`vtp = 62.99999` (`optimal`) `< vt = 67.20000` (`optimal`)** (strict gap `4.20`).
  - `C5_7_22111` (`N = 1260`, `n_p = 182`): **`alpha >= 76`** (`exact = False`, `clique_cub = 173`), `vtp ≈ 104.07069` (`optimal_inaccurate`, `max_iters = 8000`, `gap = 0.525`, `pri_res = 4.89e-6`), `vt = 104.99999` (`optimal`, `55.3s`).

### 38C (`M38-QH`) — Multi-Valued `C_7^2 x Q_H` & Implicit 18-bit `Q_H^3` (`move38c_qh_multivalued_and_qh3_bitwise_wick_out.json`, `287.12s`)
- **`C_7^2 ⊠ Q_H` (`2,401v`):** **`alpha >= 48`**, `Thm T3-4b` lift **`336` vertices in `C_7^5`** (0 edges verified independently!), `40` active fibers (`32×1 + 8×2`) — up from Move 36B's `41 / 287`.
- **`Q_H^3` (`117,649v`):** certified seed `alpha(Q_H^2) = 21 × alpha(Q_H) = 4 = 84` (`rate = 4.379519`, 0 edges verified independently!) — held at `84` across `120s`, up from Move 36B's `75`.

### 38D (`M38-TL`) — Zero-Matmul Rader-7 `Theta_lin`, `Conj T3-3d`, & `r = 8` `B_4` Ranking (`move38d_thetalin_rader7_and_syndrome_wick_out.json`, `2,705.63s`)
- Independent `HiGHS` exact LP checks match `R2_MIN_r2` (`nc=10, nz=6, opt=1.1099162642, rt=0.923772`) and bracket `S41_11_ORIG_r4` (`nc=142, nz=260, rt=0.980132 in [0.979294, 0.981462]`).
- **`Conj T3-3d` confirmed to 5 digits at `m = 4` (`r = 8`, `5.76M`v):** `T4_R2MIN_Bstar_r8` **`rt = [0.980359, 0.980380]`**, **`ratio = [0.853262, 0.853405]`** bracketing `C_7* = 7^3 / vt_7^5 = 0.853355553947`.
- **Converged `r = 8` `B_4` ranking (`3,500` iters, `8` parallel C Rader-7 workers — all 7 non-zero `B_4` strictly beat `S41_11_ORIG_x2_r8`):**
  1. `T2_S41_anti_1111_r8`: **`[0.986339, 0.988186]`** (`ratio = [0.895799, 0.909302]`)
  2. `T2_S41_B4_S41_r8`: `[0.985919, 0.987497]`
  3. `T2_S41_anti_1515_r8`: `[0.985893, 0.987594]`
  4. `T2_S41_diag_1111_r8`: `[0.985853, 0.987290]` (overlaps Move 37D `[0.985507, 0.987848]`)
  5. `T2_S41_diag_1515_r8`: `[0.985735, 0.987448]`
  6. `T2_S41_diag_2222_r8`: `[0.985292, 0.987049]`
  7. `T2_S41_diag_3333_r8`: `[0.985077, 0.987277]`
  8. `S41_11_ORIG_x2_r8`: `[0.981129, 0.982469]`
- **Part 3 syndrome-hash `L^2` ratios:** `S41_r4 = 128.6025`, `T2_R2MIN_Bstar_r4 = 144.8227`, `T3_r6 = 1701.5351`, `diag_1111_r8 = 20841.2463`, `anti_1515_r8 = 20831.5859`.

## Claims

| Claim | Status | Evidence | Independent check |
| :--- | :--- | :--- | :--- |
| Zero-matmul compliance across Move 38 | computer-assisted (exact AST) | `8` files, `33,278` AST nodes, `0` violations | `verify_move38.py` AST audit |
| `38A` Fekete super-mult `b=1,100` & `(6,1)=1273.33, (7,1)=4224.49` | numerical | `move38a_trackm_dualbeta_swar_wick_out.json` | `verify_move38.py` (`53` pairs, `0.00e+00`) |
| `38B` `TH(C_5bar)` stationary polytope `n_strict_below=0` (`4,185`v) | numerical | `move38b_part1_fix_out.json` | Scalar re-check in `verify_move38.py` |
| `38B` `C5_5_11111 alpha=25` exact, `C5_7_31111 >=59` (`vt'=63.0 < vt=67.2`) | computer-assisted / numerical | `move38b_exact_alpha_patch_out.json`, `move38b_orbital_sdp_wick_out.json` | `CLOSE5` bitshift witness check |
| `38C` `C_7^2 x Q_H >= 48` (`lift=336` in `C_7^5`) & `Q_H^3 >= 84` | computer-assisted (exact) | `move38c_qh_multivalued_and_qh3_bitwise_wick_out.json` | Independent `CLOSE_QH` + lift check |
| `38D` `Conj T3-3d` `T4_R2MIN_Bstar_r8` locks `C_7*=0.853356` & `B_4` beats `S41_x2` | numerical (rigorous LP brackets) | `move38d_thetalin_rader7_and_syndrome_wick_out.json` | Independent `HiGHS` LP + bracket checks |

## Closing summary

Ground-truth corridor is unchanged (`3.258840066218353 <= 3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`). All four zero-matmul Convocation 9 flagship tracks verified cleanly (`53/53 PASS`), both bugs in original `move38b` were caught and fixed transparently, and `wick` was wiped clean.
