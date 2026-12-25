# Move 40 — Zero-Matmul Bitwise Suite: Track M `d=7,8` (`I_367` Patch), `C_7^2/C_7^3 ⊠ Q_H` & `M_0` JSR Switching, All-Orbit `C_7^7[(1^7)]`, `H_9^3` `odd-F_1` SDP & Parity Calibration

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 34/34`, zero-shared-code zero-matmul verifier [`checks/verify_move40.py`](checks/verify_move40.py), `-B -W error`) |
| Started | 2026-12-24 |
| Question | Execute Convocation 9 Move 40 strictly zero-matmul (`uint8 Z/256Z` bitshifts/XOR/popcount/ternary LUTs + Rader-7 butterflies, AST-verified): (40A) extend proportional-rank Track M to `d=7,8` (`theta=1/2`); (40B) upgrade `C_7^2/C_7^3 ⊠ Q_H` via 2-out/3-in ILS & inspect multi-coset `M_0` switching; (40C) test all-orbit `vt'(C_7^7[(1^7)])`, `H_9^3` exact `odd-F_1` vs full Schrijver SDP, and `Z/256Z × Z/3Z` parity calibration quartet. |
| Builds on | [`Move 38`](../2026-12-24_move38-zero-matmul-bitwise-trackm-trackw-qh-and-thetalin/README.md) · [`Move 39`](../2026-12-24_move39-zero-matmul-caysq-h9-parity-and-k2-radon-cones/README.md) · [`Convocation 9`](../2026-12-24_convocation9-post-move37-review-board-and-blackboard/README.md) |
| Assumption it breaks | Pushes Track M proportional-rank test to `(8,4)` (`d=8`, `theta=1/2`, escaping `unif_Ik` local basin via `lean_I367`), tests `C_7^3 ⊠ Q_H` (`16,807v`) with 2-out/3-in moves, and expands `C_7^7[(1^7)]` dual & `H_9^3` `odd-F_1` checks without any matrix multiplication. |

## Summary of Results (`wick` CPU, `CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`)

Independently verified locally by [`checks/verify_move40.py`](checks/verify_move40.py) (**`34/34 PASS, 0 FAIL`**, AST gate: **`6` files / `23,318` nodes / `0` violations**, single-threaded `-B -W error`). Remote `wick:/home/callard/shannon/move40_work/` deleted and verified `WICK_CLEAN`.

---

### 1. Track 40A — Proportional-Rank Track M `d=7,8` (`Rader-7` Zero-Matmul FISTA)

Scripts: [`move40a_trackm_proportional_d7_d8_wick.py`](move40a_trackm_proportional_d7_d8_wick.py) (`67.04s`) · [`move40a_multiseed_patch_wick.py`](move40a_multiseed_patch_wick.py) (`101.85s`) · [`move40a_i367_d8_patch_wick.py`](move40a_i367_d8_patch_wick.py) (`120.23s`).  
Outputs: [`move40a_trackm_proportional_d7_d8_wick_out.json`](move40a_trackm_proportional_d7_d8_wick_out.json) · [`move40a_multiseed_patch_out.json`](move40a_multiseed_patch_out.json) · [`move40a_i367_d8_patch_out.json`](move40a_i367_d8_patch_out.json).

- **Calibration & Fekete:** `rader7_dft_err = 2.49e-14`, `c5_4_kf_err = 2.22e-16`; Fekete super-multiplicativity `max_viol = 0.00e+00` across every run (`18` pairs orig, `21` pairs multiseed) for both `beta = 1.0` and `beta = 100.0`.
- **Honest disclosure — basin traps caught & fixed:**
  1. Initial `move40a_trackm_proportional_d7_d8_wick.py` (`unif_Ik` seed only) stayed inside the zero-gradient `E = 0` local basin (`ratio_Ik = 1.000000` on all `(d,k)`, `(8,4) = 13,084.4369`).
  2. `move40a_multiseed_patch_wick.py` (`exp_rand` + `P_4 x I_1` + Fekete) broke the basin on `k = 1` (`(2,1)..(5,1)`: **`ratio_Ik = 1.036639`** at `beta=1`, **`1.033478`** at `beta=100`), but remained at `ratio_Ik = 1.000000` for `k >= 2` because it omitted Move 38A's `lean_I367` (`C_7^5`) seed.
  3. `move40a_i367_d8_patch_wick.py` added `lean_I367` (`ps367Slice0..6` from `SmallPowers.lean`), recovering Move 38A's `(6,3) = 1223.1361 / 1217.5839` and `(7,3) = 4057.9585 / 4039.5381`, and strictly beating `108·vt_7^4 = 13,084.4369` on **`(8,4)`** at both `beta = 1.0` and `beta = 100.0`!

| `(d, k)` | `theta` | `beta = 1.0` `psi` (`ratio_Ik`) | `E_dk` (`beta=1`) | `beta = 100.0` `psi` (`ratio_Ik`) | `E_dk` (`beta=100`) | Best seed (`b=1 / b=100`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `(2, 1)` | `1/2` | `10.3177` (`1.036639`) | `2.75e-02` | `10.2862` (`1.033478`) | `-8.62e-14` | `exp_rand_3 / exp_rand_3` |
| `(5, 1)` | `1/5` | `376.7732` (`1.036639`) | `2.75e-02` | `375.6244` (`1.033478`) | `-1.13e-13` | `fek_1_0x4_1 / fek_2_0x3_1` |
| `(5, 2)` | `2/5` | `371.5992` (`1.017598`) | `1.31e-02` | `367.0107` (`1.005033`) | `2.21e-06` | `lean_I367 / lean_I367` |
| `(5, 3)` | `3/5` | `368.6735` (`1.014991`) | `7.11e-03` | `367.0000` (`1.010384`) | `-2.30e-09` | `lean_I367 / lean_I367` |
| `(5, 4)` | `4/5` | `367.5518` (`1.025798`) | `2.23e-03` | `367.0001` (`1.024259`) | `-2.50e-07` | `lean_I367 / lean_I367` |
| `(6, 3)` | `1/2` | `1223.1361` (`1.014991`) | `7.11e-03` | `1217.5839` (`1.010384`) | `-2.37e-09` | `fek_1_0x5_3 / lean_I367` |
| `(6, 4)` | `2/3` | `1219.4145` (`1.025798`) | `2.23e-03` | `1217.5842` (`1.024259`) | `-2.58e-07` | `fek_1_0x5_4 / lean_I367` |
| `(7, 3)` | `3/7` | `4057.9585` (`1.014991`) | `7.11e-03` | `4039.5381` (`1.010384`) | `-7.10e-10` | `fek_1_0x6_3 / lean_I367` |
| `(7, 4)` | `4/7` | `4045.6115` (`1.025798`) | `2.23e-03` | `4039.5388` (`1.024258`) | `-1.92e-07` | `fek_1_0x6_4 / lean_I367` |
| **`(8, 4)`** | **`1/2`** | **`13421.9925` (`1.025798`)** | `2.23e-03` | **`13401.8457` (`1.024259`)** | `-2.24e-07` | `fek_1_0x7_4 / lean_I367` |

- Note on `beta=100` `(8,4)`: `13,401.8457 = 367 · vt_7^3` (`+2.43%` over `108 · vt_7^4 = 13,084.4369`); `beta=1.0` `(8,4)` reaches **`13,421.9925`** (`+2.58%`, `log_vs_vt = 0.011181`).

---

### 2. Track 40B — `C_7^2 / C_7^3 ⊠ Q_H` (2-out/3-in ILS) & Multi-Coset `M_0` Switching

Script: [`move40b_qh_2out3in_and_jsr_switching_wick.py`](move40b_qh_2out3in_and_jsr_switching_wick.py) (`210.95s`) · Output: [`move40b_qh_2out3in_and_jsr_switching_wick_out.json`](move40b_qh_2out3in_and_jsr_switching_wick_out.json).

- **`C_7^2 ⊠ Q_H` (`2,401v`):** **`alpha >= 48`** (`40` active fibers: `32×1 + 8×2`), lifting to **`336`** in `C_7^5` (`336^(1/5) = 3.200869`, `0` edges verified independently).
- **`C_7^3 ⊠ Q_H` (`16,807v`):** **`alpha >= 145`** (`+1` over `I_3 × 48 = 144`; `137` active fibers: `129×1 + 8×2`), lifting to **`1,015`** in `C_7^6` (`1015^(1/6) = 3.170134`, vs `I_1120 = 3.222575`; `0` edges verified independently).
- **Important mathematical clarification on `M_0` (`35` unique fiber states, `weights in {1, 2}`, `deg in [8, 17]`, `0` self-loops):**
  - `m0_perron_rate = 15.368532` and `c7_cycle_root = 15.256595` are **SFT sequence-counting Perron roots** (counting compatible state sequences), **NOT** Shannon capacity bounds.
  - Independently computed **Karp max-plus cycle mean** on `M_0` is **`2.000000`** (best closed 7-walk total weight `14`, lifting to `98` in `C_7^4`).

---

### 3. Track 40C — All-Orbit `C_7^7[(1^7)]`, `H_9^3` `odd-F_1` SDP & `Z/256Z × Z/3Z` Calibration Quartet

Script: [`move40c_c77_allorbit_h9cube_and_parity_cal_wick.py`](move40c_c77_allorbit_h9cube_and_parity_cal_wick.py) (`790.84s`) · Output: [`move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json`](move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json).

- **Part 1 — All-orbit `C_7^7[(1^7)]` (`5,040v`, `n_e=5`, `n_eb=254`):**
  - Dual feasible certificate: `ub = 630.000000` (`raw = 630.000000`, `const = 630.000000`, `res = 0.00e+00`, `nz_eb = 0/254`, `c_e = [-270, -180, -90, -90, 0]`).
  - **Honest disclosure:** Despite `clique_init` having `min_eb_grad = -1.0965` at `lmax = 630.0000`, the coarse initial subgradient step `lr = 8.0 / sqrt(it)` jumped above `630` on `n_e` and never accepted a `< 630` iterate, so `vt'(C_7^7[(1^7)]) < 630` remains untested by a fine-step/exact dual solver.
- **Part 2 — `H_9^3` (`729v`, exact `Z_2` involution `[5,4,3,2,1,0,8,7,6]`, `n_diag=35`, `n_odd_F1=134`, `n_oth=5,239`, `SCS`):**
  - **`odd_F1_only`:** `status = optimal_inaccurate`, `val = 36.227515`, **`cbrt = 3.30886855`** (below `T1-1* k=3 = 3.309270`).
  - **`full_schrijver`:** `status = optimal_inaccurate`, `val = 36.225941`, **`cbrt = 3.30882064`**.
  - Together with Move 39B (`H_9^2 odd-F_1 = 3.30869938` vs `3.30865129`), `odd-F_1`-only captures **`99.0%`** of the full Schrijver gap from `vt(H_9) = 3.31353862` at both `k = 2` and `k = 3` (`k=1: 3.308519 -> k=2: 3.308651 -> k=3: 3.308821`).
- **Part 3 — Calibration Quartet (`Z/256Z` greedy clique cover + `GF(2)/GF(3)` rank bounds, all verified `>= alpha`):**

| Graph | `n` | `alpha` | `greedy_clique_ub` | `rk2(I+A)` | `rk3(I+A)` | `rk3(I-A)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5` | `5` | `2` | `3` | `5` | `4` | `5` |
| `C_7` | `7` | `3` | `4` | `7` | `6` | `7` |
| `Cbar_7` | `7` | `2` | `3` | `7` | `7` | `6` |
| `H_8` | `8` | `3` | `4` | `7` | `7` | `7` |
| `H_9` | `9` | `3` | `4` | `7` | `9` | `9` |
| `G_27` | `27` | `6` | `12` | `7` | `27` | `7` |

## Claims

| Claim | Status | Evidence | Independent check |
| :--- | :--- | :--- | :--- |
| Zero-matmul AST compliance across all Move 40 scripts + verifier | verified | `6` files, `23,318` AST nodes, `0` violations | `verify_move40.py` (`PASS`) |
| Track M `(8,4)` `I_367` patch beats `108·vt_7^4` (`+2.58%` `b=1`, `+2.43%` `b=100`); Fekete `max_viol=0` | numerical (`Rader-7` FISTA) | `move40a_i367_d8_patch_out.json` | `verify_move40.py` (`PASS`) |
| `C_7^2 ⊠ Q_H >= 48` (`lift 336`), `C_7^3 ⊠ Q_H >= 145` (`lift 1,015`); `M_0` Karp mean `= 2.0` (`perron=15.3685` is SFT counting) | exact witness verification | `move40b_qh_2out3in_and_jsr_switching_wick_out.json` | `verify_move40.py` (`PASS`) |
| `C_7^7[(1^7)]` all-orbit `ub=630.0 (nz_eb=0/254)`; `H_9^3 odd-F_1 = 3.308869` vs full `3.308821` (`optimal_inaccurate`, `99.0%` gap) | numerical (`SCS` / Lanczos) | `move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json` | `verify_move40.py` (`PASS`) |
