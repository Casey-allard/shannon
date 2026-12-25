# Move 53 — Convocation 13 Contradiction Proof Falsifier Suite (`M53-1..5`)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · Zero-MM AST: **`21,609` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=43 failed=[]`**_

## Question Executed

> Run 100% of Convocation 13's reconciled contradiction-proof blueprint (`M53-1..5`, zero conic solvers, all 7 calibration targets incl. `assert len(periods) == 1` on `KF_chiral` & `I_3^{ch}(f)`, `Cbar_7` away from `{0,1}^n`, `17-B3 S_x^{(2m)}`) to decide `Conjecture T1-C1`, unweighted `V_Q` distance, `S_n` sub-cube carving, non-product `I+T`, and `17-B3`-immune multi-vertex `Cov(Y_Lov)`.

## Summary of Verified Results (Details in [`PROOF_NOTE_M53.md`](PROOF_NOTE_M53.md))

- **`M53-1` (`m53a_hperp_staircase_and_t1c1_wick.py`, `2.4 s`, `PASS`):** **`T1-C1 = PASS (0 cex)`** across exhaustive `codim=1` (`n=3..9`), exhaustive `codim=2` (`n=4..7`, `142,480` multisets, `5,454` tight; first tight at `n=6` `(H^\perp)^2` = `0.25474932`), `2.23M` guided/random `codim=2..4` (`n=5..10`), & `605` nonlinear fiber-twisted `u_1`-tight sets (`C_7^{4..6}`). `KF_chiral × V_1 = 0.018400 @ 0.650`, `Cbar_7^3 H^\perp = 9.392813`, `0` violations of exact single-coord `mu_k` inequality on `(H^\perp)^2`.
- **`M53-2` (`m53b_dft6_ri_carving_nonprod_cov_wick.py`, `103.5 s`, SPLIT):** Exact `C_5` controls (`I_5, p=1 KF_ch, p=1 I_3^{ch}`): `S_1+S_2<=5.5e-33, distL2/M=0, VarY=0, S05=0`. `S_2/(S_1+S_2) = 0.814–0.909` (`C_7^8: 0.881`). **`KILL` unweighted `dist_{L^2}(1_I,V_Q)^2/M`:** decays `0.0672 -> 0.0120` (`d=7->8 ratio = 0.588 < 0.85`). **`S_{0.5}` explodes `6 -> 16 -> 82 -> 1,033 -> 27,981 -> 191,959`** (`3.34%` at `C_7^8`), `batch_ej = 0.912–0.940 < 0.95682`.
- **`M53-3` (`KILL` full-active `k=n`):** `C_5` controls `gain === 1.000000`. Full-active `k=n` `S_n`-carving collapses to `I_n` or `+O(1)` halo past `mu_n R_1^n > 1.025` (`C_7^{3,4}@0.60: g=1.0`, `C_7^5@0.58..0.62: mu=0.014..0.003`, `C_7^6@0.60..0.62: mu=0.007..0.002`, `C_7^{7,8}: g=1.0`). Mixed passive `k=4<n` at `0.62` (`C_7^{6,7,8}`) rides passive `T_right` (`8×`/`16×`).
- **`M53-4` (`KILL` standalone `I+T`):** `T_tot/DC_k in [1.002, 1.047] > 1` on `C_7^{2..8}@0.58^{n//2}`; non-product `T` adds `+0.0136` on `C_7^8@0.58^{n//2}` (`1.0762` vs `1.0626`), **but** collapses to `sz=1..4` at `0.58^n` and **`sz=1` (`gain=1.0000`) on ALL `C_7^{3..8}` at `0.60^n`**. `D`-hist ratio `1.0106–1.0109` on `I_n+T_all@0.58^n`.
- **`M53-5` (sharp `d=6` jump):** `C_7^{3..5}` sit inside `1 sigma` (`z=+0.03, +0.35, -0.22`); **`C_7^6` jumps to `corr1=+0.6554` vs `+0.5972±0.0041` (`z=+14.20`)**, `C_7^{7,8}: +0.7976/+0.7868` (`corr2: +0.5386/+0.5152`). Needs exact-density-matched random-MIS null in Move 54.

## Artifacts & Reproduce

- [`PROOF_NOTE_M53.md`](PROOF_NOTE_M53.md) · [`m53a_hperp_staircase_and_t1c1_wick.py`](m53a_hperp_staircase_and_t1c1_wick.py) · [`m53b_dft6_ri_carving_nonprod_cov_wick.py`](m53b_dft6_ri_carving_nonprod_cov_wick.py) · [`m53a_out.json`](m53a_out.json) · [`m53b_out.json`](m53b_out.json) · [`checks/verify_move53.py`](checks/verify_move53.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move53-hperp-t1c1-dft6-carving-nonprod-cov/checks/verify_move53.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
