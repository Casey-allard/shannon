# Move 63 — Exact Parseval Energy Law (`Conjecture 63-A`: $\|u\|_2^2 \le 7^{-\lceil 2n/3 \rceil}$) & Marginal-$L^2$ Inheritance (`C_7^{3..12}` & `C_5^{2..10}`)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `82.66 s`) · Zero-MM AST: **`10,786` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=45 failed=[]`**_

## Summary of Verified Results (Full Proofs & Tables in [`PROOF_NOTE_M63.md`](PROOF_NOTE_M63.md))

- **`63-A` (`m63a_max_l2_galois_cone_wick.py`, `75.49 s`, `verdict = L2_EQ_7_CEIL`):**
  - **Exact Parseval Energy Law (`ratio = 1.0000` on ALL `8/8` cases, `gal_err <= 1.2e-15`!):**
    - `C_5^{2,3,4,5}` (`32/32` each): `M_l2 = 5, 25, 25, 125 === 5^{\lceil n/2 \rceil}` (Parseval $5^n\|u\|_2^2 = 5, 5, 25, 25$).
    - **`C_7^{3,4,5,6}` (`64/64, 64/64, 48/48, 15/16`):** **`M_l2 = 49, 343, 2401, 2401 === 7^{\lceil 2n/3 \rceil}`** (Parseval $7^n\|u\|_2^2 = 7, 7, 7, 49$; hitting `H^\perp, H^\perp×V_1, H^\perp×V_2, (H^\perp)^2` with zero excess!).
  - Orbit-symmetric `P_n^sym` `C_7^{3..10}`: `M_l2 = 196 .. 89,251,895` (`gal_err <= 7.9e-15`).
- **`63-B` (`m63b_marginal_l2_inheritance_lp_wick.py`, `7.17 s`):**
  - **1-line triangle-cut slack proof:** `max 2 * max_cs_ratio = 0.1604 < 1.0` across `n = 5..12` (consistent with Wall 36 `Stage22C1.lean`).
  - **Marginal-$L^2$ Inheritance (`C_7^{3..12}`):** `S2/S3` **close `C_7^5` completely (`0.12584 -> 0.36326861 === mu(H^\perp × V_2)`)**; `S3` lifts `n = 12` **`5.5×`** (`0.01702 -> 0.09395`, still drifting down on `3 | n`).
  - **`C_5^{2..10}` Calibration (`B_m = 5^{-\lceil m/2 \rceil}`):** even `n` **`=== 0.000e+00`**; odd `n` **`=== mu(V_1)/n` exact** (`0.184262, 0.110557, 0.078969, 0.061421`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M63.md`](PROOF_NOTE_M63.md) · [`m63a_max_l2_galois_cone_wick.py`](m63a_max_l2_galois_cone_wick.py) · [`m63b_marginal_l2_inheritance_lp_wick.py`](m63b_marginal_l2_inheritance_lp_wick.py) · [`m63a_out.json`](m63a_out.json) · [`m63b_out.json`](m63b_out.json) · [`checks/verify_move63.py`](checks/verify_move63.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move63-max-l2-galois-cone-and-marginal-l2-inheritance/checks/verify_move63.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._