# Move 62 — Nonnegative Realizability (`u >= 0` in $\mathcal{K}_n^{\mathrm{Gal}}$) vs Exact `49 | M` Integer $\mathbb{Z}[c_1]$ MILP

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `186.75 s`) · Zero-MM AST: **`18,435` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=27 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M62.md`](PROOF_NOTE_M62.md))

- **`62-A` (`m62a_u_nonneg_realizability_wick.py`, `63.96 s`):**
  - **Part 1 (`LP-B2` square-root non-realizability):** Move 61's `LP-B2` extremizers fail canonical Fourier square-root nonnegativity massively: **`C_7^5`: `min_f = -2.020e-3`, `neg_mass = 0.9735` (`30.88%` neg)**; **`C_7^6`: `min_f = -2.922e-4`, `neg_mass = 2.3924` (`55.63%` neg)**.
  - **Part 2 (`P_n^sym` exact concave-QP Frank-Wolfe):** `C_7^{3..10}` all stay in **`[0.4921, 0.5182]`** (`gal_err <= 2.2e-13`, nearly `2×` above `mu_hp = 0.254749`).
  - **Part 3 (Full unrestricted `u >= 0` in $\mathcal{K}_n^{\mathrm{Gal}}$):** `C_5` cal exact (`C_5^2: 1.17e-16`, `C_5^3: 0.4558`, `C_5^4: 2.50e-15`). **`C_7^5` (`32/32` feas): `best_mu = 0.36326861 === mu(H^\perp × V_2)`** (`gal = 1.2e-15`, `l2_sq = 1/2401`). **`C_7^6` (`16/16` feas): `best_mu = 0.25474932 === mu((H^\perp)^2)`** (`gal = 8.6e-16`, `l2_sq = 1/2401`).
- **`62-B` (`m62b_lee_orbit_integrality_milp_wick.py`, `122.79 s`):**
  - **`Thm 62-B1` (`49 | M` divisibility):** Unconditional `49 | |J|` for all binary $u_1$-tight sets ($n \ge 3$), lifting Move 61 floors (`49, 245, 490, 1666, 4949, ..., 65,411,717`).
  - **Part 2 & 3 (Exact `Fraction` / $\mathbb{Z}[c_1]$ verified MILPs):** `31/31` `C_3`-feas exact; `C_5` cal `5/5` exact (`C_5^2 M=5: 0.0`, `C_5^3 M=10: INFEASIBLE`, `C_5^4 M=25: 0.0`); `C_7` `16/16` exact (`max_int = 0`). **Integrality alone does NOT close the dip:** `C_7^5 M=490: OPTIMAL 0.132247 < mu_hp` (climbing to `OPTIMAL 0.363269` at `M=2401`); `C_7^6 M=1666: 0.170231` (`M=2058: INFEASIBLE`, `M=2401: 0.254749`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M62.md`](PROOF_NOTE_M62.md) · [`m62a_u_nonneg_realizability_wick.py`](m62a_u_nonneg_realizability_wick.py) · [`m62b_lee_orbit_integrality_milp_wick.py`](m62b_lee_orbit_integrality_milp_wick.py) · [`m62a_out.json`](m62a_out.json) · [`m62b_out.json`](m62b_out.json) · [`checks/verify_move62.py`](checks/verify_move62.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move62-u-nonneg-realizability-and-lee-orbit-integrality-milp/checks/verify_move62.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._