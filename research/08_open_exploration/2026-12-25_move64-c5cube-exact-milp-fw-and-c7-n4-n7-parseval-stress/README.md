# Move 64 — `C_5^3` Exact Binary MILP (`|J| >= 25`) + Continuous Counterexample to `Conj 63-A` (`29/625`), `C_7^4` & `C_7^7` Stress Tests

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `110.75 s`) · Zero-MM AST: **`10,516` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=17 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M64.md`](PROOF_NOTE_M64.md))

- **`64-A` (`m64a_c5cube_exact_milp_and_fw_wick.py`, `14.22 s`, exact `{0, 1}` hyperplane-sum LP/MILP across `13` Galois-bad lines):**
  - **Exact 125-var binary MILP (`Thm 64-A1`, `0.07 s`):** **`M = 10, 15, 20 INFEASIBLE`, `M = 25 FEASIBLE` (`65/65` sums `=== 5`)** ⇒ every binary $u_1$-tight set in $\mathbb{Z}_5^3$ has `|J| >= 25`!
  - **Continuous `Conj 63-A` REFUTED on `C_5^3`:** Dykstra PGD stayed trapped at the strict local max `I_5 × V_1` (`0.0400`); exact 512-start FW jumped to **`max_l2 = 0.0464 = 29/625`** (`+16%`, `gal = 2.9e-13`, `mu = 0.2837`; `2` atoms at `2/25` + `21` at `1/25`) and **`min_H = 3.107972 < 2 log 5`**; beats `25^{1-p}` for all $p \ge 1.5$ (`1.066× .. 41.88×`).
  - **`min mu(u)` still holds exact:** `0.18426213 === mu(I_5 × V_1)` across all `256` exact FW starts (`gal = 1.4e-16`)!
- **`64-B` (`m64b_c7_n4_n7_parseval_stress_wick.py`, `96.53 s`):**
  - **`C_7^4` (`N = 2,401`, `256` adversarial Dykstra starts):** `1/343` (`gal = 8.4e-16`), `H = 3 log 7`, `p = 1.5..10` all `1.000000` *(caveat: Dykstra can miss fractional spikes like `29/625`; exact `2,401`-var FW queued in Move 65!)*.
  - **Exact 1D-periodic `C_7^4` slices (`343` vars, `128` FW starts):** `w = (0,0,0,1)` & `(1,1,1,1)` both `ratio = 1.000000` (`1/343`).
  - **`C_7^7` (`N = 823,543`, `8` starts, `25.56 s`):** exact irred `(1,2,3,1,0,0,0)/(0,0,0,1,1,2,3)` verified (`gal = 7.86e-16`); `5/8` feas, `Parseval = 49.0000` (`1/16,807`, `gal = 7.3e-14`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M64.md`](PROOF_NOTE_M64.md) · [`m64a_c5cube_exact_milp_and_fw_wick.py`](m64a_c5cube_exact_milp_and_fw_wick.py) · [`m64b_c7_n4_n7_parseval_stress_wick.py`](m64b_c7_n4_n7_parseval_stress_wick.py) · [`m64a_out.json`](m64a_out.json) · [`m64b_out.json`](m64b_out.json) · [`checks/verify_move64.py`](checks/verify_move64.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move64-c5cube-exact-milp-fw-and-c7-n4-n7-parseval-stress/checks/verify_move64.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._