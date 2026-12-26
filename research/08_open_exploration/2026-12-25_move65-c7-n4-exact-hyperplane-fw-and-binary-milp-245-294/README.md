# Move 65 — Symmetry-Reduced Exact Frank-Wolfe on `C_7^4` (`F_7^*`, `Z_2^4`, `D_4`) & Binary MILP Dense-Root Wall (`M = 245, 294`)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m65a: 576.88 s`, `m65b: 280.68 s` `TIME_LIMIT_1`) · Zero-MM AST: **`10,798` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=18 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M65.md`](PROOF_NOTE_M65.md))

- **`65-A` (`m65a_c7_n4_exact_fw_wick.py`, `576.88 s`):**
  - **`C_5^3` `29/625` anatomy:** `2` atoms at `2/25` (`[[1,2,0],[2,2,3]]`, Lee diff `[1,0,2]`) + `21` at `1/25`. **`Z_2` inversion catches `0.0464 = 29/625`** (`Fq_star = 0.0400`, `Z2_pow_n = 0.022689`).
  - **`H^\perp × V_1` exact pinning:** restricting $\mathcal{K}_4^{\mathrm{Gal}}(C_7)$ to `supp <= H^\perp × V_1` (`343` vars) pins **`min u(0) = max u(0) = 1/343`** exactly.
  - **Exact FW across 3 exact `C_7^4` sub-polytopes** (`128` `max_l2` + `64` `min_mu` starts each, ALL verified `max u(0) === 5/1029` & C99 4D radix-7 DFT `gal_err <= 3.9e-11`):
    - **`F_7^*`** (`401` orbs, `273` rows, `69.36 s`): **`max_l2 = 1/343` (`ratio = 1.00000`) · `min_mu = 0.32257388`** (`=== mu(H^\perp × V_1)`).
    - **`Z_2^4`** (`256` orbs, `196` rows, `49.47 s`): `max_l2 = 0.00098917` (`0.33929×`) · `min_mu = 0.47517913`.
    - **`D_4`** (`406` orbs, `319` rows, `456.86 s`): `max_l2 = 0.00096475` (`0.33091×`) · `min_mu = 0.49183034`.
  - Verdicts: **`C7_N4_SYM_FW_HOLDS_1_343`** · **`C7_N4_SYM_FW_MU_HOLDS_HPV1`** *(caveat: `Z_2` inversion on `C_7^4` remains untested)*.
- **`65-B` (`m65b_c7_n4_binary_milp_wick.py`, honest `HIGHS_MILP_DENSE_ROOT_LP_WALL`):**
  - Deduplicated matrix (`1,687 × 2,401`, `nnz = 494,263`; `Z_2`: `1,223 × 1,201`, `nnz = 294,095`) hit `TIME_LIMIT_1` on all 5 runs (`M = 343, 245, 294` full; `M = 245, 294` `Z_2`) — switching to native C99 bitwise incremental counter search in Move 66.

## Artifacts & Reproduce

- [`PROOF_NOTE_M65.md`](PROOF_NOTE_M65.md) · [`m65a_c7_n4_exact_fw_wick.py`](m65a_c7_n4_exact_fw_wick.py) · [`m65b_c7_n4_binary_milp_wick.py`](m65b_c7_n4_binary_milp_wick.py) · [`m65a_out.json`](m65a_out.json) · [`m65b_out.json`](m65b_out.json) · [`checks/verify_move65.py`](checks/verify_move65.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move65-c7-n4-exact-hyperplane-fw-and-binary-milp-245-294/checks/verify_move65.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._