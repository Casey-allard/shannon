# Move 61 — Exact Galois-Closed Lee-Scheme Orbit LP (`Thm 61-A1` Rational Certs `n=3..6`, `LP-A/B1` `n=3..15`, Barrier `61-A2` on `LP-B2`, & `C_5^n` Calibration)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `3.49 s`) · Zero-MM AST: **`19,880` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=97 failed=[]`**_

## Summary of Verified Results (Full Proofs & Tables in [`PROOF_NOTE_M61.md`](PROOF_NOTE_M61.md))

- **`61-A` (`m61a_galois_lee_orbit_lp_wick.py`, `3.41 s`, exact `__int128` $\mathbb{Z}[c_1]$ C99+OpenMP):**
  - **Symmetry collapse:** Reduced $\mathcal{K}_n^{\mathrm{Gal}}$ from $7^{15} = 4.75\text{T}$ vars to `8..276` $C_3$-orbits (`20..455` full Lee-type orbits for `n=3..12`). Brute-force checks: `C_7^3: 3.33e-16`, `C_7^4: 1.89e-15`.
  - **`Thm 61-A1` (8 Exact Zero-Tolerance `Fraction` Primal+Dual Certificates, `good_nz = 0` on ALL 4!):**
    - `n = 3`: **`1/49`** (`|J| >= 49`, `root = 3.659306`)
    - `n = 4`: **`5/1029`** (`|J| >= 206`, `root = 3.787576`)
    - `n = 5`: **`5/2401`** (`|J| >= 481`, `root = 3.437830`)
    - `n = 6`: **`13/21609`** (`|J| >= 1,663`, `root = 3.441770`)
  - **`Barrier 61-A2` (Autocorrelation $\widehat{p} \ge 0$ + Galois Closure Alone Collapses):**
    - `LP-A === LP-B1` to 8 digits for all `n = 3..15`, collapsing toward $\vartheta(C_7) = 3.317667$ (`3.319279` at `n=15`, `rel = 2.0e-7`).
    - `LP-B2` (`min mu(p)`) breaks below `mu_hp = 0.254749` starting at **`n = 5` (`0.125840`)** and decays as **`~ n^{-3}` (`slope = -3.0098`)** down to **`0.017017` at `n = 12`**; Cauchy-Schwarz `LP-B2+` gives zero tightening (`max_cs <= 0.004` for `n >= 10`).
- **`61-B` (`m61b_c5_calibration_and_dual_anatomy_wick.py`, `0.08 s`):**
  - **`C_5^n` Calibration Compass (`n = 2..10`):** Even `n` give `min_mu === 0.000e+00`, `M_B === 5^{n/2}` (`root = sqrt(5)`) exact; odd `n` decay exponentially (`0.106 -> 0.0161 -> 0.00237 -> 0.000346`). Exact controls `I5`, `KF_chiral` (`len(periods)==1`), and `I3_chiral_block` (`len(periods)==1`) verified inside `LP-B2(C_5)`.

## Artifacts & Reproduce

- [`PROOF_NOTE_M61.md`](PROOF_NOTE_M61.md) · [`m61a_galois_lee_orbit_lp_wick.py`](m61a_galois_lee_orbit_lp_wick.py) · [`m61b_c5_calibration_and_dual_anatomy_wick.py`](m61b_c5_calibration_and_dual_anatomy_wick.py) · [`m61a_out.json`](m61a_out.json) · [`m61b_out.json`](m61b_out.json) · [`checks/verify_move61.py`](checks/verify_move61.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move61-galois-lee-orbit-lp-and-autocorr-t1c1-all-n/checks/verify_move61.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._