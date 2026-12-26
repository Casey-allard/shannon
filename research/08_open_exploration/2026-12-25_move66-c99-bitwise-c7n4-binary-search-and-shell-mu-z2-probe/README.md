# Move 66 — Native C99 32-Core Bitwise Hyperplane Search (`C_7^4 M = 245, 294`), Exact `C_5^3` Fourier-Shell `min mu` Anatomy & Calibrated `C_7^4 Z_2` Probe

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m66a: 84.87 s`, `m66b: 166.88 s`) · Zero-MM AST: **`15,069` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=23 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M66.md`](PROOF_NOTE_M66.md))

- **`66-A` (`m66a_c99_bitwise_hyperplane_search_wick.py`, `84.87 s`, zero LP, zero drift):**
  - **Calibration passed:** `C_5^3 M = 25` cold `32/32` exact hits (`0.02 s`, nonlinear `40` nz freqs, `mu = 0.418535`); `M = 20` (`E_line = 20`, `unsat = 1/13`) & `M = 15` (`E_line = 26`). `C_7^4 M = 343`: cold `11/32` (`9.30 s`, nonlinear `252` nz freqs, `mu = 0.429611`), `perturb100` `32/32` (`0.10 s`, affine `H^⊥ × V_1`, `mu = 0.322574`), `oa_seed` `7/32` (`7.32 s`, nonlinear `210` nz freqs, `mu = 0.429611`).
  - **Main targets (`390.4M` swaps across `M = 245, 294`, cold + `OA(49k,4,7,2)`-seeded):** ALL 4 runs returned `0/32` and snapped to the **exact `H^⊥ × V_1` fiber-deleted floor** (`unsat = 1/272`, `(0,0,0,1)` line): `M = 245` (`E_line = 3430, E_2d = 1470`), `M = 294` (`E_line = 2058, E_2d = 882`) — exact parallel to `C_5^3 M = 20` (`E_line = 20`, `Thm 64-A1` `INFEASIBLE`). *(Heuristic evidence, not yet an exact infeasibility cert.)*
- **`66-B` (`m66b_shell_mu_anatomy_and_c7n4_z2_probe_wick.py`, `166.88 s`):**
  - **Exact `C_5^3` 3-shell anatomy (`24+24+24 = 72`, `(2,2,2)` Galois-bad):** `max S_012 = 4.000000` (`=== I_5 × V_1`, `W_1 = 12.3607, mu = 0.184262`), `max S_112 = max S_122 = (8+2√5)/5 = 2.494427`. `29/625` boosts `S_all` (`4.0 -> 4.8`) by stealing `2.4` from `S_012` (`-> 1.6`, slashing `W_1 -> 7.6584`). `LP-B2(C_5^3)` collapses by over-allocating `S_112 = S_122 = 3.0 > 2.494427` (`W_1 = 15.0, S_all = 9.0, mu = 0.1056`).
  - **Closes Move 65-A `Z_2` caveat on `C_7^4`:** Calibrated C99 32c `Z_2` optimizer **caught `29/625` on `C_5^3`** (`l2 = 0.046400, gal = 5.6e-17, 3.31 s`) and held **`1/343`, `W_1 = 16.129804`, `S_0123 = 6.000000`, `mu = 0.32257388`** across `640` starts on `C_7^4` (`gal <= 3.0e-15`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M66.md`](PROOF_NOTE_M66.md) · [`m66a_c99_bitwise_hyperplane_search_wick.py`](m66a_c99_bitwise_hyperplane_search_wick.py) · [`m66b_shell_mu_anatomy_and_c7n4_z2_probe_wick.py`](m66b_shell_mu_anatomy_and_c7n4_z2_probe_wick.py) · [`m66a_out.json`](m66a_out.json) · [`m66b_out.json`](m66b_out.json) · [`checks/verify_move66.py`](checks/verify_move66.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move66-c99-bitwise-c7n4-binary-search-and-shell-mu-z2-probe/checks/verify_move66.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._
