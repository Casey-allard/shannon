# Move 67 — Zero-Matmul `M-T4-1a-BIN` C99 Global Argmax, Off-Diagonal `d_I(x; s_0)` Audit (`67-A`) & $\mathcal{K}_n^{\mathrm{Gal}}$ Tombstone Gate (`67-B`)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m67a: 6.45 s`, `m67b: 114.59 s`) · Zero-MM AST: **`14,295` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=17 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M67.md`](PROOF_NOTE_M67.md))

- **`67-A` (`m67a_mt41_bin_c99_bitwise_wick.py`, `6.45 s`, zero LP, zero Galois, zero drift):**
  - **Calibration passed:** `C_5^2 = 5.0`, `C_5^4 = 25.0` (`KF_chiral`, `mu = 0`), `Cbar_7^2 = 4.451747 -> 4.0`, `G_27 = 9.0 -> 6.6667 -> 6.0`. All `15/15` saved `n <= 4` `J*` witnesses independently re-verified.
  - **Fixed Move 52-A's `18/18` `H^⊥`-prod miss:** `C_7^{3,4,5}` staircases at `s_0 = 0.580` hit `12/12` exact `H^⊥`-prod (`0` monotonicity violations; `C_7^6 k=3` exact `1288.0754`, `k=4` within `0.039%` of balanced `2+2` split-triple).
  - **New non-product `C_7^5` fluid:** At `s_0 = 0.592412` (`|J| = 2695`, `3.24150 > 3.23676`, `μ = 0.3376`) and `0.600` (`|J| = 2123`, `3.23437 > 3.22048`, `μ = 0.3045`), binary fluids beat `H^⊥ × V_2` while staying strictly high-activity (`μ >= 0.30`).
  - **Clean `T4-X3` `d_I(x; s_0)` separation:** `E[max(0, 1 - d_I)] = 0` on `C_5^2, KF_chiral, Cbar_7^2`, `0.42857` on `G_27`, and `0.0298–0.1195` on `C_7^{2..6}` `I_n` at `s_0 = 0.580` (`min >= 0.1788`), while `T4-KILL-1` random subsets blow up in mean (`0.9567 -> 1.1392`) with `min = 0.0000`.
- **`67-B` (`m67b_c7n5_galois_tombstone_wick.py`, `114.59 s`, formally closes Moves 61–66 $\mathcal{K}_n^{\mathrm{Gal}}$):**
  - Unrestricted asymmetric calibration caught **both** `29/625` (`3.9e-17`) and `I_5 × V_1` (`0.184262`, `7.1e-17`) on `C_5^3`.
  - **`C_7^4` asymmetric `max ||u||_2^2`** (`256` starts): held **`1/343`** (`gal = 8.5e-15`).
  - **`C_7^5` `min mu` (`N = 16,807`, `64 Z_2 + 64 asym`)**: held **`0.36326861 === mu(H^⊥ × V_2)`** (`W_1 = 34.032535`, `gal <= 5.3e-15`), confirming `u >= 0` kills `LP-B2`'s `0.125840` collapse.
  - `C_7^5` binary `M = 490` (`L = 1,441` lines): uniform-only SA calibration-weak (`cal_M2401_pert50: hits0 = 0/32`), closed with zero follow-ups per Convocation 14.

## Artifacts & Reproduce

- [`PROOF_NOTE_M67.md`](PROOF_NOTE_M67.md) · [`m67a_mt41_bin_c99_bitwise_wick.py`](m67a_mt41_bin_c99_bitwise_wick.py) · [`m67b_c7n5_galois_tombstone_wick.py`](m67b_c7n5_galois_tombstone_wick.py) · [`m67a_out.json`](m67a_out.json) · [`m67b_out.json`](m67b_out.json) · [`checks/verify_move67.py`](checks/verify_move67.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move67-mt41-bin-c99-global-argmax-and-c7n5-galois-tombstone/checks/verify_move67.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._
