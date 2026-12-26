# Move 68 — Erratum-Fixed `M-T4-1a-BIN` (`C_7^{2..7}`), Locked-$I_n$ Hole Expansion `I_n ∪ H*` & Exact `R_φ(s_0)` Audit

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m68a: 48.48 s`, `m68b: 91.76 s`) · Zero-MM AST: **`13,902` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=15 failed=[]`**_

## Summary of Verified Results (Full Details in [`PROOF_NOTE_M68.md`](PROOF_NOTE_M68.md))

- **Move 67-A Erratum Fixed:** `m67a` L209 (`tid % 4 != 0`) skipped `sid = 0` (`I_n`) when `n_seeds == 4`; fixed via `tid < n_seeds` unperturbed seeds + balanced `2+2` split-triple `(H^⊥)^2` seed for `C_7^6 k = 4`.
- **`68-A` (`m68a_mt41_bin_c7n7_and_sc_transition_wick.py`, `48.48 s`, `misses_total = 0`):**
  - Exact `C_7^5` phase transition: **`s_c^bin(C_7^5) ∈ (0.582, 0.585)`** (`0.582: 367.73 (2401, μ=.3848)` → `0.585: 369.64 (382, μ=.0212)` → `0.600: 369.19 (376, μ=.0121)`).
  - `C_7^{3,4,5,6}` staircase at `0.580`: **`16/16` exact `H^⊥`-prod**, incl. `C_7^6 k = 4: 1272.955903` (`=== hp`).
  - **NEW `C_7^7` (`N = 823,543`, `I_3686`):** **`8/8` exact `(H^⊥)^2 × V_1`** (`|J| = 16,807`, `0` mono viol; `k = 7`: `3.29997..3.23719`, `μ = 0.3030..0.3365`). All `22/22` saved `n ≤ 4` `J*` witnesses independently re-verified.
- **`68-B` (`m68b_locked_in_hole_expansion_and_rphi_wick.py`, `91.76 s`):**
  - Controls exact: `C_5^2 I_5` & `C_5^4 KF_chiral` (`|H*| = 0, gain = 1.0, μ = 0`), `Cbar_7^2` (`4.451747 → 4.0`), `G_27` (`9.0 → 6.6667 → 6.0`).
  - **Locked `I_n ∪ H*` beats rigid shifts `I_n + T` across `6/6` dimensions (`C_7^{2..7}`):** At `s_0 = u_1`, recovers **`98.2%–100.0%`** of `eps_n` (`|H*|/M: 3.9× → 222.1×`, `μ = 0`). At **`s_0 = 0.580, k = n`**, strict **`gain > 1` on ALL `6/6`**: `[1.05156, 1.03823, 1.03277, 1.00448, 1.06827, 1.04492]` (`C_7^6: 19.1×, μ = 0.4016`; `C_7^7: 32.2×, μ = 0.4289`; `C_7^5 k = 4: 11.7×, μ = 0.4180`).
  - **Exact `R_φ` audit:** `R_φ(H^⊥; u_1) = +0.1524906630` (exact 10-digit match to `PHASE14_SYNTHESIS.md`, `chain_err = 0.0`); `C_5/KF_chiral = 0`; `EXP_I_n ∪ H*` scales linearly (`0.727 → 1.501 → 2.019`, `~0.50 n`), while `RAND@0.580` stays flat `O(1)` (`0.658, 0.670, 0.662`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M68.md`](PROOF_NOTE_M68.md) · [`m68a_mt41_bin_c7n7_and_sc_transition_wick.py`](m68a_mt41_bin_c7n7_and_sc_transition_wick.py) · [`m68b_locked_in_hole_expansion_and_rphi_wick.py`](m68b_locked_in_hole_expansion_and_rphi_wick.py) · [`m68a_out.json`](m68a_out.json) · [`m68b_out.json`](m68b_out.json) · [`checks/verify_move68.py`](checks/verify_move68.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move68-locked-in-hole-expansion-sc-phase-transition-and-c7n7-mt41/checks/verify_move68.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._
