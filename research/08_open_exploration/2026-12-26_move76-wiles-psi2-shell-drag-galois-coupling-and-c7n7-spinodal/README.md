# Move 76 — $\psi(\pm 2)<0$ Lee-Shell Drag (`Thm 76-1`), Pairwise MI (`Thm 76-2`), & $C_7^7$ Spinodal Continuation

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 9/9`**, `AST = 17,771 nodes / 0 viol`, `wick` 30c CPU, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$)

**Question:** Can the $C_7$-only $\psi(\pm 2)<0$ Lee-shell drag inside $k_3=1$ (`Thm 76-1`), pairwise conditional MI refinement (`Thm 76-2`), and high-precision $C_7^7$ (`N = 823,543`) spinodal continuation separate the Frey minimizer $p_n^*(s_0)$ from `C_5^4 @ 0.650`?

**Broken Assumptions:**
- Breaks **Bucket 48 / Move 50–51 (`M-T4-1`) / Move 75 (`Thm 75-3`)** coarse $k_3$-count aggregation via exact $(n_0, n_1, n_2)$ Lee-shell resolution & Galois $\times 2, \times 3 \pmod 7$ coupling (`Thm 76-1`).
- Breaks **Move 75-B (`Thm 75-2`)** 1D marginal ceiling via exact 2-coordinate conditional entropy / pairwise conditional MI under the Gibbs marginal $q_X$ (`Thm 76-2`).
- Breaks **Move 72-A** low-precision $C_7^7$ (`rk = 1.71e-2`) via 3-branch warm-start continuation (`N = 823,543`) pinning `s_cross(7)`.

## Key Verified Results

Full derivations, exact tables, and convergence honesty live in [`PROOF_NOTE_M76.md`](PROOF_NOTE_M76.md).

- **`Thm 76-1` (`0` viol / `142` rows, `rec_err = 3.81e-13`, `np.fft = 7.11e-15`, `7D FFT <= 5.11e-14`):** Pole-free Lee-shell identity exact across all $s_0$ including `u_1`. `C_5^4 KF_chiral @ 0.650` has `bn2 = 0.00, dM2 = 0.0000, gal2_0 = 1.000`. On pure $C_7^{2..7}$ IS, `bn2` climbs/plateaus at `0.14 → 0.37 → 0.45 → 0.60 → 0.69 → 0.654` (`O(1)` drag, **not** $\Omega(n)$), while **`gal2_0 = 0.086–0.219`** (`0.003–0.005` on $C_7^{6,7}$ fluid minimizers — **5×–300× gap** vs `C_5^4`).
- **`Thm 76-2` (`0` viol / `142` rows, `0` `R_phi <= 0`, `bf_err = 3.33e-16`, `HY_id_err = 1.97e-13`):** Exact Shearer chain `0 <= R_2/n <= R_phi/n <= ex/n <= ceil_2D <= ceil_1D <= ceil_h3` under $q_X$. Pairwise MI captures `59.5% → 21.4%` of `TC(Y|X)` on `C_7^{3..7} code @ 0.580`, `30.9%` on `C_7^7 code @ 0.650` (64% cut vs `h_3`), and `16.8–17.3%` on `C_7^7 fluid_S87×p2^2`.
- **`C_7^7` (`N = 823,543`, `3 × 10 = 30` cores, `0` `Thm 75-1` edge viols, `qd_err <= 2.35e-14`):** **`s_cross(7) ∈ (0.6000, 0.618034)`** (same bracket as `n = 6` — stabilizes at $u_1(C_5)$!). Both fluid branches spontaneously crystallize at `0.6180` (`0 → 208`, `1 → 166`), and `code_I3686` melts smoothly (`iso: 1,637 → 996 → 0`). `2/15` strict `<= 1e-8`, `5` more `rk <= 7e-8`, `8` iter-capped (`max_rk = 4.55e-4`).

## Files

- [`m76a_psi2_shell_drag_galois_and_pair_mi.py`](m76a_psi2_shell_drag_galois_and_pair_mi.py) (`AST: 6,033 / 0`) → [`m76a_out.json`](m76a_out.json) (`330 KB`)
- [`m76b_c7n7_spinodal_and_shell_audit.py`](m76b_c7n7_spinodal_and_shell_audit.py) (`AST: 6,529 / 0`) → [`m76b_out.json`](m76b_out.json) (`60 KB`), [`data/c7n7_code_I3686_s0580.json`](data/c7n7_code_I3686_s0580.json) (`599 KB`, `nnz = 19,605`)
- [`checks/verify_move76.py`](checks/verify_move76.py) (`AST: 5,209 / 0`) — zero-shared-code independent verifier (**`OVERALL: PASS 9/9`**)
- [`PROOF_NOTE_M76.md`](PROOF_NOTE_M76.md)
