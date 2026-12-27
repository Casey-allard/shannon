# Move 92 — Pure Non-Relaxation Euler / Complex-Phase / Cyclotomic $\mathbb{Z}[\zeta_7]$ Attack (`1 + 2 + 4 = 7`, Galois 3-Color Dichotomy, & Exhaustive `C_7^8` Radix-7 DFT)

**Phase:** `08_open_exploration` · **Date:** `2026-12-26` · **Status:** `closed` (**`PASS 5/5`**, `AST = 12,471 nodes / 0 viol`, `wick` 32c CPU `0.325s`, `WICK_CLEAN`) · **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$) — **zero convex relaxations**.

**Question:** Can pure non-relaxation Euler complex-phase methods (`1+2+4=7` cyclotomic half-norm in $\mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$, Galois 3-color support theorem, triple Galois kernel cancellation, and `Formula A` complex contour saddles) expose a non-decaying all-$n$ obstruction separating $C_7$ from $C_5$?

**Broken Assumptions:** Steps completely outside the real positive-cone relaxation paradigm (`Buckets 06, 10, 25, 27, 38, 39, 51`, Moves 88–91) by working directly on exact discrete independent sets $I \subseteq \mathbb{Z}_7^n$ with roots of unity $\zeta_7 = e^{2\pi i / 7}$, exact integer $Z_n(z)$, and cyclotomic ring arithmetic (`0` SDPs, `0` LPs, `0` solvers, `0` product-matrix).

## Key Verified Results

Full derivations and tables live in [`PROOF_NOTE_M92.md`](PROOF_NOTE_M92.md).

- **`Thm 92-1a`:** Exact $Z(C_5^2, z)$ (`deg = 5`, $Z(-1) = 141$) & $Z(C_7^2, z)$ (`deg = 10`, $Z(-1) = 267$). `Formula A` single-saddle `Re(S)/ln(z)` stays strictly above $\vartheta^d$ (`C_7^1: 3.9928`, `C_7^2: 14.2747` vs `11.0069`), sealing single-saddle contour bounds.
- **`Thm 92-1b` (zero-float `Z[zeta_7]` & `Q(c)`):**
  - `1+2+4=7` 1D distance law: `7` `DIAG` + `42` `MIX` (`0` all-edge, `0` all-non-edge); exact `I_3` (`N_124 = 3`, `0` chiral) & `I_10` (`N_124 = 22`, `30/49` chiral) in $\mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$.
  - **Galois 3-Color Support Theorem:** Exhaustively verified `n = 1..4` — `100%` of nonzero modes omitting any digit class $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$ have a Galois conjugate in $B_0 \setminus \{0\}$.
  - **Exact `Q(c)` identity:** $K(u^{(1)}) K(u^{(2)}) K(u^{(3)}) = -J_7$ identically (`lam0` product `= -7`).
  - `T_s` 3-tensor Kempf-Ness locked at `7.0`; `C_5^2` exact `e^{i pi}` inertia witness (`5` neg modes).
- **`Thm 92-2a/2b` (radix-7 C99 OpenMP FFT through `C_7^8`, `5,764,801` modes in `0.131s`):**
  - **`S_3col` vs `S_03` ($H_\vartheta^{\otimes d}$):** `S_03` collapses `0.9094 → 0.00558`, while `S_3col` surges `0.0000 → 0.8048` (`I_12143`).
  - **Triple Galois cancellation:** `u^{(2)}` cancels to `1.1e-13` with ratio **`3.93 → 9,350`** (`~3.14^d`); `u^{(3)}` cancels to `4.6e-16` (`1.52 → 4.46`).
  - **Exhaustive `max |F_I|^2 / M^2`:** `1.000000` on ALL `C_5` controls (including chiral-switched `C_5^4` with `nz = 205`!), vs `0.47953` (`d=7`) and **`0.36955`** (`d=8`, exhaustive, `+57%` over Move 31B MC `0.23475`).
  - `N_124 / (M^3/N)` climbs `0.778 → 1.385` (`chirE <= 0.0032`); `I_{1120}` has `v_7(|H_I|^2) >= 1` everywhere since $7 \mid 1120$.

## Artifacts
- [`m92a_exact_euler_cyclotomic_algebra_and_saddles.py`](m92a_exact_euler_cyclotomic_algebra_and_saddles.py) → [`m92a_out.json`](m92a_out.json)
- [`m92b_wick_radix7_cyclotomic_halfnorm_and_triple_galois_c7n8.py`](m92b_wick_radix7_cyclotomic_halfnorm_and_triple_galois_c7n8.py) → [`m92b_out.json`](m92b_out.json)
- [`checks/verify_move92.py`](checks/verify_move92.py) (**`OVERALL: PASS 5/5`**)
- [`PROOF_NOTE_M92.md`](PROOF_NOTE_M92.md)
