# Move 90 — Wiles Contradiction Track M: Zero-Float Exact $\mathbb{Q}(c)$ Global Copositivity Proof $\rho_{1,1}(C_7) \le \frac{319}{100} < \vartheta_7$, Fiber-Count PF Law Through $C_7^{10}$, & Zero-Product-Matrix `d = 3` Parrilo $\mathcal{K}_1$ Collapse Audit

- **Date:** 2026-12-26
- **Status:** `CLOSED — OVERALL: PASS 5/5` (`AST: 3 files, 12,735 nodes, 0 violations`, `wick` 32c CPU, `WICK_CLEAN`)
- **Proof Note:** [`PROOF_NOTE_M90.md`](PROOF_NOTE_M90.md)
- **Rational Certificate:** [`data/cert_S_d2_lam319.json`](data/cert_S_d2_lam319.json) (`337` exact $D_2^2$-orbit rationals, denominator $10^6$, rounding shift `0`)

## Key Results

1. **`Thm 90-1a` (FIRST zero-float exact $\mathbb{Q}(c)$ global copositivity proof on $C_7$):**
   - **$\rho_{1,1}(C_7) \le \frac{319}{100} = 3.19 < 3.31766721 = \vartheta_7$**, **$\Psi_{2,1}(C_7) \le 10.583358 < 11.006917 = \vartheta_7^2$**, and **$H_\vartheta(C_7) \notin \mathcal{K}_1(C_7)$**.
   - Certified independently from scratch in `verify_move90.py`: `1,225/1,225` exact `Fraction` cyclic 3-sums $\ge 10^{-6}$, `888/888` off-block zeros identically `Qc(0)`, `49/49` strictly positive exact `Qc` `LDL^T` pivots across `[16, 12, 12, 9]` (`min_lo = 1.450e-4`, `0` residual), and exact separation from $\mathrm{PSD}_{49}+\mathrm{NN}_{49}$ (`<M_1(3.19), H_theta ⊗ H_theta> = -0.003636 < 0`).
2. **`Thm 90-1b` (exact fiber-count Perron-Frobenius law, `quotient_err <= 7.1e-16`):**
   - `I_{12143} (4,4)`: `lam_PF = 110.7040` (`root = 3.243701`, **`+10.45%`** over naive `100.2293`; `99.87%` of Move 89's `110.8522`).
   - **`I_{134705} (5,5)`** (`d = 10`): **`lam_PF = 366.6232`** (`root = 3.257197`, **`+9.40%`** over naive `335.1349`, `max c_a = 363`!).
3. **`Thm 90-2a/2b` (zero-product-matrix C99 OpenMP $D_2^d$-butterfly Parrilo $\mathcal{K}_1$ certifier on `wick`, `88.82s`, `WICK_CLEAN`):**
   - `C7_(1,1) <= 3.185000` (`gap = 0.132667`), `C7_(0,2) <= 10.269906` (`root = 3.204669`, `gap = 0.112998`), `C7_(2,1) <= 3.289750` (`gap = 0.027917`), `C7_(1,2) <= 10.796250` (`root = 3.285765`, `gap = 0.031902`).
   - `C_5 (1,1)` & `(2,1)` compass pass (`infeas@2.2261, feas@2.2381`).
   - Collapse ratios: **`r_k1(1->2) = 0.2104`**, **`r_k2(0->1) = 0.2823`** (vs `core_NPA2`'s `0.274`).

## Files & Verification

- [`m90a_exact_qc_k1_copositive_cert_and_fiber_pf_d10.py`](m90a_exact_qc_k1_copositive_cert_and_fiber_pf_d10.py) → [`m90a_out.json`](m90a_out.json)
- [`m90b_zero_mm_k1_copositive_d3_and_collapse_audit.py`](m90b_zero_mm_k1_copositive_d3_and_collapse_audit.py) → [`m90b_out.json`](m90b_out.json)
- [`checks/verify_move90.py`](checks/verify_move90.py): **`OVERALL: PASS 5/5`**.
