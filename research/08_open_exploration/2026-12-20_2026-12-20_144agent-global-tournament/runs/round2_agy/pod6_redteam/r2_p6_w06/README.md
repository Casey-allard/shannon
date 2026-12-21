# `r2_p6_w06` — Independent SDP Dual-Eig / Residual Verifier

**Pod:** `pod6_redteam` | **Status:** `numerical` (infrastructure verifier, `is_candidate: false`, `gate_passed: false`)  
**Environment:** Python `3.15.0`, NumPy `2.5.4`, SciPy `1.18.1`, CVXPY `1.9.4`, CLARABEL `0.11.1`, CPU-only (`CUDA_VISIBLE_DEVICES=""`, `-B -W error`).

## What It Does
`script.py` is a single-file, standalone, reusable SDP dual/primal verifier with **zero reliance on solver status strings** (`solver_status` / `status` is recorded strictly under `untrusted_metadata` with `status_string_ignored: true` and never enters any check).

Given arbitrary symmetric/Hermitian matrix blocks (`dual_blocks`, optional `primal_blocks`, `cost_blocks`, `constraint_matrices`, `linear_*` nonnegative block, `affine_equalities`, and optional `exact_blocks`), `verify_sdp_certificate(...)` independently checks:
1. Finiteness (`NaN`/`Inf`) and exact shape consistency across all blocks, constraints, `y`, and `b`.
2. Raw matrix asymmetry `max |M - M^H|` (default `<= 1e-10`) before symmetrizing — prevents skew-symmetric corruption hidden from `eigvalsh(..., UPLO='L')`.
3. Dense Hermitian `np.linalg.eigvalsh` minimum eigenvalue (default `>= -1e-9`) **plus** Weyl-adjusted `min_eig - ||(M - M^H)/2||_2` and independent shifted Cholesky factorization `cholesky(M_sym + max(0, -eig_tol) * I)`.
4. Dual slack reconstruction `S_k(y)` from multipliers `y`, `C_k`, and `A_{i,k}` in explicit `sense="min"` or `sense="max"` mode, plus stationarity residual `||Z_k - S_k(y)||_max`, primal affine equality residual `||A(X) + A_lin x - b||_inf`, and any generic `affine_equalities` (default `<= 1e-8`).
5. Independent objective recomputation (`<C, X>`, `b^T y`), claimed-vs-recomputed mismatch (`<= 1e-7`), signed weak-duality violation, and absolute/relative primal-dual gap (default `<= 1e-7`).
6. Optional exact `fractions.Fraction` LDL^T Sylvester PSD check (`exact_blocks`) handling zero pivots and indefinite zero-diagonal blocks without floating-point rounding.
7. Entry dynamic-range conditioning warning (ignoring float64 roundoff dust below `max(1e-15, 1e-12 * max_abs_entry)`).

## Usage
```bash
# Run full 16-case suite + scaled infeasible LMI probe + CLI roundtrip
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --out output.json

# Verify an arbitrary SDP certificate (.json or .npz); exit 0=verified, 2=rejected, 3=load error
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --input example_c7_cert.json --require-primal-dual
```

## Exact / Numerical / Proved / Killed Summary
- **Proved (by construction):** Pass/fail never reads `solver_status`/`status`; Weyl-adjusted eigenvalue `min_eig(sym(M)) - ||skew(M)||_2` lower-bounds Hermitian perturbation error; `exact_rational_ldlt_psd` is exact over $\mathbb{Q}$.
- **Exact (`fractions.Fraction`):** Case `c4_exact_rational_ldlt_pass` verifies $\vartheta(C_4)=2$ dual/primal blocks with pivots `["1","1","0","0"]` and `["1/2","0","0","0"]`, `max_eq_residual = 0.0`, `duality_gap = 0.0`; Case `adversarial_reject_exact_rational_indefinite_zero_diag` rejects `[[0, 1], [1, 0]]`.
- **Numerical (verified `16/16` in `1.3397s`):**
  - `c7_lovasz_clarabel_max`: `min_dual_eig = -2.606371148589902e-13`, `max_eq_residual = 7.980283101005625e-13`, `duality_gap = 1.6342482922482304e-13`, `obj_abs_err = 1.0791367799356522e-13` vs exact $\vartheta(C_7) = 3.317667207394096$.
  - `c7_lovasz_clarabel_min`: identical tolerances in `sense="min"` mode (`-3.3176672073942037`).
  - `multiblock_c5_plus_c7_clarabel`: `min_dual_eig = -3.9980803991515773e-13`, `max_eq_residual = 1.382449710263245e-12`, `duality_gap = 9.823253321883385e-13`, `obj_abs_err = 9.956480084838404e-13`.
  - `sdp_plus_linear_block_clarabel`: `min_dual_eig = -3.169126898323412e-12`, `max_eq_residual = 3.262945469373335e-12`, `duality_gap = 1.247890679678676e-13`.
  - `c7_sq_49x49_lovasz_clarabel` (49×49, 196 edges, `0.8883s`): `min_dual_eig = -2.7651281376624395e-11`, `max_eq_residual = 5.012701365103567e-11`, `duality_gap = 1.864464138634503e-11`, `obj_abs_err = 2.2781954100992152e-10` vs $\vartheta(C_7)^2 = 11.006915699018139$.
  - `status_string_ignored_valid_cert_marked_infeasible`: valid certificate forged as `"infeasible"` still returned `verified: true`.
  - Live `scaled_infeasible_lmi_probe` (`min t` s.t. `diag(1, t) >= 0`, `1e-6 * t == -2.5e-14`): **both** `CLARABEL` (`t = -3.2380791898269616e-09`, `eq_res = 2.176192081017304e-08`) and `SCS` (`t = 7.083894572969708e-06`, `eq_res = 7.108894572969708e-06`) falsely reported `status = "optimal"`; verifier rejected **both**.
  - All 9 adversarial cases (`min_eig = -1.999463e-9`, forged dual block `eq_res = 1.317667`, spoofed `primal_obj`, primal `eq_res = 5e-8`, skew asymmetry `0.02`, wrong sense `min_eig = -5.613564`, `NaN` injection, exact indefinite zero-diag, generic `affine_eq` `1e-6`) rejected cleanly.
  - CLI roundtrip: valid exit `0` (`verified: true`), forged exit `2` (`verified: false`).
- **Killed / Refuted:** None — this is a verification tool, not a $\Theta(C_7)$ candidate. Note that float64 `eigvalsh` checks are numerical (not interval-arithmetic or Lean proofs); for rational matrices, pass `exact_blocks` to invoke exact `Fraction` LDL^T.
