# Exact Rational Certification of $\alpha^*(C_7 \boxtimes C_7 \boxtimes C_7) \le 35$

| Field | Value |
| :--- | :--- |
| Status | **closed — CERTIFIED** (`33 <= alpha*(C_7^3) <= 35 < 36 = floor(vartheta(C_7^3))`, exact rational zero-matmul Farkas dual) |
| Started / Certified | 2026-12-27 |
| Builds on | [`2026-12-27_alpha-star-c7-sq-exact-rational`](../2026-12-27_alpha-star-c7-sq-exact-rational/README.md) (same homogeneous congruence rescaling $A_a \mapsto A_a / p$) |
| Certificate | [`results/alpha_star_c7cube_m36_rational_cert.json`](results/alpha_star_c7cube_m36_rational_cert.json) (`0.82 MB`) |
| Generator | [`checks/generate_rational_cert.py`](checks/generate_rational_cert.py) (`53.8 s`, 100% local single-threaded CPU, zero `wick`) |
| Verifier | [`checks/verify_rational_cert.py`](checks/verify_rational_cert.py) (stdlib-only, **AST-verified `0` `MatMult` / `0` `dot`/`matmul`/`einsum`/`tensordot`/`sumprod`**, balanced-ternary bitplane `&`/`^`/`.bit_count()` & `uint8 Z/256Z` kernels, **`46.41 s`**) |

## Theorem

**Theorem.** For the strong cube $C_7^{\boxtimes 3}$ ($343$ vertices, $\lfloor\vartheta(C_7^3)\rfloor = 36$), the unrestricted entanglement-assisted independence number satisfies
$$33 \le \alpha^*(C_7^{\boxtimes 3}) \le 35 < 36 = \lfloor\vartheta(C_7^3)\rfloor$$
over **all** finite-dimensional Hilbert spaces $d \ge 1$, **all** (possibly non-uniform) density matrices $\rho \succeq 0$ with $\operatorname{Tr}(\rho) = 1$, and **all** (possibly non-projective, non-commuting) POVMs $\{E_{i,u}\}_{u\in V}$, as well as all tracial $C^*$-algebras with $\tau(1) = 1$.

**Honest scope note:** Because $\alpha^*$ is supermultiplicative rather than submultiplicative (and Move 95 proved even synchronous $k^*(G_{27}^3) \ge 505 \implies 7.9634 > 7$), finite-power bounds $\alpha^*(C_7^2) = 10$ and $\alpha^*(C_7^3) \le 35$ do **not** by themselves lower the asymptotic Shannon capacity upper bound $\Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

## Exact Zero-Matmul Rational Proof Architecture

Using exact homogeneous congruence rescaling $\tilde{A}_{i,u} := A_{i,u} / p$ ($p = \tau(A_{i,u}) > 0$, $\tilde{p} = 1$) after $S_{36} \times \mathrm{Aut}(C_7^3)$ symmetrization (`order = 36! * 16,464`, `2,268` real-symmetrized parameters, `37` exact integer sum-consistency rows, zero scalar inequalities, purely real $\operatorname{Re}(L_{687}) \succeq 0$):

1. **$Z_{M_2} \succeq 0$ on $M_{2,344}$:** Factored as an exact rational $2 \times 2$ PD DC block `Y_dc_unnorm` (`Y_dc_unnorm[0][0] > 0`, `det > 0`, absorbing $1/\sqrt{343 \cdot 36}$) plus `19` nonnegative rank-2 Fourier modes (`lam_f_M2[k] >= 0`, scaled by $1/(343\cdot 36)$).
2. **$Z_L \succ 0$ on $\operatorname{Re}(L_{687})$:** Factored as
   $$Z_L = \sum_{\rho \in \widehat{B}_3} \sum_{a=0}^{d_\rho - 1} U_{\rho,a} \big(Y_\rho' / d_\rho\big) U_{\rho,a}^T + D_{\text{cushion}} + \Delta_L,$$
   where:
   - All `10` $B_3$ irrep blocks (`A1g..T2u`, max size `60×60`, exact multiplicities `[20, 4, 20, 12, 24, 1, 10, 8, 30, 18]`) are strictly PD via exact rational lower-triangular Cholesky witnesses $L_\rho$ (`min_ratio = 91,563.2x`, verified with balanced-ternary bitplane `&`/`^`/`.bit_count()` Gershgorin dominance);
   - $D_{\text{cushion}} = \operatorname{diag}(\varepsilon_0, \varepsilon_1 I_{343}, \varepsilon_2 I_{343})$ with $(\varepsilon_0, \varepsilon_1, \varepsilon_2) = (4\times 10^{-6}, 2\times 10^{-6}, 5\times 10^{-8})$ plus sparse 2-pass closed-form correction $\Delta_L$ (`2,267` exact rational scalars) satisfies strict rational Gershgorin diagonal dominance on **all `687` rows** (`min_margin = 4.401e-08`, `min_ratio = 7.0x`).
3. **Exact zero stationarity & contradiction:** Every coefficient of all `2,267` free non-$p$ parameters equals **`Fraction(0, 1)`** identically (`2,267/2,267`), and evaluating at $\tilde{p} = 1$ gives
   $$0 \le \langle Z_{M_2}, M_{2,344}\rangle + \langle Z_L, \operatorname{Re}(L_{687})\rangle + \nu^T (E_{\text{ind}} x) = 0.11229834 - 0.31229834 = -0.199999998640 < 0.$$

## Verification & Calibration Summary

- **Zero-shared-code, stdlib-only, zero-matmul verifier** ([`checks/verify_rational_cert.py`](checks/verify_rational_cert.py), `46.41 s`):
  - AST audit: imports `['__future__', 'fractions', 'itertools', 'json', 'pathlib', 'random', 'sys', 'time']`, **`ast.MatMult = 0`**, **banned names (`dot`/`matmul`/`einsum`/`tensordot`/`kron`/`sumprod`/`numpy`/`scipy`/`cvxpy`) = `[]`**
  - `[PASS]` Kernel self-test: balanced-ternary bitplanes == `uint8 Z/256Z` == exact `int`
  - `[PASS]` Check 1: `Z_M2 >> 0` (`Y_dc_unnorm` $2\times 2$ exact PD, all 19 `lam_f_M2 >= 0`)
  - `[PASS]` Check 2: All 10 `Y'_rho/d_rho >> 0` exact balanced-ternary Gershgorin (`min_ratio = 91,563.2x`, `0.86 s`)
  - `[PASS]` Check 3: `D_cushion + Delta_L >> 0` on all 687 rows (`min_margin = 4.401e-08`, `min_ratio = 7.0x`)
  - `[PASS]` Check 4: Exact zero stationarity `g[k] == 0/1` for **ALL `2,267/2,267`** free non-$p$ parameters
  - `[PASS]` Check 5: Exact rational **`F = -0.199999998640 < 0`** (`const = +0.11229834`, `g_p = -0.31229834`)
- **Prior Stage-2 calibrations (on `wick`, dual-solver):**
  - Full `687×687` vs 10 $B_3$-block spectrum match: `rel_err = 8.55e-15`.
  - Classical `m = 32` independent set at `p = 1`: `S_tilde = 343.000000`, `max_eq = 2.25e-13`, `min_eig_all20 = -2.34e-11`, `min_F_triv = +9.51`, `min_F_std = +322`.
  - Continuous threshold: `m = 35.00, 35.24` feasible in both modes (`CLARABEL`, matching synchronous projective $k^*(C_7^3) = 35.243$); `m = 35.50` (`-0.4225` Mode 1, `-0.4290` Mode 2) and `m = 36.00` (`SCS -0.767503` vs `CLARABEL -0.767529` Mode 1; `CLARABEL -0.805225` Mode 2) infeasible.

## Reproduction

```bash
# Verify certificate from scratch (Python stdlib only, zero matmul, ~46 s)
PYTHONDONTWRITEBYTECODE=1 python3 -B research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/checks/verify_rational_cert.py

# Regenerate certificate locally (single-threaded CPU, zero wick, ~54 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
PYTHONDONTWRITEBYTECODE=1 python3 -B research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/checks/generate_rational_cert.py
```
