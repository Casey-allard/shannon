# p5_w08 — Exact `Z[rho]` Cubic-Ring Arithmetic (`rho = 2 cos(pi/7)`)

Standalone pure Lean 4.32.2 (`Init` only, zero external imports, zero `sorry`, zero warnings, zero `Classical.choice`) formalization of the cubic ring
$$\mathbb{Z}[\rho] = \mathbb{Z}[x]/(x^3 - x^2 - 2x + 1)$$
and exact field fractions $\mathbb{Q}[\rho] = \mathbb{Z}[\rho] \otimes_{\mathbb{Z}} \mathbb{Q}$.

## Files
- Canonical staging module: `../staging/ZrhoRing.lean`
- Identical worker copy: `ZrhoRing.lean`
- Lean compile & `#print axioms` log: `lean_check.log`
- Python cross-check: `verify.py` -> `output.json`
- Submission metadata: `submission.json`

## What Is Proved (Lean 4.32.2)
1. **Commutative ring axioms for `Zrho` (`a + b*rho + c*rho^2`, `a,b,c : Int`):**
   `add_comm`, `add_assoc`, `zero_add`, `add_zero`, `neg_add_cancel`, `add_neg_cancel`, `sub_eq_add_neg`, `mul_comm`, `mul_assoc` (via $\mathbb{Z}$-trilinearity on `{1, rho, rho^2}`), `one_mul`, `mul_one`, `zero_mul`, `mul_zero`, `left_distrib`, `right_distrib`, `neg_mul`, `mul_neg`, `ofInt` ring homomorphism, and `rho_minpoly : rho^3 - rho^2 - 2*rho + 1 = 0`.
2. **Galois endomorphisms & multiplicative field norm:**
   `sigma2` ($\rho \mapsto -1 - \rho + \rho^2 = 2\cos(3\pi/7)$), `sigma3` ($\rho \mapsto 2 - \rho^2 = 2\cos(5\pi/7)$), Vieta relations, `mul_conjProd_eq_ofInt_norm : x * (sigma2 x * sigma3 x) = ofInt (norm x)`, and `norm_mul`.
3. **Exact Bucket 13 identities in `Z[rho]`:**
   - `eLov = 2 + rho - rho^2`: `rho * eLov = 1` (exact unit, `N(eLov) = -1`)
   - `lovasz_eigenvalue_zero`: `1 + eLov * (-rho) = 0`
   - `varthetaCbar7 = 5 + 2*rho - 2*rho^2`: `varthetaCbar7 = 1 + 2*eLov` and `rho * varthetaCbar7 = 2 + rho` (`N = -7`)
   - `twoPlusRho * (4 - 3*rho + rho^2) = 7` (`N(2 + rho) = 7`)
   - `varthetaC7 = -1 + 6*rho - 2*rho^2`: `varthetaC7 = rho * (4 - 3*rho + rho^2)` and `(2 + rho) * varthetaC7 = 7 * rho` (`N = -49`)
   - `varthetaC7 * varthetaCbar7 = 7`
4. **Exact field fractions `Qrho` (`num : Zrho`, `den : Int`, `0 < den`):**
   Cross-multiplication equivalence `equiv` (refl/symm/trans), ring laws up to `equiv`, exact inverse `invOfNormNeZero` for any element with `norm ≠ 0`, and direct verification `varthetaC7Q * varthetaCbar7Q ≈ᵣ ofInt 7` from `(7*rho/(2+rho)) * ((2+rho)/rho)`.
5. **Exact univariate polynomial clearing modulo `f(x) = x^3 - x^2 - 2x + 1`:**
   - `x * (2 + x - x^2) - 1 = (-1) * f(x)`
   - `x * (5 + 2x - 2x^2) - (2 + x) = (-2) * f(x)`
   - `(2 + x) * (4 - 3x + x^2) - 7 = 1 * f(x)`
   - `(2 + x) * (-1 + 6x - 2x^2) - 7x = (-2) * f(x)`
   - `(-1 + 6x - 2x^2) * (5 + 2x - 2x^2) - 7 = (-12 + 4x) * f(x)`
   - Plus `evalZ_clear_complement_duality` showing the cleared polynomial vanishes at `rho`.
6. **Exact rational root isolation:**
   `1.801937735 < rho < 1.801937736` (and remaining two roots in `(-2, -1)` and `(0, 1)`) via integer-scaled polynomial sign changes.

## What Is Only Numerical (Cross-Check)
- `verify.py` checks floating-point agreement of `e_Lov = 0.5549581320873712`, `vartheta(Cbar_7) = 2.109916264174742`, and `vartheta(C_7) = 3.3176672073940954` against `math.cos(pi/7)` (`< 1e-13`). Analytic identification of `2 cos(pi/7)` with the unique root in `(1, 2)` is outside core `Init`-only Lean (no Mathlib trig).

## Obstruction-Map Classification / What Was Killed
- Closest bucket: **Bucket 13** (Schatten-$p$ pinching & $\ell_p$-Bessel ($p < 2$), exact $\mathbb{Z}[\rho]$ cubic ring).
- Status: Exact zero-drift Lean arithmetic **infrastructure**, **NOT** a candidate upper bound below `vartheta(C_7) = 3.3176672073940954` (`is_candidate = false`, `gate_passed = false`).
