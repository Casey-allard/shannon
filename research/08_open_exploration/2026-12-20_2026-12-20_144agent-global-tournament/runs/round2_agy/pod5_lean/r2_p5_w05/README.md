# r2_p5_w05 — Degree-3 Irrationality of `vartheta(C_7)^d` in `Z[rho]`

**Status:** `proved (Lean)` (pure `Init`-only Lean 4.32.2, zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).  
**Lean module:** [`../staging/VarthetaIrrational.lean`](../staging/VarthetaIrrational.lean)  
**Compile & axiom log:** [`compile_log.txt`](compile_log.txt)

## Summary of Results

Over `ZRho := Z[rho] / (rho^3 - rho^2 - 2*rho + 1)` (where `rho = 2 cos(pi/7)`):

- **Proved (Lean 4.32.2, pure kernel):**
  - Commutative ring axioms for `ZRho`.
  - Exact Lovász theta identities:
    - `vartheta = (-1, 6, -2)` satisfies `(2 + rho) * vartheta = 7 * rho` (`vartheta_eq_fraction`, no axioms).
    - `varthetaBar = (5, 2, -2)` satisfies `rho * varthetaBar = rho + 2` (`varthetaBar_eq_fraction`, no axioms).
    - `vartheta * varthetaBar = 7` (`complement_duality`, no axioms).
  - Irreducibility of `p(x) = x^3 - x^2 - 2x + 1`:
    - Mod 2 (`x^3 + x^2 + 1`): no roots (`minPoly_no_root_mod2`) and no degree `(1,2)` factorization over `F_2` (`minPoly_irreducible_mod2`, no axioms).
    - Over `Q` and `Z`: `p^3 - p^2 q - 2 p q^2 + q^3 != 0` for all `q != 0` (`minPoly_no_rat_root`, `minPoly_no_int_root`).
  - Multiplicative Galois norm `norm x := det(leftMat x)`:
    - `norm (x * y) = norm x * norm y` (`norm_mul`, via `3x3` `Mat3.det_mul`).
    - `x * adjElem x = ofInt (norm x)` (`mul_adjElem`).
    - `norm x = 0 <-> x = 0` (`norm_eq_zero_iff`, via mod-2 anisotropy of `Z[rho]/(2) ~= F_8` and 2-adic descent).
    - `norm vartheta = -49`, `norm varthetaBar = -7`, `norm (vartheta ^ d) = (-49) ^ d` (`norm_vartheta_pow`).
    - Independent 7-adic Galois-norm proof for all `3 ∤ d`: `vartheta_pow_not_int_via_norm`.
  - General all-`d >= 1` irrationality via exact 2-adic LTE:
    - Odd `d`: `(vartheta ^ d).b % 4 = 2 != 0` (`oddPow_b_mod4`).
    - Even `d = 2^(e+1) * (2k + 1)`: `vartheta ^ d = 1 + 2^(e+2) * v` with `v.c % 2 = 1`, so `(vartheta ^ d).c != 0` (`evenLift_pow_odd`, `vartheta_pow_two_pow_lift`).
    - Hence `vartheta_pow_irrational_coord`, `vartheta_pow_not_rat` (`ofInt q * vartheta ^ d != ofInt p` for all `d >= 1, q != 0`), and `vartheta_pow_not_int`.
  - Injective embedding into **any** characteristic-0 commutative ring `R` containing a root `r` of `r^3 - r^2 - 2r + 1 = 0` (in particular `ℝ` with `r = 2 cos(pi/7)`):
    - `CharZeroCommRing.eval_injective`
    - `CharZeroCommRing.vartheta_pow_eval_not_rat`
    - `CharZeroCommRing.vartheta_pow_eval_not_int`
    - `CharZeroCommRing.p3_w23_disqualified`: `∀ d ≥ 1, ∀ M : Nat, intCast (M : Int) ≠ eval r (vartheta ^ d)`.
  - Explicit kernel-verified certificates for `d = 1..7` (`vt_pow_1..7`, `norm_vt_pow_1..7`, `vt_pow_not_int_1..7`, `vt_pow_not_rat_1..7`).

- **Exact coordinates & norms (`d = 1..7`, kernel-verified + Python 3.15 cross-checked):**
  - `d=1`: `(-1, 6, -2)`, `N = -49`
  - `d=2`: `(21, -56, 28)`, `N = 2401`
  - `d=3`: `(-245, 686, -294)`, `N = -117649`
  - `d=4`: `(2793, -7840, 3528)`, `N = 5764801`
  - `d=5`: `(-32585, 91238, -40474)`, `N = -282475249`
  - `d=6`: `(376957, -1056440, 470596)`, `N = 13841287201`
  - `d=7`: `(-4372221, 12249902, -5450270)`, `N = -678223072849`

- **Numerical (cross-check only, in `output.json`):**
  - 60-digit `Decimal` Galois conjugates `a + b*r + c*r^2` for `r = 2 cos(k*pi/7)`, `k = 1, 3, 5`, agree with `vartheta(C_7)^d` and product norm `(-49)^d` to `< 1e-40` relative error for `d = 1..12` (all three conjugates distinct). Note: naive `float64` evaluation exhibits cancellation by `d = 12` (`~1e12` terms cancelling to `~1.7e6`), which is why `script.py` uses 60-digit `Decimal`.

- **Killed / disqualified:**
  - `P3-W23`'s literal Boolean premise `|I| = vartheta(C_7)^d` is impossible for every integer `d >= 1` and every finite set cardinality `M ∈ ℕ`.

This is a standalone Lean 4 formalization / obstruction lemma (`is_candidate: false`), not a new upper-bound candidate for `Theta(C_7)`.
