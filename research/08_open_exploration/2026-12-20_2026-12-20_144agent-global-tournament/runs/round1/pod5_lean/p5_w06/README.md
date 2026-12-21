# p5_w06 — Complement Duality & W32.3 Rational Window (Pure Lean 4.32.2)

**Status:** `proved (Lean)` (infrastructure/certification module, **not** a candidate upper bound breaking `ϑ(C₇)`).  
**Module:** `../staging/ComplementDualityW32.lean` (identical local copy: `ComplementDualityW32.lean`).  
**Compile & axiom log:** `lean_check.log` (exit code `0`, `0` warnings, `0` `sorry`, `0` `native_decide`/`ofReduceBool`).

## What is proved in pure Lean 4.32.2 (`Init` only)
1. **Exact complement duality over `Nat`, `Int`, and `QRat`:**
   - `nat_complement_duality_mul`, `nat_complement_duality_div` (`n / ub < b`), `nat_complement_duality_lb`, `nat_self_compl_lb` (no axioms).
   - `int_complement_duality_scaled`, `int_complement_duality_scaled_lb`, `int_complement_duality_scaled_lb_of_le`, `int_self_compl_scaled_lb`.
   - `qrat_complement_duality_mul`, `qrat_complement_duality_div`, `qrat_complement_duality_pair` on cross-multiplied exact rationals `QRat`.
2. **Pure finite-graph diagonal independence (`SimpleGraphFin n`, zero Mathlib):**
   - `SimpleGraphFin.diagList_isIndep`: `{(i, i) | i : Fin n}` is a duplicate-free independent set of size `n` in `G ⊠ Gᶜ`.
   - `SimpleGraphFin.product_compl_ge_n`, `SimpleGraphFin.graph_complement_duality`, `SimpleGraphFin.graph_complement_duality_pair`: any valid submultiplicative `QRat` graph functional satisfies `F(G) * F(Gᶜ) ≥ n`, so `F(G) < ub → n / ub < F(Gᶜ)`.
3. **Exact cubic minimal polynomial duality & rational brackets for `ϑ(C₇)` and `ϑ(C₇ᶜ)`:**
   - `polyC7_duality_identity`: `polyC7Num (7 * d) u = 49 * polyCbar7Num u d` over `Int`.
   - `polyC7Num_strict_mono` (on `a ≥ 3d`) and `polyCbar7Num_strict_anti` (on `2d ≤ a < b ≤ 7d/3`).
   - Exact axiom-free sign-change certificates at `10^15` and `10^16`:
     - `3317667207394095 / 10^15 < ϑ(C₇) < 3317667207394096 / 10^15` (`P = -11965829951172539084073546592625 < 0 < 18502258049399206764049998196736`).
     - `2109916264174742 / 10^15 < ϑ(C₇ᶜ) < 2109916264174743 / 10^15` (`P̄ = 3515885056580733112696866926488 > 0 > -5667702716378356542639408249593`).
     - `33176672073940953 / 10^16 < ϑ(C₇) < 33176672073940954 / 10^16` and `21099162641747423 / 10^16 < ϑ(C₇ᶜ) < 21099162641747424 / 10^16`.
4. **Exact W32.3 complement-sacrifice window (`10^30` and `10^32`):**
   - `3317667207394096 * 2109916264174741 < 7 * 10^30` (gap `3306535404270864`).
   - `3317667207394095 * 2109916264174742 < 7 * 10^30` (gap `2098784461051510`).
   - `3317667207394096 * 2109916264174742 > 7 * 10^30` (excess `11131803123232`).
   - `3317667207394095 * 2109916264174743 > 7 * 10^30` (excess `1218882746342585`).
   - `33176672073940954 * 21099162641747423 < 7 * 10^32 < 33176672073940954 * 21099162641747424`.
   - Lean corridor boundary `3258840066218353 / 10^15`: `c7LeanLB15 * 2148003540450817 < 7 * 10^30 < c7LeanLB15 * 2148003540450818`.
   - Complete ordering `2109916264174741 < 2109916264174742 < 2109916264174743 < 2148003540450817 < 2148003540450818 < 2236067977499789 < 2236067977499790`.
   - Applied theorems `c7_duality_forces_cbSub15`, `c7_duality_forces_cbLo16`, `c7_corridor_boundary_forces_cbAtLBFloor15`, `w32_scaled_duality_c7`.
5. **Exact `C₅` control & `C₇ᶜ ≤ C₅` co-homomorphism:**
   - `2236067977499789² < 5 * 10^30 < 2236067977499790²` (gap `3114436504955479`, excess `1357699450044100`).
   - Explicit bijection `i ↦ (2 * i) mod 5` witnessing `C₅ ≅ C₅ᶜ` (`c5SelfCompl_left_inv`, `c5SelfCompl_right_inv`, `c5SelfCompl_adj`).
   - Explicit homomorphism `C₇ → C₅` (`[0, 1, 0, 1, 2, 3, 4]`) and composed co-homomorphism `C₇ᶜ ≤ C₅` (`cohomCbar7toC5_valid`).
   - Explicit size-5 independent set `{(t, 2t mod 5)}` in `C₅ ⊠ C₅` yielding `c5_functional_sq_ge_five`.

## What is only numerical / not claimed
- Linking the exact integer cubics `polyC7Num`/`polyCbar7Num` to transcendental `Real.cos (π / 7)` requires Mathlib (`Real`) and is already proved separately in read-only `ShannonC7/CubicBounds.lean`.
- This module does **not** propose a new upper-bound functional beating `ϑ(C₇)`; closest obstruction-map buckets are **3** and **13**.
