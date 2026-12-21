# `r2_p5_w02` — Exact `P_6 <=> Kbar_3` Co-Homomorphism Equivalence & Kills of `P2-W22` and `p2_w11`

**Pod:** `pod5_lean`  
**Status:** `proved (Lean)` (`is_candidate: false`, `gate_passed: false`)  
**Lean module:** [`../staging/P6EquivKbar3.lean`](../staging/P6EquivKbar3.lean) (Lean 4.32.2, `Init`-only, zero `sorry`, zero `admit`, zero `native_decide`)  
**Verification:** [`script.py`](script.py), [`output.json`](output.json), [`compile_axiom.log`](compile_axiom.log)

---

## Proved (Lean 4.32.2, Pure Kernel)

1. **Exact bidirectional co-homomorphisms `P_6 ≡ Kbar_3`:**
   - `P_6 ≤ Kbar_3` via `[0, 0, 1, 1, 2, 2]` (`isCoHom_P6_to_Kbar3`) and `[0, 0, 2, 2, 1, 1]` (`isCoHom_P6_to_Kbar3_alt`).
   - `Kbar_3 ≤ P_6` via `[0, 2, 4]` (`isCoHom_Kbar3_to_P6`).
   - Strict non-isomorphism `¬ GraphIso P6 Kbar3` (`P6_not_iso_Kbar3`, pigeonhole `Fin 6 → Fin 3`).
   - Full classification: `classify_P6_to_Kbar3` (unique `K_2`-cover `{{0,1},{2,3},{4,5}}`, count = `6` in `count_P6_to_Kbar3`) and `classify_Kbar3_to_P6` (4 maximum independent sets `{0,2,4}, {0,2,5}, {0,3,5}, {1,3,5}`, count = `24` in `count_Kbar3_to_P6`).
   - Strong-product preservation (`isCoHom_strongProd`), inductive all-`d` equivalence `P_6^{⊠d} ≡ Kbar_{3^d}` (`P6_pow_equiv_Kbar_pow`), and Gate v7/v8 embedding `P_6 ≤ C_7` via `[0, 0, 2, 2, 4, 4]` and `[0, 0, 4, 4, 2, 2]` (`isCoHom_P6_to_C7`, `isCoHom_P6_to_C7_alt`).
2. **Spectral-point forcing:**
   - `spectralPoint_P6_eq_Kbar3`: every monotone normalized spectral point satisfies `φ(P_6) = φ(Kbar_3) = 3`.
   - `spectralPoint_three_le_C7`: `3 = φ(P_6) ≤ φ(C_7)`.
   - `vrana_corner_P6_uniform_pin` & `P6_uniform_radius_le_third`: anti-blocking corner uniform radius on `P_6` is pinned at `c = 1/3`.
3. **Exact Gate v7/v8 kill of `P2-W22` (`P2-W22-MS-QUAD-47`, `M_G = I + (4/7) A_G`):**
   - `Kbar_3` exact optimality: `3(x_0^2+x_1^2+x_2^2) ≥ (x_0+x_1+x_2)^2` (`P2W22_Kbar3_lower`), attained at `(1,1,1)/3` (`φ(Kbar_3) = 3`).
   - Mirror exact witnesses on `P_6`: `x* = (61, 0, 49, 21, 21, 49)/201` and `y* = (49, 21, 21, 49, 0, 61)/201` both satisfy `sum = 201` and `q = 61/201`.
   - Exact KKT gradient `7(M_{P_6} x*) = (427, 440, 427, 427, 427, 427)` (`P2W22_P6_KKT_gradient`), dual gap `13/1407 > 0` on vertex `1`.
   - **Global optimality on all of `Δ_6` (no compactness/KKT needed):** exact rank-4 centrosymmetric `(2+2)` rational SOS identity with common denominator `118188`:
     $$118188\bigl(x^T M_{P_6} x - \tfrac{61}{201}(\textstyle\sum x_i)^2\bigr) = 5(-7x_0+60x_1-7x_2-7x_3+60x_4-7x_5)^2 + 469(7x_0-11x_2-11x_3+7x_5)^2 + 1206(7x_0+4x_1-4x_4-7x_5)^2 + 2814(4x_1+3x_2-3x_3-4x_4)^2 + 20904 x_1 x_4 \ge 0.$$
   - Reduced form `201 * q(x) ≥ 61 * (∑ x_i)^2` (`P2W22_P6_global_lower_reduced`), exact `φ(P_6) = 201/61 = 3 + 18/61 > 3` (`P2W22_killed_by_P6_equiv_Kbar3`).
4. **Exact Gate v7/v8 kill of `p2_w11` (`T_G(7/4)`):**
   - `Kbar_3` exact optimality: `9(a^3+b^3+c^3) ≥ (a+b+c)^3` for all `a,b,c ≥ 0` (`p2w11_Kbar3_lower`), attained at `(1,1,1)/3` (`φ_3^{min}(Kbar_3) = 3`).
   - Tiny exact witness `x_tiny = (2, 0, 1, 1, 0, 2)/6 ∈ Δ_6`: `T = 43/432 < 1/9` (`p2w11_P6_tiny_witness`, `φ > 3.1696 > 3`).
   - Sharp exact witness `x_sharp = (198, 44, 125, 125, 44, 198)/734 ∈ Δ_6`: `T = 74139307/790893808 < (1000000/3266140)^2 < 1/9` (`p2w11_P6_sharp_gt_3_266140`, `p2w11_killed_by_P6_equiv_Kbar3`), proving `φ_3^{min}(P_6) > 3.266140 > 3`.

## Exact Arithmetic (Python `Fraction`)

Cross-checked independently in `script.py` (saved in `output.json`): all 6/24 co-homomorphisms, all 36 entries of the `P2-W22` SOS decomposition, mirror witnesses, KKT gradient, and both `p2_w11` rational witnesses.

## Numerical Context

- `P2-W22`: `201/61 ≈ 3.295081967213` (exact gap `18/61 ≈ 0.295082`).
- `p2_w11`: `x_sharp` gives `T ≈ 0.093741165059`, `φ ≈ 3.266140226834 > 3.266140` (unconstrained SLSQP optimum `3.266140263849`).

## Killed

- **`P2-W22` (`P2-W22-MS-QUAD-47`)**: **killed** — violates `P_6 ≡ Kbar_3` (`φ(P_6) = 201/61 > 3`).
- **`p2_w11` (`T_G(7/4)`)**: **killed** — violates `P_6 ≡ Kbar_3` (`φ_3^{min}(P_6) > 3.266140 > 3`).

## Scope Note

This module certifies the `P_6 ≡ Kbar_3` forcing theorem and kills two refuted candidates (Bucket 37). It makes no new claim on `Θ(C_7)`.
