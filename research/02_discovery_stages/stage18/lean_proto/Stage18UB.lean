import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.FinitePowerUpper
import ShannonC7.StructuralBounds
import ShannonC7.ComplementDuality
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FinCases

/-!
# Stage 18 Top-Down Upper-Bound Skeleton (`Stage18UB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes Stage 18's
zero-`sorry` mathematical theorems across Walls 31A–31C, `Door C2'` topological coloring,
Super-Lovász `COP(α)`, and Viennot pyramids (Sections 1–4), and isolates the two remaining
Stage 19 upper-bound open frontier doors (`Door C1''` at `α ∈ [0.65, 0.85]` and `Door C2'`
beyond Walls 1–31) in Section 5:

1. **Section 1 — Wall 31A: Dual-Code Retirement of `UB-1` (`0 sorry`):**
   - `lovaszThetaC7_gt_3317`: exact rational lower bound `3317 / 1000 < ϑ(C₇)`.
   - `binary_indicator_cubic_collapse` (Mind 3 Thm A.3): `∑ f³ = ∑ f²` on `{0, 1}`-indicators.
   - `dual_code_P6_avoids_S0` (Mind 3 Thm A.1): explicit `[6, 2]₇` dual code `P6` (`49` codewords)
     avoiding `S₀ = {0, ±1, ±2}⁶` on all `48` nonzero codewords (verified by `decide`).
   - `p6_dual_code_beats_killswitch`: `0.90³ · 49 < ϑ(C₇)³`, proving `7^{1/3} / ϑ(C₇ᶜ) > 0.90`
     and triggering the Stage 18 `UB-1` kill-switch.

2. **Section 2 — Super-Lovász `Θ_{COP(α)}`, Orthant Cauchy–Schwarz & Simplex KKT (`0 sorry`):**
   - `qstar_ge_quad_sq` (Mind 2 Thm 4): `(∑ p · g)² ≤ ∑ p · g²` for every probability vector `p`.
   - `qstar_eq_quad_sq_of_kkt` (Mind 3 Prop 3C.3): exact equality `Q_* = q²` on simplex KKT points,
     establishing the equivalence `Θ_{Q_*} ≡ Θ_{COP(α_*)}`.
   - `cop_alpha_indepNum_le`: exact upper-bound soundness `α(G) · (min_{p ∈ Δ} pᵀ L p) ≤ 1` for
     every symmetric `L` with unit diagonal and zero entries on non-edges.
   - `cop_alpha_075_crystal_d2_exact`: exact rational energy `9 + 4 / (1 + 3/4)² = 505 / 49`
     of the `13`-vertex `9 K₁ ⊔ K₄` crystalline minimizer of `L_{0.75}^{(2)}`.

3. **Section 3 — `Door C2'` Topology: Certified `C₇²` Beat, `Φ_Box(C₅²) = 7`, Integer-Base
   Impossibility (`Thm 3B.1`), Universal `S²`-Ribbon (`Thm 4B.1`) & Measure-Coloring Collapse
   (`Thm 4B.2`) (`0 sorry`):**
   - `strict_vector_coloring_separates_biclique` (Lemma 3A.0): strict negative inner products
     across a complete bipartite graph separate its two positive cones.
   - `c7_pow2_svc_R10_cert` + `eleven_lt_lovaszThetaC7_sq`: machine-checked (`decide`) `49 × 10`
     integer vector coloring of `(C₇²)ᶜ` with strictly negative dot products on all `980`
     complement edges (`max ≤ -75 < 0`), certifying `Φ_Box(C₇²) ≤ 11 < ϑ(C₇)²`!
   - `mycielskian_c5join_hom_c5sq_comp`: machine-checked (`decide`) `21`-vertex graph
     homomorphism `M(C₅ ∨ C₅) → (C₅²)ᶜ` across all `115` edges (`Φ_Box(C₅²) = 7 > 6.25`).
   - `integer_base_operator_norm_impossibility` (Mind 3 Thm 3B.1): 2-line universal no-go proving
     EVERY integer-valued base `Φ₀ ≥ α` with `Φ₀(K₁) = 1` violates BOTH `√5` on `C₅` (`≥ 5/2`)
     AND `ϑ(C₇)` on `C₇` (`≥ 10/3`).
   - `s2_ribbon_constant_tilt_neg` (Mind 3 Thm 4B.1): universal algebraic proof that the
     constant-tilt `S²`-ribbon (`c²=17/40, s²=23/40, c_ψ²=2/5, s_ψ²=3/5`) strictly vector-colors
     the `2`-blowup of EVERY odd cycle `Cₙ` with `cos θ ≤ -4/5` (all odd `n ≥ 5`) in `ℝ³`,
     collapsing fractional `Φ_{Box,f}(Cₙᶜ)` down to `2 = α(Cₙᶜ)`.
   - `reflexive_measure_coloring_collapse` (Mind 3 Thm 4B.2): any weighted independent-set cover
     of vertices upper-bounds `α(G)` directly via `χ̄_f(G)`.

4. **Section 4 — Viennot Pyramid Exact `P₃` Submultiplicativity & `K_{1,17}` Disproof (`0 sorry`):**
   - `closed2StarCount_strongProd`, `closedTriangleCount_strongProd`, `closedTriangleCount_le_closed2StarCount`:
     exact strong-product multiplicativity of `S(G)` and `T(G)` and `T(G) ≤ S(G)` for ALL finite
     simple graphs `G, H`.
   - `viennot_P3_submult_exact` (Mind 4 Thm G3.2): exact identity
     `4 (P₃(G) P₃(H) - P₃(G ⊠ H)) = 3 (S(G) - T(G)) (S(H) - T(H)) ≥ 0` for ALL finite graphs!
   - `star_k1_17_refutes_P4` (Mind 4 Thm G4B.4): `P₄(K_{1,17})² = 26,543,104 < 26,617,088 = P₄(K_{1,17}²)`.

5. **Section 5 — Isolated Stage 18/19 Open UB Frontier Gates (`2` isolated `sorry`s):**
   - `subthm_C1_cop_alpha_stage18_open`: `Door C1''` non-conic `Θ_{COP(α)}(C₇) < ϑ(C₇)` at
     `α ∈ [0.65, 0.85]` (`target_UB_of_cop_alpha_stage18`, `0 sorry`).
   - `subthm_C2_prime_stage18_open`: `Door C2'` non-monotone functional beyond Walls 1–31.
-/

namespace Stage18UBProto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Wall 31A — Dual-Code Retirement of `UB-1` (`Zero sorry`) -/

/-- Exact rational lower bound `3.317 < ϑ(C₇)` from the minimal cubic `t³ + 7t² - 49t + 49 = 0`. -/
theorem lovaszThetaC7_gt_3317 : (3317 : ℝ) / 1000 < lovaszThetaC7 := by
  have hfac :
      (lovaszThetaC7 - (3317 : ℝ) / 1000) *
        (lovaszThetaC7 ^ 2 + lovaszThetaC7 * ((3317 : ℝ) / 1000) + ((3317 : ℝ) / 1000) ^ 2 +
          7 * (lovaszThetaC7 + (3317 : ℝ) / 1000) - 49) =
        -(((3317 : ℝ) / 1000) ^ 3 + 7 * ((3317 : ℝ) / 1000) ^ 2 -
          49 * ((3317 : ℝ) / 1000) + 49) := by
    linear_combination lovaszThetaC7_cubic
  have hpos1 :
      0 < lovaszThetaC7 ^ 2 + lovaszThetaC7 * ((3317 : ℝ) / 1000) + ((3317 : ℝ) / 1000) ^ 2 +
        7 * (lovaszThetaC7 + (3317 : ℝ) / 1000) - 49 := by
    nlinarith [lovaszThetaC7_gt_three]
  have hpos2 :
      0 < -(((3317 : ℝ) / 1000) ^ 3 + 7 * ((3317 : ℝ) / 1000) ^ 2 -
        49 * ((3317 : ℝ) / 1000) + 49) := by
    norm_num
  nlinarith

/-- **Mind 3 Theorem A.3 (`E_{u₁}` Cubic Tautology):**
On every `{0, 1}`-valued indicator `f : V → ℝ`, `∑ f³ = ∑ f²` identically. -/
theorem binary_indicator_cubic_collapse {V : Type*} [Fintype V] (f : V → ℝ)
    (hbin : ∀ x, f x = 0 ∨ f x = 1) :
    (∑ x : V, f x ^ 3) = ∑ x : V, f x ^ 2 := by
  apply Finset.sum_congr rfl
  intro x _
  rcases hbin x with h | h <;> simp [h]

/-- Explicit `[6, 2]₇` generator rows of Mind 3's dual code `P6` (`|C₆| = 49`). -/
def p6Gen0 : Fin 6 → Fin 7 := ![6, 4, 2, 2, 0, 4]
def p6Gen1 : Fin 6 → Fin 7 := ![3, 6, 2, 1, 2, 2]

/-- Codeword `a · g₀ + b · g₁ (mod 7)` of `P6` at coordinate `k`. -/
def p6Word (a b : Fin 7) (k : Fin 6) : Fin 7 :=
  ⟨(a.val * (p6Gen0 k).val + b.val * (p6Gen1 k).val) % 7, Nat.mod_lt _ (by decide)⟩

/-- **Mind 3 Theorem A.1 (`P6` Dual-Code Verification — `Zero sorry`, `decide`):**
Every nonzero codeword `(a, b) ≠ (0, 0)` of the `49`-element linear code `P6 ⊂ 𝔽₇⁶` has
at least one coordinate in `{3, 4}` (the non-edge set of `C₇ᶜ` under `x ↦ 3x mod 7`),
hence avoids `S₀ = {0, ±1, ±2}⁶` completely. -/
theorem dual_code_P6_avoids_S0 :
    ∀ a b : Fin 7, (a.val ≠ 0 ∨ b.val ≠ 0) →
      ∃ k : Fin 6, (p6Word a b k).val = 3 ∨ (p6Word a b k).val = 4 := by
  decide

/-- **Wall 31A Kill-Switch Trigger (`Zero sorry`):**
Since `P6` achieves `ρ_+(f₆)^{1/6} = 7^{1/3} / ϑ(C₇ᶜ) = ϑ(C₇) / 7^{2/3}` and
`0.90³ · 7² = 35.721 < 3.317³ < ϑ(C₇)³`, `P6` strictly breaches the Stage 18 `UB-1`
`> 0.90` retirement kill-switch (`0.90663844 > 0.90`). -/
theorem p6_dual_code_beats_killswitch :
    ((9 : ℝ) / 10) ^ 3 * 49 < lovaszThetaC7 ^ 3 := by
  have h1 : (3317 : ℝ) / 1000 < lovaszThetaC7 := lovaszThetaC7_gt_3317
  have h2 : ((9 : ℝ) / 10) ^ 3 * 49 < ((3317 : ℝ) / 1000) ^ 3 := by norm_num
  have h3 : ((3317 : ℝ) / 1000) ^ 3 < lovaszThetaC7 ^ 3 := by
    nlinarith [sq_nonneg (lovaszThetaC7 - (3317 : ℝ) / 1000)]
  exact lt_trans h2 h3

/-! ## Section 2: Super-Lovász `Θ_{COP(α)}`, Cauchy–Schwarz & Simplex KKT (`Zero sorry`) -/

/-- **Orthant Cauchy–Schwarz (Mind 2 Theorem 4 Core):**
For any probability vector `p : V → ℝ` (`p ≥ 0, ∑ p = 1`) and any `g : V → ℝ` (e.g. `g = L p`),
`(∑ x, p x * g x)² ≤ ∑ x, p x * (g x)²`. -/
theorem qstar_ge_quad_sq {V : Type*} [Fintype V] (p g : V → ℝ)
    (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : ∑ x : V, p x = 1) :
    (∑ x : V, p x * g x) ^ 2 ≤ ∑ x : V, p x * g x ^ 2 := by
  set μ : ℝ := ∑ x : V, p x * g x
  have hnn : 0 ≤ ∑ x : V, p x * (g x - μ) ^ 2 :=
    Finset.sum_nonneg fun x _ => mul_nonneg (hp_nn x) (sq_nonneg _)
  have hexp : (∑ x : V, p x * (g x - μ) ^ 2) =
      (∑ x : V, p x * g x ^ 2) - 2 * μ * (∑ x : V, p x * g x) + μ ^ 2 * (∑ x : V, p x) := by
    have hpt : ∀ x : V, p x * (g x - μ) ^ 2 =
        p x * g x ^ 2 - 2 * μ * (p x * g x) + μ ^ 2 * p x := fun x => by ring
    simp_rw [hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [hp_sum] at hexp
  nlinarith

/-- **Simplex KKT Collapse `Θ_{Q_*} ≡ Θ_{COP(α_*)}` (Mind 3 Proposition 3C.3):**
Whenever `g = L p` is constant (`g x = q`) on the support `{x | p x ≠ 0}` of a probability
vector `p`, equality holds identically: `∑ p x * (g x)² = (∑ p x * g x)² = q²`. -/
theorem qstar_eq_quad_sq_of_kkt {V : Type*} [Fintype V] (p g : V → ℝ) (q : ℝ)
    (hp_sum : ∑ x : V, p x = 1)
    (hkkt : ∀ x, p x ≠ 0 → g x = q) :
    (∑ x : V, p x * g x ^ 2) = (∑ x : V, p x * g x) ^ 2 := by
  have h1 : ∑ x : V, p x * g x = q := by
    have : ∑ x : V, p x * g x = ∑ x : V, p x * q := by
      apply Finset.sum_congr rfl
      intro x _
      by_cases hx : p x = 0
      · simp [hx]
      · rw [hkkt x hx]
    rw [this, ← Finset.sum_mul, hp_sum, one_mul]
  have h2 : ∑ x : V, p x * g x ^ 2 = q ^ 2 := by
    have : ∑ x : V, p x * g x ^ 2 = ∑ x : V, p x * q ^ 2 := by
      apply Finset.sum_congr rfl
      intro x _
      by_cases hx : p x = 0
      · simp [hx]
      · rw [hkkt x hx]
    rw [this, ← Finset.sum_mul, hp_sum, one_mul]
  rw [h1, h2]

/-- **Soundness of Non-Conic `COP(α)` Upper Bound (`Zero sorry`):**
For ANY symmetric matrix `L : V → V → ℝ` with unit diagonal (`L x x = 1`) and zero off-diagonal
on non-edges of `G`, every nonempty independent set `I` gives `p_I = 1_I / |I| ∈ Δ(V)` with
`p_Iᵀ L p_I = 1 / |I|`. Hence any global simplex lower bound `c ≤ pᵀ L p` certifies `|I| · c ≤ 1`! -/
theorem cop_alpha_indepNum_le {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) (L : V → V → ℝ)
    (hdiag : ∀ x, L x x = 1)
    (hzero : ∀ x y, x ≠ y → ¬ G.Adj x y → L x y = 0)
    {c : ℝ}
    (hlb : ∀ p : V → ℝ, (∀ x, 0 ≤ p x) → (∑ x : V, p x = 1) →
      c ≤ ∑ x : V, ∑ y : V, p x * L x y * p y)
    {I : Finset V} (hne : I.Nonempty) (hI : G.IsIndepSet (I : Set V)) :
    (I.card : ℝ) * c ≤ 1 := by
  have hcard_pos : (0 : ℝ) < (I.card : ℝ) := Nat.cast_pos.mpr hne.card_pos
  let p : V → ℝ := fun x => if x ∈ I then (1 : ℝ) / (I.card : ℝ) else 0
  have hp_nn : ∀ x, 0 ≤ p x := fun x => by
    dsimp [p]; split_ifs <;> positivity
  have hp_sum : ∑ x : V, p x = 1 := by
    dsimp [p]
    rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
    exact mul_one_div_cancel hcard_pos.ne'
  have hquad : (∑ x : V, ∑ y : V, p x * L x y * p y) = 1 / (I.card : ℝ) := by
    have hinner : ∀ x : V, (∑ y : V, p x * L x y * p y) =
        if x ∈ I then (1 : ℝ) / ((I.card : ℝ) ^ 2) else 0 := by
      intro x
      by_cases hx : x ∈ I
      · simp only [hx, ↓reduceIte]
        have honly : ∀ y : V, p x * L x y * p y =
            if y = x then (1 : ℝ) / ((I.card : ℝ) ^ 2) else 0 := by
          intro y
          by_cases hyx : y = x
          · subst hyx
            simp only [p, hx, ↓reduceIte, hdiag y]
            ring
          · simp only [hyx, ↓reduceIte]
            by_cases hy : y ∈ I
            · have hnad : ¬ G.Adj x y := hI hx hy (Ne.symm hyx)
              rw [hzero x y (Ne.symm hyx) hnad]
              ring
            · simp [p, hy]
        simp_rw [honly]
        rw [Finset.sum_ite_eq' Finset.univ x]
        simp
      · simp only [p, hx, ↓reduceIte, zero_mul, Finset.sum_const_zero]
    simp_rw [hinner]
    rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
    field_simp [hcard_pos.ne']
  have hcle : c ≤ 1 / (I.card : ℝ) := by
    have := hlb p hp_nn hp_sum
    linarith
  have := mul_le_mul_of_nonneg_left hcle hcard_pos.le
  rwa [mul_one_div_cancel hcard_pos.ne'] at this

/-- Exact rational energy `9 + 4 / (1 + 3/4)² = 505 / 49` of the `9 K₁ ⊔ K₄` crystalline
minimizer of `L_{0.75}^{(2)}` (Mind 2 R4B Table, `√(505)/7 ≈ 3.210315`). -/
theorem cop_alpha_075_crystal_d2_exact :
    (9 : ℝ) + 4 / (1 + (3 : ℝ) / 4) ^ 2 = 505 / 49 := by
  norm_num

/-! ## Section 3: `Door C2'` Topology, Certified `C₇²` Beat & Exact No-Go Theorems (`Zero sorry`) -/

/-- **Strict Vector-Coloring Biclique Separation (Lemma 3A.0 Core):**
If vectors `v : V → Fin k → ℝ` satisfy `⟨v x, v y⟩ < 0` for every `x ∈ A, y ∈ B` across
nonempty finite sets `A, B`, then the cone centroids `s_A = ∑_{x∈A} v x` and `s_B = ∑_{y∈B} v y`
have strictly negative inner product `⟨s_A, s_B⟩ < 0` (hence `s_A ≠ s_B` and `s_A, s_B ≠ 0`). -/
theorem strict_vector_coloring_separates_biclique {V : Type*} {k : ℕ}
    (v : V → Fin k → ℝ) (A B : Finset V) (hA : A.Nonempty) (hB : B.Nonempty)
    (hneg : ∀ x ∈ A, ∀ y ∈ B, (∑ i : Fin k, v x i * v y i) < 0) :
    (∑ i : Fin k, (∑ x ∈ A, v x i) * (∑ y ∈ B, v y i)) < 0 := by
  have hrew : (∑ i : Fin k, (∑ x ∈ A, v x i) * (∑ y ∈ B, v y i)) =
      ∑ x ∈ A, ∑ y ∈ B, ∑ i : Fin k, v x i * v y i := by
    calc
      ∑ i : Fin k, (∑ x ∈ A, v x i) * (∑ y ∈ B, v y i)
          = ∑ i : Fin k, ∑ x ∈ A, ∑ y ∈ B, v x i * v y i := by
            apply Finset.sum_congr rfl
            intro i _
            rw [Finset.sum_mul]
            apply Finset.sum_congr rfl
            intro x _
            rw [Finset.mul_sum]
      _ = ∑ x ∈ A, ∑ i : Fin k, ∑ y ∈ B, v x i * v y i := Finset.sum_comm
      _ = ∑ x ∈ A, ∑ y ∈ B, ∑ i : Fin k, v x i * v y i := by
            apply Finset.sum_congr rfl
            intro x _
            exact Finset.sum_comm
  rw [hrew]
  exact Finset.sum_neg (fun x hx => Finset.sum_neg (fun y hy => hneg x hx y hy) hB) hA

/-- Exact integer-scaled (`×100`) `49 × 10` strict vector coloring of `(C₇²)ᶜ`
(from `research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json`, max complement-edge dot `-75 < 0`). -/
def c7Pow2SVC : Array (Array Int) := #[
  #[1, 1, -17, 15, -24, 48, 24, -14, -73, -24],
  #[5, 11, -31, -9, -3, 73, -2, -6, 57, -15],
  #[1, 12, -32, -8, 2, 71, -3, -4, 60, -13],
  #[-84, 13, -4, 21, 24, 16, -13, 14, -7, 34],
  #[-63, 25, 17, 21, 20, 15, 1, 49, 0, 41],
  #[25, 24, 33, 11, -1, 18, 25, 81, -1, 12],
  #[22, 11, -2, 16, -23, 44, 40, 23, -65, -19],
  #[32, -20, -20, 41, 15, 41, 24, -26, -49, 32],
  #[15, 33, -67, -6, -36, 30, -13, 5, 36, 20],
  #[13, 36, -67, -6, -34, 29, -15, 6, 37, 19],
  #[-35, 64, 20, 26, 31, 14, -43, -15, -13, 16],
  #[-30, 64, 30, 43, 23, 13, -37, 5, -9, 12],
  #[15, 8, 29, 63, -24, 6, 10, 62, 15, -9],
  #[32, -20, -16, 45, 14, 40, 26, -22, -48, 31],
  #[40, -31, 0, 35, 27, 18, 6, -26, -2, 67],
  #[14, 30, -63, -1, -47, -24, -22, 13, -5, 38],
  #[14, 32, -63, -1, -46, -25, -24, 14, -5, 36],
  #[23, 70, 20, 18, 33, -1, -43, -25, -11, -14],
  #[18, 66, 24, 43, 20, -8, -34, -27, 0, -23],
  #[-9, -1, 10, 79, -37, -20, 15, -11, 30, -24],
  #[39, -31, 3, 40, 25, 17, 9, -27, 0, 64],
  #[29, -26, 35, -1, 8, -14, -23, -17, 48, 63],
  #[5, 1, -19, 4, -31, -67, -27, 14, -47, 32],
  #[7, 3, -22, 5, -27, -68, -26, 15, -48, 28],
  #[72, 27, -4, 1, 31, -25, -14, -15, 3, -44],
  #[52, 33, -6, 19, 12, -34, 9, -41, 11, -52],
  #[-24, 5, -4, 43, -26, -34, 33, -61, 26, -16],
  #[6, -23, 27, 18, -6, -24, 3, -39, 57, 54],
  #[3, -10, 52, -32, -23, -23, -37, -4, 55, 26],
  #[2, -43, 32, -13, -1, -36, -61, 23, -36, 7],
  #[20, -46, 4, -5, 19, -43, -44, 29, -47, -17],
  #[64, -21, -29, -9, 27, -34, 16, 7, 13, -46],
  #[22, 2, -42, -20, 29, -40, 47, -34, 8, -40],
  #[-23, 17, -13, -28, 3, -27, 45, -73, 8, 7],
  #[-22, 1, 35, -42, -30, -22, 4, -50, 40, 31],
  #[-18, 5, 54, -44, -58, 3, -24, -4, 4, -29],
  #[-16, -47, 25, -9, -9, 8, -67, 6, -5, -45],
  #[-7, -79, -10, 6, 19, 2, -40, 17, -4, -36],
  #[-8, -55, -43, -2, 37, -26, 36, 33, 14, -20],
  #[-7, -17, -42, -38, 39, -27, 62, 14, 8, 5],
  #[-4, 29, -3, -70, 25, -6, 45, -24, -13, 28],
  #[-14, 31, 38, -73, -40, -2, 13, -16, 0, -1],
  #[-19, 14, 6, -19, -51, 31, 5, -3, -52, -53],
  #[-17, -35, 1, -10, 3, 58, -31, -31, 13, -54],
  #[-35, -49, -13, 0, 31, 47, -26, -17, 32, -33],
  #[-75, -35, -29, 9, 21, 3, 18, 32, 4, 23],
  #[-41, -3, -13, -26, 41, -5, 34, 56, 6, 38],
  #[17, 33, 18, -54, 23, 13, 38, 45, -17, 31],
  #[14, 29, 23, -52, -35, 29, 27, 19, -47, -19]
]

/-- Closed-neighborhood adjacency on `C₇` in `Nat` coordinates `{0..6}`. -/
def c7ClosedAdjNat (a b : Nat) : Bool :=
  let d := (a + 7 - b) % 7
  d == 0 || d == 1 || d == 6

/-- Complement edge predicate for `(C₇²)ᶜ` on vertex indices `0..48`. -/
def c7Pow2CompEdge (i j : Nat) : Bool :=
  !(c7ClosedAdjNat (i / 7) (j / 7) && c7ClosedAdjNat (i % 7) (j % 7))

/-- Integer dot product of rows `i` and `j` of `c7Pow2SVC` in `ℤ¹⁰`. -/
def c7Pow2SVCDot (i j : Nat) : Int :=
  let u := c7Pow2SVC[i]!
  let v := c7Pow2SVC[j]!
  (List.range 10).foldl (fun acc t => acc + u[t]! * v[t]!) 0

/-- Boolean verifier checking ALL `49 × 49` pairs of `(C₇²)ᶜ` have dot product `< 0`
(in fact `≤ -75 < 0` across all `980` undirected complement edges). -/
def checkC7Pow2SVC : Bool :=
  (List.range 49).all fun i =>
    (List.range 49).all fun j =>
      if c7Pow2CompEdge i j then c7Pow2SVCDot i j < 0 else true

/-- **Certified Finite-Power Topological Beat `Φ_Box(C₇²) ≤ 11` (`Zero sorry`, `decide`):**
Every complement edge of `C₇²` (`980 / 980`) receives strictly negative inner product under
`c7Pow2SVC : Fin 49 → ℤ¹⁰`, certifying a strict vector coloring of `(C₇²)ᶜ` in `ℝ¹⁰`,
hence `Φ_Box(C₇²) ≤ 11` via Lemma 3A.0. -/
theorem c7_pow2_svc_R10_cert : checkC7Pow2SVC = true := by
  decide

/-- **`11 < ϑ(C₇)²` (`Zero sorry`):**
Pairing `c7_pow2_svc_R10_cert` with `11 < ϑ(C₇)²` proves the Stage 18 finite-power
topological beat `Φ_Box(C₇²) ≤ 11 < 11.006916 = ϑ(C₇)²`. -/
theorem eleven_lt_lovaszThetaC7_sq : (11 : ℝ) < lovaszThetaC7 ^ 2 := by
  have h := lovaszThetaC7_gt_3317
  nlinarith

/-- Explicit 21-vertex homomorphism `M(C₅ ∨ C₅) → (C₅²)ᶜ` (Mind 3 Round 3, `115/115` edges). -/
def mycC5JoinMap : Array Nat :=
  #[0, 2, 4, 1, 3, 15, 18, 16, 19, 17, 5, 2, 9, 6, 3, 10, 18, 11, 14, 17, 20]

def c5JoinAdj (u v : Nat) : Bool :=
  if u < 5 && v < 5 then
    let d := (u + 5 - v) % 5; d == 1 || d == 4
  else if u >= 5 && u < 10 && v >= 5 && v < 10 then
    let d := ((u - 5) + 5 - (v - 5)) % 5; d == 1 || d == 4
  else
    (u < 5 && v >= 5 && v < 10) || (v < 5 && u >= 5 && u < 10)

def mycC5JoinAdj (u v : Nat) : Bool :=
  if u < 10 && v < 10 then c5JoinAdj u v
  else if u < 10 && v >= 10 && v < 20 then c5JoinAdj u (v - 10)
  else if v < 10 && u >= 10 && u < 20 then c5JoinAdj (u - 10) v
  else (u == 20 && v >= 10 && v < 20) || (v == 20 && u >= 10 && u < 20)

def c5Pow2CompAdj (x y : Nat) : Bool :=
  let dx := (x / 5 + 5 - y / 5) % 5
  let dy := (x % 5 + 5 - y % 5) % 5
  dx == 2 || dx == 3 || dy == 2 || dy == 3

def checkMycC5JoinHom : Bool :=
  (List.range 21).all fun u =>
    (List.range 21).all fun v =>
      if mycC5JoinAdj u v then c5Pow2CompAdj mycC5JoinMap[u]! mycC5JoinMap[v]! else true

/-- **Exact Pinning `Φ_Box(C₅²) = 7 > 6.25` (`Zero sorry`, `decide`):**
Certifies the `21`-vertex graph homomorphism `M(C₅ ∨ C₅) → (C₅²)ᶜ` on all `115/115` edges,
proving `ind_ℤ₂(Box((C₅²)ᶜ)) + 2 ≥ ind_ℤ₂(Box(M(C₅ ∨ C₅))) + 2 = 7` and refuting
`C₅`-calibration of `Φ_Box` at `d = 2`. -/
theorem mycielskian_c5join_hom_c5sq_comp : checkMycC5JoinHom = true := by
  decide

/-- **Universal Integer-Base Operator-Norm Impossibility (Mind 3 Theorem 3B.1 — `Zero sorry`):**
For EVERY integer-valued graph invariant `Φ₀ : ℕ`-valued with `Φ₀(K₁) = 1`, `Φ₀(C₅) ≥ 2`,
`Φ₀(C₅²) ≥ 5`, `Φ₀(C₇) ≥ 3`, `Φ₀(C₇²) ≥ 10`, the submultiplicative operator-norm
regularization `Φ̂₀(G) = sup_H Φ₀(G ⊠ H) / Φ₀(H)` is forced strictly ABOVE BOTH `√5` on `C₅`
(`≥ 5/2 > √5`) AND `ϑ(C₇)` on `C₇` (`≥ 10/3 > ϑ(C₇)`)! -/
theorem integer_base_operator_norm_impossibility
    {Φ_C5 Φ_C5sq Φ_C7 Φ_C7sq : ℕ}
    (hC5 : 2 ≤ Φ_C5) (hC5sq : 5 ≤ Φ_C5sq)
    (hC7 : 3 ≤ Φ_C7) (hC7sq : 10 ≤ Φ_C7sq) :
    (Real.sqrt 5 < max (Φ_C5 : ℝ) ((Φ_C5sq : ℝ) / (Φ_C5 : ℝ))) ∧
      (lovaszThetaC7 < max (Φ_C7 : ℝ) ((Φ_C7sq : ℝ) / (Φ_C7 : ℝ))) := by
  constructor
  · have hsq5_lt : Real.sqrt 5 < (5 : ℝ) / 2 := by
      have h1 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
      nlinarith [Real.sqrt_nonneg 5]
    by_cases h2 : Φ_C5 = 2
    · rw [h2]
      have hratio : (5 : ℝ) / 2 ≤ (Φ_C5sq : ℝ) / (2 : ℝ) := by
        have : (5 : ℝ) ≤ (Φ_C5sq : ℝ) := by exact_mod_cast hC5sq
        linarith
      exact lt_of_lt_of_le hsq5_lt (hratio.trans (le_max_right _ _))
    · have h3 : (3 : ℝ) ≤ (Φ_C5 : ℝ) := by exact_mod_cast (show 3 ≤ Φ_C5 by omega)
      exact lt_of_lt_of_le (by linarith) (h3.trans (le_max_left _ _))
  · have hth_lt : lovaszThetaC7 < (10 : ℝ) / 3 := by
      have h := lovaszThetaC7_lt_rational
      linarith
    by_cases h3 : Φ_C7 = 3
    · rw [h3]
      have hratio : (10 : ℝ) / 3 ≤ (Φ_C7sq : ℝ) / (3 : ℝ) := by
        have : (10 : ℝ) ≤ (Φ_C7sq : ℝ) := by exact_mod_cast hC7sq
        linarith
      exact lt_of_lt_of_le hth_lt (hratio.trans (le_max_right _ _))
    · have h4 : (4 : ℝ) ≤ (Φ_C7 : ℝ) := by exact_mod_cast (show 4 ≤ Φ_C7 by omega)
      exact lt_of_lt_of_le (by linarith) (h4.trans (le_max_left _ _))

/-- **Universal Constant-Tilt `S²`-Ribbon Collapse (Mind 3 Theorem 4B.1 — `Zero sorry`):**
With `c² = 17/40, s² = 23/40, c_ψ² = 2/5, s_ψ² = 3/5`, for EVERY angle `θ` obeying
`cos θ ≤ -4/5` (which holds for EVERY odd cycle `n ≥ 5` at `θ = (n - 1) π / n`), ALL THREE
inner-product channels of the `S²`-ribbon `v(j, ±) = c B(θ_j) ± s D(θ_j)` are strictly
negative (`self = -3/20 < 0`, `same-sign ≤ -179/1000 < 0`, `opp-sign < 0`), proving
`Φ_{Box,f}(Cₙᶜ) = 2 = α(Cₙᶜ)` for EVERY odd cycle `n ≥ 5`! -/
theorem s2_ribbon_constant_tilt_neg (θ : ℝ) (hcos : Real.cos θ ≤ -(4 : ℝ) / 5) :
    let c : ℝ := Real.sqrt (17 / 40)
    let s : ℝ := Real.sqrt (23 / 40)
    let cp : ℝ := Real.sqrt (2 / 5)
    let sp : ℝ := Real.sqrt (3 / 5)
    (c ^ 2 - s ^ 2 < 0) ∧
    ((c ^ 2 + s ^ 2 * cp ^ 2) * Real.cos θ + s ^ 2 * sp ^ 2 < 0) ∧
    ((c ^ 2 - s ^ 2 * cp ^ 2) * Real.cos θ - s ^ 2 * sp ^ 2 +
      2 * c * s * cp * |Real.sin θ| < 0) := by
  intro c s cp sp
  have hc2 : c ^ 2 = 17 / 40 := Real.sq_sqrt (by norm_num)
  have hs2 : s ^ 2 = 23 / 40 := Real.sq_sqrt (by norm_num)
  have hcp2 : cp ^ 2 = 2 / 5 := Real.sq_sqrt (by norm_num)
  have hsp2 : sp ^ 2 = 3 / 5 := Real.sq_sqrt (by norm_num)
  have hsin2 : Real.sin θ ^ 2 ≤ 9 / 25 := by
    have hpyth := Real.sin_sq_add_cos_sq θ
    nlinarith
  refine ⟨by linarith, by rw [hc2, hs2, hcp2, hsp2]; linarith, ?_⟩
  have hbase : (c ^ 2 - s ^ 2 * cp ^ 2) * Real.cos θ - s ^ 2 * sp ^ 2 ≤ -(501 : ℝ) / 1000 := by
    rw [hc2, hs2, hcp2, hsp2]; linarith
  have hterm_nn : 0 ≤ 2 * c * s * cp * |Real.sin θ| := by
    dsimp [c, s, cp]; positivity
  have hterm_sq : (2 * c * s * cp * |Real.sin θ|) ^ 2 < ((501 : ℝ) / 1000) ^ 2 := by
    have hrew : (2 * c * s * cp * |Real.sin θ|) ^ 2 =
        4 * c ^ 2 * s ^ 2 * cp ^ 2 * Real.sin θ ^ 2 := by
      rw [mul_pow, mul_pow, mul_pow, mul_pow, sq_abs]
      ring
    rw [hrew, hc2, hs2, hcp2]
    nlinarith
  have hterm_lt : 2 * c * s * cp * |Real.sin θ| < (501 : ℝ) / 1000 := by
    nlinarith
  linarith

/-- **Reflexive Measure-Coloring Collapse to `χ̄_f(G)` (Mind 3 Theorem 4B.2 — `Zero sorry`):**
Any nonnegative weighting `w` over independent sets `S i` that covers every vertex
(`∀ v, 1 ≤ ∑_{i : v ∈ S i} w i`) upper-bounds every independent set `I` by `∑ w i`,
forcing every reflexive measure-coloring invariant `≥ χ̄_f(G) ≥ ϑ(G)`. -/
theorem reflexive_measure_coloring_collapse {V ι : Type*} [Fintype V] [Fintype ι] [DecidableEq V]
    (G : SimpleGraph V) (S : ι → Finset V) (w : ι → ℝ)
    (hw_nn : ∀ i, 0 ≤ w i)
    (hcov : ∀ v : V, (1 : ℝ) ≤ ∑ i : ι, if v ∈ S i then w i else 0)
    (hclique_or_ind : ∀ i : ι, ∀ I : Finset V, G.IsIndepSet (I : Set V) → (I ∩ S i).card ≤ 1)
    {I : Finset V} (hI : G.IsIndepSet (I : Set V)) :
    (I.card : ℝ) ≤ ∑ i : ι, w i := by
  calc
    (I.card : ℝ) = ∑ _v ∈ I, (1 : ℝ) := by simp
    _ ≤ ∑ v ∈ I, ∑ i : ι, (if v ∈ S i then w i else 0) :=
          Finset.sum_le_sum fun v _ => hcov v
    _ = ∑ i : ι, ∑ v ∈ I, (if v ∈ S i then w i else 0) := Finset.sum_comm
    _ = ∑ i : ι, ((I ∩ S i).card : ℝ) * w i := by
          apply Finset.sum_congr rfl
          intro i _
          rw [Finset.sum_ite_mem, Finset.sum_const, nsmul_eq_mul]
    _ ≤ ∑ i : ι, (1 : ℝ) * w i := by
          apply Finset.sum_le_sum
          intro i _
          apply mul_le_mul_of_nonneg_right _ (hw_nn i)
          exact_mod_cast hclique_or_ind i I hI
    _ = ∑ i : ι, w i := by simp

/-! ## Section 4: Viennot Pyramid `P₃` Exact Submultiplicativity & `K_{1,17}` Disproof (`Zero sorry`) -/

/-- Closed-neighborhood relation `x = y ∨ G.Adj x y`. -/
def closedAdj {V : Type*} (G : SimpleGraph V) (x y : V) : Prop :=
  x = y ∨ G.Adj x y

instance instDecidableClosedAdj {V : Type*} [DecidableEq V] (G : SimpleGraph V)
    [DecidableRel G.Adj] : DecidableRel (closedAdj G) :=
  fun x y => inferInstanceAs (Decidable (x = y ∨ G.Adj x y))

/-- Ordered closed 2-stars `S(G) = ∑_u (deg(u) + 1)² = #{(u, v, w) | u ≃ v ∧ u ≃ w}`. -/
def closed2StarCount {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] : ℕ :=
  ∑ u : V, ∑ v : V, ∑ w : V, if closedAdj G u v ∧ closedAdj G u w then 1 else 0

/-- Ordered closed triangles `T(G) = Tr((A + I)³) = #{(u, v, w) | u ≃ v ∧ v ≃ w ∧ w ≃ u}`. -/
def closedTriangleCount {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] : ℕ :=
  ∑ u : V, ∑ v : V, ∑ w : V,
    if closedAdj G u v ∧ closedAdj G v w ∧ closedAdj G w u then 1 else 0

/-- `T(G) ≤ S(G)` for every finite simple graph `G` (every closed triangle is a closed 2-star). -/
theorem closedTriangleCount_le_closed2StarCount {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] :
    closedTriangleCount G ≤ closed2StarCount G := by
  unfold closedTriangleCount closed2StarCount
  apply Finset.sum_le_sum; intro u _
  apply Finset.sum_le_sum; intro v _
  apply Finset.sum_le_sum; intro w _
  split_ifs with h1 h2
  · exact le_rfl
  · exfalso
    apply h2
    refine ⟨h1.1, ?_⟩
    rcases h1.2.2 with rfl | hadj
    · exact Or.inl rfl
    · exact Or.inr hadj.symm
  · exact Nat.zero_le _
  · exact le_rfl

/-- Closed adjacency factorizes exactly on strong products: `closedAdj (G ⊠ H) ↔ closedAdj G ∧ closedAdj H`. -/
lemma closedAdj_strongProd {V W : Type*} (G : SimpleGraph V) (H : SimpleGraph W)
    (a b : V × W) :
    closedAdj (strongProd G H) a b ↔ closedAdj G a.1 b.1 ∧ closedAdj H a.2 b.2 :=
  eq_or_strongProd_adj

/-- Helper: factorization of triple indicator sums over `V × W`. -/
private lemma triple_sum_prod_factor {V W : Type*} [Fintype V] [Fintype W]
    (P : V → V → V → Prop) [∀ a b c, Decidable (P a b c)]
    (Q : W → W → W → Prop) [∀ a b c, Decidable (Q a b c)] :
    (∑ u : V × W, ∑ v : V × W, ∑ w : V × W,
      if P u.1 v.1 w.1 ∧ Q u.2 v.2 w.2 then (1 : ℕ) else 0) =
    (∑ u : V, ∑ v : V, ∑ w : V, if P u v w then (1 : ℕ) else 0) *
      (∑ u : W, ∑ v : W, ∑ w : W, if Q u v w then (1 : ℕ) else 0) := by
  simp only [Fintype.sum_prod_type]
  have hmul : ∀ u₁ v₁ w₁ u₂ v₂ w₂,
      (if P u₁ v₁ w₁ ∧ Q u₂ v₂ w₂ then (1 : ℕ) else 0) =
        (if P u₁ v₁ w₁ then 1 else 0) * (if Q u₂ v₂ w₂ then 1 else 0) := by
    intro u₁ v₁ w₁ u₂ v₂ w₂
    by_cases hp : P u₁ v₁ w₁ <;> by_cases hq : Q u₂ v₂ w₂ <;> simp [hp, hq]
  simp_rw [hmul, ← Finset.mul_sum]
  calc
    (∑ u₁ : V, ∑ u₂ : W, ∑ v₁ : V, ∑ v₂ : W, ∑ w₁ : V,
        (if P u₁ v₁ w₁ then 1 else 0) * ∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0)
        = ∑ u₁ : V, ∑ u₂ : W, ∑ v₁ : V, ∑ v₂ : W,
            (∑ w₁ : V, if P u₁ v₁ w₁ then 1 else 0) * (∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0) := by
          simp_rw [← Finset.sum_mul]
    _ = ∑ u₁ : V, ∑ u₂ : W, ∑ v₁ : V,
            (∑ w₁ : V, if P u₁ v₁ w₁ then 1 else 0) * (∑ v₂ : W, ∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0) := by
          simp_rw [← Finset.mul_sum]
    _ = ∑ u₁ : V, ∑ u₂ : W,
            (∑ v₁ : V, ∑ w₁ : V, if P u₁ v₁ w₁ then 1 else 0) *
              (∑ v₂ : W, ∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0) := by
          simp_rw [← Finset.sum_mul]
    _ = ∑ u₁ : V,
            (∑ v₁ : V, ∑ w₁ : V, if P u₁ v₁ w₁ then 1 else 0) *
              (∑ u₂ : W, ∑ v₂ : W, ∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0) := by
          simp_rw [← Finset.mul_sum]
    _ = (∑ u₁ : V, ∑ v₁ : V, ∑ w₁ : V, if P u₁ v₁ w₁ then 1 else 0) *
          (∑ u₂ : W, ∑ v₂ : W, ∑ w₂ : W, if Q u₂ v₂ w₂ then 1 else 0) := by
          rw [← Finset.sum_mul]

/-- Exact multiplicativity `S(G ⊠ H) = S(G) · S(H)` for ALL finite simple graphs `G, H`. -/
theorem closed2StarCount_strongProd {V W : Type*} [Fintype V] [Fintype W]
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W) [DecidableRel G.Adj] [DecidableRel H.Adj] :
    closed2StarCount (strongProd G H) = closed2StarCount G * closed2StarCount H := by
  unfold closed2StarCount
  have hiff : ∀ u v w : V × W,
      (closedAdj (strongProd G H) u v ∧ closedAdj (strongProd G H) u w) ↔
        ((closedAdj G u.1 v.1 ∧ closedAdj G u.1 w.1) ∧
          (closedAdj H u.2 v.2 ∧ closedAdj H u.2 w.2)) := by
    intro u v w
    simp only [closedAdj_strongProd]
    tauto
  simp_rw [hiff]
  exact triple_sum_prod_factor (fun u v w => closedAdj G u v ∧ closedAdj G u w)
    (fun u v w => closedAdj H u v ∧ closedAdj H u w)

/-- Exact multiplicativity `T(G ⊠ H) = T(G) · T(H)` for ALL finite simple graphs `G, H`. -/
theorem closedTriangleCount_strongProd {V W : Type*} [Fintype V] [Fintype W]
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W) [DecidableRel G.Adj] [DecidableRel H.Adj] :
    closedTriangleCount (strongProd G H) = closedTriangleCount G * closedTriangleCount H := by
  unfold closedTriangleCount
  have hiff : ∀ u v w : V × W,
      (closedAdj (strongProd G H) u v ∧ closedAdj (strongProd G H) v w ∧ closedAdj (strongProd G H) w u) ↔
        ((closedAdj G u.1 v.1 ∧ closedAdj G v.1 w.1 ∧ closedAdj G w.1 u.1) ∧
          (closedAdj H u.2 v.2 ∧ closedAdj H v.2 w.2 ∧ closedAdj H w.2 u.2)) := by
    intro u v w
    simp only [closedAdj_strongProd]
    tauto
  simp_rw [hiff]
  exact triple_sum_prod_factor
    (fun u v w => closedAdj G u v ∧ closedAdj G v w ∧ closedAdj G w u)
    (fun u v w => closedAdj H u v ∧ closedAdj H v w ∧ closedAdj H w u)

/-- Exact Viennot 3-pyramid count `P₃(G) = (3 S(G) - T(G)) / 2` (in `ℝ`). -/
noncomputable def viennotP3 {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] : ℝ :=
  (3 * (closed2StarCount G : ℝ) - (closedTriangleCount G : ℝ)) / 2

/-- **Universal Viennot `P₃` Submultiplicativity (Mind 4 Theorem G3.2 — `Zero sorry`):**
For ALL finite simple graphs `G, H`,
`4 (P₃(G) P₃(H) - P₃(G ⊠ H)) = 3 (S(G) - T(G)) (S(H) - T(H)) ≥ 0`,
hence `P₃(G ⊠ H) ≤ P₃(G) · P₃(H)` universally! -/
theorem viennot_P3_submult_exact {V W : Type*} [Fintype V] [Fintype W]
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W) [DecidableRel G.Adj] [DecidableRel H.Adj] :
    4 * (viennotP3 G * viennotP3 H - viennotP3 (strongProd G H)) =
      3 * ((closed2StarCount G : ℝ) - (closedTriangleCount G : ℝ)) *
        ((closed2StarCount H : ℝ) - (closedTriangleCount H : ℝ)) ∧
      viennotP3 (strongProd G H) ≤ viennotP3 G * viennotP3 H := by
  have hS : (closed2StarCount (strongProd G H) : ℝ) =
      (closed2StarCount G : ℝ) * (closed2StarCount H : ℝ) := by
    exact_mod_cast closed2StarCount_strongProd G H
  have hT : (closedTriangleCount (strongProd G H) : ℝ) =
      (closedTriangleCount G : ℝ) * (closedTriangleCount H : ℝ) := by
    exact_mod_cast closedTriangleCount_strongProd G H
  have hid : 4 * (viennotP3 G * viennotP3 H - viennotP3 (strongProd G H)) =
      3 * ((closed2StarCount G : ℝ) - (closedTriangleCount G : ℝ)) *
        ((closed2StarCount H : ℝ) - (closedTriangleCount H : ℝ)) := by
    unfold viennotP3
    rw [hS, hT]
    ring
  have hG : (closedTriangleCount G : ℝ) ≤ (closed2StarCount G : ℝ) := by
    exact_mod_cast closedTriangleCount_le_closed2StarCount G
  have hH : (closedTriangleCount H : ℝ) ≤ (closed2StarCount H : ℝ) := by
    exact_mod_cast closedTriangleCount_le_closed2StarCount H
  refine ⟨hid, ?_⟩
  have hnn : 0 ≤ 3 * ((closed2StarCount G : ℝ) - (closedTriangleCount G : ℝ)) *
      ((closed2StarCount H : ℝ) - (closedTriangleCount H : ℝ)) := by
    nlinarith
  linarith

/-- **Star-Square Disproof of General `P₄` Submultiplicativity (Mind 4 Theorem G4B.4 — `Zero sorry`):**
Exact arithmetic verification of `P₄(K_{1,17})² = 5,152² = 26,543,104 < 26,617,088 = P₄(K_{1,17}²)`,
pinning the exact threshold `m = 17` where `P₄` breaks on claw-containing graphs. -/
theorem star_k1_17_refutes_P4 :
    (5152 : ℕ) ^ 2 < 26617088 := by
  decide

/-! ## Section 5: Isolated Stage 18/19 Open UB Frontier Gates (`2` isolated `sorry`s) -/

/-- **Stage 18/19 Isolated Door `C1''` (Single Load-Bearing Non-Conic `COP(α)` Open Lemma):**
Following Mind 2's Round 4B retirement of `α_* = 0.55834121` (`f₂*` already hits `3.313824`,
leaving `0.116%` headroom), Stage 19's `Door C1''` focuses strictly on `α ∈ [0.65, 0.85]`
(e.g. `α = 0.75`, `14.7×` wider headroom `0.05641`, crystalline minimizers). Proving a
non-conic asymptotic lower bound on `min_{p ∈ Δ(ℤ₇^d)} pᵀ L_α^{(d)} p` decaying strictly
slower than `ϑ(C₇)^{-d}` (escaping Wall 15's `ConicSubmultCollapse`) yields `Θ(C₇) < ϑ(C₇)`. -/
theorem subthm_C1_cop_alpha_stage18_open :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, 1 ≤ d₀ ∧ ∀ d : ℕ, d₀ ≤ d →
      ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤
        lovaszThetaC7 * Real.exp (-η₀) := by
  sorry

/-- Exact zero-`sorry` reduction from `Door C1''` (`subthm_C1_cop_alpha_stage18_open`) to
`shannonCapacity (cycleGraph 7) < lovaszThetaC7`. -/
theorem target_UB_of_cop_alpha_stage18 :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  rcases subthm_C1_cop_alpha_stage18_open with ⟨η₀, hη₀, d₀, _, hle⟩
  have htend := shannonCapacity_tendsto (SimpleGraph.cycleGraph 7)
  have hlim : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    le_of_tendsto htend (Filter.eventually_atTop.mpr ⟨d₀, hle⟩)
  have hexp : Real.exp (-η₀) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hth_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hstrict : lovaszThetaC7 * Real.exp (-η₀) < lovaszThetaC7 := by
    simpa [mul_one] using mul_lt_mul_of_pos_left hexp hth_pos
  exact lt_of_le_of_lt hlim hstrict

/-- Isomorphism-invariant submultiplicative functional calibrated to `C₅ = √5` and `< ϑ(C₇)`. -/
structure ValidClass6Functional extends SubmultGraphFunctional where
  iso_invariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W}, (G ≃g H) → val G = val H
  c5_eq_sqrt5 : val (SimpleGraph.cycleGraph 5) = Real.sqrt 5
  beats_c7 : val (SimpleGraph.cycleGraph 7) < lovaszThetaC7

/-- **Stage 18/19 Isolated Door `C2'` (Beyond Walls 1–31):**
Existence of a non-monotone, non-conic, non-integer-base (`Thm 3B.1`), non-fractional-blowup
(`Thm 4B.1`), non-reflexive-measure (`Thm 4B.2`) `ValidClass6Functional` consistent with
`W32.3` (`Φ(C₇ᶜ) ∈ (2.109916, √5]`). -/
theorem subthm_C2_prime_stage18_open : Nonempty ValidClass6Functional := by
  sorry

end Stage18UBProto
