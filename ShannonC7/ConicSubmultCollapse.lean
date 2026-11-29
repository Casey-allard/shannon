import ShannonC7.ComplementDuality
import Mathlib.Analysis.Matrix.Order
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Universal `⊗`-Closed Copositive Cone Collapse to `PSD`

This module formalizes the Sprint 5 Round 2 (`spectrum_new_point` R2-1) obstruction theorem:
any sequence of copositive cones `{K_n ⊆ COP_n}` that is closed under Kronecker products with
`Z_E2 = !![1, -1; -1, 1]` collapses back into the positive semidefinite cone (`K_n ⊆ PSD_n`).
Consequently, no `⊗`-closed copositive conic relaxation containing `Z_E2` can beat `ϑ(C₇)`.

## Main Results
1. `tensor_closed_copositive_collapse` & `tensor_closed_copositive_collapse_matrix`:
   For any `n` and any `B : Fin n → Fin n → ℝ` (not even assumed symmetric), if `Z_E2 ⊗ B`
   is copositive on all entrywise nonnegative vectors `w : Fin 2 → Fin n → ℝ`, then
   `0 ≤ ∑ i, ∑ j, v i * B i j * v j` for every `v : Fin n → ℝ`, and the symmetrization
   `(B + Bᵀ) / 2` is positive semidefinite.
2. `lovaszTheta_c7_eq` & `conic_family_collapse_ge_lovasz`:
   Any `TensorClosedCopositiveFamily` forces `K_n ⊆ PSD_n`, whence every conic certificate
   `M - J_n ∈ K_n` (`M_ii ≤ t`, `M_uv = 0` on non-edges) satisfies `lovaszTheta G ≤ t`,
   and in particular `lovaszThetaC7 ≤ t` on `C₇`.
3. `a3_psd_plus_nn_copositive` & `a3_kronecker_not_copositive`:
   Explicit counterexample `A3 = !![1, -1, 1; -1, 1, 1; 1, 1, 1] ∈ PSD₃ + NN₃`, which is
   copositive on `ℝ³_{\ge 0}`, yet `A3 ⊗ A3` fails copositivity at `w = (1, 1, 0, 0, 0, 1, 0, 0, 0)`
   (quadratic form `-3 < 0`, and `-1/3 < 0` at `w / 3`).
4. `tensor_power_copositive_iff`, `fitting_all_tensor_powers_copositive_ge_lovasz`, &
   `c7_fitting_all_tensor_powers_copositive_ge_lovasz` (Round 3 characterization):
   For every symmetric matrix `M : Matrix V V ℝ`, ALL tensor powers `M^{⊗ k}` (`k ≥ 1`)
   are copositive iff `M.PosSemidef ∨ ∀ i j, 0 ≤ M i j`. Removing both the cone-family
   axioms and `Z_{E_2} ∈ K_2`, every symmetric fitting slack `Z = M - J` on a non-complete
   graph whose tensor powers are all copositive satisfies `Z.PosSemidef`, hence
   `lovaszTheta G ≤ t` (and `lovaszThetaC7 ≤ t` on `C₇`).
-/

namespace ShannonC7

open scoped BigOperators Kronecker

/-! ## 1. Copositivity and Universal `⊗`-Closed Collapse to `PSD` -/

/-- The `2 × 2` optimal Lovász-slack matrix `Z_{E_2} = 2 I_2 - J_2 = !![1, -1; -1, 1]`. -/
def Z_E2 : Fin 2 → Fin 2 → ℝ := !![(1 : ℝ), -1; -1, 1]

/-- A matrix `M : Matrix V V ℝ` is copositive if `xᵀ M x ≥ 0` for all `x ≥ 0`. -/
def IsCopositiveMatrix {V : Type*} [Fintype V] (M : Matrix V V ℝ) : Prop :=
  ∀ x : V → ℝ, (∀ i : V, 0 ≤ x i) → 0 ≤ star x ⬝ᵥ M.mulVec x

/-- Bilinear-form copositivity on `Fin n → Fin n → ℝ`. -/
def IsCopositiveFn {n : ℕ} (M : Fin n → Fin n → ℝ) : Prop :=
  ∀ x : Fin n → ℝ, (∀ i : Fin n, 0 ≤ x i) →
    0 ≤ ∑ i : Fin n, ∑ j : Fin n, x i * M i j * x j

/-- Symmetrization `(B + Bᵀ) / 2` of a bilinear form `B : Fin n → Fin n → ℝ`. -/
noncomputable def symmPart {n : ℕ} (B : Fin n → Fin n → ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun i j => (B i j + B j i) / 2

private lemma quadForm_eq_dotProduct {V : Type*} [Fintype V] (M : Matrix V V ℝ) (x : V → ℝ) :
    star x ⬝ᵥ M.mulVec x = ∑ i : V, ∑ j : V, x i * M i j * x j := by
  simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  ring

/-- **Main Theorem (Tensor-Closed Copositive Collapse to `PSD`):**
For any `n : ℕ` and any bilinear matrix `B : Fin n → Fin n → ℝ` (not assumed symmetric),
if `Z_E2 ⊗ B` is copositive on all entrywise nonnegative `w : Fin 2 → Fin n → ℝ`,
then `0 ≤ ∑ i, ∑ j, v i * B i j * v j` for all `v : Fin n → ℝ` AND `symmPart B` is
symmetric positive semidefinite. -/
theorem tensor_closed_copositive_collapse {n : ℕ} (B : Fin n → Fin n → ℝ)
    (hcop : ∀ w : Fin 2 → Fin n → ℝ, (∀ a : Fin 2, ∀ i : Fin n, 0 ≤ w a i) →
      0 ≤ ∑ a : Fin 2, ∑ b : Fin 2, ∑ i : Fin n, ∑ j : Fin n,
        w a i * (Z_E2 a b * B i j) * w b j) :
    (∀ v : Fin n → ℝ, 0 ≤ ∑ i : Fin n, ∑ j : Fin n, v i * B i j * v j) ∧
      (symmPart B).PosSemidef := by
  have hquad : ∀ v : Fin n → ℝ, 0 ≤ ∑ i : Fin n, ∑ j : Fin n, v i * B i j * v j := by
    intro v
    let x : Fin n → ℝ := fun i => max (v i) 0
    let y : Fin n → ℝ := fun i => max (-v i) 0
    let w : Fin 2 → Fin n → ℝ := fun a i => if a = 0 then x i else y i
    have hw_nn : ∀ a : Fin 2, ∀ i : Fin n, 0 ≤ w a i := by
      intro a i
      fin_cases a
      · exact le_max_right (v i) 0
      · exact le_max_right (-v i) 0
    have hxy_eq : ∀ i : Fin n, x i - y i = v i := by
      intro i
      by_cases hi : 0 ≤ v i
      · have hx : x i = v i := max_eq_left hi
        have hy : y i = 0 := max_eq_right (by linarith)
        rw [hx, hy, sub_zero]
      · have hx : x i = 0 := max_eq_right (le_of_not_ge hi)
        have hy : y i = -v i := max_eq_left (by linarith)
        rw [hx, hy, zero_sub, neg_neg]
    have hZ00 : Z_E2 0 0 = 1 := rfl
    have hZ01 : Z_E2 0 1 = -1 := rfl
    have hZ10 : Z_E2 1 0 = -1 := rfl
    have hZ11 : Z_E2 1 1 = 1 := rfl
    have h10 : (1 : Fin 2) ≠ 0 := by decide
    have hexpand :
        (∑ a : Fin 2, ∑ b : Fin 2, ∑ i : Fin n, ∑ j : Fin n,
          w a i * (Z_E2 a b * B i j) * w b j) =
          ∑ i : Fin n, ∑ j : Fin n, v i * B i j * v j := by
      simp_rw [Fin.sum_univ_two, hZ00, hZ01, hZ10, hZ11]
      simp only [w, ↓reduceIte, h10, one_mul, neg_one_mul]
      simp_rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [← hxy_eq i, ← hxy_eq j]
      ring
    rw [← hexpand]
    exact hcop w hw_nn
  refine ⟨hquad, ?_⟩
  apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
  · exact Matrix.isHermitian_iff_isSymm.mpr
      (Matrix.IsSymm.ext fun i j => by simp [symmPart, add_comm])
  · intro v
    rw [quadForm_eq_dotProduct]
    have hsplit :
        (∑ i : Fin n, ∑ j : Fin n, v i * (symmPart B) i j * v j) =
          ((∑ i : Fin n, ∑ j : Fin n, v i * B i j * v j) +
            (∑ i : Fin n, ∑ j : Fin n, v i * B j i * v j)) / 2 := by
      simp only [symmPart, Matrix.of_apply]
      rw [← Finset.sum_add_distrib, Finset.sum_div]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_add_distrib, Finset.sum_div]
      refine Finset.sum_congr rfl fun j _ => ?_
      ring
    have hswap :
        (∑ i : Fin n, ∑ j : Fin n, v i * B j i * v j) =
          ∑ i : Fin n, ∑ j : Fin n, v i * B i j * v j := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    rw [hsplit, hswap]
    have hv := hquad v
    linarith

/-- Matrix (`⊗ₖ`) formulation of `tensor_closed_copositive_collapse` over any finite type `V`:
if `(Matrix.of Z_E2 ⊗ₖ B)` is copositive and `B` is symmetric, then `B.PosSemidef`. -/
theorem tensor_closed_copositive_collapse_matrix {V : Type*} [Fintype V]
    (B : Matrix V V ℝ) (hB_symm : B.IsSymm)
    (hcop : IsCopositiveMatrix (Matrix.of Z_E2 ⊗ₖ B)) :
    B.PosSemidef := by
  apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (Matrix.isHermitian_iff_isSymm.mpr hB_symm)
  intro v
  let x : V → ℝ := fun i => max (v i) 0
  let y : V → ℝ := fun i => max (-v i) 0
  let w : Fin 2 × V → ℝ := fun p => if p.1 = 0 then x p.2 else y p.2
  have hw_nn : ∀ p : Fin 2 × V, 0 ≤ w p := by
    rintro ⟨a, i⟩
    fin_cases a
    · exact le_max_right (v i) 0
    · exact le_max_right (-v i) 0
  have hxy_eq : ∀ i : V, x i - y i = v i := by
    intro i
    by_cases hi : 0 ≤ v i
    · have hx : x i = v i := max_eq_left hi
      have hy : y i = 0 := max_eq_right (by linarith)
      rw [hx, hy, sub_zero]
    · have hx : x i = 0 := max_eq_right (le_of_not_ge hi)
      have hy : y i = -v i := max_eq_left (by linarith)
      rw [hx, hy, zero_sub, neg_neg]
  have hZ00 : Z_E2 0 0 = 1 := rfl
  have hZ01 : Z_E2 0 1 = -1 := rfl
  have hZ10 : Z_E2 1 0 = -1 := rfl
  have hZ11 : Z_E2 1 1 = 1 := rfl
  have hquad_w := hcop w hw_nn
  rw [quadForm_eq_dotProduct] at hquad_w
  rw [quadForm_eq_dotProduct]
  simp_rw [Fintype.sum_prod_type] at hquad_w
  have hswap :
      (∑ a : Fin 2, ∑ i : V, ∑ b : Fin 2, ∑ j : V,
        w (a, i) * (Matrix.of Z_E2 ⊗ₖ B) (a, i) (b, j) * w (b, j)) =
        ∑ i : V, ∑ j : V, v i * B i j * v j := by
    calc (∑ a : Fin 2, ∑ i : V, ∑ b : Fin 2, ∑ j : V,
            w (a, i) * (Matrix.of Z_E2 ⊗ₖ B) (a, i) (b, j) * w (b, j))
        = ∑ a : Fin 2, ∑ b : Fin 2, ∑ i : V, ∑ j : V,
            w (a, i) * (Z_E2 a b * B i j) * w (b, j) := by
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun i _ =>
              Finset.sum_congr rfl fun j _ => by simp
      _ = ∑ i : V, ∑ j : V, v i * B i j * v j := by
            have h10 : (1 : Fin 2) ≠ 0 := by decide
            simp_rw [Fin.sum_univ_two, hZ00, hZ01, hZ10, hZ11]
            simp only [w, ↓reduceIte, h10, one_mul, neg_one_mul]
            simp_rw [← Finset.sum_add_distrib]
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            rw [← hxy_eq i, ← hxy_eq j]
            ring
  rwa [hswap] at hquad_w

/-! ## 2. Exact `ϑ(C₇)` Primal-Dual Equality and Conic Family Collapse -/

private lemma sum_cos_six_pi_div_seven (i : Fin 7) :
    ∑ j : Fin 7, Real.cos (2 * (3 : ℝ) * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) = 0 := by
  let θ : ℝ := 2 * (3 : ℝ) * Real.pi * (i.val : ℝ) / 7
  let α : ℝ := 3 * Real.pi / 7
  let f : ℕ → ℝ := fun m => Real.sin (θ - (2 * (m : ℝ) - 1) * α)
  have hsin_pos : 0 < Real.sin α := by
    apply Real.sin_pos_of_pos_of_lt_pi
    · dsimp only [α]
      positivity
    · dsimp only [α]
      linarith [Real.pi_pos]
  have hterm : ∀ m : ℕ,
      2 * Real.sin α * Real.cos (θ - 2 * (m : ℝ) * α) = f m - f (m + 1) := by
    intro m
    rw [Real.two_mul_sin_mul_cos]
    have h1 : α + (θ - 2 * (m : ℝ) * α) = θ - (2 * (m : ℝ) - 1) * α := by ring
    have h2 : α - (θ - 2 * (m : ℝ) * α) = -(θ - (2 * ((m + 1 : ℕ) : ℝ) - 1) * α) := by
      push_cast
      ring
    rw [h1, h2, Real.sin_neg]
    dsimp only [f]
    ring
  have hmul :
      (2 * Real.sin α) *
        ∑ m ∈ Finset.range 7, Real.cos (θ - 2 * (m : ℝ) * α) = 0 := by
    rw [Finset.mul_sum]
    calc ∑ m ∈ Finset.range 7, 2 * Real.sin α * Real.cos (θ - 2 * (m : ℝ) * α)
        = ∑ m ∈ Finset.range 7, (f m - f (m + 1)) := Finset.sum_congr rfl fun m _ => hterm m
      _ = f 0 - f 7 := Finset.sum_range_sub' f 7
      _ = 0 := by
            have hf7 : f 7 = f 0 := by
              dsimp only [f]
              have harg :
                  θ - (2 * ((7 : ℕ) : ℝ) - 1) * α =
                    θ - (2 * ((0 : ℕ) : ℝ) - 1) * α + ((-3 : ℤ) : ℝ) * (2 * Real.pi) := by
                dsimp only [α]
                push_cast
                ring
              rw [harg, Real.sin_add_int_mul_two_pi]
            rw [hf7, sub_self]
  have hsum_range : ∑ m ∈ Finset.range 7, Real.cos (θ - 2 * (m : ℝ) * α) = 0 :=
    (mul_eq_zero.mp hmul).resolve_left (mul_ne_zero two_ne_zero hsin_pos.ne')
  have hsum_fin : ∑ j : Fin 7, Real.cos (θ - 2 * (j.val : ℝ) * α) = 0 := by
    rwa [← Fin.sum_univ_eq_sum_range (fun m => Real.cos (θ - 2 * (m : ℝ) * α)) 7] at hsum_range
  convert hsum_fin using 1
  refine Finset.sum_congr rfl fun j _ => ?_
  dsimp only [θ, α]
  ring_nf

/-- Primal-dual exactness for `C₇`: `lovaszTheta (SimpleGraph.cycleGraph 7) = lovaszThetaC7`. -/
theorem lovaszTheta_c7_eq : lovaszTheta (SimpleGraph.cycleGraph 7) = lovaszThetaC7 := by
  apply le_antisymm
  · have h := lovaszTheta_le_of_cert c7LovaszCert
    rwa [inv_inv] at h
  · let cert := oddCycleComplLovaszCert 3 (by norm_num)
    let c : ℝ := Real.cos (Real.pi / 7)
    have hc_pos : 0 < c := by
      dsimp only [c]
      apply Real.cos_pos_of_mem_Ioo
      constructor <;> linarith [Real.pi_pos]
    have h1c_pos : 0 < 1 + c := by linarith
    let X : Matrix (Fin 7) (Fin 7) ℝ := (7 : ℝ)⁻¹ • cert.W
    have hX_psd : X.PosSemidef := cert.W_psd.smul (by positivity)
    have hW_entry : ∀ i j : Fin 7,
        cert.W i j = (c + Real.cos (2 * (3 : ℝ) * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7)) /
          (1 + c) := by
      intro i j
      simp [cert, oddCycleComplLovaszCert, LovaszCert.withBeta, c]
    have hW_diag : ∀ i : Fin 7, cert.W i i = 1 := fun i => by
      rw [hW_entry i i, sub_self, mul_zero, zero_div, Real.cos_zero, add_comm, div_self h1c_pos.ne']
    have hX_tr : X.trace = 1 := by
      simp only [X, Matrix.trace_smul, smul_eq_mul]
      have hW_tr : cert.W.trace = 7 := by
        simp [Matrix.trace, hW_diag]
      rw [hW_tr]
      norm_num
    have hX_adj : ∀ i j : Fin 7, (SimpleGraph.cycleGraph 7).Adj i j → X i j = 0 := by
      intro i j hadj
      have hnot : ¬ (SimpleGraph.cycleGraph (2 * 3 + 1))ᶜ.Adj i j := by
        intro hcompl
        have hadj' : (SimpleGraph.cycleGraph (2 * 3 + 1)).Adj i j := by simpa using hadj
        exact hcompl.2 hadj'
      have h0 := cert.nonadj_zero i j hadj.ne hnot
      simp [X, h0]
    have hX_sum : ∑ i : Fin 7, ∑ j : Fin 7, X i j = lovaszThetaC7 := by
      have hrow : ∀ i : Fin 7, ∑ j : Fin 7, cert.W i j = lovaszThetaC7 := fun i => by
        calc ∑ j : Fin 7, cert.W i j
            = ∑ j : Fin 7, (c + Real.cos (2 * (3 : ℝ) * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7)) /
                (1 + c) := Finset.sum_congr rfl fun j _ => hW_entry i j
          _ = (∑ j : Fin 7, (c + Real.cos (2 * (3 : ℝ) * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7))) /
                (1 + c) := (Finset.sum_div _ _ _).symm
          _ = ((∑ _j : Fin 7, c) +
                ∑ j : Fin 7, Real.cos (2 * (3 : ℝ) * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7)) /
                (1 + c) := by rw [Finset.sum_add_distrib]
          _ = (7 * c + 0) / (1 + c) := by
                rw [sum_cos_six_pi_div_seven i, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
                  nsmul_eq_mul]
                norm_num
          _ = lovaszThetaC7 := by
                simp only [lovaszThetaC7, c, add_zero]
      calc ∑ i : Fin 7, ∑ j : Fin 7, X i j
          = ∑ i : Fin 7, (7 : ℝ)⁻¹ * ∑ j : Fin 7, cert.W i j := by
              refine Finset.sum_congr rfl fun i _ => ?_
              simp only [X, Matrix.smul_apply, smul_eq_mul, ← Finset.mul_sum]
        _ = ∑ _i : Fin 7, (7 : ℝ)⁻¹ * lovaszThetaC7 :=
              Finset.sum_congr rfl fun i _ => by rw [hrow i]
        _ = lovaszThetaC7 := by
              rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
              ring
    exact hX_sum ▸ le_lovaszTheta_of_primal X hX_psd hX_tr hX_adj

/-- Any symmetric PSD Lovász certificate `M - J_V ⪰ 0` (`M_ii ≤ t`, `M_uv = 0` on non-edges)
bounds `lovaszTheta G ≤ t`. -/
theorem lovaszTheta_le_of_psd_slack {V : Type*} [Fintype V] [Nonempty V]
    (G : SimpleGraph V) (M : Matrix V V ℝ) (t : ℝ)
    (hM_symm : M.IsSymm)
    (hM_diag : ∀ i : V, M i i ≤ t)
    (hM_nonadj : ∀ i j : V, i ≠ j → ¬ G.Adj i j → M i j = 0)
    (hM_psd : (M - Matrix.of (fun _ _ : V => (1 : ℝ))).PosSemidef) :
    lovaszTheta G ≤ t := by
  obtain ⟨v₀⟩ := ‹Nonempty V›
  have hdiag_nn : 0 ≤ (M - Matrix.of (fun _ _ : V => (1 : ℝ))) v₀ v₀ := hM_psd.diag_nonneg
  simp only [Matrix.sub_apply, Matrix.of_apply] at hdiag_nn
  have ht_pos : 0 < t := by linarith [hM_diag v₀]
  let cert : LovaszCert G t⁻¹ :=
    { W := t⁻¹ • M
      hβ := inv_pos.mpr ht_pos
      symm := Matrix.IsSymm.ext fun i j => by
        simp [Matrix.smul_apply, hM_symm.apply i j]
      diag_le_one := fun i => by
        simp only [Matrix.smul_apply, smul_eq_mul]
        rw [inv_mul_le_iff₀ ht_pos, mul_one]
        exact hM_diag i
      nonadj_zero := fun i j hij hnadj => by
        simp [Matrix.smul_apply, hM_nonadj i j hij hnadj]
      psd := by
        have hdecomp :
            t⁻¹ • M - t⁻¹ • Matrix.of (fun _ _ : V => (1 : ℝ)) =
              t⁻¹ • (M - Matrix.of (fun _ _ : V => (1 : ℝ))) := by
          ext i j
          simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
          ring
        rw [hdecomp]
        exact hM_psd.smul (inv_nonneg.mpr ht_pos.le) }
  have h := lovaszTheta_le_of_cert cert
  rwa [inv_inv] at h

/-- A sequence of symmetric copositive cones `{K_n}` containing `Z_{E_2}` and closed under
Kronecker products with `Z_{E_2}` (so `Z_{E_2} ⊗ B` remains copositive for every `B ∈ K_n`). -/
structure TensorClosedCopositiveFamily where
  mem : ∀ n : ℕ, Matrix (Fin n) (Fin n) ℝ → Prop
  symm : ∀ {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ}, mem n B → B.IsSymm
  copositive : ∀ {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ}, mem n B → IsCopositiveMatrix B
  ze2_mem : mem 2 (Matrix.of Z_E2)
  tensor_closed : ∀ {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ},
    mem n B → IsCopositiveMatrix (Matrix.of Z_E2 ⊗ₖ B)

/-- Every matrix in a `TensorClosedCopositiveFamily` is positive semidefinite (`K_n ⊆ PSD_n`). -/
theorem TensorClosedCopositiveFamily.subset_psd (F : TensorClosedCopositiveFamily)
    {n : ℕ} {B : Matrix (Fin n) (Fin n) ℝ} (hB : F.mem n B) :
    B.PosSemidef :=
  tensor_closed_copositive_collapse_matrix B (F.symm hB) (F.tensor_closed hB)

/-- **Conic Functional Collapse (`conic_family_collapse_ge_lovasz`):**
Any conic certificate `M - J_n ∈ F.mem n` on a graph `G` (`M_ii ≤ t`, `M_uv = 0` on non-edges)
collapses into `PSD_n`, forcing `lovaszTheta G ≤ t`; in particular, on `C₇`, `lovaszThetaC7 ≤ t`. -/
theorem conic_family_collapse_ge_lovasz (F : TensorClosedCopositiveFamily)
    {n : ℕ} (hn : 0 < n) (G : SimpleGraph (Fin n))
    (M : Matrix (Fin n) (Fin n) ℝ) (t : ℝ)
    (hM_diag : ∀ i : Fin n, M i i ≤ t)
    (hM_nonadj : ∀ i j : Fin n, i ≠ j → ¬ G.Adj i j → M i j = 0)
    (hM_mem : F.mem n (M - Matrix.of (fun _ _ : Fin n => (1 : ℝ)))) :
    (M - Matrix.of (fun _ _ : Fin n => (1 : ℝ))).PosSemidef ∧ lovaszTheta G ≤ t := by
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  have hpsd : (M - Matrix.of (fun _ _ : Fin n => (1 : ℝ))).PosSemidef :=
    F.subset_psd hM_mem
  have hsymm_slack : (M - Matrix.of (fun _ _ : Fin n => (1 : ℝ))).IsSymm := F.symm hM_mem
  have hM_symm : M.IsSymm := Matrix.IsSymm.ext fun i j => by
    have h := congrFun (congrFun hsymm_slack.eq i) j
    simp only [Matrix.transpose_apply, Matrix.sub_apply, Matrix.of_apply] at h
    linarith
  exact ⟨hpsd, lovaszTheta_le_of_psd_slack G M t hM_symm hM_diag hM_nonadj hpsd⟩

/-- Specialization of `conic_family_collapse_ge_lovasz` to `C₇`: any conic certificate
`M - J₇ ∈ F.mem 7` forces `lovaszThetaC7 ≤ t`. -/
theorem conic_family_collapse_c7_ge_lovasz (F : TensorClosedCopositiveFamily)
    (M : Matrix (Fin 7) (Fin 7) ℝ) (t : ℝ)
    (hM_diag : ∀ i : Fin 7, M i i ≤ t)
    (hM_nonadj : ∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0)
    (hM_mem : F.mem 7 (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ)))) :
    lovaszThetaC7 ≤ t := by
  have h := (conic_family_collapse_ge_lovasz F (by decide) (SimpleGraph.cycleGraph 7)
    M t hM_diag hM_nonadj hM_mem).2
  rwa [lovaszTheta_c7_eq] at h

/-! ## 3. Explicit Exact Counterexample: `A₃ ∈ PSD₃ + NN₃` with `A₃ ⊗ A₃ ∉ COP₉` -/

/-- The `3 × 3` matrix `A₃ = !![1, -1, 1; -1, 1, 1; 1, 1, 1] ∈ PSD₃ + NN₃`. -/
def A3 : Fin 3 → Fin 3 → ℝ := !![(1 : ℝ), -1, 1; -1, 1, 1; 1, 1, 1]

/-- `A₃` is copositive on `ℝ³_{\ge 0}` via its explicit `PSD₃ + NN₃` decomposition
`xᵀ A₃ x = (x₀ - x₁)² + 2(x₀ x₂ + x₁ x₂) + x₂² ≥ 0`. -/
theorem a3_psd_plus_nn_copositive : IsCopositiveFn A3 := by
  intro x hx
  have hsum :
      (∑ i : Fin 3, ∑ j : Fin 3, x i * A3 i j * x j) =
        (x 0 - x 1) ^ 2 + 2 * (x 0 * x 2 + x 1 * x 2) + x 2 ^ 2 := by
    simp [Fin.sum_univ_three, A3]
    ring
  rw [hsum]
  have h02 : 0 ≤ x 0 * x 2 := mul_nonneg (hx 0) (hx 2)
  have h12 : 0 ≤ x 1 * x 2 := mul_nonneg (hx 1) (hx 2)
  positivity

/-- The Kronecker product `A₃ ⊗ A₃` is NOT copositive: the explicit nonnegative vector
`w = (1, 1, 0, 0, 0, 1, 0, 0, 0)` gives quadratic form `-3 < 0` (and `w / 3` gives `-1/3 < 0`). -/
theorem a3_kronecker_not_copositive :
    ¬ IsCopositiveMatrix (Matrix.of A3 ⊗ₖ Matrix.of A3) := by
  intro hcop
  let w : Fin 3 × Fin 3 → ℝ := fun p =>
    if p = (0, 0) ∨ p = (0, 1) ∨ p = (1, 2) then 1 else 0
  have hw_nn : ∀ p : Fin 3 × Fin 3, 0 ≤ w p := fun p => by
    dsimp only [w]
    split_ifs <;> norm_num
  have hquad := hcop w hw_nn
  rw [quadForm_eq_dotProduct] at hquad
  simp_rw [Fintype.sum_prod_type] at hquad
  have hval :
      (∑ i₁ : Fin 3, ∑ i₂ : Fin 3, ∑ j₁ : Fin 3, ∑ j₂ : Fin 3,
        w (i₁, i₂) * (Matrix.of A3 ⊗ₖ Matrix.of A3) (i₁, i₂) (j₁, j₂) * w (j₁, j₂)) = -3 := by
    simp [Fin.sum_univ_three, A3, w]
    norm_num
  linarith

/-- Simplex-normalized witness for `A₃ ⊗ A₃ ∉ COP₉`: `w / 3` has `∑ p, w p = 1` and
quadratic form `-1/3 < 0`. -/
theorem a3_kronecker_simplex_witness :
    ∃ w : Fin 3 × Fin 3 → ℝ,
      (∀ p, 0 ≤ w p) ∧ (∑ p, w p = 1) ∧
        star w ⬝ᵥ (Matrix.of A3 ⊗ₖ Matrix.of A3).mulVec w = -1 / 3 := by
  let w : Fin 3 × Fin 3 → ℝ := fun p =>
    if p = (0, 0) ∨ p = (0, 1) ∨ p = (1, 2) then 1 / 3 else 0
  refine ⟨w, ?_, ?_, ?_⟩
  · intro p
    dsimp only [w]
    split_ifs <;> norm_num
  · rw [Fintype.sum_prod_type]
    simp [Fin.sum_univ_three, w]
    norm_num
  · rw [quadForm_eq_dotProduct]
    simp_rw [Fintype.sum_prod_type]
    simp [Fin.sum_univ_three, A3, w]
    norm_num

/-! ## 4. Universal Tensor-Power Copositive Dichotomy (`M^{⊗ k} ∈ COP ⇔ PSD ∨ NN`) -/

/-- Copositivity of the `k`-th Kronecker tensor power `M^{⊗ k}` on `(Fin k → V) → ℝ`. -/
def IsCopositivePower {V : Type*} [Fintype V] (M : Matrix V V ℝ) (k : ℕ) : Prop :=
  ∀ w : (Fin k → V) → ℝ, (∀ s : Fin k → V, 0 ≤ w s) →
    0 ≤ ∑ s : Fin k → V, ∑ t : Fin k → V, w s * (∏ p : Fin k, M (s p) (t p)) * w t

private lemma kroneckerPow_posSemidef {V : Type*} [Fintype V] {M : Matrix V V ℝ}
    (hM : M.PosSemidef) : ∀ k : ℕ, (kroneckerPow M k).PosSemidef
  | 0 => posSemidef_allOnes PUnit
  | k + 1 => hM.kronecker (kroneckerPow_posSemidef hM k)

private lemma kroneckerPow_entry_eq_prod {V : Type*} (M : Matrix V V ℝ) :
    ∀ (k : ℕ) (x y : StrongPowV V k),
      kroneckerPow M k x y =
        ∏ p : Fin k, M ((strongPowEquivPi (⊥ : SimpleGraph V) k) x p)
          ((strongPowEquivPi (⊥ : SimpleGraph V) k) y p)
  | 0, PUnit.unit, PUnit.unit => by
      simp [kroneckerPow]
  | k + 1, (a, u), (b, v) => by
      change M a b * kroneckerPow M k u v = _
      rw [kroneckerPow_entry_eq_prod M k u v, Fin.prod_univ_succ]
      rfl

private lemma isCopositivePower_of_posSemidef {V : Type*} [Fintype V]
    {M : Matrix V V ℝ} (hM : M.PosSemidef) (k : ℕ) :
    IsCopositivePower M k := by
  intro w _
  let e : StrongPowV V k ≃ (Fin k → V) := (strongPowEquivPi (⊥ : SimpleGraph V) k).toEquiv
  let w' : StrongPowV V k → ℝ := fun x => w (e x)
  have hpsd := (kroneckerPow_posSemidef hM k).dotProduct_mulVec_nonneg w'
  have hquad :
      star w' ⬝ᵥ (kroneckerPow M k).mulVec w' =
        ∑ s : Fin k → V, ∑ t : Fin k → V, w s * (∏ p : Fin k, M (s p) (t p)) * w t := by
    rw [quadForm_eq_dotProduct]
    have h1 :
        ∑ x : StrongPowV V k, ∑ y : StrongPowV V k,
            w' x * kroneckerPow M k x y * w' y =
          ∑ x : StrongPowV V k, ∑ y : StrongPowV V k,
            w (e x) * (∏ p : Fin k, M (e x p) (e y p)) * w (e y) := by
      refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
      rw [kroneckerPow_entry_eq_prod]
      rfl
    rw [h1]
    have h2 :
        ∑ x : StrongPowV V k, ∑ y : StrongPowV V k,
            w (e x) * (∏ p : Fin k, M (e x p) (e y p)) * w (e y) =
          ∑ x : StrongPowV V k, ∑ t : Fin k → V,
            w (e x) * (∏ p : Fin k, M (e x p) (t p)) * w t :=
      Finset.sum_congr rfl fun x _ =>
        Equiv.sum_comp e (fun t => w (e x) * (∏ p : Fin k, M (e x p) (t p)) * w t)
    rw [h2]
    exact Equiv.sum_comp e (fun s => ∑ t : Fin k → V, w s * (∏ p : Fin k, M (s p) (t p)) * w t)
  rwa [hquad] at hpsd

private lemma sum_rank1_prod_quad {V : Type*} [Fintype V] {k : ℕ}
    (M : Matrix V V ℝ) (α β : Fin k → V → ℝ) :
    (∑ s : Fin k → V, ∑ t : Fin k → V,
        (∏ p : Fin k, α p (s p)) * (∏ p : Fin k, M (s p) (t p)) * (∏ p : Fin k, β p (t p))) =
      ∏ p : Fin k, ∑ x : V, ∑ y : V, α p x * M x y * β p y := by
  have hL :
      (∑ s : Fin k → V, ∑ t : Fin k → V,
          (∏ p : Fin k, α p (s p)) * (∏ p : Fin k, M (s p) (t p)) * (∏ p : Fin k, β p (t p))) =
        ∑ st : Fin k → V × V, ∏ p : Fin k, (α p (st p).1 * M (st p).1 (st p).2 * β p (st p).2) := by
    let e : (Fin k → V) × (Fin k → V) ≃ (Fin k → V × V) :=
      { toFun := fun p idx => (p.1 idx, p.2 idx)
        invFun := fun f => (fun idx => (f idx).1, fun idx => (f idx).2)
        left_inv := fun ⟨_, _⟩ => rfl
        right_inv := fun _ => rfl }
    rw [← Fintype.sum_prod_type']
    rw [← Equiv.sum_comp e (fun st => ∏ p : Fin k, (α p (st p).1 * M (st p).1 (st p).2 * β p (st p).2))]
    refine Finset.sum_congr rfl fun ⟨s, t⟩ _ => ?_
    simp only [e, Equiv.coe_fn_mk, ← Finset.prod_mul_distrib]
  have hR :
      (∏ p : Fin k, ∑ x : V, ∑ y : V, α p x * M x y * β p y) =
        ∑ st : Fin k → V × V, ∏ p : Fin k, (α p (st p).1 * M (st p).1 (st p).2 * β p (st p).2) := by
    have hprod_sum := Fintype.prod_sum (fun (p : Fin k) (xy : V × V) =>
      α p xy.1 * M xy.1 xy.2 * β p xy.2)
    calc (∏ p : Fin k, ∑ x : V, ∑ y : V, α p x * M x y * β p y)
        = ∏ p : Fin k, ∑ xy : V × V, α p xy.1 * M xy.1 xy.2 * β p xy.2 := by
            refine Finset.prod_congr rfl fun p _ =>
              (Fintype.sum_prod_type (fun xy : V × V => α p xy.1 * M xy.1 xy.2 * β p xy.2)).symm
      _ = ∑ st : Fin k → V × V, ∏ p : Fin k, (α p (st p).1 * M (st p).1 (st p).2 * β p (st p).2) :=
            hprod_sum
  exact hL.trans hR.symm

private lemma prod_two_mul_split (m : ℕ) (X Y : ℝ) :
    (∏ r : Fin (2 * m), if r.val < m then X else Y) = X ^ m * Y ^ m := by
  have h2m : 2 * m = m + m := two_mul m
  rw [← Fin.prod_congr' (fun r : Fin (2 * m) => if r.val < m then X else Y) h2m.symm]
  rw [Fin.prod_univ_add]
  have hleft :
      (∏ r : Fin m, if ((Fin.castAdd m r).cast h2m.symm).val < m then X else Y) = X ^ m := by
    have hconst : ∀ r : Fin m,
        (if ((Fin.castAdd m r).cast h2m.symm).val < m then X else Y) = X := fun r => by
      simp [r.isLt]
    rw [Finset.prod_congr rfl fun r _ => hconst r, Finset.prod_const, Finset.card_univ,
      Fintype.card_fin]
  have hright :
      (∏ r : Fin m, if ((Fin.natAdd m r).cast h2m.symm).val < m then X else Y) = Y ^ m := by
    have hconst : ∀ r : Fin m,
        (if ((Fin.natAdd m r).cast h2m.symm).val < m then X else Y) = Y := fun r => by
      have hnot : ¬ (m + r.val < m) := by omega
      simp
    rw [Finset.prod_congr rfl fun r _ => hconst r, Finset.prod_const, Finset.card_univ,
      Fintype.card_fin]
  rw [hleft, hright]

private lemma sum_indicator_entry {V : Type*} [Fintype V] [DecidableEq V]
    (M : Matrix V V ℝ) (i₀ j₀ : V) :
    (∑ x : V, ∑ y : V, (if x = i₀ then (1 : ℝ) else 0) * M x y * (if y = j₀ then 1 else 0)) =
      M i₀ j₀ := by
  rw [Finset.sum_eq_single i₀]
  · rw [Finset.sum_eq_single j₀]
    · simp
    · intro y _ hy
      simp [hy]
    · intro hj
      exact absurd (Finset.mem_univ j₀) hj
  · intro x _ hx
    simp [hx]
  · intro hi
    exact absurd (Finset.mem_univ i₀) hi

/-- **Universal Tensor-Power Copositive Dichotomy (`tensor_power_copositive_iff`):**
For every finite index type `V` and every symmetric real matrix `M : Matrix V V ℝ`,
all Kronecker tensor powers `M^{⊗ k}` (`k ≥ 1`) are copositive if and only if
`M` is positive semidefinite or entrywise nonnegative (`M ∈ PSD ∨ M ∈ NN`). -/
theorem tensor_power_copositive_iff {V : Type*} [Fintype V]
    (M : Matrix V V ℝ) (hM_symm : M.IsSymm) :
    (∀ k : ℕ, 1 ≤ k → IsCopositivePower M k) ↔ (M.PosSemidef ∨ ∀ i j : V, 0 ≤ M i j) := by
  classical
  constructor
  · intro hpow
    by_contra hneither
    push Not at hneither
    rcases hneither with ⟨hnot_psd, ⟨i₀, j₀, hMneg⟩⟩
    let δ : ℝ := -M i₀ j₀
    have hδ_pos : 0 < δ := by dsimp only [δ]; linarith
    have hnot_quad : ¬ (∀ v : V → ℝ, 0 ≤ star v ⬝ᵥ M.mulVec v) := by
      intro hall
      exact hnot_psd (Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
        (Matrix.isHermitian_iff_isSymm.mpr hM_symm) hall)
    push Not at hnot_quad
    obtain ⟨v, hv_neg⟩ := hnot_quad
    rw [quadForm_eq_dotProduct] at hv_neg
    let vp : V → ℝ := fun p => max (v p) 0
    let vm : V → ℝ := fun p => max (-v p) 0
    have hvp_nn : ∀ p, 0 ≤ vp p := fun p => le_max_right (v p) 0
    have hvm_nn : ∀ p, 0 ≤ vm p := fun p => le_max_right (-v p) 0
    have hv_eq : ∀ p, vp p - vm p = v p := fun p => by
      by_cases hp : 0 ≤ v p
      · simp [vp, vm, max_eq_left hp, max_eq_right (by linarith : -v p ≤ 0)]
      · simp [vp, vm, max_eq_right (le_of_not_ge hp), max_eq_left (by linarith : 0 ≤ -v p)]
    let a : ℝ := ∑ p : V, ∑ q : V, vp p * M p q * vp q
    let b : ℝ := ∑ p : V, ∑ q : V, vm p * M p q * vm q
    let c : ℝ := ∑ p : V, ∑ q : V, vp p * M p q * vm q
    have ha_nn : 0 ≤ a := by
      have h1 := hpow 1 (le_refl 1) (fun s => vp (s 0)) (fun s => hvp_nn (s 0))
      let e1 : V ≃ (Fin 1 → V) :=
        { toFun := fun x _ => x
          invFun := fun s => s 0
          left_inv := fun _ => rfl
          right_inv := fun s => funext fun i => by rw [Subsingleton.elim i 0] }
      have heq :
          (∑ s : Fin 1 → V, ∑ t : Fin 1 → V,
            vp (s 0) * (∏ p : Fin 1, M (s p) (t p)) * vp (t 0)) = a := by
        rw [← Equiv.sum_comp e1 (fun s => ∑ t : Fin 1 → V, vp (s 0) * (∏ p : Fin 1, M (s p) (t p)) * vp (t 0))]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [← Equiv.sum_comp e1 (fun t => vp (e1 p 0) * (∏ idx : Fin 1, M (e1 p idx) (t idx)) * vp (t 0))]
        simp [e1]
      rwa [heq] at h1
    have hb_nn : 0 ≤ b := by
      have h1 := hpow 1 (le_refl 1) (fun s => vm (s 0)) (fun s => hvm_nn (s 0))
      let e1 : V ≃ (Fin 1 → V) :=
        { toFun := fun x _ => x
          invFun := fun s => s 0
          left_inv := fun _ => rfl
          right_inv := fun s => funext fun i => by rw [Subsingleton.elim i 0] }
      have heq :
          (∑ s : Fin 1 → V, ∑ t : Fin 1 → V,
            vm (s 0) * (∏ p : Fin 1, M (s p) (t p)) * vm (t 0)) = b := by
        rw [← Equiv.sum_comp e1 (fun s => ∑ t : Fin 1 → V, vm (s 0) * (∏ p : Fin 1, M (s p) (t p)) * vm (t 0))]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [← Equiv.sum_comp e1 (fun t => vm (e1 p 0) * (∏ idx : Fin 1, M (e1 p idx) (t idx)) * vm (t 0))]
        simp [e1]
      rwa [heq] at h1
    have hc_symm : (∑ p : V, ∑ q : V, vm p * M p q * vp q) = c := by
      dsimp only [c]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
      rw [hM_symm.apply q p]
      ring
    have hv_expand : (∑ p : V, ∑ q : V, v p * M p q * v q) = a + b - 2 * c := by
      have hsub :
          (∑ p : V, ∑ q : V, v p * M p q * v q) =
            ∑ p : V, ∑ q : V, (vp p * M p q * vp q + vm p * M p q * vm q -
              vp p * M p q * vm q - vm p * M p q * vp q) := by
        refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
        rw [← hv_eq p, ← hv_eq q]
        ring
      rw [hsub]
      simp_rw [Finset.sum_sub_distrib, Finset.sum_add_distrib]
      dsimp only [a, b]
      rw [hc_symm]
      ring
    have hc_pos : 0 < c := by linarith
    have hab_lt_c2 : a * b < c ^ 2 := by
      have hsq : 4 * a * b ≤ (a + b) ^ 2 := by nlinarith [sq_nonneg (a - b)]
      have hsum_lt : a + b < 2 * c := by linarith
      have hsum_sq : (a + b) ^ 2 < (2 * c) ^ 2 := by nlinarith
      nlinarith
    obtain ⟨m, hm_ge, hm_ineq⟩ : ∃ m : ℕ, 1 ≤ m ∧
        (M i₀ i₀ + M j₀ j₀) * (a * b) ^ m - 2 * δ * c ^ (2 * m) < 0 := by
      by_cases hle0 : M i₀ i₀ + M j₀ j₀ ≤ 0 ∨ a * b = 0
      · refine ⟨1, le_refl 1, ?_⟩
        rcases hle0 with hMsum | hab0
        · have hterm : (M i₀ i₀ + M j₀ j₀) * (a * b) ^ 1 ≤ 0 :=
            mul_nonpos_of_nonpos_of_nonneg hMsum (pow_nonneg (mul_nonneg ha_nn hb_nn) 1)
          have hc2 : 0 < 2 * δ * c ^ (2 * 1) := by positivity
          linarith
        · rw [hab0, pow_one, mul_zero, zero_sub]
          have hc2 : 0 < 2 * δ * c ^ (2 * 1) := by positivity
          linarith
      · push Not at hle0
        rcases hle0 with ⟨hMsum_pos, hab_ne⟩
        have hab_pos : 0 < a * b := lt_of_le_of_ne (mul_nonneg ha_nn hb_nn) hab_ne.symm
        have hc2_pos : 0 < c ^ 2 := sq_pos_of_pos hc_pos
        let r : ℝ := (a * b) / c ^ 2
        have hr_pos : 0 < r := div_pos hab_pos hc2_pos
        have hr_lt : r < 1 := (div_lt_one hc2_pos).mpr hab_lt_c2
        let ε : ℝ := (2 * δ) / (M i₀ i₀ + M j₀ j₀)
        have hε_pos : 0 < ε := div_pos (by linarith) hMsum_pos
        obtain ⟨m₀, hm₀⟩ := exists_pow_lt_of_lt_one hε_pos hr_lt
        refine ⟨m₀ + 1, by omega, ?_⟩
        have hm1_lt : r ^ (m₀ + 1) < ε := by
          have hle : r ^ (m₀ + 1) ≤ r ^ m₀ := by
            rw [pow_succ]
            exact mul_le_of_le_one_right (pow_nonneg hr_pos.le m₀) hr_lt.le
          exact hle.trans_lt hm₀
        have hrpow : r ^ (m₀ + 1) = (a * b) ^ (m₀ + 1) / c ^ (2 * (m₀ + 1)) := by
          dsimp only [r]
          rw [div_pow, ← pow_mul]
        rw [hrpow] at hm1_lt
        have hc2m_pos : 0 < c ^ (2 * (m₀ + 1)) := pow_pos hc_pos _
        have hmul1 : (a * b) ^ (m₀ + 1) < ε * c ^ (2 * (m₀ + 1)) :=
          (div_lt_iff₀ hc2m_pos).mp hm1_lt
        have hmul2 : (M i₀ i₀ + M j₀ j₀) * (a * b) ^ (m₀ + 1) <
            (M i₀ i₀ + M j₀ j₀) * (ε * c ^ (2 * (m₀ + 1))) :=
          mul_lt_mul_of_pos_left hmul1 hMsum_pos
        have hε_eq : (M i₀ i₀ + M j₀ j₀) * (ε * c ^ (2 * (m₀ + 1))) = 2 * δ * c ^ (2 * (m₀ + 1)) := by
          dsimp only [ε]
          field_simp [hMsum_pos.ne']
        linarith
    let k : ℕ := 2 * m + 1
    have hk_ge : 1 ≤ k := by omega
    let u₀ : Fin (2 * m + 1) → V → ℝ := fun p x =>
      Fin.cases (motive := fun _ => ℝ) (if x = i₀ then 1 else 0)
        (fun r => if r.val < m then vp x else vm x) p
    let u₁ : Fin (2 * m + 1) → V → ℝ := fun p x =>
      Fin.cases (motive := fun _ => ℝ) (if x = j₀ then 1 else 0)
        (fun r => if r.val < m then vm x else vp x) p
    let f₀ : (Fin k → V) → ℝ := fun s => ∏ p : Fin k, u₀ p (s p)
    let f₁ : (Fin k → V) → ℝ := fun s => ∏ p : Fin k, u₁ p (s p)
    let w : (Fin k → V) → ℝ := fun s => f₀ s + f₁ s
    have hu₀_nn : ∀ p x, 0 ≤ u₀ p x := fun p x => by
      dsimp only [u₀]
      refine Fin.cases ?_ (fun r => ?_) p
      · simp only [Fin.cases_zero]
        split_ifs <;> norm_num
      · simp only [Fin.cases_succ]
        split_ifs
        · exact hvp_nn x
        · exact hvm_nn x
    have hu₁_nn : ∀ p x, 0 ≤ u₁ p x := fun p x => by
      dsimp only [u₁]
      refine Fin.cases ?_ (fun r => ?_) p
      · simp only [Fin.cases_zero]
        split_ifs <;> norm_num
      · simp only [Fin.cases_succ]
        split_ifs
        · exact hvm_nn x
        · exact hvp_nn x
    have hw_nn : ∀ s : Fin k → V, 0 ≤ w s := fun s =>
      add_nonneg (Finset.prod_nonneg fun p _ => hu₀_nn p (s p))
        (Finset.prod_nonneg fun p _ => hu₁_nn p (s p))
    have hcop_k := hpow k hk_ge w hw_nn
    have h_f₀₀ :
        (∑ s : Fin k → V, ∑ t : Fin k → V, f₀ s * (∏ p : Fin k, M (s p) (t p)) * f₀ t) =
          M i₀ i₀ * (a * b) ^ m := by
      dsimp only [f₀]
      rw [sum_rank1_prod_quad M u₀ u₀, Fin.prod_univ_succ]
      have h0 : (∑ x : V, ∑ y : V, u₀ 0 x * M x y * u₀ 0 y) = M i₀ i₀ := by
        simp [u₀]
      have htail :
          (∏ r : Fin (2 * m), ∑ x : V, ∑ y : V, u₀ r.succ x * M x y * u₀ r.succ y) =
            (a * b) ^ m := by
        have hterm : ∀ r : Fin (2 * m),
            (∑ x : V, ∑ y : V, u₀ r.succ x * M x y * u₀ r.succ y) =
              if r.val < m then a else b := fun r => by
          simp only [u₀, Fin.cases_succ]
          split_ifs <;> rfl
        rw [Finset.prod_congr rfl fun r _ => hterm r, prod_two_mul_split m a b, mul_pow]
      rw [h0, htail]
    have h_f₁₁ :
        (∑ s : Fin k → V, ∑ t : Fin k → V, f₁ s * (∏ p : Fin k, M (s p) (t p)) * f₁ t) =
          M j₀ j₀ * (a * b) ^ m := by
      dsimp only [f₁]
      rw [sum_rank1_prod_quad M u₁ u₁, Fin.prod_univ_succ]
      have h0 : (∑ x : V, ∑ y : V, u₁ 0 x * M x y * u₁ 0 y) = M j₀ j₀ := by
        simp [u₁]
      have htail :
          (∏ r : Fin (2 * m), ∑ x : V, ∑ y : V, u₁ r.succ x * M x y * u₁ r.succ y) =
            (a * b) ^ m := by
        have hterm : ∀ r : Fin (2 * m),
            (∑ x : V, ∑ y : V, u₁ r.succ x * M x y * u₁ r.succ y) =
              if r.val < m then b else a := fun r => by
          simp only [u₁, Fin.cases_succ]
          split_ifs <;> rfl
        rw [Finset.prod_congr rfl fun r _ => hterm r, prod_two_mul_split m b a,
          mul_comm (b ^ m) (a ^ m), ← mul_pow]
      rw [h0, htail]
    have h_f₀₁ :
        (∑ s : Fin k → V, ∑ t : Fin k → V, f₀ s * (∏ p : Fin k, M (s p) (t p)) * f₁ t) =
          -δ * c ^ (2 * m) := by
      dsimp only [f₀, f₁]
      rw [sum_rank1_prod_quad M u₀ u₁, Fin.prod_univ_succ]
      have h0 : (∑ x : V, ∑ y : V, u₀ 0 x * M x y * u₁ 0 y) = -δ := by
        simp [u₀, u₁, δ]
      have htail :
          (∏ r : Fin (2 * m), ∑ x : V, ∑ y : V, u₀ r.succ x * M x y * u₁ r.succ y) =
            c ^ (2 * m) := by
        have hterm : ∀ r : Fin (2 * m),
            (∑ x : V, ∑ y : V, u₀ r.succ x * M x y * u₁ r.succ y) = c := fun r => by
          simp only [u₀, u₁, Fin.cases_succ]
          split_ifs
          · rfl
          · exact hc_symm
        rw [Finset.prod_congr rfl fun r _ => hterm r, Finset.prod_const, Finset.card_univ,
          Fintype.card_fin]
      rw [h0, htail]
    have h_f₁₀ :
        (∑ s : Fin k → V, ∑ t : Fin k → V, f₁ s * (∏ p : Fin k, M (s p) (t p)) * f₀ t) =
          -δ * c ^ (2 * m) := by
      dsimp only [f₁, f₀]
      rw [sum_rank1_prod_quad M u₁ u₀, Fin.prod_univ_succ]
      have h0 : (∑ x : V, ∑ y : V, u₁ 0 x * M x y * u₀ 0 y) = -δ := by
        simp [u₀, u₁, δ, hM_symm.apply i₀ j₀]
      have htail :
          (∏ r : Fin (2 * m), ∑ x : V, ∑ y : V, u₁ r.succ x * M x y * u₀ r.succ y) =
            c ^ (2 * m) := by
        have hterm : ∀ r : Fin (2 * m),
            (∑ x : V, ∑ y : V, u₁ r.succ x * M x y * u₀ r.succ y) = c := fun r => by
          simp only [u₀, u₁, Fin.cases_succ]
          split_ifs
          · exact hc_symm
          · rfl
        rw [Finset.prod_congr rfl fun r _ => hterm r, Finset.prod_const, Finset.card_univ,
          Fintype.card_fin]
      rw [h0, htail]
    have hw_expand :
        (∑ s : Fin k → V, ∑ t : Fin k → V, w s * (∏ p : Fin k, M (s p) (t p)) * w t) =
          (M i₀ i₀ + M j₀ j₀) * (a * b) ^ m - 2 * δ * c ^ (2 * m) := by
      have hsplit :
          (∑ s : Fin k → V, ∑ t : Fin k → V, w s * (∏ p : Fin k, M (s p) (t p)) * w t) =
            (∑ s : Fin k → V, ∑ t : Fin k → V, f₀ s * (∏ p : Fin k, M (s p) (t p)) * f₀ t) +
            (∑ s : Fin k → V, ∑ t : Fin k → V, f₀ s * (∏ p : Fin k, M (s p) (t p)) * f₁ t) +
            (∑ s : Fin k → V, ∑ t : Fin k → V, f₁ s * (∏ p : Fin k, M (s p) (t p)) * f₀ t) +
            (∑ s : Fin k → V, ∑ t : Fin k → V, f₁ s * (∏ p : Fin k, M (s p) (t p)) * f₁ t) := by
        simp_rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun s _ => Finset.sum_congr rfl fun t _ => ?_
        dsimp only [w]
        ring
      rw [hsplit, h_f₀₀, h_f₀₁, h_f₁₀, h_f₁₁]
      ring
    linarith
  · rintro (hpsd | hnn) k _
    · exact isCopositivePower_of_posSemidef hpsd k
    · intro w hw_nn
      refine Finset.sum_nonneg fun s _ => Finset.sum_nonneg fun t _ => ?_
      exact mul_nonneg
        (mul_nonneg (hw_nn s) (Finset.prod_nonneg fun p _ => hnn (s p) (t p)))
        (hw_nn t)

/-- Any symmetric fitting slack `Z = M - J` of a non-complete graph `G` (containing at least
one non-edge `u₀ ≠ v₀, ¬ G.Adj u₀ v₀`) whose Kronecker tensor powers `Z^{⊗ k}` (`k ≥ 1`) are
all copositive must satisfy `Z.PosSemidef` (since `Z u₀ v₀ = -1 < 0` rules out `Z ∈ NN`),
hence `lovaszTheta G ≤ t`. -/
theorem fitting_all_tensor_powers_copositive_ge_lovasz {V : Type*} [Fintype V] [Nonempty V]
    (G : SimpleGraph V) {u₀ v₀ : V} (hne : u₀ ≠ v₀) (hnadj : ¬ G.Adj u₀ v₀)
    (M : Matrix V V ℝ) (t : ℝ)
    (hM_symm : M.IsSymm)
    (hM_diag : ∀ i : V, M i i ≤ t)
    (hM_nonadj : ∀ i j : V, i ≠ j → ¬ G.Adj i j → M i j = 0)
    (hpow : ∀ k : ℕ, 1 ≤ k →
      IsCopositivePower (M - Matrix.of (fun _ _ : V => (1 : ℝ))) k) :
    (M - Matrix.of (fun _ _ : V => (1 : ℝ))).PosSemidef ∧ lovaszTheta G ≤ t := by
  let Z : Matrix V V ℝ := M - Matrix.of (fun _ _ : V => (1 : ℝ))
  have hZ_symm : Z.IsSymm := Matrix.IsSymm.ext fun i j => by
    simp [Z, hM_symm.apply i j]
  have hnot_nn : ¬ (∀ i j : V, 0 ≤ Z i j) := by
    intro hnn
    have h0 := hnn u₀ v₀
    simp only [Z, Matrix.sub_apply, Matrix.of_apply, hM_nonadj u₀ v₀ hne hnadj] at h0
    linarith
  have hZ_psd : Z.PosSemidef :=
    ((tensor_power_copositive_iff Z hZ_symm).mp hpow).resolve_right hnot_nn
  exact ⟨hZ_psd, lovaszTheta_le_of_psd_slack G M t hM_symm hM_diag hM_nonadj hZ_psd⟩

/-- Specialization to `C₇`: any symmetric fitting matrix `M` of `C₇` whose slack `M - J₇`
has all tensor powers copositive satisfies `lovaszThetaC7 ≤ t`. -/
theorem c7_fitting_all_tensor_powers_copositive_ge_lovasz
    (M : Matrix (Fin 7) (Fin 7) ℝ) (t : ℝ)
    (hM_symm : M.IsSymm)
    (hM_diag : ∀ i : Fin 7, M i i ≤ t)
    (hM_nonadj : ∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0)
    (hpow : ∀ k : ℕ, 1 ≤ k →
      IsCopositivePower (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) k) :
    lovaszThetaC7 ≤ t := by
  have hne : (0 : Fin 7) ≠ 2 := by decide
  have hnadj : ¬ (SimpleGraph.cycleGraph 7).Adj 0 2 := by decide
  have h := (fitting_all_tensor_powers_copositive_ge_lovasz (SimpleGraph.cycleGraph 7)
    hne hnadj M t hM_symm hM_diag hM_nonadj hpow).2
  rwa [lovaszTheta_c7_eq] at h

end ShannonC7
