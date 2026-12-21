import ShannonC7.CubicBounds
import Mathlib.Algebra.Polynomial.SpecificDegree
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
import Mathlib.Tactic.ComputeDegree
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Topology.Order.IntermediateValue

/-!
# Non-Perron Barrier for `ϑ(C₇)` and Its Positive Integer Powers

This module proves that neither `lovaszThetaC7` nor any positive integer power
`lovaszThetaC7 ^ d` (`d > 0`) is a Perron number (an algebraic integer strictly
dominating all its other real conjugates). Consequently, no integer matrix
`M : Matrix (Fin n) (Fin n) ℤ` can have `lovaszThetaC7 ^ d` as its dominant real
eigenvalue.

## Main Results
- `lovaszCubicPoly_irreducible`: `X ^ 3 + 7 X ^ 2 - 49 X + 49` is irreducible in `ℚ[X]`.
- `exists_lovaszCubic_root_lt_neg_eleven`: there exists a real root `β < -11` of the cubic.
- `lovaszCubic_eval₂_int_conj`: any `p : ℤ[X]` vanishing at `lovaszThetaC7 ^ d` (`d > 0`)
  also vanishes at `β ^ d`.
- `lovaszThetaC7_pow_not_perron` & `lovaszThetaC7_not_perron`: `lovaszThetaC7 ^ d` is
  not a Perron number for any `d > 0`.
- `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`: any integer matrix whose
  characteristic polynomial has `lovaszThetaC7 ^ d` (`d > 0`) as a root has another
  real root `μ` with `lovaszThetaC7 ^ d < |μ|`.
-/

namespace ShannonC7

open Polynomial

/-- The minimal cubic polynomial of `ϑ(C₇)` over `ℚ`: `X³ + 7 X² - 49 X + 49`. -/
noncomputable def lovaszCubicPoly : ℚ[X] :=
  X ^ 3 + C 7 * X ^ 2 - C 49 * X + C 49

theorem lovaszCubicPoly_natDegree : lovaszCubicPoly.natDegree = 3 := by
  unfold lovaszCubicPoly
  compute_degree!

theorem lovaszCubicPoly_not_isRoot (r : ℚ) : ¬ lovaszCubicPoly.IsRoot r := by
  intro hr
  have heval : r ^ 3 + 7 * r ^ 2 - 49 * r + 49 = 0 := by
    simpa [lovaszCubicPoly, Polynomial.IsRoot] using hr
  have hden_ne : (r.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr r.den_nz
  have hr_eq : r = (r.num : ℚ) / (r.den : ℚ) := r.num_div_den.symm
  rw [hr_eq] at heval
  field_simp [hden_ne] at heval
  have hq :
      (r.num : ℚ) ^ 3 + 7 * (r.num : ℚ) ^ 2 * (r.den : ℚ) -
        49 * (r.num : ℚ) * (r.den : ℚ) ^ 2 + 49 * (r.den : ℚ) ^ 3 = 0 := by
    linear_combination heval
  have hz :
      r.num ^ 3 + 7 * r.num ^ 2 * (r.den : ℤ) -
        49 * r.num * (r.den : ℤ) ^ 2 + 49 * (r.den : ℤ) ^ 3 = 0 := by
    exact_mod_cast hq
  have hmod :
      (r.num : ZMod 3) ^ 3 + 7 * (r.num : ZMod 3) ^ 2 * (r.den : ZMod 3) -
        49 * (r.num : ZMod 3) * (r.den : ZMod 3) ^ 2 + 49 * (r.den : ZMod 3) ^ 3 = 0 := by
    have h := congrArg (Int.cast : ℤ → ZMod 3) hz
    push_cast at h
    exact h
  have hzero : ∀ x y : ZMod 3,
      x ^ 3 + 7 * x ^ 2 * y - 49 * x * y ^ 2 + 49 * y ^ 3 = 0 → x = 0 ∧ y = 0 := by
    decide
  obtain ⟨hnum0, hden0⟩ := hzero (r.num : ZMod 3) (r.den : ZMod 3) hmod
  have h3_num : 3 ∣ r.num.natAbs :=
    Int.ofNat_dvd_left.mp ((ZMod.intCast_zmod_eq_zero_iff_dvd r.num 3).mp hnum0)
  have h3_den : 3 ∣ r.den := (ZMod.natCast_eq_zero_iff r.den 3).mp hden0
  have h3_gcd : 3 ∣ Nat.gcd r.num.natAbs r.den := Nat.dvd_gcd h3_num h3_den
  rw [r.reduced] at h3_gcd
  omega

theorem lovaszCubicPoly_irreducible : Irreducible lovaszCubicPoly :=
  Polynomial.irreducible_of_degree_le_three_of_not_isRoot
    (by rw [lovaszCubicPoly_natDegree]; decide) lovaszCubicPoly_not_isRoot

theorem eval₂_lovaszCubicPoly (x : ℝ) :
    lovaszCubicPoly.eval₂ (Rat.castHom ℝ) x = x ^ 3 + 7 * x ^ 2 - 49 * x + 49 := by
  simp [lovaszCubicPoly, Polynomial.eval₂_add, Polynomial.eval₂_sub, Polynomial.eval₂_mul,
    Polynomial.eval₂_pow, Polynomial.eval₂_X, Polynomial.eval₂_C]

theorem lovaszThetaC7_isRoot_lovaszCubicPoly :
    lovaszCubicPoly.eval₂ (Rat.castHom ℝ) lovaszThetaC7 = 0 := by
  rw [eval₂_lovaszCubicPoly, lovaszThetaC7_cubic]

/-- There exists a real root `β < -11` of `X³ + 7 X² - 49 X + 49 = 0`. -/
theorem exists_lovaszCubic_root_lt_neg_eleven :
    ∃ β : ℝ, β ^ 3 + 7 * β ^ 2 - 49 * β + 49 = 0 ∧ β < -11 := by
  let f : ℝ → ℝ := fun x => x ^ 3 + 7 * x ^ 2 - 49 * x + 49
  have hcont : ContinuousOn f (Set.Icc (-12 : ℝ) (-11)) := by
    fun_prop
  have hle : (-12 : ℝ) ≤ (-11 : ℝ) := by norm_num
  have hf12 : f (-12) ≤ 0 := by dsimp [f]; norm_num
  have hf11 : 0 ≤ f (-11) := by dsimp [f]; norm_num
  have h0 : (0 : ℝ) ∈ Set.Icc (f (-12)) (f (-11)) := ⟨hf12, hf11⟩
  obtain ⟨β, hβ_mem, hβ_eq⟩ := intermediate_value_Icc hle hcont h0
  refine ⟨β, hβ_eq, ?_⟩
  have hne : β ≠ -11 := by
    intro h
    rw [h] at hβ_eq
    dsimp [f] at hβ_eq
    norm_num at hβ_eq
  exact lt_of_le_of_ne hβ_mem.2 hne

/-- A positive real number `α` is a Perron number (over `ℝ`) if it is a root of a monic integer
polynomial `p : ℤ[X]` whose every other real root `β ≠ α` satisfies `|β| < α`. -/
def IsPerronNumber (α : ℝ) : Prop :=
  0 < α ∧ ∃ p : ℤ[X], p.Monic ∧ p.eval₂ (Int.castRingHom ℝ) α = 0 ∧
    ∀ β : ℝ, β ≠ α → p.eval₂ (Int.castRingHom ℝ) β = 0 → |β| < α

/-- If `p : ℤ[X]` vanishes at `lovaszThetaC7 ^ d` (`d > 0`), then `p` also vanishes at `β ^ d`
for every real root `β` of `lovaszCubicPoly`. -/
theorem lovaszCubic_eval₂_int_conj (p : ℤ[X]) (d : ℕ) (_hd : 0 < d)
    (hp : p.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0)
    {β : ℝ} (hβ : β ^ 3 + 7 * β ^ 2 - 49 * β + 49 = 0) :
    p.eval₂ (Int.castRingHom ℝ) (β ^ d) = 0 := by
  let pQ : ℚ[X] := p.map (Int.castRingHom ℚ)
  let Q : ℚ[X] := pQ.comp (X ^ d)
  have hQ_eval : ∀ x : ℝ, Q.eval₂ (Rat.castHom ℝ) x = p.eval₂ (Int.castRingHom ℝ) (x ^ d) := by
    intro x
    simp only [Q, pQ, Polynomial.eval₂_comp, Polynomial.eval₂_pow, Polynomial.eval₂_X]
    rw [Polynomial.eval₂_map]
    have hcomp : (Rat.castHom ℝ).comp (Int.castRingHom ℚ) = Int.castRingHom ℝ :=
      RingHom.ext_int _ _
    rw [hcomp]
  have hQ_theta : Q.eval₂ (Rat.castHom ℝ) lovaszThetaC7 = 0 := by
    rw [hQ_eval, hp]
  have hgcd0 :
      (EuclideanDomain.gcd lovaszCubicPoly Q).eval₂ (Rat.castHom ℝ) lovaszThetaC7 = 0 :=
    Polynomial.eval₂_gcd_eq_zero lovaszThetaC7_isRoot_lovaszCubicPoly hQ_theta
  obtain ⟨h, hPh⟩ := EuclideanDomain.gcd_dvd_left lovaszCubicPoly Q
  have hdvd : lovaszCubicPoly ∣ Q := by
    rcases lovaszCubicPoly_irreducible.isUnit_or_isUnit hPh with hgU | hhU
    · obtain ⟨u, hu⟩ := hgU.exists_right_inv
      have h1 := congrArg (Polynomial.eval₂ (Rat.castHom ℝ) lovaszThetaC7) hu
      rw [Polynomial.eval₂_mul, hgcd0, zero_mul, Polynomial.eval₂_one] at h1
      exact absurd h1 zero_ne_one
    · obtain ⟨u, hu⟩ := hhU.exists_right_inv
      have hPg : lovaszCubicPoly ∣ EuclideanDomain.gcd lovaszCubicPoly Q :=
        ⟨u, by
          calc EuclideanDomain.gcd lovaszCubicPoly Q
              = EuclideanDomain.gcd lovaszCubicPoly Q * 1 := (mul_one _).symm
            _ = EuclideanDomain.gcd lovaszCubicPoly Q * (h * u) := by rw [hu]
            _ = (EuclideanDomain.gcd lovaszCubicPoly Q * h) * u := (mul_assoc _ _ _).symm
            _ = lovaszCubicPoly * u := by rw [← hPh]⟩
      exact hPg.trans (EuclideanDomain.gcd_dvd_right lovaszCubicPoly Q)
  obtain ⟨k, hQk⟩ := hdvd
  rw [← hQ_eval β, hQk, Polynomial.eval₂_mul, eval₂_lovaszCubicPoly, hβ, zero_mul]

/-- Any `p : ℤ[X]` vanishing at `lovaszThetaC7 ^ d` (`d > 0`) has a strictly larger-modulus
real root `μ ≠ lovaszThetaC7 ^ d`. -/
theorem exists_larger_abs_root_of_int_poly (p : ℤ[X]) (d : ℕ) (hd : 0 < d)
    (hp : p.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0) :
    ∃ μ : ℝ, μ ≠ lovaszThetaC7 ^ d ∧ p.eval₂ (Int.castRingHom ℝ) μ = 0 ∧
      lovaszThetaC7 ^ d < |μ| := by
  obtain ⟨β, hβ_root, hβ_lt⟩ := exists_lovaszCubic_root_lt_neg_eleven
  have hθ_pos : 0 < lovaszThetaC7 := lt_trans (by norm_num) lovaszThetaC7_gt_three
  have hθ_lt_abs : lovaszThetaC7 < |β| := by
    have hθ_lt4 : lovaszThetaC7 < 4 := lt_trans lovaszThetaC7_lt_rational (by norm_num)
    have hneg : 11 < -β := by linarith
    have habs : |β| = -β := abs_of_neg (by linarith)
    linarith
  have hpow_lt : lovaszThetaC7 ^ d < |β ^ d| := by
    rw [abs_pow]
    exact pow_lt_pow_left₀ hθ_lt_abs hθ_pos.le hd.ne'
  have hne : β ^ d ≠ lovaszThetaC7 ^ d := by
    intro heq
    rw [heq, abs_of_pos (pow_pos hθ_pos d)] at hpow_lt
    exact lt_irrefl _ hpow_lt
  exact ⟨β ^ d, hne, lovaszCubic_eval₂_int_conj p d hd hp hβ_root, hpow_lt⟩

/-- No positive integer power `lovaszThetaC7 ^ d` (`d > 0`) is a Perron number. -/
theorem lovaszThetaC7_pow_not_perron (d : ℕ) (hd : 0 < d) :
    ¬ IsPerronNumber (lovaszThetaC7 ^ d) := by
  rintro ⟨_, p, _, hp_root, hp_dom⟩
  obtain ⟨μ, hμ_ne, hμ_root, hμ_gt⟩ := exists_larger_abs_root_of_int_poly p d hd hp_root
  exact absurd (hp_dom μ hμ_ne hμ_root) (not_lt.mpr hμ_gt.le)

/-- `lovaszThetaC7` is not a Perron number. -/
theorem lovaszThetaC7_not_perron : ¬ IsPerronNumber lovaszThetaC7 := by
  simpa using lovaszThetaC7_pow_not_perron 1 Nat.one_pos

/-- No integer matrix `M : Matrix (Fin n) (Fin n) ℤ` can have `lovaszThetaC7 ^ d` (`d > 0`)
as its dominant real eigenvalue: if `M.charpoly` vanishes at `lovaszThetaC7 ^ d`, it also
vanishes at some real `μ ≠ lovaszThetaC7 ^ d` with `lovaszThetaC7 ^ d < |μ|`. -/
theorem no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow {n : ℕ}
    (M : Matrix (Fin n) (Fin n) ℤ) (d : ℕ) (hd : 0 < d)
    (hroot : M.charpoly.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0) :
    ∃ μ : ℝ, μ ≠ lovaszThetaC7 ^ d ∧ M.charpoly.eval₂ (Int.castRingHom ℝ) μ = 0 ∧
      lovaszThetaC7 ^ d < |μ| :=
  exists_larger_abs_root_of_int_poly M.charpoly d hd hroot

end ShannonC7
