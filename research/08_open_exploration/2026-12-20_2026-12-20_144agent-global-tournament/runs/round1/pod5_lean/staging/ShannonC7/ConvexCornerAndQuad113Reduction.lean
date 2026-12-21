import ShannonC7.Defs
import ShannonC7.LovaszC7
import ShannonC7.FinitePowerUpper
import Mathlib.Analysis.Convex.Basic
import Mathlib.Analysis.Convex.Combination
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Vrana Convex-Corner Collapse (`O4`) & `K = 114` Two-Consecutive-33-Sets Reduction

This module certifies two structural results in the pure Lean 4 kernel (zero `sorry`, zero
`native_decide`, zero `partial`, standard axioms only):

1. **Theorem O4 (Vertex-Transitive Convex-Corner Collapse & Complement Duality):**
   Every cyclic-shift-invariant convex corner `A ⊆ ℝ_{\ge 0}^n` contains the uniform coordinate
   average `fun _ => (∑ i, x i) / n` (`shiftAvg_mem`), pairs with its polar corner via
   `n * μ * ν ≤ 1` (`polarCorner_uniform_mul_le`), preserves uniform bounds under both linear
   (`vrana_convex_interp_uniform_ge`) and logarithmic (`vrana_log_interp_uniform_ge`)
   interpolation, and forces any spectral functional below `lovaszThetaC7` to strictly exceed
   `7 / lovaszThetaC7` on `C₇^c` (`below_lovasz_forces_complement_gt`).

2. **`K = 114` Pigeonhole Theorem & `α(C₇^⊠5) ≤ 395` Reduction:**
   Any sequence `a : Fin 7 → ℕ` of 7 slice cardinalities summing to `114` whose consecutive pair
   sums satisfy `a_i + a_{i+1} ≤ 33` must contain two consecutive `33`-pairs overlapping on a
   middle slice of size `17` or `18` (`deficit3_two_consecutive_33`). Moreover,
   `α(C₇^⊠4) ≤ 113` implies `α(C₇^⊠5) ≤ 395` (`alpha_c7_pow5_le_395_of_pow4_le_113`).
-/

namespace ShannonC7

noncomputable section

/-! ## Part I: Theorem O4 — Shift-Invariant Convex Corners & Complement Polar Duality -/

/-- A downward-closed, nonempty, convex subset of the nonnegative orthant `ℝ_{\ge 0}^n`. -/
structure ConvexCorner (n : ℕ) where
  carrier : Set (Fin n → ℝ)
  nonneg : ∀ x ∈ carrier, ∀ i, 0 ≤ x i
  nonempty : carrier.Nonempty
  convex : Convex ℝ carrier
  downward : ∀ x ∈ carrier, ∀ y : Fin n → ℝ, (∀ i, 0 ≤ y i) → (∀ i, y i ≤ x i) → y ∈ carrier

/-- The polar (antiblocking) convex corner of `A`. -/
def polarCorner {n : ℕ} (A : ConvexCorner n) : Set (Fin n → ℝ) :=
  {y | (∀ i, 0 ≤ y i) ∧ ∀ x ∈ A.carrier, ∑ i, x i * y i ≤ 1}

/-- Cyclic coordinate shift of `x : Fin n → ℝ` by `k : Fin n`. -/
def cyclicShift {n : ℕ} (hn : 0 < n) (k : Fin n) (x : Fin n → ℝ) : Fin n → ℝ :=
  fun i => x ⟨(i.val + k.val) % n, Nat.mod_lt _ hn⟩

/-- Invariance of a convex corner under all cyclic coordinate shifts. -/
def IsShiftInvariant {n : ℕ} (hn : 0 < n) (A : ConvexCorner n) : Prop :=
  ∀ (k : Fin n) (x : Fin n → ℝ), x ∈ A.carrier → cyclicShift hn k x ∈ A.carrier

private def cyclicShiftEquiv {n : ℕ} (hn : 0 < n) (i : Fin n) : Fin n ≃ Fin n where
  toFun k := ⟨(i.val + k.val) % n, Nat.mod_lt _ hn⟩
  invFun j := ⟨(n - i.val + j.val) % n, Nat.mod_lt _ hn⟩
  left_inv k := by
    ext
    dsimp only
    by_cases hsum : i.val + k.val < n
    · rw [Nat.mod_eq_of_lt hsum]
      rw [show n - i.val + (i.val + k.val) = k.val + n by omega]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt k.isLt]
    · have hr : (i.val + k.val) % n = i.val + k.val - n := by
        rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
      rw [hr, show n - i.val + (i.val + k.val - n) = k.val by omega, Nat.mod_eq_of_lt k.isLt]
  right_inv j := by
    ext
    dsimp only
    by_cases hsum : n - i.val + j.val < n
    · rw [Nat.mod_eq_of_lt hsum]
      rw [show i.val + (n - i.val + j.val) = j.val + n by omega]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt j.isLt]
    · have hr : (n - i.val + j.val) % n = n - i.val + j.val - n := by
        rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
      rw [hr, show i.val + (n - i.val + j.val - n) = j.val by omega, Nat.mod_eq_of_lt j.isLt]

/-- Any shift-invariant convex corner contains the uniform coordinate average of each member. -/
theorem shiftAvg_mem {n : ℕ} (hn : 0 < n) (A : ConvexCorner n)
    (hinv : IsShiftInvariant hn A) {x : Fin n → ℝ} (hx : x ∈ A.carrier) :
    (fun _ : Fin n => (∑ i : Fin n, x i) / (n : ℝ)) ∈ A.carrier := by
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
  have hmem := A.convex.sum_mem (t := (Finset.univ : Finset (Fin n)))
    (w := fun _ => (1 : ℝ) / (n : ℝ))
    (z := fun k => cyclicShift hn k x)
    (fun _ _ => by positivity)
    (by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      exact mul_one_div_cancel hn_pos.ne')
    (fun k _ => hinv k x hx)
  convert hmem using 1
  ext i
  rw [Finset.sum_apply]
  simp only [Pi.smul_apply, smul_eq_mul, cyclicShift, ← Finset.mul_sum]
  have hsum_eq : (∑ k : Fin n, x ⟨(i.val + k.val) % n, Nat.mod_lt _ hn⟩) = ∑ j : Fin n, x j :=
    Fintype.sum_equiv (cyclicShiftEquiv hn i) _ _ (fun _ => rfl)
  rw [hsum_eq, one_div, inv_mul_eq_div]

/-- Uniform vectors in a convex corner and its polar corner satisfy `n * μ * ν ≤ 1`. -/
theorem polarCorner_uniform_mul_le {n : ℕ} (A : ConvexCorner n) {μ ν : ℝ}
    (hμ : (fun _ : Fin n => μ) ∈ A.carrier) (hν : (fun _ : Fin n => ν) ∈ polarCorner A) :
    (n : ℝ) * μ * ν ≤ 1 := by
  have h := hν.2 (fun _ => μ) hμ
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h
  linarith

/-- Linear convex-corner interpolation preserves both uniform bounds and Minkowski membership. -/
theorem vrana_convex_interp_uniform_ge {n : ℕ} {A₀ A₁ : ConvexCorner n}
    {B μ₀ μ₁ t : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (hμ₀ : (fun _ : Fin n => μ₀) ∈ A₀.carrier)
    (hμ₁ : (fun _ : Fin n => μ₁) ∈ A₁.carrier)
    (h0 : B ≤ (n : ℝ) * μ₀) (h1 : B ≤ (n : ℝ) * μ₁) :
    ((1 - t) • (fun _ : Fin n => μ₀) + t • (fun _ : Fin n => μ₁)) ∈
      {z | ∃ x ∈ A₀.carrier, ∃ y ∈ A₁.carrier, z = (1 - t) • x + t • y} ∧
      B ≤ (n : ℝ) * ((1 - t) * μ₀ + t * μ₁) := by
  refine ⟨⟨_, hμ₀, _, hμ₁, rfl⟩, ?_⟩
  have hn : 0 ≤ (n : ℝ) := Nat.cast_nonneg n
  have h_min : B ≤ (n : ℝ) * min μ₀ μ₁ := by
    rcases le_total μ₀ μ₁ with hle | hle
    · rwa [min_eq_left hle]
    · rwa [min_eq_right hle]
  have hm0 : min μ₀ μ₁ ≤ μ₀ := min_le_left μ₀ μ₁
  have hm1 : min μ₀ μ₁ ≤ μ₁ := min_le_right μ₀ μ₁
  have hw0 : 0 ≤ 1 - t := sub_nonneg.mpr ht1
  nlinarith

/-- Logarithmic interpolation of uniform convex-corner amplitudes preserves lower bounds. -/
theorem vrana_log_interp_uniform_ge {n : ℕ} {B μ₀ μ₁ t : ℝ}
    (hn : 0 < (n : ℝ)) (hB : 0 ≤ B) (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (hμ₀ : 0 ≤ μ₀) (hμ₁ : 0 ≤ μ₁)
    (h0 : B ≤ (n : ℝ) * μ₀) (h1 : B ≤ (n : ℝ) * μ₁) :
    B ≤ (n : ℝ) * (μ₀ ^ (1 - t) * μ₁ ^ t) := by
  set m := min μ₀ μ₁
  have hm_nonneg : 0 ≤ m := le_min hμ₀ hμ₁
  have hm_le0 : m ≤ μ₀ := min_le_left μ₀ μ₁
  have hm_le1 : m ≤ μ₁ := min_le_right μ₀ μ₁
  have hBm : B ≤ (n : ℝ) * m := by
    rcases le_total μ₀ μ₁ with hle | hle
    · rwa [show m = μ₀ from min_eq_left hle]
    · rwa [show m = μ₁ from min_eq_right hle]
  rcases hm_nonneg.eq_or_lt with hmeq | hmpos
  · have hB0 : B = 0 := by
      have : B ≤ 0 := by simpa [← hmeq] using hBm
      linarith
    rw [hB0]
    positivity
  · have hpow0 : m ^ (1 - t) ≤ μ₀ ^ (1 - t) :=
      Real.rpow_le_rpow hmpos.le hm_le0 (sub_nonneg.mpr ht1)
    have hpow1 : m ^ t ≤ μ₁ ^ t :=
      Real.rpow_le_rpow hmpos.le hm_le1 ht0
    have hmul : m ≤ μ₀ ^ (1 - t) * μ₁ ^ t := by
      have h1_eq : m ^ (1 - t) * m ^ t = m := by
        rw [← Real.rpow_add hmpos]
        norm_num
      have hpos_rpow : 0 ≤ m ^ (1 - t) := Real.rpow_nonneg hm_nonneg (1 - t)
      have hpos_rpow1 : 0 ≤ μ₁ ^ t := Real.rpow_nonneg hμ₁ t
      calc
        m = m ^ (1 - t) * m ^ t := h1_eq.symm
        _ ≤ m ^ (1 - t) * μ₁ ^ t := mul_le_mul_of_nonneg_left hpow1 hpos_rpow
        _ ≤ μ₀ ^ (1 - t) * μ₁ ^ t := mul_le_mul_of_nonneg_right hpow0 hpos_rpow1
    nlinarith

/-- Any submultiplicative spectral point strictly below `lovaszThetaC7` must strictly exceed
`7 / lovaszThetaC7` on `C₇^c`. -/
theorem below_lovasz_forces_complement_gt {f_c7 f_comp : ℝ}
    (hf_pos : 0 < f_c7) (hlt : f_c7 < lovaszThetaC7) (hmul : 7 ≤ f_c7 * f_comp) :
    7 / lovaszThetaC7 < f_comp := by
  have hth_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hcomp_nonneg : 0 ≤ f_comp := by nlinarith
  have hcomp_pos : 0 < f_comp := by
    by_contra hle
    push Not at hle
    have : f_c7 * f_comp ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hf_pos.le hle
    linarith
  rw [div_lt_iff₀ hth_pos]
  nlinarith

/-! ## Part II: `K = 114` Two-Consecutive-33-Sets Pigeonhole & `α(C₇^⊠5) ≤ 395` Reduction -/

/-- Exact `K = 114` pigeonhole theorem: among any 7 cyclic slice cardinalities summing to `114`
whose adjacent pairs sum to at most `33`, some slice `k` of cardinality `17` or `18` sits at the
center of two consecutive `33`-pairs. -/
theorem deficit3_two_consecutive_33 (a : Fin 7 → ℕ)
    (hsum : ∑ i : Fin 7, a i = 114)
    (hpair : ∀ i : Fin 7, a i + a ⟨(i.val + 1) % 7, Nat.mod_lt _ (by decide)⟩ ≤ 33) :
    ∃ k : Fin 7,
      a ⟨(k.val + 6) % 7, Nat.mod_lt _ (by decide)⟩ + a k = 33 ∧
      a k + a ⟨(k.val + 1) % 7, Nat.mod_lt _ (by decide)⟩ = 33 ∧
      (a k = 17 ∨ a k = 18) := by
  have hsum' : a 0 + a 1 + a 2 + a 3 + a 4 + a 5 + a 6 = 114 := by
    simpa [Fin.sum_univ_succ, add_assoc] using hsum
  have hp0 : a 0 + a 1 ≤ 33 := hpair 0
  have hp1 : a 1 + a 2 ≤ 33 := hpair 1
  have hp2 : a 2 + a 3 ≤ 33 := hpair 2
  have hp3 : a 3 + a 4 ≤ 33 := hpair 3
  have hp4 : a 4 + a 5 ≤ 33 := hpair 4
  have hp5 : a 5 + a 6 ≤ 33 := hpair 5
  have hp6 : a 6 + a 0 ≤ 33 := hpair 6
  by_contra h
  push Not at h
  have h0 : a 6 + a 0 = 33 → a 0 + a 1 = 33 → a 0 ≠ 17 ∧ a 0 ≠ 18 := h 0
  have h1 : a 0 + a 1 = 33 → a 1 + a 2 = 33 → a 1 ≠ 17 ∧ a 1 ≠ 18 := h 1
  have h2 : a 1 + a 2 = 33 → a 2 + a 3 = 33 → a 2 ≠ 17 ∧ a 2 ≠ 18 := h 2
  have h3 : a 2 + a 3 = 33 → a 3 + a 4 = 33 → a 3 ≠ 17 ∧ a 3 ≠ 18 := h 3
  have h4 : a 3 + a 4 = 33 → a 4 + a 5 = 33 → a 4 ≠ 17 ∧ a 4 ≠ 18 := h 4
  have h5 : a 4 + a 5 = 33 → a 5 + a 6 = 33 → a 5 ≠ 17 ∧ a 5 ≠ 18 := h 5
  have h6 : a 5 + a 6 = 33 → a 6 + a 0 = 33 → a 6 ≠ 17 ∧ a 6 ≠ 18 := h 6
  omega

/-- Pure-kernel slice-double-counting bridge: `α(C₇^⊠4) ≤ 113 → α(C₇^⊠5) ≤ 395`. -/
theorem alpha_c7_pow5_le_395_of_pow4_le_113
    (h : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 113) :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 395 :=
  alpha_c7_pow_succ_le_div h

end
end ShannonC7
