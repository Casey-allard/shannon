import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.FinitePowerUpper
import ShannonC7.Haemers
import ShannonC7.StructuralBounds
import ShannonC7.ComplementDuality
import ShannonC7.ConicSubmultCollapse
import ShannonC7.AsymptoticSpectrumProbe
import ShannonC7.ConvexCornerAndQuad113Reduction
import Mathlib.Tactic.FinCases

/-!
# Stage 15 Top-Down Upper-Bound Skeleton (`Stage15UB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Implements the Alpöge–Claude
top-down reduction (`Target_UB <- Main_Lemma <- Sub-Theorems A, B, C`) for Stage 15 `UB` chains:

1. **`ub-global` (`Sub-Theorem C1'` — Global `B_d^{-1} S ≥ 0` & Non-`O(d)`-Moment Separation):**
   - Explicitly defines `invBoxMap d := B_d^{-1}` on `(Fin d → ZMod 7) → ℝ` (`‖B₁⁻¹‖₁→₁ = 7/2`),
     proves exact two-sided inverse identities (`invBoxMap_boxMap`, `boxMap_invBoxMap`, `0` `sorry`),
     proves the exact **Hölder `{0,1}`-Lock & Independence Equivalence**
     (`isGlobalPositivity_iff_indepSet`, `0` `sorry`), and separates `IsBoxIdempotentRelaxation`
     (allowing negative `invBoxMap`) from `IsGlobalPositivitySystem` via the explicit cubic Galois
     counterexample `S₃ = 1_{x+2y+3z≠0}` (`s3_separates_momentRelaxation_from_globalPositivity`:
     `M₃ = 147/4 > lovaszThetaC7 ^ 3`, `invBoxMap 3 s3Box (0,2,0) = -3/4 < 0`, `0` `sorry`).
   - Isolates `subthm_C1_prime_global_positivity` (`sorry`) and derives `target_UB_of_globalPositivity`.

2. **`ub-class6` (`[GAP-UB2]` Complete 5-Class + Class-6 `NussbaumConeSystem` & $C^*$-Collapse):**
   - Extends `Stage14UB.lean` Section 5 with formal Class 3 (`fracHaemers`, `projRank`) and
     Class 5 (`c7_pow_schrijverTheta_eq`, `below_lovasz_forces_complement_gt`) separations (`0` `sorry`).
   - Formalizes `ConeOrderHomogMap` and `NussbaumConeSystem` (quantified over `{V : Type}` matching
     `ValidUB2Functional`), proves **Theorem A1 (`vertex_transitive_nussbaum_collapse`)** collapsing
     every `Aut(G)`-equivariant, degree-1 homogeneous, order-preserving cone map on any
     vertex-transitive graph `G` to `(T.map G (fun _ => 1)) v₀`, proves `toValidUB2Functional`
     and `nonlinearity_witness_not_matrix`, and proves **Theorem B3 (`cstar_projection_collapse_le_lovasz`)**
     bounding any orthogonal-projection representation on edges in any real inner product space
     by `lovaszTheta G * ‖ξ‖²` (`0` `sorry`).
   - Isolates `subthm_C2_prime_class6_exists` (`sorry`) and derives `target_UB_of_class6`.
-/

namespace Stage15Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Exact `B_d` Box Convolution, Explicit `B_d⁻¹`, & `{0,1}`-Idempotence (Zero `sorry`) -/

/-- Map a binary hypercube offset `q : Fin d → Fin 2` into `Fin d → ZMod 7`. -/
def boxVec {d : ℕ} (q : Fin d → Fin 2) : Fin d → ZMod 7 :=
  fun i => ((q i).val : ZMod 7)

/-- Map an element `k : Fin d → Fin 7` into `Fin d → ZMod 7`. -/
def zmod7Vec {d : ℕ} (k : Fin d → Fin 7) : Fin d → ZMod 7 :=
  fun i => ((k i).val : ZMod 7)

lemma boxVec_injective (d : ℕ) : Function.Injective (boxVec (d := d)) := by
  intro q₁ q₂ hq
  ext i
  have hval : ((q₁ i).val : ZMod 7) = ((q₂ i).val : ZMod 7) := congrFun hq i
  have hfin : q₁ i = q₂ i := by
    revert hval
    cases q₁ i using Fin.cases with
    | zero =>
      cases q₂ i using Fin.cases with
      | zero => intro _; rfl
      | succ b =>
        have hb : b = 0 := Fin.eq_zero b
        subst hb
        intro hc
        exfalso
        revert hc
        decide
    | succ a =>
      have ha : a = 0 := Fin.eq_zero a
      subst ha
      cases q₂ i using Fin.cases with
      | zero =>
        intro hc
        exfalso
        revert hc
        decide
      | succ b =>
        have hb : b = 0 := Fin.eq_zero b
        subst hb
        intro _; rfl
  exact congrArg Fin.val hfin

/-- The 1D+`d`-tensor box convolution `(B_d σ)(x) = ∑_{q ∈ {0,1}^d} σ(x - q)` on `(ZMod 7)^d`. -/
def boxMap (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) (x : Fin d → ZMod 7) : ℝ :=
  ∑ q : Fin d → Fin 2, σ (x - boxVec q)

/-- Exact inverse convolution `(B_d⁻¹ S)(x) = 2^{-d} ∑_{k ∈ {0..6}^d} (-1)^{∑ k_i} S(x - k)`. -/
noncomputable def invBoxMap (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) (x : Fin d → ZMod 7) : ℝ :=
  ((2 : ℝ) ^ d)⁻¹ *
    ∑ k : Fin d → Fin 7, ((-1 : ℝ) ^ (∑ i : Fin d, (k i).val)) * S (x - zmod7Vec k)

/-- Indicator vector of a finite vertex subset `I ⊆ (Fin d → ZMod 7)`. -/
def indVec {d : ℕ} (I : Finset (Fin d → ZMod 7)) (x : Fin d → ZMod 7) : ℝ :=
  if x ∈ I then 1 else 0

lemma indVec_nonneg {d : ℕ} (I : Finset (Fin d → ZMod 7)) (x : Fin d → ZMod 7) :
    0 ≤ indVec I x := by
  unfold indVec
  split_ifs <;> norm_num

lemma indVec_sum {d : ℕ} (I : Finset (Fin d → ZMod 7)) :
    ∑ x : Fin d → ZMod 7, indVec I x = (I.card : ℝ) := by
  simp [indVec]

lemma indVec_sq_sum {d : ℕ} (I : Finset (Fin d → ZMod 7)) :
    ∑ x : Fin d → ZMod 7, (indVec I x) ^ 2 = (I.card : ℝ) := by
  have hsq : ∀ x, (indVec I x) ^ 2 = indVec I x := fun x => by
    unfold indVec; split_ifs <;> norm_num
  simp_rw [hsq]
  exact indVec_sum I

private lemma boxVec_diff_close (a b : Fin 2) :
    ((a.val : ZMod 7) - (b.val : ZMod 7)) = 0 ∨
      C7.Adj ((b.val : ZMod 7)) ((a.val : ZMod 7)) := by
  fin_cases a <;> fin_cases b <;> decide

private lemma box_inv_kernel_1d_int (z : ZMod 7) :
    (∑ p : Fin 7 × Fin 2,
      if ((p.1.val : ZMod 7) + (p.2.val : ZMod 7) = z) then (-1 : ℤ) ^ p.1.val else 0) =
      if z = 0 then (2 : ℤ) else 0 := by
  fin_cases z <;> decide

private lemma box_inv_kernel_1d (z : ZMod 7) :
    (∑ p : Fin 7 × Fin 2,
      if ((p.1.val : ZMod 7) + (p.2.val : ZMod 7) = z) then (-1 : ℝ) ^ p.1.val else 0) =
      if z = 0 then (2 : ℝ) else 0 := by
  have h := congrArg (Int.cast : ℤ → ℝ) (box_inv_kernel_1d_int z)
  push_cast at h
  convert h using 1

/-- Exact 1D `ℓ₁ → ℓ₁` operator kernel norm `‖B₁⁻¹‖_{1→1} = 7 / 2`. -/
theorem invBoxMap1_l1_kernel_norm :
    ∑ k : Fin 7, |((2 : ℝ) ^ 1)⁻¹ * (-1 : ℝ) ^ k.val| = (7 : ℝ) / 2 := by
  have hterm : ∀ k : Fin 7, |((2 : ℝ) ^ 1)⁻¹ * (-1 : ℝ) ^ k.val| = (1 : ℝ) / 2 := fun k => by
    simp only [abs_mul, abs_inv, abs_pow, abs_neg, abs_one, one_pow, mul_one]
    norm_num
  simp_rw [hterm]
  norm_num

private lemma box_inv_kernel_nd {d : ℕ} (y : Fin d → ZMod 7) :
    (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
      if zmod7Vec k + boxVec q = y then (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) else 0) =
      if y = 0 then (2 : ℝ) ^ d else 0 := by
  classical
  let f : Fin d → (Fin 7 × Fin 2) → ℝ := fun i p =>
    if ((p.1.val : ZMod 7) + (p.2.val : ZMod 7) = y i) then (-1 : ℝ) ^ p.1.val else 0
  have hsplit :
      (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
        if zmod7Vec k + boxVec q = y then (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) else 0) =
      ∑ r : Fin d → (Fin 7 × Fin 2), ∏ i : Fin d, f i (r i) := by
    let e : ((Fin d → Fin 7) × (Fin d → Fin 2)) ≃ (Fin d → Fin 7 × Fin 2) :=
      { toFun := fun p i => (p.1 i, p.2 i)
        invFun := fun r => (fun i => (r i).1, fun i => (r i).2)
        left_inv := fun _ => rfl
        right_inv := fun _ => rfl }
    rw [← Fintype.sum_prod_type']
    refine Fintype.sum_equiv e _ _ fun ⟨k, q⟩ => ?_
    have hprod_sgn : (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) =
        ∏ i : Fin d, (-1 : ℝ) ^ (k i).val := by
      rw [Finset.prod_pow_eq_pow_sum]
    by_cases heq : zmod7Vec k + boxVec q = y
    · have hcoord : ∀ i : Fin d, ((k i).val : ZMod 7) + ((q i).val : ZMod 7) = y i :=
        fun i => congrFun heq i
      rw [if_pos heq, hprod_sgn]
      refine Finset.prod_congr rfl fun i _ => ?_
      simp [f, e, hcoord i]
    · rw [if_neg heq]
      have hne : ∃ i₀ : Fin d, ((k i₀).val : ZMod 7) + ((q i₀).val : ZMod 7) ≠ y i₀ := by
        by_contra h
        push Not at h
        exact heq (funext h)
      rcases hne with ⟨i₀, hi₀⟩
      symm
      exact Finset.prod_eq_zero (Finset.mem_univ i₀) (by simp [f, e, hi₀])
  rw [hsplit, ← Fintype.prod_sum f]
  have h1d : ∀ i : Fin d, (∑ p : Fin 7 × Fin 2, f i p) = if y i = 0 then (2 : ℝ) else 0 :=
    fun i => box_inv_kernel_1d (y i)
  simp_rw [h1d]
  by_cases hy : y = 0
  · subst hy
    simp
  · obtain ⟨i₀, hi₀⟩ : ∃ i₀ : Fin d, y i₀ ≠ 0 := by
      by_contra h
      push Not at h
      exact hy (funext h)
    rw [if_neg hy]
    exact Finset.prod_eq_zero (Finset.mem_univ i₀) (by simp [hi₀])

private lemma box_inv_conv_collapse (d : ℕ) (F : (Fin d → ZMod 7) → ℝ)
    (x : Fin d → ZMod 7) :
    (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
      (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) * F (x - (zmod7Vec k + boxVec q))) =
      (2 : ℝ) ^ d * F x := by
  classical
  have hrew :
      (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
        (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) * F (x - (zmod7Vec k + boxVec q))) =
      ∑ p : (Fin d → Fin 7) × (Fin d → Fin 2), ∑ y : Fin d → ZMod 7,
        (if zmod7Vec p.1 + boxVec p.2 = y then (-1 : ℝ) ^ (∑ i : Fin d, (p.1 i).val) else 0) *
          F (x - y) := by
    rw [← Fintype.sum_prod_type']
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [Finset.sum_eq_single (zmod7Vec p.1 + boxVec p.2)]
    · simp
    · intro y _ hy
      simp [hy.symm]
    · intro hnot
      exact absurd (Finset.mem_univ _) hnot
  rw [hrew, Finset.sum_comm]
  have hfactor :
      (∑ y : Fin d → ZMod 7, ∑ p : (Fin d → Fin 7) × (Fin d → Fin 2),
        (if zmod7Vec p.1 + boxVec p.2 = y then (-1 : ℝ) ^ (∑ i : Fin d, (p.1 i).val) else 0) *
          F (x - y)) =
      ∑ y : Fin d → ZMod 7,
        (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
          if zmod7Vec k + boxVec q = y then (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) else 0) *
          F (x - y) := by
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [← Finset.sum_mul]
    congr 1
    exact Fintype.sum_prod_type'
      (fun k q => if zmod7Vec k + boxVec q = y then (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) else 0)
  rw [hfactor]
  simp_rw [box_inv_kernel_nd]
  rw [Finset.sum_eq_single 0]
  · simp
  · intro y _ hy
    simp [hy]
  · intro hnot
    exact absurd (Finset.mem_univ _) hnot

/-- Exact left-inverse property `B_d⁻¹ (B_d σ) = σ` (Zero `sorry`). -/
theorem invBoxMap_boxMap (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) :
    invBoxMap d (boxMap d σ) = σ := by
  ext x
  unfold invBoxMap boxMap
  have hinner : ∀ k : Fin d → Fin 7,
      ((-1 : ℝ) ^ (∑ i : Fin d, (k i).val)) * ∑ q : Fin d → Fin 2, σ ((x - zmod7Vec k) - boxVec q) =
      ∑ q : Fin d → Fin 2, (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) * σ (x - (zmod7Vec k + boxVec q)) :=
    fun k => by rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun q _ => by rw [sub_sub]
  simp_rw [hinner]
  rw [box_inv_conv_collapse d σ x, inv_mul_cancel_left₀ (by positivity)]

/-- Exact right-inverse property `B_d (B_d⁻¹ S) = S` (Zero `sorry`). -/
theorem boxMap_invBoxMap (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) :
    boxMap d (invBoxMap d S) = S := by
  ext x
  unfold boxMap invBoxMap
  simp_rw [← Finset.mul_sum]
  rw [Finset.sum_comm]
  have hsub :
      (∑ k : Fin d → Fin 7, ∑ q : Fin d → Fin 2,
        (-1 : ℝ) ^ (∑ i : Fin d, (k i).val) * S ((x - boxVec q) - zmod7Vec k)) =
      (2 : ℝ) ^ d * S x := by
    simpa [sub_sub, add_comm] using box_inv_conv_collapse d S x
  rw [hsub, inv_mul_cancel_left₀ (by positivity)]

/-- Exact total mass `∑ x, (B_d σ)(x) = 2^d * ∑ x, σ x` for arbitrary `σ`. -/
theorem boxMap_sum (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) :
    ∑ x : Fin d → ZMod 7, boxMap d σ x = (2 : ℝ) ^ d * ∑ x : Fin d → ZMod 7, σ x := by
  unfold boxMap
  rw [Finset.sum_comm]
  have hshift : ∀ q : Fin d → Fin 2,
      ∑ x : Fin d → ZMod 7, σ (x - boxVec q) = ∑ y : Fin d → ZMod 7, σ y := fun q =>
    Fintype.sum_equiv (Equiv.subRight (boxVec q)) _ _ fun _ => rfl
  simp_rw [hshift]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, Nat.cast_pow, Nat.cast_ofNat]

/-- Exact total mass `∑ x, (B_d⁻¹ S)(x) = (2^d)⁻¹ * ∑ x, S x` (Zero `sorry`). -/
theorem invBoxMap_sum (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) :
    ∑ x : Fin d → ZMod 7, invBoxMap d S x = ((2 : ℝ) ^ d)⁻¹ * ∑ x : Fin d → ZMod 7, S x := by
  have h := boxMap_sum d (invBoxMap d S)
  rw [boxMap_invBoxMap] at h
  have h2pos : (0 : ℝ) < (2 : ℝ) ^ d := by positivity
  exact (eq_inv_mul_iff_mul_eq₀ h2pos.ne').mpr h.symm

/-- `ℓ₁` deconvolution norm `‖B_d⁻¹ S‖₁`. -/
noncomputable def l1DeconvNorm (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) : ℝ :=
  ∑ x : Fin d → ZMod 7, |invBoxMap d S x|

/-- Global pointwise positivity `B_d⁻¹ S ≥ 0` holds iff `‖B_d⁻¹ S‖₁ = ∑ (B_d⁻¹ S)` (`Λ₁(S) = 0`). -/
theorem invBoxMap_nonneg_iff_l1DeconvNorm_eq (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) :
    (∀ x, 0 ≤ invBoxMap d S x) ↔ l1DeconvNorm d S = ∑ x, invBoxMap d S x := by
  constructor
  · intro hnn
    unfold l1DeconvNorm
    refine Finset.sum_congr rfl fun x _ => abs_of_nonneg (hnn x)
  · intro heq x
    unfold l1DeconvNorm at heq
    have hdiff : ∑ y : Fin d → ZMod 7, (|invBoxMap d S y| - invBoxMap d S y) = 0 := by
      rw [Finset.sum_sub_distrib, heq, sub_self]
    have hnn_diff : ∀ y ∈ (Finset.univ : Finset (Fin d → ZMod 7)),
        0 ≤ |invBoxMap d S y| - invBoxMap d S y := fun y _ => sub_nonneg.mpr (le_abs_self _)
    have hx0 := (Finset.sum_eq_zero_iff_of_nonneg hnn_diff).mp hdiff x (Finset.mem_univ x)
    have habs : |invBoxMap d S x| = invBoxMap d S x := by linarith
    rw [← habs]
    exact abs_nonneg _

/-- At most one offset `q ∈ {0,1}^d` can hit an independent set `I` from `x`. -/
lemma box_unique_hit_of_indep {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (x : Fin d → ZMod 7) {q₁ q₂ : Fin d → Fin 2}
    (hq₁ : x - boxVec q₁ ∈ I) (hq₂ : x - boxVec q₂ ∈ I) :
    q₁ = q₂ := by
  by_contra hne
  have hne_pt : x - boxVec q₁ ≠ x - boxVec q₂ := by
    intro heq
    apply hne
    apply boxVec_injective d
    have h1 : boxVec q₁ = x - (x - boxVec q₁) := (sub_sub_cancel x (boxVec q₁)).symm
    have h2 : boxVec q₂ = x - (x - boxVec q₂) := (sub_sub_cancel x (boxVec q₂)).symm
    rw [h1, h2, heq]
  have hadj : (strongPowPi C7 d).Adj (x - boxVec q₁) (x - boxVec q₂) := by
    refine ⟨hne_pt, fun i => ?_⟩
    rcases boxVec_diff_close (q₁ i) (q₂ i) with h0 | hadj_i
    · left
      change x i - ((q₁ i).val : ZMod 7) = x i - ((q₂ i).val : ZMod 7)
      rw [sub_eq_zero.mp h0]
    · right
      change C7.Adj (x i - ((q₁ i).val : ZMod 7)) (x i - ((q₂ i).val : ZMod 7))
      rw [c7_adj] at hadj_i ⊢
      have hsub₁ : (x i - ((q₁ i).val : ZMod 7)) - (x i - ((q₂ i).val : ZMod 7)) =
          ((q₂ i).val : ZMod 7) - ((q₁ i).val : ZMod 7) := by ring
      have hsub₂ : (x i - ((q₂ i).val : ZMod 7)) - (x i - ((q₁ i).val : ZMod 7)) =
          ((q₁ i).val : ZMod 7) - ((q₂ i).val : ZMod 7) := by ring
      rw [hsub₁, hsub₂]
      exact hadj_i
  exact hI hq₁ hq₂ hne_pt hadj

/-- Exact `{0, 1}`-idempotence of `S = B_d (1_I)` for any independent set `I` of `C₇^⊠d`. -/
theorem boxMap_indVec_zero_or_one {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (x : Fin d → ZMod 7) :
    boxMap d (indVec I) x = 0 ∨ boxMap d (indVec I) x = 1 := by
  classical
  by_cases hex : ∃ q₀ : Fin d → Fin 2, x - boxVec q₀ ∈ I
  · right
    rcases hex with ⟨q₀, hq₀⟩
    unfold boxMap
    rw [Finset.sum_eq_single q₀]
    · simp [indVec, hq₀]
    · intro q _ hq_ne
      by_cases hmem : x - boxVec q ∈ I
      · exfalso
        exact hq_ne (box_unique_hit_of_indep hI x hmem hq₀)
      · simp [indVec, hmem]
    · intro hnot
      exact absurd (Finset.mem_univ q₀) hnot
  · left
    push Not at hex
    unfold boxMap
    refine Finset.sum_eq_zero fun q _ => ?_
    simp [indVec, hex q]

/-- All positive moments of `S = B_d(1_I)` equal `2^d * |I|`. -/
theorem boxMap_indVec_moment_eq {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    {k : ℕ} (hk : 1 ≤ k) :
    ∑ x : Fin d → ZMod 7, (boxMap d (indVec I) x) ^ k = (2 : ℝ) ^ d * (I.card : ℝ) := by
  have hpow : ∀ x : Fin d → ZMod 7, (boxMap d (indVec I) x) ^ k = boxMap d (indVec I) x := by
    intro x
    rcases boxMap_indVec_zero_or_one hI x with h0 | h1
    · rw [h0, zero_pow (by omega)]
    · rw [h1, one_pow]
  simp_rw [hpow]
  rw [boxMap_sum, indVec_sum]

/-! ## Section 2: `IsBoxIdempotentRelaxation`, `IsGlobalPositivitySystem`, Hölder Lock & `S₃` Separation -/

/-- Weak `S`-only moment relaxation (`O(d)`-moment / `{0,1}` box spectrum WITHOUT `B_d⁻¹ S ≥ 0`). -/
structure IsBoxIdempotentRelaxation (d : ℕ) (M : ℝ) (S : (Fin d → ZMod 7) → ℝ) : Prop where
  nonneg_S : ∀ x, 0 ≤ S x
  moment_eq : ∀ k : ℕ, 1 ≤ k → ∑ x, (S x) ^ k = (2 : ℝ) ^ d * M

/-- Hölder `{0,1}`-Lock: nonnegativity plus moments `k = 1, 2, 3` force `S(x) ∈ {0, 1}` everywhere. -/
theorem IsBoxIdempotentRelaxation.box_zero_or_one {d : ℕ} {M : ℝ} {S : (Fin d → ZMod 7) → ℝ}
    (h : IsBoxIdempotentRelaxation d M S) (x : Fin d → ZMod 7) :
    S x = 0 ∨ S x = 1 := by
  have h1 := h.moment_eq 1 (by decide)
  have h2 := h.moment_eq 2 (by decide)
  have h3 := h.moment_eq 3 (by decide)
  simp only [pow_one] at h1
  have hsum0 : ∑ y : Fin d → ZMod 7, S y * (S y - 1) ^ 2 = 0 := by
    have hexp : ∀ y, S y * (S y - 1) ^ 2 = (S y) ^ 3 - 2 * (S y) ^ 2 + S y := fun y => by ring
    simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    linarith
  have hnn : ∀ y ∈ (Finset.univ : Finset (Fin d → ZMod 7)), 0 ≤ S y * (S y - 1) ^ 2 :=
    fun y _ => mul_nonneg (h.nonneg_S y) (sq_nonneg _)
  have hx0 := (Finset.sum_eq_zero_iff_of_nonneg hnn).mp hsum0 x (Finset.mem_univ x)
  rcases mul_eq_zero.mp hx0 with h0 | h1sq
  · exact Or.inl h0
  · exact Or.inr (sub_eq_zero.mp (sq_eq_zero_iff.mp h1sq))

/-- Global `B_d⁻¹ S ≥ 0` positivity system (`Sub-Theorem C1'` input predicate). -/
structure IsGlobalPositivitySystem (d : ℕ) (M : ℝ) (S : (Fin d → ZMod 7) → ℝ) : Prop
    extends IsBoxIdempotentRelaxation d M S where
  global_pos : ∀ x, 0 ≤ invBoxMap d S x
  sq_eq : ∑ x, (invBoxMap d S x) ^ 2 = M
  lovasz_le : M ≤ lovaszThetaC7 ^ d

/-- Every independent set `I` of `C₇^⊠d` induces a `IsGlobalPositivitySystem` at `S = B_d(1_I)`. -/
theorem indVec_isGlobalPositivitySystem {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7))) :
    IsGlobalPositivitySystem d (I.card : ℝ) (boxMap d (indVec I)) where
  nonneg_S := fun x => Finset.sum_nonneg fun q _ => indVec_nonneg I _
  moment_eq := fun _ hk => boxMap_indVec_moment_eq hI hk
  global_pos := fun x => by
    rw [invBoxMap_boxMap]
    exact indVec_nonneg I x
  sq_eq := by
    simp_rw [invBoxMap_boxMap]
    exact indVec_sq_sum I
  lovasz_le := by
    have hcard : (I.card : ℝ) ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) := by
      have h1 : I.card ≤ (strongPowPi C7 d).indepNum := hI.card_le_indepNum
      rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
      exact_mod_cast h1
    exact hcard.trans (alpha_c7_pow_le_lovasz_pow d)

private lemma c7_eq_or_adj_of_boxDiff {a b : ZMod 7} (h : a = b ∨ C7.Adj a b) :
    ∃ q : Fin 2, (a + ((q.val : ZMod 7)) = b + 1) ∨ (b + ((q.val : ZMod 7)) = a + 1) := by
  revert a b h
  decide

private lemma c7_box_common_shift {a b : ZMod 7} (h : a = b ∨ C7.Adj a b) :
    ∃ x : ZMod 7, (∃ q₁ : Fin 2, x - (q₁.val : ZMod 7) = a) ∧
                  (∃ q₂ : Fin 2, x - (q₂.val : ZMod 7) = b) := by
  revert a b h
  decide

/-- **Exact Hölder `{0,1}`-Lock & Independence Equivalence (Zero `sorry`):**
every `IsGlobalPositivitySystem d M S` comes from a true independent set `I` of `C₇^⊠d`
with `S = B_d (1_I)`, `B_d⁻¹ S = 1_I`, and `M = |I|`. -/
theorem isGlobalPositivity_iff_indepSet {d : ℕ} {M : ℝ} {S : (Fin d → ZMod 7) → ℝ} :
    IsGlobalPositivitySystem d M S ↔
      ∃ I : Finset (Fin d → ZMod 7),
        (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)) ∧
        (I.card : ℝ) = M ∧
        S = boxMap d (indVec I) ∧
        invBoxMap d S = indVec I := by
  classical
  constructor
  · intro h
    let σ := invBoxMap d S
    have hsum_σ : ∑ x : Fin d → ZMod 7, σ x = M := by
      have hm1 := h.moment_eq 1 (by decide)
      simp only [pow_one] at hm1
      rw [show (∑ x, σ x) = ((2 : ℝ) ^ d)⁻¹ * ∑ x, S x from invBoxMap_sum d S, hm1,
        ← mul_assoc, inv_mul_cancel₀ (by positivity), one_mul]
    have hle1_σ : ∀ x : Fin d → ZMod 7, σ x ≤ 1 := by
      intro x
      have hB : boxMap d σ x = S x := congrFun (boxMap_invBoxMap d S) x
      have hS_le1 : S x ≤ 1 := by
        rcases h.toIsBoxIdempotentRelaxation.box_zero_or_one x with h0 | h1
        · linarith
        · linarith
      have hσ_le_box : σ x ≤ boxMap d σ x := by
        unfold boxMap
        let q0 : Fin d → Fin 2 := fun _ => 0
        have hbox0 : x - boxVec q0 = x := by
          ext i; simp [boxVec, q0]
        calc σ x = σ (x - boxVec q0) := by rw [hbox0]
          _ ≤ ∑ q : Fin d → Fin 2, σ (x - boxVec q) :=
              Finset.single_le_sum (fun q _ => show 0 ≤ σ (x - boxVec q) from h.global_pos _)
                (Finset.mem_univ q0)
      linarith
    have h01_σ : ∀ x : Fin d → ZMod 7, σ x = 0 ∨ σ x = 1 := by
      intro x
      have hsum0 : ∑ y : Fin d → ZMod 7, σ y * (1 - σ y) = 0 := by
        have hexp : ∀ y, σ y * (1 - σ y) = σ y - (σ y) ^ 2 := fun y => by ring
        have hsq : ∑ y : Fin d → ZMod 7, (σ y) ^ 2 = M := h.sq_eq
        simp_rw [hexp, Finset.sum_sub_distrib, hsum_σ, hsq, sub_self]
      have hnn : ∀ y ∈ (Finset.univ : Finset (Fin d → ZMod 7)), 0 ≤ σ y * (1 - σ y) :=
        fun y _ => mul_nonneg (h.global_pos y) (sub_nonneg.mpr (hle1_σ y))
      have hx0 := (Finset.sum_eq_zero_iff_of_nonneg hnn).mp hsum0 x (Finset.mem_univ x)
      rcases mul_eq_zero.mp hx0 with h0 | h1
      · exact Or.inl h0
      · exact Or.inr (by linarith)
    let I : Finset (Fin d → ZMod 7) := Finset.univ.filter fun x => σ x = 1
    have hσ_eq : σ = indVec I := by
      ext x
      by_cases hx : x ∈ I
      · have h1 : σ x = 1 := (Finset.mem_filter.mp hx).2
        simp [indVec, hx, h1]
      · have hne1 : σ x ≠ 1 := fun h1 => hx (Finset.mem_filter.mpr ⟨Finset.mem_univ x, h1⟩)
        have h0 : σ x = 0 := (h01_σ x).resolve_right hne1
        simp [indVec, hx, h0]
    have hS_eq : S = boxMap d (indVec I) := by
      rw [← hσ_eq]
      exact (boxMap_invBoxMap d S).symm
    have hI_indep : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)) := by
      intro u hu v hv huv hadj
      have hu1 : σ u = 1 := (Finset.mem_filter.mp hu).2
      have hv1 : σ v = 1 := (Finset.mem_filter.mp hv).2
      have hcoord : ∀ i : Fin d, ∃ xi : ZMod 7,
          (∃ q₁ : Fin 2, xi - (q₁.val : ZMod 7) = u i) ∧
          (∃ q₂ : Fin 2, xi - (q₂.val : ZMod 7) = v i) :=
        fun i => c7_box_common_shift (hadj.2 i)
      choose x hx1 hx2 using hcoord
      choose q₁ hq₁ using hx1
      choose q₂ hq₂ using hx2
      have hx_q1 : x - boxVec q₁ = u := funext hq₁
      have hx_q2 : x - boxVec q₂ = v := funext hq₂
      have hq_ne : q₁ ≠ q₂ := by
        intro hqeq
        apply huv
        rw [← hx_q1, ← hx_q2, hqeq]
      have hge2 : (2 : ℝ) ≤ boxMap d σ x := by
        have hsum_pair : σ (x - boxVec q₁) + σ (x - boxVec q₂) ≤ boxMap d σ x := by
          unfold boxMap
          have hsub : ({q₁, q₂} : Finset (Fin d → Fin 2)) ⊆ Finset.univ := Finset.subset_univ _
          have hle := Finset.sum_le_sum_of_subset_of_nonneg hsub
            (fun q _ _ => h.global_pos (x - boxVec q))
          rw [Finset.sum_pair hq_ne] at hle
          exact hle
        rw [hx_q1, hx_q2, hu1, hv1] at hsum_pair
        linarith
      have hBx : boxMap d σ x = S x := congrFun (boxMap_invBoxMap d S) x
      rcases h.toIsBoxIdempotentRelaxation.box_zero_or_one x with h0 | h1 <;> linarith
    have hcard_eq : (I.card : ℝ) = M := by
      rw [← indVec_sum I, ← hσ_eq, hsum_σ]
    exact ⟨I, hI_indep, hcard_eq, hS_eq, hσ_eq⟩
  · rintro ⟨I, hI, rfl, rfl, _⟩
    exact indVec_isGlobalPositivitySystem hI

/-- Explicit Stage 14 cubic Galois counterexample `S₃ = 1_{x + 2y + 3z ≠ 0}` in `(ZMod 7)^3`. -/
noncomputable def s3Box (x : Fin 3 → ZMod 7) : ℝ :=
  if x 0 + 2 * x 1 + 3 * x 2 ≠ 0 then 1 else 0

/-- Exact signed inverse `σ₃ = B₃⁻¹(S₃)` (`-3/4` on `x + 2y + 3z = 4`, `+1/4` elsewhere). -/
noncomputable def s3Sig (x : Fin 3 → ZMod 7) : ℝ :=
  if x 0 + 2 * x 1 + 3 * x 2 = 4 then (-3 : ℝ) / 4 else (1 : ℝ) / 4

private lemma s3_boxMap_fiber_sum_int (s : ZMod 7) :
    (∑ q : Fin 3 → Fin 2,
      (if s - ((q 0).val : ZMod 7) - 2 * ((q 1).val : ZMod 7) - 3 * ((q 2).val : ZMod 7) = 4
       then (-3 : ℤ) else (1 : ℤ))) =
      if s ≠ 0 then (4 : ℤ) else 0 := by
  fin_cases s <;> decide

private lemma s3_boxMap_fiber_sum (s : ZMod 7) :
    (∑ q : Fin 3 → Fin 2,
      (if s - ((q 0).val : ZMod 7) - 2 * ((q 1).val : ZMod 7) - 3 * ((q 2).val : ZMod 7) = 4
       then (-3 : ℝ) / 4 else (1 : ℝ) / 4)) =
      if s ≠ 0 then (1 : ℝ) else 0 := by
  have h := congrArg (fun z : ℤ => (z : ℝ) / 4) (s3_boxMap_fiber_sum_int s)
  have hlhs :
      ((∑ q : Fin 3 → Fin 2,
        if s - ((q 0).val : ZMod 7) - 2 * ((q 1).val : ZMod 7) - 3 * ((q 2).val : ZMod 7) = 4
        then (-3 : ℤ) else (1 : ℤ) : ℤ) : ℝ) / 4 =
      ∑ q : Fin 3 → Fin 2,
        (if s - ((q 0).val : ZMod 7) - 2 * ((q 1).val : ZMod 7) - 3 * ((q 2).val : ZMod 7) = 4
         then (-3 : ℝ) / 4 else (1 : ℝ) / 4) := by
    push_cast
    rw [Finset.sum_div]
    refine Finset.sum_congr rfl fun q _ => ?_
    split_ifs <;> ring
  rw [hlhs] at h
  rw [h]
  split_ifs <;> norm_num

lemma boxMap_s3Sig : boxMap 3 s3Sig = s3Box := by
  ext x
  unfold boxMap s3Sig s3Box
  have h1 : ∀ q : Fin 3 → Fin 2,
      ((x - boxVec q) 0 + 2 * (x - boxVec q) 1 + 3 * (x - boxVec q) 2) =
      (x 0 + 2 * x 1 + 3 * x 2) - ((q 0).val : ZMod 7) - 2 * ((q 1).val : ZMod 7) -
        3 * ((q 2).val : ZMod 7) := fun q => by
    simp only [Pi.sub_apply, boxVec]
    ring
  simp_rw [h1]
  exact s3_boxMap_fiber_sum (x 0 + 2 * x 1 + 3 * x 2)

private lemma s3Box_slice_int (s : ZMod 7) :
    (∑ c : ZMod 7, if s + 3 * c ≠ 0 then (1 : ℤ) else 0) = 6 := by
  fin_cases s <;> decide

private lemma s3Box_sum_eq : ∑ x : Fin 3 → ZMod 7, s3Box x = 294 := by
  let e : (ZMod 7 × ZMod 7 × ZMod 7) ≃ (Fin 3 → ZMod 7) :=
    { toFun := fun ⟨a, b, c⟩ => ![a, b, c]
      invFun := fun x => (x 0, x 1, x 2)
      left_inv := fun ⟨_, _, _⟩ => rfl
      right_inv := fun x => by ext i; fin_cases i <;> rfl }
  rw [← Fintype.sum_equiv e _ _ (fun _ => rfl)]
  have h1d : ∀ s : ZMod 7, (∑ c : ZMod 7, if s + 3 * c ≠ 0 then (1 : ℝ) else 0) = 6 := fun s => by
    have h := congrArg (Int.cast : ℤ → ℝ) (s3Box_slice_int s)
    push_cast at h
    convert h using 1
  have hinner : ∀ a b : ZMod 7,
      (∑ c : ZMod 7, s3Box (e (a, b, c))) = 6 := fun a b => by
    simpa [s3Box, e, add_assoc] using h1d (a + 2 * b)
  simp only [Fintype.sum_prod_type, hinner]
  norm_num

/-- **Exact Separation Between Weak `S`-Moment Relaxations and Global `B_d⁻¹ S ≥ 0` (Zero `sorry`):**
`S₃` satisfies `IsBoxIdempotentRelaxation 3 (147 / 4) s3Box` with `lovaszThetaC7 ^ 3 < 147 / 4`,
yet fails `IsGlobalPositivitySystem 3 (147 / 4) s3Box` because `invBoxMap 3 s3Box (0,2,0) = -3 / 4 < 0`. -/
theorem s3_separates_momentRelaxation_from_globalPositivity :
    IsBoxIdempotentRelaxation 3 ((147 : ℝ) / 4) s3Box ∧
    lovaszThetaC7 ^ 3 < (147 : ℝ) / 4 ∧
    invBoxMap 3 s3Box (fun i => if i = 1 then (2 : ZMod 7) else 0) = (-3 : ℝ) / 4 ∧
    ¬ IsGlobalPositivitySystem 3 ((147 : ℝ) / 4) s3Box := by
  have hrel : IsBoxIdempotentRelaxation 3 ((147 : ℝ) / 4) s3Box := by
    refine ⟨fun x => by unfold s3Box; split_ifs <;> norm_num, fun k hk => ?_⟩
    have hpow : ∀ x : Fin 3 → ZMod 7, (s3Box x) ^ k = s3Box x := fun x => by
      unfold s3Box
      split_ifs
      · exact one_pow k
      · exact zero_pow (by omega)
    simp_rw [hpow, s3Box_sum_eq]
    norm_num
  have hlov : lovaszThetaC7 ^ 3 < (147 : ℝ) / 4 := by
    have h3 : lovaszThetaC7 < (3317667207395 : ℝ) / 1000000000000 := lovaszThetaC7_lt_rational
    have h0 : 0 ≤ lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
    have hpow : lovaszThetaC7 ^ 3 < ((3317667207395 : ℝ) / 1000000000000) ^ 3 :=
      pow_lt_pow_left₀ h3 h0 (by decide)
    linarith [show ((3317667207395 : ℝ) / 1000000000000) ^ 3 < (147 : ℝ) / 4 by norm_num]
  have hinv_eq : invBoxMap 3 s3Box = s3Sig := by
    rw [← boxMap_s3Sig, invBoxMap_boxMap]
  have hneg_pt : invBoxMap 3 s3Box (fun i => if i = 1 then (2 : ZMod 7) else 0) = (-3 : ℝ) / 4 := by
    rw [hinv_eq]
    unfold s3Sig
    have h4 : ((fun i : Fin 3 => if i = 1 then (2 : ZMod 7) else 0) 0 +
        2 * (fun i : Fin 3 => if i = 1 then (2 : ZMod 7) else 0) 1 +
        3 * (fun i : Fin 3 => if i = 1 then (2 : ZMod 7) else 0) 2) = 4 := by decide
    rw [if_pos h4]
  have hnot : ¬ IsGlobalPositivitySystem 3 ((147 : ℝ) / 4) s3Box := by
    intro hglob
    have hge := hglob.global_pos (fun i => if i = 1 then (2 : ZMod 7) else 0)
    rw [hneg_pt] at hge
    norm_num at hge
  exact ⟨hrel, hlov, hneg_pt, hnot⟩

/-! ## Section 3: Complete 5-Class `[GAP-UB2]` Closure & Class-6 `NussbaumConeSystem` / $C^*$ Collapse -/

/-- Submultiplicative, isomorphism-invariant `[GAP-UB2]` functional calibrated to `C₅ = √5` and `< ϑ(C₇)`. -/
structure ValidUB2Functional extends SubmultGraphFunctional where
  iso_invariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W}, (G ≃g H) → val G = val H
  c5_eq_sqrt5 : val (SimpleGraph.cycleGraph 5) = Real.sqrt 5
  beats_c7 : val (SimpleGraph.cycleGraph 7) < lovaszThetaC7

private def strongPow1Iso {V : Type*} (G : SimpleGraph V) : strongPow G 1 ≃g G :=
  (strongPowEquivPi G 1).trans
    { toEquiv :=
        { toFun := fun f => f 0
          invFun := fun v _ => v
          left_inv := fun f => by ext i; rw [Fin.eq_zero i]
          right_inv := fun _ => rfl }
      map_rel_iff' := by
        intro f g
        simp only [strongPowPi_adj, Equiv.coe_fn_mk, ne_eq]
        constructor
        · intro h
          refine ⟨fun heq => h.ne (congrFun heq 0), fun i => ?_⟩
          rw [Fin.eq_zero i]
          exact Or.inr h
        · rintro ⟨hne, h⟩
          rcases h 0 with h0 | h0
          · exact absurd (by ext i; rw [Fin.eq_zero i]; exact h0) hne
          · exact h0 }

private theorem validUB2_pow_le {V : Type} [Fintype V] (F : ValidUB2Functional)
    (G : SimpleGraph V) :
    ∀ d : ℕ, 1 ≤ d → F.val (strongPow G d) ≤ (F.val G) ^ d
  | 0, hd => absurd hd (by decide)
  | 1, _ => by
    rw [F.iso_invariant (strongPow1Iso G), pow_one]
  | d + 2, _ => by
    have ih := validUB2_pow_le F G (d + 1) (by omega)
    have hnn_G : 0 ≤ F.val G := (Nat.cast_nonneg _).trans (F.ge_indepNum G)
    have hiso : F.val (strongPow G (d + 2)) = F.val (strongPow G (d + 1) ⊠ G) :=
      F.iso_invariant ((strongPowAddEquiv G (d + 1) 1).trans (strongProdCongr (.refl) (strongPow1Iso G)))
    rw [hiso, pow_succ]
    exact (F.submult (strongPow G (d + 1)) G).trans (mul_le_mul_of_nonneg_right ih hnn_G)

/-- **`W32.3` Complement-Duality Lock on any `ValidUB2Functional` (Zero `sorry`).** -/
theorem gap_ub2_forces_W32_3 (F : ValidUB2Functional) :
    lovaszThetaC7Compl < F.val (SimpleGraph.cycleGraph 7)ᶜ :=
  complement_duality_bottleneck F.toSubmultGraphFunctional F.beats_c7

/-- **Sub-Theorem A (`ub` Certified Seals & `W32.3`):** -/
theorem subthm_A_ub_seals :
    (∀ (F : TensorClosedCopositiveFamily) (M : Matrix (Fin 7) (Fin 7) ℝ) (t : ℝ),
      (∀ i : Fin 7, M i i ≤ t) →
      (∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0) →
      F.mem 7 (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) →
      lovaszThetaC7 ≤ t) ∧
    (∀ (F : SubmultGraphFunctional),
      F.val (SimpleGraph.cycleGraph 7) < lovaszThetaC7 →
      lovaszThetaC7Compl < F.val (SimpleGraph.cycleGraph 7)ᶜ) :=
  ⟨conic_family_collapse_c7_ge_lovasz, complement_duality_bottleneck⟩

/-- **Sub-Theorem B (`C₅ = √5` Calibration):** -/
theorem subthm_B_c5_calibration :
    shannonCapacity (SimpleGraph.cycleGraph 5) = Real.sqrt 5 :=
  c5_shannonCapacity_eq_sqrt_five

/-! ### Complete 5-Class Impossibility Reductions (Zero `sorry`) -/

/-- Class 1a (`W32.3` Global Dominance Obstruction). -/
theorem gap_ub2_not_le_lovasz (F : ValidUB2Functional) :
    ¬ (∀ {V : Type} [Fintype V] [Nonempty V] (G : SimpleGraph V), F.val G ≤ lovaszTheta G) := by
  intro hle
  exact not_lt_of_ge (no_functional_le_lovasz_beats_c7 F.toSubmultGraphFunctional hle) F.beats_c7

/-- Class 1b (`⊗`-Closed Copositive Conic Obstruction). -/
theorem gap_ub2_not_conic_copositive (F : ValidUB2Functional)
    (K : TensorClosedCopositiveFamily) (M : Matrix (Fin 7) (Fin 7) ℝ)
    (hM_diag : ∀ i : Fin 7, M i i ≤ F.val (SimpleGraph.cycleGraph 7))
    (hM_nonadj : ∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0) :
    ¬ K.mem 7 (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) := by
  intro hmem
  exact not_lt_of_ge
    (conic_family_collapse_c7_ge_lovasz K M (F.val (SimpleGraph.cycleGraph 7)) hM_diag hM_nonadj hmem)
    F.beats_c7

/-- Class 2 (`Haemers Minrank` Obstruction). -/
theorem gap_ub2_strictly_below_minrank (F : ValidUB2Functional)
    {K : Type*} [Field K] (M : Matrix (Fin 7) (Fin 7) K)
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7) M) :
    F.val (SimpleGraph.cycleGraph 7) < (M.rank : ℝ) := by
  have h4r : (4 : ℝ) ≤ (M.rank : ℝ) := by exact_mod_cast haemers_minrank_c7_ge_four M hM
  have hlt : lovaszThetaC7 < 4 := by linarith [lovaszThetaC7_lt_rational]
  exact lt_of_lt_of_le (lt_trans F.beats_c7 hlt) h4r

/-- Class 3a (`Bukh–Cox Fractional Haemers` Obstruction: `F(C₇) < 7/2 = ℋ_f^K(C₇)`). -/
theorem gap_ub2_lt_fracHaemers (F : ValidUB2Functional) (K : Type*) [Field K] :
    F.val (SimpleGraph.cycleGraph 7) < fracHaemers K (SimpleGraph.cycleGraph 7) := by
  rw [fracHaemers_c7]
  have hlt : lovaszThetaC7 < (7 : ℝ) / 2 := by linarith [lovaszThetaC7_lt_rational]
  exact lt_trans F.beats_c7 hlt

/-- Class 3b (`Projective Rank` Obstruction: `F(C₇) < d / r` for any `(d, r)`-rep of `C₇ᶜ`). -/
theorem gap_ub2_lt_projRank (F : ValidUB2Functional) {d r : ℕ}
    (rep : ProjRep (SimpleGraph.cycleGraph 7) d r) :
    F.val (SimpleGraph.cycleGraph 7) < (d : ℝ) / (r : ℝ) := by
  have h72 : (7 : ℝ) / 2 ≤ (d : ℝ) / (r : ℝ) := projRank_c7_ge_seven_halves rep
  have hlt : lovaszThetaC7 < (7 : ℝ) / 2 := by linarith [lovaszThetaC7_lt_rational]
  exact lt_of_lt_of_le (lt_trans F.beats_c7 hlt) h72

/-- Class 4a (`√5` Irrationality Filter). -/
theorem gap_ub2_c5_irrational (F : ValidUB2Functional) (q : ℚ) :
    F.val (SimpleGraph.cycleGraph 5) ≠ (q : ℝ) := by
  rw [F.c5_eq_sqrt5]
  intro hq
  have hq_sq : q ^ 2 = 5 := by exact_mod_cast (by rw [← hq, Real.sq_sqrt (by norm_num)] : ((q : ℝ)) ^ 2 = 5)
  have hnum_den : (q.num) ^ 2 = 5 * (q.den : ℤ) ^ 2 := by
    have hden_ne : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
    have h1 : (q.num : ℚ) = q * (q.den : ℚ) := (div_eq_iff hden_ne).mp q.num_div_den
    have h2 : (q.num : ℚ) ^ 2 = 5 * (q.den : ℚ) ^ 2 := by
      calc (q.num : ℚ) ^ 2 = (q * (q.den : ℚ)) ^ 2 := by rw [h1]
        _ = q ^ 2 * (q.den : ℚ) ^ 2 := by ring
        _ = 5 * (q.den : ℚ) ^ 2 := by rw [hq_sq]
    exact_mod_cast h2
  have hz5 : ∀ x : ZMod 5, x ^ 2 = 0 → x = 0 := by decide
  have hmod5 : ((q.num : ZMod 5)) ^ 2 = 0 := by
    have h := congrArg (Int.cast : ℤ → ZMod 5) hnum_den
    push_cast at h
    rwa [show (5 : ZMod 5) = 0 from rfl, zero_mul] at h
  have h5_num : 5 ∣ q.num.natAbs :=
    Int.ofNat_dvd_left.mp ((ZMod.intCast_zmod_eq_zero_iff_dvd q.num 5).mp (hz5 _ hmod5))
  rcases h5_num with ⟨k, hk⟩
  have hden5 : (5 : ℤ) ∣ (q.den : ℤ) ^ 2 := by
    have hnum_eq : q.num ^ 2 = 25 * (k : ℤ) ^ 2 := by
      have habs : (q.num.natAbs : ℤ) ^ 2 = q.num ^ 2 := Int.natAbs_sq q.num
      rw [← habs, hk]; push_cast; ring
    exact ⟨(k : ℤ) ^ 2, by linarith⟩
  have hmod_den : ((q.den : ZMod 5)) ^ 2 = 0 := by
    rcases hden5 with ⟨t, ht⟩
    have h := congrArg (Int.cast : ℤ → ZMod 5) ht
    push_cast at h
    rwa [show (5 : ZMod 5) = 0 from rfl, zero_mul] at h
  have h5_den : 5 ∣ q.den := (ZMod.natCast_eq_zero_iff q.den 5).mp (hz5 _ hmod_den)
  have hgcd : 5 ∣ Nat.gcd q.num.natAbs q.den := Nat.dvd_gcd ⟨k, hk⟩ h5_den
  rw [q.reduced] at hgcd
  omega

/-- Class 4b (`C₅^⊠2` Odd-Cycle Subtraction Counterexample). -/
theorem gap_ub2_odd_cycle_credit_unsound :
    let c : ℝ := (5 : ℝ) / 2 - Real.sqrt 5
    0 < c ∧ ((5 : ℝ) / 2) ^ 2 - 5 * c < 5 := by
  dsimp only
  have hs : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hlt : Real.sqrt 5 < (5 : ℝ) / 2 := by nlinarith [Real.sqrt_nonneg 5]
  refine ⟨by linarith, ?_⟩
  nlinarith [Real.sqrt_nonneg 5]

/-- Class 5a (`Schrijver Barrier B5` Separation: `F(C₇^⊠d) < ϑ'(C₇^⊠d) = ϑ(C₇)^d` for all `d ≥ 1`). -/
theorem gap_ub2_lt_schrijverTheta_pow (F : ValidUB2Functional) {d : ℕ} (hd : 1 ≤ d) :
    F.val (strongPow (SimpleGraph.cycleGraph 7) d) <
      schrijverTheta (strongPow (SimpleGraph.cycleGraph 7) d) := by
  rw [c7_pow_schrijverTheta_eq d]
  have hnn : 0 ≤ F.val (SimpleGraph.cycleGraph 7) :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum _)
  have hpow_le := validUB2_pow_le F (SimpleGraph.cycleGraph 7) d hd
  have hpow_lt : (F.val (SimpleGraph.cycleGraph 7)) ^ d < lovaszThetaC7 ^ d :=
    pow_lt_pow_left₀ F.beats_c7 hnn (by omega)
  exact lt_of_le_of_lt hpow_le hpow_lt

/-- Class 5b (`Vrana` Polar-Corner Complement Threshold: `7 / ϑ(C₇) < F(C₇ᶜ)`). -/
theorem gap_ub2_below_lovasz_forces_complement_gt (F : ValidUB2Functional) :
    7 / lovaszThetaC7 < F.val (SimpleGraph.cycleGraph 7)ᶜ := by
  have h := gap_ub2_forces_W32_3 F
  have hpos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hcomp_eq : lovaszThetaC7Compl = 7 / lovaszThetaC7 :=
    eq_div_of_mul_eq hpos.ne' (by rw [mul_comm]; exact lovaszThetaC7_mul_compl)
  rwa [← hcomp_eq]

/-! ### Class-6 `NussbaumConeSystem`, Theorem A1 (`vertex_transitive_nussbaum_collapse`) & Theorem B3 -/

/-- Homogeneous degree-1, coordinatewise order-preserving, `Aut(G)`-equivariant cone map on `ℝ^V_{≥0}`. -/
structure ConeOrderHomogMap where
  map : ∀ {V : Type} [Fintype V], SimpleGraph V → (V → ℝ) → (V → ℝ)
  maps_nonneg : ∀ {V : Type} [Fintype V] (G : SimpleGraph V) (x : V → ℝ),
    (∀ v, 0 ≤ x v) → ∀ v, 0 ≤ map G x v
  homog : ∀ {V : Type} [Fintype V] (G : SimpleGraph V) (c : ℝ) (x : V → ℝ),
    0 ≤ c → (∀ v, 0 ≤ x v) → map G (fun v => c * x v) = fun v => c * map G x v
  monotone : ∀ {V : Type} [Fintype V] (G : SimpleGraph V) (x y : V → ℝ),
    (∀ v, 0 ≤ x v) → (∀ v, x v ≤ y v) → ∀ v, map G x v ≤ map G y v
  iso_equivariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (x : V → ℝ),
    (∀ v, 0 ≤ x v) → ∀ v, map H (fun w => x (e.symm w)) (e v) = map G x v
  pos_bound : ∀ {V : Type} [Fintype V] (G : SimpleGraph V),
    ∃ lam : ℝ, 0 ≤ lam ∧ ∃ x : V → ℝ, (∀ v, 0 < x v) ∧ ∀ v, map G x v ≤ lam * x v

/-- Collatz–Wielandt cone spectral radius `r_CW(T_G) := inf {lam ≥ 0 | ∃ x > 0, T_G(x) ≤ lam x}`. -/
noncomputable def coneRadius (T : ConeOrderHomogMap) {V : Type} [Fintype V]
    (G : SimpleGraph V) : ℝ :=
  sInf {lam : ℝ | 0 ≤ lam ∧ ∃ x : V → ℝ, (∀ v, 0 < x v) ∧ ∀ v, T.map G x v ≤ lam * x v}

theorem coneRadius_nonneg (T : ConeOrderHomogMap) {V : Type} [Fintype V] (G : SimpleGraph V) :
    0 ≤ coneRadius T G := by
  refine le_csInf (T.pos_bound G) ?_
  rintro lam ⟨hlam, _⟩
  exact hlam

theorem coneRadius_iso_invariant (T : ConeOrderHomogMap) {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) :
    coneRadius T G = coneRadius T H := by
  have hset :
      {lam : ℝ | 0 ≤ lam ∧ ∃ x : V → ℝ, (∀ v, 0 < x v) ∧ ∀ v, T.map G x v ≤ lam * x v} =
      {lam : ℝ | 0 ≤ lam ∧ ∃ y : W → ℝ, (∀ w, 0 < y w) ∧ ∀ w, T.map H y w ≤ lam * y w} := by
    ext lam
    simp only [Set.mem_setOf_eq]
    refine and_congr_right fun _ => ⟨?_, ?_⟩
    · rintro ⟨x, hxpos, hxle⟩
      refine ⟨fun w => x (e.symm w), fun w => hxpos _, fun w => ?_⟩
      have heq : T.map H (fun w' => x (e.symm w')) (e (e.symm w)) = T.map G x (e.symm w) :=
        T.iso_equivariant e x (fun v => (hxpos v).le) (e.symm w)
      rw [e.apply_symm_apply] at heq
      rw [heq]
      exact hxle (e.symm w)
    · rintro ⟨y, hypos, hyle⟩
      refine ⟨fun v => y (e v), fun v => hypos _, fun v => ?_⟩
      have heq : T.map G (fun v' => y (e v')) (e.symm (e v)) = T.map H y (e v) :=
        T.iso_equivariant e.symm y (fun w => (hypos w).le) (e v)
      rw [e.symm_apply_apply] at heq
      rw [heq]
      exact hyle (e v)
  rw [coneRadius, coneRadius, hset]

/-- **Theorem A1 (`ub-class6` Vertex-Transitive Nussbaum Collapse — Zero `sorry`):**
For ANY `Aut(G)`-equivariant, degree-1 homogeneous, order-preserving cone operator `T_G` on any
nonempty vertex-transitive graph `G`, `r_CW(T_G) = (T_G(1_V))_{v₀}` for every `v₀ : V`, and the
iterates `T_G^[k](1_V)` evaluate identically to `(T_G(1_V) v₀)^k`. -/
theorem vertex_transitive_nussbaum_collapse (T : ConeOrderHomogMap) {V : Type} [Fintype V]
    [Nonempty V] {G : SimpleGraph V} (hvt : IsVertexTransitive G) (v₀ : V) :
    coneRadius T G = T.map G (fun _ => 1) v₀ ∧
    ∀ k : ℕ, ∀ v : V, (T.map G)^[k] (fun _ => 1) v = (T.map G (fun _ => 1) v₀) ^ k := by
  have hunif : ∀ v : V, T.map G (fun _ => 1) v = T.map G (fun _ => 1) v₀ := by
    intro v
    obtain ⟨e, he⟩ := hvt v₀ v
    have heq := T.iso_equivariant e (fun _ => (1 : ℝ)) (fun _ => zero_le_one) v₀
    rw [he] at heq
    exact heq
  have h1_nonneg : 0 ≤ T.map G (fun _ => 1) v₀ :=
    T.maps_nonneg G (fun _ => 1) (fun _ => zero_le_one) v₀
  have hle : coneRadius T G ≤ T.map G (fun _ => 1) v₀ := by
    refine csInf_le ⟨0, fun _ h => h.1⟩ ⟨h1_nonneg, fun _ => 1, fun _ => zero_lt_one, fun v => ?_⟩
    rw [hunif v, mul_one]
  have hge : T.map G (fun _ => 1) v₀ ≤ coneRadius T G := by
    refine le_csInf (T.pos_bound G) ?_
    rintro lam ⟨hlam, x, hxpos, hxle⟩
    obtain ⟨vmin, _, hmin⟩ := Finset.exists_min_image Finset.univ x Finset.univ_nonempty
    let m : ℝ := x vmin
    have hm_pos : 0 < m := hxpos vmin
    have hm_le : ∀ v : V, m * 1 ≤ x v := fun v => by simpa [m] using hmin v (Finset.mem_univ v)
    have hstep1 : m * T.map G (fun _ => 1) v₀ = T.map G (fun _ => m * 1) vmin := by
      have hhom := congrFun (T.homog G m (fun _ => 1) hm_pos.le (fun _ => zero_le_one)) vmin
      rw [hhom, hunif vmin]
    have hstep2 : T.map G (fun _ => m * 1) vmin ≤ T.map G x vmin :=
      T.monotone G (fun _ => m * 1) x (fun _ => mul_nonneg hm_pos.le zero_le_one) hm_le vmin
    have hstep3 : T.map G x vmin ≤ lam * m := hxle vmin
    have hmul_le : m * T.map G (fun _ => 1) v₀ ≤ m * lam := by linarith
    exact (mul_le_mul_iff_right₀ hm_pos).mp hmul_le
  have hiter : ∀ k : ℕ, ∀ v : V,
      (T.map G)^[k] (fun _ => 1) v = (T.map G (fun _ => 1) v₀) ^ k := by
    intro k
    induction k with
    | zero => intro v; simp
    | succ k ih =>
      intro v
      rw [Function.iterate_succ_apply']
      have hfun : (T.map G)^[k] (fun _ => 1) = fun _ => (T.map G (fun _ => 1) v₀) ^ k :=
        funext ih
      rw [hfun]
      have hhom := congrFun
        (T.homog G ((T.map G (fun _ => 1) v₀) ^ k) (fun _ => 1)
          (pow_nonneg h1_nonneg k) (fun _ => zero_le_one)) v
      have heq1 : (fun _ : V => (T.map G (fun _ => 1) v₀) ^ k * 1) =
          fun _ => (T.map G (fun _ => 1) v₀) ^ k := funext fun _ => mul_one _
      rw [← heq1, hhom, hunif v, pow_succ]
  exact ⟨le_antisymm hle hge, hiter⟩

/-- Full Class-6 `NussbaumConeSystem` extending `ConeOrderHomogMap` with independence lower bound
and tensor sub-equivariance (`T_{G ⊠ H}(x ⊗ y) ≤ T_G(x) ⊗ T_H(y)`). -/
structure NussbaumConeSystem extends ConeOrderHomogMap where
  indep_lower : ∀ {V : Type} [Fintype V] (G : SimpleGraph V) (I : Finset V),
    G.IsIndepSet (I : Set V) → I.Nonempty →
    ∃ u : V → ℝ, (∀ v, 0 ≤ u v) ∧ (∃ v, 0 < u v) ∧ ∀ v, (I.card : ℝ) * u v ≤ map G u v
  tensor_sub : ∀ {V W : Type} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W)
    (x : V → ℝ) (y : W → ℝ), (∀ v, 0 ≤ x v) → (∀ w, 0 ≤ y w) →
    ∀ (v : V) (w : W), map (G ⊠ H) (fun p => x p.1 * y p.2) (v, w) ≤ map G x v * map H y w

theorem NussbaumConeSystem.coneRadius_ge_indepNum (T : NussbaumConeSystem)
    {V : Type} [Fintype V] (G : SimpleGraph V) :
    (G.indepNum : ℝ) ≤ coneRadius T.toConeOrderHomogMap G := by
  obtain ⟨I, hI_indep, hI_card⟩ := G.exists_isNIndepSet_indepNum
  rw [← hI_card]
  by_cases hne : I.Nonempty
  · obtain ⟨u, hu_nn, ⟨vpos, hvpos⟩, hle_I⟩ := T.indep_lower G I hI_indep hne
    refine le_csInf (T.pos_bound G) ?_
    rintro lam ⟨_, x, hxpos, hxle⟩
    haveI : Nonempty V := ⟨vpos⟩
    obtain ⟨v₀, _, hmax⟩ := Finset.exists_max_image Finset.univ (fun v => u v / x v) Finset.univ_nonempty
    let c : ℝ := u v₀ / x v₀
    have hc_pos : 0 < c := by
      have hpos_vpos : 0 < u vpos / x vpos := div_pos hvpos (hxpos vpos)
      exact lt_of_lt_of_le hpos_vpos (hmax vpos (Finset.mem_univ vpos))
    have hu_le : ∀ v : V, u v ≤ c * x v := fun v =>
      (div_le_iff₀ (hxpos v)).mp (hmax v (Finset.mem_univ v))
    have hu_v0 : u v₀ = c * x v₀ := (div_mul_cancel₀ (u v₀) (hxpos v₀).ne').symm
    have h1 : (I.card : ℝ) * (c * x v₀) ≤ T.map G u v₀ := by
      rw [← hu_v0]; exact hle_I v₀
    have h2 : T.map G u v₀ ≤ c * T.map G x v₀ := by
      calc T.map G u v₀ ≤ T.map G (fun v => c * x v) v₀ := T.monotone G u _ hu_nn hu_le v₀
        _ = c * T.map G x v₀ := congrFun (T.homog G c x hc_pos.le (fun v => (hxpos v).le)) v₀
    have h3 : c * T.map G x v₀ ≤ c * (lam * x v₀) := mul_le_mul_of_nonneg_left (hxle v₀) hc_pos.le
    have hcx_pos : 0 < c * x v₀ := mul_pos hc_pos (hxpos v₀)
    have hfin : (I.card : ℝ) * (c * x v₀) ≤ lam * (c * x v₀) := by linarith
    exact (mul_le_mul_iff_left₀ hcx_pos).mp hfin
  · rw [Finset.not_nonempty_iff_eq_empty.mp hne, Finset.card_empty, Nat.cast_zero]
    exact coneRadius_nonneg T.toConeOrderHomogMap G

theorem NussbaumConeSystem.coneRadius_submult (T : NussbaumConeSystem)
    {V W : Type} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W) :
    coneRadius T.toConeOrderHomogMap (G ⊠ H) ≤
      coneRadius T.toConeOrderHomogMap G * coneRadius T.toConeOrderHomogMap H := by
  let S_G := {lam : ℝ | 0 ≤ lam ∧ ∃ x : V → ℝ, (∀ v, 0 < x v) ∧ ∀ v, T.map G x v ≤ lam * x v}
  let S_H := {mu : ℝ | 0 ≤ mu ∧ ∃ y : W → ℝ, (∀ w, 0 < y w) ∧ ∀ w, T.map H y w ≤ mu * y w}
  have hprod_le : ∀ lam ∈ S_G, ∀ mu ∈ S_H, coneRadius T.toConeOrderHomogMap (G ⊠ H) ≤ lam * mu := by
    rintro lam ⟨hlam, x, hxpos, hxle⟩ mu ⟨hmu, y, hypos, hyle⟩
    refine csInf_le ⟨0, fun _ h => h.1⟩ ⟨mul_nonneg hlam hmu, fun p => x p.1 * y p.2,
      fun ⟨v, w⟩ => mul_pos (hxpos v) (hypos w), fun ⟨v, w⟩ => ?_⟩
    calc T.map (G ⊠ H) (fun p => x p.1 * y p.2) (v, w)
        ≤ T.map G x v * T.map H y w :=
          T.tensor_sub G H x y (fun v => (hxpos v).le) (fun w => (hypos w).le) v w
      _ ≤ (lam * x v) * (mu * y w) :=
          mul_le_mul (hxle v) (hyle w)
            (T.maps_nonneg H y (fun w => (hypos w).le) w) (mul_nonneg hlam (hxpos v).le)
      _ = (lam * mu) * (x v * y w) := by ring
  have hrG_nonneg : 0 ≤ coneRadius T.toConeOrderHomogMap G :=
    coneRadius_nonneg T.toConeOrderHomogMap G
  have hstep1 : ∀ mu ∈ S_H, coneRadius T.toConeOrderHomogMap (G ⊠ H) ≤
      coneRadius T.toConeOrderHomogMap G * mu := by
    intro mu hmu_mem
    have hmu : 0 ≤ mu := hmu_mem.1
    by_cases hmu0 : mu = 0
    · subst hmu0
      obtain ⟨lam, hlam_mem⟩ := T.pos_bound G
      have h0 := hprod_le lam hlam_mem 0 hmu_mem
      simpa using h0
    · have hmu_pos : 0 < mu := lt_of_le_of_ne hmu (Ne.symm hmu0)
      rw [← div_le_iff₀ hmu_pos]
      refine le_csInf (T.pos_bound G) fun lam hlam_mem => ?_
      rw [div_le_iff₀ hmu_pos]
      exact hprod_le lam hlam_mem mu hmu_mem
  by_cases hG0 : coneRadius T.toConeOrderHomogMap G = 0
  · rw [hG0, zero_mul]
    obtain ⟨mu, hmu_mem⟩ := T.pos_bound H
    have h1 := hstep1 mu hmu_mem
    rwa [hG0, zero_mul] at h1
  · have hG_pos : 0 < coneRadius T.toConeOrderHomogMap G :=
      lt_of_le_of_ne hrG_nonneg (Ne.symm hG0)
    rw [mul_comm (coneRadius T.toConeOrderHomogMap G), ← div_le_iff₀ hG_pos]
    refine le_csInf (T.pos_bound H) fun mu hmu_mem => ?_
    rw [div_le_iff₀ hG_pos, mul_comm]
    exact hstep1 mu hmu_mem

/-- Convert any calibrated `NussbaumConeSystem` into a `ValidUB2Functional` (Zero `sorry`). -/
noncomputable def NussbaumConeSystem.toValidUB2Functional (T : NussbaumConeSystem)
    (hc5 : coneRadius T.toConeOrderHomogMap (SimpleGraph.cycleGraph 5) = Real.sqrt 5)
    (hc7 : coneRadius T.toConeOrderHomogMap (SimpleGraph.cycleGraph 7) < lovaszThetaC7) :
    ValidUB2Functional where
  val G := coneRadius T.toConeOrderHomogMap G
  ge_indepNum G := T.coneRadius_ge_indepNum G
  submult G H := T.coneRadius_submult G H
  iso_invariant e := coneRadius_iso_invariant T.toConeOrderHomogMap e
  c5_eq_sqrt5 := hc5
  beats_c7 := hc7

/-- **Nonlinearity Witness (Zero `sorry`):** any non-additive `ConeOrderHomogMap` cannot be a matrix. -/
theorem nonlinearity_witness_not_matrix (T : ConeOrderHomogMap) {V : Type} [Fintype V]
    (G : SimpleGraph V) (x y : V → ℝ)
    (hx : ∀ v, 0 ≤ x v) (hy : ∀ v, 0 ≤ y v)
    (hne : T.map G (fun v => x v + y v) ≠ fun v => T.map G x v + T.map G y v) :
    ¬ ∃ M : Matrix V V ℝ, ∀ z : V → ℝ, (∀ v, 0 ≤ z v) → T.map G z = M.mulVec z := by
  rintro ⟨M, hM⟩
  apply hne
  rw [hM _ (fun v => add_nonneg (hx v) (hy v)), hM x hx, hM y hy]
  change M.mulVec (x + y) = M.mulVec x + M.mulVec y
  exact Matrix.mulVec_add M x y

/-- **Theorem B3 (`ub-class6` GNS / Hilbert Projection Collapse — Zero `sorry`):**
In ANY real inner product space `E` (including any GNS Hilbert space of any $C^*$-algebra / $II_1$ factor),
any vectors `y : V → E` satisfying `⟨ξ, y_v⟩ = ‖y_v‖²` (e.g. `y_v = P_v ξ` for projections `P_v`)
and orthogonal on edges `G.Adj u v` obey `∑ v, ‖y_v‖² ≤ lovaszTheta G * ‖ξ‖²`. -/
theorem cstar_gns_projection_le_lovaszTheta_scaled {V E : Type*} [Fintype V] [Nonempty V]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (G : SimpleGraph V) (y : V → E) (ξ : E)
    (hproj : ∀ v, inner ℝ ξ (y v) = ‖y v‖ ^ 2)
    (horth : ∀ u v, G.Adj u v → inner ℝ (y u) (y v) = 0) :
    ∑ v : V, ‖y v‖ ^ 2 ≤ lovaszTheta G * ‖ξ‖ ^ 2 := by
  classical
  let t : ℝ := ∑ v : V, ‖y v‖ ^ 2
  change t ≤ lovaszTheta G * ‖ξ‖ ^ 2
  have ht_nonneg : 0 ≤ t := Finset.sum_nonneg fun v _ => sq_nonneg _
  rcases eq_or_lt_of_le ht_nonneg with ht0 | ht_pos
  · rw [← ht0]
    have hlov_nn : 0 ≤ lovaszTheta G := by
      let X : Matrix V V ℝ := (Fintype.card V : ℝ)⁻¹ • (1 : Matrix V V ℝ)
      have hcard : (0 : ℝ) < (Fintype.card V : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
      have hle := le_lovaszTheta_of_primal (G := G) X
        (Matrix.PosSemidef.one.smul (inv_nonneg.mpr hcard.le))
        (by simp [X, Matrix.trace_smul])
        (fun i j hij => by simp [X, hij.ne])
      have hsum_eq : ∑ i : V, ∑ j : V, X i j = 1 := by
        have hrow : ∀ i : V, ∑ j : V, X i j = (Fintype.card V : ℝ)⁻¹ := fun i => by
          simp only [X, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
          rw [Finset.sum_eq_single i]
          · simp
          · intro j _ hji; simp [hji.symm]
          · intro hi; exact absurd (Finset.mem_univ i) hi
        simp_rw [hrow, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_inv_cancel₀ hcard.ne']
      linarith
    exact mul_nonneg hlov_nn (sq_nonneg _)
  · let X : Matrix V V ℝ := Matrix.of fun u v => t⁻¹ * inner ℝ (y u) (y v)
    have hX_psd : X.PosSemidef := by
      have hX_eq : X = t⁻¹ • Matrix.of (fun u v => inner ℝ (y u) (y v)) := by
        ext u v; simp [X]
      rw [hX_eq]
      exact (posSemidef_gram_inner y).smul (inv_nonneg.mpr ht_pos.le)
    have hX_tr : X.trace = 1 := by
      simp only [Matrix.trace, Matrix.diag, X, Matrix.of_apply, ← Finset.mul_sum]
      have hdiag : ∑ v : V, inner ℝ (y v) (y v) = t :=
        Finset.sum_congr rfl fun v _ => real_inner_self_eq_norm_sq (y v)
      rw [hdiag, inv_mul_cancel₀ ht_pos.ne']
    have hX_adj : ∀ u v, G.Adj u v → X u v = 0 := fun u v hadj => by
      simp only [X, Matrix.of_apply]
      rw [horth u v hadj, mul_zero]
    have hprimal : ∑ u : V, ∑ v : V, X u v ≤ lovaszTheta G :=
      le_lovaszTheta_of_primal X hX_psd hX_tr hX_adj
    have hsum_X : ∑ u : V, ∑ v : V, X u v = t⁻¹ * ‖∑ v : V, y v‖ ^ 2 := by
      simp only [X, Matrix.of_apply, ← Finset.mul_sum]
      congr 1
      rw [← real_inner_self_eq_norm_sq (∑ v : V, y v)]
      simp_rw [sum_inner, inner_sum]
    have hcs : t ^ 2 ≤ ‖ξ‖ ^ 2 * ‖∑ v : V, y v‖ ^ 2 := by
      have hid : t = inner ℝ ξ (∑ v : V, y v) := by
        rw [inner_sum]
        exact (Finset.sum_congr rfl fun v _ => hproj v).symm
      have hnorm : |t| ≤ ‖ξ‖ * ‖∑ v : V, y v‖ := by
        rw [hid]; exact abs_real_inner_le_norm ξ (∑ v : V, y v)
      have hsq_cs : t ^ 2 ≤ (‖ξ‖ * ‖∑ v : V, y v‖) ^ 2 := by
        have habs_sq : (|t|) ^ 2 ≤ (‖ξ‖ * ‖∑ v : V, y v‖) ^ 2 :=
          pow_le_pow_left₀ (abs_nonneg t) hnorm 2
        simpa [sq_abs] using habs_sq
      linarith [show (‖ξ‖ * ‖∑ v : V, y v‖) ^ 2 = ‖ξ‖ ^ 2 * ‖∑ v : V, y v‖ ^ 2 by ring]
    rw [hsum_X] at hprimal
    have hmul_t : ‖∑ v : V, y v‖ ^ 2 ≤ lovaszTheta G * t := by
      have h1 := mul_le_mul_of_nonneg_left hprimal ht_pos.le
      rw [← mul_assoc, mul_inv_cancel₀ ht_pos.ne', one_mul] at h1
      linarith
    have hsq_fin : t ^ 2 ≤ (lovaszTheta G * ‖ξ‖ ^ 2) * t := by
      calc t ^ 2 ≤ ‖ξ‖ ^ 2 * ‖∑ v : V, y v‖ ^ 2 := hcs
        _ ≤ ‖ξ‖ ^ 2 * (lovaszTheta G * t) := mul_le_mul_of_nonneg_left hmul_t (sq_nonneg _)
        _ = (lovaszTheta G * ‖ξ‖ ^ 2) * t := by ring
    exact (mul_le_mul_iff_left₀ ht_pos).mp (by simpa [sq] using hsq_fin)

/-- Unit-vector specialization matching `pos2_ub_class6.md` §2.2 (`‖ξ‖ = 1`). -/
theorem cstar_gns_projection_le_lovaszTheta {V E : Type*} [Fintype V] [Nonempty V]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (G : SimpleGraph V) (y : V → E) (ξ : E) (hξ : ‖ξ‖ = 1)
    (hproj : ∀ v, inner ℝ ξ (y v) = ‖y v‖ ^ 2)
    (horth : ∀ u v, G.Adj u v → inner ℝ (y u) (y v) = 0) :
    (∑ v : V, ‖y v‖ ^ 2) ≤ lovaszTheta G := by
  simpa [hξ] using cstar_gns_projection_le_lovaszTheta_scaled G y ξ hproj horth

/-- Operator-projection corollary for self-adjoint idempotent projections `P : V → (E →ₗ[ℝ] E)`
orthogonal on edges `G.Adj u v` (`Zero sorry`). -/
theorem opProj_sum_inner_le_lovaszTheta {V E : Type*} [Fintype V] [Nonempty V]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (G : SimpleGraph V) (P : V → (E →ₗ[ℝ] E))
    (hidem : ∀ v (x : E), P v (P v x) = P v x)
    (hsymm : ∀ v (x y : E), inner ℝ (P v x) y = inner ℝ x (P v y))
    (horth : ∀ u v, G.Adj u v → ∀ x : E, P u (P v x) = 0)
    (ξ : E) :
    ∑ v : V, inner ℝ ξ (P v ξ) ≤ lovaszTheta G * ‖ξ‖ ^ 2 := by
  have hsq : ∀ v : V, inner ℝ ξ (P v ξ) = ‖P v ξ‖ ^ 2 := fun v => by
    calc inner ℝ ξ (P v ξ) = inner ℝ ξ (P v (P v ξ)) := by rw [hidem]
      _ = inner ℝ (P v ξ) (P v ξ) := (hsymm v ξ (P v ξ)).symm
      _ = ‖P v ξ‖ ^ 2 := real_inner_self_eq_norm_sq (P v ξ)
  simp_rw [hsq]
  exact cstar_gns_projection_le_lovaszTheta_scaled G (fun v => P v ξ) ξ
    hsq
    (fun u v hadj => by rw [hsymm u ξ (P v ξ), horth u v hadj ξ, inner_zero_right])

/-! ## Section 4: Isolated Open `Sub-Theorem C1'`, `Sub-Theorem C2'` & Target Reductions -/

/-- **Sub-Theorem C1' (`ub-global` Single Open `sorry`):**
Non-`O(d)`-moment global `B_d⁻¹ S ≥ 0` inequality bounding any `IsGlobalPositivitySystem d M S`
at sufficiently large `d ≥ d₀` exponentially below `ϑ(C₇)^d`. -/
theorem subthm_C1_prime_global_positivity :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, ∀ d : ℕ, d₀ ≤ d →
      ∀ (M : ℝ) (S : (Fin d → ZMod 7) → ℝ),
        IsGlobalPositivitySystem d M S → M ≤ (lovaszThetaC7 * Real.exp (-η₀)) ^ d := by
  sorry

/-- **Main Lemma `M_UB1` (Zero `sorry` modulo `C1'`):** -/
theorem main_lemma_M_UB1_of_globalPositivity :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, 1 ≤ d₀ ∧
      ∀ d : ℕ, d₀ ≤ d →
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤
          lovaszThetaC7 * Real.exp (-η₀) := by
  rcases subthm_C1_prime_global_positivity with ⟨η₀, hη₀, d₀, hbound⟩
  refine ⟨η₀, hη₀, max d₀ 1, le_max_right _ _, fun d hd => ?_⟩
  have hd_pos : 0 < d := lt_of_lt_of_le Nat.zero_lt_one (le_trans (le_max_right _ _) hd)
  obtain ⟨I, hI_indep, hI_card⟩ := (strongPowPi C7 d).exists_isNIndepSet_indepNum
  have hsys := indVec_isGlobalPositivitySystem hI_indep
  have hM := hbound d (le_trans (le_max_left _ _) hd) (I.card : ℝ) (boxMap d (indVec I)) hsys
  have hcard_eq : (I.card : ℝ) = ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) := by
    rw [hI_card, cycleGraph7_strongPowPi_indepNum_eq d, ← strongPow_indepNum_eq_pi]
  rw [hcard_eq] at hM
  have hbase_pos : 0 ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    mul_nonneg (by linarith [lovaszThetaC7_gt_three]) (Real.exp_pos _).le
  rw [one_div,
    Real.rpow_inv_le_iff_of_pos (Nat.cast_nonneg _) hbase_pos (Nat.cast_pos.mpr hd_pos),
    Real.rpow_natCast]
  exact hM

/-- **Target `T_UB1` (Zero `sorry` modulo `subthm_C1_prime_global_positivity`):** -/
theorem target_UB_of_globalPositivity :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  rcases main_lemma_M_UB1_of_globalPositivity with ⟨η₀, hη₀, d₀, _, hle⟩
  have htend := shannonCapacity_tendsto (SimpleGraph.cycleGraph 7)
  have hlim : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    le_of_tendsto htend (Filter.eventually_atTop.mpr ⟨d₀, hle⟩)
  have hexp : Real.exp (-η₀) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hth_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hstrict : lovaszThetaC7 * Real.exp (-η₀) < lovaszThetaC7 := by
    simpa [mul_one] using mul_lt_mul_of_pos_left hexp hth_pos
  exact lt_of_le_of_lt hlim hstrict

/-- **Sub-Theorem C2' (`ub-class6` Single Open `sorry`):**
Existence of a Class-6 `ValidUB2Functional` (e.g., via a non-monotone / non-$C^*$ operator outside
Classes 1–5 and outside Theorems A1 & B3) calibrated to `C₅ = √5` and beating `ϑ(C₇)`. -/
theorem subthm_C2_prime_class6_exists : Nonempty ValidUB2Functional := by
  sorry

/-- **Target `T_UB2` (Zero `sorry` modulo `subthm_C2_prime_class6_exists`):** -/
theorem target_UB_of_class6 (F : ValidUB2Functional) :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  have hnn : 0 ≤ F.val (SimpleGraph.cycleGraph 7) :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum _)
  have hcap : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ F.val (SimpleGraph.cycleGraph 7) :=
    shannonCapacity_le (SimpleGraph.cycleGraph 7) hnn fun d hd =>
      (F.ge_indepNum _).trans (validUB2_pow_le F (SimpleGraph.cycleGraph 7) d hd)
  exact lt_of_le_of_lt hcap F.beats_c7

/-- Specialization of `target_UB_of_class6` for any calibrated `NussbaumConeSystem`. -/
theorem target_UB_of_nussbaum (T : NussbaumConeSystem)
    (hc5 : coneRadius T.toConeOrderHomogMap (SimpleGraph.cycleGraph 5) = Real.sqrt 5)
    (hc7 : coneRadius T.toConeOrderHomogMap (SimpleGraph.cycleGraph 7) < lovaszThetaC7) :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 :=
  target_UB_of_class6 (T.toValidUB2Functional hc5 hc7)

end Stage15Proto
