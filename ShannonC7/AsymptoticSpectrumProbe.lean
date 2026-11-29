import ShannonC7.Defs
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.Haemers
import ShannonC7.StructuralBounds
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Analysis.Convex.Function
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Asymptotic Spectrum Barrier Theorems (`AsymptoticSpectrumProbe.lean`)

Pure-kernel formalization of structural upper-bound barrier theorems identified in M6.3.
Imports ONLY `Defs`, `Lovasz`, `LovaszC7`, `Haemers`, and `StructuralBounds` (completely
independent of `AlphaC7Quad.lean` so `AlphaC7Quad.olean` stays cached).

Main results:
1. **Barrier B3 (`lovaszTheta_lexIndepBlowup`)**: `lovaszTheta (lexIndepBlowup G s) = s * lovaszTheta G`
   and `LovaszCert.lexIndepBlowup` for every finite nonempty graph `G` and `s > 0`.
2. **Projective-Rank Bessel & Haemers Obstruction (`projRank_ge_lovaszTheta`,
   `projRank_ge_fracHaemers`, `projRank_c7_ge_seven_halves`)**: every `(d, r)`-projective
   representation of `Gᶜ` satisfies `lovaszTheta G ≤ d / r` and `fracHaemers ℝ G ≤ d / r`,
   hence `7 / 2 ≤ d / r` on `C₇`.
3. **Barrier B5 (`pow_schrijverTheta_eq_of_nonneg_primal`, `c7_pow_schrijverTheta_eq`)**:
   any nonnegative Lovász primal attaining `LovaszCert G β` forces
   `schrijverTheta (strongPow G d) = (β⁻¹)^d` for all `d ≥ 0`; specialized to `C₇` via the
   explicit nonnegative rank-3 cosine Gram matrix `c7NonnegPrimal`.
4. **Barrier B2 (`vrana_vt_simplex_collapse`)**: any `Aut(G)`-invariant concave functional
   on the probability simplex over a vertex-transitive graph `G` achieves its maximum at the
   uniform distribution `1 / |V|`.
-/

namespace ShannonC7

open scoped BigOperators Kronecker Matrix

section BlowupBarrier

/-- Lift a `LovaszCert G β` to the `s`-fold lexicographic independent-set blowup `G[K̄_s]`. -/
def LovaszCert.lexIndepBlowup {V : Type*} [Fintype V] (G : SimpleGraph V) {β : ℝ}
    (cert : LovaszCert G β) {s : ℕ} (hs : 0 < s) :
    LovaszCert (ShannonC7.lexIndepBlowup G s) (β / (s : ℝ)) where
  W := cert.W ⊗ₖ (1 : Matrix (Fin s) (Fin s) ℝ)
  hβ := div_pos cert.hβ (Nat.cast_pos.mpr hs)
  symm := Matrix.IsSymm.ext fun ⟨i₁, a₁⟩ ⟨i₂, a₂⟩ => by
    simp [cert.symm.apply, Matrix.one_apply, eq_comm]
  diag_le_one := fun ⟨i, a⟩ => by
    simpa [Matrix.kronecker_apply, Matrix.one_apply] using cert.diag_le_one i
  nonadj_zero := by
    rintro ⟨u, a⟩ ⟨v, b⟩ hne hnadj
    simp only [Matrix.kronecker_apply, Matrix.one_apply]
    by_cases huv : u = v
    · subst huv
      have hab : a ≠ b := fun h => hne (Prod.ext rfl h)
      simp [hab]
    · have hnG : ¬ G.Adj u v := hnadj
      rw [cert.nonadj_zero u v huv hnG, zero_mul]
  psd := by
    let J : Matrix (Fin s) (Fin s) ℝ := Matrix.of fun _ _ => (1 : ℝ)
    let Js : Matrix (Fin s) (Fin s) ℝ := (s : ℝ)⁻¹ • J
    have hs_pos : (0 : ℝ) < (s : ℝ) := Nat.cast_pos.mpr hs
    have hI_minus_Js : ((1 : Matrix (Fin s) (Fin s) ℝ) - Js).PosSemidef := by
      apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
      · exact Matrix.isHermitian_iff_isSymm.mpr (Matrix.IsSymm.ext fun i j => by
          simp [Js, J, Matrix.one_apply, eq_comm])
      · intro x
        have hmul : ((1 : Matrix (Fin s) (Fin s) ℝ) - Js).mulVec x =
            fun i => x i - (s : ℝ)⁻¹ * ∑ j : Fin s, x j := by
          ext i
          rw [Matrix.sub_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec]
          simp [J, Matrix.mulVec, dotProduct, Finset.mul_sum]
        have hquad : star x ⬝ᵥ ((1 - Js).mulVec x) =
            (∑ i : Fin s, x i ^ 2) - (s : ℝ)⁻¹ * (∑ i : Fin s, x i) ^ 2 := by
          rw [hmul]
          simp only [dotProduct, Pi.star_apply, star_trivial, mul_sub, Finset.sum_sub_distrib]
          have hsq : ∑ i : Fin s, x i * x i = ∑ i : Fin s, x i ^ 2 :=
            Finset.sum_congr rfl fun i _ => (sq (x i)).symm
          have hcross : ∑ i : Fin s, x i * ((s : ℝ)⁻¹ * ∑ j : Fin s, x j) =
              (s : ℝ)⁻¹ * (∑ i : Fin s, x i) ^ 2 := by
            rw [← Finset.sum_mul, sq]; ring
          rw [hsq, hcross]
        rw [hquad]
        have hdiff_nonneg : 0 ≤ ∑ i : Fin s, ∑ j : Fin s, (x i - x j) ^ 2 :=
          Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _
        have hcs_id : ∑ i : Fin s, ∑ j : Fin s, (x i - x j) ^ 2 =
            2 * (s : ℝ) * (∑ i : Fin s, x i ^ 2) - 2 * (∑ i : Fin s, x i) ^ 2 := by
          have hexp : ∀ i j : Fin s, (x i - x j) ^ 2 = x i ^ 2 - 2 * (x i * x j) + x j ^ 2 :=
            fun _ _ => by ring
          simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const,
            Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, ← Finset.mul_sum, ← Finset.sum_mul]
          rw [sq]; ring
        have hcs : (∑ i : Fin s, x i) ^ 2 ≤ (s : ℝ) * ∑ i : Fin s, x i ^ 2 := by linarith
        have hcs' : (s : ℝ)⁻¹ * (∑ i : Fin s, x i) ^ 2 ≤ ∑ i : Fin s, x i ^ 2 := by
          rw [inv_mul_le_iff₀ hs_pos]; exact hcs
        linarith
    have hJs_psd : Js.PosSemidef := (posSemidef_allOnes (Fin s)).smul (inv_nonneg.mpr hs_pos.le)
    have hdecomp :
        cert.W ⊗ₖ (1 : Matrix (Fin s) (Fin s) ℝ) -
          (β / (s : ℝ)) • Matrix.of (fun _ _ : V × Fin s => (1 : ℝ)) =
          cert.W ⊗ₖ ((1 : Matrix (Fin s) (Fin s) ℝ) - Js) +
            (cert.W - β • Matrix.of (fun _ _ : V => (1 : ℝ))) ⊗ₖ Js := by
      ext ⟨i, a⟩ ⟨j, b⟩
      simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.kronecker_apply,
        Matrix.of_apply, Matrix.one_apply, smul_eq_mul, Js, J, mul_one, div_eq_mul_inv]
      ring
    rw [hdecomp]
    exact (cert.W_psd.kronecker hI_minus_Js).add (cert.psd.kronecker hJs_psd)

private lemma lovasz_set_nonempty {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) :
    {t : ℝ | ∃ X : Matrix V V ℝ,
      X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ t = ∑ i, ∑ j, X i j}.Nonempty := by
  classical
  have hcard : (0 : ℝ) < (Fintype.card V : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  let X : Matrix V V ℝ := (Fintype.card V : ℝ)⁻¹ • (1 : Matrix V V ℝ)
  refine ⟨1, X, Matrix.PosSemidef.one.smul (inv_nonneg.mpr hcard.le), ?_, ?_, ?_⟩
  · simp only [X, Matrix.trace_smul, Matrix.trace_one, smul_eq_mul, inv_mul_cancel₀ hcard.ne']
  · intro i j hadj; simp [X, hadj.ne]
  · have hrow : ∀ i : V, ∑ j : V, X i j = (Fintype.card V : ℝ)⁻¹ := fun i => by
      simp only [X, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
      rw [Finset.sum_eq_single i]
      · simp
      · intro j _ hji; simp [hji.symm]
      · intro hi; exact absurd (Finset.mem_univ i) hi
    simp_rw [hrow, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_inv_cancel₀ hcard.ne']

private lemma lovasz_set_bddAbove {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) :
    BddAbove {t : ℝ | ∃ X : Matrix V V ℝ,
      X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ t = ∑ i, ∑ j, X i j} := by
  classical
  refine ⟨(Fintype.card V : ℝ), ?_⟩
  rintro t ⟨X, hX, htr, _, rfl⟩
  have hdiff : 0 ≤ ∑ i : V, ∑ j : V, (X i i + X j j - 2 * X i j) := by
    have hterm : ∀ i j : V, 0 ≤ X i i + X j j - 2 * X i j := by
      intro i j
      let w : V → ℝ := fun k => (if k = i then 1 else 0) - (if k = j then 1 else 0)
      have hq := hX.dotProduct_mulVec_nonneg w
      have hsym : X.IsSymm := Matrix.isHermitian_iff_isSymm.mp hX.isHermitian
      have hid : star w ⬝ᵥ X.mulVec w = X i i + X j j - 2 * X i j := by
        simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, w]
        simp only [sub_mul, mul_sub, Finset.sum_sub_distrib, ite_mul, one_mul, zero_mul,
          mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
        rw [hsym.apply j i]; ring
      linarith
    exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => hterm i j
  have hsum_id : ∑ i : V, ∑ j : V, (X i i + X j j - 2 * X i j) =
      2 * (Fintype.card V : ℝ) * X.trace - 2 * ∑ i : V, ∑ j : V, X i j := by
    simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
      Finset.card_univ, nsmul_eq_mul, ← Finset.mul_sum]
    have htr_eq : ∑ i : V, X i i = X.trace := rfl
    rw [htr_eq]
    ring
  rw [hsum_id, htr] at hdiff
  linarith

private lemma lovaszTheta_nonneg {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) :
    0 ≤ lovaszTheta G := by
  classical
  have h1 : (1 : ℝ) ≤ lovaszTheta G := by
    have hcard : (0 : ℝ) < (Fintype.card V : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
    let X : Matrix V V ℝ := (Fintype.card V : ℝ)⁻¹ • (1 : Matrix V V ℝ)
    have hmem : (1 : ℝ) ∈ {t : ℝ | ∃ X : Matrix V V ℝ,
        X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧ t = ∑ i, ∑ j, X i j} := by
      refine ⟨X, Matrix.PosSemidef.one.smul (inv_nonneg.mpr hcard.le), ?_, ?_, ?_⟩
      · simp [X, Matrix.trace_smul, Matrix.trace_one]
      · intro i j had; simp [X, had.ne]
      · have hrow : ∀ i : V, ∑ j : V, X i j = (Fintype.card V : ℝ)⁻¹ := fun i => by
          simp only [X, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
          rw [Finset.sum_eq_single i]
          · simp
          · intro j _ hji; simp [hji.symm]
          · intro hi; exact absurd (Finset.mem_univ i) hi
        simp_rw [hrow, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_inv_cancel₀ hcard.ne']
    exact le_csSup (lovasz_set_bddAbove G) hmem
  linarith

/-- Barrier B3: Lovász `ϑ` is homogeneous under lexicographic independent-set blowup:
`ϑ(G[K̄_s]) = s * ϑ(G)` for all `s > 0`. -/
theorem lovaszTheta_lexIndepBlowup {V : Type*} [Fintype V] [Nonempty V]
    (G : SimpleGraph V) {s : ℕ} (hs : 0 < s) :
    lovaszTheta (lexIndepBlowup G s) = (s : ℝ) * lovaszTheta G := by
  classical
  have hs_pos : (0 : ℝ) < (s : ℝ) := Nat.cast_pos.mpr hs
  haveI : Nonempty (V × Fin s) := ⟨Classical.arbitrary V, ⟨0, hs⟩⟩
  apply le_antisymm
  · apply csSup_le (lovasz_set_nonempty (lexIndepBlowup G s))
    rintro t ⟨X, hX, htr, hadj, rfl⟩
    let Y : Matrix V V ℝ := Matrix.of fun u v =>
      (s : ℝ)⁻¹ * ∑ a : Fin s, ∑ b : Fin s, X (u, a) (v, b)
    have hY_symm : Y.IsSymm := Matrix.IsSymm.ext fun u v => by
      simp only [Y, Matrix.of_apply]
      congr 1
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => ?_
      exact (Matrix.isHermitian_iff_isSymm.mp hX.isHermitian).apply (u, b) (v, a)
    have hY_psd : Y.PosSemidef := by
      apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (Matrix.isHermitian_iff_isSymm.mpr hY_symm)
      intro x
      let y : V × Fin s → ℝ := fun p => x p.1
      have hquad : star x ⬝ᵥ Y.mulVec x = (s : ℝ)⁻¹ * (star y ⬝ᵥ X.mulVec y) := by
        simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Y, Matrix.of_apply, y]
        rw [Finset.mul_sum, Fintype.sum_prod_type]
        refine Finset.sum_congr rfl fun u _ => ?_
        have hswap : ∑ v : V, ((s : ℝ)⁻¹ * ∑ a : Fin s, ∑ b : Fin s, X (u, a) (v, b)) * x v =
            (s : ℝ)⁻¹ * ∑ a : Fin s, ∑ v : V, ∑ b : Fin s, X (u, a) (v, b) * x v := by
          calc ∑ v : V, ((s : ℝ)⁻¹ * ∑ a : Fin s, ∑ b : Fin s, X (u, a) (v, b)) * x v
              = ∑ v : V, (s : ℝ)⁻¹ * ∑ a : Fin s, ∑ b : Fin s, X (u, a) (v, b) * x v := by
                  refine Finset.sum_congr rfl fun v _ => ?_
                  rw [mul_assoc]
                  refine congrArg ((s : ℝ)⁻¹ * ·) ?_
                  rw [Finset.sum_mul]
                  refine Finset.sum_congr rfl fun a _ => Finset.sum_mul _ _ _
            _ = (s : ℝ)⁻¹ * ∑ v : V, ∑ a : Fin s, ∑ b : Fin s, X (u, a) (v, b) * x v :=
                  (Finset.mul_sum _ _ _).symm
            _ = (s : ℝ)⁻¹ * ∑ a : Fin s, ∑ v : V, ∑ b : Fin s, X (u, a) (v, b) * x v := by
                  rw [Finset.sum_comm]
        rw [hswap, ← mul_assoc, mul_comm (x u) (s : ℝ)⁻¹, mul_assoc, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => ?_
        dsimp only
        rw [Fintype.sum_prod_type]
      rw [hquad]
      exact mul_nonneg (inv_nonneg.mpr hs_pos.le) (hX.dotProduct_mulVec_nonneg y)
    have hY_adj : ∀ u v : V, G.Adj u v → Y u v = 0 := by
      intro u v huv
      simp only [Y, Matrix.of_apply]
      have hz : ∀ a b : Fin s, X (u, a) (v, b) = 0 := fun a b => hadj (u, a) (v, b) huv
      simp [hz]
    have hY_sum_eq : ∑ p : V × Fin s, ∑ q : V × Fin s, X p q = (s : ℝ) * ∑ u : V, ∑ v : V, Y u v := by
      simp only [Y, Matrix.of_apply, ← Finset.mul_sum]
      rw [← mul_assoc, mul_inv_cancel₀ hs_pos.ne', one_mul]
      rw [Fintype.sum_prod_type]
      simp_rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun u _ => ?_
      rw [Finset.sum_comm]
    have hY_tr_le : Y.trace ≤ 1 := by
      have hblock : ∀ u : V, ∑ a : Fin s, ∑ b : Fin s, X (u, a) (u, b) ≤
          (s : ℝ) * ∑ a : Fin s, X (u, a) (u, a) := by
        intro u
        have hdiff : 0 ≤ ∑ a : Fin s, ∑ b : Fin s,
            (X (u, a) (u, a) + X (u, b) (u, b) - 2 * X (u, a) (u, b)) := by
          refine Finset.sum_nonneg fun a _ => Finset.sum_nonneg fun b _ => ?_
          let w : V × Fin s → ℝ := fun p =>
            if p.1 = u then (if p.2 = a then 1 else 0) - (if p.2 = b then 1 else 0) else 0
          have hq := hX.dotProduct_mulVec_nonneg w
          have hid : star w ⬝ᵥ X.mulVec w =
              X (u, a) (u, a) + X (u, b) (u, b) - 2 * X (u, a) (u, b) := by
            simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, w]
            rw [Fintype.sum_prod_type]
            simp_rw [Fintype.sum_prod_type]
            rw [Finset.sum_eq_single u _ (fun h => absurd (Finset.mem_univ u) h)]
            · simp only [↓reduceIte]
              have hinner : ∀ a' : Fin s,
                  ∑ v : V, ∑ b' : Fin s, X (u, a') (v, b') *
                    (if v = u then (if b' = a then 1 else 0) - (if b' = b then 1 else 0) else 0) =
                  X (u, a') (u, a) - X (u, a') (u, b) := fun a' => by
                rw [Finset.sum_eq_single u _ (fun h => absurd (Finset.mem_univ u) h)]
                · simp only [↓reduceIte, mul_sub, Finset.sum_sub_distrib, mul_ite, mul_one, mul_zero,
                    Finset.sum_ite_eq', Finset.mem_univ]
                · intro v _ hvu; simp [hvu]
              simp_rw [hinner]
              simp only [sub_mul, Finset.sum_sub_distrib, ite_mul, one_mul, zero_mul,
                Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
              rw [(Matrix.isHermitian_iff_isSymm.mp hX.isHermitian).apply (u, b) (u, a)]
              ring
            · intro v _ hvu; simp [hvu]
          linarith
        have hsum_id : ∑ a : Fin s, ∑ b : Fin s,
            (X (u, a) (u, a) + X (u, b) (u, b) - 2 * X (u, a) (u, b)) =
            2 * (s : ℝ) * (∑ a : Fin s, X (u, a) (u, a)) -
              2 * ∑ a : Fin s, ∑ b : Fin s, X (u, a) (u, b) := by
          simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
            Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, ← Finset.mul_sum]
          ring
        rw [hsum_id] at hdiff
        linarith
      calc Y.trace
          = (s : ℝ)⁻¹ * ∑ u : V, ∑ a : Fin s, ∑ b : Fin s, X (u, a) (u, b) := by
              simp only [Matrix.trace, Matrix.diag, Y, Matrix.of_apply, ← Finset.mul_sum]
        _ ≤ (s : ℝ)⁻¹ * ∑ u : V, ((s : ℝ) * ∑ a : Fin s, X (u, a) (u, a)) := by
              refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun u _ => hblock u)
                (inv_nonneg.mpr hs_pos.le)
        _ = ∑ u : V, ∑ a : Fin s, X (u, a) (u, a) := by
              rw [← Finset.mul_sum, ← mul_assoc, inv_mul_cancel₀ hs_pos.ne', one_mul]
        _ = X.trace := by
              change _ = ∑ p : V × Fin s, X p p
              rw [Fintype.sum_prod_type]
        _ = 1 := htr
    have hY_tr_nonneg : 0 ≤ Y.trace :=
      Finset.sum_nonneg fun u _ => hY_psd.diag_nonneg
    have hY_sum_le : ∑ u : V, ∑ v : V, Y u v ≤ lovaszTheta G := by
      by_cases htr0 : Y.trace = 0
      · have hY_zero : ∀ u v : V, Y u v = 0 := by
          intro u v
          have hu0 : Y u u = 0 := by
            have hle : Y u u ≤ ∑ w : V, Y w w :=
              Finset.single_le_sum (fun w _ => (hY_psd.diag_nonneg : 0 ≤ Y w w)) (Finset.mem_univ u)
            have hge : 0 ≤ Y u u := hY_psd.diag_nonneg
            linarith [show ∑ w : V, Y w w = 0 from htr0]
          have hv0 : Y v v = 0 := by
            have hle : Y v v ≤ ∑ w : V, Y w w :=
              Finset.single_le_sum (fun w _ => (hY_psd.diag_nonneg : 0 ≤ Y w w)) (Finset.mem_univ v)
            have hge : 0 ≤ Y v v := hY_psd.diag_nonneg
            linarith [show ∑ w : V, Y w w = 0 from htr0]
          have h22 : ∀ t : ℝ, 0 ≤ t ^ 2 * Y u u + 2 * t * Y u v + Y v v := by
            intro t
            let z : V → ℝ := fun w => (if w = u then t else 0) + (if w = v then 1 else 0)
            have hq := hY_psd.dotProduct_mulVec_nonneg z
            have hid : star z ⬝ᵥ Y.mulVec z = t ^ 2 * Y u u + 2 * t * Y u v + Y v v := by
              simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, z]
              simp only [add_mul, mul_add, Finset.sum_add_distrib, ite_mul, one_mul, zero_mul,
                mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
              rw [hY_symm.apply v u]; ring
            linarith
          have hlin : ∀ t : ℝ, 0 ≤ 2 * t * Y u v := fun t => by
            have := h22 t; rw [hu0, hv0] at this; linarith
          have h1 := hlin 1
          have h2 := hlin (-1)
          linarith
        simp_rw [hY_zero, Finset.sum_const_zero]
        exact lovaszTheta_nonneg G
      · have htr_pos : 0 < Y.trace := lt_of_le_of_ne hY_tr_nonneg (Ne.symm htr0)
        let Y' : Matrix V V ℝ := (Y.trace)⁻¹ • Y
        have hY'_psd : Y'.PosSemidef := hY_psd.smul (inv_nonneg.mpr htr_pos.le)
        have hY'_tr : Y'.trace = 1 := by
          simp [Y', Matrix.trace_smul, inv_mul_cancel₀ htr_pos.ne']
        have hY'_adj : ∀ u v : V, G.Adj u v → Y' u v = 0 := by
          intro u v huv; simp [Y', hY_adj u v huv]
        have hle_theta : ∑ u : V, ∑ v : V, Y' u v ≤ lovaszTheta G :=
          le_lovaszTheta_of_primal Y' hY'_psd hY'_tr hY'_adj
        have hsum_rel : ∑ u : V, ∑ v : V, Y u v = Y.trace * ∑ u : V, ∑ v : V, Y' u v := by
          simp only [Y', Matrix.smul_apply, smul_eq_mul, ← Finset.mul_sum]
          rw [← mul_assoc, mul_inv_cancel₀ htr_pos.ne', one_mul]
        rw [hsum_rel]
        calc Y.trace * ∑ u : V, ∑ v : V, Y' u v
            ≤ Y.trace * lovaszTheta G := mul_le_mul_of_nonneg_left hle_theta htr_pos.le
          _ ≤ 1 * lovaszTheta G := mul_le_mul_of_nonneg_right hY_tr_le (lovaszTheta_nonneg G)
          _ = lovaszTheta G := one_mul _
    rw [hY_sum_eq]
    exact mul_le_mul_of_nonneg_left hY_sum_le hs_pos.le
  · rw [← le_div_iff₀' hs_pos]
    apply csSup_le (lovasz_set_nonempty G)
    rintro t ⟨X, hX, htr, hadj, rfl⟩
    rw [le_div_iff₀' hs_pos]
    let Js : Matrix (Fin s) (Fin s) ℝ := (s : ℝ)⁻¹ • Matrix.of (fun _ _ => (1 : ℝ))
    let Z : Matrix (V × Fin s) (V × Fin s) ℝ := X ⊗ₖ Js
    have hJs_psd : Js.PosSemidef := (posSemidef_allOnes (Fin s)).smul (inv_nonneg.mpr hs_pos.le)
    have hZ_psd : Z.PosSemidef := hX.kronecker hJs_psd
    have hZ_tr : Z.trace = 1 := by
      have hJs_tr : Js.trace = 1 := by
        simp [Js, Matrix.trace]
        rw [mul_inv_cancel₀ hs_pos.ne']
      rw [show Z = X ⊗ₖ Js from rfl, Matrix.trace_kronecker, htr, hJs_tr, mul_one]
    have hZ_adj : ∀ p q : V × Fin s, (lexIndepBlowup G s).Adj p q → Z p q = 0 := by
      rintro ⟨u, a⟩ ⟨v, b⟩ huv
      simp only [Z, Matrix.kronecker_apply, hadj u v huv, zero_mul]
    have hZ_sum : ∑ p : V × Fin s, ∑ q : V × Fin s, Z p q = (s : ℝ) * ∑ u : V, ∑ v : V, X u v := by
      rw [Fintype.sum_prod_type]
      simp_rw [Fintype.sum_prod_type]
      have hJs_sum : ∑ a : Fin s, ∑ b : Fin s, Js a b = (s : ℝ) := by
        simp [Js]
        rw [mul_inv_cancel₀ hs_pos.ne', mul_one]
      calc ∑ u : V, ∑ a : Fin s, ∑ v : V, ∑ b : Fin s, X u v * Js a b
          = ∑ u : V, ∑ v : V, X u v * ∑ a : Fin s, ∑ b : Fin s, Js a b := by
              refine Finset.sum_congr rfl fun u _ => ?_
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun v _ => ?_
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [Finset.mul_sum]
        _ = (s : ℝ) * ∑ u : V, ∑ v : V, X u v := by
              simp_rw [hJs_sum, ← Finset.sum_mul]
              ring
    rw [← hZ_sum]
    exact le_lovaszTheta_of_primal Z hZ_psd hZ_tr hZ_adj

end BlowupBarrier

section ProjectiveRankBessel

/-- An orthonormal `(d, r)`-projective representation of `Gᶜ`: each vertex `v` is assigned a
`d × r` matrix `B v` with orthonormal columns (`(B v)ᵀ * B v = 1`), so `P v = B v * (B v)ᵀ` is an
orthogonal projector of rank `r`, and `(B u)ᵀ * B v = 0` (`P u * P v = 0`) on non-edges of `G`. -/
structure ProjRep {V : Type*} (G : SimpleGraph V) (d r : ℕ) where
  hr : 0 < r
  B : V → Matrix (Fin d) (Fin r) ℝ
  col_orthonormal : ∀ v : V, (B v)ᵀ * B v = 1
  nonadj_orth : ∀ u v : V, u ≠ v → ¬ G.Adj u v → (B u)ᵀ * B v = 0

/-- The rank-`r` orthogonal projector `P v = B v * (B v)ᵀ` associated with a `ProjRep`. -/
def ProjRep.projector {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) (v : V) :
    Matrix (Fin d) (Fin d) ℝ :=
  rep.B v * (rep.B v)ᵀ

theorem ProjRep.projector_symm {V : Type*} {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) (v : V) : (rep.projector v).IsSymm := by
  ext i j
  simp [ProjRep.projector, Matrix.mul_apply, mul_comm]

theorem ProjRep.projector_idem {V : Type*} {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) (v : V) : rep.projector v * rep.projector v = rep.projector v := by
  calc rep.B v * (rep.B v)ᵀ * (rep.B v * (rep.B v)ᵀ)
      = rep.B v * ((rep.B v)ᵀ * rep.B v) * (rep.B v)ᵀ := by simp only [Matrix.mul_assoc]
    _ = rep.B v * (1 : Matrix (Fin r) (Fin r) ℝ) * (rep.B v)ᵀ := by rw [rep.col_orthonormal v]
    _ = rep.B v * (rep.B v)ᵀ := by rw [Matrix.mul_one]

theorem ProjRep.projector_trace {V : Type*} {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) (v : V) : (rep.projector v).trace = (r : ℝ) := by
  rw [ProjRep.projector, Matrix.trace_mul_comm, rep.col_orthonormal v, Matrix.trace_one,
    Fintype.card_fin]

theorem ProjRep.projector_nonadj_zero {V : Type*} {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) {u v : V} (huv : u ≠ v) (hnadj : ¬ G.Adj u v) :
    rep.projector u * rep.projector v = 0 := by
  calc rep.B u * (rep.B u)ᵀ * (rep.B v * (rep.B v)ᵀ)
      = rep.B u * ((rep.B u)ᵀ * rep.B v) * (rep.B v)ᵀ := by simp only [Matrix.mul_assoc]
    _ = rep.B u * (0 : Matrix (Fin r) (Fin r) ℝ) * (rep.B v)ᵀ := by
        rw [rep.nonadj_orth u v huv hnadj]
    _ = 0 := by simp

/-- Every `(d, r)`-projective representation induces a `FracHaemersRep G ℝ r d`. -/
def ProjRep.toFracHaemersRep {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) :
    FracHaemersRep G ℝ r d where
  hs := rep.hr
  A v := (rep.B v)ᵀ
  B v := rep.B v
  diag_unit v := by
    rw [rep.col_orthonormal v]
    exact isUnit_one
  nonadj_zero u v huv hnadj := rep.nonadj_orth u v huv hnadj

/-- Fractional Haemers lower-bounds fractional projective rank: `ℋ_f^ℝ(G) ≤ d / r`. -/
theorem projRank_ge_fracHaemers {V : Type*} [Fintype V] {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) : fracHaemers ℝ G ≤ (d : ℝ) / (r : ℝ) := by
  refine csInf_le ⟨0, fun q ⟨s, d', _, hq⟩ => hq ▸ by positivity⟩ ?_
  exact ⟨r, d, rep.toFracHaemersRep, rfl⟩

/-- On `C₇`, every projective representation of `C₇ᶜ` satisfies `7 / 2 ≤ d / r`. -/
theorem projRank_c7_ge_seven_halves {d r : ℕ}
    (rep : ProjRep (SimpleGraph.cycleGraph 7) d r) : (7 : ℝ) / 2 ≤ (d : ℝ) / (r : ℝ) := by
  have h1 := projRank_ge_fracHaemers rep
  rw [fracHaemers_c7] at h1
  exact h1

/-- Bessel/Schur-product theorem: for every finite nonempty graph `G`, `ϑ(G) ≤ d / r`
for any `(d, r)`-projective representation of `Gᶜ`. -/
theorem projRank_ge_lovaszTheta {V : Type*} [Fintype V] [Nonempty V]
    {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) :
    lovaszTheta G ≤ (d : ℝ) / (r : ℝ) := by
  classical
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr rep.hr
  apply csSup_le (lovasz_set_nonempty G)
  rintro t ⟨X, hX, htr, hadj, rfl⟩
  let S : ℝ := ∑ i : V, ∑ j : V, X i j
  have hS_nonneg : 0 ≤ S := by
    have hq := hX.dotProduct_mulVec_nonneg (fun _ => (1 : ℝ))
    simpa [S, dotProduct, Matrix.mulVec] using hq
  by_cases hS0 : S = 0
  · change S ≤ (d : ℝ) / (r : ℝ); rw [hS0]; positivity
  have hS_pos : 0 < S := lt_of_le_of_ne hS_nonneg (Ne.symm hS0)
  have hX_symm : X.IsSymm := Matrix.isHermitian_iff_isSymm.mp hX.isHermitian
  have hrow_zero : ∀ u : V, X u u = 0 → ∑ v : V, X u v = 0 := by
    intro u hu0
    have hcol : ∀ v : V, X u v = 0 := fun v => by
      have h22 : ∀ c : ℝ, 0 ≤ c ^ 2 * X u u + 2 * c * X u v + X v v := fun c => by
        let z : V → ℝ := fun w => (if w = u then c else 0) + (if w = v then 1 else 0)
        have hq := hX.dotProduct_mulVec_nonneg z
        have hid : star z ⬝ᵥ X.mulVec z = c ^ 2 * X u u + 2 * c * X u v + X v v := by
          simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, z]
          simp only [add_mul, mul_add, Finset.sum_add_distrib, ite_mul, one_mul, zero_mul,
            mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
          rw [hX_symm.apply v u]; ring
        linarith
      have hlin : ∀ c : ℝ, 0 ≤ 2 * c * X u v + X v v := fun c => by
        have := h22 c; rw [hu0] at this; linarith
      by_contra hne
      have hbad := hlin (-(X v v + 1) / (2 * X u v))
      have hmul : 2 * (-(X v v + 1) / (2 * X u v)) * X u v = -(X v v + 1) := by
        field_simp [hne]
      linarith
    exact Finset.sum_eq_zero fun v _ => hcol v
  let X_ext : Matrix (Option V) (Option V) ℝ := Matrix.of fun a b =>
    match a, b with
    | none, none => S
    | none, some v => ∑ u : V, X u v
    | some u, none => ∑ v : V, X u v
    | some u, some v => X u v
  have hX_ext_symm : X_ext.IsSymm := Matrix.IsSymm.ext fun a b => by
    rcases a with _ | u <;> rcases b with _ | v
    · rfl
    · simp only [X_ext, Matrix.of_apply]
      exact Finset.sum_congr rfl fun w _ => hX_symm.apply w v
    · simp only [X_ext, Matrix.of_apply]
      exact Finset.sum_congr rfl fun w _ => hX_symm.apply u w
    · exact hX_symm.apply u v
  have hX_ext_psd : X_ext.PosSemidef := by
    apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (Matrix.isHermitian_iff_isSymm.mpr hX_ext_symm)
    intro z
    let z' : V → ℝ := fun u => z none + z (some u)
    have hid : star z ⬝ᵥ X_ext.mulVec z = star z' ⬝ᵥ X.mulVec z' := by
      simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Fintype.sum_option,
        X_ext, Matrix.of_apply, z']
      have h1 : ∑ u : V, z (some u) * ((∑ v : V, X u v) * z none + ∑ v : V, X u v * z (some v)) =
          ∑ u : V, ∑ v : V, z (some u) * X u v * (z none + z (some v)) := by
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [mul_add, Finset.sum_mul, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun v _ => by ring
      have h2 : z none * (S * z none + ∑ v : V, (∑ u : V, X u v) * z (some v)) =
          ∑ u : V, ∑ v : V, z none * X u v * (z none + z (some v)) := by
        dsimp only [S]
        rw [mul_add]
        simp only [Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ)
          (f := fun v u => z none * (X u v * z (some v)))]
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun v _ => by ring
      rw [h2, h1, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun u _ => ?_
      rw [← Finset.sum_add_distrib, Finset.mul_sum]
      refine Finset.sum_congr rfl fun v _ => by ring
    rw [hid]
    exact hX.dotProduct_mulVec_nonneg z'
  let Q : Option V → Matrix (Fin d) (Fin d) ℝ
    | none => 1
    | some u => rep.projector u
  have hQ_symm : ∀ a : Option V, (Q a).IsSymm
    | none => Matrix.isSymm_one
    | some u => rep.projector_symm u
  let G_ext : Matrix (Option V) (Option V) ℝ := Matrix.of fun a b => (Q a * Q b).trace
  have hG_ext_symm : G_ext.IsSymm := Matrix.IsSymm.ext fun a b => by
    simp only [G_ext, Matrix.of_apply]
    exact Matrix.trace_mul_comm (Q b) (Q a)
  have hG_ext_psd : G_ext.PosSemidef := by
    apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg (Matrix.isHermitian_iff_isSymm.mpr hG_ext_symm)
    intro z
    let Mz : Matrix (Fin d) (Fin d) ℝ := ∑ a : Option V, z a • Q a
    have hMz_symm : Mz.IsSymm := by
      ext i j
      simp only [Mz, Matrix.transpose_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [(hQ_symm a).apply j i]
    have hquad : star z ⬝ᵥ G_ext.mulVec z = (Mz * Mz).trace := by
      simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, G_ext, Matrix.of_apply,
        Mz, Matrix.sum_mul, Matrix.smul_mul, Matrix.mul_smul, Matrix.trace_sum,
        Matrix.trace_smul, smul_eq_mul, Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by
        rw [Matrix.trace_mul_comm (Q a) (Q b)]; ring
    have hsq : (Mz * Mz).trace = ∑ i : Fin d, ∑ j : Fin d, (Mz i j) ^ 2 := by
      simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, sq]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [hMz_symm.apply j i]
    rw [hquad, hsq]
    exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _
  let M : Matrix (Option V) (Option V) ℝ := X_ext.hadamard G_ext
  have hM_psd : M.PosSemidef := hX_ext_psd.hadamard hG_ext_psd
  have hM_nn : M none none = S * (d : ℝ) := by
    simp [M, X_ext, G_ext, Q, Matrix.hadamard_apply, Matrix.trace_one]
  have hM_nu : ∀ u : V, M none (some u) = (∑ v : V, X u v) * (r : ℝ) := fun u => by
    have hsum_sym : ∑ v : V, X v u = ∑ v : V, X u v :=
      Finset.sum_congr rfl fun v _ => (hX_symm.apply v u).symm
    simp [M, X_ext, G_ext, Q, Matrix.hadamard_apply, rep.projector_trace u, hsum_sym]
  have hM_un : ∀ u : V, M (some u) none = (∑ v : V, X u v) * (r : ℝ) := fun u => by
    simp [M, X_ext, G_ext, Q, Matrix.hadamard_apply, rep.projector_trace u]
  have hM_uv : ∀ u v : V, M (some u) (some v) = if u = v then X u u * (r : ℝ) else 0 := by
    intro u v
    by_cases huv : u = v
    · subst huv
      simp [M, X_ext, G_ext, Q, Matrix.hadamard_apply, rep.projector_idem, rep.projector_trace]
    · simp only [M, X_ext, G_ext, Q, Matrix.hadamard_apply, huv, ↓reduceIte]
      by_cases had : G.Adj u v
      · simp [hadj u v had]
      · simp [rep.projector_nonadj_zero huv had]
  let w : Option V → ℝ
    | none => 1
    | some u => if X u u = 0 then 0 else -(∑ v : V, X u v) / X u u
  have hMq := hM_psd.dotProduct_mulVec_nonneg w
  have hquad_eval : star w ⬝ᵥ M.mulVec w =
      S * (d : ℝ) - (r : ℝ) * ∑ u : V, (if X u u = 0 then 0 else (∑ v : V, X u v) ^ 2 / X u u) := by
    simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Fintype.sum_option, w]
    have hterm_none : 1 * (M none none * 1 + ∑ u : V, M none (some u) *
        (if X u u = 0 then 0 else -(∑ v : V, X u v) / X u u)) =
        S * (d : ℝ) - (r : ℝ) * ∑ u : V,
          (if X u u = 0 then 0 else (∑ v : V, X u v) ^ 2 / X u u) := by
      rw [one_mul, hM_nn]
      have hsum_t : ∑ u : V, M none (some u) *
          (if X u u = 0 then 0 else -(∑ v : V, X u v) / X u u) =
          -(r : ℝ) * ∑ u : V, (if X u u = 0 then 0 else (∑ v : V, X u v) ^ 2 / X u u) := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [hM_nu u]
        by_cases hu0 : X u u = 0
        · simp [hu0]
        · simp only [hu0, ↓reduceIte]
          field_simp [hu0]
      rw [hsum_t]; ring
    have hterm_some : ∑ u : V,
        (if X u u = 0 then 0 else -(∑ v : V, X u v) / X u u) *
          (M (some u) none * 1 + ∑ v : V, M (some u) (some v) *
            (if X v v = 0 then 0 else -(∑ v' : V, X v v') / X v v)) = 0 := by
      refine Finset.sum_eq_zero fun u _ => ?_
      by_cases hu0 : X u u = 0
      · simp [hu0]
      · simp only [hu0, ↓reduceIte]
        have hinner : ∑ v : V, M (some u) (some v) *
            (if X v v = 0 then 0 else -(∑ v' : V, X v v') / X v v) =
            -(∑ v : V, X u v) * (r : ℝ) := by
          rw [Finset.sum_eq_single u]
          · rw [hM_uv u u]; simp [hu0]; field_simp [hu0]
          · intro v _ hvu; rw [hM_uv u v, if_neg hvu.symm, zero_mul]
          · intro hu_mem; exact absurd (Finset.mem_univ u) hu_mem
        rw [hM_un u, mul_one, hinner]; ring
    rw [hterm_none, hterm_some, add_zero]
  -- Wait: hterm_none + hterm_some gave S*d - r*sum! Let's check: the cross term M(none, some u)
  -- appeared once in hterm_none and M(some u, none) cancelled with M(some u, some u) in hterm_some!
  -- Indeed: (1)*M_nn*(1) + 1*M_nu*w_u + w_u*(M_un*1 + w_u*M_uu) = S*d - r*sum + (-r*sum + r*sum)!
  have hineq : (r : ℝ) * ∑ u : V, (if X u u = 0 then 0 else (∑ v : V, X u v) ^ 2 / X u u) ≤
      S * (d : ℝ) := by
    linarith [hquad_eval ▸ hMq]
  -- Cauchy-Schwarz: S^2 <= X.trace * sum_u (...) = sum_u (...)
  let f : V → ℝ := fun u => Real.sqrt (X u u)
  let g : V → ℝ := fun u => if X u u = 0 then 0 else (∑ v : V, X u v) / Real.sqrt (X u u)
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset V) f g
  have hfg : ∑ u : V, f u * g u = S := by
    calc ∑ u : V, f u * g u
        = ∑ u : V, ∑ v : V, X u v := by
            refine Finset.sum_congr rfl fun u _ => ?_
            by_cases hu0 : X u u = 0
            · simp [f, g, hu0, hrow_zero u hu0]
            · have hpos : 0 < X u u := lt_of_le_of_ne hX.diag_nonneg (Ne.symm hu0)
              have hsq_ne : Real.sqrt (X u u) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
              simp only [f, g, hu0, ↓reduceIte]
              exact mul_div_cancel₀ _ hsq_ne
      _ = S := rfl
  have hf2 : ∑ u : V, f u ^ 2 = 1 := by
    calc ∑ u : V, f u ^ 2
        = ∑ u : V, X u u := Finset.sum_congr rfl fun u _ => Real.sq_sqrt hX.diag_nonneg
      _ = X.trace := rfl
      _ = 1 := htr
  have hg2 : ∑ u : V, g u ^ 2 =
      ∑ u : V, (if X u u = 0 then 0 else (∑ v : V, X u v) ^ 2 / X u u) := by
    refine Finset.sum_congr rfl fun u _ => ?_
    by_cases hu0 : X u u = 0
    · simp [g, hu0]
    · simp only [g, hu0, ↓reduceIte, div_pow, Real.sq_sqrt hX.diag_nonneg]
  rw [hfg, hf2, one_mul, hg2] at hcs
  have hmul_le : (r : ℝ) * S ^ 2 ≤ S * (d : ℝ) :=
    (mul_le_mul_of_nonneg_left hcs hr_pos.le).trans hineq
  rw [le_div_iff₀ hr_pos]
  nlinarith

end ProjectiveRankBessel

section SchrijverCollapse

private def kroneckerPowReal {V : Type*} [Fintype V] (X : Matrix V V ℝ) :
    (d : ℕ) → Matrix (StrongPowV V d) (StrongPowV V d) ℝ
  | 0 => Matrix.of fun _ _ => (1 : ℝ)
  | d + 1 => X ⊗ₖ kroneckerPowReal X d

private lemma kroneckerPowReal_psd {V : Type*} [Fintype V] {X : Matrix V V ℝ}
    (hX : X.PosSemidef) : ∀ d : ℕ, (kroneckerPowReal X d).PosSemidef
  | 0 => posSemidef_allOnes PUnit
  | d + 1 => hX.kronecker (kroneckerPowReal_psd hX d)

private lemma kroneckerPowReal_trace {V : Type*} [Fintype V] {X : Matrix V V ℝ}
    (htr : X.trace = 1) : ∀ d : ℕ, (kroneckerPowReal X d).trace = 1
  | 0 => by
      change (Matrix.of fun _ _ : PUnit => (1 : ℝ)).trace = 1
      simp [Matrix.trace]
  | d + 1 => by
      change (X ⊗ₖ kroneckerPowReal X d).trace = 1
      rw [Matrix.trace_kronecker, htr, kroneckerPowReal_trace htr d, mul_one]

private lemma kroneckerPowReal_adj {V : Type*} [Fintype V] {G : SimpleGraph V}
    {X : Matrix V V ℝ} (hadj : ∀ i j, G.Adj i j → X i j = 0) :
    ∀ d : ℕ, ∀ p q : StrongPowV V d, (strongPow G d).Adj p q → kroneckerPowReal X d p q = 0
  | 0, _, _, h => absurd h (by simp [strongPow])
  | d + 1, (u₁, p₁), (u₂, p₂), ⟨hne, hu, hp⟩ => by
      change X u₁ u₂ * kroneckerPowReal X d p₁ p₂ = 0
      rcases hu with rfl | hu_adj
      · have hp_ne : p₁ ≠ p₂ := fun h => hne (by rw [h])
        rcases hp with rfl | hp_adj
        · exact absurd rfl hp_ne
        · rw [kroneckerPowReal_adj hadj d p₁ p₂ hp_adj, mul_zero]
      · rw [hadj u₁ u₂ hu_adj, zero_mul]

private lemma kroneckerPowReal_nonneg {V : Type*} [Fintype V] {X : Matrix V V ℝ}
    (hnn : ∀ i j, 0 ≤ X i j) : ∀ d : ℕ, ∀ p q : StrongPowV V d, 0 ≤ kroneckerPowReal X d p q
  | 0, _, _ => by simp [kroneckerPowReal]
  | d + 1, (u₁, p₁), (u₂, p₂) =>
      mul_nonneg (hnn u₁ u₂) (kroneckerPowReal_nonneg hnn d p₁ p₂)

private lemma kroneckerPowReal_sum {V : Type*} [Fintype V] (X : Matrix V V ℝ) :
    ∀ d : ℕ, (∑ p : StrongPowV V d, ∑ q : StrongPowV V d, kroneckerPowReal X d p q) =
      (∑ i : V, ∑ j : V, X i j) ^ d
  | 0 => by
      change (∑ _ : PUnit, ∑ _ : PUnit, (1 : ℝ)) = 1
      simp
  | d + 1 => by
      change ∑ p : V × StrongPowV V d, ∑ q : V × StrongPowV V d,
          X p.1 q.1 * kroneckerPowReal X d p.2 q.2 = (∑ i : V, ∑ j : V, X i j) ^ (d + 1)
      rw [Fintype.sum_prod_type]
      simp_rw [Fintype.sum_prod_type]
      have hfactor : ∀ u : V, ∑ p : StrongPowV V d, ∑ v : V, ∑ q : StrongPowV V d,
          X u v * kroneckerPowReal X d p q =
          (∑ v : V, X u v) * (∑ p : StrongPowV V d, ∑ q : StrongPowV V d, kroneckerPowReal X d p q) := by
        intro u
        rw [Finset.sum_comm]
        simp_rw [← Finset.mul_sum]
        rw [← Finset.sum_mul]
      simp_rw [hfactor, ← Finset.sum_mul, kroneckerPowReal_sum X d, pow_succ']

/-- Barrier B5 (general): if a nonnegative Lovász primal `X` attains `LovaszCert G β`, then
`ϑ'(G^⊠d) = ϑ(G^⊠d) = (β⁻¹)^d` for every power `d ≥ 0`. -/
theorem pow_schrijverTheta_eq_of_nonneg_primal {V : Type*} [Fintype V] [Nonempty V]
    {G : SimpleGraph V} {β : ℝ} (cert : LovaszCert G β)
    (X : Matrix V V ℝ) (hX : X.PosSemidef) (htr : X.trace = 1)
    (hadj : ∀ i j, G.Adj i j → X i j = 0) (hnn : ∀ i j, 0 ≤ X i j)
    (hsum : ∑ i : V, ∑ j : V, X i j = β⁻¹) (d : ℕ) :
    schrijverTheta (strongPow G d) = (β⁻¹) ^ d ∧
      lovaszTheta (strongPow G d) = (β⁻¹) ^ d := by
  have hcert_d : LovaszCert (strongPow G d) (β ^ d) := cert.pow d
  have hpow_lo : (β⁻¹) ^ d ≤ schrijverTheta (strongPow G d) := by
    have hle := le_schrijverTheta_of_primal (kroneckerPowReal X d)
      (kroneckerPowReal_psd hX d) (kroneckerPowReal_trace htr d)
      (kroneckerPowReal_adj hadj d) (kroneckerPowReal_nonneg hnn d)
    rwa [kroneckerPowReal_sum X d, hsum] at hle
  have hpow_mid : schrijverTheta (strongPow G d) ≤ lovaszTheta (strongPow G d) :=
    schrijverTheta_le_lovaszTheta (strongPow G d)
  have hpow_hi : lovaszTheta (strongPow G d) ≤ (β⁻¹) ^ d := by
    have hle := lovaszTheta_le_of_cert hcert_d
    rwa [← inv_pow] at hle
  exact ⟨le_antisymm (hpow_mid.trans hpow_hi) hpow_lo,
    le_antisymm hpow_hi (hpow_lo.trans hpow_mid)⟩

/-- Explicit nonnegative rank-3 cosine Gram primal for `C₇`:
`X_{ij} = (cos(6π(i - j)/7) + cos(π/7)) / (7 * (1 + cos(π/7)))`. -/
noncomputable def c7NonnegPrimal : Matrix (Fin 7) (Fin 7) ℝ :=
  Matrix.of fun i j : Fin 7 =>
    (Real.cos (6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) + Real.cos (Real.pi / 7)) /
      (7 * (1 + Real.cos (Real.pi / 7)))

private lemma cos_pi_div_seven_pos : 0 < Real.cos (Real.pi / 7) := by
  apply Real.cos_pos_of_mem_Ioo
  constructor <;> linarith [Real.pi_pos]

private lemma c7NonnegPrimal_psd : c7NonnegPrimal.PosSemidef := by
  have hc : 0 < Real.cos (Real.pi / 7) := cos_pi_div_seven_pos
  have hdecomp : c7NonnegPrimal =
      (7 * (1 + Real.cos (Real.pi / 7)))⁻¹ •
        ((Matrix.of fun i j : Fin 7 =>
            Real.cos (6 * Real.pi * (i.val : ℝ) / 7 - 6 * Real.pi * (j.val : ℝ) / 7)) +
          Real.cos (Real.pi / 7) • Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) := by
    ext i j
    have harg : 6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7 =
        6 * Real.pi * (i.val : ℝ) / 7 - 6 * Real.pi * (j.val : ℝ) / 7 := by ring
    simp only [c7NonnegPrimal, Matrix.smul_apply, Matrix.add_apply, Matrix.of_apply,
      smul_eq_mul, mul_one, harg]
    ring
  rw [hdecomp]
  exact ((posSemidef_cos_sub fun i : Fin 7 => 6 * Real.pi * (i.val : ℝ) / 7).add
    ((posSemidef_allOnes (Fin 7)).smul hc.le)).smul (by positivity)

private lemma c7NonnegPrimal_trace : c7NonnegPrimal.trace = 1 := by
  have hc : 0 < Real.cos (Real.pi / 7) := cos_pi_div_seven_pos
  have hden : 7 * (1 + Real.cos (Real.pi / 7)) ≠ 0 := by positivity
  have hdiag : ∀ i : Fin 7, c7NonnegPrimal i i = (7 : ℝ)⁻¹ := fun i => by
    simp only [c7NonnegPrimal, Matrix.of_apply, sub_self, mul_zero, zero_div, Real.cos_zero]
    field_simp [hden]
  change ∑ i : Fin 7, c7NonnegPrimal i i = 1
  simp_rw [hdiag, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  norm_num

private lemma c7NonnegPrimal_adj_zero :
    ∀ i j : Fin 7, (SimpleGraph.cycleGraph 7).Adj i j → c7NonnegPrimal i j = 0 := by
  intro i j hadj
  have hdiff : ((i.val : ℤ) - (j.val : ℤ)) = 1 ∨ ((i.val : ℤ) - (j.val : ℤ)) = -1 ∨
      ((i.val : ℤ) - (j.val : ℤ)) = 6 ∨ ((i.val : ℤ) - (j.val : ℤ)) = -6 := by
    revert i j hadj
    decide
  have hcos : Real.cos (6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) = -Real.cos (Real.pi / 7) := by
    rcases hdiff with h | h | h | h
    · have hr : (i.val : ℝ) - (j.val : ℝ) = 1 := by exact_mod_cast h
      rw [hr]
      have harg : 6 * Real.pi * 1 / 7 = Real.pi - Real.pi / 7 := by ring
      rw [harg, Real.cos_pi_sub]
    · have hr : (i.val : ℝ) - (j.val : ℝ) = -1 := by exact_mod_cast h
      rw [hr]
      have harg : 6 * Real.pi * (-1) / 7 = -(Real.pi - Real.pi / 7) := by ring
      rw [harg, Real.cos_neg, Real.cos_pi_sub]
    · have hr : (i.val : ℝ) - (j.val : ℝ) = 6 := by exact_mod_cast h
      rw [hr]
      have harg : 6 * Real.pi * 6 / 7 =
          -(Real.pi - Real.pi / 7) + ((3 : ℤ) : ℝ) * (2 * Real.pi) := by
        push_cast; ring
      rw [harg, Real.cos_add_int_mul_two_pi, Real.cos_neg, Real.cos_pi_sub]
    · have hr : (i.val : ℝ) - (j.val : ℝ) = -6 := by exact_mod_cast h
      rw [hr]
      have harg : 6 * Real.pi * (-6) / 7 =
          (Real.pi - Real.pi / 7) + ((-3 : ℤ) : ℝ) * (2 * Real.pi) := by
        push_cast; ring
      rw [harg, Real.cos_add_int_mul_two_pi, Real.cos_pi_sub]
  simp only [c7NonnegPrimal, Matrix.of_apply, hcos, neg_add_cancel, zero_div]

private lemma c7NonnegPrimal_nonneg : ∀ i j : Fin 7, 0 ≤ c7NonnegPrimal i j := by
  intro i j
  have hc : 0 < Real.cos (Real.pi / 7) := cos_pi_div_seven_pos
  have hden_pos : 0 < 7 * (1 + Real.cos (Real.pi / 7)) := by positivity
  simp only [c7NonnegPrimal, Matrix.of_apply]
  refine div_nonneg ?_ hden_pos.le
  have hcases : (i.val : ℤ) - (j.val : ℤ) = 0 ∨
      |((i.val : ℤ) - (j.val : ℤ))| = 1 ∨ |((i.val : ℤ) - (j.val : ℤ))| = 6 ∨
      |((i.val : ℤ) - (j.val : ℤ))| = 2 ∨ |((i.val : ℤ) - (j.val : ℤ))| = 5 ∨
      |((i.val : ℤ) - (j.val : ℤ))| = 3 ∨ |((i.val : ℤ) - (j.val : ℤ))| = 4 := by
    revert i j; decide
  have hcos_abs : ∀ z : ℤ,
      Real.cos (6 * Real.pi * (z : ℝ) / 7) = Real.cos (6 * Real.pi * ((|z| : ℤ) : ℝ) / 7) := by
    intro z
    rcases abs_choice z with h | h
    · rw [h]
    · rw [h]; push_cast
      have hneg : 6 * Real.pi * (-(z : ℝ)) / 7 = -(6 * Real.pi * (z : ℝ) / 7) := by ring
      rw [hneg, Real.cos_neg]
  let d : ℤ := (i.val : ℤ) - (j.val : ℤ)
  have hd_eq : (i.val : ℝ) - (j.val : ℝ) = (d : ℝ) := by simp [d]
  rw [hd_eq, hcos_abs d]
  rcases hcases with h0 | h1 | h6 | h2 | h5 | h3 | h4
  · have h0' : d = 0 := h0
    rw [h0']; simp; linarith
  · have h1r : ((|d| : ℤ) : ℝ) = 1 := by exact_mod_cast (show |d| = 1 from h1)
    rw [h1r, show 6 * Real.pi * 1 / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]; linarith
  · have h6r : ((|d| : ℤ) : ℝ) = 6 := by exact_mod_cast (show |d| = 6 from h6)
    rw [h6r, show 6 * Real.pi * 6 / 7 = -(Real.pi - Real.pi / 7) + ((3 : ℤ) : ℝ) * (2 * Real.pi) by
        push_cast; ring, Real.cos_add_int_mul_two_pi, Real.cos_neg, Real.cos_pi_sub]; linarith
  · have h2r : ((|d| : ℤ) : ℝ) = 2 := by exact_mod_cast (show |d| = 2 from h2)
    rw [h2r, show 6 * Real.pi * 2 / 7 = -(2 * Real.pi / 7) + ((1 : ℤ) : ℝ) * (2 * Real.pi) by
        push_cast; ring, Real.cos_add_int_mul_two_pi, Real.cos_neg]
    have hcos2 : 0 ≤ Real.cos (2 * Real.pi / 7) :=
      Real.cos_nonneg_of_mem_Icc ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
    linarith
  · have h5r : ((|d| : ℤ) : ℝ) = 5 := by exact_mod_cast (show |d| = 5 from h5)
    rw [h5r, show 6 * Real.pi * 5 / 7 = (2 * Real.pi / 7) + ((2 : ℤ) : ℝ) * (2 * Real.pi) by
        push_cast; ring, Real.cos_add_int_mul_two_pi]
    have hcos2 : 0 ≤ Real.cos (2 * Real.pi / 7) :=
      Real.cos_nonneg_of_mem_Icc ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
    linarith
  · have h3r : ((|d| : ℤ) : ℝ) = 3 := by exact_mod_cast (show |d| = 3 from h3)
    rw [h3r, show 6 * Real.pi * 3 / 7 = (Real.pi - 3 * Real.pi / 7) + ((1 : ℤ) : ℝ) * (2 * Real.pi) by
        push_cast; ring, Real.cos_add_int_mul_two_pi, Real.cos_pi_sub]
    have hcos_le : Real.cos (3 * Real.pi / 7) ≤ Real.cos (Real.pi / 7) :=
      Real.cos_le_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
        (by linarith [Real.pi_pos])
    linarith
  · have h4r : ((|d| : ℤ) : ℝ) = 4 := by exact_mod_cast (show |d| = 4 from h4)
    rw [h4r, show 6 * Real.pi * 4 / 7 = -(Real.pi - 3 * Real.pi / 7) + ((2 : ℤ) : ℝ) * (2 * Real.pi) by
        push_cast; ring, Real.cos_add_int_mul_two_pi, Real.cos_neg, Real.cos_pi_sub]
    have hcos_le : Real.cos (3 * Real.pi / 7) ≤ Real.cos (Real.pi / 7) :=
      Real.cos_le_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
        (by linarith [Real.pi_pos])
    linarith

private lemma sum_cos_six_pi_div_seven (i : Fin 7) :
    ∑ j : Fin 7, Real.cos (6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) = 0 := by
  have hpi : Real.sin (3 * Real.pi / 7) ≠ 0 := by
    apply ne_of_gt
    exact Real.sin_pos_of_pos_of_lt_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  -- Permute j ↦ j' = i - j mod 7, reducing to ∑ m : Fin 7, cos(6π m / 7) = 0
  have hshift : ∑ j : Fin 7, Real.cos (6 * Real.pi * ((i.val : ℝ) - (j.val : ℝ)) / 7) =
      ∑ m : Fin 7, Real.cos (6 * Real.pi * (m.val : ℝ) / 7) := by
    refine Fintype.sum_equiv (Equiv.subLeft i) _ _ fun j => ?_
    simp only [Equiv.subLeft_apply]
    have hmod : ∃ q : ℤ, (i.val : ℝ) - (j.val : ℝ) = ((i - j).val : ℝ) + (q : ℝ) * 7 := by
      by_cases hle : j ≤ i
      · refine ⟨0, ?_⟩
        rw [Fin.coe_sub_iff_le.mpr hle]
        have : j.val ≤ i.val := hle
        push_cast; simp [Nat.cast_sub this]
      · have hlt : i < j := lt_of_not_ge hle
        refine ⟨-1, ?_⟩
        rw [Fin.coe_sub_iff_lt.mpr hlt]
        have : i.val < j.val := hlt
        have hi : i.val < 7 := i.isLt
        have hj : j.val < 7 := j.isLt
        push_cast; rw [Nat.cast_sub (by omega), Nat.cast_add]; ring
    rcases hmod with ⟨q, hq⟩
    rw [hq]
    have harg : 6 * Real.pi * (((i - j).val : ℝ) + (q : ℝ) * 7) / 7 =
        6 * Real.pi * ((i - j).val : ℝ) / 7 + ((3 * q : ℤ) : ℝ) * (2 * Real.pi) := by
      push_cast; ring
    rw [harg, Real.cos_add_int_mul_two_pi]
  rw [hshift]
  let f : ℕ → ℝ := fun m => Real.sin ((2 * (m : ℝ) - 1) * (3 * Real.pi / 7))
  have hterm : ∀ m : ℕ, 2 * Real.sin (3 * Real.pi / 7) * Real.cos (6 * Real.pi * (m : ℝ) / 7) =
      f (m + 1) - f m := fun m => by
    rw [Real.two_mul_sin_mul_cos]
    have h1 : 3 * Real.pi / 7 + 6 * Real.pi * (m : ℝ) / 7 =
        (2 * ((m + 1 : ℕ) : ℝ) - 1) * (3 * Real.pi / 7) := by push_cast; ring
    have h2 : 3 * Real.pi / 7 - 6 * Real.pi * (m : ℝ) / 7 =
        -((2 * (m : ℝ) - 1) * (3 * Real.pi / 7)) := by ring
    rw [h1, h2, Real.sin_neg]
    simp only [f]; ring
  have hmul : 2 * Real.sin (3 * Real.pi / 7) * ∑ m : Fin 7, Real.cos (6 * Real.pi * (m.val : ℝ) / 7) = 0 := by
    rw [Finset.mul_sum, Fin.sum_univ_eq_sum_range (fun m =>
      2 * Real.sin (3 * Real.pi / 7) * Real.cos (6 * Real.pi * (m : ℝ) / 7)) 7]
    calc ∑ m ∈ Finset.range 7, 2 * Real.sin (3 * Real.pi / 7) * Real.cos (6 * Real.pi * (m : ℝ) / 7)
        = ∑ m ∈ Finset.range 7, (f (m + 1) - f m) := Finset.sum_congr rfl fun m _ => hterm m
      _ = f 7 - f 0 := Finset.sum_range_sub f 7
      _ = 0 := by
          have hf7 : f 7 = f 0 := by
            simp only [f]
            have harg : (2 * ((7 : ℕ) : ℝ) - 1) * (3 * Real.pi / 7) =
                (2 * ((0 : ℕ) : ℝ) - 1) * (3 * Real.pi / 7) + ((3 : ℤ) : ℝ) * (2 * Real.pi) := by
              push_cast; ring
            rw [harg, Real.sin_add_int_mul_two_pi]
          rw [hf7, sub_self]
  exact (mul_eq_zero.mp hmul).resolve_left (mul_ne_zero two_ne_zero hpi)

private lemma c7NonnegPrimal_sum :
    ∑ i : Fin 7, ∑ j : Fin 7, c7NonnegPrimal i j = lovaszThetaC7 := by
  have hrow : ∀ i : Fin 7, ∑ j : Fin 7, c7NonnegPrimal i j =
      Real.cos (Real.pi / 7) / (1 + Real.cos (Real.pi / 7)) := fun i => by
    simp only [c7NonnegPrimal, Matrix.of_apply, ← Finset.sum_div, Finset.sum_add_distrib,
      sum_cos_six_pi_div_seven i, zero_add, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul]
    have hc : 0 < Real.cos (Real.pi / 7) := cos_pi_div_seven_pos
    field_simp
    norm_num
  simp_rw [hrow, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    lovaszThetaC7]
  ring

/-- Barrier B5 specialized to `C₇`: for every power `d ≥ 0`, Schrijver's `ϑ'(C₇^⊠d)`
collapses identically to `ϑ(C₇)^d`. -/
theorem c7_pow_schrijverTheta_eq (d : ℕ) :
    schrijverTheta (strongPow (SimpleGraph.cycleGraph 7) d) = lovaszThetaC7 ^ d := by
  have h := pow_schrijverTheta_eq_of_nonneg_primal c7LovaszCert c7NonnegPrimal
    c7NonnegPrimal_psd c7NonnegPrimal_trace c7NonnegPrimal_adj_zero c7NonnegPrimal_nonneg
    (by rw [c7NonnegPrimal_sum, inv_inv]) d
  simpa [inv_inv] using h.1

end SchrijverCollapse

section VranaVertexTransitiveCollapse

/-- Barrier B2: For any vertex-transitive finite nonempty graph `G` and any `Aut(G)`-invariant
functional `Φ` that is Jensen-concave on the probability simplex `Δ(V)`, `Φ(P)` is globally
maximized at the uniform distribution `P_unif = (fun _ => |V|⁻¹)`. -/
theorem vrana_vt_simplex_collapse.{u} {V : Type u} [Fintype V] [Nonempty V]
    {G : SimpleGraph V} (hvt : IsVertexTransitive G)
    (Φ : (V → ℝ) → ℝ)
    (hconc : ∀ {ι : Type u} [Fintype ι] (s : Finset ι) (w : ι → ℝ) (Q : ι → V → ℝ),
      (∀ i ∈ s, 0 ≤ w i) → (∑ i ∈ s, w i = 1) →
      (∀ i ∈ s, (∀ v, 0 ≤ Q i v) ∧ ∑ v : V, Q i v = 1) →
      ∑ i ∈ s, w i * Φ (Q i) ≤ Φ (fun v => ∑ i ∈ s, w i * Q i v))
    (hinv : ∀ (σ : Equiv.Perm V), (∀ x y : V, G.Adj (σ x) (σ y) ↔ G.Adj x y) →
      ∀ P : V → ℝ, Φ (fun v => P (σ v)) = Φ P)
    (P : V → ℝ) (hP_nn : ∀ v, 0 ≤ P v) (hP_sum : ∑ v : V, P v = 1) :
    Φ P ≤ Φ (fun _ => (Fintype.card V : ℝ)⁻¹) := by
  classical
  let auts : Finset (Equiv.Perm V) :=
    Finset.univ.filter fun σ : Equiv.Perm V => ∀ x y : V, G.Adj (σ x) (σ y) ↔ G.Adj x y
  have hauts_ne : auts.Nonempty := ⟨1, by simp [auts]⟩
  have hauts_pos : (0 : ℝ) < (auts.card : ℝ) := Nat.cast_pos.mpr hauts_ne.card_pos
  have hfiber : ∀ u v : V,
      (auts.filter fun σ : Equiv.Perm V => σ u = v).card =
        (auts.filter fun σ : Equiv.Perm V => σ u = u).card := by
    intro u v
    obtain ⟨e, he⟩ := hvt u v
    let σ₀ : Equiv.Perm V := e.toEquiv
    have hσ₀_aut : ∀ x y : V, G.Adj (σ₀ x) (σ₀ y) ↔ G.Adj x y := fun x y => e.map_adj_iff
    refine Finset.card_bij (fun σ _ => σ₀.symm * σ) ?_ ?_ ?_
    · intro σ hσ
      simp only [Finset.mem_filter, auts, Finset.mem_univ, true_and] at hσ ⊢
      refine ⟨fun x y => ?_, ?_⟩
      · simp only [Equiv.Perm.mul_apply]
        rw [← hσ₀_aut (σ₀.symm (σ x)) (σ₀.symm (σ y)), σ₀.apply_symm_apply, σ₀.apply_symm_apply,
          hσ.1]
      · simp only [Equiv.Perm.mul_apply, hσ.2]
        exact σ₀.symm_apply_eq.mpr he.symm
    · intro σ₁ _ σ₂ _ h; exact mul_left_cancel h
    · intro τ hτ
      simp only [Finset.mem_filter, auts, Finset.mem_univ, true_and] at hτ
      refine ⟨σ₀ * τ, ?_, ?_⟩
      · simp only [Finset.mem_filter, auts, Finset.mem_univ, true_and]
        refine ⟨fun x y => ?_, ?_⟩
        · simp only [Equiv.Perm.mul_apply, hσ₀_aut, hτ.1]
        · simp only [Equiv.Perm.mul_apply, hτ.2]; exact he
      · change σ₀⁻¹ * (σ₀ * τ) = τ; exact inv_mul_cancel_left _ _
  have hfiber_const : ∀ u v : V,
      Fintype.card V * (auts.filter fun σ : Equiv.Perm V => σ v = u).card = auts.card := by
    intro u v
    have hsum : (∑ w : V, (auts.filter fun σ : Equiv.Perm V => σ v = w).card) = auts.card :=
      (Finset.card_eq_sum_card_fiberwise (f := fun σ : Equiv.Perm V => σ v)
        (s := auts) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)).symm
    calc Fintype.card V * (auts.filter fun σ : Equiv.Perm V => σ v = u).card
        = ∑ _w : V, (auts.filter fun σ : Equiv.Perm V => σ v = u).card := by
            rw [Finset.sum_const_nat fun _ _ => rfl, Finset.card_univ]
      _ = ∑ w : V, (auts.filter fun σ : Equiv.Perm V => σ v = w).card := by
            refine Finset.sum_congr rfl fun w _ => ?_
            rw [hfiber v w, hfiber v u]
      _ = auts.card := hsum
  let w : Equiv.Perm V → ℝ := fun _ => (auts.card : ℝ)⁻¹
  let Q : Equiv.Perm V → V → ℝ := fun σ v => P (σ v)
  have hw_nn : ∀ σ ∈ auts, 0 ≤ w σ := fun _ _ => inv_nonneg.mpr hauts_pos.le
  have hw_sum : ∑ σ ∈ auts, w σ = 1 := by
    simp [w, Finset.sum_const, nsmul_eq_mul, mul_inv_cancel₀ hauts_pos.ne']
  have hQ_dist : ∀ σ ∈ auts, (∀ v, 0 ≤ Q σ v) ∧ ∑ v : V, Q σ v = 1 := fun σ _ =>
    ⟨fun v => hP_nn (σ v), (Fintype.sum_equiv σ _ P (fun _ => rfl)).trans hP_sum⟩
  have hjensen := @hconc (Equiv.Perm V) _ auts w Q hw_nn hw_sum hQ_dist
  have hlhs : ∑ σ ∈ auts, w σ * Φ (Q σ) = Φ P := by
    have hterm : ∀ σ ∈ auts, w σ * Φ (Q σ) = (auts.card : ℝ)⁻¹ * Φ P := fun σ hσ => by
      simp only [auts, Finset.mem_filter, Finset.mem_univ, true_and] at hσ
      rw [hinv σ hσ P]
    rw [Finset.sum_congr rfl hterm, Finset.sum_const, nsmul_eq_mul, ← mul_assoc,
      mul_inv_cancel₀ hauts_pos.ne', one_mul]
  have havg : (fun v => ∑ σ ∈ auts, w σ * Q σ v) = fun _ => (Fintype.card V : ℝ)⁻¹ := by
    ext v
    simp only [w, Q, ← Finset.mul_sum]
    have hsum_v : ∑ σ ∈ auts, P (σ v) =
        ∑ u : V, ((auts.filter fun σ : Equiv.Perm V => σ v = u).card : ℝ) * P u := by
      have hsplit : ∀ σ ∈ auts, P (σ v) = ∑ u : V, if σ v = u then P u else 0 := fun σ _ => by
        symm
        rw [Finset.sum_eq_single (σ v)]
        · simp
        · intro u _ huv; simp [huv.symm]
        · intro hmem; exact absurd (Finset.mem_univ _) hmem
      calc ∑ σ ∈ auts, P (σ v)
          = ∑ σ ∈ auts, ∑ u : V, if σ v = u then P u else 0 :=
              Finset.sum_congr rfl hsplit
        _ = ∑ u : V, ∑ σ ∈ auts, if σ v = u then P u else 0 := Finset.sum_comm
        _ = ∑ u : V, ((auts.filter fun σ : Equiv.Perm V => σ v = u).card : ℝ) * P u := by
              refine Finset.sum_congr rfl fun u _ => ?_
              rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
    have hcard_pos : (0 : ℝ) < (Fintype.card V : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
    have hfib_real : ∀ u : V, ((auts.filter fun σ : Equiv.Perm V => σ v = u).card : ℝ) =
        (auts.card : ℝ) * (Fintype.card V : ℝ)⁻¹ := fun u => by
      have hnat : (Fintype.card V : ℝ) * ((auts.filter fun σ : Equiv.Perm V => σ v = u).card : ℝ) =
          (auts.card : ℝ) := by exact_mod_cast hfiber_const u v
      rw [mul_comm] at hnat
      field_simp [hcard_pos.ne']
      linarith
    rw [hsum_v]
    simp_rw [hfib_real, mul_assoc, ← Finset.mul_sum, hP_sum, mul_one]
    rw [← mul_assoc, inv_mul_cancel₀ hauts_pos.ne', one_mul]
  rw [hlhs, havg] at hjensen
  exact hjensen

end VranaVertexTransitiveCollapse

end ShannonC7
