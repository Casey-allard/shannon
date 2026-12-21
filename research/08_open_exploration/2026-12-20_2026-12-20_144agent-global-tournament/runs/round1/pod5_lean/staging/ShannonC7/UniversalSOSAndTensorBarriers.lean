import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.SmallPowers
import ShannonC7.W2BLower
import ShannonC7.Pow20Lower
import ShannonC7.HigherOrderPartitionRank
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Data.Fin.Tuple.Sort
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Universal Submultiplicativity, Tier-1 SDP Collapse (`O1`), and Tensor Barriers (`O3`)

This module formalizes three major structural obstruction theorems for `Θ(C₇)` discovered in
Phase 1–14:

1. **Universal Submultiplicativity No-Go (Section 1)**:
   Any graph functional `F : ℕ → ℝ` upper-bounding `α(C₇^⊠k)` and satisfying submultiplicativity
   `F (a + b) ≤ F a * F b` must satisfy `108 ≤ F 2 ^ 2`, `(21 / 2 : ℝ) < F 2`, and
   `(shannonCapacity (SimpleGraph.cycleGraph 7)) ^ d ≤ F d` (hence `≥ w2b^d`) for all `d ≥ 1`.
   This rules out any submultiplicative extension of `SA₂+PSD = 10`, `Tier 1 = 10.50`,
   or 3-point Terwilliger `C₇^⊠2` relaxations (`10.259`, `10.162`, `10.012`).

2. **Theorem O1 — Exact `Tier1a` (`SA₁ + PSD + 2^k`-Box) Collapse to `ϑ(C₇)^(4q)` (Section 2)**:
   For `IsTier1aFeasible` (symmetric, PSD, entrywise nonnegative, unit diagonal, non-edge zero,
   and all `2^k`-box clique sums `≤ 1`), we prove exact Kronecker-product closure, prove the exact
   rational cubic enclosure `90096 / 100000 < cos (π / 7) < 90097 / 100000`, construct an explicit
   exact `ℚ(cos (π / 7))` Fourier-cosine certificate `M4` on `C₇^⊠4` achieving `lovaszThetaC7 ^ 4`,
   and deduce exact collapse `tier1aObj (4 * q) M = lovaszThetaC7 ^ (4 * q)` for all `q ≥ 1`.

3. **Theorem O3 — Low-Degree Boolean & Coppersmith–Winograd Tensor Barriers (Section 3)**:
   - **O3a (`no_low_degree_clique_tensor`)**: Over any field `F` of characteristic `0`, no clique
     tensor of order `m ≥ 3` on any graph with a non-edge can have Boolean polynomial degree `≤ m - 2`.
   - **O3b (`cwTensor_hasSliceRankLe_three`, `c7_no_cwTensor_restriction`)**: The Coppersmith–Winograd
     tensor `CW_q` has slice rank `≤ 3` over every field `F`, preserved under arbitrary multilinear
     restrictions, so no clique tensor of `C₇`, `C₇^⊠2`, or `C₇^⊠3` can arise from `CW_q`.
-/

namespace ShannonC7

open scoped BigOperators Kronecker
open Polynomial

/-! ## Section 1: Universal Submultiplicativity No-Go -/

private lemma submult_pow_iter {F : ℕ → ℝ}
    (hsub : ∀ a b, 1 ≤ a → 1 ≤ b → F (a + b) ≤ F a * F b)
    (hnn : ∀ k, 1 ≤ k → 0 ≤ F k) {d n : ℕ} (hd : 1 ≤ d) (hn : 1 ≤ n) :
    F (n * d) ≤ (F d) ^ n := by
  induction n with
  | zero => exact absurd hn (by decide)
  | succ k ih =>
      by_cases hk0 : k = 0
      · subst hk0
        simp
      · have hk1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hk0
        have hkd : 1 ≤ k * d := Nat.mul_pos hk1 hd
        have hstep := hsub (k * d) d hkd hd
        have h1 : k * d + d = (k + 1) * d := by ring
        rw [h1] at hstep
        have hmul := mul_le_mul_of_nonneg_right (ih hk1) (hnn d hd)
        rw [← pow_succ] at hmul
        exact hstep.trans hmul

/-- Any submultiplicative upper bound on `α(C₇^⊠k)` satisfies `108 ≤ F 2 ^ 2`, eliminating
`SA₂+PSD = 10` and 3-point Terwilliger bounds `< √108 ≈ 10.3923`. -/
theorem submult_bound_c7_pow2_sq_ge_108 {F : ℕ → ℝ}
    (hub : ∀ k, 1 ≤ k → ((strongPowPi (SimpleGraph.cycleGraph 7) k).indepNum : ℝ) ≤ F k)
    (hsub : ∀ a b, 1 ≤ a → 1 ≤ b → F (a + b) ≤ F a * F b) :
    (108 : ℝ) ≤ F 2 ^ 2 := by
  have h108 : (108 : ℝ) ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum : ℝ) := by
    exact_mod_cast alpha_c7_pow4_ge
  have hF4 : ((strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum : ℝ) ≤ F 4 := hub 4 (by decide)
  have hF22 : F 4 ≤ F 2 * F 2 := hsub 2 2 (by decide) (by decide)
  nlinarith

/-- Any nonnegative submultiplicative upper bound on `α(C₇^⊠k)` strictly exceeds `21 / 2 = 10.5`
at `k = 2` (from `α(C₇^⊠10) ≥ 134,753 > (21/2)^5`). -/
theorem submult_bound_c7_pow2_gt_tier1 {F : ℕ → ℝ}
    (hub : ∀ k, 1 ≤ k → ((strongPowPi (SimpleGraph.cycleGraph 7) k).indepNum : ℝ) ≤ F k)
    (hsub : ∀ a b, 1 ≤ a → 1 ≤ b → F (a + b) ≤ F a * F b)
    (hnn : ∀ k, 1 ≤ k → 0 ≤ F k) :
    (21 : ℝ) / 2 < F 2 := by
  have h10 : (134753 : ℝ) ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum : ℝ) := by
    exact_mod_cast alpha_c7_pow10_ge_134753
  have hF10 : ((strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum : ℝ) ≤ F 10 :=
    hub 10 (by decide)
  have hpow : F (5 * 2) ≤ (F 2) ^ 5 := submult_pow_iter hsub hnn (by decide) (by decide)
  have hlt : ((21 : ℝ) / 2) ^ 5 < (F 2) ^ 5 := by
    have hnum : ((21 : ℝ) / 2) ^ 5 < (134753 : ℝ) := by norm_num
    exact hnum.trans_le (h10.trans (hF10.trans (by simpa using hpow)))
  by_contra hle
  push Not at hle
  have hle_pow : (F 2) ^ 5 ≤ ((21 : ℝ) / 2) ^ 5 := pow_le_pow_left₀ (hnn 2 (by decide)) hle 5
  exact absurd hlt (not_lt.mpr hle_pow)

/-- Every nonnegative submultiplicative upper bound `F` on `α(C₇^⊠k)` dominates `Θ(C₇)^d`
for every `d ≥ 1`. -/
theorem submult_bound_c7_pow_ge_shannonCapacity_pow {F : ℕ → ℝ}
    (hub : ∀ k, 1 ≤ k → ((strongPowPi (SimpleGraph.cycleGraph 7) k).indepNum : ℝ) ≤ F k)
    (hsub : ∀ a b, 1 ≤ a → 1 ≤ b → F (a + b) ≤ F a * F b)
    (hnn : ∀ k, 1 ≤ k → 0 ≤ F k) {d : ℕ} (hd : 1 ≤ d) :
    shannonCapacity (SimpleGraph.cycleGraph 7) ^ d ≤ F d := by
  have hFd : 0 ≤ F d := hnn d hd
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr hd
  let B : ℝ := (F d) ^ (1 / (d : ℝ))
  have hB_nn : 0 ≤ B := Real.rpow_nonneg hFd _
  have hB_pow : B ^ d = F d := by
    dsimp [B]
    rw [← Real.rpow_natCast, ← Real.rpow_mul hFd, one_div_mul_cancel hd_pos.ne', Real.rpow_one]
  have hcap_le : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ B := by
    refine shannonCapacity_le (SimpleGraph.cycleGraph 7) hB_nn fun m hm => ?_
    have hm1 : 1 ≤ m := hm
    -- α(G^m)^d ≤ α(G^(m*d)) ≤ F (m*d) ≤ (F d)^m
    have hind : ((strongPow (SimpleGraph.cycleGraph 7) m).indepNum) ^ d ≤
        (strongPow (SimpleGraph.cycleGraph 7) (m * d)).indepNum := by
      have hind_gen : ∀ t : ℕ, 1 ≤ t → ((strongPow (SimpleGraph.cycleGraph 7) m).indepNum) ^ t ≤
          (strongPow (SimpleGraph.cycleGraph 7) (m * t)).indepNum := by
        intro t ht
        induction t with
        | zero => exact absurd ht (by decide)
        | succ k ih =>
            by_cases hk0 : k = 0
            · rw [hk0, zero_add, mul_one, pow_one]
            · have hk1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hk0
              have hadd := strongPow_indepNum_mul_le (SimpleGraph.cycleGraph 7) (m * k) m
              have hmul_eq : m * k + m = m * (k + 1) := by ring
              rw [hmul_eq] at hadd
              have hpow_le := Nat.mul_le_mul_right ((strongPow (SimpleGraph.cycleGraph 7) m).indepNum) (ih hk1)
              rw [← pow_succ] at hpow_le
              exact hpow_le.trans hadd
      exact hind_gen d hd
    have hindR : (((strongPow (SimpleGraph.cycleGraph 7) m).indepNum : ℝ)) ^ d ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) (m * d)).indepNum : ℝ) := by
      rw [← strongPow_indepNum_eq_pi]
      exact_mod_cast hind
    have hFm : ((strongPowPi (SimpleGraph.cycleGraph 7) (m * d)).indepNum : ℝ) ≤ F (m * d) :=
      hub (m * d) (Nat.mul_pos hm1 hd)
    have hsubm : F (m * d) ≤ (F d) ^ m := submult_pow_iter hsub hnn hd hm1
    have hcomb : (((strongPow (SimpleGraph.cycleGraph 7) m).indepNum : ℝ)) ^ d ≤ (B ^ d) ^ m := by
      rw [hB_pow]
      exact hindR.trans (hFm.trans hsubm)
    rw [← pow_mul, mul_comm d m, pow_mul] at hcomb
    by_contra hlt
    push Not at hlt
    have hgt : ((B ^ m) ^ d : ℝ) < (((strongPow (SimpleGraph.cycleGraph 7) m).indepNum : ℝ)) ^ d :=
      pow_lt_pow_left₀ hlt (pow_nonneg hB_nn m) (Nat.pos_iff_ne_zero.mp hd)
    exact absurd hcomb (not_le.mpr hgt)
  calc
    shannonCapacity (SimpleGraph.cycleGraph 7) ^ d ≤ B ^ d :=
      pow_le_pow_left₀ (shannonCapacity_nonneg _) hcap_le d
    _ = F d := hB_pow

theorem submult_bound_c7_pow_ge_w2b_pow {F : ℕ → ℝ}
    (hub : ∀ k, 1 ≤ k → ((strongPowPi (SimpleGraph.cycleGraph 7) k).indepNum : ℝ) ≤ F k)
    (hsub : ∀ a b, 1 ≤ a → 1 ≤ b → F (a + b) ≤ F a * F b)
    (hnn : ∀ k, 1 ≤ k → 0 ≤ F k) {d : ℕ} (hd : 1 ≤ d) :
    ((c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ)) ^ d ≤ F d := by
  have hw := shannon_capacity_c7_lower_w2b
  have hw_nn : 0 ≤ (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) := by
    positivity
  exact (pow_le_pow_left₀ hw_nn hw d).trans
    (submult_bound_c7_pow_ge_shannonCapacity_pow hub hsub hnn hd)


/-! ## Section 2: Theorem O1 — Exact `Tier1a` (`SA₁ + PSD + 2^k`-Box) Collapse on `C₇^⊠(4q)` -/

/-- A `2^k` unit-cube box in `(Fin k → ZMod 7)` anchored at base vertex `u`:
every vertex `v` in `boxFinset u` has `v j ∈ {u j, u j + 1}` for each coordinate `j`. -/
def boxFinset {k : ℕ} (u : Fin k → ZMod 7) : Finset (Fin k → ZMod 7) :=
  Finset.univ.filter fun v => ∀ j : Fin k, v j = u j ∨ v j = u j + 1

/-- Every pair of distinct vertices in `boxFinset u` is adjacent in `strongPowPi C7 k`. -/
theorem boxFinset_isClique {k : ℕ} (u : Fin k → ZMod 7) :
    (strongPowPi C7 k).IsClique (boxFinset u : Set (Fin k → ZMod 7)) := by
  intro x hx y hy hxy
  simp only [Finset.mem_coe, boxFinset, Finset.mem_filter, Finset.mem_univ, true_and] at hx hy
  refine ⟨hxy, fun j => ?_⟩
  rcases hx j with hxj | hxj <;> rcases hy j with hyj | hyj
  · left; rw [hxj, hyj]
  · right; rw [hxj, hyj]; exact c7_adj_add_one (u j)
  · right; rw [hxj, hyj]; exact (c7_adj_add_one (u j)).symm
  · left; rw [hxj, hyj]

/-- `Tier1a` SDP feasibility on `C₇^⊠k`: symmetric, PSD, entrywise nonnegative, unit diagonal,
zero on edges, and satisfying every `2^k`-box clique constraint `∑ v ∈ boxFinset u, M w v ≤ 1`. -/
structure IsTier1aFeasible (k : ℕ) (M : Matrix (Fin k → ZMod 7) (Fin k → ZMod 7) ℝ) : Prop where
  psd : M.PosSemidef
  nonneg : ∀ w v, 0 ≤ M w v
  diag_one : ∀ w, M w w = 1
  adj_zero : ∀ w v, (strongPowPi C7 k).Adj w v → M w v = 0
  box_le : ∀ w u, ∑ v ∈ boxFinset u, M w v ≤ 1

/-- Normalized `Tier1a` objective `(∑ w, ∑ v, M w v) / 7^k`. -/
noncomputable def tier1aObj (k : ℕ) (M : Matrix (Fin k → ZMod 7) (Fin k → ZMod 7) ℝ) : ℝ :=
  (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, M w v) / (7 : ℝ) ^ k

/-- Every nonempty independent set `I` of `C₇^⊠k` induces a feasible `Tier1a` matrix whose
`tier1aObj` equals `I.card`. -/
theorem IsTier1aFeasible.ofIndepSet {k : ℕ} {I : Finset (Fin k → ZMod 7)}
    (hI : (strongPowPi C7 k).IsIndepSet (I : Set (Fin k → ZMod 7))) (hne : I.Nonempty) :
    let M : Matrix (Fin k → ZMod 7) (Fin k → ZMod 7) ℝ :=
      Matrix.of fun w v =>
        (∑ x : Fin k → ZMod 7, if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) / (I.card : ℝ)
    IsTier1aFeasible k M ∧ tier1aObj k M = (I.card : ℝ) := by
  classical
  intro M
  have hcard_pos : (0 : ℝ) < (I.card : ℝ) := Nat.cast_pos.mpr hne.card_pos
  have hshift_card : ∀ w : Fin k → ZMod 7,
      (∑ x : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) = (I.card : ℝ) := by
    intro w
    have heq : (∑ x : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) =
        ∑ y : Fin k → ZMod 7, if y ∈ I then (1 : ℝ) else 0 :=
      Fintype.sum_equiv (Equiv.addRight w) _ _ (fun _ => rfl)
    rw [heq]
    simp [Finset.sum_ite_mem]
  have hfeas : IsTier1aFeasible k M := by
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
      · exact Matrix.isHermitian_iff_isSymm.mpr (Matrix.IsSymm.ext fun w v => by
          simp only [M, Matrix.of_apply, and_comm])
      · intro y
        have hq :
            star y ⬝ᵥ M.mulVec y =
              (∑ x : Fin k → ZMod 7,
                (∑ w : Fin k → ZMod 7, y w * (if x + w ∈ I then (1 : ℝ) else 0)) ^ 2) / (I.card : ℝ) := by
          simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, M, Matrix.of_apply,
            div_eq_mul_inv]
          have h1 :
              (∑ w : Fin k → ZMod 7, y w * ∑ v : Fin k → ZMod 7,
                  ((∑ x : Fin k → ZMod 7, if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) * (I.card : ℝ)⁻¹) * y v) =
                (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7,
                    (y w * (if x + w ∈ I then (1 : ℝ) else 0)) *
                      (y v * (if x + v ∈ I then (1 : ℝ) else 0))) * (I.card : ℝ)⁻¹ := by
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun w _ => ?_
            rw [Finset.mul_sum, Finset.sum_mul]
            refine Finset.sum_congr rfl fun v _ => ?_
            simp only [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun x _ => ?_
            by_cases hw : x + w ∈ I <;> by_cases hv : x + v ∈ I <;> (simp [hw, hv]; try ring)
          have h2 :
              (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7,
                  (y w * (if x + w ∈ I then (1 : ℝ) else 0)) *
                    (y v * (if x + v ∈ I then (1 : ℝ) else 0))) =
                ∑ x : Fin k → ZMod 7,
                  (∑ w : Fin k → ZMod 7, y w * (if x + w ∈ I then (1 : ℝ) else 0)) ^ 2 := by
            have hswap1 :
                (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7,
                    (y w * (if x + w ∈ I then (1 : ℝ) else 0)) *
                      (y v * (if x + v ∈ I then (1 : ℝ) else 0))) =
                  ∑ w : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7,
                    (y w * (if x + w ∈ I then (1 : ℝ) else 0)) *
                      (y v * (if x + v ∈ I then (1 : ℝ) else 0)) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_comm
            rw [hswap1, Finset.sum_comm]
            refine Finset.sum_congr rfl fun x _ => ?_
            rw [sq, Finset.sum_mul]
            exact Finset.sum_congr rfl fun w _ => (Finset.mul_sum _ _ _).symm
          rw [h1, h2]
        rw [hq]
        exact div_nonneg (Finset.sum_nonneg fun x _ => sq_nonneg _) hcard_pos.le
    · intro w v
      refine div_nonneg (Finset.sum_nonneg fun x _ => ?_) hcard_pos.le
      split_ifs <;> norm_num
    · intro w
      simp only [M, Matrix.of_apply, and_self, hshift_card w, div_self hcard_pos.ne']
    · intro w v hadj
      simp only [M, Matrix.of_apply]
      have hzero : ∀ x : Fin k → ZMod 7, ¬ (x + w ∈ I ∧ x + v ∈ I) := by
        rintro x ⟨hxw, hxv⟩
        have hne : x + w ≠ x + v := fun h => hadj.ne (add_left_cancel h)
        have hadjx : (strongPowPi C7 k).Adj (x + w) (x + v) := by
          refine ⟨hne, fun j => ?_⟩
          rcases hadj.2 j with h | h
          · left; simp [h]
          · right
            rcases h with h1 | h1 <;> [left; right] <;>
              simpa [Pi.add_apply, add_sub_add_left_eq_sub] using h1
        exact hI hxw hxv hne hadjx
      simp [hzero]
    · intro w u
      have hbox_le_1 : ∀ x : Fin k → ZMod 7,
          (∑ v ∈ boxFinset u, if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) ≤
            (if x + w ∈ I then (1 : ℝ) else 0) := by
        intro x
        by_cases hxw : x + w ∈ I
        · simp only [hxw, true_and, ↓reduceIte]
          have hle1 : ((boxFinset u).filter (fun v => x + v ∈ I)).card ≤ 1 := by
            rw [Finset.card_le_one]
            intro v₁ hv₁ v₂ hv₂
            simp only [Finset.mem_filter] at hv₁ hv₂
            by_contra hne
            have hcl : (strongPowPi C7 k).Adj v₁ v₂ := boxFinset_isClique u hv₁.1 hv₂.1 hne
            have hne' : x + v₁ ≠ x + v₂ := fun h => hne (add_left_cancel h)
            have hadj' : (strongPowPi C7 k).Adj (x + v₁) (x + v₂) := by
              refine ⟨hne', fun j => ?_⟩
              rcases hcl.2 j with h | h
              · left; simp [h]
              · right; rcases h with h1 | h1 <;> [left; right] <;>
                  simpa [Pi.add_apply, add_sub_add_left_eq_sub] using h1
            exact hI hv₁.2 hv₂.2 hne' hadj'
          calc
            (∑ v ∈ boxFinset u, if x + v ∈ I then (1 : ℝ) else 0)
              = (((boxFinset u).filter (fun v => x + v ∈ I)).card : ℝ) := by
                  simp
            _ ≤ 1 := by exact_mod_cast hle1
        · simp [hxw]
      calc
        ∑ v ∈ boxFinset u, M w v
          = (∑ x : Fin k → ZMod 7, ∑ v ∈ boxFinset u,
              if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) / (I.card : ℝ) := by
              simp only [M, Matrix.of_apply, ← Finset.sum_div]
              rw [Finset.sum_comm]
        _ ≤ (∑ x : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) / (I.card : ℝ) := by
              exact div_le_div_of_nonneg_right (Finset.sum_le_sum fun x _ => hbox_le_1 x) hcard_pos.le
        _ = 1 := by rw [hshift_card w, div_self hcard_pos.ne']
  refine ⟨hfeas, ?_⟩
  have hsum :
      (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, M w v) = (7 : ℝ) ^ k * (I.card : ℝ) := by
    simp only [M, Matrix.of_apply, ← Finset.sum_div]
    have hsw :
        (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7,
            if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) =
          ∑ x : Fin k → ZMod 7,
            (∑ w : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) *
            (∑ v : Fin k → ZMod 7, if x + v ∈ I then (1 : ℝ) else 0) := by
      have hcommA :
          (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7,
              if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) =
            ∑ w : Fin k → ZMod 7, ∑ x : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7,
              if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0 :=
        Finset.sum_congr rfl fun _ _ => Finset.sum_comm
      rw [hcommA, Finset.sum_comm]
      refine Finset.sum_congr rfl fun x _ => ?_
      have hind :
          (∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7,
              if x + w ∈ I ∧ x + v ∈ I then (1 : ℝ) else 0) =
            ∑ w : Fin k → ZMod 7, ∑ v : Fin k → ZMod 7,
              (if x + w ∈ I then (1 : ℝ) else 0) * (if x + v ∈ I then (1 : ℝ) else 0) := by
        refine Finset.sum_congr rfl fun w _ => Finset.sum_congr rfl fun v _ => ?_
        by_cases hw : x + w ∈ I <;> by_cases hv : x + v ∈ I <;> simp [hw, hv]
      rw [hind, Finset.sum_mul]
      exact Finset.sum_congr rfl fun _ _ => (Finset.mul_sum _ _ _).symm
    rw [hsw]
    have hxconst : ∀ x : Fin k → ZMod 7,
        (∑ w : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) *
          (∑ v : Fin k → ZMod 7, if x + v ∈ I then (1 : ℝ) else 0) = (I.card : ℝ) * (I.card : ℝ) := by
      intro x
      have hcs : (∑ w : Fin k → ZMod 7, if x + w ∈ I then (1 : ℝ) else 0) = (I.card : ℝ) := by
        have heq := Fintype.sum_equiv (Equiv.addLeft x)
          (fun w => if (Equiv.addLeft x) w ∈ I then (1 : ℝ) else 0)
          (fun y => if y ∈ I then (1 : ℝ) else 0) (fun _ => rfl)
        simp only [Equiv.coe_addLeft, Finset.sum_ite_mem, Finset.univ_inter] at heq
        exact heq.trans (by simp)
      rw [hcs]
    simp_rw [hxconst, Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_fin,
      ZMod.card, nsmul_eq_mul]
    rw [← mul_assoc, mul_div_assoc, div_self hcard_pos.ne', mul_one]
    push_cast; ring
  rw [tier1aObj, hsum, mul_div_cancel_left₀ _ (by positivity)]

/-- Splitting equivalence between `(Fin (a + b) → ZMod 7)` and `(Fin a → ZMod 7) × (Fin b → ZMod 7)`. -/
def splitFinEquiv (a b : ℕ) : (Fin (a + b) → ZMod 7) ≃ (Fin a → ZMod 7) × (Fin b → ZMod 7) where
  toFun v := (fun i => v (Fin.castAdd b i), fun j => v (Fin.natAdd a j))
  invFun p i := Fin.addCases p.1 p.2 i
  left_inv v := by
    ext i
    refine Fin.addCases (fun i₁ => ?_) (fun i₂ => ?_) i <;> simp
  right_inv p := by
    ext i <;> simp

/-- Kronecker product of two `Tier1a` matrices across `a + b` coordinates. -/
noncomputable def kronC7 {a b : ℕ}
    (M : Matrix (Fin a → ZMod 7) (Fin a → ZMod 7) ℝ)
    (N : Matrix (Fin b → ZMod 7) (Fin b → ZMod 7) ℝ) :
    Matrix (Fin (a + b) → ZMod 7) (Fin (a + b) → ZMod 7) ℝ :=
  Matrix.submatrix (M ⊗ₖ N) (splitFinEquiv a b) (splitFinEquiv a b)

theorem IsTier1aFeasible.kronecker {a b : ℕ}
    {M : Matrix (Fin a → ZMod 7) (Fin a → ZMod 7) ℝ}
    {N : Matrix (Fin b → ZMod 7) (Fin b → ZMod 7) ℝ}
    (hM : IsTier1aFeasible a M) (hN : IsTier1aFeasible b N) :
    IsTier1aFeasible (a + b) (kronC7 M N) ∧
      tier1aObj (a + b) (kronC7 M N) = tier1aObj a M * tier1aObj b N := by
  have hbox_eq : ∀ u : Fin (a + b) → ZMod 7,
      (boxFinset u).image (splitFinEquiv a b) =
        boxFinset (splitFinEquiv a b u).1 ×ˢ boxFinset (splitFinEquiv a b u).2 := by
    intro u
    ext ⟨v₁, v₂⟩
    simp only [Finset.mem_image, Finset.mem_product, boxFinset, Finset.mem_filter,
      Finset.mem_univ, true_and]
    constructor
    · rintro ⟨v, hv, heq⟩
      have h1 : ∀ i : Fin a, v₁ i = (splitFinEquiv a b u).1 i ∨
          v₁ i = (splitFinEquiv a b u).1 i + 1 := by
        intro i
        have hi := hv (Fin.castAdd b i)
        have hf : v (Fin.castAdd b i) = v₁ i := congrFun (congrArg Prod.fst heq) i
        simpa [splitFinEquiv, hf] using hi
      have h2 : ∀ j : Fin b, v₂ j = (splitFinEquiv a b u).2 j ∨
          v₂ j = (splitFinEquiv a b u).2 j + 1 := by
        intro j
        have hj := hv (Fin.natAdd a j)
        have hs : v (Fin.natAdd a j) = v₂ j := congrFun (congrArg Prod.snd heq) j
        simpa [splitFinEquiv, hs] using hj
      exact ⟨h1, h2⟩
    · rintro ⟨h₁, h₂⟩
      refine ⟨(splitFinEquiv a b).symm (v₁, v₂), fun i => ?_, (splitFinEquiv a b).apply_symm_apply _⟩
      refine Fin.addCases (fun i₁ => ?_) (fun i₂ => ?_) i
      · simpa [splitFinEquiv] using h₁ i₁
      · simpa [splitFinEquiv] using h₂ i₂
  refine ⟨⟨?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · exact (hM.psd.kronecker hN.psd).submatrix (splitFinEquiv a b)
  · intro w v
    simp only [kronC7, Matrix.submatrix_apply, Matrix.kroneckerMap_apply]
    exact mul_nonneg (hM.nonneg _ _) (hN.nonneg _ _)
  · intro w
    simp only [kronC7, Matrix.submatrix_apply, Matrix.kroneckerMap_apply, hM.diag_one, hN.diag_one,
      one_mul]
  · intro w v hadj
    simp only [kronC7, Matrix.submatrix_apply, Matrix.kroneckerMap_apply]
    have hnot_eq : w ≠ v := hadj.ne
    have hsplit : (splitFinEquiv a b w) ≠ (splitFinEquiv a b v) :=
      fun h => hnot_eq ((splitFinEquiv a b).injective h)
    have h1 : (splitFinEquiv a b w).1 = (splitFinEquiv a b v).1 ∨
        (strongPowPi C7 a).Adj (splitFinEquiv a b w).1 (splitFinEquiv a b v).1 := by
      by_cases he : (splitFinEquiv a b w).1 = (splitFinEquiv a b v).1
      · exact Or.inl he
      · refine Or.inr ⟨he, fun i => hadj.2 (Fin.castAdd b i)⟩
    have h2 : (splitFinEquiv a b w).2 = (splitFinEquiv a b v).2 ∨
        (strongPowPi C7 b).Adj (splitFinEquiv a b w).2 (splitFinEquiv a b v).2 := by
      by_cases he : (splitFinEquiv a b w).2 = (splitFinEquiv a b v).2
      · exact Or.inl he
      · refine Or.inr ⟨he, fun j => hadj.2 (Fin.natAdd a j)⟩
    rcases h1 with h1e | h1a
    · rcases h2 with h2e | h2a
      · exact False.elim (hsplit (Prod.ext h1e h2e))
      · rw [hN.adj_zero _ _ h2a, mul_zero]
    · rw [hM.adj_zero _ _ h1a, zero_mul]
  · intro w u
    have himg := hbox_eq u
    have hinj := (splitFinEquiv a b).injective
    have hsum :
        (∑ v ∈ boxFinset u, kronC7 M N w v) =
          ∑ p ∈ (boxFinset u).image (splitFinEquiv a b),
            (M (splitFinEquiv a b w).1 p.1) * (N (splitFinEquiv a b w).2 p.2) := by
      rw [Finset.sum_image (fun x _ y _ h => hinj h)]
      refine Finset.sum_congr rfl fun v _ => ?_
      simp [kronC7, Matrix.kroneckerMap_apply]
    rw [hsum, himg, Finset.sum_product]
    simp_rw [← Finset.mul_sum]
    rw [← Finset.sum_mul]
    have hb1 : ∑ p₁ ∈ boxFinset (splitFinEquiv a b u).1, M (splitFinEquiv a b w).1 p₁ ≤ 1 :=
      hM.box_le _ _
    have hb2 : ∑ p₂ ∈ boxFinset (splitFinEquiv a b u).2, N (splitFinEquiv a b w).2 p₂ ≤ 1 :=
      hN.box_le _ _
    have hnn1 : 0 ≤ ∑ p₁ ∈ boxFinset (splitFinEquiv a b u).1, M (splitFinEquiv a b w).1 p₁ :=
      Finset.sum_nonneg fun p₁ _ => hM.nonneg _ _
    have hnn2 : 0 ≤ ∑ p₂ ∈ boxFinset (splitFinEquiv a b u).2, N (splitFinEquiv a b w).2 p₂ :=
      Finset.sum_nonneg fun p₂ _ => hN.nonneg _ _
    exact mul_le_one₀ hb1 hnn2 hb2
  · have hsum_re :
        (∑ w : Fin (a + b) → ZMod 7, ∑ v : Fin (a + b) → ZMod 7, kronC7 M N w v) =
          (∑ w₁ : Fin a → ZMod 7, ∑ v₁ : Fin a → ZMod 7, M w₁ v₁) *
          (∑ w₂ : Fin b → ZMod 7, ∑ v₂ : Fin b → ZMod 7, N w₂ v₂) := by
      have heq_w := Fintype.sum_equiv (splitFinEquiv a b)
        (fun w => ∑ v : Fin (a + b) → ZMod 7, kronC7 M N w v)
        (fun p => ∑ v : Fin (a + b) → ZMod 7, (M p.1 (splitFinEquiv a b v).1) * (N p.2 (splitFinEquiv a b v).2))
        (fun w => by
          refine Finset.sum_congr rfl fun v _ => ?_
          simp [kronC7, Matrix.kroneckerMap_apply])
      rw [heq_w]
      have heq_v : ∀ p : (Fin a → ZMod 7) × (Fin b → ZMod 7),
          (∑ v : Fin (a + b) → ZMod 7, M p.1 (splitFinEquiv a b v).1 * N p.2 (splitFinEquiv a b v).2) =
            (∑ v₁ : Fin a → ZMod 7, M p.1 v₁) * (∑ v₂ : Fin b → ZMod 7, N p.2 v₂) := by
        intro p
        rw [Fintype.sum_equiv (splitFinEquiv a b) _ (fun q => M p.1 q.1 * N p.2 q.2) (fun _ => rfl)]
        rw [Fintype.sum_prod_type, Finset.sum_mul]
        refine Finset.sum_congr rfl fun v₁ _ => ?_
        dsimp only
        rw [← Finset.mul_sum]
      simp_rw [heq_v, Fintype.sum_prod_type]
      calc
        ∑ w₁, ∑ w₂, (∑ v₁, M w₁ v₁) * (∑ v₂, N w₂ v₂)
          = ∑ w₁, (∑ v₁, M w₁ v₁) * ∑ w₂, ∑ v₂, N w₂ v₂ := by
              refine Finset.sum_congr rfl fun w₁ _ => (Finset.mul_sum _ _ _).symm
        _ = (∑ w₁, ∑ v₁, M w₁ v₁) * (∑ w₂, ∑ v₂, N w₂ v₂) := (Finset.sum_mul _ _ _).symm
    rw [tier1aObj, tier1aObj, tier1aObj, hsum_re, pow_add]
    ring

/-! ### Exact Cubic Enclosure for `cos (π / 7)` and Exact `ℤ[c]` Certificate `M4` -/

theorem cos_pi_div_seven_bounds :
    (90096 : ℝ) / 100000 < Real.cos (Real.pi / 7) ∧
      Real.cos (Real.pi / 7) < (90097 : ℝ) / 100000 := by
  let c := Real.cos (Real.pi / 7)
  have hpi : 0 < Real.pi := Real.pi_pos
  have hc_lt_one : c < 1 := by
    have hlt := Real.cos_lt_cos_of_nonneg_of_le_pi (le_refl 0)
      (by linarith : Real.pi / 7 ≤ Real.pi) (by positivity : (0 : ℝ) < Real.pi / 7)
    rw [Real.cos_zero] at hlt
    exact hlt
  have hc_gt_34 : (3 : ℝ) / 4 < c := by
    have h6_pos : 0 < Real.cos (Real.pi / 6) :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    have h6 : (3 : ℝ) / 4 < Real.cos (Real.pi / 6) := by
      nlinarith [Real.sq_cos_pi_div_six, h6_pos]
    exact h6.trans (Real.cos_lt_cos_of_nonneg_of_le_pi (by linarith) (by linarith) (by linarith))
  have hcub := cos_pi_div_seven_cubic
  change 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 = 0 at hcub
  constructor
  · let a : ℝ := (90096 : ℝ) / 100000
    have hpa : 8 * a ^ 3 - 4 * a ^ 2 - 4 * a + 1 < 0 := by norm_num [a]
    have hfac : (c - a) * (8 * (c ^ 2 + c * a + a ^ 2) - 4 * (c + a) - 4) =
        -(8 * a ^ 3 - 4 * a ^ 2 - 4 * a + 1) := by
      linear_combination hcub
    have hc2_lo : (9 : ℝ) / 16 < c ^ 2 := by nlinarith [hc_gt_34]
    have hca_lo : (3 : ℝ) / 4 * a < c * a := by
      have ha_pos : 0 < a := by norm_num [a]
      exact mul_lt_mul_of_pos_right hc_gt_34 ha_pos
    have hpos : 0 < 8 * (c ^ 2 + c * a + a ^ 2) - 4 * (c + a) - 4 := by
      norm_num [a] at hca_lo ⊢
      linarith
    have hca : 0 < (c - a) * (8 * (c ^ 2 + c * a + a ^ 2) - 4 * (c + a) - 4) := by linarith
    exact sub_pos.mp (pos_of_mul_pos_left hca hpos.le)
  · let b : ℝ := (90097 : ℝ) / 100000
    have hpb : 0 < 8 * b ^ 3 - 4 * b ^ 2 - 4 * b + 1 := by norm_num [b]
    have hfac : (b - c) * (8 * (b ^ 2 + b * c + c ^ 2) - 4 * (b + c) - 4) =
        8 * b ^ 3 - 4 * b ^ 2 - 4 * b + 1 := by
      linear_combination -hcub
    have hc2_lo : (9 : ℝ) / 16 < c ^ 2 := by nlinarith [hc_gt_34]
    have hbc_lo : (3 : ℝ) / 4 * b < b * c := by
      have hb_pos : 0 < b := by norm_num [b]
      nlinarith [hc_gt_34, hb_pos]
    have hpos : 0 < 8 * (b ^ 2 + b * c + c ^ 2) - 4 * (b + c) - 4 := by
      norm_num [b] at hbc_lo ⊢
      linarith
    have hbc : 0 < (b - c) * (8 * (b ^ 2 + b * c + c ^ 2) - 4 * (b + c) - 4) := by linarith
    exact sub_pos.mp (pos_of_mul_pos_left hbc hpos.le)

/-- Exact integer-coefficient representation `a + b * c + d * c^2` over `ℤ[c]`, with
multiplication scaled by `16` (`qcZMul16`) so `8 c^3 = 4 c^2 + 4 c - 1` avoids rational gcd. -/
structure QcZ where
  a : ℤ
  b : ℤ
  d : ℤ
  deriving DecidableEq

def qcZAdd (x y : QcZ) : QcZ := ⟨x.a + y.a, x.b + y.b, x.d + y.d⟩
def qcZSmul (s : ℤ) (x : QcZ) : QcZ := ⟨s * x.a, s * x.b, s * x.d⟩
def qcZMul16 (x y : QcZ) : QcZ :=
  let p0 := x.a * y.a
  let p1 := x.a * y.b + x.b * y.a
  let p2 := x.a * y.d + x.b * y.b + x.d * y.a
  let p3 := x.b * y.d + x.d * y.b
  let p4 := x.d * y.d
  ⟨16 * p0 - 2 * p3 - p4,
   16 * p1 + 8 * p3 + 2 * p4,
   16 * p2 + 8 * p3 + 12 * p4⟩

noncomputable def qcZEval (x : QcZ) (c : ℝ) : ℝ :=
  (x.a : ℝ) + (x.b : ℝ) * c + (x.d : ℝ) * c ^ 2

@[simp]
lemma qcZEval_add (x y : QcZ) (c : ℝ) :
    qcZEval (qcZAdd x y) c = qcZEval x c + qcZEval y c := by
  simp only [qcZEval, qcZAdd, Int.cast_add]; ring

@[simp]
lemma qcZEval_smul (s : ℤ) (x : QcZ) (c : ℝ) :
    qcZEval (qcZSmul s x) c = (s : ℝ) * qcZEval x c := by
  simp only [qcZEval, qcZSmul, Int.cast_mul]; ring

lemma qcZEval_mul16 (x y : QcZ) :
    let c := Real.cos (Real.pi / 7)
    qcZEval (qcZMul16 x y) c = 16 * qcZEval x c * qcZEval y c := by
  dsimp only [qcZEval, qcZMul16]
  push_cast
  have hcub := cos_pi_div_seven_cubic
  linear_combination
    (-(2 * (x.b * y.d + x.d * y.b : ℝ)) -
      (x.d * y.d : ℝ) * (2 * Real.cos (Real.pi / 7) + 1)) * hcub

/-- Rigorous integer lower/upper bounds on `10^10 * qcZEval x (cos (π / 7))`,
using `90096 ≤ 10^5 c ≤ 90097` and `8117289216 ≤ 10^{10} c^2 ≤ 8117469409`. -/
def qcZLo10 (x : QcZ) : ℤ :=
  10000000000 * x.a +
    100000 * (if x.b ≥ 0 then 90096 * x.b else 90097 * x.b) +
    (if x.d ≥ 0 then 8117289216 * x.d else 8117469409 * x.d)

def qcZHi10 (x : QcZ) : ℤ :=
  10000000000 * x.a +
    100000 * (if x.b ≥ 0 then 90097 * x.b else 90096 * x.b) +
    (if x.d ≥ 0 then 8117469409 * x.d else 8117289216 * x.d)

lemma qcZLo10_le (x : QcZ) :
    (qcZLo10 x : ℝ) ≤ 10000000000 * qcZEval x (Real.cos (Real.pi / 7)) := by
  obtain ⟨hc1, hc2⟩ := cos_pi_div_seven_bounds
  have hc0 : 0 < Real.cos (Real.pi / 7) := by linarith
  have hc2_lo : (8117289216 : ℝ) / 10000000000 ≤ (Real.cos (Real.pi / 7)) ^ 2 := by
    have hsq := sq_le_sq' (by linarith) hc1.le
    linarith [show ((90096 : ℝ) / 100000) ^ 2 = 8117289216 / 10000000000 by norm_num]
  have hc2_hi : (Real.cos (Real.pi / 7)) ^ 2 ≤ (8117469409 : ℝ) / 10000000000 := by
    have hsq := sq_le_sq' (by linarith) hc2.le
    linarith [show ((90097 : ℝ) / 100000) ^ 2 = 8117469409 / 10000000000 by norm_num]
  simp only [qcZLo10, qcZEval]
  have hb : (if x.b ≥ 0 then (90096 : ℝ) * x.b else 90097 * x.b) ≤
      100000 * (x.b : ℝ) * Real.cos (Real.pi / 7) := by
    split_ifs with h
    · have hb0 : (0 : ℝ) ≤ (x.b : ℝ) := by exact_mod_cast h
      nlinarith
    · have hb0 : (x.b : ℝ) ≤ 0 := by exact_mod_cast le_of_not_ge h
      nlinarith
  have hd : (if x.d ≥ 0 then (8117289216 : ℝ) * x.d else 8117469409 * x.d) ≤
      10000000000 * (x.d : ℝ) * (Real.cos (Real.pi / 7)) ^ 2 := by
    split_ifs with h
    · have hd0 : (0 : ℝ) ≤ (x.d : ℝ) := by exact_mod_cast h
      nlinarith
    · have hd0 : (x.d : ℝ) ≤ 0 := by exact_mod_cast le_of_not_ge h
      nlinarith
  push_cast
  linarith

lemma le_qcZHi10 (x : QcZ) :
    10000000000 * qcZEval x (Real.cos (Real.pi / 7)) ≤ (qcZHi10 x : ℝ) := by
  obtain ⟨hc1, hc2⟩ := cos_pi_div_seven_bounds
  have hc2_lo : (8117289216 : ℝ) / 10000000000 ≤ (Real.cos (Real.pi / 7)) ^ 2 := by
    have hsq := sq_le_sq' (by linarith) hc1.le
    linarith [show ((90096 : ℝ) / 100000) ^ 2 = 8117289216 / 10000000000 by norm_num]
  have hc2_hi : (Real.cos (Real.pi / 7)) ^ 2 ≤ (8117469409 : ℝ) / 10000000000 := by
    have hsq := sq_le_sq' (by linarith) hc2.le
    linarith [show ((90097 : ℝ) / 100000) ^ 2 = 8117469409 / 10000000000 by norm_num]
  simp only [qcZHi10, qcZEval]
  have hb : 100000 * (x.b : ℝ) * Real.cos (Real.pi / 7) ≤
      (if x.b ≥ 0 then (90097 : ℝ) * x.b else 90096 * x.b) := by
    split_ifs with h
    · have hb0 : (0 : ℝ) ≤ (x.b : ℝ) := by exact_mod_cast h
      nlinarith
    · have hb0 : (x.b : ℝ) ≤ 0 := by exact_mod_cast le_of_not_ge h
      nlinarith
  have hd : 10000000000 * (x.d : ℝ) * (Real.cos (Real.pi / 7)) ^ 2 ≤
      (if x.d ≥ 0 then (8117469409 : ℝ) * x.d else 8117289216 * x.d) := by
    split_ifs with h
    · have hd0 : (0 : ℝ) ≤ (x.d : ℝ) := by exact_mod_cast h
      nlinarith
    · have hd0 : (x.d : ℝ) ≤ 0 := by exact_mod_cast le_of_not_ge h
      nlinarith
  push_cast
  linarith

/-! ### Exact `ZMod 7` Orbit & Cosine Algebra for `M4` -/

/-- Folded orbit representative `min(x, 7 - x) ∈ Fin 4` of `x : ZMod 7`. -/
def orb1 (x : ZMod 7) : Fin 4 :=
  if h : x.val ≤ 3 then ⟨x.val, by omega⟩ else ⟨7 - x.val, by have := x.val_lt; omega⟩

/-- Sum of cosines on negation pair `±t`: `1` if `t = 0`, else `2 cos(2 π t x / 7)`. -/
noncomputable def pairCos (t x : ZMod 7) : ℝ :=
  if t = 0 then 1 else 2 * Real.cos (2 * Real.pi * ((t.val * x.val : ℕ) : ℝ) / 7)

/-- Pure integer `QcZ` formula matching `pairCos` on `(orb1 t, orb1 x)`. -/
def pairCosZ : Fin 4 → Fin 4 → QcZ
  | ⟨0, _⟩, _ => ⟨1, 0, 0⟩
  | ⟨1, _⟩, ⟨0, _⟩ => ⟨2, 0, 0⟩
  | ⟨1, _⟩, ⟨1, _⟩ => ⟨-2, 0, 4⟩
  | ⟨1, _⟩, ⟨2, _⟩ => ⟨1, 2, -4⟩
  | ⟨1, _⟩, ⟨3, _⟩ => ⟨0, -2, 0⟩
  | ⟨2, _⟩, ⟨0, _⟩ => ⟨2, 0, 0⟩
  | ⟨2, _⟩, ⟨1, _⟩ => ⟨1, 2, -4⟩
  | ⟨2, _⟩, ⟨2, _⟩ => ⟨0, -2, 0⟩
  | ⟨2, _⟩, ⟨3, _⟩ => ⟨-2, 0, 4⟩
  | ⟨3, _⟩, ⟨0, _⟩ => ⟨2, 0, 0⟩
  | ⟨3, _⟩, ⟨1, _⟩ => ⟨0, -2, 0⟩
  | ⟨3, _⟩, ⟨2, _⟩ => ⟨-2, 0, 4⟩
  | _, _ => ⟨1, 2, -4⟩

private lemma cos_two_pi_mul_eq (n : Fin 4) :
    Real.cos (2 * Real.pi * (n.val : ℝ) / 7) =
      match n with
      | ⟨0, _⟩ => 1
      | ⟨1, _⟩ => 2 * (Real.cos (Real.pi / 7)) ^ 2 - 1
      | ⟨2, _⟩ => -2 * (Real.cos (Real.pi / 7)) ^ 2 + Real.cos (Real.pi / 7) + 1 / 2
      | ⟨3, _⟩ => -Real.cos (Real.pi / 7) := by
  rcases n with ⟨k, hk⟩
  interval_cases k
  · simp
  · rw [show (2 * Real.pi * ((1 : ℕ) : ℝ) / 7) = 2 * (Real.pi / 7) by norm_num; ring,
      Real.cos_two_mul]
  · have h4 : 2 * Real.pi * ((2 : ℕ) : ℝ) / 7 = 4 * (Real.pi / 7) := by norm_num; ring
    rw [h4, show (4 : ℝ) * (Real.pi / 7) = 2 * (2 * (Real.pi / 7)) by ring,
      Real.cos_two_mul, Real.cos_two_mul]
    linear_combination (Real.cos (Real.pi / 7) + 1 / 2) * cos_pi_div_seven_cubic
  · have h6 : 2 * Real.pi * ((3 : ℕ) : ℝ) / 7 = Real.pi - Real.pi / 7 := by norm_num; ring
    rw [h6, Real.cos_pi_sub]

private lemma cos_zmod7_mul_eq (t x : ZMod 7) :
    Real.cos (2 * Real.pi * ((t.val * x.val : ℕ) : ℝ) / 7) =
      Real.cos (2 * Real.pi * (((orb1 (t * x)).val : ℕ) : ℝ) / 7) := by
  have mod_eq : ∀ u v : ZMod 7, u = v ∨ u = -v →
      Real.cos (2 * Real.pi * (u.val : ℝ) / 7) = Real.cos (2 * Real.pi * (v.val : ℝ) / 7) := by
    intro u v h
    rcases h with rfl | rfl
    · rfl
    · by_cases hv : v = 0
      · subst hv; simp
      · have hneg : ∀ y : ZMod 7, y ≠ 0 → (-y).val = 7 - y.val := by decide
        have hv_lt : v.val ≤ 7 := v.val_lt.le
        rw [hneg v hv, Nat.cast_sub hv_lt]
        push_cast
        have harg : 2 * Real.pi * (7 - (v.val : ℝ)) / 7 = 2 * Real.pi - 2 * Real.pi * (v.val : ℝ) / 7 := by ring
        rw [harg, Real.cos_two_pi_sub]
  have hmod : ∀ a b : ZMod 7, (a.val * b.val : ℕ) % 7 = (a * b).val := by decide
  have hdiv : (t.val * x.val : ℕ) = (t.val * x.val : ℕ) % 7 + 7 * ((t.val * x.val : ℕ) / 7) :=
    (Nat.mod_add_div _ 7).symm
  have hR : ((t.val * x.val : ℕ) : ℝ) = ((t * x).val : ℝ) + 7 * (((t.val * x.val : ℕ) / 7 : ℤ) : ℝ) := by
    have h1 : (t.val * x.val : ℕ) = (t * x).val + 7 * ((t.val * x.val : ℕ) / 7) := by
      simpa [hmod t x] using hdiv
    exact_mod_cast h1
  have hcos1 : Real.cos (2 * Real.pi * ((t.val * x.val : ℕ) : ℝ) / 7) =
      Real.cos (2 * Real.pi * ((t * x).val : ℝ) / 7) := by
    have ha : 2 * Real.pi * ((t.val * x.val : ℕ) : ℝ) / 7 =
        2 * Real.pi * ((t * x).val : ℝ) / 7 + (((t.val * x.val : ℕ) / 7 : ℤ) : ℝ) * (2 * Real.pi) := by
      rw [hR]; ring
    rw [ha, Real.cos_add_int_mul_two_pi]
  rw [hcos1]
  have hrep : ∀ y : ZMod 7, y = ((orb1 y).val : ZMod 7) ∨
      y = -((orb1 y).val : ZMod 7) := by decide
  have hval_rep : ∀ y : ZMod 7, (((orb1 y).val : ZMod 7).val) = (orb1 y).val := by decide
  rw [← hval_rep (t * x)]
  exact mod_eq _ _ (hrep (t * x))

private lemma pairCosZ_exact (t x : ZMod 7) :
    (if t = 0 then (⟨1, 0, 0⟩ : QcZ)
     else match orb1 (t * x) with
      | ⟨0, _⟩ => ⟨2, 0, 0⟩
      | ⟨1, _⟩ => ⟨-2, 0, 4⟩
      | ⟨2, _⟩ => ⟨1, 2, -4⟩
      | ⟨3, _⟩ => ⟨0, -2, 0⟩) = pairCosZ (orb1 t) (orb1 x) := by
  revert t x
  decide

lemma pairCos_eq_qcZEval (t x : ZMod 7) :
    pairCos t x = qcZEval (pairCosZ (orb1 t) (orb1 x)) (Real.cos (Real.pi / 7)) := by
  rw [← pairCosZ_exact t x]
  by_cases ht : t = 0
  · simp [pairCos, ht, qcZEval]
  · simp only [pairCos, if_neg ht, cos_zmod7_mul_eq]
    have hcos := cos_two_pi_mul_eq (orb1 (t * x))
    rcases horb : orb1 (t * x) with ⟨k, hk⟩
    rw [horb] at hcos
    interval_cases k <;> simp [qcZEval] at hcos ⊢ <;> linarith

lemma lovaszThetaC7_pow_four_eq :
    lovaszThetaC7 ^ 4 = qcZEval ⟨2793, -15680, 14112⟩ (Real.cos (Real.pi / 7)) := by
  let c := Real.cos (Real.pi / 7)
  have hc_pos : 0 < 1 + c := by linarith [cos_pi_div_seven_bounds.1]
  have hpow : (1 + c) ^ 4 ≠ 0 := pow_ne_zero 4 hc_pos.ne'
  change (7 * c / (1 + c)) ^ 4 = qcZEval ⟨2793, -15680, 14112⟩ c
  rw [div_pow, div_eq_iff hpow]
  simp only [qcZEval]
  push_cast
  have hcub : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 = 0 := cos_pi_div_seven_cubic
  linear_combination -(1764 * c ^ 3 + 5978 * c ^ 2 + 6664 * c + 2793) * hcub

/-! ### Even-Product Fourier Factorization on `(ZMod 7)^k` -/

private noncomputable def ang (x Δ : ZMod 7) : ℝ :=
  2 * Real.pi * ((x.val * Δ.val : ℕ) : ℝ) / 7

private lemma zmod7_ang_neg (x Δ : ZMod 7) :
    ∃ q : ℤ, ((-x).val * Δ.val : ℕ) = -((x.val * Δ.val : ℕ) : ℝ) + 7 * (q : ℝ) := by
  have hdvd : ∀ a b : ZMod 7, ((((-a).val * b.val : ℕ) : ℤ) + ((a.val * b.val : ℕ) : ℤ)) % 7 = 0 := by
    decide
  let q : ℤ := ((((-x).val * Δ.val : ℕ) : ℤ) + ((x.val * Δ.val : ℕ) : ℤ)) / 7
  refine ⟨q, ?_⟩
  have hdiv : ((((-x).val * Δ.val : ℕ) : ℤ) + ((x.val * Δ.val : ℕ) : ℤ)) = 7 * q := by
    have := Int.mul_ediv_add_emod ((((-x).val * Δ.val : ℕ) : ℤ) + ((x.val * Δ.val : ℕ) : ℤ)) 7
    rw [hdvd x Δ, add_zero] at this
    exact this.symm
  have hR : ((((-x).val * Δ.val : ℕ) : ℝ) + ((x.val * Δ.val : ℕ) : ℝ)) = 7 * (q : ℝ) := by
    exact_mod_cast hdiv
  linarith

private lemma cos_ang_neg (x Δ : ZMod 7) : Real.cos (ang (-x) Δ) = Real.cos (ang x Δ) := by
  rcases zmod7_ang_neg x Δ with ⟨q, hq⟩
  have ha : ang (-x) Δ = -ang x Δ + (q : ℝ) * (2 * Real.pi) := by
    simp only [ang]
    rw [hq]
    ring
  rw [ha, Real.cos_add_int_mul_two_pi, Real.cos_neg]

private lemma sin_ang_neg (x Δ : ZMod 7) : Real.sin (ang (-x) Δ) = -Real.sin (ang x Δ) := by
  rcases zmod7_ang_neg x Δ with ⟨q, hq⟩
  have ha : ang (-x) Δ = -ang x Δ + (q : ℝ) * (2 * Real.pi) := by
    simp only [ang]
    rw [hq]
    ring
  rw [ha, Real.sin_add_int_mul_two_pi, Real.sin_neg]

private lemma cos_ang_sub_eq (x u v : ZMod 7) :
    Real.cos (ang x u - ang x v) = Real.cos (ang x (u - v)) := by
  have hdvd : ∀ a b c : ZMod 7,
      (((a.val * b.val : ℕ) : ℤ) - ((a.val * c.val : ℕ) : ℤ) -
        ((a.val * (b - c).val : ℕ) : ℤ)) % 7 = 0 := by
    decide
  let q : ℤ :=
    (((x.val * u.val : ℕ) : ℤ) - ((x.val * v.val : ℕ) : ℤ) -
      ((x.val * (u - v).val : ℕ) : ℤ)) / 7
  have hdiv :
      ((x.val * u.val : ℕ) : ℤ) - ((x.val * v.val : ℕ) : ℤ) -
        ((x.val * (u - v).val : ℕ) : ℤ) = 7 * q := by
    have := Int.mul_ediv_add_emod
      (((x.val * u.val : ℕ) : ℤ) - ((x.val * v.val : ℕ) : ℤ) -
        ((x.val * (u - v).val : ℕ) : ℤ)) 7
    rw [hdvd x u v, add_zero] at this
    exact this.symm
  have hR : ((x.val * u.val : ℕ) : ℝ) - ((x.val * v.val : ℕ) : ℝ) =
      ((x.val * (u - v).val : ℕ) : ℝ) + 7 * (q : ℝ) := by
    have hZ : ((x.val * u.val : ℕ) : ℝ) - ((x.val * v.val : ℕ) : ℝ) -
        ((x.val * (u - v).val : ℕ) : ℝ) = 7 * (q : ℝ) := by
      exact_mod_cast hdiv
    linarith
  have ha : ang x u - ang x v = ang x (u - v) + (q : ℝ) * (2 * Real.pi) := by
    simp only [ang]
    have : 2 * Real.pi * ((x.val * u.val : ℕ) : ℝ) / 7 -
        2 * Real.pi * ((x.val * v.val : ℕ) : ℝ) / 7 =
        2 * Real.pi * (((x.val * u.val : ℕ) : ℝ) - ((x.val * v.val : ℕ) : ℝ)) / 7 := by ring
    rw [this, hR]
    ring
  rw [ha, Real.cos_add_int_mul_two_pi]

private lemma sum_even_mul_sin_eq_zero (f : ZMod 7 → ℝ) (hf : ∀ x, f (-x) = f x) (Δ : ZMod 7) :
    ∑ x : ZMod 7, f x * Real.sin (ang x Δ) = 0 := by
  have hneg : ∑ x : ZMod 7, f x * Real.sin (ang x Δ) =
      ∑ x : ZMod 7, f (-x) * Real.sin (ang (-x) Δ) :=
    (Fintype.sum_equiv (Equiv.neg (ZMod 7)) _ _ (fun _ => rfl)).symm
  have hneg' : ∑ x : ZMod 7, f (-x) * Real.sin (ang (-x) Δ) =
      - ∑ x : ZMod 7, f x * Real.sin (ang x Δ) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [hf x, sin_ang_neg, mul_neg]
  linarith

private def finSuccEquiv (α : Type*) (k : ℕ) : (Fin (k + 1) → α) ≃ α × (Fin k → α) where
  toFun g := (g 0, fun j => g j.succ)
  invFun p := Fin.cons p.1 p.2
  left_inv g := by
    ext i
    refine Fin.cases rfl (fun _ => rfl) i
  right_inv p := by
    ext
    · rfl
    · simp

private lemma sum_cos_even_prod :
    ∀ (k : ℕ) (S : Fin k → ZMod 7 → ℝ) (_hS : ∀ j x, S j (-x) = S j x) (Δ : Fin k → ZMod 7),
      ∑ ξ : Fin k → ZMod 7,
          (∏ j : Fin k, S j (ξ j)) * Real.cos (∑ j : Fin k, ang (ξ j) (Δ j)) =
        ∏ j : Fin k, ∑ x : ZMod 7, S j x * Real.cos (ang x (Δ j))
  | 0, _, _, _ => by simp
  | k + 1, S, hS, Δ => by
    let e := finSuccEquiv (ZMod 7) k
    have heq := Fintype.sum_equiv e
      (fun ξ => (∏ j : Fin (k + 1), S j (ξ j)) * Real.cos (∑ j : Fin (k + 1), ang (ξ j) (Δ j)))
      (fun p => (S 0 p.1 * ∏ j : Fin k, S j.succ (p.2 j)) *
        Real.cos (ang p.1 (Δ 0) + ∑ j : Fin k, ang (p.2 j) (Δ j.succ)))
      (fun ξ => by
        rw [Fin.prod_univ_succ, Fin.sum_univ_succ]
        rfl)
    rw [heq, Fintype.sum_prod_type]
    have hsplit : ∀ x₀ : ZMod 7,
        (∑ ξ' : Fin k → ZMod 7, (S 0 x₀ * ∏ j : Fin k, S j.succ (ξ' j)) *
          Real.cos (ang x₀ (Δ 0) + ∑ j : Fin k, ang (ξ' j) (Δ j.succ))) =
          (S 0 x₀ * Real.cos (ang x₀ (Δ 0))) *
            (∑ ξ' : Fin k → ZMod 7, (∏ j : Fin k, S j.succ (ξ' j)) *
              Real.cos (∑ j : Fin k, ang (ξ' j) (Δ j.succ))) -
          (S 0 x₀ * Real.sin (ang x₀ (Δ 0))) *
            (∑ ξ' : Fin k → ZMod 7, (∏ j : Fin k, S j.succ (ξ' j)) *
              Real.sin (∑ j : Fin k, ang (ξ' j) (Δ j.succ))) := by
      intro x₀
      simp_rw [Real.cos_add]
      have hsub :
          (∑ ξ' : Fin k → ZMod 7, (S 0 x₀ * ∏ j : Fin k, S j.succ (ξ' j)) *
            (Real.cos (ang x₀ (Δ 0)) * Real.cos (∑ j, ang (ξ' j) (Δ j.succ)) -
             Real.sin (ang x₀ (Δ 0)) * Real.sin (∑ j, ang (ξ' j) (Δ j.succ)))) =
          ∑ ξ' : Fin k → ZMod 7,
            ((S 0 x₀ * Real.cos (ang x₀ (Δ 0))) *
              ((∏ j : Fin k, S j.succ (ξ' j)) * Real.cos (∑ j, ang (ξ' j) (Δ j.succ))) -
             (S 0 x₀ * Real.sin (ang x₀ (Δ 0))) *
              ((∏ j : Fin k, S j.succ (ξ' j)) * Real.sin (∑ j, ang (ξ' j) (Δ j.succ)))) := by
        refine Finset.sum_congr rfl fun ξ' _ => by ring
      rw [hsub, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    simp_rw [hsplit]
    rw [Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_mul]
    rw [sum_even_mul_sin_eq_zero (S 0) (hS 0) (Δ 0), zero_mul, sub_zero]
    rw [sum_cos_even_prod k (fun j => S j.succ) (fun j => hS j.succ) (fun j => Δ j.succ)]
    rw [Fin.prod_univ_succ]

private lemma sum_zmod7 (f : ZMod 7 → ℝ) :
    ∑ x : ZMod 7, f x = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 := by
  have huniv : (Finset.univ : Finset (ZMod 7)) = {0, 1, 2, 3, 4, 5, 6} := by decide
  rw [huniv]
  have h01 : (0 : ZMod 7) ∉ ({1, 2, 3, 4, 5, 6} : Finset (ZMod 7)) := by decide
  have h12 : (1 : ZMod 7) ∉ ({2, 3, 4, 5, 6} : Finset (ZMod 7)) := by decide
  have h23 : (2 : ZMod 7) ∉ ({3, 4, 5, 6} : Finset (ZMod 7)) := by decide
  have h34 : (3 : ZMod 7) ∉ ({4, 5, 6} : Finset (ZMod 7)) := by decide
  have h45 : (4 : ZMod 7) ∉ ({5, 6} : Finset (ZMod 7)) := by decide
  have h56 : (5 : ZMod 7) ∉ ({6} : Finset (ZMod 7)) := by decide
  rw [Finset.sum_insert h01, Finset.sum_insert h12, Finset.sum_insert h23,
    Finset.sum_insert h34, Finset.sum_insert h45, Finset.sum_insert h56,
    Finset.sum_singleton]
  ring

private lemma sum_cos_zmod7_eq (t : ZMod 7) :
    ∑ x : ZMod 7, Real.cos (ang t x) = if t = 0 then 7 else 0 := by
  by_cases ht : t = 0
  · subst ht
    simp [ang]
  · rw [if_neg ht, sum_zmod7]
    have h6 : (-1 : ZMod 7) = 6 := by decide
    have h5 : (-2 : ZMod 7) = 5 := by decide
    have h4 : (-3 : ZMod 7) = 4 := by decide
    have hcos_neg : ∀ u : ZMod 7, Real.cos (ang t (-u)) = Real.cos (ang t u) := by
      intro u
      have hcomm : ∀ a b : ZMod 7, ang a b = ang b a := fun a b => by
        simp only [ang, mul_comm a.val b.val]
      rw [hcomm t (-u), cos_ang_neg, hcomm]
    have h0 : Real.cos (ang t 0) = 1 := by simp [ang]
    rw [← h6, ← h5, ← h4, hcos_neg 1, hcos_neg 2, hcos_neg 3, h0]
    have h_sum : 1 + 2 * Real.cos (ang t 1) + 2 * Real.cos (ang t 2) + 2 * Real.cos (ang t 3) =
        qcZEval ⟨1, 0, 0⟩ (Real.cos (Real.pi / 7)) + pairCos t 1 + pairCos t 2 + pairCos t 3 := by
      simp only [pairCos, if_neg ht, ang, qcZEval]
      ring
    calc
      1 + Real.cos (ang t 1) + Real.cos (ang t 2) + Real.cos (ang t 3) +
          Real.cos (ang t 3) + Real.cos (ang t 2) + Real.cos (ang t 1)
        = qcZEval ⟨1, 0, 0⟩ (Real.cos (Real.pi / 7)) + pairCos t 1 + pairCos t 2 + pairCos t 3 := by
          linarith
      _ = qcZEval (qcZAdd (qcZAdd ⟨1, 0, 0⟩ (pairCosZ (orb1 t) (orb1 1)))
            (qcZAdd (pairCosZ (orb1 t) (orb1 2)) (pairCosZ (orb1 t) (orb1 3))))
            (Real.cos (Real.pi / 7)) := by
          simp only [pairCos_eq_qcZEval, qcZEval_add]; ring
      _ = qcZEval ⟨0, 0, 0⟩ (Real.cos (Real.pi / 7)) := by
          have hz : ∀ u : ZMod 7, u ≠ 0 →
              qcZAdd (qcZAdd ⟨1, 0, 0⟩ (pairCosZ (orb1 u) (orb1 1)))
                (qcZAdd (pairCosZ (orb1 u) (orb1 2)) (pairCosZ (orb1 u) (orb1 3))) = ⟨0, 0, 0⟩ := by
            decide
          rw [hz t ht]
      _ = 0 := by simp [qcZEval]

/-! ### Explicit `M4` Fourier Certificate & Exact `Tier1a` Collapse Proof -/

private def qcZZero : QcZ := ⟨0, 0, 0⟩

private def count4 (a0 a1 a2 a3 r : Fin 4) : ℕ :=
  (if a0 = r then 1 else 0) + (if a1 = r then 1 else 0) +
    (if a2 = r then 1 else 0) + (if a3 = r then 1 else 0)

private def weightHist4 : ℕ × ℕ × ℕ × ℕ → QcZ
  | (4, 0, 0, 0) => ⟨60999120, -342451200, 308206080⟩
  | (3, 0, 0, 1) => ⟨54600, 0, 0⟩
  | (2, 1, 0, 1) => ⟨50400, 0, 0⟩
  | (2, 0, 1, 1) => ⟨18200, 0, 0⟩
  | (2, 0, 0, 2) => ⟨54600, 0, 0⟩
  | (1, 2, 0, 1) => ⟨26208, 0, 0⟩
  | (1, 0, 2, 1) => ⟨-8796962, 47762180, -42052992⟩
  | (0, 3, 0, 1) => ⟨-26247802, 147313922, -131038096⟩
  | (0, 2, 1, 1) => ⟨17757376, -99262254, 88339888⟩
  | (0, 1, 2, 1) => ⟨53040, 0, 0⟩
  | (0, 1, 1, 2) => ⟨24570, 0, 0⟩
  | (0, 1, 0, 3) => ⟨1092, 0, 0⟩
  | (0, 0, 3, 1) => ⟨-14345647, 84180370, -75717800⟩
  | (0, 0, 1, 3) => ⟨10080, 0, 0⟩
  | (0, 0, 0, 4) => ⟨83720, 0, 0⟩
  | _ => ⟨0, 0, 0⟩

private def weight4 (a0 a1 a2 a3 : Fin 4) : QcZ :=
  weightHist4 (count4 a0 a1 a2 a3 0, count4 a0 a1 a2 a3 1, count4 a0 a1 a2 a3 2, count4 a0 a1 a2 a3 3)

private def sumFin4 (f : Fin 4 → QcZ) : QcZ :=
  qcZAdd (qcZAdd (f 0) (f 1)) (qcZAdd (f 2) (f 3))

private lemma qcZEval_sumFin4 (f : Fin 4 → QcZ) (c : ℝ) :
    qcZEval (sumFin4 f) c = ∑ j : Fin 4, qcZEval (f j) c := by
  simp only [sumFin4, qcZEval_add, Fin.sum_univ_four]
  ring

private def m4SumZ (d0 d1 d2 d3 : Fin 4) : QcZ :=
  sumFin4 fun a0 =>
  sumFin4 fun a1 =>
  sumFin4 fun a2 =>
  sumFin4 fun a3 =>
    let w := weight4 a0 a1 a2 a3
    if w == qcZZero then qcZZero
    else
      let q01 := qcZMul16 (pairCosZ a0 d0) (pairCosZ a1 d1)
      let q23 := qcZMul16 (pairCosZ a2 d2) (pairCosZ a3 d3)
      qcZMul16 w (qcZMul16 q01 q23)

private def boxType (x : ZMod 7) : Fin 4 :=
  if x = 0 ∨ x = 1 then 0
  else if x = 2 ∨ x = 6 then 1
  else if x = 3 ∨ x = 5 then 2
  else 3

private def boxPairCosZ : Fin 4 → Fin 4 → QcZ
  | ⟨0, _⟩, _ => ⟨2, 0, 0⟩
  | ⟨1, _⟩, ⟨0, _⟩ => ⟨0, 0, 4⟩
  | ⟨1, _⟩, ⟨1, _⟩ => ⟨-1, 2, 0⟩
  | ⟨1, _⟩, ⟨2, _⟩ => ⟨1, 0, -4⟩
  | ⟨1, _⟩, ⟨3, _⟩ => ⟨0, -4, 0⟩
  | ⟨2, _⟩, ⟨0, _⟩ => ⟨3, 2, -4⟩
  | ⟨2, _⟩, ⟨1, _⟩ => ⟨1, 0, -4⟩
  | ⟨2, _⟩, ⟨2, _⟩ => ⟨-2, -2, 4⟩
  | ⟨2, _⟩, ⟨3, _⟩ => ⟨-4, 0, 8⟩
  | ⟨3, _⟩, ⟨0, _⟩ => ⟨2, -2, 0⟩
  | ⟨3, _⟩, ⟨1, _⟩ => ⟨-2, -2, 4⟩
  | ⟨3, _⟩, ⟨2, _⟩ => ⟨-1, 2, 0⟩
  | _, _ => ⟨2, 4, -8⟩

private lemma boxPairCosZ_eq (a : Fin 4) (x : ZMod 7) :
    boxPairCosZ a (boxType x) = qcZAdd (pairCosZ a (orb1 x)) (pairCosZ a (orb1 (x - 1))) := by
  revert a x
  decide

private def m4BoxSumZ (t0 t1 t2 t3 : Fin 4) : QcZ :=
  sumFin4 fun a0 =>
  sumFin4 fun a1 =>
  sumFin4 fun a2 =>
  sumFin4 fun a3 =>
    let w := weight4 a0 a1 a2 a3
    if w == qcZZero then qcZZero
    else
      let q01 := qcZMul16 (boxPairCosZ a0 t0) (boxPairCosZ a1 t1)
      let q23 := qcZMul16 (boxPairCosZ a2 t2) (boxPairCosZ a3 t3)
      qcZMul16 w (qcZMul16 q01 q23)

private lemma weight4_lo_nonneg : ∀ a0 a1 a2 a3 : Fin 4, 0 ≤ qcZLo10 (weight4 a0 a1 a2 a3) := by
  decide

private lemma m4SumZ_diag : m4SumZ 0 0 0 0 = ⟨3436566282240, 0, 0⟩ := by
  decide

private lemma m4SumZ_edges :
    ∀ d0 d1 d2 d3 : Fin 4, d0 ≤ d1 → d1 ≤ d2 → d2 ≤ d3 →
      (d0 = 1 ∨ d1 = 1 ∨ d2 = 1 ∨ d3 = 1) →
      d0 ≠ 2 → d1 ≠ 2 → d2 ≠ 2 → d3 ≠ 2 → d0 ≠ 3 → d1 ≠ 3 → d2 ≠ 3 → d3 ≠ 3 →
      m4SumZ d0 d1 d2 d3 = qcZZero := by
  decide

private lemma m4SumZ_nonneg_mono :
    ∀ d0 d1 d2 d3 : Fin 4, d0 ≤ d1 → d1 ≤ d2 → d2 ≤ d3 →
      0 ≤ qcZLo10 (m4SumZ d0 d1 d2 d3) := by
  decide

private lemma m4BoxSumZ_le_mono :
    ∀ t0 t1 t2 t3 : Fin 4, t0 ≤ t1 → t1 ≤ t2 → t2 ≤ t3 →
      qcZHi10 (m4BoxSumZ t0 t1 t2 t3) ≤ 34365662822400000000000 := by
  decide

private def fin4FunEquiv (α : Type*) : (Fin 4 → α) ≃ α × α × α × α where
  toFun g := (g 0, g 1, g 2, g 3)
  invFun p := ![p.1, p.2.1, p.2.2.1, p.2.2.2]
  left_inv g := by
    ext i
    fin_cases i <;> rfl
  right_inv p := by
    rcases p with ⟨a0, a1, a2, a3⟩
    rfl

private lemma count4_perm (σ : Equiv.Perm (Fin 4)) (p : Fin 4 → Fin 4) (r : Fin 4) :
    count4 (p (σ 0)) (p (σ 1)) (p (σ 2)) (p (σ 3)) r =
      count4 (p 0) (p 1) (p 2) (p 3) r := by
  have hcard : ∀ g : Fin 4 → Fin 4,
      count4 (g 0) (g 1) (g 2) (g 3) r =
        (Finset.univ.filter fun j : Fin 4 => g j = r).card := by
    intro g
    rw [Finset.card_filter, Fin.sum_univ_four]
    simp [count4]
  have h1 : count4 (p (σ 0)) (p (σ 1)) (p (σ 2)) (p (σ 3)) r =
      (Finset.univ.filter fun j : Fin 4 => p (σ j) = r).card := hcard (p ∘ σ)
  rw [h1, hcard p]
  refine Finset.card_bij (fun j _ => σ j) ?_ ?_ ?_
  · intro j hj
    simpa using hj
  · intro j₁ _ j₂ _ h
    exact σ.injective h
  · intro k hk
    refine ⟨σ.symm k, ?_, by simp⟩
    simpa using hk

private lemma weight4_perm (σ : Equiv.Perm (Fin 4)) (p : Fin 4 → Fin 4) :
    weight4 (p (σ 0)) (p (σ 1)) (p (σ 2)) (p (σ 3)) = weight4 (p 0) (p 1) (p 2) (p 3) := by
  simp only [weight4, count4_perm]

private lemma qcZEval_m4SumZ_eq_sum (d : Fin 4 → Fin 4) :
    qcZEval (m4SumZ (d 0) (d 1) (d 2) (d 3)) (Real.cos (Real.pi / 7)) =
      65536 * ∑ p : Fin 4 → Fin 4,
        qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
          ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d j)) (Real.cos (Real.pi / 7)) := by
  let c := Real.cos (Real.pi / 7)
  have hsum :
      qcZEval (m4SumZ (d 0) (d 1) (d 2) (d 3)) c =
        ∑ a0 : Fin 4, ∑ a1 : Fin 4, ∑ a2 : Fin 4, ∑ a3 : Fin 4,
          65536 * qcZEval (weight4 a0 a1 a2 a3) c *
            (qcZEval (pairCosZ a0 (d 0)) c * qcZEval (pairCosZ a1 (d 1)) c *
              (qcZEval (pairCosZ a2 (d 2)) c * qcZEval (pairCosZ a3 (d 3)) c)) := by
    simp only [m4SumZ, qcZEval_sumFin4]
    refine Finset.sum_congr rfl fun a0 _ => Finset.sum_congr rfl fun a1 _ =>
      Finset.sum_congr rfl fun a2 _ => Finset.sum_congr rfl fun a3 _ => ?_
    by_cases hw : (weight4 a0 a1 a2 a3 == qcZZero) = true
    · have hweq : weight4 a0 a1 a2 a3 = qcZZero := by simpa using hw
      simp [hweq, qcZZero, qcZEval]
    · have hwf : (weight4 a0 a1 a2 a3 == qcZZero) = false := Bool.eq_false_iff.mpr hw
      simp only [hwf, Bool.false_eq_true, ↓reduceIte]
      rw [qcZEval_mul16, qcZEval_mul16, qcZEval_mul16, qcZEval_mul16]
      ring
  rw [hsum]
  have heq := Fintype.sum_equiv (fin4FunEquiv (Fin 4))
    (fun p => 65536 * qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
      ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d j)) c)
    (fun q => 65536 * qcZEval (weight4 q.1 q.2.1 q.2.2.1 q.2.2.2) c *
      (qcZEval (pairCosZ q.1 (d 0)) c * qcZEval (pairCosZ q.2.1 (d 1)) c *
        (qcZEval (pairCosZ q.2.2.1 (d 2)) c * qcZEval (pairCosZ q.2.2.2 (d 3)) c)))
    (fun p => by
      rw [Fin.prod_univ_four]
      simp only [fin4FunEquiv, Equiv.coe_fn_mk]
      ring)
  have heq2 : (∑ p : Fin 4 → Fin 4,
        65536 * qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
          ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d j)) c) =
      ∑ a0 : Fin 4, ∑ a1 : Fin 4, ∑ a2 : Fin 4, ∑ a3 : Fin 4,
        65536 * qcZEval (weight4 a0 a1 a2 a3) c *
          (qcZEval (pairCosZ a0 (d 0)) c * qcZEval (pairCosZ a1 (d 1)) c *
            (qcZEval (pairCosZ a2 (d 2)) c * qcZEval (pairCosZ a3 (d 3)) c)) := by
    rw [heq]
    simp_rw [Fintype.sum_prod_type]
  rw [← heq2, Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => by ring

private lemma qcZEval_m4SumZ_perm (σ : Equiv.Perm (Fin 4)) (d : Fin 4 → Fin 4) :
    qcZEval (m4SumZ (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3))) (Real.cos (Real.pi / 7)) =
      qcZEval (m4SumZ (d 0) (d 1) (d 2) (d 3)) (Real.cos (Real.pi / 7)) := by
  have h1 := qcZEval_m4SumZ_eq_sum (d ∘ σ)
  change qcZEval (m4SumZ (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3))) (Real.cos (Real.pi / 7)) =
    65536 * ∑ p : Fin 4 → Fin 4,
      qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
        ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d (σ j))) (Real.cos (Real.pi / 7)) at h1
  rw [h1, qcZEval_m4SumZ_eq_sum d]
  congr 1
  refine Fintype.sum_equiv (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ)
    (fun p => qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
      ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d (σ j))) (Real.cos (Real.pi / 7)))
    (fun p => qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
      ∏ j : Fin 4, qcZEval (pairCosZ (p j) (d j)) (Real.cos (Real.pi / 7)))
    fun p => ?_
  have h1j : ∀ j, Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p (σ j) = p j := by
    intro j
    simp [Equiv.piCongrLeft']
  have hp_w : weight4 (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 0)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 1)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 2)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 3) =
      weight4 (p 0) (p 1) (p 2) (p 3) := by
    have hp' := (weight4_perm σ (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p)).symm
    simpa only [h1j] using hp'
  rw [hp_w]
  congr 1
  refine Fintype.prod_equiv σ _ _ fun j => ?_
  simp [h1j]

private lemma qcZEval_m4BoxSumZ_eq_sum (t : Fin 4 → Fin 4) :
    qcZEval (m4BoxSumZ (t 0) (t 1) (t 2) (t 3)) (Real.cos (Real.pi / 7)) =
      65536 * ∑ p : Fin 4 → Fin 4,
        qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
          ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t j)) (Real.cos (Real.pi / 7)) := by
  let c := Real.cos (Real.pi / 7)
  have hsum :
      qcZEval (m4BoxSumZ (t 0) (t 1) (t 2) (t 3)) c =
        ∑ a0 : Fin 4, ∑ a1 : Fin 4, ∑ a2 : Fin 4, ∑ a3 : Fin 4,
          65536 * qcZEval (weight4 a0 a1 a2 a3) c *
            (qcZEval (boxPairCosZ a0 (t 0)) c * qcZEval (boxPairCosZ a1 (t 1)) c *
              (qcZEval (boxPairCosZ a2 (t 2)) c * qcZEval (boxPairCosZ a3 (t 3)) c)) := by
    simp only [m4BoxSumZ, qcZEval_sumFin4]
    refine Finset.sum_congr rfl fun a0 _ => Finset.sum_congr rfl fun a1 _ =>
      Finset.sum_congr rfl fun a2 _ => Finset.sum_congr rfl fun a3 _ => ?_
    by_cases hw : (weight4 a0 a1 a2 a3 == qcZZero) = true
    · have hweq : weight4 a0 a1 a2 a3 = qcZZero := by simpa using hw
      simp [hweq, qcZZero, qcZEval]
    · have hwf : (weight4 a0 a1 a2 a3 == qcZZero) = false := Bool.eq_false_iff.mpr hw
      simp only [hwf, Bool.false_eq_true, ↓reduceIte]
      rw [qcZEval_mul16, qcZEval_mul16, qcZEval_mul16, qcZEval_mul16]
      ring
  rw [hsum]
  have heq := Fintype.sum_equiv (fin4FunEquiv (Fin 4))
    (fun p => 65536 * qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
      ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t j)) c)
    (fun q => 65536 * qcZEval (weight4 q.1 q.2.1 q.2.2.1 q.2.2.2) c *
      (qcZEval (boxPairCosZ q.1 (t 0)) c * qcZEval (boxPairCosZ q.2.1 (t 1)) c *
        (qcZEval (boxPairCosZ q.2.2.1 (t 2)) c * qcZEval (boxPairCosZ q.2.2.2 (t 3)) c)))
    (fun p => by
      rw [Fin.prod_univ_four]
      simp only [fin4FunEquiv, Equiv.coe_fn_mk]
      ring)
  have heq2 : (∑ p : Fin 4 → Fin 4,
        65536 * qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
          ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t j)) c) =
      ∑ a0 : Fin 4, ∑ a1 : Fin 4, ∑ a2 : Fin 4, ∑ a3 : Fin 4,
        65536 * qcZEval (weight4 a0 a1 a2 a3) c *
          (qcZEval (boxPairCosZ a0 (t 0)) c * qcZEval (boxPairCosZ a1 (t 1)) c *
            (qcZEval (boxPairCosZ a2 (t 2)) c * qcZEval (boxPairCosZ a3 (t 3)) c)) := by
    rw [heq]
    simp_rw [Fintype.sum_prod_type]
  rw [← heq2, Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => by ring

private lemma qcZEval_m4BoxSumZ_perm (σ : Equiv.Perm (Fin 4)) (t : Fin 4 → Fin 4) :
    qcZEval (m4BoxSumZ (t (σ 0)) (t (σ 1)) (t (σ 2)) (t (σ 3))) (Real.cos (Real.pi / 7)) =
      qcZEval (m4BoxSumZ (t 0) (t 1) (t 2) (t 3)) (Real.cos (Real.pi / 7)) := by
  have h1 := qcZEval_m4BoxSumZ_eq_sum (t ∘ σ)
  change qcZEval (m4BoxSumZ (t (σ 0)) (t (σ 1)) (t (σ 2)) (t (σ 3))) (Real.cos (Real.pi / 7)) =
    65536 * ∑ p : Fin 4 → Fin 4,
      qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
        ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t (σ j))) (Real.cos (Real.pi / 7)) at h1
  rw [h1, qcZEval_m4BoxSumZ_eq_sum t]
  congr 1
  refine Fintype.sum_equiv (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ)
    (fun p => qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
      ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t (σ j))) (Real.cos (Real.pi / 7)))
    (fun p => qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
      ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (t j)) (Real.cos (Real.pi / 7)))
    fun p => ?_
  have h1j : ∀ j, Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p (σ j) = p j := by
    intro j
    simp [Equiv.piCongrLeft']
  have hp_w : weight4 (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 0)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 1)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 2)
        (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p 3) =
      weight4 (p 0) (p 1) (p 2) (p 3) := by
    have hp' := (weight4_perm σ (Equiv.piCongrLeft' (fun _ : Fin 4 => Fin 4) σ p)).symm
    simpa only [h1j] using hp'
  rw [hp_w]
  congr 1
  refine Fintype.prod_equiv σ _ _ fun j => ?_
  simp [h1j]

/-- Explicit exact `ℚ(cos(π/7))` Fourier-cosine certificate `M4` on `C₇^⊠4`. -/
noncomputable def M4 : Matrix (Fin 4 → ZMod 7) (Fin 4 → ZMod 7) ℝ :=
  Matrix.of fun u v =>
    ∑ ξ : Fin 4 → ZMod 7,
      (qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
        (Real.cos (Real.pi / 7)) / (52437840 : ℝ)) *
        Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j)))

private def pairIndicator (r : Fin 4) (x : ZMod 7) : ℝ :=
  if orb1 x = r then 1 else 0

private lemma pairIndicator_even (r : Fin 4) (x : ZMod 7) :
    pairIndicator r (-x) = pairIndicator r x := by
  have horb : ∀ y : ZMod 7, orb1 (-y) = orb1 y := by decide
  simp [pairIndicator, horb]

private lemma ang_sub_mod (x u v : ZMod 7) :
    ∃ q : ℤ, ang x u - ang x v = ang x (u - v) + (q : ℝ) * (2 * Real.pi) := by
  have hdvd : ∀ a b c : ZMod 7,
      (((a.val * b.val : ℕ) : ℤ) - ((a.val * c.val : ℕ) : ℤ) -
        ((a.val * (b - c).val : ℕ) : ℤ)) % 7 = 0 := by decide
  let q : ℤ :=
    (((x.val * u.val : ℕ) : ℤ) - ((x.val * v.val : ℕ) : ℤ) -
      ((x.val * (u - v).val : ℕ) : ℤ))
  refine ⟨q / 7, ?_⟩
  have hdiv : q = 7 * (q / 7) := by
    have := Int.mul_ediv_add_emod q 7
    rw [hdvd x u v, add_zero] at this
    exact this.symm
  have hqR : (((x.val * u.val : ℕ) : ℝ) - ((x.val * v.val : ℕ) : ℝ) -
      ((x.val * (u - v).val : ℕ) : ℝ)) = 7 * ((q / 7 : ℤ) : ℝ) := by
    have hZ : q = 7 * (q / 7) := hdiv
    have hR : (q : ℝ) = 7 * ((q / 7 : ℤ) : ℝ) := by exact_mod_cast hZ
    simpa [q] using hR
  simp only [ang]
  linear_combination (2 * Real.pi / 7) * hqR

private lemma sum_pairIndicator_cos (r : Fin 4) (Δ : ZMod 7) :
    ∑ x : ZMod 7, pairIndicator r x * Real.cos (ang x Δ) =
      qcZEval (pairCosZ r (orb1 Δ)) (Real.cos (Real.pi / 7)) := by
  let rep4 : Fin 4 → ZMod 7 := ![0, 1, 2, 3]
  have horb_t : ∀ i : Fin 4, orb1 (rep4 i) = i := by decide
  rw [← horb_t r, ← pairCos_eq_qcZEval]
  rw [sum_zmod7]
  have h6 : (-1 : ZMod 7) = 6 := by decide
  have h5 : (-2 : ZMod 7) = 5 := by decide
  have h4 : (-3 : ZMod 7) = 4 := by decide
  have ho0 : orb1 (0 : ZMod 7) = 0 := by decide
  have ho1 : orb1 (1 : ZMod 7) = 1 := by decide
  have ho2 : orb1 (2 : ZMod 7) = 2 := by decide
  have ho3 : orb1 (3 : ZMod 7) = 3 := by decide
  have ho4 : orb1 (4 : ZMod 7) = 3 := by decide
  have ho5 : orb1 (5 : ZMod 7) = 2 := by decide
  have ho6 : orb1 (6 : ZMod 7) = 1 := by decide
  have ho4' : orb1 (-3 : ZMod 7) = 3 := by decide
  have ho5' : orb1 (-2 : ZMod 7) = 2 := by decide
  have ho6' : orb1 (-1 : ZMod 7) = 1 := by decide
  have hrep0 : rep4 0 = 0 := rfl
  have hrep1 : rep4 1 = 1 := rfl
  have hrep2 : rep4 2 = 2 := rfl
  have hrep3 : rep4 3 = 3 := rfl
  have h10 : (1 : ZMod 7) ≠ 0 := by decide
  have h20 : (2 : ZMod 7) ≠ 0 := by decide
  have h30 : (3 : ZMod 7) ≠ 0 := by decide
  rw [← h6, ← h5, ← h4, cos_ang_neg 1 Δ, cos_ang_neg 2 Δ, cos_ang_neg 3 Δ]
  fin_cases r
  · simp [pairIndicator, hrep0, ho0, ho1, ho2, ho3, ho4', ho5', ho6', pairCos, ang]
  · simp [pairIndicator, hrep1, h10, ho0, ho1, ho2, ho3, ho4', ho5', ho6', pairCos, ang]; ring
  · simp [pairIndicator, hrep2, h20, ho0, ho1, ho2, ho3, ho4', ho5', ho6', pairCos, ang]; ring
  · simp [pairIndicator, hrep3, h30, ho0, ho1, ho2, ho3, ho4', ho5', ho6', pairCos, ang]; ring

private lemma M4_eq_sum_pat (u v : Fin 4 → ZMod 7) :
    M4 u v =
      (∑ p : Fin 4 → Fin 4,
        qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
          ∏ j : Fin 4, qcZEval (pairCosZ (p j) (orb1 (u j - v j))) (Real.cos (Real.pi / 7))) /
        (52437840 : ℝ) := by
  simp only [M4, Matrix.of_apply]
  have hcos_diff : ∀ ξ : Fin 4 → ZMod 7,
      Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j))) =
        Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j)) := by
    intro ξ
    rw [← Finset.sum_sub_distrib]
    choose q hq using fun j => ang_sub_mod (ξ j) (u j) (v j)
    have hsum_q : (∑ j : Fin 4, (ang (ξ j) (u j) - ang (ξ j) (v j))) =
        (∑ j : Fin 4, ang (ξ j) (u j - v j)) + ((∑ j : Fin 4, q j : ℤ) : ℝ) * (2 * Real.pi) := by
      simp_rw [hq, Finset.sum_add_distrib, ← Finset.sum_mul, Int.cast_sum]
    rw [hsum_q, Real.cos_add_int_mul_two_pi]
  simp_rw [hcos_diff, div_mul_eq_mul_div, ← Finset.sum_div]
  congr 1
  have hpart : ∀ ξ : Fin 4 → ZMod 7,
      (∑ p : Fin 4 → Fin 4, ∏ j : Fin 4, pairIndicator (p j) (ξ j)) = 1 := by
    intro ξ
    let p₀ : Fin 4 → Fin 4 := fun j => orb1 (ξ j)
    rw [Finset.sum_eq_single p₀]
    · refine Finset.prod_eq_one fun j _ => ?_
      simp [pairIndicator, p₀]
    · intro p _ hp
      obtain ⟨j₀, hj₀⟩ : ∃ j : Fin 4, p j ≠ p₀ j := by
        by_contra h
        push Not at h
        exact hp (funext h)
      refine Finset.prod_eq_zero (Finset.mem_univ j₀) ?_
      simp [pairIndicator, p₀, hj₀.symm]
    · intro h; exact absurd (Finset.mem_univ p₀) h
  calc
    ∑ ξ : Fin 4 → ZMod 7,
        qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
          (Real.cos (Real.pi / 7)) * Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j))
      = ∑ ξ : Fin 4 → ZMod 7, ∑ p : Fin 4 → Fin 4,
          (∏ j : Fin 4, pairIndicator (p j) (ξ j)) *
            (qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
              (Real.cos (Real.pi / 7)) * Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j))) := by
        refine Finset.sum_congr rfl fun ξ _ => ?_
        rw [← Finset.sum_mul, hpart ξ, one_mul]
    _ = ∑ p : Fin 4 → Fin 4, ∑ ξ : Fin 4 → ZMod 7,
          (∏ j : Fin 4, pairIndicator (p j) (ξ j)) *
            (qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
              Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j))) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun ξ _ => ?_
        by_cases hp : ∀ j : Fin 4, orb1 (ξ j) = p j
        · simp [hp]
        · push Not at hp
          rcases hp with ⟨j₀, hj₀⟩
          have hz : (∏ j : Fin 4, pairIndicator (p j) (ξ j)) = 0 :=
            Finset.prod_eq_zero (Finset.mem_univ j₀) (by simp [pairIndicator, hj₀])
          simp [hz]
    _ = ∑ p : Fin 4 → Fin 4,
          qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
            ∑ ξ : Fin 4 → ZMod 7,
              (∏ j : Fin 4, pairIndicator (p j) (ξ j)) *
                Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j)) := by
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun ξ _ => by ring
    _ = ∑ p : Fin 4 → Fin 4,
          qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) (Real.cos (Real.pi / 7)) *
            ∏ j : Fin 4, qcZEval (pairCosZ (p j) (orb1 (u j - v j))) (Real.cos (Real.pi / 7)) := by
        refine Finset.sum_congr rfl fun p _ => ?_
        congr 1
        rw [sum_cos_even_prod 4 (fun j x => pairIndicator (p j) x) (fun j x => pairIndicator_even (p j) x)]
        refine Finset.prod_congr rfl fun j _ => sum_pairIndicator_cos (p j) (u j - v j)

private lemma M4_eq_qcZEval (u v : Fin 4 → ZMod 7) :
    M4 u v =
      qcZEval (m4SumZ (orb1 (u 0 - v 0)) (orb1 (u 1 - v 1)) (orb1 (u 2 - v 2)) (orb1 (u 3 - v 3)))
        (Real.cos (Real.pi / 7)) / (3436566282240 : ℝ) := by
  rw [M4_eq_sum_pat u v]
  let d : Fin 4 → Fin 4 := fun j => orb1 (u j - v j)
  have h := qcZEval_m4SumZ_eq_sum d
  dsimp [d] at h
  rw [h]
  norm_num [div_eq_mul_inv]
  ring

theorem M4_isTier1aFeasible : IsTier1aFeasible 4 M4 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · -- PSD: sum of nonnegative weights times cos(θ_u - θ_v)
    have hterm : ∀ ξ : Fin 4 → ZMod 7,
        (Matrix.of fun u v : Fin 4 → ZMod 7 =>
          (qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
            (Real.cos (Real.pi / 7)) / (52437840 : ℝ)) *
            Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j)))).PosSemidef := by
      intro ξ
      have hw_nn : 0 ≤ qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
          (Real.cos (Real.pi / 7)) / (52437840 : ℝ) := by
        have hlo := qcZLo10_le (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
        have h0 : 0 ≤ qcZLo10 (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3))) :=
          weight4_lo_nonneg _ _ _ _
        have h0R : (0 : ℝ) ≤ (qcZLo10 (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3))) : ℝ) := by
          exact_mod_cast h0
        have hqc : 0 ≤ qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
            (Real.cos (Real.pi / 7)) := by linarith
        positivity
      have hcos_psd := posSemidef_cos_sub (fun u : Fin 4 → ZMod 7 => ∑ j : Fin 4, ang (ξ j) (u j))
      exact hcos_psd.smul hw_nn
    have hM4_sum : M4 = ∑ ξ : Fin 4 → ZMod 7,
        Matrix.of (fun u v : Fin 4 → ZMod 7 =>
          (qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3)))
            (Real.cos (Real.pi / 7)) / (52437840 : ℝ)) *
            Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j)))) := by
      ext u v
      simp [M4, Matrix.sum_apply]
    rw [hM4_sum]
    exact Finset.sum_induction _ (fun A => Matrix.PosSemidef A) (fun _ _ hA hB => hA.add hB)
      Matrix.PosSemidef.zero fun ξ _ => hterm ξ
  · -- nonneg
    intro u v
    rw [M4_eq_qcZEval u v]
    let d : Fin 4 → Fin 4 := fun j => orb1 (u j - v j)
    let σ := Tuple.sort d
    have hmono := Tuple.monotone_sort d
    have h01 : d (σ 0) ≤ d (σ 1) := hmono (by decide)
    have h12 : d (σ 1) ≤ d (σ 2) := hmono (by decide)
    have h23 : d (σ 2) ≤ d (σ 3) := hmono (by decide)
    have hlo_nn := m4SumZ_nonneg_mono (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3)) h01 h12 h23
    have hlo := qcZLo10_le (m4SumZ (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3)))
    have hloR : (0 : ℝ) ≤ (qcZLo10 (m4SumZ (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3))) : ℝ) := by
      exact_mod_cast hlo_nn
    have hperm := qcZEval_m4SumZ_perm σ d
    dsimp [d] at hperm
    have hval : 0 ≤ qcZEval (m4SumZ (orb1 (u 0 - v 0)) (orb1 (u 1 - v 1)) (orb1 (u 2 - v 2))
        (orb1 (u 3 - v 3))) (Real.cos (Real.pi / 7)) := by linarith
    positivity
  · -- diag_one
    intro u
    rw [M4_eq_qcZEval u u]
    have horb0 : orb1 (0 : ZMod 7) = 0 := by decide
    simp only [sub_self, horb0, m4SumZ_diag, qcZEval]
    norm_num
  · -- adj_zero
    intro u v hadj
    rw [M4_eq_qcZEval u v]
    let d : Fin 4 → Fin 4 := fun j => orb1 (u j - v j)
    let σ := Tuple.sort d
    have hmono := Tuple.monotone_sort d
    have hadj_bin : ∀ j : Fin 4, d j = 0 ∨ d j = 1 := by
      intro j
      have hj := hadj.2 j
      rcases hj with hj | hj
      · left; simp [d, hj]; decide
      · right
        have hstep : ∀ x y : ZMod 7, (x - y = 1 ∨ y - x = 1) → orb1 (x - y) = 1 := by decide
        rw [c7_adj] at hj
        exact hstep (u j) (v j) hj
    have hne1 : ∃ j : Fin 4, d j = 1 := by
      by_contra hall
      push Not at hall
      have h0 : ∀ j : Fin 4, d j = 0 := fun j =>
        (hadj_bin j).resolve_right (hall j)
      have huv : u = v := by
        ext j
        have horb0 : ∀ x : ZMod 7, orb1 x = 0 → x = 0 := by decide
        exact sub_eq_zero.mp (horb0 _ (h0 j))
      exact hadj.ne huv
    have hperm_bin : ∀ j : Fin 4, d (σ j) = 0 ∨ d (σ j) = 1 := fun j => hadj_bin (σ j)
    have hne1_perm : d (σ 0) = 1 ∨ d (σ 1) = 1 ∨ d (σ 2) = 1 ∨ d (σ 3) = 1 := by
      rcases hne1 with ⟨j, hj⟩
      obtain ⟨k, hk_eq⟩ : ∃ k : Fin 4, σ.symm j = k := ⟨σ.symm j, rfl⟩
      have hk : d (σ k) = 1 := by simpa [← hk_eq] using hj
      fin_cases k <;> simp_all
    have hne23 : ∀ j : Fin 4, d (σ j) ≠ 2 ∧ d (σ j) ≠ 3 := by
      intro j
      (rcases hperm_bin j with h | h) <;> rw [h] <;> constructor <;> decide
    have hz := m4SumZ_edges (d (σ 0)) (d (σ 1)) (d (σ 2)) (d (σ 3))
      (hmono (by decide)) (hmono (by decide)) (hmono (by decide)) hne1_perm
      (hne23 0).1 (hne23 1).1 (hne23 2).1 (hne23 3).1
      (hne23 0).2 (hne23 1).2 (hne23 2).2 (hne23 3).2
    have hperm := qcZEval_m4SumZ_perm σ d
    rw [hz] at hperm
    have hz0 : qcZEval qcZZero (Real.cos (Real.pi / 7)) = 0 := by simp [qcZZero, qcZEval]
    rw [hz0] at hperm
    dsimp [d] at hperm
    rw [← hperm, zero_div]
  · -- box_le
    intro w u
    have hbox_sum :
        ∑ v ∈ boxFinset u, M4 w v =
          ∑ b : Fin 4 → Bool, M4 w (fun j => u j + if b j then 1 else 0) := by
      refine (Finset.sum_bij (fun (b : Fin 4 → Bool) _ => fun j => u j + if b j then 1 else 0)
        ?_ ?_ ?_ (fun _ _ => rfl)).symm
      · intro b _
        simp only [boxFinset, Finset.mem_filter, Finset.mem_univ, true_and]
        intro j
        by_cases hbj : b j = true <;> simp [hbj]
      · intro b₁ _ b₂ _ h
        ext j
        have hj := congrFun h j
        have h10 : (1 : ZMod 7) ≠ 0 := by decide
        by_contra hne
        have hinj : ∀ a b : Bool,
            (u j + (if a then (1 : ZMod 7) else 0) = u j + (if b then 1 else 0)) → a = b := by
          intro a b hab
          cases a <;> cases b <;> simp only [Bool.false_eq_true, ↓reduceIte, add_zero] at hab ⊢
          · exact False.elim (h10 (by linear_combination -hab))
          · exact False.elim (h10 (by linear_combination hab))
        exact hne (hinj (b₁ j) (b₂ j) hj)
      · intro v hv
        simp only [boxFinset, Finset.mem_filter, Finset.mem_univ, true_and] at hv
        refine ⟨fun j => decide (v j ≠ u j), Finset.mem_univ _, ?_⟩
        ext j
        rcases hv j with hj | hj
        · simp [hj]
        · have h10 : (1 : ZMod 7) ≠ 0 := by decide
          have hne : v j ≠ u j := by
            rw [hj]
            intro heq
            exact h10 (add_eq_left.mp heq)
          dsimp only
          rw [if_pos (decide_eq_true hne), hj]
    rw [hbox_sum]
    have hpat :
        (∑ b : Fin 4 → Bool, M4 w (fun j => u j + if b j then 1 else 0)) =
          qcZEval (m4BoxSumZ (boxType (w 0 - u 0)) (boxType (w 1 - u 1))
            (boxType (w 2 - u 2)) (boxType (w 3 - u 3))) (Real.cos (Real.pi / 7)) /
            (3436566282240 : ℝ) := by
      let c := Real.cos (Real.pi / 7)
      simp_rw [M4_eq_sum_pat, ← Finset.sum_div]
      rw [Finset.sum_comm]
      have hprod_bool4 : ∀ (f : Fin 4 → Bool → ℝ),
          (∑ b : Fin 4 → Bool, ∏ j : Fin 4, f j (b j)) =
            ∏ j : Fin 4, (f j false + f j true) := by
        intro f
        have heq := Fintype.sum_equiv (fin4FunEquiv Bool)
          (fun b => ∏ j : Fin 4, f j (b j))
          (fun q => f 0 q.1 * f 1 q.2.1 * f 2 q.2.2.1 * f 3 q.2.2.2)
          (fun b => by
            rw [Fin.prod_univ_four]
            simp only [fin4FunEquiv, Equiv.coe_fn_mk])
        rw [heq]
        simp_rw [Fintype.sum_prod_type, Fintype.sum_bool]
        rw [Fin.prod_univ_four]
        ring
      have hswap :
          (∑ p : Fin 4 → Fin 4, ∑ b : Fin 4 → Bool,
            qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
              ∏ j : Fin 4, qcZEval (pairCosZ (p j) (orb1 (w j - (u j + if b j then 1 else 0)))) c) =
          ∑ p : Fin 4 → Fin 4,
            qcZEval (weight4 (p 0) (p 1) (p 2) (p 3)) c *
              ∏ j : Fin 4, qcZEval (boxPairCosZ (p j) (boxType (w j - u j))) c := by
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [← Finset.mul_sum]
        congr 1
        refine (hprod_bool4 fun j bj =>
          qcZEval (pairCosZ (p j) (orb1 (w j - (u j + if bj then 1 else 0)))) c).trans ?_
        refine Finset.prod_congr rfl fun j _ => ?_
        have heq0 : w j - (u j + if false = true then 1 else 0) = w j - u j := by simp
        have heq1 : w j - (u j + if true = true then 1 else 0) = (w j - u j) - 1 := by simp; ring
        rw [heq0, heq1, boxPairCosZ_eq, qcZEval_add]
      rw [hswap]
      let t : Fin 4 → Fin 4 := fun j => boxType (w j - u j)
      have hbox := qcZEval_m4BoxSumZ_eq_sum t
      dsimp [t] at hbox
      have hcoef : (52437840 : ℝ)⁻¹ = (65536 : ℝ) * (3436566282240 : ℝ)⁻¹ := by norm_num
      dsimp only [c]
      rw [hbox, div_eq_mul_inv, div_eq_mul_inv, hcoef]
      ring
    rw [hpat]
    let t : Fin 4 → Fin 4 := fun j => boxType (w j - u j)
    let σ := Tuple.sort t
    have hmono := Tuple.monotone_sort t
    have hhi_le := m4BoxSumZ_le_mono (t (σ 0)) (t (σ 1)) (t (σ 2)) (t (σ 3))
      (hmono (by decide)) (hmono (by decide)) (hmono (by decide))
    have hhi := le_qcZHi10 (m4BoxSumZ (t (σ 0)) (t (σ 1)) (t (σ 2)) (t (σ 3)))
    have hhiR : (qcZHi10 (m4BoxSumZ (t (σ 0)) (t (σ 1)) (t (σ 2)) (t (σ 3))) : ℝ) ≤
        34365662822400000000000 := by
      exact_mod_cast hhi_le
    have hperm := qcZEval_m4BoxSumZ_perm σ t
    dsimp [t] at hperm
    have hqc : qcZEval (m4BoxSumZ (boxType (w 0 - u 0)) (boxType (w 1 - u 1))
        (boxType (w 2 - u 2)) (boxType (w 3 - u 3))) (Real.cos (Real.pi / 7)) ≤ 3436566282240 := by
      linarith
    linarith

theorem M4_tier1aObj_eq : tier1aObj 4 M4 = lovaszThetaC7 ^ 4 := by
  let c := Real.cos (Real.pi / 7)
  have hrow : ∀ u : Fin 4 → ZMod 7,
      ∑ v : Fin 4 → ZMod 7, M4 u v = qcZEval ⟨2793, -15680, 14112⟩ c := by
    intro u
    simp only [M4, Matrix.of_apply]
    rw [Finset.sum_comm]
    have hinner : ∀ ξ : Fin 4 → ZMod 7,
        (∑ v : Fin 4 → ZMod 7,
          (qcZEval (weight4 (orb1 (ξ 0)) (orb1 (ξ 1)) (orb1 (ξ 2)) (orb1 (ξ 3))) c /
            (52437840 : ℝ)) *
            Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j)))) =
          if ξ = 0 then qcZEval ⟨2793, -15680, 14112⟩ c else 0 := by
      intro ξ
      rw [← Finset.mul_sum]
      have hcos_v :
          (∑ v : Fin 4 → ZMod 7,
            Real.cos ((∑ j : Fin 4, ang (ξ j) (u j)) - (∑ j : Fin 4, ang (ξ j) (v j)))) =
            ∑ v : Fin 4 → ZMod 7, Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j)) := by
        refine Finset.sum_congr rfl fun v _ => ?_
        rw [← Finset.sum_sub_distrib]
        choose q hq using fun j => ang_sub_mod (ξ j) (u j) (v j)
        have hsum_q : (∑ j : Fin 4, (ang (ξ j) (u j) - ang (ξ j) (v j))) =
            (∑ j : Fin 4, ang (ξ j) (u j - v j)) + ((∑ j : Fin 4, q j : ℤ) : ℝ) * (2 * Real.pi) := by
          simp_rw [hq, Finset.sum_add_distrib, ← Finset.sum_mul, Int.cast_sum]
        rw [hsum_q, Real.cos_add_int_mul_two_pi]
      rw [hcos_v]
      have hreidx :
          (∑ v : Fin 4 → ZMod 7, Real.cos (∑ j : Fin 4, ang (ξ j) (u j - v j))) =
            ∑ y : Fin 4 → ZMod 7, (∏ _ : Fin 4, (1 : ℝ)) * Real.cos (∑ j : Fin 4, ang (y j) (ξ j)) := by
        let e : (Fin 4 → ZMod 7) ≃ (Fin 4 → ZMod 7) :=
          { toFun v := fun j => u j - v j
            invFun y := fun j => u j - y j
            left_inv v := by ext j; ring
            right_inv y := by ext j; ring }
        have hcomm : ∀ a b : ZMod 7, ang a b = ang b a := fun a b => by
          simp only [ang, mul_comm a.val b.val]
        refine Fintype.sum_equiv e _ _ fun v => ?_
        simp only [Finset.prod_const, Finset.card_fin, one_pow, one_mul]
        congr 1
        refine Finset.sum_congr rfl fun j _ => ?_
        simp only [e, Equiv.coe_fn_mk]
        exact hcomm (ξ j) (u j - v j)
      rw [hreidx]
      have hprod := sum_cos_even_prod 4 (fun _ _ => (1 : ℝ)) (fun _ _ => rfl) ξ
      rw [hprod]
      have hcs : ∀ t : ZMod 7, (∑ x : ZMod 7, (1 : ℝ) * Real.cos (ang x t)) = if t = 0 then 7 else 0 := by
        intro t
        simp_rw [one_mul]
        rw [← sum_cos_zmod7_eq t]
        refine Finset.sum_congr rfl fun x _ => by simp only [ang, mul_comm x.val t.val]
      simp_rw [hcs]
      by_cases hξ : ξ = 0
      · subst hξ
        have h0 : orb1 (0 : ZMod 7) = 0 := by decide
        have hw0 : weight4 0 0 0 0 = ⟨60999120, -342451200, 308206080⟩ := by decide
        simp only [Pi.zero_apply, ↓reduceIte, Finset.prod_const, Finset.card_fin, h0, hw0]
        simp only [qcZEval]
        push_cast
        ring
      · obtain ⟨j₀, hj₀⟩ : ∃ j : Fin 4, ξ j ≠ 0 := by
          by_contra h
          push Not at h
          exact hξ (funext h)
        have hp0 : (∏ j : Fin 4, if ξ j = 0 then (7 : ℝ) else 0) = 0 :=
          Finset.prod_eq_zero (Finset.mem_univ j₀) (by simp [hj₀])
        rw [if_neg hξ, hp0, mul_zero]
    rw [Finset.sum_congr rfl fun ξ _ => hinner ξ]
    simp only [Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
  simp only [tier1aObj]
  simp_rw [hrow]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_fin, ZMod.card, nsmul_eq_mul]
  have hdiv : ((7 ^ 4 : ℕ) : ℝ) * qcZEval ⟨2793, -15680, 14112⟩ c / (7 : ℝ) ^ 4 =
      qcZEval ⟨2793, -15680, 14112⟩ c := by
    have hpow4 : ((7 ^ 4 : ℕ) : ℝ) = (7 : ℝ) ^ 4 := by norm_num
    rw [hpow4, mul_div_cancel_left₀ _ (by positivity)]
  rw [hdiv, ← lovaszThetaC7_pow_four_eq]

/-- **Theorem O1 (Base Case `k = 4`)**: `Tier1a` collapses identically to `ϑ(C₇)^4` on `C₇^⊠4`. -/
theorem tier1a_c7_pow4_exact_collapse :
    ∃ M : Matrix (Fin 4 → ZMod 7) (Fin 4 → ZMod 7) ℝ,
      IsTier1aFeasible 4 M ∧ tier1aObj 4 M = lovaszThetaC7 ^ 4 :=
  ⟨M4, M4_isTier1aFeasible, M4_tier1aObj_eq⟩

/-- **Theorem O1 (All Multiples `4q`, `q ≥ 1`)**: For every `q ≥ 1`, `Tier1a` on `C₇^⊠(4q)`
admits a strictly interior-box feasible solution achieving `ϑ(C₇)^(4q)`. -/
theorem tier1a_c7_pow_4q_exact_collapse :
    ∀ q : ℕ, 1 ≤ q →
      ∃ M : Matrix (Fin (4 * q) → ZMod 7) (Fin (4 * q) → ZMod 7) ℝ,
        IsTier1aFeasible (4 * q) M ∧ tier1aObj (4 * q) M = lovaszThetaC7 ^ (4 * q) := by
  intro q hq
  induction q with
  | zero => exact absurd hq (by decide)
  | succ k ih =>
      by_cases hk0 : k = 0
      · subst hk0
        simpa using tier1a_c7_pow4_exact_collapse
      · have hk1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hk0
        rcases ih hk1 with ⟨Mk, hMk, hobjk⟩
        refine ⟨kronC7 Mk M4, hMk.kronecker M4_isTier1aFeasible |>.1, ?_⟩
        have hobj := (hMk.kronecker M4_isTier1aFeasible).2
        rw [hobjk, M4_tier1aObj_eq, ← pow_add] at hobj
        simpa [Nat.mul_succ] using hobj


/-! ## Section 3: Theorem O3 — Low-Degree Boolean & Coppersmith–Winograd Tensor Barriers -/

/-- A mode-`m` tensor `T` has Boolean polynomial / junta degree `≤ d` if it is a finite sum of
terms each depending on at most `d` coordinates. -/
def HasBoolPolyDegreeLe {V F : Type*} [AddCommMonoid F] (m d : ℕ) (T : (Fin m → V) → F) : Prop :=
  ∃ (N : ℕ) (P : Fin N → (Fin m → V) → F),
    (∀ r : Fin N, ∃ S : Finset (Fin m), S.card ≤ d ∧ DependsOnlyOn S (P r)) ∧
      ∀ v : Fin m → V, T v = ∑ r : Fin N, P r v

private def boolWeight {m : ℕ} (b : Fin m → Bool) : ℕ :=
  (Finset.univ.filter fun i : Fin m => b i = true).card

private def extBoolS {m : ℕ} (S : Finset (Fin m)) (ψ : S → Bool) : Fin m → Bool :=
  fun i => if h : i ∈ S then ψ ⟨i, h⟩ else false

private lemma nat_desc_choose_identity (m s p k : ℕ) (hs : s ≤ m) (hp : p ≤ s) (hk : k ≤ m) :
    m.descFactorial s * (if p ≤ k then (m - s).choose (k - p) else 0) =
      m.choose k * k.descFactorial p * (m - k).descFactorial (s - p) := by
  by_cases hpk : p ≤ k
  · rw [if_pos hpk]
    by_cases hqk : s - p ≤ m - k
    · have hkp_le : k - p ≤ m - s := by omega
      have hpos : 0 < (k - p).factorial * (m - k - (s - p)).factorial :=
        Nat.mul_pos (Nat.factorial_pos _) (Nat.factorial_pos _)
      apply Nat.mul_right_cancel hpos
      have hl : m.descFactorial s * (m - s).choose (k - p) *
          ((k - p).factorial * (m - k - (s - p)).factorial) = m.factorial := by
        have hsub : m - s - (k - p) = m - k - (s - p) := by omega
        calc
          m.descFactorial s * (m - s).choose (k - p) *
              ((k - p).factorial * (m - k - (s - p)).factorial)
            = m.descFactorial s * ((m - s).choose (k - p) * (k - p).factorial *
                (m - s - (k - p)).factorial) := by rw [hsub]; ring
          _ = m.descFactorial s * (m - s).factorial := by
                rw [Nat.choose_mul_factorial_mul_factorial hkp_le]
          _ = (m - s).factorial * m.descFactorial s := by ring
          _ = m.factorial := Nat.factorial_mul_descFactorial hs
      have hr : m.choose k * k.descFactorial p * (m - k).descFactorial (s - p) *
          ((k - p).factorial * (m - k - (s - p)).factorial) = m.factorial := by
        calc
          m.choose k * k.descFactorial p * (m - k).descFactorial (s - p) *
              ((k - p).factorial * (m - k - (s - p)).factorial)
            = m.choose k * ((k - p).factorial * k.descFactorial p) *
                ((m - k - (s - p)).factorial * (m - k).descFactorial (s - p)) := by ring
          _ = m.choose k * k.factorial * (m - k).factorial := by
                rw [Nat.factorial_mul_descFactorial hpk, Nat.factorial_mul_descFactorial hqk]
          _ = m.factorial := Nat.choose_mul_factorial_mul_factorial hk
      exact hl.trans hr.symm
    · have hlt_q : m - k < s - p := Nat.lt_of_not_ge hqk
      have hlt_c : m - s < k - p := by omega
      rw [Nat.choose_eq_zero_of_lt hlt_c, Nat.descFactorial_eq_zero_iff_lt.mpr hlt_q]
      ring
  · rw [if_neg hpk]
    have hlt_p : k < p := Nat.lt_of_not_ge hpk
    rw [Nat.descFactorial_eq_zero_iff_lt.mpr hlt_p]
    ring

private lemma card_bool_slice_ext {m : ℕ} (S : Finset (Fin m)) (ψ : S → Bool) (k : ℕ) :
    (Finset.univ.filter fun b : Fin m → Bool =>
        boolWeight b = k ∧ ∀ j : S, b j.1 = ψ j).card =
      if (Finset.univ.filter fun j : S => ψ j = true).card ≤ k then
        (m - S.card).choose (k - (Finset.univ.filter fun j : S => ψ j = true).card)
      else 0 := by
  classical
  let p := (Finset.univ.filter fun j : S => ψ j = true).card
  let Sc := (Finset.univ : Finset (Fin m)) \ S
  have hSc_card : Sc.card = m - S.card := by
    rw [Finset.card_sdiff_of_subset (Finset.subset_univ S), Finset.card_univ, Fintype.card_fin]
  have hwt : ∀ b : Fin m → Bool, (∀ j : S, b j.1 = ψ j) →
      boolWeight b = p + (Sc.filter fun i => b i = true).card := by
    intro b hb
    simp only [boolWeight, p]
    have hpart : (Finset.univ.filter fun i : Fin m => b i = true) =
        (S.filter fun i => b i = true) ∪ (Sc.filter fun i => b i = true) := by
      ext i
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union,
        Finset.mem_sdiff, Sc]
      tauto
    have hdisj : Disjoint (S.filter fun i => b i = true) (Sc.filter fun i => b i = true) := by
      rw [Finset.disjoint_left]
      intro i hi1 hi2
      simp only [Finset.mem_filter, Finset.mem_sdiff, Sc] at hi1 hi2
      exact hi2.1.2 hi1.1
    rw [hpart, Finset.card_union_of_disjoint hdisj]
    congr 1
    refine Finset.card_bij (fun i hi => ⟨i, (Finset.mem_filter.mp hi).1⟩) ?_ ?_ ?_
    · intro i hi
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      have hib := (Finset.mem_filter.mp hi).2
      rw [← hb ⟨i, (Finset.mem_filter.mp hi).1⟩]
      exact hib
    · intro i₁ _ i₂ _ h
      exact congrArg Subtype.val h
    · rintro ⟨i, hiS⟩ hj
      refine ⟨i, Finset.mem_filter.mpr ⟨hiS, ?_⟩, rfl⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hj
      rw [hb ⟨i, hiS⟩]
      exact hj
  by_cases hpk : p ≤ k
  · rw [if_pos hpk, ← hSc_card, ← Finset.card_powersetCard (k - p) Sc]
    refine Finset.card_bij
      (fun b _ => Sc.filter fun i => b i = true)
      ?_ ?_ ?_
    · intro b hb
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hb
      rw [Finset.mem_powersetCard]
      exact ⟨Finset.filter_subset _ Sc, by have := hwt b hb.2; omega⟩
    · intro b₁ hb₁ b₂ hb₂ hset
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hb₁ hb₂
      ext i
      by_cases hiS : i ∈ S
      · rw [hb₁.2 ⟨i, hiS⟩, hb₂.2 ⟨i, hiS⟩]
      · have hiSc : i ∈ Sc := Finset.mem_sdiff.mpr ⟨Finset.mem_univ i, hiS⟩
        have hmem : (i ∈ Sc.filter fun j => b₁ j = true) ↔ (i ∈ Sc.filter fun j => b₂ j = true) := by
          rw [hset]
        simp only [Finset.mem_filter, hiSc, true_and] at hmem
        exact Bool.eq_iff_iff.mpr (by simpa using hmem)
    · intro A hA
      rw [Finset.mem_powersetCard] at hA
      let b : Fin m → Bool := fun i => if h : i ∈ S then ψ ⟨i, h⟩ else decide (i ∈ A)
      have hb_eq : ∀ j : S, b j.1 = ψ j := fun j => by simp [b, j.2]
      have hfilt : (Sc.filter fun i => b i = true) = A := by
        ext i
        simp only [Finset.mem_filter, Finset.mem_sdiff, Finset.mem_univ, true_and, Sc, b]
        constructor
        · rintro ⟨hiS, hi⟩
          simpa [hiS] using hi
        · intro hiA
          have hiSc : i ∉ S := (Finset.mem_sdiff.mp (hA.1 hiA)).2
          exact ⟨hiSc, by simp [hiSc, hiA]⟩
      refine ⟨b, Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_, hb_eq⟩, hfilt⟩
      rw [hwt b hb_eq, hfilt, hA.2]
      omega
  · rw [if_neg hpk]
    rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro b _ h
    have hb := hwt b h.2
    omega

private noncomputable def descPoly {F : Type*} [CommRing F] (p : ℕ) (X : F[X]) : F[X] :=
  ∏ t ∈ Finset.range p, (X - Polynomial.C (t : F))

private lemma descPoly_natDegree {F : Type*} [Field F] (p : ℕ) {X : F[X]}
    (hX : X.natDegree ≤ 1) : (descPoly p X).natDegree ≤ p := by
  dsimp [descPoly]
  calc
    (∏ t ∈ Finset.range p, (X - Polynomial.C (t : F))).natDegree
      ≤ ∑ t ∈ Finset.range p, (X - Polynomial.C (t : F)).natDegree :=
        Polynomial.natDegree_prod_le _ _
    _ ≤ ∑ _t ∈ Finset.range p, 1 := by
        refine Finset.sum_le_sum fun t _ => ?_
        exact (Polynomial.natDegree_sub_le _ _).trans (by
          simp [hX])
    _ = p := by simp

private lemma descPoly_eval_nat {F : Type*} [CommRing F] (p k : ℕ) :
    (descPoly p Polynomial.X).eval (k : F) = (k.descFactorial p : F) := by
  induction p with
  | zero => simp [descPoly]
  | succ p ih =>
      simp only [descPoly] at ih ⊢
      rw [Finset.prod_range_succ, Polynomial.eval_mul, ih, Polynomial.eval_sub,
        Polynomial.eval_X, Polynomial.eval_C, Nat.descFactorial_succ]
      by_cases hkp : p ≤ k
      · push_cast [hkp]
        ring
      · have hlt : k < p := Nat.lt_of_not_ge hkp
        have h1 : k.descFactorial p = 0 := Nat.descFactorial_eq_zero_iff_lt.mpr hlt
        simp [h1]

/-- **Theorem O3a (`no_low_degree_clique_tensor`)**: Over any field `F` of characteristic `0`,
no clique tensor of order `m ≥ 3` on a graph with a non-edge can have Boolean degree `≤ m - 2`. -/
theorem no_low_degree_clique_tensor {V F : Type*} [Field F] [CharZero F]
    {G : SimpleGraph V} {m : ℕ} (hm : 3 ≤ m) {u w : V} (hne : u ≠ w) (hnadj : ¬ G.Adj u w)
    {T : (Fin m → V) → F} (hT : IsCliqueTensor G m T) :
    ¬ HasBoolPolyDegreeLe m (m - 2) T := by
  classical
  rintro ⟨N, P, hdeg, hsum⟩
  choose S hSdeg hSdep using hdeg
  let emb : (Fin m → Bool) → (Fin m → V) := fun b i => if b i then w else u
  let T' : (Fin m → Bool) → F := fun b => T (emb b)
  let wtSum (k : ℕ) : F :=
    ∑ b ∈ Finset.univ.filter (fun b : Fin m → Bool => boolWeight b = k), T' b
  have hwt0 : wtSum 0 = T (fun _ => u) := by
    have hf0 : (Finset.univ.filter fun b : Fin m → Bool => boolWeight b = 0) =
        {fun _ => false} := by
      ext b
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton, boolWeight,
        Finset.card_eq_zero]
      constructor
      · intro h; ext i
        refine Bool.eq_false_iff.mpr fun hbi => ?_
        have hmem : i ∈ Finset.univ.filter (fun i : Fin m => b i = true) :=
          Finset.mem_filter.mpr ⟨Finset.mem_univ i, hbi⟩
        rw [h] at hmem
        simp at hmem
      · intro h; rw [h]; simp
    simp [wtSum, hf0, T', emb]
  have hwt_zero : ∀ k : ℕ, 1 ≤ k → k ≤ m - 1 → wtSum k = 0 := by
    intro k hk1 hkm
    refine Finset.sum_eq_zero fun b hb => ?_
    have hbk : boolWeight b = k := (Finset.mem_filter.mp hb).2
    have htrue : ∃ i₁ : Fin m, b i₁ = true := by
      by_contra h
      push Not at h
      have hz : boolWeight b = 0 := by
        simp [boolWeight, Finset.filter_eq_empty_iff.mpr fun i _ => h i]
      omega
    have hfalse : ∃ i₀ : Fin m, b i₀ = false := by
      by_contra h
      have hball : ∀ i : Fin m, b i = true := fun i => by
        by_contra hbi
        exact h ⟨i, Bool.eq_false_iff.mpr hbi⟩
      have hm_eq : boolWeight b = m := by
        simp [boolWeight, hball]
      omega
    rcases htrue with ⟨i₁, hi₁⟩
    rcases hfalse with ⟨i₀, hi₀⟩
    refine hT.nonclique_zero (emb b) fun hclq => ?_
    have hu_mem : u ∈ Set.range (emb b) := ⟨i₀, by simp [emb, hi₀]⟩
    have hw_mem : w ∈ Set.range (emb b) := ⟨i₁, by simp [emb, hi₁]⟩
    exact hnadj (hclq hu_mem hw_mem hne)
  -- Build degree <= (m - 2) polynomial Q(X) matching wtSum k / C(m, k)
  let Q : F[X] :=
    ∑ r : Fin N, ∑ ψ : S r → Bool,
      Polynomial.C (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ))) *
        descPoly (Finset.univ.filter fun j : S r => ψ j = true).card Polynomial.X *
        descPoly ((S r).card - (Finset.univ.filter fun j : S r => ψ j = true).card)
          (Polynomial.C (m : F) - Polynomial.X)
  have hQ_deg : Q.natDegree ≤ m - 2 := by
    refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun r _ => ?_
    refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun ψ _ => ?_
    set pr := (Finset.univ.filter fun j : S r => ψ j = true).card
    set qr := (S r).card - pr
    have hp_le : pr ≤ (S r).card := by
      have hcf := Finset.card_filter_le (Finset.univ : Finset (S r)) (fun j => ψ j = true)
      simpa [pr] using hcf
    have hpq : pr + qr ≤ m - 2 := by
      have hsr := hSdeg r
      dsimp [qr]
      omega
    have h1 := descPoly_natDegree pr (Polynomial.natDegree_X_le : (Polynomial.X : F[X]).natDegree ≤ 1)
    have h2 := descPoly_natDegree qr (by
      refine (Polynomial.natDegree_sub_le (Polynomial.C (m : F)) Polynomial.X).trans ?_
      rw [Polynomial.natDegree_C]
      exact max_le (Nat.zero_le _) Polynomial.natDegree_X_le)
    have hdeg_term :
        (Polynomial.C (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ))) *
            descPoly pr Polynomial.X * descPoly qr (Polynomial.C (m : F) - Polynomial.X)).natDegree ≤
          pr + qr := by
      have hm1 := Polynomial.natDegree_mul_le (p := Polynomial.C
        (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ))) * descPoly pr Polynomial.X)
        (q := descPoly qr (Polynomial.C (m : F) - Polynomial.X))
      have hm2 := Polynomial.natDegree_C_mul_le
        (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ)))
        (descPoly pr Polynomial.X)
      exact hm1.trans (Nat.add_le_add (hm2.trans h1) h2)
    exact hdeg_term.trans hpq
  have hQ_eval : ∀ k : ℕ, k ≤ m → (m.choose k : F) * Q.eval (k : F) = wtSum k := by
    intro k hk
    simp only [Q, Polynomial.eval_finsetSum, Finset.mul_sum]
    have hterm_r : ∀ r : Fin N,
        (∑ ψ : S r → Bool, (m.choose k : F) *
          (Polynomial.C (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ))) *
            descPoly (Finset.univ.filter fun j : S r => ψ j = true).card Polynomial.X *
            descPoly ((S r).card - (Finset.univ.filter fun j : S r => ψ j = true).card)
              (Polynomial.C (m : F) - Polynomial.X)).eval (k : F)) =
        ∑ b ∈ Finset.univ.filter (fun b : Fin m → Bool => boolWeight b = k), P r (emb b) := by
      intro r
      have hs_le : (S r).card ≤ m := (hSdeg r).trans (by omega)
      have hdesc_ne : (m.descFactorial (S r).card : F) ≠ 0 := by
        exact_mod_cast (Nat.pos_iff_ne_zero.mp (Nat.descFactorial_pos.mpr hs_le))
      have hsub_eval : ∀ q : ℕ,
          (descPoly q (Polynomial.C (m : F) - Polynomial.X)).eval (k : F) =
            ((m - k).descFactorial q : F) := by
        intro q
        dsimp [descPoly]
        rw [Polynomial.eval_prod]
        have hcomp : (∏ t ∈ Finset.range q,
            ((Polynomial.C (m : F) - Polynomial.X - Polynomial.C (t : F)).eval (k : F))) =
            (descPoly q Polynomial.X).eval ((m - k : ℕ) : F) := by
          dsimp [descPoly]
          rw [Polynomial.eval_prod]
          refine Finset.prod_congr rfl fun t _ => ?_
          simp only [Polynomial.eval_sub, Polynomial.eval_C, Polynomial.eval_X, Nat.cast_sub hk]
        rw [hcomp, descPoly_eval_nat]
      have hcoeff : ∀ ψ : S r → Bool,
          (m.choose k : F) *
            ((m.descFactorial (S r).card : F)⁻¹ * P r (emb (extBoolS (S r) ψ)) *
              (descPoly (Finset.univ.filter fun j : S r => ψ j = true).card Polynomial.X).eval (k : F) *
              (descPoly ((S r).card - (Finset.univ.filter fun j : S r => ψ j = true).card)
                (Polynomial.C (m : F) - Polynomial.X)).eval (k : F)) =
            P r (emb (extBoolS (S r) ψ)) *
              ((Finset.univ.filter fun b : Fin m → Bool =>
                boolWeight b = k ∧ ∀ j : S r, b j.1 = ψ j).card : F) := by
        intro ψ
        set pr := (Finset.univ.filter fun j : S r => ψ j = true).card
        have hp_le : pr ≤ (S r).card := by
          have hcf := Finset.card_filter_le (Finset.univ : Finset (S r)) (fun j => ψ j = true)
          simpa [pr] using hcf
        rw [descPoly_eval_nat, hsub_eval, card_bool_slice_ext (S r) ψ k]
        have hid : (m.descFactorial (S r).card : F) *
            ((if pr ≤ k then (m - (S r).card).choose (k - pr) else 0 : ℕ) : F) =
            (m.choose k : F) * (k.descFactorial pr : F) * ((m - k).descFactorial ((S r).card - pr) : F) := by
          exact_mod_cast nat_desc_choose_identity m (S r).card pr k hs_le hp_le hk
        have hcalc : (m.choose k : F) * ((m.descFactorial (S r).card : F)⁻¹ *
            P r (emb (extBoolS (S r) ψ)) * (k.descFactorial pr : F) *
            ((m - k).descFactorial ((S r).card - pr) : F)) =
            P r (emb (extBoolS (S r) ψ)) * ((m.descFactorial (S r).card : F)⁻¹ *
              ((m.choose k : F) * (k.descFactorial pr : F) *
                ((m - k).descFactorial ((S r).card - pr) : F))) := by ring
        rw [hcalc, ← hid]
        field_simp [hdesc_ne]
        dsimp only [pr]
      have hterm_eq : ∀ ψ : S r → Bool,
          (m.choose k : F) *
            (Polynomial.C (((m.descFactorial (S r).card : F)⁻¹) * P r (emb (extBoolS (S r) ψ))) *
              descPoly (Finset.univ.filter fun j : S r => ψ j = true).card Polynomial.X *
              descPoly ((S r).card - (Finset.univ.filter fun j : S r => ψ j = true).card)
                (Polynomial.C (m : F) - Polynomial.X)).eval (k : F) =
            ∑ b ∈ Finset.univ.filter (fun b : Fin m → Bool =>
              boolWeight b = k ∧ ∀ j : S r, b j.1 = ψ j), P r (emb b) := by
        intro ψ
        simp only [Polynomial.eval_mul, Polynomial.eval_C]
        rw [hcoeff ψ]
        have hcongr : ∀ b ∈ Finset.univ.filter (fun b : Fin m → Bool =>
              boolWeight b = k ∧ ∀ j : S r, b j.1 = ψ j),
            P r (emb b) = P r (emb (extBoolS (S r) ψ)) := by
          intro b hb
          refine hSdep r (emb b) (emb (extBoolS (S r) ψ)) fun i hi => ?_
          have hbj := (Finset.mem_filter.mp hb).2.2 ⟨i, hi⟩
          simp [emb, extBoolS, hi, hbj]
        rw [Finset.sum_congr rfl hcongr, Finset.sum_const, nsmul_eq_mul, mul_comm]
      simp_rw [hterm_eq]
      refine (Finset.sum_biUnion ?_).symm.trans ?_
      · intro ψ₁ _ ψ₂ _ hne_ψ
        change Disjoint _ _
        rw [Finset.disjoint_left]
        intro b hb1 hb2
        apply hne_ψ
        ext j
        exact (Finset.mem_filter.mp hb1).2.2 j |>.symm.trans ((Finset.mem_filter.mp hb2).2.2 j)
      · refine Finset.sum_congr ?_ fun _ _ => rfl
        ext b
        simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, Finset.mem_filter]
        exact ⟨fun ⟨ψ, h1, h2⟩ => h1, fun hb => ⟨fun j => b j.1, hb, fun _ => rfl⟩⟩
    simp_rw [hterm_r]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => (hsum (emb b)).symm
  have hQ_zero : Q = 0 := by
    by_contra hnz
    let R := (Finset.Icc 1 (m - 1)).image (fun k : ℕ => (k : F))
    have hR_sub : ∀ x ∈ R, x ∈ Q.roots := by
      intro x hx
      rw [Finset.mem_image] at hx
      rcases hx with ⟨k, hk, rfl⟩
      have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
      have hkm : k ≤ m - 1 := (Finset.mem_Icc.mp hk).2
      have hk_le : k ≤ m := by omega
      have hch_ne : (m.choose k : F) ≠ 0 := by
        exact_mod_cast (Nat.pos_iff_ne_zero.mp (Nat.choose_pos hk_le))
      have hev : (m.choose k : F) * Q.eval (k : F) = 0 := by
        rw [hQ_eval k hk_le, hwt_zero k hk1 hkm]
      exact (Polynomial.mem_roots hnz).mpr ((mul_eq_zero.mp hev).resolve_left hch_ne)
    have hcard_R : R.card = m - 1 := by
      rw [Finset.card_image_of_injective _ Nat.cast_injective, Nat.card_Icc]
      omega
    have hnodup : R.val ≤ Q.roots := (Multiset.le_iff_subset R.nodup).mpr fun x hx => hR_sub x hx
    have hle := (Multiset.card_le_card hnodup).trans (Polynomial.card_roots' Q)
    have : m - 1 ≤ m - 2 := by
      simpa [hcard_R] using hle.trans hQ_deg
    omega
  have hzero0 := hQ_eval 0 (Nat.zero_le m)
  rw [hQ_zero, Polynomial.eval_zero, mul_zero, hwt0] at hzero0
  exact hT.diag_ne_zero u hzero0.symm

/-- Coppersmith–Winograd tensor `CW_q` on `Fin 3 → Fin (q + 2)`. -/
def cwTensor (F : Type*) [Zero F] [One F] (q : ℕ) (v : Fin 3 → Fin (q + 2)) : F :=
  let top : Fin (q + 2) := Fin.last (q + 1)
  if (v 0 = 0 ∧ v 1 = 0 ∧ v 2 = top) ∨
     (v 0 = 0 ∧ v 2 = 0 ∧ v 1 = top) ∨
     (v 1 = 0 ∧ v 2 = 0 ∧ v 0 = top) ∨
     (v 0 = 0 ∧ v 1 ≠ 0 ∧ v 1 ≠ top ∧ v 1 = v 2) ∨
     (v 1 = 0 ∧ v 0 ≠ 0 ∧ v 0 ≠ top ∧ v 0 = v 2) ∨
     (v 2 = 0 ∧ v 0 ≠ 0 ∧ v 0 ≠ top ∧ v 0 = v 1) then 1 else 0

/-- **Theorem O3b (`cwTensor_hasSliceRankLe_three`)**: For every field `F` and every `q : ℕ`,
the Coppersmith–Winograd tensor `CW_q` has slice rank at most `3`. -/
theorem cwTensor_hasSliceRankLe_three {F : Type*} [CommRing F] (q : ℕ) :
    HasSliceRankLe 3 (cwTensor F q) 3 := by
  let top : Fin (q + 2) := Fin.last (q + 1)
  have htop_ne : top ≠ 0 := by
    intro h
    have : q + 1 = 0 := congrArg Fin.val h
    omega
  let P : Fin 3 → (Fin 3 → Fin (q + 2)) → F := fun r v =>
    match r with
    | ⟨0, _⟩ => (if v 0 = 0 then (1 : F) else 0) *
        (if (v 1 = 0 ∧ v 2 = top) ∨ (v 2 = 0 ∧ v 1 = top) ∨
            (v 1 ≠ 0 ∧ v 1 ≠ top ∧ v 1 = v 2) then 1 else 0)
    | ⟨1, _⟩ => (if v 1 = 0 then (1 : F) else 0) *
        (if v 0 ≠ 0 ∧ ((v 2 = 0 ∧ v 0 = top) ∨ (v 0 ≠ top ∧ v 0 = v 2)) then 1 else 0)
    | ⟨2, _⟩ => (if v 2 = 0 then (1 : F) else 0) *
        (if v 0 ≠ 0 ∧ v 1 ≠ 0 ∧ v 0 ≠ top ∧ v 0 = v 1 then 1 else 0)
  refine ⟨P, fun r => ?_, fun v => ?_⟩
  · fin_cases r
    · refine ⟨0, fun x => if x = 0 then 1 else 0,
        fun v => if (v 1 = 0 ∧ v 2 = top) ∨ (v 2 = 0 ∧ v 1 = top) ∨
            (v 1 ≠ 0 ∧ v 1 ≠ top ∧ v 1 = v 2) then 1 else 0, ?_, fun _ => rfl⟩
      intro x y hxy
      dsimp only
      rw [hxy 1 (by decide), hxy 2 (by decide)]
    · refine ⟨1, fun x => if x = 0 then 1 else 0,
        fun v => if v 0 ≠ 0 ∧ ((v 2 = 0 ∧ v 0 = top) ∨ (v 0 ≠ top ∧ v 0 = v 2)) then 1 else 0,
        ?_, fun _ => rfl⟩
      intro x y hxy
      dsimp only
      rw [hxy 0 (by decide), hxy 2 (by decide)]
    · refine ⟨2, fun x => if x = 0 then 1 else 0,
        fun v => if v 0 ≠ 0 ∧ v 1 ≠ 0 ∧ v 0 ≠ top ∧ v 0 = v 1 then 1 else 0,
        ?_, fun _ => rfl⟩
      intro x y hxy
      dsimp only
      rw [hxy 0 (by decide), hxy 1 (by decide)]
  · rw [Fin.sum_univ_three]
    have htop_def : top = Fin.last (q + 1) := rfl
    dsimp only [cwTensor, P]
    simp only [← htop_def]
    by_cases h0 : v 0 = 0 <;> by_cases h1 : v 1 = 0 <;> by_cases h2 : v 2 = 0
    · simp [h0, h1, h2, htop_ne.symm]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and, or_false,
        false_or, ne_eq]
      by_cases h2t : v 2 = top <;> simp [h2t]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and,
        false_or, ne_eq, not_false_eq_true, zero_mul, add_zero, one_mul]
      by_cases h1t : v 1 = top <;> simp [h1t]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and, or_false,
        false_or, ne_eq, not_false_eq_true, zero_mul, add_zero, one_mul]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and,
        false_or, ne_eq, not_false_eq_true, zero_mul, one_mul, zero_add]
      by_cases h0t : v 0 = top <;> simp [h0t]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and, or_false,
        false_or, ne_eq, not_false_eq_true, zero_mul, one_mul, zero_add, add_zero]
    · simp only [h0, h1, h2, ↓reduceIte, true_and, false_and,
        false_or, ne_eq, not_false_eq_true, zero_mul, one_mul, zero_add]
    · simp [h0, h1, h2]

/-- Multilinear tensor restriction `T ≤ R` via mode maps `A : Fin m → V → W → F`. -/
def IsMultilinearRestriction {V W F : Type*} [Fintype W] [CommSemiring F] (m : ℕ)
    (T : (Fin m → V) → F) (R : (Fin m → W) → F) : Prop :=
  ∃ A : Fin m → V → W → F,
    ∀ v : Fin m → V, T v = ∑ w : Fin m → W, (∏ i : Fin m, A i (v i) (w i)) * R w

/-- Slice rank is monotone under arbitrary multilinear restrictions. -/
theorem HasSliceRankLe.multilinearRestrict {V W F : Type*} [Fintype W] [CommSemiring F]
    {m k : ℕ} {T : (Fin m → V) → F} {R : (Fin m → W) → F}
    (hR : HasSliceRankLe m R k) (hres : IsMultilinearRestriction m T R) :
    HasSliceRankLe m T k := by
  classical
  rcases hR with ⟨Q, hQ1, hQsum⟩
  rcases hres with ⟨A, hT⟩
  let Q' : Fin k → (Fin m → V) → F := fun r v =>
    ∑ w : Fin m → W, (∏ i : Fin m, A i (v i) (w i)) * Q r w
  refine ⟨Q', fun r => ?_, fun v => ?_⟩
  · rcases hQ1 r with ⟨i₀, a, B, hBdep, hQr⟩
    let a' : V → F := fun x => ∑ xw : W, A i₀ x xw * a xw
    let B' : (Fin m → V) → F := fun v =>
      if hne : Nonempty W then
        ∑ g : ({j : Fin m // j ≠ i₀} → W),
          (∏ j : {j : Fin m // j ≠ i₀}, A j.1 (v j.1) (g j)) *
            B (fun i => if hi : i = i₀ then Classical.arbitrary W else g ⟨i, hi⟩)
      else 0
    refine ⟨i₀, a', B', ?_, fun v => ?_⟩
    · intro v₁ v₂ hv
      dsimp [B']
      split_ifs with hne
      · refine Finset.sum_congr rfl fun g _ => ?_
        congr 1
        refine Finset.prod_congr rfl fun j _ => ?_
        rw [hv j.1 (by simp [j.2])]
      · rfl
    · dsimp [Q']
      by_cases hne : Nonempty W
      · let e : (Fin m → W) ≃ W × ({j : Fin m // j ≠ i₀} → W) :=
          { toFun w := (w i₀, fun j => w j.1)
            invFun p i := if hi : i = i₀ then p.1 else p.2 ⟨i, hi⟩
            left_inv w := by
              ext i
              by_cases hi : i = i₀ <;> simp [hi]
            right_inv p := by
              apply Prod.ext
              · simp
              · ext j; simp [j.2] }
        rw [Fintype.sum_equiv e _ (fun p =>
            (A i₀ (v i₀) p.1 * ∏ j : {j : Fin m // j ≠ i₀}, A j.1 (v j.1) (p.2 j)) *
              (a p.1 * B (fun i => if hi : i = i₀ then Classical.arbitrary W else p.2 ⟨i, hi⟩)))
          fun w => ?_]
        · rw [Fintype.sum_prod_type]
          dsimp [a', B']
          rw [dif_pos hne, Finset.sum_mul]
          refine Finset.sum_congr rfl fun xw _ => ?_
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun g _ => by ring
        · rw [hQr w]
          have hB_eq : B w =
              B (fun i => if hi : i = i₀ then Classical.arbitrary W else e w |>.2 ⟨i, hi⟩) := by
            refine hBdep _ _ fun i hi => ?_
            have hne_i : i ≠ i₀ := by simpa using hi
            simp [e, hne_i]
          have hprod : (∏ i : Fin m, A i (v i) (w i)) =
              A i₀ (v i₀) (e w).1 * ∏ j : {j : Fin m // j ≠ i₀}, A j.1 (v j.1) ((e w).2 j) := by
            rw [← Finset.mul_prod_erase Finset.univ (fun i => A i (v i) (w i)) (Finset.mem_univ i₀)]
            congr 1
            refine (Finset.prod_bij (fun (j : {j : Fin m // j ≠ i₀}) _ => j.1)
              (fun j _ => Finset.mem_erase.mpr ⟨j.2, Finset.mem_univ _⟩)
              (fun j₁ _ j₂ _ h => Subtype.ext h)
              (fun i hi => ⟨⟨i, (Finset.mem_erase.mp hi).1⟩, Finset.mem_univ _, rfl⟩)
              (fun j _ => rfl)).symm
          rw [hprod, hB_eq]
          rfl
      · have hempty : IsEmpty (Fin m → W) := ⟨fun w => hne ⟨w i₀⟩⟩
        have hB0 : B' v = 0 := by simp [B', hne]
        rw [Fintype.sum_empty, hB0, mul_zero]
  · rw [hT v]
    simp_rw [hQsum, Finset.mul_sum]
    rw [Finset.sum_comm]

theorem c7_no_cwTensor_restriction {F : Type*} [Field F] (q : ℕ)
    {T : (Fin 3 → Fin 7) → F} (hT : IsCliqueTensor (SimpleGraph.cycleGraph 7) 3 T) :
    ¬ IsMultilinearRestriction 3 T (cwTensor F q) := by
  intro hres
  have hle3 := (cwTensor_hasSliceRankLe_three q).multilinearRestrict hres
  have hge4 := c7_cliqueTensor_sliceRank_ge_four (by decide : 2 ≤ 3) hT hle3
  omega

theorem c7_pow2_no_cwTensor_restriction {F : Type*} [Field F] (q : ℕ)
    {T : (Fin 3 → Fin 2 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 2) 3 T) :
    ¬ IsMultilinearRestriction 3 T (cwTensor F q) := by
  intro hres
  have hle3 := (cwTensor_hasSliceRankLe_three q).multilinearRestrict hres
  have hge12 := c7_pow2_cliqueTensor_sliceRank_ge_twelve (by decide : 2 ≤ 3) hT hle3
  omega

theorem c7_pow3_no_cwTensor_restriction {F : Type*} [Field F] (q : ℕ)
    {T : (Fin 3 → Fin 3 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 3) 3 T) :
    ¬ IsMultilinearRestriction 3 T (cwTensor F q) := by
  intro hres
  have hle3 := (cwTensor_hasSliceRankLe_three q).multilinearRestrict hres
  have hge35 := c7_pow3_cliqueTensor_sliceRank_ge_thirtyfive (by decide : 2 ≤ 3) hT hle3
  omega

end ShannonC7
