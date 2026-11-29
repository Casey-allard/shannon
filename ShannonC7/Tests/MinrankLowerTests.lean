import ShannonC7.MinrankLower
import Mathlib.Algebra.Field.ZMod

/-!
# Minrank Lower-Bound Unit Tests & Axiom Audit (`ShannonC7/Tests/MinrankLowerTests.lean`)

Validates:
1. Interface contract conformance for all public theorems in `ShannonC7.MinrankLower`.
2. Concrete field instantiations across positive characteristic (`ZMod 2`, `ZMod 3`)
   and characteristic 0 (`ℚ`, `ℝ`) for both `C₇^⊠2` (`minrk ≥ 12`) and `C₇^⊠3` (`minrk ≥ 35`),
   plus `ϑ(C₇)² < M.rank`.
3. Positive sanity checks (trivial identity fitting matrix on `Fin 2 → Fin 7` and `Fin 3 → Fin 7`).
4. Explicit `#print axioms` checks for every public theorem in `ShannonC7.MinrankLower`.
-/

namespace ShannonC7.Tests

open ShannonC7

/-! ## 1. Contract Signature Checks -/

section ContractChecks

example {V W F : Type*} [Zero F] {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H)
    {M : Matrix W W F} (hM : IsFittingMatrix H M) :
    IsFittingMatrix G (M.submatrix e.toEquiv e.toEquiv) :=
  hM.comap_iso e

example {F : Type*} [Field F]
    (M : Matrix (Fin 7 × Fin 7) (Fin 7 × Fin 7) F)
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_sq_ge_twelve M hM

example {F : Type*} [Field F]
    (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_pow2_ge_twelve M hM

example {F : Type*} [Field F]
    (M : Matrix (StrongPowV (Fin 7) 2) (StrongPowV (Fin 7) 2) F)
    (hM : IsFittingMatrix (strongPow (SimpleGraph.cycleGraph 7) 2) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_strongPow2_ge_twelve M hM

example {F : Type*} [Field F]
    (M : Matrix (ZMod 7 × ZMod 7) (ZMod 7 × ZMod 7) F)
    (hM : IsFittingMatrix (C7 ⊠ C7) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_zmod_sq_ge_twelve M hM

example {F : Type*} [Field F]
    (M : Matrix (StrongPowV (ZMod 7) 2) (StrongPowV (ZMod 7) 2) F)
    (hM : IsFittingMatrix (strongPow C7 2) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_zmod_strongPow2_ge_twelve M hM

example {F : Type*} [Field F]
    (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    lovaszThetaC7 ^ 2 < (M.rank : ℝ) :=
  haemers_c7_pow2_exceeds_lovasz M hM

example {F : Type*} [Field F]
    (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  haemers_minrank_c7_pow3_ge_thirtyfive M hM

example {F : Type*} [Field F]
    (M : Matrix (StrongPowV (Fin 7) 3) (StrongPowV (Fin 7) 3) F)
    (hM : IsFittingMatrix (strongPow (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  haemers_minrank_c7_strongPow3_ge_thirtyfive M hM

example {F : Type*} [Field F]
    (M : Matrix (StrongPowV (ZMod 7) 3) (StrongPowV (ZMod 7) 3) F)
    (hM : IsFittingMatrix (strongPow C7 3) M) :
    35 ≤ M.rank :=
  haemers_minrank_c7_zmod_strongPow3_ge_thirtyfive M hM

end ContractChecks

/-! ## 2. Concrete Field Instantiations (`ZMod 2`, `ZMod 3`, `ℚ`, `ℝ`) -/

section ConcreteFields

example (M : Matrix (Fin 7 × Fin 7) (Fin 7 × Fin 7) (ZMod 2))
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7) M) :
    12 ≤ M.rank := by
  haveI : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  exact haemers_minrank_c7_sq_ge_twelve M hM

example (M : Matrix (Fin 7 × Fin 7) (Fin 7 × Fin 7) (ZMod 3))
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7 ⊠ SimpleGraph.cycleGraph 7) M) :
    12 ≤ M.rank := by
  haveI : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  exact haemers_minrank_c7_sq_ge_twelve M hM

example (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) ℚ)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    12 ≤ M.rank :=
  haemers_minrank_c7_pow2_ge_twelve M hM

example (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) ℝ)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    lovaszThetaC7 ^ 2 < (M.rank : ℝ) :=
  haemers_c7_pow2_exceeds_lovasz M hM

example (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) (ZMod 2))
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank := by
  haveI : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  exact haemers_minrank_c7_pow3_ge_thirtyfive M hM

example (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) (ZMod 3))
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank := by
  haveI : Fact (Nat.Prime 3) := ⟨Nat.prime_three⟩
  exact haemers_minrank_c7_pow3_ge_thirtyfive M hM

example (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) ℚ)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  haemers_minrank_c7_pow3_ge_thirtyfive M hM

example (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) ℝ)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  haemers_minrank_c7_pow3_ge_thirtyfive M hM

end ConcreteFields

/-! ## 3. Positive Sanity Checks -/

theorem id_pow2_exceeds_lovasz_sq :
    lovaszThetaC7 ^ 2 < ((1 : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) ℚ).rank : ℝ) := by
  have hfit :
      IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 2)
        (1 : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) ℚ) :=
    { diag_ne_zero := fun _ => by simp
      nonadj_zero := fun _ _ hne _ => by simp [hne] }
  exact haemers_c7_pow2_exceeds_lovasz _ hfit

theorem id_pow3_minrank_ge_35 :
    35 ≤ (1 : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) (ZMod 2)).rank := by
  haveI : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have hfit :
      IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) 3)
        (1 : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) (ZMod 2)) :=
    { diag_ne_zero := fun _ => by simp
      nonadj_zero := fun _ _ hne _ => by simp [hne] }
  exact haemers_minrank_c7_pow3_ge_thirtyfive _ hfit

/-! ## 4. Explicit `#print axioms` Checks on All Public Theorems -/

#print axioms ShannonC7.IsFittingMatrix.comap_iso
#print axioms ShannonC7.rank_ge_of_iso
#print axioms ShannonC7.c7NonAdjCoord_sound
#print axioms ShannonC7.c7Pow2NonAdjNat_sound
#print axioms ShannonC7.c7Pow3NonAdjNat_sound
#print axioms ShannonC7.exists_normalized_factorization_of_fitting
#print axioms ShannonC7.get8Fin_set8Fin_eq
#print axioms ShannonC7.get8Fin_set8Fin_ne
#print axioms ShannonC7.get8_set8_eq
#print axioms ShannonC7.get8_set8_ne
#print axioms ShannonC7.get8_map8
#print axioms ShannonC7.get512_map512
#print axioms ShannonC7.get512_set512_eq
#print axioms ShannonC7.get512_set512_ne
#print axioms ShannonC7.allLt_iff
#print axioms ShannonC7.hasBit_eq_testBit
#print axioms ShannonC7.testBit_candMask
#print axioms ShannonC7.sac_refutation_sound
#print axioms ShannonC7.haemers_minrank_c7_sq_ge_twelve
#print axioms ShannonC7.haemers_minrank_c7_pow2_ge_twelve
#print axioms ShannonC7.haemers_minrank_c7_strongPow2_ge_twelve
#print axioms ShannonC7.haemers_minrank_c7_zmod_sq_ge_twelve
#print axioms ShannonC7.haemers_minrank_c7_zmod_strongPow2_ge_twelve
#print axioms ShannonC7.haemers_c7_pow2_exceeds_lovasz
#print axioms ShannonC7.haemers_minrank_c7_pow3_ge_thirtyfive
#print axioms ShannonC7.haemers_minrank_c7_strongPow3_ge_thirtyfive
#print axioms ShannonC7.haemers_minrank_c7_zmod_strongPow3_ge_thirtyfive

end ShannonC7.Tests
