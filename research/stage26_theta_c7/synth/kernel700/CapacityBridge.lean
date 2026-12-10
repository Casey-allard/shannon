import ShannonC7.Defs
import ShannonBounds.Defs

namespace ShannonC7

/-- The two definitions take the supremum of the same positive-power independence roots. -/
theorem shannonCapacity_eq_shannonBounds {V : Type*} [Fintype V] (G : SimpleGraph V) :
    shannonCapacity G = ShannonBounds.shannonCapacity G := by
  rw [shannonCapacity, shannonSet_eq_pi, ShannonBounds.shannonCapacity, iSup]
  congr 1
  ext x
  constructor
  · rintro ⟨d, hd, rfl⟩
    cases d with
    | zero => exact (Nat.lt_irrefl 0 hd).elim
    | succ n =>
      refine ⟨n, ?_⟩
      simp only [Nat.cast_succ]
      rfl
  · rintro ⟨n, rfl⟩
    refine ⟨n+1, Nat.succ_pos _, ?_⟩
    simp only [Nat.cast_add, Nat.cast_one]
    rfl

#print axioms shannonCapacity_eq_shannonBounds

end ShannonC7
