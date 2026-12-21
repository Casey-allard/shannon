
/-! ## Small concrete finite sums and `Fin` case splits -/

theorem rsum0 (f : Fin 0 → Rat) : rsum 0 f = 0 := by
  unfold rsum lsum
  rw [show List.finRange 0 = ([] : List (Fin 0)) from by decide]
  rfl

theorem rsum1 (f : Fin 1 → Rat) : rsum 1 f = f 0 := by
  unfold rsum lsum
  rw [show List.finRange 1 = [0] from by decide]
  simp [List.map, List.sum, Rat.add_zero]

theorem fin1_cases (i : Fin 1) : i = 0 := by
  revert i
  decide
