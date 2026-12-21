import Init
import Init.Omega

example : (2 : Rat) * 3 = 6 := by
  rw [Rat.mul_def]
  rfl

example : (2 : Rat) * 3 = 6 := by
  simp only [Rat.mul_def, Rat.num_ofNat, Rat.den_ofNat]  -- guess
  decide

example : (1/2 : Rat) + (1/3 : Rat) = (5/6 : Rat) := by
  rw [Rat.add_def, Rat.mul_def, Rat.inv_def]
  rfl

example : (1/2 : Rat) * (2/3 : Rat) = (1/3 : Rat) := by
  rw [Rat.mul_def, Rat.inv_def]
  rfl

example : (2 : Rat) + 3 = 5 := by rfl
