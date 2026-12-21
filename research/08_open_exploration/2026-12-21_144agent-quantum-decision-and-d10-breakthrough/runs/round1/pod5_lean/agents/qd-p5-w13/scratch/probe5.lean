import Init
import Init.Omega

example : Nat.gcd 6 4 = 2 := by decide
example : Nat.gcd 6 4 = 2 := rfl

example : (2 : Rat) * 3 = 6 := by
  rw [Rat.mul_def]; rfl

example : (2 : Rat) * 3 = 6 := by
  unfold Rat.mul; decide

example : (1/2 : Rat) = (1/2 : Rat) := rfl
example : (1/2 : Rat).num = 1 := by
  simp [Rat.div_def, Rat.inv_def, Rat.mul_def]
