import Init
import Init.Omega

example : (Rat.mkRat 3 6) = (Rat.mkRat 1 2) := by decide
example : (Rat.mkRat 3 6).num = 1 := by decide
example : (Rat.mkRat 3 6).den = 2 := by decide

example : (1/2 : Rat).num = 1 := by
  simp only [Rat.div_def, Rat.mul_def', Rat.inv_def]
  decide

example : (1/2 : Rat) * (2/3 : Rat) = (1/3 : Rat) := by
  simp only [Rat.div_def, Rat.mul_def', Rat.inv_def]
  decide

example : (1/2 : Rat) + (1/3 : Rat) = (5/6 : Rat) := by
  simp only [Rat.div_def, Rat.mul_def', Rat.add_def', Rat.inv_def]
  decide

example : (1/3 : Rat) - (1/2 : Rat) = (-1/6 : Rat) := by
  simp only [Rat.div_def, Rat.mul_def', Rat.add_def', Rat.sub_def', Rat.inv_def]
  decide
