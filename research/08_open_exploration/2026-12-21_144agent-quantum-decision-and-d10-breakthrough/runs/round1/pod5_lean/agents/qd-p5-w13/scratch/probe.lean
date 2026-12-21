import Init
import Init.Omega

#check @Rat.add_assoc
#check @Rat.add_comm
#check @Rat.mul_assoc
#check @Rat.mul_add
#check @Rat.add_mul
#check @Rat.mul_one
#check @Rat.mul_neg
#check @Rat.neg_mul
#check @Rat.neg_add_cancel
#check @Rat.add_neg_cancel
#check @Rat.neg_sub
#check @Rat.mul_nonneg
#check @Rat.sub_eq_add_neg
#check @Fin.last
#check @Fin.castSucc
#check @Fin.cases
#check @Fin.elim0
#check @Fin.ext
#check @Fin.eq_last_of_not_lt
#check @funext
#check @List.finRange
#check @List.getLast?
#check @List.sum
#check @Rat.add_left_comm
#check @Rat.add_assoc
#check @Rat.add_zero
#check @Rat.zero_add
#check @Rat.mul_zero
#check @Rat.zero_mul

-- example literal computation
example : (1/2 : Rat) + (1/3 : Rat) = (5/6 : Rat) := by decide
example : ((3/4 : Rat) * (2/3 : Rat)) = (1/2 : Rat) := by decide

def testSum : Nat → (Fin 3 → Nat) → Nat
  | 0, _ => 0
  | n+1, f => testSum n (fun i => f i.castSucc) + f (Fin.last n)

example : testSum 3 (fun i => i.val) = 3 := by decide
