import Init
import Init.Omega
example (p : Prop) (h : ¬ ¬ p) : p := by
  by_contra hnp
  exact h hnp
example (p : Prop) [Decidable p] : p ∨ ¬ p := by
  by_cases h : p
  · exact Or.inl h
  · exact Or.inr h
example (a b : Nat) (h : a = b) : a + 1 = b + 1 := by rw [h]
example (n : Nat) : n = n := by rfl
example (n : Nat) (h : n < 3) : n = 0 ∨ n = 1 ∨ n = 2 := by omega
example (l : List Nat) (h : l.Nodup) : l = l := by rfl
example (a b : Nat) (h : a < b) : ¬ (b < a) := by omega
example (a b c : Nat) (h1 : a ≤ b) (h2 : b ≤ c) : a ≤ c := by omega
example (a : Nat) : a + 0 = a := by simp
example (a b : Nat) : a + b = b + a := by omega
example (p q : Prop) (hp : p) (hq : q) : p ∧ q := by constructor <;> assumption
example (p q : Prop) (h : p ∧ q) : p := by cases h with | intro hp hq => exact hp
example (a b : Nat) (h : a = b) : b = a := by rcases h with rfl; rfl
example (a b : Nat) (h : a = b) : b = a := by obtain rfl := h; rfl
example (n : Nat) : n + 1 > 0 := by simp
#check Nat.add_comm
#check Nat.lt_of_lt_of_le
#check List.getElem?
#check List.getElem?_eq_getElem
#check List.getElem?_cons_zero
#check List.length_cons
#check List.mem_cons
#check List.Nodup.map
#check List.Pairwise.map
#check List.pairwise_map
#check List.nodup_cons
