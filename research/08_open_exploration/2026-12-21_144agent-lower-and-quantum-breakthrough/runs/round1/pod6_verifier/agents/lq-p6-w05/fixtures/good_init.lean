import Init
namespace LqPod6Fixture
theorem refl_eq (n : Nat) : n = n := rfl
theorem em (p : Prop) : p ∨ ¬p := Classical.em p
theorem add_zero (n : Nat) : n + 0 = n := Nat.add_zero n
end LqPod6Fixture
