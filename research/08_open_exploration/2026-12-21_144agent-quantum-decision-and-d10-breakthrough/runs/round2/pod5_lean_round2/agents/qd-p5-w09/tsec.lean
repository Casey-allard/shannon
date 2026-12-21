import Init
namespace T
section
variable (h : 1 = 1)
include h
theorem foo : 2 = 2 := by
  have _ := h
  rfl
theorem bar : 1 = 1 := h
end
#print axioms T.foo
#check @T.foo
#check @T.bar
end T
