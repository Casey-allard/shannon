import Init
opaque hiddenDef : Nat := 42
theorem t_opaque : hiddenDef = hiddenDef := rfl
#print axioms hiddenDef
#print axioms t_opaque
