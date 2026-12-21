-- Probe real Lean 4.32.2 kernel axiom output for bad declarations.
axiom myAx : False

theorem uses_myAx : False := myAx

theorem uses_sorry : True := by sorry

theorem uses_admit : True := by admit

theorem uses_native : 2 + 2 = 4 := by native_decide

#print axioms uses_myAx
#print axioms uses_sorry
#print axioms uses_admit
#print axioms uses_native
