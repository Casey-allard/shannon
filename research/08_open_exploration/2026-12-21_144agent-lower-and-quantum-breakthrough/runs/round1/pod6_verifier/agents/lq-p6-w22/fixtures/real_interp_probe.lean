-- Probe whether `sorry` inside string interpolation is live code in real Lean 4.32.2.
def msgWithSorry := s!"value = {(sorry : Nat)}"
#print axioms msgWithSorry
