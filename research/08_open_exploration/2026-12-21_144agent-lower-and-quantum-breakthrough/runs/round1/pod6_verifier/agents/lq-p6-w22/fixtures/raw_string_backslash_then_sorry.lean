-- Raw string ends at the first quote even after a backslash; the theorem below is live code.
def rawEndsBackslash := r"abc\"
theorem rawThenSorry : True := by sorry
#print axioms rawThenSorry
