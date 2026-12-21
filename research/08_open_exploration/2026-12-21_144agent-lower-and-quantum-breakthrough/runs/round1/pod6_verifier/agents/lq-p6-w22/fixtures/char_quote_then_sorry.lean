-- The double quote in a char literal must not open a string; the theorem below is live code.
def doubleQuoteCharLocal := '"'
theorem charThenSorry : True := by sorry
#print axioms charThenSorry
