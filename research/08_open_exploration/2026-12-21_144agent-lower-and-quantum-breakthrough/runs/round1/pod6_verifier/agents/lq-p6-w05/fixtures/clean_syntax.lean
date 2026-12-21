import Init

-- Comments may mention sorry, admit, axiom, native_decide.
/-- Doc comments may mention sorry, admit, axiom, native_decide. -/
/- Nested block comments: /- sorry axiom -/ still a comment. -/

def sorry_free : Nat := 0
def admit_tactic : Nat := 1
def axiom_free : Nat := 2
def native_decide_helper : Nat := 3
def my_sorry' : Nat := 4
def quoted_text : String := "sorry admit axiom native_decide"
def interp_text : String := s!"literal sorry {quoted_text}"
def char_quote : Char := '"'
theorem clean_theorem : True := True.intro
