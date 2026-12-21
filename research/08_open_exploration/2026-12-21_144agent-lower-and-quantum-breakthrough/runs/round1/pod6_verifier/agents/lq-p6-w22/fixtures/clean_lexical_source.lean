/-! module doc comment at file head: sorry admit axiom native_decide -/
-- Real-Lean-verified clean fixture: every forbidden word below is inside a
-- comment or string literal, or is only a substring of a benign identifier.
-- line comment: sorry admit axiom native_decide
/- block comment: sorry admit axiom native_decide -/
/- outer block comment
   /- nested block comment: sorry admit axiom native_decide -/
   still the outer comment: sorry admit axiom native_decide
-/
/-- doc comment: sorry admit axiom native_decide -/

def αsorry := 1
def sorryα := 2
def sorry_free := 3
def my_axiom := 4
def SubmodHaemersAxioms := 5
def native_decide_helper := 6
def sorry' := 7
def «sorry_free_quoted» := 8
def admissible := 9
def axiom_free := 10

def plainString := "sorry admit axiom native_decide \"escaped quote sorry\""
def rawString := r#"sorry admit axiom native_decide "quote""#
def rawString2 := r"raw \ sorry admit axiom native_decide"
def charLit := 's'
def doubleQuoteChar := '"'
def backslashChar := '\\'
def msgPlain := s!"plain text sorry admit axiom native_decide"

#check αsorry
#check sorryα
#check sorry_free
#check my_axiom
#check SubmodHaemersAxioms
#check native_decide_helper
#check sorry'
#check «sorry_free_quoted»
#check admissible
#check axiom_free
#check plainString
#check rawString
#check rawString2
#check charLit
#check doubleQuoteChar
#check backslashChar
#check msgPlain
