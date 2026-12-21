import Init
structure P5 where
  a : Fin 7
  b : Fin 7
  c : Fin 7
  d : Fin 7
  e : Fin 7
deriving DecidableEq
def p : P5 := P5.mk 0 0 1 0 4
def near7 (a b : Fin 7) : Bool :=
  let d := if a.val ≥ b.val then a.val - b.val else b.val - a.val
  decide (d ≤ 1) || decide (d = 6)
theorem t : near7 p.a p.b = true := by decide
#check p
#print axioms t
