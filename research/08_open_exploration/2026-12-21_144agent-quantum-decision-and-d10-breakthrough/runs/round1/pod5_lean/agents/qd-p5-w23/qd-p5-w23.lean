import Init

/-!
# Exact rational PSD / LDL^T / Farkas kernel checks (worker qd-p5-w23)

Self-contained exact rational certificate data and kernel `decide` checks for
the Pod-5 rational verifier:

* `Q` rational pairs `(numerator, positive denominator)` and list-based exact
  matrix arithmetic;
* `ldlValid`: an exact unit-lower-triangular factorization `A = L D L^T` with
  `D >= 0` (kernel-checked PSD certificate);
* `choleskyValid`: an exact rational square factor `A = G G^T`;
* `farkasValid`: an exact linear Farkas infeasibility certificate
  `y >= 0`, `y^T A = 0`, `y^T b < 0`;
* `sdpInfeasibleValid`: an exact SDP infeasibility certificate
  `S = sum_i y_i A_i`, `S` certified PSD by LDL, `y^T b < 0`.

The block between the `LEAN_SCHEMA_PRELUDE` marker comments is the shared
schema prelude extracted by `export_lean_check.py` for exporting Pod-1
rational data.  Only `import Init` is used.  There is no `#eval`, no
`native_decide`, no untrusted oracle and no extra axiom; see the
`#print axioms` lines at the end.
-/

namespace Pod5R

-- BEGIN LEAN_SCHEMA_PRELUDE

/-! ## Self-contained rational pair arithmetic -/

/-- Rational pair: numerator and a positive denominator literal. -/
abbrev Q := Int × Nat

def qZero : Q := (0, 1)
def qOne : Q := (1, 1)

/-- Exact equality of rational pairs by cross-multiplication. -/
def qEq (x y : Q) : Bool := x.1 * (y.2 : Int) == y.1 * (x.2 : Int)

/-- Well-formedness: denominator is a positive natural number. -/
def qWF (x : Q) : Bool := decide (0 < x.2)

def qAdd (x y : Q) : Q :=
  (x.1 * (y.2 : Int) + y.1 * (x.2 : Int), x.2 * y.2)

def qMul (x y : Q) : Q := (x.1 * y.1, x.2 * y.2)

def qPos (x : Q) : Bool := decide (0 < x.1) && decide (0 < x.2)
def qNonneg (x : Q) : Bool := decide (0 ≤ x.1) && decide (0 < x.2)
def qNeg (x : Q) : Bool := decide (x.1 < 0) && decide (0 < x.2)

/-! ## Matrix data as lists of rows of rational pairs -/

def dot : List Q → List Q → Q
  | [], _ => qZero
  | _, [] => qZero
  | x :: xs, y :: ys => qAdd (qMul x y) (dot xs ys)

def col (M : List (List Q)) (j : Nat) : List Q :=
  M.map fun r => r.getD j qZero

def transpose (M : List (List Q)) : List (List Q) :=
  match M with
  | [] => []
  | r0 :: _ => (List.range r0.length).map fun j => col M j

def matMul (A B : List (List Q)) : List (List Q) :=
  match B with
  | [] => A.map fun _ => []
  | b0 :: _ =>
      let m := b0.length
      A.map fun row => (List.range m).map fun j => dot row (col B j)

def matAdd (A B : List (List Q)) : List (List Q) :=
  List.zipWith (fun r s => List.zipWith qAdd r s) A B

def matScale (c : Q) (A : List (List Q)) : List (List Q) :=
  A.map fun r => r.map fun x => qMul c x

def matZeroLike (A : List (List Q)) : List (List Q) :=
  A.map fun r => r.map fun _ => qZero

/-- Sum of `y_i • A_i`, recursing on the list of equations. -/
def sumScaled : List (List (List Q)) → List Q → List (List Q)
  | [], _ => []
  | A0 :: As, y :: ys =>
      match As, ys with
      | [], [] => matScale y A0
      | _ :: _, _ :: _ => matAdd (matScale y A0) (sumScaled As ys)
      | [], _ => matScale y A0
      | _ :: _, [] => matZeroLike A0
  | A0 :: _, [] => matZeroLike A0

def matEq (A B : List (List Q)) : Bool :=
  A.length == B.length &&
  (List.zipWith (fun r s => r.length == s.length &&
    (List.zipWith qEq r s).all id) A B).all id

def isSquare (n : Nat) (M : List (List Q)) : Bool :=
  M.length == n && M.all (fun r => r.length == n)

def matWF (M : List (List Q)) : Bool :=
  M.all fun r => r.all qWF

def vecWF (v : List Q) : Bool := v.all qWF

def unitLower (n : Nat) (L : List (List Q)) : Bool :=
  (List.range n).all fun i =>
    (List.range n).all fun j =>
      if i = j then qEq ((L.getD i []).getD j qZero) qOne
      else if j < i then true
      else qEq ((L.getD i []).getD j qZero) qZero

def diagNonneg (n : Nat) (D : List (List Q)) : Bool :=
  (List.range n).all fun i =>
    qNonneg ((D.getD i []).getD i qZero) &&
    (List.range n).all fun j =>
      if i = j then true else qEq ((D.getD i []).getD j qZero) qZero

def diagPos (n : Nat) (D : List (List Q)) : Bool :=
  (List.range n).all fun i =>
    qPos ((D.getD i []).getD i qZero) &&
    (List.range n).all fun j =>
      if i = j then true else qEq ((D.getD i []).getD j qZero) qZero

/-- A = L D L^T with L unit lower triangular and diagonal D >= 0. -/
def ldlValid (n : Nat) (A L D : List (List Q)) : Bool :=
  isSquare n A && isSquare n L && isSquare n D &&
  matWF A && matWF L && matWF D &&
  unitLower n L && diagNonneg n D &&
  matEq (matMul (matMul L D) (transpose L)) A

/-- A = G G^T with an explicit rational square factor G. -/
def choleskyValid (n : Nat) (A G : List (List Q)) : Bool :=
  isSquare n A && isSquare n G && matWF A && matWF G &&
  matEq (matMul G (transpose G)) A

/-- Linear Farkas certificate for `A x <= b`: `y >= 0`, `y^T A = 0`, `y^T b < 0`. -/
def farkasValid (m n : Nat) (A : List (List Q)) (b y : List Q) : Bool :=
  A.length == m && b.length == m && y.length == m &&
  A.all (fun r => r.length == n) &&
  matWF A && vecWF b && vecWF y &&
  y.all qNonneg &&
  (List.range n).all (fun j => qEq (dot y (col A j)) qZero) &&
  qNeg (dot y b)

/-- SDP infeasibility certificate: `S = sum_i y_i A_i` is PSD (with LDL data
`SL, SD`) and `y^T b < 0`, for the primal system `<A_i, X> = b_i`, `X >= 0`. -/
def sdpInfeasibleValid (n : Nat) (As : List (List (List Q))) (bs y : List Q)
    (S SL SD : List (List Q)) : Bool :=
  As.length == bs.length && bs.length == y.length &&
  As.all (fun A => isSquare n A && matWF A) &&
  vecWF bs && vecWF y &&
  isSquare n S && isSquare n SL && isSquare n SD &&
  matWF S && matWF SL && matWF SD &&
  matEq (sumScaled As y) S &&
  ldlValid n S SL SD &&
  qNeg (dot y bs)

-- END LEAN_SCHEMA_PRELUDE

/-! ## Example data -/

/-- Nontrivial 3x3 matrix: `[[4,2,2],[2,5,-1],[2,-1,4]]`. -/
def exA : List (List Q) :=
  [[(4,1),(2,1),(2,1)], [(2,1),(5,1),(-1,1)], [(2,1),(-1,1),(4,1)]]

/-- Unit lower triangular factor `[[1,0,0],[1/2,1,0],[1/2,-1/2,1]]`. -/
def exL : List (List Q) :=
  [[(1,1),(0,1),(0,1)], [(1,2),(1,1),(0,1)], [(1,2),(-1,2),(1,1)]]

/-- Diagonal factor `diag(4,4,2)`. -/
def exD : List (List Q) :=
  [[(4,1),(0,1),(0,1)], [(0,1),(4,1),(0,1)], [(0,1),(0,1),(2,1)]]

/-- Tampered lower factor: entry (3,2) changed from `-1/2` to `+1/2`. -/
def exLbad : List (List Q) :=
  [[(1,1),(0,1),(0,1)], [(1,2),(1,1),(0,1)], [(1,2),(1,2),(1,1)]]

/-- Second PSD example admitting a rational Cholesky factor. -/
def exA2 : List (List Q) :=
  [[(4,1),(2,1),(2,1)], [(2,1),(5,1),(-1,1)], [(2,1),(-1,1),(3,1)]]

/-- Rational Cholesky factor `G = [[2,0,0],[1,2,0],[1,-1,1]]`, `A2 = G G^T`. -/
def exG : List (List Q) :=
  [[(2,1),(0,1),(0,1)], [(1,1),(2,1),(0,1)], [(1,1),(-1,1),(1,1)]]

/-- Tampered Cholesky factor: entry (1,1) changed from `2` to `3`. -/
def exGbad : List (List Q) :=
  [[(3,1),(0,1),(0,1)], [(1,1),(2,1),(0,1)], [(1,1),(-1,1),(1,1)]]

/-- Linear Farkas system rows. -/
def exFA : List (List Q) :=
  [[(1,1),(0,1),(1,2)], [(0,1),(1,1),(-1,2)], [(-1,1),(-2,1),(1,2)]]

/-- Linear Farkas right-hand side. -/
def exFB : List Q := [(3,2),(1,1),(-5,1)]

/-- Linear Farkas multiplier `y = (1,2,1)`. -/
def exFY : List Q := [(1,1),(2,1),(1,1)]

/-- Tampered multiplier `y = (1,2,0)` (zero row sum fails). -/
def exFYbad : List Q := [(1,1),(2,1),(0,1)]

/-- SDP example: `A1 = [[1,1],[1,1]]`, `A2 = [[1,-1],[-1,1]]`. -/
def exSdpAs : List (List (List Q)) :=
  [[[(1,1),(1,1)],[(1,1),(1,1)]], [[(1,1),(-1,1)],[(-1,1),(1,1)]]]

/-- SDP right-hand side `b = (1,-1)`. -/
def exSdpB : List Q := [(1,1),(-1,1)]

/-- SDP multiplier `y = (1,2)`. -/
def exSdpY : List Q := [(1,1),(2,1)]

/-- `S = A1 + 2 A2 = [[3,-1],[-1,3]]`. -/
def exSdpS : List (List Q) :=
  [[(3,1),(-1,1)], [(-1,1),(3,1)]]

/-- LDL lower factor of `S`: `[[1,0],[-1/3,1]]`. -/
def exSdpSL : List (List Q) :=
  [[(1,1),(0,1)], [(-1,3),(1,1)]]

/-- LDL diagonal of `S`: `diag(3,8/3)`. -/
def exSdpSD : List (List Q) :=
  [[(3,1),(0,1)], [(0,1),(8,3)]]

/-! ## Kernel `decide` certificate checks -/

theorem exA_ldl_valid : ldlValid 3 exA exL exD = true := by decide
theorem exA_ldl_positive_definite : diagPos 3 exD = true := by decide
theorem exA_ldl_tampered_rejected : ldlValid 3 exA exLbad exD = false := by decide
theorem exA2_cholesky_valid : choleskyValid 3 exA2 exG = true := by decide
theorem exA2_cholesky_tampered_rejected : choleskyValid 3 exA2 exGbad = false := by decide
theorem exFarkas_valid : farkasValid 3 3 exFA exFB exFY = true := by decide
theorem exFarkas_tampered_rejected : farkasValid 3 3 exFA exFB exFYbad = false := by decide
theorem exSdp_infeasible_valid :
    sdpInfeasibleValid 2 exSdpAs exSdpB exSdpY exSdpS exSdpSL exSdpSD = true := by decide

/-- Certificate-level PSD predicate: existence of kernel-checked LDL data. -/
def PSDByLDL (n : Nat) (A : List (List Q)) : Prop :=
  ∃ L D, ldlValid n A L D = true

theorem exA_psd_certificate : PSDByLDL 3 exA :=
  ⟨exL, exD, exA_ldl_valid⟩

/-! ## Semantic reading over Lean's `Rat` -/

/-- 3x3 matrix builder from nine rational entries. -/
def mat3Rat (a00 a01 a02 a10 a11 a12 a20 a21 a22 : Rat) : Fin 3 → Fin 3 → Rat :=
  fun i j =>
    if i = 0 then
      (if j = 0 then a00 else if j = 1 then a01 else a02)
    else if i = 1 then
      (if j = 0 then a10 else if j = 1 then a11 else a12)
    else
      (if j = 0 then a20 else if j = 1 then a21 else a22)

/-- Quadratic form `x^T M x` in three variables. -/
def quadForm3 (M : Fin 3 → Fin 3 → Rat) (x : Fin 3 → Rat) : Rat :=
  x 0 * (M 0 0 * x 0 + M 0 1 * x 1 + M 0 2 * x 2)
  + x 1 * (M 1 0 * x 0 + M 1 1 * x 1 + M 1 2 * x 2)
  + x 2 * (M 2 0 * x 0 + M 2 1 * x 1 + M 2 2 * x 2)

def exARat : Fin 3 → Fin 3 → Rat :=
  mat3Rat 4 2 2 2 5 (-1) 2 (-1) 4

/-- Square of any rational number is nonnegative. -/
theorem ratSqNonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.le_total (a := 0) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by
      have := Rat.neg_le_neg h
      simpa using this
    have hm := Rat.mul_nonneg h' h'
    rwa [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg] at hm

/-- `c * x * x >= 0` for `c >= 0`. -/
theorem ratMulSqNonneg {c : Rat} (hc : 0 ≤ c) (x : Rat) : 0 ≤ c * x * x := by
  rw [Rat.mul_assoc]
  exact Rat.mul_nonneg hc (ratSqNonneg x)

/-- Exact sum-of-squares identity for the LDL factor of `exA`. -/
theorem exARat_sos (x : Fin 3 → Rat) :
    quadForm3 exARat x
      = 4 * (x 0 + x 1 / 2 + x 2 / 2) * (x 0 + x 1 / 2 + x 2 / 2)
        + 4 * (x 1 - x 2 / 2) * (x 1 - x 2 / 2)
        + 2 * x 2 * x 2 := by
  simp only [quadForm3, exARat, mat3Rat]
  grind

/-- Semantic PSD property of `exA`: its quadratic form is nonnegative. -/
theorem exARat_psd (x : Fin 3 → Rat) : 0 ≤ quadForm3 exARat x := by
  rw [exARat_sos]
  have h1 : 0 ≤ (4 : Rat) * (x 0 + x 1 / 2 + x 2 / 2) * (x 0 + x 1 / 2 + x 2 / 2) :=
    ratMulSqNonneg (by grind) _
  have h2 : 0 ≤ (4 : Rat) * (x 1 - x 2 / 2) * (x 1 - x 2 / 2) :=
    ratMulSqNonneg (by grind) _
  have h3 : 0 ≤ (2 : Rat) * x 2 * x 2 :=
    ratMulSqNonneg (by grind) _
  exact Rat.add_nonneg (Rat.add_nonneg h1 h2) h3

/-- The concrete linear system encoded by the Farkas data. -/
def exFarkasSystem (x : Fin 3 → Rat) : Prop :=
  x 0 + x 2 / 2 ≤ 3 / 2 ∧
  x 1 - x 2 / 2 ≤ 1 ∧
  -x 0 - 2 * x 1 + x 2 / 2 ≤ -5

/-- The weighted row combination of the Farkas certificate vanishes identically. -/
theorem exFarkas_combination_zero (x : Fin 3 → Rat) :
    (x 0 + x 2 / 2) + 2 * (x 1 - x 2 / 2) + (-x 0 - 2 * x 1 + x 2 / 2) = 0 := by
  grind

/-- The same weighted combination of right-hand sides is `-3/2 < 0`. -/
theorem exFarkas_weighted_rhs :
    (3 / 2 : Rat) + 2 * 1 + (-5) = -3 / 2 := by grind

/-- Semantic infeasibility of the linear system, by linear arithmetic. -/
theorem exFarkas_infeasible : ¬ ∃ x : Fin 3 → Rat, exFarkasSystem x := by
  rintro ⟨x, h1, h2, h3⟩
  have h1' : x 0 + x 2 / 2 ≤ 3 / 2 := h1
  have h2' : x 1 - x 2 / 2 ≤ 1 := h2
  have h3' : -x 0 - 2 * x 1 + x 2 / 2 ≤ -5 := h3
  grind

end Pod5R

#print axioms Pod5R.exA_ldl_valid
#print axioms Pod5R.exA_ldl_positive_definite
#print axioms Pod5R.exA_ldl_tampered_rejected
#print axioms Pod5R.exA2_cholesky_valid
#print axioms Pod5R.exA2_cholesky_tampered_rejected
#print axioms Pod5R.exFarkas_valid
#print axioms Pod5R.exFarkas_tampered_rejected
#print axioms Pod5R.exSdp_infeasible_valid
#print axioms Pod5R.exA_psd_certificate
#print axioms Pod5R.ratSqNonneg
#print axioms Pod5R.ratMulSqNonneg
#print axioms Pod5R.exARat_sos
#print axioms Pod5R.exARat_psd
#print axioms Pod5R.exFarkas_combination_zero
#print axioms Pod5R.exFarkas_weighted_rhs
#print axioms Pod5R.exFarkas_infeasible
