import Init

namespace Pod5Export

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

/-! ## Exported rational certificate data -/

def exp_exA_ldl_A : List (List Q) :=
  [[(4, 1), (2, 1), (2, 1)], [(2, 1), (5, 1), (-1, 1)], [(2, 1), (-1, 1), (4, 1)]]
def exp_exA_ldl_L : List (List Q) :=
  [[(1, 1), (0, 1), (0, 1)], [(1, 2), (1, 1), (0, 1)], [(1, 2), (-1, 2), (1, 1)]]
def exp_exA_ldl_D : List (List Q) :=
  [[(4, 1), (0, 1), (0, 1)], [(0, 1), (4, 1), (0, 1)], [(0, 1), (0, 1), (2, 1)]]
def exp_exA2_cholesky_A : List (List Q) :=
  [[(4, 1), (2, 1), (2, 1)], [(2, 1), (5, 1), (-1, 1)], [(2, 1), (-1, 1), (3, 1)]]
def exp_exA2_cholesky_G : List (List Q) :=
  [[(2, 1), (0, 1), (0, 1)], [(1, 1), (2, 1), (0, 1)], [(1, 1), (-1, 1), (1, 1)]]
def exp_exA_computed_A : List (List Q) :=
  [[(4, 1), (2, 1), (2, 1)], [(2, 1), (5, 1), (-1, 1)], [(2, 1), (-1, 1), (4, 1)]]
def exp_exA_computed_L : List (List Q) :=
  [[(1, 1), (0, 1), (0, 1)], [(1, 2), (1, 1), (0, 1)], [(1, 2), (-1, 2), (1, 1)]]
def exp_exA_computed_D : List (List Q) :=
  [[(4, 1), (0, 1), (0, 1)], [(0, 1), (4, 1), (0, 1)], [(0, 1), (0, 1), (2, 1)]]
def expFarkas_A : List (List Q) :=
  [[(1, 1), (0, 1), (1, 2)], [(0, 1), (1, 1), (-1, 2)], [(-1, 1), (-2, 1), (1, 2)]]
def expFarkas_b : List Q :=
  [(3, 2), (1, 1), (-5, 1)]
def expFarkas_y : List Q :=
  [(1, 1), (2, 1), (1, 1)]
def expSdp_A0 : List (List Q) :=
  [[(1, 1), (1, 1)], [(1, 1), (1, 1)]]
def expSdp_A1 : List (List Q) :=
  [[(1, 1), (-1, 1)], [(-1, 1), (1, 1)]]
def expSdp_As : List (List (List Q)) :=
  [expSdp_A0, expSdp_A1]
def expSdp_b : List Q :=
  [(1, 1), (-1, 1)]
def expSdp_y : List Q :=
  [(1, 1), (2, 1)]
def expSdp_S : List (List Q) :=
  [[(3, 1), (-1, 1)], [(-1, 1), (3, 1)]]
def expSdp_SL : List (List Q) :=
  [[(1, 1), (0, 1)], [(-1, 3), (1, 1)]]
def expSdp_SD : List (List Q) :=
  [[(3, 1), (0, 1)], [(0, 1), (8, 3)]]

/-! ## Kernel `decide` obligations -/

theorem exp_exA_ldl_ldl_valid :
    ldlValid 3 exp_exA_ldl_A exp_exA_ldl_L exp_exA_ldl_D = true := by decide
theorem exp_exA2_cholesky_cholesky_valid :
    choleskyValid 3 exp_exA2_cholesky_A exp_exA2_cholesky_G = true := by decide
theorem exp_exA_computed_ldl_valid :
    ldlValid 3 exp_exA_computed_A exp_exA_computed_L exp_exA_computed_D = true := by decide
theorem expFarkas_valid :
    farkasValid 3 3 expFarkas_A expFarkas_b expFarkas_y = true := by decide
theorem expSdp_infeasible_valid :
    sdpInfeasibleValid 2 expSdp_As expSdp_b expSdp_y expSdp_S expSdp_SL expSdp_SD = true := by decide

end Pod5Export

#print axioms Pod5Export.exp_exA_ldl_ldl_valid
#print axioms Pod5Export.exp_exA2_cholesky_cholesky_valid
#print axioms Pod5Export.exp_exA_computed_ldl_valid
#print axioms Pod5Export.expFarkas_valid
#print axioms Pod5Export.expSdp_infeasible_valid
