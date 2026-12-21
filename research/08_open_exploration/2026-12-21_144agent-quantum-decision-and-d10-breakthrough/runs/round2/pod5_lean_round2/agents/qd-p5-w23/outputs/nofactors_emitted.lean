import Init

namespace Pod5NoFactors

/-! ## Shared exact rational Farkas prelude -/

abbrev Q := Int × Nat

def qZero : Q := (0, 1)
def qOne : Q := (1, 1)

def qEq (x y : Q) : Bool := x.1 * (y.2 : Int) == y.1 * (x.2 : Int)
def qWF (x : Q) : Bool := decide (0 < x.2)
def qAdd (x y : Q) : Q :=
  (x.1 * (y.2 : Int) + y.1 * (x.2 : Int), x.2 * y.2)
def qMul (x y : Q) : Q := (x.1 * y.1, x.2 * y.2)
def qPos (x : Q) : Bool := decide (0 < x.1) && decide (0 < x.2)
def qNonneg (x : Q) : Bool := decide (0 ≤ x.1) && decide (0 < x.2)
def qNeg (x : Q) : Bool := decide (x.1 < 0) && decide (0 < x.2)

def vecWF (v : List Q) : Bool := v.all qWF
def matWF (M : List (List Q)) : Bool := M.all fun r => r.all qWF

def dot : List Q → List Q → Q
  | [], _ => qZero
  | _, [] => qZero
  | x :: xs, y :: ys => qAdd (qMul x y) (dot xs ys)

def isSquare (n : Nat) (M : List (List Q)) : Bool :=
  M.length == n && M.all fun r => r.length == n

def matEq (A B : List (List Q)) : Bool :=
  A.length == B.length &&
  (List.zipWith (fun r s => r.length == s.length &&
    (List.zipWith qEq r s).all id) A B).all id

def matAdd (A B : List (List Q)) : List (List Q) :=
  List.zipWith (fun r s => List.zipWith qAdd r s) A B

def matScale (c : Q) (A : List (List Q)) : List (List Q) :=
  A.map fun r => r.map fun x => qMul c x

/-- Sum_i c_i * C_i, for a list of rational coefficients and matrices. -/
def linCombMats : List Q → List (List (List Q)) → List (List Q)
  | [], _ => []
  | c :: cs, C :: Cs =>
      match Cs with
      | [] => matScale c C
      | _ :: _ => matAdd (matScale c C) (linCombMats cs Cs)
  | _ :: _, [] => []

def outerMat (v : List Q) : List (List Q) :=
  v.map fun a => v.map fun b => qMul a b

/-- Sum_j w_j * v_j v_j^T. -/
def sumOuter : List Q → List (List Q) → List (List Q)
  | [], _ => []
  | w0 :: ws, v0 :: vs =>
      match vs with
      | [] => matScale w0 (outerMat v0)
      | _ :: _ => matAdd (matScale w0 (outerMat v0)) (sumOuter ws vs)
  | _, [] => []

def sosValid (n : Nat) (S : List (List Q)) (w : List Q) (V : List (List Q)) : Bool :=
  isSquare n S && matWF S && w.length == V.length &&
  w.all qWF && w.all qNonneg &&
  V.all (fun v => v.length == n && vecWF v) &&
  matEq (sumOuter w V) S

/-- One PSD block: S = sum_k y_k C_k exact and S = sum_j w_j v_j v_j^T with w_j >= 0. -/
def farkasBlockValid (n : Nat) (y : List Q) (C : List (List (List Q)))
    (S : List (List Q)) (w : List Q) (V : List (List Q)) : Bool :=
  C.length == y.length && vecWF y &&
  isSquare n S && matWF S &&
  matEq (linCombMats y C) S &&
  sosValid n S w V

def freeStationary (y : List Q) (free : List (List Q)) : Bool :=
  vecWF y && free.all fun F => F.length == y.length && qEq (dot y F) qZero

def weightedRhsNeg (y rhs : List Q) : Bool :=
  vecWF y && vecWF rhs && y.length == rhs.length && qNeg (dot y rhs)

def mapVecValid (M : List (List Q)) (red y : List Q) : Bool :=
  vecWF red && vecWF y && M.length == y.length &&
  M.all (fun row => row.length == red.length && vecWF row) &&
  (List.range M.length).all fun i =>
    qEq (dot (M.getD i []) red) (y.getD i qZero)

def blocksValid (y : List Q) :
    List Nat → List (List (List (List Q))) → List (List (List Q)) →
    List (List Q) → List (List (List Q)) → Bool
  | [], [], [], [], [] => true
  | n :: ns, C :: Cs, S :: Ss, w :: ws, V :: Vs =>
      farkasBlockValid n y C S w V && blocksValid y ns Cs Ss ws Vs
  | _, _, _, _, _ => false

/-- Combined exact Farkas certificate check for the exported manifest data. -/
def certificateAllValid (y : List Q) (rhs : List Q) (free : List (List Q))
    (M : List (List Q)) (red : List Q)
    (ns : List Nat) (Cs : List (List (List (List Q))))
    (Ss : List (List (List Q))) (Ws : List (List Q))
    (Vs : List (List (List Q))) : Bool :=
  mapVecValid M red y && freeStationary y free && weightedRhsNeg y rhs &&
  blocksValid y ns Cs Ss Ws Vs

/-! ## Exported manifest data: qd-p5-w23-fixture-no-factors -/

def expY : List Q := [(1, 1), (2, 1), (1, 1), (2, 1)]
def expRedY : List Q := [(1, 1), (2, 1)]
def expMap : List (List Q) := [[(1, 1), (0, 1)], [(0, 1), (1, 1)], [(1, 1), (0, 1)], [(0, 1), (1, 1)]]
def expRhs : List Q := [(0, 1), (2, 1), (-3, 1), (-1, 1)]
def expFree : List (List Q) := [[(1, 1), (1, 1), (-1, 1), (-1, 1)], [(1, 1), (0, 1), (-1, 1), (0, 1)]]
def expL : Nat := 4
def expR : Nat := 2

def expBlock0_C : List (List (List Q)) := [[[(4, 1), (2, 1)], [(2, 1), (5, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]]]
def expBlock0_S : List (List Q) := [[(4, 1), (2, 1)], [(2, 1), (5, 1)]]
def expBlock0_W : List Q := [(4, 1), (4, 1)]
def expBlock0_V : List (List Q) := [[(1, 1), (1, 2)], [(0, 1), (1, 1)]]

def expBlock1_C : List (List (List Q)) := [[[(1, 1), (0, 1)], [(0, 1), (1, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]], [[(0, 1), (0, 1)], [(0, 1), (0, 1)]]]
def expBlock1_S : List (List Q) := [[(1, 1), (0, 1)], [(0, 1), (1, 1)]]
def expBlock1_W : List Q := [(1, 1), (1, 1)]
def expBlock1_V : List (List Q) := [[(1, 1), (0, 1)], [(0, 1), (1, 1)]]

def expBlock2_C : List (List (List Q)) := [[[(2, 1)]], [[(0, 1)]], [[(0, 1)]], [[(0, 1)]]]
def expBlock2_S : List (List Q) := [[(2, 1)]]
def expBlock2_W : List Q := [(2, 1)]
def expBlock2_V : List (List Q) := [[(1, 1)]]

def expNs : List Nat := [2, 2, 1]
def expCs : List (List (List (List Q))) := [expBlock0_C, expBlock1_C, expBlock2_C]
def expSs : List (List (List Q)) := [expBlock0_S, expBlock1_S, expBlock2_S]
def expWs : List (List Q) := [expBlock0_W, expBlock1_W, expBlock2_W]
def expVs : List (List (List Q)) := [expBlock0_V, expBlock1_V, expBlock2_V]

/-! ## Kernel `decide` obligations -/

theorem expMap_valid :
    mapVecValid expMap expRedY expY = true := by decide

theorem expStationarity_valid :
    freeStationary expY expFree = true := by decide

theorem expRhs_negative :
    weightedRhsNeg expY expRhs = true := by decide

theorem expBlock0_valid :
    farkasBlockValid 2 expY expBlock0_C expBlock0_S expBlock0_W expBlock0_V = true := by decide

theorem expBlock1_valid :
    farkasBlockValid 2 expY expBlock1_C expBlock1_S expBlock1_W expBlock1_V = true := by decide

theorem expBlock2_valid :
    farkasBlockValid 1 expY expBlock2_C expBlock2_S expBlock2_W expBlock2_V = true := by decide

theorem expCertificate_valid :
    certificateAllValid expY expRhs expFree expMap expRedY expNs expCs expSs expWs expVs = true := by decide

end Pod5NoFactors

#print axioms Pod5NoFactors.expMap_valid
#print axioms Pod5NoFactors.expStationarity_valid
#print axioms Pod5NoFactors.expRhs_negative
#print axioms Pod5NoFactors.expBlock0_valid
#print axioms Pod5NoFactors.expBlock1_valid
#print axioms Pod5NoFactors.expBlock2_valid
#print axioms Pod5NoFactors.expCertificate_valid
