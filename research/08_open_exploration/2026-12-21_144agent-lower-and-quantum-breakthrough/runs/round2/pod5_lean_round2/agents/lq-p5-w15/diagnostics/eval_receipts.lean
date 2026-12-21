import Init
import Init.Omega

/-!
# Non-proof diagnostics; not part of the kernel-checked proof set

This file collects, verbatim, the runtime evaluation receipt commands that
were present in the Round-1 primary module `lq-p5-w15.lean`. They were removed
from the Round-2 primary module so that its compile log contains only
`#print axioms` output. This file is NOT listed in `lean_manifest.json` and
carries no theorem: its output is a non-proof diagnostic only.

The minimal checker definitions are repeated here so this diagnostic file can
be run standalone from the agent directory:
  /opt/homebrew/bin/lean diagnostics/eval_receipts.lean
-/

namespace Pod5

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def p5RowOk (q d : Nat) (l : List Nat) : Bool :=
  (l.length == d) && l.all (fun x => decide (x < 7 * q))

def p5RowsConflict (q : Nat) : List Nat → List Nat → Bool
  | a :: as, b :: bs =>
      decide (p5Cyc (7 * q) a b < 2 * q) && p5RowsConflict q as bs
  | [], [] => true
  | _, _ => false

def p5AllPairsNonConflict (q : Nat) (pts : List (List Nat)) : Bool :=
  pts.all fun a => pts.all fun b => (a == b) || !p5RowsConflict q a b

def p5CheckTorus (q d : Nat) (pts : List (List Nat)) : Bool :=
  decide (0 < q) &&
  pts.all (fun l => p5RowOk q d l) &&
  decide (pts.Nodup) &&
  p5AllPairsNonConflict q pts

/-! ### Verbatim Round-1 evaluation receipt lines (non-proof diagnostics) -/

-- Passing: q=2, d=1, Z14; cyc(0,4)=4 = 2q.
#eval p5CheckTorus 2 1 [[0], [4]]
-- Failing: near-conflict cyc(0,3)=3 < 4.
#eval p5CheckTorus 2 1 [[0], [3]]
-- Failing: duplicate point.
#eval p5CheckTorus 2 1 [[0], [0]]
-- Failing: wrong row length.
#eval p5CheckTorus 2 2 [[0], [4]]
-- Failing: numerator out of range (>= 7*q).
#eval p5CheckTorus 2 1 [[0], [14]]
-- Failing: q=0 resolution.
#eval p5CheckTorus 0 1 [[0]]
-- Passing: empty witness.
#eval p5CheckTorus 2 1 []
-- Passing: 3 points in Z14 pairwise cyclic distance >= 4 (e.g. 0,4,8).
#eval p5CheckTorus 2 1 [[0], [4], [8]]

end Pod5
