/- Emitted by bridge.py from rational_farkas manifest: pod5r2-qd-p5-w18-fixture -/
namespace Emitted
def matFromRows (n : Nat) (rows : List (List Rat)) : Mat n := fun i j => (rows.getD i.val []).getD j.val (0 : Rat)
def vecFromList (n : Nat) (v : List Rat) : Vec n := fun i => v.getD i.val (0 : Rat)
def yEmitted : Fin 3 → Rat := vecFromList 3 [1, -1/2, 1/3]
-- block B0 size 2: S_b = L_b D_b L_b^T, D_b >= 0
def block0S : Mat 2 := (matFromRows 2 [[2, 1], [1, 2]])
def block0L : Mat 2 := (matFromRows 2 [[1, 0], [1/2, 1]])
def block0D : Vec 2 := vecFromList 2 [2, 3/2]
theorem block0_check : checkLDL 2 block0S block0L block0D = true := by decide +kernel
-- block B1 size 2: S_b = L_b D_b L_b^T, D_b >= 0
def block1S : Mat 2 := (matFromRows 2 [[1, 1], [1, 1]])
def block1L : Mat 2 := (matFromRows 2 [[1, 0], [1, 1]])
def block1D : Vec 2 := vecFromList 2 [1, 0]
theorem block1_check : checkLDL 2 block1S block1L block1D = true := by decide +kernel
-- block B2 size 1: S_b = L_b D_b L_b^T, D_b >= 0
def block2S : Mat 1 := (matFromRows 1 [[1]])
def block2L : Mat 1 := (matFromRows 1 [[1]])
def block2D : Vec 1 := vecFromList 1 [1]
theorem block2_check : checkLDL 1 block2S block2L block2D = true := by decide +kernel
end Emitted
