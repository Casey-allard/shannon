import pathlib, sys
here = pathlib.Path(__file__).resolve().parent
seed = (here / "../../../../../seeds/d5_M367.txt").resolve()
rows = []
with open(seed) as fh:
    for line in fh:
        s = line.strip()
        if s:
            rows.append(tuple(int(x) for x in s.split()))
n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
head = '''import Init
import Init.Omega
namespace Pod5

abbrev Row5 := Nat × Nat × Nat × Nat × Nat

def bConf (a b : Nat) : Bool :=
  let raw := if a ≥ b then a - b else b - a
  Nat.ble raw 1 || Nat.beq raw 6

def bConfRow (x y : Row5) : Bool :=
  bConf x.1 y.1 && bConf x.2.1 y.2.1 && bConf x.2.2.1 y.2.2.1 &&
    bConf x.2.2.2.1 y.2.2.2.1 && bConf x.2.2.2.2 y.2.2.2.2

def bOkWith (x : Row5) : List Row5 → Bool
  | [] => true
  | y :: ys => (!bConfRow x y) && (!bConfRow y x) && bOkWith x ys

def bCheck : List Row5 → Bool
  | [] => true
  | x :: xs => bOkWith x xs && bCheck xs

def rows : List Row5 :=
'''
lines = []
for i,(a,b,c,d,e) in enumerate(rows[:n]):
    pre = "  [ " if i==0 else "  , "
    lines.append(f"{pre}({a}, {b}, {c}, {d}, {e})")
lines.append("  ]")
tail = '''

theorem bCheck_rows : bCheck rows = true := rfl
end Pod5
#print axioms Pod5.bCheck_rows
'''
(here / "RowBench3.lean").write_text(head + "\n".join(lines) + tail)
print("wrote", n)
