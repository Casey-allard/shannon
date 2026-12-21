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

def bConf (a b : Nat) : Bool :=
  let raw := if a ≥ b then a - b else b - a
  decide (raw ≤ 1) || decide (raw = 6)

def bConfRow : List Nat → List Nat → Bool
  | [a,b,c,d,e], [a',b',c',d',e'] =>
      bConf a a' && bConf b b' && bConf c c' && bConf d d' && bConf e e'
  | _, _ => true

def bOkWith (x : List Nat) : List (List Nat) → Bool
  | [] => true
  | y :: ys => (!bConfRow x y) && (!bConfRow y x) && bOkWith x ys

def bCheck : List (List Nat) → Bool
  | [] => true
  | x :: xs => bOkWith x xs && bCheck xs

def rows : List (List Nat) :=
'''
lines = []
for i,(a,b,c,d,e) in enumerate(rows[:n]):
    pre = "  [ " if i==0 else "  , "
    lines.append(f"{pre}[{a}, {b}, {c}, {d}, {e}]")
lines.append("  ]")
tail = '''

theorem bCheck_rows : bCheck rows = true := rfl
end Pod5
#print axioms Pod5.bCheck_rows
'''
(here / "RowBench4.lean").write_text(head + "\n".join(lines) + tail)
print("wrote", n)
