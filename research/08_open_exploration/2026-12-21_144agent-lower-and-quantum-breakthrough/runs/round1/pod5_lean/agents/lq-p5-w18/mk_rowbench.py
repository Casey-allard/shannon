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

def bCyc (a b : Nat) : Nat :=
  let d := (a + 7 - b) % 7
  min d (7 - d)

def bConf (a b : Nat) : Bool := decide (bCyc a b < 2)

def bConfRow : List Nat → List Nat → Bool
  | [a,b,c,d,e], [a',b',c',d',e'] =>
      bConf a a' && bConf b b' && bConf c c' && bConf d d' && bConf e e'
  | _, _ => true

def bEqRow : List Nat → List Nat → Bool
  | [a,b,c,d,e], [a',b',c',d',e'] =>
      decide (a = a' ∧ b = b' ∧ c = c' ∧ d = d' ∧ e = e')
  | _, _ => false

def bOkWith (x : List Nat) (ys : List (List Nat)) : Bool :=
  ys.all (fun y => (!bConfRow x y) && (!bConfRow y x) && (!bEqRow x y))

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
tail = f'''

theorem bCheck_rows : bCheck rows = true := by decide
end Pod5
#print axioms Pod5.bCheck_rows
'''
(here / "RowBench.lean").write_text(head + "\n".join(lines) + tail)
print("wrote", n)
