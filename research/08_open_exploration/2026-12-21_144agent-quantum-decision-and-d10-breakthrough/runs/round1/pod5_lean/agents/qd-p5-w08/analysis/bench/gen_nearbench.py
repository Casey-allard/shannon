import os
pairs=[]
for a in range(7):
    for b in range(7):
        if min((a-b)%7,(b-a)%7)<=1: pairs.append((a,b))
pairs=(pairs*100)  # 2100 pairs
s=',\n'.join(f"({a},{b})" for a,b in pairs)
base='''import Init
set_option maxRecDepth 1000000
set_option maxHeartbeats 0
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
'''
variants={
'v1':'''def near (a b : Nat) : Bool :=
  let d := if a ≥ b then a - b else b - a
  decide (d ≤ 1) || decide (d = 6)
''',
'v2':'''def nearD : Nat → Bool
  | 0 => true
  | 1 => true
  | 6 => true
  | _ => false
def near (a b : Nat) : Bool :=
  let d := if a ≥ b then a - b else b - a
  nearD d
''',
'v3':'''def near (a b : Nat) : Bool :=
  let d := (a + 7 - b) % 7
  d ≤ 1 || d = 6
''',
'v4':'''def nearMask (a : Nat) : Nat :=
  match a with
  | 0 => 67
  | 1 => 7
  | 2 => 14
  | 3 => 28
  | 4 => 56
  | 5 => 112
  | _ => 97
def near (a b : Nat) : Bool :=
  ((nearMask a) >>> b) % 2 == 1
''',
'v5':'''def near (a b : Nat) : Bool :=
  (a == b) || (a + 1 == b) || (b + 1 == a) || (a == 0 && b == 6) || (a == 6 && b == 0)
''',
'v6':'''def near (a b : Nat) : Bool :=
  (a == b) || (a + 1 == b) || (b + 1 == a) || (a + b == 6)
''',
'v7':'''def near (a b : Nat) : Bool :=
  let d := (a + 7 - b) % 7
  (d == 0) || (d == 1) || (d == 6)
''',
'v8':'''def nearTable : Nat :=
  0b0000000000000000000000000000000000000000000000000000000000000000
def near (a b : Nat) : Bool :=
  ((a == b) || (a + 1 == b) || (b + 1 == a) || (a == 0 && b == 6) || (a == 6 && b == 0))
''',
}
# check v6 formula: a+b==6 when {0,6},{1,5}? wait not right; remove v6 or fix
variants['v6']='''def near (a b : Nat) : Bool :=
  (a == b) || (a + 1 == b) || (b + 1 == a) || (a == 0 && b == 6) || (a == 6 && b == 0)
'''
for k,v in variants.items():
    src=base+v+"\ndef pairs : List (Nat × Nat) := ["+s+"]\ntheorem t : pairs.all (fun p => near p.1 p.2) = true := by decide\n"
    with open(f'near_{k}.lean','w') as f: f.write(src)
print('wrote',len(pairs),'pairs')
