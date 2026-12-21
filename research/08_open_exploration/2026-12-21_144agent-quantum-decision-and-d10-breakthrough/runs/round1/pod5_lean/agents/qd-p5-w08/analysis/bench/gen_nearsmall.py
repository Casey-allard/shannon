import os
pairs=[]
for a in range(7):
    for b in range(7):
        if min((a-b)%7,(b-a)%7)<=1: pairs.append((a,b))
pairs=(pairs*10)  # 210
s=',\n'.join(f"({a},{b})" for a,b in pairs)
base='''import Init
set_option maxRecDepth 1000000
set_option maxHeartbeats 0
'''
cases=[]
for a in range(7):
    for b in range(7):
        if min((a-b)%7,(b-a)%7)<=1:
            cases.append(f"  | {a}, {b} => true")
matchdef='def near (a b : Nat) : Bool :=\n  match a, b with\n'+'\n'.join(cases)+'\n  | _, _ => false\n'
variants={
'v1':'''def near (a b : Nat) : Bool :=
  let d := if a ≥ b then a - b else b - a
  decide (d ≤ 1) || decide (d = 6)
''',
'v8':matchdef,
'v9':'''def nearRow : Nat → Nat
  | 0 => 67
  | 1 => 7
  | 2 => 14
  | 3 => 28
  | 4 => 56
  | 5 => 112
  | _ => 97
def near (a b : Nat) : Bool :=
  ((nearRow a) >>> b) &&& 1 == 1
''',
'v10':'''def near (a b : Nat) : Bool :=
  match a with
  | 0 => b == 0 || b == 1 || b == 6
  | 1 => b == 0 || b == 1 || b == 2
  | 2 => b == 1 || b == 2 || b == 3
  | 3 => b == 2 || b == 3 || b == 4
  | 4 => b == 3 || b == 4 || b == 5
  | 5 => b == 4 || b == 5 || b == 6
  | _ => b == 5 || b == 6 || b == 0
''',
'v11':'''def near (a b : Nat) : Bool :=
  match b with
  | 0 => a == 0 || a == 1 || a == 6
  | 1 => a == 0 || a == 1 || a == 2
  | 2 => a == 1 || a == 2 || a == 3
  | 3 => a == 2 || a == 3 || a == 4
  | 4 => a == 3 || a == 4 || a == 5
  | 5 => a == 4 || a == 5 || a == 6
  | _ => a == 5 || a == 6 || a == 0
''',
}
for k,v in variants.items():
    src=base+v+"\ndef pairs : List (Nat × Nat) := ["+s+"]\ntheorem t : pairs.all (fun p => near p.1 p.2) = true := by decide\n"
    with open(f'ns_{k}.lean','w') as f: f.write(src)
print('wrote')
