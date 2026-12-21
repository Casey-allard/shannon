import json, os, collections, sys
here=os.path.dirname(os.path.abspath(__file__))
D=json.load(open(os.path.join(here,'decomp_data.json')))
H=[tuple(x) for x in D['H']]
def p5lit(p): return f"P5.mk {p[0]} {p[1]} {p[2]} {p[3]} {p[4]}"
pre='''structure P5 where
  a : Nat
  b : Nat
  c : Nat
  d : Nat
  e : Nat

def near7 (a b : Nat) : Bool :=
  let d := if a ≥ b then a - b else b - a
  decide (d ≤ 1) || decide (d = 6)

def confB (x y : P5) : Bool :=
  near7 x.a y.a && near7 x.b y.b && near7 x.c y.c && near7 x.d y.d && near7 x.e y.e

def checkWithin : List P5 → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !confB x y) && checkWithin xs

structure Bucket where
  k0 : Nat
  k1 : Nat
  pts : List P5

def nearKey (b c : Bucket) : Bool := near7 b.k0 c.k0 && near7 b.k1 c.k1

def checkCross (xs ys : List P5) : Bool :=
  xs.all (fun x => ys.all (fun y => !confB x y))

def checkBucket (b : Bucket) : Bool :=
  b.pts.all (fun x => decide (x.a = b.k0) && decide (x.b = b.k1)) && checkWithin b.pts

def checkBuckets : List Bucket → Bool
  | [] => true
  | b :: rest =>
      checkBucket b &&
      rest.all (fun c => if nearKey b c then checkCross b.pts c.pts else true) &&
      checkBuckets rest
'''
def emit_list(name, xs):
    rows=',\n  '.join(p5lit(x) for x in xs)
    return f"def {name} : List P5 :=\n  [ {rows} ]\n"
def emit_buckets(name,xs):
    groups=collections.defaultdict(list)
    for x in xs: groups[(x[0],x[1])].append(x)
    bs=[]
    for (k0,k1) in sorted(groups):
        rows=', '.join(p5lit(x) for x in groups[(k0,k1)])
        bs.append(f"  ⟨{k0}, {k1}, [{rows}]⟩")
    return f"def {name} : List Bucket :=\n[ \n" + ',\n'.join(bs) + "\n]\n"
open(os.path.join(here,'bench/naive.lean'),'w').write(pre+emit_list('H',H)+"\ntheorem test : checkWithin H = true := by decide\n")
open(os.path.join(here,'bench/bucket.lean'),'w').write(pre+emit_buckets('HB',H)+"\ntheorem test : checkBuckets HB = true := by decide\n")
print('wrote benchmarks, H len',len(H))
