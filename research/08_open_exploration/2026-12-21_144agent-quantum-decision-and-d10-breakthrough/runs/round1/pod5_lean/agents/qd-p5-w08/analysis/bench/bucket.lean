structure P5 where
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
def HB : List Bucket :=
[ 
  ⟨0, 0, [P5.mk 0 0 1 0 4, P5.mk 0 0 1 2 5, P5.mk 0 0 3 6 4, P5.mk 0 0 4 5 6, P5.mk 0 0 5 4 1, P5.mk 0 0 6 1 2, P5.mk 0 0 6 3 3]⟩,
  ⟨0, 1, [P5.mk 0 1 0 5 4, P5.mk 0 1 1 4 6, P5.mk 0 1 2 4 4, P5.mk 0 1 3 1 5, P5.mk 0 1 3 3 6, P5.mk 0 1 4 0 0, P5.mk 0 1 5 6 2]⟩,
  ⟨0, 2, [P5.mk 0 2 0 0 5, P5.mk 0 2 0 2 6, P5.mk 0 2 1 6 0, P5.mk 0 2 2 6 5, P5.mk 0 2 3 5 0, P5.mk 0 2 4 2 1, P5.mk 0 2 4 4 2, P5.mk 0 2 5 1 3, P5.mk 0 2 6 3 4]⟩,
  ⟨0, 3, [P5.mk 0 3 0 4 0, P5.mk 0 3 1 1 1, P5.mk 0 3 1 3 2, P5.mk 0 3 2 1 6, P5.mk 0 3 2 3 0, P5.mk 0 3 3 0 1, P5.mk 0 3 4 6 3, P5.mk 0 3 6 5 5]⟩,
  ⟨0, 4, [P5.mk 0 4 0 6 1, P5.mk 0 4 1 5 3, P5.mk 0 4 2 5 1, P5.mk 0 4 3 2 2, P5.mk 0 4 3 4 3, P5.mk 0 4 5 1 4, P5.mk 0 4 5 3 5, P5.mk 0 4 6 0 6, P5.mk 0 4 6 2 0]⟩,
  ⟨0, 5, [P5.mk 0 5 0 1 2, P5.mk 0 5 0 3 3, P5.mk 0 5 2 0 2, P5.mk 0 5 3 6 4, P5.mk 0 5 5 5 6, P5.mk 0 5 6 4 1]⟩,
  ⟨0, 6, [P5.mk 0 6 0 5 3, P5.mk 0 6 2 2 3, P5.mk 0 6 2 4 3, P5.mk 0 6 4 1 4, P5.mk 0 6 4 3 5, P5.mk 0 6 5 0 6, P5.mk 0 6 5 2 0, P5.mk 0 6 6 6 1]⟩,
  ⟨1, 0, [P5.mk 1 0 0 1 0, P5.mk 1 0 0 3 1, P5.mk 1 0 1 0 2, P5.mk 1 0 2 0 0, P5.mk 1 0 2 2 1, P5.mk 1 0 3 6 2, P5.mk 1 0 5 5 4, P5.mk 1 0 6 4 6]⟩,
  ⟨1, 1, [P5.mk 1 1 0 5 2, P5.mk 1 1 2 4 2, P5.mk 1 1 3 1 3, P5.mk 1 1 4 3 4, P5.mk 1 1 5 0 5, P5.mk 1 1 5 2 6, P5.mk 1 1 6 6 0]⟩,
  ⟨1, 2, [P5.mk 1 2 0 0 3, P5.mk 1 2 1 2 4, P5.mk 1 2 2 6 3, P5.mk 1 2 4 5 5, P5.mk 1 2 5 4 0, P5.mk 1 2 6 1 1, P5.mk 1 2 6 3 2]⟩,
  ⟨1, 3, [P5.mk 1 3 1 4 5, P5.mk 1 3 3 1 4, P5.mk 1 3 3 3 5, P5.mk 1 3 4 0 6, P5.mk 1 3 5 6 1, P5.mk 1 3 6 5 3]⟩,
  ⟨1, 4, [P5.mk 1 4 0 0 4, P5.mk 1 4 0 2 5, P5.mk 1 4 1 6 6, P5.mk 1 4 3 5 6, P5.mk 1 4 4 2 0, P5.mk 1 4 4 4 1, P5.mk 1 4 5 1 2, P5.mk 1 4 5 3 3]⟩,
  ⟨1, 5, [P5.mk 1 5 0 4 6, P5.mk 1 5 1 1 0, P5.mk 1 5 1 3 1, P5.mk 1 5 2 1 5, P5.mk 1 5 2 3 6, P5.mk 1 5 3 0 0, P5.mk 1 5 4 6 2, P5.mk 1 5 5 5 4]⟩,
  ⟨1, 6, [P5.mk 1 6 0 6 6, P5.mk 1 6 1 5 1, P5.mk 1 6 2 5 6, P5.mk 1 6 3 4 1, P5.mk 1 6 4 1 2, P5.mk 1 6 4 3 3, P5.mk 1 6 6 0 4, P5.mk 1 6 6 2 5]⟩,
  ⟨2, 0, [P5.mk 2 0 0 4 4, P5.mk 2 0 1 1 5, P5.mk 2 0 1 3 6, P5.mk 2 0 2 3 4, P5.mk 2 0 3 0 5, P5.mk 2 0 3 2 6, P5.mk 2 0 4 6 0, P5.mk 2 0 5 5 2]⟩,
  ⟨2, 1, [P5.mk 2 1 0 6 5, P5.mk 2 1 1 5 0, P5.mk 2 1 2 5 5, P5.mk 2 1 3 4 0, P5.mk 2 1 4 1 1, P5.mk 2 1 4 3 2, P5.mk 2 1 5 0 3, P5.mk 2 1 6 2 4]⟩,
  ⟨2, 2, [P5.mk 2 2 0 1 6, P5.mk 2 2 0 3 0, P5.mk 2 2 1 0 1, P5.mk 2 2 1 2 2, P5.mk 2 2 2 0 6, P5.mk 2 2 2 2 0, P5.mk 2 2 3 6 1, P5.mk 2 2 4 5 3, P5.mk 2 2 6 4 5]⟩,
  ⟨2, 3, [P5.mk 2 3 0 5 1, P5.mk 2 3 1 4 3, P5.mk 2 3 2 4 1, P5.mk 2 3 3 1 2, P5.mk 2 3 3 3 3, P5.mk 2 3 5 0 4, P5.mk 2 3 5 2 5, P5.mk 2 3 6 6 6]⟩,
  ⟨2, 4, [P5.mk 2 4 0 0 2, P5.mk 2 4 0 2 3, P5.mk 2 4 2 6 2, P5.mk 2 4 3 5 4, P5.mk 2 4 5 4 6, P5.mk 2 4 6 1 0, P5.mk 2 4 6 3 1]⟩,
  ⟨2, 5, [P5.mk 2 5 0 4 4, P5.mk 2 5 2 1 3, P5.mk 2 5 2 3 4, P5.mk 2 5 4 0 5, P5.mk 2 5 4 2 5, P5.mk 2 5 5 6 0, P5.mk 2 5 6 5 2]⟩,
  ⟨2, 6, [P5.mk 2 6 1 6 4, P5.mk 2 6 3 5 4, P5.mk 2 6 4 4 6, P5.mk 2 6 5 1 0, P5.mk 2 6 5 3 1, P5.mk 2 6 6 0 2, P5.mk 2 6 6 2 3]⟩,
  ⟨3, 0, [P5.mk 3 0 0 4 2, P5.mk 3 0 1 1 3, P5.mk 3 0 2 1 1, P5.mk 3 0 2 3 2, P5.mk 3 0 3 0 3, P5.mk 3 0 4 2 4, P5.mk 3 0 5 6 5, P5.mk 3 0 6 5 0]⟩,
  ⟨3, 1, [P5.mk 3 1 0 6 3, P5.mk 3 1 2 5 3, P5.mk 3 1 4 4 5, P5.mk 3 1 5 1 6, P5.mk 3 1 5 3 0, P5.mk 3 1 6 0 1, P5.mk 3 1 6 2 2]⟩,
  ⟨3, 2, [P5.mk 3 2 1 1 4, P5.mk 3 2 1 3 5, P5.mk 3 2 3 0 4, P5.mk 3 2 3 2 5, P5.mk 3 2 4 6 6, P5.mk 3 2 5 5 1, P5.mk 3 2 6 4 3]⟩,
  ⟨3, 3, [P5.mk 3 3 0 6 4, P5.mk 3 3 1 5 6, P5.mk 3 3 3 4 6, P5.mk 3 3 4 1 0, P5.mk 3 3 4 3 1, P5.mk 3 3 5 0 2, P5.mk 3 3 5 2 3]⟩,
  ⟨3, 4, [P5.mk 3 4 0 1 5, P5.mk 3 4 0 3 6, P5.mk 3 4 1 0 0, P5.mk 3 4 1 2 1, P5.mk 3 4 2 0 5, P5.mk 3 4 2 2 6, P5.mk 3 4 3 6 0, P5.mk 3 4 4 5 2, P5.mk 3 4 5 4 4]⟩,
  ⟨3, 5, [P5.mk 3 5 0 5 0, P5.mk 3 5 1 4 2, P5.mk 3 5 2 4 0, P5.mk 3 5 3 1 1, P5.mk 3 5 3 3 2, P5.mk 3 5 4 0 3, P5.mk 3 5 6 6 5]⟩,
  ⟨3, 6, [P5.mk 3 6 0 0 0, P5.mk 3 6 0 2 1, P5.mk 3 6 1 6 2, P5.mk 3 6 2 6 0, P5.mk 3 6 3 5 2, P5.mk 3 6 5 4 4, P5.mk 3 6 6 1 5, P5.mk 3 6 6 3 6]⟩,
  ⟨4, 0, [P5.mk 4 0 0 5 5, P5.mk 4 0 1 4 0, P5.mk 4 0 2 4 5, P5.mk 4 0 3 1 6, P5.mk 4 0 3 3 0, P5.mk 4 0 4 0 1, P5.mk 4 0 4 2 2, P5.mk 4 0 5 6 3]⟩,
  ⟨4, 1, [P5.mk 4 1 0 0 6, P5.mk 4 1 0 2 0, P5.mk 4 1 1 6 1, P5.mk 4 1 2 6 6, P5.mk 4 1 3 5 1, P5.mk 4 1 4 4 3, P5.mk 4 1 6 1 4, P5.mk 4 1 6 3 5]⟩,
  ⟨4, 2, [P5.mk 4 2 0 4 1, P5.mk 4 2 1 1 2, P5.mk 4 2 1 3 3, P5.mk 4 2 2 1 0, P5.mk 4 2 2 3 1, P5.mk 4 2 3 0 2, P5.mk 4 2 3 2 3, P5.mk 4 2 5 6 4, P5.mk 4 2 6 5 6]⟩,
  ⟨4, 3, [P5.mk 4 3 0 6 2, P5.mk 4 3 2 5 2, P5.mk 4 3 5 1 5, P5.mk 4 3 5 3 6, P5.mk 4 3 6 0 0, P5.mk 4 3 6 2 1]⟩,
  ⟨4, 4, [P5.mk 4 4 0 1 3, P5.mk 4 4 1 3 4, P5.mk 4 4 2 0 3, P5.mk 4 4 3 2 4, P5.mk 4 4 4 6 5, P5.mk 4 4 5 5 0, P5.mk 4 4 6 4 2]⟩,
  ⟨4, 5, [P5.mk 4 5 1 5 5, P5.mk 4 5 3 4 5, P5.mk 4 5 4 1 6, P5.mk 4 5 4 3 0, P5.mk 4 5 5 0 1, P5.mk 4 5 5 2 2, P5.mk 4 5 6 6 3]⟩,
  ⟨4, 6, [P5.mk 4 6 0 3 4, P5.mk 4 6 1 0 5, P5.mk 4 6 1 2 6, P5.mk 4 6 3 6 5, P5.mk 4 6 4 5 0, P5.mk 4 6 5 4 2]⟩,
  ⟨5, 0, [P5.mk 5 0 0 5 3, P5.mk 5 0 2 4 3, P5.mk 5 0 4 1 4, P5.mk 5 0 4 3 5, P5.mk 5 0 5 0 6, P5.mk 5 0 5 2 0, P5.mk 5 0 6 6 1]⟩,
  ⟨5, 1, [P5.mk 5 1 1 0 4, P5.mk 5 1 1 2 5, P5.mk 5 1 3 6 4, P5.mk 5 1 4 5 6, P5.mk 5 1 5 4 1, P5.mk 5 1 6 1 2, P5.mk 5 1 6 3 3]⟩,
  ⟨5, 2, [P5.mk 5 2 0 5 4, P5.mk 5 2 1 4 6, P5.mk 5 2 3 1 5, P5.mk 5 2 3 3 6, P5.mk 5 2 4 0 0, P5.mk 5 2 4 2 1, P5.mk 5 2 5 6 2]⟩,
  ⟨5, 3, [P5.mk 5 3 0 2 6, P5.mk 5 3 1 0 5, P5.mk 5 3 1 6 0, P5.mk 5 3 3 5 0, P5.mk 5 3 4 4 2, P5.mk 5 3 5 1 3, P5.mk 5 3 6 3 4]⟩,
  ⟨5, 4, [P5.mk 5 4 0 4 0, P5.mk 5 4 1 1 1, P5.mk 5 4 1 3 2, P5.mk 5 4 3 0 1, P5.mk 5 4 3 2 2, P5.mk 5 4 4 6 3, P5.mk 5 4 6 5 5]⟩,
  ⟨5, 5, [P5.mk 5 5 0 6 1, P5.mk 5 5 1 5 3, P5.mk 5 5 2 5 1, P5.mk 5 5 3 4 3, P5.mk 5 5 5 1 4, P5.mk 5 5 5 3 5, P5.mk 5 5 6 0 6, P5.mk 5 5 6 2 0]⟩,
  ⟨5, 6, [P5.mk 5 6 0 1 2, P5.mk 5 6 0 3 2, P5.mk 5 6 2 0 1, P5.mk 5 6 2 2 2, P5.mk 5 6 2 2 4, P5.mk 5 6 5 5 5, P5.mk 5 6 6 4 0]⟩,
  ⟨6, 0, [P5.mk 6 0 0 0 6, P5.mk 6 0 1 5 1, P5.mk 6 0 2 6 6, P5.mk 6 0 3 5 1, P5.mk 6 0 4 2 2, P5.mk 6 0 4 4 3, P5.mk 6 0 6 1 4, P5.mk 6 0 6 3 5]⟩,
  ⟨6, 1, [P5.mk 6 1 0 3 1, P5.mk 6 1 1 0 2, P5.mk 6 1 1 2 3, P5.mk 6 1 2 1 0, P5.mk 6 1 2 3 1, P5.mk 6 1 3 0 2, P5.mk 6 1 5 6 4, P5.mk 6 1 6 5 6]⟩,
  ⟨6, 2, [P5.mk 6 2 0 5 2, P5.mk 6 2 2 5 2, P5.mk 6 2 3 2 3, P5.mk 6 2 4 4 4, P5.mk 6 2 5 1 5, P5.mk 6 2 5 3 6, P5.mk 6 2 6 0 0]⟩,
  ⟨6, 3, [P5.mk 6 3 0 1 3, P5.mk 6 3 1 3 4, P5.mk 6 3 2 0 3, P5.mk 6 3 4 6 5, P5.mk 6 3 5 5 0, P5.mk 6 3 6 3 2]⟩,
  ⟨6, 4, [P5.mk 6 4 1 5 5, P5.mk 6 4 3 2 4, P5.mk 6 4 3 4 5, P5.mk 6 4 4 1 6, P5.mk 6 4 4 3 0, P5.mk 6 4 5 0 1, P5.mk 6 4 6 6 3]⟩,
  ⟨6, 5, [P5.mk 6 5 0 1 4, P5.mk 6 5 0 3 5, P5.mk 6 5 1 0 6, P5.mk 6 5 3 6 6, P5.mk 6 5 4 5 1, P5.mk 6 5 5 2 2, P5.mk 6 5 5 4 3]⟩,
  ⟨6, 6, [P5.mk 6 6 0 5 5, P5.mk 6 6 2 4 5, P5.mk 6 6 3 1 6, P5.mk 6 6 3 3 0, P5.mk 6 6 4 0 1, P5.mk 6 6 5 6 3]⟩
]

theorem test : checkBuckets HB = true := by decide
