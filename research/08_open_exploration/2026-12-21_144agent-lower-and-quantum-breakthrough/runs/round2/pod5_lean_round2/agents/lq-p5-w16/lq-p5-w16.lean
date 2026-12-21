/-
  lq-p5-w16.lean — kernel-certified small packing witnesses for Theta(C7).

  Pure Lean 4.32.2 core `Init` only (no Mathlib/Std/Lake/packages),
  using only kernel `decide`/REPL-checked tactics.

  Contents
  --------
  1. Canonical definitions from WORKER_BRIEF §3: p5Cyc, Z7Point, p5Z7Conflict,
     p5Z7Packing, ThetaGe.
  2. Explicit packings:
       d = 1, M = 3   : S1   = {(0),(2),(4)}
       d = 2, M = 7   : S2_7 = {(t, 2t mod 7) : t = 0..6}  (linear code)
       d = 2, M = 10  : S2_10 (10-point independent set in C7 ⊠ C7)
       d = 3, M = 33  : S3_33 (33-point independent set in C7^{⊠3})
     Each packing and length is proved by kernel `decide`.
  3. A self-contained product lemma for packings: packings in dimensions d and
     e combine to a packing of size |S|*|T| in dimension d+e.  Iterating the
     product k times gives ThetaGe M d from any d-dimensional M-packing.
  4. ThetaGe corollaries: ThetaGe 3 1, ThetaGe 7 2, ThetaGe 10 2,
     ThetaGe 33 3.
-/
import Init
import Init.Omega

namespace Pod5

/-! ## Canonical vocabulary (WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Decidable equality on `Z7Point d`, obtained pointwise from `Fin 7`. -/
instance z7PointDecEq (d : Nat) : DecidableEq (Z7Point d) := fun x y =>
  decidable_of_iff (∀ i : Fin d, x i = y i)
    ⟨fun h => funext h, fun h i => congrFun h i⟩

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

instance p5Z7ConflictDecidable (d : Nat) (x y : Z7Point d) :
    Decidable (p5Z7Conflict d x y) :=
  show Decidable (∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2) from inferInstance

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

instance p5Z7PackingDecidable (d : Nat) (S : List (Z7Point d)) :
    Decidable (p5Z7Packing d S) :=
  show Decidable (S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y) from
    inferInstance

/-- Pure-integer form of `Theta(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-! ## Small witness point constructors and data -/

/-- Embed one coordinate into `Z_7^1`. -/
def pt1 (a : Fin 7) : Z7Point 1 := fun _ => a

/-- A point of `Z_7^2` from two coordinates. -/
def pt2 (a b : Fin 7) : Z7Point 2 := fun i => if i.val = 0 then a else b

/-- A point of `Z_7^3` from three coordinates. -/
def pt3 (a b c : Fin 7) : Z7Point 3 :=
  fun i => if i.val = 0 then a else if i.val = 1 then b else c

/-- d = 1, M = 3: points 0, 2, 4. -/
def S1 : List (Z7Point 1) :=
  [pt1 0, pt1 2, pt1 4]

/-- d = 2, M = 7: linear-code set `{(t, 2t mod 7) : t = 0..6}`. -/
def S2_7 : List (Z7Point 2) :=
  [pt2 0 0, pt2 1 2, pt2 2 4, pt2 3 6, pt2 4 1, pt2 5 3, pt2 6 5]

/-- d = 2, M = 10: explicit 10-point independent set in `C7 ⊠ C7`. -/
def S2_10 : List (Z7Point 2) :=
  [pt2 5 5, pt2 5 0, pt2 3 1, pt2 0 6, pt2 6 2, pt2 3 6, pt2 0 4, pt2 4 3,
   pt2 1 2, pt2 2 4]

/-- d = 3, M = 33: explicit 33-point independent set in `C7^{⊠3}`. -/
def S3_33 : List (Z7Point 3) :=
  [pt3 0 1 0, pt3 0 3 1, pt3 0 4 4, pt3 0 5 2, pt3 0 6 4, pt3 1 0 2, pt3 1 2 3,
   pt3 1 2 5, pt3 1 4 6, pt3 1 6 0, pt3 2 2 1, pt3 2 4 2, pt3 2 4 4, pt3 2 6 5,
   pt3 3 1 4, pt3 3 1 6, pt3 3 4 0, pt3 3 6 1, pt3 3 6 3, pt3 4 1 2, pt3 4 3 3,
   pt3 4 3 5, pt3 4 6 6, pt3 5 0 4, pt3 5 1 0, pt3 5 3 1, pt3 5 5 2, pt3 5 5 4,
   pt3 6 0 2, pt3 6 2 3, pt3 6 2 5, pt3 6 4 6, pt3 6 6 6]

/-! ## Kernel-certified small packing facts -/

theorem p5Small_d1_M3 : p5Z7Packing 1 S1 ∧ S1.length = 3 := by decide

theorem p5Small_d2_M7 : p5Z7Packing 2 S2_7 ∧ S2_7.length = 7 := by decide

theorem p5Small_d2_M10 : p5Z7Packing 2 S2_10 ∧ S2_10.length = 10 := by decide

theorem p5Small_d3_M33 : p5Z7Packing 3 S3_33 ∧ S3_33.length = 33 := by decide

/-! ## Product of packings -/

/-- Concatenate a `Z_7^d` point and a `Z_7^e` point into `Z_7^(d+e)`. -/
def joinPoint {d e : Nat} (x : Z7Point d) (y : Z7Point e) : Z7Point (d + e) :=
  fun i =>
    if h : i.val < d then x ⟨i.val, h⟩
    else y ⟨i.val - d, by omega⟩

theorem joinPoint_left {d e : Nat} (x : Z7Point d) (y : Z7Point e) (a : Fin d) :
    joinPoint x y ⟨a.val, by omega⟩ = x a := by
  unfold joinPoint
  rw [dif_pos a.isLt]

theorem joinPoint_right {d e : Nat} (x : Z7Point d) (y : Z7Point e) (b : Fin e) :
    joinPoint x y ⟨d + b.val, by omega⟩ = y b := by
  unfold joinPoint
  rw [dif_neg (by omega : ¬ (d + b.val < d))]
  apply congrArg y
  apply Fin.ext
  dsimp only
  omega

theorem joinPoint_inj {d e : Nat} {x x' : Z7Point d} {y y' : Z7Point e}
    (h : joinPoint x y = joinPoint x' y') : x = x' ∧ y = y' := by
  constructor
  · funext a
    have hc := congrFun h ⟨a.val, by omega⟩
    simpa [joinPoint_left] using hc
  · funext b
    have hc := congrFun h ⟨d + b.val, by omega⟩
    simpa [joinPoint_right] using hc

theorem joinPoint_conflict {d e : Nat} {x x' : Z7Point d} {y y' : Z7Point e}
    (h : p5Z7Conflict (d + e) (joinPoint x y) (joinPoint x' y')) :
    p5Z7Conflict d x x' ∧ p5Z7Conflict e y y' := by
  constructor
  · intro a
    have hc := h ⟨a.val, by omega⟩
    simpa [joinPoint_left] using hc
  · intro b
    have hc := h ⟨d + b.val, by omega⟩
    simpa [joinPoint_right] using hc

/-- Cartesian-product list of two packings, recursively on the first list. -/
def joinList {d e : Nat} : List (Z7Point d) → List (Z7Point e) → List (Z7Point (d + e))
  | [], _ => []
  | x :: xs, T => T.map (fun y => joinPoint x y) ++ joinList xs T

theorem joinList_length {d e : Nat} (S : List (Z7Point d)) (T : List (Z7Point e)) :
    (joinList S T).length = S.length * T.length := by
  induction S with
  | nil => simp [joinList]
  | cons x xs ih =>
      simp only [joinList, List.length_append, List.length_map, ih, List.length_cons]
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem mem_joinList {d e : Nat} {S : List (Z7Point d)} {T : List (Z7Point e)}
    {u : Z7Point (d + e)} :
    u ∈ joinList S T ↔ ∃ x ∈ S, ∃ y ∈ T, u = joinPoint x y := by
  induction S with
  | nil => simp [joinList]
  | cons x xs ih =>
      constructor
      · intro hun
        simp only [joinList, List.mem_append, List.mem_map] at hun
        rcases hun with ⟨y, hy, rfl⟩ | ht
        · exact ⟨x, by simp, y, hy, rfl⟩
        · rcases ih.1 ht with ⟨x', hx', y, hy, rfl⟩
          exact ⟨x', by simp [hx'], y, hy, rfl⟩
      · rintro ⟨x', hx', y, hy, rfl⟩
        simp only [joinList, List.mem_append, List.mem_map]
        rcases List.mem_cons.1 hx' with rfl | hx''
        · exact Or.inl ⟨y, hy, rfl⟩
        · exact Or.inr (ih.2 ⟨x', hx'', y, hy, rfl⟩)

theorem joinList_nodup {d e : Nat} {S : List (Z7Point d)} {T : List (Z7Point e)}
    (hS : S.Nodup) (hT : T.Nodup) : (joinList S T).Nodup := by
  induction S with
  | nil => simp [joinList]
  | cons x xs ih =>
      rw [List.nodup_cons] at hS
      rcases hS with ⟨hxnot, hxs⟩
      simp only [joinList, List.nodup_append]
      refine ⟨?_, ih hxs, ?_⟩
      · have hpw : T.Pairwise (fun y y' => joinPoint x y ≠ joinPoint x y') :=
          hT.imp (fun hne heq => hne (joinPoint_inj heq).2)
        exact (List.pairwise_map (l := T) (f := fun y => joinPoint x y)).2 hpw
      · intro a ha b hb
        simp only [List.mem_map] at ha
        rcases ha with ⟨y, hy, rfl⟩
        rcases (mem_joinList.1 hb) with ⟨x', hx', y', hy', rfl⟩
        intro heq
        have hxx : x = x' := (joinPoint_inj heq).1
        exact hxnot (hxx ▸ hx')

/-- Product of two packings: a packing of size `|S| * |T|` in dimension `d + e`. -/
theorem p5Z7Packing_prod {d e : Nat} {S : List (Z7Point d)} {T : List (Z7Point e)}
    (hS : p5Z7Packing d S) (hT : p5Z7Packing e T) :
    p5Z7Packing (d + e) (joinList S T) ∧
      (joinList S T).length = S.length * T.length := by
  constructor
  · refine ⟨joinList_nodup hS.1 hT.1, ?_⟩
    intro u hu v hv huv hconf
    rcases (mem_joinList.1 hu) with ⟨x, hx, y, hy, rfl⟩
    rcases (mem_joinList.1 hv) with ⟨x', hx', y', hy', rfl⟩
    rcases joinPoint_conflict hconf with ⟨hcx, hcy⟩
    have hxx : x = x' := by
      by_cases hne : x = x'
      · exact hne
      · exact absurd hcx (hS.2 x hx x' hx' hne)
    have hyy : y = y' := by
      by_cases hne : y = y'
      · exact hne
      · exact absurd hcy (hT.2 y hy y' hy' hne)
    exact huv (by rw [hxx, hyy])
  · exact joinList_length S T

/-! ## From a single packing to `ThetaGe` -/

theorem thetaGe_of_packing {M d : Nat} {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) (hlen : S.length = M) : ThetaGe M d := by
  intro k
  induction k with
  | zero =>
      refine ⟨[fun i : Fin 0 => i.elim0], ?_, rfl⟩
      constructor
      · simp
      · intro x hx y hy hxy
        simp only [List.mem_singleton] at hx hy
        exact absurd (hx.trans hy.symm) hxy
  | succ k ih =>
      rcases ih with ⟨Sk, hSk, hlenk⟩
      rcases p5Z7Packing_prod hSk hS with ⟨hU, hlenU⟩
      refine ⟨joinList Sk S, ?_, ?_⟩
      · simpa [Nat.mul_succ] using hU
      · rw [hlenU, hlenk, hlen, Nat.pow_succ]

/-! ## ThetaGe corollaries -/

theorem p5Small_thetaGe_d1_M3 : ThetaGe 3 1 :=
  thetaGe_of_packing p5Small_d1_M3.1 p5Small_d1_M3.2

theorem p5Small_thetaGe_d2_M7 : ThetaGe 7 2 :=
  thetaGe_of_packing p5Small_d2_M7.1 p5Small_d2_M7.2

theorem p5Small_thetaGe_d2_M10 : ThetaGe 10 2 :=
  thetaGe_of_packing p5Small_d2_M10.1 p5Small_d2_M10.2

theorem p5Small_thetaGe_d3_M33 : ThetaGe 33 3 :=
  thetaGe_of_packing p5Small_d3_M33.1 p5Small_d3_M33.2

end Pod5

#print axioms Pod5.p5Small_d1_M3
#print axioms Pod5.p5Small_d2_M7
#print axioms Pod5.p5Small_d2_M10
#print axioms Pod5.p5Small_d3_M33
#print axioms Pod5.joinPoint_left
#print axioms Pod5.joinPoint_right
#print axioms Pod5.joinPoint_inj
#print axioms Pod5.joinPoint_conflict
#print axioms Pod5.joinList_length
#print axioms Pod5.mem_joinList
#print axioms Pod5.joinList_nodup
#print axioms Pod5.p5Z7Packing_prod
#print axioms Pod5.thetaGe_of_packing
#print axioms Pod5.p5Small_thetaGe_d1_M3
#print axioms Pod5.p5Small_thetaGe_d2_M7
#print axioms Pod5.p5Small_thetaGe_d2_M10
#print axioms Pod5.p5Small_thetaGe_d3_M33
