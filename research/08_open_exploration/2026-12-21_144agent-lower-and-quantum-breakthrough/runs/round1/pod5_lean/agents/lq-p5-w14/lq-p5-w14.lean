import Init
import Init.Omega

/-!
# `lq-p5-w14` — computable Bool verifier for discrete `Z_7^d` witnesses

Self-contained Lean 4.32.2 (`Init` only) module for Pod 5 of the
2026-12-21 campaign.

Given a dimension `d : Nat` and `pts : List (List Nat)` (rows of integer
coordinates), `p5CheckZ7 d pts` is a total Bool function that returns `true`
only if:

1. every row has length `d`,
2. every entry is `< 7`,
3. the converted points are pairwise distinct, and
4. every pair of distinct converted points has a coordinate `i` with
   `p5Cyc 7 (x i) (y i) >= 2` (i.e. is non-confusable in `C_7^⊠d`).

`p5CheckZ7_sound` proves that `p5CheckZ7 d pts = true` yields an explicit
list `S : List (Z7Point d)` with `p5Z7Packing d S` and `S.length = pts.length`.
`p5CheckZ7_complete` proves the converse for canonically encoded point
lists: every packing `S` satisfies `p5CheckZ7 d (p5EncodeList d S) = true`.

Every proof is checked by the Lean kernel (`Init` only); the `#print axioms`
audit at the bottom of this file is captured in `compile.log`.
-/

namespace Pod5

/-! ## Canonical definitions (copied from WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## Computable Bool verifier -/

/-- A row is valid for dimension `d` iff it has length `d` and all entries
are `< 7`. -/
def p5RowValid (d : Nat) (row : List Nat) : Bool :=
  decide (row.length = d) && row.all (fun x => decide (x < 7))

/-- Total conversion from a row of naturals to a `Z7Point d`.
Out-of-range entries are reduced mod 7 and missing entries default to 0;
`p5RowValid` is checked separately, so on valid rows this is the identity
coordinate map (`p5RowToPoint_val_of_valid`). -/
def p5RowToPoint (d : Nat) (row : List Nat) : Z7Point d :=
  fun i => ⟨(row.getD i.val 0) % 7, Nat.mod_lt (row.getD i.val 0) (by decide : 0 < 7)⟩

/-- Canonical encoding of a `Z7Point d` as a list of `d` naturals in `[0,6]`. -/
def p5EncodePoint (d : Nat) (x : Z7Point d) : List Nat :=
  (List.finRange d).map (fun i => (x i).val)

/-- Canonical encoding of a list of `Z7Point d` as a list of rows. -/
def p5EncodeList (d : Nat) (S : List (Z7Point d)) : List (List Nat) :=
  S.map (p5EncodePoint d)

/-- Computable point equality: coordinatewise equality on `Fin d`. -/
def p5PointEqB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => decide (x i = y i))

/-- Computable conflict test for `Z7Point d`. -/
def p5Z7ConflictB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => decide (p5Cyc 7 (x i).val (y i).val < 2))

/-- Computable pairwise-distinctness test, by structural recursion. -/
def p5AllDistinctB (d : Nat) : List (Z7Point d) → Bool
  | [] => true
  | x :: xs => (! xs.any (fun y => p5PointEqB d x y)) && p5AllDistinctB d xs

/-- Pair `(x,y)` is acceptable: either `x = y` or `x`,`y` are non-conflicting. -/
def p5PairOKB (d : Nat) (x y : Z7Point d) : Bool :=
  p5PointEqB d x y || ! p5Z7ConflictB d x y

/-- All ordered pairs in `S` are acceptable. -/
def p5AllPairOKB (d : Nat) (S : List (Z7Point d)) : Bool :=
  S.all (fun x => S.all (fun y => p5PairOKB d x y))

/-- The total Bool verifier for discrete `Z_7^d` witnesses given as rows of
natural-number coordinates. -/
def p5CheckZ7 (d : Nat) (pts : List (List Nat)) : Bool :=
  pts.all (p5RowValid d) &&
  p5AllDistinctB d (pts.map (p5RowToPoint d)) &&
  p5AllPairOKB d (pts.map (p5RowToPoint d))

/-! ## Basic logical lemmas for the Bool checks -/

theorem p5PointEqB_true_iff (d : Nat) (x y : Z7Point d) :
    p5PointEqB d x y = true ↔ x = y := by
  unfold p5PointEqB
  rw [List.all_eq_true]
  constructor
  · intro h
    funext i
    exact of_decide_eq_true (h i (List.mem_finRange i))
  · intro h i _
    rw [h]
    exact decide_eq_true rfl

theorem p5Z7ConflictB_true_iff (d : Nat) (x y : Z7Point d) :
    p5Z7ConflictB d x y = true ↔ p5Z7Conflict d x y := by
  unfold p5Z7ConflictB p5Z7Conflict
  rw [List.all_eq_true]
  constructor
  · intro h i
    exact of_decide_eq_true (h i (List.mem_finRange i))
  · intro h i _
    exact decide_eq_true (h i)

theorem p5Z7ConflictB_false_sound (d : Nat) (x y : Z7Point d)
    (h : p5Z7ConflictB d x y = false) : ¬ p5Z7Conflict d x y := by
  intro hc
  have ht : p5Z7ConflictB d x y = true := (p5Z7ConflictB_true_iff d x y).mpr hc
  rw [h] at ht
  exact Bool.false_ne_true ht

/-! ## Distinctness -/

theorem p5AllDistinctB_sound (d : Nat) :
    ∀ (S : List (Z7Point d)), p5AllDistinctB d S = true → S.Nodup
  | [], _ => List.nodup_nil
  | x :: xs, h => by
      unfold p5AllDistinctB at h
      rw [Bool.and_eq_true] at h
      obtain ⟨h1, h2⟩ := h
      rw [List.nodup_cons]
      constructor
      · intro hx
        have hany : xs.any (fun y => p5PointEqB d x y) = true := by
          rw [List.any_eq_true]
          exact ⟨x, hx, (p5PointEqB_true_iff d x x).mpr rfl⟩
        rw [hany] at h1
        exact Bool.false_ne_true h1
      · exact p5AllDistinctB_sound d xs h2

theorem p5AllDistinctB_complete (d : Nat) :
    ∀ (S : List (Z7Point d)), S.Nodup → p5AllDistinctB d S = true
  | [], _ => rfl
  | x :: xs, h => by
      rw [List.nodup_cons] at h
      obtain ⟨hx, hxs⟩ := h
      unfold p5AllDistinctB
      rw [Bool.and_eq_true]
      constructor
      · have hany : xs.any (fun y => p5PointEqB d x y) = false := by
          cases hb : xs.any (fun y => p5PointEqB d x y) with
          | false => rfl
          | true =>
              exfalso
              rw [List.any_eq_true] at hb
              obtain ⟨y, hy, heq⟩ := hb
              exact hx ((p5PointEqB_true_iff d x y).mp heq ▸ hy)
        rw [hany]
        rfl
      · exact p5AllDistinctB_complete d xs hxs

/-! ## Faithfulness of the row conversion on valid rows -/

theorem p5RowValid_length {d : Nat} {row : List Nat}
    (h : p5RowValid d row = true) : row.length = d := by
  unfold p5RowValid at h
  rw [Bool.and_eq_true] at h
  exact of_decide_eq_true h.1

theorem p5RowValid_bound {d : Nat} {row : List Nat}
    (h : p5RowValid d row = true) : row.all (fun x => decide (x < 7)) = true := by
  unfold p5RowValid at h
  rw [Bool.and_eq_true] at h
  exact h.2

theorem p5RowToPoint_val_of_valid (d : Nat) (row : List Nat)
    (hlen : row.length = d)
    (hb : row.all (fun x => decide (x < 7)) = true)
    (i : Fin d) :
    (p5RowToPoint d row i).val = row.get ⟨i.val, by omega⟩ := by
  have hi : i.val < row.length := by omega
  have hgetD : row.getD i.val 0 = row[i.val]'hi := by
    rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi]
    rfl
  have hlt : row[i.val]'hi < 7 := by
    have hall := (List.all_eq_true.mp hb) (row[i.val]'hi) (List.getElem_mem hi)
    exact of_decide_eq_true hall
  unfold p5RowToPoint
  show (row.getD i.val 0) % 7 = row.get ⟨i.val, by omega⟩
  rw [hgetD, Nat.mod_eq_of_lt hlt, List.get_eq_getElem]

/-! ## Round trip: canonical encoding then row conversion recovers the point -/

theorem p5RowToPoint_encodePoint (d : Nat) (x : Z7Point d) :
    p5RowToPoint d (p5EncodePoint d x) = x := by
  funext i
  apply Fin.ext
  show (p5RowToPoint d (p5EncodePoint d x) i).val = (x i).val
  unfold p5RowToPoint p5EncodePoint
  show ((List.map (fun j : Fin d => (x j).val) (List.finRange d)).getD i.val 0) % 7 = (x i).val
  have hi : i.val < (List.finRange d).length := by
    rw [List.length_finRange]
    exact i.isLt
  have hsome : (List.map (fun j : Fin d => (x j).val) (List.finRange d))[i.val]? =
      some ((x i).val) := by
    rw [List.getElem?_map, List.getElem?_eq_getElem hi]
    simp only [Option.map_some]
    congr 1
    rw [List.getElem_finRange]
    rfl
  rw [List.getD_eq_getElem?_getD, hsome]
  simp only [Option.getD_some]
  exact Nat.mod_eq_of_lt (x i).isLt

theorem p5RowValid_encodePoint (d : Nat) (x : Z7Point d) :
    p5RowValid d (p5EncodePoint d x) = true := by
  unfold p5RowValid p5EncodePoint
  rw [Bool.and_eq_true]
  constructor
  · exact decide_eq_true (by rw [List.length_map, List.length_finRange])
  · rw [List.all_eq_true]
    intro v hv
    rw [List.mem_map] at hv
    obtain ⟨i, _, rfl⟩ := hv
    exact decide_eq_true (x i).isLt

/-! ## Soundness of `p5CheckZ7` -/

/-- The row-validity component of `p5CheckZ7` holds. -/
theorem p5CheckZ7_rows_valid {d : Nat} {pts : List (List Nat)}
    (h : p5CheckZ7 d pts = true) : pts.all (p5RowValid d) = true := by
  unfold p5CheckZ7 at h
  rw [Bool.and_eq_true, Bool.and_eq_true] at h
  exact h.1.1

/-- **Soundness.** If the Bool verifier accepts `pts`, then there is a list
`S : List (Z7Point d)` which is a `p5Z7Packing d` and has the same length as
`pts`. The witness is `S = pts.map (p5RowToPoint d)`; row validity guarantees
this agrees with reading the integer coordinates of `pts`. -/
theorem p5CheckZ7_sound (d : Nat) (pts : List (List Nat))
    (h : p5CheckZ7 d pts = true) :
    ∃ S : List (Z7Point d), p5Z7Packing d S ∧ S.length = pts.length := by
  unfold p5CheckZ7 at h
  rw [Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨⟨hrows, hdist⟩, hpair⟩ := h
  refine ⟨pts.map (p5RowToPoint d), ?_, List.length_map _⟩
  constructor
  · exact p5AllDistinctB_sound d _ hdist
  · intro x hx y hy hxy
    unfold p5AllPairOKB at hpair
    rw [List.all_eq_true] at hpair
    have hx' := hpair x hx
    rw [List.all_eq_true] at hx'
    have hy' := hx' y hy
    unfold p5PairOKB at hy'
    rw [Bool.or_eq_true] at hy'
    rcases hy' with heq | hconf
    · exact absurd ((p5PointEqB_true_iff d x y).mp heq) hxy
    · have hbf : p5Z7ConflictB d x y = false := by
        cases hb : p5Z7ConflictB d x y with
        | false => rfl
        | true =>
            rw [hb] at hconf
            exact absurd hconf Bool.false_ne_true
      exact p5Z7ConflictB_false_sound d x y hbf

/-! ## Explicit specification of the four acceptance conditions -/

/-- **Verifier specification.** If `p5CheckZ7 d pts = true`, then:
(1) every row of `pts` has length `d`;
(2) every entry of every row is `< 7`;
(3) the converted points `pts.map (p5RowToPoint d)` are pairwise distinct;
(4) every two distinct converted points have a coordinate whose cyclic
distance in `Z_7` is at least `2`. -/
theorem p5CheckZ7_spec (d : Nat) (pts : List (List Nat))
    (h : p5CheckZ7 d pts = true) :
    (∀ row ∈ pts, row.length = d) ∧
    (∀ row ∈ pts, ∀ v ∈ row, v < 7) ∧
    (pts.map (p5RowToPoint d)).Nodup ∧
    (∀ x ∈ pts.map (p5RowToPoint d), ∀ y ∈ pts.map (p5RowToPoint d), x ≠ y →
      ∃ i : Fin d, 2 ≤ p5Cyc 7 (x i).val (y i).val) := by
  unfold p5CheckZ7 at h
  rw [Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨⟨hrows, hdist⟩, hpair⟩ := h
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro row hrow
    exact p5RowValid_length ((List.all_eq_true.mp hrows) row hrow)
  · intro row hrow v hv
    have hrowvalid := (List.all_eq_true.mp hrows) row hrow
    have hb := p5RowValid_bound hrowvalid
    exact of_decide_eq_true ((List.all_eq_true.mp hb) v hv)
  · exact p5AllDistinctB_sound d _ hdist
  · intro x hx y hy hxy
    unfold p5AllPairOKB at hpair
    rw [List.all_eq_true] at hpair
    have hx' := hpair x hx
    rw [List.all_eq_true] at hx'
    have hy' := hx' y hy
    unfold p5PairOKB at hy'
    rw [Bool.or_eq_true] at hy'
    rcases hy' with heq | hconf
    · exact absurd ((p5PointEqB_true_iff d x y).mp heq) hxy
    · have hbf : p5Z7ConflictB d x y = false := by
        cases hb : p5Z7ConflictB d x y with
        | false => rfl
        | true =>
            rw [hb] at hconf
            exact absurd hconf Bool.false_ne_true
      unfold p5Z7ConflictB at hbf
      rw [List.all_eq_false] at hbf
      obtain ⟨i, _, hi⟩ := hbf
      refine ⟨i, ?_⟩
      have hlt : ¬ p5Cyc 7 (x i).val (y i).val < 2 := by
        intro hp
        exact hi (decide_eq_true hp)
      omega

/-! ## Completeness of `p5CheckZ7` on canonically encoded packings -/

/-- **Completeness (canonical point lists).** For every `p5Z7Packing d S`,
the canonical encoding `p5EncodeList d S` is accepted by `p5CheckZ7`. -/
theorem p5CheckZ7_complete (d : Nat) (S : List (Z7Point d))
    (h : p5Z7Packing d S) : p5CheckZ7 d (p5EncodeList d S) = true := by
  obtain ⟨hnodup, hpair⟩ := h
  have hrows : (p5EncodeList d S).all (p5RowValid d) = true := by
    rw [List.all_eq_true]
    intro row hrow
    unfold p5EncodeList at hrow
    rw [List.mem_map] at hrow
    obtain ⟨x, _, rfl⟩ := hrow
    exact p5RowValid_encodePoint d x
  have hmap : (p5EncodeList d S).map (p5RowToPoint d) = S := by
    unfold p5EncodeList
    rw [List.map_map]
    have hfun : (p5RowToPoint d ∘ p5EncodePoint d) = id := by
      funext x
      exact p5RowToPoint_encodePoint d x
    rw [hfun, List.map_id]
  have hdist : p5AllDistinctB d ((p5EncodeList d S).map (p5RowToPoint d)) = true := by
    rw [hmap]
    exact p5AllDistinctB_complete d S hnodup
  have hpairs : p5AllPairOKB d ((p5EncodeList d S).map (p5RowToPoint d)) = true := by
    rw [hmap]
    unfold p5AllPairOKB
    rw [List.all_eq_true]
    intro x hx
    rw [List.all_eq_true]
    intro y hy
    unfold p5PairOKB
    rw [Bool.or_eq_true]
    by_cases hxy : x = y
    · left
      rw [hxy]
      exact (p5PointEqB_true_iff d y y).mpr rfl
    · right
      have hnc : ¬ p5Z7Conflict d x y := hpair x hx y hy hxy
      have hbf : p5Z7ConflictB d x y = false := by
        cases hb : p5Z7ConflictB d x y with
        | false => rfl
        | true => exact absurd ((p5Z7ConflictB_true_iff d x y).mp hb) hnc
      rw [hbf]
      rfl
  unfold p5CheckZ7
  rw [Bool.and_eq_true, Bool.and_eq_true]
  exact ⟨⟨hrows, hdist⟩, hpairs⟩

/-! ## `#eval` smoke tests (not proofs) -/

#eval p5CheckZ7 1 [[0],[2],[4]]          -- expect: true (0,2,4 are pairwise cyclic distance >= 2)
#eval p5CheckZ7 1 [[0],[1]]              -- expect: false (0 and 1 are adjacent)
#eval p5CheckZ7 2 [[0,0],[2,0],[0,2]]    -- expect: true
#eval p5CheckZ7 2 [[0,0],[2,0],[0,1]]    -- expect: false (second coord differs by 1)
#eval p5CheckZ7 2 [[0,0],[0,0],[2,2]]    -- expect: false (duplicate point)
#eval p5CheckZ7 1 [[7]]                  -- expect: false (entry out of range)
#eval p5CheckZ7 2 [[0]]                  -- expect: false (wrong row length)
#eval p5CheckZ7 0 []                     -- expect: true (empty packing in dimension 0)

/-! ## Axiom audit -/

#print axioms p5PointEqB_true_iff
#print axioms p5Z7ConflictB_true_iff
#print axioms p5Z7ConflictB_false_sound
#print axioms p5AllDistinctB_sound
#print axioms p5AllDistinctB_complete
#print axioms p5RowValid_length
#print axioms p5RowValid_bound
#print axioms p5RowToPoint_val_of_valid
#print axioms p5RowToPoint_encodePoint
#print axioms p5RowValid_encodePoint
#print axioms p5CheckZ7_rows_valid
#print axioms p5CheckZ7_sound
#print axioms p5CheckZ7_spec
#print axioms p5CheckZ7_complete

end Pod5
