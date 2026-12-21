import Init
import Init.Omega

namespace Pod5

/-! ## Canonical definitions (WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## Computable exact-rational torus checker -/

/-- A row `l` is a well-formed datum at resolution `q` and dimension `d`:
it has exactly `d` coordinates and every entry is a numerator `< 7*q`. -/
def p5RowOk (q d : Nat) (l : List Nat) : Bool :=
  (l.length == d) && l.all (fun x => decide (x < 7 * q))

/-- `true` iff the two rows have `p5Cyc (7q) < 2q` in every coordinate
(i.e. the two represented torus points conflict). -/
def p5RowsConflict (q : Nat) : List Nat → List Nat → Bool
  | a :: as, b :: bs =>
      decide (p5Cyc (7 * q) a b < 2 * q) && p5RowsConflict q as bs
  | [], [] => true
  | _, _ => false

/-- For every ordered pair of rows in `pts`: either they are equal, or the
rows are non-conflicting (some coordinate has cyclic distance `≥ 2q`). -/
def p5AllPairsNonConflict (q : Nat) (pts : List (List Nat)) : Bool :=
  pts.all fun a => pts.all fun b => (a == b) || !p5RowsConflict q a b

/-- **Exact rational torus verifier.** `q > 0`, every row has length `d` and
all entries `< 7*q`, converted points are pairwise distinct (`pts.Nodup`
under the row-to-point conversion), and every pair of distinct points has a
coordinate with cyclic distance `≥ 2q`. -/
def p5CheckTorus (q d : Nat) (pts : List (List Nat)) : Bool :=
  decide (0 < q) &&
  pts.all (fun l => p5RowOk q d l) &&
  decide (pts.Nodup) &&
  p5AllPairsNonConflict q pts

/-- Convert a well-formed row to a `TorusPoint q d`: numerator `u` becomes
coordinate `u/(2q)`, represented as `Fin (7*q)` via `u % (7*q)` (the modulo
is the identity on well-formed rows). -/
def rowToPoint (q d : Nat) (hq : 0 < q) (l : List Nat) : TorusPoint q d :=
  fun i =>
    ⟨l.getD i.val 0 % (7 * q),
      Nat.mod_lt _ (Nat.mul_pos (by decide) hq)⟩

/-! ## Correctness lemmas -/

private theorem rowOk_length {q d : Nat} {l : List Nat} (h : p5RowOk q d l = true) :
    l.length = d := by
  have h1 : (l.length == d) = true := (Bool.and_eq_true_iff.mp h).1
  exact beq_iff_eq.mp h1

private theorem rowOk_entry {q d : Nat} {l : List Nat} (h : p5RowOk q d l = true)
    {x : Nat} (hx : x ∈ l) : x < 7 * q := by
  have h2 : l.all (fun x => decide (x < 7 * q)) = true :=
    (Bool.and_eq_true_iff.mp h).2
  have h3 : (decide (x < 7 * q)) = true := (List.all_eq_true.mp h2) x hx
  exact of_decide_eq_true h3

private theorem rowToPoint_val_eq_getD (q d : Nat) (hq : 0 < q) (l : List Nat) (i : Fin d) :
    (rowToPoint q d hq l i).val = l.getD i.val 0 % (7 * q) := rfl

private theorem rowToPoint_val_eq_getElem (q d : Nat) (hq : 0 < q) {l : List Nat}
    (hl : l.length = d) (hle : ∀ x ∈ l, x < 7 * q) (i : Fin d) :
    (rowToPoint q d hq l i).val = l[i.val]'(by omega) := by
  have hlt : i.val < l.length := by omega
  have hgd : l.getD i.val 0 = l[i.val]'hlt :=
    (List.getElem_eq_getD (l := l) (i := i.val) (h := hlt) 0).symm
  rw [rowToPoint_val_eq_getD, hgd]
  exact Nat.mod_eq_of_lt (hle _ (List.getElem_mem hlt))

private theorem rowToPoint_zero_val (q d : Nat) (hq : 0 < q) (x : Nat) (xs : List Nat)
    (hx : x < 7 * q) :
    (rowToPoint q (d + 1) hq (x :: xs) (0 : Fin (d + 1))).val = x := by
  rw [rowToPoint_val_eq_getD]
  simp [Nat.mod_eq_of_lt hx]

private theorem rowToPoint_succ_val (q d : Nat) (hq : 0 < q) (x : Nat) (xs : List Nat)
    (j : Fin d) :
    (rowToPoint q (d + 1) hq (x :: xs) j.succ).val = (rowToPoint q d hq xs j).val := by
  rw [rowToPoint_val_eq_getD, rowToPoint_val_eq_getD]
  simp

/-- On well-formed equal-length rows, the executable conflict test is exactly
the semantic torus-conflict predicate on the converted points. -/
private theorem rowsConflict_iff (q : Nat) (hq : 0 < q) :
    ∀ (d : Nat) (a b : List Nat),
      a.length = d → b.length = d →
      (∀ x ∈ a, x < 7 * q) → (∀ x ∈ b, x < 7 * q) →
      (p5RowsConflict q a b = true ↔
        p5TorusConflict q d (rowToPoint q d hq a) (rowToPoint q d hq b))
  | 0, a, b, ha, hb, _, _ => by
      have ha0 : a = [] := List.length_eq_zero_iff.mp ha
      have hb0 : b = [] := List.length_eq_zero_iff.mp hb
      subst ha0
      subst hb0
      simp [p5RowsConflict, p5TorusConflict]
  | d + 1, a, b, ha, hb, hae, hbe => by
      cases a with
      | nil => simp at ha
      | cons a0 as =>
        cases b with
        | nil => simp at hb
        | cons b0 bs =>
          have has : as.length = d := by
            simp only [List.length_cons] at ha
            omega
          have hbs : bs.length = d := by
            simp only [List.length_cons] at hb
            omega
          have ha0lt : a0 < 7 * q := hae a0 (List.mem_cons_self ..)
          have hb0lt : b0 < 7 * q := hbe b0 (List.mem_cons_self ..)
          have hase : ∀ x ∈ as, x < 7 * q :=
            fun x hx => hae x (List.mem_cons_of_mem a0 hx)
          have hbse : ∀ x ∈ bs, x < 7 * q :=
            fun x hx => hbe x (List.mem_cons_of_mem b0 hx)
          have ih := rowsConflict_iff q hq d as bs has hbs hase hbse
          have hstep : p5RowsConflict q (a0 :: as) (b0 :: bs) = true ↔
              (p5Cyc (7 * q) a0 b0 < 2 * q ∧ p5RowsConflict q as bs = true) := by
            rw [p5RowsConflict]
            simp
          rw [hstep, ih]
          constructor
          · rintro ⟨hcyc, hconf⟩
            rw [p5TorusConflict, Fin.forall_fin_succ]
            constructor
            · show p5Cyc (7 * q)
                  (rowToPoint q (d + 1) hq (a0 :: as) 0).val
                  (rowToPoint q (d + 1) hq (b0 :: bs) 0).val < 2 * q
              rw [rowToPoint_zero_val q d hq a0 as ha0lt,
                  rowToPoint_zero_val q d hq b0 bs hb0lt]
              exact hcyc
            · intro j
              show p5Cyc (7 * q)
                  (rowToPoint q (d + 1) hq (a0 :: as) j.succ).val
                  (rowToPoint q (d + 1) hq (b0 :: bs) j.succ).val < 2 * q
              rw [rowToPoint_succ_val q d hq a0 as j,
                  rowToPoint_succ_val q d hq b0 bs j]
              exact hconf j
          · intro hconf
            constructor
            · have h0 := hconf 0
              rw [rowToPoint_zero_val q d hq a0 as ha0lt,
                  rowToPoint_zero_val q d hq b0 bs hb0lt] at h0
              exact h0
            · rw [p5TorusConflict, Fin.forall_fin_succ] at hconf
              intro j
              have hj := hconf.2 j
              rw [rowToPoint_succ_val q d hq a0 as j,
                  rowToPoint_succ_val q d hq b0 bs j] at hj
              exact hj

private theorem rowToPoint_inj (q d : Nat) (hq : 0 < q) {a b : List Nat}
    (ha : a.length = d) (hb : b.length = d)
    (hae : ∀ x ∈ a, x < 7 * q) (hbe : ∀ x ∈ b, x < 7 * q)
    (h : rowToPoint q d hq a = rowToPoint q d hq b) : a = b := by
  apply List.ext_getElem (by omega)
  intro i hi hbi
  have hcoord := congrFun h ⟨i, by omega⟩
  have hval := congrArg Fin.val hcoord
  rw [rowToPoint_val_eq_getElem q d hq ha hae ⟨i, by omega⟩,
      rowToPoint_val_eq_getElem q d hq hb hbe ⟨i, by omega⟩] at hval
  exact hval

private theorem check_true_components {q d : Nat} {pts : List (List Nat)}
    (h : p5CheckTorus q d pts = true) :
    0 < q ∧ (∀ l ∈ pts, p5RowOk q d l = true) ∧ pts.Nodup ∧
      p5AllPairsNonConflict q pts = true := by
  unfold p5CheckTorus at h
  simp only [Bool.and_eq_true_iff, decide_eq_true_iff, List.all_eq_true] at h
  exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩

/-- **Soundness.** Whenever the executable checker accepts `pts`, there is a
list `S` of `TorusPoint q d`s that is a `p5TorusPacking` and has the same
length as `pts`. -/
theorem p5CheckTorus_sound (q d : Nat) (pts : List (List Nat))
    (h : p5CheckTorus q d pts = true) :
    ∃ S : List (TorusPoint q d), p5TorusPacking q d S ∧ S.length = pts.length := by
  obtain ⟨hq, hrows, hnodup, hpairs⟩ := check_true_components h
  refine ⟨pts.map (rowToPoint q d hq), ?_, by simp⟩
  constructor
  · have hbase : pts.Pairwise (fun a b => rowToPoint q d hq a ≠ rowToPoint q d hq b) := by
      apply List.Pairwise.imp_of_mem (R := fun a b => a ≠ b)
      · intro a b ha hb hne heq
        exact hne (rowToPoint_inj q d hq
          (rowOk_length (hrows a ha)) (rowOk_length (hrows b hb))
          (fun x hx => rowOk_entry (hrows a ha) hx)
          (fun x hx => rowOk_entry (hrows b hb) hx) heq)
      · exact hnodup
    exact hbase.map (rowToPoint q d hq) (fun _ _ h => h)
  · intro x hx y hy hxy hconf
    obtain ⟨a, ha_mem, rfl⟩ := List.mem_map.mp hx
    obtain ⟨b, hb_mem, rfl⟩ := List.mem_map.mp hy
    have hab : a ≠ b := by
      intro hab
      exact hxy (by rw [hab])
    have hpairs_a := (List.all_eq_true.mp hpairs) a ha_mem
    have hpairs_b := (List.all_eq_true.mp hpairs_a) b hb_mem
    have hnot : p5RowsConflict q a b = false := by
      rw [Bool.or_eq_true_iff] at hpairs_b
      rcases hpairs_b with hbeq | hnc
      · exact absurd (beq_iff_eq.mp hbeq) hab
      · cases hc : p5RowsConflict q a b with
        | false => rfl
        | true => simp [hc] at hnc
    have hrc : p5RowsConflict q a b = true :=
      (rowsConflict_iff q hq d a b
        (rowOk_length (hrows a ha_mem)) (rowOk_length (hrows b hb_mem))
        (fun x hx => rowOk_entry (hrows a ha_mem) hx)
        (fun x hx => rowOk_entry (hrows b hb_mem) hx)).mpr hconf
    rw [hnot] at hrc
    exact Bool.noConfusion hrc

/-- **Completeness on well-formed rows.** If `q > 0`, every row is
well-formed, the rows are pairwise distinct, and the converted points are
pairwise non-conflicting, then the checker accepts. -/
theorem p5CheckTorus_complete (q d : Nat) (pts : List (List Nat))
    (hq : 0 < q)
    (hrows : ∀ l ∈ pts, p5RowOk q d l = true)
    (hnodup : pts.Nodup)
    (hpack : ∀ a ∈ pts, ∀ b ∈ pts, a ≠ b →
      ¬ p5TorusConflict q d (rowToPoint q d hq a) (rowToPoint q d hq b)) :
    p5CheckTorus q d pts = true := by
  unfold p5CheckTorus p5AllPairsNonConflict
  simp only [Bool.and_eq_true_iff, decide_eq_true_iff]
  refine ⟨⟨⟨?_, ?_⟩, ?_⟩, ?_⟩
  · exact hq
  · exact List.all_eq_true.mpr hrows
  · exact hnodup
  · apply List.all_eq_true.mpr
    intro a ha
    apply List.all_eq_true.mpr
    intro b hb
    by_cases hab : a = b
    · subst hab
      simp
    · have hbeq : (a == b) = false := by
        cases h : (a == b) with
        | false => rfl
        | true => exact absurd (beq_iff_eq.mp h) hab
      have hnot : p5RowsConflict q a b = false := by
        cases hc : p5RowsConflict q a b with
        | false => rfl
        | true =>
          exfalso
          exact hpack a ha b hb hab
            ((rowsConflict_iff q hq d a b
              (rowOk_length (hrows a ha)) (rowOk_length (hrows b hb))
              (fun x hx => rowOk_entry (hrows a ha) hx)
              (fun x hx => rowOk_entry (hrows b hb) hx)).mp hc)
      simp [hbeq, hnot]

/-! ## Evaluation examples (not proofs; captured in compile.log) -/

-- Passing: q=2, d=1, Z14; cyc(0,4)=4 = 2q.
#eval p5CheckTorus 2 1 [[0], [4]]
-- Failing: near-conflict cyc(0,3)=3 < 4.
#eval p5CheckTorus 2 1 [[0], [3]]
-- Failing: duplicate point.
#eval p5CheckTorus 2 1 [[0], [0]]
-- Failing: wrong row length.
#eval p5CheckTorus 2 2 [[0], [4]]
-- Failing: numerator out of range (>= 7*q).
#eval p5CheckTorus 2 1 [[0], [14]]
-- Failing: q=0 resolution.
#eval p5CheckTorus 0 1 [[0]]
-- Passing: empty witness.
#eval p5CheckTorus 2 1 []
-- Passing: 3 points in Z14 pairwise cyclic distance >= 4 (e.g. 0,4,8).
#eval p5CheckTorus 2 1 [[0], [4], [8]]

-- Kernel-checked (`decide`, not `native_decide`) versions of key fixtures.
example : p5CheckTorus 2 1 [[0], [4]] = true := by decide
example : p5CheckTorus 2 1 [[0], [3]] = false := by decide
example : p5CheckTorus 2 1 [[0], [0]] = false := by decide

end Pod5

/-! ## Axiom audit (captured in compile.log / axioms.log) -/

#print axioms Pod5.p5CheckTorus_sound
#print axioms Pod5.p5CheckTorus_complete
