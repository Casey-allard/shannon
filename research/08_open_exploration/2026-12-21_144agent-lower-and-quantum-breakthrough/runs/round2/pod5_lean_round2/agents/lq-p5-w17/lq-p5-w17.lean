import Init
import Init.Omega

/-!
# Pod 5, worker lq-p5-w17: kernel-certified seed witness d=4, M=108

Self-contained Lean 4.32.2 (`Init` only) formalization of the discrete
`Z_7^4` seed witness in
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt`
(verbatim 108 rows; sha256 `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`).

The witness is stored as an explicit raw `List (List Nat)` literal, converted
to `List (Z7Point 4)`, and accepted by a computable Bool checker whose
soundness is proved (`p5Z7PackingCheck_sound`).  The acceptance of the full
108-point data is established by pure kernel reduction (`decide`/`rfl`), with
no trusted evaluation oracle.
-/

namespace Pod5

/-! ## Canonical definitions from WORKER_BRIEF §3 -/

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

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

/-! ## Raw seed data: verbatim 108 rows of `seeds/d4_M108.txt` -/

def p5D4Raw : List (List Nat) := [
  [0, 0, 0, 5],
  [0, 0, 3, 4],
  [0, 0, 6, 0],
  [0, 1, 2, 6],
  [0, 1, 4, 6],
  [0, 1, 5, 4],
  [0, 2, 1, 3],
  [0, 2, 3, 3],
  [0, 3, 6, 3],
  [0, 4, 2, 2],
  [0, 4, 4, 2],
  [0, 5, 0, 1],
  [0, 6, 2, 1],
  [0, 6, 2, 6],
  [0, 6, 4, 0],
  [0, 6, 5, 5],
  [1, 0, 6, 2],
  [1, 1, 2, 1],
  [1, 1, 4, 1],
  [1, 2, 0, 0],
  [1, 2, 0, 5],
  [1, 3, 2, 0],
  [1, 3, 3, 5],
  [1, 3, 4, 0],
  [1, 3, 5, 5],
  [1, 4, 0, 6],
  [1, 4, 1, 4],
  [1, 5, 3, 4],
  [1, 5, 6, 3],
  [1, 6, 1, 3],
  [1, 6, 4, 2],
  [2, 0, 2, 6],
  [2, 0, 3, 4],
  [2, 0, 4, 6],
  [2, 0, 5, 4],
  [2, 1, 1, 3],
  [2, 2, 3, 3],
  [2, 2, 6, 2],
  [2, 3, 1, 2],
  [2, 4, 3, 2],
  [2, 4, 6, 1],
  [2, 5, 1, 1],
  [2, 5, 2, 6],
  [2, 5, 4, 0],
  [2, 5, 5, 5],
  [2, 6, 0, 5],
  [2, 6, 6, 0],
  [3, 0, 1, 1],
  [3, 1, 0, 5],
  [3, 1, 3, 1],
  [3, 1, 6, 0],
  [3, 2, 1, 0],
  [3, 2, 2, 5],
  [3, 2, 4, 6],
  [3, 2, 5, 4],
  [3, 3, 0, 4],
  [3, 3, 6, 6],
  [3, 4, 2, 4],
  [3, 4, 5, 3],
  [3, 5, 0, 3],
  [3, 6, 3, 2],
  [3, 6, 5, 2],
  [4, 0, 0, 3],
  [4, 1, 2, 3],
  [4, 1, 5, 2],
  [4, 2, 0, 2],
  [4, 3, 2, 2],
  [4, 3, 5, 1],
  [4, 4, 0, 1],
  [4, 4, 1, 6],
  [4, 4, 3, 0],
  [4, 4, 4, 5],
  [4, 5, 5, 0],
  [4, 5, 6, 5],
  [4, 6, 1, 6],
  [4, 6, 2, 4],
  [4, 6, 4, 4],
  [5, 0, 2, 1],
  [5, 0, 5, 0],
  [5, 0, 6, 5],
  [5, 1, 0, 0],
  [5, 1, 1, 5],
  [5, 1, 3, 6],
  [5, 1, 4, 4],
  [5, 2, 5, 6],
  [5, 2, 6, 4],
  [5, 3, 1, 4],
  [5, 3, 4, 3],
  [5, 4, 6, 3],
  [5, 5, 2, 2],
  [5, 5, 4, 2],
  [5, 6, 0, 1],
  [5, 6, 3, 6],
  [6, 0, 1, 3],
  [6, 0, 4, 2],
  [6, 1, 6, 2],
  [6, 2, 2, 1],
  [6, 2, 4, 1],
  [6, 3, 0, 1],
  [6, 3, 0, 6],
  [6, 3, 3, 5],
  [6, 4, 2, 0],
  [6, 4, 5, 0],
  [6, 4, 5, 5],
  [6, 5, 0, 6],
  [6, 5, 1, 4],
  [6, 5, 3, 4],
  [6, 6, 6, 3]
]

def p5Z7Point4OfRaw (l : List Nat) : Z7Point 4 :=
  fun i => ⟨l.getD i.val 0 % 7, Nat.mod_lt _ (by decide)⟩

/-- The 108 seed points as `Z7Point 4` values. -/
def p5D4List : List (Z7Point 4) :=
  p5D4Raw.map p5Z7Point4OfRaw

/-! ## Computable Bool checker and soundness -/

/-- Boolean test: `x` and `y` are equal or adjacent in every coordinate. -/
def p5Z7NearB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all fun i => decide (p5Cyc 7 (x i).val (y i).val < 2)

/-- Boolean test: ordered pair `(x,y)` is admissible
(non-confusable in both directions). -/
def p5Z7OKB (d : Nat) (x y : Z7Point d) : Bool :=
  !p5Z7NearB d x y && !p5Z7NearB d y x

/-- Recursive pairwise checker for a list of `Z_7^d` points. -/
def p5Z7PackingCheck (d : Nat) : List (Z7Point d) → Bool
  | [] => true
  | x :: xs => xs.all (fun y => p5Z7OKB d x y) && p5Z7PackingCheck d xs

theorem p5Z7NearB_eq_true {d : Nat} {x y : Z7Point d} :
    p5Z7NearB d x y = true ↔ p5Z7Conflict d x y := by
  unfold p5Z7NearB p5Z7Conflict
  rw [List.all_eq_true]
  constructor
  · intro h i
    exact of_decide_eq_true (h i (List.mem_finRange i))
  · intro h i _
    exact decide_eq_true (h i)

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  have h : (a + n - a) % n = 0 := by
    rw [Nat.add_comm a n, Nat.add_sub_cancel, Nat.mod_self]
  rw [h]
  exact Nat.zero_min n

theorem p5Z7Conflict_self (d : Nat) (x : Z7Point d) : p5Z7Conflict d x x := by
  intro i
  rw [p5Cyc_self]
  decide

theorem p5Z7OKB_not_conflict_left {d : Nat} {x y : Z7Point d}
    (h : p5Z7OKB d x y = true) : ¬ p5Z7Conflict d x y := by
  unfold p5Z7OKB at h
  rw [Bool.and_eq_true] at h
  obtain ⟨h1, _⟩ := h
  have hf : p5Z7NearB d x y = false := by
    cases hv : p5Z7NearB d x y
    · rfl
    · rw [hv] at h1
      cases h1
  intro hc
  have ht : p5Z7NearB d x y = true := (p5Z7NearB_eq_true).mpr hc
  rw [hf] at ht
  exact Bool.false_eq_true.mp ht

theorem p5Z7OKB_not_conflict_right {d : Nat} {x y : Z7Point d}
    (h : p5Z7OKB d x y = true) : ¬ p5Z7Conflict d y x := by
  unfold p5Z7OKB at h
  rw [Bool.and_eq_true] at h
  obtain ⟨_, h2⟩ := h
  have hf : p5Z7NearB d y x = false := by
    cases hv : p5Z7NearB d y x
    · rfl
    · rw [hv] at h2
      cases h2
  intro hc
  have ht : p5Z7NearB d y x = true := (p5Z7NearB_eq_true).mpr hc
  rw [hf] at ht
  exact Bool.false_eq_true.mp ht

theorem p5Z7OKB_ne {d : Nat} {x y : Z7Point d}
    (h : p5Z7OKB d x y = true) : x ≠ y := by
  intro hxy
  apply p5Z7OKB_not_conflict_left h
  rw [hxy]
  exact p5Z7Conflict_self d y

theorem p5Z7PackingCheck_sound (d : Nat) (S : List (Z7Point d))
    (h : p5Z7PackingCheck d S = true) : p5Z7Packing d S := by
  induction S with
  | nil =>
      constructor
      · exact List.nodup_nil
      · intro x hx
        cases hx
  | cons x xs ih =>
      unfold p5Z7PackingCheck at h
      rw [Bool.and_eq_true] at h
      obtain ⟨hall, hrec⟩ := h
      have hall' : ∀ y ∈ xs, p5Z7OKB d x y = true :=
        (List.all_eq_true).mp hall
      have ih' : p5Z7Packing d xs := ih hrec
      constructor
      · rw [List.nodup_cons]
        constructor
        · intro hxmem
          exact p5Z7OKB_ne (hall' x hxmem) rfl
        · exact ih'.1
      · intro a ha b hb hne
        rcases List.mem_cons.mp ha with rfl | ha'
        · rcases List.mem_cons.mp hb with rfl | hb'
          · exact absurd rfl hne
          · exact p5Z7OKB_not_conflict_left (hall' b hb')
        · rcases List.mem_cons.mp hb with rfl | hb'
          · exact p5Z7OKB_not_conflict_right (hall' a ha')
          · exact ih'.2 a ha' b hb' hne

/-! ## Kernel certification of the full 108-point seed -/

theorem p5D4Raw_length : p5D4Raw.length = 108 := by decide

theorem p5D4List_length : p5D4List.length = 108 := by
  unfold p5D4List
  rw [List.length_map, p5D4Raw_length]

/-- Kernel `decide` acceptance of the full 108-point data (46656 ordered
coordinate checks; pure kernel reduction only). -/
theorem p5D4Check_true : p5Z7PackingCheck 4 p5D4List = true := by decide

theorem p5D4List_packing : p5Z7Packing 4 p5D4List :=
  p5Z7PackingCheck_sound 4 p5D4List p5D4Check_true

/-- Direct conjunction form for the full seed witness. -/
theorem p5D4List_packing_and_length :
    p5Z7Packing 4 p5D4List ∧ p5D4List.length = 108 :=
  ⟨p5D4List_packing, p5D4List_length⟩

/-- Main theorem: there exists a `Z_7^4` packing of size 108. -/
theorem p5SeedD4_packing :
    ∃ S : List (Z7Point 4), p5Z7Packing 4 S ∧ S.length = 108 :=
  ⟨p5D4List, p5D4List_packing, p5D4List_length⟩

/-- Concatenate a `Z_7^d` point and a `Z_7^e` point into `Z_7^(d+e)`. -/
def p5Join {d e : Nat} (x : Z7Point d) (y : Z7Point e) : Z7Point (d + e) :=
  fun i =>
    if h : i.val < d then
      x ⟨i.val, h⟩
    else
      y ⟨i.val - d, by have hi := i.isLt; omega⟩

theorem p5Join_left {d e : Nat} (x : Z7Point d) (y : Z7Point e) (i : Fin d) :
    p5Join x y ⟨i.val, by omega⟩ = x i := by
  unfold p5Join
  have h : i.val < d := i.isLt
  rw [dif_pos h]

theorem p5Join_right {d e : Nat} (x : Z7Point d) (y : Z7Point e) (j : Fin e) :
    p5Join x y ⟨d + j.val, by omega⟩ = y j := by
  unfold p5Join
  have h : ¬ d + j.val < d := by omega
  rw [dif_neg h]
  have hv : d + j.val - d = j.val := by omega
  simp [hv]

theorem p5Join_inj {d e : Nat} {x1 x2 : Z7Point d} {y1 y2 : Z7Point e}
    (h : p5Join x1 y1 = p5Join x2 y2) : x1 = x2 ∧ y1 = y2 := by
  constructor
  · funext i
    have hi := congrFun h ⟨i.val, by omega⟩
    rw [p5Join_left x1 y1 i, p5Join_left x2 y2 i] at hi
    exact hi
  · funext j
    have hj := congrFun h ⟨d + j.val, by omega⟩
    rw [p5Join_right x1 y1 j, p5Join_right x2 y2 j] at hj
    exact hj

theorem p5Z7Conflict_join {d e : Nat} {x1 x2 : Z7Point d} {y1 y2 : Z7Point e}
    (h : p5Z7Conflict (d + e) (p5Join x1 y1) (p5Join x2 y2)) :
    p5Z7Conflict d x1 x2 ∧ p5Z7Conflict e y1 y2 := by
  constructor
  · intro i
    have hi := h ⟨i.val, by omega⟩
    rw [p5Join_left x1 y1 i, p5Join_left x2 y2 i] at hi
    exact hi
  · intro j
    have hj := h ⟨d + j.val, by omega⟩
    rw [p5Join_right x1 y1 j, p5Join_right x2 y2 j] at hj
    exact hj

/-- Cartesian product of two lists of points. -/
def p5Prod {d e : Nat} : List (Z7Point d) → List (Z7Point e) → List (Z7Point (d + e))
  | [], _ => []
  | x :: xs, T => T.map (fun y => p5Join x y) ++ p5Prod xs T

theorem p5Prod_length {d e : Nat} :
    ∀ (S : List (Z7Point d)) (T : List (Z7Point e)),
      (p5Prod S T).length = S.length * T.length
  | [], T => by simp [p5Prod]
  | x :: xs, T => by
      unfold p5Prod
      rw [List.length_append, List.length_map, p5Prod_length xs T,
        List.length_cons, Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem p5Join_mem_prod {d e : Nat} :
    ∀ (S : List (Z7Point d)) (T : List (Z7Point e)) (x : Z7Point d) (y : Z7Point e),
      x ∈ S → y ∈ T → p5Join x y ∈ p5Prod S T
  | [], _, _, _, hx, _ => by cases hx
  | a :: as, T, x, y, hx, hy => by
      unfold p5Prod
      rw [List.mem_append]
      rcases List.mem_cons.mp hx with rfl | hx'
      · left
        exact List.mem_map.mpr ⟨y, hy, rfl⟩
      · right
        exact p5Join_mem_prod as T x y hx' hy

theorem p5Mem_prod {d e : Nat} :
    ∀ (S : List (Z7Point d)) (T : List (Z7Point e)) (z : Z7Point (d + e)),
      z ∈ p5Prod S T ↔ ∃ x, x ∈ S ∧ ∃ y, y ∈ T ∧ p5Join x y = z
  | [], T, z => by
      constructor
      · intro h; cases h
      · intro h
        obtain ⟨x, hx, _⟩ := h
        cases hx
  | a :: as, T, z => by
      unfold p5Prod
      rw [List.mem_append, List.mem_map]
      constructor
      · intro h
        rcases h with ⟨y, hy, hjoin⟩ | hrest
        · exact ⟨a, List.mem_cons.mpr (Or.inl rfl), y, hy, hjoin⟩
        · obtain ⟨x, hx, y, hy, hj⟩ := (p5Mem_prod as T z).mp hrest
          exact ⟨x, List.mem_cons.mpr (Or.inr hx), y, hy, hj⟩
      · intro h
        obtain ⟨x, hx, y, hy, hjoin⟩ := h
        rcases List.mem_cons.mp hx with rfl | hx'
        · left
          exact ⟨y, hy, hjoin⟩
        · right
          exact (p5Mem_prod as T z).mpr ⟨x, hx', y, hy, hjoin⟩

theorem p5Prod_nodup {d e : Nat} :
    ∀ (S : List (Z7Point d)) (T : List (Z7Point e)),
      S.Nodup → T.Nodup → (p5Prod S T).Nodup
  | [], T, _, _ => by simp [p5Prod]
  | a :: as, T, hS, hT => by
      unfold p5Prod
      rw [List.nodup_append]
      have hS' : as.Nodup := (List.nodup_cons.mp hS).2
      have ha' : a ∉ as := (List.nodup_cons.mp hS).1
      refine ⟨?_, p5Prod_nodup as T hS' hT, ?_⟩
      · rw [List.Nodup, List.pairwise_map]
        exact List.Pairwise.imp (fun {y1 y2} hne heq => hne (p5Join_inj heq).2) hT
      · intro z1 hz1 z2 hz2 heq
        obtain ⟨y1, hy1, h1⟩ := List.mem_map.mp hz1
        obtain ⟨x2, hx2, y2, hy2, h2⟩ := (p5Mem_prod as T z2).mp hz2
        have hjoin : p5Join a y1 = p5Join x2 y2 := h1.trans (heq.trans h2.symm)
        have hax : a = x2 := (p5Join_inj hjoin).1
        rw [← hax] at hx2
        exact ha' hx2

theorem p5Prod_packing {d e : Nat} {S : List (Z7Point d)} {T : List (Z7Point e)}
    (hS : p5Z7Packing d S) (hT : p5Z7Packing e T) :
    p5Z7Packing (d + e) (p5Prod S T) := by
  constructor
  · exact p5Prod_nodup S T hS.1 hT.1
  · intro z1 hz1 z2 hz2 hne hconf
    obtain ⟨x1, hx1, y1, hy1, hz1'⟩ := (p5Mem_prod S T z1).mp hz1
    obtain ⟨x2, hx2, y2, hy2, hz2'⟩ := (p5Mem_prod S T z2).mp hz2
    subst z1
    subst z2
    have hc := p5Z7Conflict_join hconf
    have hcx : p5Z7Conflict d x1 x2 := hc.1
    have hcy : p5Z7Conflict e y1 y2 := hc.2
    by_cases hx : x1 = x2
    · by_cases hy : y1 = y2
      · apply hne
        rw [hx, hy]
      · exact hT.2 y1 hy1 y2 hy2 hy hcy
    · exact hS.2 x1 hx1 x2 hx2 hx hcx

theorem p5Pow_packing_generic (M d : Nat) (seed : List (Z7Point d))
    (hseed : p5Z7Packing d seed) (hlen : seed.length = M) :
    ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k := by
  intro k
  induction k with
  | zero =>
      refine ⟨[fun i => Fin.elim0 i], ?_, ?_⟩
      · constructor
        · exact List.nodup_cons.mpr ⟨by simp, List.nodup_nil⟩
        · intro x hx y hy hne
          rcases List.mem_cons.mp hx with rfl | hx
          · rcases List.mem_cons.mp hy with rfl | hy
            · exact absurd rfl hne
            · cases hy
          · cases hx
      · rfl
  | succ k ih =>
      obtain ⟨S, hS, hlenS⟩ := ih
      refine ⟨p5Prod S seed, ?_, ?_⟩
      · exact p5Prod_packing hS hseed
      · rw [p5Prod_length, hlenS, hlen, Nat.pow_succ]

/-! ## Stretch: power/product lemma and `ThetaGe 108 4` -/

/-- Any single packing of size `M` in dimension `d` yields packings of size
`M^k` in dimension `d*k` by Cartesian products. -/
theorem p5D4_thetaGe : ThetaGe 108 4 :=
  p5Pow_packing_generic 108 4 p5D4List p5D4List_packing p5D4List_length

end Pod5

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Z7Conflict_self
#print axioms Pod5.p5Z7NearB_eq_true
#print axioms Pod5.p5Z7OKB_not_conflict_left
#print axioms Pod5.p5Z7OKB_not_conflict_right
#print axioms Pod5.p5Z7OKB_ne
#print axioms Pod5.p5Z7PackingCheck_sound
#print axioms Pod5.p5D4Raw_length
#print axioms Pod5.p5D4List_length
#print axioms Pod5.p5D4Check_true
#print axioms Pod5.p5D4List_packing
#print axioms Pod5.p5D4List_packing_and_length
#print axioms Pod5.p5SeedD4_packing
#print axioms Pod5.p5Join_left
#print axioms Pod5.p5Join_right
#print axioms Pod5.p5Join_inj
#print axioms Pod5.p5Z7Conflict_join
#print axioms Pod5.p5Prod_length
#print axioms Pod5.p5Join_mem_prod
#print axioms Pod5.p5Mem_prod
#print axioms Pod5.p5Prod_nodup
#print axioms Pod5.p5Prod_packing
#print axioms Pod5.p5Pow_packing_generic
#print axioms Pod5.p5D4_thetaGe
