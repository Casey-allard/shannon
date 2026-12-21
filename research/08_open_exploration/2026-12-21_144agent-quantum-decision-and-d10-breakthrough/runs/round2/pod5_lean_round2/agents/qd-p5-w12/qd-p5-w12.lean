import Init
import Init.Omega

/-!
# `qd-p5-w12` — cyclic boundary and bucket-pair coverage library for `Z_7^d`

Standalone `Init`/`Init.Omega` Lean 4.32.2 development for the Pod-5
spatial-bucket independence checkers.

It provides:

* the cyclic distance `cyc a b = min |a-b| (7-|a-b|)` on `Fin 7`, its
  adjacency characterisation `cyc a b < 2`, symmetry and vanishing;
* the coordinatewise `Close` relation on `Point d = Fin d -> Fin 7` and the
  distinct-pair `Conflict` relation (`p ≠ q` and `Close p q`), with symmetry
  and irreflexivity of `Conflict`;
* prefix/bucket keys `Key k = Fin k -> Fin 7`, prefix projection `prefix`,
  and the theorem that a gap of at least 2 in one prefix coordinate rules out
  conflict;
* the canonical one-coordinate unordered bucket-pair list `cycBucketPairs`
  (seven diagonals plus seven cycle edges, including the wrap-around `(0,6)`),
  with membership, nodup and exact-cover lemmas;
* the structural canonical enumeration `candidateBucketPairs` of unordered
  cyclically-close bucket pairs drawn from a list `ks` of nonempty bucket
  keys, with soundness, completeness, nodup and exactly-once theorems;
* list membership/nodup helpers and small concrete `decide` sanity examples.
-/

namespace Pod5

/-! ## Cyclic distance on `Z/7` -/

/-- Absolute difference of two natural numbers. -/
def absDiff (a b : Nat) : Nat :=
  if a ≤ b then b - a else a - b

/-- Cyclic distance on `Z/7` for canonical representatives `a b : Fin 7`:
`min |a-b| (7-|a-b|)`. -/
def cyc (a b : Fin 7) : Nat :=
  let d := absDiff a.val b.val
  min d (7 - d)

/-- Prior-round `p5Cyc` modular notation, bridged to `cyc` below. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Points of `Z_7^d`. -/
abbrev Point (d : Nat) := Fin d → Fin 7

/-- Prefix/bucket keys in `Z_7^k`. -/
abbrev Key (k : Nat) := Fin k → Fin 7

theorem cyc_eq_p5Cyc (a b : Fin 7) : cyc a b = p5Cyc 7 a.val b.val := by
  revert a b
  decide

theorem cyc_self (a : Fin 7) : cyc a a = 0 := by
  revert a
  decide

theorem cyc_symm (a b : Fin 7) : cyc a b = cyc b a := by
  revert a b
  decide

/-- On `Fin 7`, `cyc a b < 2` holds iff the coordinates are equal or differ by
`+1` or `-1` modulo 7. -/
theorem cyc_lt_two_iff (a b : Fin 7) :
    cyc a b < 2 ↔
      a = b ∨ b.val = (a.val + 1) % 7 ∨ a.val = (b.val + 1) % 7 := by
  revert a b
  decide

theorem cyc_lt_two_iff_eq_or_one (a b : Fin 7) :
    cyc a b < 2 ↔ a = b ∨ cyc a b = 1 := by
  revert a b
  decide

theorem cyc_eq_zero_iff (a b : Fin 7) : cyc a b = 0 ↔ a = b := by
  revert a b
  decide

theorem cyc_eq_one_iff_adj (a b : Fin 7) :
    cyc a b = 1 ↔
      b.val = (a.val + 1) % 7 ∨ a.val = (b.val + 1) % 7 := by
  revert a b
  decide

theorem cyc_le_three (a b : Fin 7) : cyc a b ≤ 3 := by
  revert a b
  decide

/-- Fast Boolean cyclic-adjacency test: raw difference at most 1 or equal to 6.
It avoids modular arithmetic in the kernel and is proved equivalent to
`cyc a b < 2`. -/
def cycCloseB (a b : Fin 7) : Bool :=
  let d := absDiff a.val b.val
  decide (d ≤ 1) || decide (d = 6)

theorem cycCloseB_iff (a b : Fin 7) :
    cycCloseB a b = true ↔ cyc a b < 2 := by
  revert a b
  decide

theorem cycCloseB_self (a : Fin 7) : cycCloseB a a = true :=
  (cycCloseB_iff a a).mpr (by rw [cyc_self]; decide)

theorem cycCloseB_symm (a b : Fin 7) :
    cycCloseB a b = cycCloseB b a := by
  revert a b
  decide

/-! ## Coordinatewise closeness and distinct-pair conflict -/

/-- Coordinatewise closure: two `Z_7^d` points have cyclic distance below 2 in
every coordinate.  (This closed relation is reflexive; `Conflict` below adds
distinctness and is the irreflexive relation on unordered pairs.) -/
def Close {d : Nat} (p q : Point d) : Prop :=
  ∀ i : Fin d, cyc (p i) (q i) < 2

/-- Conflict of two distinct points: they differ and are coordinatewise close. -/
def Conflict {d : Nat} (p q : Point d) : Prop :=
  p ≠ q ∧ Close p q

theorem close_refl {d : Nat} (p : Point d) : Close p p := by
  intro i
  rw [cyc_self]
  decide

theorem close_symm {d : Nat} {p q : Point d} : Close p q ↔ Close q p := by
  constructor
  · intro h i
    rw [cyc_symm]
    exact h i
  · intro h i
    rw [cyc_symm]
    exact h i

theorem conflict_symm {d : Nat} {p q : Point d} :
    Conflict p q ↔ Conflict q p := by
  constructor
  · rintro ⟨hne, hc⟩
    exact ⟨fun h => hne h.symm, close_symm.mp hc⟩
  · rintro ⟨hne, hc⟩
    exact ⟨fun h => hne h.symm, close_symm.mp hc⟩

theorem conflict_irrefl {d : Nat} (p : Point d) : ¬ Conflict p p :=
  fun h => h.1 rfl

theorem conflict_distinct {d : Nat} {p q : Point d} (h : Conflict p q) : p ≠ q :=
  h.1

theorem conflict_close {d : Nat} {p q : Point d} (h : Conflict p q) : Close p q :=
  h.2

theorem not_conflict_of_not_close {d : Nat} {p q : Point d}
    (h : ¬ Close p q) : ¬ Conflict p q :=
  fun hc => h hc.2

theorem not_conflict_of_eq {d : Nat} {p q : Point d} (h : p = q) :
    ¬ Conflict p q := by
  intro hc
  exact hc.1 h

/-- Fast Boolean point-closeness test using `cycCloseB` and `List.finRange`. -/
def closeB {d : Nat} (p q : Point d) : Bool :=
  (List.finRange d).all (fun i => cycCloseB (p i) (q i))

theorem closeB_iff {d : Nat} (p q : Point d) :
    closeB p q = true ↔ Close p q := by
  unfold closeB Close
  rw [List.all_eq_true]
  constructor
  · intro h i
    exact (cycCloseB_iff (p i) (q i)).mp (h i (List.mem_finRange i))
  · intro h i _
    exact (cycCloseB_iff (p i) (q i)).mpr (h i)

theorem closeB_self {d : Nat} (p : Point d) : closeB p p = true :=
  (closeB_iff p p).mpr (close_refl p)

theorem closeB_symm {d : Nat} (p q : Point d) :
    closeB p q = closeB q p := by
  apply Bool.eq_iff_iff.mpr
  rw [closeB_iff, closeB_iff, close_symm]

/-! ## Prefix keys and the gap theorem -/

/-- Coordinatewise cyclic closeness of `Z_7^k` bucket keys. -/
def keyClose {k : Nat} (u v : Key k) : Prop :=
  ∀ i : Fin k, cyc (u i) (v i) < 2

/-- Boolean coordinatewise key closeness with no modular arithmetic in the
coordinate test. -/
def keyCloseB {k : Nat} (u v : Key k) : Bool :=
  (List.finRange k).all (fun i => cycCloseB (u i) (v i))

theorem keyCloseB_iff {k : Nat} (u v : Key k) :
    keyCloseB u v = true ↔ keyClose u v := by
  unfold keyCloseB keyClose
  rw [List.all_eq_true]
  constructor
  · intro h i
    exact (cycCloseB_iff (u i) (v i)).mp (h i (List.mem_finRange i))
  · intro h i _
    exact (cycCloseB_iff (u i) (v i)).mpr (h i)

theorem keyClose_refl {k : Nat} (u : Key k) : keyClose u u := by
  intro i
  rw [cyc_self]
  decide

theorem keyClose_symm {k : Nat} {u v : Key k} : keyClose u v ↔ keyClose v u := by
  constructor
  · intro h i
    rw [cyc_symm]
    exact h i
  · intro h i
    rw [cyc_symm]
    exact h i

/-- The prefix key consisting of the first `k` coordinates of a point. -/
def prefKey {d k : Nat} (hk : k ≤ d) (p : Point d) : Key k :=
  fun i => p ⟨i.val, Nat.lt_of_lt_of_le i.isLt hk⟩

theorem close_imp_prefix_keyClose {d k : Nat} (hk : k ≤ d) {p q : Point d}
    (h : Close p q) : keyClose (prefKey hk p) (prefKey hk q) := by
  intro i
  exact h ⟨i.val, Nat.lt_of_lt_of_le i.isLt hk⟩

/-- If two keys differ by at least 2 in some coordinate, they are not
cyclically close. -/
theorem not_keyClose_of_gap {k : Nat} {u v : Key k} {i : Fin k}
    (h : 2 ≤ cyc (u i) (v i)) : ¬ keyClose u v :=
  fun hc => Nat.not_le_of_lt (hc i) h

/-- If some coordinate of the prefix keys is at cyclic distance at least 2, the
two points cannot conflict. -/
theorem not_close_of_prefix_gap {d k : Nat} (hk : k ≤ d) {p q : Point d}
    (i : Fin k) (h : 2 ≤ cyc ((prefKey hk p) i) ((prefKey hk q) i)) :
    ¬ Close p q :=
  fun hc => not_keyClose_of_gap h (close_imp_prefix_keyClose hk hc)

theorem conflict_imp_prefix_keyClose {d k : Nat} (hk : k ≤ d) {p q : Point d}
    (h : Conflict p q) : keyClose (prefKey hk p) (prefKey hk q) :=
  close_imp_prefix_keyClose hk h.2

/-! ## One-coordinate canonical bucket pairs (including the wrap `(0,6)`) -/

/-- Canonical ordered representative of an unordered pair of `Z/7` bucket
coordinates: sort the two representatives numerically. -/
def canonPair (a b : Fin 7) : Fin 7 × Fin 7 :=
  if a.val ≤ b.val then (a, b) else (b, a)

/-- The fourteen unordered same/adjacent bucket pairs in `Z/7`, one per pair:
seven diagonal pairs and the seven edges of the 7-cycle, with the wrap-around
edge represented as `(0,6)`. -/
def cycBucketPairs : List (Fin 7 × Fin 7) :=
  [(0,0), (1,1), (2,2), (3,3), (4,4), (5,5), (6,6),
   (0,1), (1,2), (2,3), (3,4), (4,5), (5,6), (0,6)]

theorem cycBucketPairs_length : cycBucketPairs.length = 14 := rfl

theorem cycBucketPairs_nodup : cycBucketPairs.Nodup := by decide

/-- Membership in `cycBucketPairs` is exactly being a numerically sorted
coordinate pair at cyclic distance below 2. -/
theorem mem_cycBucketPairs_iff (a b : Fin 7) :
    (a, b) ∈ cycBucketPairs ↔ a.val ≤ b.val ∧ cyc a b < 2 := by
  revert a b
  decide

/-- Every cyclically-close unordered coordinate pair has exactly one
representative in `cycBucketPairs`, namely `canonPair a b`. -/
theorem canonPair_mem_cycBucketPairs {a b : Fin 7} (h : cyc a b < 2) :
    canonPair a b ∈ cycBucketPairs := by
  revert a b
  decide

theorem cycBucketPairs_cover {a b : Fin 7} (h : cyc a b < 2) :
    (a, b) ∈ cycBucketPairs ∨ (b, a) ∈ cycBucketPairs := by
  revert a b
  decide

theorem mem_cycBucketPairs_eq_canonPair {a b x y : Fin 7}
    (hxy : (x, y) ∈ cycBucketPairs)
    (hrep : (x = a ∧ y = b) ∨ (x = b ∧ y = a)) :
    (x, y) = canonPair a b := by
  revert a b x y
  decide

/-- The wrap-around edge `{0,6}` is present exactly once (as `(0,6)`). -/
theorem mem_cycBucketPairs_wrap :
    ((0 : Fin 7), 6) ∈ cycBucketPairs ∧
    ((6 : Fin 7), 0) ∉ cycBucketPairs := by
  decide

/-! ## List support lemmas for enumeration -/

theorem mem_of_mem_filter {α : Type} {p : α → Bool} {l : List α} {x : α}
    (h : x ∈ l.filter p) : x ∈ l :=
  (List.mem_filter.mp h).1

theorem filter_mem_iff {α : Type} {p : α → Bool} {l : List α} {x : α} :
    x ∈ l.filter p ↔ x ∈ l ∧ p x = true :=
  List.mem_filter

theorem nodup_filter {α : Type} {p : α → Bool} {l : List α}
    (h : l.Nodup) : (l.filter p).Nodup :=
  List.Pairwise.sublist List.filter_sublist h

theorem nodup_map_pair_left {α : Type} {u : α} {l : List α}
    (h : l.Nodup) : (l.map (fun v => (u, v))).Nodup := by
  apply List.Pairwise.map (fun v => (u, v)) ?_ h
  intro a b hne hpair
  exact hne (congrArg Prod.snd hpair)

theorem mem_append_of_mem_left {α : Type} {l₁ l₂ : List α} {x : α}
    (h : x ∈ l₁) : x ∈ l₁ ++ l₂ :=
  List.mem_append.mpr (Or.inl h)

theorem mem_append_of_mem_right {α : Type} {l₁ l₂ : List α} {x : α}
    (h : x ∈ l₂) : x ∈ l₁ ++ l₂ :=
  List.mem_append.mpr (Or.inr h)

/-! ## General prefix-key canonical bucket-pair enumeration -/

/-- Structural enumeration of unordered cyclically-close bucket pairs from a
list `ks` of bucket keys.  At each head `u`, the pairs `(u,v)` for all
`keyClose` keys `v` in the suffix `u :: rest` are emitted, then the tail is
processed recursively.  For a duplicate-free `ks`, every unordered close pair
(including diagonals) is emitted exactly once; the earlier key is the first
component. -/
def candidateBucketPairs {k : Nat} : List (Key k) → List (Key k × Key k)
  | [] => []
  | u :: rest =>
      ((u :: rest).filter (fun v => keyCloseB u v)).map (fun v => (u, v)) ++
        candidateBucketPairs rest

theorem candidateBucketPairs_nil {k : Nat} :
    candidateBucketPairs ([] : List (Key k)) = [] := rfl

theorem candidateBucketPairs_cons {k : Nat} (u : Key k) (rest : List (Key k)) :
    candidateBucketPairs (u :: rest) =
      ((u :: rest).filter (fun v => keyCloseB u v)).map (fun v => (u, v)) ++
        candidateBucketPairs rest := rfl

theorem mem_candidateBucketPairs_head {k : Nat} {u v : Key k}
    {rest : List (Key k)} (hv : v ∈ u :: rest) (hc : keyCloseB u v = true) :
    (u, v) ∈ candidateBucketPairs (u :: rest) := by
  rw [candidateBucketPairs_cons, List.mem_append]
  left
  rw [List.mem_map]
  exact ⟨v, List.mem_filter.mpr ⟨hv, hc⟩, rfl⟩

theorem mem_candidateBucketPairs_tail {k : Nat} {w : Key k}
    {rest : List (Key k)} {a b : Key k}
    (h : (a, b) ∈ candidateBucketPairs rest) :
    (a, b) ∈ candidateBucketPairs (w :: rest) := by
  rw [candidateBucketPairs_cons, List.mem_append]
  exact Or.inr h

/-- Soundness: every enumerated candidate pair is cyclically close. -/
theorem mem_candidateBucketPairs_keyClose {k : Nat} {ks : List (Key k)}
    {u v : Key k} (h : (u, v) ∈ candidateBucketPairs ks) : keyClose u v := by
  induction ks with
  | nil => simp [candidateBucketPairs] at h
  | cons w ws ih =>
      rw [candidateBucketPairs_cons, List.mem_append] at h
      rcases h with h | h
      · rw [List.mem_map] at h
        obtain ⟨z, hz, hpair⟩ := h
        rw [List.mem_filter] at hz
        cases hpair
        exact (keyCloseB_iff u v).mp hz.2
      · exact ih h

/-- Both keys of an enumerated candidate pair occur in the source key list. -/
theorem mem_candidateBucketPairs_mem {k : Nat} {ks : List (Key k)}
    {u v : Key k} (h : (u, v) ∈ candidateBucketPairs ks) :
    u ∈ ks ∧ v ∈ ks := by
  induction ks with
  | nil => simp [candidateBucketPairs] at h
  | cons w ws ih =>
      rw [candidateBucketPairs_cons, List.mem_append] at h
      rcases h with h | h
      · rw [List.mem_map] at h
        obtain ⟨z, hz, hpair⟩ := h
        rw [List.mem_filter] at hz
        cases hpair
        exact ⟨List.mem_cons.mpr (Or.inl rfl), hz.1⟩
      · have hm := ih h
        exact ⟨List.mem_cons.mpr (Or.inr hm.1),
          List.mem_cons.mpr (Or.inr hm.2)⟩

/-- Completeness (at-least-one orientation): if two keys both occur in `ks`
and are cyclically close, at least one of `(u,v)` and `(v,u)` is enumerated. -/
theorem mem_candidateBucketPairs_of_mem_keyClose {k : Nat} {ks : List (Key k)}
    {u v : Key k} (hu : u ∈ ks) (hv : v ∈ ks) (hc : keyClose u v) :
    (u, v) ∈ candidateBucketPairs ks ∨ (v, u) ∈ candidateBucketPairs ks := by
  induction ks with
  | nil => cases hu
  | cons w ws ih =>
      rcases List.mem_cons.mp hu with huw | huws
      · cases huw
        exact Or.inl (mem_candidateBucketPairs_head hv ((keyCloseB_iff u v).mpr hc))
      · rcases List.mem_cons.mp hv with hvw | hvws
        · cases hvw
          have hcw : keyClose v u := keyClose_symm.mp hc
          exact Or.inr (mem_candidateBucketPairs_head
            (List.mem_cons.mpr (Or.inr huws)) ((keyCloseB_iff v u).mpr hcw))
        · rcases ih huws hvws with h | h
          · exact Or.inl (mem_candidateBucketPairs_tail h)
          · exact Or.inr (mem_candidateBucketPairs_tail h)

/-! ### Strict precedence in a list and exact-once characterisation -/

/-- `Precedes u v l` means that some occurrence of `u` in `l` has a later
occurrence of `v` in its tail. -/
def Precedes {α : Type} (u v : α) : List α → Prop
  | [] => False
  | w :: ws => (w = u ∧ v ∈ ws) ∨ (w ≠ u ∧ Precedes u v ws)

theorem mem_of_precedes_left {α : Type} {u v : α} {l : List α}
    (h : Precedes u v l) : u ∈ l := by
  induction l with
  | nil => cases h
  | cons w ws ih =>
      rcases h with ⟨rfl, _⟩ | ⟨_, hrec⟩
      · exact List.mem_cons.mpr (Or.inl rfl)
      · exact List.mem_cons.mpr (Or.inr (ih hrec))

theorem mem_of_precedes_right {α : Type} {u v : α} {l : List α}
    (h : Precedes u v l) : v ∈ l := by
  induction l with
  | nil => cases h
  | cons w ws ih =>
      rcases h with ⟨_, hv⟩ | ⟨_, hrec⟩
      · exact List.mem_cons.mpr (Or.inr hv)
      · exact List.mem_cons.mpr (Or.inr (ih hrec))

/-- Exact membership characterisation of the structural enumeration. -/
theorem mem_candidateBucketPairs_iff {k : Nat} {ks : List (Key k)}
    (u v : Key k) :
    (u, v) ∈ candidateBucketPairs ks ↔
      keyClose u v ∧ ((u = v ∧ u ∈ ks) ∨ Precedes u v ks) := by
  induction ks with
  | nil =>
      constructor
      · intro h
        simp [candidateBucketPairs] at h
      · intro h
        rcases h with ⟨_, hcase⟩
        rcases hcase with ⟨_, hu⟩ | hpre
        · cases hu
        · cases hpre
  | cons w ws ih =>
      constructor
      · intro h
        rw [candidateBucketPairs_cons, List.mem_append] at h
        rcases h with hhead | htail
        · rw [List.mem_map] at hhead
          obtain ⟨z, hz, hpair⟩ := hhead
          rw [List.mem_filter] at hz
          cases hpair
          refine ⟨(keyCloseB_iff u v).mp hz.2, ?_⟩
          rcases List.mem_cons.mp hz.1 with hvu | hvws
          · exact Or.inl ⟨hvu.symm, List.mem_cons.mpr (Or.inl rfl)⟩
          · exact Or.inr (Or.inl ⟨rfl, hvws⟩)
        · rw [ih] at htail
          refine ⟨htail.1, ?_⟩
          rcases htail.2 with ⟨huv, huws⟩ | hpre
          · exact Or.inl ⟨huv, List.mem_cons.mpr (Or.inr huws)⟩
          · by_cases hwu : w = u
            · exact Or.inr (Or.inl ⟨hwu, mem_of_precedes_right hpre⟩)
            · exact Or.inr (Or.inr ⟨hwu, hpre⟩)
      · intro h
        rcases h with ⟨hc, hcase⟩
        rcases hcase with ⟨huv, hu⟩ | hpre
        · rcases List.mem_cons.mp hu with huw | huws
          · have hvw : v = w := huv.symm.trans huw
            have hmem : (w, w) ∈ candidateBucketPairs (w :: ws) :=
              mem_candidateBucketPairs_head (List.mem_cons.mpr (Or.inl rfl))
                ((keyCloseB_iff w w).mpr (keyClose_refl w))
            rw [huw, hvw]
            exact hmem
          · apply mem_candidateBucketPairs_tail
            rw [ih]
            exact ⟨hc, Or.inl ⟨huv, huws⟩⟩
        · simp only [Precedes] at hpre
          rcases hpre with ⟨hwu, hvws⟩ | ⟨hnwu, hprews⟩
          · have hcwv : keyClose w v := hwu.symm ▸ hc
            rw [← hwu]
            exact mem_candidateBucketPairs_head
              (List.mem_cons.mpr (Or.inr hvws)) ((keyCloseB_iff w v).mpr hcwv)
          · apply mem_candidateBucketPairs_tail
            rw [ih]
            exact ⟨hc, Or.inr hprews⟩

/-- In a duplicate-free list, no two distinct keys can each strictly precede
the other. -/
theorem not_precedes_both_of_nodup {α : Type} {l : List α} (h : l.Nodup)
    {u v : α} (huv : u ≠ v) : ¬ (Precedes u v l ∧ Precedes v u l) := by
  induction l with
  | nil => intro hcon; exact hcon.1
  | cons w ws ih =>
      rw [List.nodup_cons] at h
      obtain ⟨hw_notin, hws⟩ := h
      intro hcon
      rcases hcon with ⟨hp1, hp2⟩
      simp only [Precedes] at hp1 hp2
      rcases hp1 with ⟨hwu, hvws⟩ | ⟨hwu_ne, hrec1⟩
      · rcases hp2 with ⟨hwv, huws⟩ | ⟨hwv_ne, hrec2⟩
        · exact huv (hwu.symm.trans hwv)
        · exact hw_notin (hwu ▸ mem_of_precedes_right hrec2)
      · rcases hp2 with ⟨hwv, huws⟩ | ⟨hwv_ne, hrec2⟩
        · have hvws' : v ∈ ws := mem_of_precedes_right hrec1
          rw [← hwv] at hvws'
          exact hw_notin hvws'
        · exact ih hws ⟨hrec1, hrec2⟩

/-- Exact-once coverage for unordered close bucket pairs drawn from a
duplicate-free key list: if `u` and `v` both occur and are cyclically close,
then either they are the same key and `(u,u)` is enumerated, or they are
distinct and exactly one of the two orientations is enumerated. -/
theorem candidateBucketPairs_exactly_one {k : Nat} {ks : List (Key k)}
    (hks : ks.Nodup) {u v : Key k} (hu : u ∈ ks) (hv : v ∈ ks)
    (hc : keyClose u v) :
    (u = v ∧ (u, v) ∈ candidateBucketPairs ks) ∨
    (u ≠ v ∧
      (((u, v) ∈ candidateBucketPairs ks ∧ (v, u) ∉ candidateBucketPairs ks) ∨
       ((v, u) ∈ candidateBucketPairs ks ∧ (u, v) ∉ candidateBucketPairs ks))) := by
  by_cases huv : u = v
  · subst huv
    left
    refine ⟨rfl, ?_⟩
    rw [mem_candidateBucketPairs_iff]
    exact ⟨hc, Or.inl ⟨rfl, hu⟩⟩
  · right
    refine ⟨huv, ?_⟩
    rcases mem_candidateBucketPairs_of_mem_keyClose hu hv hc with h | h
    · left
      refine ⟨h, ?_⟩
      intro hvu
      rw [mem_candidateBucketPairs_iff] at h hvu
      rcases h.2 with ⟨heq, _⟩ | hpre
      · exact huv heq
      · rcases hvu.2 with ⟨heq, _⟩ | hpre2
        · exact huv heq.symm
        · exact not_precedes_both_of_nodup hks huv ⟨hpre, hpre2⟩
    · right
      refine ⟨h, ?_⟩
      intro huv_mem
      rw [mem_candidateBucketPairs_iff] at huv_mem h
      rcases huv_mem.2 with ⟨heq, _⟩ | hpre
      · exact huv heq
      · rcases h.2 with ⟨heq, _⟩ | hpre2
        · exact huv heq.symm
        · exact not_precedes_both_of_nodup hks huv ⟨hpre, hpre2⟩

/-- The candidate bucket-pair enumeration of a duplicate-free key list is
duplicate-free. -/
theorem candidateBucketPairs_nodup {k : Nat} {ks : List (Key k)}
    (hks : ks.Nodup) : (candidateBucketPairs ks).Nodup := by
  induction ks with
  | nil => exact List.Pairwise.nil
  | cons w ws ih =>
      rw [candidateBucketPairs_cons, List.nodup_append]
      obtain ⟨hw_notin, hws⟩ := List.nodup_cons.mp hks
      refine ⟨?_, ih hws, ?_⟩
      · exact nodup_map_pair_left (nodup_filter hks)
      · intro a ha b hb
        rw [List.mem_map] at ha
        obtain ⟨v, hv, rfl⟩ := ha
        intro hab
        have hbw : b.1 ∈ ws := (mem_candidateBucketPairs_mem hb).1
        have hu_eq : w = b.1 := congrArg Prod.fst hab
        exact hw_notin (hu_eq ▸ hbw)

/-! ## Coverage of conflicting point pairs by candidate bucket pairs -/

/-- Any conflicting pair of `Z_7^d` points whose prefix keys both occur in the
bucket-key list `ks` is covered by at least one enumerated candidate bucket
pair.  This is the soundness bridge used by prefix-bucket checkers. -/
theorem conflict_imp_candidateBucketPairs_mem {d k : Nat} (hk : k ≤ d)
    {ks : List (Key k)} {p q : Point d}
    (hp : prefKey hk p ∈ ks) (hq : prefKey hk q ∈ ks)
    (hc : Conflict p q) :
    (prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks ∨
    (prefKey hk q, prefKey hk p) ∈ candidateBucketPairs ks :=
  mem_candidateBucketPairs_of_mem_keyClose hp hq
    (conflict_imp_prefix_keyClose hk hc)

/-- Exact-once coverage for conflicting point pairs when `ks` is duplicate
free: either the two prefix keys are equal and the diagonal pair is
enumerated, or they are distinct and exactly one orientation is enumerated. -/
theorem conflict_imp_candidateBucketPairs_exactly_one {d k : Nat} (hk : k ≤ d)
    {ks : List (Key k)} (hks : ks.Nodup) {p q : Point d}
    (hp : prefKey hk p ∈ ks) (hq : prefKey hk q ∈ ks)
    (hc : Conflict p q) :
    (prefKey hk p = prefKey hk q ∧
        (prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks) ∨
    (prefKey hk p ≠ prefKey hk q ∧
      (((prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks ∧
         (prefKey hk q, prefKey hk p) ∉ candidateBucketPairs ks) ∨
       ((prefKey hk q, prefKey hk p) ∈ candidateBucketPairs ks ∧
         (prefKey hk p, prefKey hk q) ∉ candidateBucketPairs ks))) :=
  candidateBucketPairs_exactly_one hks hp hq (conflict_imp_prefix_keyClose hk hc)

/-- If two prefix keys have a coordinate gap of at least 2, the corresponding
points are not conflicting. -/
theorem not_conflict_of_prefix_gap {d k : Nat} (hk : k ≤ d) {p q : Point d}
    (i : Fin k) (h : 2 ≤ cyc ((prefKey hk p) i) ((prefKey hk q) i)) :
    ¬ Conflict p q :=
  fun hc => not_close_of_prefix_gap hk i h hc.2

/-- Every conflicting pair of points has cyclic distance below 2 in every
prefix coordinate. -/
theorem conflict_prefix_coord_lt_two {d k : Nat} (hk : k ≤ d) {p q : Point d}
    (hc : Conflict p q) (i : Fin k) :
    cyc ((prefKey hk p) i) ((prefKey hk q) i) < 2 :=
  conflict_imp_prefix_keyClose hk hc i

/-- The unique canonical representative statement for the one-coordinate
bucket-pair list: every close unordered pair has its sorted representative in
`cycBucketPairs`, and any listed pair containing the two keys equals it. -/
theorem cycBucketPairs_covers_uniquely {a b : Fin 7} (h : cyc a b < 2) :
    canonPair a b ∈ cycBucketPairs ∧
    (∀ x y : Fin 7, (x, y) ∈ cycBucketPairs →
      ((x = a ∧ y = b) ∨ (x = b ∧ y = a)) → (x, y) = canonPair a b) :=
  ⟨canonPair_mem_cycBucketPairs h,
    fun _ _ hxy hrep => mem_cycBucketPairs_eq_canonPair hxy hrep⟩

/-! ## Concrete `decide` sanity examples -/

/-- One-coordinate key. -/
def key1 (a : Fin 7) : Key 1 := fun _ => a

/-- Two-coordinate key with coordinates `(a,b)`. -/
def key2 (a b : Fin 7) : Key 2 :=
  fun i => if i.val = 0 then a else b

/-- Two-coordinate point with coordinates `(a,b)`. -/
def pt2 (a b : Fin 7) : Point 2 :=
  fun i => if i.val = 0 then a else b

theorem sanity_cyc_wrap : cyc (6 : Fin 7) 0 = 1 := by decide

theorem sanity_cyc_opposite : cyc (0 : Fin 7) 3 = 3 := by decide

theorem sanity_cyc_not_close_two : ¬ cyc (0 : Fin 7) 2 < 2 := by decide

theorem sanity_mem_cycBucketPairs_wrap :
    ((0 : Fin 7), 6) ∈ cycBucketPairs := by decide

theorem sanity_mem_cycBucketPairs_wrap_orientation :
    ((6 : Fin 7), 0) ∉ cycBucketPairs := by decide

theorem sanity_cycBucketPairs_edges :
    ((2 : Fin 7), 3) ∈ cycBucketPairs ∧
    ((0 : Fin 7), 2) ∉ cycBucketPairs := by decide

theorem sanity_canonPair_wrap :
    canonPair (6 : Fin 7) 0 = (0, 6) := by decide

theorem sanity_keyCloseB_wrap :
    keyCloseB (key2 6 6) (key2 0 0) = true := by decide

theorem sanity_keyCloseB_gap :
    keyCloseB (key2 6 6) (key2 0 1) = false := by decide

theorem sanity_closeB_wrap :
    closeB (pt2 6 0) (pt2 0 1) = true := by decide

theorem sanity_closeB_gap :
    closeB (pt2 6 6) (pt2 0 1) = false := by decide

theorem sanity_close_wrap :
    Close (pt2 6 0) (pt2 0 1) :=
  (closeB_iff (pt2 6 0) (pt2 0 1)).mp (by decide)

/-- A concrete candidate bucket pair is emitted for the wrap-around-close
keys `(6,6)` and `(0,0)` by the head step of the structural enumeration. -/
theorem sanity_candidateBucketPairs_head :
    (key2 6 6, key2 0 0) ∈ candidateBucketPairs [key2 6 6, key2 0 0, key2 0 1] :=
  mem_candidateBucketPairs_head
    (List.mem_cons.mpr (Or.inr (List.mem_cons.mpr (Or.inl rfl))))
    (by decide)


/-! ## Round-2 extension: d=10 prefix coverage, coordinate warp coverage, fiber profile -/

/-- Any conflicting pair has, in every coordinate, its unordered coordinate
pair uniquely represented in `cycBucketPairs`.  Dimension-generic, hence ready
for new records at any dimension. -/
theorem conflict_coord_bucketPair_exactly_one {d : Nat} {p q : Point d}
    (hc : Conflict p q) (i : Fin d) :
    canonPair (p i) (q i) ∈ cycBucketPairs ∧
    (∀ x y : Fin 7, (x, y) ∈ cycBucketPairs →
      ((x = p i ∧ y = q i) ∨ (x = q i ∧ y = p i)) →
        (x, y) = canonPair (p i) (q i)) :=
  cycBucketPairs_covers_uniquely (hc.2 i)

/-- Coordinate-only wrap coverage: if two `Z/7` coordinates are `0` and `6`
(in either order), their canonical bucket pair is the wrap pair `(0,6)` which
occurs in `cycBucketPairs`. -/
theorem wrap_coord_canonPair {a b : Fin 7}
    (hwrap : (a.val = 0 ∧ b.val = 6) ∨ (a.val = 6 ∧ b.val = 0)) :
    canonPair a b = ((0 : Fin 7), 6) ∧
    ((0 : Fin 7), 6) ∈ cycBucketPairs := by
  rcases hwrap with ⟨ha, hb⟩ | ⟨ha, hb⟩
  · have ha' : a = (0 : Fin 7) := Fin.ext ha
    have hb' : b = (6 : Fin 7) := Fin.ext hb
    rw [ha', hb']
    decide
  · have ha' : a = (6 : Fin 7) := Fin.ext ha
    have hb' : b = (0 : Fin 7) := Fin.ext hb
    rw [ha', hb']
    decide

/-- Conflict-aware wrap coverage for any dimension: a conflicting coordinate
pair of `0` and `6` is close and is represented by the canonical wrap bucket
pair `(0,6)`. -/
theorem conflict_coord_wrap_mem {d : Nat} {p q : Point d} (hc : Conflict p q)
    (i : Fin d)
    (hwrap : ((p i).val = 0 ∧ (q i).val = 6) ∨
             ((p i).val = 6 ∧ (q i).val = 0)) :
    cyc (p i) (q i) < 2 ∧
    canonPair (p i) (q i) = ((0 : Fin 7), 6) ∧
    ((0 : Fin 7), 6) ∈ cycBucketPairs :=
  ⟨hc.2 i, wrap_coord_canonPair hwrap⟩

/-- Every conflicting pair has a canonical bucket-pair representative in every
coordinate, in particular in all ten coordinates of `Z_7^10`.  This is the
dimension-generic warp/new-record coverage theorem. -/
theorem conflict_coord_canonPair_mem {d : Nat} {p q : Point d}
    (hc : Conflict p q) (i : Fin d) :
    canonPair (p i) (q i) ∈ cycBucketPairs :=
  canonPair_mem_cycBucketPairs (hc.2 i)

/-- The nine first-half fiber rectangle sizes `(|X|, |F|)` recovered exactly
from `witness_d10_M134753_canonicalPS.json` by `audit_fibers_9rect.py`:
`M = sum_i |X_i| * |F_i| = 134753`.  This is a numeric profile audit; the
exact union/factor/cross checks are in the Python audit, while a full concrete
Lean kernel certificate of the 134753 witness is not claimed in this module. -/
def fiber9Profile : List (Nat × Nat) :=
  [(32, 367), (327, 359), (3, 348), (5, 341), (5, 26),
   (3, 19), (290, 8), (26, 8), (19, 8)]

/-- Sum of products of a list of `(a,b)` size pairs. -/
def totalPairWeight : List (Nat × Nat) → Nat
  | [] => 0
  | (a, b) :: rest => a * b + totalPairWeight rest

theorem fiber9Profile_length : fiber9Profile.length = 9 := rfl

theorem fiber9Profile_weight : totalPairWeight fiber9Profile = 134753 := rfl

theorem fiber9Profile_below_d10_threshold :
    totalPairWeight fiber9Profile < 135093 := by decide

theorem fiber9Profile_shortfall :
    135093 - totalPairWeight fiber9Profile = 340 := rfl

/-- `Z_7^10` prefix-bucket at-least-one coverage for any prefix length
`k ≤ 10`. -/
theorem d10_conflict_bucket_candidate_mem (k : Nat) (hk : k ≤ 10)
    {ks : List (Key k)} {p q : Point 10}
    (hp : prefKey hk p ∈ ks) (hq : prefKey hk q ∈ ks) (hc : Conflict p q) :
    (prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks ∨
    (prefKey hk q, prefKey hk p) ∈ candidateBucketPairs ks :=
  conflict_imp_candidateBucketPairs_mem (d := 10) hk hp hq hc

/-- `Z_7^10` prefix-bucket exact-once coverage for any prefix length `k ≤ 10`
and any duplicate-free list of bucket keys. -/
theorem d10_conflict_bucket_candidate_exactly_one (k : Nat) (hk : k ≤ 10)
    {ks : List (Key k)} (hks : ks.Nodup) {p q : Point 10}
    (hp : prefKey hk p ∈ ks) (hq : prefKey hk q ∈ ks) (hc : Conflict p q) :
    (prefKey hk p = prefKey hk q ∧
        (prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks) ∨
    (prefKey hk p ≠ prefKey hk q ∧
      (((prefKey hk p, prefKey hk q) ∈ candidateBucketPairs ks ∧
         (prefKey hk q, prefKey hk p) ∉ candidateBucketPairs ks) ∨
       ((prefKey hk q, prefKey hk p) ∈ candidateBucketPairs ks ∧
         (prefKey hk p, prefKey hk q) ∉ candidateBucketPairs ks))) :=
  conflict_imp_candidateBucketPairs_exactly_one (d := 10) hk hks hp hq hc

/-- `Z_7^10` prefix length 1 (single-coordinate buckets, same/adjacent wrap
pairs including `(0,6)`): at-least-one candidate coverage. -/
theorem d10_conflict_bucket_k1_mem {ks : List (Key 1)} {p q : Point 10}
    (hp : prefKey (by decide : 1 ≤ 10) p ∈ ks)
    (hq : prefKey (by decide : 1 ≤ 10) q ∈ ks) (hc : Conflict p q) :
    (prefKey (by decide : 1 ≤ 10) p, prefKey (by decide : 1 ≤ 10) q) ∈
        candidateBucketPairs ks ∨
    (prefKey (by decide : 1 ≤ 10) q, prefKey (by decide : 1 ≤ 10) p) ∈
        candidateBucketPairs ks :=
  conflict_imp_candidateBucketPairs_mem (d := 10) (k := 1) (by decide) hp hq hc

/-- `Z_7^10` prefix length 3 bucket coverage. -/
theorem d10_conflict_bucket_k3_mem {ks : List (Key 3)} {p q : Point 10}
    (hp : prefKey (by decide : 3 ≤ 10) p ∈ ks)
    (hq : prefKey (by decide : 3 ≤ 10) q ∈ ks) (hc : Conflict p q) :
    (prefKey (by decide : 3 ≤ 10) p, prefKey (by decide : 3 ≤ 10) q) ∈
        candidateBucketPairs ks ∨
    (prefKey (by decide : 3 ≤ 10) q, prefKey (by decide : 3 ≤ 10) p) ∈
        candidateBucketPairs ks :=
  conflict_imp_candidateBucketPairs_mem (d := 10) (k := 3) (by decide) hp hq hc

/-- `Z_7^10` prefix length 5 (first-half fibers of the nine-rectangle
decomposition): conflict implies the two first-half keys are cyclically close
and their canonical bucket pair is covered. -/
theorem d10_fiber5_conflict_prefix_close {p q : Point 10} (hc : Conflict p q) :
    keyClose (prefKey (by decide : 5 ≤ 10) p)
             (prefKey (by decide : 5 ≤ 10) q) :=
  conflict_imp_prefix_keyClose (d := 10) (k := 5) (by decide) hc

theorem d10_fiber5_conflict_candidate_mem {ks : List (Key 5)} {p q : Point 10}
    (hp : prefKey (by decide : 5 ≤ 10) p ∈ ks)
    (hq : prefKey (by decide : 5 ≤ 10) q ∈ ks) (hc : Conflict p q) :
    (prefKey (by decide : 5 ≤ 10) p, prefKey (by decide : 5 ≤ 10) q) ∈
        candidateBucketPairs ks ∨
    (prefKey (by decide : 5 ≤ 10) q, prefKey (by decide : 5 ≤ 10) p) ∈
        candidateBucketPairs ks :=
  conflict_imp_candidateBucketPairs_mem (d := 10) (k := 5) (by decide) hp hq hc

theorem d10_fiber5_conflict_coord_lt_two {p q : Point 10} (hc : Conflict p q)
    (i : Fin 5) :
    cyc ((prefKey (by decide : 5 ≤ 10) p) i)
        ((prefKey (by decide : 5 ≤ 10) q) i) < 2 :=
  conflict_prefix_coord_lt_two (d := 10) (k := 5) (by decide) hc i

/-! ### Concrete `decide` sanity examples for `d = 10` wrap coverage -/

/-- Constant `Z_7^10` point with value `a` in every coordinate. -/
def pt10const (a : Fin 7) : Point 10 := fun _ => a

theorem sanity_d10_close_const_wrap :
    Close (pt10const 6) (pt10const 0) := by
  intro i
  change cyc (6 : Fin 7) 0 < 2
  decide

theorem sanity_d10_conflict_const_wrap :
    Conflict (pt10const 6) (pt10const 0) := by
  refine ⟨?_, ?_⟩
  · intro h
    have h0 := congrFun h ⟨0, by decide⟩
    exact absurd h0 (by decide)
  · intro i
    change cyc (6 : Fin 7) 0 < 2
    decide

theorem sanity_d10_wrap_coord_canonPair :
    canonPair ((pt10const 6) ⟨0, by decide⟩) ((pt10const 0) ⟨0, by decide⟩) =
        ((0 : Fin 7), 6) ∧
    ((0 : Fin 7), 6) ∈ cycBucketPairs := by
  decide

theorem sanity_d10_wrap_coverage_ready :
    (canonPair ((pt10const 6) ⟨0, by decide⟩) ((pt10const 0) ⟨0, by decide⟩) =
        ((0 : Fin 7), 6) ∧
     ((0 : Fin 7), 6) ∈ cycBucketPairs) ∧
    (∀ i : Fin 10, canonPair ((pt10const 6) i) ((pt10const 0) i) ∈ cycBucketPairs) :=
  ⟨sanity_d10_wrap_coord_canonPair,
    fun i => conflict_coord_canonPair_mem sanity_d10_conflict_const_wrap i⟩

end Pod5

#print axioms Pod5.Close
#print axioms Pod5.Conflict
#print axioms Pod5.Key
#print axioms Pod5.Point
#print axioms Pod5.Precedes
#print axioms Pod5.absDiff
#print axioms Pod5.candidateBucketPairs
#print axioms Pod5.candidateBucketPairs_cons
#print axioms Pod5.candidateBucketPairs_exactly_one
#print axioms Pod5.candidateBucketPairs_nil
#print axioms Pod5.candidateBucketPairs_nodup
#print axioms Pod5.canonPair
#print axioms Pod5.canonPair_mem_cycBucketPairs
#print axioms Pod5.closeB
#print axioms Pod5.closeB_iff
#print axioms Pod5.closeB_self
#print axioms Pod5.closeB_symm
#print axioms Pod5.close_imp_prefix_keyClose
#print axioms Pod5.close_refl
#print axioms Pod5.close_symm
#print axioms Pod5.conflict_close
#print axioms Pod5.conflict_coord_bucketPair_exactly_one
#print axioms Pod5.conflict_coord_canonPair_mem
#print axioms Pod5.conflict_coord_wrap_mem
#print axioms Pod5.conflict_distinct
#print axioms Pod5.conflict_imp_candidateBucketPairs_exactly_one
#print axioms Pod5.conflict_imp_candidateBucketPairs_mem
#print axioms Pod5.conflict_imp_prefix_keyClose
#print axioms Pod5.conflict_irrefl
#print axioms Pod5.conflict_prefix_coord_lt_two
#print axioms Pod5.conflict_symm
#print axioms Pod5.cyc
#print axioms Pod5.cycBucketPairs
#print axioms Pod5.cycBucketPairs_cover
#print axioms Pod5.cycBucketPairs_covers_uniquely
#print axioms Pod5.cycBucketPairs_length
#print axioms Pod5.cycBucketPairs_nodup
#print axioms Pod5.cycCloseB
#print axioms Pod5.cycCloseB_iff
#print axioms Pod5.cycCloseB_self
#print axioms Pod5.cycCloseB_symm
#print axioms Pod5.cyc_eq_one_iff_adj
#print axioms Pod5.cyc_eq_p5Cyc
#print axioms Pod5.cyc_eq_zero_iff
#print axioms Pod5.cyc_le_three
#print axioms Pod5.cyc_lt_two_iff
#print axioms Pod5.cyc_lt_two_iff_eq_or_one
#print axioms Pod5.cyc_self
#print axioms Pod5.cyc_symm
#print axioms Pod5.d10_conflict_bucket_candidate_exactly_one
#print axioms Pod5.d10_conflict_bucket_candidate_mem
#print axioms Pod5.d10_conflict_bucket_k1_mem
#print axioms Pod5.d10_conflict_bucket_k3_mem
#print axioms Pod5.d10_fiber5_conflict_candidate_mem
#print axioms Pod5.d10_fiber5_conflict_coord_lt_two
#print axioms Pod5.d10_fiber5_conflict_prefix_close
#print axioms Pod5.fiber9Profile
#print axioms Pod5.fiber9Profile_below_d10_threshold
#print axioms Pod5.fiber9Profile_length
#print axioms Pod5.fiber9Profile_shortfall
#print axioms Pod5.fiber9Profile_weight
#print axioms Pod5.filter_mem_iff
#print axioms Pod5.key1
#print axioms Pod5.key2
#print axioms Pod5.keyClose
#print axioms Pod5.keyCloseB
#print axioms Pod5.keyCloseB_iff
#print axioms Pod5.keyClose_refl
#print axioms Pod5.keyClose_symm
#print axioms Pod5.mem_append_of_mem_left
#print axioms Pod5.mem_append_of_mem_right
#print axioms Pod5.mem_candidateBucketPairs_head
#print axioms Pod5.mem_candidateBucketPairs_iff
#print axioms Pod5.mem_candidateBucketPairs_keyClose
#print axioms Pod5.mem_candidateBucketPairs_mem
#print axioms Pod5.mem_candidateBucketPairs_of_mem_keyClose
#print axioms Pod5.mem_candidateBucketPairs_tail
#print axioms Pod5.mem_cycBucketPairs_eq_canonPair
#print axioms Pod5.mem_cycBucketPairs_iff
#print axioms Pod5.mem_cycBucketPairs_wrap
#print axioms Pod5.mem_of_mem_filter
#print axioms Pod5.mem_of_precedes_left
#print axioms Pod5.mem_of_precedes_right
#print axioms Pod5.nodup_filter
#print axioms Pod5.nodup_map_pair_left
#print axioms Pod5.not_close_of_prefix_gap
#print axioms Pod5.not_conflict_of_eq
#print axioms Pod5.not_conflict_of_not_close
#print axioms Pod5.not_conflict_of_prefix_gap
#print axioms Pod5.not_keyClose_of_gap
#print axioms Pod5.not_precedes_both_of_nodup
#print axioms Pod5.p5Cyc
#print axioms Pod5.prefKey
#print axioms Pod5.pt10const
#print axioms Pod5.pt2
#print axioms Pod5.sanity_candidateBucketPairs_head
#print axioms Pod5.sanity_canonPair_wrap
#print axioms Pod5.sanity_closeB_gap
#print axioms Pod5.sanity_closeB_wrap
#print axioms Pod5.sanity_close_wrap
#print axioms Pod5.sanity_cycBucketPairs_edges
#print axioms Pod5.sanity_cyc_not_close_two
#print axioms Pod5.sanity_cyc_opposite
#print axioms Pod5.sanity_cyc_wrap
#print axioms Pod5.sanity_d10_close_const_wrap
#print axioms Pod5.sanity_d10_conflict_const_wrap
#print axioms Pod5.sanity_d10_wrap_coord_canonPair
#print axioms Pod5.sanity_d10_wrap_coverage_ready
#print axioms Pod5.sanity_keyCloseB_gap
#print axioms Pod5.sanity_keyCloseB_wrap
#print axioms Pod5.sanity_mem_cycBucketPairs_wrap
#print axioms Pod5.sanity_mem_cycBucketPairs_wrap_orientation
#print axioms Pod5.totalPairWeight
#print axioms Pod5.wrap_coord_canonPair
