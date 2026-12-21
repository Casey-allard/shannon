/-!
# `SmallPosetCoHom.lean` — Standalone Pure Lean 4.32.2 (`Init`-only)

Zero external imports, zero Mathlib, zero `sorry`, zero `admit`,
zero `native_decide`, zero custom axioms.

Kernel-verifies:
1. Exact co-homomorphisms (`G ≤g H := GraphHom Gᶜ Hᶜ`):
   - `P3 ≤g Kbar 2` (witness `[0, 0, 1]`, plus alternate `[0, 1, 1]` and reverse `Kbar 2 ≤g P3` `[0, 2]`)
   - `C4 ≤g Kbar 2` (witness `[0, 0, 1, 1]`, plus alternate `[0, 1, 1, 0]` and reverse `Kbar 2 ≤g C4` `[0, 2]`)
   - `P6 ≤g C7` (witness `[0, 0, 2, 2, 4, 4]`, plus alternate `[0, 0, 4, 4, 2, 2]`)
   - Supporting co-homs: `P6 ≤g Kbar 3` (`[0, 0, 1, 1, 2, 2]`), `Kbar 3 ≤g P6` (`[0, 2, 4]`),
     `Kbar 3 ≤g C7` (`[0, 2, 4]`), `Kbar 4 ≤g Pet` (`[0, 2, 8, 9]`), `Kbar 2 ≤g Petbar` (`[0, 1]`).
   - Factorization proof: `P6_coHom_C7 = Kbar3_coHom_C7.comp P6_coHom_Kbar3`.
   - Monotonicity corollary: any `φ` with `φ(Kbar m) = m` and `G ≤g H → φ G ≤ φ H`
     is forced to `φ P3 = 2`, `φ C4 = 2`, `φ P6 = 3`.
2. Exact independence numbers (`α(G) = k`, BOTH explicit independent set witness
   of size `k` AND universal upper bound `∀ L, L.Nodup → G.IsIndepList L → L.length ≤ k`,
   plus the equivalent injective-function no-`(k+1)`-indep-set form):
   - `α(P3) = 2` (witness `[0, 2]`)
   - `α(C4) = 2` (witness `[0, 2]`)
   - `α(P6) = 3` (witness `[0, 2, 4]`)
   - `α(Pet) = 4` (witness `[0, 2, 8, 9]`, upper bound via exact isomorphism `Pet ≃g KG(5,2)`
     and elementary Erdős–Ko–Rado proof for 2-subsets of `Fin 5`)
   - `α(Petbar) = 2` (witness `[0, 1]`, upper bound via `Pet` triangle-free from `2+2+2 > 5` in `KG(5,2)`)
   - Also `α(C7) = 3` (witness `[0, 2, 4]`, upper bound via double-counting `v, v+1 mod 7`).

Vertex conventions match `BaseV8.lean` (standard Petersen graph `Pet` on `Fin 10`:
outer 5-cycle `0-1-2-3-4-0`, inner pentagram `5-7-9-6-8-5`, spokes `i-(i+5)`).
-/

namespace SmallPosetCoHom

universe u v w

/-! ## 1. Core `SimpleGraph`, Complement, and Co-Homomorphisms -/

@[ext]
structure SimpleGraph (V : Type u) where
  Adj : V → V → Prop
  symm : ∀ {a b : V}, Adj a b → Adj b a
  loopless : ∀ a : V, ¬ Adj a a

namespace SimpleGraph

theorem ne_of_adj {V : Type u} (G : SimpleGraph V) {a b : V} (h : G.Adj a b) : a ≠ b := by
  intro hab
  subst hab
  exact G.loopless a h

def bot (V : Type u) : SimpleGraph V where
  Adj _ _ := False
  symm h := h
  loopless _ h := h

instance instDecidableRelBot {V : Type u} : DecidableRel (bot V).Adj :=
  fun _ _ => isFalse id

def compl {V : Type u} (G : SimpleGraph V) : SimpleGraph V where
  Adj a b := a ≠ b ∧ ¬ G.Adj a b
  symm h := ⟨h.1.symm, fun hba => h.2 (G.symm hba)⟩
  loopless _ h := h.1 rfl

instance instDecidableRelCompl {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] : DecidableRel (compl G).Adj :=
  fun a b => inferInstanceAs (Decidable (a ≠ b ∧ ¬ G.Adj a b))

def ofBoolAdj {n : Nat} (f : Fin n → Fin n → Bool)
    (hsymm : ∀ a b : Fin n, f a b = f b a)
    (hloop : ∀ a : Fin n, f a a = false) : SimpleGraph (Fin n) where
  Adj a b := f a b = true
  symm h := by rw [hsymm]; exact h
  loopless a h := by rw [hloop a] at h; cases h

instance instDecidableRelOfBoolAdj {n : Nat} (f : Fin n → Fin n → Bool)
    (hsymm : ∀ a b : Fin n, f a b = f b a)
    (hloop : ∀ a : Fin n, f a a = false) : DecidableRel (ofBoolAdj f hsymm hloop).Adj :=
  fun a b => inferInstanceAs (Decidable (f a b = true))

/-! ### Graph Homomorphisms, Isomorphisms, and Co-Homomorphisms -/

structure GraphHom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  map_adj : ∀ {a b : V}, G.Adj a b → H.Adj (toFun a) (toFun b)

def CoHom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : Type (max u v) :=
  GraphHom (compl G) (compl H)

infix:50 " ≤g " => CoHom

structure GraphIso {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  invFun : W → V
  left_inv : ∀ a : V, invFun (toFun a) = a
  right_inv : ∀ b : W, toFun (invFun b) = b
  map_adj_iff : ∀ a b : V, G.Adj a b ↔ H.Adj (toFun a) (toFun b)

infix:50 " ≃g " => GraphIso

namespace CoHom

def refl {V : Type u} (G : SimpleGraph V) : G ≤g G where
  toFun := id
  map_adj h := h

def comp {V : Type u} {W : Type v} {Z : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph Z}
    (g : H ≤g K) (f : G ≤g H) : G ≤g K where
  toFun a := g.toFun (f.toFun a)
  map_adj h := g.map_adj (f.map_adj h)

/-- Explicit characterization of a co-homomorphism: maps distinct non-adjacent
vertices to distinct non-adjacent vertices. -/
theorem map_nonadj {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {a b : V} (hne : a ≠ b) (hnadj : ¬ G.Adj a b) :
    f.toFun a ≠ f.toFun b ∧ ¬ H.Adj (f.toFun a) (f.toFun b) :=
  f.map_adj ⟨hne, hnadj⟩

theorem coHom_iff_nonadj {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (fn : V → W) :
    (∀ {a b : V}, (compl G).Adj a b → (compl H).Adj (fn a) (fn b)) ↔
    (∀ a b : V, a ≠ b → ¬ G.Adj a b → fn a ≠ fn b ∧ ¬ H.Adj (fn a) (fn b)) := by
  constructor
  · intro h a b hne hnadj; exact h ⟨hne, hnadj⟩
  · intro h a b hab; exact h a b hab.1 hab.2

/-- Construct a `CoHom` between `Fin n` and `Fin m` from a decidable check. -/
def ofCheckBool {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj]
    (fn : Fin n → Fin m)
    (hcheck : ∀ a b : Fin n, a ≠ b → ¬ G.Adj a b → fn a ≠ fn b ∧ ¬ H.Adj (fn a) (fn b)) :
    G ≤g H where
  toFun := fn
  map_adj h := hcheck _ _ h.1 h.2

end CoHom

/-! ## 2. Independent Sets and Exact Independence Number -/

def IsIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  ∀ ⦃a b : V⦄, s a → s b → a ≠ b → ¬ G.Adj a b

def IsIndepList {V : Type u} (G : SimpleGraph V) (L : List V) : Prop :=
  ∀ ⦃a b : V⦄, a ∈ L → b ∈ L → a ≠ b → ¬ G.Adj a b

def IsIndepTuple {V : Type u} (G : SimpleGraph V) {k : Nat} (f : Fin k → V) : Prop :=
  (∀ i j : Fin k, i ≠ j → f i ≠ f j) ∧ (∀ i j : Fin k, i ≠ j → ¬ G.Adj (f i) (f j))

/-- Exact independence number certificate `α(G) = k`:
1. An explicit duplicate-free independent list of length `k`.
2. Every duplicate-free independent list has length `≤ k`. -/
structure ExactAlpha {V : Type u} (G : SimpleGraph V) (k : Nat) where
  witness : List V
  witness_nodup : witness.Nodup
  witness_len : witness.length = k
  witness_indep : G.IsIndepList witness
  upper : ∀ L : List V, L.Nodup → G.IsIndepList L → L.length ≤ k

/-- Lower bound witness for `α(G) ≥ k` as a predicate `s : V → Prop`. -/
theorem isIndepSet_of_list {V : Type u} {G : SimpleGraph V} {L : List V}
    (h : G.IsIndepList L) : G.IsIndepSet (fun v => v ∈ L) :=
  fun _ _ ha hb hne => h ha hb hne

/-- Boolean checker for `L.Nodup ∧ G.IsIndepList L`. -/
def isIndepListBool {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    List V → Bool
  | [] => true
  | x :: xs =>
      (!xs.contains x) &&
      xs.all (fun y => decide (¬ G.Adj x y)) &&
      isIndepListBool G xs

private theorem not_mem_of_contains_false {V : Type u} [DecidableEq V]
    {xs : List V} {x : V} (h : xs.contains x = false) : x ∉ xs := by
  intro hm
  induction xs with
  | nil => cases hm
  | cons y ys ih =>
      simp only [List.contains_cons, Bool.or_eq_false_iff, beq_eq_false_iff_ne] at h
      cases hm with
      | head => exact h.1 rfl
      | tail _ h' => exact ih h.2 h'

private theorem prop_of_all_decide {V : Type u} {xs : List V} {p : V → Prop} [DecidablePred p]
    (h : xs.all (fun y => decide (p y)) = true) {y : V} (hy : y ∈ xs) : p y := by
  induction xs with
  | nil => cases hy
  | cons z zs ih =>
      simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
      cases hy with
      | head => exact h.1
      | tail _ h' => exact ih h.2 h'

theorem nodup_and_indep_of_bool {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] {L : List V}
    (h : G.isIndepListBool L = true) : L.Nodup ∧ G.IsIndepList L := by
  induction L with
  | nil =>
      exact ⟨List.Pairwise.nil, fun _ _ ha => by cases ha⟩
  | cons x xs ih =>
      simp only [isIndepListBool, Bool.and_eq_true, Bool.not_eq_true'] at h
      have hnotmem : x ∉ xs := not_mem_of_contains_false h.1.1
      have hpair : ∀ y, y ∈ xs → ¬ G.Adj x y := fun y hy => prop_of_all_decide h.1.2 hy
      have ⟨hnd, hind⟩ := ih h.2
      refine ⟨List.nodup_cons.mpr ⟨hnotmem, hnd⟩, ?_⟩
      intro a b ha hb hne
      cases ha with
      | head =>
          cases hb with
          | head => exact absurd rfl hne
          | tail _ hb' => exact hpair b hb'
      | tail _ ha' =>
          cases hb with
          | head => exact fun hadj => hpair a ha' (G.symm hadj)
          | tail _ hb' => exact hind ha' hb' hne

/-! ### Co-homomorphisms preserve independent sets and bound `α` -/

theorem CoHom.map_indepList {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {L : List V} (hnd : L.Nodup) (hind : G.IsIndepList L) :
    (L.map f.toFun).Nodup ∧ H.IsIndepList (L.map f.toFun) := by
  constructor
  · induction L with
    | nil => exact List.nodup_nil
    | cons x xs ih =>
        rw [List.nodup_cons] at hnd
        rw [List.map_cons, List.nodup_cons]
        refine ⟨?_, ih hnd.2 (fun _ _ ha hb hne => hind (List.mem_cons_of_mem x ha) (List.mem_cons_of_mem x hb) hne)⟩
        intro hmem
        rw [List.mem_map] at hmem
        rcases hmem with ⟨y, hy, hfy⟩
        have hxy : x ≠ y := fun heq => hnd.1 (heq ▸ hy)
        have hnadj : ¬ G.Adj x y := hind (List.mem_cons_self ..) (List.mem_cons_of_mem x hy) hxy
        exact (f.map_nonadj hxy hnadj).1 hfy.symm
  · intro u v hu hv hne
    rw [List.mem_map] at hu hv
    rcases hu with ⟨a, ha, rfl⟩
    rcases hv with ⟨b, hb, rfl⟩
    have hab : a ≠ b := fun heq => hne (congrArg f.toFun heq)
    exact (f.map_nonadj hab (hind ha hb hab)).2

theorem CoHom.alpha_le {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {k : Nat} (hH : ∀ L : List W, L.Nodup → H.IsIndepList L → L.length ≤ k) :
    ∀ L : List V, L.Nodup → G.IsIndepList L → L.length ≤ k := by
  intro L hnd hind
  have ⟨hnd', hind'⟩ := CoHom.map_indepList f hnd hind
  have hlen := hH (L.map f.toFun) hnd' hind'
  simpa using hlen

/-- Helper: `List.Nodup` is preserved under a map that is injective on elements of the list. -/
theorem nodup_map_on {α : Type u} {β : Type v} {f : α → β} {L : List α}
    (hinj : ∀ a ∈ L, ∀ b ∈ L, f a = f b → a = b) (hnd : L.Nodup) : (L.map f).Nodup := by
  induction L with
  | nil => exact List.Pairwise.nil
  | cons x xs ih =>
      rw [List.nodup_cons] at hnd
      rw [List.map_cons, List.nodup_cons]
      refine ⟨?_, ih (fun a ha b hb h => hinj a (List.mem_cons_of_mem x ha) b (List.mem_cons_of_mem x hb) h) hnd.2⟩
      intro hm
      rw [List.mem_map] at hm
      rcases hm with ⟨y, hy, hfy⟩
      have hxy : x = y := hinj x (List.mem_cons_self ..) y (List.mem_cons_of_mem x hy) hfy.symm
      exact hnd.1 (hxy ▸ hy)

/-- Helper: elementary pigeonhole lemma for `Nodup` lists (pure `Init`, zero Mathlib). -/
private theorem nodup_length_le_of_subset {α : Type u} [DecidableEq α] {L M : List α}
    (hnd : L.Nodup) (hsub : ∀ x ∈ L, x ∈ M) : L.length ≤ M.length := by
  induction L generalizing M with
  | nil => simp
  | cons x xs ih =>
      rw [List.nodup_cons] at hnd
      have hxM : x ∈ M := hsub x (List.mem_cons_self ..)
      have hsub' : ∀ y ∈ xs, y ∈ M.erase x := by
        intro y hy
        have hne : y ≠ x := fun heq => hnd.1 (heq ▸ hy)
        exact List.mem_erase_of_ne hne |>.mpr (hsub y (List.mem_cons_of_mem x hy))
      have hle : xs.length ≤ (M.erase x).length := ih hnd.2 hsub'
      have hlen_erase : (M.erase x).length + 1 = M.length := by
        have := List.length_erase_of_mem hxM
        have hpos : 0 < M.length := List.length_pos_of_mem hxM
        omega
      simp only [List.length_cons]
      omega

private theorem nodup_finRange (m : Nat) : (List.finRange m).Nodup := by
  induction m with
  | zero => simp [List.finRange]
  | succ k ih =>
      rw [List.finRange_succ, List.nodup_cons]
      refine ⟨?_, nodup_map_on (fun a _ b _ h => by
        cases a; cases b; simp only [Fin.succ, Fin.mk.injEq] at h; congr; omega) ih⟩
      intro hm
      rw [List.mem_map] at hm
      rcases hm with ⟨a, _, ha⟩
      exact absurd ha (Fin.succ_ne_zero a)

/-- An upper bound on `Nodup` independent lists implies no independent `(k+1)`-tuple. -/
theorem no_indep_tuple_of_alpha_le {V : Type u} {G : SimpleGraph V} {k : Nat}
    (hupper : ∀ L : List V, L.Nodup → G.IsIndepList L → L.length ≤ k)
    (m : Nat) (hm : k < m) :
    ¬ ∃ f : Fin m → V, G.IsIndepTuple f := by
  intro ⟨f, hinj, hnonadj⟩
  let L : List V := (List.finRange m).map f
  have hnd : L.Nodup := by
    refine nodup_map_on ?_ (nodup_finRange m)
    intro i _ j _ hfeq
    by_cases h : i = j
    · exact h
    · exact absurd hfeq (hinj i j h)
  have hind : G.IsIndepList L := by
    intro a b ha hb hne
    rw [List.mem_map] at ha hb
    rcases ha with ⟨i, _, rfl⟩
    rcases hb with ⟨j, _, rfl⟩
    have hij : i ≠ j := fun heq => hne (congrArg f heq)
    exact hnonadj i j hij
  have hle : L.length ≤ k := hupper L hnd hind
  have hlen : L.length = m := by simp [L]
  omega

/-- General pigeonhole upper bound: any `Nodup` list in `Fin n` has length `≤ n`. -/
theorem list_length_le_fin {n : Nat} (L : List (Fin n)) (hnd : L.Nodup) : L.length ≤ n := by
  have h := nodup_length_le_of_subset hnd (fun x _ => List.mem_finRange x)
  simpa using h

/-- Exact independence number of the empty graph `Kbar n` is `n`. -/
theorem alpha_bot_upper (n : Nat) :
    ∀ L : List (Fin n), L.Nodup → (bot (Fin n)).IsIndepList L → L.length ≤ n :=
  fun L hnd _ => list_length_le_fin L hnd

/-- A `GraphIso` transfers `IsIndepList` length bounds back to `G`. -/
theorem GraphIso.alpha_le {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (iso : G ≃g H) {k : Nat} (hH : ∀ L : List W, L.Nodup → H.IsIndepList L → L.length ≤ k) :
    ∀ L : List V, L.Nodup → G.IsIndepList L → L.length ≤ k := by
  have co : G ≤g H :=
    { toFun := iso.toFun
      map_adj := fun {a b} ⟨hne, hnadj⟩ =>
        ⟨fun heq => hne (by
            have := congrArg iso.invFun heq
            simpa [iso.left_inv] using this),
         fun hadj => hnadj ((iso.map_adj_iff a b).mpr hadj)⟩ }
  exact CoHom.alpha_le co hH

end SimpleGraph

/-! ## 3. Standard Gate v8 Graph Definitions (matching `BaseV8.lean`) -/

def Kbar (n : Nat) : SimpleGraph (Fin n) := SimpleGraph.bot (Fin n)

def pathGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a.val + 1 = b.val ∨ b.val + 1 = a.val
  symm h := h.symm
  loopless _ h := by omega

instance instDecidableRelPathGraph (n : Nat) : DecidableRel (pathGraph n).Adj :=
  fun a b => inferInstanceAs (Decidable (a.val + 1 = b.val ∨ b.val + 1 = a.val))

def cycleGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)
  symm h := ⟨h.1.symm, h.2.symm⟩
  loopless _ h := h.1 rfl

instance instDecidableRelCycleGraph (n : Nat) : DecidableRel (cycleGraph n).Adj :=
  fun a b => inferInstanceAs
    (Decidable (a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)))

def P3 : SimpleGraph (Fin 3) := pathGraph 3
def C4 : SimpleGraph (Fin 4) := cycleGraph 4
def P6 : SimpleGraph (Fin 6) := pathGraph 6
def C7 : SimpleGraph (Fin 7) := cycleGraph 7

instance : DecidableRel P3.Adj := instDecidableRelPathGraph 3
instance : DecidableRel C4.Adj := instDecidableRelCycleGraph 4
instance : DecidableRel P6.Adj := instDecidableRelPathGraph 6
instance : DecidableRel C7.Adj := instDecidableRelCycleGraph 7
instance (n : Nat) : DecidableRel (Kbar n).Adj := SimpleGraph.instDecidableRelBot

/-- Standard Petersen graph `Pet` on `Fin 10`:
outer 5-cycle `0-1-2-3-4-0`, inner pentagram `5-7-9-6-8-5`, spokes `i-(i+5)`. -/
def petersenAdjBool (a b : Fin 10) : Bool :=
  let i := a.val
  let j := b.val
  if i == j then false
  else if i < 5 && j < 5 then
    ((i + 1) % 5 == j) || ((j + 1) % 5 == i)
  else if i >= 5 && j >= 5 then
    let i' := i - 5
    let j' := j - 5
    ((i' + 2) % 5 == j') || ((j' + 2) % 5 == i')
  else if i < 5 then i + 5 == j
  else j + 5 == i

private theorem petersenAdjBool_symm : ∀ a b : Fin 10, petersenAdjBool a b = petersenAdjBool b a := by
  decide

private theorem petersenAdjBool_loop : ∀ a : Fin 10, petersenAdjBool a a = false := by
  decide

def Pet : SimpleGraph (Fin 10) :=
  SimpleGraph.ofBoolAdj petersenAdjBool petersenAdjBool_symm petersenAdjBool_loop

def Petbar : SimpleGraph (Fin 10) := SimpleGraph.compl Pet

instance : DecidableRel Pet.Adj :=
  SimpleGraph.instDecidableRelOfBoolAdj petersenAdjBool petersenAdjBool_symm petersenAdjBool_loop

instance : DecidableRel Petbar.Adj := SimpleGraph.instDecidableRelCompl Pet

/-! ## 4. Exact Kernel-Verified Co-Homomorphisms -/

private def finMap {n m : Nat} (xs : List (Fin m)) (h : xs.length = n) (i : Fin n) : Fin m :=
  xs.get (i.cast h.symm)

/-- Required co-homomorphism: `P_3 ≤g Kbar_2` via `[0, 0, 1]`. -/
def P3_coHom_Kbar2 : P3 ≤g Kbar 2 :=
  SimpleGraph.CoHom.ofCheckBool P3 (Kbar 2) (finMap [0, 0, 1] rfl) (by decide)

/-- Alternate co-homomorphism: `P_3 ≤g Kbar_2` via `[0, 1, 1]`. -/
def P3_coHom_Kbar2_alt : P3 ≤g Kbar 2 :=
  SimpleGraph.CoHom.ofCheckBool P3 (Kbar 2) (finMap [0, 1, 1] rfl) (by decide)

/-- Reverse co-homomorphism: `Kbar_2 ≤g P_3` via `[0, 2]`. -/
def Kbar2_coHom_P3 : Kbar 2 ≤g P3 :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 2) P3 (finMap [0, 2] rfl) (by decide)

/-- Required co-homomorphism: `C_4 ≤g Kbar_2` via `[0, 0, 1, 1]`. -/
def C4_coHom_Kbar2 : C4 ≤g Kbar 2 :=
  SimpleGraph.CoHom.ofCheckBool C4 (Kbar 2) (finMap [0, 0, 1, 1] rfl) (by decide)

/-- Alternate co-homomorphism: `C_4 ≤g Kbar_2` via `[0, 1, 1, 0]`. -/
def C4_coHom_Kbar2_alt : C4 ≤g Kbar 2 :=
  SimpleGraph.CoHom.ofCheckBool C4 (Kbar 2) (finMap [0, 1, 1, 0] rfl) (by decide)

/-- Reverse co-homomorphism: `Kbar_2 ≤g C_4` via `[0, 2]`. -/
def Kbar2_coHom_C4 : Kbar 2 ≤g C4 :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 2) C4 (finMap [0, 2] rfl) (by decide)

/-- Required co-homomorphism: `P_6 ≤g C_7` via `[0, 0, 2, 2, 4, 4]`. -/
def P6_coHom_C7 : P6 ≤g C7 :=
  SimpleGraph.CoHom.ofCheckBool P6 C7 (finMap [0, 0, 2, 2, 4, 4] rfl) (by decide)

/-- Alternate co-homomorphism: `P_6 ≤g C_7` via `[0, 0, 4, 4, 2, 2]`. -/
def P6_coHom_C7_alt : P6 ≤g C7 :=
  SimpleGraph.CoHom.ofCheckBool P6 C7 (finMap [0, 0, 4, 4, 2, 2] rfl) (by decide)

/-- Supporting co-homomorphism: `P_6 ≤g Kbar_3` via `[0, 0, 1, 1, 2, 2]`. -/
def P6_coHom_Kbar3 : P6 ≤g Kbar 3 :=
  SimpleGraph.CoHom.ofCheckBool P6 (Kbar 3) (finMap [0, 0, 1, 1, 2, 2] rfl) (by decide)

/-- Reverse co-homomorphism: `Kbar_3 ≤g P_6` via `[0, 2, 4]`. -/
def Kbar3_coHom_P6 : Kbar 3 ≤g P6 :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 3) P6 (finMap [0, 2, 4] rfl) (by decide)

/-- Supporting co-homomorphism: `Kbar_3 ≤g C_7` via `[0, 2, 4]`. -/
def Kbar3_coHom_C7 : Kbar 3 ≤g C7 :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 3) C7 (finMap [0, 2, 4] rfl) (by decide)

/-- Supporting co-homomorphism: `Kbar_4 ≤g Pet` via `[0, 2, 8, 9]`. -/
def Kbar4_coHom_Pet : Kbar 4 ≤g Pet :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 4) Pet (finMap [0, 2, 8, 9] rfl) (by decide)

/-- Supporting co-homomorphism: `Kbar_2 ≤g Petbar` via `[0, 1]`. -/
def Kbar2_coHom_Petbar : Kbar 2 ≤g Petbar :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 2) Petbar (finMap [0, 1] rfl) (by decide)

/-- `P_6 ≤g C_7` factors identically through `Kbar_3`: `[0,0,1,1,2,2]` followed by `[0,2,4]`. -/
theorem P6_coHom_C7_factorization :
    ∀ i : Fin 6, P6_coHom_C7.toFun i = (SimpleGraph.CoHom.comp Kbar3_coHom_C7 P6_coHom_Kbar3).toFun i := by
  decide

/-- Any Gate v7/v8 functional monotone under co-homomorphisms with `φ(Kbar_m) = m`
is forced to `φ(P_3) = 2`, `φ(C_4) = 2`, and `φ(P_6) = 3`. -/
theorem coHom_forces_P3_C4_P6 {α : Type} [LE α]
    (phi : ∀ {V : Type}, SimpleGraph V → α)
    (le_antisymm : ∀ {x y : α}, x ≤ y → y ≤ x → x = y)
    (mono : ∀ {V W : Type} {G : SimpleGraph V} {H : SimpleGraph W}, G ≤g H → phi G ≤ phi H) :
    phi P3 = phi (Kbar 2) ∧ phi C4 = phi (Kbar 2) ∧ phi P6 = phi (Kbar 3) :=
  ⟨le_antisymm (mono P3_coHom_Kbar2) (mono Kbar2_coHom_P3),
   le_antisymm (mono C4_coHom_Kbar2) (mono Kbar2_coHom_C4),
   le_antisymm (mono P6_coHom_Kbar3) (mono Kbar3_coHom_P6)⟩

/-! ## 5. Exact Independence Numbers for `P_3`, `C_4`, `P_6`, and `C_7` -/

def indepP3 : List (Fin 3) := [0, 2]
def indepC4 : List (Fin 4) := [0, 2]
def indepP6 : List (Fin 6) := [0, 2, 4]
def indepC7 : List (Fin 7) := [0, 2, 4]
def indepPet : List (Fin 10) := [0, 2, 8, 9]
def indepPetbar : List (Fin 10) := [0, 1]

theorem indepP3_valid : indepP3.Nodup ∧ P3.IsIndepList indepP3 :=
  SimpleGraph.nodup_and_indep_of_bool P3 (by decide)

theorem indepC4_valid : indepC4.Nodup ∧ C4.IsIndepList indepC4 :=
  SimpleGraph.nodup_and_indep_of_bool C4 (by decide)

theorem indepP6_valid : indepP6.Nodup ∧ P6.IsIndepList indepP6 :=
  SimpleGraph.nodup_and_indep_of_bool P6 (by decide)

theorem indepC7_valid : indepC7.Nodup ∧ C7.IsIndepList indepC7 :=
  SimpleGraph.nodup_and_indep_of_bool C7 (by decide)

theorem indepPet_valid : indepPet.Nodup ∧ Pet.IsIndepList indepPet :=
  SimpleGraph.nodup_and_indep_of_bool Pet (by decide)

theorem indepPetbar_valid : indepPetbar.Nodup ∧ Petbar.IsIndepList indepPetbar :=
  SimpleGraph.nodup_and_indep_of_bool Petbar (by decide)

/-- `α(P_3) = 2` (upper bound follows directly from `P_3 ≤g Kbar_2`). -/
def exactAlpha_P3 : SimpleGraph.ExactAlpha P3 2 where
  witness := indepP3
  witness_nodup := indepP3_valid.1
  witness_len := rfl
  witness_indep := indepP3_valid.2
  upper := SimpleGraph.CoHom.alpha_le P3_coHom_Kbar2 (SimpleGraph.alpha_bot_upper 2)

/-- `α(C_4) = 2` (upper bound follows directly from `C_4 ≤g Kbar_2`). -/
def exactAlpha_C4 : SimpleGraph.ExactAlpha C4 2 where
  witness := indepC4
  witness_nodup := indepC4_valid.1
  witness_len := rfl
  witness_indep := indepC4_valid.2
  upper := SimpleGraph.CoHom.alpha_le C4_coHom_Kbar2 (SimpleGraph.alpha_bot_upper 2)

/-- `α(P_6) = 3` (upper bound follows directly from `P_6 ≤g Kbar_3`). -/
def exactAlpha_P6 : SimpleGraph.ExactAlpha P6 3 where
  witness := indepP6
  witness_nodup := indepP6_valid.1
  witness_len := rfl
  witness_indep := indepP6_valid.2
  upper := SimpleGraph.CoHom.alpha_le P6_coHom_Kbar3 (SimpleGraph.alpha_bot_upper 3)

/-- `α(C_7) ≤ 3` by disjoint pairing `v ↦ v` and `v ↦ v+1 (mod 7)` inside `Fin 7`. -/
theorem alpha_C7_upper : ∀ L : List (Fin 7), L.Nodup → C7.IsIndepList L → L.length ≤ 3 := by
  intro L hnd hind
  let shift (v : Fin 7) : Fin 7 := ⟨(v.val + 1) % 7, Nat.mod_lt _ (by omega)⟩
  have hshift_inj : ∀ a b : Fin 7, shift a = shift b → a = b := by decide
  have hshift_adj : ∀ a : Fin 7, C7.Adj a (shift a) := by decide
  let S : List (Fin 7) := L.map shift
  have hS_nd : S.Nodup :=
    SimpleGraph.nodup_map_on (fun a _ b _ h => hshift_inj a b h) hnd
  have hdisj : ∀ x : Fin 7, x ∈ L → x ∉ S := by
    intro x hxL hxS
    rw [List.mem_map] at hxS
    rcases hxS with ⟨y, hyL, hyx⟩
    have hxy : y ≠ x := by
      intro heq
      subst heq
      have hbad : C7.Adj y y := by
        have h := hshift_adj y
        rw [hyx] at h
        exact h
      exact C7.loopless y hbad
    have hadj : C7.Adj y x := hyx ▸ hshift_adj y
    exact hind hyL hxL hxy hadj
  have hcomb_nd : (L ++ S).Nodup := by
    rw [List.nodup_append]
    exact ⟨hnd, hS_nd, fun a ha b hb heq => hdisj a ha (heq ▸ hb)⟩
  have hle : (L ++ S).length ≤ 7 := SimpleGraph.list_length_le_fin (L ++ S) hcomb_nd
  have hlen : (L ++ S).length = L.length + L.length := by simp [S]
  omega

/-- `α(C_7) = 3`. -/
def exactAlpha_C7 : SimpleGraph.ExactAlpha C7 3 where
  witness := indepC7
  witness_nodup := indepC7_valid.1
  witness_len := rfl
  witness_indep := indepC7_valid.2
  upper := alpha_C7_upper

/-! ## 6. Kneser Graph `KG(5,2)` Representation of `Pet` and Exact `α(Pet) = 4`, `α(Petbar) = 2` -/

/-- A 2-element subset of `Fin 5`, canonically represented as an ordered pair `(a, b)` with `a < b`. -/
structure Pair5 where
  a : Fin 5
  b : Fin 5
  hlt : a.val < b.val
deriving DecidableEq

/-- Membership of `x : Fin 5` in a `Pair5`. -/
def Pair5.mem (p : Pair5) (x : Fin 5) : Prop := x = p.a ∨ x = p.b

instance (p : Pair5) (x : Fin 5) : Decidable (p.mem x) :=
  inferInstanceAs (Decidable (x = p.a ∨ x = p.b))

/-- Disjointness of two `Pair5` subsets. -/
def Pair5.disjoint (p q : Pair5) : Prop :=
  p.a ≠ q.a ∧ p.a ≠ q.b ∧ p.b ≠ q.a ∧ p.b ≠ q.b

instance (p q : Pair5) : Decidable (p.disjoint q) :=
  inferInstanceAs (Decidable (p.a ≠ q.a ∧ p.a ≠ q.b ∧ p.b ≠ q.a ∧ p.b ≠ q.b))

/-- Two `Pair5`s are equal iff they contain the same elements. -/
theorem Pair5.ext_mem {p q : Pair5} (h : ∀ x : Fin 5, p.mem x ↔ q.mem x) : p = q := by
  have hpa : q.mem p.a := (h p.a).mp (Or.inl rfl)
  have hpb : q.mem p.b := (h p.b).mp (Or.inr rfl)
  have hqa : p.mem q.a := (h q.a).mpr (Or.inl rfl)
  have hqb : p.mem q.b := (h q.b).mpr (Or.inr rfl)
  cases p with
  | mk pa pb hplt =>
    cases q with
    | mk qa qb hqlt =>
      simp only [Pair5.mem] at hpa hpb hqa hqb
      have ha : pa = qa := by
        rcases hpa with rfl | rfl
        · rfl
        · rcases hpb with rfl | rfl <;> omega
      have hb : pb = qb := by
        rcases hpb with rfl | rfl
        · omega
        · rfl
      subst ha; subst hb; rfl

/-- If `p` contains `x`, then `p` is uniquely determined by its other element `y ≠ x`. -/
def Pair5.other (p : Pair5) (x : Fin 5) : Fin 5 :=
  if x = p.a then p.b else p.a

theorem Pair5.other_ne {p : Pair5} {x : Fin 5} (hx : p.mem x) : p.other x ≠ x := by
  unfold Pair5.other
  rcases hx with rfl | rfl
  · simp only [↓reduceIte]; intro h; have := p.hlt; rw [h] at this; omega
  · have hne : p.b ≠ p.a := fun h => by have := p.hlt; rw [h] at this; omega
    simp only [hne, ↓reduceIte]; exact hne.symm

theorem Pair5.other_inj_on_star {p q : Pair5} {x : Fin 5}
    (hp : p.mem x) (hq : q.mem x) (h : p.other x = q.other x) : p = q := by
  apply Pair5.ext_mem
  intro z
  have hpair_mem : ∀ (u : Pair5), u.mem x → ∀ y, u.mem y ↔ y = x ∨ y = u.other x := by
    intro u hu y
    unfold Pair5.other
    rcases hu with rfl | rfl
    · simp only [↓reduceIte, Pair5.mem]
    · have hne : u.b ≠ u.a := fun heq => by have := u.hlt; rw [heq] at this; omega
      simp only [hne, ↓reduceIte, Pair5.mem, or_comm]
  rw [hpair_mem p hp z, hpair_mem q hq z, h]

/-- Kneser graph `KG(5,2)` on `Pair5`: two 2-subsets are adjacent iff disjoint. -/
def KG52 : SimpleGraph Pair5 where
  Adj := Pair5.disjoint
  symm h := ⟨h.1.symm, h.2.2.1.symm, h.2.1.symm, h.2.2.2.symm⟩
  loopless _ h := h.1 rfl

instance : DecidableRel KG52.Adj := fun p q => inferInstanceAs (Decidable (Pair5.disjoint p q))

/-- Explicit graph isomorphism `Pet ≃g KG(5,2)`:
- Outer 5-cycle: `0={0,1}, 1={2,3}, 2={0,4}, 3={1,2}, 4={3,4}`
- Inner pentagram: `5={2,4}, 6={1,4}, 7={1,3}, 8={0,3}, 9={0,2}`
(Notice the independent set `[0, 2, 8, 9]` maps to the star `{{0,1},{0,4},{0,3},{0,2}}` at `0`.) -/
private def mkP (a b : Fin 5) (h : a.val < b.val := by decide) : Pair5 := ⟨a, b, h⟩

def petToKGList : List Pair5 :=
  [mkP 0 1, mkP 2 3, mkP 0 4, mkP 1 2, mkP 3 4,
   mkP 2 4, mkP 1 4, mkP 1 3, mkP 0 3, mkP 0 2]

def petToKG (i : Fin 10) : Pair5 :=
  petToKGList.get (i.cast rfl)

def kgToPet (p : Pair5) : Fin 10 :=
  match p.a.val, p.b.val with
  | 0, 1 => 0
  | 2, 3 => 1
  | 0, 4 => 2
  | 1, 2 => 3
  | 3, 4 => 4
  | 2, 4 => 5
  | 1, 4 => 6
  | 1, 3 => 7
  | 0, 3 => 8
  | 0, 2 => 9
  | _, _ => 0

private theorem kgToPet_petToKG : ∀ i : Fin 10, kgToPet (petToKG i) = i := by decide

private theorem petToKG_kgToPet : ∀ a b : Fin 5, ∀ h : a.val < b.val, petToKG (kgToPet ⟨a, b, h⟩) = ⟨a, b, h⟩ := by
  intro a b h
  revert h
  revert a b
  decide

private theorem petToKG_adj_iff : ∀ i j : Fin 10, Pet.Adj i j ↔ KG52.Adj (petToKG i) (petToKG j) := by
  decide

def petIsoKG52 : Pet ≃g KG52 where
  toFun := petToKG
  invFun := kgToPet
  left_inv := kgToPet_petToKG
  right_inv p := petToKG_kgToPet p.a p.b p.hlt
  map_adj_iff := petToKG_adj_iff

/-- Complement isomorphism `Petbar ≃g KG52ᶜ`. -/
def petbarIsoKG52c : Petbar ≃g SimpleGraph.compl KG52 where
  toFun := petIsoKG52.toFun
  invFun := petIsoKG52.invFun
  left_inv := petIsoKG52.left_inv
  right_inv := petIsoKG52.right_inv
  map_adj_iff a b := by
    simp only [Petbar, SimpleGraph.compl]
    constructor
    · intro ⟨hne, hnadj⟩
      refine ⟨fun heq => hne (by
          have := congrArg petIsoKG52.invFun heq
          simpa [petIsoKG52.left_inv] using this),
        fun hadj => hnadj ((petIsoKG52.map_adj_iff a b).mpr hadj)⟩
    · intro ⟨hne, hnadj⟩
      exact ⟨fun heq => hne (congrArg petIsoKG52.toFun heq),
        fun hadj => hnadj ((petIsoKG52.map_adj_iff a b).mp hadj)⟩

/-- `KG(5,2)` is triangle-free: three pairwise disjoint 2-subsets of `Fin 5` require 6 distinct elements. -/
theorem kg52_triangle_free (p q r : Pair5)
    (hpq : KG52.Adj p q) (hqr : KG52.Adj q r) (hpr : KG52.Adj p r) : False := by
  let L : List (Fin 5) := [p.a, p.b, q.a, q.b, r.a, r.b]
  have hpab : p.a ≠ p.b := fun h => by have := p.hlt; rw [h] at this; omega
  have hqab : q.a ≠ q.b := fun h => by have := q.hlt; rw [h] at this; omega
  have hrab : r.a ≠ r.b := fun h => by have := r.hlt; rw [h] at this; omega
  have hnd : L.Nodup := by
    simp only [L, List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or,
               List.nodup_nil, not_false_eq_true, and_true]
    exact ⟨⟨hpab, hpq.1, hpq.2.1, hpr.1, hpr.2.1⟩,
           ⟨hpq.2.2.1, hpq.2.2.2, hpr.2.2.1, hpr.2.2.2⟩,
           ⟨hqab, hqr.1, hqr.2.1⟩,
           ⟨hqr.2.2.1, hqr.2.2.2⟩,
           hrab⟩
  have hle : L.length ≤ 5 := SimpleGraph.list_length_le_fin L hnd
  simp [L] at hle

/-- Every independent set of `KG(5,2)ᶜ` (i.e., clique of `KG(5,2)`) has size `≤ 2`. -/
theorem alpha_kg52c_upper :
    ∀ L : List Pair5, L.Nodup → (SimpleGraph.compl KG52).IsIndepList L → L.length ≤ 2 := by
  intro L hnd hind
  cases L with
  | nil => simp
  | cons p L1 =>
    cases L1 with
    | nil => simp
    | cons q L2 =>
      cases L2 with
      | nil => simp
      | cons r rest =>
        exfalso
        rw [List.nodup_cons] at hnd
        have hp_not : p ∉ q :: r :: rest := hnd.1
        have h1 := hnd.2
        rw [List.nodup_cons] at h1
        have hq_not : q ∉ r :: rest := h1.1
        have hpq_ne : p ≠ q := fun h => hp_not (h ▸ List.mem_cons_self ..)
        have hpr_ne : p ≠ r := fun h => hp_not (List.mem_cons_of_mem q (h ▸ List.mem_cons_self ..))
        have hqr_ne : q ≠ r := fun h => hq_not (h ▸ List.mem_cons_self ..)
        have hp_m : p ∈ p :: q :: r :: rest := List.mem_cons_self ..
        have hq_m : q ∈ p :: q :: r :: rest := List.mem_cons_of_mem p (List.mem_cons_self ..)
        have hr_m : r ∈ p :: q :: r :: rest :=
          List.mem_cons_of_mem p (List.mem_cons_of_mem q (List.mem_cons_self ..))
        have hpq : KG52.Adj p q := by
          by_cases h : KG52.Adj p q
          · exact h
          · exact absurd ⟨hpq_ne, h⟩ (hind hp_m hq_m hpq_ne)
        have hpr : KG52.Adj p r := by
          by_cases h : KG52.Adj p r
          · exact h
          · exact absurd ⟨hpr_ne, h⟩ (hind hp_m hr_m hpr_ne)
        have hqr : KG52.Adj q r := by
          by_cases h : KG52.Adj q r
          · exact h
          · exact absurd ⟨hqr_ne, h⟩ (hind hq_m hr_m hqr_ne)
        exact kg52_triangle_free p q r hpq hqr hpr

/-- Helper: every `Pair5` disjointness failure implies a shared element in `Fin 5`. -/
theorem Pair5.exists_mem_both_of_not_disjoint {p q : Pair5} (h : ¬ p.disjoint q) :
    ∃ x : Fin 5, p.mem x ∧ q.mem x := by
  by_cases h1 : p.a = q.a
  · exact ⟨p.a, Or.inl rfl, Or.inl h1⟩
  · by_cases h2 : p.a = q.b
    · exact ⟨p.a, Or.inl rfl, Or.inr h2⟩
    · by_cases h3 : p.b = q.a
      · exact ⟨p.b, Or.inr rfl, Or.inl h3⟩
      · by_cases h4 : p.b = q.b
        · exact ⟨p.b, Or.inr rfl, Or.inr h4⟩
        · exact absurd ⟨h1, h2, h3, h4⟩ h

/-- Star bound: an independent list in `KG(5,2)` whose members all contain `x : Fin 5` has length `≤ 4`. -/
theorem kg52_star_length_le_four (x : Fin 5) (L : List Pair5)
    (hnd : L.Nodup) (hstar : ∀ p ∈ L, p.mem x) : L.length ≤ 4 := by
  let imgs : List (Fin 5) := x :: L.map (fun p => p.other x)
  have hmap_nd : (L.map (fun p => p.other x)).Nodup :=
    SimpleGraph.nodup_map_on (fun p hp q hq h => Pair5.other_inj_on_star (hstar p hp) (hstar q hq) h) hnd
  have hx_not : x ∉ L.map (fun p => p.other x) := by
    intro hm
    rw [List.mem_map] at hm
    rcases hm with ⟨p, hp, hpeq⟩
    exact Pair5.other_ne (hstar p hp) hpeq
  have himgs_nd : imgs.Nodup := List.nodup_cons.mpr ⟨hx_not, hmap_nd⟩
  have hle : imgs.length ≤ 5 := SimpleGraph.list_length_le_fin imgs himgs_nd
  simp [imgs] at hle
  omega

/-- Elementary Erdős–Ko–Rado upper bound: every intersecting family (`IsIndepList`) in `KG(5,2)`
has size `≤ 4` (star ⇒ `≤ 4`; non-star ⇒ contained in a triangle `{{a,b},{b,c},{a,c}}` ⇒ `≤ 3 ≤ 4`). -/
theorem alpha_kg52_upper :
    ∀ L : List Pair5, L.Nodup → KG52.IsIndepList L → L.length ≤ 4 := by
  intro L hnd hind
  cases L with
  | nil => simp
  | cons p rest =>
    have hp_mem : p ∈ p :: rest := List.mem_cons_self ..
    -- Case 1: every member contains `p.a` (a star centered at `p.a`)
    by_cases ha_all : ∀ q ∈ p :: rest, q.mem p.a
    · exact kg52_star_length_le_four p.a (p :: rest) hnd ha_all
    -- Case 2: every member contains `p.b` (a star centered at `p.b`)
    by_cases hb_all : ∀ q ∈ p :: rest, q.mem p.b
    · exact kg52_star_length_le_four p.b (p :: rest) hnd hb_all
    -- Case 3: non-star ⇒ find `q` missing `p.a` and `r` missing `p.b`
    have hnot_all_a : ∃ q ∈ p :: rest, ¬ q.mem p.a := by
      by_cases h : ∃ q ∈ p :: rest, ¬ q.mem p.a
      · exact h
      · exact absurd (fun q hq => by
          by_cases hqa : q.mem p.a
          · exact hqa
          · exact absurd ⟨q, hq, hqa⟩ h) ha_all
    have hnot_all_b : ∃ r ∈ p :: rest, ¬ r.mem p.b := by
      by_cases h : ∃ r ∈ p :: rest, ¬ r.mem p.b
      · exact h
      · exact absurd (fun r hr => by
          by_cases hrb : r.mem p.b
          · exact hrb
          · exact absurd ⟨r, hr, hrb⟩ h) hb_all
    rcases hnot_all_a with ⟨q, hq_mem, hq_na⟩
    rcases hnot_all_b with ⟨r, hr_mem, hr_nb⟩
    have h_inters : ∀ u ∈ p :: rest, ∀ v ∈ p :: rest, ∃ x : Fin 5, u.mem x ∧ v.mem x := by
      intro u hu v hv
      by_cases huv : u = v
      · subst huv; exact ⟨u.a, Or.inl rfl, Or.inl rfl⟩
      · exact Pair5.exists_mem_both_of_not_disjoint (hind hu hv huv)
    -- `q` intersects `p` and misses `p.a`, so `q.mem p.b`
    have hq_b : q.mem p.b := by
      rcases h_inters p hp_mem q hq_mem with ⟨x, hxp, hxq⟩
      rcases hxp with rfl | rfl
      · exact absurd hxq hq_na
      · exact hxq
    -- `r` intersects `p` and misses `p.b`, so `r.mem p.a`
    have hr_a : r.mem p.a := by
      rcases h_inters p hp_mem r hr_mem with ⟨x, hxp, hxr⟩
      rcases hxp with rfl | rfl
      · exact hxr
      · exact absurd hxr hr_nb
    -- Let `c = q.other p.b`; `c` is distinct from both `p.a` and `p.b`
    let c : Fin 5 := q.other p.b
    have hc_ne_b : c ≠ p.b := Pair5.other_ne hq_b
    have hc_ne_a : c ≠ p.a := by
      intro hca
      apply hq_na
      unfold c Pair5.other at hca
      rcases hq_b with hq1 | hq1
      · simp only [hq1, ↓reduceIte] at hca; exact Or.inr hca.symm
      · have hqb : q.b ≠ q.a := fun heq => by have := q.hlt; rw [heq] at this; omega
        simp only [hq1, hqb, ↓reduceIte] at hca; exact Or.inl hca.symm
    have hq_eq : ∀ x : Fin 5, q.mem x ↔ x = p.b ∨ x = c := by
      intro x
      unfold c Pair5.other
      rcases hq_b with hq1 | hq1
      · simp only [hq1, ↓reduceIte, Pair5.mem]
      · have hqb : q.b ≠ q.a := fun heq => by have := q.hlt; rw [heq] at this; omega
        simp only [hq1, hqb, ↓reduceIte, Pair5.mem, or_comm]
    -- `r` intersects `q` and misses `p.b`, so `r.mem c`
    have hr_c : r.mem c := by
      rcases h_inters q hq_mem r hr_mem with ⟨x, hxq, hxr⟩
      rcases (hq_eq x).mp hxq with rfl | rfl
      · exact absurd hxr hr_nb
      · exact hxr
    -- Therefore every `s ∈ p :: rest` must be one of `{p, q, r}`!
    have hsub : (p :: rest).Subset [p, q, r] := by
      intro s hs
      have hp_s := h_inters p hp_mem s hs
      have hq_s := h_inters q hq_mem s hs
      have hr_s := h_inters r hr_mem s hs
      have hs_cases : s.mem p.a ∧ s.mem p.b ∨ s.mem p.b ∧ s.mem c ∨ s.mem p.a ∧ s.mem c := by
        rcases hp_s with ⟨x, hxp, hxs⟩
        rcases hxp with rfl | rfl
        · -- `s` contains `p.a`. Since `s` intersects `q = {p.b, c}`, `s` contains `p.b` or `c`.
          rcases hq_s with ⟨y, hyq, hys⟩
          rcases (hq_eq y).mp hyq with rfl | rfl
          · exact Or.inl ⟨hxs, hys⟩
          · exact Or.inr (Or.inr ⟨hxs, hys⟩)
        · -- `s` contains `p.b`. Since `s` intersects `r = {p.a, c}`, `s` contains `p.a` or `c`.
          rcases hr_s with ⟨y, hyr, hys⟩
          have hr_eq : r.mem y → y = p.a ∨ y = c := by
            intro hy
            rcases hr_a with hr1 | hr1 <;> rcases hr_c with hr2 | hr2
            · exact absurd (hr1.trans hr2.symm) hc_ne_a.symm
            · rcases hy with rfl | rfl
              · exact Or.inl hr1.symm
              · exact Or.inr hr2.symm
            · rcases hy with rfl | rfl
              · exact Or.inr hr2.symm
              · exact Or.inl hr1.symm
            · exact absurd (hr1.trans hr2.symm) hc_ne_a.symm
          rcases hr_eq hyr with rfl | rfl
          · exact Or.inl ⟨hys, hxs⟩
          · exact Or.inr (Or.inl ⟨hxs, hys⟩)
      have heq_of_two : ∀ (u : Pair5) (x y : Fin 5), x ≠ y → u.mem x → u.mem y →
          s.mem x → s.mem y → s = u := by
        intro u x y hxy hux huy hsx hsy
        have hmem_pair : ∀ (w : Pair5), w.mem x → w.mem y → ∀ z, w.mem z ↔ z = x ∨ z = y := by
          intro w hwx hwy z
          constructor
          · intro hwz
            rcases hwx with hx1 | hx1 <;> rcases hwy with hy1 | hy1
            · exact absurd (hx1.trans hy1.symm) hxy
            · rcases hwz with rfl | rfl
              · exact Or.inl hx1.symm
              · exact Or.inr hy1.symm
            · rcases hwz with rfl | rfl
              · exact Or.inr hy1.symm
              · exact Or.inl hx1.symm
            · exact absurd (hx1.trans hy1.symm) hxy
          · rintro (rfl | rfl)
            · exact hwx
            · exact hwy
        apply Pair5.ext_mem
        intro z
        rw [hmem_pair s hsx hsy z, hmem_pair u hux huy z]
      have hpab : p.a ≠ p.b := fun h => by have := p.hlt; rw [h] at this; omega
      rcases hs_cases with ⟨hsa, hsb⟩ | ⟨hsb, hsc⟩ | ⟨hsa, hsc⟩
      · have hsp : s = p := heq_of_two p p.a p.b hpab (Or.inl rfl) (Or.inr rfl) hsa hsb
        subst hsp; exact List.mem_cons_self ..
      · have hsq : s = q := heq_of_two q p.b c hc_ne_b.symm hq_b ((hq_eq c).mpr (Or.inr rfl)) hsb hsc
        subst hsq; exact List.mem_cons_of_mem p (List.mem_cons_self ..)
      · have hsr : s = r := heq_of_two r p.a c hc_ne_a.symm hr_a hr_c hsa hsc
        subst hsr; exact List.mem_cons_of_mem p (List.mem_cons_of_mem q (List.mem_cons_self ..))
    have hle : (p :: rest).length ≤ ([p, q, r] : List Pair5).length :=
      SimpleGraph.nodup_length_le_of_subset hnd hsub
    simp only [List.length_cons, List.length_nil] at hle ⊢
    omega

/-- `α(Pet) = 4`. -/
def exactAlpha_Pet : SimpleGraph.ExactAlpha Pet 4 where
  witness := indepPet
  witness_nodup := indepPet_valid.1
  witness_len := rfl
  witness_indep := indepPet_valid.2
  upper := SimpleGraph.GraphIso.alpha_le petIsoKG52 alpha_kg52_upper

/-- `α(Petbar) = 2`. -/
def exactAlpha_Petbar : SimpleGraph.ExactAlpha Petbar 2 where
  witness := indepPetbar
  witness_nodup := indepPetbar_valid.1
  witness_len := rfl
  witness_indep := indepPetbar_valid.2
  upper := SimpleGraph.GraphIso.alpha_le petbarIsoKG52c alpha_kg52c_upper

/-! ## 7. Injective-Tuple No-`(α+1)`-Independent-Set Corollaries -/

theorem no_indep_3_P3 : ¬ ∃ f : Fin 3 → Fin 3, P3.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_P3.upper 3 (by omega)

theorem no_indep_3_C4 : ¬ ∃ f : Fin 3 → Fin 4, C4.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_C4.upper 3 (by omega)

theorem no_indep_4_P6 : ¬ ∃ f : Fin 4 → Fin 6, P6.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_P6.upper 4 (by omega)

theorem no_indep_4_C7 : ¬ ∃ f : Fin 4 → Fin 7, C7.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_C7.upper 4 (by omega)

theorem no_indep_5_Pet : ¬ ∃ f : Fin 5 → Fin 10, Pet.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_Pet.upper 5 (by omega)

theorem no_indep_3_Petbar : ¬ ∃ f : Fin 3 → Fin 10, Petbar.IsIndepTuple f :=
  SimpleGraph.no_indep_tuple_of_alpha_le exactAlpha_Petbar.upper 3 (by omega)

/-! ## 8. Axiom Audit -/

#print axioms P3_coHom_Kbar2
#print axioms P3_coHom_Kbar2_alt
#print axioms Kbar2_coHom_P3
#print axioms C4_coHom_Kbar2
#print axioms C4_coHom_Kbar2_alt
#print axioms Kbar2_coHom_C4
#print axioms P6_coHom_C7
#print axioms P6_coHom_C7_alt
#print axioms P6_coHom_Kbar3
#print axioms Kbar3_coHom_P6
#print axioms Kbar3_coHom_C7
#print axioms Kbar4_coHom_Pet
#print axioms Kbar2_coHom_Petbar
#print axioms P6_coHom_C7_factorization
#print axioms coHom_forces_P3_C4_P6
#print axioms petIsoKG52
#print axioms petbarIsoKG52c
#print axioms exactAlpha_P3
#print axioms exactAlpha_C4
#print axioms exactAlpha_P6
#print axioms exactAlpha_C7
#print axioms exactAlpha_Pet
#print axioms exactAlpha_Petbar
#print axioms no_indep_3_P3
#print axioms no_indep_3_C4
#print axioms no_indep_4_P6
#print axioms no_indep_4_C7
#print axioms no_indep_5_Pet
#print axioms no_indep_3_Petbar

end SmallPosetCoHom
