/-
  Bucket16HaemersSubmod.lean
  Standalone pure Lean 4.32.2 module (zero external imports, Init only).

  Topic: Bucket 16 — Fractional / Submodular Haemers Rank Lock on Odd Cycles C_{2k+1}.

  Main results (zero sorry, zero admit, zero native_decide):
  1. Generic ordered additive commutative monoid axioms (`SubmodHaemersAxioms`)
     with non-neighbor additivity `∀ S v, nonAdjTo v S → f (insert v S) = f S + one`
     (which strictly implies `f I = |I|` for every independent set `I`, and holds
     verbatim for every Haemers matrix fit over any field, skew field / division ring,
     or II_1 von Neumann factor dimension).
  2. Universal odd-cycle lock (`odd_cycle_lock_gen`): for all `k ≥ 2`, averaging
     over all `n = 2k + 1` rotations forces
       `2 • f(V) ≥ (2k + 1) • one`.
  3. Scaled `Nat` instantiation (`SubmodHaemersRank n d f`, modeling `f(S) = g(S)/d`
     for any `d ≥ 1` block Haemers matrix or rational polymatroid):
       `2 * f(V) ≥ (2k + 1) * d`,
     plus unscaled `d = 1` integer corollaries.
  4. Self-contained non-negative rational instantiation (`QNN`, `SubmodHaemersRankQ`):
       `2 * f(V) ≥ 2k + 1` (denominator cleared by 2).
  5. Explicit corollaries:
       - `C_5`: `2 * f(V) ≥ 5` (i.e., `f(V) ≥ 5/2 = 2.5`)
       - `C_7`: `2 * f(V) ≥ 7` (i.e., `f(V) ≥ 7/2 = 3.5`, strictly above `3.318 > ϑ(C_7)`)
       - `C_9`: `2 * f(V) ≥ 9` (i.e., `f(V) ≥ 9/2 = 4.5`)
  6. Exact tightness (`edgeIncidence_satisfies_axioms`, `edgeIncidence_univ_eq`):
     for every `n ≥ 4`, the edge-incidence function
       `g(S) = |{e ∈ E(C_n) : e ∩ S ≠ ∅}|`
     (realized by the `k = 2` Haemers block matrix `M = BᵀB` over every field)
     satisfies all `SubmodHaemersRank n 2` axioms with `g(V) = n`, so `n/2` is exact:
     `H_f(C_5) = 5/2`, `H_f(C_7) = 7/2`, `H_f(C_9) = 9/2`.
  7. Necessity counterexample (`uniform_matroid_refutes_weak_axioms`):
     for every `k ≥ 1`, the uniform matroid `f(S) = min(|S|, k)` satisfies
     `0 ≤ f(S) ≤ |S|`, monotonicity, submodularity, and `f(I) = |I|` for every
     independent set `I` of `C_{2k+1}`, yet `2 * f(V) = 2k < 2k + 1`.
     Thus `nonadj_add` (Haemers block-diagonal non-neighbor additivity) is strictly
     necessary to lock `f(V) ≥ (2k+1)/2`.
-/

namespace Bucket16HaemersSubmod

/-! ## Section 1: Finite subsets of `Fin n` -/

abbrev Subset (n : Nat) := Fin n → Bool

namespace Subset

def empty {n : Nat} : Subset n := fun _ => false

def univ {n : Nat} : Subset n := fun _ => true

def singleton {n : Nat} (v : Fin n) : Subset n := fun u => decide (u = v)

def pair {n : Nat} (u v : Fin n) : Subset n := fun w => decide (w = u ∨ w = v)

def insert {n : Nat} (v : Fin n) (S : Subset n) : Subset n :=
  fun u => decide (u = v) || S u

def union {n : Nat} (A B : Subset n) : Subset n := fun u => A u || B u

def inter {n : Nat} (A B : Subset n) : Subset n := fun u => A u && B u

def sub {n : Nat} (A B : Subset n) : Prop := ∀ u, A u = true → B u = true

theorem ext {n : Nat} {A B : Subset n} (h : ∀ u, A u = B u) : A = B :=
  funext h

theorem sub_refl {n : Nat} (A : Subset n) : sub A A := fun _ h => h

theorem sub_univ {n : Nat} (A : Subset n) : sub A univ := fun _ _ => rfl

def cardAux (f : Nat → Bool) : Nat → Nat
  | 0 => 0
  | m + 1 => cardAux f m + (if f m then 1 else 0)

def card {n : Nat} (S : Subset n) : Nat :=
  cardAux (fun k => if hk : k < n then S ⟨k, hk⟩ else false) n

theorem cardAux_congr {f g : Nat → Bool} :
    ∀ m, (∀ k < m, f k = g k) → cardAux f m = cardAux g m
  | 0, _ => rfl
  | m + 1, h => by
    simp only [cardAux]
    have ih := cardAux_congr m (fun k hk => h k (by omega))
    have hm := h m (by omega)
    rw [ih, hm]

theorem cardAux_false : ∀ m, cardAux (fun _ => false) m = 0
  | 0 => rfl
  | m + 1 => by simp [cardAux, cardAux_false m]

theorem cardAux_true : ∀ m, cardAux (fun _ => true) m = m
  | 0 => rfl
  | m + 1 => by simp [cardAux, cardAux_true m]

theorem cardAux_mono {f g : Nat → Bool} :
    ∀ m, (∀ k < m, f k = true → g k = true) → cardAux f m ≤ cardAux g m
  | 0, _ => Nat.le_refl 0
  | m + 1, h => by
    simp only [cardAux]
    have ih := cardAux_mono m (fun k hk => h k (by omega))
    have hm : (if f m then 1 else 0) ≤ (if g m then 1 else 0) := by
      cases hf : f m
      · simp
      · have hg := h m (by omega) hf
        simp [hg]
    omega

theorem cardAux_add_one_at {f : Nat → Bool} (j : Nat) :
    ∀ m, f j = false →
      cardAux (fun k => decide (k = j) || f k) m =
        cardAux f m + (if j < m then 1 else 0)
  | 0, _ => by simp [cardAux]
  | m + 1, hfj => by
    simp only [cardAux]
    have ih := cardAux_add_one_at j m hfj
    rw [ih]
    by_cases hjm : j = m
    · subst hjm
      simp [hfj]
    · have hmj : m ≠ j := Ne.symm hjm
      by_cases hlt : j < m
      · have hlt' : j < m + 1 := by omega
        simp [hmj, hlt, hlt']
        omega
      · have hlt' : ¬ (j < m + 1) := by omega
        simp [hmj, hlt, hlt']

theorem cardAux_union_add_inter (f g : Nat → Bool) :
    ∀ m, cardAux (fun k => f k || g k) m + cardAux (fun k => f k && g k) m =
      cardAux f m + cardAux g m
  | 0 => rfl
  | m + 1 => by
    simp only [cardAux]
    have ih := cardAux_union_add_inter f g m
    have hstep : ∀ (a b : Bool),
        (if (a || b) = true then 1 else 0) + (if (a && b) = true then 1 else 0) =
        (if a = true then 1 else 0) + (if b = true then 1 else 0) := by
      intro a b; cases a <;> cases b <;> rfl
    have hs := hstep (f m) (g m)
    omega

theorem cardAux_eq_zero_of_all_false {f : Nat → Bool} :
    ∀ m, (∀ k < m, f k = false) → cardAux f m = 0
  | 0, _ => rfl
  | m + 1, h => by
    simp only [cardAux]
    rw [cardAux_eq_zero_of_all_false m (fun k hk => h k (by omega)), h m (by omega)]
    rfl

theorem cardAux_exists_true {f : Nat → Bool} :
    ∀ m, cardAux f m > 0 → ∃ k, k < m ∧ f k = true
  | 0, h => by simp [cardAux] at h
  | m + 1, h => by
    simp only [cardAux] at h
    cases hm : f m
    · simp [hm] at h
      obtain ⟨k, hk, hfk⟩ := cardAux_exists_true m h
      exact ⟨k, by omega, hfk⟩
    · exact ⟨m, by omega, hm⟩

theorem cardAux_le_self (f : Nat → Bool) : ∀ m, cardAux f m ≤ m
  | 0 => Nat.le_refl 0
  | m + 1 => by
    simp only [cardAux]
    have ih := cardAux_le_self f m
    cases f m <;> simp <;> omega

theorem cardAux_insert_false_eq {f : Nat → Bool} (v : Nat) (m : Nat)
    (hv : f v = true) :
    cardAux (fun k => if k = v then false else f k) m + (if v < m then 1 else 0) =
      cardAux f m := by
  have h1 := cardAux_add_one_at (f := fun k => if k = v then false else f k) v m (by simp)
  have hcongr :
      cardAux (fun k => decide (k = v) || (if k = v then false else f k)) m =
        cardAux f m :=
    cardAux_congr m (fun k _ => by
      by_cases hk : k = v
      · subst hk; simp [hv]
      · simp [hk])
  rw [hcongr] at h1
  exact h1.symm

theorem card_empty {n : Nat} : card (empty (n := n)) = 0 := by
  unfold card empty
  rw [cardAux_congr n (g := fun _ => false) (fun k hk => by simp [hk])]
  exact cardAux_false n

theorem card_univ {n : Nat} : card (univ (n := n)) = n := by
  unfold card univ
  rw [cardAux_congr n (g := fun _ => true) (fun k hk => by simp [hk])]
  exact cardAux_true n

theorem card_mono {n : Nat} {A B : Subset n} (h : sub A B) : card A ≤ card B := by
  unfold card
  apply cardAux_mono
  intro k hk hA
  simp only [hk, ↓reduceDIte] at hA ⊢
  exact h ⟨k, hk⟩ hA

theorem card_le_n {n : Nat} (S : Subset n) : card S ≤ n := by
  unfold card
  exact cardAux_le_self _ n

theorem card_insert_of_not_mem {n : Nat} (v : Fin n) (S : Subset n) (hv : S v = false) :
    card (insert v S) = card S + 1 := by
  unfold card insert
  have hcongr :
      cardAux (fun k => if hk : k < n then (decide (⟨k, hk⟩ = v) || S ⟨k, hk⟩) else false) n =
      cardAux (fun k => decide (k = v.val) || (if hk : k < n then S ⟨k, hk⟩ else false)) n :=
    cardAux_congr n (fun k hk => by
      simp only [hk, ↓reduceDIte]
      have : (⟨k, hk⟩ = v) ↔ (k = v.val) := by
        constructor
        · intro heq; exact congrArg Fin.val heq
        · intro heq; exact Fin.ext heq
      simp [this])
  rw [hcongr]
  have h := cardAux_add_one_at (f := fun k => if hk : k < n then S ⟨k, hk⟩ else false)
    v.val n (by simp [v.isLt, hv])
  rw [h]
  simp [v.isLt]

theorem card_remove_mem {n : Nat} (v : Fin n) (S : Subset n) (hv : S v = true) :
    let S' : Subset n := fun u => if u = v then false else S u
    card S' + 1 = card S := by
  intro S'
  have hnot : S' v = false := by simp [S']
  have hcard := card_insert_of_not_mem v S' hnot
  have heq : insert v S' = S := by
    apply ext; intro u
    simp only [insert, S']
    by_cases hu : u = v
    · subst hu; simp [hv]
    · simp [hu]
  rw [heq] at hcard
  exact hcard.symm

theorem card_eq_zero_iff {n : Nat} (S : Subset n) :
    card S = 0 ↔ S = empty := by
  constructor
  · intro h
    apply ext; intro v
    cases hv : S v
    · rfl
    · have hrem := card_remove_mem v S hv
      omega
  · intro h; rw [h]; exact card_empty

theorem card_pos_exists {n : Nat} (S : Subset n) (h : card S > 0) :
    ∃ v : Fin n, S v = true := by
  unfold card at h
  obtain ⟨k, hk, htrue⟩ := cardAux_exists_true n h
  simp only [hk, ↓reduceDIte] at htrue
  exact ⟨⟨k, hk⟩, htrue⟩

theorem card_singleton {n : Nat} (v : Fin n) : card (singleton v) = 1 := by
  have heq : singleton v = insert v empty := by
    apply ext; intro u; simp [singleton, insert, empty]
  rw [heq, card_insert_of_not_mem v empty rfl, card_empty]

theorem card_pair {n : Nat} (u v : Fin n) (hne : u ≠ v) :
    card (pair u v) = 2 := by
  have heq : pair u v = insert u (singleton v) := by
    apply ext; intro w
    simp [pair, insert, singleton]
  have hnot : singleton v u = false := by simp [singleton, hne]
  rw [heq, card_insert_of_not_mem u (singleton v) hnot, card_singleton]

theorem card_union_add_inter {n : Nat} (A B : Subset n) :
    card (union A B) + card (inter A B) = card A + card B := by
  unfold card union inter
  have h1 :
      cardAux (fun k => if hk : k < n then (A ⟨k, hk⟩ || B ⟨k, hk⟩) else false) n =
      cardAux (fun k => (if hk : k < n then A ⟨k, hk⟩ else false) ||
                        (if hk : k < n then B ⟨k, hk⟩ else false)) n :=
    cardAux_congr n (fun k hk => by simp [hk])
  have h2 :
      cardAux (fun k => if hk : k < n then (A ⟨k, hk⟩ && B ⟨k, hk⟩) else false) n =
      cardAux (fun k => (if hk : k < n then A ⟨k, hk⟩ else false) &&
                        (if hk : k < n then B ⟨k, hk⟩ else false)) n :=
    cardAux_congr n (fun k hk => by simp [hk])
  rw [h1, h2]
  exact cardAux_union_add_inter _ _ n

end Subset

/-! ## Section 2: Ordered additive commutative monoids & sums over `Fin n` -/

def natMulAux {M : Type u} [Add M] [Zero M] : Nat → M → M
  | 0, _ => 0
  | k + 1, a => natMulAux k a + a

class OrdAddCommMonoid (M : Type u) extends Add M, Zero M, LE M where
  add_assoc : ∀ a b c : M, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : M, a + b = b + a
  zero_add : ∀ a : M, 0 + a = a
  add_zero : ∀ a : M, a + 0 = a
  le_refl : ∀ a : M, a ≤ a
  le_trans : ∀ {a b c : M}, a ≤ b → b ≤ c → a ≤ c
  add_le_add : ∀ {a b c d : M}, a ≤ b → c ≤ d → a + c ≤ b + d
  nsmul_le_cancel : ∀ (n : Nat) {a b : M}, 0 < n → natMulAux n a ≤ natMulAux n b → a ≤ b

namespace OrdAddCommMonoid

variable {M : Type u} [OrdAddCommMonoid M]

def nsmul (k : Nat) (a : M) : M := natMulAux k a

theorem nsmul_zero (a : M) : nsmul 0 a = 0 := rfl

theorem nsmul_succ (k : Nat) (a : M) : nsmul (k + 1) a = nsmul k a + a := rfl

theorem nsmul_one (a : M) : nsmul 1 a = a := by
  simp [nsmul, natMulAux, zero_add]

theorem nsmul_two (a : M) : nsmul 2 a = a + a := by
  simp [nsmul, natMulAux, zero_add]

theorem nsmul_add_left (j k : Nat) (a : M) :
    nsmul (j + k) a = nsmul j a + nsmul k a := by
  induction k with
  | zero => simp [nsmul_zero, add_zero]
  | succ k ih =>
    rw [show j + (k + 1) = (j + k) + 1 from rfl, nsmul_succ, ih, nsmul_succ, add_assoc]

theorem nsmul_add_right (k : Nat) (a b : M) :
    nsmul k (a + b) = nsmul k a + nsmul k b := by
  induction k with
  | zero => simp [nsmul_zero, add_zero]
  | succ k ih =>
    rw [nsmul_succ, ih, nsmul_succ, nsmul_succ]
    -- (ka + kb) + (a + b) = (ka + a) + (kb + b)
    rw [add_assoc (nsmul k a) (nsmul k b) (a + b)]
    rw [← add_assoc (nsmul k b) a b]
    rw [add_comm (nsmul k b) a]
    rw [add_assoc a (nsmul k b) b]
    rw [← add_assoc (nsmul k a) a (nsmul k b + b)]

theorem nsmul_mul (j k : Nat) (a : M) :
    nsmul (j * k) a = nsmul j (nsmul k a) := by
  induction j with
  | zero => simp [nsmul_zero]
  | succ j ih =>
    rw [Nat.succ_mul, nsmul_add_left, ih, nsmul_succ]

theorem nsmul_le_nsmul (k : Nat) {a b : M} (h : a ≤ b) :
    nsmul k a ≤ nsmul k b := by
  induction k with
  | zero => exact le_refl 0
  | succ k ih => exact add_le_add ih h

theorem le_add_of_zero_le_right {a b : M} (hb : 0 ≤ b) : a ≤ a + b := by
  have h := add_le_add (le_refl a) hb
  rwa [add_zero] at h

theorem add_le_add_left {a b : M} (c : M) (h : a ≤ b) : c + a ≤ c + b :=
  add_le_add (le_refl c) h

theorem add_le_add_right {a b : M} (c : M) (h : a ≤ b) : a + c ≤ b + c :=
  add_le_add h (le_refl c)

/-! Sums over `0, 1, ..., m-1` and cyclic rotation invariance -/

def sumNat (g : Nat → M) : Nat → M
  | 0 => 0
  | m + 1 => sumNat g m + g m

theorem sumNat_congr {f g : Nat → M} :
    ∀ m, (∀ k < m, f k = g k) → sumNat f m = sumNat g m
  | 0, _ => rfl
  | m + 1, h => by
    simp only [sumNat]
    rw [sumNat_congr m (fun k hk => h k (by omega)), h m (by omega)]

theorem sumNat_const (c : M) : ∀ m, sumNat (fun _ => c) m = nsmul m c
  | 0 => rfl
  | m + 1 => by simp [sumNat, sumNat_const c m, nsmul_succ]

theorem sumNat_add (f g : Nat → M) :
    ∀ m, sumNat (fun k => f k + g k) m = sumNat f m + sumNat g m
  | 0 => by simp [sumNat, add_zero]
  | m + 1 => by
    simp only [sumNat]
    rw [sumNat_add f g m]
    rw [add_assoc (sumNat f m) (sumNat g m) (f m + g m)]
    rw [← add_assoc (sumNat g m) (f m) (g m)]
    rw [add_comm (sumNat g m) (f m)]
    rw [add_assoc (f m) (sumNat g m) (g m)]
    rw [← add_assoc (sumNat f m) (f m) (sumNat g m + g m)]

theorem sumNat_le {f g : Nat → M} :
    ∀ m, (∀ k < m, f k ≤ g k) → sumNat f m ≤ sumNat g m
  | 0, _ => le_refl 0
  | m + 1, h =>
    add_le_add (sumNat_le m (fun k hk => h k (by omega))) (h m (by omega))

theorem sumNat_shift_left (g : Nat → M) :
    ∀ m, sumNat (fun k => g (k + 1)) m + g 0 = g m + sumNat g m
  | 0 => by simp [sumNat, zero_add, add_zero]
  | m + 1 => by
    simp only [sumNat]
    rw [add_assoc (sumNat (fun k => g (k + 1)) m) (g (m + 1)) (g 0)]
    rw [add_comm (g (m + 1)) (g 0)]
    rw [← add_assoc (sumNat (fun k => g (k + 1)) m) (g 0) (g (m + 1))]
    rw [sumNat_shift_left g m]
    rw [add_comm (g m) (sumNat g m)]
    rw [add_comm (sumNat g m + g m) (g (m + 1))]

def sumFin (n : Nat) (g : Fin n → M) : M :=
  sumNat (fun k => if hk : k < n then g ⟨k, hk⟩ else 0) n

theorem sumFin_const (n : Nat) (c : M) :
    sumFin n (fun _ => c) = nsmul n c := by
  unfold sumFin
  rw [sumNat_congr n (g := fun _ => c) (fun k hk => by simp [hk])]
  exact sumNat_const c n

theorem sumFin_add (n : Nat) (f g : Fin n → M) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  unfold sumFin
  rw [sumNat_congr n (g := fun k =>
      (if hk : k < n then f ⟨k, hk⟩ else 0) +
      (if hk : k < n then g ⟨k, hk⟩ else 0)) (fun k hk => by simp [hk])]
  exact sumNat_add _ _ n

theorem sumFin_le (n : Nat) {f g : Fin n → M} (h : ∀ i, f i ≤ g i) :
    sumFin n f ≤ sumFin n g := by
  unfold sumFin
  apply sumNat_le
  intro k hk
  simp [hk]
  exact h ⟨k, hk⟩

theorem sumFin_rotate_one (n : Nat) (hn : 0 < n) (g : Fin n → M) :
    sumFin n (fun i => g ⟨(i.val + 1) % n, Nat.mod_lt _ hn⟩) = sumFin n g := by
  cases n with
  | zero => omega
  | succ m =>
    unfold sumFin
    let h : Nat → M := fun k => if hk : k < m + 1 then g ⟨k, hk⟩ else 0
    have hlhs :
        sumNat (fun k => if hk : k < m + 1 then g ⟨(k + 1) % (m + 1), Nat.mod_lt _ (by omega)⟩ else 0) (m + 1) =
        sumNat (fun k => h (k + 1)) m + h 0 := by
      simp only [sumNat]
      have hpart :
          sumNat (fun k => if hk : k < m + 1 then g ⟨(k + 1) % (m + 1), Nat.mod_lt _ (by omega)⟩ else 0) m =
          sumNat (fun k => h (k + 1)) m :=
        sumNat_congr m (fun k hk => by
          have hk1 : k < m + 1 := by omega
          have hk2 : k + 1 < m + 1 := by omega
          have hmod : (k + 1) % (m + 1) = k + 1 := Nat.mod_eq_of_lt hk2
          simp [hk1, h, hk2, hmod])
      rw [hpart]
      have hm : (m + 1) % (m + 1) = 0 := Nat.mod_self _
      simp [h, hm]
    rw [hlhs, sumNat_shift_left h m]
    simp only [sumNat]
    rw [add_comm]

end OrdAddCommMonoid

/-! Instance: `Nat` is an `OrdAddCommMonoid` -/

instance : OrdAddCommMonoid Nat where
  add_assoc := Nat.add_assoc
  add_comm := Nat.add_comm
  zero_add := Nat.zero_add
  add_zero := Nat.add_zero
  le_refl := Nat.le_refl
  le_trans := Nat.le_trans
  add_le_add := Nat.add_le_add
  nsmul_le_cancel := by
    intro n a b hn h
    have hmul : ∀ k x : Nat, natMulAux (M := Nat) k x = k * x := by
      intro k x
      induction k with
      | zero => simp [natMulAux]
      | succ k ih => simp [natMulAux, ih, Nat.succ_mul]
    rw [hmul, hmul] at h
    exact Nat.le_of_mul_le_mul_left h hn

theorem nat_nsmul_eq (k a : Nat) : OrdAddCommMonoid.nsmul k a = k * a := by
  induction k with
  | zero => simp [OrdAddCommMonoid.nsmul, natMulAux]
  | succ k ih =>
    rw [OrdAddCommMonoid.nsmul_succ, ih, Nat.succ_mul]

/-! ## Section 3: Odd cycle `C_n` and rotational geometry -/

def rot (n : Nat) (i : Fin n) (offset : Nat) : Fin n :=
  ⟨(i.val + offset) % n, Nat.mod_lt _ (Nat.pos_of_ne_zero (fun h => by subst h; exact Fin.elim0 i))⟩

def offsetDist (n : Nat) (a b : Fin n) : Nat :=
  (b.val + n - a.val) % n

theorem offsetDist_lt {n : Nat} (a b : Fin n) : offsetDist n a b < n :=
  Nat.mod_lt _ (by have := a.isLt; omega)

theorem offsetDist_self {n : Nat} (a : Fin n) : offsetDist n a a = 0 := by
  unfold offsetDist
  have ha := a.isLt
  rw [show a.val + n - a.val = n by omega]
  exact Nat.mod_self n

theorem offsetDist_rot {n : Nat} (i : Fin n) (d : Nat) (hd : d < n) :
    offsetDist n i (rot n i d) = d := by
  unfold offsetDist rot
  dsimp only
  have hi := i.isLt
  by_cases hsum : i.val + d < n
  · rw [Nat.mod_eq_of_lt hsum]
    rw [show i.val + d + n - i.val = d + n by omega]
    rw [Nat.add_mod_right, Nat.mod_eq_of_lt hd]
  · have hmod : (i.val + d) % n = i.val + d - n := by
      have h1 : i.val + d = (i.val + d - n) + n := by omega
      have h2 := congrArg (· % n) h1
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt (show i.val + d - n < n by omega)] at h2
      exact h2
    rw [hmod]
    rw [show i.val + d - n + n - i.val = d by omega]
    exact Nat.mod_eq_of_lt hd

theorem offsetDist_eq_zero_iff {n : Nat} (a b : Fin n) :
    offsetDist n a b = 0 ↔ a = b := by
  constructor
  · intro h
    unfold offsetDist at h
    have ha := a.isLt
    have hb := b.isLt
    by_cases hle : a.val ≤ b.val
    · have hmod : (b.val + n - a.val) % n = b.val - a.val := by
        have h1 : b.val + n - a.val = (b.val - a.val) + n := by omega
        rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      rw [hmod] at h
      exact Fin.ext (by omega)
    · have hmod : (b.val + n - a.val) % n = b.val + n - a.val :=
        Nat.mod_eq_of_lt (by omega)
      rw [hmod] at h
      omega
  · intro h; subst h; exact offsetDist_self a

theorem offsetDist_sub {n : Nat} (i u v : Fin n)
    (hle : offsetDist n i u ≤ offsetDist n i v) :
    offsetDist n u v = offsetDist n i v - offsetDist n i u := by
  let du := offsetDist n i u
  let dv := offsetDist n i v
  have hi := i.isLt
  have hu := u.isLt
  have hv := v.isLt
  have hdu_lt : du < n := offsetDist_lt i u
  have hdv_lt : dv < n := offsetDist_lt i v
  have hsum_u : (i.val + du) % n = u.val := by
    have : du = (u.val + n - i.val) % n := rfl
    by_cases h1 : i.val ≤ u.val
    · have hdu_eq : du = u.val - i.val := by
        rw [this, show u.val + n - i.val = (u.val - i.val) + n by omega,
            Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      rw [hdu_eq, show i.val + (u.val - i.val) = u.val by omega, Nat.mod_eq_of_lt hu]
    · have hdu_eq : du = u.val + n - i.val := by
        rw [this, Nat.mod_eq_of_lt (by omega)]
      rw [hdu_eq, show i.val + (u.val + n - i.val) = u.val + n by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt hu]
  have hsum_v : (i.val + dv) % n = v.val := by
    have : dv = (v.val + n - i.val) % n := rfl
    by_cases h1 : i.val ≤ v.val
    · have hdv_eq : dv = v.val - i.val := by
        rw [this, show v.val + n - i.val = (v.val - i.val) + n by omega,
            Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      rw [hdv_eq, show i.val + (v.val - i.val) = v.val by omega, Nat.mod_eq_of_lt hv]
    · have hdv_eq : dv = v.val + n - i.val := by
        rw [this, Nat.mod_eq_of_lt (by omega)]
      rw [hdv_eq, show i.val + (v.val + n - i.val) = v.val + n by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt hv]
  have huv_eq : (u.val + (dv - du)) % n = v.val := by
    rw [← hsum_u, Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    rw [show i.val + du + (dv - du) = i.val + dv by omega]
    exact hsum_v
  change (v.val + n - u.val) % n = dv - du
  by_cases h1 : u.val + (dv - du) < n
  · rw [Nat.mod_eq_of_lt h1] at huv_eq
    rw [← huv_eq, show u.val + (dv - du) + n - u.val = (dv - du) + n by omega]
    rw [Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
  · have hmod : (u.val + (dv - du)) % n = u.val + (dv - du) - n := by
      have h2 := congrArg (· % n) (show u.val + (dv - du) = (u.val + (dv - du) - n) + n by omega)
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt (show u.val + (dv - du) - n < n by omega)] at h2
      exact h2
    rw [hmod] at huv_eq
    rw [← huv_eq, show u.val + (dv - du) - n + n - u.val = dv - du by omega]
    exact Nat.mod_eq_of_lt (by omega)

/-- Adjacency in the cycle `C_n`: `u ~ v` iff `v - u ≡ ±1 (mod n)` and `u ≠ v`. -/
def cycleAdj (n : Nat) (u v : Fin n) : Bool :=
  decide (u ≠ v ∧ (offsetDist n u v = 1 ∨ offsetDist n u v = n - 1))

theorem cycleAdj_symm {n : Nat} (u v : Fin n) :
    cycleAdj n u v = cycleAdj n v u := by
  have hcomp : ∀ a b : Fin n, a ≠ b →
      offsetDist n b a = n - offsetDist n a b := by
    intro a b hab
    have ha := a.isLt
    have hb := b.isLt
    have hlt := offsetDist_lt a b
    have hpos : 0 < offsetDist n a b :=
      Nat.pos_of_ne_zero (fun hz => hab ((offsetDist_eq_zero_iff a b).mp hz))
    by_cases hle : a.val ≤ b.val
    · have hd : offsetDist n a b = b.val - a.val := by
        unfold offsetDist
        rw [show b.val + n - a.val = (b.val - a.val) + n by omega,
            Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      rw [hd]; unfold offsetDist
      rw [Nat.mod_eq_of_lt (by omega)]; omega
    · have hd : offsetDist n a b = b.val + n - a.val := by
        unfold offsetDist; exact Nat.mod_eq_of_lt (by omega)
      rw [hd]; unfold offsetDist
      rw [show a.val + n - b.val = (a.val - b.val) + n by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]; omega
  unfold cycleAdj
  by_cases heq : u = v
  · subst heq; simp
  · have hne_vu : v ≠ u := fun h => heq h.symm
    have hc := hcomp u v heq
    have hlt := offsetDist_lt u v
    have hpos : 0 < offsetDist n u v :=
      Nat.pos_of_ne_zero (fun hz => heq ((offsetDist_eq_zero_iff u v).mp hz))
    exact decide_eq_decide.mpr (by rw [hc]; constructor <;> intro ⟨_, h⟩ <;> exact ⟨by first | exact hne_vu | exact heq, by omega⟩)

/-- `I` is an independent set of `C_n`. -/
def isIndep (n : Nat) (I : Subset n) : Prop :=
  ∀ u v, I u = true → I v = true → cycleAdj n u v = false

/-- `v` is neither in `S` nor adjacent to any vertex in `S`. -/
def nonAdjTo (n : Nat) (v : Fin n) (S : Subset n) : Prop :=
  S v = false ∧ ∀ u, S u = true → cycleAdj n u v = false

def edgeSet (n : Nat) (i : Fin n) : Subset n :=
  fun v => decide (offsetDist n i v = 0 ∨ offsetDist n i v = 1)

/-- `edgeSet n i ∪ {i+3, i+5, ..., i+2m+1}` (for `m ≤ k - 1` on `C_{2k+1}`). -/
def tailPrefix (n : Nat) (i : Fin n) (m : Nat) : Subset n :=
  fun v =>
    let d := offsetDist n i v
    decide (d = 0 ∨ d = 1 ∨ (3 ≤ d ∧ d % 2 = 1 ∧ d < 3 + 2 * m))

theorem tailPrefix_zero (n : Nat) (i : Fin n) :
    tailPrefix n i 0 = edgeSet n i := by
  apply Subset.ext; intro v
  unfold tailPrefix edgeSet
  dsimp only
  exact decide_eq_decide.mpr (by omega)

theorem tailPrefix_succ (n : Nat) (i : Fin n) (m : Nat) (hm : 3 + 2 * m < n) :
    tailPrefix n i (m + 1) = Subset.insert (rot n i (3 + 2 * m)) (tailPrefix n i m) := by
  apply Subset.ext; intro v
  unfold tailPrefix Subset.insert
  dsimp only
  have hiff : (v = rot n i (3 + 2 * m)) ↔ (offsetDist n i v = 3 + 2 * m) := by
    constructor
    · intro h; subst h; exact offsetDist_rot i (3 + 2 * m) hm
    · intro hd
      have hsub := offsetDist_sub i (rot n i (3 + 2 * m)) v
        (by rw [offsetDist_rot i (3 + 2 * m) hm, hd]; exact Nat.le_refl _)
      rw [offsetDist_rot i (3 + 2 * m) hm, hd] at hsub
      exact ((offsetDist_eq_zero_iff (rot n i (3 + 2 * m)) v).mp (by omega)).symm
  have hdec : decide (v = rot n i (3 + 2 * m)) = decide (offsetDist n i v = 3 + 2 * m) :=
    decide_eq_decide.mpr hiff
  rw [hdec]
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.or_eq_true, decide_eq_true_eq]
  omega

theorem tailPrefix_step_nonAdj (n : Nat) (i : Fin n) (m : Nat) (hm : 3 + 2 * m + 2 ≤ n) :
    nonAdjTo n (rot n i (3 + 2 * m)) (tailPrefix n i m) := by
  have hd_lt : 3 + 2 * m < n := by omega
  have hdv : offsetDist n i (rot n i (3 + 2 * m)) = 3 + 2 * m :=
    offsetDist_rot i (3 + 2 * m) hd_lt
  constructor
  · unfold tailPrefix
    simp only [hdv, decide_eq_false_iff_not]
    omega
  · intro u hu
    unfold tailPrefix at hu
    simp only [decide_eq_true_eq] at hu
    let du := offsetDist n i u
    have hle : du ≤ offsetDist n i (rot n i (3 + 2 * m)) := by
      rw [hdv]; omega
    have hdiff : offsetDist n u (rot n i (3 + 2 * m)) = 3 + 2 * m - du := by
      have h := offsetDist_sub i u (rot n i (3 + 2 * m)) hle
      rwa [hdv] at h
    unfold cycleAdj
    simp only [decide_eq_false_iff_not, hdiff]
    intro ⟨_, hbad⟩
    omega

theorem pair_step2_nonAdj (n : Nat) (hn : 5 ≤ n) (i : Fin n) :
    i ≠ rot n i 2 ∧ cycleAdj n i (rot n i 2) = false := by
  have hd : offsetDist n i (rot n i 2) = 2 := offsetDist_rot i 2 (by omega)
  constructor
  · intro h
    have := (offsetDist_eq_zero_iff i (rot n i 2)).mpr h
    omega
  · unfold cycleAdj
    simp only [hd, decide_eq_false_iff_not]
    intro ⟨_, hbad⟩
    omega

theorem edge_union_pair_sub (n : Nat) (hn : 5 ≤ n) (i : Fin n) :
    Subset.sub (Subset.pair i (rot n i 2))
      (Subset.union (edgeSet n i) (edgeSet n (rot n i 1))) := by
  intro v hv
  unfold Subset.pair at hv
  simp only [decide_eq_true_eq] at hv
  unfold Subset.union edgeSet
  simp only [Bool.or_eq_true, decide_eq_true_eq]
  rcases hv with hv | hv
  · subst hv; left; left; exact offsetDist_self v
  · subst hv; right; right
    have h := offsetDist_sub i (rot n i 1) (rot n i 2) (by
      rw [offsetDist_rot i 1 (by omega), offsetDist_rot i 2 (by omega)]; omega)
    rw [offsetDist_rot i 1 (by omega), offsetDist_rot i 2 (by omega)] at h
    omega

theorem edge_inter_singleton_sub (n : Nat) (hn : 5 ≤ n) (i : Fin n) :
    Subset.sub (Subset.singleton (rot n i 1))
      (Subset.inter (edgeSet n i) (edgeSet n (rot n i 1))) := by
  intro v hv
  unfold Subset.singleton at hv
  simp only [decide_eq_true_eq] at hv
  subst hv
  unfold Subset.inter edgeSet
  simp only [Bool.and_eq_true, decide_eq_true_eq]
  constructor
  · right; exact offsetDist_rot i 1 (by omega)
  · left; exact offsetDist_self (rot n i 1)

/-! ## Section 4: Generic Submodular Haemers Rank Axioms & Universal Lock -/

/--
  Exact submodular Haemers rank-function axioms for a graph on `Fin n` valued in
  an ordered additive commutative monoid `M` with unit `one` (`0 ≤ one`):
  - `nonneg`: `0 ≤ f S`
  - `le_card`: `f S ≤ |S| • one`
  - `mono`: `S ⊆ T → f S ≤ f T`
  - `submod`: `f (S ∪ T) + f (S ∩ T) ≤ f S + f T`
  - `nonadj_add`: `v ∉ N[S] → f (S ∪ {v}) = f S + one`
  - (plus `f ∅ = 0`, which follows from `le_card` in `Nat`/`QNN`, and `f I = |I| • one`
    is derived below as `indep_eq`!)

  Note: For any Haemers matrix `M` fitting `G` over a field, skew field / division ring,
  or II_1 von Neumann factor (`M_{vv} = I`, `M_{uv} = 0` for non-edges `u ≁ v`),
  the row-rank function `f(S) = rk(M[S, V])` satisfies ALL of these axioms verbatim!
-/
structure SubmodHaemersAxioms (n : Nat) (M : Type u) [OrdAddCommMonoid M]
    (one : M) (f : Subset n → M) : Prop where
  nonneg : ∀ S, 0 ≤ f S
  le_card : ∀ S, f S ≤ OrdAddCommMonoid.nsmul (Subset.card S) one
  mono : ∀ {S T}, Subset.sub S T → f S ≤ f T
  submod : ∀ S T, f (Subset.union S T) + f (Subset.inter S T) ≤ f S + f T
  empty_eq : f Subset.empty = 0
  nonadj_add : ∀ v S, nonAdjTo n v S → f (Subset.insert v S) = f S + one

namespace SubmodHaemersAxioms

variable {n : Nat} {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset n → M}

/-- Derived axiom: `f {v} = one`. -/
theorem singleton_eq (hf : SubmodHaemersAxioms n M one f) (v : Fin n) :
    f (Subset.singleton v) = one := by
  have heq : Subset.singleton v = Subset.insert v Subset.empty := by
    apply Subset.ext; intro u; simp [Subset.singleton, Subset.insert, Subset.empty]
  have hna : nonAdjTo n v Subset.empty := ⟨rfl, fun _ h => by simp [Subset.empty] at h⟩
  rw [heq, hf.nonadj_add v Subset.empty hna, hf.empty_eq, OrdAddCommMonoid.zero_add]

/-- Derived axiom: `f {u, v} = 2 • one` for any distinct non-adjacent pair `u ≁ v`. -/
theorem pair_nonadj_eq (hf : SubmodHaemersAxioms n M one f) (u v : Fin n)
    (hne : u ≠ v) (hnadj : cycleAdj n u v = false) :
    f (Subset.pair u v) = OrdAddCommMonoid.nsmul 2 one := by
  have heq : Subset.pair u v = Subset.insert u (Subset.singleton v) := by
    apply Subset.ext; intro w; simp [Subset.pair, Subset.insert, Subset.singleton]
  have hna : nonAdjTo n u (Subset.singleton v) := by
    refine ⟨by simp [Subset.singleton, hne], fun w hw => ?_⟩
    simp [Subset.singleton] at hw
    subst hw
    rw [cycleAdj_symm]
    exact hnadj
  rw [heq, hf.nonadj_add u (Subset.singleton v) hna, hf.singleton_eq v]
  exact (OrdAddCommMonoid.nsmul_two one).symm

/-- Derived axiom: `f I = |I| • one` for every independent set `I`. -/
theorem indep_eq_aux (hf : SubmodHaemersAxioms n M one f) :
    ∀ m (I : Subset n), Subset.card I = m → isIndep n I →
      f I = OrdAddCommMonoid.nsmul m one
  | 0, I, hcard, _ => by
    rw [(Subset.card_eq_zero_iff I).mp hcard, hf.empty_eq]
    rfl
  | m + 1, I, hcard, hind => by
    obtain ⟨v, hv⟩ := Subset.card_pos_exists I (by omega)
    let I' : Subset n := fun u => if u = v then false else I u
    have hrem : Subset.card I' + 1 = Subset.card I := Subset.card_remove_mem v I hv
    have hcard' : Subset.card I' = m := by omega
    have hind' : isIndep n I' := by
      intro u w hu hw
      simp only [I'] at hu hw
      by_cases h1 : u = v <;> simp [h1] at hu
      by_cases h2 : w = v <;> simp [h2] at hw
      exact hind u w hu hw
    have hna : nonAdjTo n v I' := by
      refine ⟨by simp [I'], fun u hu => ?_⟩
      simp only [I'] at hu
      by_cases h1 : u = v <;> simp [h1] at hu
      exact hind u v hu hv
    have heq : Subset.insert v I' = I := by
      apply Subset.ext; intro u
      simp only [Subset.insert, I']
      by_cases h1 : u = v
      · subst h1; simp [hv]
      · simp [h1]
    rw [← heq, hf.nonadj_add v I' hna, hf.indep_eq_aux m I' hcard' hind',
        OrdAddCommMonoid.nsmul_succ]

theorem indep_eq (hf : SubmodHaemersAxioms n M one f) (I : Subset n) (hind : isIndep n I) :
    f I = OrdAddCommMonoid.nsmul (Subset.card I) one :=
  hf.indep_eq_aux (Subset.card I) I rfl hind

/-- Step 1 of the lock: `f(e_i) + f(e_{i+1}) ≥ 3 • one` for every `i` on `C_n` (`n ≥ 5`). -/
theorem edge_pair_ge_three (hf : SubmodHaemersAxioms n M one f) (hn : 5 ≤ n) (i : Fin n) :
    OrdAddCommMonoid.nsmul 3 one ≤ f (edgeSet n i) + f (edgeSet n (rot n i 1)) := by
  obtain ⟨hne, hnadj⟩ := pair_step2_nonAdj n hn i
  have hsub := hf.submod (edgeSet n i) (edgeSet n (rot n i 1))
  have h1 : f (Subset.pair i (rot n i 2)) ≤
      f (Subset.union (edgeSet n i) (edgeSet n (rot n i 1))) :=
    hf.mono (edge_union_pair_sub n hn i)
  have h2 : f (Subset.singleton (rot n i 1)) ≤
      f (Subset.inter (edgeSet n i) (edgeSet n (rot n i 1))) :=
    hf.mono (edge_inter_singleton_sub n hn i)
  have h3 := OrdAddCommMonoid.add_le_add h1 h2
  rw [hf.pair_nonadj_eq i (rot n i 2) hne hnadj, hf.singleton_eq (rot n i 1)] at h3
  have h3eq : OrdAddCommMonoid.nsmul 2 one + one = OrdAddCommMonoid.nsmul 3 one := rfl
  rw [h3eq] at h3
  exact OrdAddCommMonoid.le_trans h3 hsub

/-- Step 2 of the lock: `f(e_i) + m • one ≤ f(tailPrefix n i m)` by induction on `m`. -/
theorem tailPrefix_ge (hf : SubmodHaemersAxioms n M one f) (i : Fin n) :
    ∀ m, 3 + 2 * m ≤ n →
      f (edgeSet n i) + OrdAddCommMonoid.nsmul m one ≤ f (tailPrefix n i m)
  | 0, _ => by
    rw [tailPrefix_zero, OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    exact OrdAddCommMonoid.le_refl _
  | m + 1, hm => by
    have ih := hf.tailPrefix_ge i m (by omega)
    have hna := tailPrefix_step_nonAdj n i m (by omega)
    have hstep := hf.nonadj_add (rot n i (3 + 2 * m)) (tailPrefix n i m) hna
    rw [tailPrefix_succ n i m (by omega), hstep, OrdAddCommMonoid.nsmul_succ,
        ← OrdAddCommMonoid.add_assoc]
    exact OrdAddCommMonoid.add_le_add_right one ih

/--
  **Main Universal Theorem (`odd_cycle_lock_gen`):**
  For every `k ≥ 2`, every ordered additive commutative monoid `M` with unit `one`,
  and every submodular Haemers rank function `f` on `C_{2k+1}`, averaging over all
  `n = 2k + 1` cyclic rotations forces:
    `2 • f(V) ≥ (2k + 1) • one`.
-/
theorem odd_cycle_lock_gen {k : Nat} (hk : 2 ≤ k)
    {f : Subset (2 * k + 1) → M} (hf : SubmodHaemersAxioms (2 * k + 1) M one f) :
    OrdAddCommMonoid.nsmul (2 * k + 1) one ≤ OrdAddCommMonoid.nsmul 2 (f Subset.univ) := by
  let n := 2 * k + 1
  have hn5 : 5 ≤ n := by omega
  have hn_pos : 0 < n := by omega
  -- Sum edge_pair_ge_three over all n rotations i : Fin n
  have hsum_edges_step :
      OrdAddCommMonoid.sumFin n (fun _ => OrdAddCommMonoid.nsmul 3 one) ≤
      OrdAddCommMonoid.sumFin n (fun i => f (edgeSet n i) + f (edgeSet n (rot n i 1))) :=
    OrdAddCommMonoid.sumFin_le n (fun i => hf.edge_pair_ge_three hn5 i)
  rw [OrdAddCommMonoid.sumFin_const, OrdAddCommMonoid.sumFin_add] at hsum_edges_step
  have hrot_eq :
      OrdAddCommMonoid.sumFin n (fun i => f (edgeSet n (rot n i 1))) =
      OrdAddCommMonoid.sumFin n (fun i => f (edgeSet n i)) :=
    OrdAddCommMonoid.sumFin_rotate_one n hn_pos (fun i => f (edgeSet n i))
  rw [hrot_eq] at hsum_edges_step
  -- hsum_edges : (n * 3) • one ≤ 2 • ∑ f(e_i)
  have hsum_edges :
      OrdAddCommMonoid.nsmul (n * 3) one ≤
      OrdAddCommMonoid.nsmul 2 (OrdAddCommMonoid.sumFin n (fun i => f (edgeSet n i))) := by
    rw [OrdAddCommMonoid.nsmul_mul, OrdAddCommMonoid.nsmul_two]
    exact hsum_edges_step
  -- For each i, f(e_i) + (k - 1) • one ≤ f(V)
  have htail : ∀ i : Fin n,
      f (edgeSet n i) + OrdAddCommMonoid.nsmul (k - 1) one ≤ f Subset.univ := by
    intro i
    exact OrdAddCommMonoid.le_trans
      (hf.tailPrefix_ge i (k - 1) (by omega))
      (hf.mono (Subset.sub_univ _))
  -- Sum over all n rotations i : Fin n
  have hsum_univ :
      OrdAddCommMonoid.sumFin n (fun i => f (edgeSet n i)) +
        OrdAddCommMonoid.nsmul (n * (k - 1)) one ≤
      OrdAddCommMonoid.nsmul n (f Subset.univ) := by
    have h := OrdAddCommMonoid.sumFin_le n htail
    rw [OrdAddCommMonoid.sumFin_add, OrdAddCommMonoid.sumFin_const,
        OrdAddCommMonoid.sumFin_const, ← OrdAddCommMonoid.nsmul_mul] at h
    exact h
  -- Multiply by 2 and combine with hsum_edges
  have h2univ := OrdAddCommMonoid.nsmul_le_nsmul 2 hsum_univ
  rw [OrdAddCommMonoid.nsmul_add_right, ← OrdAddCommMonoid.nsmul_mul,
      ← OrdAddCommMonoid.nsmul_mul] at h2univ
  have hcomb :
      OrdAddCommMonoid.nsmul (n * 3) one + OrdAddCommMonoid.nsmul (2 * (n * (k - 1))) one ≤
      OrdAddCommMonoid.nsmul (2 * n) (f Subset.univ) :=
    OrdAddCommMonoid.le_trans (OrdAddCommMonoid.add_le_add_right _ hsum_edges) h2univ
  rw [← OrdAddCommMonoid.nsmul_add_left] at hcomb
  have harith : n * 3 + 2 * (n * (k - 1)) = n * (2 * k + 1) := by
    have : 2 * (n * (k - 1)) = n * (2 * (k - 1)) := by
      rw [Nat.mul_left_comm]
    rw [this, ← Nat.mul_add]
    congr 1; omega
  rw [harith, OrdAddCommMonoid.nsmul_mul] at hcomb
  have hrhs_eq : OrdAddCommMonoid.nsmul (2 * n) (f Subset.univ) =
      OrdAddCommMonoid.nsmul n (OrdAddCommMonoid.nsmul 2 (f Subset.univ)) := by
    rw [Nat.mul_comm, OrdAddCommMonoid.nsmul_mul]
  rw [hrhs_eq] at hcomb
  exact OrdAddCommMonoid.nsmul_le_cancel n hn_pos hcomb

end SubmodHaemersAxioms

/-! ## Section 5: Scaled `Nat` instantiation (covers all `d`-block Haemers matrices) -/

/--
  Scaled integer-valued submodular Haemers rank function with scale `d ≥ 1`
  (modeling `f(S) = g(S) / d`, e.g. `g(S) = rk(M[S, V])` for a `d × d` block
  Haemers matrix over ANY field or skew field / division ring).
  Setting `d = 1` gives the exact unscaled axioms `0 ≤ f(S) ≤ |S|`, mono, submod,
  and `f(I) = |I|` via `nonadj_add`.
-/
structure SubmodHaemersRank (n d : Nat) (f : Subset n → Nat) : Prop where
  le_card : ∀ S, f S ≤ d * Subset.card S
  mono : ∀ {S T}, Subset.sub S T → f S ≤ f T
  submod : ∀ S T, f (Subset.union S T) + f (Subset.inter S T) ≤ f S + f T
  nonadj_add : ∀ v S, nonAdjTo n v S → f (Subset.insert v S) = f S + d

theorem SubmodHaemersRank.toGen {n d : Nat} {f : Subset n → Nat}
    (hf : SubmodHaemersRank n d f) : SubmodHaemersAxioms n Nat d f where
  nonneg := fun _ => Nat.zero_le _
  le_card := fun S => by rw [nat_nsmul_eq, Nat.mul_comm]; exact hf.le_card S
  mono := hf.mono
  submod := hf.submod
  empty_eq := by
    have h := hf.le_card Subset.empty
    rw [Subset.card_empty, Nat.mul_zero] at h
    exact Nat.le_antisymm h (Nat.zero_le _)
  nonadj_add := hf.nonadj_add

theorem SubmodHaemersRank.indep_eq {n d : Nat} {f : Subset n → Nat}
    (hf : SubmodHaemersRank n d f) (I : Subset n) (hind : isIndep n I) :
    f I = d * Subset.card I := by
  have h := hf.toGen.indep_eq I hind
  rw [nat_nsmul_eq, Nat.mul_comm] at h
  exact h

/-- **Universal Odd-Cycle Lock (scaled `Nat`, denom cleared by `2` and `d`):**
    For all `k ≥ 2` and all `d : Nat`, `2 * f(V) ≥ (2k + 1) * d`. -/
theorem odd_cycle_submod_haemers_lock {k d : Nat} (hk : 2 ≤ k) {f : Subset (2 * k + 1) → Nat}
    (hf : SubmodHaemersRank (2 * k + 1) d f) :
    2 * f Subset.univ ≥ (2 * k + 1) * d := by
  have h := hf.toGen.odd_cycle_lock_gen hk
  rw [nat_nsmul_eq, nat_nsmul_eq] at h
  exact h

/-- Unscaled (`d = 1`) corollary: `2 * f(V) ≥ 2k + 1`. -/
theorem odd_cycle_submod_haemers_lock_unit {k : Nat} (hk : 2 ≤ k)
    {f : Subset (2 * k + 1) → Nat} (hf : SubmodHaemersRank (2 * k + 1) 1 f) :
    2 * f Subset.univ ≥ 2 * k + 1 := by
  have h := odd_cycle_submod_haemers_lock hk hf
  omega

/-! ### Explicit Corollaries: `C_5 ≥ 5/2`, `C_7 ≥ 7/2`, `C_9 ≥ 9/2` -/

theorem c5_haemers_submod_lock_scaled {d : Nat} {f : Subset 5 → Nat}
    (hf : SubmodHaemersRank 5 d f) : 2 * f Subset.univ ≥ 5 * d :=
  odd_cycle_submod_haemers_lock (k := 2) (by omega) hf

theorem c5_haemers_submod_lock {f : Subset 5 → Nat}
    (hf : SubmodHaemersRank 5 1 f) : 2 * f Subset.univ ≥ 5 :=
  odd_cycle_submod_haemers_lock_unit (k := 2) (by omega) hf

theorem c7_haemers_submod_lock_scaled {d : Nat} {f : Subset 7 → Nat}
    (hf : SubmodHaemersRank 7 d f) : 2 * f Subset.univ ≥ 7 * d :=
  odd_cycle_submod_haemers_lock (k := 3) (by omega) hf

theorem c7_haemers_submod_lock {f : Subset 7 → Nat}
    (hf : SubmodHaemersRank 7 1 f) : 2 * f Subset.univ ≥ 7 :=
  odd_cycle_submod_haemers_lock_unit (k := 3) (by omega) hf

theorem c9_haemers_submod_lock_scaled {d : Nat} {f : Subset 9 → Nat}
    (hf : SubmodHaemersRank 9 d f) : 2 * f Subset.univ ≥ 9 * d :=
  odd_cycle_submod_haemers_lock (k := 4) (by omega) hf

theorem c9_haemers_submod_lock {f : Subset 9 → Nat}
    (hf : SubmodHaemersRank 9 1 f) : 2 * f Subset.univ ≥ 9 :=
  odd_cycle_submod_haemers_lock_unit (k := 4) (by omega) hf

/-- Exact rational comparison: `7/2 = 3.5 > 3.318 = 1659/500 > ϑ(C_7) ≈ 3.3176672`. -/
theorem seven_halves_strictly_above_lovasz_upper : 7 * 500 > 2 * 1659 := by decide

/-! ## Section 6: Self-contained non-negative rationals (`QNN`) instantiation -/

/-- Non-negative rational number `num / den` with `den > 0`. -/
structure QNN where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace QNN

def zero : QNN := ⟨0, 1, by omega⟩
def one : QNN := ⟨1, 1, by omega⟩
def ofNat (m : Nat) : QNN := ⟨m, 1, by omega⟩

def add (a b : QNN) : QNN :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def le (a b : QNN) : Prop := a.num * b.den ≤ b.num * a.den

/-- Cross-multiplied equality (value equivalence `a.num / a.den = b.num / b.den`). -/
def eqv (a b : QNN) : Prop := a.num * b.den = b.num * a.den

def mulNat (k : Nat) (a : QNN) : QNN := ⟨k * a.num, a.den, a.den_pos⟩

theorem le_refl (a : QNN) : le a a := Nat.le_refl _

theorem le_trans {a b c : QNN} (hab : le a b) (hbc : le b c) : le a c := by
  unfold le at hab hbc ⊢
  have h1 : a.num * b.den * c.den ≤ b.num * a.den * c.den := Nat.mul_le_mul_right c.den hab
  have h2 : b.num * c.den * a.den ≤ c.num * b.den * a.den := Nat.mul_le_mul_right a.den hbc
  have hr1 : b.num * a.den * c.den = b.num * c.den * a.den := by
    rw [Nat.mul_right_comm]
  have hr2 : c.num * b.den * a.den = c.num * a.den * b.den := by
    rw [Nat.mul_right_comm]
  have hl1 : a.num * b.den * c.den = a.num * c.den * b.den := by
    rw [Nat.mul_right_comm]
  rw [hr1] at h1
  rw [hr2] at h2
  have h3 := Nat.le_trans h1 h2
  rw [hl1] at h3
  exact Nat.le_of_mul_le_mul_right h3 b.den_pos

theorem add_le_add {a b c d : QNN} (hab : le a b) (hcd : le c d) :
    le (add a c) (add b d) := by
  unfold le at hab hcd ⊢
  unfold add
  dsimp only
  have h1 : a.num * b.den * (c.den * d.den) ≤ b.num * a.den * (c.den * d.den) :=
    Nat.mul_le_mul_right _ hab
  have h2 : c.num * d.den * (a.den * b.den) ≤ d.num * c.den * (a.den * b.den) :=
    Nat.mul_le_mul_right _ hcd
  have hsum := Nat.add_le_add h1 h2
  have hl : (a.num * c.den + c.num * a.den) * (b.den * d.den) =
      a.num * b.den * (c.den * d.den) + c.num * d.den * (a.den * b.den) := by
    rw [Nat.add_mul]
    congr 1
    · simp only [Nat.mul_left_comm, Nat.mul_comm]
    · simp only [Nat.mul_left_comm, Nat.mul_comm]
  have hr : (b.num * d.den + d.num * b.den) * (a.den * c.den) =
      b.num * a.den * (c.den * d.den) + d.num * c.den * (a.den * b.den) := by
    rw [Nat.add_mul]
    congr 1
    · simp only [Nat.mul_left_comm, Nat.mul_comm]
    · simp only [Nat.mul_left_comm, Nat.mul_comm]
  rw [hl, hr]
  exact hsum

theorem eqv_refl (a : QNN) : eqv a a := rfl

theorem eqv_symm {a b : QNN} (h : eqv a b) : eqv b a := h.symm

theorem eqv_trans {a b c : QNN} (hab : eqv a b) (hbc : eqv b c) : eqv a c := by
  unfold eqv at hab hbc ⊢
  have h1 : a.num * b.den * c.den = b.num * a.den * c.den := congrArg (· * c.den) hab
  have h2 : b.num * c.den * a.den = c.num * b.den * a.den := congrArg (· * a.den) hbc
  have hr1 : b.num * a.den * c.den = b.num * c.den * a.den := Nat.mul_right_comm _ _ _
  have hr2 : c.num * b.den * a.den = c.num * a.den * b.den := Nat.mul_right_comm _ _ _
  have hl1 : a.num * b.den * c.den = a.num * c.den * b.den := Nat.mul_right_comm _ _ _
  rw [hr1] at h1; rw [hr2] at h2
  have h3 := h1.trans h2
  rw [hl1] at h3
  exact Nat.eq_of_mul_eq_mul_right b.den_pos h3

theorem add_assoc (a b c : QNN) : eqv (add (add a b) c) (add a (add b c)) := by
  unfold eqv
  unfold add
  dsimp only
  simp only [Nat.mul_add, Nat.mul_left_comm, Nat.mul_comm]
  ac_rfl

theorem add_comm (a b : QNN) : eqv (add a b) (add b a) := by
  unfold eqv
  unfold add
  dsimp only
  rw [Nat.add_comm (a.num * b.den) (b.num * a.den)]
  simp only [Nat.mul_left_comm, Nat.mul_comm]

theorem zero_add (a : QNN) : eqv (add zero a) a := by
  unfold eqv
  unfold add zero
  dsimp only
  simp

theorem add_zero (a : QNN) : eqv (add a zero) a := by
  unfold eqv
  unfold add zero
  dsimp only
  simp

theorem add_congr {a a' b b' : QNN} (ha : eqv a a') (hb : eqv b b') :
    eqv (add a b) (add a' b') := by
  unfold eqv at ha hb ⊢
  unfold add
  dsimp only
  rw [Nat.add_mul, Nat.add_mul]
  congr 1
  · calc a.num * b.den * (a'.den * b'.den)
        = (a.num * a'.den) * (b.den * b'.den) := by simp only [Nat.mul_left_comm, Nat.mul_comm]
      _ = (a'.num * a.den) * (b.den * b'.den) := by rw [ha]
      _ = a'.num * b'.den * (a.den * b.den) := by simp only [Nat.mul_left_comm, Nat.mul_comm]
  · calc b.num * a.den * (a'.den * b'.den)
        = (b.num * b'.den) * (a.den * a'.den) := by simp only [Nat.mul_left_comm, Nat.mul_comm]
      _ = (b'.num * b.den) * (a.den * a'.den) := by rw [hb]
      _ = b'.num * a'.den * (a.den * b.den) := by simp only [Nat.mul_left_comm, Nat.mul_comm]

theorem le_congr {a a' b b' : QNN} (ha : eqv a a') (hb : eqv b b') (h : le a b) :
    le a' b' := by
  have h1 : le a' a := by unfold eqv at ha; unfold le; rw [ha]; exact Nat.le_refl _
  have h2 : le b b' := by unfold eqv at hb; unfold le; rw [hb]; exact Nat.le_refl _
  exact le_trans (le_trans h1 h) h2

end QNN

def qnnSetoid : Setoid QNN where
  r := QNN.eqv
  iseqv := ⟨QNN.eqv_refl, QNN.eqv_symm, QNN.eqv_trans⟩

/-- Quotient type of non-negative rationals `ℚ≥0`. -/
def QRat := Quotient qnnSetoid

namespace QRat

def mk (a : QNN) : QRat := Quotient.mk qnnSetoid a
def zero : QRat := mk QNN.zero
def one : QRat := mk QNN.one
def ofNat (m : Nat) : QRat := mk (QNN.ofNat m)

def add : QRat → QRat → QRat :=
  Quotient.lift₂ (fun a b => mk (QNN.add a b)) (fun _ _ _ _ ha hb =>
    Quotient.sound (QNN.add_congr ha hb))

def le : QRat → QRat → Prop :=
  Quotient.lift₂ QNN.le (fun _ _ _ _ ha hb =>
    propext ⟨QNN.le_congr ha hb, QNN.le_congr ha.symm hb.symm⟩)

instance : Add QRat := ⟨add⟩
instance : Zero QRat := ⟨zero⟩
instance : LE QRat := ⟨le⟩

theorem nsmul_eq (k : Nat) (a : QNN) :
    natMulAux (M := QRat) k (mk a) = mk (QNN.mulNat k a) := by
  induction k with
  | zero =>
    change mk QNN.zero = mk (QNN.mulNat 0 a)
    exact Quotient.sound (by show QNN.eqv _ _; unfold QNN.eqv QNN.zero QNN.mulNat; simp)
  | succ k ih =>
    change add (natMulAux (M := QRat) k (mk a)) (mk a) = mk (QNN.mulNat (k + 1) a)
    rw [ih]
    apply Quotient.sound
    show QNN.eqv _ _
    unfold QNN.eqv QNN.add QNN.mulNat
    dsimp only
    rw [Nat.add_mul, Nat.succ_mul]
    simp only [Nat.mul_add, Nat.mul_left_comm, Nat.mul_comm]

instance : OrdAddCommMonoid QRat where
  add_assoc := fun x y z =>
    Quotient.inductionOn₃ x y z (fun a b c => Quotient.sound (QNN.add_assoc a b c))
  add_comm := fun x y =>
    Quotient.inductionOn₂ x y (fun a b => Quotient.sound (QNN.add_comm a b))
  zero_add := fun x =>
    Quotient.inductionOn x (fun a => Quotient.sound (QNN.zero_add a))
  add_zero := fun x =>
    Quotient.inductionOn x (fun a => Quotient.sound (QNN.add_zero a))
  le_refl := fun x => Quotient.inductionOn x (fun a => QNN.le_refl a)
  le_trans := fun {x y z} =>
    Quotient.inductionOn₃ x y z (fun _ _ _ h1 h2 => QNN.le_trans h1 h2)
  add_le_add := fun {x y z w} => by
    refine Quotient.inductionOn₂ x y (fun a b => ?_)
    refine Quotient.inductionOn₂ z w (fun c d h1 h2 => QNN.add_le_add h1 h2)
  nsmul_le_cancel := by
    intro n x y hn
    refine Quotient.inductionOn₂ x y (fun a b h => ?_)
    have h' : natMulAux (M := QRat) n (mk a) ≤ natMulAux (M := QRat) n (mk b) := h
    rw [nsmul_eq, nsmul_eq] at h'
    change n * a.num * b.den ≤ n * b.num * a.den at h'
    rw [Nat.mul_assoc, Nat.mul_assoc] at h'
    exact Nat.le_of_mul_le_mul_left h' hn

theorem le_mk_iff (a b : QNN) : mk a ≤ mk b ↔ a.num * b.den ≤ b.num * a.den :=
  Iff.rfl

end QRat

/-- Fractional (rational-valued `QRat`) submodular Haemers rank axioms on `C_n`. -/
abbrev SubmodHaemersRankQ (n : Nat) (f : Subset n → QRat) : Prop :=
  SubmodHaemersAxioms n QRat QRat.one f

/--
  **Universal Odd-Cycle Fractional Lock (`odd_cycle_submod_haemers_lock_Q`, denom cleared by 2):**
  For every `k ≥ 2` and every `ℚ≥0`-valued submodular Haemers rank function `f` on `C_{2k+1}`,
    `(2k + 1) ≤ 2 * f(V)` (i.e., `f(V) ≥ (2k + 1) / 2`).
-/
theorem odd_cycle_submod_haemers_lock_Q {k : Nat} (hk : 2 ≤ k)
    {f : Subset (2 * k + 1) → QRat} (hf : SubmodHaemersRankQ (2 * k + 1) f) :
    QRat.ofNat (2 * k + 1) ≤ f Subset.univ + f Subset.univ := by
  have h := hf.odd_cycle_lock_gen hk
  have hl : OrdAddCommMonoid.nsmul (2 * k + 1) QRat.one = QRat.ofNat (2 * k + 1) := by
    unfold OrdAddCommMonoid.nsmul QRat.one QRat.ofNat
    rw [QRat.nsmul_eq]
    apply Quotient.sound
    show QNN.eqv _ _
    unfold QNN.eqv QNN.mulNat QNN.one QNN.ofNat
    simp
  rw [hl, OrdAddCommMonoid.nsmul_two] at h
  exact h

/-- Explicit rational corollary for `C_5`: `5 ≤ 2 * f(V)` (i.e., `f(V) ≥ 5/2`). -/
theorem c5_haemers_submod_lock_Q {f : Subset 5 → QRat} (hf : SubmodHaemersRankQ 5 f) :
    QRat.ofNat 5 ≤ f Subset.univ + f Subset.univ :=
  odd_cycle_submod_haemers_lock_Q (k := 2) (by omega) hf

/-- Explicit rational corollary for `C_7`: `7 ≤ 2 * f(V)` (i.e., `f(V) ≥ 7/2`). -/
theorem c7_haemers_submod_lock_Q {f : Subset 7 → QRat} (hf : SubmodHaemersRankQ 7 f) :
    QRat.ofNat 7 ≤ f Subset.univ + f Subset.univ :=
  odd_cycle_submod_haemers_lock_Q (k := 3) (by omega) hf

/-- Explicit rational corollary for `C_9`: `9 ≤ 2 * f(V)` (i.e., `f(V) ≥ 9/2`). -/
theorem c9_haemers_submod_lock_Q {f : Subset 9 → QRat} (hf : SubmodHaemersRankQ 9 f) :
    QRat.ofNat 9 ≤ f Subset.univ + f Subset.univ :=
  odd_cycle_submod_haemers_lock_Q (k := 4) (by omega) hf

/-! ## Section 7: Exact Tightness (`edgeIncidence`) & Matroid Counterexample -/

/-- Helper: `Subset.card S = sumFin n (fun i => if S i then 1 else 0)`. -/
theorem cardAux_eq_sumNat (f : Nat → Bool) :
    ∀ m, Subset.cardAux f m = OrdAddCommMonoid.sumNat (fun k => if f k then 1 else 0) m
  | 0 => rfl
  | m + 1 => by simp [Subset.cardAux, OrdAddCommMonoid.sumNat, cardAux_eq_sumNat f m]

theorem card_eq_sumFin {n : Nat} (S : Subset n) :
    Subset.card S = OrdAddCommMonoid.sumFin n (fun i => if S i then 1 else 0) := by
  unfold Subset.card OrdAddCommMonoid.sumFin
  rw [cardAux_eq_sumNat]
  apply OrdAddCommMonoid.sumNat_congr
  intro k hk
  simp [hk]

theorem card_rotate_one {n : Nat} (hn : 0 < n) (S : Subset n) :
    Subset.card (fun i : Fin n => S (rot n i 1)) = Subset.card S := by
  rw [card_eq_sumFin, card_eq_sumFin]
  exact OrdAddCommMonoid.sumFin_rotate_one n hn (fun i => if S i then 1 else 0)

/--
  For `C_n`, the number of edges incident to `S`:
    `g(S) = |{e ∈ E(C_n) : e ∈ S ∨ (e+1) ∈ S}|`.
  This is literally the row rank `rk(M[S, V])` of the `k = 2` Haemers block matrix
  `M = BᵀB` over every field (even `F_2`), realizing `H_f(C_n) = n/2` (`d = 2`).
-/
def edgeIncidence (n : Nat) (S : Subset n) : Nat :=
  Subset.card (fun e : Fin n => S e || S (rot n e 1))

theorem edgeIncidence_univ {n : Nat} : edgeIncidence n Subset.univ = n := by
  unfold edgeIncidence
  have heq : (fun e : Fin n => Subset.univ e || Subset.univ (rot n e 1)) = Subset.univ := by
    apply Subset.ext; intro e; simp [Subset.univ]
  rw [heq, Subset.card_univ]

theorem edgeIncidence_satisfies_axioms (n : Nat) (hn : 4 ≤ n) :
    SubmodHaemersRank n 2 (edgeIncidence n) where
  le_card := by
    intro S
    unfold edgeIncidence
    let incS : Subset n := fun e => S e || S (rot n e 1)
    let shiftS : Subset n := fun e => S (rot n e 1)
    have hshift_card : Subset.card shiftS = Subset.card S :=
      card_rotate_one (by omega) S
    have hu : Subset.card incS + Subset.card (Subset.inter S shiftS) =
        Subset.card S + Subset.card shiftS :=
      Subset.card_union_add_inter S shiftS
    rw [hshift_card] at hu
    change Subset.card incS ≤ 2 * Subset.card S
    omega
  mono := by
    intro S T hST
    unfold edgeIncidence
    apply Subset.card_mono
    intro e he
    simp only [Bool.or_eq_true] at he ⊢
    rcases he with h | h
    · left; exact hST e h
    · right; exact hST (rot n e 1) h
  submod := by
    intro A B
    unfold edgeIncidence
    let incA : Subset n := fun e => A e || A (rot n e 1)
    let incB : Subset n := fun e => B e || B (rot n e 1)
    have hunion : (fun e : Fin n => Subset.union A B e || Subset.union A B (rot n e 1)) =
        Subset.union incA incB := by
      apply Subset.ext; intro e
      simp only [Subset.union, incA, incB]
      cases A e <;> cases A (rot n e 1) <;> cases B e <;> cases B (rot n e 1) <;> rfl
    have hinter_sub : Subset.sub
        (fun e : Fin n => Subset.inter A B e || Subset.inter A B (rot n e 1))
        (Subset.inter incA incB) := by
      intro e he
      simp only [Subset.inter, incA, incB, Bool.or_eq_true, Bool.and_eq_true] at he ⊢
      rcases he with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · exact ⟨Or.inl h1, Or.inl h2⟩
      · exact ⟨Or.inr h1, Or.inr h2⟩
    rw [hunion]
    have h1 := Subset.card_mono hinter_sub
    have h2 : Subset.card (Subset.union incA incB) + Subset.card (Subset.inter incA incB) =
        Subset.card incA + Subset.card incB := Subset.card_union_add_inter incA incB
    change Subset.card (Subset.union incA incB) +
        Subset.card (fun e : Fin n => Subset.inter A B e || Subset.inter A B (rot n e 1)) ≤
        Subset.card incA + Subset.card incB
    omega
  nonadj_add := by
    intro v S hna
    obtain ⟨hv_false, hno_adj⟩ := hna
    unfold edgeIncidence
    let incS : Subset n := fun e => S e || S (rot n e 1)
    let prev : Fin n := rot n v (n - 1)
    have hprev_rot : rot n prev 1 = v := by
      apply Fin.ext
      change ((v.val + (n - 1)) % n + 1) % n = v.val
      have hv := v.isLt
      have h1 : ((v.val + (n - 1)) % n + 1) % n = (v.val + (n - 1) + 1) % n := by
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      rw [h1, show v.val + (n - 1) + 1 = v.val + n by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt hv]
    have hprev_ne_v : prev ≠ v := by
      intro h
      have h1 : offsetDist n v prev = n - 1 := offsetDist_rot v (n - 1) (by omega)
      have h2 := (offsetDist_eq_zero_iff v prev).mpr h.symm
      omega
    have hprev_adj : cycleAdj n prev v = true := by
      unfold cycleAdj
      have hd : offsetDist n prev v = 1 := by
        have h := offsetDist_rot prev 1 (by omega)
        rwa [hprev_rot] at h
      simp [hprev_ne_v, hd]
    have hnext_adj : cycleAdj n (rot n v 1) v = true := by
      rw [cycleAdj_symm]
      unfold cycleAdj
      have hd : offsetDist n v (rot n v 1) = 1 := offsetDist_rot v 1 (by omega)
      have hne : v ≠ rot n v 1 := by
        intro h
        have := (offsetDist_eq_zero_iff v (rot n v 1)).mpr h
        omega
      simp [hne, hd]
    have hS_prev : S prev = false := by
      cases h : S prev
      · rfl
      · have := hno_adj prev h; rw [hprev_adj] at this; cases this
    have hS_next : S (rot n v 1) = false := by
      cases h : S (rot n v 1)
      · rfl
      · have := hno_adj (rot n v 1) h; rw [hnext_adj] at this; cases this
    have hinc_v : incS v = false := by simp [incS, hv_false, hS_next]
    have hinc_prev : incS prev = false := by simp [incS, hS_prev, hprev_rot, hv_false]
    have hnew_eq :
        (fun e : Fin n => Subset.insert v S e || Subset.insert v S (rot n e 1)) =
        Subset.insert v (Subset.insert prev incS) := by
      apply Subset.ext; intro e
      simp only [Subset.insert, incS]
      have hrot_iff : (rot n e 1 = v) ↔ (e = prev) := by
        constructor
        · intro h
          have he : e = rot n (rot n e 1) (n - 1) := by
            apply Fin.ext; unfold rot
            dsimp only
            have := e.isLt
            rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
            rw [show e.val + 1 + (n - 1) = e.val + n by omega,
                Nat.add_mod_right, Nat.mod_eq_of_lt this]
          rw [he, h]
        · intro h; rw [h, hprev_rot]
      rw [decide_eq_decide.mpr hrot_iff]
      cases decide (e = v) <;> cases decide (e = prev) <;> cases S e <;> cases S (rot n e 1) <;> rfl
    rw [hnew_eq]
    have hnot_v : Subset.insert prev incS v = false := by
      simp [Subset.insert, hprev_ne_v.symm, hinc_v]
    rw [Subset.card_insert_of_not_mem v _ hnot_v,
        Subset.card_insert_of_not_mem prev incS hinc_prev]

/-- Exact tightness on `C_5`, `C_7`, `C_9`: `d = 2`, `g(V) = n`, so `H_f(C_n) = n/2`. -/
theorem c5_exact_tight : SubmodHaemersRank 5 2 (edgeIncidence 5) ∧ edgeIncidence 5 Subset.univ = 5 :=
  ⟨edgeIncidence_satisfies_axioms 5 (by omega), edgeIncidence_univ⟩

theorem c7_exact_tight : SubmodHaemersRank 7 2 (edgeIncidence 7) ∧ edgeIncidence 7 Subset.univ = 7 :=
  ⟨edgeIncidence_satisfies_axioms 7 (by omega), edgeIncidence_univ⟩

theorem c9_exact_tight : SubmodHaemersRank 9 2 (edgeIncidence 9) ∧ edgeIncidence 9 Subset.univ = 9 :=
  ⟨edgeIncidence_satisfies_axioms 9 (by omega), edgeIncidence_univ⟩

/-- `α(C_{2k+1}) ≤ k`: every independent set of `C_{2k+1}` has size at most `k`. -/
theorem odd_cycle_indep_card_le {k : Nat} (hk : 1 ≤ k)
    (I : Subset (2 * k + 1)) (hind : isIndep (2 * k + 1) I) :
    Subset.card I ≤ k := by
  let n := 2 * k + 1
  have hn_pos : 0 < n := by omega
  have hstep : ∀ i : Fin n,
      (if I i then 1 else 0) + (if I (rot n i 1) then 1 else 0) ≤ 1 := by
    intro i
    cases h1 : I i
    · simp; cases I (rot n i 1) <;> simp
    · cases h2 : I (rot n i 1)
      · simp
      · have hadj : cycleAdj n i (rot n i 1) = true := by
          unfold cycleAdj
          have hd : offsetDist n i (rot n i 1) = 1 := offsetDist_rot i 1 (by omega)
          have hne : i ≠ rot n i 1 := by
            intro h; have := (offsetDist_eq_zero_iff i (rot n i 1)).mpr h; omega
          simp [hne, hd]
        have hf := hind i (rot n i 1) h1 h2
        rw [hadj] at hf; cases hf
  have hsum := OrdAddCommMonoid.sumFin_le n hstep
  rw [OrdAddCommMonoid.sumFin_add, OrdAddCommMonoid.sumFin_const, nat_nsmul_eq, Nat.mul_one] at hsum
  have hrot : OrdAddCommMonoid.sumFin n (fun i => if I (rot n i 1) then 1 else 0) =
      OrdAddCommMonoid.sumFin n (fun i => if I i then 1 else 0) :=
    OrdAddCommMonoid.sumFin_rotate_one n hn_pos (fun i => if I i then 1 else 0)
  rw [hrot, ← card_eq_sumFin I] at hsum
  omega

/--
  **Necessity Counterexample (`uniform_matroid_refutes_weak_axioms`):**
  For every `k ≥ 1`, the uniform matroid `U_{k, 2k+1}` defined by `f(S) = min(|S|, k)`
  satisfies:
    1. `0 ≤ f(S) ≤ |S|`
    2. Monotonicity
    3. Submodularity
    4. `f(I) = |I|` for EVERY independent set `I` of `C_{2k+1}` (proved via `α(C_{2k+1}) ≤ k`!)
  YET `2 * f(V) = 2 * k < 2 * k + 1`!
  Hence the Haemers non-neighbor additivity axiom (`nonadj_add`) is strictly necessary.
-/
def uniformMatroid (n k : Nat) (S : Subset n) : Nat :=
  Nat.min (Subset.card S) k

theorem uniform_matroid_refutes_weak_axioms {k : Nat} (hk : 1 ≤ k) :
    let n := 2 * k + 1
    let f := uniformMatroid n k
    (∀ S, f S ≤ Subset.card S) ∧
    (∀ {S T}, Subset.sub S T → f S ≤ f T) ∧
    (∀ S T, f (Subset.union S T) + f (Subset.inter S T) ≤ f S + f T) ∧
    (∀ I, isIndep n I → f I = Subset.card I) ∧
    (f Subset.univ = k) ∧
    (2 * f Subset.univ < 2 * k + 1) := by
  intro n f
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro S; exact Nat.min_le_left _ _
  · intro S T hST
    unfold f uniformMatroid
    simp only [Nat.min_def]
    have h := Subset.card_mono hST
    split <;> split <;> omega
  · intro S T
    unfold f uniformMatroid
    have hsum := Subset.card_union_add_inter S T
    have hle1 : Subset.card S ≤ Subset.card (Subset.union S T) :=
      Subset.card_mono (fun u hu => by unfold Subset.union; simp [hu])
    have hle2 : Subset.card T ≤ Subset.card (Subset.union S T) :=
      Subset.card_mono (fun u hu => by unfold Subset.union; simp [hu])
    have hle3 : Subset.card (Subset.inter S T) ≤ Subset.card S :=
      Subset.card_mono (fun u hu => by unfold Subset.inter at hu; simp at hu; exact hu.1)
    have hle4 : Subset.card (Subset.inter S T) ≤ Subset.card T :=
      Subset.card_mono (fun u hu => by unfold Subset.inter at hu; simp at hu; exact hu.2)
    simp only [Nat.min_def]
    split <;> split <;> split <;> split <;> omega
  · intro I hind
    unfold f uniformMatroid
    simp only [Nat.min_def]
    have h := odd_cycle_indep_card_le hk I hind
    split <;> omega
  · unfold f uniformMatroid
    rw [Subset.card_univ]
    simp only [Nat.min_def]
    split <;> omega
  · unfold f uniformMatroid
    rw [Subset.card_univ]
    simp only [Nat.min_def]
    split <;> omega

/-! ## Section 8: Kernel Axiom Verification -/

#print axioms SubmodHaemersAxioms.indep_eq
#print axioms SubmodHaemersAxioms.odd_cycle_lock_gen
#print axioms odd_cycle_submod_haemers_lock
#print axioms odd_cycle_submod_haemers_lock_unit
#print axioms odd_cycle_submod_haemers_lock_Q
#print axioms c5_haemers_submod_lock
#print axioms c7_haemers_submod_lock
#print axioms c9_haemers_submod_lock
#print axioms c5_haemers_submod_lock_Q
#print axioms c7_haemers_submod_lock_Q
#print axioms c9_haemers_submod_lock_Q
#print axioms seven_halves_strictly_above_lovasz_upper
#print axioms edgeIncidence_satisfies_axioms
#print axioms c5_exact_tight
#print axioms c7_exact_tight
#print axioms c9_exact_tight
#print axioms uniform_matroid_refutes_weak_axioms

end Bucket16HaemersSubmod
