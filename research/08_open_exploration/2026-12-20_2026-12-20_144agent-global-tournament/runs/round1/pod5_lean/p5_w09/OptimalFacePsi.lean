/-!
# Optimal-Face Clique-Sum Decomposition `Ψ_d = Φ_d + E_edge` (Lean 4.32.2, `Init` only)

Standalone, zero-Mathlib, zero-`sorry`, zero-`native_decide`, zero-`admit` formalization
of the exact optimal-face Booleanity decomposition on `ℤ₇ᵈ` for the strong power `C₇^⊠ᵈ`:

1. **Exact group and graph setup:** `Z7 := Fin 7`, `Vec d := Fin d → Z7`, `C7Adj`,
   `C7PowAdj`, `IsIndepSetC7Pow`, Hamming distance `hamDist`, and the unit cube
   `{0,1}ᵈ` (`BitVec d := Fin d → Bool`, `cubeShift`).
2. **Exact clique-overlap kernel lemma (all `d : Nat`):**
   `overlapCount d a b = |{v ∈ ℤ₇ᵈ : v - a ∈ {0,1}ᵈ ∧ v - b ∈ {0,1}ᵈ}|`
   equals `2ᵈ` if `a = b`, `2^{d - hamDist d a b}` if `a ~ b` in `C₇^⊠ᵈ`, and `0` otherwise.
3. **Exact integer / scaled-vector decomposition (all `d : Nat`):**
   For `y_v := (1_{0,1}^d * x)_v = ∑_{k ∈ {0,1}ᵈ} x_{v - k}`,
   ```
   ∑_{v ∈ ℤ₇ᵈ} y_v² = 2ᵈ · ∑_{a ∈ ℤ₇ᵈ} x_a² + ∑_{a ~ b} 2^{d - hamDist(a,b)} x_a x_b.
   ```
   With `x ≥ 0`: `rawEdgeEnergy d x ≥ 0`, `rawEdgeEnergy d x = 0 ↔ IsIndepSetC7Pow d (supp x)`,
   `x_v ≤ y_v` (so `x ≤ 1` is redundant under `x ≥ 0, y ≤ 1`), and `y ≤ S` implies
   `∑ y_v² ≤ S · 2ᵈ · ∑ x_a` with equality iff every `y_v ∈ {0, S}`.
4. **Finite-support sparse interface (`FinSuppInt d`):** Exact equivalence between
   support-only sums and full `ℤ₇ᵈ` sums for all `d : Nat`.
5. **Exact rational `RatQ` normalization and `P_d(ρ)` theorems (all `d : Nat`):**
   Self-contained `RatQ := Quotient ratPSetoid` proving for every `ρ > 0` and `x : Vec d → RatQ`:
   - `psiD d rho x = phiD d rho x + edgeD d rho x`
   - `(∀ v, 0 ≤ x v) → 0 ≤ edgeD d rho x`
   - `(∀ v, 0 ≤ x v) → (edgeD d rho x = 0 ↔ IsIndepSetC7Pow d (fun v => x v ≠ 0))`
   - On `P_d(ρ)` (`x ≥ 0`, `y ≤ 1`, `∑ x = ρᵈ`): `x ≤ 1`, `psiD d rho x ≤ 1`, and
     `psiD d rho x = 1 ↔ ∀ v, y_v = 0 ∨ y_v = 1`.
6. **Specialization at `d = 1`:**
   `sumSq 1 (cliqueSum 1 x) = 2 · sumSq 1 x + 2 · ∑_{i ∈ ℤ₇} x_i x_{i+1}`.
7. **Kernel-checked finite witnesses (`d = 1` and `d = 2`):**
   `C₇¹` independent 3-set, adjacent pair, uniform `ρ = 3` point; `C₇²` independent 10-set,
   axis-adjacent pair (`hamDist = 1`), and diagonal-adjacent pair (`hamDist = 2`).

Zero external imports: depends exclusively on Lean 4.32.2 core (`Init`).
-/

namespace OptimalFacePsi

/-! ## Section 0: Pure-`Init` Helpers for `Fin` Tuples and `DecidableEq` -/

def finCons {α : Type} {d : Nat} (a : α) (f : Fin d → α) : Fin (d + 1) → α :=
  Fin.cases a f

def finTail {α : Type} {d : Nat} (f : Fin (d + 1) → α) : Fin d → α :=
  fun j => f j.succ

@[simp] theorem finCons_zero {α : Type} {d : Nat} (a : α) (f : Fin d → α) :
    finCons a f 0 = a := rfl

@[simp] theorem finCons_succ {α : Type} {d : Nat} (a : α) (f : Fin d → α) (j : Fin d) :
    finCons a f j.succ = f j := rfl

@[simp] theorem finTail_finCons {α : Type} {d : Nat} (a : α) (f : Fin d → α) :
    finTail (finCons a f) = f := rfl

theorem finCons_finTail {α : Type} {d : Nat} (f : Fin (d + 1) → α) :
    finCons (f 0) (finTail f) = f := by
  funext j
  exact Fin.cases rfl (fun _ => rfl) j

def finAllDec {d : Nat} (P : Fin d → Prop) [∀ j, Decidable (P j)] :
    Decidable (∀ j : Fin d, P j) :=
  if h : (List.finRange d).all (fun j => decide (P j)) = true then
    isTrue (fun j => by
      have := (List.all_eq_true.mp h) j (List.mem_finRange j)
      exact of_decide_eq_true this)
  else
    isFalse (fun hall => h (List.all_eq_true.mpr (fun j _ => decide_eq_true (hall j))))

instance instDecidableForallFin {d : Nat} {P : Fin d → Prop} [∀ j, Decidable (P j)] :
    Decidable (∀ j : Fin d, P j) :=
  finAllDec P

instance instDecidableEqFunFin {α : Type} {d : Nat} [DecidableEq α] :
    DecidableEq (Fin d → α) := fun f g =>
  match finAllDec (fun j : Fin d => f j = g j) with
  | isTrue h => isTrue (funext h)
  | isFalse h => isFalse (fun heq => h (fun j => congrFun heq j))

private theorem z7_cases {P : Fin 7 → Prop}
    (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) (h4 : P 4) (h5 : P 5) (h6 : P 6)
    (x : Fin 7) : P x := by
  rcases x with ⟨v, hv⟩
  match v with
  | 0 => exact h0
  | 1 => exact h1
  | 2 => exact h2
  | 3 => exact h3
  | 4 => exact h4
  | 5 => exact h5
  | 6 => exact h6
  | n + 7 => omega

private theorem fin1_cases {P : Fin 1 → Prop} (h0 : P 0) (j : Fin 1) : P j := by
  rcases j with ⟨v, hv⟩
  match v with
  | 0 => exact h0
  | n + 1 => omega

/-! ## Section 1: Finite Lists, Sums, and Products -/

def sumListNat {α : Type} : List α → (α → Nat) → Nat
  | [], _ => 0
  | a :: as, f => f a + sumListNat as f

def sumListInt {α : Type} : List α → (α → Int) → Int
  | [], _ => 0
  | a :: as, f => f a + sumListInt as f

def prodListNat {α : Type} : List α → (α → Nat) → Nat
  | [], _ => 1
  | a :: as, f => f a * prodListNat as f

@[simp] theorem sumListNat_nil {α : Type} (f : α → Nat) : sumListNat [] f = 0 := rfl
@[simp] theorem sumListNat_cons {α : Type} (a : α) (as : List α) (f : α → Nat) :
    sumListNat (a :: as) f = f a + sumListNat as f := rfl

@[simp] theorem sumListInt_nil {α : Type} (f : α → Int) : sumListInt [] f = 0 := rfl
@[simp] theorem sumListInt_cons {α : Type} (a : α) (as : List α) (f : α → Int) :
    sumListInt (a :: as) f = f a + sumListInt as f := rfl

@[simp] theorem prodListNat_nil {α : Type} (f : α → Nat) : prodListNat [] f = 1 := rfl
@[simp] theorem prodListNat_cons {α : Type} (a : α) (as : List α) (f : α → Nat) :
    prodListNat (a :: as) f = f a * prodListNat as f := rfl

theorem sumListNat_append {α : Type} (l₁ l₂ : List α) (f : α → Nat) :
    sumListNat (l₁ ++ l₂) f = sumListNat l₁ f + sumListNat l₂ f := by
  induction l₁ with
  | nil => simp
  | cons a as ih => simp [ih, Nat.add_assoc]

theorem sumListInt_append {α : Type} (l₁ l₂ : List α) (f : α → Int) :
    sumListInt (l₁ ++ l₂) f = sumListInt l₁ f + sumListInt l₂ f := by
  induction l₁ with
  | nil => simp
  | cons a as ih => simp [ih, Int.add_assoc]

theorem sumListNat_map {α β : Type} (l : List α) (g : α → β) (f : β → Nat) :
    sumListNat (l.map g) f = sumListNat l (fun a => f (g a)) := by
  induction l with
  | nil => rfl
  | cons a as ih => simp [ih]

theorem sumListInt_map {α β : Type} (l : List α) (g : α → β) (f : β → Int) :
    sumListInt (l.map g) f = sumListInt l (fun a => f (g a)) := by
  induction l with
  | nil => rfl
  | cons a as ih => simp [ih]

theorem sumListNat_flatMap {α β : Type} (l : List α) (g : α → List β) (f : β → Nat) :
    sumListNat (l.flatMap g) f = sumListNat l (fun a => sumListNat (g a) f) := by
  induction l with
  | nil => rfl
  | cons a as ih => simp [List.flatMap_cons, sumListNat_append, ih]

theorem sumListInt_flatMap {α β : Type} (l : List α) (g : α → List β) (f : β → Int) :
    sumListInt (l.flatMap g) f = sumListInt l (fun a => sumListInt (g a) f) := by
  induction l with
  | nil => rfl
  | cons a as ih => simp [List.flatMap_cons, sumListInt_append, ih]

theorem sumListNat_congr {α : Type} (l : List α) {f g : α → Nat}
    (h : ∀ a ∈ l, f a = g a) : sumListNat l f = sumListNat l g := by
  induction l with
  | nil => rfl
  | cons a as ih =>
    simp only [sumListNat_cons]
    rw [h a (List.mem_cons_self ..), ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem sumListInt_congr {α : Type} (l : List α) {f g : α → Int}
    (h : ∀ a ∈ l, f a = g a) : sumListInt l f = sumListInt l g := by
  induction l with
  | nil => rfl
  | cons a as ih =>
    simp only [sumListInt_cons]
    rw [h a (List.mem_cons_self ..), ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem sumListInt_zero {α : Type} (l : List α) : sumListInt l (fun _ => (0 : Int)) = 0 := by
  induction l with
  | nil => rfl
  | cons _ _ ih => simp [ih]

theorem sumListNat_zero {α : Type} (l : List α) : sumListNat l (fun _ => 0) = 0 := by
  induction l with
  | nil => rfl
  | cons _ _ ih => simp [ih]

theorem sumListInt_add {α : Type} (l : List α) (f g : α → Int) :
    sumListInt l (fun a => f a + g a) = sumListInt l f + sumListInt l g := by
  induction l with
  | nil => simp
  | cons a as ih =>
    simp only [sumListInt_cons, ih]
    omega

theorem sumListInt_mul_left {α : Type} (c : Int) (l : List α) (f : α → Int) :
    sumListInt l (fun a => c * f a) = c * sumListInt l f := by
  induction l with
  | nil => simp
  | cons a as ih => simp [ih, Int.mul_add]

theorem sumListInt_mul_right {α : Type} (l : List α) (f : α → Int) (c : Int) :
    sumListInt l (fun a => f a * c) = sumListInt l f * c := by
  induction l with
  | nil => simp
  | cons a as ih => simp [ih, Int.add_mul]

theorem sumListNat_mul_right {α : Type} (l : List α) (f : α → Nat) (c : Nat) :
    sumListNat l (fun a => f a * c) = sumListNat l f * c := by
  induction l with
  | nil => simp
  | cons a as ih => simp [ih, Nat.add_mul]

theorem sumListInt_swap {α β : Type} (l₁ : List α) (l₂ : List β) (f : α → β → Int) :
    sumListInt l₁ (fun a => sumListInt l₂ (fun b => f a b)) =
      sumListInt l₂ (fun b => sumListInt l₁ (fun a => f a b)) := by
  induction l₁ with
  | nil => simp [sumListInt_zero]
  | cons a as ih =>
    simp only [sumListInt_cons, ih]
    rw [← sumListInt_add]

theorem sumListInt_nonneg {α : Type} (l : List α) (f : α → Int)
    (hf : ∀ a ∈ l, 0 ≤ f a) : 0 ≤ sumListInt l f := by
  induction l with
  | nil => exact Int.le_refl 0
  | cons a as ih =>
    have ha := hf a (List.mem_cons_self ..)
    have has := ih (fun x hx => hf x (List.mem_cons_of_mem _ hx))
    simp only [sumListInt_cons]
    omega

theorem sumListInt_eq_zero_iff_of_nonneg {α : Type} (l : List α) (f : α → Int)
    (hf : ∀ a ∈ l, 0 ≤ f a) :
    sumListInt l f = 0 ↔ ∀ a ∈ l, f a = 0 := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have ha := hf a (List.mem_cons_self ..)
    have has_nn : ∀ x ∈ as, 0 ≤ f x := fun x hx => hf x (List.mem_cons_of_mem _ hx)
    have hsum_nn := sumListInt_nonneg as f has_nn
    simp only [sumListInt_cons, List.mem_cons]
    constructor
    · intro h
      have ha0 : f a = 0 := by omega
      have hs0 : sumListInt as f = 0 := by omega
      intro x hx
      cases hx with
      | inl hxa => subst hxa; exact ha0
      | inr hxas => exact (ih has_nn).mp hs0 x hxas
    · intro h
      have ha0 : f a = 0 := h a (Or.inl rfl)
      have hs0 : sumListInt as f = 0 := (ih has_nn).mpr (fun x hx => h x (Or.inr hx))
      omega

theorem sumListInt_le_of_le {α : Type} (l : List α) (f g : α → Int)
    (hfg : ∀ a ∈ l, f a ≤ g a) : sumListInt l f ≤ sumListInt l g := by
  induction l with
  | nil => exact Int.le_refl 0
  | cons a as ih =>
    have ha := hfg a (List.mem_cons_self ..)
    have has := ih (fun x hx => hfg x (List.mem_cons_of_mem _ hx))
    simp only [sumListInt_cons]
    omega

theorem sumListInt_eq_iff_of_le {α : Type} (l : List α) (f g : α → Int)
    (hfg : ∀ a ∈ l, f a ≤ g a) :
    sumListInt l f = sumListInt l g ↔ ∀ a ∈ l, f a = g a := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have ha := hfg a (List.mem_cons_self ..)
    have has_le : ∀ x ∈ as, f x ≤ g x := fun x hx => hfg x (List.mem_cons_of_mem _ hx)
    have hs_le := sumListInt_le_of_le as f g has_le
    simp only [sumListInt_cons, List.mem_cons]
    constructor
    · intro h
      have hae : f a = g a := by omega
      have hse : sumListInt as f = sumListInt as g := by omega
      intro x hx
      cases hx with
      | inl hxa => subst hxa; exact hae
      | inr hxas => exact (ih has_le).mp hse x hxas
    · intro h
      have hae : f a = g a := h a (Or.inl rfl)
      have hse : sumListInt as f = sumListInt as g :=
        (ih has_le).mpr (fun x hx => h x (Or.inr hx))
      omega

theorem sumListInt_le_of_nonneg_of_mem {α : Type} (l : List α) (f : α → Int)
    (hf : ∀ a ∈ l, 0 ≤ f a) {x : α} (hx : x ∈ l) : f x ≤ sumListInt l f := by
  induction l with
  | nil => cases hx
  | cons a as ih =>
    have ha := hf a (List.mem_cons_self ..)
    have has_nn : ∀ y ∈ as, 0 ≤ f y := fun y hy => hf y (List.mem_cons_of_mem _ hy)
    have hsum_nn := sumListInt_nonneg as f has_nn
    simp only [sumListInt_cons]
    cases hx with
    | head => omega
    | tail _ hxs =>
      have := ih has_nn hxs
      omega

theorem sumListInt_ite_eq {α : Type} [DecidableEq α] (l : List α) (x : α) (f : α → Int)
    (hnd : l.Nodup) (hx : x ∈ l) :
    sumListInt l (fun a => if a = x then f a else 0) = f x := by
  induction l with
  | nil => cases hx
  | cons a as ih =>
    simp only [List.nodup_cons] at hnd
    simp only [sumListInt_cons]
    cases hx with
    | head =>
      have hzero : sumListInt as (fun y => if y = x then f y else 0) = 0 := by
        rw [sumListInt_congr as (g := fun _ => (0 : Int))]
        · exact sumListInt_zero as
        · intro y hy
          have : y ≠ x := fun heq => hnd.1 (heq ▸ hy)
          simp [this]
      simp [hzero]
    | tail _ hxs =>
      have hne : a ≠ x := fun heq => hnd.1 (heq ▸ hxs)
      simp [hne, ih hnd.2 hxs]

theorem sumListInt_const_mul_ite {α : Type} (l : List α) (c : Int) (p : α → Bool) :
    sumListInt l (fun a => if p a then c else 0) =
      (sumListNat l (fun a => if p a then 1 else 0) : Int) * c := by
  induction l with
  | nil => simp
  | cons a as ih =>
    simp only [sumListInt_cons, sumListNat_cons, ih]
    cases p a <;> simp [Int.add_mul]

/-- If two `Nodup` lists contain every element where `f ≠ 0`, their sums agree. -/
theorem sumListInt_eq_of_nodup_supp {α : Type} [DecidableEq α]
    (l₁ l₂ : List α) (f : α → Int)
    (hnd₁ : l₁.Nodup) (hnd₂ : l₂.Nodup)
    (hsupp₁ : ∀ a, f a ≠ 0 → a ∈ l₁)
    (hsupp₂ : ∀ a, f a ≠ 0 → a ∈ l₂) :
    sumListInt l₁ f = sumListInt l₂ f := by
  have helper : ∀ (s t : List α), s.Nodup → t.Nodup →
      (∀ a ∈ s, a ∈ t) → (∀ a ∈ t, a ∉ s → f a = 0) →
      sumListInt s f = sumListInt t f := by
    intro s
    induction s with
    | nil =>
      intro t _ _ _ hz
      symm
      rw [sumListInt_congr t (g := fun _ => (0 : Int))]
      · exact sumListInt_zero t
      · intro a ha; exact hz a ha (by simp)
    | cons x xs ih =>
      intro t hnds hndt hsub hz
      simp only [List.nodup_cons] at hnds
      have hxt : x ∈ t := hsub x (List.mem_cons_self ..)
      have hsplit : sumListInt t f = f x + sumListInt (t.erase x) f := by
        clear ih hsub hz
        induction t with
        | nil => cases hxt
        | cons b bs iht =>
          simp only [List.nodup_cons] at hndt
          cases hxt with
          | head =>
            simp [List.erase_cons_head]
          | tail _ hxb =>
            have hne : b ≠ x := fun heq => hndt.1 (heq ▸ hxb)
            have hbe : (b :: bs).erase x = b :: bs.erase x := by
              simp [hne]
            rw [hbe, sumListInt_cons, sumListInt_cons, iht hndt.2 hxb]
            omega
      rw [sumListInt_cons, hsplit]
      congr 1
      apply ih (t.erase x) hnds.2 (hndt.erase x)
      · intro a ha
        have hne : a ≠ x := fun heq => hnds.1 (heq ▸ ha)
        have hat : a ∈ t := hsub a (List.mem_cons_of_mem _ ha)
        exact List.mem_erase_of_ne hne |>.mpr hat
      · intro a ha hna
        have hne : a ≠ x := ((hndt.mem_erase_iff).mp ha).1
        have hat : a ∈ t := List.mem_of_mem_erase ha
        exact hz a hat (by simp [hne, hna])
  let union : List α := l₁ ++ l₂.filter (fun a => !l₁.contains a)
  have hndU : union.Nodup := by
    rw [List.nodup_append]
    refine ⟨hnd₁, hnd₂.filter _, ?_⟩
    intro a ha₁ b hb₂ heq
    subst heq
    have hf := (List.mem_filter.mp hb₂).2
    simp only [Bool.not_eq_true', List.contains_eq_mem, decide_eq_false_iff_not] at hf
    exact hf ha₁
  have h1 := helper l₁ union hnd₁ hndU
    (fun a ha => List.mem_append_left _ ha)
    (fun a _ hna =>
      match inferInstanceAs (Decidable (f a = 0)) with
      | isTrue hz => hz
      | isFalse hnz => False.elim (hna (hsupp₁ a hnz)))
  have h2 := helper l₂ union hnd₂ hndU
    (fun a ha =>
      if hl : a ∈ l₁ then List.mem_append_left _ hl
      else List.mem_append_right _ (List.mem_filter.mpr ⟨ha, by simp [List.contains_eq_mem, hl]⟩))
    (fun a _ hna =>
      match inferInstanceAs (Decidable (f a = 0)) with
      | isTrue hz => hz
      | isFalse hnz => False.elim (hna (hsupp₂ a hnz)))
  exact h1.trans h2.symm

/-! ## Section 2: `Z7` Arithmetic and `C₇` Adjacency -/

/-- The cyclic group `ℤ₇ = Fin 7`. -/
abbrev Z7 := Fin 7

def z7Add (a b : Z7) : Z7 := ⟨(a.val + b.val) % 7, Nat.mod_lt _ (by decide)⟩
def z7Sub (a b : Z7) : Z7 := ⟨(a.val + 7 - b.val) % 7, Nat.mod_lt _ (by decide)⟩

theorem z7Add_sub_cancel (a b : Z7) : z7Sub (z7Add a b) b = a := by
  apply Fin.ext; simp only [z7Sub, z7Add]; omega

theorem z7Sub_add_cancel (a b : Z7) : z7Add (z7Sub a b) b = a := by
  apply Fin.ext; simp only [z7Add, z7Sub]; omega

theorem z7Sub_self (a : Z7) : z7Sub a a = 0 := by
  apply Fin.ext; simp only [z7Sub]; omega

theorem z7Sub_zero (a : Z7) : z7Sub a 0 = a := by
  apply Fin.ext; simp only [z7Sub]; omega

theorem z7Add_zero (a : Z7) : z7Add a 0 = a := by
  apply Fin.ext; simp only [z7Add]; omega

/-- Adjacency in `C₇`: difference `±1 (mod 7)`. -/
def C7Adj (a b : Z7) : Prop := (z7Sub b a).val = 1 ∨ (z7Sub b a).val = 6

instance instDecidableC7Adj (a b : Z7) : Decidable (C7Adj a b) :=
  inferInstanceAs (Decidable ((z7Sub b a).val = 1 ∨ (z7Sub b a).val = 6))

/-- Closed adjacency in `C₇`: equality or edge. -/
def C7ClosedAdj (a b : Z7) : Prop := a = b ∨ C7Adj a b

instance instDecidableC7ClosedAdj (a b : Z7) : Decidable (C7ClosedAdj a b) :=
  inferInstanceAs (Decidable (a = b ∨ C7Adj a b))

theorem C7Adj_symm {a b : Z7} (h : C7Adj a b) : C7Adj b a := by
  simp only [C7Adj, z7Sub] at h ⊢; omega

theorem C7Adj_irrefl (a : Z7) : ¬ C7Adj a a := by
  simp only [C7Adj, z7Sub]; omega

theorem C7ClosedAdj_symm {a b : Z7} (h : C7ClosedAdj a b) : C7ClosedAdj b a := by
  cases h with
  | inl heq => exact Or.inl heq.symm
  | inr hadj => exact Or.inr (C7Adj_symm hadj)

theorem C7ClosedAdj_refl (a : Z7) : C7ClosedAdj a a := Or.inl rfl

/-- `v ∈ {a, a + 1} (mod 7)`, equivalently `v - a ∈ {0, 1}`. -/
def inUnitInterval (a v : Z7) : Bool := (z7Sub v a).val ≤ 1

def bitToZ7 (b : Bool) : Z7 := if b then 1 else 0

theorem inUnitInterval_iff_exists_bit (a v : Z7) :
    inUnitInterval a v = true ↔ ∃ b : Bool, v = z7Add a (bitToZ7 b) := by
  constructor
  · intro h
    simp only [inUnitInterval, decide_eq_true_eq] at h
    have hv : (z7Sub v a).val = 0 ∨ (z7Sub v a).val = 1 := by omega
    cases hv with
    | inl h0 =>
      refine ⟨false, ?_⟩
      apply Fin.ext
      change v.val = (a.val + (0 : Nat)) % 7
      change (v.val + 7 - a.val) % 7 = 0 at h0
      omega
    | inr h1 =>
      refine ⟨true, ?_⟩
      apply Fin.ext
      change v.val = (a.val + (1 : Nat)) % 7
      change (v.val + 7 - a.val) % 7 = 1 at h1
      omega
  · rintro ⟨b, rfl⟩
    cases b
    · show decide (((a.val + 0) % 7 + 7 - a.val) % 7 ≤ 1) = true
      exact decide_eq_true (by omega)
    · show decide (((a.val + 1) % 7 + 7 - a.val) % 7 ≤ 1) = true
      exact decide_eq_true (by omega)

/-! ## Section 3: Vectors `ℤ₇ᵈ`, Unit Cube `{0,1}ᵈ`, `C₇^⊠ᵈ`, and Enumerations -/

abbrev Vec (d : Nat) := Fin d → Z7
abbrev BitVec (d : Nat) := Fin d → Bool

def vecZero (d : Nat) : Vec d := fun _ => 0
def vecAdd {d : Nat} (a b : Vec d) : Vec d := fun j => z7Add (a j) (b j)
def vecSub {d : Nat} (a b : Vec d) : Vec d := fun j => z7Sub (a j) (b j)
def cubeShift {d : Nat} (k : BitVec d) : Vec d := fun j => bitToZ7 (k j)

theorem vecAdd_sub_cancel {d : Nat} (a b : Vec d) : vecSub (vecAdd a b) b = a := by
  funext j; exact z7Add_sub_cancel (a j) (b j)

theorem vecSub_add_cancel {d : Nat} (a b : Vec d) : vecAdd (vecSub a b) b = a := by
  funext j; exact z7Sub_add_cancel (a j) (b j)

/-- Adjacency in the strong power `C₇^⊠ᵈ`. -/
def C7PowAdj (d : Nat) (a b : Vec d) : Prop :=
  a ≠ b ∧ ∀ j : Fin d, C7ClosedAdj (a j) (b j)

theorem C7PowAdj_symm {d : Nat} {a b : Vec d} (h : C7PowAdj d a b) : C7PowAdj d b a :=
  ⟨h.1.symm, fun j => C7ClosedAdj_symm (h.2 j)⟩

theorem C7PowAdj_irrefl (d : Nat) (a : Vec d) : ¬ C7PowAdj d a a :=
  fun h => h.1 rfl

instance instDecidableC7PowAdj (d : Nat) (a b : Vec d) : Decidable (C7PowAdj d a b) :=
  inferInstanceAs (Decidable (a ≠ b ∧ ∀ j : Fin d, C7ClosedAdj (a j) (b j)))

/-- Predicate stating `s ⊆ ℤ₇ᵈ` is an independent set of `C₇^⊠ᵈ`. -/
def IsIndepSetC7Pow (d : Nat) (s : Vec d → Prop) : Prop :=
  ∀ ⦃a b : Vec d⦄, s a → s b → a ≠ b → ¬ C7PowAdj d a b

/-- `v ∈ a + {0,1}ᵈ`, equivalently `v - a ∈ {0,1}ᵈ`. -/
def inCubeShift (d : Nat) (a v : Vec d) : Bool :=
  (List.finRange d).all (fun j => inUnitInterval (a j) (v j))

theorem inCubeShift_iff_forall (d : Nat) (a v : Vec d) :
    inCubeShift d a v = true ↔ ∀ j : Fin d, inUnitInterval (a j) (v j) = true := by
  simp [inCubeShift, List.all_eq_true, List.mem_finRange]

theorem inCubeShift_self (d : Nat) (a : Vec d) : inCubeShift d a a = true := by
  rw [inCubeShift_iff_forall]
  intro j
  simp [inUnitInterval, z7Sub_self]

private theorem z7Sub_bit_of_le_one (a v : Z7) (h : (z7Sub v a).val ≤ 1) :
    z7Sub v (bitToZ7 (decide ((z7Sub v a).val = 1))) = a := by
  have hall : ∀ x y : Z7, (z7Sub y x).val ≤ 1 →
      z7Sub y (bitToZ7 (decide ((z7Sub y x).val = 1))) = x := by
    intro x y
    refine z7_cases (P := fun x => (z7Sub y x).val ≤ 1 →
      z7Sub y (bitToZ7 (decide ((z7Sub y x).val = 1))) = x) ?_ ?_ ?_ ?_ ?_ ?_ ?_ x <;>
    refine z7_cases (P := fun y => (z7Sub y _).val ≤ 1 →
      z7Sub y (bitToZ7 (decide ((z7Sub y _).val = 1))) = _) ?_ ?_ ?_ ?_ ?_ ?_ ?_ y <;>
    decide
  exact hall a v h

private theorem z7Sub_bit_inj (v : Z7) {b₁ b₂ : Bool}
    (h : z7Sub v (bitToZ7 b₁) = z7Sub v (bitToZ7 b₂)) : b₁ = b₂ := by
  have hall : ∀ (x : Z7) (c₁ c₂ : Bool),
      z7Sub x (bitToZ7 c₁) = z7Sub x (bitToZ7 c₂) → c₁ = c₂ := by
    intro x c₁ c₂
    cases c₁ <;> cases c₂ <;>
      refine z7_cases (P := fun x => z7Sub x _ = z7Sub x _ → _) ?_ ?_ ?_ ?_ ?_ ?_ ?_ x <;>
      decide
  exact hall v b₁ b₂ h

theorem inCubeShift_iff_vecSub_eq_cubeShift (d : Nat) (a v : Vec d) :
    inCubeShift d a v = true ↔ ∃ k : BitVec d, vecSub v (cubeShift k) = a := by
  rw [inCubeShift_iff_forall]
  constructor
  · intro h
    refine ⟨fun j => decide ((z7Sub (v j) (a j)).val = 1), ?_⟩
    funext j
    have hj := h j
    simp only [inUnitInterval, decide_eq_true_eq] at hj
    exact z7Sub_bit_of_le_one (a j) (v j) hj
  · rintro ⟨k, rfl⟩ j
    rw [inUnitInterval_iff_exists_bit]
    refine ⟨k j, (z7Sub_add_cancel (v j) (bitToZ7 (k j))).symm⟩

/-- Hamming distance between two vectors in `ℤ₇ᵈ`. -/
def hamDist (d : Nat) (a b : Vec d) : Nat :=
  sumListNat (List.finRange d) (fun j => if a j ≠ b j then 1 else 0)

def sameCoords (d : Nat) (a b : Vec d) : Nat :=
  sumListNat (List.finRange d) (fun j => if a j = b j then 1 else 0)

theorem hamDist_add_sameCoords (d : Nat) (a b : Vec d) :
    hamDist d a b + sameCoords d a b = d := by
  have h : ∀ (l : List (Fin d)),
      sumListNat l (fun j => if a j ≠ b j then 1 else 0) +
      sumListNat l (fun j => if a j = b j then 1 else 0) = l.length := by
    intro l
    induction l with
    | nil => rfl
    | cons j js ih =>
      simp only [sumListNat_cons, List.length_cons]
      by_cases heq : a j = b j
      · rw [if_neg (fun h => h heq), if_pos heq]; omega
      · rw [if_pos heq, if_neg heq]; omega
  simpa [hamDist, sameCoords, List.length_finRange] using h (List.finRange d)

theorem hamDist_le (d : Nat) (a b : Vec d) : hamDist d a b ≤ d := by
  have := hamDist_add_sameCoords d a b; omega

theorem sameCoords_eq_sub_hamDist (d : Nat) (a b : Vec d) :
    sameCoords d a b = d - hamDist d a b := by
  have := hamDist_add_sameCoords d a b; omega

theorem sameCoords_eq_d_of_eq {d : Nat} (a : Vec d) : sameCoords d a a = d := by
  have h : ∀ (l : List (Fin d)),
      sumListNat l (fun j => if a j = a j then 1 else 0) = l.length := by
    intro l
    induction l with
    | nil => rfl
    | cons _ js ih =>
      rw [sumListNat_cons, if_pos rfl, ih, List.length_cons, Nat.add_comm]
  simpa [sameCoords, List.length_finRange] using h (List.finRange d)

/-- Canonical list of all elements of `ℤ₇`. -/
def allZ7 : List Z7 := [0, 1, 2, 3, 4, 5, 6]

theorem mem_allZ7 (x : Z7) : x ∈ allZ7 :=
  z7_cases (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) x

theorem nodup_allZ7 : allZ7.Nodup := by decide

/-- Canonical list of both Booleans. -/
def allBool : List Bool := [false, true]

theorem mem_allBool (b : Bool) : b ∈ allBool := by cases b <;> decide

theorem nodup_allBool : allBool.Nodup := by decide

/-- Canonical enumeration of `{0,1}ᵈ`. -/
def allBits : (d : Nat) → List (BitVec d)
  | 0 => [Fin.elim0]
  | d + 1 => allBool.flatMap (fun b => (allBits d).map (finCons b))

/-- Canonical enumeration of `ℤ₇ᵈ`. -/
def allVec : (d : Nat) → List (Vec d)
  | 0 => [Fin.elim0]
  | d + 1 => allZ7.flatMap (fun x => (allVec d).map (finCons x))

theorem mem_allBits {d : Nat} (k : BitVec d) : k ∈ allBits d := by
  induction d with
  | zero =>
    have : k = Fin.elim0 := funext (fun j => j.elim0)
    subst this; simp [allBits]
  | succ d ih =>
    simp only [allBits, List.mem_flatMap, List.mem_map]
    exact ⟨k 0, mem_allBool (k 0), finTail k, ih (finTail k), finCons_finTail k⟩

theorem mem_allVec {d : Nat} (v : Vec d) : v ∈ allVec d := by
  induction d with
  | zero =>
    have : v = Fin.elim0 := funext (fun j => j.elim0)
    subst this; simp [allVec]
  | succ d ih =>
    simp only [allVec, List.mem_flatMap, List.mem_map]
    exact ⟨v 0, mem_allZ7 (v 0), finTail v, ih (finTail v), finCons_finTail v⟩

private theorem nodup_flatMap_finCons {α : Type} {d : Nat}
    (head : List α) (tail : List (Fin d → α))
    (hhead : head.Nodup) (htail : tail.Nodup) :
    (head.flatMap (fun x => tail.map (finCons x))).Nodup := by
  induction head with
  | nil => simp
  | cons a as ih =>
    simp only [List.nodup_cons] at hhead
    simp only [List.flatMap_cons, List.nodup_append]
    refine ⟨?_, ih hhead.2, ?_⟩
    · exact List.Pairwise.map (finCons a)
        (fun t₁ t₂ hne heq => hne (funext (fun j => by
          have := congrFun heq j.succ
          simpa [finCons_succ] using this))) htail
    · intro v hv1 w hw2 heq
      subst heq
      simp only [List.mem_map] at hv1
      simp only [List.mem_flatMap, List.mem_map] at hw2
      rcases hv1 with ⟨t₁, _, rfl⟩
      rcases hw2 with ⟨a₂, ha₂, t₂, _, hEq⟩
      have h0 : a₂ = a := by simpa using congrFun hEq 0
      exact hhead.1 (h0 ▸ ha₂)

theorem nodup_allBits (d : Nat) : (allBits d).Nodup := by
  induction d with
  | zero => simp [allBits]
  | succ d ih => exact nodup_flatMap_finCons allBool (allBits d) nodup_allBool ih

theorem nodup_allVec (d : Nat) : (allVec d).Nodup := by
  induction d with
  | zero => simp [allVec]
  | succ d ih => exact nodup_flatMap_finCons allZ7 (allVec d) nodup_allZ7 ih

theorem length_allBits (d : Nat) : (allBits d).length = 2 ^ d := by
  induction d with
  | zero => rfl
  | succ d ih =>
    simp [allBits, allBool, List.flatMap_cons, List.length_append, List.length_map, ih,
      Nat.pow_succ]
    omega

theorem z7_sum_sub_shift (a : Z7) (f : Z7 → Int) :
    sumListInt allZ7 (fun v => f (z7Sub v a)) = sumListInt allZ7 f := by
  refine z7_cases (P := fun a => sumListInt allZ7 (fun v => f (z7Sub v a)) = sumListInt allZ7 f)
    ?_ ?_ ?_ ?_ ?_ ?_ ?_ a
  · simp only [allZ7, sumListInt_cons, sumListInt_nil, Int.add_zero]
    have h : ∀ v : Z7, z7Sub v 0 = v := z7Sub_zero
    simp only [h]
  · change f 6 + (f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega
  · change f 5 + (f 6 + (f 0 + (f 1 + (f 2 + (f 3 + (f 4 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega
  · change f 4 + (f 5 + (f 6 + (f 0 + (f 1 + (f 2 + (f 3 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega
  · change f 3 + (f 4 + (f 5 + (f 6 + (f 0 + (f 1 + (f 2 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega
  · change f 2 + (f 3 + (f 4 + (f 5 + (f 6 + (f 0 + (f 1 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega
  · change f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + (f 0 + 0)))))) =
           f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + 0))))))
    omega

theorem vec_sum_sub_shift (d : Nat) (a : Vec d) (f : Vec d → Int) :
    sumListInt (allVec d) (fun v => f (vecSub v a)) = sumListInt (allVec d) f := by
  induction d with
  | zero =>
    have h0 : vecSub (Fin.elim0 : Vec 0) a = Fin.elim0 := funext (fun j => j.elim0)
    simp [allVec, h0]
  | succ d ih =>
    simp only [allVec, sumListInt_flatMap, sumListInt_map]
    have hstep : ∀ x : Z7,
        sumListInt (allVec d) (fun t => f (vecSub (finCons x t) a)) =
          sumListInt (allVec d) (fun t => f (finCons (z7Sub x (a 0)) t)) := by
      intro x
      have := ih (finTail a) (fun t => f (finCons (z7Sub x (a 0)) t))
      rw [← this]
      apply sumListInt_congr
      intro t _
      congr 1
      funext j
      exact Fin.cases rfl (fun _ => rfl) j
    rw [sumListInt_congr allZ7 (fun x _ => hstep x)]
    exact z7_sum_sub_shift (a 0) (fun x => sumListInt (allVec d) (fun t => f (finCons x t)))

/-! ## Section 4: Exact 1D and d-D Clique-Overlap Count Lemma -/

/-- Exact 1D overlap count `|{v ∈ ℤ₇ : v - a ∈ {0,1} ∧ v - b ∈ {0,1}}|`. -/
def c1 (a b : Z7) : Nat :=
  sumListNat allZ7 (fun v => if inUnitInterval a v && inUnitInterval b v then 1 else 0)

theorem c1_eq (a b : Z7) :
    c1 a b = if a = b then 2 else if C7Adj a b then 1 else 0 := by
  have hall : ∀ x y : Z7, c1 x y = if x = y then 2 else if C7Adj x y then 1 else 0 := by
    intro x y
    refine z7_cases (P := fun x => c1 x y = if x = y then 2 else if C7Adj x y then 1 else 0)
      ?_ ?_ ?_ ?_ ?_ ?_ ?_ x <;>
    refine z7_cases (P := fun y => c1 _ y = if _ = y then 2 else if C7Adj _ y then 1 else 0)
      ?_ ?_ ?_ ?_ ?_ ?_ ?_ y <;>
    decide
  exact hall a b

/-- Exact `d`-dimensional overlap count `|{v ∈ ℤ₇ᵈ : v - a ∈ {0,1}ᵈ ∧ v - b ∈ {0,1}ᵈ}|`. -/
def overlapCount (d : Nat) (a b : Vec d) : Nat :=
  sumListNat (allVec d) (fun v => if inCubeShift d a v && inCubeShift d b v then 1 else 0)

def prodFin : (d : Nat) → (Fin d → Nat) → Nat
  | 0, _ => 1
  | d + 1, f => f 0 * prodFin d (fun j => f j.succ)

theorem overlapCount_eq_prod (d : Nat) (a b : Vec d) :
    overlapCount d a b = prodFin d (fun j => c1 (a j) (b j)) := by
  induction d with
  | zero =>
    simp [overlapCount, allVec, prodFin, inCubeShift]
  | succ d ih =>
    simp only [overlapCount, allVec, sumListNat_flatMap, sumListNat_map, prodFin]
    have hsplit : ∀ (x : Z7) (t : Vec d),
        (inCubeShift (d + 1) a (finCons x t) && inCubeShift (d + 1) b (finCons x t)) =
          ((inUnitInterval (a 0) x && inUnitInterval (b 0) x) &&
           (inCubeShift d (finTail a) t && inCubeShift d (finTail b) t)) := by
      intro x t
      simp only [inCubeShift, List.finRange_succ, List.all_cons, List.all_map, finCons_zero,
        Function.comp_def, finCons_succ, finTail]
      cases inUnitInterval (a 0) x <;>
        cases inUnitInterval (b 0) x <;>
        cases (List.finRange d).all (fun j => inUnitInterval (a j.succ) (t j)) <;>
        cases (List.finRange d).all (fun j => inUnitInterval (b j.succ) (t j)) <;>
        rfl
    have hinner : ∀ x : Z7,
        sumListNat (allVec d) (fun t =>
          if inCubeShift (d + 1) a (finCons x t) && inCubeShift (d + 1) b (finCons x t)
          then 1 else 0) =
        (if inUnitInterval (a 0) x && inUnitInterval (b 0) x then 1 else 0) *
          overlapCount d (finTail a) (finTail b) := by
      intro x
      rw [sumListNat_congr (allVec d) (fun t _ => by rw [hsplit x t])]
      by_cases hx : (inUnitInterval (a 0) x && inUnitInterval (b 0) x) = true
      · simp [hx, overlapCount]
      · simp [hx, sumListNat_zero]
    rw [sumListNat_congr allZ7 (fun x _ => hinner x)]
    rw [sumListNat_mul_right]
    rw [ih (finTail a) (finTail b)]
    rfl

theorem prodFin_c1_eq (d : Nat) (a b : Vec d) :
    prodFin d (fun j => c1 (a j) (b j)) =
      if a = b then 2 ^ d
      else if C7PowAdj d a b then 2 ^ (d - hamDist d a b)
      else 0 := by
  have hprod_pow : ∀ (n : Nat) (f g : Fin n → Z7),
      prodFin n (fun j => c1 (f j) (g j)) =
        if ∀ j, C7ClosedAdj (f j) (g j) then 2 ^ sameCoords n f g else 0 := by
    intro n
    induction n with
    | zero =>
      intro f g
      simp [prodFin, sameCoords]
    | succ n ih =>
      intro f g
      have hsc : sameCoords (n + 1) f g =
          (if f 0 = g 0 then 1 else 0) + sameCoords n (finTail f) (finTail g) := by
        simp [sameCoords, List.finRange_succ, sumListNat_map, finTail]
        rfl
      have hall : (∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j)) ↔
          (C7ClosedAdj (f 0) (g 0) ∧ ∀ j : Fin n, C7ClosedAdj (f j.succ) (g j.succ)) := by
        constructor
        · intro h; exact ⟨h 0, fun j => h j.succ⟩
        · rintro ⟨h0, hs⟩ j; exact Fin.cases h0 hs j
      have iht := ih (finTail f) (finTail g)
      simp only [finTail] at iht
      rw [show prodFin (n + 1) (fun j => c1 (f j) (g j)) =
            c1 (f 0) (g 0) * prodFin n (fun j => c1 (f j.succ) (g j.succ)) from rfl]
      rw [c1_eq (f 0) (g 0), iht, hsc]
      by_cases h0eq : f 0 = g 0
      · by_cases hs : ∀ j : Fin n, C7ClosedAdj (f j.succ) (g j.succ)
        · have hallT : ∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j) :=
            hall.mpr ⟨Or.inl h0eq, hs⟩
          rw [if_pos h0eq, if_pos h0eq, if_pos hs, if_pos hallT, Nat.add_comm 1 _, Nat.pow_succ,
            Nat.mul_comm]
        · have hallF : ¬ ∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j) :=
            fun h => hs (hall.mp h).2
          simp [h0eq, hs, hallF]
      · by_cases h0adj : C7Adj (f 0) (g 0)
        · by_cases hs : ∀ j : Fin n, C7ClosedAdj (f j.succ) (g j.succ)
          · have hallT : ∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j) :=
              hall.mpr ⟨Or.inr h0adj, hs⟩
            simp [h0eq, h0adj, hs, hallT]
          · have hallF : ¬ ∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j) :=
              fun h => hs (hall.mp h).2
            simp [h0eq, h0adj, hs, hallF]
        · have hallF : ¬ ∀ j : Fin (n + 1), C7ClosedAdj (f j) (g j) := by
            intro h
            rcases (hall.mp h).1 with heq | hadj
            · exact h0eq heq
            · exact h0adj hadj
          simp [h0eq, h0adj, hallF]
  rw [hprod_pow d a b]
  by_cases hab : a = b
  · subst hab
    have hall : ∀ j : Fin d, C7ClosedAdj (a j) (a j) := fun j => C7ClosedAdj_refl (a j)
    simp [hall, sameCoords_eq_d_of_eq]
  · simp only [hab, ↓reduceIte, C7PowAdj, ne_eq, not_false_eq_true, true_and,
      sameCoords_eq_sub_hamDist]

/-- **Exact Clique-Overlap Kernel Theorem (all `d : Nat`).** -/
theorem overlapCount_eq (d : Nat) (a b : Vec d) :
    overlapCount d a b =
      if a = b then 2 ^ d
      else if C7PowAdj d a b then 2 ^ (d - hamDist d a b)
      else 0 := by
  rw [overlapCount_eq_prod, prodFin_c1_eq]

/-! ## Section 5: Clique-Sum `y = 1_{0,1}^d * x` and Exact Decomposition -/

/-- Clique-sum convolution `y_v = (1_{0,1}^d * x)_v = ∑_{k ∈ {0,1}ᵈ} x_{v - k}`. -/
def cliqueSum (d : Nat) (x : Vec d → Int) (v : Vec d) : Int :=
  sumListInt (allBits d) (fun k => x (vecSub v (cubeShift k)))

/-- Equivalent indicator form: `y_v = ∑_{a ∈ ℤ₇ᵈ} 1_{v - a ∈ {0,1}ᵈ} x_a`. -/
theorem cliqueSum_eq_indicator_sum (d : Nat) (x : Vec d → Int) (v : Vec d) :
    cliqueSum d x v =
      sumListInt (allVec d) (fun a => if inCubeShift d a v then x a else 0) := by
  have h1 : ∀ k : BitVec d,
      sumListInt (allVec d) (fun a => if vecSub v (cubeShift k) = a then x a else 0) =
        x (vecSub v (cubeShift k)) := by
    intro k
    have hcong : sumListInt (allVec d) (fun a => if vecSub v (cubeShift k) = a then x a else 0) =
        sumListInt (allVec d) (fun a => if a = vecSub v (cubeShift k) then x a else 0) :=
      sumListInt_congr (allVec d) (fun a _ => by
        by_cases h : a = vecSub v (cubeShift k)
        · subst h; simp
        · have h' : vecSub v (cubeShift k) ≠ a := Ne.symm h; simp [h, h'])
    rw [hcong]
    exact sumListInt_ite_eq (allVec d) (vecSub v (cubeShift k)) x (nodup_allVec d)
      (mem_allVec _)
  calc
    cliqueSum d x v
        = sumListInt (allBits d) (fun k =>
            sumListInt (allVec d) (fun a => if vecSub v (cubeShift k) = a then x a else 0)) := by
            apply sumListInt_congr; intro k _; exact (h1 k).symm
    _ = sumListInt (allVec d) (fun a =>
            sumListInt (allBits d) (fun k => if vecSub v (cubeShift k) = a then x a else 0)) :=
            sumListInt_swap (allBits d) (allVec d) _
    _ = sumListInt (allVec d) (fun a => if inCubeShift d a v then x a else 0) := by
            apply sumListInt_congr
            intro a _
            by_cases ha : inCubeShift d a v = true
            · rw [if_pos ha]
              rcases (inCubeShift_iff_vecSub_eq_cubeShift d a v).mp ha with ⟨k₀, hk₀⟩
              have hinj : ∀ k : BitVec d, vecSub v (cubeShift k) = a → k = k₀ := by
                intro k hk
                funext j
                exact z7Sub_bit_inj (v j) (congrFun (hk.trans hk₀.symm) j)
              have hcong : sumListInt (allBits d)
                    (fun k => if vecSub v (cubeShift k) = a then x a else 0) =
                  sumListInt (allBits d)
                    (fun k => if k = k₀ then x a else 0) :=
                sumListInt_congr (allBits d) (fun k _ => by
                  by_cases hkk : k = k₀
                  · subst hkk; simp [hk₀]
                  · have hne : vecSub v (cubeShift k) ≠ a := fun hk => hkk (hinj k hk)
                    simp [hkk, hne])
              rw [hcong]
              exact sumListInt_ite_eq (allBits d) k₀ (fun _ => x a) (nodup_allBits d)
                (mem_allBits k₀)
            · rw [if_neg ha]
              rw [sumListInt_congr (allBits d) (g := fun _ => (0 : Int))]
              · exact sumListInt_zero (allBits d)
              · intro k _
                have hne : vecSub v (cubeShift k) ≠ a := fun hk =>
                  ha ((inCubeShift_iff_vecSub_eq_cubeShift d a v).mpr ⟨k, hk⟩)
                simp [hne]

/-- Conservation of total mass: `∑_v y_v = 2ᵈ ∑_a x_a`. -/
theorem sum_cliqueSum (d : Nat) (x : Vec d → Int) :
    sumListInt (allVec d) (cliqueSum d x) =
      ((2 ^ d : Nat) : Int) * sumListInt (allVec d) x := by
  calc
    sumListInt (allVec d) (cliqueSum d x)
        = sumListInt (allBits d) (fun k =>
            sumListInt (allVec d) (fun v => x (vecSub v (cubeShift k)))) :=
            sumListInt_swap (allVec d) (allBits d) _
    _ = sumListInt (allBits d) (fun _ => sumListInt (allVec d) x) := by
            apply sumListInt_congr; intro k _; exact vec_sum_sub_shift d (cubeShift k) x
    _ = ((allBits d).length : Int) * sumListInt (allVec d) x := by
            have hconst : ∀ (l : List (BitVec d)) (c : Int),
                sumListInt l (fun _ => c) = (l.length : Int) * c := by
              intro l c
              induction l with
              | nil => simp
              | cons _ _ ih => simp [ih, Int.add_mul, Int.add_comm]
            exact hconst (allBits d) _
    _ = ((2 ^ d : Nat) : Int) * sumListInt (allVec d) x := by
            rw [length_allBits]

def sumSq (d : Nat) (x : Vec d → Int) : Int :=
  sumListInt (allVec d) (fun v => x v * x v)

/-- Unnormalized edge energy:
    `∑_{(a,b) : a ~ b in C₇^⊠ᵈ} 2^{d - hamDist(a,b)} · x_a · x_b`. -/
def rawEdgeEnergy (d : Nat) (x : Vec d → Int) : Int :=
  sumListInt (allVec d) (fun a =>
    sumListInt (allVec d) (fun b =>
      if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (x a * x b) else 0))

/-- **Exact Decomposition Identity (all `d : Nat`, all `x : Vec d → Int`):**
    `∑_{v ∈ ℤ₇ᵈ} y_v² = 2ᵈ · ∑_{a ∈ ℤ₇ᵈ} x_a² + rawEdgeEnergy d x`. -/
theorem sum_sq_cliqueSum_eq (d : Nat) (x : Vec d → Int) :
    sumSq d (cliqueSum d x) =
      ((2 ^ d : Nat) : Int) * sumSq d x + rawEdgeEnergy d x := by
  have hexpand : ∀ v : Vec d,
      cliqueSum d x v * cliqueSum d x v =
        sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun b =>
            if inCubeShift d a v && inCubeShift d b v then x a * x b else 0)) := by
    intro v
    rw [cliqueSum_eq_indicator_sum, ← sumListInt_mul_right]
    apply sumListInt_congr; intro a _
    rw [← sumListInt_mul_left]
    apply sumListInt_congr; intro b _
    cases inCubeShift d a v <;> cases inCubeShift d b v <;> simp
  calc
    sumSq d (cliqueSum d x)
        = sumListInt (allVec d) (fun v =>
            sumListInt (allVec d) (fun a =>
              sumListInt (allVec d) (fun b =>
                if inCubeShift d a v && inCubeShift d b v then x a * x b else 0))) := by
            apply sumListInt_congr; intro v _; exact hexpand v
    _ = sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun v =>
            sumListInt (allVec d) (fun b =>
              if inCubeShift d a v && inCubeShift d b v then x a * x b else 0))) :=
            sumListInt_swap (allVec d) (allVec d) _
    _ = sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun b =>
            sumListInt (allVec d) (fun v =>
              if inCubeShift d a v && inCubeShift d b v then x a * x b else 0))) := by
            apply sumListInt_congr; intro a _; exact sumListInt_swap (allVec d) (allVec d) _
    _ = sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun b =>
            (overlapCount d a b : Int) * (x a * x b))) := by
            apply sumListInt_congr; intro a _
            apply sumListInt_congr; intro b _
            exact sumListInt_const_mul_ite (allVec d) (x a * x b)
              (fun v => inCubeShift d a v && inCubeShift d b v)
    _ = sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun b =>
            (if a = b then ((2 ^ d : Nat) : Int) * (x a * x b) else 0) +
            (if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (x a * x b)
             else 0))) := by
            apply sumListInt_congr; intro a _
            apply sumListInt_congr; intro b _
            rw [overlapCount_eq]
            by_cases hab : a = b
            · subst hab; simp [C7PowAdj_irrefl]
            · by_cases hadj : C7PowAdj d a b
              · simp [hab, hadj]
              · simp [hab, hadj]
    _ = sumListInt (allVec d) (fun a =>
          sumListInt (allVec d) (fun b =>
            if a = b then ((2 ^ d : Nat) : Int) * (x a * x b) else 0)) +
        rawEdgeEnergy d x := by
            unfold rawEdgeEnergy
            rw [← sumListInt_add]
            apply sumListInt_congr; intro a _
            exact sumListInt_add (allVec d) _ _
    _ = ((2 ^ d : Nat) : Int) * sumSq d x + rawEdgeEnergy d x := by
            congr 1
            unfold sumSq
            rw [← sumListInt_mul_left]
            apply sumListInt_congr; intro a _
            have hcong : sumListInt (allVec d)
                  (fun b => if a = b then ((2 ^ d : Nat) : Int) * (x a * x b) else 0) =
                sumListInt (allVec d)
                  (fun b => if b = a then ((2 ^ d : Nat) : Int) * (x a * x b) else 0) :=
              sumListInt_congr (allVec d) (fun b _ => by
                by_cases h : b = a
                · subst h; simp
                · have h' : a ≠ b := Ne.symm h; simp [h, h'])
            rw [hcong]
            exact sumListInt_ite_eq (allVec d) a
              (fun b => ((2 ^ d : Nat) : Int) * (x a * x b)) (nodup_allVec d) (mem_allVec a)

/-- Nonnegativity of edge energy when `x ≥ 0`. -/
theorem rawEdgeEnergy_nonneg (d : Nat) (x : Vec d → Int) (hx : ∀ v, 0 ≤ x v) :
    0 ≤ rawEdgeEnergy d x := by
  apply sumListInt_nonneg
  intro a _
  apply sumListInt_nonneg
  intro b _
  by_cases hadj : C7PowAdj d a b
  · simp only [hadj, ↓reduceIte]
    exact Int.mul_nonneg (Int.natCast_nonneg _) (Int.mul_nonneg (hx a) (hx b))
  · simp [hadj]

/-- **Exact Characterization:** for `x ≥ 0`, `rawEdgeEnergy d x = 0` iff `supp(x)` is an
    independent set in `C₇^⊠ᵈ`. -/
theorem rawEdgeEnergy_eq_zero_iff_indep (d : Nat) (x : Vec d → Int) (hx : ∀ v, 0 ≤ x v) :
    rawEdgeEnergy d x = 0 ↔ IsIndepSetC7Pow d (fun v => x v ≠ 0) := by
  have hinner_nn : ∀ (a b : Vec d), 0 ≤
      (if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (x a * x b) else 0) := by
    intro a b
    by_cases hadj : C7PowAdj d a b
    · simp only [hadj, ↓reduceIte]
      exact Int.mul_nonneg (Int.natCast_nonneg _) (Int.mul_nonneg (hx a) (hx b))
    · simp [hadj]
  have houter_nn : ∀ a ∈ allVec d, 0 ≤ sumListInt (allVec d) (fun b =>
      if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (x a * x b) else 0) :=
    fun a _ => sumListInt_nonneg (allVec d) _ (fun b _ => hinner_nn a b)
  rw [rawEdgeEnergy, sumListInt_eq_zero_iff_of_nonneg (allVec d) _ houter_nn]
  constructor
  · intro h a b ha hb _ hadj
    have hrow := h a (mem_allVec a)
    rw [sumListInt_eq_zero_iff_of_nonneg (allVec d) _ (fun b' _ => hinner_nn a b')] at hrow
    have hterm := hrow b (mem_allVec b)
    simp only [hadj, ↓reduceIte] at hterm
    have hpos : 0 < (2 ^ (d - hamDist d a b) : Nat) := Nat.two_pow_pos _
    have hmul : x a * x b = 0 := by
      rcases Int.mul_eq_zero.mp hterm with hp | hm
      · omega
      · exact hm
    rcases Int.mul_eq_zero.mp hmul with hxa | hxb
    · exact ha hxa
    · exact hb hxb
  · intro hindep a _
    rw [sumListInt_eq_zero_iff_of_nonneg (allVec d) _ (fun b' _ => hinner_nn a b')]
    intro b _
    by_cases hadj : C7PowAdj d a b
    · simp only [hadj, ↓reduceIte]
      by_cases hxa : x a = 0
      · simp [hxa]
      · by_cases hxb : x b = 0
        · simp [hxb]
        · exact False.elim (hindep hxa hxb hadj.1 hadj)
    · simp [hadj]

theorem rawEdgeEnergy_eq_zero_iff_indep_pos (d : Nat) (x : Vec d → Int) (hx : ∀ v, 0 ≤ x v) :
    rawEdgeEnergy d x = 0 ↔ IsIndepSetC7Pow d (fun v => 0 < x v) := by
  rw [rawEdgeEnergy_eq_zero_iff_indep d x hx]
  have hiff : ∀ v, (x v ≠ 0) ↔ (0 < x v) := fun v => by have := hx v; omega
  constructor
  · intro h a b ha hb; exact h ((hiff a).mpr ha) ((hiff b).mpr hb)
  · intro h a b ha hb; exact h ((hiff a).mp ha) ((hiff b).mp hb)

/-- Pointwise dominance: `x_v ≤ y_v` when `x ≥ 0` (so `x ≤ 1` follows from `y ≤ 1`). -/
theorem x_le_cliqueSum (d : Nat) (x : Vec d → Int) (hx : ∀ v, 0 ≤ x v) (v : Vec d) :
    x v ≤ cliqueSum d x v := by
  rw [cliqueSum_eq_indicator_sum]
  have hnn : ∀ a ∈ allVec d, 0 ≤ (if inCubeShift d a v then x a else 0) := by
    intro a _; by_cases h : inCubeShift d a v = true <;> simp [h, hx a]
  have hle := sumListInt_le_of_nonneg_of_mem (allVec d)
    (fun a => if inCubeShift d a v then x a else 0) hnn (mem_allVec v)
  simpa [inCubeShift_self] using hle

theorem cliqueSum_nonneg (d : Nat) (x : Vec d → Int) (hx : ∀ v, 0 ≤ x v) (v : Vec d) :
    0 ≤ cliqueSum d x v :=
  Int.le_trans (hx v) (x_le_cliqueSum d x hx v)

/-- Scaled integer form of `Ψ_d ≤ 1`: if `0 ≤ x` and `y_v ≤ S`, then
    `∑ y_v² ≤ S · 2ᵈ · ∑ x_a`. -/
theorem sum_sq_cliqueSum_le_mul_sum (d : Nat) (x : Vec d → Int) (S : Int)
    (hx : ∀ v, 0 ≤ x v) (hy : ∀ v, cliqueSum d x v ≤ S) :
    sumSq d (cliqueSum d x) ≤ S * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) x) := by
  rw [← sum_cliqueSum d x, ← sumListInt_mul_left]
  apply sumListInt_le_of_le
  intro v _
  exact Int.mul_le_mul_of_nonneg_right (hy v) (cliqueSum_nonneg d x hx v)

/-- Equality characterization: `∑ y_v² = S · 2ᵈ · ∑ x_a` iff every `y_v ∈ {0, S}`. -/
theorem sum_sq_cliqueSum_eq_mul_sum_iff (d : Nat) (x : Vec d → Int) (S : Int)
    (hx : ∀ v, 0 ≤ x v) (hy : ∀ v, cliqueSum d x v ≤ S) :
    sumSq d (cliqueSum d x) = S * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) x) ↔
      ∀ v, cliqueSum d x v = 0 ∨ cliqueSum d x v = S := by
  unfold sumSq
  rw [← sum_cliqueSum d x, ← sumListInt_mul_left]
  have hle : ∀ v ∈ allVec d,
      cliqueSum d x v * cliqueSum d x v ≤ S * cliqueSum d x v :=
    fun v _ => Int.mul_le_mul_of_nonneg_right (hy v) (cliqueSum_nonneg d x hx v)
  rw [sumListInt_eq_iff_of_le (allVec d) _ _ hle]
  constructor
  · intro h v
    have hv := h v (mem_allVec v)
    have hzero : (S - cliqueSum d x v) * cliqueSum d x v = 0 := by
      rw [Int.sub_mul, hv]; exact Int.sub_self _
    rcases Int.mul_eq_zero.mp hzero with h1 | h2
    · exact Or.inr (by omega)
    · exact Or.inl h2
  · intro h v _
    rcases h v with h0 | hS
    · simp [h0]
    · simp [hS]

/-- Explicit `d = 1` specialization:
    `∑ y_v² = 2 ∑ x_v² + 2 ∑_{i ∈ ℤ₇} x_i x_{i+1}`. -/
theorem sum_sq_cliqueSum_d1 (x : Vec 1 → Int) :
    sumSq 1 (cliqueSum 1 x) =
      2 * sumSq 1 x +
        2 * sumListInt allZ7 (fun i =>
          x (fun _ => i) * x (fun _ => z7Add i 1)) := by
  rw [sum_sq_cliqueSum_eq]
  congr 1
  simp only [rawEdgeEnergy, allVec, sumListInt_flatMap, sumListInt_map]
  have hcons : ∀ a : Z7, (finCons a Fin.elim0 : Vec 1) = (fun _ => a) := by
    intro a; funext k; exact fin1_cases (P := fun k => finCons a Fin.elim0 k = a) rfl k
  have hadj_iff : ∀ a b : Z7, C7PowAdj 1 (fun _ => a) (fun _ => b) ↔ C7Adj a b := by
    intro a b
    constructor
    · rintro ⟨hne, h⟩
      rcases h 0 with heq | hadj
      · exact False.elim (hne (funext (fun k => fin1_cases (P := fun k => a = b) heq k)))
      · exact hadj
    · intro hadj
      exact ⟨fun heq => C7Adj_irrefl a (by simpa [congrFun heq 0] using hadj),
        fun k => fin1_cases (P := fun k => C7ClosedAdj a b) (Or.inr hadj) k⟩
  have hham : ∀ a b : Z7, a ≠ b → hamDist 1 (fun _ => a) (fun _ => b) = 1 := by
    intro a b hne
    simp [hamDist, List.finRange_succ, List.finRange_zero, sumListNat_cons, hne]
  have hinner : ∀ i : Z7,
      sumListInt allZ7 (fun j =>
        if C7PowAdj 1 (finCons i Fin.elim0) (finCons j Fin.elim0) then
          ((2 ^ (1 - hamDist 1 (finCons i Fin.elim0) (finCons j Fin.elim0)) : Nat) : Int) *
            (x (finCons i Fin.elim0) * x (finCons j Fin.elim0))
        else 0) =
      x (fun _ => i) * x (fun _ => z7Add i 1) +
        x (fun _ => z7Sub i 1) * x (fun _ => i) := by
    intro i
    have hstep1 :
        sumListInt allZ7 (fun j =>
          if C7PowAdj 1 (finCons i Fin.elim0) (finCons j Fin.elim0) then
            ((2 ^ (1 - hamDist 1 (finCons i Fin.elim0) (finCons j Fin.elim0)) : Nat) : Int) *
              (x (finCons i Fin.elim0) * x (finCons j Fin.elim0))
          else 0) =
        sumListInt allZ7 (fun j =>
          if C7Adj i j then x (fun _ => i) * x (fun _ => j) else 0) :=
      sumListInt_congr allZ7 (fun j _ => by
        rw [hcons i, hcons j]
        by_cases hij : C7Adj i j
        · have hne : i ≠ j := fun heq => C7Adj_irrefl i (heq ▸ hij)
          rw [if_pos ((hadj_iff i j).mpr hij), if_pos hij, hham i j hne]
          simp
        · rw [if_neg (fun h => hij ((hadj_iff i j).mp h)), if_neg hij])
    rw [hstep1]
    have hrow : ∀ a : Z7,
        sumListInt allZ7 (fun j => if C7Adj a j then x (fun _ => a) * x (fun _ => j) else 0) =
          x (fun _ => a) * x (fun _ => z7Add a 1) +
            x (fun _ => z7Sub a 1) * x (fun _ => a) := by
      intro a
      have hc : ∀ b : Z7, C7Adj a b ↔ (b = z7Add a 1 ∨ b = z7Sub a 1) := by
        intro b
        refine z7_cases (P := fun a => C7Adj a b ↔ (b = z7Add a 1 ∨ b = z7Sub a 1))
          ?_ ?_ ?_ ?_ ?_ ?_ ?_ a <;>
        refine z7_cases (P := fun b => C7Adj _ b ↔ (b = z7Add _ 1 ∨ b = z7Sub _ 1))
          ?_ ?_ ?_ ?_ ?_ ?_ ?_ b <;>
        decide
      have hne1 : z7Add a 1 ≠ z7Sub a 1 := by
        refine z7_cases (P := fun a => z7Add a 1 ≠ z7Sub a 1)
          ?_ ?_ ?_ ?_ ?_ ?_ ?_ a <;> decide
      have hterm : ∀ b ∈ allZ7,
          (if C7Adj a b then x (fun _ => a) * x (fun _ => b) else 0) =
          (if b = z7Add a 1 then x (fun _ => a) * x (fun _ => b) else 0) +
          (if b = z7Sub a 1 then x (fun _ => a) * x (fun _ => b) else 0) := by
        intro b _
        by_cases h1 : b = z7Add a 1
        · have h2 : b ≠ z7Sub a 1 := fun h2 => hne1 (h1.symm.trans h2)
          rw [if_pos ((hc b).mpr (Or.inl h1)), if_pos h1, if_neg h2, Int.add_zero]
        · by_cases h2 : b = z7Sub a 1
          · rw [if_pos ((hc b).mpr (Or.inr h2)), if_neg h1, if_pos h2, Int.zero_add]
          · rw [if_neg (fun h => ((hc b).mp h).elim h1 h2), if_neg h1, if_neg h2, Int.add_zero]
      rw [sumListInt_congr allZ7 hterm, sumListInt_add,
        sumListInt_ite_eq allZ7 (z7Add a 1) (fun b => x (fun _ => a) * x (fun _ => b))
          nodup_allZ7 (mem_allZ7 _),
        sumListInt_ite_eq allZ7 (z7Sub a 1) (fun b => x (fun _ => a) * x (fun _ => b))
          nodup_allZ7 (mem_allZ7 _),
        Int.mul_comm (x (fun _ => a)) (x (fun _ => z7Sub a 1))]
    exact hrow i
  have hshift :
      sumListInt allZ7 (fun i => x (fun _ => z7Sub i 1) * x (fun _ => i)) =
        sumListInt allZ7 (fun i => x (fun _ => i) * x (fun _ => z7Add i 1)) := by
    rw [← z7_sum_sub_shift 1 (fun i => x (fun _ => i) * x (fun _ => z7Add i 1))]
    apply sumListInt_congr
    intro i _
    simp [z7Sub_add_cancel i 1]
  have houter : ∀ i ∈ allZ7,
      sumListInt [Fin.elim0] (fun s =>
        sumListInt allZ7 (fun j =>
          sumListInt [Fin.elim0] (fun t =>
            if C7PowAdj 1 (finCons i s) (finCons j t) then
              ((2 ^ (1 - hamDist 1 (finCons i s) (finCons j t)) : Nat) : Int) *
                (x (finCons i s) * x (finCons j t))
            else 0))) =
      x (fun _ => i) * x (fun _ => z7Add i 1) +
        x (fun _ => z7Sub i 1) * x (fun _ => i) := by
    intro i _
    simp only [sumListInt_cons, sumListInt_nil, Int.add_zero]
    exact hinner i
  rw [sumListInt_congr allZ7 houter, sumListInt_add, hshift]
  omega

/-! ## Section 6: Finite-Support Sparse Representation (`FinSuppInt d`) -/

/-- A finite-support `Int`-scaled vector on `ℤ₇ᵈ`, stored as an association list
    with unique keys (`Nodup`). -/
structure FinSuppInt (d : Nat) where
  entries : List (Vec d × Int)
  nodup : (entries.map Prod.fst).Nodup

namespace FinSuppInt

def lookup {d : Nat} : List (Vec d × Int) → Vec d → Int
  | [], _ => 0
  | (k, val) :: rest, v => if v = k then val else lookup rest v

def eval {d : Nat} (x : FinSuppInt d) (v : Vec d) : Int :=
  lookup x.entries v

def supp {d : Nat} (x : FinSuppInt d) : Vec d → Prop :=
  fun v => x.eval v ≠ 0

theorem lookup_eq_of_mem {d : Nat} (l : List (Vec d × Int))
    (hnd : (l.map Prod.fst).Nodup) {k : Vec d} {val : Int} (hm : (k, val) ∈ l) :
    lookup l k = val := by
  induction l with
  | nil => cases hm
  | cons p ps ih =>
    rcases p with ⟨k', val'⟩
    simp only [List.map_cons, List.nodup_cons] at hnd
    cases hm with
    | head => simp [lookup]
    | tail _ hps =>
      have hne : k ≠ k' := fun heq => hnd.1 (heq ▸ List.mem_map_of_mem (f := Prod.fst) hps)
      simp [lookup, hne, ih hnd.2 hps]

theorem lookup_eq_zero_of_not_mem {d : Nat} (l : List (Vec d × Int)) {v : Vec d}
    (hnm : v ∉ l.map Prod.fst) : lookup l v = 0 := by
  induction l with
  | nil => rfl
  | cons p ps ih =>
    rcases p with ⟨k', val'⟩
    simp only [List.map_cons, List.mem_cons, not_or] at hnm
    simp [lookup, hnm.1, ih hnm.2]

theorem mem_keys_of_eval_ne_zero {d : Nat} (x : FinSuppInt d) {v : Vec d}
    (hne : x.eval v ≠ 0) : v ∈ x.entries.map Prod.fst :=
  if h : v ∈ x.entries.map Prod.fst then h
  else False.elim (hne (lookup_eq_zero_of_not_mem x.entries h))

theorem sumListInt_entries_eq_key {d : Nat} (x : FinSuppInt d)
    (g : Vec d → Int → Int) (hg0 : ∀ v, g v 0 = 0) :
    sumListInt x.entries (fun p => g p.1 p.2) =
      sumListInt (allVec d) (fun v => g v (x.eval v)) := by
  have hmap : sumListInt x.entries (fun p => g p.1 p.2) =
      sumListInt (x.entries.map Prod.fst) (fun v => g v (x.eval v)) := by
    rw [sumListInt_map]
    apply sumListInt_congr
    intro p hp
    rcases p with ⟨k, val⟩
    simp only [eval, lookup_eq_of_mem x.entries x.nodup hp]
  rw [hmap]
  exact sumListInt_eq_of_nodup_supp (x.entries.map Prod.fst) (allVec d)
    (fun v => g v (x.eval v)) x.nodup (nodup_allVec d)
    (fun v hv => x.mem_keys_of_eval_ne_zero (fun h0 => hv (by simp [h0, hg0])))
    (fun v _ => mem_allVec v)

def sumSqSupp {d : Nat} (x : FinSuppInt d) : Int :=
  sumListInt x.entries (fun p => p.2 * p.2)

def cliqueSumSupp {d : Nat} (x : FinSuppInt d) (v : Vec d) : Int :=
  sumListInt x.entries (fun p => if inCubeShift d p.1 v then p.2 else 0)

def rawEdgeEnergySupp {d : Nat} (x : FinSuppInt d) : Int :=
  sumListInt x.entries (fun pa =>
    sumListInt x.entries (fun pb =>
      if C7PowAdj d pa.1 pb.1 then
        ((2 ^ (d - hamDist d pa.1 pb.1) : Nat) : Int) * (pa.2 * pb.2)
      else 0))

/-- Deduplicated list preserving membership and `Nodup`. -/
def dedup {α : Type} [DecidableEq α] : List α → List α
  | [] => []
  | a :: as => if a ∈ dedup as then dedup as else a :: dedup as

theorem mem_dedup {α : Type} [DecidableEq α] (l : List α) (x : α) :
    x ∈ dedup l ↔ x ∈ l := by
  induction l with
  | nil => simp [dedup]
  | cons a as ih =>
    simp only [dedup]
    by_cases ha : a ∈ dedup as
    · simp only [ha, ↓reduceIte, ih, List.mem_cons]
      constructor
      · intro h; exact Or.inr h
      · rintro (rfl | h)
        · exact ih.mp ha
        · exact h
    · simp [ha, ih]

theorem nodup_dedup {α : Type} [DecidableEq α] (l : List α) : (dedup l).Nodup := by
  induction l with
  | nil => simp [dedup]
  | cons a as ih =>
    simp only [dedup]
    by_cases ha : a ∈ dedup as
    · simp [ha, ih]
    · simp [ha, ih]

def suppY {d : Nat} (x : FinSuppInt d) : List (Vec d) :=
  dedup (x.entries.flatMap (fun p => (allBits d).map (fun k => vecAdd p.1 (cubeShift k))))

def sumSqSuppY {d : Nat} (x : FinSuppInt d) : Int :=
  sumListInt x.suppY (fun v => x.cliqueSumSupp v * x.cliqueSumSupp v)

theorem sumSqSupp_eq {d : Nat} (x : FinSuppInt d) :
    x.sumSqSupp = sumSq d x.eval :=
  x.sumListInt_entries_eq_key (fun _ t => t * t) (fun _ => by simp)

theorem cliqueSumSupp_eq {d : Nat} (x : FinSuppInt d) (v : Vec d) :
    x.cliqueSumSupp v = cliqueSum d x.eval v := by
  rw [cliqueSum_eq_indicator_sum]
  exact x.sumListInt_entries_eq_key
    (fun a t => if inCubeShift d a v then t else 0)
    (fun _ => by simp)

theorem rawEdgeEnergySupp_eq {d : Nat} (x : FinSuppInt d) :
    x.rawEdgeEnergySupp = rawEdgeEnergy d x.eval := by
  rw [rawEdgeEnergySupp, rawEdgeEnergy]
  have hinner : ∀ pa : Vec d × Int,
      sumListInt x.entries (fun pb =>
        if C7PowAdj d pa.1 pb.1 then
          ((2 ^ (d - hamDist d pa.1 pb.1) : Nat) : Int) * (pa.2 * pb.2)
        else 0) =
      sumListInt (allVec d) (fun b =>
        if C7PowAdj d pa.1 b then
          ((2 ^ (d - hamDist d pa.1 b) : Nat) : Int) * (pa.2 * x.eval b)
        else 0) :=
    fun pa => x.sumListInt_entries_eq_key
      (fun b t => if C7PowAdj d pa.1 b then
        ((2 ^ (d - hamDist d pa.1 b) : Nat) : Int) * (pa.2 * t) else 0)
      (fun _ => by simp)
  rw [sumListInt_congr x.entries (fun pa _ => hinner pa)]
  exact x.sumListInt_entries_eq_key
    (fun a t => sumListInt (allVec d) (fun b =>
      if C7PowAdj d a b then
        ((2 ^ (d - hamDist d a b) : Nat) : Int) * (t * x.eval b) else 0))
    (fun _ => by
      rw [sumListInt_congr (allVec d) (g := fun _ => (0 : Int))]
      · exact sumListInt_zero (allVec d)
      · intro _ _; simp)

theorem mem_suppY_of_cliqueSum_ne_zero {d : Nat} (x : FinSuppInt d) {v : Vec d}
    (hne : cliqueSum d x.eval v ≠ 0) : v ∈ x.suppY := by
  rw [cliqueSum_eq_indicator_sum] at hne
  if hmem : v ∈ x.suppY then
    exact hmem
  else
    exfalso
    apply hne
    rw [sumListInt_congr (allVec d) (g := fun _ => (0 : Int))]
    · exact sumListInt_zero (allVec d)
    · intro a _
      by_cases ha : inCubeShift d a v = true
      · by_cases hxa : x.eval a = 0
        · simp [ha, hxa]
        · exfalso
          have hka : a ∈ x.entries.map Prod.fst := x.mem_keys_of_eval_ne_zero hxa
          rcases List.mem_map.mp hka with ⟨⟨a', val'⟩, hp, rfl⟩
          rcases (inCubeShift_iff_vecSub_eq_cubeShift d a' v).mp ha with ⟨k, hk⟩
          have hv : v = vecAdd a' (cubeShift k) := by
            rw [← hk]; exact (vecSub_add_cancel v (cubeShift k)).symm
          apply hmem
          rw [suppY, mem_dedup, List.mem_flatMap]
          exact ⟨(a', val'), hp, List.mem_map.mpr ⟨k, mem_allBits k, hv.symm⟩⟩
      · simp [ha]

theorem sumSqSuppY_eq {d : Nat} (x : FinSuppInt d) :
    x.sumSqSuppY = sumSq d (cliqueSum d x.eval) := by
  rw [sumSqSuppY, sumSq]
  rw [sumListInt_congr x.suppY (fun v _ => by rw [x.cliqueSumSupp_eq v])]
  exact sumListInt_eq_of_nodup_supp x.suppY (allVec d)
    (fun v => cliqueSum d x.eval v * cliqueSum d x.eval v)
    (nodup_dedup _) (nodup_allVec d)
    (fun v hv => x.mem_suppY_of_cliqueSum_ne_zero (fun h0 => hv (by simp [h0])))
    (fun v _ => mem_allVec v)

/-- **Finite-Support Decomposition Theorem (all `d : Nat`).** -/
theorem finSupp_decomp {d : Nat} (x : FinSuppInt d) :
    x.sumSqSuppY = ((2 ^ d : Nat) : Int) * x.sumSqSupp + x.rawEdgeEnergySupp := by
  rw [x.sumSqSuppY_eq, x.sumSqSupp_eq, x.rawEdgeEnergySupp_eq]
  exact sum_sq_cliqueSum_eq d x.eval

theorem finSupp_edgeEnergy_nonneg {d : Nat} (x : FinSuppInt d) (hx : ∀ v, 0 ≤ x.eval v) :
    0 ≤ x.rawEdgeEnergySupp := by
  rw [x.rawEdgeEnergySupp_eq]
  exact rawEdgeEnergy_nonneg d x.eval hx

theorem finSupp_edgeEnergy_eq_zero_iff_indep {d : Nat} (x : FinSuppInt d)
    (hx : ∀ v, 0 ≤ x.eval v) :
    x.rawEdgeEnergySupp = 0 ↔ IsIndepSetC7Pow d x.supp := by
  rw [x.rawEdgeEnergySupp_eq]
  exact rawEdgeEnergy_eq_zero_iff_indep d x.eval hx

end FinSuppInt

/-! ## Section 7: Self-Contained Rational `RatQ` and `Ψ_d = Φ_d + E_edge` -/

/-- Unreduced rational pair `(num, den)` with `den > 0`. -/
structure RatP where
  num : Int
  den : Nat
  den_pos : 0 < den

instance ratPSetoid : Setoid RatP where
  r a b := a.num * (b.den : Int) = b.num * (a.den : Int)
  iseqv := {
    refl := fun _ => rfl
    symm := fun h => h.symm
    trans := by
      intro a b c hab hbc
      have hbpos : (b.den : Int) ≠ 0 := Int.natCast_ne_zero.mpr (Nat.ne_of_gt b.den_pos)
      have h1 : a.num * (c.den : Int) * (b.den : Int) = b.num * (a.den : Int) * (c.den : Int) := by
        calc a.num * (c.den : Int) * (b.den : Int)
            = a.num * (b.den : Int) * (c.den : Int) := by
                rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
          _ = b.num * (a.den : Int) * (c.den : Int) := by rw [hab]
      have h2 : b.num * (a.den : Int) * (c.den : Int) = c.num * (a.den : Int) * (b.den : Int) := by
        calc b.num * (a.den : Int) * (c.den : Int)
            = b.num * (c.den : Int) * (a.den : Int) := by
                rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
          _ = c.num * (b.den : Int) * (a.den : Int) := by rw [hbc]
          _ = c.num * (a.den : Int) * (b.den : Int) := by
                rw [Int.mul_assoc, Int.mul_comm (b.den : Int) (a.den : Int), ← Int.mul_assoc]
      exact Int.eq_of_mul_eq_mul_right hbpos (h1.trans h2)
  }

/-- Exact rationals built purely from Lean 4 core (`Init`). -/
abbrev RatQ := Quotient ratPSetoid

namespace RatQ

def mk (n : Int) (d : Nat) (hd : 0 < d := by omega) : RatQ :=
  Quotient.mk ratPSetoid ⟨n, d, hd⟩

def ofInt (n : Int) : RatQ := mk n 1 (by decide)
def ofNat (n : Nat) : RatQ := ofInt (n : Int)
def zero : RatQ := ofInt 0
def one : RatQ := ofInt 1

instance : Zero RatQ := ⟨zero⟩
instance : One RatQ := ⟨one⟩
instance (n : Nat) : OfNat RatQ n := ⟨ofNat n⟩

private theorem int_pos_of_nat_pos {n : Nat} (hn : 0 < n) : (0 : Int) < (n : Int) := by omega

private theorem add_resp {a₁ b₁ a₂ b₂ : RatP} (ha : a₁ ≈ a₂) (hb : b₁ ≈ b₂) :
    (⟨a₁.num * b₁.den + b₁.num * a₁.den, a₁.den * b₁.den, Nat.mul_pos a₁.den_pos b₁.den_pos⟩ : RatP) ≈
    ⟨a₂.num * b₂.den + b₂.num * a₂.den, a₂.den * b₂.den, Nat.mul_pos a₂.den_pos b₂.den_pos⟩ := by
  change (a₁.num * (b₁.den : Int) + b₁.num * (a₁.den : Int)) * ((a₂.den * b₂.den : Nat) : Int) =
         (a₂.num * (b₂.den : Int) + b₂.num * (a₂.den : Int)) * ((a₁.den * b₁.den : Nat) : Int)
  change a₁.num * (a₂.den : Int) = a₂.num * (a₁.den : Int) at ha
  change b₁.num * (b₂.den : Int) = b₂.num * (b₁.den : Int) at hb
  simp only [Int.natCast_mul, Int.add_mul]
  have h1 : a₁.num * (b₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int)) =
      a₂.num * (b₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
    calc a₁.num * (b₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int))
        = (a₁.num * (a₂.den : Int)) * ((b₁.den : Int) * (b₂.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm]
      _ = (a₂.num * (a₁.den : Int)) * ((b₁.den : Int) * (b₂.den : Int)) := by rw [ha]
      _ = a₂.num * (b₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  have h2 : b₁.num * (a₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int)) =
      b₂.num * (a₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
    calc b₁.num * (a₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int))
        = (b₁.num * (b₂.den : Int)) * ((a₁.den : Int) * (a₂.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      _ = (b₂.num * (b₁.den : Int)) * ((a₁.den : Int) * (a₂.den : Int)) := by rw [hb]
      _ = b₂.num * (a₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  rw [h1, h2]

def add : RatQ → RatQ → RatQ :=
  Quotient.lift₂
    (fun a b => Quotient.mk ratPSetoid
      ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩)
    (fun _ _ _ _ ha hb => Quotient.sound (add_resp ha hb))

private theorem mul_resp {a₁ b₁ a₂ b₂ : RatP} (ha : a₁ ≈ a₂) (hb : b₁ ≈ b₂) :
    (⟨a₁.num * b₁.num, a₁.den * b₁.den, Nat.mul_pos a₁.den_pos b₁.den_pos⟩ : RatP) ≈
    ⟨a₂.num * b₂.num, a₂.den * b₂.den, Nat.mul_pos a₂.den_pos b₂.den_pos⟩ := by
  change a₁.num * b₁.num * ((a₂.den * b₂.den : Nat) : Int) =
         a₂.num * b₂.num * ((a₁.den * b₁.den : Nat) : Int)
  change a₁.num * (a₂.den : Int) = a₂.num * (a₁.den : Int) at ha
  change b₁.num * (b₂.den : Int) = b₂.num * (b₁.den : Int) at hb
  simp only [Int.natCast_mul]
  calc a₁.num * b₁.num * ((a₂.den : Int) * (b₂.den : Int))
      = (a₁.num * (a₂.den : Int)) * (b₁.num * (b₂.den : Int)) := by
          simp only [Int.mul_assoc, Int.mul_left_comm]
    _ = (a₂.num * (a₁.den : Int)) * (b₂.num * (b₁.den : Int)) := by rw [ha, hb]
    _ = a₂.num * b₂.num * ((a₁.den : Int) * (b₁.den : Int)) := by
          simp only [Int.mul_assoc, Int.mul_left_comm]

def mul : RatQ → RatQ → RatQ :=
  Quotient.lift₂
    (fun a b => Quotient.mk ratPSetoid
      ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩)
    (fun _ _ _ _ ha hb => Quotient.sound (mul_resp ha hb))

def inv : RatQ → RatQ :=
  Quotient.lift
    (fun a =>
      if h : a.num > 0 then Quotient.mk ratPSetoid ⟨a.den, a.num.toNat, by omega⟩
      else if h' : a.num < 0 then
        Quotient.mk ratPSetoid ⟨-(a.den : Int), (-a.num).toNat, by omega⟩
      else 0)
    (by
      intro a b hab
      change a.num * (b.den : Int) = b.num * (a.den : Int) at hab
      have ha_pos : (0 : Int) < a.den := int_pos_of_nat_pos a.den_pos
      have hb_pos : (0 : Int) < b.den := int_pos_of_nat_pos b.den_pos
      by_cases hpa : a.num > 0
      · have hpb : b.num > 0 := by
          have hpos : 0 < b.num * (a.den : Int) := by rw [← hab]; exact Int.mul_pos hpa hb_pos
          if hle : b.num ≤ 0 then
            have hneg : b.num * (a.den : Int) ≤ 0 := by
              have := Int.mul_nonneg (show 0 ≤ -b.num by omega) (Int.le_of_lt ha_pos)
              rw [Int.neg_mul] at this; omega
            omega
          else omega
        simp only [hpa, hpb, ↓reduceDIte]
        apply Quotient.sound
        change (a.den : Int) * (b.num.toNat : Int) = (b.den : Int) * (a.num.toNat : Int)
        have h1 : (a.num.toNat : Int) = a.num := Int.toNat_of_nonneg (Int.le_of_lt hpa)
        have h2 : (b.num.toNat : Int) = b.num := Int.toNat_of_nonneg (Int.le_of_lt hpb)
        rw [h1, h2, Int.mul_comm (a.den : Int) b.num, Int.mul_comm (b.den : Int) a.num, hab]
      · by_cases hna : a.num < 0
        · have hnb : b.num < 0 := by
            have hlt : b.num * (a.den : Int) < 0 := by
              rw [← hab]; exact Int.mul_neg_of_neg_of_pos hna hb_pos
            if hge : 0 ≤ b.num then
              have := Int.mul_nonneg hge (Int.le_of_lt ha_pos)
              omega
            else omega
          have hpb : ¬ (b.num > 0) := by omega
          simp only [hpa, hna, hpb, hnb, ↓reduceDIte]
          apply Quotient.sound
          change -(a.den : Int) * ((-b.num).toNat : Int) =
                 -(b.den : Int) * ((-a.num).toNat : Int)
          have h1 : ((-a.num).toNat : Int) = -a.num := Int.toNat_of_nonneg (by omega)
          have h2 : ((-b.num).toNat : Int) = -b.num := Int.toNat_of_nonneg (by omega)
          rw [h1, h2, Int.neg_mul_neg, Int.neg_mul_neg,
            Int.mul_comm (a.den : Int) b.num, Int.mul_comm (b.den : Int) a.num, hab]
        · have ha0 : a.num = 0 := by omega
          have hb0 : b.num = 0 := by
            rw [ha0, Int.zero_mul] at hab
            exact (Int.mul_eq_zero.mp hab.symm).resolve_right (by omega)
          simp [ha0, hb0])

instance : Add RatQ := ⟨add⟩
instance : Mul RatQ := ⟨mul⟩
instance : Div RatQ := ⟨fun a b => mul a (inv b)⟩

def pow (q : RatQ) : Nat → RatQ
  | 0 => 1
  | n + 1 => pow q n * q

def le : RatQ → RatQ → Prop :=
  Quotient.lift₂
    (fun a b => a.num * (b.den : Int) ≤ b.num * (a.den : Int))
    (by
      intro a₁ b₁ a₂ b₂ ha hb
      change a₁.num * (a₂.den : Int) = a₂.num * (a₁.den : Int) at ha
      change b₁.num * (b₂.den : Int) = b₂.num * (b₁.den : Int) at hb
      have hpos1 : (0 : Int) < (a₂.den : Int) * (b₂.den : Int) :=
        Int.mul_pos (int_pos_of_nat_pos a₂.den_pos) (int_pos_of_nat_pos b₂.den_pos)
      have hpos2 : (0 : Int) < (a₁.den : Int) * (b₁.den : Int) :=
        Int.mul_pos (int_pos_of_nat_pos a₁.den_pos) (int_pos_of_nat_pos b₁.den_pos)
      have hL : a₁.num * (b₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int)) =
          a₂.num * (b₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
        calc a₁.num * (b₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int))
            = (a₁.num * (a₂.den : Int)) * ((b₁.den : Int) * (b₂.den : Int)) := by
                simp only [Int.mul_assoc, Int.mul_left_comm]
          _ = (a₂.num * (a₁.den : Int)) * ((b₁.den : Int) * (b₂.den : Int)) := by rw [ha]
          _ = a₂.num * (b₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
                simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      have hR : b₁.num * (a₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int)) =
          b₂.num * (a₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
        calc b₁.num * (a₁.den : Int) * ((a₂.den : Int) * (b₂.den : Int))
            = (b₁.num * (b₂.den : Int)) * ((a₁.den : Int) * (a₂.den : Int)) := by
                simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
          _ = (b₂.num * (b₁.den : Int)) * ((a₁.den : Int) * (a₂.den : Int)) := by rw [hb]
          _ = b₂.num * (a₂.den : Int) * ((a₁.den : Int) * (b₁.den : Int)) := by
                simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      apply propext
      constructor
      · intro h
        have h' := Int.mul_le_mul_of_nonneg_right h (Int.le_of_lt hpos1)
        rw [hL, hR] at h'
        exact Int.le_of_mul_le_mul_right h' hpos2
      · intro h
        have h' := Int.mul_le_mul_of_nonneg_right h (Int.le_of_lt hpos2)
        rw [← hL, ← hR] at h'
        exact Int.le_of_mul_le_mul_right h' hpos1)

def lt (a b : RatQ) : Prop := le a b ∧ a ≠ b

instance : LE RatQ := ⟨le⟩
instance : LT RatQ := ⟨lt⟩

theorem mk_add_mk (n₁ n₂ : Int) {d₁ d₂ : Nat} (h₁ : 0 < d₁) (h₂ : 0 < d₂) :
    mk n₁ d₁ h₁ + mk n₂ d₂ h₂ = mk (n₁ * d₂ + n₂ * d₁) (d₁ * d₂) (Nat.mul_pos h₁ h₂) := rfl

theorem mk_mul_mk (n₁ n₂ : Int) {d₁ d₂ : Nat} (h₁ : 0 < d₁) (h₂ : 0 < d₂) :
    mk n₁ d₁ h₁ * mk n₂ d₂ h₂ = mk (n₁ * n₂) (d₁ * d₂) (Nat.mul_pos h₁ h₂) := rfl

theorem mk_eq_iff (n₁ n₂ : Int) {d₁ d₂ : Nat} (h₁ : 0 < d₁) (h₂ : 0 < d₂) :
    mk n₁ d₁ h₁ = mk n₂ d₂ h₂ ↔ n₁ * (d₂ : Int) = n₂ * (d₁ : Int) :=
  ⟨fun h => Quotient.exact h, fun h => Quotient.sound h⟩

theorem mk_add_same_den (n₁ n₂ : Int) {d : Nat} (hd : 0 < d) :
    mk n₁ d hd + mk n₂ d hd = mk (n₁ + n₂) d hd := by
  rw [mk_add_mk, mk_eq_iff]
  simp only [Int.natCast_mul]
  calc (n₁ * (d : Int) + n₂ * (d : Int)) * (d : Int)
      = ((n₁ + n₂) * (d : Int)) * (d : Int) := by rw [← Int.add_mul]
    _ = (n₁ + n₂) * ((d : Int) * (d : Int)) := Int.mul_assoc _ _ _

theorem mk_div_mk_pos (n : Int) {d p q : Nat} (hd : 0 < d) (hp : 0 < p) (hq : 0 < q) :
    mk n d hd / mk (p : Int) q hq = mk (n * (q : Int)) (d * p) (Nat.mul_pos hd hp) := by
  change mk n d hd * inv (mk (p : Int) q hq) = _
  have hinv : inv (mk (p : Int) q hq) = mk (q : Int) p hp := by
    have hpI : (p : Int) > 0 := int_pos_of_nat_pos hp
    change (if h : (p : Int) > 0 then Quotient.mk ratPSetoid ⟨q, (p : Int).toNat, by omega⟩
            else if h' : (p : Int) < 0 then
              Quotient.mk ratPSetoid ⟨-(q : Int), (-(p : Int)).toNat, by omega⟩
            else 0) = mk (q : Int) p hp
    simp only [hpI, ↓reduceDIte]
    apply Quotient.sound
    change (q : Int) * (p : Int) = (q : Int) * ((p : Int).toNat : Int)
    rw [Int.toNat_of_nonneg (Int.le_of_lt hpI)]
  rw [hinv, mk_mul_mk]

theorem pos_exists_mk {q : RatQ} (hq : (0 : RatQ) < q) :
    ∃ (p m : Nat) (_ : 0 < p) (hm : 0 < m), q = mk (p : Int) m hm := by
  induction q using Quotient.ind with
  | _ a =>
    rcases hq with ⟨hle, hne⟩
    have hle' : (0 : Int) * (a.den : Int) ≤ a.num * 1 := hle
    have hnn : 0 ≤ a.num := by omega
    have hnz : a.num ≠ 0 := by
      intro h0; apply hne
      apply Quotient.sound
      change (0 : Int) * (a.den : Int) = a.num * 1
      simp [h0]
    have hp : 0 < a.num.toNat := by omega
    refine ⟨a.num.toNat, a.den, hp, a.den_pos, ?_⟩
    apply Quotient.sound
    change a.num * (a.den : Int) = (a.num.toNat : Int) * (a.den : Int)
    rw [Int.toNat_of_nonneg hnn]

theorem pow_mk_pos (p q d : Nat) (hq : 0 < q) :
    pow (mk (p : Int) q hq) d = mk ((p ^ d : Nat) : Int) (q ^ d) (Nat.pow_pos hq) := by
  induction d with
  | zero => rfl
  | succ d ih => simp only [pow, ih, mk_mul_mk, Nat.pow_succ, Int.natCast_mul]

theorem two_mul_mk_pos (p q : Nat) (hq : 0 < q) :
    (2 : RatQ) * mk (p : Int) q hq = mk ((2 * p : Nat) : Int) q hq := by
  change mk 2 1 _ * mk (p : Int) q hq = mk ((2 * p : Nat) : Int) q hq
  rw [mk_mul_mk, mk_eq_iff]
  simp [Int.natCast_mul]

theorem nonneg_iff_mk_nonneg (n : Int) {d : Nat} (hd : 0 < d) :
    (0 : RatQ) ≤ mk n d hd ↔ 0 ≤ n := by
  change (0 : Int) * (d : Int) ≤ n * 1 ↔ 0 ≤ n
  omega

theorem mk_eq_zero_iff (n : Int) {d : Nat} (hd : 0 < d) :
    mk n d hd = 0 ↔ n = 0 := by
  change mk n d hd = mk 0 1 (by decide) ↔ n = 0
  rw [mk_eq_iff]; omega

theorem mk_eq_one_iff (n : Int) {d : Nat} (hd : 0 < d) :
    mk n d hd = 1 ↔ n = (d : Int) := by
  change mk n d hd = mk 1 1 (by decide) ↔ n = (d : Int)
  rw [mk_eq_iff]; omega

theorem mk_le_one_iff (n : Int) {d : Nat} (hd : 0 < d) :
    mk n d hd ≤ 1 ↔ n ≤ (d : Int) := by
  change n * 1 ≤ 1 * (d : Int) ↔ n ≤ (d : Int)
  omega

/-- Common positive denominator of a finite list of rationals. -/
def commonDenList {α : Type} : List α → (α → RatP) → Nat
  | [], _ => 1
  | a :: as, f => (f a).den * commonDenList as f

theorem commonDenList_pos {α : Type} (l : List α) (f : α → RatP) :
    0 < commonDenList l f := by
  induction l with
  | nil => exact Nat.zero_lt_one
  | cons a as ih => exact Nat.mul_pos (f a).den_pos ih

theorem dvd_commonDenList {α : Type} (l : List α) (f : α → RatP) {a : α} (ha : a ∈ l) :
    (f a).den ∣ commonDenList l f := by
  induction l with
  | nil => cases ha
  | cons x xs ih =>
    simp only [commonDenList]
    cases ha with
    | head => exact Nat.dvd_mul_right _ _
    | tail _ hxs => exact Nat.dvd_trans (ih hxs) (Nat.dvd_mul_left _ _)

/-- Exact sum over a list in `RatQ`. -/
def sumList {α : Type} : List α → (α → RatQ) → RatQ
  | [], _ => 0
  | a :: as, f => f a + sumList as f

theorem sumList_mk_same_den {α : Type} (l : List α) (f : α → Int) {D : Nat} (hD : 0 < D) :
    sumList l (fun a => mk (f a) D hD) = mk (sumListInt l f) D hD := by
  induction l with
  | nil =>
    change mk 0 1 _ = mk 0 D hD
    rw [mk_eq_iff]; simp
  | cons a as ih =>
    simp only [sumList, sumListInt_cons, ih, mk_add_same_den]

theorem sumList_congr {α : Type} (l : List α) {f g : α → RatQ}
    (h : ∀ a ∈ l, f a = g a) : sumList l f = sumList l g := by
  induction l with
  | nil => rfl
  | cons a as ih =>
    simp only [sumList]
    rw [h a (List.mem_cons_self ..), ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem sumList_scale_mk {d : Nat} (x : Vec d → RatQ) :
    ∃ (D : Nat) (hD : 0 < D) (xs : Vec d → Int),
      ∀ v : Vec d, x v = mk (xs v) D hD := by
  let rep : Vec d → RatP := fun v => Classical.choose (Quotient.exists_rep (x v))
  let D : Nat := commonDenList (allVec d) rep
  have hD : 0 < D := commonDenList_pos (allVec d) rep
  let xs : Vec d → Int := fun v => (rep v).num * ((D / (rep v).den : Nat) : Int)
  refine ⟨D, hD, xs, ?_⟩
  intro v
  have hrep : Quotient.mk ratPSetoid (rep v) = x v :=
    Classical.choose_spec (Quotient.exists_rep (x v))
  rw [← hrep]
  apply Quotient.sound
  change (rep v).num * (D : Int) =
         (rep v).num * ((D / (rep v).den : Nat) : Int) * ((rep v).den : Int)
  have hdvd : (rep v).den ∣ D := dvd_commonDenList (allVec d) rep (mem_allVec v)
  have hmul : (D / (rep v).den) * (rep v).den = D := Nat.div_mul_cancel hdvd
  rw [Int.mul_assoc, ← Int.natCast_mul, hmul]

end RatQ

/-! ### Rational Definitions of `Ψ_d`, `Φ_d`, and `E_edge` -/

def cliqueSumQ (d : Nat) (x : Vec d → RatQ) (v : Vec d) : RatQ :=
  RatQ.sumList (allBits d) (fun k => x (vecSub v (cubeShift k)))

def psiD (d : Nat) (rho : RatQ) (x : Vec d → RatQ) : RatQ :=
  RatQ.sumList (allVec d) (fun v => cliqueSumQ d x v * cliqueSumQ d x v) /
    RatQ.pow ((2 : RatQ) * rho) d

def phiD (d : Nat) (rho : RatQ) (x : Vec d → RatQ) : RatQ :=
  RatQ.sumList (allVec d) (fun a => x a * x a) / RatQ.pow rho d

def edgeD (d : Nat) (rho : RatQ) (x : Vec d → RatQ) : RatQ :=
  RatQ.sumList (allVec d) (fun a =>
    RatQ.sumList (allVec d) (fun b =>
      if C7PowAdj d a b then RatQ.ofNat (2 ^ (d - hamDist d a b)) * (x a * x b) else 0)) /
    RatQ.pow ((2 : RatQ) * rho) d

private theorem cliqueSumQ_of_scaled {d : Nat} (x : Vec d → RatQ) (xs : Vec d → Int)
    {D : Nat} (hD : 0 < D) (hxs : ∀ v, x v = RatQ.mk (xs v) D hD) (v : Vec d) :
    cliqueSumQ d x v = RatQ.mk (cliqueSum d xs v) D hD := by
  unfold cliqueSumQ cliqueSum
  rw [RatQ.sumList_congr (allBits d) (fun k _ => hxs (vecSub v (cubeShift k)))]
  exact RatQ.sumList_mk_same_den (allBits d) _ hD

private theorem sum_sq_cliqueSumQ_of_scaled {d : Nat} (x : Vec d → RatQ) (xs : Vec d → Int)
    {D : Nat} (hD : 0 < D) (hxs : ∀ v, x v = RatQ.mk (xs v) D hD) :
    RatQ.sumList (allVec d) (fun v => cliqueSumQ d x v * cliqueSumQ d x v) =
      RatQ.mk (sumSq d (cliqueSum d xs)) (D * D) (Nat.mul_pos hD hD) := by
  rw [RatQ.sumList_congr (allVec d) (fun v _ => by
    rw [cliqueSumQ_of_scaled x xs hD hxs v, RatQ.mk_mul_mk])]
  exact RatQ.sumList_mk_same_den (allVec d) _ (Nat.mul_pos hD hD)

private theorem sum_sq_xQ_of_scaled {d : Nat} (x : Vec d → RatQ) (xs : Vec d → Int)
    {D : Nat} (hD : 0 < D) (hxs : ∀ v, x v = RatQ.mk (xs v) D hD) :
    RatQ.sumList (allVec d) (fun a => x a * x a) =
      RatQ.mk (sumSq d xs) (D * D) (Nat.mul_pos hD hD) := by
  rw [RatQ.sumList_congr (allVec d) (fun a _ => by rw [hxs a, RatQ.mk_mul_mk])]
  exact RatQ.sumList_mk_same_den (allVec d) _ (Nat.mul_pos hD hD)

private theorem edge_sum_Q_of_scaled {d : Nat} (x : Vec d → RatQ) (xs : Vec d → Int)
    {D : Nat} (hD : 0 < D) (hxs : ∀ v, x v = RatQ.mk (xs v) D hD) :
    RatQ.sumList (allVec d) (fun a =>
      RatQ.sumList (allVec d) (fun b =>
        if C7PowAdj d a b then RatQ.ofNat (2 ^ (d - hamDist d a b)) * (x a * x b) else 0)) =
      RatQ.mk (rawEdgeEnergy d xs) (D * D) (Nat.mul_pos hD hD) := by
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have hinner : ∀ a : Vec d,
      RatQ.sumList (allVec d) (fun b =>
        if C7PowAdj d a b then RatQ.ofNat (2 ^ (d - hamDist d a b)) * (x a * x b) else 0) =
      RatQ.mk (sumListInt (allVec d) (fun b =>
        if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (xs a * xs b) else 0))
        (D * D) hDD := by
    intro a
    have hterm : ∀ b ∈ allVec d,
        (if C7PowAdj d a b then RatQ.ofNat (2 ^ (d - hamDist d a b)) * (x a * x b) else 0) =
        RatQ.mk (if C7PowAdj d a b then ((2 ^ (d - hamDist d a b) : Nat) : Int) * (xs a * xs b)
                 else 0) (D * D) hDD := by
      intro b _
      by_cases hadj : C7PowAdj d a b
      · simp only [hadj, ↓reduceIte, hxs a, hxs b]
        change RatQ.mk ((2 ^ (d - hamDist d a b) : Nat) : Int) 1 (by decide) *
          (RatQ.mk (xs a) D hD * RatQ.mk (xs b) D hD) = _
        rw [RatQ.mk_mul_mk, RatQ.mk_mul_mk, RatQ.mk_eq_iff, Nat.one_mul]
      · simp only [hadj, ↓reduceIte]
        change RatQ.mk 0 1 (by decide) = RatQ.mk 0 (D * D) hDD
        rw [RatQ.mk_eq_iff]; simp
    rw [RatQ.sumList_congr (allVec d) hterm]
    exact RatQ.sumList_mk_same_den (allVec d) _ hDD
  rw [RatQ.sumList_congr (allVec d) (fun a _ => hinner a)]
  exact RatQ.sumList_mk_same_den (allVec d) _ hDD

/-- **Exact Rational Identity (all `d : Nat`, all `ρ > 0`, all `x : Vec d → RatQ`):**
    `Ψ_d(x) = Φ_d(x) + E_edge(x)`. -/
theorem psiD_eq_phiD_add_edgeD (d : Nat) (rho : RatQ) (hrho : (0 : RatQ) < rho)
    (x : Vec d → RatQ) :
    psiD d rho x = phiD d rho x + edgeD d rho x := by
  rcases RatQ.pos_exists_mk hrho with ⟨p, q, hp, hq, rfl⟩
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have hpd : 0 < p ^ d := Nat.pow_pos hp
  have hqd : 0 < q ^ d := Nat.pow_pos hq
  have h2p : 0 < 2 * p := Nat.mul_pos (by decide) hp
  have h2pd : 0 < (2 * p) ^ d := Nat.pow_pos h2p
  rw [psiD, phiD, edgeD]
  rw [sum_sq_cliqueSumQ_of_scaled x xs hD hxs]
  rw [sum_sq_xQ_of_scaled x xs hD hxs]
  rw [edge_sum_Q_of_scaled x xs hD hxs]
  rw [RatQ.two_mul_mk_pos p q hq, RatQ.pow_mk_pos (2 * p) q d hq,
    RatQ.pow_mk_pos p q d hq]
  rw [RatQ.mk_div_mk_pos _ hDD h2pd hqd,
    RatQ.mk_div_mk_pos _ hDD hpd hqd,
    RatQ.mk_div_mk_pos _ hDD h2pd hqd]
  have hphi_scale :
      RatQ.mk (sumSq d xs * ((q ^ d : Nat) : Int)) (D * D * p ^ d) (Nat.mul_pos hDD hpd) =
        RatQ.mk (((2 ^ d : Nat) : Int) * sumSq d xs * ((q ^ d : Nat) : Int))
          (D * D * (2 * p) ^ d) (Nat.mul_pos hDD h2pd) := by
    rw [RatQ.mk_eq_iff]
    have hpow : (2 * p) ^ d = 2 ^ d * p ^ d := Nat.mul_pow 2 p d
    simp only [hpow, Int.natCast_mul]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  rw [hphi_scale, RatQ.mk_add_same_den, RatQ.mk_eq_iff]
  rw [sum_sq_cliqueSum_eq d xs, Int.add_mul]

/-- **Nonnegativity of `E_edge` in `RatQ`.** -/
theorem edgeD_nonneg (d : Nat) (rho : RatQ) (hrho : (0 : RatQ) < rho)
    (x : Vec d → RatQ) (hx : ∀ v, (0 : RatQ) ≤ x v) :
    (0 : RatQ) ≤ edgeD d rho x := by
  rcases RatQ.pos_exists_mk hrho with ⟨p, q, hp, hq, rfl⟩
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hxs_nn : ∀ v, 0 ≤ xs v := fun v =>
    (RatQ.nonneg_iff_mk_nonneg (xs v) hD).mp (by rw [← hxs v]; exact hx v)
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have h2p : 0 < 2 * p := Nat.mul_pos (by decide) hp
  have h2pd : 0 < (2 * p) ^ d := Nat.pow_pos h2p
  rw [edgeD, edge_sum_Q_of_scaled x xs hD hxs,
    RatQ.two_mul_mk_pos p q hq, RatQ.pow_mk_pos (2 * p) q d hq,
    RatQ.mk_div_mk_pos _ hDD h2pd (Nat.pow_pos hq)]
  rw [RatQ.nonneg_iff_mk_nonneg]
  exact Int.mul_nonneg (rawEdgeEnergy_nonneg d xs hxs_nn) (Int.natCast_nonneg _)

/-- **Exact Characterization in `RatQ`:** for `ρ > 0` and `x ≥ 0`,
    `E_edge(x) = 0 ↔ supp(x)` is an independent set of `C₇^⊠ᵈ`. -/
theorem edgeD_eq_zero_iff_indep (d : Nat) (rho : RatQ) (hrho : (0 : RatQ) < rho)
    (x : Vec d → RatQ) (hx : ∀ v, (0 : RatQ) ≤ x v) :
    edgeD d rho x = 0 ↔ IsIndepSetC7Pow d (fun v => x v ≠ 0) := by
  rcases RatQ.pos_exists_mk hrho with ⟨p, q, hp, hq, rfl⟩
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hxs_nn : ∀ v, 0 ≤ xs v := fun v =>
    (RatQ.nonneg_iff_mk_nonneg (xs v) hD).mp (by rw [← hxs v]; exact hx v)
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have h2p : 0 < 2 * p := Nat.mul_pos (by decide) hp
  have h2pd : 0 < (2 * p) ^ d := Nat.pow_pos h2p
  have hqd_nz : ((q ^ d : Nat) : Int) ≠ 0 :=
    Int.natCast_ne_zero.mpr (Nat.ne_of_gt (Nat.pow_pos hq))
  rw [edgeD, edge_sum_Q_of_scaled x xs hD hxs,
    RatQ.two_mul_mk_pos p q hq, RatQ.pow_mk_pos (2 * p) q d hq,
    RatQ.mk_div_mk_pos _ hDD h2pd (Nat.pow_pos hq)]
  rw [RatQ.mk_eq_zero_iff]
  have hiff_num : rawEdgeEnergy d xs * ((q ^ d : Nat) : Int) = 0 ↔ rawEdgeEnergy d xs = 0 :=
    ⟨fun h => (Int.mul_eq_zero.mp h).resolve_right hqd_nz, fun h => by simp [h]⟩
  rw [hiff_num, rawEdgeEnergy_eq_zero_iff_indep d xs hxs_nn]
  have hsupp_iff : ∀ v, (xs v ≠ 0) ↔ (x v ≠ 0) := by
    intro v; rw [hxs v]
    exact ⟨fun h h0 => h ((RatQ.mk_eq_zero_iff (xs v) hD).mp h0),
           fun h h0 => h ((RatQ.mk_eq_zero_iff (xs v) hD).mpr h0)⟩
  exact ⟨fun h a b ha hb => h ((hsupp_iff a).mpr ha) ((hsupp_iff b).mpr hb),
         fun h a b ha hb => h ((hsupp_iff a).mp ha) ((hsupp_iff b).mp hb)⟩

/-- On `P_d(ρ)`, `x_v ≤ 1` follows automatically from `x ≥ 0` and `y_v ≤ 1`. -/
theorem x_le_one_of_Pd (d : Nat) (x : Vec d → RatQ)
    (hx : ∀ v, (0 : RatQ) ≤ x v) (hy : ∀ v, cliqueSumQ d x v ≤ 1) (v : Vec d) :
    x v ≤ 1 := by
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hxs_nn : ∀ u, 0 ≤ xs u := fun u =>
    (RatQ.nonneg_iff_mk_nonneg (xs u) hD).mp (by rw [← hxs u]; exact hx u)
  have hyv : cliqueSum d xs v ≤ (D : Int) :=
    (RatQ.mk_le_one_iff (cliqueSum d xs v) hD).mp
      (by rw [← cliqueSumQ_of_scaled x xs hD hxs v]; exact hy v)
  rw [hxs v, RatQ.mk_le_one_iff]
  exact Int.le_trans (x_le_cliqueSum d xs hxs_nn v) hyv

/-- On `P_d(ρ)` (`ρ > 0`, `x ≥ 0`, `y ≤ 1`, `∑ x = ρᵈ`), `Ψ_d(x) ≤ 1`. -/
theorem psiD_le_one_of_Pd (d : Nat) (rho : RatQ) (hrho : (0 : RatQ) < rho)
    (x : Vec d → RatQ) (hx : ∀ v, (0 : RatQ) ≤ x v)
    (hy : ∀ v, cliqueSumQ d x v ≤ 1)
    (hsum : RatQ.sumList (allVec d) x = RatQ.pow rho d) :
    psiD d rho x ≤ 1 := by
  rcases RatQ.pos_exists_mk hrho with ⟨p, q, hp, hq, rfl⟩
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hxs_nn : ∀ u, 0 ≤ xs u := fun u =>
    (RatQ.nonneg_iff_mk_nonneg (xs u) hD).mp (by rw [← hxs u]; exact hx u)
  have hys_le : ∀ v, cliqueSum d xs v ≤ (D : Int) := fun v =>
    (RatQ.mk_le_one_iff (cliqueSum d xs v) hD).mp
      (by rw [← cliqueSumQ_of_scaled x xs hD hxs v]; exact hy v)
  have hsum_int : sumListInt (allVec d) xs * ((q ^ d : Nat) : Int) =
      ((p ^ d : Nat) : Int) * (D : Int) := by
    rw [RatQ.sumList_congr (allVec d) (fun v _ => hxs v),
      RatQ.sumList_mk_same_den (allVec d) xs hD,
      RatQ.pow_mk_pos p q d hq, RatQ.mk_eq_iff] at hsum
    exact hsum
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have h2p : 0 < 2 * p := Nat.mul_pos (by decide) hp
  have h2pd : 0 < (2 * p) ^ d := Nat.pow_pos h2p
  rw [psiD, sum_sq_cliqueSumQ_of_scaled x xs hD hxs,
    RatQ.two_mul_mk_pos p q hq, RatQ.pow_mk_pos (2 * p) q d hq,
    RatQ.mk_div_mk_pos _ hDD h2pd (Nat.pow_pos hq), RatQ.mk_le_one_iff]
  have hbd := sum_sq_cliqueSum_le_mul_sum d xs (D : Int) hxs_nn hys_le
  have hbd' := Int.mul_le_mul_of_nonneg_right hbd (Int.natCast_nonneg (q ^ d))
  have hrhs : (D : Int) * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) xs) *
      ((q ^ d : Nat) : Int) = ((D * D * (2 * p) ^ d : Nat) : Int) := by
    rw [Nat.mul_pow 2 p d]
    simp only [Int.natCast_mul]
    calc (D : Int) * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) xs) * ((q ^ d : Nat) : Int)
        = (D : Int) * ((2 ^ d : Nat) : Int) *
            (sumListInt (allVec d) xs * ((q ^ d : Nat) : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      _ = (D : Int) * ((2 ^ d : Nat) : Int) * (((p ^ d : Nat) : Int) * (D : Int)) := by
            rw [hsum_int]
      _ = (D : Int) * (D : Int) * (((2 ^ d : Nat) : Int) * ((p ^ d : Nat) : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  rw [← hrhs]
  exact hbd'

/-- On `P_d(ρ)`, `Ψ_d(x) = 1 ↔ ∀ v, y_v ∈ {0, 1}`. -/
theorem psiD_eq_one_iff_boolean_y (d : Nat) (rho : RatQ) (hrho : (0 : RatQ) < rho)
    (x : Vec d → RatQ) (hx : ∀ v, (0 : RatQ) ≤ x v)
    (hy : ∀ v, cliqueSumQ d x v ≤ 1)
    (hsum : RatQ.sumList (allVec d) x = RatQ.pow rho d) :
    psiD d rho x = 1 ↔ ∀ v, cliqueSumQ d x v = 0 ∨ cliqueSumQ d x v = 1 := by
  rcases RatQ.pos_exists_mk hrho with ⟨p, q, hp, hq, rfl⟩
  rcases RatQ.sumList_scale_mk x with ⟨D, hD, xs, hxs⟩
  have hxs_nn : ∀ u, 0 ≤ xs u := fun u =>
    (RatQ.nonneg_iff_mk_nonneg (xs u) hD).mp (by rw [← hxs u]; exact hx u)
  have hys_le : ∀ v, cliqueSum d xs v ≤ (D : Int) := fun v =>
    (RatQ.mk_le_one_iff (cliqueSum d xs v) hD).mp
      (by rw [← cliqueSumQ_of_scaled x xs hD hxs v]; exact hy v)
  have hsum_int : sumListInt (allVec d) xs * ((q ^ d : Nat) : Int) =
      ((p ^ d : Nat) : Int) * (D : Int) := by
    rw [RatQ.sumList_congr (allVec d) (fun v _ => hxs v),
      RatQ.sumList_mk_same_den (allVec d) xs hD,
      RatQ.pow_mk_pos p q d hq, RatQ.mk_eq_iff] at hsum
    exact hsum
  have hDD : 0 < D * D := Nat.mul_pos hD hD
  have h2p : 0 < 2 * p := Nat.mul_pos (by decide) hp
  have h2pd : 0 < (2 * p) ^ d := Nat.pow_pos h2p
  have hqd_nz : ((q ^ d : Nat) : Int) ≠ 0 :=
    Int.natCast_ne_zero.mpr (Nat.ne_of_gt (Nat.pow_pos hq))
  have hrhs : (D : Int) * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) xs) *
      ((q ^ d : Nat) : Int) = ((D * D * (2 * p) ^ d : Nat) : Int) := by
    rw [Nat.mul_pow 2 p d]
    simp only [Int.natCast_mul]
    calc (D : Int) * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) xs) * ((q ^ d : Nat) : Int)
        = (D : Int) * ((2 ^ d : Nat) : Int) *
            (sumListInt (allVec d) xs * ((q ^ d : Nat) : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
      _ = (D : Int) * ((2 ^ d : Nat) : Int) * (((p ^ d : Nat) : Int) * (D : Int)) := by
            rw [hsum_int]
      _ = (D : Int) * (D : Int) * (((2 ^ d : Nat) : Int) * ((p ^ d : Nat) : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  rw [psiD, sum_sq_cliqueSumQ_of_scaled x xs hD hxs,
    RatQ.two_mul_mk_pos p q hq, RatQ.pow_mk_pos (2 * p) q d hq,
    RatQ.mk_div_mk_pos _ hDD h2pd (Nat.pow_pos hq), RatQ.mk_eq_one_iff]
  have heq_int :
      sumSq d (cliqueSum d xs) * ((q ^ d : Nat) : Int) = ((D * D * (2 * p) ^ d : Nat) : Int) ↔
      sumSq d (cliqueSum d xs) =
        (D : Int) * (((2 ^ d : Nat) : Int) * sumListInt (allVec d) xs) := by
    rw [← hrhs]
    exact ⟨fun h => Int.eq_of_mul_eq_mul_right hqd_nz h, fun h => by rw [h]⟩
  rw [heq_int, sum_sq_cliqueSum_eq_mul_sum_iff d xs (D : Int) hxs_nn hys_le]
  constructor
  · intro h v
    rw [cliqueSumQ_of_scaled x xs hD hxs v, RatQ.mk_eq_zero_iff, RatQ.mk_eq_one_iff]
    exact h v
  · intro h v
    have hv := h v
    rw [cliqueSumQ_of_scaled x xs hD hxs v, RatQ.mk_eq_zero_iff, RatQ.mk_eq_one_iff] at hv
    exact hv

/-! ## Section 8: Kernel-Checked Finite Witnesses (`d = 1` and `d = 2`) -/

private def mk1 (i : Z7) : Vec 1 := fun _ => i
private def mk2 (i j : Z7) : Vec 2 := finCons i (finCons j Fin.elim0)

/-- `C₇¹` maximum independent set `{0, 2, 4}` (size 3). -/
def indep3_d1 : FinSuppInt 1 where
  entries := [(mk1 0, 1), (mk1 2, 1), (mk1 4, 1)]
  nodup := by decide

theorem indep3_d1_sumSq : indep3_d1.sumSqSupp = 3 := by decide
theorem indep3_d1_edge : indep3_d1.rawEdgeEnergySupp = 0 := by decide
theorem indep3_d1_sumSqY : indep3_d1.sumSqSuppY = 6 := by decide
theorem indep3_d1_decomp :
    indep3_d1.sumSqSuppY = ((2 ^ 1 : Nat) : Int) * indep3_d1.sumSqSupp +
      indep3_d1.rawEdgeEnergySupp := FinSuppInt.finSupp_decomp indep3_d1

/-- `C₇¹` adjacent pair `{0, 1}`: `∑ x² = 2`, `E_raw = 2`, `∑ y² = 6`. -/
def adjPair_d1 : FinSuppInt 1 where
  entries := [(mk1 0, 1), (mk1 1, 1)]
  nodup := by decide

theorem adjPair_d1_sumSq : adjPair_d1.sumSqSupp = 2 := by decide
theorem adjPair_d1_edge : adjPair_d1.rawEdgeEnergySupp = 2 := by decide
theorem adjPair_d1_sumSqY : adjPair_d1.sumSqSuppY = 6 := by decide

/-- `C₇¹` uniform scaled vector `x ≡ 3` (representing `x ≡ 3/7` at `ρ = 3`):
    `∑ x² = 63`, `E_raw = 126`, `∑ y² = 252 = 2 · 63 + 126`. -/
def uniform3_d1 : FinSuppInt 1 where
  entries := [(mk1 0, 3), (mk1 1, 3), (mk1 2, 3), (mk1 3, 3),
              (mk1 4, 3), (mk1 5, 3), (mk1 6, 3)]
  nodup := by decide

theorem uniform3_d1_sumSq : uniform3_d1.sumSqSupp = 63 := by decide
theorem uniform3_d1_edge : uniform3_d1.rawEdgeEnergySupp = 126 := by decide
theorem uniform3_d1_sumSqY : uniform3_d1.sumSqSuppY = 252 := by decide

/-- `C₇²` maximum independent set of size 10:
    `{(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)}`. -/
def indep10_d2 : FinSuppInt 2 where
  entries := [
    (mk2 0 0, 1), (mk2 0 2, 1), (mk2 1 4, 1), (mk2 2 0, 1), (mk2 2 2, 1),
    (mk2 3 4, 1), (mk2 4 1, 1), (mk2 4 6, 1), (mk2 5 3, 1), (mk2 6 5, 1)
  ]
  nodup := by decide

theorem indep10_d2_sumSq : indep10_d2.sumSqSupp = 10 := by decide
theorem indep10_d2_edge : indep10_d2.rawEdgeEnergySupp = 0 := by decide
theorem indep10_d2_sumSqY : indep10_d2.sumSqSuppY = 40 := by
  rw [FinSuppInt.finSupp_decomp indep10_d2, indep10_d2_sumSq, indep10_d2_edge]; decide

theorem indep10_d2_is_indep : IsIndepSetC7Pow 2 indep10_d2.supp := by
  have hnn : ∀ v, 0 ≤ indep10_d2.eval v := by
    intro v
    have : ∀ (l : List (Vec 2 × Int)), (∀ p ∈ l, 0 ≤ p.2) →
        0 ≤ FinSuppInt.lookup l v := by
      intro l hl
      induction l with
      | nil => exact Int.le_refl 0
      | cons p ps ih =>
        simp only [FinSuppInt.lookup]
        by_cases hv : v = p.1
        · simp [hv, hl p (List.mem_cons_self ..)]
        · simp [hv, ih (fun q hq => hl q (List.mem_cons_of_mem _ hq))]
    exact this indep10_d2.entries (by decide)
  exact (FinSuppInt.finSupp_edgeEnergy_eq_zero_iff_indep indep10_d2 hnn).mp indep10_d2_edge

/-- `C₇²` axis-adjacent pair `{(0,0),(0,1)}` (`hamDist = 1`, overlap weight `2^{2-1} = 2`):
    `∑ x² = 2`, `E_raw = 4`, `∑ y² = 12 = 4 · 2 + 4`. -/
def axisPair_d2 : FinSuppInt 2 where
  entries := [(mk2 0 0, 1), (mk2 0 1, 1)]
  nodup := by decide

theorem axisPair_d2_sumSq : axisPair_d2.sumSqSupp = 2 := by decide
theorem axisPair_d2_edge : axisPair_d2.rawEdgeEnergySupp = 4 := by decide
theorem axisPair_d2_sumSqY : axisPair_d2.sumSqSuppY = 12 := by
  rw [FinSuppInt.finSupp_decomp axisPair_d2, axisPair_d2_sumSq, axisPair_d2_edge]; decide

/-- `C₇²` diagonal-adjacent pair `{(0,0),(1,1)}` (`hamDist = 2`, overlap weight `2^{2-2} = 1`):
    `∑ x² = 2`, `E_raw = 2`, `∑ y² = 10 = 4 · 2 + 2`. -/
def diagPair_d2 : FinSuppInt 2 where
  entries := [(mk2 0 0, 1), (mk2 1 1, 1)]
  nodup := by decide

theorem diagPair_d2_sumSq : diagPair_d2.sumSqSupp = 2 := by decide
theorem diagPair_d2_edge : diagPair_d2.rawEdgeEnergySupp = 2 := by decide
theorem diagPair_d2_sumSqY : diagPair_d2.sumSqSuppY = 10 := by
  rw [FinSuppInt.finSupp_decomp diagPair_d2, diagPair_d2_sumSq, diagPair_d2_edge]; decide

/-! ## Section 9: Axiom Footprint Audit -/

#print axioms overlapCount_eq
#print axioms sum_sq_cliqueSum_eq
#print axioms rawEdgeEnergy_nonneg
#print axioms rawEdgeEnergy_eq_zero_iff_indep
#print axioms sum_sq_cliqueSum_d1
#print axioms FinSuppInt.finSupp_decomp
#print axioms FinSuppInt.finSupp_edgeEnergy_eq_zero_iff_indep
#print axioms psiD_eq_phiD_add_edgeD
#print axioms edgeD_nonneg
#print axioms edgeD_eq_zero_iff_indep
#print axioms x_le_one_of_Pd
#print axioms psiD_le_one_of_Pd
#print axioms psiD_eq_one_iff_boolean_y
#print axioms indep10_d2_is_indep

end OptimalFacePsi
