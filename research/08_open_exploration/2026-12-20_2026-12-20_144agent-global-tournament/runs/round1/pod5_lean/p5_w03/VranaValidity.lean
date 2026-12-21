/-!
# Vrana Axiom 1: Anti-Blocking Corner Validity Implies `α(G) ≤ φ(G)`

Standalone pure Lean 4.32.2 module (`Init` only — zero Mathlib, zero external imports,
zero `sorry`, zero `native_decide`, zero custom axioms).

## Mathematical Summary

For a simple graph `G` on vertex type `V`, Vrana's anti-blocking corner axiom (Axiom 1)
requires every admissible nonnegative weight vector `b : V → ℚ≥0` in `C(G)` to lie in the
anti-blocking polar of the stable-set polytope:

    C(G) ⊆ STAB(G)° = { b ≥ 0 : ∑_{v ∈ I} b_v ≤ 1  for all independent sets I of G }.

This module formalizes:

1. Exact nonnegative rationals `Q` (`num : Nat`, `den : Nat`, `0 < den`) with decidable
   cross-multiplication order `≤` / `<`, equivalence `≈`, addition, multiplication,
   inversion (for positive rationals), and finite list sums `weightSum`.
2. Simple graphs (`SimpleGraph V`), list-represented independent sets (`ListIndepSet G I`)
   with exact cardinality `I.length`, strong graph product (`strongProd`), complement (`compl`),
   empty graph `Kbar m`, complete graph `K m`, and cycles `cycleGraph n` (`C5`, `C7`, `C7bar`).
3. Anti-blocking polar membership `InStabPolar G b`, downward closure, rational convexity,
   coordinate bound `b v ≤ 1`, and Kronecker product sum factorization.
4. Core Axiom 1 theorems:
   - `validity_uniform_mul_le_one`: `InStabPolar G (fun _ => c) → ListIndepSet G I → c * |I| ≤ 1`
   - `validity_uniform_card_le_inv`: `c > 0 → InStabPolar G (fun _ => c) → |I| ≤ 1 / c`
   - `validity_lower_bound_card_le_inv`: `(∀ v ∈ I, c ≤ b v) → c > 0 → InStabPolar G b → |I| ≤ 1 / c`
   - `vrana_axiom1_alpha_le_phi`: abstract theorem showing any Vrana-valid corner family `C`
     forces `α(G) ≤ φ(G)` for every admissible uniform radius `c > 0` with `φ = 1/c`
   - `diag_indep_prod_compl` & `validity_complement_duality`: diagonal independent set in
     `G ⊠ Gᶜ` forces `c_G * c_{Gᶜ} ≤ 1 / |V|`, i.e., `|V| ≤ (1/c_G) * (1/c_{Gᶜ})`.
5. Exact rational proof checks on `Kbar m` (parametric for all `m ≥ 1` and instantiated for
   `m = 1, 2, 3, 4, 5, 7`, including exact optimal radius `c = 1/m` and strict over-radius
   refutations), plus concrete `C5`, `C7`, `C7bar` checks connecting to the 3-gate filter:
   - `α(C7) = 3` (verified via pure kernel proof)
   - `InStabPolar (C7) (fun _ => 1/3)` proved, `c = 34/100` refuted
   - `C7` reciprocal bound at `c = 301417/1000000` (and `1/c ≤ 3317667/1000000 < ϑ(C7)`
     would force `1/c_{C7ᶜ} ≥ 7000000/3317667 > 2109916/1000000`).
-/

namespace VranaValidity

universe u v

/-! ## 1. Exact Nonnegative Rationals `Q` -/

/-- Exact nonnegative rational number `num / den` with `den > 0`.
Equality is taken modulo cross-multiplication (`Q.Equiv`). -/
structure Q where
  num : Nat
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace Q

/-- Cross-multiplication equivalence on `Q`. -/
def Equiv (a b : Q) : Prop := a.num * b.den = b.num * a.den

/-- Non-strict order on `Q`: `a ≤ b ↔ a.num * b.den ≤ b.num * a.den`. -/
def le (a b : Q) : Prop := a.num * b.den ≤ b.num * a.den

/-- Strict order on `Q`: `a < b ↔ a.num * b.den < b.num * a.den`. -/
def lt (a b : Q) : Prop := a.num * b.den < b.num * a.den

/-- Strict positivity: `0 < a ↔ 0 < a.num`. -/
def Pos (a : Q) : Prop := 0 < a.num

instance : LE Q := ⟨Q.le⟩
instance : LT Q := ⟨Q.lt⟩

instance instDecidableEquiv (a b : Q) : Decidable (Q.Equiv a b) :=
  inferInstanceAs (Decidable (a.num * b.den = b.num * a.den))

instance instDecidableLE (a b : Q) : Decidable (a ≤ b) :=
  inferInstanceAs (Decidable (a.num * b.den ≤ b.num * a.den))

instance instDecidableLT (a b : Q) : Decidable (a < b) :=
  inferInstanceAs (Decidable (a.num * b.den < b.num * a.den))

instance instDecidablePos (a : Q) : Decidable a.Pos :=
  inferInstanceAs (Decidable (0 < a.num))

def zero : Q := ⟨0, 1, by omega⟩
def one : Q := ⟨1, 1, by omega⟩

/-- Embed a natural number `n` as `n / 1`. -/
def ofNat (n : Nat) : Q := ⟨n, 1, by omega⟩

/-- Build a fraction `n / d` given `d > 0`. -/
def mkPos (n d : Nat) (hd : 0 < d) : Q := ⟨n, d, hd⟩

/-- Exact addition `a.num / a.den + b.num / b.den`. -/
def add (a b : Q) : Q :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact multiplication `(a.num * b.num) / (a.den * b.den)`. -/
def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact multiplicative inverse of a strictly positive rational. -/
def inv (a : Q) (ha : a.Pos) : Q :=
  ⟨a.den, a.num, ha⟩

/-- Exact division `a / b` for `b > 0`. -/
def div (a b : Q) (hb : b.Pos) : Q :=
  mul a (inv b hb)

instance : Zero Q := ⟨Q.zero⟩
instance : One Q := ⟨Q.one⟩
instance : Add Q := ⟨Q.add⟩
instance : Mul Q := ⟨Q.mul⟩

infixl:50 " ≈ " => Q.Equiv

@[simp] theorem zero_num : (0 : Q).num = 0 := rfl
@[simp] theorem zero_den : (0 : Q).den = 1 := rfl
@[simp] theorem one_num : (1 : Q).num = 1 := rfl
@[simp] theorem one_den : (1 : Q).den = 1 := rfl
@[simp] theorem ofNat_num (n : Nat) : (ofNat n).num = n := rfl
@[simp] theorem ofNat_den (n : Nat) : (ofNat n).den = 1 := rfl
@[simp] theorem add_num (a b : Q) : (a + b).num = a.num * b.den + b.num * a.den := rfl
@[simp] theorem add_den (a b : Q) : (a + b).den = a.den * b.den := rfl
@[simp] theorem mul_num (a b : Q) : (a * b).num = a.num * b.num := rfl
@[simp] theorem mul_den (a b : Q) : (a * b).den = a.den * b.den := rfl
@[simp] theorem inv_num (a : Q) (ha : a.Pos) : (a.inv ha).num = a.den := rfl
@[simp] theorem inv_den (a : Q) (ha : a.Pos) : (a.inv ha).den = a.num := rfl

theorem equiv_refl (a : Q) : a ≈ a := rfl

theorem equiv_symm {a b : Q} (h : a ≈ b) : b ≈ a := h.symm

theorem equiv_trans {a b c : Q} (hab : a ≈ b) (hbc : b ≈ c) : a ≈ c := by
  unfold Equiv at hab hbc ⊢
  have h1 : a.num * c.den * b.den = b.num * c.den * a.den := by
    calc a.num * c.den * b.den
        = (a.num * b.den) * c.den := by ac_rfl
      _ = (b.num * a.den) * c.den := by rw [hab]
      _ = b.num * c.den * a.den := by ac_rfl
  have h2 : b.num * c.den * a.den = c.num * a.den * b.den := by
    calc b.num * c.den * a.den
        = (b.num * c.den) * a.den := by ac_rfl
      _ = (c.num * b.den) * a.den := by rw [hbc]
      _ = c.num * a.den * b.den := by ac_rfl
  exact Nat.eq_of_mul_eq_mul_right b.den_pos (h1.trans h2)

theorem le_refl (a : Q) : a ≤ a := Nat.le_refl _

theorem le_of_equiv {a b : Q} (h : a ≈ b) : a ≤ b := by
  show a.num * b.den ≤ b.num * a.den
  rw [h]
  exact Nat.le_refl _

theorem le_trans {a b c : Q} (hab : a ≤ b) (hbc : b ≤ c) : a ≤ c := by
  change a.num * c.den ≤ c.num * a.den
  have h1 : (a.num * b.den) * c.den ≤ (b.num * a.den) * c.den := Nat.mul_le_mul_right c.den hab
  have h2 : (b.num * c.den) * a.den ≤ (c.num * b.den) * a.den := Nat.mul_le_mul_right a.den hbc
  have hmid : (b.num * a.den) * c.den = (b.num * c.den) * a.den := by ac_rfl
  have h3 : (a.num * c.den) * b.den ≤ (c.num * a.den) * b.den := by
    calc (a.num * c.den) * b.den
        = (a.num * b.den) * c.den := by ac_rfl
      _ ≤ (b.num * a.den) * c.den := h1
      _ = (b.num * c.den) * a.den := hmid
      _ ≤ (c.num * b.den) * a.den := h2
      _ = (c.num * a.den) * b.den := by ac_rfl
  exact Nat.le_of_mul_le_mul_right h3 b.den_pos

theorem le_antisymm_equiv {a b : Q} (hab : a ≤ b) (hba : b ≤ a) : a ≈ b :=
  Nat.le_antisymm hab hba

theorem not_le_of_lt {a b : Q} (h : b < a) : ¬ (a ≤ b) :=
  Nat.not_le_of_gt h

theorem lt_iff_not_le {a b : Q} : a < b ↔ ¬ (b ≤ a) := by
  change a.num * b.den < b.num * a.den ↔ ¬ (b.num * a.den ≤ a.num * b.den)
  omega

theorem zero_le (a : Q) : 0 ≤ a := by
  change 0 * a.den ≤ a.num * 1
  simp

theorem add_zero (a : Q) : (a + 0) ≈ a := by
  unfold Equiv
  simp

theorem zero_add (a : Q) : (0 + a) ≈ a := by
  unfold Equiv
  simp

theorem add_comm (a b : Q) : (a + b) ≈ (b + a) := by
  unfold Equiv
  simp only [add_num, add_den]
  have h1 : a.num * b.den + b.num * a.den = b.num * a.den + a.num * b.den := Nat.add_comm _ _
  have h2 : a.den * b.den = b.den * a.den := Nat.mul_comm _ _
  rw [h1, h2]

theorem add_le_add {a b c d : Q} (hac : a ≤ c) (hbd : b ≤ d) : a + b ≤ c + d := by
  change (a.num * b.den + b.num * a.den) * (c.den * d.den) ≤
    (c.num * d.den + d.num * c.den) * (a.den * b.den)
  have h1 : (a.num * c.den) * (b.den * d.den) ≤ (c.num * a.den) * (b.den * d.den) :=
    Nat.mul_le_mul_right _ hac
  have h2 : (b.num * d.den) * (a.den * c.den) ≤ (d.num * b.den) * (a.den * c.den) :=
    Nat.mul_le_mul_right _ hbd
  calc (a.num * b.den + b.num * a.den) * (c.den * d.den)
      = (a.num * c.den) * (b.den * d.den) + (b.num * d.den) * (a.den * c.den) := by
          rw [Nat.add_mul]
          congr 1 <;> ac_rfl
    _ ≤ (c.num * a.den) * (b.den * d.den) + (d.num * b.den) * (a.den * c.den) :=
          Nat.add_le_add h1 h2
    _ = (c.num * d.den + d.num * c.den) * (a.den * b.den) := by
          rw [Nat.add_mul]
          congr 1 <;> ac_rfl

theorem add_equiv_add {a b c d : Q} (hac : a ≈ c) (hbd : b ≈ d) : a + b ≈ c + d :=
  le_antisymm_equiv
    (add_le_add (le_of_equiv hac) (le_of_equiv hbd))
    (add_le_add (le_of_equiv (equiv_symm hac)) (le_of_equiv (equiv_symm hbd)))

theorem mul_comm (a b : Q) : a * b ≈ b * a := by
  unfold Equiv
  simp only [mul_num, mul_den]
  ac_rfl

theorem mul_assoc (a b c : Q) : (a * b) * c ≈ a * (b * c) := by
  unfold Equiv
  simp only [mul_num, mul_den]
  ac_rfl

theorem mul_one (a : Q) : a * 1 ≈ a := by
  unfold Equiv
  simp

theorem one_mul (a : Q) : 1 * a ≈ a := by
  unfold Equiv
  simp

theorem mul_zero (a : Q) : a * 0 ≈ 0 := by
  unfold Equiv
  simp

theorem add_assoc (a b c : Q) : (a + b) + c ≈ a + (b + c) := by
  unfold Equiv
  simp only [add_num, add_den, Nat.add_mul]
  ac_rfl

theorem mul_add_distrib (a b c : Q) : a * (b + c) ≈ a * b + a * c := by
  unfold Equiv
  simp only [mul_num, mul_den, add_num, add_den]
  rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
  congr 1 <;> ac_rfl

theorem mul_le_mul {a b c d : Q} (hac : a ≤ c) (hbd : b ≤ d) : a * b ≤ c * d := by
  change (a.num * b.num) * (c.den * d.den) ≤ (c.num * d.num) * (a.den * b.den)
  calc (a.num * b.num) * (c.den * d.den)
      = (a.num * c.den) * (b.num * d.den) := by ac_rfl
    _ ≤ (c.num * a.den) * (d.num * b.den) := Nat.mul_le_mul hac hbd
    _ = (c.num * d.num) * (a.den * b.den) := by ac_rfl

theorem mul_equiv_mul {a b c d : Q} (hac : a ≈ c) (hbd : b ≈ d) : a * b ≈ c * d :=
  le_antisymm_equiv
    (mul_le_mul (le_of_equiv hac) (le_of_equiv hbd))
    (mul_le_mul (le_of_equiv (equiv_symm hac)) (le_of_equiv (equiv_symm hbd)))

theorem mul_inv_cancel (a : Q) (ha : a.Pos) : a * a.inv ha ≈ 1 := by
  unfold Equiv
  simp [Nat.mul_comm]

theorem inv_mul_cancel (a : Q) (ha : a.Pos) : a.inv ha * a ≈ 1 := by
  unfold Equiv
  simp [Nat.mul_comm]

theorem inv_pos (a : Q) (ha : a.Pos) : (a.inv ha).Pos := a.den_pos

theorem inv_inv (a : Q) (ha : a.Pos) : (a.inv ha).inv (a.inv_pos ha) = a := by
  cases a
  rfl

theorem ofNat_pos {n : Nat} (hn : 0 < n) : (ofNat n).Pos := hn

theorem ofNat_add (m n : Nat) : ofNat (m + n) ≈ ofNat m + ofNat n := by
  unfold Equiv
  simp

theorem ofNat_mul (m n : Nat) : ofNat (m * n) ≈ ofNat m * ofNat n := by
  unfold Equiv
  simp

theorem ofNat_le_ofNat {m n : Nat} : ofNat m ≤ ofNat n ↔ m ≤ n := by
  change m * 1 ≤ n * 1 ↔ m ≤ n
  simp

/-- From `a * b ≤ 1` with `a > 0`, deduce `b ≤ 1 / a`. -/
theorem le_inv_of_mul_le_one {a b : Q} (ha : a.Pos) (h : a * b ≤ 1) : b ≤ a.inv ha := by
  change b.num * a.num ≤ a.den * b.den
  change (a.num * b.num) * 1 ≤ 1 * (a.den * b.den) at h
  simpa [Nat.mul_comm] using h

/-- Converse: from `b ≤ 1 / a` with `a > 0`, deduce `a * b ≤ 1`. -/
theorem mul_le_one_of_le_inv {a b : Q} (ha : a.Pos) (h : b ≤ a.inv ha) : a * b ≤ 1 := by
  change (a.num * b.num) * 1 ≤ 1 * (a.den * b.den)
  change b.num * a.num ≤ a.den * b.den at h
  simpa [Nat.mul_comm] using h

/-- Characterization: `a * b ≤ 1 ↔ b ≤ 1 / a` for `a > 0`. -/
theorem mul_le_one_iff_le_inv {a b : Q} (ha : a.Pos) : a * b ≤ 1 ↔ b ≤ a.inv ha :=
  ⟨le_inv_of_mul_le_one ha, mul_le_one_of_le_inv ha⟩

/-- From `a * b ≤ 1` with `b > 0`, deduce `a ≤ 1 / b`. -/
theorem le_inv_of_mul_le_one_right {a b : Q} (hb : b.Pos) (h : a * b ≤ 1) : a ≤ b.inv hb :=
  le_inv_of_mul_le_one hb (le_trans (le_of_equiv (mul_comm b a)) h)

/-- Key uniform-radius step: `c * k ≤ 1 ↔ k * c.num ≤ c.den`. -/
theorem mul_ofNat_le_one_iff (c : Q) (k : Nat) :
    c * ofNat k ≤ 1 ↔ c.num * k ≤ c.den := by
  change (c.num * k) * 1 ≤ 1 * (c.den * 1) ↔ c.num * k ≤ c.den
  simp

/-- From `a ≤ b` and `b < c`, deduce `a < c`. -/
theorem lt_of_le_of_lt {a b c : Q} (hab : a ≤ b) (hbc : b < c) : a < c := by
  rw [lt_iff_not_le] at hbc ⊢
  intro hca
  exact hbc (le_trans hca hab)

/-- From `a < b` and `b ≤ c`, deduce `a < c`. -/
theorem lt_of_lt_of_le {a b c : Q} (hab : a < b) (hbc : b ≤ c) : a < c := by
  rw [lt_iff_not_le] at hab ⊢
  intro hca
  exact hab (le_trans hbc hca)

/-- Anti-monotonicity of inversion: `0 < a ≤ b → 1/b ≤ 1/a`. -/
theorem inv_le_inv {a b : Q} (ha : a.Pos) (hb : b.Pos) (hab : a ≤ b) :
    b.inv hb ≤ a.inv ha := by
  change b.den * a.num ≤ a.den * b.num
  change a.num * b.den ≤ b.num * a.den at hab
  simpa [Nat.mul_comm] using hab

/-- Strict anti-monotonicity of inversion: `0 < a < b → 1/b < 1/a`. -/
theorem inv_lt_inv {a b : Q} (ha : a.Pos) (hb : b.Pos) (hab : a < b) :
    b.inv hb < a.inv ha := by
  change b.den * a.num < a.den * b.num
  change a.num * b.den < b.num * a.den at hab
  simpa [Nat.mul_comm] using hab

/-- Product lower bound from two positive factors:
`c1 * c2 ≤ 1 / n → n ≤ (1 / c1) * (1 / c2)`. -/
theorem ofNat_le_inv_mul_inv {c1 c2 : Q} {n : Nat}
    (hc1 : c1.Pos) (hc2 : c2.Pos) (h : (c1 * c2) * ofNat n ≤ 1) :
    ofNat n ≤ c1.inv hc1 * c2.inv hc2 := by
  change n * (c1.num * c2.num) ≤ (c1.den * c2.den) * 1
  change ((c1.num * c2.num) * n) * 1 ≤ 1 * ((c1.den * c2.den) * 1) at h
  simpa [Nat.mul_comm] using h

end Q

/-! ## 2. Simple Graphs, Independent Sets, Products, and Complements -/

/-- Simple (undirected, loopless) graph on vertex type `V`. -/
@[ext]
structure SimpleGraph (V : Type u) where
  Adj : V → V → Prop
  symm : ∀ {a b : V}, Adj a b → Adj b a
  loopless : ∀ a : V, ¬ Adj a a

namespace SimpleGraph

/-- Empty (edgeless) graph on `V`. -/
def bot (V : Type u) : SimpleGraph V where
  Adj _ _ := False
  symm h := h
  loopless _ h := h

/-- Complete graph on `V`. -/
def top (V : Type u) : SimpleGraph V where
  Adj a b := a ≠ b
  symm h := h.symm
  loopless _ h := h rfl

/-- Graph complement `Gᶜ`: distinct vertices are adjacent iff non-adjacent in `G`. -/
def compl {V : Type u} (G : SimpleGraph V) : SimpleGraph V where
  Adj a b := a ≠ b ∧ ¬ G.Adj a b
  symm h := ⟨h.1.symm, fun hba => h.2 (G.symm hba)⟩
  loopless _ h := h.1 rfl

/-- Strong graph product `G ⊠ H`: distinct pairs are adjacent iff in each coordinate
they are either equal or adjacent. -/
def strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj p q :=
    p ≠ q ∧
    (p.1 = q.1 ∨ G.Adj p.1 q.1) ∧
    (p.2 = q.2 ∨ H.Adj p.2 q.2)
  symm h := by
    refine ⟨h.1.symm, ?_, ?_⟩
    · rcases h.2.1 with heq | hadj
      · exact Or.inl heq.symm
      · exact Or.inr (G.symm hadj)
    · rcases h.2.2 with heq | hadj
      · exact Or.inl heq.symm
      · exact Or.inr (H.symm hadj)
  loopless _ h := h.1 rfl

/-- Empty graph `K̄_m` on `Fin m`. -/
def Kbar (m : Nat) : SimpleGraph (Fin m) := bot (Fin m)

/-- Complete graph `K_m` on `Fin m`. -/
def K (m : Nat) : SimpleGraph (Fin m) := top (Fin m)

/-- Undirected cycle graph `C_n` on `Fin n` (for `n ≥ 3`).
Two vertices `a, b` are adjacent iff `(a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val`. -/
def cycleGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)
  symm h := ⟨h.1.symm, h.2.symm⟩
  loopless _ h := h.1 rfl

abbrev C5 : SimpleGraph (Fin 5) := cycleGraph 5
abbrev C7 : SimpleGraph (Fin 7) := cycleGraph 7
abbrev C7bar : SimpleGraph (Fin 7) := C7.compl

/-- Predicate form of independent set in `G`. -/
def IsIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  ∀ ⦃a b : V⦄, s a → s b → a ≠ b → ¬ G.Adj a b

/-- Duplicate-free list representation of a finite independent set in `G`.
Its exact cardinality is `I.length`. -/
def ListIndepSet {V : Type u} (G : SimpleGraph V) (I : List V) : Prop :=
  I.Nodup ∧ ∀ ⦃a b : V⦄, a ∈ I → b ∈ I → a ≠ b → ¬ G.Adj a b

theorem listIndepSet_to_isIndepSet {V : Type u} {G : SimpleGraph V} {I : List V}
    (hI : ListIndepSet G I) : IsIndepSet G (fun v => v ∈ I) :=
  hI.2

theorem listIndepSet_nil {V : Type u} (G : SimpleGraph V) : ListIndepSet G [] :=
  ⟨List.Pairwise.nil, fun _ _ h => nomatch h⟩

theorem listIndepSet_singleton {V : Type u} (G : SimpleGraph V) (v : V) :
    ListIndepSet G [v] := by
  refine ⟨List.pairwise_singleton _ v, ?_⟩
  intro a b ha hb hne
  simp only [List.mem_singleton] at ha hb
  exact absurd (ha.trans hb.symm) hne

/-- `G` has an independent set of size at least `k`. -/
def alphaAtLeast {V : Type u} (G : SimpleGraph V) (k : Nat) : Prop :=
  ∃ I : List V, ListIndepSet G I ∧ k ≤ I.length

/-- Every independent set of `G` has size at most `k` (i.e. `α(G) ≤ k`). -/
def alphaLe {V : Type u} (G : SimpleGraph V) (k : Nat) : Prop :=
  ∀ I : List V, ListIndepSet G I → I.length ≤ k

/-- Exact independence number assertion `α(G) = k`. -/
def alphaEq {V : Type u} (G : SimpleGraph V) (k : Nat) : Prop :=
  alphaAtLeast G k ∧ alphaLe G k

/-- Explicit duplicate-free list of all vertices of `Fin n`. -/
def allVertices : (n : Nat) → List (Fin n)
  | 0 => []
  | n + 1 => ⟨0, Nat.zero_lt_succ n⟩ :: (allVertices n).map Fin.succ

theorem allVertices_nodup : (n : Nat) → (allVertices n).Nodup
  | 0 => List.Pairwise.nil
  | n + 1 => by
    simp only [allVertices, List.Nodup]
    rw [List.pairwise_cons]
    refine ⟨?_, ?_⟩
    · intro b hb
      rcases List.mem_map.mp hb with ⟨x, _, rfl⟩
      intro heq
      have := congrArg Fin.val heq
      simp at this
    · exact List.Pairwise.map Fin.succ
        (fun a b h heq => h (Fin.ext (Nat.succ.inj (congrArg Fin.val heq))))
        (allVertices_nodup n)

theorem allVertices_length : (n : Nat) → (allVertices n).length = n
  | 0 => rfl
  | n + 1 => by simp [allVertices, allVertices_length n]

theorem mem_allVertices : {n : Nat} → (v : Fin n) → v ∈ allVertices n
  | 0, v => Fin.elim0 v
  | n + 1, ⟨0, _⟩ => by simp [allVertices]
  | n + 1, ⟨k + 1, hk⟩ => by
    simp only [allVertices, List.mem_cons, List.mem_map]
    right
    exact ⟨⟨k, Nat.lt_of_succ_lt_succ hk⟩, mem_allVertices _, rfl⟩

/-- Self-contained pigeonhole lemma: if `I` is duplicate-free and `I ⊆ L`, then `I.length ≤ L.length`. -/
theorem nodup_length_le_of_subset {α : Type u} [DecidableEq α] :
    ∀ {I L : List α}, I.Nodup → (∀ x ∈ I, x ∈ L) → I.length ≤ L.length
  | [], _, _, _ => Nat.zero_le _
  | a :: as, L, hnd, hsub => by
    have hnd' := List.pairwise_cons.mp hnd
    have ha : a ∈ L := hsub a (List.mem_cons_self ..)
    have hsub_erase : ∀ x ∈ as, x ∈ L.erase a := by
      intro x hx
      have hxL : x ∈ L := hsub x (List.mem_cons_of_mem a hx)
      have hne : x ≠ a := fun heq => hnd'.1 x hx heq.symm
      exact (List.mem_erase_of_ne hne).mpr hxL
    have hih := nodup_length_le_of_subset hnd'.2 hsub_erase
    have hlen : (L.erase a).length = L.length - 1 := List.length_erase_of_mem ha
    have hpos : 0 < L.length := List.length_pos_of_mem ha
    simp only [List.length_cons]
    omega

/-- Every duplicate-free list in `Fin n` has length at most `n`. -/
theorem nodup_length_le_fin {n : Nat} (I : List (Fin n)) (hnodup : I.Nodup) :
    I.length ≤ n := by
  have h := nodup_length_le_of_subset hnodup (fun x _ => mem_allVertices x)
  simpa [allVertices_length] using h

/-- `allVertices m` is an independent set of `K̄_m`. -/
theorem kbar_indep_all (m : Nat) : ListIndepSet (Kbar m) (allVertices m) :=
  ⟨allVertices_nodup m, fun _ _ _ _ _ h => h⟩

/-- Every list of distinct vertices is an independent set of `K̄_m`. -/
theorem kbar_indep_of_nodup (m : Nat) {I : List (Fin m)} (h : I.Nodup) :
    ListIndepSet (Kbar m) I :=
  ⟨h, fun _ _ _ _ _ hadj => hadj⟩

/-- `α(K̄_m) = m`. -/
theorem alpha_kbar_eq (m : Nat) : alphaEq (Kbar m) m := by
  refine ⟨⟨allVertices m, kbar_indep_all m, by simp [allVertices_length]⟩, ?_⟩
  intro I hI
  exact nodup_length_le_fin I hI.1

/-- The diagonal `{(v, v) : v ∈ Fin n}` is an independent set of size `n` in `G ⊠ Gᶜ`. -/
def diagList (n : Nat) : List (Fin n × Fin n) :=
  (allVertices n).map (fun v => (v, v))

theorem diagList_length (n : Nat) : (diagList n).length = n := by
  simp [diagList, allVertices_length]

theorem diagList_nodup (n : Nat) : (diagList n).Nodup := by
  unfold diagList
  exact List.Pairwise.map (fun v => (v, v))
    (fun _ _ h heq => h (congrArg Prod.fst heq)) (allVertices_nodup n)

theorem diag_indep_prod_compl {n : Nat} (G : SimpleGraph (Fin n)) :
    ListIndepSet (G.strongProd G.compl) (diagList n) := by
  refine ⟨diagList_nodup n, ?_⟩
  intro p q hp hq hne hadj
  simp only [diagList, List.mem_map] at hp hq
  rcases hp with ⟨a, _, rfl⟩
  rcases hq with ⟨b, _, rfl⟩
  have hab : a ≠ b := fun h => hne (by subst h; rfl)
  rcases hadj.2.1 with heq | hG
  · exact hab heq
  · rcases hadj.2.2 with heq2 | hGc
    · exact hab heq2
    · exact hGc.2 hG

/-- `α(G ⊠ Gᶜ) ≥ n` for any graph `G` on `Fin n`. -/
theorem alpha_prod_compl_ge {n : Nat} (G : SimpleGraph (Fin n)) :
    alphaAtLeast (G.strongProd G.compl) n :=
  ⟨diagList n, diag_indep_prod_compl G, by simp [diagList_length]⟩

end SimpleGraph

/-! ## 3. Exact Rational Weight Sums and Anti-Blocking Polar `STAB(G)°` -/

/-- Exact rational sum `∑_{v ∈ I} b v`. -/
def weightSum {V : Type u} (b : V → Q) (I : List V) : Q :=
  I.foldr (fun v acc => b v + acc) 0

@[simp]
theorem weightSum_nil {V : Type u} (b : V → Q) : weightSum b [] = 0 := rfl

@[simp]
theorem weightSum_cons {V : Type u} (b : V → Q) (v : V) (vs : List V) :
    weightSum b (v :: vs) = b v + weightSum b vs := rfl

theorem weightSum_le_weightSum {V : Type u} {b₁ b₂ : V → Q} {I : List V}
    (hle : ∀ v ∈ I, b₁ v ≤ b₂ v) : weightSum b₁ I ≤ weightSum b₂ I := by
  induction I with
  | nil => exact Q.le_refl 0
  | cons v vs ih =>
    simp only [weightSum_cons]
    refine Q.add_le_add (hle v (List.mem_cons_self ..)) ?_
    exact ih (fun u hu => hle u (List.mem_cons_of_mem v hu))

/-- Exact sum of a constant weight `c` over list `I` equals `c * |I|`. -/
theorem weightSum_const {V : Type u} (c : Q) (I : List V) :
    weightSum (fun _ => c) I ≈ c * Q.ofNat I.length := by
  induction I with
  | nil =>
    simp only [weightSum_nil, List.length_nil]
    exact Q.equiv_symm (Q.mul_zero c)
  | cons _ vs ih =>
    simp only [weightSum_cons, List.length_cons]
    have hstep1 : c + weightSum (fun _ => c) vs ≈ c + c * Q.ofNat vs.length :=
      Q.add_equiv_add (Q.equiv_refl c) ih
    have hstep2 : c + c * Q.ofNat vs.length ≈ c * 1 + c * Q.ofNat vs.length :=
      Q.add_equiv_add (Q.equiv_symm (Q.mul_one c)) (Q.equiv_refl _)
    have hstep3 : c * 1 + c * Q.ofNat vs.length ≈ c * (1 + Q.ofNat vs.length) :=
      Q.equiv_symm (Q.mul_add_distrib c 1 (Q.ofNat vs.length))
    have hstep4 : c * (1 + Q.ofNat vs.length) ≈ c * Q.ofNat (vs.length + 1) := by
      refine Q.mul_equiv_mul (Q.equiv_refl c) ?_
      change (1 * 1 + vs.length * 1) * 1 = (vs.length + 1) * (1 * 1)
      omega
    exact Q.equiv_trans hstep1 (Q.equiv_trans hstep2 (Q.equiv_trans hstep3 hstep4))

/-- Pointwise lower bound `c ≤ b v` on `I` implies `c * |I| ≤ ∑_{v ∈ I} b v`. -/
theorem mul_length_le_weightSum {V : Type u} {b : V → Q} {I : List V} {c : Q}
    (hlo : ∀ v ∈ I, c ≤ b v) : c * Q.ofNat I.length ≤ weightSum b I := by
  have h1 : c * Q.ofNat I.length ≤ weightSum (fun _ => c) I :=
    Q.le_of_equiv (Q.equiv_symm (weightSum_const c I))
  have h2 : weightSum (fun _ => c) I ≤ weightSum b I :=
    weightSum_le_weightSum hlo
  exact Q.le_trans h1 h2

/-- Additivity of `weightSum` under pointwise addition. -/
theorem weightSum_add {V : Type u} (b₁ b₂ : V → Q) (I : List V) :
    weightSum (fun v => b₁ v + b₂ v) I ≈ weightSum b₁ I + weightSum b₂ I := by
  induction I with
  | nil =>
    simp only [weightSum_nil]
    exact Q.equiv_symm (Q.add_zero 0)
  | cons v vs ih =>
    simp only [weightSum_cons]
    have h1 : (b₁ v + b₂ v) + weightSum (fun u => b₁ u + b₂ u) vs ≈
        (b₁ v + b₂ v) + (weightSum b₁ vs + weightSum b₂ vs) :=
      Q.add_equiv_add (Q.equiv_refl _) ih
    have h2 : (b₁ v + b₂ v) + (weightSum b₁ vs + weightSum b₂ vs) ≈
        (b₁ v + weightSum b₁ vs) + (b₂ v + weightSum b₂ vs) := by
      have s1 := Q.add_assoc (b₁ v) (b₂ v) (weightSum b₁ vs + weightSum b₂ vs)
      have s2 := Q.add_equiv_add (Q.equiv_refl (b₁ v))
        (Q.equiv_symm (Q.add_assoc (b₂ v) (weightSum b₁ vs) (weightSum b₂ vs)))
      have s3 := Q.add_equiv_add (Q.equiv_refl (b₁ v))
        (Q.add_equiv_add (Q.add_comm (b₂ v) (weightSum b₁ vs)) (Q.equiv_refl (weightSum b₂ vs)))
      have s4 := Q.add_equiv_add (Q.equiv_refl (b₁ v))
        (Q.add_assoc (weightSum b₁ vs) (b₂ v) (weightSum b₂ vs))
      have s5 := Q.equiv_symm (Q.add_assoc (b₁ v) (weightSum b₁ vs) (b₂ v + weightSum b₂ vs))
      exact Q.equiv_trans s1 (Q.equiv_trans s2 (Q.equiv_trans s3 (Q.equiv_trans s4 s5)))
    exact Q.equiv_trans h1 h2

/-- Scaling of `weightSum` under left multiplication by `lam : Q`. -/
theorem weightSum_scale {V : Type u} (lam : Q) (b : V → Q) (I : List V) :
    weightSum (fun v => lam * b v) I ≈ lam * weightSum b I := by
  induction I with
  | nil =>
    simp only [weightSum_nil]
    exact Q.equiv_symm (Q.mul_zero lam)
  | cons v vs ih =>
    simp only [weightSum_cons]
    have h1 : lam * b v + weightSum (fun u => lam * b u) vs ≈ lam * b v + lam * weightSum b vs :=
      Q.add_equiv_add (Q.equiv_refl _) ih
    have h2 : lam * b v + lam * weightSum b vs ≈ lam * (b v + weightSum b vs) :=
      Q.equiv_symm (Q.mul_add_distrib lam (b v) (weightSum b vs))
    exact Q.equiv_trans h1 h2

/-- Discrete/rational anti-blocking corner validity:
`b ∈ STAB(G)° ∩ ℚ≥0^V`, i.e., `∑_{v ∈ I} b v ≤ 1` for every finite independent set `I` of `G`.
Nonnegativity `b v ≥ 0` holds automatically because `b` takes values in `Q`. -/
def InStabPolar {V : Type u} (G : SimpleGraph V) (b : V → Q) : Prop :=
  ∀ I : List V, SimpleGraph.ListIndepSet G I → weightSum b I ≤ 1

/-- Downward closure (anti-blocking property): `b' ≤ b` pointwise preserves `STAB(G)°`. -/
theorem inStabPolar_downward {V : Type u} {G : SimpleGraph V} {b b' : V → Q}
    (hb : InStabPolar G b) (hle : ∀ v : V, b' v ≤ b v) : InStabPolar G b' := by
  intro I hI
  exact Q.le_trans (weightSum_le_weightSum (fun v _ => hle v)) (hb I hI)

/-- Every coordinate of a valid anti-blocking vector satisfies `b v ≤ 1`
(from the singleton independent set `{v}`). -/
theorem inStabPolar_coord_le_one {V : Type u} {G : SimpleGraph V} {b : V → Q}
    (hb : InStabPolar G b) (v : V) : b v ≤ 1 := by
  have h := hb [v] (SimpleGraph.listIndepSet_singleton G v)
  simp only [weightSum_cons, weightSum_nil] at h
  exact Q.le_trans (Q.le_of_equiv (Q.equiv_symm (Q.add_zero (b v)))) h

/-- Rational convexity of `STAB(G)°`: if `b₁, b₂ ∈ STAB(G)°` and `λ₁ + λ₂ ≤ 1`,
then `λ₁ b₁ + λ₂ b₂ ∈ STAB(G)°`. -/
theorem inStabPolar_convex {V : Type u} {G : SimpleGraph V} {b₁ b₂ : V → Q}
    {lam₁ lam₂ : Q} (h1 : InStabPolar G b₁) (h2 : InStabPolar G b₂)
    (hlam : lam₁ + lam₂ ≤ 1) :
    InStabPolar G (fun v => lam₁ * b₁ v + lam₂ * b₂ v) := by
  intro I hI
  have hsum : weightSum (fun v => lam₁ * b₁ v + lam₂ * b₂ v) I ≈
      lam₁ * weightSum b₁ I + lam₂ * weightSum b₂ I := by
    have ha := weightSum_add (fun v => lam₁ * b₁ v) (fun v => lam₂ * b₂ v) I
    have hs1 := weightSum_scale lam₁ b₁ I
    have hs2 := weightSum_scale lam₂ b₂ I
    exact Q.equiv_trans ha (Q.add_equiv_add hs1 hs2)
  have hbound : lam₁ * weightSum b₁ I + lam₂ * weightSum b₂ I ≤ lam₁ * 1 + lam₂ * 1 :=
    Q.add_le_add
      (Q.mul_le_mul (Q.le_refl lam₁) (h1 I hI))
      (Q.mul_le_mul (Q.le_refl lam₂) (h2 I hI))
  have hsimp : lam₁ * 1 + lam₂ * 1 ≈ lam₁ + lam₂ :=
    Q.add_equiv_add (Q.mul_one lam₁) (Q.mul_one lam₂)
  exact Q.le_trans (Q.le_of_equiv hsum)
    (Q.le_trans hbound (Q.le_trans (Q.le_of_equiv hsimp) hlam))

/-- Exact characterization of uniform-radius membership in `STAB(G)°`. -/
theorem inStabPolar_const_iff {V : Type u} (G : SimpleGraph V) (c : Q) :
    InStabPolar G (fun _ => c) ↔
      ∀ I : List V, SimpleGraph.ListIndepSet G I → c * Q.ofNat I.length ≤ 1 := by
  constructor
  · intro h I hI
    exact Q.le_trans (Q.le_of_equiv (Q.equiv_symm (weightSum_const c I))) (h I hI)
  · intro h I hI
    exact Q.le_trans (Q.le_of_equiv (weightSum_const c I)) (h I hI)

/-- If `α(G) ≤ k` and `c * k ≤ 1`, then the constant vector `c · 1` lies in `STAB(G)°`. -/
theorem inStabPolar_const_of_alphaLe {V : Type u} {G : SimpleGraph V} {k : Nat} {c : Q}
    (halpha : SimpleGraph.alphaLe G k) (hck : c * Q.ofNat k ≤ 1) :
    InStabPolar G (fun _ => c) := by
  rw [inStabPolar_const_iff]
  intro I hI
  have hle : Q.ofNat I.length ≤ Q.ofNat k := Q.ofNat_le_ofNat.mpr (halpha I hI)
  exact Q.le_trans (Q.mul_le_mul (Q.le_refl c) hle) hck

/-! ## 4. Core Vrana Axiom 1 Theorems (`α(G) ≤ φ(G)`) -/

/-- **Main Uniform-Radius Lemma (Multiplicative Form):**
If `c · 1 ∈ STAB(G)°`, then for every independent set `I` of `G`, `c * |I| ≤ 1`. -/
theorem validity_uniform_mul_le_one {V : Type u} {G : SimpleGraph V} {c : Q}
    (hvalid : InStabPolar G (fun _ => c)) {I : List V} (hI : SimpleGraph.ListIndepSet G I) :
    c * Q.ofNat I.length ≤ 1 :=
  (inStabPolar_const_iff G c).mp hvalid I hI

/-- **Main Uniform-Radius Theorem (Reciprocal Form):**
If `c > 0` and `c · 1 ∈ STAB(G)°`, then for every independent set `I` of `G`,
`c * |I| ≤ 1` and therefore `|I| ≤ 1 / c`. -/
theorem validity_uniform_card_le_inv {V : Type u} {G : SimpleGraph V} {c : Q}
    (hc : c.Pos) (hvalid : InStabPolar G (fun _ => c))
    {I : List V} (hI : SimpleGraph.ListIndepSet G I) :
    Q.ofNat I.length ≤ c.inv hc :=
  Q.le_inv_of_mul_le_one hc (validity_uniform_mul_le_one hvalid hI)

/-- **General Pointwise Lower-Bound Theorem:**
If `b ∈ STAB(G)°` and `c > 0` satisfies `c ≤ b v` for all `v ∈ I`,
then `c * |I| ≤ 1` and `|I| ≤ 1 / c`. -/
theorem validity_lower_bound_mul_le_one {V : Type u} {G : SimpleGraph V} {b : V → Q} {c : Q}
    (hvalid : InStabPolar G b) {I : List V} (hI : SimpleGraph.ListIndepSet G I)
    (hlo : ∀ v ∈ I, c ≤ b v) :
    c * Q.ofNat I.length ≤ 1 :=
  Q.le_trans (mul_length_le_weightSum hlo) (hvalid I hI)

theorem validity_lower_bound_card_le_inv {V : Type u} {G : SimpleGraph V} {b : V → Q} {c : Q}
    (hc : c.Pos) (hvalid : InStabPolar G b) {I : List V} (hI : SimpleGraph.ListIndepSet G I)
    (hlo : ∀ v ∈ I, c ≤ b v) :
    Q.ofNat I.length ≤ c.inv hc :=
  Q.le_inv_of_mul_le_one hc (validity_lower_bound_mul_le_one hvalid hI hlo)

/-- Integer form of the uniform-radius bound: `c.num * |I| ≤ c.den`. -/
theorem validity_uniform_nat_mul_le_den {V : Type u} {G : SimpleGraph V} {c : Q}
    (hvalid : InStabPolar G (fun _ => c)) {I : List V} (hI : SimpleGraph.ListIndepSet G I) :
    c.num * I.length ≤ c.den :=
  (Q.mul_ofNat_le_one_iff c I.length).mp (validity_uniform_mul_le_one hvalid hI)

/-- A family of rational anti-blocking corners `C(G) ⊆ ℚ≥0^V`. -/
def CornerFamily : Type 1 :=
  ∀ {V : Type}, SimpleGraph V → (V → Q) → Prop

/-- **Vrana Axiom 1 (Validity):** `C(G) ⊆ STAB(G)°` for every finite graph `G`. -/
def VranaValid (C : CornerFamily) : Prop :=
  ∀ {V : Type} (G : SimpleGraph V) (b : V → Q), C G b → InStabPolar G b

/-- **Vrana Axiom 1 implies `α(G) ≤ φ(G)`:**
For any valid corner family `C`, any graph `G`, any independent set `I` of size `|I|`,
and any admissible uniform radius `c > 0` with `c · 1 ∈ C(G)`,
we have `c * |I| ≤ 1` and `|I| ≤ 1 / c`. Consequently, if `φ(G)` is any upper bound
satisfying `1 / c ≤ φ(G)` (in particular `φ(G) = 1 / c`), then `|I| ≤ φ(G)`. -/
theorem vrana_axiom1_alpha_le_phi {C : CornerFamily} (hax1 : VranaValid C)
    {V : Type} (G : SimpleGraph V) {c phi : Q} (hc : c.Pos)
    (hmem : C G (fun _ => c)) (hphi : c.inv hc ≤ phi)
    {I : List V} (hI : SimpleGraph.ListIndepSet G I) :
    Q.ofNat I.length ≤ phi :=
  Q.le_trans (validity_uniform_card_le_inv hc (hax1 G _ hmem) hI) hphi

/-- **Vrana Axiom 1 implies `α(G) ≤ φ(G)` for any `α(G) ≥ k` witness.** -/
theorem vrana_axiom1_witness_le_phi {C : CornerFamily} (hax1 : VranaValid C)
    {V : Type} (G : SimpleGraph V) {k : Nat} (hk : SimpleGraph.alphaAtLeast G k)
    {c : Q} (hc : c.Pos) (hmem : C G (fun _ => c)) :
    Q.ofNat k ≤ c.inv hc := by
  rcases hk with ⟨I, hI, hlen⟩
  exact Q.le_trans (Q.ofNat_le_ofNat.mpr hlen)
    (validity_uniform_card_le_inv hc (hax1 G _ hmem) hI)

/-- **Complement Duality Under Validity + Product Uniform Radius:**
If `c_G * c_{Gᶜ}` is valid for `G ⊠ Gᶜ` on `Fin n`, then the diagonal independent set
of size `n` forces `c_G * c_{Gᶜ} * n ≤ 1` and hence `n ≤ (1 / c_G) * (1 / c_{Gᶜ})`. -/
theorem validity_complement_duality {n : Nat} (G : SimpleGraph (Fin n))
    {cG cGc : Q} (hcG : cG.Pos) (hcGc : cGc.Pos)
    (hprod : InStabPolar (G.strongProd G.compl) (fun _ => cG * cGc)) :
    Q.ofNat n ≤ cG.inv hcG * cGc.inv hcGc := by
  have hdiag := validity_uniform_mul_le_one hprod (SimpleGraph.diag_indep_prod_compl G)
  rw [SimpleGraph.diagList_length] at hdiag
  exact Q.ofNat_le_inv_mul_inv hcG hcGc hdiag

/-- Product-of-uniform-weights lemma:
if `∑_{u ∈ I} b₁ u ≤ 1` and `∑_{v ∈ J} b₂ v ≤ 1`, then `(c₁ * c₂) * (|I| * |J|) ≤ 1`
whenever `c₁ · |I| ≤ 1` and `c₂ · |J| ≤ 1`. -/
theorem uniform_product_mul_le_one {c₁ c₂ : Q} {m n : Nat}
    (h₁ : c₁ * Q.ofNat m ≤ 1) (h₂ : c₂ * Q.ofNat n ≤ 1) :
    (c₁ * c₂) * Q.ofNat (m * n) ≤ 1 := by
  have heq : (c₁ * c₂) * Q.ofNat (m * n) ≈ (c₁ * Q.ofNat m) * (c₂ * Q.ofNat n) := by
    unfold Q.Equiv
    simp only [Q.mul_num, Q.mul_den, Q.ofNat_num, Q.ofNat_den]
    ac_rfl
  exact Q.le_trans (Q.le_of_equiv heq)
    (Q.le_trans (Q.mul_le_mul h₁ h₂) (Q.le_of_equiv (Q.mul_one 1)))

/-! ## 5. Exact Rational Proof Checks on `K̄_m` (Parametric & Concrete) -/

/-- Exact uniform-radius validity criterion on `K̄_m`: `c · 1 ∈ STAB(K̄_m)° ↔ c * m ≤ 1`. -/
theorem kbar_valid_iff (m : Nat) (c : Q) :
    InStabPolar (SimpleGraph.Kbar m) (fun _ => c) ↔ c * Q.ofNat m ≤ 1 := by
  constructor
  · intro h
    have hv := validity_uniform_mul_le_one h (SimpleGraph.kbar_indep_all m)
    simpa [SimpleGraph.allVertices_length] using hv
  · intro h
    exact inStabPolar_const_of_alphaLe (SimpleGraph.alpha_kbar_eq m).2 h

/-- Any valid uniform radius `c > 0` on `K̄_m` (`m ≥ 1`) satisfies `c ≤ 1 / m`. -/
theorem kbar_uniform_radius_le {m : Nat} (hm : 0 < m) {c : Q}
    (h : InStabPolar (SimpleGraph.Kbar m) (fun _ => c)) :
    c ≤ (Q.ofNat m).inv (Q.ofNat_pos hm) :=
  Q.le_inv_of_mul_le_one_right (Q.ofNat_pos hm) ((kbar_valid_iff m c).mp h)

/-- **Gate 1 Anchor on `K̄_m`:** any valid uniform radius `c > 0` on `K̄_m` gives `1 / c ≥ m`. -/
theorem kbar_phi_ge_m (m : Nat) {c : Q} (hc : c.Pos)
    (h : InStabPolar (SimpleGraph.Kbar m) (fun _ => c)) :
    Q.ofNat m ≤ c.inv hc :=
  Q.le_inv_of_mul_le_one hc ((kbar_valid_iff m c).mp h)

/-- Exact optimal uniform radius `c = 1 / m` is valid on `K̄_m` for every `m ≥ 1`. -/
theorem kbar_optimal_valid {m : Nat} (hm : 0 < m) :
    InStabPolar (SimpleGraph.Kbar m) (fun _ => (Q.ofNat m).inv (Q.ofNat_pos hm)) := by
  rw [kbar_valid_iff]
  exact Q.le_of_equiv (Q.inv_mul_cancel (Q.ofNat m) (Q.ofNat_pos hm))

/-- Tightness: the reciprocal of the optimal radius `1 / m` on `K̄_m` is exactly `m`. -/
theorem kbar_optimal_inv_eq {m : Nat} (hm : 0 < m) :
    ((Q.ofNat m).inv (Q.ofNat_pos hm)).inv (Q.inv_pos _ _) = Q.ofNat m :=
  Q.inv_inv (Q.ofNat m) (Q.ofNat_pos hm)

/-- Exact falsifier: any radius `c > 1 / m` violates `InStabPolar (K̄_m) (fun _ => c)`. -/
theorem kbar_refutes_over_radius {m : Nat} (hm : 0 < m) {c : Q}
    (hover : (Q.ofNat m).inv (Q.ofNat_pos hm) < c) :
    ¬ InStabPolar (SimpleGraph.Kbar m) (fun _ => c) := by
  intro hvalid
  have hle := kbar_uniform_radius_le hm hvalid
  exact Q.not_le_of_lt hover hle

/-- Exact submultiplicativity anchor on `K̄_m × K̄_n = K̄_{m·n}` for optimal radii. -/
theorem kbar_optimal_submult {m n : Nat} (hm : 0 < m) (hn : 0 < n) :
    Q.ofNat (m * n) ≤
      ((Q.ofNat m).inv (Q.ofNat_pos hm)).inv (Q.inv_pos _ _) *
      ((Q.ofNat n).inv (Q.ofNat_pos hn)).inv (Q.inv_pos _ _) := by
  rw [kbar_optimal_inv_eq hm, kbar_optimal_inv_eq hn]
  exact Q.le_of_equiv (Q.ofNat_mul m n)

/-! ### Concrete Exact Rational Checks for `K̄_1, K̄_2, K̄_3, K̄_4, K̄_5, K̄_7` -/

def q_1_1 : Q := Q.mkPos 1 1 (by omega)
def q_1_2 : Q := Q.mkPos 1 2 (by omega)
def q_1_3 : Q := Q.mkPos 1 3 (by omega)
def q_1_4 : Q := Q.mkPos 1 4 (by omega)
def q_1_5 : Q := Q.mkPos 1 5 (by omega)
def q_1_7 : Q := Q.mkPos 1 7 (by omega)

-- Valid optimal radii: exact kernel checks
theorem kbar1_valid_1_1 : InStabPolar (SimpleGraph.Kbar 1) (fun _ => q_1_1) :=
  kbar_optimal_valid (by omega)

theorem kbar2_valid_1_2 : InStabPolar (SimpleGraph.Kbar 2) (fun _ => q_1_2) :=
  kbar_optimal_valid (by omega)

theorem kbar3_valid_1_3 : InStabPolar (SimpleGraph.Kbar 3) (fun _ => q_1_3) :=
  kbar_optimal_valid (by omega)

theorem kbar4_valid_1_4 : InStabPolar (SimpleGraph.Kbar 4) (fun _ => q_1_4) :=
  kbar_optimal_valid (by omega)

theorem kbar5_valid_1_5 : InStabPolar (SimpleGraph.Kbar 5) (fun _ => q_1_5) :=
  kbar_optimal_valid (by omega)

theorem kbar7_valid_1_7 : InStabPolar (SimpleGraph.Kbar 7) (fun _ => q_1_7) :=
  kbar_optimal_valid (by omega)

-- Gate 1 lower bounds: `φ(K̄_m) = 1/c ≥ m`
theorem kbar2_phi_ge_2 : ∀ {c : Q} (hc : c.Pos),
    InStabPolar (SimpleGraph.Kbar 2) (fun _ => c) → Q.ofNat 2 ≤ c.inv hc :=
  fun hc h => kbar_phi_ge_m 2 hc h

theorem kbar3_phi_ge_3 : ∀ {c : Q} (hc : c.Pos),
    InStabPolar (SimpleGraph.Kbar 3) (fun _ => c) → Q.ofNat 3 ≤ c.inv hc :=
  fun hc h => kbar_phi_ge_m 3 hc h

theorem kbar4_phi_ge_4 : ∀ {c : Q} (hc : c.Pos),
    InStabPolar (SimpleGraph.Kbar 4) (fun _ => c) → Q.ofNat 4 ≤ c.inv hc :=
  fun hc h => kbar_phi_ge_m 4 hc h

-- Over-radius refutations (exact rational falsifiers)
theorem kbar2_refute_51_100 :
    ¬ InStabPolar (SimpleGraph.Kbar 2) (fun _ => Q.mkPos 51 100 (by omega)) :=
  kbar_refutes_over_radius (by omega) (by decide)

theorem kbar3_refute_34_100 :
    ¬ InStabPolar (SimpleGraph.Kbar 3) (fun _ => Q.mkPos 34 100 (by omega)) :=
  kbar_refutes_over_radius (by omega) (by decide)

theorem kbar4_refute_26_100 :
    ¬ InStabPolar (SimpleGraph.Kbar 4) (fun _ => Q.mkPos 26 100 (by omega)) :=
  kbar_refutes_over_radius (by omega) (by decide)

-- Exact tight reciprocal checks
theorem kbar2_opt_eq_2 : q_1_2.inv (by decide) = Q.ofNat 2 := rfl
theorem kbar3_opt_eq_3 : q_1_3.inv (by decide) = Q.ofNat 3 := rfl
theorem kbar4_opt_eq_4 : q_1_4.inv (by decide) = Q.ofNat 4 := rfl

-- Submultiplicative product check: K̄_2 ⊠ K̄_3 = K̄_6 and K̄_2 ⊠ K̄_2 = K̄_4
theorem kbar2_mul_kbar2_valid :
    InStabPolar (SimpleGraph.Kbar 4) (fun _ => q_1_2 * q_1_2) := by
  rw [kbar_valid_iff]
  decide

theorem kbar2_mul_kbar3_valid :
    InStabPolar (SimpleGraph.Kbar 6) (fun _ => q_1_2 * q_1_3) := by
  rw [kbar_valid_iff]
  decide

/-! ## 6. Concrete Exact Rational Checks on `C_5`, `C_7`, and `C̄_7` -/

/-- Explicit maximum independent set `{0, 2}` of `C_5`. -/
def c5Indep : List (Fin 5) := [⟨0, by omega⟩, ⟨2, by omega⟩]

theorem c5Indep_valid : SimpleGraph.ListIndepSet SimpleGraph.C5 c5Indep := by
  refine ⟨by decide, ?_⟩
  intro a b ha hb hne hadj
  simp only [c5Indep, List.mem_cons, List.not_mem_nil, or_false] at ha hb
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
  · exact hne rfl
  · rcases hadj.2 with h | h <;> exact absurd h (by decide)
  · rcases hadj.2 with h | h <;> exact absurd h (by decide)
  · exact hne rfl

theorem c5_valid_radius_le_half {c : Q} (h : InStabPolar SimpleGraph.C5 (fun _ => c)) :
    c ≤ q_1_2 := by
  have hm := validity_uniform_mul_le_one h c5Indep_valid
  exact Q.le_inv_of_mul_le_one_right (Q.ofNat_pos (by omega)) hm

theorem c5_refute_51_100 :
    ¬ InStabPolar SimpleGraph.C5 (fun _ => Q.mkPos 51 100 (by omega)) := by
  intro h
  have hle := c5_valid_radius_le_half h
  exact Q.not_le_of_lt (by decide : q_1_2 < Q.mkPos 51 100 (by omega)) hle

/-- Explicit maximum independent set `{0, 2, 4}` of `C_7`. -/
def c7Indep : List (Fin 7) := [⟨0, by omega⟩, ⟨2, by omega⟩, ⟨4, by omega⟩]

theorem c7Indep_valid : SimpleGraph.ListIndepSet SimpleGraph.C7 c7Indep := by
  refine ⟨by decide, ?_⟩
  intro a b ha hb hne hadj
  simp only [c7Indep, List.mem_cons, List.not_mem_nil, or_false] at ha hb
  rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl
  all_goals first
    | exact hne rfl
    | (rcases hadj.2 with h | h <;> exact absurd h (by decide))

/-- Any valid uniform radius `c` on `C_7` satisfies `c ≤ 1/3` (so `1/c ≥ 3`). -/
theorem c7_valid_radius_le_third {c : Q} (h : InStabPolar SimpleGraph.C7 (fun _ => c)) :
    c ≤ q_1_3 := by
  have hm := validity_uniform_mul_le_one h c7Indep_valid
  exact Q.le_inv_of_mul_le_one_right (Q.ofNat_pos (by omega)) hm

theorem c7_valid_phi_ge_three {c : Q} (hc : c.Pos)
    (h : InStabPolar SimpleGraph.C7 (fun _ => c)) :
    Q.ofNat 3 ≤ c.inv hc :=
  Q.le_inv_of_mul_le_one hc (validity_uniform_mul_le_one h c7Indep_valid)

/-- Exact falsifier: `c = 34/100` violates `STAB(C_7)°` (`3 * 34/100 = 102/100 > 1`). -/
theorem c7_refute_34_100 :
    ¬ InStabPolar SimpleGraph.C7 (fun _ => Q.mkPos 34 100 (by omega)) := by
  intro h
  have hle := c7_valid_radius_le_third h
  exact Q.not_le_of_lt (by decide : q_1_3 < Q.mkPos 34 100 (by omega)) hle

/-- Helper: counting vertices of `I` matching a predicate `p`. -/
private theorem nodup_filter_length_le_pair {n : Nat} {G : SimpleGraph (Fin n)}
    {I : List (Fin n)} (hI : SimpleGraph.ListIndepSet G I) {u v : Fin n}
    (hadj : G.Adj u v) : (I.filter (fun x => x = u ∨ x = v)).length ≤ 1 := by
  have hnd : (I.filter (fun x => x = u ∨ x = v)).Nodup := hI.1.filter _
  have hno_both : ∀ a ∈ I.filter (fun x => x = u ∨ x = v),
      ∀ b ∈ I.filter (fun x => x = u ∨ x = v), a = b := by
    intro a ha b hb
    have ha' := List.mem_filter.mp ha
    have hb' := List.mem_filter.mp hb
    have hauv : a = u ∨ a = v := by simpa using ha'.2
    have hbuv : b = u ∨ b = v := by simpa using hb'.2
    rcases hauv with rfl | rfl <;> rcases hbuv with rfl | rfl
    · rfl
    · exact absurd hadj (hI.2 ha'.1 hb'.1 (fun heq => G.loopless a (heq ▸ hadj)))
    · exact absurd (G.symm hadj) (hI.2 ha'.1 hb'.1 (fun heq => G.loopless b (heq.symm ▸ hadj)))
    · rfl
  match hlist : I.filter (fun x => x = u ∨ x = v) with
  | [] => simp
  | [_] => simp
  | a :: b :: rest =>
    have h1 := List.pairwise_cons.mp (hlist ▸ hnd)
    have ha_mem : a ∈ I.filter (fun x => x = u ∨ x = v) := by rw [hlist]; simp
    have hb_mem : b ∈ I.filter (fun x => x = u ∨ x = v) := by rw [hlist]; simp
    exact absurd (hno_both a ha_mem b hb_mem) (h1.1 b (by simp))

private theorem filter_length_le_one_of_eq {α : Type} [DecidableEq α]
    {I : List α} (hnd : I.Nodup) (u : α) : (I.filter (fun x => x = u)).length ≤ 1 := by
  have hnd' : (I.filter (fun x => x = u)).Nodup := hnd.filter _
  match hlist : I.filter (fun x => x = u) with
  | [] => simp
  | [_] => simp
  | a :: b :: _ =>
    have ha : a = u := by
      have hm : a ∈ I.filter (fun x => x = u) := by rw [hlist]; simp
      simpa using (List.mem_filter.mp hm).2
    have hb : b = u := by
      have hm : b ∈ I.filter (fun x => x = u) := by rw [hlist]; simp
      simpa using (List.mem_filter.mp hm).2
    have h1 := List.pairwise_cons.mp (hlist ▸ hnd')
    exact absurd (ha.trans hb.symm) (h1.1 b (by simp))

private theorem length_le_partition_sum {α : Type} (I : List α)
    (p1 p2 p3 : α → Bool) (hcov : ∀ x ∈ I, p1 x = true ∨ p2 x = true ∨ p3 x = true) :
    I.length ≤ (I.filter p1).length + (I.filter p2).length + (I.filter p3).length := by
  induction I with
  | nil => simp
  | cons a as ih =>
    have hrest : ∀ x ∈ as, p1 x = true ∨ p2 x = true ∨ p3 x = true :=
      fun x hx => hcov x (List.mem_cons_of_mem a hx)
    have hia := ih hrest
    have ha := hcov a (List.mem_cons_self ..)
    simp only [List.length_cons, List.filter_cons]
    rcases ha with h1 | h2 | h3
    · rw [h1]; simp only [ite_true, List.length_cons]; split <;> split <;> simp <;> omega
    · rw [h2]; simp only [ite_true, List.length_cons]; split <;> split <;> simp <;> omega
    · rw [h3]; simp only [ite_true, List.length_cons]; split <;> split <;> simp <;> omega

/-- Pure kernel proof of `α(C_7) ≤ 3` via edge-pair covering of `Fin 7`
(splitting on whether vertex `6` belongs to `I`). -/
theorem alpha_c7_le_three : SimpleGraph.alphaLe SimpleGraph.C7 3 := by
  intro I hI
  let v0 : Fin 7 := ⟨0, by omega⟩
  let v1 : Fin 7 := ⟨1, by omega⟩
  let v2 : Fin 7 := ⟨2, by omega⟩
  let v3 : Fin 7 := ⟨3, by omega⟩
  let v4 : Fin 7 := ⟨4, by omega⟩
  let v5 : Fin 7 := ⟨5, by omega⟩
  let v6 : Fin 7 := ⟨6, by omega⟩
  have h01 : SimpleGraph.C7.Adj v0 v1 := ⟨by decide, Or.inl (by decide)⟩
  have h12 : SimpleGraph.C7.Adj v1 v2 := ⟨by decide, Or.inl (by decide)⟩
  have h23 : SimpleGraph.C7.Adj v2 v3 := ⟨by decide, Or.inl (by decide)⟩
  have h34 : SimpleGraph.C7.Adj v3 v4 := ⟨by decide, Or.inl (by decide)⟩
  have h45 : SimpleGraph.C7.Adj v4 v5 := ⟨by decide, Or.inl (by decide)⟩
  have h56 : SimpleGraph.C7.Adj v5 v6 := ⟨by decide, Or.inl (by decide)⟩
  have h60 : SimpleGraph.C7.Adj v6 v0 := ⟨by decide, Or.inl (by decide)⟩
  by_cases h6 : v6 ∈ I
  · have hno0 : v0 ∉ I := fun h0 => hI.2 h6 h0 (by decide) h60
    have hno5 : v5 ∉ I := fun h5 => hI.2 h5 h6 (by decide) h56
    have hcov : ∀ x ∈ I,
        decide (x = v1 ∨ x = v2) = true ∨
        decide (x = v3 ∨ x = v4) = true ∨
        decide (x = v6) = true := by
      intro x hx
      rcases x with ⟨val, hlt⟩
      match val, hlt with
      | 0, _ => exact absurd hx hno0
      | 1, _ => left; simp [v1, v2]
      | 2, _ => left; simp [v1, v2]
      | 3, _ => right; left; simp [v3, v4]
      | 4, _ => right; left; simp [v3, v4]
      | 5, _ => exact absurd hx hno5
      | 6, _ => right; right; simp [v6]
    have hsum := length_le_partition_sum I
      (fun x => decide (x = v1 ∨ x = v2))
      (fun x => decide (x = v3 ∨ x = v4))
      (fun x => decide (x = v6)) hcov
    have b1 := nodup_filter_length_le_pair hI h12
    have b2 := nodup_filter_length_le_pair hI h34
    have b3 := filter_length_le_one_of_eq hI.1 v6
    have he1 : (I.filter (fun x => decide (x = v1 ∨ x = v2))) =
        (I.filter (fun x => x = v1 ∨ x = v2)) := rfl
    have he2 : (I.filter (fun x => decide (x = v3 ∨ x = v4))) =
        (I.filter (fun x => x = v3 ∨ x = v4)) := rfl
    have he3 : (I.filter (fun x => decide (x = v6))) =
        (I.filter (fun x => x = v6)) := rfl
    omega
  · have hcov : ∀ x ∈ I,
        decide (x = v0 ∨ x = v1) = true ∨
        decide (x = v2 ∨ x = v3) = true ∨
        decide (x = v4 ∨ x = v5) = true := by
      intro x hx
      rcases x with ⟨val, hlt⟩
      match val, hlt with
      | 0, _ => left; simp [v0, v1]
      | 1, _ => left; simp [v0, v1]
      | 2, _ => right; left; simp [v2, v3]
      | 3, _ => right; left; simp [v2, v3]
      | 4, _ => right; right; simp [v4, v5]
      | 5, _ => right; right; simp [v4, v5]
      | 6, _ => exact absurd hx h6
    have hsum := length_le_partition_sum I
      (fun x => decide (x = v0 ∨ x = v1))
      (fun x => decide (x = v2 ∨ x = v3))
      (fun x => decide (x = v4 ∨ x = v5)) hcov
    have b1 := nodup_filter_length_le_pair hI h01
    have b2 := nodup_filter_length_le_pair hI h23
    have b3 := nodup_filter_length_le_pair hI h45
    omega

/-- Exact optimal uniform radius `1/3` is valid in `STAB(C_7)°`. -/
theorem c7_optimal_valid_1_3 : InStabPolar SimpleGraph.C7 (fun _ => q_1_3) :=
  inStabPolar_const_of_alphaLe alpha_c7_le_three (by decide)

/-- Explicit maximum independent set `{0, 1}` of `C̄_7`. -/
def c7barIndep : List (Fin 7) := [⟨0, by omega⟩, ⟨1, by omega⟩]

theorem c7barIndep_valid : SimpleGraph.ListIndepSet SimpleGraph.C7bar c7barIndep := by
  refine ⟨by decide, ?_⟩
  intro a b ha hb hne hadj
  simp only [c7barIndep, List.mem_cons, List.not_mem_nil, or_false] at ha hb
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
  · exact hne rfl
  · exact hadj.2 ⟨by decide, Or.inl (by decide)⟩
  · exact hadj.2 ⟨by decide, Or.inr (by decide)⟩
  · exact hne rfl

/-- Any valid uniform radius `c` on `C̄_7` satisfies `c ≤ 1/2` (so `1/c ≥ 2`). -/
theorem c7bar_valid_radius_le_half {c : Q} (h : InStabPolar SimpleGraph.C7bar (fun _ => c)) :
    c ≤ q_1_2 := by
  have hm := validity_uniform_mul_le_one h c7barIndep_valid
  exact Q.le_inv_of_mul_le_one_right (Q.ofNat_pos (by omega)) hm

/-- Non-uniform exact rational check on `K̄_3`: `b = (1/2, 1/3, 1/6)` sums to `1`
and lies in `STAB(K̄_3)°`, whereas `(1/2, 1/3, 1/5)` sums to `31/30 > 1` and fails. -/
def kbar3NonUnifBad : Fin 3 → Q
  | ⟨0, _⟩ => q_1_2
  | ⟨1, _⟩ => q_1_3
  | ⟨2, _⟩ => q_1_5

theorem kbar3_nonunif_bad_refuted :
    ¬ InStabPolar (SimpleGraph.Kbar 3) kbar3NonUnifBad := by
  intro h
  have hs := h (SimpleGraph.allVertices 3) (SimpleGraph.kbar_indep_all 3)
  have hgt : (1 : Q) < weightSum kbar3NonUnifBad (SimpleGraph.allVertices 3) := by decide
  exact Q.not_le_of_lt hgt hs

/-- Lovász-adjacent rational radius `301417 / 1000000` satisfies `3 * c ≤ 1`. -/
def q_c7_lov_hi : Q := Q.mkPos 301417 1000000 (by omega)

theorem c7_lov_hi_mul_3_le_one : q_c7_lov_hi * Q.ofNat 3 ≤ 1 := by decide
theorem c7_lov_hi_valid : InStabPolar SimpleGraph.C7 (fun _ => q_c7_lov_hi) :=
  inStabPolar_const_of_alphaLe alpha_c7_le_three c7_lov_hi_mul_3_le_one

/-- Pure arithmetic check of the `C_7` vs `C̄_7` complement squeeze threshold:
if `1/c_7 ≤ 3317667/1000000` (`< ϑ(C_7)`) and `(1/c_7)*(1/c_7bar) ≥ 7`, then
`1/c_7bar ≥ 7000000/3317667 > 2109916/1000000` (Gate 3 complement squeeze). -/
theorem c7_complement_squeeze_rational
    {phiC7 phiC7bar : Q}
    (hprod : Q.ofNat 7 ≤ phiC7 * phiC7bar)
    (hlt : phiC7 ≤ Q.mkPos 3317667 1000000 (by omega)) :
    Q.mkPos 2109916 1000000 (by omega) < phiC7bar := by
  have hmul : phiC7 * phiC7bar ≤ Q.mkPos 3317667 1000000 (by omega) * phiC7bar :=
    Q.mul_le_mul hlt (Q.le_refl phiC7bar)
  have h7 : Q.ofNat 7 ≤ Q.mkPos 3317667 1000000 (by omega) * phiC7bar :=
    Q.le_trans hprod hmul
  have hcontra : Q.mkPos 3317667 1000000 (by omega) * Q.mkPos 2109916 1000000 (by omega) < Q.ofNat 7 :=
    by decide
  rw [Q.lt_iff_not_le]
  intro hle
  have hupper := Q.mul_le_mul (Q.le_refl (Q.mkPos 3317667 1000000 (by omega))) hle
  exact Q.not_le_of_lt hcontra (Q.le_trans h7 hupper)

/-! ## 7. Axiom Audit -/

#print axioms validity_uniform_mul_le_one
#print axioms validity_uniform_card_le_inv
#print axioms validity_lower_bound_card_le_inv
#print axioms vrana_axiom1_alpha_le_phi
#print axioms vrana_axiom1_witness_le_phi
#print axioms validity_complement_duality
#print axioms inStabPolar_convex
#print axioms inStabPolar_downward
#print axioms kbar_valid_iff
#print axioms kbar_phi_ge_m
#print axioms kbar_optimal_valid
#print axioms kbar_refutes_over_radius
#print axioms kbar_optimal_submult
#print axioms kbar2_refute_51_100
#print axioms kbar3_refute_34_100
#print axioms kbar4_refute_26_100
#print axioms kbar3_nonunif_bad_refuted
#print axioms c5_valid_radius_le_half
#print axioms alpha_c7_le_three
#print axioms c7_optimal_valid_1_3
#print axioms c7_lov_hi_valid
#print axioms c7_valid_radius_le_third
#print axioms c7_valid_phi_ge_three
#print axioms c7_refute_34_100
#print axioms c7bar_valid_radius_le_half
#print axioms c7_complement_squeeze_rational

end VranaValidity
