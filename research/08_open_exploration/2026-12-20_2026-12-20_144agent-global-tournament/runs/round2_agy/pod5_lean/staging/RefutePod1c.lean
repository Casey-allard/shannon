/-!
# `RefutePod1c.lean` — Pure `Init`-Only Formal Refutation of `POD1C-FINITE-POSET-ANSATZ`

Standalone pure `Init`-only Lean 4.32.2 module (zero Mathlib, zero `sorry`,
zero `admit`, zero `native_decide`).

Proves:
1. Exact rational arithmetic for `c = 30685/100000 = 6137/20000` and
   `varthetaC7_lb = 3317667/1000000`:
   - `c * varthetaC7_lb = 20360522379/20000000000` (`= 1.01802611895`),
   - `1018/1000 < c * q` and `1 < c * q` for every rational `q ≥ 3317667/1000000`,
   - sharply, `1 < c * q` for every rational `q > 20000/6137` (`= 1/c`).
2. Exact cubic minimal polynomial `p_vt(t) = t^3 + 7t^2 - 49t + 49` of
   `ϑ(C_7) = 7ρ/(2+ρ)` (where `ρ = 2 cos(π/7)` satisfies `ρ^3 - ρ^2 - 2ρ + 1 = 0`):
   - ring-level algebraic identity over `Int` connecting the two cubics,
   - `p_vt(3317667/1000000) < 0 < p_vt(3317668/1000000)` and `p_vt(20000/6137) < 0`,
   - strict monotonicity of `p_vt` on `[3, ∞)` via exact factorization,
   - hence any rational root `t ≥ 3` of `p_vt` satisfies `3317667/1000000 < t < 3317668/1000000`
     and `1018/1000 < c * t`, `1 < c * t`.
3. Exact rational `7×7` PSD (`LDL^T` Schur-complement) certificate proving
   `b_th := (3317667/7000000) · 1_7 ∈ TH(C_7)` and its zero-padded 8-vertex extension
   `b_ext ∈ TH(compl (Cbar_7 ⊔ K_1))`, using the exact GLS theta-body definition.
4. Explicit finite graphs `C_7`, `Cbar_7`, `Cbar_7 ⊔ K_1`, strong products
   `C_7 ⊠ Cbar_7` and `C_7 ⊠ (Cbar_7 ⊔ K_1)`, kernel-verified:
   - co-homomorphism inclusion `incl : Cbar_7 ≤ Cbar_7 ⊔ K_1`,
   - 7-vertex independent diagonal `diag7` in `C_7 ⊠ Cbar_7`,
   - 7-vertex independent diagonal `diag8` in `C_7 ⊠ (Cbar_7 ⊔ K_1)`,
   - 10-vertex independent set `diag8 ∪ {(0,7), (2,7), (4,7)}` in `C_7 ⊠ (Cbar_7 ⊔ K_1)`.
5. Formal refutation of any global Vrana convex-corner extension of
   `POD1C-FINITE-POSET-ANSATZ` (`c · 1_7 ∈ C(C_7)`) that preserves `TH(compl H) ⊆ C(H)`
   at the 8-vertex graph `H = Cbar_7 ⊔ K_1` (both via contravariance along `incl` and
   directly on `C_7 ⊠ (Cbar_7 ⊔ K_1)`).

Honesty note: this refutes the `TH(compl ·)`-default global disjoint-union extension
of `POD1C-FINITE-POSET-ANSATZ`. It does not by itself rule out hypothetical global
corner families that simultaneously shrink `C(H)` below `TH(compl H)` on every graph
`H` with `Cbar_7 ≤ H` (including `Cbar_7 ⊔ K_1`).
-/

namespace RefutePod1c

/-! ## Section 1: Quotient-free Rational Arithmetic (`Q`) -/

structure Q where
  num : Int
  den : Nat
  den_pos : 0 < den

namespace Q

def zero : Q := ⟨0, 1, by decide⟩
def one : Q := ⟨1, 1, by decide⟩
def ofInt (z : Int) : Q := ⟨z, 1, by decide⟩
def ofNat (n : Nat) : Q := ⟨Int.ofNat n, 1, by decide⟩

def neg (a : Q) : Q := ⟨-a.num, a.den, a.den_pos⟩

def add (a b : Q) : Q :=
  ⟨a.num * Int.ofNat b.den + b.num * Int.ofNat a.den,
   a.den * b.den,
   Nat.mul_pos a.den_pos b.den_pos⟩

def sub (a b : Q) : Q := add a (neg b)

def mul (a b : Q) : Q :=
  ⟨a.num * b.num,
   a.den * b.den,
   Nat.mul_pos a.den_pos b.den_pos⟩

def sq (a : Q) : Q := mul a a
def cube (a : Q) : Q := mul a (mul a a)

def equiv (a b : Q) : Prop :=
  a.num * Int.ofNat b.den = b.num * Int.ofNat a.den

def le (a b : Q) : Prop :=
  a.num * Int.ofNat b.den ≤ b.num * Int.ofNat a.den

def lt (a b : Q) : Prop :=
  a.num * Int.ofNat b.den < b.num * Int.ofNat a.den

instance instDecEquiv (a b : Q) : Decidable (equiv a b) := by
  unfold equiv; infer_instance

instance instDecLe (a b : Q) : Decidable (le a b) := by
  unfold le; infer_instance

instance instDecLt (a b : Q) : Decidable (lt a b) := by
  unfold lt; infer_instance

scoped infix:50 " ≈q " => Q.equiv
scoped infix:50 " ≤q " => Q.le
scoped infix:50 " <q " => Q.lt
scoped infixl:65 " +q " => Q.add
scoped infixl:65 " -q " => Q.sub
scoped infixl:70 " *q " => Q.mul
scoped prefix:75 "-q" => Q.neg

private theorem int_den_pos (a : Q) : (0 : Int) < Int.ofNat a.den :=
  Int.ofNat_lt.mpr a.den_pos

private theorem int_den_ne_zero (a : Q) : Int.ofNat a.den ≠ 0 :=
  Int.ne_of_gt (int_den_pos a)

theorem equiv_refl (a : Q) : a ≈q a := rfl
theorem equiv_symm {a b : Q} (h : a ≈q b) : b ≈q a := Eq.symm h

theorem equiv_trans {a b c : Q} (hab : a ≈q b) (hbc : b ≈q c) : a ≈q c := by
  unfold equiv at *
  have hb : Int.ofNat b.den ≠ 0 := int_den_ne_zero b
  apply Int.eq_of_mul_eq_mul_right hb
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, hab, h3, hbc, h2]

theorem le_refl (a : Q) : a ≤q a := Int.le_refl _
theorem le_of_equiv {a b : Q} (h : a ≈q b) : a ≤q b := Int.le_of_eq h
theorem le_of_lt {a b : Q} (h : a <q b) : a ≤q b := Int.le_of_lt h
theorem lt_irrefl (a : Q) : ¬ (a <q a) := Int.lt_irrefl _

theorem lt_of_lt_of_equiv_right {a b c : Q} (hab : a <q b) (hbc : b ≈q c) : a <q c := by
  unfold lt equiv at *
  apply Int.lt_of_mul_lt_mul_right _ (Int.le_of_lt (int_den_pos b))
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, h2, ← hbc, ← h3]
  exact Int.mul_lt_mul_of_pos_right hab (int_den_pos c)

theorem lt_of_equiv_left_of_lt {a b c : Q} (hab : a ≈q b) (hbc : b <q c) : a <q c := by
  unfold lt equiv at *
  apply Int.lt_of_mul_lt_mul_right _ (Int.le_of_lt (int_den_pos b))
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, hab, h3, h2]
  exact Int.mul_lt_mul_of_pos_right hbc (int_den_pos a)

theorem le_trans {a b c : Q} (hab : a ≤q b) (hbc : b ≤q c) : a ≤q c := by
  unfold le at *
  apply Int.le_of_mul_le_mul_right _ (int_den_pos b)
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, h2]
  exact Int.le_trans
    (Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt (int_den_pos c)))
    (by rw [h3]; exact Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt (int_den_pos a)))

theorem lt_of_lt_of_le {a b c : Q} (hab : a <q b) (hbc : b ≤q c) : a <q c := by
  unfold lt le at *
  apply Int.lt_of_mul_lt_mul_right _ (Int.le_of_lt (int_den_pos b))
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, h2]
  exact Int.lt_of_lt_of_le
    (Int.mul_lt_mul_of_pos_right hab (int_den_pos c))
    (by rw [h3]; exact Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt (int_den_pos a)))

theorem lt_of_le_of_lt {a b c : Q} (hab : a ≤q b) (hbc : b <q c) : a <q c := by
  unfold lt le at *
  apply Int.lt_of_mul_lt_mul_right _ (Int.le_of_lt (int_den_pos b))
  have h1 : a.num * Int.ofNat c.den * Int.ofNat b.den = (a.num * Int.ofNat b.den) * Int.ofNat c.den := by ac_rfl
  have h2 : c.num * Int.ofNat a.den * Int.ofNat b.den = (c.num * Int.ofNat b.den) * Int.ofNat a.den := by ac_rfl
  have h3 : b.num * Int.ofNat a.den * Int.ofNat c.den = (b.num * Int.ofNat c.den) * Int.ofNat a.den := by ac_rfl
  rw [h1, h2]
  exact Int.lt_of_le_of_lt
    (Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt (int_den_pos c)))
    (by rw [h3]; exact Int.mul_lt_mul_of_pos_right hbc (int_den_pos a))

theorem lt_trans {a b c : Q} (hab : a <q b) (hbc : b <q c) : a <q c :=
  lt_of_lt_of_le hab (le_of_lt hbc)

theorem not_le_of_lt {a b : Q} (h : a <q b) : ¬ (b ≤q a) := by
  unfold lt le at *
  intro hba
  exact Int.lt_irrefl _ (Int.lt_of_lt_of_le h hba)

theorem le_of_equiv_left_of_le {a b c : Q} (hab : a ≈q b) (hbc : b ≤q c) : a ≤q c :=
  le_trans (le_of_equiv hab) hbc

theorem le_of_le_of_equiv_right {a b c : Q} (hab : a ≤q b) (hbc : b ≈q c) : a ≤q c :=
  le_trans hab (le_of_equiv hbc)

private theorem nonneg_iff {a : Q} : zero ≤q a ↔ (0 : Int) ≤ a.num := by
  unfold le zero; simp

private theorem pos_iff {a : Q} : zero <q a ↔ (0 : Int) < a.num := by
  unfold lt zero; simp

private theorem int_sq_nonneg (x : Int) : (0 : Int) ≤ x * x := by
  by_cases h : (0 : Int) ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : (0 : Int) ≤ -x := by omega
    have := Int.mul_nonneg hneg hneg
    rwa [Int.neg_mul_neg] at this

theorem add_comm (a b : Q) : (a +q b) ≈q (b +q a) := by
  unfold equiv add; dsimp; grind

theorem mul_comm (a b : Q) : (a *q b) ≈q (b *q a) := by
  unfold equiv mul; dsimp; grind

theorem add_zero (a : Q) : (a +q zero) ≈q a := by
  unfold equiv add zero; dsimp; grind

theorem zero_add (a : Q) : (zero +q a) ≈q a := by
  unfold equiv add zero; dsimp; grind

theorem mul_one (a : Q) : (a *q one) ≈q a := by
  unfold equiv mul one; dsimp; grind

theorem one_mul (a : Q) : (one *q a) ≈q a := by
  unfold equiv mul one; dsimp; grind

theorem mul_zero (a : Q) : (a *q zero) ≈q zero := by
  unfold equiv mul zero; dsimp; grind

theorem zero_mul (a : Q) : (zero *q a) ≈q zero := by
  unfold equiv mul zero; dsimp; grind

theorem add_equiv_congr {a₁ a₂ b₁ b₂ : Q} (ha : a₁ ≈q a₂) (hb : b₁ ≈q b₂) :
    (a₁ +q b₁) ≈q (a₂ +q b₂) := by
  unfold equiv add at *; dsimp at *; grind

theorem mul_equiv_congr {a₁ a₂ b₁ b₂ : Q} (ha : a₁ ≈q a₂) (hb : b₁ ≈q b₂) :
    (a₁ *q b₁) ≈q (a₂ *q b₂) := by
  unfold equiv mul at *; dsimp at *; grind

theorem add_assoc (a b c : Q) : ((a +q b) +q c) ≈q (a +q (b +q c)) := by
  unfold equiv add; dsimp; grind

theorem mul_assoc (a b c : Q) : ((a *q b) *q c) ≈q (a *q (b *q c)) := by
  unfold equiv mul; dsimp; grind

theorem left_distrib (a b c : Q) : (a *q (b +q c)) ≈q ((a *q b) +q (a *q c)) := by
  unfold equiv mul add; dsimp; grind

theorem right_distrib (a b c : Q) : ((a +q b) *q c) ≈q ((a *q c) +q (b *q c)) :=
  equiv_trans (mul_comm (a +q b) c)
    (equiv_trans (left_distrib c a b) (add_equiv_congr (mul_comm c a) (mul_comm c b)))

theorem add_nonneg {a b : Q} (ha : zero ≤q a) (hb : zero ≤q b) : zero ≤q (a +q b) := by
  rw [nonneg_iff] at ha hb ⊢
  unfold add; dsimp
  exact Int.add_nonneg
    (Int.mul_nonneg ha (Int.natCast_nonneg _))
    (Int.mul_nonneg hb (Int.natCast_nonneg _))

theorem mul_nonneg {a b : Q} (ha : zero ≤q a) (hb : zero ≤q b) : zero ≤q (a *q b) := by
  rw [nonneg_iff] at ha hb ⊢
  unfold mul; dsimp
  exact Int.mul_nonneg ha hb

theorem mul_pos {a b : Q} (ha : zero <q a) (hb : zero <q b) : zero <q (a *q b) := by
  rw [pos_iff] at ha hb ⊢
  unfold mul; dsimp
  exact Int.mul_pos ha hb

theorem sq_nonneg (a : Q) : zero ≤q (sq a) := by
  rw [nonneg_iff]
  unfold sq mul; dsimp
  exact int_sq_nonneg a.num

theorem sub_pos_of_lt {a b : Q} (h : a <q b) : zero <q (b -q a) := by
  rw [pos_iff]
  unfold lt sub add neg at *; dsimp at *
  rw [Int.neg_mul]
  exact Int.sub_pos_of_lt h

theorem sub_nonneg_of_le {a b : Q} (h : a ≤q b) : zero ≤q (b -q a) := by
  rw [nonneg_iff]
  unfold le sub add neg at *; dsimp at *
  rw [Int.neg_mul]
  exact Int.sub_nonneg_of_le h

theorem mul_le_mul_of_nonneg_left {a b c : Q} (ha : zero ≤q a) (hbc : b ≤q c) :
    (a *q b) ≤q (a *q c) := by
  rw [nonneg_iff] at ha
  unfold le mul at *; dsimp at *
  have h1 : a.num * b.num * (↑a.den * ↑c.den) = (a.num * ↑a.den) * (b.num * ↑c.den) := by grind
  have h2 : a.num * c.num * (↑a.den * ↑b.den) = (a.num * ↑a.den) * (c.num * ↑b.den) := by grind
  rw [h1, h2]
  exact Int.mul_le_mul_of_nonneg_left hbc (Int.mul_nonneg ha (Int.natCast_nonneg _))

theorem mul_lt_mul_of_pos_left {a b c : Q} (ha : zero <q a) (hbc : b <q c) :
    (a *q b) <q (a *q c) := by
  rw [pos_iff] at ha
  unfold lt mul at *; dsimp at *
  have h1 : a.num * b.num * (↑a.den * ↑c.den) = (a.num * ↑a.den) * (b.num * ↑c.den) := by grind
  have h2 : a.num * c.num * (↑a.den * ↑b.den) = (a.num * ↑a.den) * (c.num * ↑b.den) := by grind
  rw [h1, h2]
  exact Int.mul_lt_mul_of_pos_left hbc (Int.mul_pos ha (Int.ofNat_lt.mpr a.den_pos))

/-- Finite sum `∑_{i : Fin n} f i` in `Q`. -/
def sumFin : (n : Nat) → (Fin n → Q) → Q
  | 0, _ => zero
  | n + 1, f => sumFin n (fun i => f i.castSucc) +q f (Fin.last n)

theorem sumFin_zero_fn : ∀ (k : Nat), sumFin k (fun _ => zero) ≈q zero
  | 0 => equiv_refl zero
  | k + 1 => by
    unfold sumFin
    exact equiv_trans (add_equiv_congr (sumFin_zero_fn k) (equiv_refl zero)) (add_zero zero)

theorem sumFin_nonneg : ∀ (n : Nat) (f : Fin n → Q), (∀ i, zero ≤q f i) → zero ≤q sumFin n f
  | 0, _, _ => le_refl zero
  | n + 1, f, hf =>
    add_nonneg (sumFin_nonneg n (fun i => f i.castSucc) (fun i => hf i.castSucc)) (hf (Fin.last n))

theorem sumFin_equiv_congr : ∀ (n : Nat) (f g : Fin n → Q),
    (∀ i, f i ≈q g i) → sumFin n f ≈q sumFin n g
  | 0, _, _, _ => equiv_refl zero
  | n + 1, f, g, hfg =>
    add_equiv_congr
      (sumFin_equiv_congr n (fun i => f i.castSucc) (fun i => g i.castSucc) (fun i => hfg i.castSucc))
      (hfg (Fin.last n))

theorem sumFin_add : ∀ (n : Nat) (f g : Fin n → Q),
    sumFin n (fun i => f i +q g i) ≈q (sumFin n f +q sumFin n g)
  | 0, _, _ => equiv_symm (add_zero zero)
  | n + 1, f, g => by
    unfold sumFin
    have ih := sumFin_add n (fun i => f i.castSucc) (fun i => g i.castSucc)
    have h1 := add_equiv_congr ih (equiv_refl (f (Fin.last n) +q g (Fin.last n)))
    have swap : ∀ a b c d : Q, ((a +q b) +q (c +q d)) ≈q ((a +q c) +q (b +q d)) := by
      intro a b c d
      refine equiv_trans (add_assoc a b (c +q d)) ?_
      refine equiv_trans (add_equiv_congr (equiv_refl a) (equiv_symm (add_assoc b c d))) ?_
      refine equiv_trans (add_equiv_congr (equiv_refl a) (add_equiv_congr (add_comm b c) (equiv_refl d))) ?_
      refine equiv_trans (add_equiv_congr (equiv_refl a) (add_assoc c b d)) ?_
      exact equiv_symm (add_assoc a c (b +q d))
    exact equiv_trans h1 (swap _ _ _ _)

theorem sumFin_mul_left : ∀ (n : Nat) (a : Q) (f : Fin n → Q),
    (a *q sumFin n f) ≈q sumFin n (fun i => a *q f i)
  | 0, a, _ => mul_zero a
  | n + 1, a, f => by
    unfold sumFin
    refine equiv_trans (left_distrib a _ _) ?_
    exact add_equiv_congr (sumFin_mul_left n a (fun i => f i.castSucc)) (equiv_refl _)

theorem sumFin_mul_right : ∀ (n : Nat) (f : Fin n → Q) (a : Q),
    (sumFin n f *q a) ≈q sumFin n (fun i => f i *q a)
  | 0, _, a => zero_mul a
  | n + 1, f, a => by
    unfold sumFin
    refine equiv_trans (right_distrib _ _ a) ?_
    exact add_equiv_congr (sumFin_mul_right n (fun i => f i.castSucc) a) (equiv_refl _)

theorem sumFin_swap : ∀ (m n : Nat) (f : Fin m → Fin n → Q),
    sumFin m (fun i => sumFin n (fun j => f i j)) ≈q
    sumFin n (fun j => sumFin m (fun i => f i j))
  | 0, n, _ => equiv_symm (sumFin_zero_fn n)
  | m + 1, n, f => by
    have ih := sumFin_swap m n (fun i j => f i.castSucc j)
    have hstep := equiv_trans (add_equiv_congr ih (equiv_refl (sumFin n (fun j => f (Fin.last m) j))))
      (equiv_symm (sumFin_add n (fun j => sumFin m (fun i => f i.castSucc j)) (fun j => f (Fin.last m) j)))
    exact hstep

theorem sumFin_const (n : Nat) (a : Q) : sumFin n (fun _ => a) ≈q (ofNat n *q a) := by
  induction n with
  | zero => exact equiv_symm (zero_mul a)
  | succ n ih =>
    unfold sumFin
    refine equiv_trans (add_equiv_congr ih (equiv_refl a)) ?_
    unfold equiv ofNat add mul; dsimp; grind

/-- Exact Schur-complement quadratic form identity:
    `t² + 2 t (b · v) + vᵀ X v ≈ (t + b · v)² + vᵀ (X - b bᵀ) v`. -/
theorem schur_identity (n : Nat) (t : Q) (b v : Fin n → Q) (X : Fin n → Fin n → Q) :
    let bv := sumFin n (fun i => b i *q v i)
    let vXv := sumFin n (fun i => sumFin n (fun j => X i j *q (v i *q v j)))
    let vSv := sumFin n (fun i => sumFin n (fun j => (X i j -q (b i *q b j)) *q (v i *q v j)))
    (sq t +q (ofNat 2 *q (t *q bv)) +q vXv) ≈q (sq (t +q bv) +q vSv) := by
  intro bv vXv vSv
  have hsq : sq (t +q bv) ≈q (sq t +q (ofNat 2 *q (t *q bv)) +q sq bv) := by
    unfold equiv sq add mul ofNat; dsimp; grind
  have hbv2 : sumFin n (fun i => sumFin n (fun j => (b i *q b j) *q (v i *q v j))) ≈q sq bv := by
    unfold sq
    have h1 : ∀ i j : Fin n, (b i *q b j) *q (v i *q v j) ≈q (b i *q v i) *q (b j *q v j) := by
      intro i j; unfold equiv mul; dsimp; grind
    refine equiv_trans
      (sumFin_equiv_congr n _ _ (fun i => sumFin_equiv_congr n _ _ (fun j => h1 i j))) ?_
    refine equiv_trans
      (sumFin_equiv_congr n _ _ (fun i => equiv_symm (sumFin_mul_left n (b i *q v i) (fun j => b j *q v j)))) ?_
    exact equiv_symm (sumFin_mul_right n (fun i => b i *q v i) bv)
  have hadd_sub : ∀ x y : Q, (y +q (x -q y)) ≈q x := by
    intro x y; unfold equiv sub add neg; dsimp; grind
  have hsplit : (sq bv +q vSv) ≈q vXv := by
    have hterm : ∀ i j : Fin n,
        ((b i *q b j) *q (v i *q v j) +q (X i j -q (b i *q b j)) *q (v i *q v j)) ≈q
        (X i j *q (v i *q v j)) := by
      intro i j
      refine equiv_trans (equiv_symm (right_distrib _ _ _)) ?_
      exact mul_equiv_congr (hadd_sub (X i j) (b i *q b j)) (equiv_refl _)
    refine equiv_trans (add_equiv_congr (equiv_symm hbv2) (equiv_refl vSv)) ?_
    refine equiv_trans (equiv_symm (sumFin_add n _ _)) ?_
    refine sumFin_equiv_congr n _ _ (fun i => ?_)
    refine equiv_trans (equiv_symm (sumFin_add n _ _)) ?_
    exact sumFin_equiv_congr n _ _ (fun j => hterm i j)
  refine equiv_symm ?_
  refine equiv_trans (add_equiv_congr hsq (equiv_refl vSv)) ?_
  refine equiv_trans (add_assoc _ (sq bv) vSv) ?_
  exact add_equiv_congr (equiv_refl _) hsplit

end Q

open scoped Q

/-! ## Section 2: `POD1C` Constants and Exact Arithmetic Refutation -/

def c_pod1c : Q := ⟨30685, 100000, by decide⟩
def c_pod1c_red : Q := ⟨6137, 20000, by decide⟩
def c_pod1c_inv : Q := ⟨20000, 6137, by decide⟩

def varthetaC7_lb : Q := ⟨3317667, 1000000, by decide⟩
def varthetaC7_ub : Q := ⟨3317668, 1000000, by decide⟩
def rat_1018 : Q := ⟨1018, 1000, by decide⟩
def exact_prod_rat : Q := ⟨20360522379, 20000000000, by decide⟩

theorem c_pod1c_pos : Q.zero <q c_pod1c := by decide
theorem c_pod1c_eq_red : c_pod1c ≈q c_pod1c_red := by decide
theorem c_pod1c_mul_inv : (c_pod1c *q c_pod1c_inv) ≈q Q.one := by decide
theorem exact_prod_eq : (c_pod1c *q varthetaC7_lb) ≈q exact_prod_rat := by decide
theorem exact_prod_gt_1018 : rat_1018 <q exact_prod_rat := by decide
theorem exact_prod_gt_one : Q.one <q exact_prod_rat := by decide

theorem prod_gt_1018 : rat_1018 <q (c_pod1c *q varthetaC7_lb) :=
  Q.lt_of_lt_of_equiv_right exact_prod_gt_1018 (Q.equiv_symm exact_prod_eq)

theorem prod_gt_one : Q.one <q (c_pod1c *q varthetaC7_lb) :=
  Q.lt_of_lt_of_equiv_right exact_prod_gt_one (Q.equiv_symm exact_prod_eq)

theorem any_ge_lb_gt_1018 {q : Q} (hq : varthetaC7_lb ≤q q) :
    rat_1018 <q (c_pod1c *q q) :=
  Q.lt_of_lt_of_le prod_gt_1018 (Q.mul_le_mul_of_nonneg_left (Q.le_of_lt c_pod1c_pos) hq)

theorem any_ge_lb_gt_one {q : Q} (hq : varthetaC7_lb ≤q q) :
    Q.one <q (c_pod1c *q q) :=
  Q.lt_of_lt_of_le prod_gt_one (Q.mul_le_mul_of_nonneg_left (Q.le_of_lt c_pod1c_pos) hq)

theorem any_gt_lb_gt_one {q : Q} (hq : varthetaC7_lb <q q) :
    Q.one <q (c_pod1c *q q) :=
  any_ge_lb_gt_one (Q.le_of_lt hq)

theorem sharp_threshold_gt_one {q : Q} (hq : c_pod1c_inv <q q) :
    Q.one <q (c_pod1c *q q) :=
  Q.lt_of_equiv_left_of_lt (Q.equiv_symm c_pod1c_mul_inv)
    (Q.mul_lt_mul_of_pos_left c_pod1c_pos hq)

/-! ## Section 3: Exact Cubic Minimal Polynomial of `ϑ(C₇)` -/

/-- Minimal polynomial `p_vt(t) = t^3 + 7t^2 - 49t + 49` of `ϑ(C₇) = 7ρ/(2+ρ)`. -/
def p_vt (t : Q) : Q :=
  Q.cube t +q (Q.ofInt 7 *q Q.sq t) +q (Q.ofInt (-49) *q t) +q Q.ofInt 49

/-- Ring-level algebraic identity over `Int`: clearing denominators of `t = 7ρ/(2+ρ)`
    in `t^3 + 7t^2 - 49t + 49` yields `392 * (ρ^3 - ρ^2 - 2ρ + 1)`. -/
theorem minpoly_from_rho_int (r : Int) :
    (7 * r) ^ 3 + 7 * (7 * r) ^ 2 * (2 + r) - 49 * (7 * r) * (2 + r) ^ 2 + 49 * (2 + r) ^ 3 =
    392 * (r ^ 3 - r ^ 2 - 2 * r + 1) := by
  grind

theorem p_vt_lb_neg : p_vt varthetaC7_lb <q Q.zero := by decide
theorem p_vt_ub_pos : Q.zero <q p_vt varthetaC7_ub := by decide
theorem p_vt_inv_c_neg : p_vt c_pod1c_inv <q Q.zero := by decide

/-- Over `Int`, the exact polynomial factorization of `p_vt(t₂) - p_vt(t₁)` around `t = 3`. -/
private theorem p_vt_diff_int (a b d₁ d₂ : Int) :
    let u₁ := a - 3 * d₁
    let u₂ := b - 3 * d₂
    (b ^ 3 * d₁ ^ 3 + 7 * b ^ 2 * d₁ ^ 3 * d₂ - 49 * b * d₁ ^ 3 * d₂ ^ 2 + 49 * d₁ ^ 3 * d₂ ^ 3) -
    (a ^ 3 * d₂ ^ 3 + 7 * a ^ 2 * d₁ * d₂ ^ 3 - 49 * a * d₁ ^ 2 * d₂ ^ 3 + 49 * d₁ ^ 3 * d₂ ^ 3) =
    (b * d₁ - a * d₂) * (u₂ ^ 2 * d₁ ^ 2 + u₂ * u₁ * d₁ * d₂ + u₁ ^ 2 * d₂ ^ 2 +
      16 * u₂ * d₁ ^ 2 * d₂ + 16 * u₁ * d₁ * d₂ ^ 2 + 20 * d₁ ^ 2 * d₂ ^ 2) := by
  intro u₁ u₂; dsimp only [u₁, u₂]; grind

theorem p_vt_strictMono_ge3 {t₁ t₂ : Q} (h1 : Q.ofInt 3 ≤q t₁) (hlt : t₁ <q t₂) :
    p_vt t₁ <q p_vt t₂ := by
  have h2 : Q.ofInt 3 ≤q t₂ := Q.le_trans h1 (Q.le_of_lt hlt)
  have hd1 : (0 : Int) < Int.ofNat t₁.den := Int.ofNat_lt.mpr t₁.den_pos
  have hd2 : (0 : Int) < Int.ofNat t₂.den := Int.ofNat_lt.mpr t₂.den_pos
  have hid := p_vt_diff_int t₁.num t₂.num (Int.ofNat t₁.den) (Int.ofNat t₂.den)
  have hdiff_pos :
      (0 : Int) < (t₂.num * Int.ofNat t₁.den - t₁.num * Int.ofNat t₂.den) *
      ((t₂.num - 3 * Int.ofNat t₂.den) ^ 2 * Int.ofNat t₁.den ^ 2 +
       (t₂.num - 3 * Int.ofNat t₂.den) * (t₁.num - 3 * Int.ofNat t₁.den) * Int.ofNat t₁.den * Int.ofNat t₂.den +
       (t₁.num - 3 * Int.ofNat t₁.den) ^ 2 * Int.ofNat t₂.den ^ 2 +
       16 * (t₂.num - 3 * Int.ofNat t₂.den) * Int.ofNat t₁.den ^ 2 * Int.ofNat t₂.den +
       16 * (t₁.num - 3 * Int.ofNat t₁.den) * Int.ofNat t₁.den * Int.ofNat t₂.den ^ 2 +
       20 * Int.ofNat t₁.den ^ 2 * Int.ofNat t₂.den ^ 2) := by
    have hdt : 0 < t₂.num * Int.ofNat t₁.den - t₁.num * Int.ofNat t₂.den := by
      unfold Q.lt at hlt; omega
    have hu1 : 0 ≤ t₁.num - 3 * Int.ofNat t₁.den := by
      unfold Q.le Q.ofInt at h1; dsimp at h1
      have : 3 * Int.ofNat t₁.den ≤ t₁.num := by
        simpa [Int.mul_one] using h1
      omega
    have hu2 : 0 ≤ t₂.num - 3 * Int.ofNat t₂.den := by
      unfold Q.le Q.ofInt at h2; dsimp at h2
      have : 3 * Int.ofNat t₂.den ≤ t₂.num := by
        simpa [Int.mul_one] using h2
      omega
    have hpow2 : ∀ x : Int, x ^ 2 = x * x := fun x => by simp [Int.pow_succ]
    simp only [hpow2]
    apply Int.mul_pos hdt
    have ht1 : 0 ≤ (t₂.num - 3 * Int.ofNat t₂.den) * (t₂.num - 3 * Int.ofNat t₂.den) * (Int.ofNat t₁.den * Int.ofNat t₁.den) :=
      Int.mul_nonneg (Q.int_sq_nonneg _) (Q.int_sq_nonneg _)
    have ht2 : 0 ≤ (t₂.num - 3 * Int.ofNat t₂.den) * (t₁.num - 3 * Int.ofNat t₁.den) * Int.ofNat t₁.den * Int.ofNat t₂.den :=
      Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg hu2 hu1) (Int.le_of_lt hd1)) (Int.le_of_lt hd2)
    have ht3 : 0 ≤ (t₁.num - 3 * Int.ofNat t₁.den) * (t₁.num - 3 * Int.ofNat t₁.den) * (Int.ofNat t₂.den * Int.ofNat t₂.den) :=
      Int.mul_nonneg (Q.int_sq_nonneg _) (Q.int_sq_nonneg _)
    have ht4 : 0 ≤ 16 * (t₂.num - 3 * Int.ofNat t₂.den) * (Int.ofNat t₁.den * Int.ofNat t₁.den) * Int.ofNat t₂.den :=
      Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (by decide) hu2) (Q.int_sq_nonneg _)) (Int.le_of_lt hd2)
    have ht5 : 0 ≤ 16 * (t₁.num - 3 * Int.ofNat t₁.den) * Int.ofNat t₁.den * (Int.ofNat t₂.den * Int.ofNat t₂.den) :=
      Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (by decide) hu1) (Int.le_of_lt hd1)) (Q.int_sq_nonneg _)
    have ht6 : 0 < 20 * (Int.ofNat t₁.den * Int.ofNat t₁.den) * (Int.ofNat t₂.den * Int.ofNat t₂.den) :=
      Int.mul_pos (Int.mul_pos (by decide) (Int.mul_pos hd1 hd1)) (Int.mul_pos hd2 hd2)
    omega
  rw [← hid] at hdiff_pos
  have hp_eq : ∀ t : Q,
      (p_vt t).num * Int.ofNat (t.den * t.den * t.den) =
      (t.num ^ 3 + 7 * t.num ^ 2 * Int.ofNat t.den -
       49 * t.num * Int.ofNat t.den ^ 2 + 49 * Int.ofNat t.den ^ 3) * Int.ofNat (p_vt t).den := by
    intro t; unfold p_vt Q.cube Q.sq Q.add Q.mul Q.ofInt; dsimp; grind
  unfold Q.lt
  have hden1 : (0 : Int) < Int.ofNat (t₁.den * t₁.den * t₁.den) :=
    Int.ofNat_lt.mpr (Nat.mul_pos (Nat.mul_pos t₁.den_pos t₁.den_pos) t₁.den_pos)
  have hden2 : (0 : Int) < Int.ofNat (t₂.den * t₂.den * t₂.den) :=
    Int.ofNat_lt.mpr (Nat.mul_pos (Nat.mul_pos t₂.den_pos t₂.den_pos) t₂.den_pos)
  apply Int.lt_of_mul_lt_mul_right _ (Int.le_of_lt (Int.mul_pos hden1 hden2))
  have hlhs :
      (p_vt t₁).num * Int.ofNat (p_vt t₂).den *
        (Int.ofNat (t₁.den * t₁.den * t₁.den) * Int.ofNat (t₂.den * t₂.den * t₂.den)) =
      (t₁.num ^ 3 * Int.ofNat t₂.den ^ 3 +
       7 * t₁.num ^ 2 * Int.ofNat t₁.den * Int.ofNat t₂.den ^ 3 -
       49 * t₁.num * Int.ofNat t₁.den ^ 2 * Int.ofNat t₂.den ^ 3 +
       49 * Int.ofNat t₁.den ^ 3 * Int.ofNat t₂.den ^ 3) *
      (Int.ofNat (p_vt t₁).den * Int.ofNat (p_vt t₂).den) := by
    have h1 := hp_eq t₁; grind
  have hrhs :
      (p_vt t₂).num * Int.ofNat (p_vt t₁).den *
        (Int.ofNat (t₁.den * t₁.den * t₁.den) * Int.ofNat (t₂.den * t₂.den * t₂.den)) =
      (t₂.num ^ 3 * Int.ofNat t₁.den ^ 3 +
       7 * t₂.num ^ 2 * Int.ofNat t₁.den ^ 3 * Int.ofNat t₂.den -
       49 * t₂.num * Int.ofNat t₁.den ^ 3 * Int.ofNat t₂.den ^ 2 +
       49 * Int.ofNat t₁.den ^ 3 * Int.ofNat t₂.den ^ 3) *
      (Int.ofNat (p_vt t₁).den * Int.ofNat (p_vt t₂).den) := by
    have h2 := hp_eq t₂; grind
  rw [hlhs, hrhs]
  have hp_den : (0 : Int) < Int.ofNat (p_vt t₁).den * Int.ofNat (p_vt t₂).den :=
    Int.mul_pos (Int.ofNat_lt.mpr (p_vt t₁).den_pos) (Int.ofNat_lt.mpr (p_vt t₂).den_pos)
  exact Int.mul_lt_mul_of_pos_right (by omega) hp_den

theorem root_gt_lb {t : Q} (h3 : Q.ofInt 3 ≤q t) (hroot : p_vt t ≈q Q.zero) :
    varthetaC7_lb <q t := by
  by_cases h : varthetaC7_lb <q t
  · exact h
  · have hle : t ≤q varthetaC7_lb := by unfold Q.lt Q.le at *; omega
    have hp_le : p_vt t ≤q p_vt varthetaC7_lb := by
      by_cases hlt : t <q varthetaC7_lb
      · exact Q.le_of_lt (p_vt_strictMono_ge3 h3 hlt)
      · have heq : t ≈q varthetaC7_lb := by unfold Q.lt Q.le Q.equiv at *; omega
        have hp_eq : p_vt t ≈q p_vt varthetaC7_lb := by
          unfold p_vt
          exact Q.add_equiv_congr
            (Q.add_equiv_congr
              (Q.add_equiv_congr
                (Q.mul_equiv_congr heq (Q.mul_equiv_congr heq heq))
                (Q.mul_equiv_congr (Q.equiv_refl _) (Q.mul_equiv_congr heq heq)))
              (Q.mul_equiv_congr (Q.equiv_refl _) heq))
            (Q.equiv_refl _)
        exact Q.le_of_equiv hp_eq
    have hcontra : Q.zero <q Q.zero :=
      Q.lt_of_equiv_left_of_lt (Q.equiv_symm hroot) (Q.lt_of_le_of_lt hp_le p_vt_lb_neg)
    exact False.elim (Q.lt_irrefl Q.zero hcontra)

theorem root_lt_ub {t : Q} (hroot : p_vt t ≈q Q.zero) :
    t <q varthetaC7_ub := by
  by_cases h : t <q varthetaC7_ub
  · exact h
  · have hge : varthetaC7_ub ≤q t := by unfold Q.lt Q.le at *; omega
    have hp_ge : p_vt varthetaC7_ub ≤q p_vt t := by
      by_cases hlt : varthetaC7_ub <q t
      · exact Q.le_of_lt (p_vt_strictMono_ge3 (by decide) hlt)
      · have heq : varthetaC7_ub ≈q t := by unfold Q.lt Q.le Q.equiv at *; omega
        have hp_eq : p_vt varthetaC7_ub ≈q p_vt t := by
          unfold p_vt
          exact Q.add_equiv_congr
            (Q.add_equiv_congr
              (Q.add_equiv_congr
                (Q.mul_equiv_congr heq (Q.mul_equiv_congr heq heq))
                (Q.mul_equiv_congr (Q.equiv_refl _) (Q.mul_equiv_congr heq heq)))
              (Q.mul_equiv_congr (Q.equiv_refl _) heq))
            (Q.equiv_refl _)
        exact Q.le_of_equiv hp_eq
    have hcontra : Q.zero <q Q.zero :=
      Q.lt_of_lt_of_equiv_right (Q.lt_of_lt_of_le p_vt_ub_pos hp_ge) hroot
    exact False.elim (Q.lt_irrefl Q.zero hcontra)

theorem root_prod_gt_1018 {t : Q} (h3 : Q.ofInt 3 ≤q t) (hroot : p_vt t ≈q Q.zero) :
    rat_1018 <q (c_pod1c *q t) :=
  any_ge_lb_gt_1018 (Q.le_of_lt (root_gt_lb h3 hroot))

theorem root_prod_gt_one {t : Q} (h3 : Q.ofInt 3 ≤q t) (hroot : p_vt t ≈q Q.zero) :
    Q.one <q (c_pod1c *q t) :=
  any_gt_lb_gt_one (root_gt_lb h3 hroot)

/-! ## Section 4: Finite Graphs, `Cbar₇ ⊔ K₁`, Co-homomorphisms, and Independent Sets -/

structure SimpleGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  symm : ∀ i j, adj i j = adj j i
  loopless : ∀ i, adj i i = false

def compl {n : Nat} (G : SimpleGraph n) : SimpleGraph n where
  adj i j := decide (i ≠ j) && !(G.adj i j)
  symm i j := by
    by_cases h : i = j
    · subst h; simp
    · have hji : j ≠ i := fun heq => h (Eq.symm heq)
      simp [h, hji, G.symm i j]
  loopless i := by simp

def fstIdx {m n : Nat} (p : Fin (m * n)) : Fin m :=
  ⟨p.val / n, Nat.div_lt_of_lt_mul (Nat.mul_comm m n ▸ p.isLt)⟩

def sndIdx {m n : Nat} (p : Fin (m * n)) : Fin n :=
  ⟨p.val % n, Nat.mod_lt p.val (Nat.pos_of_ne_zero (fun h0 => by subst h0; exact Nat.not_lt_zero _ p.isLt))⟩

def strongProd {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) : SimpleGraph (m * n) where
  adj p q :=
    decide (p ≠ q) &&
    (decide (fstIdx p = fstIdx q) || G.adj (fstIdx p) (fstIdx q)) &&
    (decide (sndIdx p = sndIdx q) || H.adj (sndIdx p) (sndIdx q))
  symm p q := by
    by_cases hpq : p = q
    · subst hpq; simp
    · have hqp : q ≠ p := fun h => hpq (Eq.symm h)
      have hne1 : decide (p ≠ q) = true := decide_eq_true hpq
      have hne2 : decide (q ≠ p) = true := decide_eq_true hqp
      have hequ : decide (fstIdx p = fstIdx q) = decide (fstIdx q = fstIdx p) := by
        by_cases h : fstIdx p = fstIdx q
        · simp [h]
        · have h' : fstIdx q ≠ fstIdx p := fun he => h (Eq.symm he); simp [h, h']
      have heqv : decide (sndIdx p = sndIdx q) = decide (sndIdx q = sndIdx p) := by
        by_cases h : sndIdx p = sndIdx q
        · simp [h]
        · have h' : sndIdx q ≠ sndIdx p := fun he => h (Eq.symm he); simp [h, h']
      rw [hne1, hne2, hequ, heqv, G.symm, H.symm]
  loopless p := by simp

def pairIdx {m n : Nat} (u : Fin m) (v : Fin n) : Fin (m * n) :=
  ⟨u.val * n + v.val, by
    have h1 : u.val + 1 ≤ m := u.isLt
    calc u.val * n + v.val
        < u.val * n + n := Nat.add_lt_add_left v.isLt _
      _ = (u.val + 1) * n := by rw [Nat.succ_mul]
      _ ≤ m * n := Nat.mul_le_mul_right n h1⟩

theorem pairIdx_div {m n : Nat} (u : Fin m) (v : Fin n) :
    (pairIdx u v).val / n = u.val := by
  unfold pairIdx; dsimp
  have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le _) v.isLt
  rw [Nat.mul_comm u.val n, Nat.mul_add_div hn, Nat.div_eq_of_lt v.isLt, Nat.add_zero]

theorem pairIdx_mod {m n : Nat} (u : Fin m) (v : Fin n) :
    (pairIdx u v).val % n = v.val := by
  unfold pairIdx; dsimp
  rw [Nat.mul_comm u.val n, Nat.mul_add_mod, Nat.mod_eq_of_lt v.isLt]

theorem pairIdx_inj {m n : Nat} {u1 u2 : Fin m} {v1 v2 : Fin n}
    (h : pairIdx u1 v1 = pairIdx u2 v2) : u1 = u2 ∧ v1 = v2 := by
  have hd : (pairIdx u1 v1).val / n = (pairIdx u2 v2).val / n := congrArg (fun p => p.val / n) h
  have hm : (pairIdx u1 v1).val % n = (pairIdx u2 v2).val % n := congrArg (fun p => p.val % n) h
  rw [pairIdx_div, pairIdx_div] at hd
  rw [pairIdx_mod, pairIdx_mod] at hm
  exact ⟨Fin.ext hd, Fin.ext hm⟩

theorem strongProd_adj_pairIdx {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n)
    (u1 u2 : Fin m) (v1 v2 : Fin n) :
    (strongProd G H).adj (pairIdx u1 v1) (pairIdx u2 v2) =
    (decide (pairIdx u1 v1 ≠ pairIdx u2 v2) &&
     (decide (u1 = u2) || G.adj u1 u2) &&
     (decide (v1 = v2) || H.adj v1 v2)) := by
  unfold strongProd; dsimp
  have hu1 : fstIdx (pairIdx u1 v1) = u1 := Fin.ext (pairIdx_div u1 v1)
  have hu2 : fstIdx (pairIdx u2 v2) = u2 := Fin.ext (pairIdx_div u2 v2)
  have hv1 : sndIdx (pairIdx u1 v1) = v1 := Fin.ext (pairIdx_mod u1 v1)
  have hv2 : sndIdx (pairIdx u2 v2) = v2 := Fin.ext (pairIdx_mod u2 v2)
  rw [hu1, hu2, hv1, hv2]

def C7 : SimpleGraph 7 where
  adj i j :=
    let d := (i.val + 7 - j.val) % 7
    decide (d = 1 ∨ d = 6)
  symm := by
    intro i j
    have hi := i.isLt; have hj := j.isLt
    change decide ((i.val + 7 - j.val) % 7 = 1 ∨ (i.val + 7 - j.val) % 7 = 6) =
           decide ((j.val + 7 - i.val) % 7 = 1 ∨ (j.val + 7 - i.val) % 7 = 6)
    by_cases h1 : (i.val + 7 - j.val) % 7 = 1 ∨ (i.val + 7 - j.val) % 7 = 6
    · have h2 : (j.val + 7 - i.val) % 7 = 1 ∨ (j.val + 7 - i.val) % 7 = 6 := by omega
      simp [h1, h2]
    · have h2 : ¬ ((j.val + 7 - i.val) % 7 = 1 ∨ (j.val + 7 - i.val) % 7 = 6) := by omega
      simp [h1, h2]
  loopless := by
    intro i
    change decide ((i.val + 7 - i.val) % 7 = 1 ∨ (i.val + 7 - i.val) % 7 = 6) = false
    simp

def Cbar7 : SimpleGraph 7 := compl C7

def Cbar7_disj_K1 : SimpleGraph 8 where
  adj i j :=
    if h1 : i.val < 7 then
      if h2 : j.val < 7 then Cbar7.adj ⟨i.val, h1⟩ ⟨j.val, h2⟩
      else false
    else false
  symm := by
    intro i j
    split <;> split <;> simp_all [Cbar7.symm]
  loopless := by
    intro i
    split <;> simp_all [Cbar7.loopless]

def incl_Cbar7 (i : Fin 7) : Fin 8 := ⟨i.val, Nat.lt_trans i.isLt (by decide)⟩

/-- Co-homomorphism `G ≤ H` (equivalently, homomorphism `compl G → compl H`). -/
def IsCohom {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) : Prop :=
  ∀ u v : Fin m, u ≠ v → G.adj u v = false → f u ≠ f v ∧ H.adj (f u) (f v) = false

theorem incl_isCohom : IsCohom Cbar7 Cbar7_disj_K1 incl_Cbar7 := by
  intro u v huv hadj
  constructor
  · intro heq; apply huv; exact Fin.ext (congrArg (fun x : Fin 8 => x.val) heq)
  · unfold Cbar7_disj_K1 incl_Cbar7; dsimp
    simp [u.isLt, v.isLt, hadj]

def IsIndepSet {n : Nat} (G : SimpleGraph n) {k : Nat} (S : Fin k → Fin n) : Prop :=
  (∀ a b : Fin k, a ≠ b → S a ≠ S b) ∧ (∀ a b : Fin k, G.adj (S a) (S b) = false)

def diag7 (k : Fin 7) : Fin (7 * 7) := pairIdx k k
def diag8 (k : Fin 7) : Fin (7 * 8) := pairIdx k (incl_Cbar7 k)

def set10_u : Fin 10 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨1, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨3, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨5, by decide⟩
  | ⟨6, _⟩ => ⟨6, by decide⟩
  | ⟨7, _⟩ => ⟨0, by decide⟩
  | ⟨8, _⟩ => ⟨2, by decide⟩
  | ⟨9, _⟩ => ⟨4, by decide⟩

def set10_v : Fin 10 → Fin 8
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨1, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨3, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨5, by decide⟩
  | ⟨6, _⟩ => ⟨6, by decide⟩
  | ⟨7, _⟩ => ⟨7, by decide⟩
  | ⟨8, _⟩ => ⟨7, by decide⟩
  | ⟨9, _⟩ => ⟨7, by decide⟩

def set10 (k : Fin 10) : Fin (7 * 8) := pairIdx (set10_u k) (set10_v k)

theorem diag7_isIndep : IsIndepSet (strongProd C7 Cbar7) diag7 := by
  constructor
  · intro a b hab heq
    exact hab (pairIdx_inj heq).1
  · intro a b
    unfold diag7
    rw [strongProd_adj_pairIdx]
    by_cases hab : a = b
    · subst hab; simp
    · have hC : ((decide (a = b) || C7.adj a b) && (decide (a = b) || Cbar7.adj a b)) = false := by
        unfold Cbar7 compl; dsimp
        cases C7.adj a b <;> simp [hab]
      rw [Bool.and_assoc, hC, Bool.and_false]

theorem diag8_isIndep : IsIndepSet (strongProd C7 Cbar7_disj_K1) diag8 := by
  constructor
  · intro a b hab heq
    exact hab (pairIdx_inj heq).1
  · intro a b
    unfold diag8
    rw [strongProd_adj_pairIdx]
    by_cases hab : a = b
    · subst hab; simp
    · have hne_val : a.val ≠ b.val := fun heq => hab (Fin.ext heq)
      have hC : ((decide (a = b) || C7.adj a b) &&
                 (decide (incl_Cbar7 a = incl_Cbar7 b) || Cbar7_disj_K1.adj (incl_Cbar7 a) (incl_Cbar7 b))) = false := by
        unfold Cbar7_disj_K1 incl_Cbar7 Cbar7 compl; dsimp
        cases C7.adj a b <;> simp [a.isLt, b.isLt, hab, hne_val]
      rw [Bool.and_assoc, hC, Bool.and_false]

private theorem set10_pair_indep :
    ∀ a b : Fin 10, a ≠ b →
    ((decide (set10_u a = set10_u b) || C7.adj (set10_u a) (set10_u b)) &&
     (decide (set10_v a = set10_v b) || Cbar7_disj_K1.adj (set10_v a) (set10_v b))) = false := by
  decide

private theorem set10_inj_bool :
    ∀ a b : Fin 10, a ≠ b → (set10_u a ≠ set10_u b ∨ set10_v a ≠ set10_v b) := by
  decide

theorem set10_isIndep : IsIndepSet (strongProd C7 Cbar7_disj_K1) set10 := by
  constructor
  · intro a b hab heq
    have ⟨hu, hv⟩ := pairIdx_inj heq
    rcases set10_inj_bool a b hab with h | h
    · exact h hu
    · exact h hv
  · intro a b
    unfold set10
    rw [strongProd_adj_pairIdx]
    by_cases hab : a = b
    · subst hab; simp
    · rw [Bool.and_assoc, set10_pair_indep a b hab, Bool.and_false]

/-! ## Section 5: Exact Rational `7×7` PSD Certificate for `b_th ∈ TH(C₇)` -/

/-- Exact rational GLS theta body `TH(G)`. -/
def InTH {n : Nat} (G : SimpleGraph n) (b : Fin n → Q) : Prop :=
  (∀ i : Fin n, Q.zero ≤q b i) ∧
  ∃ X : Fin n → Fin n → Q,
    (∀ i j : Fin n, X i j ≈q X j i) ∧
    (∀ i : Fin n, X i i ≈q b i) ∧
    (∀ i j : Fin n, G.adj i j = true → X i j ≈q Q.zero) ∧
    (∀ (t : Q) (v : Fin n → Q),
      Q.zero ≤q (Q.sq t +q (Q.ofNat 2 *q (t *q Q.sumFin n (fun i => b i *q v i))) +q
                 Q.sumFin n (fun i => Q.sumFin n (fun j => X i j *q (v i *q v j)))))

def e2_cert : Q := ⟨501211, 625000, by decide⟩
def e3_cert : Q := ⟨3568959, 10000000, by decide⟩
def b_val : Q := ⟨3317667, 7000000, by decide⟩

def b_th (_ : Fin 7) : Q := b_val

def b_ext (v : Fin 8) : Q := if v.val < 7 then b_val else Q.zero

theorem b_ext_comp_incl (i : Fin 7) : b_ext (incl_Cbar7 i) = b_th i := by
  simp [b_ext, incl_Cbar7, b_th, i.isLt]

theorem row_sum_M_eq_lb :
    (Q.one +q (Q.ofNat 2 *q e2_cert) +q (Q.ofNat 2 *q e3_cert)) ≈q varthetaC7_lb := by
  decide

theorem seven_mul_b_val : (Q.ofNat 7 *q b_val) ≈q varthetaC7_lb := by decide

def M_th (i j : Fin 7) : Q :=
  match (i.val + 7 - j.val) % 7 with
  | 0 => Q.one
  | 2 => e2_cert
  | 5 => e2_cert
  | 3 => e3_cert
  | 4 => e3_cert
  | _ => Q.zero

def S_th (i j : Fin 7) : Q := M_th i j -q b_val
def X_th (i j : Fin 7) : Q := b_val *q M_th i j

def D_cert : Fin 6 → Q
  | ⟨0, _⟩ => ⟨3682333, 7000000, by decide⟩
  | ⟨1, _⟩ => ⟨364666, 3682333, by decide⟩
  | ⟨2, _⟩ => ⟨22314576507, 142447656250000000, by decide⟩
  | ⟨3, _⟩ => ⟨56255788167, 371909608450000000, by decide⟩
  | ⟨4, _⟩ => ⟨2620364653883, 144014817707520000000, by decide⟩
  | ⟨5, _⟩ => ⟨1353983, 116118060000000, by decide⟩

def L_cert : Fin 7 → Fin 6 → Q
  | ⟨0, _⟩, ⟨0, _⟩ => ⟨1, 1, by decide⟩
  | ⟨1, _⟩, ⟨0, _⟩ => ⟨-3317667, 3682333, by decide⟩
  | ⟨1, _⟩, ⟨1, _⟩ => ⟨1, 1, by decide⟩
  | ⟨2, _⟩, ⟨0, _⟩ => ⟨11479481, 18411665, by decide⟩
  | ⟨2, _⟩, ⟨1, _⟩ => ⟨-410690680263, 227916250000, by decide⟩
  | ⟨2, _⟩, ⟨2, _⟩ => ⟨1, 1, by decide⟩
  | ⟨3, _⟩, ⟨0, _⟩ => ⟨-8193957, 36823330, by decide⟩
  | ⟨3, _⟩, ⟨1, _⟩ => ⟨8193960382861, 3646660000000, by decide⟩
  | ⟨3, _⟩, ⟨2, _⟩ => ⟨-236524243443, 119011074704, by decide⟩
  | ⟨3, _⟩, ⟨3, _⟩ => ⟨1, 1, by decide⟩
  | ⟨4, _⟩, ⟨0, _⟩ => ⟨-8193957, 36823330, by decide⟩
  | ⟨4, _⟩, ⟨1, _⟩ => ⟨-8193957, 3646660, by decide⟩
  | ⟨4, _⟩, ⟨2, _⟩ => ⟨38156453125, 22314576507, by decide⟩
  | ⟨4, _⟩, ⟨3, _⟩ => ⟨-648480150539, 300030870224, by decide⟩
  | ⟨4, _⟩, ⟨4, _⟩ => ⟨1, 1, by decide⟩
  | ⟨5, _⟩, ⟨0, _⟩ => ⟨11479481, 18411665, by decide⟩
  | ⟨5, _⟩, ⟨1, _⟩ => ⟨6571044617139, 3646660000000, by decide⟩
  | ⟨5, _⟩, ⟨2, _⟩ => ⟨-191742269671, 357033224112, by decide⟩
  | ⟨5, _⟩, ⟨3, _⟩ => ⟨2442013, 1163247, by decide⟩
  | ⟨5, _⟩, ⟨4, _⟩ => ⟨-3095104, 1935301, by decide⟩
  | ⟨5, _⟩, ⟨5, _⟩ => ⟨1, 1, by decide⟩
  | ⟨6, _⟩, ⟨0, _⟩ => ⟨-3317667, 3682333, by decide⟩
  | ⟨6, _⟩, ⟨1, _⟩ => ⟨-227916069737, 227916250000, by decide⟩
  | ⟨6, _⟩, ⟨2, _⟩ => ⟨-1379614044, 7438192169, by decide⟩
  | ⟨6, _⟩, ⟨3, _⟩ => ⟨-844223210143, 900092610672, by decide⟩
  | ⟨6, _⟩, ⟨4, _⟩ => ⟨1159803, 1935301, by decide⟩
  | ⟨6, _⟩, ⟨5, _⟩ => ⟨-1, 1, by decide⟩
  | _, _ => Q.zero

theorem D_cert_nonneg : ∀ k : Fin 6, Q.zero ≤q D_cert k := by decide

def ldlt_entry (i j : Fin 7) : Q :=
  Q.sumFin 6 (fun k => D_cert k *q (L_cert i k *q L_cert j k))

private def eqBool (a b : Q) : Bool := a.num * Int.ofNat b.den == b.num * Int.ofNat a.den

private theorem equiv_of_eqBool {a b : Q} (h : eqBool a b = true) : a ≈q b := by
  unfold eqBool at h
  exact eq_of_beq h

private theorem S_th_eq_ldlt_bool :
    ∀ i j : Fin 7, eqBool (S_th i j) (ldlt_entry i j) = true := by
  decide

theorem S_th_equiv_ldlt (i j : Fin 7) : S_th i j ≈q ldlt_entry i j :=
  equiv_of_eqBool (S_th_eq_ldlt_bool i j)

theorem M_th_symm (i j : Fin 7) : M_th i j ≈q M_th j i := by
  revert i j; decide

theorem X_th_diag (i : Fin 7) : X_th i i ≈q b_th i := by
  unfold X_th M_th b_th
  simp
  exact Q.mul_one b_val

theorem X_th_edge_zero (i j : Fin 7) (h : C7.adj i j = true) : X_th i j ≈q Q.zero := by
  unfold C7 at h; dsimp at h
  have hd : (i.val + 7 - j.val) % 7 = 1 ∨ (i.val + 7 - j.val) % 7 = 6 := of_decide_eq_true h
  unfold X_th M_th
  rcases hd with h1 | h6
  · simp [h1]; exact Q.mul_zero b_val
  · simp [h6]; exact Q.mul_zero b_val

theorem X_th_sub_bb (i j : Fin 7) : (X_th i j -q (b_th i *q b_th j)) ≈q (b_val *q S_th i j) := by
  unfold X_th S_th b_th Q.equiv Q.sub Q.add Q.neg Q.mul; dsimp; grind

/-- Every rational vector `v ∈ Q^7` satisfies `vᵀ S_th v ≥ 0` via the exact `LDL^T` factorization. -/
theorem S_th_psd (v : Fin 7 → Q) :
    Q.zero ≤q Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => S_th i j *q (v i *q v j))) := by
  have h1 :
      Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => S_th i j *q (v i *q v j))) ≈q
      Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => Q.sumFin 6 (fun k =>
        (D_cert k *q (L_cert i k *q L_cert j k)) *q (v i *q v j)))) := by
    refine Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_equiv_congr 7 _ _ (fun j => ?_))
    exact Q.equiv_trans (Q.mul_equiv_congr (S_th_equiv_ldlt i j) (Q.equiv_refl _))
      (Q.sumFin_mul_right 6 _ _)
  have hterm : ∀ i j : Fin 7, ∀ k : Fin 6,
      (D_cert k *q (L_cert i k *q L_cert j k)) *q (v i *q v j) ≈q
      D_cert k *q ((L_cert i k *q v i) *q (L_cert j k *q v j)) := by
    intro i j k; unfold Q.equiv Q.mul; dsimp; grind
  have h2 :
      Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => Q.sumFin 6 (fun k =>
        (D_cert k *q (L_cert i k *q L_cert j k)) *q (v i *q v j)))) ≈q
      Q.sumFin 6 (fun k => D_cert k *q Q.sq (Q.sumFin 7 (fun i => L_cert i k *q v i))) := by
    refine Q.equiv_trans
      (Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_equiv_congr 7 _ _ (fun j =>
        Q.sumFin_equiv_congr 6 _ _ (fun k => hterm i j k)))) ?_
    refine Q.equiv_trans
      (Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_swap 7 6 _)) ?_
    refine Q.equiv_trans (Q.sumFin_swap 7 6 _) ?_
    refine Q.sumFin_equiv_congr 6 _ _ (fun k => ?_)
    have hD_in :
        Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => D_cert k *q ((L_cert i k *q v i) *q (L_cert j k *q v j)))) ≈q
        D_cert k *q Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => (L_cert i k *q v i) *q (L_cert j k *q v j))) := by
      refine Q.equiv_symm (Q.equiv_trans (Q.sumFin_mul_left 7 (D_cert k) _) ?_)
      exact Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_mul_left 7 (D_cert k) _)
    refine Q.equiv_trans hD_in ?_
    refine Q.mul_equiv_congr (Q.equiv_refl (D_cert k)) ?_
    unfold Q.sq
    refine Q.equiv_trans
      (Q.sumFin_equiv_congr 7 _ _ (fun i => Q.equiv_symm (Q.sumFin_mul_left 7 (L_cert i k *q v i) _))) ?_
    exact Q.equiv_symm (Q.sumFin_mul_right 7 _ _)
  have hnonneg : Q.zero ≤q
      Q.sumFin 6 (fun k => D_cert k *q Q.sq (Q.sumFin 7 (fun i => L_cert i k *q v i))) :=
    Q.sumFin_nonneg 6 _ (fun k => Q.mul_nonneg (D_cert_nonneg k) (Q.sq_nonneg _))
  exact Q.le_of_le_of_equiv_right hnonneg (Q.equiv_symm (Q.equiv_trans h1 h2))

theorem X_th_psd (t : Q) (v : Fin 7 → Q) :
    Q.zero ≤q (Q.sq t +q (Q.ofNat 2 *q (t *q Q.sumFin 7 (fun i => b_th i *q v i))) +q
               Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => X_th i j *q (v i *q v j)))) := by
  have hschur := Q.schur_identity 7 t b_th v X_th
  have hS :
      Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => (X_th i j -q (b_th i *q b_th j)) *q (v i *q v j))) ≈q
      b_val *q Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => S_th i j *q (v i *q v j))) := by
    refine Q.equiv_trans
      (Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_equiv_congr 7 _ _ (fun j =>
        Q.mul_equiv_congr (X_th_sub_bb i j) (Q.equiv_refl _)))) ?_
    refine Q.equiv_trans
      (Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_equiv_congr 7 _ _ (fun j =>
        Q.mul_assoc b_val (S_th i j) (v i *q v j)))) ?_
    refine Q.equiv_symm (Q.equiv_trans (Q.sumFin_mul_left 7 b_val _) ?_)
    exact Q.sumFin_equiv_congr 7 _ _ (fun i => Q.sumFin_mul_left 7 b_val _)
  have hS_nn : Q.zero ≤q
      Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => (X_th i j -q (b_th i *q b_th j)) *q (v i *q v j))) :=
    Q.le_of_le_of_equiv_right (Q.mul_nonneg (show Q.zero ≤q b_val by decide) (S_th_psd v)) (Q.equiv_symm hS)
  have hrhs_nn : Q.zero ≤q
      (Q.sq (t +q Q.sumFin 7 (fun i => b_th i *q v i)) +q
       Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => (X_th i j -q (b_th i *q b_th j)) *q (v i *q v j)))) :=
    Q.add_nonneg (Q.sq_nonneg _) hS_nn
  exact Q.le_of_le_of_equiv_right hrhs_nn (Q.equiv_symm hschur)

theorem b_th_in_TH_C7 : InTH C7 b_th := by
  refine ⟨fun _ => show Q.zero ≤q b_val by decide, X_th, ?_, X_th_diag, X_th_edge_zero, X_th_psd⟩
  intro i j
  unfold X_th
  exact Q.mul_equiv_congr (Q.equiv_refl b_val) (M_th_symm i j)

def X_ext (i j : Fin 8) : Q :=
  if h1 : i.val < 7 then
    if h2 : j.val < 7 then X_th ⟨i.val, h1⟩ ⟨j.val, h2⟩ else Q.zero
  else Q.zero

/-- Unconditional pure-kernel proof that `b_ext ∈ TH(compl (Cbar_7 ⊔ K_1))`. -/
theorem b_ext_in_TH_compl_Cbar7_disj_K1 : InTH (compl Cbar7_disj_K1) b_ext := by
  refine ⟨fun v => by unfold b_ext; split <;> decide, X_ext, ?_, ?_, ?_, ?_⟩
  · intro i j
    unfold X_ext
    by_cases h1 : i.val < 7
    · by_cases h2 : j.val < 7
      · simp only [dif_pos h1, dif_pos h2]
        exact Q.mul_equiv_congr (Q.equiv_refl b_val) (M_th_symm ⟨i.val, h1⟩ ⟨j.val, h2⟩)
      · simp only [dif_pos h1, dif_neg h2]; exact Q.equiv_refl Q.zero
    · by_cases h2 : j.val < 7
      · simp only [dif_neg h1, dif_pos h2]; exact Q.equiv_refl Q.zero
      · simp only [dif_neg h1, dif_neg h2]; exact Q.equiv_refl Q.zero
  · intro i
    unfold X_ext b_ext
    by_cases h1 : i.val < 7
    · simp only [dif_pos h1, if_pos h1]; exact X_th_diag ⟨i.val, h1⟩
    · simp only [dif_neg h1, if_neg h1]; exact Q.equiv_refl Q.zero
  · intro i j hadj
    unfold X_ext
    by_cases h1 : i.val < 7
    · by_cases h2 : j.val < 7
      · simp only [dif_pos h1, dif_pos h2]
        have hC7 : C7.adj ⟨i.val, h1⟩ ⟨j.val, h2⟩ = true := by
          unfold compl Cbar7_disj_K1 Cbar7 at hadj; dsimp at hadj
          simp [h1, h2] at hadj
          have hne : (⟨i.val, h1⟩ : Fin 7) ≠ ⟨j.val, h2⟩ :=
            fun heq => hadj.1 (Fin.ext (congrArg (fun x : Fin 7 => x.val) heq))
          have h2' := hadj.2
          unfold compl at h2'; dsimp at h2'
          simp [hne] at h2'
          exact h2'
        exact X_th_edge_zero ⟨i.val, h1⟩ ⟨j.val, h2⟩ hC7
      · simp only [dif_pos h1, dif_neg h2]; exact Q.equiv_refl Q.zero
    · simp only [dif_neg h1]; exact Q.equiv_refl Q.zero
  · intro t v
    let v7 : Fin 7 → Q := fun i => v (incl_Cbar7 i)
    have hbv :
        Q.sumFin 8 (fun i => b_ext i *q v i) ≈q
        Q.sumFin 7 (fun i => b_th i *q v7 i) := by
      unfold Q.sumFin
      have hlast : (b_ext (Fin.last 7) *q v (Fin.last 7)) ≈q Q.zero := by
        unfold b_ext; simp; exact Q.zero_mul _
      exact Q.equiv_trans (Q.add_equiv_congr (Q.equiv_refl _) hlast) (Q.add_zero _)
    have hrow_last : ∀ i : Fin 8,
        X_ext i (Fin.last 7) *q (v i *q v (Fin.last 7)) ≈q Q.zero := by
      intro i; unfold X_ext
      by_cases h1 : i.val < 7
      · simp only [dif_pos h1]; simp; exact Q.zero_mul _
      · simp only [dif_neg h1]; exact Q.zero_mul _
    have hvXv :
        Q.sumFin 8 (fun i => Q.sumFin 8 (fun j => X_ext i j *q (v i *q v j))) ≈q
        Q.sumFin 7 (fun i => Q.sumFin 7 (fun j => X_th i j *q (v7 i *q v7 j))) := by
      change Q.sumFin 7 (fun i => Q.sumFin 8 (fun j => X_ext i.castSucc j *q (v i.castSucc *q v j))) +q
               Q.sumFin 8 (fun j => X_ext (Fin.last 7) j *q (v (Fin.last 7) *q v j)) ≈q _
      have hlast_outer :
          Q.sumFin 8 (fun j => X_ext (Fin.last 7) j *q (v (Fin.last 7) *q v j)) ≈q Q.zero := by
        have hzero_all : ∀ j : Fin 8,
            X_ext (Fin.last 7) j *q (v (Fin.last 7) *q v j) ≈q Q.zero := by
          intro j; unfold X_ext
          have h7 : ¬ ((Fin.last 7 : Fin 8).val < 7) := by decide
          simp only [dif_neg h7]; exact Q.zero_mul _
        exact Q.equiv_trans
          (Q.sumFin_equiv_congr 8 _ (fun _ => Q.zero) hzero_all) (Q.sumFin_zero_fn 8)
      refine Q.equiv_trans (Q.add_equiv_congr ?_ hlast_outer) (Q.add_zero _)
      refine Q.sumFin_equiv_congr 7 _ _ (fun i => ?_)
      change (Q.sumFin 7 (fun j => X_ext i.castSucc j.castSucc *q (v i.castSucc *q v j.castSucc)) +q
              X_ext i.castSucc (Fin.last 7) *q (v i.castSucc *q v (Fin.last 7))) ≈q _
      refine Q.equiv_trans (Q.add_equiv_congr (Q.equiv_refl _) (hrow_last i.castSucc)) ?_
      refine Q.equiv_trans (Q.add_zero _) ?_
      refine Q.sumFin_equiv_congr 7 _ _ (fun j => ?_)
      have hi : i.castSucc.val < 7 := i.isLt
      have hj : j.castSucc.val < 7 := j.isLt
      have hX : X_ext i.castSucc j.castSucc = X_th i j := by
        unfold X_ext; simp only [dif_pos hi, dif_pos hj]; rfl
      rw [hX]; exact Q.equiv_refl _
    have hEq :=
      Q.add_equiv_congr
        (Q.add_equiv_congr (Q.equiv_refl (Q.sq t))
          (Q.mul_equiv_congr (Q.equiv_refl (Q.ofNat 2)) (Q.mul_equiv_congr (Q.equiv_refl t) hbv)))
        hvXv
    exact Q.le_of_le_of_equiv_right (X_th_psd t v7) (Q.equiv_symm hEq)

/-! ## Section 6: Global Vrana Corner Axioms and Refutation Theorems -/

/-- Rational shadow of a Vrana convex-corner family on finite graphs. -/
structure GlobalVranaCorner where
  mem : ∀ {n : Nat}, SimpleGraph n → (Fin n → Q) → Prop
  valid : ∀ {n k : Nat} (G : SimpleGraph n) (b : Fin n → Q) (S : Fin k → Fin n),
    mem G b → IsIndepSet G S → Q.sumFin k (fun i => b (S i)) ≤q Q.one
  kron : ∀ {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (a : Fin m → Q) (b : Fin n → Q),
    mem G a → mem H b →
    mem (strongProd G H) (fun p => a (fstIdx p) *q b (sndIdx p))
  contravariant : ∀ {m n : Nat} (G : SimpleGraph m) (H : SimpleGraph n) (f : Fin m → Fin n) (b : Fin n → Q),
    IsCohom G H f → mem H b → mem G (fun i => b (f i))

private theorem seven_mul_div7_eq (c : Q) :
    (Q.ofNat 7 *q (c *q b_val)) ≈q (c *q varthetaC7_lb) := by
  refine Q.equiv_trans (Q.equiv_symm (Q.mul_assoc (Q.ofNat 7) c b_val)) ?_
  refine Q.equiv_trans (Q.mul_equiv_congr (Q.mul_comm (Q.ofNat 7) c) (Q.equiv_refl b_val)) ?_
  refine Q.equiv_trans (Q.mul_assoc c (Q.ofNat 7) b_val) ?_
  exact Q.mul_equiv_congr (Q.equiv_refl c) seven_mul_b_val

/-- Refutation via contravariance along `incl : Cbar_7 ≤ Cbar_7 ⊔ K_1` and the diagonal
    `diag7` of `C_7 ⊠ Cbar_7`: exact weight `c * 3.317667 = 1.01802611895 > 1.018 > 1`. -/
theorem refute_pod1c_via_Cbar7_disj_K1
    (C : GlobalVranaCorner)
    (hc : C.mem C7 (fun _ => c_pod1c))
    (hH : C.mem Cbar7_disj_K1 b_ext) : False := by
  have hcb7 : C.mem Cbar7 b_th := by
    have hpull := C.contravariant Cbar7 Cbar7_disj_K1 incl_Cbar7 b_ext incl_isCohom hH
    have heq : (fun i => b_ext (incl_Cbar7 i)) = b_th := funext b_ext_comp_incl
    rwa [heq] at hpull
  have hprod := C.kron C7 Cbar7 (fun _ => c_pod1c) b_th hc hcb7
  have hle := C.valid (strongProd C7 Cbar7) _ diag7 hprod diag7_isIndep
  have hsum := Q.equiv_trans (Q.sumFin_const 7 (c_pod1c *q b_val)) (seven_mul_div7_eq c_pod1c)
  have hle' : (c_pod1c *q varthetaC7_lb) ≤q Q.one :=
    Q.le_of_equiv_left_of_le (Q.equiv_symm hsum) hle
  exact Q.not_le_of_lt prod_gt_one hle'

/-- Direct refutation on `C_7 ⊠ (Cbar_7 ⊔ K_1)` without invoking contravariance. -/
theorem refute_pod1c_direct_product
    (C : GlobalVranaCorner)
    (hc : C.mem C7 (fun _ => c_pod1c))
    (hH : C.mem Cbar7_disj_K1 b_ext) : False := by
  have hprod := C.kron C7 Cbar7_disj_K1 (fun _ => c_pod1c) b_ext hc hH
  have hle := C.valid (strongProd C7 Cbar7_disj_K1) _ diag8 hprod diag8_isIndep
  have hterm : ∀ k : Fin 7,
      c_pod1c *q b_ext ⟨(diag8 k).val % 8, Nat.mod_lt (diag8 k).val (by decide)⟩ ≈q
      (c_pod1c *q b_val) := by
    intro k
    have hmod : (diag8 k).val % 8 = k.val := by
      unfold diag8 pairIdx incl_Cbar7; dsimp
      have hk : k.val < 8 := Nat.lt_trans k.isLt (by decide)
      omega
    unfold b_ext; simp [hmod, k.isLt]
    exact Q.equiv_refl _
  have hsum := Q.equiv_trans
    (Q.equiv_trans (Q.sumFin_equiv_congr 7 _ (fun _ => c_pod1c *q b_val) hterm)
                   (Q.sumFin_const 7 (c_pod1c *q b_val)))
    (seven_mul_div7_eq c_pod1c)
  have hle' : (c_pod1c *q varthetaC7_lb) ≤q Q.one :=
    Q.le_of_equiv_left_of_le (Q.equiv_symm hsum) hle
  exact Q.not_le_of_lt prod_gt_one hle'

/-- Unconditional refutation of any `TH(compl ·)`-default global extension of
    `POD1C-FINITE-POSET-ANSATZ` at the 8-vertex graph `Cbar_7 ⊔ K_1`.
    Zero external numeric assumptions: `b_ext ∈ TH(compl (Cbar_7 ⊔ K_1))` is proved
    in-kernel via the exact rational `7×7` `LDL^T` Schur-complement PSD certificate. -/
theorem refute_pod1c_TH_default
    (C : GlobalVranaCorner)
    (hc : C.mem C7 (fun _ => c_pod1c))
    (hdef : ∀ b, InTH (compl Cbar7_disj_K1) b → C.mem Cbar7_disj_K1 b) : False :=
  refute_pod1c_via_Cbar7_disj_K1 C hc (hdef b_ext b_ext_in_TH_compl_Cbar7_disj_K1)

/-- General refutation for any rational lower bound `q ≥ 3317667/1000000`. -/
theorem refute_pod1c_for_any_lb
    (C : GlobalVranaCorner) (q : Q)
    (hq : varthetaC7_lb ≤q q)
    (hc : C.mem C7 (fun _ => c_pod1c))
    (hH : C.mem Cbar7_disj_K1 (fun v => if v.val < 7 then q *q ⟨1, 7, by decide⟩ else Q.zero)) :
    False := by
  have hcb7 : C.mem Cbar7 (fun _ => q *q ⟨1, 7, by decide⟩) := by
    have hpull := C.contravariant Cbar7 Cbar7_disj_K1 incl_Cbar7 _ incl_isCohom hH
    have heq : (fun i : Fin 7 =>
        if (incl_Cbar7 i).val < 7 then q *q ⟨1, 7, by decide⟩ else Q.zero) =
      (fun _ => q *q ⟨1, 7, by decide⟩) := by
      funext i; simp [incl_Cbar7, i.isLt]
    rwa [heq] at hpull
  have hprod := C.kron C7 Cbar7 (fun _ => c_pod1c) (fun _ => q *q ⟨1, 7, by decide⟩) hc hcb7
  have hle := C.valid (strongProd C7 Cbar7) _ diag7 hprod diag7_isIndep
  have h7 : (Q.ofNat 7 *q (c_pod1c *q (q *q ⟨1, 7, by decide⟩))) ≈q (c_pod1c *q q) := by
    unfold Q.equiv Q.ofNat Q.mul; dsimp; grind
  have hsum := Q.equiv_trans (Q.sumFin_const 7 (c_pod1c *q (q *q ⟨1, 7, by decide⟩))) h7
  have hle' : (c_pod1c *q q) ≤q Q.one :=
    Q.le_of_equiv_left_of_le (Q.equiv_symm hsum) hle
  exact Q.not_le_of_lt (any_ge_lb_gt_one hq) hle'

/-- Refutation for any rational root `t ≥ 3` of `p_vt(t) = t³ + 7t² - 49t + 49`. -/
theorem refute_pod1c_for_any_minpoly_root
    (C : GlobalVranaCorner) (t : Q)
    (h3 : Q.ofInt 3 ≤q t)
    (hroot : p_vt t ≈q Q.zero)
    (hc : C.mem C7 (fun _ => c_pod1c))
    (hH : C.mem Cbar7_disj_K1 (fun v => if v.val < 7 then t *q ⟨1, 7, by decide⟩ else Q.zero)) :
    False :=
  refute_pod1c_for_any_lb C t (Q.le_of_lt (root_gt_lb h3 hroot)) hc hH

end RefutePod1c

#print axioms RefutePod1c.exact_prod_eq
#print axioms RefutePod1c.prod_gt_1018
#print axioms RefutePod1c.prod_gt_one
#print axioms RefutePod1c.any_ge_lb_gt_1018
#print axioms RefutePod1c.sharp_threshold_gt_one
#print axioms RefutePod1c.minpoly_from_rho_int
#print axioms RefutePod1c.root_gt_lb
#print axioms RefutePod1c.root_lt_ub
#print axioms RefutePod1c.incl_isCohom
#print axioms RefutePod1c.diag7_isIndep
#print axioms RefutePod1c.diag8_isIndep
#print axioms RefutePod1c.set10_isIndep
#print axioms RefutePod1c.b_th_in_TH_C7
#print axioms RefutePod1c.b_ext_in_TH_compl_Cbar7_disj_K1
#print axioms RefutePod1c.refute_pod1c_via_Cbar7_disj_K1
#print axioms RefutePod1c.refute_pod1c_direct_product
#print axioms RefutePod1c.refute_pod1c_TH_default
#print axioms RefutePod1c.refute_pod1c_for_any_lb
#print axioms RefutePod1c.refute_pod1c_for_any_minpoly_root
