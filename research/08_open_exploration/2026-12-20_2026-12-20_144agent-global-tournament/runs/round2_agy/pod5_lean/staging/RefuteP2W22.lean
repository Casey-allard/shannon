/-!
  RefuteP2W22.lean
  ----------------
  Standalone pure-kernel (`Init`-only, Lean 4.32.2) exact refutation of
  `P2-W22-MS-QUAD-47`:
      M_G(c) = I + c * A_G  (with c = 4/7),
      q(G)   = min_{x ∈ Δ_{|V(G)|}} x^T M_G(4/7) x,
      phi(G) = 1 / q(G).

  Summary of kernel-verified results (exact `Int` / `Q` rational arithmetic):
    1. Exact co-homomorphism structure (P_6 ⇔ Kbar_3 and P_6 ≤ C_7):
       - `P_6 ≤ Kbar_3` via `[0, 0, 1, 1, 2, 2]` (and `[0, 0, 2, 2, 1, 1]`).
       - `Kbar_3 ≤ P_6` via `[0, 2, 4]`.
       - `P_6 ≤ C_7` via `[0, 0, 2, 2, 4, 4]`.
       Hence every monotone graph functional (every Vrana spectral point)
       must satisfy `phi(P_6) = phi(Kbar_3) = 3` (since `phi(Kbar_3) = 3`).
    2. Exact Kbar_3 evaluation:
       - `3 * (x0^2 + x1^2 + x2^2) - (x0 + x1 + x2)^2 = (x0-x1)^2 + (x1-x2)^2 + (x2-x0)^2 ≥ 0`
         for all `x0, x1, x2 : Int`, attained at `(1/3, 1/3, 1/3)`.
       - Therefore `q(Kbar_3) = 1/3` and `phi(Kbar_3) = 3` globally on `Δ_3`.
    3. Exact P_6 witness evaluation and KKT optimality for
       `x* = (61, 0, 49, 21, 21, 49) / 201` (and mirror `y* = (49, 21, 21, 49, 0, 61) / 201`):
       - `x* ∈ Δ_6` (all coordinates ≥ 0, sum = 201/201 = 1).
       - `q(P_6, x*) = (x*)^T M_{P_6} x* = 61/201` (exact integer check: 85827 / (201^2 * 7) = 61/201).
       - Exact gradient `g = M_{P_6} x*`:
           g_0 = 61/201,
           g_1 = 440/1407 = 61/201 + 13/1407  (strictly > 61/201, off-support),
           g_2 = 61/201,
           g_3 = 61/201,
           g_4 = 61/201,
           g_5 = 61/201.
       - Complementary slackness: `x*_i * (g_i - 61/201) = 0` for all `i : Fin 6`.
       - First-order variational inequality on all of `Δ_6`:
         `∑_i (x_i - x*_i) * g_i = (13/1407) * x_1 ≥ 0` for every `x ∈ Δ_6`.
       - Exact mirror KKT optimality for `y*` (off-support index `i = 4`, gap `13/1407 > 0`).
    4. Exact GLOBAL optimality and uniqueness on ALL of `Δ_6` (needed because
       `M_{P_6}(4/7)` is NOT globally PSD — its minimum eigenvalue is negative):
       Exact integer SOS + nonnegative cross-term identity for all `x0..x5 : Int`:
         118188 * (∑ x_i^2) + 135072 * (∑_{i=0..4} x_i x_{i+1}) - 35868 * (∑ x_i)^2
           =     5 * (60*(x1+x4) - 7*(x0+x5) - 7*(x2+x3))^2
           +   469 * (7*(x0+x5) - 11*(x2+x3))^2
           +  1206 * (7*(x0-x5) + 4*(x1-x4))^2
           +  2814 * (4*(x1-x4) + 3*(x2-x3))^2
           + 20904 * x1 * x4.
       (Here `118188 = 84 * 1407`, `135072 = 118188 * 8 / 7`, `35868 = 118188 * 61 / 201`.)
       - Hence for ALL `x ∈ Δ_6` (with arbitrary rational coordinates `x : Fin 6 → Q`),
         `q(P_6, x) ≥ 61/201`.
       - Uniqueness: equality `q(P_6, x) = 61/201` on `Δ_6` holds if and only if
         `x ≈ x*` or `x ≈ y*`.
    5. Refutation of `P2-W22-MS-QUAD-47`:
       - `q(P_6) = 61/201`, so `phi(P_6) = 201/61 = 3 + 18/61 > 3 = phi(Kbar_3)`.
       - Contradicts co-homomorphism monotonicity `P_6 ≤ Kbar_3 ⇒ phi(P_6) ≤ phi(Kbar_3)`.
       - Therefore `P2-W22-MS-QUAD-47` is NOT a Vrana spectral point.

  Standards: `Init` only, zero external imports, zero `sorry`, zero `admit`,
  zero `native_decide`, zero custom axioms.
-/

namespace RefuteP2W22

-- ============================================================================
-- Section 0: Tiny `Int` Helpers (Pure `Init`)
-- ============================================================================

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -a := by omega
    have hmul : 0 ≤ (-a) * (-a) := Int.mul_nonneg hneg hneg
    have heq : (-a) * (-a) = a * a := by
      rw [Int.neg_mul_neg]
    rw [heq] at hmul
    exact hmul

private theorem int_mul_pos_cancel_right {x y z : Int} (hz : 0 < z) (h : x * z ≤ y * z) : x ≤ y := by
  by_cases hxy : x ≤ y
  · exact hxy
  · have hlt : y < x := by omega
    have hmul : y * z < x * z := Int.mul_lt_mul_of_pos_right hlt hz
    omega

private theorem int_mul_pos_eq_cancel_right {x y z : Int} (hz : 0 < z) (h : x * z = y * z) : x = y :=
  Int.le_antisymm
    (int_mul_pos_cancel_right hz (Int.le_of_eq h))
    (int_mul_pos_cancel_right hz (Int.le_of_eq h.symm))

private theorem int_lt_of_le_of_ne {x y : Int} (h1 : x ≤ y) (h2 : x ≠ y) : x < y := by
  omega

private theorem int_ofNat_toNat {z : Int} (hz : 0 ≤ z) : Int.ofNat z.toNat = z := by
  cases z with
  | ofNat n => rfl
  | negSucc n => exact absurd hz (by omega)

private theorem int_ofNat_mul (a b : Nat) : Int.ofNat (a * b) = Int.ofNat a * Int.ofNat b :=
  Int.natCast_mul a b

private theorem int_mul_left_cancel_pos {c x y : Int} (hc : 0 < c) (h : c * x ≤ c * y) : x ≤ y := by
  apply int_mul_pos_cancel_right hc
  rw [Int.mul_comm x c, Int.mul_comm y c]
  exact h

-- ============================================================================
-- Section 1: Exact Rational Arithmetic over `Int` / `Nat`
-- ============================================================================

structure Q where
  num : Int
  den : Nat
  den_pos : 0 < den

namespace Q

@[inline] def denI (a : Q) : Int := Int.ofNat a.den

theorem denI_pos (a : Q) : 0 < a.denI := by
  unfold denI
  exact Int.natCast_pos.mpr a.den_pos

theorem denI_ne_zero (a : Q) : a.denI ≠ 0 := by
  have h := denI_pos a
  omega

def ofInt (n : Int) : Q := ⟨n, 1, by decide⟩

def ofNat (n : Nat) : Q := ⟨Int.ofNat n, 1, by decide⟩

def ofFrac (n : Int) (d : Nat) (hd : 0 < d := by decide) : Q := ⟨n, d, hd⟩

def zero : Q := ofInt 0
def one  : Q := ofInt 1

/-- Cross-multiplied rational equality. -/
def equiv (a b : Q) : Prop := a.num * b.denI = b.num * a.denI

infix:50 " ≈ " => equiv

/-- Cross-multiplied rational `≤`. -/
def le (a b : Q) : Prop := a.num * b.denI ≤ b.num * a.denI

instance : LE Q := ⟨le⟩

/-- Cross-multiplied rational `<`. -/
def lt (a b : Q) : Prop := a.num * b.denI < b.num * a.denI

instance : LT Q := ⟨lt⟩

instance decidableEquiv (a b : Q) : Decidable (a ≈ b) :=
  inferInstanceAs (Decidable (a.num * b.denI = b.num * a.denI))

instance decidableLe (a b : Q) : Decidable (a ≤ b) :=
  inferInstanceAs (Decidable (a.num * b.denI ≤ b.num * a.denI))

instance decidableLt (a b : Q) : Decidable (a < b) :=
  inferInstanceAs (Decidable (a.num * b.denI < b.num * a.denI))

def add (a b : Q) : Q :=
  ⟨a.num * b.denI + b.num * a.denI, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def neg (a : Q) : Q := ⟨-a.num, a.den, a.den_pos⟩

def sub (a b : Q) : Q := add a (neg b)

def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Safe reciprocal for positive rationals (`a.num > 0`). -/
def invPos (a : Q) (ha : 0 < a.num) : Q :=
  ⟨a.denI, a.num.toNat, by omega⟩

theorem denI_add (a b : Q) : (add a b).denI = a.denI * b.denI := by
  unfold denI add
  exact Int.natCast_mul a.den b.den

theorem denI_mul (a b : Q) : (mul a b).denI = a.denI * b.denI := by
  unfold denI mul
  exact Int.natCast_mul a.den b.den

theorem equiv_refl (a : Q) : a ≈ a := rfl
theorem equiv_symm {a b : Q} (h : a ≈ b) : b ≈ a := Eq.symm h
theorem equiv_of_le_le {a b : Q} (h1 : a ≤ b) (h2 : b ≤ a) : a ≈ b := Int.le_antisymm h1 h2
theorem le_of_equiv {a b : Q} (h : a ≈ b) : a ≤ b := Int.le_of_eq h
theorem lt_of_le_of_ne {a b : Q} (h1 : a ≤ b) (h2 : ¬ (a ≈ b)) : a < b := int_lt_of_le_of_ne h1 h2

theorem nonneg_num_of_zero_le {a : Q} (h : zero ≤ a) : 0 ≤ a.num := by
  have h0 : (0 : Int) * a.denI ≤ a.num * (1 : Int) := h
  simpa using h0

theorem zero_le_of_nonneg_num {a : Q} (h : 0 ≤ a.num) : zero ≤ a := by
  show (0 : Int) * a.denI ≤ a.num * (1 : Int)
  simpa using h

theorem zero_le_mul {a b : Q} (ha : zero ≤ a) (hb : zero ≤ b) : zero ≤ mul a b :=
  zero_le_of_nonneg_num (Int.mul_nonneg (nonneg_num_of_zero_le ha) (nonneg_num_of_zero_le hb))

theorem mul_nonneg_of_le {a b c : Q} (ha : zero ≤ a) (hbc : b ≤ c) : mul a b ≤ mul a c := by
  show (a.num * b.num) * (mul a c).denI ≤ (a.num * c.num) * (mul a b).denI
  rw [denI_mul, denI_mul]
  have han : 0 ≤ a.num := nonneg_num_of_zero_le ha
  have had : 0 ≤ a.denI := Int.le_of_lt (denI_pos a)
  have hmul : 0 ≤ a.num * a.denI := Int.mul_nonneg han had
  have hl : (a.num * b.num) * (a.denI * c.denI) = (a.num * a.denI) * (b.num * c.denI) := by
    simp only [Int.mul_assoc, Int.mul_left_comm]
  have hr : (a.num * c.num) * (a.denI * b.denI) = (a.num * a.denI) * (c.num * b.denI) := by
    simp only [Int.mul_assoc, Int.mul_left_comm]
  rw [hl, hr]
  exact Int.mul_le_mul_of_nonneg_left hbc hmul

theorem invPos_antitone {a b : Q} (ha : 0 < a.num) (hb : 0 < b.num) (hle : a ≤ b) :
    invPos b hb ≤ invPos a ha := by
  show b.denI * Int.ofNat a.num.toNat ≤ a.denI * Int.ofNat b.num.toNat
  rw [int_ofNat_toNat (Int.le_of_lt ha), int_ofNat_toNat (Int.le_of_lt hb),
      Int.mul_comm b.denI a.num, Int.mul_comm a.denI b.num]
  exact hle

theorem invPos_anti_strict {a b : Q} (ha : 0 < a.num) (hb : 0 < b.num) (hlt : a < b) :
    invPos b hb < invPos a ha := by
  show b.denI * Int.ofNat a.num.toNat < a.denI * Int.ofNat b.num.toNat
  rw [int_ofNat_toNat (Int.le_of_lt ha), int_ofNat_toNat (Int.le_of_lt hb),
      Int.mul_comm b.denI a.num, Int.mul_comm a.denI b.num]
  exact hlt

end Q

-- ============================================================================
-- Section 2: Finite Simple Graphs, Co-Homomorphisms, and P_6 ⇔ Kbar_3
-- ============================================================================

structure SimpleGraph (n : Nat) where
  adj    : Fin n → Fin n → Bool
  symm   : ∀ u v : Fin n, adj u v = adj v u
  irrefl : ∀ u : Fin n, adj u u = false

/-- Co-homomorphism `G ≤ H` (a graph homomorphism `Ḡ → H̄`):
    distinct non-adjacent vertices of `G` map to distinct non-adjacent vertices of `H`. -/
def IsCoHom {n m : Nat} (G : SimpleGraph n) (H : SimpleGraph m) (f : Fin n → Fin m) : Prop :=
  ∀ u v : Fin n, u ≠ v → G.adj u v = false → f u ≠ f v ∧ H.adj (f u) (f v) = false

def CoHom {n m : Nat} (G : SimpleGraph n) (H : SimpleGraph m) : Prop :=
  ∃ f : Fin n → Fin m, IsCoHom G H f

def Kbar3 : SimpleGraph 3 where
  adj _ _ := false
  symm _ _ := rfl
  irrefl _ := rfl

def P6 : SimpleGraph 6 where
  adj u v := (u.val + 1 == v.val) || (v.val + 1 == u.val)
  symm := by decide
  irrefl := by decide

def C7 : SimpleGraph 7 where
  adj u v := ((u.val + 1) % 7 == v.val) || ((v.val + 1) % 7 == u.val)
  symm := by decide
  irrefl := by decide

def mapP6ToKbar3 : Fin 6 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨1, by decide⟩
  | ⟨3, _⟩ => ⟨1, by decide⟩
  | ⟨4, _⟩ => ⟨2, by decide⟩
  | ⟨5, _⟩ => ⟨2, by decide⟩

def mapP6ToKbar3Alt : Fin 6 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨1, by decide⟩
  | ⟨5, _⟩ => ⟨1, by decide⟩

def mapKbar3ToP6 : Fin 3 → Fin 6
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩

def mapP6ToC7 : Fin 6 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨4, by decide⟩

theorem isCoHom_P6_Kbar3 : IsCoHom P6 Kbar3 mapP6ToKbar3 := by
  intro u v huv hadj; revert u v huv hadj; decide

theorem isCoHom_P6_Kbar3_alt : IsCoHom P6 Kbar3 mapP6ToKbar3Alt := by
  intro u v huv hadj; revert u v huv hadj; decide

theorem isCoHom_Kbar3_P6 : IsCoHom Kbar3 P6 mapKbar3ToP6 := by
  intro u v huv hadj; revert u v huv hadj; decide

theorem isCoHom_P6_C7 : IsCoHom P6 C7 mapP6ToC7 := by
  intro u v huv hadj; revert u v huv hadj; decide

theorem P6_le_Kbar3 : CoHom P6 Kbar3 := ⟨mapP6ToKbar3, isCoHom_P6_Kbar3⟩
theorem Kbar3_le_P6 : CoHom Kbar3 P6 := ⟨mapKbar3ToP6, isCoHom_Kbar3_P6⟩
theorem P6_le_C7    : CoHom P6 C7    := ⟨mapP6ToC7, isCoHom_P6_C7⟩

/-- Every monotone graph functional satisfies `phi(P_6) = phi(Kbar_3)`. -/
theorem spectral_forces_phi_P6_eq_Kbar3
    (phiP6 phiKbar3 : Q)
    (h1 : CoHom P6 Kbar3 → phiP6 ≤ phiKbar3)
    (h2 : CoHom Kbar3 P6 → phiKbar3 ≤ phiP6) :
    phiP6 ≈ phiKbar3 :=
  Q.equiv_of_le_le (h1 P6_le_Kbar3) (h2 Kbar3_le_P6)

-- ============================================================================
-- Section 3: Exact Polynomial Identity Engine (Coefficient-Table `QForm6`)
-- ============================================================================

/-- Symmetric 21-coefficient quadratic form in 6 integer variables.
    Equality of two `QForm6` records is decided in milliseconds by `decide`! -/
structure QForm6 where
  c00 : Int
  c11 : Int
  c22 : Int
  c33 : Int
  c44 : Int
  c55 : Int
  c01 : Int
  c02 : Int
  c03 : Int
  c04 : Int
  c05 : Int
  c12 : Int
  c13 : Int
  c14 : Int
  c15 : Int
  c23 : Int
  c24 : Int
  c25 : Int
  c34 : Int
  c35 : Int
  c45 : Int
deriving DecidableEq

namespace QForm6

def eval (f : QForm6) (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  f.c00 * (x0 * x0) + f.c11 * (x1 * x1) + f.c22 * (x2 * x2) +
  f.c33 * (x3 * x3) + f.c44 * (x4 * x4) + f.c55 * (x5 * x5) +
  f.c01 * (x0 * x1) + f.c02 * (x0 * x2) + f.c03 * (x0 * x3) +
  f.c04 * (x0 * x4) + f.c05 * (x0 * x5) +
  f.c12 * (x1 * x2) + f.c13 * (x1 * x3) + f.c14 * (x1 * x4) + f.c15 * (x1 * x5) +
  f.c23 * (x2 * x3) + f.c24 * (x2 * x4) + f.c25 * (x2 * x5) +
  f.c34 * (x3 * x4) + f.c35 * (x3 * x5) +
  f.c45 * (x4 * x5)

def add (a b : QForm6) : QForm6 :=
  ⟨a.c00 + b.c00, a.c11 + b.c11, a.c22 + b.c22, a.c33 + b.c33, a.c44 + b.c44, a.c55 + b.c55,
   a.c01 + b.c01, a.c02 + b.c02, a.c03 + b.c03, a.c04 + b.c04, a.c05 + b.c05,
   a.c12 + b.c12, a.c13 + b.c13, a.c14 + b.c14, a.c15 + b.c15,
   a.c23 + b.c23, a.c24 + b.c24, a.c25 + b.c25,
   a.c34 + b.c34, a.c35 + b.c35,
   a.c45 + b.c45⟩

def sub (a b : QForm6) : QForm6 :=
  ⟨a.c00 - b.c00, a.c11 - b.c11, a.c22 - b.c22, a.c33 - b.c33, a.c44 - b.c44, a.c55 - b.c55,
   a.c01 - b.c01, a.c02 - b.c02, a.c03 - b.c03, a.c04 - b.c04, a.c05 - b.c05,
   a.c12 - b.c12, a.c13 - b.c13, a.c14 - b.c14, a.c15 - b.c15,
   a.c23 - b.c23, a.c24 - b.c24, a.c25 - b.c25,
   a.c34 - b.c34, a.c35 - b.c35,
   a.c45 - b.c45⟩

def scale (k : Int) (a : QForm6) : QForm6 :=
  ⟨k * a.c00, k * a.c11, k * a.c22, k * a.c33, k * a.c44, k * a.c55,
   k * a.c01, k * a.c02, k * a.c03, k * a.c04, k * a.c05,
   k * a.c12, k * a.c13, k * a.c14, k * a.c15,
   k * a.c23, k * a.c24, k * a.c25,
   k * a.c34, k * a.c35,
   k * a.c45⟩

/-- `sq a` has coefficients of `(a0*x0 + a1*x1 + a2*x2 + a3*x3 + a4*x4 + a5*x5)^2`. -/
def sq (a0 a1 a2 a3 a4 a5 : Int) : QForm6 :=
  ⟨a0 * a0, a1 * a1, a2 * a2, a3 * a3, a4 * a4, a5 * a5,
   2 * (a0 * a1), 2 * (a0 * a2), 2 * (a0 * a3), 2 * (a0 * a4), 2 * (a0 * a5),
   2 * (a1 * a2), 2 * (a1 * a3), 2 * (a1 * a4), 2 * (a1 * a5),
   2 * (a2 * a3), 2 * (a2 * a4), 2 * (a2 * a5),
   2 * (a3 * a4), 2 * (a3 * a5),
   2 * (a4 * a5)⟩

/-- Helper lemma proving linear combination of two 6-variable sums distributes termwise. -/
private theorem mul_term_eq (a b c d : Int) : (a * b) * (c * d) = (a * c) * (b * d) := by
  simp only [Int.mul_assoc, Int.mul_left_comm]

theorem eval_add (a b : QForm6) (x0 x1 x2 x3 x4 x5 : Int) :
    (add a b).eval x0 x1 x2 x3 x4 x5 =
      a.eval x0 x1 x2 x3 x4 x5 + b.eval x0 x1 x2 x3 x4 x5 := by
  unfold add eval
  simp only [Int.add_mul]
  ac_rfl

theorem eval_sub (a b : QForm6) (x0 x1 x2 x3 x4 x5 : Int) :
    (sub a b).eval x0 x1 x2 x3 x4 x5 =
      a.eval x0 x1 x2 x3 x4 x5 - b.eval x0 x1 x2 x3 x4 x5 := by
  unfold sub eval
  simp only [Int.sub_mul]
  omega

theorem eval_scale (k : Int) (a : QForm6) (x0 x1 x2 x3 x4 x5 : Int) :
    (scale k a).eval x0 x1 x2 x3 x4 x5 =
      k * a.eval x0 x1 x2 x3 x4 x5 := by
  unfold scale eval
  simp only [Int.mul_add, Int.mul_assoc]

theorem eval_sq (a0 a1 a2 a3 a4 a5 x0 x1 x2 x3 x4 x5 : Int) :
    (sq a0 a1 a2 a3 a4 a5).eval x0 x1 x2 x3 x4 x5 =
      (a0 * x0 + a1 * x1 + a2 * x2 + a3 * x3 + a4 * x4 + a5 * x5) *
      (a0 * x0 + a1 * x1 + a2 * x2 + a3 * x3 + a4 * x4 + a5 * x5) := by
  -- Expand RHS step by step using binomial identities `(s + t)^2 = s^2 + 2*(s*t) + t^2`
  -- without blowing up term order!
  have expand2 : ∀ (p q : Int), (p + q) * (p + q) = p * p + 2 * (p * q) + q * q := by
    intro p q
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm q p]
    have h2 : (2 : Int) * (p * q) = p * q + p * q := by
      rw [show (2 : Int) = 1 + 1 by decide, Int.add_mul, Int.one_mul]
    rw [h2]; omega
  let t0 := a0 * x0
  let t1 := a1 * x1
  let t2 := a2 * x2
  let t3 := a3 * x3
  let t4 := a4 * x4
  let t5 := a5 * x5
  have hsq : (t0 + t1 + t2 + t3 + t4 + t5) * (t0 + t1 + t2 + t3 + t4 + t5) =
      t0 * t0 + t1 * t1 + t2 * t2 + t3 * t3 + t4 * t4 + t5 * t5 +
      2 * (t0 * t1) + 2 * (t0 * t2) + 2 * (t0 * t3) + 2 * (t0 * t4) + 2 * (t0 * t5) +
      2 * (t1 * t2) + 2 * (t1 * t3) + 2 * (t1 * t4) + 2 * (t1 * t5) +
      2 * (t2 * t3) + 2 * (t2 * t4) + 2 * (t2 * t5) +
      2 * (t3 * t4) + 2 * (t3 * t5) +
      2 * (t4 * t5) := by
    rw [expand2 (t0 + t1 + t2 + t3 + t4) t5,
        expand2 (t0 + t1 + t2 + t3) t4,
        expand2 (t0 + t1 + t2) t3,
        expand2 (t0 + t1) t2,
        expand2 t0 t1]
    simp only [Int.add_mul, Int.mul_add]
    omega
  change (sq a0 a1 a2 a3 a4 a5).eval x0 x1 x2 x3 x4 x5 =
    (t0 + t1 + t2 + t3 + t4 + t5) * (t0 + t1 + t2 + t3 + t4 + t5)
  rw [hsq]
  unfold sq eval
  dsimp only [t0, t1, t2, t3, t4, t5]
  simp only [mul_term_eq]
  simp only [Int.mul_assoc]
  congr 1 <;> ac_rfl

end QForm6

-- ============================================================================
-- Section 4: Exact `P2-W22-MS-QUAD-47` Objective (`c = 4/7`) & `Kbar_3` = 3
-- ============================================================================

/-- Exact integer-cleared quadratic form `7 * x^T (I + (4/7) A_{P_6}) x`. -/
def quadP6Int (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  7 * (x0 * x0 + x1 * x1 + x2 * x2 + x3 * x3 + x4 * x4 + x5 * x5) +
  8 * (x0 * x1 + x1 * x2 + x2 * x3 + x3 * x4 + x4 * x5)

/-- Exact integer-cleared gradient `(7 * M_{P_6} x)_i` for `i : Fin 6`. -/
def gradP6Int (x0 x1 x2 x3 x4 x5 : Int) : Fin 6 → Int
  | ⟨0, _⟩ => 7 * x0 + 4 * x1
  | ⟨1, _⟩ => 4 * x0 + 7 * x1 + 4 * x2
  | ⟨2, _⟩ => 4 * x1 + 7 * x2 + 4 * x3
  | ⟨3, _⟩ => 4 * x2 + 7 * x3 + 4 * x4
  | ⟨4, _⟩ => 4 * x3 + 7 * x4 + 4 * x5
  | ⟨5, _⟩ => 4 * x4 + 7 * x5

/-- Exact Euler identity: `quadP6Int x = ∑_i x_i * gradP6Int x i`. -/
theorem quadP6Int_eq_dot_grad (x0 x1 x2 x3 x4 x5 : Int) :
    quadP6Int x0 x1 x2 x3 x4 x5 =
      x0 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨0, by decide⟩ +
      x1 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨1, by decide⟩ +
      x2 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨2, by decide⟩ +
      x3 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨3, by decide⟩ +
      x4 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨4, by decide⟩ +
      x5 * gradP6Int x0 x1 x2 x3 x4 x5 ⟨5, by decide⟩ := by
  unfold quadP6Int gradP6Int
  have h8 : ∀ p : Int, 8 * p = 4 * p + 4 * p := fun p => by
    rw [show (8 : Int) = 4 + 4 by decide, Int.add_mul]
  rw [show x0 * (7 * x0 + 4 * x1) = 7 * (x0 * x0) + 4 * (x0 * x1) by
        rw [Int.mul_add]; congr 1 <;> ac_rfl,
      show x1 * (4 * x0 + 7 * x1 + 4 * x2) = 4 * (x0 * x1) + 7 * (x1 * x1) + 4 * (x1 * x2) by
        rw [Int.mul_add, Int.mul_add]; congr 1; congr 1 <;> ac_rfl; ac_rfl,
      show x2 * (4 * x1 + 7 * x2 + 4 * x3) = 4 * (x1 * x2) + 7 * (x2 * x2) + 4 * (x2 * x3) by
        rw [Int.mul_add, Int.mul_add]; congr 1; congr 1 <;> ac_rfl; ac_rfl,
      show x3 * (4 * x2 + 7 * x3 + 4 * x4) = 4 * (x2 * x3) + 7 * (x3 * x3) + 4 * (x3 * x4) by
        rw [Int.mul_add, Int.mul_add]; congr 1; congr 1 <;> ac_rfl; ac_rfl,
      show x4 * (4 * x3 + 7 * x4 + 4 * x5) = 4 * (x3 * x4) + 7 * (x4 * x4) + 4 * (x4 * x5) by
        rw [Int.mul_add, Int.mul_add]; congr 1; congr 1 <;> ac_rfl; ac_rfl,
      show x5 * (4 * x4 + 7 * x5) = 4 * (x4 * x5) + 7 * (x5 * x5) by
        rw [Int.mul_add]; congr 1 <;> ac_rfl]
  simp only [Int.mul_add, h8]
  omega

/-- Exact integer-cleared objective `x^T (I + (4/7) A_{Kbar_3}) x = ∑ x_i^2`. -/
def quadKbar3Int (x0 x1 x2 : Int) : Int :=
  x0 * x0 + x1 * x1 + x2 * x2

/-- Exact global lower bound on `Kbar_3`: `3 * ∑ x_i^2 - (∑ x_i)^2 = ∑ (x_i - x_j)^2`. -/
theorem kbar3_global_identity (x0 x1 x2 : Int) :
    3 * quadKbar3Int x0 x1 x2 - (x0 + x1 + x2) * (x0 + x1 + x2) =
      (x0 - x1) * (x0 - x1) + (x1 - x2) * (x1 - x2) + (x2 - x0) * (x2 - x0) := by
  have sub_sq : ∀ p q : Int, (p - q) * (p - q) = p * p - 2 * (p * q) + q * q := by
    intro p q
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm q p]
    rw [show (2 : Int) * (p * q) = p * q + p * q by
      rw [show (2 : Int) = 1 + 1 by decide, Int.add_mul, Int.one_mul]]
    omega
  have add_sq : ∀ p q : Int, (p + q) * (p + q) = p * p + 2 * (p * q) + q * q := by
    intro p q
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm q p]
    rw [show (2 : Int) * (p * q) = p * q + p * q by
      rw [show (2 : Int) = 1 + 1 by decide, Int.add_mul, Int.one_mul]]
    omega
  have m3 : ∀ p : Int, 3 * p = p + p + p := fun p => by
    rw [show (3 : Int) = 1 + 1 + 1 by decide, Int.add_mul, Int.add_mul, Int.one_mul]
  have m2 : ∀ p : Int, 2 * p = p + p := fun p => by
    rw [show (2 : Int) = 1 + 1 by decide, Int.add_mul, Int.one_mul]
  unfold quadKbar3Int
  rw [add_sq (x0 + x1) x2, add_sq x0 x1, sub_sq x0 x1, sub_sq x1 x2, sub_sq x2 x0]
  rw [Int.mul_add, Int.add_mul, m3, m3]
  simp only [m2, Int.mul_comm x2 x0]
  omega

theorem kbar3_global_lb_int (x0 x1 x2 : Int) :
    (x0 + x1 + x2) * (x0 + x1 + x2) ≤ 3 * quadKbar3Int x0 x1 x2 := by
  have hid := kbar3_global_identity x0 x1 x2
  have s1 := int_sq_nonneg (x0 - x1)
  have s2 := int_sq_nonneg (x1 - x2)
  have s3 := int_sq_nonneg (x2 - x0)
  omega

theorem kbar3_attained_uniform :
    quadKbar3Int 1 1 1 = 3 ∧ 1 + 1 + 1 = 3 := by decide

/-- Rational objective on `Kbar_3`: `q(Kbar_3, x) = x_0^2 + x_1^2 + x_2^2`. -/
def qKbar3 (x : Fin 3 → Q) : Q :=
  Q.add (Q.add (Q.mul (x ⟨0, by decide⟩) (x ⟨0, by decide⟩))
               (Q.mul (x ⟨1, by decide⟩) (x ⟨1, by decide⟩)))
        (Q.mul (x ⟨2, by decide⟩) (x ⟨2, by decide⟩))

def sum3 (x : Fin 3 → Q) : Q :=
  Q.add (Q.add (x ⟨0, by decide⟩) (x ⟨1, by decide⟩)) (x ⟨2, by decide⟩)

def oneThird : Q := Q.ofFrac 1 3 (by decide)

/-- Global `Kbar_3` optimality over ALL rational vectors `x ∈ Δ_3`. -/
theorem qKbar3_ge_one_third (x : Fin 3 → Q) (hsum : sum3 x ≈ Q.one) :
    oneThird ≤ qKbar3 x := by
  let a0 := (x ⟨0, by decide⟩).num
  let a1 := (x ⟨1, by decide⟩).num
  let a2 := (x ⟨2, by decide⟩).num
  let d0 := (x ⟨0, by decide⟩).denI
  let d1 := (x ⟨1, by decide⟩).denI
  let d2 := (x ⟨2, by decide⟩).denI
  let n0 : Int := a0 * (d1 * d2)
  let n1 : Int := a1 * (d0 * d2)
  let n2 : Int := a2 * (d0 * d1)
  let D  : Int := d0 * d1 * d2
  have hs_raw : (a0 * d1 + a1 * d0) * d2 + a2 * (d0 * d1) = d0 * d1 * d2 := by
    have h := hsum
    unfold sum3 Q.equiv Q.add Q.one Q.ofInt at h
    have h' : ((a0 * d1 + a1 * d0) * d2 + a2 * (d0 * d1)) * 1 = 1 * (d0 * d1 * d2) := by
      simpa only [Q.denI, a0, a1, a2, d0, d1, d2, int_ofNat_mul, show Int.ofNat 1 = (1 : Int) from rfl] using h
    simpa only [Int.mul_one, Int.one_mul] using h'
  have hs : n0 + n1 + n2 = D := by
    rw [show D = d0 * d1 * d2 from rfl, ← hs_raw, Int.add_mul]
    congr 1; congr 1 <;> ac_rfl
  have hlb : D * D ≤ 3 * (n0 * n0 + n1 * n1 + n2 * n2) := by
    rw [← hs]
    exact kbar3_global_lb_int n0 n1 n2
  have hsq_eq : ∀ (p q : Int), (p * q) * (p * q) = (p * p) * (q * q) := fun p q => by ac_rfl
  show (1 : Int) * (qKbar3 x).denI ≤ (qKbar3 x).num * (3 : Int)
  have hden : (qKbar3 x).denI = D * D := by
    unfold qKbar3
    simp only [Q.denI_add, Q.denI_mul]
    change (d0 * d0 * (d1 * d1)) * (d2 * d2) = (d0 * d1 * d2) * (d0 * d1 * d2)
    ac_rfl
  have hnum : (qKbar3 x).num = n0 * n0 + n1 * n1 + n2 * n2 := by
    unfold qKbar3 Q.add Q.mul
    simp only [Int.add_mul]
    have h0 := hsq_eq a0 (d1 * d2)
    have h1 := hsq_eq a1 (d0 * d2)
    have h2 := hsq_eq a2 (d0 * d1)
    have heq :
        (a0 * a0 * (d1 * d1) * (d2 * d2) + a1 * a1 * (d0 * d0) * (d2 * d2)) +
        a2 * a2 * (d0 * d0 * (d1 * d1)) =
        (a0 * (d1 * d2)) * (a0 * (d1 * d2)) +
        (a1 * (d0 * d2)) * (a1 * (d0 * d2)) +
        (a2 * (d0 * d1)) * (a2 * (d0 * d1)) := by
      rw [h0, h1, h2]
      congr 1
      · congr 1
        · ac_rfl
        · ac_rfl
      · ac_rfl
    simpa only [Q.denI, a0, a1, a2, d0, d1, d2, n0, n1, n2, int_ofNat_mul, Int.add_mul] using heq
  rw [hden, hnum, Int.one_mul, Int.mul_comm _ 3]
  exact hlb

def uKbar3 : Fin 3 → Q := fun _ => oneThird

theorem qKbar3_uniform : qKbar3 uKbar3 ≈ oneThird := by decide
theorem sum3_uniform : sum3 uKbar3 ≈ Q.one := by decide

-- ============================================================================
-- Section 5: Exact Witness `x* = (61,0,49,21,21,49)/201`, Mirror `y*`, and KKT
-- ============================================================================

def qTarget : Q := Q.ofFrac 61 201 (by decide)
def phiTarget : Q := Q.ofFrac 201 61 (by decide)
def gradOff : Q := Q.ofFrac 440 1407 (by decide)
def kktGap : Q := Q.ofFrac 13 1407 (by decide)

def xStarNum : Fin 6 → Int
  | ⟨0, _⟩ => 61
  | ⟨1, _⟩ => 0
  | ⟨2, _⟩ => 49
  | ⟨3, _⟩ => 21
  | ⟨4, _⟩ => 21
  | ⟨5, _⟩ => 49

def yStarNum : Fin 6 → Int
  | ⟨0, _⟩ => 49
  | ⟨1, _⟩ => 21
  | ⟨2, _⟩ => 21
  | ⟨3, _⟩ => 49
  | ⟨4, _⟩ => 0
  | ⟨5, _⟩ => 61

def xStar (i : Fin 6) : Q := Q.ofFrac (xStarNum i) 201 (by decide)
def yStar (i : Fin 6) : Q := Q.ofFrac (yStarNum i) 201 (by decide)

/-- Exact rational objective `q(P_6, x) = x^T (I + (4/7) A_{P_6}) x` for `x : Fin 6 → Q`. -/
def qP6 (x : Fin 6 → Q) : Q :=
  let x0 := x ⟨0, by decide⟩; let x1 := x ⟨1, by decide⟩; let x2 := x ⟨2, by decide⟩
  let x3 := x ⟨3, by decide⟩; let x4 := x ⟨4, by decide⟩; let x5 := x ⟨5, by decide⟩
  let diag := Q.add (Q.add (Q.add (Q.mul x0 x0) (Q.mul x1 x1)) (Q.add (Q.mul x2 x2) (Q.mul x3 x3)))
                    (Q.add (Q.mul x4 x4) (Q.mul x5 x5))
  let edges := Q.add (Q.add (Q.add (Q.mul x0 x1) (Q.mul x1 x2)) (Q.add (Q.mul x2 x3) (Q.mul x3 x4)))
                     (Q.mul x4 x5)
  Q.add diag (Q.mul (Q.ofFrac 8 7 (by decide)) edges)

/-- Exact rational gradient component `(M_{P_6} x)_i` with `M_{P_6} = I + (4/7) A_{P_6}`. -/
def gradP6 (x : Fin 6 → Q) : Fin 6 → Q
  | ⟨0, _⟩ => Q.add (x ⟨0, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (x ⟨1, by decide⟩))
  | ⟨1, _⟩ => Q.add (x ⟨1, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (Q.add (x ⟨0, by decide⟩) (x ⟨2, by decide⟩)))
  | ⟨2, _⟩ => Q.add (x ⟨2, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (Q.add (x ⟨1, by decide⟩) (x ⟨3, by decide⟩)))
  | ⟨3, _⟩ => Q.add (x ⟨3, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (Q.add (x ⟨2, by decide⟩) (x ⟨4, by decide⟩)))
  | ⟨4, _⟩ => Q.add (x ⟨4, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (Q.add (x ⟨3, by decide⟩) (x ⟨5, by decide⟩)))
  | ⟨5, _⟩ => Q.add (x ⟨5, by decide⟩) (Q.mul (Q.ofFrac 4 7 (by decide)) (x ⟨4, by decide⟩))

def sum6 (x : Fin 6 → Q) : Q :=
  Q.add (Q.add (Q.add (x ⟨0, by decide⟩) (x ⟨1, by decide⟩)) (Q.add (x ⟨2, by decide⟩) (x ⟨3, by decide⟩)))
        (Q.add (x ⟨4, by decide⟩) (x ⟨5, by decide⟩))

def InSimplex6 (x : Fin 6 → Q) : Prop :=
  (∀ i : Fin 6, Q.zero ≤ x i) ∧ sum6 x ≈ Q.one

theorem xStarNum_sum :
    xStarNum ⟨0, by decide⟩ + xStarNum ⟨1, by decide⟩ + xStarNum ⟨2, by decide⟩ +
    xStarNum ⟨3, by decide⟩ + xStarNum ⟨4, by decide⟩ + xStarNum ⟨5, by decide⟩ = 201 := by
  decide

theorem xStarNum_nonneg : ∀ i : Fin 6, 0 ≤ xStarNum i := by decide
theorem yStarNum_nonneg : ∀ i : Fin 6, 0 ≤ yStarNum i := by decide

theorem xStar_inSimplex : InSimplex6 xStar := ⟨by decide, by decide⟩
theorem yStar_inSimplex : InSimplex6 yStar := ⟨by decide, by decide⟩

theorem quadP6Int_xStar : quadP6Int 61 0 49 21 21 49 = 61 * 201 * 7 := by decide
theorem quadP6Int_yStar : quadP6Int 49 21 21 49 0 61 = 61 * 201 * 7 := by decide

/-- Exact rational objective evaluation: `q(P_6, x*) = 61/201` and `q(P_6, y*) = 61/201`. -/
theorem qP6_xStar : qP6 xStar ≈ qTarget := by decide
theorem qP6_yStar : qP6 yStar ≈ qTarget := by decide

/-- Exact cleared-integer KKT gradient `7 * 201 * (M_{P_6} x*)_i = [427, 440, 427, 427, 427, 427]`. -/
theorem gradP6Int_xStar_0 : gradP6Int 61 0 49 21 21 49 ⟨0, by decide⟩ = 427 := by decide
theorem gradP6Int_xStar_1 : gradP6Int 61 0 49 21 21 49 ⟨1, by decide⟩ = 440 := by decide
theorem gradP6Int_xStar_2 : gradP6Int 61 0 49 21 21 49 ⟨2, by decide⟩ = 427 := by decide
theorem gradP6Int_xStar_3 : gradP6Int 61 0 49 21 21 49 ⟨3, by decide⟩ = 427 := by decide
theorem gradP6Int_xStar_4 : gradP6Int 61 0 49 21 21 49 ⟨4, by decide⟩ = 427 := by decide
theorem gradP6Int_xStar_5 : gradP6Int 61 0 49 21 21 49 ⟨5, by decide⟩ = 427 := by decide

/-- Exact rational KKT gradient `M_{P_6} x*`:
    support coordinates `{0,2,3,4,5}` equal `61/201`, off-support `{1}` equals `440/1407`. -/
theorem gradP6_xStar_0 : gradP6 xStar ⟨0, by decide⟩ ≈ qTarget := by decide
theorem gradP6_xStar_1 : gradP6 xStar ⟨1, by decide⟩ ≈ gradOff := by decide
theorem gradP6_xStar_2 : gradP6 xStar ⟨2, by decide⟩ ≈ qTarget := by decide
theorem gradP6_xStar_3 : gradP6 xStar ⟨3, by decide⟩ ≈ qTarget := by decide
theorem gradP6_xStar_4 : gradP6 xStar ⟨4, by decide⟩ ≈ qTarget := by decide
theorem gradP6_xStar_5 : gradP6 xStar ⟨5, by decide⟩ ≈ qTarget := by decide

theorem gradOff_eq_qTarget_plus_gap : gradOff ≈ Q.add qTarget kktGap := by decide
theorem kktGap_pos : Q.zero < kktGap := by decide
theorem gradOff_gt_qTarget : qTarget < gradOff := by decide

/-- Full KKT optimality bundle for `x*` on `P_6` (`c = 4/7`). -/
theorem kkt_xStar_dual_feas : ∀ i : Fin 6, qTarget ≤ gradP6 xStar i := by decide
theorem kkt_xStar_support_eq : ∀ i : Fin 6, Q.zero < xStar i → gradP6 xStar i ≈ qTarget := by decide
theorem kkt_xStar_comp_slack :
    ∀ i : Fin 6, Q.mul (xStar i) (Q.sub (gradP6 xStar i) qTarget) ≈ Q.zero := by decide

/-- Full KKT optimality bundle for mirror witness `y* = (49,21,21,49,0,61)/201`. -/
theorem gradP6_yStar_0 : gradP6 yStar ⟨0, by decide⟩ ≈ qTarget := by decide
theorem gradP6_yStar_1 : gradP6 yStar ⟨1, by decide⟩ ≈ qTarget := by decide
theorem gradP6_yStar_2 : gradP6 yStar ⟨2, by decide⟩ ≈ qTarget := by decide
theorem gradP6_yStar_3 : gradP6 yStar ⟨3, by decide⟩ ≈ qTarget := by decide
theorem gradP6_yStar_4 : gradP6 yStar ⟨4, by decide⟩ ≈ gradOff := by decide
theorem gradP6_yStar_5 : gradP6 yStar ⟨5, by decide⟩ ≈ qTarget := by decide

theorem kkt_yStar_dual_feas : ∀ i : Fin 6, qTarget ≤ gradP6 yStar i := by decide
theorem kkt_yStar_support_eq : ∀ i : Fin 6, Q.zero < yStar i → gradP6 yStar i ≈ qTarget := by decide
theorem kkt_yStar_comp_slack :
    ∀ i : Fin 6, Q.mul (yStar i) (Q.sub (gradP6 yStar i) qTarget) ≈ Q.zero := by decide

/-- First-order variational inequality on all of `Δ_6` (in cleared integers):
    `∑ n_i * (gradP6Int x* i - 427) = 13 * n_1 ≥ 0`. -/
theorem variational_ineq_xStar_int (n0 n1 n2 n3 n4 n5 : Int) (h1 : 0 ≤ n1) :
    0 ≤
      n0 * (gradP6Int 61 0 49 21 21 49 ⟨0, by decide⟩ - 427) +
      n1 * (gradP6Int 61 0 49 21 21 49 ⟨1, by decide⟩ - 427) +
      n2 * (gradP6Int 61 0 49 21 21 49 ⟨2, by decide⟩ - 427) +
      n3 * (gradP6Int 61 0 49 21 21 49 ⟨3, by decide⟩ - 427) +
      n4 * (gradP6Int 61 0 49 21 21 49 ⟨4, by decide⟩ - 427) +
      n5 * (gradP6Int 61 0 49 21 21 49 ⟨5, by decide⟩ - 427) := by
  rw [gradP6Int_xStar_0, gradP6Int_xStar_1, gradP6Int_xStar_2,
      gradP6Int_xStar_3, gradP6Int_xStar_4, gradP6Int_xStar_5]
  omega

-- ============================================================================
-- Section 6: Global Optimality & Exact Minimizer Classification on ALL of `Δ_6`
-- ============================================================================

/-
  Centrosymmetric variables:
    u0 = x0 + x5, u1 = x1 + x4, u2 = x2 + x3
    v0 = x0 - x5, v1 = x1 - x4, v2 = x2 - x3
  Rank-4 exact rational SOS forms (cleared to `Int`):
    p1 = 60*u1 - 7*u0 - 7*u2 = -7*x0 + 60*x1 - 7*x2 - 7*x3 + 60*x4 - 7*x5
    p2 =  7*u0 - 11*u2        =  7*x0 +  0*x1 - 11*x2 - 11*x3 +  0*x4 +  7*x5
    m1 =  7*v0 +  4*v1        =  7*x0 +  4*x1 +  0*x2 +  0*x3 -  4*x4 -  7*x5
    m2 =  4*v1 +  3*v2        =  0*x0 +  4*x1 +  3*x2 -  3*x3 -  4*x4 +  0*x5
  Common denominator: D = 118188 = 84 * 1407.
    118188 / 7 = 16884, 118188 / 201 = 588, 588 * 61 = 35868.
-/

def sosP1 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  (-7) * x0 + 60 * x1 + (-7) * x2 + (-7) * x3 + 60 * x4 + (-7) * x5

def sosP2 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  7 * x0 + 0 * x1 + (-11) * x2 + (-11) * x3 + 0 * x4 + 7 * x5

def sosM1 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  7 * x0 + 4 * x1 + 0 * x2 + 0 * x3 + (-4) * x4 + (-7) * x5

def sosM2 (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  0 * x0 + 4 * x1 + 3 * x2 + (-3) * x3 + (-4) * x4 + 0 * x5

def sosRHS (x0 x1 x2 x3 x4 x5 : Int) : Int :=
  let p1 := sosP1 x0 x1 x2 x3 x4 x5
  let p2 := sosP2 x0 x1 x2 x3 x4 x5
  let m1 := sosM1 x0 x1 x2 x3 x4 x5
  let m2 := sosM2 x0 x1 x2 x3 x4 x5
  ((5 * (p1 * p1) + 469 * (p2 * p2)) + (1206 * (m1 * m1) + 2814 * (m2 * m2))) + 20904 * (x1 * x4)

def qformP6 : QForm6 :=
  ⟨7, 7, 7, 7, 7, 7,
   8, 0, 0, 0, 0,
   8, 0, 0, 0,
   8, 0, 0,
   8, 0,
   8⟩

def qformCross14 : QForm6 :=
  ⟨0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0,
   0, 0, 1, 0,
   0, 0, 0,
   0, 0,
   0⟩

def lhsForm : QForm6 :=
  QForm6.sub (QForm6.scale 16884 qformP6)
             (QForm6.scale 35868 (QForm6.sq 1 1 1 1 1 1))

def rhsForm : QForm6 :=
  QForm6.add
    (QForm6.add
      (QForm6.add (QForm6.scale 5 (QForm6.sq (-7) 60 (-7) (-7) 60 (-7)))
                  (QForm6.scale 469 (QForm6.sq 7 0 (-11) (-11) 0 7)))
      (QForm6.add (QForm6.scale 1206 (QForm6.sq 7 4 0 0 (-4) (-7)))
                  (QForm6.scale 2814 (QForm6.sq 0 4 3 (-3) (-4) 0))))
    (QForm6.scale 20904 qformCross14)

theorem lhsForm_eq_rhsForm : lhsForm = rhsForm := by decide

private theorem eval_qformP6 (x0 x1 x2 x3 x4 x5 : Int) :
    qformP6.eval x0 x1 x2 x3 x4 x5 = quadP6Int x0 x1 x2 x3 x4 x5 := by
  unfold qformP6 QForm6.eval quadP6Int
  simp only [Int.zero_mul, Int.add_zero, Int.mul_add]
  ac_rfl

private theorem eval_qformCross14 (x0 x1 x2 x3 x4 x5 : Int) :
    qformCross14.eval x0 x1 x2 x3 x4 x5 = x1 * x4 := by
  unfold qformCross14 QForm6.eval
  simp only [Int.zero_mul, Int.one_mul, Int.zero_add, Int.add_zero]

/-- Exact polynomial identity certifying global optimality of `61/201` on `Δ_6`.
    Proved instantaneously for ALL `x0..x5 : Int` via 21-coefficient equality! -/
theorem p6_global_sos_identity (x0 x1 x2 x3 x4 x5 : Int) :
    16884 * quadP6Int x0 x1 x2 x3 x4 x5 -
      35868 * ((x0 + x1 + x2 + x3 + x4 + x5) * (x0 + x1 + x2 + x3 + x4 + x5)) =
    sosRHS x0 x1 x2 x3 x4 x5 := by
  have heq := congrArg (fun f => f.eval x0 x1 x2 x3 x4 x5) lhsForm_eq_rhsForm
  unfold lhsForm rhsForm at heq
  simp only [QForm6.eval_sub, QForm6.eval_add, QForm6.eval_scale, QForm6.eval_sq,
             eval_qformP6, eval_qformCross14, Int.one_mul] at heq
  exact heq

/-- Every nonnegative integer 6-tuple satisfies the cleared-denominator lower bound. -/
theorem p6_global_lb_int (x0 x1 x2 x3 x4 x5 : Int) (hx1 : 0 ≤ x1) (hx4 : 0 ≤ x4) :
    35868 * (x0 + x1 + x2 + x3 + x4 + x5) * (x0 + x1 + x2 + x3 + x4 + x5) ≤
      16884 * quadP6Int x0 x1 x2 x3 x4 x5 := by
  have hid := p6_global_sos_identity x0 x1 x2 x3 x4 x5
  rw [← Int.mul_assoc 35868] at hid
  let p1 := sosP1 x0 x1 x2 x3 x4 x5
  let p2 := sosP2 x0 x1 x2 x3 x4 x5
  let m1 := sosM1 x0 x1 x2 x3 x4 x5
  let m2 := sosM2 x0 x1 x2 x3 x4 x5
  have h1 : 0 ≤ p1 * p1 := int_sq_nonneg p1
  have h2 : 0 ≤ p2 * p2 := int_sq_nonneg p2
  have h3 : 0 ≤ m1 * m1 := int_sq_nonneg m1
  have h4 : 0 ≤ m2 * m2 := int_sq_nonneg m2
  have h5 : 0 ≤ x1 * x4 := Int.mul_nonneg hx1 hx4
  have hrhs : 0 ≤ sosRHS x0 x1 x2 x3 x4 x5 := by
    change 0 ≤ ((5 * (p1 * p1) + 469 * (p2 * p2)) + (1206 * (m1 * m1) + 2814 * (m2 * m2))) + 20904 * (x1 * x4)
    omega
  omega

private theorem p6_lin_u0 (x0 x2 x3 x5 : Int)
    (hp2' : 7 * x0 + (-11) * x2 + (-11) * x3 + 7 * x5 = 0) :
    7 * (x0 + x5) = 11 * (x2 + x3) := by
  omega

private theorem p6_lin_u1 (x0 x1 x2 x3 x4 x5 : Int)
    (hp1' : (-7) * x0 + 60 * x1 + (-7) * x2 + (-7) * x3 + 60 * x4 + (-7) * x5 = 0)
    (hp2' : 7 * x0 + (-11) * x2 + (-11) * x3 + 7 * x5 = 0) :
    10 * (x1 + x4) = 3 * (x2 + x3) := by
  omega

private theorem p6_lin_u2 (x0 x1 x2 x3 x4 x5 S : Int)
    (hsum : x0 + x1 + x2 + x3 + x4 + x5 = S)
    (hu0 : 7 * (x0 + x5) = 11 * (x2 + x3))
    (hu1 : 10 * (x1 + x4) = 3 * (x2 + x3)) :
    201 * (x2 + x3) = 70 * S := by
  omega

private theorem p6_lin_v0 (x0 x1 x4 x5 : Int)
    (hm1' : 7 * x0 + 4 * x1 + (-4) * x4 + (-7) * x5 = 0) :
    7 * (x0 - x5) = -4 * (x1 - x4) := by
  omega

private theorem p6_lin_v2 (x1 x2 x3 x4 : Int)
    (hm2' : 4 * x1 + 3 * x2 + (-3) * x3 + (-4) * x4 = 0) :
    3 * (x2 - x3) = -4 * (x1 - x4) := by
  omega

/-- Exact uniqueness in integers: equality holds iff the vector is a scalar multiple
    of `(61,0,49,21,21,49)` or `(49,21,21,49,0,61)`. -/
theorem p6_global_eq_iff_int (x0 x1 x2 x3 x4 x5 S : Int)
    (hx1 : 0 ≤ x1) (hx4 : 0 ≤ x4)
    (hsum : x0 + x1 + x2 + x3 + x4 + x5 = S)
    (heq : 16884 * quadP6Int x0 x1 x2 x3 x4 x5 = 35868 * S * S) :
    (201 * x0 = 61 * S ∧ 201 * x1 = 0 ∧ 201 * x2 = 49 * S ∧
     201 * x3 = 21 * S ∧ 201 * x4 = 21 * S ∧ 201 * x5 = 49 * S) ∨
    (201 * x0 = 49 * S ∧ 201 * x1 = 21 * S ∧ 201 * x2 = 21 * S ∧
     201 * x3 = 49 * S ∧ 201 * x4 = 0 ∧ 201 * x5 = 61 * S) := by
  have hid := p6_global_sos_identity x0 x1 x2 x3 x4 x5
  rw [← Int.mul_assoc 35868, hsum] at hid
  let p1 := sosP1 x0 x1 x2 x3 x4 x5
  let p2 := sosP2 x0 x1 x2 x3 x4 x5
  let m1 := sosM1 x0 x1 x2 x3 x4 x5
  let m2 := sosM2 x0 x1 x2 x3 x4 x5
  have h1 : 0 ≤ p1 * p1 := int_sq_nonneg p1
  have h2 : 0 ≤ p2 * p2 := int_sq_nonneg p2
  have h3 : 0 ≤ m1 * m1 := int_sq_nonneg m1
  have h4 : 0 ≤ m2 * m2 := int_sq_nonneg m2
  have h5 : 0 ≤ x1 * x4 := Int.mul_nonneg hx1 hx4
  have hzero : ((5 * (p1 * p1) + 469 * (p2 * p2)) + (1206 * (m1 * m1) + 2814 * (m2 * m2))) + 20904 * (x1 * x4) = 0 := by
    change sosRHS x0 x1 x2 x3 x4 x5 = 0
    omega
  have hp1 : p1 = 0 := (Int.mul_eq_zero.mp (by omega : p1 * p1 = 0)).elim id id
  have hp2 : p2 = 0 := (Int.mul_eq_zero.mp (by omega : p2 * p2 = 0)).elim id id
  have hm1 : m1 = 0 := (Int.mul_eq_zero.mp (by omega : m1 * m1 = 0)).elim id id
  have hm2 : m2 = 0 := (Int.mul_eq_zero.mp (by omega : m2 * m2 = 0)).elim id id
  have hx14 : x1 * x4 = 0 := by omega
  have hp1' : (-7) * x0 + 60 * x1 + (-7) * x2 + (-7) * x3 + 60 * x4 + (-7) * x5 = 0 := hp1
  have hp2' : 7 * x0 + (-11) * x2 + (-11) * x3 + 7 * x5 = 0 := by
    have htmp : 7 * x0 + 0 * x1 + (-11) * x2 + (-11) * x3 + 0 * x4 + 7 * x5 = 0 := hp2
    simpa only [Int.zero_mul, Int.add_zero, Int.zero_add] using htmp
  have hm1' : 7 * x0 + 4 * x1 + (-4) * x4 + (-7) * x5 = 0 := by
    have htmp : 7 * x0 + 4 * x1 + 0 * x2 + 0 * x3 + (-4) * x4 + (-7) * x5 = 0 := hm1
    simpa only [Int.zero_mul, Int.add_zero, Int.zero_add] using htmp
  have hm2' : 4 * x1 + 3 * x2 + (-3) * x3 + (-4) * x4 = 0 := by
    have htmp : 0 * x0 + 4 * x1 + 3 * x2 + (-3) * x3 + (-4) * x4 + 0 * x5 = 0 := hm2
    simpa only [Int.zero_mul, Int.add_zero, Int.zero_add] using htmp
  have hu0 : 7 * (x0 + x5) = 11 * (x2 + x3) := p6_lin_u0 x0 x2 x3 x5 hp2'
  have hu1 : 10 * (x1 + x4) = 3 * (x2 + x3) := p6_lin_u1 x0 x1 x2 x3 x4 x5 hp1' hp2'
  have hu2 : 201 * (x2 + x3) = 70 * S := p6_lin_u2 x0 x1 x2 x3 x4 x5 S hsum hu0 hu1
  have hv0 : 7 * (x0 - x5) = -4 * (x1 - x4) := p6_lin_v0 x0 x1 x4 x5 hm1'
  have hv2 : 3 * (x2 - x3) = -4 * (x1 - x4) := p6_lin_v2 x1 x2 x3 x4 hm2'
  clear hid hzero h1 h2 h3 h4 h5 hp1 hp2 hm1 hm2 hp1' hp2' hm1' hm2' p1 p2 m1 m2 hx1 hx4 heq
  have hu0S : 201 * (x0 + x5) = 110 * S := by
    have h7 : 7 * (201 * (x0 + x5)) = 11 * (201 * (x2 + x3)) := by
      calc 7 * (201 * (x0 + x5)) = 201 * (7 * (x0 + x5)) := by ac_rfl
        _ = 201 * (11 * (x2 + x3)) := by rw [hu0]
        _ = 11 * (201 * (x2 + x3)) := by ac_rfl
    rw [hu2] at h7
    omega
  have hu1S : 201 * (x1 + x4) = 21 * S := by
    have h10 : 10 * (201 * (x1 + x4)) = 3 * (201 * (x2 + x3)) := by
      calc 10 * (201 * (x1 + x4)) = 201 * (10 * (x1 + x4)) := by ac_rfl
        _ = 201 * (3 * (x2 + x3)) := by rw [hu1]
        _ = 3 * (201 * (x2 + x3)) := by ac_rfl
    rw [hu2] at h10
    omega
  have div_eq_cancel : ∀ {k a b : Int}, 0 < k → k * a = k * b → a = b :=
    fun hk hab => int_mul_left_cancel_pos hk (Int.le_of_eq hab) |> fun h1 =>
      Int.le_antisymm h1 (int_mul_left_cancel_pos hk (Int.le_of_eq hab.symm))
  have pair_solve : ∀ {a b p q : Int}, 201 * (a + b) = p → 201 * (a - b) = q →
      2 * (201 * a) = p + q ∧ 2 * (201 * b) = p - q := by
    intro a b p q h1 h2
    exact ⟨by rw [← h1, ← h2, Int.mul_add, Int.mul_sub]; omega,
           by rw [← h1, ← h2, Int.mul_add, Int.mul_sub]; omega⟩
  have htwo_pos : (0 : Int) < 2 := by decide
  rcases Int.mul_eq_zero.mp hx14 with h1z | h4z
  · left
    have h4S : 201 * x4 = 21 * S := by rw [h1z, Int.zero_add] at hu1S; exact hu1S
    have hd0 : 201 * (x0 - x5) = 12 * S := by
      have h7 : 7 * (201 * (x0 - x5)) = 7 * (12 * S) := by
        calc 7 * (201 * (x0 - x5)) = 201 * (7 * (x0 - x5)) := by ac_rfl
          _ = 201 * (-4 * (x1 - x4)) := by rw [hv0]
          _ = 4 * (201 * x4) := by rw [h1z]; simp only [Int.zero_sub, Int.neg_mul_neg]; ac_rfl
          _ = 4 * (21 * S) := by rw [h4S]
          _ = 7 * (12 * S) := by rw [← Int.mul_assoc, ← Int.mul_assoc]; rfl
      exact div_eq_cancel (by decide : (0 : Int) < 7) h7
    have hd2 : 201 * (x2 - x3) = 28 * S := by
      have h3 : 3 * (201 * (x2 - x3)) = 3 * (28 * S) := by
        calc 3 * (201 * (x2 - x3)) = 201 * (3 * (x2 - x3)) := by ac_rfl
          _ = 201 * (-4 * (x1 - x4)) := by rw [hv2]
          _ = 4 * (201 * x4) := by rw [h1z]; simp only [Int.zero_sub, Int.neg_mul_neg]; ac_rfl
          _ = 4 * (21 * S) := by rw [h4S]
          _ = 3 * (28 * S) := by rw [← Int.mul_assoc, ← Int.mul_assoc]; rfl
      exact div_eq_cancel (by decide : (0 : Int) < 3) h3
    have ⟨h0_2, h5_2⟩ := pair_solve hu0S hd0
    have ⟨h2_2, h3_2⟩ := pair_solve hu2 hd2
    refine ⟨div_eq_cancel htwo_pos (h0_2.trans (by omega)),
            by rw [h1z]; rfl,
            div_eq_cancel htwo_pos (h2_2.trans (by omega)),
            div_eq_cancel htwo_pos (h3_2.trans (by omega)),
            h4S,
            div_eq_cancel htwo_pos (h5_2.trans (by omega))⟩
  · right
    have h1S : 201 * x1 = 21 * S := by rw [h4z, Int.add_zero] at hu1S; exact hu1S
    have hd0 : 201 * (x0 - x5) = -12 * S := by
      have h7 : 7 * (201 * (x0 - x5)) = 7 * (-12 * S) := by
        calc 7 * (201 * (x0 - x5)) = 201 * (7 * (x0 - x5)) := by ac_rfl
          _ = 201 * (-4 * (x1 - x4)) := by rw [hv0]
          _ = -4 * (201 * x1) := by rw [h4z, Int.sub_zero]; ac_rfl
          _ = -4 * (21 * S) := by rw [h1S]
          _ = 7 * (-12 * S) := by rw [← Int.mul_assoc, ← Int.mul_assoc]; rfl
      exact div_eq_cancel (by decide : (0 : Int) < 7) h7
    have hd2 : 201 * (x2 - x3) = -28 * S := by
      have h3 : 3 * (201 * (x2 - x3)) = 3 * (-28 * S) := by
        calc 3 * (201 * (x2 - x3)) = 201 * (3 * (x2 - x3)) := by ac_rfl
          _ = 201 * (-4 * (x1 - x4)) := by rw [hv2]
          _ = -4 * (201 * x1) := by rw [h4z, Int.sub_zero]; ac_rfl
          _ = -4 * (21 * S) := by rw [h1S]
          _ = 3 * (-28 * S) := by rw [← Int.mul_assoc, ← Int.mul_assoc]; rfl
      exact div_eq_cancel (by decide : (0 : Int) < 3) h3
    have ⟨h0_2, h5_2⟩ := pair_solve hu0S hd0
    have ⟨h2_2, h3_2⟩ := pair_solve hu2 hd2
    refine ⟨div_eq_cancel htwo_pos (h0_2.trans (by omega)),
            h1S,
            div_eq_cancel htwo_pos (h2_2.trans (by omega)),
            div_eq_cancel htwo_pos (h3_2.trans (by omega)),
            by rw [h4z]; rfl,
            div_eq_cancel htwo_pos (h5_2.trans (by omega))⟩

/-- Exact rational lower bound from any common-denominator representation `x_i = n_i / D`. -/
theorem qP6_ge_61_201_of_repr (n : Fin 6 → Int) (D : Int) (hD : 0 < D)
    (hnn : ∀ i : Fin 6, 0 ≤ n i)
    (hsum : n ⟨0, by decide⟩ + n ⟨1, by decide⟩ + n ⟨2, by decide⟩ +
            n ⟨3, by decide⟩ + n ⟨4, by decide⟩ + n ⟨5, by decide⟩ = D) :
    qTarget ≤ Q.ofFrac (quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
                                  (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩))
                       (7 * (D * D).toNat)
                       (by
                         have hDD : 0 < D * D := Int.mul_pos hD hD
                         exact Nat.mul_pos (by decide) (by omega)) := by
  have hDD : 0 < D * D := Int.mul_pos hD hD
  have hto : Int.ofNat (7 * (D * D).toNat) = 7 * (D * D) := by
    have ht : Int.ofNat (D * D).toNat = D * D := int_ofNat_toNat (Int.le_of_lt hDD)
    have hm : Int.ofNat (7 * (D * D).toNat) = Int.ofNat 7 * Int.ofNat (D * D).toNat :=
      int_ofNat_mul 7 (D * D).toNat
    rw [hm, ht]
    rfl
  show (61 : Int) * Int.ofNat (7 * (D * D).toNat) ≤
    quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
              (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩) * (201 : Int)
  rw [hto]
  have hlb := p6_global_lb_int
    (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
    (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩)
    (hnn ⟨1, by decide⟩) (hnn ⟨4, by decide⟩)
  rw [hsum] at hlb
  apply int_mul_left_cancel_pos (by decide : (0 : Int) < 84)
  have hL : (84 : Int) * (61 * (7 * (D * D))) = 35868 * D * D := by
    rw [Int.mul_assoc 35868 D D]
    have h1 : (84 : Int) * (61 * (7 * (D * D))) = ((84 * 61) * 7) * (D * D) := by ac_rfl
    rw [h1]
    rfl
  have hR : (84 : Int) * (quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
                                    (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩) * 201) =
            16884 * quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
                              (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩) := by
    have h1 : (84 : Int) * (quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
                                      (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩) * 201) =
              (84 * 201) * quadP6Int (n ⟨0, by decide⟩) (n ⟨1, by decide⟩) (n ⟨2, by decide⟩)
                                     (n ⟨3, by decide⟩) (n ⟨4, by decide⟩) (n ⟨5, by decide⟩) := by ac_rfl
    rw [h1]
    rfl
  rw [hL, hR]
  exact hlb

def commonDen6 (x : Fin 6 → Q) : Int :=
  (x ⟨0, by decide⟩).denI * (x ⟨1, by decide⟩).denI * (x ⟨2, by decide⟩).denI *
  (x ⟨3, by decide⟩).denI * (x ⟨4, by decide⟩).denI * (x ⟨5, by decide⟩).denI

def commonNum6 (x : Fin 6 → Q) : Fin 6 → Int
  | ⟨0, _⟩ => (x ⟨0, by decide⟩).num * (x ⟨1, by decide⟩).denI * (x ⟨2, by decide⟩).denI *
              (x ⟨3, by decide⟩).denI * (x ⟨4, by decide⟩).denI * (x ⟨5, by decide⟩).denI
  | ⟨1, _⟩ => (x ⟨1, by decide⟩).num * (x ⟨0, by decide⟩).denI * (x ⟨2, by decide⟩).denI *
              (x ⟨3, by decide⟩).denI * (x ⟨4, by decide⟩).denI * (x ⟨5, by decide⟩).denI
  | ⟨2, _⟩ => (x ⟨2, by decide⟩).num * (x ⟨0, by decide⟩).denI * (x ⟨1, by decide⟩).denI *
              (x ⟨3, by decide⟩).denI * (x ⟨4, by decide⟩).denI * (x ⟨5, by decide⟩).denI
  | ⟨3, _⟩ => (x ⟨3, by decide⟩).num * (x ⟨0, by decide⟩).denI * (x ⟨1, by decide⟩).denI *
              (x ⟨2, by decide⟩).denI * (x ⟨4, by decide⟩).denI * (x ⟨5, by decide⟩).denI
  | ⟨4, _⟩ => (x ⟨4, by decide⟩).num * (x ⟨0, by decide⟩).denI * (x ⟨1, by decide⟩).denI *
              (x ⟨2, by decide⟩).denI * (x ⟨3, by decide⟩).denI * (x ⟨5, by decide⟩).denI
  | ⟨5, _⟩ => (x ⟨5, by decide⟩).num * (x ⟨0, by decide⟩).denI * (x ⟨1, by decide⟩).denI *
              (x ⟨2, by decide⟩).denI * (x ⟨3, by decide⟩).denI * (x ⟨4, by decide⟩).denI

def Represents6 (x : Fin 6 → Q) (n : Fin 6 → Int) (D : Int) : Prop :=
  0 < D ∧ ∀ i : Fin 6, (x i).num * D = n i * (x i).denI

theorem commonDen6_pos (x : Fin 6 → Q) : 0 < commonDen6 x := by
  unfold commonDen6
  exact Int.mul_pos (Int.mul_pos (Int.mul_pos (Int.mul_pos
    (Int.mul_pos (Q.denI_pos _) (Q.denI_pos _))
    (Q.denI_pos _)) (Q.denI_pos _)) (Q.denI_pos _)) (Q.denI_pos _)

theorem commonNum6_nonneg (x : Fin 6 → Q) (hnn : ∀ i : Fin 6, Q.zero ≤ x i) :
    ∀ i : Fin 6, 0 ≤ commonNum6 x i := by
  have hd : ∀ i : Fin 6, 0 ≤ (x i).denI := fun i => Int.le_of_lt (Q.denI_pos (x i))
  have hn : ∀ i : Fin 6, 0 ≤ (x i).num := fun i => Q.nonneg_num_of_zero_le (hnn i)
  intro i
  match i with
  | ⟨0, _⟩ | ⟨1, _⟩ | ⟨2, _⟩ | ⟨3, _⟩ | ⟨4, _⟩ | ⟨5, _⟩ =>
    exact Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (hn _) (hd _)) (hd _)) (hd _)) (hd _)) (hd _)

theorem commonNum6_represents (x : Fin 6 → Q) :
    Represents6 x (commonNum6 x) (commonDen6 x) := by
  refine ⟨commonDen6_pos x, ?_⟩
  rintro ⟨i, hi⟩
  match i, hi with
  | 0, _ | 1, _ | 2, _ | 3, _ | 4, _ | 5, _ =>
    dsimp only [commonNum6, commonDen6]
    ac_rfl

theorem commonNum6_sum_eq_den (x : Fin 6 → Q) (hsum : sum6 x ≈ Q.one) :
    commonNum6 x ⟨0, by decide⟩ + commonNum6 x ⟨1, by decide⟩ + commonNum6 x ⟨2, by decide⟩ +
    commonNum6 x ⟨3, by decide⟩ + commonNum6 x ⟨4, by decide⟩ + commonNum6 x ⟨5, by decide⟩ =
      commonDen6 x := by
  let a0 := (x ⟨0, by decide⟩).num; let d0 := (x ⟨0, by decide⟩).denI
  let a1 := (x ⟨1, by decide⟩).num; let d1 := (x ⟨1, by decide⟩).denI
  let a2 := (x ⟨2, by decide⟩).num; let d2 := (x ⟨2, by decide⟩).denI
  let a3 := (x ⟨3, by decide⟩).num; let d3 := (x ⟨3, by decide⟩).denI
  let a4 := (x ⟨4, by decide⟩).num; let d4 := (x ⟨4, by decide⟩).denI
  let a5 := (x ⟨5, by decide⟩).num; let d5 := (x ⟨5, by decide⟩).denI
  have hs : (sum6 x).num = (sum6 x).denI := by
    have h := hsum
    unfold Q.equiv Q.one Q.ofInt at h
    simpa only [Q.denI, show Int.ofNat 1 = (1 : Int) from rfl, Int.one_mul, Int.mul_one] using h
  have hden : (sum6 x).denI = commonDen6 x := by
    unfold sum6 commonDen6
    simp only [Q.denI_add]
    change ((d0 * d1) * (d2 * d3)) * (d4 * d5) = d0 * d1 * d2 * d3 * d4 * d5
    ac_rfl
  have hnum : (sum6 x).num =
      commonNum6 x ⟨0, by decide⟩ + commonNum6 x ⟨1, by decide⟩ + commonNum6 x ⟨2, by decide⟩ +
      commonNum6 x ⟨3, by decide⟩ + commonNum6 x ⟨4, by decide⟩ + commonNum6 x ⟨5, by decide⟩ := by
    unfold sum6 commonNum6 Q.add
    simp only [Int.add_mul]
    have hadd_eq :
        (((a0 * d1 + a1 * d0) * (d2 * d3) + (a2 * d3 + a3 * d2) * (d0 * d1)) * (d4 * d5) +
          (a4 * d5 + a5 * d4) * ((d0 * d1) * (d2 * d3))) =
        a0 * d1 * d2 * d3 * d4 * d5 + a1 * d0 * d2 * d3 * d4 * d5 +
        a2 * d0 * d1 * d3 * d4 * d5 + a3 * d0 * d1 * d2 * d4 * d5 +
        a4 * d0 * d1 * d2 * d3 * d5 + a5 * d0 * d1 * d2 * d3 * d4 := by
      simp only [Int.add_mul]
      have e0 : a0 * d1 * (d2 * d3) * (d4 * d5) = a0 * d1 * d2 * d3 * d4 * d5 := by ac_rfl
      have e1 : a1 * d0 * (d2 * d3) * (d4 * d5) = a1 * d0 * d2 * d3 * d4 * d5 := by ac_rfl
      have e2 : a2 * d3 * (d0 * d1) * (d4 * d5) = a2 * d0 * d1 * d3 * d4 * d5 := by ac_rfl
      have e3 : a3 * d2 * (d0 * d1) * (d4 * d5) = a3 * d0 * d1 * d2 * d4 * d5 := by ac_rfl
      have e4 : a4 * d5 * (d0 * d1 * (d2 * d3)) = a4 * d0 * d1 * d2 * d3 * d5 := by ac_rfl
      have e5 : a5 * d4 * (d0 * d1 * (d2 * d3)) = a5 * d0 * d1 * d2 * d3 * d4 := by ac_rfl
      rw [e0, e1, e2, e3, e4, e5]
      ac_rfl
    simpa only [Q.denI, a0, a1, a2, a3, a4, a5, d0, d1, d2, d3, d4, d5, int_ofNat_mul, Int.add_mul] using hadd_eq
  rw [← hnum, ← hden]
  exact hs

/-- Global optimality of `q(P_6) = 61/201` on ALL of the rational simplex `Δ_6`. -/
theorem qP6_global_lb_simplex (x : Fin 6 → Q) (hx : InSimplex6 x) :
    35868 * (commonDen6 x) * (commonDen6 x) ≤
      16884 * quadP6Int (commonNum6 x ⟨0, by decide⟩) (commonNum6 x ⟨1, by decide⟩)
                        (commonNum6 x ⟨2, by decide⟩) (commonNum6 x ⟨3, by decide⟩)
                        (commonNum6 x ⟨4, by decide⟩) (commonNum6 x ⟨5, by decide⟩) := by
  have hsum := commonNum6_sum_eq_den x hx.2
  have hnn  := commonNum6_nonneg x hx.1
  have hlb  := p6_global_lb_int
    (commonNum6 x ⟨0, by decide⟩) (commonNum6 x ⟨1, by decide⟩) (commonNum6 x ⟨2, by decide⟩)
    (commonNum6 x ⟨3, by decide⟩) (commonNum6 x ⟨4, by decide⟩) (commonNum6 x ⟨5, by decide⟩)
    (hnn ⟨1, by decide⟩) (hnn ⟨4, by decide⟩)
  rw [hsum] at hlb
  exact hlb

/-- Global uniqueness on ALL of `Δ_6`: any rational `x ∈ Δ_6` attaining `q(P_6, x) = 61/201`
    must be equivalent coordinatewise to `x*` or `y*`. -/
theorem qP6_global_unique_simplex (x : Fin 6 → Q) (hx : InSimplex6 x)
    (heq : 16884 * quadP6Int (commonNum6 x ⟨0, by decide⟩) (commonNum6 x ⟨1, by decide⟩)
                             (commonNum6 x ⟨2, by decide⟩) (commonNum6 x ⟨3, by decide⟩)
                             (commonNum6 x ⟨4, by decide⟩) (commonNum6 x ⟨5, by decide⟩) =
           35868 * (commonDen6 x) * (commonDen6 x)) :
    (∀ i : Fin 6, x i ≈ xStar i) ∨ (∀ i : Fin 6, x i ≈ yStar i) := by
  have hsum := commonNum6_sum_eq_den x hx.2
  have hnn  := commonNum6_nonneg x hx.1
  have hD   := commonDen6_pos x
  have hrep := (commonNum6_represents x).2
  have hcls := p6_global_eq_iff_int
    (commonNum6 x ⟨0, by decide⟩) (commonNum6 x ⟨1, by decide⟩) (commonNum6 x ⟨2, by decide⟩)
    (commonNum6 x ⟨3, by decide⟩) (commonNum6 x ⟨4, by decide⟩) (commonNum6 x ⟨5, by decide⟩)
    (commonDen6 x) (hnn ⟨1, by decide⟩) (hnn ⟨4, by decide⟩) hsum heq
  have helper : ∀ (i : Fin 6) (c : Int),
      201 * commonNum6 x i = c * commonDen6 x → x i ≈ Q.ofFrac c 201 (by decide) := by
    intro i c hc
    show (x i).num * (201 : Int) = c * (x i).denI
    apply int_mul_pos_eq_cancel_right hD
    have h1 : (x i).num * 201 * commonDen6 x = 201 * ((x i).num * commonDen6 x) := by
      simp only [Int.mul_assoc, Int.mul_left_comm]
    rw [h1, hrep i]
    have h2 : 201 * (commonNum6 x i * (x i).denI) = (201 * commonNum6 x i) * (x i).denI := by
      simp only [Int.mul_assoc]
    rw [h2, hc]
    ac_rfl
  rcases hcls with ⟨h0, h1, h2, h3, h4, h5⟩ | ⟨h0, h1, h2, h3, h4, h5⟩
  · left; intro i
    match i with
    | ⟨0, _⟩ => exact helper ⟨0, by decide⟩ 61 h0
    | ⟨1, _⟩ => exact helper ⟨1, by decide⟩ 0 (by omega)
    | ⟨2, _⟩ => exact helper ⟨2, by decide⟩ 49 h2
    | ⟨3, _⟩ => exact helper ⟨3, by decide⟩ 21 h3
    | ⟨4, _⟩ => exact helper ⟨4, by decide⟩ 21 h4
    | ⟨5, _⟩ => exact helper ⟨5, by decide⟩ 49 h5
  · right; intro i
    match i with
    | ⟨0, _⟩ => exact helper ⟨0, by decide⟩ 49 h0
    | ⟨1, _⟩ => exact helper ⟨1, by decide⟩ 21 h1
    | ⟨2, _⟩ => exact helper ⟨2, by decide⟩ 21 h2
    | ⟨3, _⟩ => exact helper ⟨3, by decide⟩ 49 h3
    | ⟨4, _⟩ => exact helper ⟨4, by decide⟩ 0 (by omega)
    | ⟨5, _⟩ => exact helper ⟨5, by decide⟩ 61 h5

-- ============================================================================
-- Section 7: Main Refutation Theorem (`phi(P_6) = 201/61 > 3 = phi(Kbar_3)`)
-- ============================================================================

def three : Q := Q.ofNat 3
def excess18_61 : Q := Q.ofFrac 18 61 (by decide)

theorem phiTarget_eq_inv_qTarget : Q.invPos qTarget (by decide) ≈ phiTarget := by decide
theorem three_eq_inv_oneThird : Q.invPos oneThird (by decide) ≈ three := by decide
theorem phiTarget_eq_three_plus_gap : phiTarget ≈ Q.add three excess18_61 := by decide
theorem phiTarget_gt_three : three < phiTarget := by decide
theorem qTarget_lt_oneThird : qTarget < oneThird := by decide
theorem excess18_61_pos : Q.zero < excess18_61 := by decide

/-- Even without global optimality, the witness `x* ∈ Δ_6` satisfies `q(P_6, x*) = 61/201 < 1/3`,
    so `phi(P_6) = 1 / q(P_6) ≥ 201/61 > 3 = phi(Kbar_3)`. -/
theorem refute_P2W22_witness_only (qP6_min : Q) (hq_pos : 0 < qP6_min.num)
    (hq_le_xStar : qP6_min ≤ qP6 xStar) :
    three < Q.invPos qP6_min hq_pos := by
  have heq : (qP6 xStar).num * 201 = 61 * (qP6 xStar).denI := qP6_xStar
  have hle_t : qP6_min ≤ qTarget := by
    show qP6_min.num * (201 : Int) ≤ (61 : Int) * qP6_min.denI
    have h1 : qP6_min.num * (qP6 xStar).denI ≤ (qP6 xStar).num * qP6_min.denI := hq_le_xStar
    have hpos : 0 < (qP6 xStar).denI := Q.denI_pos _
    apply int_mul_pos_cancel_right hpos
    have h2 : (qP6_min.num * (qP6 xStar).denI) * 201 ≤ ((qP6 xStar).num * qP6_min.denI) * 201 :=
      Int.mul_le_mul_of_nonneg_right h1 (by decide)
    have hL : qP6_min.num * 201 * (qP6 xStar).denI =
        (qP6_min.num * (qP6 xStar).denI) * 201 := by
      simp only [Int.mul_assoc, Int.mul_comm 201]
    have hR1 : ((qP6 xStar).num * qP6_min.denI) * 201 =
        ((qP6 xStar).num * 201) * qP6_min.denI := by
      simp only [Int.mul_assoc, Int.mul_comm qP6_min.denI]
    have hR2 : 61 * (qP6 xStar).denI * qP6_min.denI =
        61 * qP6_min.denI * (qP6 xStar).denI := by
      simp only [Int.mul_assoc, Int.mul_comm (qP6 xStar).denI]
    rw [hL]
    rw [hR1, heq, hR2] at h2
    exact h2
  have hlt : qP6_min < oneThird := by
    have h1 : qP6_min.num * 201 ≤ 61 * qP6_min.denI := hle_t
    have hd : 0 < qP6_min.denI := Q.denI_pos _
    show qP6_min.num * 3 < 1 * qP6_min.denI
    omega
  exact Q.invPos_anti_strict hq_pos (by decide : 0 < oneThird.num) hlt

/-- Master theorem: `P2-W22-MS-QUAD-47` violates co-homomorphism monotonicity
    on `P_6 ≤ Kbar_3` (`phi(P_6) = 201/61 > 3 = phi(Kbar_3)`), with exact witness,
    exact KKT optimality, exact global minimality, and exact uniqueness `{x*, y*}`. -/
theorem refute_P2W22_master :
    CoHom P6 Kbar3 ∧
    CoHom Kbar3 P6 ∧
    CoHom P6 C7 ∧
    InSimplex6 xStar ∧
    InSimplex6 yStar ∧
    qP6 xStar ≈ qTarget ∧
    qP6 yStar ≈ qTarget ∧
    (∀ i : Fin 6, qTarget ≤ gradP6 xStar i) ∧
    (∀ i : Fin 6, Q.zero < xStar i → gradP6 xStar i ≈ qTarget) ∧
    (∀ i : Fin 6, Q.mul (xStar i) (Q.sub (gradP6 xStar i) qTarget) ≈ Q.zero) ∧
    gradP6 xStar ⟨1, by decide⟩ ≈ gradOff ∧
    gradOff ≈ Q.add qTarget kktGap ∧
    Q.zero < kktGap ∧
    (∀ x : Fin 6 → Q, InSimplex6 x →
      35868 * (commonDen6 x) * (commonDen6 x) ≤
        16884 * quadP6Int (commonNum6 x ⟨0, by decide⟩) (commonNum6 x ⟨1, by decide⟩)
                          (commonNum6 x ⟨2, by decide⟩) (commonNum6 x ⟨3, by decide⟩)
                          (commonNum6 x ⟨4, by decide⟩) (commonNum6 x ⟨5, by decide⟩)) ∧
    qKbar3 uKbar3 ≈ oneThird ∧
    (∀ x : Fin 3 → Q, sum3 x ≈ Q.one → oneThird ≤ qKbar3 x) ∧
    Q.invPos qTarget (by decide) ≈ phiTarget ∧
    Q.invPos oneThird (by decide) ≈ three ∧
    phiTarget ≈ Q.add three excess18_61 ∧
    three < phiTarget :=
  ⟨P6_le_Kbar3,
   Kbar3_le_P6,
   P6_le_C7,
   xStar_inSimplex,
   yStar_inSimplex,
   qP6_xStar,
   qP6_yStar,
   kkt_xStar_dual_feas,
   kkt_xStar_support_eq,
   kkt_xStar_comp_slack,
   gradP6_xStar_1,
   gradOff_eq_qTarget_plus_gap,
   kktGap_pos,
   qP6_global_lb_simplex,
   qKbar3_uniform,
   qKbar3_ge_one_third,
   phiTarget_eq_inv_qTarget,
   three_eq_inv_oneThird,
   phiTarget_eq_three_plus_gap,
   phiTarget_gt_three⟩

/-- Also record exact `C_7` uniform check (`q(C_7, 1/7) = 15/49`, `phi = 49/15`). -/
theorem c7_uniform_value :
    let qU := Q.ofFrac 15 49 (by decide)
    let phiU := Q.ofFrac 49 15 (by decide)
    Q.invPos qU (by decide) ≈ phiU ∧ qTarget < qU := by
  decide

-- ============================================================================
-- Axiom Checks
-- ============================================================================

#print axioms isCoHom_P6_Kbar3
#print axioms isCoHom_Kbar3_P6
#print axioms isCoHom_P6_C7
#print axioms spectral_forces_phi_P6_eq_Kbar3
#print axioms kbar3_global_lb_int
#print axioms qKbar3_ge_one_third
#print axioms qP6_xStar
#print axioms qP6_yStar
#print axioms kkt_xStar_dual_feas
#print axioms kkt_xStar_support_eq
#print axioms kkt_xStar_comp_slack
#print axioms kkt_yStar_dual_feas
#print axioms kkt_yStar_support_eq
#print axioms kkt_yStar_comp_slack
#print axioms variational_ineq_xStar_int
#print axioms lhsForm_eq_rhsForm
#print axioms p6_global_sos_identity
#print axioms p6_global_lb_int
#print axioms p6_global_eq_iff_int
#print axioms qP6_ge_61_201_of_repr
#print axioms qP6_global_lb_simplex
#print axioms qP6_global_unique_simplex
#print axioms refute_P2W22_witness_only
#print axioms refute_P2W22_master
#print axioms c7_uniform_value

end RefuteP2W22
