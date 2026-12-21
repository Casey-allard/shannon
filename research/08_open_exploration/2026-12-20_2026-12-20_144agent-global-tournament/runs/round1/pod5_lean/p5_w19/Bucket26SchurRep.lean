/-!
# Bucket 26: Schur-Product Preservation of Orthonormal Representations & Degree-4 Frame Superoperators

Standalone pure Lean 4.32.2 formalization (core `Init` only, zero external imports, zero `sorry`).

## Main Results

Over any linearly ordered commutative domain `OrdCommRing R` (instantiated concretely for
both `Int` and `Rat`, and applicable directly to `Real`):

1. **Gram–PSD Factorization (`gram_isPSD`)**: For any finite vector family `u : Fin n → Fin r → R`,
   the Gram matrix `G_{ij} = ⟨u_i, u_j⟩` is symmetric and positive semidefinite:
   `xᵀ G x = ‖∑_i x_i u_i‖² ≥ 0`.
2. **Kronecker / Tensor Embedding (`dot_kronVec`, `dot_kronSq`)**: For `q_v = u_v ⊗ u_v`
   (flattened into `Fin (r * r) → R` via the explicit bijection `idx ↦ (idx / r, idx % r)`),
   `⟨u_i ⊗ u_i, u_j ⊗ u_j⟩ = ⟨u_i, u_j⟩²`.
3. **Schur Product Theorem (`schurProd_gram_eq_gram_kron`, `schurProd_gram_isPSD`)**:
   The entrywise (Schur/Hadamard) product of two Gram matrices is itself a Gram matrix
   (of dimension `r * s`), hence PSD.
4. **Main Bucket 26 Theorem (`schurSq_orthonormalRep`, `schurSq_preserves_orthonormalGram`)**:
   For any graph `G = (Fin n, adj)` and orthonormal representation `u : Fin n → Fin r → R`:
   - `q_v = u_v ⊗ u_v` is a valid orthonormal representation of `G` in dimension `r²`,
   - its Gram matrix equals the entrywise/Schur square `(G^{∘ 2})_{ij} = (G_{ij})²`,
   - `(G^{∘ 2})` preserves diagonal `1`, zero on non-edges, symmetry, and PSD-ness.
5. **Generalizations (`schurProd_orthonormalRep`, `schurPow_orthonormalRep`, `strongProd_schurSq_comm`)**:
   Schur products of orthonormal reps, arbitrary Schur powers `G^{∘ (k+1)}` (`k : Nat`),
   and compatibility with the strong graph product `G₁ ⊠ G₂`.
6. **Degree-4 Frame Superoperator (`frameOp`, `frameOp2`, `frameOp_bound_iff_gram_bound`, `frameOp_indep_bessel`)**:
   - `ℱ_S = ∑_{v ∈ S} q_v q_vᵀ` acts on `Sym²` (`frameOp2_preserves_symm`), is self-adjoint, PSD,
     and has trace `∑_v w_v` when `‖q_v‖² = 1`.
   - For every independent set `S`, `ℱ_S` is an idempotent orthogonal projection with `ℱ_S ≼ I`.
   - Pure-algebra Cauchy–Schwarz operator-norm duality (zero spectral theorem, zero `sqrt`):
     `ℱ_all ≼ L · I  ↔  G^{∘ 2} ≼ L · I` for every `L ≥ 0`.
7. **Lovász `ϑ` Lower-Bound Obstruction (`degree4_frame_gives_thetaUpper`, `schurSq_handle_strictly_weaker`, `schurSq_uniform_edge_weakening`, `frameOp_uniform_bound_ge_theta`)**:
   Because `(q_v = u_v ⊗ u_v, c)` is a valid orthonormal representation of `G`, any Lovász
   upper-bound witness obtained from it is bounded below by `ϑ(G)` (and strictly weaker
   on the squared handle `c = h ⊗ h` whenever `0 < ⟨u_v, h⟩² < 1`, and on circulant
   `I + e² A` whenever `0 < e < 1`).
8. **Concrete `Rat` / `Int` Witnesses & `C_7` Cubic Identity**:
   Explicit exact rational orthonormal representations of `P_3` and `C_4` (using Pythagorean
   triples), verifying diagonal `1`, zero on non-edges, PSD-ness, and strict edge-entry
   weakening, plus the exact algebraic identity linking `C_7`'s Lovász edge constant
   `e³ - 2e² - e + 1 = 0` to `t = e²` satisfying `t³ - 6t² + 5t - 1 = 0`.
-/

namespace Bucket26SchurRep

/-! ## Section 1: Minimal Linearly Ordered Commutative Domain -/

class OrdCommRing (R : Type) extends Add R, Mul R, Sub R, Neg R, Zero R, One R, LE R, LT R where
  add_comm         : ∀ a b : R, a + b = b + a
  add_assoc        : ∀ a b c : R, a + b + c = a + (b + c)
  zero_add         : ∀ a : R, 0 + a = a
  add_neg_cancel   : ∀ a : R, a + (-a) = 0
  sub_eq_add_neg   : ∀ a b : R, a - b = a + (-b)
  mul_comm         : ∀ a b : R, a * b = b * a
  mul_assoc        : ∀ a b c : R, a * b * c = a * (b * c)
  one_mul          : ∀ a : R, 1 * a = a
  mul_add          : ∀ a b c : R, a * (b + c) = a * b + a * c
  le_refl          : ∀ a : R, a ≤ a
  le_trans         : ∀ {a b c : R}, a ≤ b → b ≤ c → a ≤ c
  le_antisymm      : ∀ {a b : R}, a ≤ b → b ≤ a → a = b
  le_total         : ∀ a b : R, a ≤ b ∨ b ≤ a
  add_le_add_left  : ∀ {a b : R} (c : R), a ≤ b → c + a ≤ c + b
  mul_nonneg       : ∀ {a b : R}, 0 ≤ a → 0 ≤ b → 0 ≤ a * b
  mul_pos          : ∀ {a b : R}, 0 < a → 0 < b → 0 < a * b
  zero_lt_one      : (0 : R) < 1
  lt_iff_le_not_le : ∀ a b : R, a < b ↔ a ≤ b ∧ ¬ b ≤ a

section RingLemmas
variable {R : Type} [OrdCommRing R]

theorem add_zero (a : R) : a + 0 = a := by
  rw [OrdCommRing.add_comm, OrdCommRing.zero_add]

theorem neg_add_cancel (a : R) : (-a) + a = 0 := by
  rw [OrdCommRing.add_comm, OrdCommRing.add_neg_cancel]

theorem add_left_comm (a b c : R) : a + (b + c) = b + (a + c) := by
  rw [← OrdCommRing.add_assoc, OrdCommRing.add_comm a b, OrdCommRing.add_assoc]

theorem add_right_comm (a b c : R) : a + b + c = a + c + b := by
  rw [OrdCommRing.add_assoc, OrdCommRing.add_comm b c, ← OrdCommRing.add_assoc]

theorem add_add_add_comm (a b c d : R) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [OrdCommRing.add_assoc, add_left_comm b c d, ← OrdCommRing.add_assoc]

theorem add_left_cancel {a b c : R} (h : a + b = a + c) : b = c := by
  have h1 := congrArg (fun t => (-a) + t) h
  simpa only [← OrdCommRing.add_assoc, neg_add_cancel, OrdCommRing.zero_add] using h1

theorem neg_eq_of_add_eq_zero {a b : R} (h : a + b = 0) : b = -a := by
  apply add_left_cancel (a := a)
  rw [h, OrdCommRing.add_neg_cancel]

theorem neg_neg (a : R) : -(-a) = a := by
  symm
  exact neg_eq_of_add_eq_zero (neg_add_cancel a)

theorem neg_zero : -(0 : R) = 0 := by
  symm
  exact neg_eq_of_add_eq_zero (add_zero 0)

theorem neg_add (a b : R) : -(a + b) = (-a) + (-b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [add_add_add_comm, OrdCommRing.add_neg_cancel, OrdCommRing.add_neg_cancel, add_zero]

theorem mul_one (a : R) : a * 1 = a := by
  rw [OrdCommRing.mul_comm, OrdCommRing.one_mul]

theorem add_mul (a b c : R) : (a + b) * c = a * c + b * c := by
  rw [OrdCommRing.mul_comm, OrdCommRing.mul_add, OrdCommRing.mul_comm c a, OrdCommRing.mul_comm c b]

theorem mul_left_comm (a b c : R) : a * (b * c) = b * (a * c) := by
  rw [← OrdCommRing.mul_assoc, OrdCommRing.mul_comm a b, OrdCommRing.mul_assoc]

theorem mul_right_comm (a b c : R) : a * b * c = a * c * b := by
  rw [OrdCommRing.mul_assoc, OrdCommRing.mul_comm b c, ← OrdCommRing.mul_assoc]

theorem mul_mul_mul_comm (a b c d : R) : (a * b) * (c * d) = (a * c) * (b * d) := by
  rw [OrdCommRing.mul_assoc, mul_left_comm b c d, ← OrdCommRing.mul_assoc]

theorem mul_zero (a : R) : a * 0 = 0 := by
  apply add_left_cancel (a := a * 0)
  rw [← OrdCommRing.mul_add, add_zero, add_zero]

theorem zero_mul (a : R) : 0 * a = 0 := by
  rw [OrdCommRing.mul_comm, mul_zero]

theorem mul_neg (a b : R) : a * (-b) = -(a * b) := by
  apply neg_eq_of_add_eq_zero
  rw [← OrdCommRing.mul_add, OrdCommRing.add_neg_cancel, mul_zero]

theorem neg_mul (a b : R) : (-a) * b = -(a * b) := by
  rw [OrdCommRing.mul_comm, mul_neg, OrdCommRing.mul_comm]

theorem neg_mul_neg (a b : R) : (-a) * (-b) = a * b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem mul_sub (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.mul_add, mul_neg, ← OrdCommRing.sub_eq_add_neg]

theorem sub_mul (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [OrdCommRing.sub_eq_add_neg, add_mul, neg_mul, ← OrdCommRing.sub_eq_add_neg]

theorem sub_self (a : R) : a - a = 0 := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.add_neg_cancel]

theorem sub_zero (a : R) : a - 0 = a := by
  rw [OrdCommRing.sub_eq_add_neg, neg_zero, add_zero]

theorem zero_sub (a : R) : 0 - a = -a := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.zero_add]

theorem add_sub_cancel (a b : R) : a + b - b = a := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.add_assoc, OrdCommRing.add_neg_cancel, add_zero]

theorem sub_add_cancel (a b : R) : a - b + b = a := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.add_assoc, neg_add_cancel, add_zero]

theorem sub_add_sub (a b c : R) : (a - b) + (b - c) = a - c := by
  rw [OrdCommRing.sub_eq_add_neg, OrdCommRing.sub_eq_add_neg, OrdCommRing.sub_eq_add_neg,
      OrdCommRing.add_assoc, ← OrdCommRing.add_assoc (-b) b (-c), neg_add_cancel, OrdCommRing.zero_add]

theorem neg_sub (a b : R) : -(a - b) = b - a := by
  rw [OrdCommRing.sub_eq_add_neg, neg_add, neg_neg, OrdCommRing.add_comm, ← OrdCommRing.sub_eq_add_neg]

theorem add_le_add_right {a b : R} (c : R) (h : a ≤ b) : a + c ≤ b + c := by
  rw [OrdCommRing.add_comm a c, OrdCommRing.add_comm b c]
  exact OrdCommRing.add_le_add_left c h

theorem add_le_add {a b c d : R} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d :=
  OrdCommRing.le_trans (add_le_add_right c h1) (OrdCommRing.add_le_add_left b h2)

theorem add_nonneg {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have := add_le_add ha hb
  rwa [add_zero] at this

theorem zero_le_one : (0 : R) ≤ 1 :=
  ((OrdCommRing.lt_iff_le_not_le (0 : R) 1).mp OrdCommRing.zero_lt_one).1

theorem sub_nonneg_of_le {a b : R} (h : a ≤ b) : 0 ≤ b - a := by
  rw [OrdCommRing.sub_eq_add_neg]
  have := add_le_add_right (-a) h
  rwa [OrdCommRing.add_neg_cancel] at this

theorem le_of_sub_nonneg {a b : R} (h : 0 ≤ b - a) : a ≤ b := by
  have := add_le_add_right a h
  rwa [OrdCommRing.zero_add, sub_add_cancel] at this

theorem lt_of_sub_pos {a b : R} (h : 0 < b - a) : a < b := by
  rw [OrdCommRing.lt_iff_le_not_le] at h ⊢
  refine ⟨le_of_sub_nonneg h.1, fun hba => h.2 ?_⟩
  have := sub_nonneg_of_le hba
  have h1 := add_le_add_right (b - a) this
  rwa [OrdCommRing.zero_add, sub_add_sub, sub_self] at h1

theorem sub_pos_of_lt {a b : R} (h : a < b) : 0 < b - a := by
  rw [OrdCommRing.lt_iff_le_not_le] at h ⊢
  refine ⟨sub_nonneg_of_le h.1, fun hle => h.2 ?_⟩
  have := add_le_add_right a hle
  rwa [sub_add_cancel, OrdCommRing.zero_add] at this

theorem neg_nonneg_of_nonpos {a : R} (h : a ≤ 0) : 0 ≤ -a := by
  have := sub_nonneg_of_le h
  rwa [zero_sub] at this

theorem nonpos_of_neg_nonneg {a : R} (h : 0 ≤ -a) : a ≤ 0 := by
  have := le_of_sub_nonneg (a := a) (b := 0) (by rwa [zero_sub])
  exact this

theorem neg_pos_of_neg {a : R} (h : a < 0) : 0 < -a := by
  have := sub_pos_of_lt h
  rwa [zero_sub] at this

theorem mul_self_nonneg (a : R) : 0 ≤ a * a := by
  cases OrdCommRing.le_total 0 a with
  | inl h => exact OrdCommRing.mul_nonneg h h
  | inr h =>
    have hn := neg_nonneg_of_nonpos h
    have := OrdCommRing.mul_nonneg hn hn
    rwa [neg_mul_neg] at this

theorem mul_self_pos_of_ne_zero {a : R} (ha : a ≠ 0) : 0 < a * a := by
  cases OrdCommRing.le_total 0 a with
  | inl h =>
    have hlt : 0 < a := (OrdCommRing.lt_iff_le_not_le 0 a).mpr ⟨h, fun h0 => ha (OrdCommRing.le_antisymm h0 h)⟩
    exact OrdCommRing.mul_pos hlt hlt
  | inr h =>
    have hlt : a < 0 := (OrdCommRing.lt_iff_le_not_le a 0).mpr ⟨h, fun h0 => ha (OrdCommRing.le_antisymm h h0)⟩
    have hn : 0 < -a := neg_pos_of_neg hlt
    have := OrdCommRing.mul_pos hn hn
    rwa [neg_mul_neg] at this

theorem mul_le_mul_of_nonneg_left {a b c : R} (hc : 0 ≤ c) (h : a ≤ b) : c * a ≤ c * b := by
  apply le_of_sub_nonneg
  rw [← mul_sub]
  exact OrdCommRing.mul_nonneg hc (sub_nonneg_of_le h)

theorem mul_le_mul_of_nonneg_right {a b c : R} (hc : 0 ≤ c) (h : a ≤ b) : a * c ≤ b * c := by
  rw [OrdCommRing.mul_comm a c, OrdCommRing.mul_comm b c]
  exact mul_le_mul_of_nonneg_left hc h

theorem nonneg_of_mul_nonneg_right {a b : R} (ha : 0 < a) (h : 0 ≤ a * b) : 0 ≤ b := by
  cases OrdCommRing.le_total 0 b with
  | inl hb => exact hb
  | inr hb =>
    by_cases h0 : b = 0
    · rw [h0]; exact OrdCommRing.le_refl 0
    · have hlt : b < 0 :=
        (OrdCommRing.lt_iff_le_not_le b 0).mpr ⟨hb, fun hge => h0 (OrdCommRing.le_antisymm hb hge)⟩
      have hpos : 0 < a * (-b) := OrdCommRing.mul_pos ha (neg_pos_of_neg hlt)
      rw [mul_neg] at hpos
      have hle : -(a * b) ≤ 0 := by
        have := add_le_add_right (-(a * b)) h
        rwa [OrdCommRing.zero_add, OrdCommRing.add_neg_cancel] at this
      exact absurd hle ((OrdCommRing.lt_iff_le_not_le 0 (-(a * b))).mp hpos).2

theorem le_of_mul_le_mul_left {a b c : R} (hc : 0 < c) (h : c * a ≤ c * b) : a ≤ b := by
  apply le_of_sub_nonneg
  apply nonneg_of_mul_nonneg_right hc
  rw [mul_sub]
  exact sub_nonneg_of_le h

theorem eq_zero_of_mul_self_eq_zero {a : R} (h : a * a = 0) : a = 0 := by
  by_cases ha : a = 0
  · exact ha
  · have hpos := mul_self_pos_of_ne_zero ha
    rw [h] at hpos
    exact absurd (OrdCommRing.le_refl 0) ((OrdCommRing.lt_iff_le_not_le 0 0).mp hpos).2

theorem sq_le_self_of_nonneg_le_one {a : R} (h0 : 0 ≤ a) (h1 : a ≤ 1) : a * a ≤ a := by
  have := mul_le_mul_of_nonneg_left h0 h1
  rwa [mul_one] at this

theorem sq_lt_self_of_pos_lt_one {a : R} (h0 : 0 < a) (h1 : a < 1) : a * a < a := by
  apply lt_of_sub_pos
  have : a - a * a = a * (1 - a) := by rw [mul_sub, mul_one]
  rw [this]
  exact OrdCommRing.mul_pos h0 (sub_pos_of_lt h1)

end RingLemmas

/-! ### Concrete Instances: `Int` and `Rat` -/

instance instOrdCommRingInt : OrdCommRing Int where
  add_comm         := Int.add_comm
  add_assoc        := Int.add_assoc
  zero_add         := Int.zero_add
  add_neg_cancel   := Int.add_right_neg
  sub_eq_add_neg   := fun _ _ => Int.sub_eq_add_neg
  mul_comm         := Int.mul_comm
  mul_assoc        := Int.mul_assoc
  one_mul          := Int.one_mul
  mul_add          := Int.mul_add
  le_refl          := Int.le_refl
  le_trans         := Int.le_trans
  le_antisymm      := Int.le_antisymm
  le_total         := Int.le_total
  add_le_add_left  := fun c h => Int.add_le_add_left h c
  mul_nonneg       := Int.mul_nonneg
  mul_pos          := Int.mul_pos
  zero_lt_one      := by decide
  lt_iff_le_not_le := fun a b => by omega

theorem rat_add_le_add_left' {a b : Rat} (c : Rat) (h : a ≤ b) : c + a ≤ c + b :=
  (Rat.add_le_add_left).mpr h

theorem rat_lt_iff_le_not_le (a b : Rat) : a < b ↔ a ≤ b ∧ ¬ b ≤ a := by
  constructor
  · intro h
    refine ⟨Rat.le_of_lt h, fun hba => ?_⟩
    exact absurd hba (Rat.not_le.mpr h)
  · intro ⟨hab, hn⟩
    exact Rat.not_le.mp hn

instance instOrdCommRingRat : OrdCommRing Rat where
  add_comm         := Rat.add_comm
  add_assoc        := Rat.add_assoc
  zero_add         := Rat.zero_add
  add_neg_cancel   := Rat.add_neg_cancel
  sub_eq_add_neg   := Rat.sub_eq_add_neg
  mul_comm         := Rat.mul_comm
  mul_assoc        := Rat.mul_assoc
  one_mul          := Rat.one_mul
  mul_add          := Rat.mul_add
  le_refl          := @Rat.le_refl
  le_trans         := @Rat.le_trans
  le_antisymm      := @Rat.le_antisymm
  le_total         := fun a b => @Rat.le_total a b
  add_le_add_left  := rat_add_le_add_left'
  mul_nonneg       := @Rat.mul_nonneg
  mul_pos          := @Rat.mul_pos
  zero_lt_one      := by decide
  lt_iff_le_not_le := rat_lt_iff_le_not_le

/-! ## Section 2: Finite Sums, Product Flattening, Dot Product & Cauchy–Schwarz -/

def finSum {R : Type} [OrdCommRing R] : {n : Nat} → (Fin n → R) → R
  | 0, _     => 0
  | _ + 1, f => finSum (fun i => f i.castSucc) + f (Fin.last _)

section FinSumLemmas
variable {R : Type} [OrdCommRing R]

theorem finSum_congr {n : Nat} {f g : Fin n → R} (h : ∀ i, f i = g i) : finSum f = finSum g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i => h i.castSucc), h (Fin.last k)]

theorem finSum_zero (n : Nat) : finSum (fun _ : Fin n => (0 : R)) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum, ih, add_zero]

theorem finSum_add {n : Nat} (f g : Fin n → R) :
    finSum (fun i => f i + g i) = finSum f + finSum g := by
  induction n with
  | zero => simp only [finSum, add_zero]
  | succ k ih =>
    simp only [finSum, ih]
    exact add_add_add_comm _ _ _ _

theorem finSum_neg {n : Nat} (f : Fin n → R) :
    finSum (fun i => -f i) = -finSum f := by
  induction n with
  | zero => simp only [finSum, neg_zero]
  | succ k ih =>
    simp only [finSum, ih, neg_add]

theorem finSum_sub {n : Nat} (f g : Fin n → R) :
    finSum (fun i => f i - g i) = finSum f - finSum g := by
  have : (fun i => f i - g i) = (fun i => f i + (-g i)) := by
    funext i; exact OrdCommRing.sub_eq_add_neg _ _
  rw [this, finSum_add, finSum_neg, ← OrdCommRing.sub_eq_add_neg]

theorem finSum_mul_left {n : Nat} (c : R) (f : Fin n → R) :
    finSum (fun i => c * f i) = c * finSum f := by
  induction n with
  | zero => simp only [finSum, mul_zero]
  | succ k ih =>
    simp only [finSum, ih, OrdCommRing.mul_add]

theorem finSum_mul_right {n : Nat} (f : Fin n → R) (c : R) :
    finSum (fun i => f i * c) = finSum f * c := by
  induction n with
  | zero => simp only [finSum, zero_mul]
  | succ k ih =>
    simp only [finSum, ih, add_mul]

theorem finSum_swap {n m : Nat} (f : Fin n → Fin m → R) :
    finSum (fun i => finSum (fun j => f i j)) = finSum (fun j => finSum (fun i => f i j)) := by
  induction n with
  | zero =>
    simp only [finSum]
    exact (finSum_zero m).symm
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i j => f i.castSucc j)]
    exact (finSum_add (fun j => finSum (fun i => f i.castSucc j)) (fun j => f (Fin.last k) j)).symm

theorem finSum_single {n : Nat} (i₀ : Fin n) (f : Fin n → R) :
    finSum (fun i => if i = i₀ then f i else 0) = f i₀ := by
  induction n with
  | zero => exact Fin.elim0 i₀
  | succ k ih =>
    simp only [finSum]
    by_cases hlast : i₀ = Fin.last k
    · subst hlast
      have h0 : finSum (fun i : Fin k => if i.castSucc = Fin.last k then f i.castSucc else 0) = 0 := by
        rw [finSum_congr (g := fun _ => (0 : R))]
        · exact finSum_zero k
        · intro i
          have hne : i.castSucc ≠ Fin.last k := by
            intro heq
            have : i.val = k := congrArg Fin.val heq
            exact Nat.ne_of_lt i.isLt this
          simp [hne]
      simp [h0, OrdCommRing.zero_add]
    · have hlt : i₀.val < k := by
        have hne : i₀.val ≠ k := fun heq => hlast (Fin.ext heq)
        exact Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp i₀.isLt) hne
      let j₀ : Fin k := ⟨i₀.val, hlt⟩
      have hcast : j₀.castSucc = i₀ := Fin.ext rfl
      have hne_last : Fin.last k ≠ i₀ := fun heq => hlast heq.symm
      rw [if_neg hne_last, add_zero]
      rw [finSum_congr (g := fun i : Fin k => if i = j₀ then f i.castSucc else 0)]
      · rw [ih j₀ (fun i => f i.castSucc), hcast]
      · intro i
        have hiff : (i.castSucc = i₀) ↔ (i = j₀) := by
          constructor
          · intro h; exact Fin.ext (show i.val = i₀.val from congrArg Fin.val h)
          · intro h; rw [h, hcast]
        by_cases hi : i = j₀
        · rw [if_pos (hiff.mpr hi), if_pos hi]
        · rw [if_neg (mt hiff.mp hi), if_neg hi]

theorem finSum_nonneg {n : Nat} {f : Fin n → R} (h : ∀ i, 0 ≤ f i) : 0 ≤ finSum f := by
  induction n with
  | zero => exact OrdCommRing.le_refl 0
  | succ k ih =>
    simp only [finSum]
    exact add_nonneg (ih (fun i => h i.castSucc)) (h (Fin.last k))

theorem finSum_mono {n : Nat} {f g : Fin n → R} (h : ∀ i, f i ≤ g i) : finSum f ≤ finSum g := by
  induction n with
  | zero => exact OrdCommRing.le_refl 0
  | succ k ih =>
    simp only [finSum]
    exact add_le_add (ih (fun i => h i.castSucc)) (h (Fin.last k))

theorem finSum_eq_zero_of_nonneg {n : Nat} {f : Fin n → R}
    (hn : ∀ i, 0 ≤ f i) (hz : finSum f = 0) : ∀ i, f i = 0 := by
  induction n with
  | zero => intro i; exact Fin.elim0 i
  | succ k ih =>
    simp only [finSum] at hz
    have hsum_nn : 0 ≤ finSum (fun i : Fin k => f i.castSucc) := finSum_nonneg (fun i => hn i.castSucc)
    have hlast_nn : 0 ≤ f (Fin.last k) := hn (Fin.last k)
    have hsum_le : finSum (fun i : Fin k => f i.castSucc) ≤ 0 := by
      have := OrdCommRing.add_le_add_left (finSum (fun i : Fin k => f i.castSucc)) hlast_nn
      rwa [add_zero, hz] at this
    have hsum_z : finSum (fun i : Fin k => f i.castSucc) = 0 := OrdCommRing.le_antisymm hsum_le hsum_nn
    have hlast_z : f (Fin.last k) = 0 := by
      rw [hsum_z, OrdCommRing.zero_add] at hz; exact hz
    intro i
    by_cases hl : i = Fin.last k
    · rwa [hl]
    · have hlt : i.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp i.isLt) (fun h => hl (Fin.ext h))
      exact ih (fun j => hn j.castSucc) hsum_z ⟨i.val, hlt⟩

/-- Helper: quotient index in `Fin r` from `idx : Fin (r * s)`. -/
def finDiv {r s : Nat} (idx : Fin (r * s)) : Fin r :=
  ⟨idx.val / s, Nat.div_lt_of_lt_mul (Nat.mul_comm r s ▸ idx.isLt)⟩

/-- Helper: remainder index in `Fin s` from `idx : Fin (r * s)`. -/
def finMod {r s : Nat} (idx : Fin (r * s)) : Fin s :=
  ⟨idx.val % s, Nat.mod_lt _ (Nat.pos_of_ne_zero (fun h => by subst h; simp at idx; exact Fin.elim0 idx))⟩

/-- Split a sum over `Fin (a + b)` into the prefix `Fin a` and suffix `Fin b`. -/
theorem finSum_add_nat {a b : Nat} (f : Fin (a + b) → R) :
    finSum f =
      finSum (fun i : Fin a => f ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right a b)⟩) +
      finSum (fun j : Fin b => f ⟨a + j.val, Nat.add_lt_add_left j.isLt a⟩) := by
  induction b with
  | zero =>
    simp only [finSum, add_zero]
    rfl
  | succ k ih =>
    change finSum (fun i : Fin (a + k) => f i.castSucc) + f (Fin.last (a + k)) =
      finSum (fun i : Fin a => f ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right a (k + 1))⟩) +
      (finSum (fun j : Fin k => f ⟨a + j.val, Nat.add_lt_add_left (Nat.lt_succ_of_lt j.isLt) a⟩) +
       f ⟨a + k, Nat.add_lt_add_left (Nat.lt_succ_self k) a⟩)
    rw [ih (fun i => f i.castSucc), OrdCommRing.add_assoc]
    rfl

/-- Explicit flattening identity: summing over `Fin (r * s)` equals the double sum over
`Fin r` and `Fin s` via `idx ↦ (idx / s, idx % s)`. -/
theorem finSum_mul_nat {r s : Nat} (f : Fin r → Fin s → R) :
    finSum (fun idx : Fin (r * s) => f (finDiv idx) (finMod idx)) =
    finSum (fun a : Fin r => finSum (fun b : Fin s => f a b)) := by
  induction r with
  | zero =>
    have hcast : ∀ {m n : Nat} (h : m = n) (u : Fin m → R),
        finSum u = finSum (fun i : Fin n => u ⟨i.val, h ▸ i.isLt⟩) := by
      intro m n h u; subst h; rfl
    rw [hcast (Nat.zero_mul s)]
    rfl
  | succ k ih =>
    have hcast : ∀ {m n : Nat} (h : m = n) (u : Fin m → R),
        finSum u = finSum (fun i : Fin n => u ⟨i.val, h ▸ i.isLt⟩) := by
      intro m n h u; subst h; rfl
    have hdim : (k + 1) * s = k * s + s := Nat.succ_mul k s
    rw [hcast hdim]
    rw [finSum_add_nat]
    change _ = finSum (fun a : Fin k => finSum (fun b : Fin s => f a.castSucc b)) +
               finSum (fun b : Fin s => f (Fin.last k) b)
    have hleft :
        finSum (fun i : Fin (k * s) =>
          f (finDiv (⟨i.val, hdim.symm ▸ Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right _ _)⟩ : Fin ((k + 1) * s)))
            (finMod (⟨i.val, hdim.symm ▸ Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right _ _)⟩ : Fin ((k + 1) * s)))) =
        finSum (fun a : Fin k => finSum (fun b : Fin s => f a.castSucc b)) := by
      rw [← ih (fun a b => f a.castSucc b)]
      apply finSum_congr; intro i; rfl
    have hright :
        finSum (fun j : Fin s =>
          f (finDiv (⟨k * s + j.val, hdim.symm ▸ Nat.add_lt_add_left j.isLt _⟩ : Fin ((k + 1) * s)))
            (finMod (⟨k * s + j.val, hdim.symm ▸ Nat.add_lt_add_left j.isLt _⟩ : Fin ((k + 1) * s)))) =
        finSum (fun b : Fin s => f (Fin.last k) b) := by
      apply finSum_congr; intro j
      have hs : 0 < s := Nat.pos_of_ne_zero (fun h => by subst h; exact Fin.elim0 j)
      have h1 : finDiv (⟨k * s + j.val, hdim.symm ▸ Nat.add_lt_add_left j.isLt _⟩ : Fin ((k + 1) * s)) = Fin.last k := by
        apply Fin.ext
        change (k * s + j.val) / s = k
        rw [Nat.add_comm, Nat.add_mul_div_right _ _ hs, Nat.div_eq_of_lt j.isLt, Nat.zero_add]
      have h2 : finMod (⟨k * s + j.val, hdim.symm ▸ Nat.add_lt_add_left j.isLt _⟩ : Fin ((k + 1) * s)) = j := by
        apply Fin.ext
        change (k * s + j.val) % s = j.val
        rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt j.isLt]
      rw [h1, h2]
    rw [hleft, hright]

/-! ### Inner Product and Algebraic Cauchy–Schwarz -/

def dot {r : Nat} (u v : Fin r → R) : R :=
  finSum (fun a => u a * v a)

theorem dot_comm {r : Nat} (u v : Fin r → R) : dot u v = dot v u :=
  finSum_congr (fun a => OrdCommRing.mul_comm (u a) (v a))

theorem dot_add_left {r : Nat} (u v w : Fin r → R) :
    dot (fun a => u a + v a) w = dot u w + dot v w := by
  simp only [dot, ← finSum_add]
  exact finSum_congr (fun a => add_mul (u a) (v a) (w a))

theorem dot_add_right {r : Nat} (u v w : Fin r → R) :
    dot u (fun a => v a + w a) = dot u v + dot u w := by
  rw [dot_comm, dot_add_left, dot_comm v u, dot_comm w u]

theorem dot_sub_left {r : Nat} (u v w : Fin r → R) :
    dot (fun a => u a - v a) w = dot u w - dot v w := by
  simp only [dot, ← finSum_sub]
  exact finSum_congr (fun a => sub_mul (u a) (v a) (w a))

theorem dot_sub_right {r : Nat} (u v w : Fin r → R) :
    dot u (fun a => v a - w a) = dot u v - dot u w := by
  rw [dot_comm, dot_sub_left, dot_comm v u, dot_comm w u]

theorem dot_smul_left {r : Nat} (c : R) (u v : Fin r → R) :
    dot (fun a => c * u a) v = c * dot u v := by
  simp only [dot, ← finSum_mul_left]
  exact finSum_congr (fun a => OrdCommRing.mul_assoc c (u a) (v a))

theorem dot_smul_right {r : Nat} (c : R) (u v : Fin r → R) :
    dot u (fun a => c * v a) = c * dot u v := by
  rw [dot_comm, dot_smul_left, dot_comm]

theorem dot_zero_left {r : Nat} (v : Fin r → R) : dot (fun _ => (0 : R)) v = 0 := by
  simp only [dot]
  rw [finSum_congr (g := fun _ => (0 : R)) (fun a => zero_mul (v a))]
  exact finSum_zero r

theorem dot_zero_right {r : Nat} (u : Fin r → R) : dot u (fun _ => (0 : R)) = 0 := by
  rw [dot_comm, dot_zero_left]

theorem dot_self_nonneg {r : Nat} (u : Fin r → R) : 0 ≤ dot u u :=
  finSum_nonneg (fun a => mul_self_nonneg (u a))

theorem eq_zero_of_dot_self_eq_zero {r : Nat} {u : Fin r → R} (h : dot u u = 0) :
    ∀ a, u a = 0 := by
  intro a
  exact eq_zero_of_mul_self_eq_zero (finSum_eq_zero_of_nonneg (fun i => mul_self_nonneg (u i)) h a)

/-- Pure-algebra Cauchy–Schwarz inequality in any `OrdCommRing` (zero division, zero `sqrt`). -/
theorem cauchy_schwarz {r : Nat} (u v : Fin r → R) :
    dot u v * dot u v ≤ dot u u * dot v v := by
  by_cases hu : dot u u = 0
  · have hz : ∀ a, u a = 0 := eq_zero_of_dot_self_eq_zero hu
    have huv : dot u v = 0 := by
      rw [show u = (fun _ => (0 : R)) from funext hz, dot_zero_left]
    rw [huv, hu, zero_mul, zero_mul]
    exact OrdCommRing.le_refl (0 : R)
  · have hpos : 0 < dot u u :=
      (OrdCommRing.lt_iff_le_not_le 0 (dot u u)).mpr
        ⟨dot_self_nonneg u, fun hle => hu (OrdCommRing.le_antisymm hle (dot_self_nonneg u))⟩
    let w : Fin r → R := fun a => dot u u * v a - dot u v * u a
    have hnn : 0 ≤ dot w w := dot_self_nonneg w
    have hexpand : dot w w = dot u u * (dot u u * dot v v - dot u v * dot u v) := by
      dsimp only [w]
      rw [dot_sub_left, dot_sub_right, dot_sub_right,
          dot_smul_left, dot_smul_right, dot_smul_left, dot_smul_right,
          dot_smul_left, dot_smul_right, dot_smul_left, dot_smul_right,
          dot_comm v u]
      have hterm1 : dot u v * (dot u u * dot u v) = dot u u * (dot u v * dot u v) :=
        mul_left_comm _ _ _
      have hterm2 : dot u v * (dot u v * dot u u) = dot u u * (dot u v * dot u v) := by
        rw [OrdCommRing.mul_comm (dot u v) (dot u u), mul_left_comm]
      rw [hterm1, hterm2, sub_self, sub_zero]
      exact (mul_sub (dot u u) (dot u u * dot v v) (dot u v * dot u v)).symm
    rw [hexpand] at hnn
    exact le_of_sub_nonneg (nonneg_of_mul_nonneg_right hpos hnn)

theorem dot_sq_le_one_of_unit {r : Nat} {u v : Fin r → R}
    (hu : dot u u = 1) (hv : dot v v = 1) : dot u v * dot u v ≤ 1 := by
  have := cauchy_schwarz u v
  rwa [hu, hv, mul_one] at this

theorem dot_fourth_le_sq_of_unit {r : Nat} {u v : Fin r → R}
    (hu : dot u u = 1) (hv : dot v v = 1) :
    (dot u v * dot u v) * (dot u v * dot u v) ≤ dot u v * dot u v :=
  sq_le_self_of_nonneg_le_one (mul_self_nonneg (dot u v)) (dot_sq_le_one_of_unit hu hv)

end FinSumLemmas

/-! ## Section 3: Graphs, Gram Matrices, PSD-ness, and Orthonormal Representations -/

structure Graph (n : Nat) where
  adj      : Fin n → Fin n → Prop
  symm     : ∀ i j, adj i j → adj j i
  loopless : ∀ i, ¬ adj i i

def IsIndepSet {n : Nat} (G : Graph n) (S : Fin n → Prop) : Prop :=
  ∀ i j, S i → S j → ¬ G.adj i j

section GramAndRep
variable {R : Type} [OrdCommRing R]

def gram {n r : Nat} (u : Fin n → Fin r → R) (i j : Fin n) : R :=
  dot (u i) (u j)

def quadForm {n : Nat} (M : Fin n → Fin n → R) (x : Fin n → R) : R :=
  finSum (fun i => finSum (fun j => x i * M i j * x j))

def IsSymm {n : Nat} (M : Fin n → Fin n → R) : Prop :=
  ∀ i j, M i j = M j i

def IsPSD {n : Nat} (M : Fin n → Fin n → R) : Prop :=
  ∀ x : Fin n → R, 0 ≤ quadForm M x

def linComb {n r : Nat} (u : Fin n → Fin r → R) (x : Fin n → R) : Fin r → R :=
  fun a => finSum (fun i => x i * u i a)

theorem gram_symm {n r : Nat} (u : Fin n → Fin r → R) : IsSymm (gram u) :=
  fun i j => dot_comm (u i) (u j)

/-- Exact Gram quadratic-form factorization: `xᵀ G x = ‖∑_i x_i u_i‖²`. -/
theorem gram_quadForm_eq_dot_self {n r : Nat} (u : Fin n → Fin r → R) (x : Fin n → R) :
    quadForm (gram u) x = dot (linComb u x) (linComb u x) := by
  dsimp only [quadForm, gram, dot, linComb]
  calc
    finSum (fun i => finSum (fun j => x i * finSum (fun a => u i a * u j a) * x j))
      = finSum (fun i => finSum (fun j => finSum (fun a => (x i * u i a) * (x j * u j a)))) := by
          apply finSum_congr; intro i
          apply finSum_congr; intro j
          rw [← finSum_mul_left, ← finSum_mul_right]
          apply finSum_congr; intro a
          rw [OrdCommRing.mul_assoc (x i) (u i a * u j a) (x j),
              OrdCommRing.mul_assoc (u i a) (u j a) (x j),
              OrdCommRing.mul_comm (u j a) (x j),
              ← OrdCommRing.mul_assoc (x i) (u i a) (x j * u j a)]
    _ = finSum (fun i => finSum (fun a => finSum (fun j => (x i * u i a) * (x j * u j a)))) := by
          apply finSum_congr; intro i
          exact finSum_swap _
    _ = finSum (fun a => finSum (fun i => finSum (fun j => (x i * u i a) * (x j * u j a)))) :=
          finSum_swap _
    _ = finSum (fun a => finSum (fun i => x i * u i a) * finSum (fun j => x j * u j a)) := by
          apply finSum_congr; intro a
          rw [← finSum_mul_right]
          apply finSum_congr; intro i
          rw [← finSum_mul_left]

/-- Every Gram matrix over an `OrdCommRing` is positive semidefinite. -/
theorem gram_isPSD {n r : Nat} (u : Fin n → Fin r → R) : IsPSD (gram u) := by
  intro x
  rw [gram_quadForm_eq_dot_self]
  exact dot_self_nonneg (linComb u x)

/-- An orthonormal representation of graph `G` in `R^r`: unit-norm vectors assigned to
vertices, with non-adjacent distinct vertices orthogonal. -/
structure IsOrthonormalRep {n r : Nat} (G : Graph n) (u : Fin n → Fin r → R) : Prop where
  unit : ∀ i, dot (u i) (u i) = 1
  orth : ∀ i j, i ≠ j → ¬ G.adj i j → dot (u i) (u j) = 0

/-- Gram-matrix characterization of an orthonormal representation of `G`. -/
structure IsOrthonormalGram {n : Nat} (G : Graph n) (M : Fin n → Fin n → R) : Prop where
  symm : IsSymm M
  diag : ∀ i, M i i = 1
  zero : ∀ i j, i ≠ j → ¬ G.adj i j → M i j = 0
  psd  : IsPSD M

theorem orthonormalRep_to_orthonormalGram {n r : Nat} {G : Graph n} {u : Fin n → Fin r → R}
    (h : IsOrthonormalRep G u) : IsOrthonormalGram G (gram u) where
  symm := gram_symm u
  diag := h.unit
  zero := h.orth
  psd  := gram_isPSD u

end GramAndRep

/-! ## Section 4: Kronecker Embedding `q_v = u_v ⊗ u_v` & Schur-Product / Square Theorem -/

section SchurTheorem
variable {R : Type} [OrdCommRing R]

/-- Flattened Kronecker (tensor) product `u ⊗ v ∈ R^{r·s}` with `idx ↦ (idx / s, idx % s)`. -/
def kronVec {r s : Nat} (u : Fin r → R) (v : Fin s → R) : Fin (r * s) → R :=
  fun idx => u (finDiv idx) * v (finMod idx)

/-- Tensor self-embedding `q_v = u_v ⊗ u_v ∈ R^{r²}`. -/
def kronSq {r : Nat} (u : Fin r → R) : Fin (r * r) → R :=
  kronVec u u

/-- Exact Kronecker inner product identity: `⟨u₁ ⊗ v₁, u₂ ⊗ v₂⟩ = ⟨u₁, u₂⟩ · ⟨v₁, v₂⟩`. -/
theorem dot_kronVec {r s : Nat} (u₁ u₂ : Fin r → R) (v₁ v₂ : Fin s → R) :
    dot (kronVec u₁ v₁) (kronVec u₂ v₂) = dot u₁ u₂ * dot v₁ v₂ := by
  dsimp only [dot, kronVec]
  calc
    finSum (fun idx : Fin (r * s) =>
      (u₁ (finDiv idx) * v₁ (finMod idx)) * (u₂ (finDiv idx) * v₂ (finMod idx)))
      = finSum (fun idx : Fin (r * s) =>
          (u₁ (finDiv idx) * u₂ (finDiv idx)) * (v₁ (finMod idx) * v₂ (finMod idx))) := by
            apply finSum_congr; intro idx; exact mul_mul_mul_comm _ _ _ _
    _ = finSum (fun a : Fin r => finSum (fun b : Fin s => (u₁ a * u₂ a) * (v₁ b * v₂ b))) :=
          finSum_mul_nat (fun a b => (u₁ a * u₂ a) * (v₁ b * v₂ b))
    _ = finSum (fun a : Fin r => u₁ a * u₂ a) * finSum (fun b : Fin s => v₁ b * v₂ b) := by
          rw [← finSum_mul_right]
          apply finSum_congr; intro a
          exact finSum_mul_left _ _

/-- Key identity for the tensor square: `⟨u ⊗ u, v ⊗ v⟩ = ⟨u, v⟩²`. -/
theorem dot_kronSq {r : Nat} (u v : Fin r → R) :
    dot (kronSq u) (kronSq v) = dot u v * dot u v :=
  dot_kronVec u v u v

/-- Entrywise (Schur/Hadamard) product of matrices. -/
def schurProd {n : Nat} (A B : Fin n → Fin n → R) : Fin n → Fin n → R :=
  fun i j => A i j * B i j

/-- Entrywise (Schur/Hadamard) square `(G^{∘ 2})_{ij} = (G_{ij})²`. -/
def schurSq {n : Nat} (G : Fin n → Fin n → R) : Fin n → Fin n → R :=
  schurProd G G

/-- Iterated entrywise (Schur) power `G^{∘ (k+1)}`. -/
def schurPow {n : Nat} (G : Fin n → Fin n → R) : Nat → Fin n → Fin n → R
  | 0     => G
  | k + 1 => schurProd (schurPow G k) G

/-- **Schur Product Theorem (Gram Factorization)**:
The entrywise product of two Gram matrices equals the Gram matrix of `u_i ⊗ v_i`. -/
theorem schurProd_gram_eq_gram_kron {n r s : Nat}
    (u : Fin n → Fin r → R) (v : Fin n → Fin s → R) :
    schurProd (gram u) (gram v) = gram (fun i => kronVec (u i) (v i)) := by
  funext i j
  exact (dot_kronVec (u i) (u j) (v i) (v j)).symm

/-- **Schur Product Theorem (PSD Preservation)**:
The entrywise product of two Gram matrices is PSD. -/
theorem schurProd_gram_isPSD {n r s : Nat}
    (u : Fin n → Fin r → R) (v : Fin n → Fin s → R) :
    IsPSD (schurProd (gram u) (gram v)) := by
  rw [schurProd_gram_eq_gram_kron]
  exact gram_isPSD _

/-- For `q_v = u_v ⊗ u_v`, `gram q = schurSq (gram u)`. -/
theorem schurSq_gram_eq_gram_kronSq {n r : Nat} (u : Fin n → Fin r → R) :
    schurSq (gram u) = gram (fun i => kronSq (u i)) :=
  schurProd_gram_eq_gram_kron u u

/-- **Main Theorem (Bucket 26)**: The tensor-square embedding `q_v = u_v ⊗ u_v` preserves
orthonormal representations (unit diagonal and zero on non-edges). -/
theorem schurSq_orthonormalRep {n r : Nat} {G : Graph n} {u : Fin n → Fin r → R}
    (h : IsOrthonormalRep G u) : IsOrthonormalRep G (fun i => kronSq (u i)) where
  unit i := by
    rw [dot_kronSq, h.unit i, mul_one]
  orth i j hne hnadj := by
    rw [dot_kronSq, h.orth i j hne hnadj, mul_zero]

/-- **Main Theorem (Bucket 26, Gram form)**: The entrywise/Schur square `(G_{ij})²` of an
orthonormal-representation Gram matrix preserves symmetry, diagonal `1`, zero on non-edges,
and PSD-ness (explicitly certified by `q_v = u_v ⊗ u_v`). -/
theorem schurSq_preserves_orthonormalGram {n r : Nat} {G : Graph n} {u : Fin n → Fin r → R}
    (h : IsOrthonormalRep G u) : IsOrthonormalGram G (schurSq (gram u)) := by
  rw [schurSq_gram_eq_gram_kronSq]
  exact orthonormalRep_to_orthonormalGram (schurSq_orthonormalRep h)

/-- Explicit PSD quadratic form witness for `G^{∘ 2}`:
`xᵀ G^{∘ 2} x = ‖∑_i x_i (u_i ⊗ u_i)‖² ≥ 0`. -/
theorem schurSq_quadForm_eq_norm_sq {n r : Nat} (u : Fin n → Fin r → R) (x : Fin n → R) :
    quadForm (schurSq (gram u)) x =
      dot (linComb (fun i => kronSq (u i)) x) (linComb (fun i => kronSq (u i)) x) := by
  rw [schurSq_gram_eq_gram_kronSq]
  exact gram_quadForm_eq_dot_self _ x

/-- Entrywise product of two orthonormal representations of `G` is again an orthonormal
representation of `G`. -/
theorem schurProd_orthonormalRep {n r s : Nat} {G : Graph n}
    {u : Fin n → Fin r → R} {v : Fin n → Fin s → R}
    (hu : IsOrthonormalRep G u) (hv : IsOrthonormalRep G v) :
    IsOrthonormalRep G (fun i => kronVec (u i) (v i)) where
  unit i := by
    rw [dot_kronVec, hu.unit i, hv.unit i, mul_one]
  orth i j hne hnadj := by
    rw [dot_kronVec, hu.orth i j hne hnadj, zero_mul]

/-- Every Schur power `G^{∘ (k+1)}` preserves symmetry, diagonal `1`, zero on non-edges,
and explicit Gram factorization (hence PSD-ness). -/
theorem schurPow_preserves_orthonormalGram {n r : Nat} {G : Graph n} {u : Fin n → Fin r → R}
    (h : IsOrthonormalRep G u) :
    ∀ k : Nat, ∃ (m : Nat) (q : Fin n → Fin m → R),
      IsOrthonormalRep G q ∧ schurPow (gram u) k = gram q
  | 0 => ⟨r, u, h, rfl⟩
  | k + 1 => by
    obtain ⟨m, q, hq, heq⟩ := schurPow_preserves_orthonormalGram h k
    refine ⟨m * r, fun i => kronVec (q i) (u i), schurProd_orthonormalRep hq h, ?_⟩
    simp only [schurPow, heq]
    exact schurProd_gram_eq_gram_kron q u

theorem schurPow_isOrthonormalGram {n r : Nat} {G : Graph n} {u : Fin n → Fin r → R}
    (h : IsOrthonormalRep G u) (k : Nat) : IsOrthonormalGram G (schurPow (gram u) k) := by
  obtain ⟨_, _, hq, heq⟩ := schurPow_preserves_orthonormalGram h k
  rw [heq]
  exact orthonormalRep_to_orthonormalGram hq

/-- Strong graph product `G₁ ⊠ G₂` on `Fin (n₁ * n₂)` via `idx ↦ (idx / n₂, idx % n₂)`. -/
def strongProdGraph {n₁ n₂ : Nat} (G₁ : Graph n₁) (G₂ : Graph n₂) : Graph (n₁ * n₂) where
  adj idx₁ idx₂ :=
    idx₁ ≠ idx₂ ∧
    (G₁.adj (finDiv idx₁) (finDiv idx₂) ∨ finDiv idx₁ = finDiv idx₂) ∧
    (G₂.adj (finMod idx₁) (finMod idx₂) ∨ finMod idx₁ = finMod idx₂)
  symm idx₁ idx₂ h := by
    refine ⟨h.1.symm, ?_, ?_⟩
    · cases h.2.1 with
      | inl ha => exact Or.inl (G₁.symm _ _ ha)
      | inr he => exact Or.inr he.symm
    · cases h.2.2 with
      | inl ha => exact Or.inl (G₂.symm _ _ ha)
      | inr he => exact Or.inr he.symm
  loopless idx h := h.1 rfl

/-- Tensor product of orthonormal representations is an orthonormal representation of `G₁ ⊠ G₂`. -/
theorem strongProd_orthonormalRep {n₁ n₂ r₁ r₂ : Nat}
    {G₁ : Graph n₁} {G₂ : Graph n₂}
    {u₁ : Fin n₁ → Fin r₁ → R} {u₂ : Fin n₂ → Fin r₂ → R}
    (h₁ : IsOrthonormalRep G₁ u₁) (h₂ : IsOrthonormalRep G₂ u₂) :
    IsOrthonormalRep (strongProdGraph G₁ G₂)
      (fun idx => kronVec (u₁ (finDiv idx)) (u₂ (finMod idx))) where
  unit idx := by
    rw [dot_kronVec, h₁.unit, h₂.unit, mul_one]
  orth idx₁ idx₂ hne hnadj := by
    rw [dot_kronVec]
    by_cases h1 : G₁.adj (finDiv idx₁) (finDiv idx₂) ∨ finDiv idx₁ = finDiv idx₂
    · have h2 : ¬ (G₂.adj (finMod idx₁) (finMod idx₂) ∨ finMod idx₁ = finMod idx₂) :=
        fun hh => hnadj ⟨hne, h1, hh⟩
      rw [h₂.orth _ _ (fun he => h2 (Or.inr he)) (fun ha => h2 (Or.inl ha)), mul_zero]
    · rw [h₁.orth _ _ (fun he => h1 (Or.inr he)) (fun ha => h1 (Or.inl ha)), zero_mul]

/-- Schur square commutes with the Kronecker product of Gram matrices:
`((G₁ ⊗ G₂)^{∘ 2}) = G₁^{∘ 2} ⊗ G₂^{∘ 2}`. -/
theorem schurSq_strongProd_comm {n₁ n₂ r₁ r₂ : Nat}
    (u₁ : Fin n₁ → Fin r₁ → R) (u₂ : Fin n₂ → Fin r₂ → R) :
    ∀ idx₁ idx₂ : Fin (n₁ * n₂),
      (dot (kronVec (u₁ (finDiv idx₁)) (u₂ (finMod idx₁)))
           (kronVec (u₁ (finDiv idx₂)) (u₂ (finMod idx₂)))) *
      (dot (kronVec (u₁ (finDiv idx₁)) (u₂ (finMod idx₁)))
           (kronVec (u₁ (finDiv idx₂)) (u₂ (finMod idx₂)))) =
      schurSq (gram u₁) (finDiv idx₁) (finDiv idx₂) *
      schurSq (gram u₂) (finMod idx₁) (finMod idx₂) := by
  intro idx₁ idx₂
  dsimp only [schurSq, schurProd, gram]
  rw [dot_kronVec]
  exact mul_mul_mul_comm _ _ _ _

end SchurTheorem

/-! ## Section 5: `Sym²` Matrix Action, Degree-4 Frame Superoperator & `ϑ` Obstruction -/

section FrameSuperoperator
variable {R : Type} [OrdCommRing R]

/-- Rank-1 symmetric matrix embedding `q_v = u_v u_vᵀ` in `Sym²(R^r)`. -/
def matSym2 {r : Nat} (u : Fin r → R) : Fin r → Fin r → R :=
  fun a b => u a * u b

theorem matSym2_isSymm {r : Nat} (u : Fin r → R) : IsSymm (matSym2 u) :=
  fun a b => OrdCommRing.mul_comm (u a) (u b)

/-- Frobenius inner product on `r × r` matrices. -/
def frobDot {r : Nat} (X Y : Fin r → Fin r → R) : R :=
  finSum (fun a => finSum (fun b => X a b * Y a b))

theorem frobDot_matSym2 {r : Nat} (u v : Fin r → R) :
    frobDot (matSym2 u) (matSym2 v) = dot u v * dot u v := by
  dsimp only [frobDot, matSym2, dot]
  calc
    finSum (fun a => finSum (fun b => (u a * u b) * (v a * v b)))
      = finSum (fun a => finSum (fun b => (u a * v a) * (u b * v b))) := by
          apply finSum_congr; intro a
          apply finSum_congr; intro b
          exact mul_mul_mul_comm _ _ _ _
    _ = finSum (fun a => u a * v a) * finSum (fun b => u b * v b) := by
          rw [← finSum_mul_right]
          apply finSum_congr; intro a
          exact finSum_mul_left _ _

/-- Degree-4 frame superoperator acting directly on `r × r` matrices:
`ℱ_w(M) = ∑_v w_v ⟨u_v u_vᵀ, M⟩_F (u_v u_vᵀ)`. -/
def frameOp2 {n r : Nat} (u : Fin n → Fin r → R) (w : Fin n → R)
    (M : Fin r → Fin r → R) : Fin r → Fin r → R :=
  fun a b => finSum (fun i => w i * frobDot (matSym2 (u i)) M * matSym2 (u i) a b)

/-- `ℱ_w` maps into (and therefore preserves) the symmetric subspace `Sym²(R^r)`. -/
theorem frameOp2_preserves_symm {n r : Nat} (u : Fin n → Fin r → R) (w : Fin n → R)
    (M : Fin r → Fin r → R) : IsSymm (frameOp2 u w M) := by
  intro a b
  dsimp only [frameOp2]
  apply finSum_congr; intro i
  rw [matSym2_isSymm (u i) a b]

/-- General weighted frame operator `ℱ_w = ∑_i w_i q_i q_iᵀ` on `R^m`. -/
def frameOp {n m : Nat} (q : Fin n → Fin m → R) (w : Fin n → R) (x : Fin m → R) : Fin m → R :=
  fun a => finSum (fun i => w i * dot (q i) x * q i a)

theorem frameOp_quadForm {n m : Nat} (q : Fin n → Fin m → R) (w : Fin n → R) (x : Fin m → R) :
    dot x (frameOp q w x) = finSum (fun i => w i * (dot (q i) x * dot (q i) x)) := by
  dsimp only [dot, frameOp]
  calc
    finSum (fun a => x a * finSum (fun i => w i * finSum (fun b => q i b * x b) * q i a))
      = finSum (fun a => finSum (fun i => x a * (w i * finSum (fun b => q i b * x b) * q i a))) := by
          apply finSum_congr; intro a; exact (finSum_mul_left _ _).symm
    _ = finSum (fun i => finSum (fun a => x a * (w i * finSum (fun b => q i b * x b) * q i a))) :=
          finSum_swap _
    _ = finSum (fun i => w i * (finSum (fun b => q i b * x b) * finSum (fun b => q i b * x b))) := by
          apply finSum_congr; intro i
          calc
            finSum (fun a => x a * (w i * finSum (fun b => q i b * x b) * q i a))
              = finSum (fun a => (w i * finSum (fun b => q i b * x b)) * (q i a * x a)) := by
                  apply finSum_congr; intro a
                  rw [OrdCommRing.mul_comm (x a), OrdCommRing.mul_assoc, OrdCommRing.mul_comm (q i a)]
            _ = (w i * finSum (fun b => q i b * x b)) * finSum (fun a => q i a * x a) :=
                  finSum_mul_left _ _
            _ = w i * (finSum (fun b => q i b * x b) * finSum (fun a => q i a * x a)) :=
                  OrdCommRing.mul_assoc _ _ _

theorem frameOp_selfAdjoint {n m : Nat} (q : Fin n → Fin m → R) (w : Fin n → R)
    (x y : Fin m → R) : dot x (frameOp q w y) = dot (frameOp q w x) y := by
  have aux : ∀ a b : Fin m → R,
      dot a (frameOp q w b) = finSum (fun i => w i * (dot (q i) a * dot (q i) b)) := by
    intro a b
    dsimp only [dot, frameOp]
    calc
      finSum (fun k => a k * finSum (fun i => w i * finSum (fun l => q i l * b l) * q i k))
        = finSum (fun k => finSum (fun i => a k * (w i * finSum (fun l => q i l * b l) * q i k))) := by
            apply finSum_congr; intro k; exact (finSum_mul_left _ _).symm
      _ = finSum (fun i => finSum (fun k => a k * (w i * finSum (fun l => q i l * b l) * q i k))) :=
            finSum_swap _
      _ = finSum (fun i => w i * (finSum (fun l => q i l * a l) * finSum (fun l => q i l * b l))) := by
            apply finSum_congr; intro i
            calc
              finSum (fun k => a k * (w i * finSum (fun l => q i l * b l) * q i k))
                = finSum (fun k => (w i * finSum (fun l => q i l * b l)) * (q i k * a k)) := by
                    apply finSum_congr; intro k
                    rw [OrdCommRing.mul_comm (a k), OrdCommRing.mul_assoc, OrdCommRing.mul_comm (q i k)]
              _ = (w i * finSum (fun l => q i l * b l)) * finSum (fun k => q i k * a k) :=
                    finSum_mul_left _ _
              _ = w i * (finSum (fun l => q i l * a l) * finSum (fun l => q i l * b l)) := by
                    rw [OrdCommRing.mul_assoc, OrdCommRing.mul_comm (finSum (fun l => q i l * b l))]
  rw [aux x y, dot_comm (frameOp q w x) y, aux y x]
  apply finSum_congr; intro i
  rw [OrdCommRing.mul_comm (dot (q i) x) (dot (q i) y)]

theorem frameOp_isPSD {n m : Nat} (q : Fin n → Fin m → R) {w : Fin n → R}
    (hw : ∀ i, 0 ≤ w i) (x : Fin m → R) : 0 ≤ dot x (frameOp q w x) := by
  rw [frameOp_quadForm]
  exact finSum_nonneg (fun i => OrdCommRing.mul_nonneg (hw i) (mul_self_nonneg _))

/-- Standard basis vector `e_a` in `R^m`. -/
def stdBasis {m : Nat} (a : Fin m) : Fin m → R :=
  fun b => if b = a then 1 else 0

/-- Trace identity: `tr(ℱ_w) = ∑_i w_i ‖q_i‖²`. -/
theorem frameOp_trace {n m : Nat} (q : Fin n → Fin m → R) (w : Fin n → R) :
    finSum (fun a : Fin m => dot (stdBasis a) (frameOp q w (stdBasis a))) =
      finSum (fun i => w i * dot (q i) (q i)) := by
  calc
    finSum (fun a : Fin m => dot (stdBasis a) (frameOp q w (stdBasis a)))
      = finSum (fun a : Fin m => finSum (fun i => w i * (dot (q i) (stdBasis a) * dot (q i) (stdBasis a)))) := by
          apply finSum_congr; intro a; exact frameOp_quadForm q w (stdBasis a)
    _ = finSum (fun i => finSum (fun a : Fin m => w i * (dot (q i) (stdBasis a) * dot (q i) (stdBasis a)))) :=
          finSum_swap _
    _ = finSum (fun i => w i * dot (q i) (q i)) := by
          apply finSum_congr; intro i
          rw [finSum_mul_left]
          congr 1
          apply finSum_congr; intro a
          have hdot : dot (q i) (stdBasis a) = q i a := by
            dsimp only [dot, stdBasis]
            rw [finSum_congr (g := fun b => if b = a then q i b else 0)]
            · exact finSum_single a (q i)
            · intro b; by_cases h : b = a <;> simp [h, mul_one, mul_zero]
          rw [hdot]

theorem frameOp_trace_unit {n m : Nat} {q : Fin n → Fin m → R} (hq : ∀ i, dot (q i) (q i) = 1)
    (w : Fin n → R) :
    finSum (fun a : Fin m => dot (stdBasis a) (frameOp q w (stdBasis a))) = finSum w := by
  rw [frameOp_trace]
  exact finSum_congr (fun i => by rw [hq i, mul_one])

/-- **Exact Frame–Gram Operator-Norm Duality (pure algebra, zero spectral theorem)**:
For any vector family `q : Fin n → Fin m → R` and scalar `L ≥ 0`,
`ℱ_all ≼ L · I` holds if and only if `gram q ≼ L · I`. -/
theorem frameOp_bound_iff_gram_bound {n m : Nat} (q : Fin n → Fin m → R) {L : R} (hL : 0 ≤ L) :
    (∀ x : Fin m → R, dot x (frameOp q (fun _ => 1) x) ≤ L * dot x x) ↔
    (∀ y : Fin n → R, quadForm (gram q) y ≤ L * dot y y) := by
  -- Note: let y = Q x (so y_i = dot (q i) x) and z = linComb q y = Qᵀ y
  have hQ_norm : ∀ x : Fin m → R,
      dot x (frameOp q (fun _ => 1) x) = dot (fun i => dot (q i) x) (fun i => dot (q i) x) := by
    intro x
    rw [frameOp_quadForm]
    exact finSum_congr (fun i => OrdCommRing.one_mul _)
  have hpair : ∀ (x : Fin m → R) (y : Fin n → R),
      dot x (linComb q y) = dot (fun i => dot (q i) x) y := by
    intro x y
    dsimp only [dot, linComb]
    calc
      finSum (fun a => x a * finSum (fun i => y i * q i a))
        = finSum (fun a => finSum (fun i => x a * (y i * q i a))) := by
            apply finSum_congr; intro a; exact (finSum_mul_left _ _).symm
      _ = finSum (fun i => finSum (fun a => x a * (y i * q i a))) := finSum_swap _
      _ = finSum (fun i => finSum (fun a => q i a * x a) * y i) := by
            apply finSum_congr; intro i
            rw [← finSum_mul_right]
            apply finSum_congr; intro a
            rw [OrdCommRing.mul_comm (y i) (q i a),
                OrdCommRing.mul_comm (x a),
                OrdCommRing.mul_assoc,
                OrdCommRing.mul_comm (y i) (x a),
                ← OrdCommRing.mul_assoc]
  constructor
  · intro hF y
    rw [gram_quadForm_eq_dot_self]
    let z : Fin m → R := linComb q y
    by_cases hz : dot z z = 0
    · rw [hz]; exact OrdCommRing.mul_nonneg hL (dot_self_nonneg y)
    · have hpos : 0 < dot z z :=
        (OrdCommRing.lt_iff_le_not_le 0 (dot z z)).mpr
          ⟨dot_self_nonneg z, fun hle => hz (OrdCommRing.le_antisymm hle (dot_self_nonneg z))⟩
      have h1 : dot z z * dot z z = dot (fun i => dot (q i) z) y * dot (fun i => dot (q i) z) y := by
        rw [← hpair z y]
      have h2 : dot (fun i => dot (q i) z) y * dot (fun i => dot (q i) z) y ≤
                dot (fun i => dot (q i) z) (fun i => dot (q i) z) * dot y y :=
        cauchy_schwarz _ _
      have h3 : dot (fun i => dot (q i) z) (fun i => dot (q i) z) ≤ L * dot z z := by
        rw [← hQ_norm z]; exact hF z
      have h4 : dot (fun i => dot (q i) z) (fun i => dot (q i) z) * dot y y ≤
                (L * dot z z) * dot y y :=
        mul_le_mul_of_nonneg_right (dot_self_nonneg y) h3
      have h5 : dot z z * dot z z ≤ dot z z * (L * dot y y) := by
        have := OrdCommRing.le_trans (h1 ▸ h2) h4
        rwa [OrdCommRing.mul_assoc L (dot z z) (dot y y),
             mul_left_comm L (dot z z) (dot y y)] at this
      exact le_of_mul_le_mul_left hpos h5
  · intro hG x
    rw [hQ_norm x]
    let y : Fin n → R := fun i => dot (q i) x
    by_cases hy : dot y y = 0
    · rw [hy]; exact OrdCommRing.mul_nonneg hL (dot_self_nonneg x)
    · have hpos : 0 < dot y y :=
        (OrdCommRing.lt_iff_le_not_le 0 (dot y y)).mpr
          ⟨dot_self_nonneg y, fun hle => hy (OrdCommRing.le_antisymm hle (dot_self_nonneg y))⟩
      have h1 : dot y y * dot y y = dot x (linComb q y) * dot x (linComb q y) := by
        rw [hpair x y]
      have h2 : dot x (linComb q y) * dot x (linComb q y) ≤
                dot x x * dot (linComb q y) (linComb q y) :=
        cauchy_schwarz _ _
      have h3 : dot (linComb q y) (linComb q y) ≤ L * dot y y := by
        rw [← gram_quadForm_eq_dot_self]; exact hG y
      have h4 : dot x x * dot (linComb q y) (linComb q y) ≤
                dot x x * (L * dot y y) :=
        mul_le_mul_of_nonneg_left (dot_self_nonneg x) h3
      have h5 : dot y y * dot y y ≤ dot y y * (L * dot x x) := by
        have := OrdCommRing.le_trans (h1 ▸ h2) h4
        have hrhs : dot x x * (L * dot y y) = dot y y * (L * dot x x) := by
          rw [← OrdCommRing.mul_assoc, OrdCommRing.mul_comm (dot x x) L,
              OrdCommRing.mul_assoc, OrdCommRing.mul_comm (dot x x) (dot y y),
              ← OrdCommRing.mul_assoc, OrdCommRing.mul_comm L (dot y y),
              OrdCommRing.mul_assoc]
        rwa [hrhs] at this
      exact le_of_mul_le_mul_left hpos h5

/-- Specialization of frame–Gram duality to `q_v = u_v ⊗ u_v` and `G^{∘ 2}`. -/
theorem frameOp_kronSq_bound_iff_schurSq_bound {n r : Nat} (u : Fin n → Fin r → R)
    {L : R} (hL : 0 ≤ L) :
    (∀ x : Fin (r * r) → R, dot x (frameOp (fun i => kronSq (u i)) (fun _ => 1) x) ≤ L * dot x x) ↔
    (∀ y : Fin n → R, quadForm (schurSq (gram u)) y ≤ L * dot y y) := by
  rw [schurSq_gram_eq_gram_kronSq]
  exact frameOp_bound_iff_gram_bound (fun i => kronSq (u i)) hL

/-- Indicator weight of a decidable vertex subset `S`. -/
def indVec {n : Nat} (S : Fin n → Prop) [DecidablePred S] : Fin n → R :=
  fun i => if S i then 1 else 0

/-- For any orthonormal representation `q` and independent set `S`, the frame operator
`ℱ_S` satisfies Bessel's inequality `ℱ_S ≼ I`. -/
theorem frameOp_indep_bessel {n m : Nat} {G : Graph n} {q : Fin n → Fin m → R}
    (hq : IsOrthonormalRep G q) (S : Fin n → Prop) [DecidablePred S]
    (hS : IsIndepSet G S) (x : Fin m → R) :
    dot x (frameOp q (indVec S) x) ≤ dot x x := by
  let w : Fin n → R := indVec S
  let p : Fin m → R := frameOp q w x
  have horth : ∀ i j, S i → S j → dot (q i) (q j) = if i = j then 1 else 0 := by
    intro i j hi hj
    by_cases he : i = j
    · subst he; simp [hq.unit i]
    · simp only [he, ↓reduceIte]
      exact hq.orth i j he (hS i j hi hj)
  have hpp : dot p p = dot x p := by
    calc
      dot p p
        = dot p (frameOp q w x) := rfl
      _ = finSum (fun i => w i * (dot (q i) x * dot (q i) p)) := by
            dsimp only [dot, p, frameOp]
            calc
              finSum (fun a => p a * finSum (fun i => w i * dot (q i) x * q i a))
                = finSum (fun a => finSum (fun i => p a * (w i * dot (q i) x * q i a))) := by
                    apply finSum_congr; intro a; exact (finSum_mul_left _ _).symm
              _ = finSum (fun i => finSum (fun a => p a * (w i * dot (q i) x * q i a))) :=
                    finSum_swap _
              _ = finSum (fun i => w i * (dot (q i) x * dot (q i) p)) := by
                    apply finSum_congr; intro i
                    rw [show (fun a => p a * (w i * dot (q i) x * q i a)) =
                            (fun a => (w i * dot (q i) x) * (q i a * p a)) from by
                          funext a
                          rw [OrdCommRing.mul_comm (p a), OrdCommRing.mul_assoc,
                              OrdCommRing.mul_comm (q i a)]]
                    rw [finSum_mul_left, OrdCommRing.mul_assoc]
                    rfl
      _ = finSum (fun i => w i * (dot (q i) x * dot (q i) x)) := by
            apply finSum_congr; intro i
            by_cases hi : S i
            · have hqp : dot (q i) p = dot (q i) x := by
                dsimp only [p, dot, frameOp]
                calc
                  finSum (fun a => q i a * finSum (fun j => w j * finSum (fun b => q j b * x b) * q j a))
                    = finSum (fun a => finSum (fun j => q i a * (w j * finSum (fun b => q j b * x b) * q j a))) := by
                        apply finSum_congr; intro a; exact (finSum_mul_left _ _).symm
                  _ = finSum (fun j => finSum (fun a => q i a * (w j * finSum (fun b => q j b * x b) * q j a))) :=
                        finSum_swap _
                  _ = finSum (fun j => w j * dot (q j) x * dot (q i) (q j)) := by
                        apply finSum_congr; intro j
                        rw [show (fun a => q i a * (w j * finSum (fun b => q j b * x b) * q j a)) =
                                (fun a => (w j * dot (q j) x) * (q i a * q j a)) from by
                              funext a; exact mul_left_comm _ _ _]
                        rw [finSum_mul_left]; rfl
                  _ = finSum (fun j => if j = i then dot (q j) x else 0) := by
                        apply finSum_congr; intro j
                        by_cases hj : S j
                        · rw [horth i j hi hj]
                          by_cases he : i = j
                          · subst he; simp [w, indVec, hi, OrdCommRing.one_mul, mul_one]
                          · have hne : j ≠ i := fun h => he h.symm
                            simp [he, hne, mul_zero]
                        · have hne : j ≠ i := fun h => hj (h ▸ hi)
                          simp [w, indVec, hj, hne, zero_mul]
                  _ = dot (q i) x := finSum_single i (fun j => dot (q j) x)
              rw [hqp]
            · simp [w, indVec, hi, zero_mul]
      _ = dot x p := (frameOp_quadForm q w x).symm
  have hnn : 0 ≤ dot (fun a => x a - p a) (fun a => x a - p a) := dot_self_nonneg _
  rw [dot_sub_left, dot_sub_right, dot_sub_right, dot_comm p x, hpp, sub_self, sub_zero] at hnn
  exact le_of_sub_nonneg hnn

/-- Idempotence of the independent-set degree-4 frame superoperator: `ℱ_S (ℱ_S x) = ℱ_S x`. -/
theorem frameOp_indep_idempotent {n m : Nat} {G : Graph n} {q : Fin n → Fin m → R}
    (hq : IsOrthonormalRep G q) (S : Fin n → Prop) [DecidablePred S]
    (hS : IsIndepSet G S) (x : Fin m → R) :
    frameOp q (indVec S) (frameOp q (indVec S) x) = frameOp q (indVec S) x := by
  let w : Fin n → R := indVec S
  have horth : ∀ i j, S i → S j → dot (q i) (q j) = if i = j then 1 else 0 := by
    intro i j hi hj
    by_cases he : i = j
    · subst he; simp [hq.unit i]
    · simp only [he, ↓reduceIte]; exact hq.orth i j he (hS i j hi hj)
  funext a
  dsimp only [frameOp]
  apply finSum_congr; intro i
  by_cases hi : S i
  · have hqp : dot (q i) (frameOp q w x) = dot (q i) x := by
      dsimp only [dot, frameOp]
      calc
        finSum (fun k => q i k * finSum (fun j => w j * finSum (fun b => q j b * x b) * q j k))
          = finSum (fun k => finSum (fun j => q i k * (w j * finSum (fun b => q j b * x b) * q j k))) := by
              apply finSum_congr; intro k; exact (finSum_mul_left _ _).symm
        _ = finSum (fun j => finSum (fun k => q i k * (w j * finSum (fun b => q j b * x b) * q j k))) :=
              finSum_swap _
        _ = finSum (fun j => w j * dot (q j) x * dot (q i) (q j)) := by
              apply finSum_congr; intro j
              rw [show (fun k => q i k * (w j * finSum (fun b => q j b * x b) * q j k)) =
                      (fun k => (w j * dot (q j) x) * (q i k * q j k)) from by
                    funext k; exact mul_left_comm _ _ _]
              rw [finSum_mul_left]; rfl
        _ = finSum (fun j => if j = i then dot (q j) x else 0) := by
              apply finSum_congr; intro j
              by_cases hj : S j
              · rw [horth i j hi hj]
                by_cases he : i = j
                · subst he; simp [w, indVec, hi, OrdCommRing.one_mul, mul_one]
                · have hne : j ≠ i := fun h => he h.symm
                  simp [he, hne, mul_zero]
              · have hne : j ≠ i := fun h => hj (h ▸ hi)
                simp [w, indVec, hj, hne, zero_mul]
        _ = dot (q i) x := finSum_single i (fun j => dot (q j) x)
    rw [hqp]
  · simp [indVec, hi, zero_mul]

/-! ### Lovász `ϑ` Upper-Bound Witness & Bucket 26 Obstruction -/

/-- A witness certifying `ϑ(G) ≤ t`: an orthonormal representation `(u, h)` of `G` with
unit handle `‖h‖² = 1` such that `1 ≤ t · ⟨u_i, h⟩²` for every vertex `i`. -/
def IsThetaUpper {n : Nat} (G : Graph n) (t : R) : Prop :=
  ∃ (r : Nat) (u : Fin n → Fin r → R) (h : Fin r → R),
    IsOrthonormalRep G u ∧ dot h h = 1 ∧ ∀ i, 1 ≤ t * (dot (u i) h * dot (u i) h)

/-- **Bucket 26 Obstruction (General Form)**:
For ANY orthonormal representation `u` of `G` and ANY unit handle `c ∈ R^{r²}` for the degree-4
vectors `q_v = u_v ⊗ u_v`, if `1 ≤ t₄ · ⟨q_v, c⟩²` for all `v`, then `(q, c)` is a valid
orthonormal-rep witness certifying `IsThetaUpper G t₄`. Hence every valid lower bound on
`ϑ(G)` (such as `α(G)`, or `ϑ(G)` itself) is `≤ t₄`. -/
theorem degree4_frame_gives_thetaUpper {n r : Nat} {G : Graph n}
    {u : Fin n → Fin r → R} (hu : IsOrthonormalRep G u)
    {c : Fin (r * r) → R} (hc : dot c c = 1)
    {t4 : R} (ht4 : ∀ i, 1 ≤ t4 * (dot (kronSq (u i)) c * dot (kronSq (u i)) c)) :
    IsThetaUpper G t4 :=
  ⟨r * r, fun i => kronSq (u i), c, schurSq_orthonormalRep hu, hc, ht4⟩

/-- **Bucket 26 Obstruction (Handle Squaring)**:
Squaring an orthonormal rep `(u, h)` with bound `t` gives a valid degree-4 orthonormal rep
`(u_v ⊗ u_v, h ⊗ h)` with bound `t²`, which is strictly weaker whenever `1 < t`. -/
theorem schurSq_handle_gives_thetaUpper {n r : Nat} {G : Graph n}
    {u : Fin n → Fin r → R} {h : Fin r → R} {t : R}
    (hu : IsOrthonormalRep G u) (hh : dot h h = 1)
    (ht : ∀ i, 1 ≤ t * (dot (u i) h * dot (u i) h)) :
    IsThetaUpper G (t * t) := by
  refine degree4_frame_gives_thetaUpper hu (c := kronSq h) (by rw [dot_kronSq, hh, mul_one]) ?_
  intro i
  rw [dot_kronSq]
  have hsq_nn : 0 ≤ t * (dot (u i) h * dot (u i) h) :=
    OrdCommRing.le_trans zero_le_one (ht i)
  have hmul : 1 * 1 ≤ (t * (dot (u i) h * dot (u i) h)) * (t * (dot (u i) h * dot (u i) h)) := by
    have h1 := mul_le_mul_of_nonneg_left zero_le_one (ht i)
    have h2 := mul_le_mul_of_nonneg_right hsq_nn (ht i)
    rw [mul_one] at h1
    exact OrdCommRing.le_trans (by rwa [mul_one]) h2
  rw [mul_one] at hmul
  rwa [mul_mul_mul_comm] at hmul

/-- Strict handle-squaring loss: for any unit vectors `u, h` with `0 < ⟨u, h⟩² < 1`,
`⟨u ⊗ u, h ⊗ h⟩² = ⟨u, h⟩⁴ < ⟨u, h⟩²`. -/
theorem schurSq_handle_strictly_weaker {r : Nat} {u h : Fin r → R}
    (hpos : 0 < dot u h * dot u h) (hlt : dot u h * dot u h < 1) :
    dot (kronSq u) (kronSq h) * dot (kronSq u) (kronSq h) < dot u h * dot u h := by
  rw [dot_kronSq]
  exact sq_lt_self_of_pos_lt_one hpos hlt

/-- **Uniform Degree-4 Frame Bound**:
If `u` is an orthonormal rep of `G`, `c` is a unit vector with constant overlap
`⟨q_v, c⟩² = α` (e.g. vertex-transitive case), and `ℱ_all ≼ L · I` (equivalently
`G^{∘ 2} ≼ L · I`), then `n · α ≤ L`, and if `t₄ · α = 1` then `n ≤ L · t₄` and
`IsThetaUpper G t₄` (so `t₄ ≥ ϑ(G)`). -/
theorem frameOp_uniform_bound_ge_theta {n r : Nat} {G : Graph n}
    {u : Fin n → Fin r → R} (hu : IsOrthonormalRep G u)
    {c : Fin (r * r) → R} (hc : dot c c = 1)
    {L α t4 : R}
    (hF : ∀ x, dot x (frameOp (fun i => kronSq (u i)) (fun _ => 1) x) ≤ L * dot x x)
    (hα : ∀ i, dot (kronSq (u i)) c * dot (kronSq (u i)) c = α)
    (ht4 : t4 * α = 1) :
    finSum (fun _ : Fin n => α) ≤ L ∧ IsThetaUpper G t4 := by
  refine ⟨?_, degree4_frame_gives_thetaUpper hu hc (fun i => by rw [hα i, ht4]; exact OrdCommRing.le_refl 1)⟩
  have h1 := hF c
  rw [hc, mul_one, frameOp_quadForm] at h1
  have h2 : finSum (fun i : Fin n => (1 : R) * (dot (kronSq (u i)) c * dot (kronSq (u i)) c)) =
            finSum (fun _ : Fin n => α) :=
    finSum_congr (fun i => by rw [OrdCommRing.one_mul, hα i])
  rwa [h2] at h1

/-- **Uniform Circulant Edge-Weakening** (division-free):
For any edge entry `0 < e < 1` (such as `C_5`: `e = 1/φ ≈ 0.618`, `C_7`: `e = 1/(2cos(π/7)) ≈ 0.555`),
`e² < e`, so `1 + 2e² < 1 + 2e` strictly. Therefore:
- the degree-4 ratio `n / (1 + 2e²)` is strictly larger than `n / (1 + 2e)` (i.e. strictly weaker),
- the uniform density factor `(1 + 2e²) / (1 + 2e)` is strictly `< 1` (`0.76589...` on `C_7`). -/
theorem schurSq_uniform_edge_weakening {e : R} (he0 : 0 < e) (he1 : e < 1) :
    e * e < e ∧ (1 + (e * e + e * e)) < (1 + (e + e)) := by
  have hsq : e * e < e := sq_lt_self_of_pos_lt_one he0 he1
  refine ⟨hsq, ?_⟩
  apply lt_of_sub_pos
  have heq : (1 + (e + e)) - (1 + (e * e + e * e)) = (e - e * e) + (e - e * e) := by
    rw [OrdCommRing.sub_eq_add_neg, neg_add, add_add_add_comm, OrdCommRing.add_neg_cancel,
        OrdCommRing.zero_add, neg_add, add_add_add_comm]
    simp only [← OrdCommRing.sub_eq_add_neg]
  rw [heq]
  have hd : 0 < e - e * e := sub_pos_of_lt hsq
  have hd_le : 0 ≤ e - e * e := ((OrdCommRing.lt_iff_le_not_le _ _).mp hd).1
  refine (OrdCommRing.lt_iff_le_not_le 0 ((e - e * e) + (e - e * e))).mpr ⟨add_nonneg hd_le hd_le, ?_⟩
  intro hle
  have hd_ge : e - e * e ≤ (e - e * e) + (e - e * e) := by
    have := OrdCommRing.add_le_add_left (e - e * e) hd_le
    rwa [add_zero] at this
  exact ((OrdCommRing.lt_iff_le_not_le _ _).mp hd).2 (OrdCommRing.le_trans hd_ge hle)

end FrameSuperoperator

/-! ## Section 6: Exact `C_7` Algebraic Polynomial Identity & Concrete `Rat` Witnesses -/

/-- Exact minimal-polynomial transfer for `C_7`'s Lovász edge entry `e_Lov = 1 / (2 cos(π/7))`:
in any `OrdCommRing`, if `e³ - 2e² - e + 1 = 0`, then `t = e²` satisfies `t³ - 6t² + 5t - 1 = 0`. -/
theorem c7_lovasz_edge_sq_poly {R : Type} [OrdCommRing R] {e : R}
    (he : e * e * e - (e * e + e * e) - e + 1 = 0) :
    let t := e * e
    t * t * t - (t * t + t * t + t * t + t * t + t * t + t * t) + (t + t + t + t + t) - 1 = 0 := by
  intro t
  -- From e³ - e = 2e² - 1, squaring gives e²(e² - 1)² = (2e² - 1)², i.e. t³ - 6t² + 5t - 1 = 0.
  have hrel : e * e * e - e = (e * e + e * e) - 1 := by
    have h1 := congrArg (fun x => x + ((e * e + e * e) - 1)) he
    rw [OrdCommRing.zero_add] at h1
    rw [← h1]
    simp only [OrdCommRing.sub_eq_add_neg]
    have hcancel : ∀ a b c d : R, a + -b + -c + d + (b + -d) = a + -c := by
      intro a b c d
      calc
        a + -b + -c + d + (b + -d)
          = a + -c + (-b + b) + (d + -d) := by
              rw [OrdCommRing.add_assoc a (-b) (-c), OrdCommRing.add_comm (-b) (-c),
                  ← OrdCommRing.add_assoc a (-c) (-b)]
              rw [OrdCommRing.add_assoc (a + -c) (-b) d]
              rw [OrdCommRing.add_assoc (a + -c) (-b + d) (b + -d)]
              rw [add_add_add_comm (-b) d b (-d)]
              rw [← OrdCommRing.add_assoc]
        _ = a + -c := by
              rw [neg_add_cancel, OrdCommRing.add_neg_cancel, add_zero, add_zero]
    exact (hcancel (e * e * e) (e * e + e * e) e 1).symm
  have hsq : (e * e * e - e) * (e * e * e - e) = ((e * e + e * e) - 1) * ((e * e + e * e) - 1) := by
    rw [hrel]
  have hLHS : (e * e * e - e) * (e * e * e - e) = t * t * t - (t * t + t * t) + t := by
    dsimp only [t]
    rw [sub_mul, mul_sub, mul_sub]
    have a1 : e * e * e * (e * e * e) = e * e * (e * e) * (e * e) := by
      simp only [OrdCommRing.mul_assoc]
    have a2 : e * e * e * e = e * e * (e * e) := by
      simp only [OrdCommRing.mul_assoc]
    have a3 : e * (e * e * e) = e * e * (e * e) := by
      simp only [OrdCommRing.mul_assoc]
    rw [a1, a2, a3]
    simp only [OrdCommRing.sub_eq_add_neg, neg_add, neg_neg, OrdCommRing.add_assoc]
  have hRHS : ((e * e + e * e) - 1) * ((e * e + e * e) - 1) =
              (t * t + t * t + t * t + t * t) - (t + t + t + t) + 1 := by
    dsimp only [t]
    rw [sub_mul, mul_sub, mul_sub, OrdCommRing.one_mul, mul_one,
        add_mul, OrdCommRing.mul_add, mul_one]
    simp only [OrdCommRing.sub_eq_add_neg, neg_add, neg_neg, OrdCommRing.add_assoc]
  rw [hLHS, hRHS] at hsq
  have hsub := congrArg (fun x => x - ((t * t + t * t + t * t + t * t) - (t + t + t + t) + 1)) hsq
  rw [sub_self] at hsub
  rw [← hsub]
  simp only [OrdCommRing.sub_eq_add_neg, neg_add, neg_neg]
  have hrearr : ∀ (A B C : R),
      A + (-B + -B + -B + -B + -B + -B) + (C + C + C + C + C) + -1 =
      A + (-B + -B) + C + (-B + -B + -B + -B + (C + C + C + C) + -1) := by
    intro A B C
    calc
      A + (-B + -B + -B + -B + -B + -B) + (C + C + C + C + C) + -1
        = (A + (-B + -B)) + ((-B + -B + -B + -B) + (C + (C + C + C + C)) + -1) := by
            simp only [OrdCommRing.add_assoc]
      _ = (A + (-B + -B)) + (C + ((-B + -B + -B + -B) + (C + C + C + C) + -1)) := by
            congr 1
            rw [← OrdCommRing.add_assoc (-B + -B + -B + -B) C (C + C + C + C),
                OrdCommRing.add_comm (-B + -B + -B + -B) C,
                OrdCommRing.add_assoc C (-B + -B + -B + -B) (C + C + C + C),
                OrdCommRing.add_assoc C]
      _ = A + (-B + -B) + C + (-B + -B + -B + -B + (C + C + C + C) + -1) := by
            simp only [OrdCommRing.add_assoc]
  exact hrearr (t * t * t) (t * t) t

/-- Concrete graph `P_3` (path `0 - 1 - 2`, non-edge `{0, 2}`). -/
def pathP3 : Graph 3 where
  adj i j := (i.val = 0 ∧ j.val = 1) ∨ (i.val = 1 ∧ j.val = 0) ∨
             (i.val = 1 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 1)
  symm i j h := by omega
  loopless i h := by omega

/-- Concrete exact rational orthonormal representation of `P_3` using the `(3,4,5)` triple:
`u_0 = (1, 0)`, `u_1 = (3/5, 4/5)`, `u_2 = (0, 1)`. -/
def p3Rep : Fin 3 → Fin 2 → Rat
  | ⟨0, _⟩, ⟨0, _⟩ => 1
  | ⟨0, _⟩, ⟨1, _⟩ => 0
  | ⟨1, _⟩, ⟨0, _⟩ => mkRat 3 5
  | ⟨1, _⟩, ⟨1, _⟩ => mkRat 4 5
  | ⟨2, _⟩, ⟨0, _⟩ => 0
  | ⟨2, _⟩, ⟨1, _⟩ => 1

private theorem dot_two_rat (a b c d : Rat) :
    dot (R := Rat) (r := 2) (fun i => if i.val = 0 then a else b) (fun i => if i.val = 0 then c else d) =
    a * c + b * d := by
  simp [dot, finSum, Fin.last, OrdCommRing.zero_add]

theorem p3Rep_isOrthonormalRep : IsOrthonormalRep pathP3 p3Rep where
  unit
    | ⟨0, _⟩ => by simp [dot, finSum, p3Rep, Fin.last, Rat.add_def, Rat.mul_def, Rat.normalize]
    | ⟨1, _⟩ => by
        simp [dot, finSum, p3Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
    | ⟨2, _⟩ => by simp [dot, finSum, p3Rep, Fin.last, Rat.add_def, Rat.mul_def, Rat.normalize]
  orth
    | ⟨0, _⟩, ⟨2, _⟩, _, _ => by simp [dot, finSum, p3Rep, Fin.last, Rat.add_def, Rat.mul_def]
    | ⟨2, _⟩, ⟨0, _⟩, _, _ => by simp [dot, finSum, p3Rep, Fin.last, Rat.add_def, Rat.mul_def]
    | ⟨0, _⟩, ⟨0, _⟩, h, _ => absurd rfl h
    | ⟨1, _⟩, ⟨1, _⟩, h, _ => absurd rfl h
    | ⟨2, _⟩, ⟨2, _⟩, h, _ => absurd rfl h
    | ⟨0, _⟩, ⟨1, _⟩, _, ha => absurd (Or.inl ⟨rfl, rfl⟩) ha
    | ⟨1, _⟩, ⟨0, _⟩, _, ha => absurd (Or.inr (Or.inl ⟨rfl, rfl⟩)) ha
    | ⟨1, _⟩, ⟨2, _⟩, _, ha => absurd (Or.inr (Or.inr (Or.inl ⟨rfl, rfl⟩))) ha
    | ⟨2, _⟩, ⟨1, _⟩, _, ha => absurd (Or.inr (Or.inr (Or.inr ⟨rfl, rfl⟩))) ha

/-- Schur square of `p3Rep`'s Gram matrix is a valid orthonormal-rep Gram matrix of `P_3`. -/
theorem p3Rep_schurSq_isOrthonormalGram : IsOrthonormalGram pathP3 (schurSq (gram p3Rep)) :=
  schurSq_preserves_orthonormalGram p3Rep_isOrthonormalRep

/-- Concrete strict edge weakening on `P_3`: `G_{01} = 3/5 → (G_{01})² = 9/25 < 3/5`. -/
theorem p3Rep_edge_weakening :
    gram p3Rep ⟨0, by decide⟩ ⟨1, by decide⟩ = mkRat 3 5 ∧
    schurSq (gram p3Rep) ⟨0, by decide⟩ ⟨1, by decide⟩ = mkRat 9 25 ∧
    schurSq (gram p3Rep) ⟨0, by decide⟩ ⟨1, by decide⟩ < gram p3Rep ⟨0, by decide⟩ ⟨1, by decide⟩ := by
  have hg : gram p3Rep ⟨0, by decide⟩ ⟨1, by decide⟩ = mkRat 3 5 := by
    simp [gram, dot, finSum, p3Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
  have hs : schurSq (gram p3Rep) ⟨0, by decide⟩ ⟨1, by decide⟩ = mkRat 9 25 := by
    dsimp only [schurSq, schurProd]
    rw [hg]
    simp [mkRat, Rat.mul_def, Rat.normalize]
  refine ⟨hg, hs, ?_⟩
  rw [hg, hs, Rat.lt_iff_sub_pos]
  show (0 : Rat) < mkRat 3 5 - mkRat 9 25
  have hsub : mkRat 3 5 - mkRat 9 25 = mkRat 6 25 := by
    rw [Rat.sub_eq_add_neg]
    have hneg : -(mkRat 9 25) = mkRat (-9) 25 := rfl
    rw [hneg]
    simp [Rat.add_def, mkRat, Rat.normalize]
  rw [hsub]
  show (0 : Rat).blt (mkRat 6 25) = true
  simp [Rat.blt, mkRat, Rat.normalize]

/-- Concrete graph `C_4` (4-cycle `0 - 1 - 2 - 3 - 0`, non-edges `{0, 2}`, `{1, 3}`). -/
def cycleC4 : Graph 4 where
  adj i j := (i.val + 1) % 4 = j.val ∨ (j.val + 1) % 4 = i.val
  symm i j h := by omega
  loopless i h := by omega

/-- Concrete exact rational orthonormal representation of `C_4` in `ℚ²`:
`u_0 = (1, 0)`, `u_1 = (3/5, 4/5)`, `u_2 = (0, 1)`, `u_3 = (-4/5, 3/5)`. -/
def c4Rep : Fin 4 → Fin 2 → Rat
  | ⟨0, _⟩, ⟨0, _⟩ => 1
  | ⟨0, _⟩, ⟨1, _⟩ => 0
  | ⟨1, _⟩, ⟨0, _⟩ => mkRat 3 5
  | ⟨1, _⟩, ⟨1, _⟩ => mkRat 4 5
  | ⟨2, _⟩, ⟨0, _⟩ => 0
  | ⟨2, _⟩, ⟨1, _⟩ => 1
  | ⟨3, _⟩, ⟨0, _⟩ => mkRat (-4) 5
  | ⟨3, _⟩, ⟨1, _⟩ => mkRat 3 5

theorem c4Rep_isOrthonormalRep : IsOrthonormalRep cycleC4 c4Rep where
  unit
    | ⟨0, _⟩ => by simp [dot, finSum, c4Rep, Fin.last, Rat.add_def, Rat.mul_def, Rat.normalize]
    | ⟨1, _⟩ => by simp [dot, finSum, c4Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
    | ⟨2, _⟩ => by simp [dot, finSum, c4Rep, Fin.last, Rat.add_def, Rat.mul_def, Rat.normalize]
    | ⟨3, _⟩ => by simp [dot, finSum, c4Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
  orth
    | ⟨0, _⟩, ⟨2, _⟩, _, _ => by simp [dot, finSum, c4Rep, Fin.last, Rat.add_def, Rat.mul_def]
    | ⟨2, _⟩, ⟨0, _⟩, _, _ => by simp [dot, finSum, c4Rep, Fin.last, Rat.add_def, Rat.mul_def]
    | ⟨1, _⟩, ⟨3, _⟩, _, _ => by simp [dot, finSum, c4Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
    | ⟨3, _⟩, ⟨1, _⟩, _, _ => by simp [dot, finSum, c4Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]
    | ⟨0, _⟩, ⟨0, _⟩, h, _ => absurd rfl h
    | ⟨1, _⟩, ⟨1, _⟩, h, _ => absurd rfl h
    | ⟨2, _⟩, ⟨2, _⟩, h, _ => absurd rfl h
    | ⟨3, _⟩, ⟨3, _⟩, h, _ => absurd rfl h
    | ⟨0, _⟩, ⟨1, _⟩, _, ha => absurd (Or.inl rfl) ha
    | ⟨1, _⟩, ⟨0, _⟩, _, ha => absurd (Or.inr rfl) ha
    | ⟨1, _⟩, ⟨2, _⟩, _, ha => absurd (Or.inl rfl) ha
    | ⟨2, _⟩, ⟨1, _⟩, _, ha => absurd (Or.inr rfl) ha
    | ⟨2, _⟩, ⟨3, _⟩, _, ha => absurd (Or.inl rfl) ha
    | ⟨3, _⟩, ⟨2, _⟩, _, ha => absurd (Or.inr rfl) ha
    | ⟨3, _⟩, ⟨0, _⟩, _, ha => absurd (Or.inl (by simp)) ha
    | ⟨0, _⟩, ⟨3, _⟩, _, ha => absurd (Or.inr (by simp)) ha

/-- Schur square of `c4Rep`'s Gram matrix is a valid orthonormal-rep Gram matrix of `C_4`,
with nonnegative edge entries `9/25` and `16/25`. -/
theorem c4Rep_schurSq_isOrthonormalGram : IsOrthonormalGram cycleC4 (schurSq (gram c4Rep)) :=
  schurSq_preserves_orthonormalGram c4Rep_isOrthonormalRep

theorem c4Rep_schurSq_entries :
    schurSq (gram c4Rep) ⟨0, by decide⟩ ⟨2, by decide⟩ = 0 ∧
    schurSq (gram c4Rep) ⟨1, by decide⟩ ⟨3, by decide⟩ = 0 ∧
    schurSq (gram c4Rep) ⟨0, by decide⟩ ⟨1, by decide⟩ = mkRat 9 25 ∧
    schurSq (gram c4Rep) ⟨1, by decide⟩ ⟨2, by decide⟩ = mkRat 16 25 ∧
    schurSq (gram c4Rep) ⟨3, by decide⟩ ⟨0, by decide⟩ = mkRat 16 25 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;>
    simp [schurSq, schurProd, gram, dot, finSum, c4Rep, Fin.last, mkRat, Rat.mul_def, Rat.add_def, Rat.normalize]

/-- Concrete `Int` Gram matrix witness on `K_3` (standard basis `e_0, e_1, e_2` in `ℤ³`). -/
def k3Graph : Graph 3 where
  adj i j := i ≠ j
  symm _ _ h := h.symm
  loopless _ h := h rfl

def k3IntRep : Fin 3 → Fin 3 → Int := fun i j => if i = j then 1 else 0

theorem k3IntRep_isOrthonormalRep : IsOrthonormalRep k3Graph k3IntRep where
  unit
    | ⟨0, _⟩ => by simp [dot, finSum, k3IntRep, Fin.last]
    | ⟨1, _⟩ => by simp [dot, finSum, k3IntRep, Fin.last]
    | ⟨2, _⟩ => by simp [dot, finSum, k3IntRep, Fin.last]
  orth i j hne hnadj := absurd hne hnadj

theorem k3IntRep_schurSq_isOrthonormalGram : IsOrthonormalGram k3Graph (schurSq (gram k3IntRep)) :=
  schurSq_preserves_orthonormalGram k3IntRep_isOrthonormalRep

/-! ## Axiom Audit -/

#print axioms gram_isPSD
#print axioms cauchy_schwarz
#print axioms dot_kronVec
#print axioms dot_kronSq
#print axioms schurProd_gram_isPSD
#print axioms schurSq_orthonormalRep
#print axioms schurSq_preserves_orthonormalGram
#print axioms schurSq_quadForm_eq_norm_sq
#print axioms schurPow_isOrthonormalGram
#print axioms strongProd_orthonormalRep
#print axioms schurSq_strongProd_comm
#print axioms frobDot_matSym2
#print axioms frameOp2_preserves_symm
#print axioms frameOp_trace_unit
#print axioms frameOp_bound_iff_gram_bound
#print axioms frameOp_kronSq_bound_iff_schurSq_bound
#print axioms frameOp_indep_bessel
#print axioms frameOp_indep_idempotent
#print axioms degree4_frame_gives_thetaUpper
#print axioms schurSq_handle_gives_thetaUpper
#print axioms schurSq_handle_strictly_weaker
#print axioms frameOp_uniform_bound_ge_theta
#print axioms schurSq_uniform_edge_weakening
#print axioms c7_lovasz_edge_sq_poly
#print axioms p3Rep_schurSq_isOrthonormalGram
#print axioms c4Rep_schurSq_isOrthonormalGram
#print axioms k3IntRep_schurSq_isOrthonormalGram

end Bucket26SchurRep
