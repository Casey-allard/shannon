/-!
# Vrana Axiom 2: Kronecker Closure Implies Submultiplicativity and the Power Bound

Standalone pure Lean 4.32.2 formalization (core/`Init` only, zero external imports,
zero `sorry`, zero `axiom`, zero `native_decide`, zero `partial`).

## Main Results

1. **Exact Nonnegative Rationals (`Qnn`)**: self-contained unquotiented nonnegative
   rationals with decidable cross-multiplication order (`le`, `lt`, `eqv`), field
   operations (`add`, `mul`, `inv`, `pow`, `subOfLt`), and ordered-semiring lemmas.
2. **Finite Simple Graphs (`FinGraph n`), Strong Product (`strongProd`), and Powers
   (`strongPow`)**: defined on `Fin n` with exact product coordinate bijection
   (`prodEnc`, `prodFst`, `prodSnd`) and Fubini summation lemma (`sumFin_prod`).
3. **Rational / `Nat`-Scaled Anti-Blocking Corners (`ScaledVec`, `VranaFamily`)**:
   packages `C(G) ⊆ STAB(G)°` (validity, Axiom 1), downward closure, nonemptiness (`0 ∈ C(G)`),
   convexity over `Qnn`, and **Kronecker closure** (Axiom 2):
   `b_G ∈ C(G) → b_H ∈ C(H) → (b_G ⊗ b_H) ∈ C(G ⊠ H)`.
4. **Uniform-Radius Functional `φ` — Submultiplicativity (all 3 formulations)**:
   - Upper-cut / achievable-bound submultiplicativity (`upperPhi_mul_mem`,
     handling arbitrary possibly-irrational infima such as `√5` and `ϑ(C₇)`):
     `upperPhi C G qG → upperPhi C H qH → upperPhi C (G ⊠ H) (qG * qH)`.
   - Rational-infimum submultiplicativity (`phiInf_submult`):
     `IsUniformRadiusInf C G vG → IsUniformRadiusInf C H vH →`
     `IsUniformRadiusInf C (G ⊠ H) vGH → vGH ≤ vG * vH`.
   - Attained-minimum submultiplicativity (`phiMin_submult`):
     `IsUniformRadiusMin C G vG → IsUniformRadiusMin C H vH →`
     `IsUniformRadiusMin C (G ⊠ H) vGH → vGH ≤ vG * vH`.
5. **Independence & Power Bounds (`α(G^{⊠ k}) ≤ φ(G)^k`)**:
   - `alpha_le_of_upperPhi` and `alpha_le_phiInf` (`α(G) ≤ φ(G)`).
   - `alpha_kbar_ge` (`α(K̄_m) = m`, hence `m ≤ q` for every `q ∈ upperPhi C (K̄_m)`).
   - `upperPhi_strongPow_pow` (for `k ≥ 1`) and `alpha_strongPow_le_upperPhi_pow` (all `k : Nat`).
   - `alpha_strongPow_le_phiInf_pow` and `alpha_strongPow_le_phiMin_pow` (all `k : Nat`).
   - `alpha_strongPow_root_free`: exact `Nat` form `|S| * q.den^k ≤ q.num^k` for every
     independent set `S` in `G^{⊠ k}` and every `q ∈ upperPhi C G`.
6. **Concrete Instantiation & Counterexample**:
   - Positive instance `trivialVranaFamily` (`∀ v, b_v ≤ 1/n`) satisfies every axiom of
     `VranaFamily` and achieves `φ(G) = |V(G)|` (`trivial_isUniformRadiusMin`).
   - Negative witness `c5_half_kron_invalid`: on `C₅`, the uniform vector `(1/2)·1` is
     valid in `STAB(C₅)°` (`c5_half_valid`), yet `(1/2)·1 ⊗ (1/2)·1 = (1/4)·1` violates
     validity on `C₅ ⊠ C₅` because of the 5-element Shannon independent set
     `{(0,0), (1,2), (2,4), (3,1), (4,3)}`.
-/

namespace VranaKronecker

/-! ## Part 1: Exact Nonnegative Rationals (`Qnn`) -/

/-- An unquotiented nonnegative rational number `num / den` with `den > 0`. -/
structure Qnn where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace Qnn

def ofNat (k : Nat) : Qnn := ⟨k, 1, Nat.zero_lt_one⟩
def zero : Qnn := ofNat 0
def one : Qnn := ofNat 1

def le (p q : Qnn) : Prop := p.num * q.den ≤ q.num * p.den
def lt (p q : Qnn) : Prop := p.num * q.den < q.num * p.den
def eqv (p q : Qnn) : Prop := p.num * q.den = q.num * p.den

def add (p q : Qnn) : Qnn :=
  ⟨p.num * q.den + q.num * p.den, p.den * q.den, Nat.mul_pos p.den_pos q.den_pos⟩

def mul (p q : Qnn) : Qnn :=
  ⟨p.num * q.num, p.den * q.den, Nat.mul_pos p.den_pos q.den_pos⟩

def inv (p : Qnn) (hp : 0 < p.num) : Qnn :=
  ⟨p.den, p.num, hp⟩

def pow (p : Qnn) : Nat → Qnn
  | 0 => one
  | k + 1 => (p.pow k).mul p

def subOfLt (p q : Qnn) (_hlt : p.lt q) : Qnn :=
  ⟨q.num * p.den - p.num * q.den, p.den * q.den, Nat.mul_pos p.den_pos q.den_pos⟩

instance (p q : Qnn) : Decidable (p.le q) :=
  inferInstanceAs (Decidable (p.num * q.den ≤ q.num * p.den))

instance (p q : Qnn) : Decidable (p.lt q) :=
  inferInstanceAs (Decidable (p.num * q.den < q.num * p.den))

theorem subOfLt_num_pos {p q : Qnn} (hlt : p.lt q) : 0 < (subOfLt p q hlt).num :=
  Nat.sub_pos_of_lt hlt

theorem mul_num_pos {p q : Qnn} (hp : 0 < p.num) (hq : 0 < q.num) : 0 < (p.mul q).num :=
  Nat.mul_pos hp hq

theorem pow_num_pos {p : Qnn} (hp : 0 < p.num) : ∀ k : Nat, 0 < (p.pow k).num
  | 0 => Nat.zero_lt_one
  | k + 1 => Nat.mul_pos (pow_num_pos hp k) hp

theorem le_refl (p : Qnn) : p.le p := Nat.le_refl _

theorem eqv_refl (p : Qnn) : p.eqv p := rfl

theorem eqv_symm {p q : Qnn} (h : p.eqv q) : q.eqv p := h.symm

theorem le_of_eqv {p q : Qnn} (h : p.eqv q) : p.le q := Nat.le_of_eq h

theorem le_of_lt {p q : Qnn} (h : p.lt q) : p.le q := Nat.le_of_lt h

theorem not_lt_of_le {p q : Qnn} (h : p.le q) : ¬ q.lt p := Nat.not_lt_of_ge h

theorem le_of_not_lt {p q : Qnn} (h : ¬ q.lt p) : p.le q := Nat.le_of_not_lt h

theorem lt_of_not_le {p q : Qnn} (h : ¬ p.le q) : q.lt p := Nat.lt_of_not_ge h

theorem le_total (p q : Qnn) : p.le q ∨ q.le p := Nat.le_total _ _

theorem le_antisymm_eqv {p q : Qnn} (h1 : p.le q) (h2 : q.le p) : p.eqv q :=
  Nat.le_antisymm h1 h2

theorem lt_irrefl (p : Qnn) : ¬ p.lt p := Nat.lt_irrefl _

private theorem nat_mul_cancel_pos {a b c : Nat} (hc : 0 < c) (h : a * c ≤ b * c) : a ≤ b :=
  Nat.le_of_mul_le_mul_right h hc

private theorem nat_mul_lt_cancel_pos {a b c : Nat} (h : a * c < b * c) : a < b :=
  Nat.lt_of_mul_lt_mul_right h

private theorem nat_eq_cancel_pos {a b c : Nat} (hc : 0 < c) (h : a * c = b * c) : a = b :=
  Nat.eq_of_mul_eq_mul_right hc h

theorem le_trans {p q r : Qnn} (h1 : p.le q) (h2 : q.le r) : p.le r := by
  dsimp [le] at *
  apply nat_mul_cancel_pos q.den_pos
  have ha : p.num * q.den * r.den ≤ q.num * p.den * r.den := Nat.mul_le_mul_right r.den h1
  have hb : q.num * r.den * p.den ≤ r.num * q.den * p.den := Nat.mul_le_mul_right p.den h2
  have hc : p.num * r.den * q.den = p.num * q.den * r.den := by
    rw [Nat.mul_assoc, Nat.mul_comm r.den q.den, ← Nat.mul_assoc]
  have hd : q.num * p.den * r.den = q.num * r.den * p.den := by
    rw [Nat.mul_assoc, Nat.mul_comm p.den r.den, ← Nat.mul_assoc]
  have he : r.num * q.den * p.den = r.num * p.den * q.den := by
    rw [Nat.mul_assoc, Nat.mul_comm q.den p.den, ← Nat.mul_assoc]
  rw [hc]
  exact Nat.le_trans ha (by rw [hd]; exact Nat.le_trans hb (by rw [he]; exact Nat.le_refl _))

theorem eqv_trans {p q r : Qnn} (h1 : p.eqv q) (h2 : q.eqv r) : p.eqv r :=
  le_antisymm_eqv (le_trans (le_of_eqv h1) (le_of_eqv h2))
    (le_trans (le_of_eqv h2.symm) (le_of_eqv h1.symm))

theorem lt_of_le_of_lt {p q r : Qnn} (h1 : p.le q) (h2 : q.lt r) : p.lt r := by
  dsimp [le, lt] at *
  apply nat_mul_lt_cancel_pos (c := q.den)
  have ha : p.num * q.den * r.den ≤ q.num * p.den * r.den := Nat.mul_le_mul_right r.den h1
  have hb : q.num * r.den * p.den < r.num * q.den * p.den :=
    Nat.mul_lt_mul_of_pos_right h2 p.den_pos
  have hc : p.num * r.den * q.den = p.num * q.den * r.den := by
    rw [Nat.mul_assoc, Nat.mul_comm r.den q.den, ← Nat.mul_assoc]
  have hd : q.num * p.den * r.den = q.num * r.den * p.den := by
    rw [Nat.mul_assoc, Nat.mul_comm p.den r.den, ← Nat.mul_assoc]
  have he : r.num * q.den * p.den = r.num * p.den * q.den := by
    rw [Nat.mul_assoc, Nat.mul_comm q.den p.den, ← Nat.mul_assoc]
  rw [hc]
  exact Nat.lt_of_le_of_lt ha (by rw [hd]; exact Nat.lt_of_lt_of_eq hb he)

theorem lt_of_lt_of_le {p q r : Qnn} (h1 : p.lt q) (h2 : q.le r) : p.lt r := by
  dsimp [le, lt] at *
  apply nat_mul_lt_cancel_pos (c := q.den)
  have ha : p.num * q.den * r.den < q.num * p.den * r.den :=
    Nat.mul_lt_mul_of_pos_right h1 r.den_pos
  have hb : q.num * r.den * p.den ≤ r.num * q.den * p.den := Nat.mul_le_mul_right p.den h2
  have hc : p.num * r.den * q.den = p.num * q.den * r.den := by
    rw [Nat.mul_assoc, Nat.mul_comm r.den q.den, ← Nat.mul_assoc]
  have hd : q.num * p.den * r.den = q.num * r.den * p.den := by
    rw [Nat.mul_assoc, Nat.mul_comm p.den r.den, ← Nat.mul_assoc]
  have he : r.num * q.den * p.den = r.num * p.den * q.den := by
    rw [Nat.mul_assoc, Nat.mul_comm q.den p.den, ← Nat.mul_assoc]
  rw [hc]
  exact Nat.lt_of_lt_of_le ha (by rw [hd]; exact Nat.le_trans hb (by rw [he]; exact Nat.le_refl _))

theorem lt_trans {p q r : Qnn} (h1 : p.lt q) (h2 : q.lt r) : p.lt r :=
  lt_of_le_of_lt (le_of_lt h1) h2

theorem mul_le_mul {p1 q1 p2 q2 : Qnn} (h1 : p1.le q1) (h2 : p2.le q2) :
    (p1.mul p2).le (q1.mul q2) := by
  dsimp [mul, le] at *
  have h := Nat.mul_le_mul h1 h2
  have lhs_eq : p1.num * p2.num * (q1.den * q2.den) = (p1.num * q1.den) * (p2.num * q2.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have rhs_eq : q1.num * q2.num * (p1.den * p2.den) = (q1.num * p1.den) * (q2.num * p2.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  rw [lhs_eq, rhs_eq]
  exact h

theorem mul_lt_mul_pos_left {p q r : Qnn} (hp : 0 < p.num) (h : q.lt r) :
    (p.mul q).lt (p.mul r) := by
  dsimp [mul, lt] at *
  have hmul : (p.num * p.den) * (q.num * r.den) < (p.num * p.den) * (r.num * q.den) :=
    Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos hp p.den_pos)
  have lhs_eq : p.num * q.num * (p.den * r.den) = (p.num * p.den) * (q.num * r.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have rhs_eq : p.num * r.num * (p.den * q.den) = (p.num * p.den) * (r.num * q.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  rw [lhs_eq, rhs_eq]
  exact hmul

theorem add_le_add {p1 q1 p2 q2 : Qnn} (h1 : p1.le q1) (h2 : p2.le q2) :
    (p1.add p2).le (q1.add q2) := by
  dsimp [add, le] at *
  have term1 : p1.num * p2.den * (q1.den * q2.den) ≤ q1.num * q2.den * (p1.den * p2.den) := by
    have ha : p1.num * q1.den * (p2.den * q2.den) ≤ q1.num * p1.den * (p2.den * q2.den) :=
      Nat.mul_le_mul_right (p2.den * q2.den) h1
    have lhs_eq : p1.num * p2.den * (q1.den * q2.den) = p1.num * q1.den * (p2.den * q2.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    have rhs_eq : q1.num * q2.den * (p1.den * p2.den) = q1.num * p1.den * (p2.den * q2.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    rw [lhs_eq, rhs_eq]; exact ha
  have term2 : p2.num * p1.den * (q1.den * q2.den) ≤ q2.num * q1.den * (p1.den * p2.den) := by
    have hb : p2.num * q2.den * (p1.den * q1.den) ≤ q2.num * p2.den * (p1.den * q1.den) :=
      Nat.mul_le_mul_right (p1.den * q1.den) h2
    have lhs_eq : p2.num * p1.den * (q1.den * q2.den) = p2.num * q2.den * (p1.den * q1.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    have rhs_eq : q2.num * q1.den * (p1.den * p2.den) = q2.num * p2.den * (p1.den * q1.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    rw [lhs_eq, rhs_eq]; exact hb
  rw [Nat.add_mul, Nat.add_mul]
  exact Nat.add_le_add term1 term2

theorem add_lt_add_left {p q r : Qnn} (h : q.lt r) : (p.add q).lt (p.add r) := by
  dsimp [add, lt] at *
  rw [Nat.add_mul, Nat.add_mul]
  have eq1 : p.num * q.den * (p.den * r.den) = p.num * r.den * (p.den * q.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have h2 : q.num * p.den * (p.den * r.den) < r.num * p.den * (p.den * q.den) := by
    have ha : (p.den * p.den) * (q.num * r.den) < (p.den * p.den) * (r.num * q.den) :=
      Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos p.den_pos p.den_pos)
    have lhs_eq : q.num * p.den * (p.den * r.den) = (p.den * p.den) * (q.num * r.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    have rhs_eq : r.num * p.den * (p.den * q.den) = (p.den * p.den) * (r.num * q.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    rw [lhs_eq, rhs_eq]; exact ha
  rw [eq1]
  exact Nat.add_lt_add_left h2 _

theorem add_lt_add_right {p q r : Qnn} (h : p.lt q) : (p.add r).lt (q.add r) := by
  dsimp [add, lt] at *
  rw [Nat.add_mul, Nat.add_mul]
  have eq2 : r.num * p.den * (q.den * r.den) = r.num * q.den * (p.den * r.den) := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have h1 : p.num * r.den * (q.den * r.den) < q.num * r.den * (p.den * r.den) := by
    have ha : (r.den * r.den) * (p.num * q.den) < (r.den * r.den) * (q.num * p.den) :=
      Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos r.den_pos r.den_pos)
    have lhs_eq : p.num * r.den * (q.den * r.den) = (r.den * r.den) * (p.num * q.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    have rhs_eq : q.num * r.den * (p.den * r.den) = (r.den * r.den) * (q.num * p.den) := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    rw [lhs_eq, rhs_eq]; exact ha
  rw [eq2]
  exact Nat.add_lt_add_right h1 _

theorem inv_mul_eqv {p q : Qnn} (hp : 0 < p.num) (hq : 0 < q.num) :
    ((p.inv hp).mul (q.inv hq)).eqv ((p.mul q).inv (mul_num_pos hp hq)) := rfl

theorem inv_pow_eqv {p : Qnn} (hp : 0 < p.num) :
    ∀ k : Nat, ((p.inv hp).pow k).eqv ((p.pow k).inv (pow_num_pos hp k))
  | 0 => rfl
  | k + 1 => by
    have ih := inv_pow_eqv hp k
    let q : Qnn := p.inv hp
    change (q.pow k).num * p.den * ((p.pow k).num * p.num) =
      (p.pow k).den * p.den * ((q.pow k).den * p.num)
    have ih' : (q.pow k).num * (p.pow k).num = (p.pow k).den * (q.pow k).den := ih
    calc (q.pow k).num * p.den * ((p.pow k).num * p.num)
        = ((q.pow k).num * (p.pow k).num) * (p.den * p.num) := by ac_rfl
      _ = ((p.pow k).den * (q.pow k).den) * (p.den * p.num) := by rw [ih']
      _ = (p.pow k).den * p.den * ((q.pow k).den * p.num) := by ac_rfl

theorem inv_inv_eqv {p : Qnn} (hp : 0 < p.num) :
    ((p.inv hp).inv p.den_pos).eqv p := rfl

theorem mul_inv_cancel_eqv {p : Qnn} (hp : 0 < p.num) :
    ((p.inv hp).mul p).eqv one := by
  dsimp [eqv, mul, inv, one, ofNat]
  rw [Nat.mul_one, Nat.one_mul, Nat.mul_comm]

theorem mul_one_eqv (p : Qnn) : (p.mul one).eqv p := by
  dsimp [eqv, mul, one, ofNat]
  simp only [Nat.mul_one]

theorem add_subOfLt_eqv {p q : Qnn} (hlt : p.lt q) :
    (p.add (subOfLt p q hlt)).eqv q := by
  dsimp [eqv, add, subOfLt, lt] at *
  have hle : p.num * q.den ≤ q.num * p.den := Nat.le_of_lt hlt
  have hsum : p.num * (p.den * q.den) + (q.num * p.den - p.num * q.den) * p.den =
      q.num * p.den * p.den := by
    rw [Nat.sub_mul]
    have hmul : p.num * (p.den * q.den) = p.num * q.den * p.den := by
      simp only [Nat.mul_left_comm, Nat.mul_comm]
    rw [hmul]
    exact Nat.add_sub_cancel' (Nat.mul_le_mul_right p.den hle)
  rw [hsum]
  simp only [Nat.mul_left_comm, Nat.mul_comm]

theorem add_mul_distrib_eqv (p q r : Qnn) :
    ((p.add q).mul r).eqv ((p.mul r).add (q.mul r)) := by
  dsimp [eqv, add, mul]
  have lhs_eq : (p.num * q.den + q.num * p.den) * r.num * (p.den * r.den * (q.den * r.den)) =
      (p.num * q.den * r.num + q.num * p.den * r.num) * (p.den * q.den * r.den * r.den) := by
    rw [Nat.add_mul, Nat.add_mul, Nat.add_mul]
    congr 1 <;> simp only [Nat.mul_left_comm, Nat.mul_comm]
  have rhs_eq : (p.num * r.num * (q.den * r.den) + q.num * r.num * (p.den * r.den)) *
      (p.den * q.den * r.den) =
      (p.num * q.den * r.num + q.num * p.den * r.num) * (p.den * q.den * r.den * r.den) := by
    rw [Nat.add_mul, Nat.add_mul]
    congr 1 <;> simp only [Nat.mul_left_comm, Nat.mul_comm]
  rw [lhs_eq, rhs_eq]

theorem mul_add_distrib_eqv (p q r : Qnn) :
    (p.mul (q.add r)).eqv ((p.mul q).add (p.mul r)) := by
  dsimp [eqv, add, mul]
  rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
  congr 1 <;> simp only [Nat.mul_left_comm, Nat.mul_comm]

theorem add_eqv_congr {p1 q1 p2 q2 : Qnn} (h1 : p1.eqv q1) (h2 : p2.eqv q2) :
    (p1.add p2).eqv (q1.add q2) :=
  le_antisymm_eqv (add_le_add (le_of_eqv h1) (le_of_eqv h2))
    (add_le_add (le_of_eqv h1.symm) (le_of_eqv h2.symm))

theorem mul_eqv_congr {p1 q1 p2 q2 : Qnn} (h1 : p1.eqv q1) (h2 : p2.eqv q2) :
    (p1.mul p2).eqv (q1.mul q2) :=
  le_antisymm_eqv (mul_le_mul (le_of_eqv h1) (le_of_eqv h2))
    (mul_le_mul (le_of_eqv h1.symm) (le_of_eqv h2.symm))

theorem mul_comm_eqv (p q : Qnn) : (p.mul q).eqv (q.mul p) := by
  dsimp [eqv, mul]
  rw [Nat.mul_comm p.num q.num, Nat.mul_comm p.den q.den]

theorem add_assoc_eqv (p q r : Qnn) : ((p.add q).add r).eqv (p.add (q.add r)) := by
  dsimp [eqv, add]
  simp only [Nat.add_mul, Nat.add_assoc]
  have h1 : p.num * q.den * r.den * (p.den * (q.den * r.den)) =
      p.num * (q.den * r.den) * (p.den * q.den * r.den) := by ac_rfl
  have h2 : q.num * p.den * r.den * (p.den * (q.den * r.den)) =
      q.num * r.den * p.den * (p.den * q.den * r.den) := by ac_rfl
  have h3 : r.num * (p.den * q.den) * (p.den * (q.den * r.den)) =
      r.num * q.den * p.den * (p.den * q.den * r.den) := by ac_rfl
  rw [h1, h2, h3]

theorem expand_add_mul_add_eqv (a b ε : Qnn) :
    ((a.add ε).mul (b.add ε)).eqv ((a.mul b).add (ε.mul ((a.add b).add ε))) := by
  have h1 : ((a.add ε).mul (b.add ε)).eqv ((a.mul (b.add ε)).add (ε.mul (b.add ε))) :=
    add_mul_distrib_eqv a ε (b.add ε)
  have h2 : ((a.mul (b.add ε)).add (ε.mul (b.add ε))).eqv
      (((a.mul b).add (a.mul ε)).add ((ε.mul b).add (ε.mul ε))) :=
    add_eqv_congr (mul_add_distrib_eqv a b ε) (mul_add_distrib_eqv ε b ε)
  have h3 : (((a.mul b).add (a.mul ε)).add ((ε.mul b).add (ε.mul ε))).eqv
      ((a.mul b).add (((a.mul ε).add (ε.mul b)).add (ε.mul ε))) :=
    eqv_trans (add_assoc_eqv _ _ _) (add_eqv_congr (eqv_refl _) (eqv_symm (add_assoc_eqv _ _ _)))
  have h4 : ((a.mul ε).add (ε.mul b)).eqv (ε.mul (a.add b)) :=
    eqv_trans (add_eqv_congr (mul_comm_eqv a ε) (eqv_refl _))
      (eqv_symm (mul_add_distrib_eqv ε a b))
  have h5 : (((a.mul ε).add (ε.mul b)).add (ε.mul ε)).eqv (ε.mul ((a.add b).add ε)) :=
    eqv_trans (add_eqv_congr h4 (eqv_refl _)) (eqv_symm (mul_add_distrib_eqv ε (a.add b) ε))
  exact eqv_trans h1 (eqv_trans h2 (eqv_trans h3 (add_eqv_congr (eqv_refl _) h5)))

theorem le_one_of_le_mul_inv {a b : Qnn} (hb : 0 < b.num) (h : a.le b) :
    (a.mul (b.inv hb)).le one := by
  dsimp [le, mul, inv, one, ofNat] at *
  rw [Nat.mul_one, Nat.one_mul, Nat.mul_comm a.den b.num]
  exact h

theorem pow_le_pow {p q : Qnn} (h : p.le q) : ∀ k : Nat, (p.pow k).le (q.pow k)
  | 0 => le_refl one
  | k + 1 => mul_le_mul (pow_le_pow h k) h

theorem ofNat_le_iff (a b : Nat) : (ofNat a).le (ofNat b) ↔ a ≤ b := by
  dsimp [le, ofNat]; simp

theorem ofNat_eq_iff_le {m n : Nat} (h : m ≤ n) : (ofNat m).le (ofNat n) :=
  (ofNat_le_iff m n).mpr h

end Qnn

/-! ## Part 2: Finite Summation, Simple Graphs, Strong Product, and Powers -/

/-- Sum `g 0 + g 1 + ... + g (k - 1)`. -/
def sumRange : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | k + 1, g => sumRange k g + g k

/-- Sum of `f : Fin n → Nat` over all elements of `Fin n`. -/
def sumFin {n : Nat} (f : Fin n → Nat) : Nat :=
  sumRange n (fun i => if h : i < n then f ⟨i, h⟩ else 0)

theorem sumRange_congr : ∀ {k : Nat} {g1 g2 : Nat → Nat},
    (∀ i, i < k → g1 i = g2 i) → sumRange k g1 = sumRange k g2
  | 0, _, _, _ => rfl
  | k + 1, _, _, h => by
    dsimp [sumRange]
    rw [sumRange_congr (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem sumRange_add : ∀ (a b : Nat) (g : Nat → Nat),
    sumRange (a + b) g = sumRange a g + sumRange b (fun i => g (a + i))
  | _, 0, _ => by simp [sumRange]
  | a, b + 1, g => by
    show sumRange (a + b) g + g (a + b) =
      sumRange a g + (sumRange b (fun i => g (a + i)) + g (a + b))
    rw [sumRange_add a b g, Nat.add_assoc]

theorem sumRange_mono : ∀ {k : Nat} {g1 g2 : Nat → Nat},
    (∀ i, i < k → g1 i ≤ g2 i) → sumRange k g1 ≤ sumRange k g2
  | 0, _, _, _ => Nat.le_refl 0
  | k + 1, _, _, h => by
    dsimp [sumRange]
    exact Nat.add_le_add (sumRange_mono (fun i hi => h i (Nat.lt_succ_of_lt hi)))
      (h k (Nat.lt_succ_self k))

theorem sumRange_const (c : Nat) : ∀ k : Nat, sumRange k (fun _ => c) = k * c
  | 0 => by simp [sumRange]
  | k + 1 => by
    dsimp [sumRange]
    rw [sumRange_const c k, Nat.succ_mul]

theorem sumRange_mul_left (c : Nat) : ∀ (k : Nat) (g : Nat → Nat),
    sumRange k (fun i => c * g i) = c * sumRange k g
  | 0, _ => by simp [sumRange]
  | k + 1, g => by
    dsimp [sumRange]
    rw [sumRange_mul_left c k g, Nat.mul_add]

theorem sumRange_add_fn : ∀ (k : Nat) (g1 g2 : Nat → Nat),
    sumRange k (fun i => g1 i + g2 i) = sumRange k g1 + sumRange k g2
  | 0, _, _ => rfl
  | k + 1, g1, g2 => by
    dsimp [sumRange]
    rw [sumRange_add_fn k g1 g2]
    omega

theorem sumRange_mul_right (c : Nat) : ∀ (k : Nat) (g : Nat → Nat),
    sumRange k (fun i => g i * c) = sumRange k g * c
  | 0, _ => by simp [sumRange]
  | k + 1, g => by
    dsimp [sumRange]
    rw [sumRange_mul_right c k g, Nat.add_mul]

theorem sumFin_congr {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i = g i) :
    sumFin f = sumFin g :=
  sumRange_congr (fun i hi => by simp [hi, h])

theorem sumFin_mono {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i ≤ g i) :
    sumFin f ≤ sumFin g :=
  sumRange_mono (fun i hi => by simp [hi]; exact h ⟨i, hi⟩)

theorem sumFin_const {n : Nat} (c : Nat) : sumFin (fun _ : Fin n => c) = n * c := by
  unfold sumFin
  rw [sumRange_congr (g2 := fun _ => c) (fun i hi => by simp [hi])]
  exact sumRange_const c n

theorem sumFin_mul_left {n : Nat} (c : Nat) (f : Fin n → Nat) :
    sumFin (fun i => c * f i) = c * sumFin f := by
  unfold sumFin
  rw [sumRange_congr (g2 := fun i => c * (if h : i < n then f ⟨i, h⟩ else 0))
    (fun i hi => by simp [hi])]
  exact sumRange_mul_left c n _

theorem sumFin_mul_right {n : Nat} (c : Nat) (f : Fin n → Nat) :
    sumFin (fun i => f i * c) = sumFin f * c := by
  unfold sumFin
  rw [sumRange_congr (g2 := fun i => (if h : i < n then f ⟨i, h⟩ else 0) * c)
    (fun i hi => by simp [hi])]
  exact sumRange_mul_right c n _

theorem sumFin_add_fn {n : Nat} (f g : Fin n → Nat) :
    sumFin (fun i => f i + g i) = sumFin f + sumFin g := by
  unfold sumFin
  rw [sumRange_congr (g2 := fun i =>
    (if h : i < n then f ⟨i, h⟩ else 0) + (if h : i < n then g ⟨i, h⟩ else 0))
    (fun i hi => by simp [hi])]
  exact sumRange_add_fn n _ _

theorem sumFin_zero {n : Nat} : sumFin (fun _ : Fin n => 0) = 0 := by
  rw [sumFin_const, Nat.mul_zero]

/-- Cardinality of a boolean subset of `Fin n`. -/
def cardBool {n : Nat} (S : Fin n → Bool) : Nat :=
  sumFin (fun i => if S i then 1 else 0)

theorem cardBool_all_true (n : Nat) : cardBool (fun _ : Fin n => true) = n := by
  unfold cardBool
  have h := sumFin_const (n := n) 1
  simp only [Nat.mul_one] at h
  exact h

theorem sumFin_ite_const {n : Nat} (S : Fin n → Bool) (r : Nat) :
    sumFin (fun i => if S i then r else 0) = cardBool S * r := by
  unfold cardBool
  rw [← sumFin_mul_right r]
  exact sumFin_congr (fun i => by cases S i <;> simp)

/-- First factor projection from `Fin (m * n)` to `Fin m`. -/
def prodFst (m n : Nat) (idx : Fin (m * n)) : Fin m :=
  ⟨idx.val / n,
    have hn : 0 < n := Nat.pos_of_ne_zero (fun h => by
      subst h
      simp at idx
      exact Nat.not_lt_zero _ idx.isLt)
    Nat.div_lt_of_lt_mul (Nat.lt_of_lt_of_eq idx.isLt (Nat.mul_comm m n))⟩

/-- Second factor projection from `Fin (m * n)` to `Fin n`. -/
def prodSnd (m n : Nat) (idx : Fin (m * n)) : Fin n :=
  ⟨idx.val % n,
    have hn : 0 < n := Nat.pos_of_ne_zero (fun h => by
      subst h
      simp at idx
      exact Nat.not_lt_zero _ idx.isLt)
    Nat.mod_lt _ hn⟩

/-- Product encoding `Fin m × Fin n → Fin (m * n)`. -/
def prodEnc (m n : Nat) (u : Fin m) (v : Fin n) : Fin (m * n) :=
  ⟨u.val * n + v.val, by
    have h1 : (u.val + 1) * n ≤ m * n := Nat.mul_le_mul_right n (Nat.succ_le_of_lt u.isLt)
    rw [Nat.succ_mul] at h1
    omega⟩

theorem prodFst_enc {m n : Nat} (u : Fin m) (v : Fin n) :
    prodFst m n (prodEnc m n u v) = u := by
  have hn : 0 < n := Nat.pos_of_ne_zero (fun h => by subst h; exact Nat.not_lt_zero _ v.isLt)
  apply Fin.ext
  dsimp [prodFst, prodEnc]
  rw [Nat.add_comm, Nat.add_mul_div_right _ _ hn, Nat.div_eq_of_lt v.isLt, Nat.zero_add]

theorem prodSnd_enc {m n : Nat} (u : Fin m) (v : Fin n) :
    prodSnd m n (prodEnc m n u v) = v := by
  apply Fin.ext
  dsimp [prodSnd, prodEnc]
  rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt v.isLt]

theorem prodEnc_fst_snd {m n : Nat} (idx : Fin (m * n)) :
    prodEnc m n (prodFst m n idx) (prodSnd m n idx) = idx := by
  apply Fin.ext
  dsimp [prodEnc, prodFst, prodSnd]
  rw [Nat.mul_comm, Nat.div_add_mod]

/-- Fubini summation over `Fin (m * n)`. -/
theorem sumFin_prod_aux (n : Nat) (f : Nat → Nat → Nat) : ∀ m : Nat,
    sumRange (m * n) (fun idx => f (idx / n) (idx % n)) =
    sumRange m (fun u => sumRange n (fun v => f u v))
  | 0 => by simp [sumRange]
  | m + 1 => by
    have hmn : (m + 1) * n = m * n + n := Nat.succ_mul m n
    rw [hmn, sumRange_add (m * n) n, sumFin_prod_aux n f m]
    dsimp [sumRange]
    congr 1
    apply sumRange_congr
    intro v hv
    have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le v) hv
    have hdiv : (m * n + v) / n = m := by
      rw [Nat.add_comm, Nat.add_mul_div_right _ _ hn, Nat.div_eq_of_lt hv, Nat.zero_add]
    have hmod : (m * n + v) % n = v := by
      rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hv]
    rw [hdiv, hmod]

theorem sumFin_prod {m n : Nat} (f : Fin m → Fin n → Nat) :
    sumFin (fun idx : Fin (m * n) => f (prodFst m n idx) (prodSnd m n idx)) =
    sumFin (fun u : Fin m => sumFin (fun v : Fin n => f u v)) := by
  unfold sumFin
  let g : Nat → Nat → Nat := fun u v =>
    if hu : u < m then if hv : v < n then f ⟨u, hu⟩ ⟨v, hv⟩ else 0 else 0
  have lhs_eq : sumRange (m * n)
      (fun idx => if h : idx < m * n then f (prodFst m n ⟨idx, h⟩) (prodSnd m n ⟨idx, h⟩) else 0) =
      sumRange (m * n) (fun idx => g (idx / n) (idx % n)) := by
    apply sumRange_congr
    intro idx hidx
    simp only [hidx, dite_true, g]
    have hu : idx / n < m := (prodFst m n ⟨idx, hidx⟩).isLt
    have hv : idx % n < n := (prodSnd m n ⟨idx, hidx⟩).isLt
    simp only [hu, hv, dite_true, prodFst, prodSnd]
  have rhs_eq : sumRange m
      (fun u => if hu : u < m then sumRange n (fun v => if hv : v < n then f ⟨u, hu⟩ ⟨v, hv⟩ else 0) else 0) =
      sumRange m (fun u => sumRange n (fun v => g u v)) := by
    apply sumRange_congr
    intro u hu
    simp only [hu, dite_true]
    apply sumRange_congr
    intro v hv
    dsimp only [g]
    rw [dif_pos hu, dif_pos hv]
  rw [lhs_eq, rhs_eq]
  exact sumFin_prod_aux n g m

/-- A finite simple graph on `Fin n`. -/
structure FinGraph (n : Nat) where
  adj : Fin n → Fin n → Prop
  symm : ∀ u v, adj u v → adj v u
  loopless : ∀ u, ¬ adj u u

/-- The edgeless graph `K̄_m` on `m` vertices. -/
def kbar (m : Nat) : FinGraph m where
  adj := fun _ _ => False
  symm := fun _ _ h => h
  loopless := fun _ h => h

/-- Strong graph product `G ⊠ H` on `Fin (m * n)`. -/
def strongProd {m n : Nat} (G : FinGraph m) (H : FinGraph n) : FinGraph (m * n) where
  adj := fun p q =>
    p ≠ q ∧
    (prodFst m n p = prodFst m n q ∨ G.adj (prodFst m n p) (prodFst m n q)) ∧
    (prodSnd m n p = prodSnd m n q ∨ H.adj (prodSnd m n p) (prodSnd m n q))
  symm _ _ h :=
    ⟨h.1.symm,
     h.2.1.elim (fun e => Or.inl e.symm) (fun a => Or.inr (G.symm _ _ a)),
     h.2.2.elim (fun e => Or.inl e.symm) (fun a => Or.inr (H.symm _ _ a))⟩
  loopless _ h := h.1 rfl

/-- Iterated strong power `G^{⊠ k}` on `Fin (n ^ k)`. -/
def strongPow {n : Nat} (G : FinGraph n) : (k : Nat) → FinGraph (n ^ k)
  | 0 => kbar 1
  | 1 => (Nat.pow_one n).symm ▸ G
  | k + 2 => strongProd (strongPow G (k + 1)) G

/-- Boolean indicator `S : Fin n → Bool` is an independent set of `G`. -/
def isIndepSet {n : Nat} (G : FinGraph n) (S : Fin n → Bool) : Prop :=
  ∀ u v, S u = true → S v = true → u ≠ v → ¬ G.adj u v

theorem isIndepSet_kbar_all (m : Nat) : isIndepSet (kbar m) (fun _ => true) :=
  fun _ _ _ _ _ h => h

/-- Product of two independent sets is independent in `G ⊠ H`. -/
theorem isIndepSet_strongProd {m n : Nat} {G : FinGraph m} {H : FinGraph n}
    {SG : Fin m → Bool} {SH : Fin n → Bool}
    (hG : isIndepSet G SG) (hH : isIndepSet H SH) :
    isIndepSet (strongProd G H) (fun idx => SG (prodFst m n idx) && SH (prodSnd m n idx)) := by
  intro p q hp hq hne hadj
  have hGp : SG (prodFst m n p) = true := (Bool.and_eq_true _ _ |>.mp hp).1
  have hHp : SH (prodSnd m n p) = true := (Bool.and_eq_true _ _ |>.mp hp).2
  have hGq : SG (prodFst m n q) = true := (Bool.and_eq_true _ _ |>.mp hq).1
  have hHq : SH (prodSnd m n q) = true := (Bool.and_eq_true _ _ |>.mp hq).2
  rcases hadj.2.1 with hfeq | hfadj
  · rcases hadj.2.2 with hseq | hsadj
    · apply hne
      rw [← prodEnc_fst_snd p, ← prodEnc_fst_snd q, hfeq, hseq]
    · exact hH _ _ hHp hHq (fun e => by
        apply hne
        rw [← prodEnc_fst_snd p, ← prodEnc_fst_snd q, hfeq, e]) hsadj
  · have hfne : prodFst m n p ≠ prodFst m n q := fun e => G.loopless _ (e ▸ hfadj)
    exact hG _ _ hGp hGq hfne hfadj

theorem cardBool_strongProd {m n : Nat} (SG : Fin m → Bool) (SH : Fin n → Bool) :
    cardBool (fun idx => SG (prodFst m n idx) && SH (prodSnd m n idx)) =
    cardBool SG * cardBool SH := by
  unfold cardBool
  have h1 : sumFin (fun idx : Fin (m * n) =>
      if (SG (prodFst m n idx) && SH (prodSnd m n idx)) then 1 else 0) =
      sumFin (fun u : Fin m => sumFin (fun v : Fin n => if (SG u && SH v) then 1 else 0)) :=
    sumFin_prod (fun u v => if (SG u && SH v) then 1 else 0)
  rw [h1]
  have h2 : sumFin (fun u : Fin m => sumFin (fun v : Fin n => if (SG u && SH v) then 1 else 0)) =
      sumFin (fun u : Fin m => (if SG u then 1 else 0) * sumFin (fun v : Fin n => if SH v then 1 else 0)) := by
    apply sumFin_congr
    intro u
    cases SG u
    · simp [sumFin_zero]
    · simp
  rw [h2]
  exact sumFin_mul_right _ _

/-- Every independent set of `Kbar 1` has cardinality at most `1`. -/
theorem cardBool_le_one_of_fin1 (S : Fin 1 → Bool) : cardBool S ≤ 1 := by
  unfold cardBool
  calc sumFin (fun i : Fin 1 => if S i then 1 else 0)
      ≤ sumFin (fun _ : Fin 1 => 1) := sumFin_mono (fun i => by cases S i <;> decide)
    _ = 1 := by rw [sumFin_const]

/-! ## Part 3: Rational / `Nat`-Scaled Anti-Blocking Corners & Vrana Axiom 2 -/

/-- A `Nat`-scaled rational vector `v ↦ num v / den` in `ℚ_{\ge 0}^n`. -/
structure ScaledVec (n : Nat) where
  num : Fin n → Nat
  den : Nat
  den_pos : 0 < den

namespace ScaledVec

/-- The all-zero vector in `ℚ_{\ge 0}^n`. -/
def zero (n : Nat) : ScaledVec n :=
  ⟨fun _ => 0, 1, Nat.zero_lt_one⟩

/-- The uniform vector `v ↦ r` in `ℚ_{\ge 0}^n`. -/
def uniform (n : Nat) (r : Qnn) : ScaledVec n :=
  ⟨fun _ => r.num, r.den, r.den_pos⟩

/-- Coordinatewise order `a ≤ b` in `ℚ_{\ge 0}^n`. -/
def le {n : Nat} (a b : ScaledVec n) : Prop :=
  ∀ v : Fin n, a.num v * b.den ≤ b.num v * a.den

/-- Rational convex combination `t • a + (1 - t) • b` for `t ∈ [0, 1]`. -/
def conv {n : Nat} (t : Qnn) (_ht : t.le Qnn.one) (a b : ScaledVec n) : ScaledVec n :=
  let s := t.den - t.num
  have hden : 0 < t.den * (a.den * b.den) :=
    Nat.mul_pos t.den_pos (Nat.mul_pos a.den_pos b.den_pos)
  ⟨fun v => t.num * (a.num v * b.den) + s * (b.num v * a.den),
   t.den * (a.den * b.den),
   hden⟩

/-- Kronecker product `a ⊗ b` in `ℚ_{\ge 0}^{m * n}`. -/
def kron {m n : Nat} (a : ScaledVec m) (b : ScaledVec n) : ScaledVec (m * n) :=
  ⟨fun idx => a.num (prodFst m n idx) * b.num (prodSnd m n idx),
   a.den * b.den,
   Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact identity: `(r · 1_m) ⊗ (s · 1_n) = (r * s) · 1_{m * n}`. -/
theorem kron_uniform (m n : Nat) (r s : Qnn) :
    kron (uniform m r) (uniform n s) = uniform (m * n) (r.mul s) := rfl

/-- Vrana Axiom 1 (Validity): `b ∈ STAB(G)°`, i.e., `∑_{v ∈ S} b_v ≤ 1` for every independent set `S`. -/
def Valid {n : Nat} (G : FinGraph n) (b : ScaledVec n) : Prop :=
  ∀ S : Fin n → Bool, isIndepSet G S →
    sumFin (fun v => if S v then b.num v else 0) ≤ b.den

/-- For a uniform vector `r · 1 ∈ STAB(G)°`, every independent set satisfies `|S| * r.num ≤ r.den`. -/
theorem uniform_valid_mul_le {n : Nat} {G : FinGraph n} {r : Qnn}
    (hv : Valid G (uniform n r)) {S : Fin n → Bool} (hS : isIndepSet G S) :
    cardBool S * r.num ≤ r.den := by
  have h := hv S hS
  dsimp [uniform] at h
  rw [sumFin_ite_const] at h
  exact h

/-- Rational form: if `r > 0` and `r · 1 ∈ STAB(G)°`, then `|S| ≤ r⁻¹` for every independent set `S`. -/
theorem uniform_valid_card_le_inv {n : Nat} {G : FinGraph n} {r : Qnn} (hr : 0 < r.num)
    (hv : Valid G (uniform n r)) {S : Fin n → Bool} (hS : isIndepSet G S) :
    (Qnn.ofNat (cardBool S)).le (r.inv hr) := by
  dsimp [Qnn.le, Qnn.ofNat, Qnn.inv]
  rw [Nat.mul_one]
  exact uniform_valid_mul_le hv hS

end ScaledVec

/-- A family of rational / `Nat`-scaled anti-blocking corners satisfying Vrana Axioms 1 & 2. -/
structure VranaFamily where
  mem : ∀ {n : Nat}, FinGraph n → ScaledVec n → Prop
  mem_zero : ∀ {n : Nat} (G : FinGraph n), mem G (ScaledVec.zero n)
  downward : ∀ {n : Nat} (G : FinGraph n) {a b : ScaledVec n},
    mem G b → ScaledVec.le a b → mem G a
  convex : ∀ {n : Nat} (G : FinGraph n) (t : Qnn) (ht : t.le Qnn.one) {a b : ScaledVec n},
    mem G a → mem G b → mem G (ScaledVec.conv t ht a b)
  /-- Axiom 1 (Validity): `C(G) ⊆ STAB(G)°`. -/
  valid : ∀ {n : Nat} (G : FinGraph n) {b : ScaledVec n},
    mem G b → ScaledVec.Valid G b
  /-- Axiom 2 (Kronecker Closure): `b_G ∈ C(G), b_H ∈ C(H) ⇒ b_G ⊗ b_H ∈ C(G ⊠ H)`. -/
  kron_closed : ∀ {m n : Nat} (G : FinGraph m) (H : FinGraph n)
    {bG : ScaledVec m} {bH : ScaledVec n},
    mem G bG → mem H bH → mem (strongProd G H) (ScaledVec.kron bG bH)

/-! ## Part 4: Uniform-Radius Functional `φ`, Submultiplicativity, and Power Bounds -/

/-- The upper cut of the uniform-radius functional
`φ_C(G) = inf { r⁻¹ : r ∈ ℚ_{>0}, r · 1 ∈ C(G) }`.
Representing `φ_C(G)` by its upper cut handles both rational and irrational infima
(such as `√5` and `ϑ(C₇)`) without requiring real-number imports. -/
def upperPhi (C : VranaFamily) {n : Nat} (G : FinGraph n) (q : Qnn) : Prop :=
  ∃ r : Qnn, ∃ hr : 0 < r.num,
    C.mem G (ScaledVec.uniform n r) ∧ (r.inv hr).le q

/-- Monotonicity (upward closure) of `upperPhi`. -/
theorem upperPhi_mono {C : VranaFamily} {n : Nat} {G : FinGraph n} {p q : Qnn}
    (hp : upperPhi C G p) (hle : p.le q) : upperPhi C G q := by
  rcases hp with ⟨r, hr, hmem, hinv⟩
  exact ⟨r, hr, hmem, Qnn.le_trans hinv hle⟩

/-- **Main Theorem 1 (Vrana Axiom 2 ⇒ Submultiplicativity, Upper-Cut Form):**
If `b_G ∈ C(G), b_H ∈ C(H) ⇒ b_G ⊗ b_H ∈ C(G ⊠ H)`, then `upperPhi` is closed under
multiplication, i.e., `φ_C(G ⊠ H) ≤ φ_C(G) * φ_C(H)`. -/
theorem upperPhi_mul_mem (C : VranaFamily) {m n : Nat} (G : FinGraph m) (H : FinGraph n)
    {qG qH : Qnn} (hG : upperPhi C G qG) (hH : upperPhi C H qH) :
    upperPhi C (strongProd G H) (qG.mul qH) := by
  rcases hG with ⟨rG, hrG, hmemG, hleG⟩
  rcases hH with ⟨rH, hrH, hmemH, hleH⟩
  refine ⟨rG.mul rH, Qnn.mul_num_pos hrG hrH, ?_, ?_⟩
  · rw [← ScaledVec.kron_uniform m n rG rH]
    exact C.kron_closed G H hmemG hmemH
  · have heq := Qnn.eqv_symm (Qnn.inv_mul_eqv hrG hrH)
    exact Qnn.le_trans (Qnn.le_of_eqv heq) (Qnn.mul_le_mul hleG hleH)

/-- **Uniform-Radius Infimum Specification** (for cases where `φ_C(G)` is rational). -/
structure IsUniformRadiusInf (C : VranaFamily) {n : Nat} (G : FinGraph n) (v : Qnn) : Prop where
  lb : ∀ (r : Qnn) (hr : 0 < r.num),
    C.mem G (ScaledVec.uniform n r) → v.le (r.inv hr)
  approx : ∀ ε : Qnn, 0 < ε.num →
    ∃ r : Qnn, ∃ hr : 0 < r.num,
      C.mem G (ScaledVec.uniform n r) ∧ (r.inv hr).lt (v.add ε)

/-- **Main Theorem 2 (Vrana Axiom 2 ⇒ Submultiplicativity, Rational-Infimum Form):**
`φ(G ⊠ H) ≤ φ(G) * φ(H)`. -/
theorem phiInf_submult (C : VranaFamily) {m n : Nat} (G : FinGraph m) (H : FinGraph n)
    {vG vH vGH : Qnn}
    (hG : IsUniformRadiusInf C G vG)
    (hH : IsUniformRadiusInf C H vH)
    (hGH : IsUniformRadiusInf C (strongProd G H) vGH) :
    vGH.le (vG.mul vH) := by
  apply Qnn.le_of_not_lt
  intro hlt
  let δ : Qnn := Qnn.subOfLt (vG.mul vH) vGH hlt
  have hδ_pos : 0 < δ.num := Qnn.subOfLt_num_pos hlt
  let s : Qnn := (vG.add vH).add (Qnn.ofNat 2)
  have hs_pos : 0 < s.num := by
    dsimp [s, Qnn.add, Qnn.ofNat]
    have h2 : 0 < 2 * (vG.den * vH.den) :=
      Nat.mul_pos (by decide) (Nat.mul_pos vG.den_pos vH.den_pos)
    omega
  let ε₂ : Qnn := δ.mul (s.inv hs_pos)
  have hε₂_pos : 0 < ε₂.num := Qnn.mul_num_pos hδ_pos s.den_pos
  let ε : Qnn := if Qnn.one.le ε₂ then Qnn.one else ε₂
  have hε_pos : 0 < ε.num := by
    dsimp [ε]
    by_cases h : Qnn.one.le ε₂
    · rw [if_pos h]; exact Nat.zero_lt_one
    · rw [if_neg h]; exact hε₂_pos
  have hε_le_one : ε.le Qnn.one := by
    dsimp [ε]
    by_cases h : Qnn.one.le ε₂
    · simp [h]; exact Qnn.le_refl _
    · simp [h]; exact Qnn.le_of_lt (Qnn.lt_of_not_le h)
  have hε_le_ε₂ : ε.le ε₂ := by
    dsimp [ε]
    by_cases h : Qnn.one.le ε₂
    · simp [h]
    · simp [h]; exact Qnn.le_refl _
  rcases hG.approx ε hε_pos with ⟨rG, hrG, hmemG, hltG⟩
  rcases hH.approx ε hε_pos with ⟨rH, hrH, hmemH, hltH⟩
  have hkron : C.mem (strongProd G H) (ScaledVec.uniform (m * n) (rG.mul rH)) := by
    rw [← ScaledVec.kron_uniform m n rG rH]
    exact C.kron_closed G H hmemG hmemH
  have hlb := hGH.lb (rG.mul rH) (Qnn.mul_num_pos hrG hrH) hkron
  have hprod_le : vGH.le ((vG.add ε).mul (vH.add ε)) := by
    have h1 := Qnn.le_trans hlb (Qnn.le_of_eqv (Qnn.eqv_symm (Qnn.inv_mul_eqv hrG hrH)))
    exact Qnn.le_trans h1 (Qnn.mul_le_mul (Qnn.le_of_lt hltG) (Qnn.le_of_lt hltH))
  have hsum_lt_s : ((vG.add vH).add ε).lt s := by
    have h1_lt_2 : (Qnn.ofNat 1).lt (Qnn.ofNat 2) := by
      dsimp [Qnn.lt, Qnn.ofNat]; decide
    have hstep1 : ((vG.add vH).add ε).le ((vG.add vH).add Qnn.one) :=
      Qnn.add_le_add (Qnn.le_refl _) hε_le_one
    have hstep2 : ((vG.add vH).add Qnn.one).lt ((vG.add vH).add (Qnn.ofNat 2)) :=
      Qnn.add_lt_add_left h1_lt_2
    exact Qnn.lt_of_le_of_lt hstep1 hstep2
  have hrem_lt_δ : (ε.mul ((vG.add vH).add ε)).lt δ := by
    have h1 : (ε.mul ((vG.add vH).add ε)).lt (ε.mul s) :=
      Qnn.mul_lt_mul_pos_left hε_pos hsum_lt_s
    have h2 : (ε.mul s).le (ε₂.mul s) := Qnn.mul_le_mul hε_le_ε₂ (Qnn.le_refl _)
    have h3 : (ε₂.mul s).eqv δ := by
      dsimp [ε₂, Qnn.eqv, Qnn.mul, Qnn.inv]
      have hsub : δ.num * s.den * s.num * δ.den = δ.num * (δ.den * s.num * s.den) := by
        simp only [Nat.mul_left_comm, Nat.mul_comm]
      exact hsub
    exact Qnn.lt_of_lt_of_le (Qnn.lt_of_lt_of_le h1 h2) (Qnn.le_of_eqv h3)
  have hexpand : ((vG.add ε).mul (vH.add ε)).lt vGH := by
    have he1 := Qnn.expand_add_mul_add_eqv vG vH ε
    have hadd_lt : ((vG.mul vH).add (ε.mul ((vG.add vH).add ε))).lt ((vG.mul vH).add δ) :=
      Qnn.add_lt_add_left hrem_lt_δ
    have he2 := Qnn.add_subOfLt_eqv hlt
    exact Qnn.lt_of_le_of_lt (Qnn.le_of_eqv he1) (Qnn.lt_of_lt_of_le hadd_lt (Qnn.le_of_eqv he2))
  exact Qnn.lt_irrefl vGH (Qnn.lt_of_le_of_lt hprod_le hexpand)

/-- **Attained Uniform-Radius Minimum Specification** (for finite/polyhedral corners). -/
structure IsUniformRadiusMin (C : VranaFamily) {n : Nat} (G : FinGraph n) (v : Qnn) : Prop where
  mem : upperPhi C G v
  lb : ∀ q : Qnn, upperPhi C G q → v.le q

/-- **Main Theorem 3 (Vrana Axiom 2 ⇒ Submultiplicativity, Attained-Minimum Form):**
`φ(G ⊠ H) ≤ φ(G) * φ(H)`. -/
theorem phiMin_submult (C : VranaFamily) {m n : Nat} (G : FinGraph m) (H : FinGraph n)
    {vG vH vGH : Qnn}
    (hG : IsUniformRadiusMin C G vG)
    (hH : IsUniformRadiusMin C H vH)
    (hGH : IsUniformRadiusMin C (strongProd G H) vGH) :
    vGH.le (vG.mul vH) :=
  hGH.lb (vG.mul vH) (upperPhi_mul_mem C G H hG.mem hH.mem)

/-- Validity yields `α(G) ≤ q` for every `q ∈ upperPhi C G`. -/
theorem alpha_le_of_upperPhi (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {q : Qnn} (hq : upperPhi C G q) {S : Fin n → Bool} (hS : isIndepSet G S) :
    (Qnn.ofNat (cardBool S)).le q := by
  rcases hq with ⟨r, hr, hmem, hle⟩
  exact Qnn.le_trans (ScaledVec.uniform_valid_card_le_inv hr (C.valid G hmem) hS) hle

/-- Gate 1 anchor: on the edgeless graph `K̄_m`, every `q ∈ upperPhi C (K̄_m)` satisfies `m ≤ q`. -/
theorem alpha_kbar_ge (C : VranaFamily) (m : Nat) {q : Qnn}
    (hq : upperPhi C (kbar m) q) : (Qnn.ofNat m).le q := by
  have h := alpha_le_of_upperPhi C (kbar m) hq (isIndepSet_kbar_all m)
  rw [cardBool_all_true] at h
  exact h

/-- Validity yields `α(G) ≤ v` for any rational uniform-radius infimum `v`. -/
theorem alpha_le_phiInf (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {v : Qnn} (hv : IsUniformRadiusInf C G v) {S : Fin n → Bool} (hS : isIndepSet G S) :
    (Qnn.ofNat (cardBool S)).le v := by
  apply Qnn.le_of_not_lt
  intro hlt
  let ε := Qnn.subOfLt v (Qnn.ofNat (cardBool S)) hlt
  rcases hv.approx ε (Qnn.subOfLt_num_pos hlt) with ⟨r, hr, hmem, hrlt⟩
  have hcard := ScaledVec.uniform_valid_card_le_inv hr (C.valid G hmem) hS
  have heqv := Qnn.add_subOfLt_eqv hlt
  have hcontra : (Qnn.ofNat (cardBool S)).lt (Qnn.ofNat (cardBool S)) :=
    Qnn.lt_of_le_of_lt hcard (Qnn.lt_of_lt_of_le hrlt (Qnn.le_of_eqv heqv))
  exact Qnn.lt_irrefl _ hcontra

theorem upperPhi_cast {C : VranaFamily} {m n : Nat} (h : m = n) (G : FinGraph m) {q : Qnn} :
    upperPhi C G q → upperPhi C (h ▸ G) q := by
  subst h; exact id

theorem isUniformRadiusInf_cast {C : VranaFamily} {m n : Nat} (h : m = n) (G : FinGraph m) {v : Qnn} :
    IsUniformRadiusInf C G v → IsUniformRadiusInf C (h ▸ G) v := by
  subst h; exact id

/-- Iterated submultiplicativity on positive strong powers: `q ∈ upperPhi C G ⇒ q^(k+1) ∈ upperPhi C (G^{⊠ (k+1)})`. -/
theorem upperPhi_strongPow_succ (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {q : Qnn} (hq : upperPhi C G q) :
    ∀ k : Nat, upperPhi C (strongPow G (k + 1)) (q.pow (k + 1))
  | 0 => by
    have h1 : upperPhi C ((Nat.pow_one n).symm ▸ G) q :=
      upperPhi_cast (Nat.pow_one n).symm G hq
    exact upperPhi_mono h1 (Qnn.le_of_eqv (by
      dsimp [Qnn.pow, Qnn.eqv, Qnn.mul, Qnn.one, Qnn.ofNat]
      simp only [Nat.one_mul]))
  | k + 1 => upperPhi_mul_mem C (strongPow G (k + 1)) G
      (upperPhi_strongPow_succ C G hq k) hq

/-- **Main Theorem 4 (Power Bound, Upper-Cut Form):**
For every `k : Nat`, every `q ∈ upperPhi C G`, and every independent set `S` in `G^{⊠ k}`,
`|S| ≤ q^k`. -/
theorem alpha_strongPow_le_upperPhi_pow (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {q : Qnn} (hq : upperPhi C G q) :
    ∀ (k : Nat) (S : Fin (n ^ k) → Bool), isIndepSet (strongPow G k) S →
      (Qnn.ofNat (cardBool S)).le (q.pow k)
  | 0, S, _ => Qnn.ofNat_eq_iff_le (cardBool_le_one_of_fin1 S)
  | k + 1, _, hS => alpha_le_of_upperPhi C (strongPow G (k + 1))
      (upperPhi_strongPow_succ C G hq k) hS

/-- Exact numerator and denominator of `q^k`. -/
theorem qnn_pow_num_den (q : Qnn) : ∀ k : Nat,
    (q.pow k).num = q.num ^ k ∧ (q.pow k).den = q.den ^ k
  | 0 => ⟨rfl, rfl⟩
  | k + 1 => by
    have ih := qnn_pow_num_den q k
    exact ⟨by show (q.pow k).num * q.num = q.num ^ k * q.num; rw [ih.1],
           by show (q.pow k).den * q.den = q.den ^ k * q.den; rw [ih.2]⟩

/-- Exact root-free `Nat` power bound:
`|S| * q.den^k ≤ q.num^k` for every independent set `S` in `G^{⊠ k}` and every `q ∈ upperPhi C G`. -/
theorem alpha_strongPow_root_free (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {q : Qnn} (hq : upperPhi C G q) (k : Nat)
    (S : Fin (n ^ k) → Bool) (hS : isIndepSet (strongPow G k) S) :
    cardBool S * q.den ^ k ≤ q.num ^ k := by
  have h := alpha_strongPow_le_upperPhi_pow C G hq k S hS
  dsimp [Qnn.le, Qnn.ofNat] at h
  rw [Nat.mul_one, (qnn_pow_num_den q k).1, (qnn_pow_num_den q k).2] at h
  exact h

/-- Iterated submultiplicativity on positive strong powers (rational-infimum form):
`φ(G^{⊠ (k+1)}) ≤ φ(G)^{k+1}`. -/
theorem phiInf_strongPow_le_pow (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {vG : Qnn} (hG : IsUniformRadiusInf C G vG)
    {vPow : Nat → Qnn}
    (hPow : ∀ k : Nat, IsUniformRadiusInf C (strongPow G (k + 1)) (vPow k)) :
    ∀ k : Nat, (vPow k).le (vG.pow (k + 1))
  | 0 => by
    have h1 : IsUniformRadiusInf C ((Nat.pow_one n).symm ▸ G) vG :=
      isUniformRadiusInf_cast (Nat.pow_one n).symm G hG
    have hle : (vPow 0).le vG := by
      apply Qnn.le_of_not_lt
      intro hlt
      let ε := Qnn.subOfLt vG (vPow 0) hlt
      rcases h1.approx ε (Qnn.subOfLt_num_pos hlt) with ⟨r, hr, hmem, hrlt⟩
      have hlb := (hPow 0).lb r hr hmem
      have hcontra : (vPow 0).lt (vPow 0) :=
        Qnn.lt_of_le_of_lt hlb (Qnn.lt_of_lt_of_le hrlt (Qnn.le_of_eqv (Qnn.add_subOfLt_eqv hlt)))
      exact Qnn.lt_irrefl _ hcontra
    exact Qnn.le_trans hle (Qnn.le_of_eqv (by
      dsimp [Qnn.pow, Qnn.eqv, Qnn.mul, Qnn.one, Qnn.ofNat]
      simp only [Nat.one_mul]))
  | k + 1 => by
    have hstep := phiInf_submult C (strongPow G (k + 1)) G (hPow k) hG (hPow (k + 1))
    exact Qnn.le_trans hstep (Qnn.mul_le_mul (phiInf_strongPow_le_pow C G hG hPow k) (Qnn.le_refl _))

/-- **Main Theorem 5 (Power Bound, Rational-Infimum Form):**
`α(G^{⊠ k}) ≤ φ(G)^k` for every `k : Nat`. -/
theorem alpha_strongPow_le_phiInf_pow (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {vG : Qnn} (hG : IsUniformRadiusInf C G vG)
    {vPow : Nat → Qnn}
    (hPow : ∀ k : Nat, IsUniformRadiusInf C (strongPow G (k + 1)) (vPow k)) :
    ∀ (k : Nat) (S : Fin (n ^ k) → Bool), isIndepSet (strongPow G k) S →
      (Qnn.ofNat (cardBool S)).le (vG.pow k)
  | 0, S, _ => Qnn.ofNat_eq_iff_le (cardBool_le_one_of_fin1 S)
  | k + 1, _, hS => Qnn.le_trans
      (alpha_le_phiInf C (strongPow G (k + 1)) (hPow k) hS)
      (phiInf_strongPow_le_pow C G hG hPow k)

/-- **Main Theorem 6 (Power Bound, Attained-Minimum Form):**
`α(G^{⊠ k}) ≤ φ(G)^k` for every `k : Nat`. -/
theorem alpha_strongPow_le_phiMin_pow (C : VranaFamily) {n : Nat} (G : FinGraph n)
    {vG : Qnn} (hG : IsUniformRadiusMin C G vG)
    (k : Nat) (S : Fin (n ^ k) → Bool) (hS : isIndepSet (strongPow G k) S) :
    (Qnn.ofNat (cardBool S)).le (vG.pow k) :=
  alpha_strongPow_le_upperPhi_pow C G hG.mem k S hS

/-! ## Part 5: Positive Instantiation (`trivialVranaFamily`) & Negative Witness (`C₅`) -/

/-- The trivial anti-blocking corner `C_triv(G) = { b ∈ ℚ_{\ge 0}^n : ∀ v, b_v ≤ 1/n }`. -/
def trivialVranaFamily : VranaFamily where
  mem {n} _ b := ∀ v : Fin n, b.num v * n ≤ b.den
  mem_zero _ := by intro _; dsimp [ScaledVec.zero]; simp
  downward {n} _ {a b} hb hle := by
    intro v
    have h1 : a.num v * b.den ≤ b.num v * a.den := hle v
    have h2 : b.num v * n ≤ b.den := hb v
    have h3 : a.num v * n * b.den ≤ a.den * b.den := by
      have ha : a.num v * b.den * n ≤ b.num v * a.den * n := Nat.mul_le_mul_right n h1
      have hc : b.num v * n * a.den ≤ b.den * a.den := Nat.mul_le_mul_right a.den h2
      have eq1 : a.num v * n * b.den = a.num v * b.den * n := by
        simp only [Nat.mul_left_comm, Nat.mul_comm]
      have eq2 : b.num v * a.den * n = b.num v * n * a.den := by
        simp only [Nat.mul_left_comm, Nat.mul_comm]
      have eq3 : b.den * a.den = a.den * b.den := Nat.mul_comm _ _
      rw [eq1]
      exact Nat.le_trans ha (by rw [eq2]; exact Nat.le_trans hc (by rw [eq3]; exact Nat.le_refl _))
    exact Nat.le_of_mul_le_mul_right h3 b.den_pos
  convex {n} _ t ht {a b} ha hb := by
    intro v
    dsimp [ScaledVec.conv]
    have ht_le : t.num ≤ t.den := by
      dsimp [Qnn.le, Qnn.one, Qnn.ofNat] at ht
      simpa using ht
    rw [Nat.add_mul]
    have hA : t.num * (a.num v * b.den) * n ≤ t.num * (a.den * b.den) := by
      have lhs_eq : t.num * (a.num v * b.den) * n = t.num * b.den * (a.num v * n) := by ac_rfl
      have rhs_eq : t.num * (a.den * b.den) = t.num * b.den * a.den := by ac_rfl
      rw [lhs_eq, rhs_eq]
      exact Nat.mul_le_mul_left (t.num * b.den) (ha v)
    have hB : (t.den - t.num) * (b.num v * a.den) * n ≤ (t.den - t.num) * (a.den * b.den) := by
      have lhs_eq : (t.den - t.num) * (b.num v * a.den) * n =
          (t.den - t.num) * a.den * (b.num v * n) := by ac_rfl
      have rhs_eq : (t.den - t.num) * (a.den * b.den) =
          (t.den - t.num) * a.den * b.den := by ac_rfl
      rw [lhs_eq, rhs_eq]
      exact Nat.mul_le_mul_left ((t.den - t.num) * a.den) (hb v)
    calc t.num * (a.num v * b.den) * n + (t.den - t.num) * (b.num v * a.den) * n
        ≤ t.num * (a.den * b.den) + (t.den - t.num) * (a.den * b.den) := Nat.add_le_add hA hB
      _ = (t.num + (t.den - t.num)) * (a.den * b.den) := (Nat.add_mul _ _ _).symm
      _ = t.den * (a.den * b.den) := by rw [Nat.add_sub_cancel' ht_le]
  valid {n} _ {b} hb := by
    intro S _
    calc sumFin (fun v : Fin n => if S v then b.num v else 0)
        ≤ sumFin (fun v : Fin n => b.num v) :=
          sumFin_mono (fun v => by cases S v <;> simp)
      _ ≤ b.den := by
        cases n with
        | zero => simp [sumFin, sumRange]
        | succ m =>
          have hmul : sumFin (fun v : Fin (m + 1) => b.num v) * (m + 1) ≤
              sumFin (fun _ : Fin (m + 1) => b.den) := by
            rw [← sumFin_mul_right]
            exact sumFin_mono hb
          rw [sumFin_const] at hmul
          rw [Nat.mul_comm (m + 1) b.den] at hmul
          exact Nat.le_of_mul_le_mul_right hmul (Nat.succ_pos m)
  kron_closed {m n} _ _ {bG bH} hG hH := by
    intro idx
    dsimp [ScaledVec.kron]
    have h1 := hG (prodFst m n idx)
    have h2 := hH (prodSnd m n idx)
    have hmul := Nat.mul_le_mul h1 h2
    have eq : bG.num (prodFst m n idx) * bH.num (prodSnd m n idx) * (m * n) =
        (bG.num (prodFst m n idx) * m) * (bH.num (prodSnd m n idx) * n) := by ac_rfl
    rw [eq]
    exact hmul

/-- On any nonempty graph `G` (`n > 0`), `trivialVranaFamily` attains exact minimum `φ(G) = n`. -/
theorem trivial_isUniformRadiusMin {n : Nat} (hn : 0 < n) (G : FinGraph n) :
    IsUniformRadiusMin trivialVranaFamily G (Qnn.ofNat n) := by
  constructor
  · refine ⟨⟨1, n, hn⟩, Nat.zero_lt_one, ?_, ?_⟩
    · intro _; dsimp [ScaledVec.uniform]; simp
    · dsimp [Qnn.le, Qnn.inv, Qnn.ofNat]; simp
  · intro q hq
    rcases hq with ⟨r, hr, hmem, hle⟩
    have h1 : r.num * n ≤ r.den := hmem ⟨0, hn⟩
    have h2 : (Qnn.ofNat n).le (r.inv hr) := by
      dsimp [Qnn.le, Qnn.ofNat, Qnn.inv]
      rw [Nat.mul_one, Nat.mul_comm n r.num]
      exact h1
    exact Qnn.le_trans h2 hle

/-- The 5-cycle `C₅`. -/
def cycle5 : FinGraph 5 where
  adj u v := (u.val + 1) % 5 = v.val ∨ (v.val + 1) % 5 = u.val
  symm _ _ h := h.symm
  loopless u h := by
    rcases h with h | h <;> omega

/-- The uniform vector `(1/2) · 1` on `C₅`. -/
def c5Half : ScaledVec 5 := ScaledVec.uniform 5 ⟨1, 2, by decide⟩

/-- `(1/2) · 1 ∈ STAB(C₅)°` because every independent set of `C₅` has size ≤ 2. -/
theorem c5_half_valid : ScaledVec.Valid cycle5 c5Half := by
  intro S hS
  dsimp [c5Half, ScaledVec.uniform]
  rw [sumFin_ite_const, Nat.mul_one]
  -- Show cardBool S ≤ 2 directly by checking the 5 vertices.
  have hcard : cardBool S =
      (if S 0 = true then 1 else 0) + (if S 1 = true then 1 else 0) + (if S 2 = true then 1 else 0) +
      (if S 3 = true then 1 else 0) + (if S 4 = true then 1 else 0) := by
    simp only [cardBool, sumFin, sumRange, Nat.zero_add]
    rfl
  rw [hcard]
  have e01 : ¬ (S 0 = true ∧ S 1 = true) := fun ⟨a, b⟩ => hS 0 1 a b (by decide) (Or.inl (by decide))
  have e12 : ¬ (S 1 = true ∧ S 2 = true) := fun ⟨a, b⟩ => hS 1 2 a b (by decide) (Or.inl (by decide))
  have e23 : ¬ (S 2 = true ∧ S 3 = true) := fun ⟨a, b⟩ => hS 2 3 a b (by decide) (Or.inl (by decide))
  have e34 : ¬ (S 3 = true ∧ S 4 = true) := fun ⟨a, b⟩ => hS 3 4 a b (by decide) (Or.inl (by decide))
  have e40 : ¬ (S 4 = true ∧ S 0 = true) := fun ⟨a, b⟩ => hS 4 0 a b (by decide) (Or.inl (by decide))
  cases h0 : S 0 <;> cases h1 : S 1 <;> cases h2 : S 2 <;> cases h3 : S 3 <;> cases h4 : S 4 <;>
    simp_all

/-- Shannon's classic 5-element independent set in `C₅ ⊠ C₅`:
`{(0,0), (1,2), (2,4), (3,1), (4,3)}`. -/
def c5ProdSet5 (idx : Fin (5 * 5)) : Bool :=
  let u := (prodFst 5 5 idx).val
  let v := (prodSnd 5 5 idx).val
  (u == 0 && v == 0) || (u == 1 && v == 2) || (u == 2 && v == 4) ||
  (u == 3 && v == 1) || (u == 4 && v == 3)

theorem c5ProdSet5_indep : isIndepSet (strongProd cycle5 cycle5) c5ProdSet5 := by
  have hdec : ∀ a b : Fin 25,
      c5ProdSet5 a = true → c5ProdSet5 b = true → a ≠ b →
      ¬ ((a.val / 5 = b.val / 5 ∨
            ((a.val / 5 + 1) % 5 = b.val / 5 ∨ (b.val / 5 + 1) % 5 = a.val / 5)) ∧
         (a.val % 5 = b.val % 5 ∨
            ((a.val % 5 + 1) % 5 = b.val % 5 ∨ (b.val % 5 + 1) % 5 = a.val % 5))) := by
    decide
  intro p q hp hq hne hadj
  have h1 : p.val / 5 = q.val / 5 ∨
      ((p.val / 5 + 1) % 5 = q.val / 5 ∨ (q.val / 5 + 1) % 5 = p.val / 5) :=
    hadj.2.1.elim (fun e => Or.inl (congrArg Fin.val e)) (fun a => Or.inr a)
  have h2 : p.val % 5 = q.val % 5 ∨
      ((p.val % 5 + 1) % 5 = q.val % 5 ∨ (q.val % 5 + 1) % 5 = p.val % 5) :=
    hadj.2.2.elim (fun e => Or.inl (congrArg Fin.val e)) (fun a => Or.inr a)
  exact hdec p q hp hq hne ⟨h1, h2⟩

theorem c5ProdSet5_card : cardBool c5ProdSet5 = 5 := by decide

/-- **Negative Witness (Why Vrana Axiom 2 Is Non-Trivial):**
Even though `(1/2)·1 ∈ STAB(C₅)°`, its Kronecker square `(1/2)·1 ⊗ (1/2)·1 = (1/4)·1`
is **not** valid on `C₅ ⊠ C₅` (weight `5/4 > 1` on `c5ProdSet5`). -/
theorem c5_half_kron_invalid :
    ¬ ScaledVec.Valid (strongProd cycle5 cycle5) (ScaledVec.kron c5Half c5Half) := by
  intro hvalid
  have h := hvalid c5ProdSet5 c5ProdSet5_indep
  dsimp [c5Half, ScaledVec.kron, ScaledVec.uniform] at h
  rw [sumFin_ite_const, c5ProdSet5_card] at h
  omega

/-! ## Axiom Verification -/

#print axioms upperPhi_mul_mem
#print axioms phiInf_submult
#print axioms phiMin_submult
#print axioms alpha_le_of_upperPhi
#print axioms alpha_kbar_ge
#print axioms alpha_le_phiInf
#print axioms upperPhi_strongPow_succ
#print axioms alpha_strongPow_le_upperPhi_pow
#print axioms alpha_strongPow_root_free
#print axioms phiInf_strongPow_le_pow
#print axioms alpha_strongPow_le_phiInf_pow
#print axioms alpha_strongPow_le_phiMin_pow
#print axioms trivialVranaFamily
#print axioms trivial_isUniformRadiusMin
#print axioms c5_half_valid
#print axioms c5ProdSet5_indep
#print axioms c5_half_kron_invalid

end VranaKronecker
