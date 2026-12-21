/-!
# Kernel-Verified Witness `α(C₉⊠²) ≥ 18`, `φ(C₉)² ≥ 18`, and Kills of `P2-W15` Candidates

Standalone pure Lean 4.32.2 module (`Init` only — zero Mathlib, zero external imports,
zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).

## Mathematical Summary

1. **Exact nonnegative rationals `Q`** (`num : Nat`, `den : Nat`, `0 < den`) with
   cross-multiplication equivalence `≈`, decidable order `≤`/`<`, `Pos`, addition,
   multiplication, inversion, division, squaring, exponentiation, and fast repeated-squaring
   `pow50` (proved equal to `pow · 50`).
2. **Simple graphs, strong product, and `C₉⊠²`:**
   `C9 := cycleGraph 9` on `Fin 9`, `C9Sq := strongProd C9 C9` on `Fin 9 × Fin 9`,
   and list-represented independent sets `ListIndepSet G I` requiring `I.Nodup` and
   pairwise non-adjacency. Equivalence with modular cyclic distance
   `max(d9(u.1, v.1), d9(u.2, v.2)) ≥ 2` is proved explicitly.
3. **Explicit 18-vertex zero-conflict witness (kernel `decide`):**
   ```
   witnessC9Sq18 =
     [(0,0), (0,2), (1,5), (1,7), (2,1), (2,3), (3,6), (3,8), (4,2),
      (4,4), (5,0), (5,7), (6,3), (6,5), (7,1), (7,8), (8,4), (8,6)]
   ```
   Equivalently, the 2-coset union of the order-9 cyclic subgroup `⟨(2,1)⟩ ⊂ ℤ₉²`
   with shift `(0,2)`: `{(2k mod 9, (k + 2j) mod 9) | k ∈ Fin 9, j ∈ {0,1}}`.
   Pure kernel `decide` verifies:
   - `length = 18`
   - `Nodup` (all 18 vertices distinct)
   - `∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ C9Sq.adj u v` (0 conflicts over all 324 ordered pairs)
   - `conflictCount C9Sq I = 0`
   - `I` has the same elements as `cosetWitness18`
   - `I` is maximal (`∀ v ∉ I, ∃ u ∈ I, C9Sq.adj u v`) and dominating (`0` uncovered vertices)
   - Explicit 4-vertex independent set `[0, 2, 4, 6]` in `C9` (`α(C₉) ≥ 4`, `4² = 16 < 18`).
4. **Cleared-denominator deduction `φ(C₉)² ≥ 18`:**
   - **Validity + Submultiplicativity form:** Any `φ_G, φ_G2 : Q` satisfying
     `Q.ofNat 18 ≤ φ_G2` and `φ_G2 ≤ Q.sq φ_G` obeys `Q.ofNat 18 ≤ Q.sq φ_G`
     (hence `4 < φ_G` and `4.242640687 < φ_G`).
   - **Vrana Axiom 1 uniform-radius form:** Any positive radius `c : Q` with
     `InStabPolar C9Sq (fun _ => Q.sq c)` obeys `18 * c² ≤ 1`, hence `18 ≤ (1/c)²`.
5. **Exact kills of both `P2-W15` Round-1 Gate-v6 survivors:**
   - **`P2-W15-CHIBARF-RATIO-T016`** (`φ(C₉) = (9/2)·2^(-4/25) ≈ 4.027612819175876`):
     - Decimal bound: `(4027612819175876 / 10¹⁵)² < 18` and `(4027613 / 10⁶)² < 18`.
     - Exact closed-form algebraic kill (zero floating-point assumption):
       `φ⁵⁰ ≈ (9/2)⁵⁰ / 2⁸` violates `φ² ≥ 18` because `9²⁵ < 2⁸³`
       (`717897987691852588770249 < 9671406556917033397649408`).
   - **`P2-W15-THETA-RATIO-T004`** (`φ(C₉) = ϑ(C₉)·2^(-1/25) ≈ 4.2408627025426044`):
     - Decimal bound: `(42408627025426044 / 10¹⁶)² < 18` and `(4240863 / 10⁶)² < 18`
       (conservative cleared-denominator deficit `18·10¹² - 4240863² = 15081015231 > 0`).
     - Exact algebraic triple-angle kill: for the positive root `x = cos(π/9)` of
       `8x³ - 6x - 1 = 0` with `x ≥ 1/2`, pure cubic monotonicity gives
       `x < 9397/10000`, hence `ϑ(C₉) = 9x/(1+x) < 84573/19397`, and exact integer
       comparison yields `84573⁵⁰ < 4 · 18²⁵ · 19397⁵⁰`, forcing `¬ (18 ≤ φ²)`.
-/

namespace AlphaC9Sq18

/-! ## 1. Exact Nonnegative Rationals `Q` -/

/-- Exact nonnegative rational `num / den` with `den > 0`. -/
structure Q where
  num : Nat
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace Q

def Equiv (a b : Q) : Prop := a.num * b.den = b.num * a.den
def le (a b : Q) : Prop := a.num * b.den ≤ b.num * a.den
def lt (a b : Q) : Prop := a.num * b.den < b.num * a.den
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
def ofNat (n : Nat) : Q := ⟨n, 1, by omega⟩
def mkPos (n d : Nat) (hd : 0 < d) : Q := ⟨n, d, hd⟩

def add (a b : Q) : Q :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def sq (a : Q) : Q := mul a a

def inv (a : Q) (ha : a.Pos) : Q := ⟨a.den, a.num, ha⟩

def div (a b : Q) (hb : b.Pos) : Q := mul a (inv b hb)

def pow (a : Q) : Nat → Q
  | 0 => one
  | n + 1 => mul a (pow a n)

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
@[simp] theorem sq_num (a : Q) : (sq a).num = a.num * a.num := rfl
@[simp] theorem sq_den (a : Q) : (sq a).den = a.den * a.den := rfl
@[simp] theorem inv_num (a : Q) (ha : a.Pos) : (inv a ha).num = a.den := rfl
@[simp] theorem inv_den (a : Q) (ha : a.Pos) : (inv a ha).den = a.num := rfl

theorem le_refl (a : Q) : a ≤ a := Nat.le_refl _

theorem le_trans {a b c : Q} (hab : a ≤ b) (hbc : b ≤ c) : a ≤ c := by
  change a.num * c.den ≤ c.num * a.den
  have h1 : a.num * b.den * c.den ≤ b.num * a.den * c.den := Nat.mul_le_mul_right c.den hab
  have h2 : b.num * c.den * a.den ≤ c.num * b.den * a.den := Nat.mul_le_mul_right a.den hbc
  have h3 : b.num * a.den * c.den = b.num * c.den * a.den := by
    rw [Nat.mul_assoc, Nat.mul_comm a.den c.den, ← Nat.mul_assoc]
  have h4 : a.num * c.den * b.den ≤ c.num * a.den * b.den := by
    have l : a.num * c.den * b.den = a.num * b.den * c.den := by
      rw [Nat.mul_assoc, Nat.mul_comm c.den b.den, ← Nat.mul_assoc]
    have r : c.num * a.den * b.den = c.num * b.den * a.den := by
      rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
    rw [l, r]
    exact Nat.le_trans h1 (h3 ▸ h2)
  exact Nat.le_of_mul_le_mul_right h4 b.den_pos

theorem not_le_of_lt {a b : Q} (h : b < a) : ¬ (a ≤ b) :=
  Nat.not_le_of_gt h

theorem lt_of_le_of_lt {a b c : Q} (hab : a ≤ b) (hbc : b < c) : a < c := by
  change a.num * c.den < c.num * a.den
  have h1 : a.num * b.den * c.den ≤ b.num * a.den * c.den := Nat.mul_le_mul_right c.den hab
  have h2 : b.num * c.den * a.den < c.num * b.den * a.den :=
    Nat.mul_lt_mul_of_pos_right hbc a.den_pos
  have h3 : b.num * a.den * c.den = b.num * c.den * a.den := by
    rw [Nat.mul_assoc, Nat.mul_comm a.den c.den, ← Nat.mul_assoc]
  have h4 : a.num * c.den * b.den < c.num * a.den * b.den := by
    have l : a.num * c.den * b.den = a.num * b.den * c.den := by
      rw [Nat.mul_assoc, Nat.mul_comm c.den b.den, ← Nat.mul_assoc]
    have r : c.num * a.den * b.den = c.num * b.den * a.den := by
      rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
    rw [l, r]
    exact Nat.lt_of_le_of_lt h1 (h3 ▸ h2)
  exact Nat.lt_of_mul_lt_mul_right h4

theorem lt_of_lt_of_le {a b c : Q} (hab : a < b) (hbc : b ≤ c) : a < c := by
  change a.num * c.den < c.num * a.den
  have h1 : a.num * b.den * c.den < b.num * a.den * c.den :=
    Nat.mul_lt_mul_of_pos_right hab c.den_pos
  have h2 : b.num * c.den * a.den ≤ c.num * b.den * a.den := Nat.mul_le_mul_right a.den hbc
  have h3 : b.num * a.den * c.den = b.num * c.den * a.den := by
    rw [Nat.mul_assoc, Nat.mul_comm a.den c.den, ← Nat.mul_assoc]
  have h4 : a.num * c.den * b.den < c.num * a.den * b.den := by
    have l : a.num * c.den * b.den = a.num * b.den * c.den := by
      rw [Nat.mul_assoc, Nat.mul_comm c.den b.den, ← Nat.mul_assoc]
    have r : c.num * a.den * b.den = c.num * b.den * a.den := by
      rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
    rw [l, r]
    exact Nat.lt_of_lt_of_le h1 (h3 ▸ h2)
  exact Nat.lt_of_mul_lt_mul_right h4

theorem mul_le_mul {a b c d : Q} (hab : a ≤ b) (hcd : c ≤ d) : a * c ≤ b * d := by
  change (a.num * c.num) * (b.den * d.den) ≤ (b.num * d.num) * (a.den * c.den)
  have l : (a.num * c.num) * (b.den * d.den) = (a.num * b.den) * (c.num * d.den) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm c.num b.den d.den, ← Nat.mul_assoc]
  have r : (b.num * d.num) * (a.den * c.den) = (b.num * a.den) * (d.num * c.den) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm d.num a.den c.den, ← Nat.mul_assoc]
  rw [l, r]
  exact Nat.mul_le_mul hab hcd

theorem sq_le_sq {a b : Q} (h : a ≤ b) : sq a ≤ sq b := mul_le_mul h h

theorem sq_lt_sq {a b : Q} (h : a < b) : sq a < sq b := by
  change (a.num * a.num) * (b.den * b.den) < (b.num * b.num) * (a.den * a.den)
  have l : (a.num * a.num) * (b.den * b.den) = (a.num * b.den) * (a.num * b.den) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm a.num b.den b.den, ← Nat.mul_assoc]
  have r : (b.num * b.num) * (a.den * a.den) = (b.num * a.den) * (b.num * a.den) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm b.num a.den a.den, ← Nat.mul_assoc]
  rw [l, r]
  have hb_pos : 0 < b.num * a.den := Nat.lt_of_le_of_lt (Nat.zero_le _) h
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_left _ (Nat.le_of_lt h))
    (Nat.mul_lt_mul_of_pos_right h hb_pos)

theorem lt_of_sq_lt_sq {a b : Q} (h : sq a < sq b) : a < b := by
  cases Nat.lt_or_ge (a.num * b.den) (b.num * a.den) with
  | inl hlt => exact hlt
  | inr hge =>
    have hsq : sq b ≤ sq a := sq_le_sq hge
    exact False.elim (not_le_of_lt h hsq)

theorem le_of_sq_le_sq {a b : Q} (h : sq a ≤ sq b) : a ≤ b := by
  cases Nat.lt_or_ge (b.num * a.den) (a.num * b.den) with
  | inl hgt =>
    have hsq : sq b < sq a := sq_lt_sq hgt
    exact False.elim (not_le_of_lt hsq h)
  | inr hle => exact hle

/-- If `a.num` and `b.num` are related by exact power identity, cross-multiplication respects `pow`. -/
theorem pow_num (a : Q) (n : Nat) : (pow a n).num = a.num ^ n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change a.num * (pow a k).num = a.num ^ (k + 1)
    rw [ih, Nat.pow_succ, Nat.mul_comm]

theorem pow_den (a : Q) (n : Nat) : (pow a n).den = a.den ^ n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change a.den * (pow a k).den = a.den ^ (k + 1)
    rw [ih, Nat.pow_succ, Nat.mul_comm]

theorem pow_le_pow {a b : Q} (h : a ≤ b) (n : Nat) : pow a n ≤ pow b n := by
  induction n with
  | zero => exact le_refl 1
  | succ k ih => exact mul_le_mul h ih

theorem pow_equiv_of_sq_le {a b : Q} (h : a ≤ b) (n : Nat) :
    a.num ^ n * b.den ^ n ≤ b.num ^ n * a.den ^ n := by
  have hp := pow_le_pow h n
  change (pow a n).num * (pow b n).den ≤ (pow b n).num * (pow a n).den at hp
  rwa [pow_num, pow_den, pow_num, pow_den] at hp

/-- `18 ≤ (1 / c)²` deduced directly from `18 * c² ≤ 1` in cleared denominators. -/
theorem ofNat_le_inv_sq_of_mul_sq_le_one (m : Nat) (c : Q) (hc : c.Pos)
    (h : ofNat m * sq c ≤ 1) : ofNat m ≤ sq (inv c hc) := by
  change (m * (c.num * c.num)) * 1 ≤ 1 * (1 * (c.den * c.den)) at h
  change m * (c.num * c.num) ≤ (c.den * c.den) * 1
  omega

/-- Exact rational comparison for `a^2 < m`. -/
theorem not_ofNat_le_sq_of_le_upper {m : Nat} {φ u : Q}
    (hφ : φ ≤ u) (hu : sq u < ofNat m) : ¬ (ofNat m ≤ sq φ) := by
  intro hge
  have h1 : sq φ ≤ sq u := sq_le_sq hφ
  have h2 : sq φ < ofNat m := lt_of_le_of_lt h1 hu
  exact not_le_of_lt h2 hge

/-- Sum of a weight function over a finite list of vertices. -/
def weightSum {V : Type} (b : V → Q) : List V → Q
  | [] => 0
  | v :: vs => b v + weightSum b vs

/-- Constant weight sum equals `c * |I|` (up to `Q.Equiv`). -/
theorem weightSum_const {V : Type} (c : Q) (I : List V) :
    weightSum (fun _ => c) I ≈ ofNat I.length * c := by
  induction I with
  | nil =>
    change 0 * (1 * c.den) = (0 * c.num) * 1
    simp
  | cons v vs ih =>
    change (c.num * (weightSum (fun _ => c) vs).den + (weightSum (fun _ => c) vs).num * c.den) *
        (1 * c.den) = ((vs.length + 1) * c.num) * (c.den * (weightSum (fun _ => c) vs).den)
    change (weightSum (fun _ => c) vs).num * (1 * c.den) =
      (vs.length * c.num) * (weightSum (fun _ => c) vs).den at ih
    rw [Nat.one_mul] at ih ⊢
    rw [Nat.add_mul, Nat.add_mul, Nat.one_mul, Nat.add_mul]
    have h1 : c.num * (weightSum (fun _ => c) vs).den * c.den =
        c.num * (c.den * (weightSum (fun _ => c) vs).den) := by
      rw [Nat.mul_assoc, Nat.mul_comm (weightSum (fun _ => c) vs).den c.den]
    have h2 : (weightSum (fun _ => c) vs).num * c.den * c.den =
        vs.length * c.num * (c.den * (weightSum (fun _ => c) vs).den) := by
      have t := congrArg (· * c.den) ih
      simp only at t
      rw [t, Nat.mul_assoc, Nat.mul_comm (weightSum (fun _ => c) vs).den c.den]
    rw [h1, h2, Nat.add_comm]

theorem le_of_equiv_of_le {a b c : Q} (hab : a ≈ b) (hbc : b ≤ c) : a ≤ c := by
  change a.num * c.den ≤ c.num * a.den
  have h1 : a.num * b.den = b.num * a.den := hab
  have h2 : b.num * c.den ≤ c.num * b.den := hbc
  have h3 : a.num * c.den * b.den = b.num * c.den * a.den := by
    calc a.num * c.den * b.den
        = a.num * b.den * c.den := by rw [Nat.mul_assoc, Nat.mul_comm c.den b.den, ← Nat.mul_assoc]
      _ = b.num * a.den * c.den := by rw [h1]
      _ = b.num * c.den * a.den := by rw [Nat.mul_assoc, Nat.mul_comm a.den c.den, ← Nat.mul_assoc]
  have h4 : c.num * a.den * b.den = c.num * b.den * a.den := by
    rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
  have h5 : a.num * c.den * b.den ≤ c.num * a.den * b.den := by
    rw [h3, h4]
    exact Nat.mul_le_mul_right a.den h2
  exact Nat.le_of_mul_le_mul_right h5 b.den_pos

end Q

/-! ## 2. Simple Graphs, Strong Product, `C₉`, and `C₉⊠²` -/

/-- Simple graph on vertex type `V` with decidable adjacency. -/
structure SimpleGraph (V : Type) where
  adj : V → V → Prop
  symm : ∀ {u v}, adj u v → adj v u
  loopless : ∀ v, ¬ adj v v
  decAdj : DecidableRel adj

instance {V : Type} (G : SimpleGraph V) : DecidableRel G.adj := G.decAdj

/-- Strong graph product `G ⊠ H`. -/
def strongProd {U V : Type} [DecidableEq U] [DecidableEq V]
    (G : SimpleGraph U) (H : SimpleGraph V) : SimpleGraph (U × V) where
  adj p q := p ≠ q ∧ (p.1 = q.1 ∨ G.adj p.1 q.1) ∧ (p.2 = q.2 ∨ H.adj p.2 q.2)
  symm h := ⟨fun heq => h.1 heq.symm,
    h.2.1.elim (fun e => Or.inl e.symm) (fun a => Or.inr (G.symm a)),
    h.2.2.elim (fun e => Or.inl e.symm) (fun a => Or.inr (H.symm a))⟩
  loopless _ h := h.1 rfl
  decAdj p q := inferInstanceAs
    (Decidable (p ≠ q ∧ (p.1 = q.1 ∨ G.adj p.1 q.1) ∧ (p.2 = q.2 ∨ H.adj p.2 q.2)))

/-- List-represented independent set: no duplicates, pairwise non-adjacent. -/
def ListIndepSet {V : Type} (G : SimpleGraph V) (I : List V) : Prop :=
  I.Nodup ∧ ∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ G.adj u v

/-- Vrana Axiom 1 anti-blocking polar membership: `b ∈ STAB(G)°`. -/
def InStabPolar {V : Type} (G : SimpleGraph V) (b : V → Q) : Prop :=
  ∀ I : List V, ListIndepSet G I → Q.weightSum b I ≤ 1

/-- Cycle graph `Cₙ` on `Fin n`. -/
def cycleGraph (n : Nat) : SimpleGraph (Fin n) where
  adj u v := u ≠ v ∧ ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val)
  symm h := ⟨fun heq => h.1 heq.symm, h.2.elim Or.inr Or.inl⟩
  loopless _ h := h.1 rfl
  decAdj u v := inferInstanceAs
    (Decidable (u ≠ v ∧ ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val)))

/-- The 9-cycle `C₉`. -/
abbrev C9 : SimpleGraph (Fin 9) := cycleGraph 9

/-- The strong square `C₉⊠²`. -/
abbrev C9Sq : SimpleGraph (Fin 9 × Fin 9) := strongProd C9 C9

/-- Cyclic distance on `ℤ₉`. -/
def d9 (a b : Fin 9) : Nat :=
  let r := (a.val + 9 - b.val) % 9
  min r (9 - r)

/-- Exact equivalence between `C₉` closed-neighborhood adjacency and `d9 ≤ 1`. -/
theorem C9_eq_or_adj_iff_d9_le_one (a b : Fin 9) :
    (a = b ∨ C9.adj a b) ↔ d9 a b ≤ 1 := by
  revert a b
  decide

/-- Exact equivalence between `C₉⊠²` adjacency and `u ≠ v ∧ max(d9) ≤ 1`. -/
theorem C9Sq_adj_iff_d9 (u v : Fin 9 × Fin 9) :
    C9Sq.adj u v ↔ u ≠ v ∧ d9 u.1 v.1 ≤ 1 ∧ d9 u.2 v.2 ≤ 1 := by
  unfold C9Sq strongProd
  simp only [C9_eq_or_adj_iff_d9_le_one]

/-- Count ordered conflicting pairs `(u, v) ∈ I × I` with `G.adj u v`. -/
def conflictCount {V : Type} (G : SimpleGraph V) (I : List V) : Nat :=
  I.foldl (fun acc u =>
    acc + I.foldl (fun acc2 v => if G.adj u v then acc2 + 1 else acc2) 0) 0

/-! ## 3. Explicit 18-Vertex Witness in `C₉⊠²` (Pure Kernel `decide`) -/

/-- Explicit 18-vertex zero-conflict independent set in `C₉⊠²`. -/
def witnessC9Sq18 : List (Fin 9 × Fin 9) :=
  [ (0, 0), (0, 2)
  , (1, 5), (1, 7)
  , (2, 1), (2, 3)
  , (3, 6), (3, 8)
  , (4, 2), (4, 4)
  , (5, 0), (5, 7)
  , (6, 3), (6, 5)
  , (7, 1), (7, 8)
  , (8, 4), (8, 6)
  ]

/-- Closed-form 2-coset generator `⟨(2,1)⟩ ∪ (⟨(2,1)⟩ + (0,2))` in `ℤ₉²`. -/
def cosetWitness18 : List (Fin 9 × Fin 9) :=
  (List.finRange 9).flatMap fun k =>
    [ (⟨(2 * k.val) % 9, Nat.mod_lt _ (by omega)⟩,
       ⟨k.val % 9, Nat.mod_lt _ (by omega)⟩)
    , (⟨(2 * k.val) % 9, Nat.mod_lt _ (by omega)⟩,
       ⟨(k.val + 2) % 9, Nat.mod_lt _ (by omega)⟩)
    ]

/-- All 81 vertices of `ℤ₉²`. -/
def allVertsC9Sq : List (Fin 9 × Fin 9) :=
  (List.finRange 9).flatMap fun x => (List.finRange 9).map fun y => (x, y)

theorem witnessC9Sq18_length : witnessC9Sq18.length = 18 := rfl

theorem witnessC9Sq18_nodup : witnessC9Sq18.Nodup := by
  decide

theorem witnessC9Sq18_no_conflict :
    ∀ u ∈ witnessC9Sq18, ∀ v ∈ witnessC9Sq18, u ≠ v → ¬ C9Sq.adj u v := by
  decide

theorem witnessC9Sq18_indep : ListIndepSet C9Sq witnessC9Sq18 :=
  ⟨witnessC9Sq18_nodup, witnessC9Sq18_no_conflict⟩

theorem witnessC9Sq18_conflictCount_zero :
    conflictCount C9Sq witnessC9Sq18 = 0 := by
  decide

theorem witnessC9Sq18_d9_separation :
    ∀ u ∈ witnessC9Sq18, ∀ v ∈ witnessC9Sq18, u ≠ v →
      2 ≤ d9 u.1 v.1 ∨ 2 ≤ d9 u.2 v.2 := by
  decide

theorem witnessC9Sq18_eq_coset_set :
    ∀ v ∈ allVertsC9Sq, v ∈ witnessC9Sq18 ↔ v ∈ cosetWitness18 := by
  decide

theorem cosetWitness18_length : cosetWitness18.length = 18 := rfl

/-- Exact maximality: no vertex outside `witnessC9Sq18` can be added without conflict. -/
theorem witnessC9Sq18_maximal :
    ∀ v ∈ allVertsC9Sq, v ∉ witnessC9Sq18 → ∃ u ∈ witnessC9Sq18, C9Sq.adj u v := by
  decide

/-- Exact domination: every vertex of `ℤ₉²` lies in the closed neighborhood of `witnessC9Sq18`. -/
theorem witnessC9Sq18_dominating :
    ∀ v ∈ allVertsC9Sq, ∃ u ∈ witnessC9Sq18, v = u ∨ C9Sq.adj u v := by
  decide

/-- Existence theorem: `α(C₉⊠²) ≥ 18`. -/
theorem alpha_C9_sq_ge_18 :
    ∃ I : List (Fin 9 × Fin 9), ListIndepSet C9Sq I ∧ I.length = 18 :=
  ⟨witnessC9Sq18, witnessC9Sq18_indep, witnessC9Sq18_length⟩

/-- Explicit 4-vertex independent set in `C₉` (`α(C₉) ≥ 4`). -/
def witnessC9_4 : List (Fin 9) := [0, 2, 4, 6]

theorem witnessC9_4_indep : ListIndepSet C9 witnessC9_4 := by
  constructor <;> decide

theorem alpha_C9_ge_4 : ∃ I : List (Fin 9), ListIndepSet C9 I ∧ I.length = 4 :=
  ⟨witnessC9_4, witnessC9_4_indep, rfl⟩

/-- `α(C₉⊠²) ≥ 18 > 16 = 4²`. -/
theorem eighteen_gt_four_sq : 4 * 4 < witnessC9Sq18.length := by decide

/-! ## 4. Cleared-Denominator Deduction `φ(C₉)² ≥ 18` -/

/-- General validity + submultiplicativity bound: `|I| ≤ φ(G⊠²) ≤ φ(G)²`. -/
theorem phi_sq_ge_of_indep_sq {V : Type} [DecidableEq V]
    (G : SimpleGraph V) (I : List (V × V)) (φ_G φ_G2 : Q)
    (_hI : ListIndepSet (strongProd G G) I)
    (hvalid : Q.ofNat I.length ≤ φ_G2)
    (hsub : φ_G2 ≤ Q.sq φ_G) :
    Q.ofNat I.length ≤ Q.sq φ_G :=
  Q.le_trans hvalid hsub

/-- Main cleared-denominator theorem: any valid submultiplicative `φ` satisfies `18 ≤ φ(C₉)²`. -/
theorem eighteen_le_phi_C9_sq (φ_C9 φ_C9Sq : Q)
    (hvalid : ∀ I : List (Fin 9 × Fin 9), ListIndepSet C9Sq I → Q.ofNat I.length ≤ φ_C9Sq)
    (hsub : φ_C9Sq ≤ Q.sq φ_C9) :
    Q.ofNat 18 ≤ Q.sq φ_C9 := by
  have h18 : Q.ofNat 18 ≤ φ_C9Sq := by
    have := hvalid witnessC9Sq18 witnessC9Sq18_indep
    rwa [witnessC9Sq18_length] at this
  exact Q.le_trans h18 hsub

/-- Vrana Axiom 1 uniform-radius form: `c² ∈ STAB(C₉⊠²)°` forces `18 · c² ≤ 1`. -/
theorem vrana_eighteen_mul_c_sq_le_one (c : Q)
    (hpol : InStabPolar C9Sq (fun _ => Q.sq c)) :
    Q.ofNat 18 * Q.sq c ≤ 1 := by
  have hw : Q.weightSum (fun _ => Q.sq c) witnessC9Sq18 ≤ 1 :=
    hpol witnessC9Sq18 witnessC9Sq18_indep
  have heq : Q.ofNat 18 * Q.sq c ≈ Q.weightSum (fun _ => Q.sq c) witnessC9Sq18 := by
    have h := Q.weightSum_const (Q.sq c) witnessC9Sq18
    rw [witnessC9Sq18_length] at h
    exact h.symm
  exact Q.le_of_equiv_of_le heq hw

/-- Vrana Axiom 1 reciprocal form: `18 ≤ (1 / c)²`. -/
theorem eighteen_le_inv_radius_sq (c : Q) (hc : c.Pos)
    (hpol : InStabPolar C9Sq (fun _ => Q.sq c)) :
    Q.ofNat 18 ≤ Q.sq (Q.inv c hc) :=
  Q.ofNat_le_inv_sq_of_mul_sq_le_one 18 c hc (vrana_eighteen_mul_c_sq_le_one c hpol)

/-- Rational bracket for `√18`: `4.24264² < 18 < 4.24265²`. -/
theorem sqrt18_bracket_5dp :
    Q.sq (Q.mkPos 424264 100000 (by omega)) < Q.ofNat 18 ∧
    Q.ofNat 18 < Q.sq (Q.mkPos 424265 100000 (by omega)) := by
  decide

/-- 9-decimal lower bracket: `4.242640687² < 18 < 4.242640688²`. -/
theorem sqrt18_bracket_9dp :
    Q.sq (Q.mkPos 4242640687 1000000000 (by omega)) < Q.ofNat 18 ∧
    Q.ofNat 18 < Q.sq (Q.mkPos 4242640688 1000000000 (by omega)) := by
  decide

/-- Any `φ(C₉)` with `φ(C₉)² ≥ 18` strictly exceeds `4` (`α(C₉)`). -/
theorem phi_C9_gt_four {φ_C9 : Q} (h : Q.ofNat 18 ≤ Q.sq φ_C9) :
    Q.ofNat 4 < φ_C9 := by
  apply Q.lt_of_sq_lt_sq
  have h16 : Q.sq (Q.ofNat 4) < Q.ofNat 18 := by decide
  exact Q.lt_of_lt_of_le h16 h

/-- Any `φ(C₉)` with `φ(C₉)² ≥ 18` strictly exceeds `4242640687 / 10⁹`. -/
theorem phi_C9_gt_4242640687 {φ_C9 : Q} (h : Q.ofNat 18 ≤ Q.sq φ_C9) :
    Q.mkPos 4242640687 1000000000 (by omega) < φ_C9 :=
  Q.lt_of_sq_lt_sq (Q.lt_of_lt_of_le sqrt18_bracket_9dp.1 h)

/-! ## 5. Exact Kills of `P2-W15-CHIBARF-RATIO-T016` and `P2-W15-THETA-RATIO-T004` -/

/-- Fast exact 50th power on `Nat` using 7 multiplications (no deep kernel recursion). -/
def pow50Nat (a : Nat) : Nat :=
  let a2 := a * a
  let a4 := a2 * a2
  let a8 := a4 * a4
  let a16 := a8 * a8
  let a25 := a16 * a8 * a
  a25 * a25

/-- Fast exact 25th power on `Nat` using 6 multiplications. -/
def pow25Nat (a : Nat) : Nat :=
  let a2 := a * a
  let a4 := a2 * a2
  let a8 := a4 * a4
  let a16 := a8 * a8
  a16 * a8 * a

theorem pow25Nat_eq_pow (a : Nat) : pow25Nat a = a ^ 25 := by
  unfold pow25Nat
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]

theorem pow50Nat_eq_pow (a : Nat) : pow50Nat a = a ^ 50 := by
  unfold pow50Nat
  have h : a ^ 25 * a ^ 25 = a ^ 50 := by rw [← Nat.pow_add]
  have h25 := pow25Nat_eq_pow a
  unfold pow25Nat at h25
  simpa only [← h25] using h

/-- `P2-W15-CHIBARF-RATIO-T016` reported `C9 = 4.027612819175876`. -/
def t016Reported : Q := Q.mkPos 4027612819175876 1000000000000000 (by omega)
def t016Upper6dp : Q := Q.mkPos 4027613 1000000 (by omega)

theorem t016_reported_sq_lt_18 : Q.sq t016Reported < Q.ofNat 18 := by decide
theorem t016_upper_sq_lt_18 : Q.sq t016Upper6dp < Q.ofNat 18 := by decide

/-- Exact cleared-denominator deficit for `t016Upper6dp`: `18·10¹² - 4027613² = 1778333522231`. -/
theorem t016_upper_sq_deficit :
    18 * (1000000 * 1000000) - 4027613 * 4027613 = 1778333522231 := by decide

/-- Kill of `P2-W15-CHIBARF-RATIO-T016` from its reported `C9` value (or any `φ ≤ 4.027613`). -/
theorem kills_P2_W15_CHIBARF_RATIO_T016 {φ_C9 : Q} (hφ : φ_C9 ≤ t016Upper6dp) :
    ¬ (Q.ofNat 18 ≤ Q.sq φ_C9) :=
  Q.not_ofNat_le_sq_of_le_upper hφ t016_upper_sq_lt_18

theorem kills_P2_W15_CHIBARF_RATIO_T016_exact_decimal :
    ¬ (Q.ofNat 18 ≤ Q.sq t016Reported) :=
  Q.not_le_of_lt t016_reported_sq_lt_18

/-- Exact integer core of `P2-W15-CHIBARF-RATIO-T016`: `((9/2)·2^(-4/25))² < 18 ⟺ 9²⁵ < 2⁸³`. -/
theorem t016_exact_formula_core : 9 ^ 25 < 2 ^ 83 := by
  have h : pow25Nat 9 < 2 ^ 83 := by decide
  rwa [pow25Nat_eq_pow] at h

/-- Exact formula kill of `P2-W15-CHIBARF-RATIO-T016`:
    for ANY `φ : Q` satisfying `φ⁵⁰ ≤ (9/2)⁵⁰ / 2⁸`, we have `¬ (18 ≤ φ²)`. -/
theorem kills_P2_W15_CHIBARF_RATIO_T016_closed_form {φ : Q}
    (hform : φ.num ^ 50 * (2 ^ 58) ≤ 9 ^ 50 * φ.den ^ 50) :
    ¬ (Q.ofNat 18 ≤ Q.sq φ) := by
  intro hge
  have hp25 := Q.pow_equiv_of_sq_le hge 25
  simp only [Q.ofNat_num, Q.ofNat_den, Q.sq_num, Q.sq_den, Nat.one_pow, Nat.mul_one] at hp25
  have hnum : (φ.num * φ.num) ^ 25 = φ.num ^ 50 := by
    have : φ.num * φ.num = φ.num ^ 2 := by simp [Nat.pow_succ]
    rw [this, ← Nat.pow_mul]
  have hden : (φ.den * φ.den) ^ 25 = φ.den ^ 50 := by
    have : φ.den * φ.den = φ.den ^ 2 := by simp [Nat.pow_succ]
    rw [this, ← Nat.pow_mul]
  rw [hnum, hden] at hp25
  -- Chain: 18^25 * 2^58 * φ.den^50 ≤ φ.num^50 * 2^58 ≤ 9^50 * φ.den^50.
  have hchain : (18 ^ 25 * 2 ^ 58) * φ.den ^ 50 ≤ 9 ^ 50 * φ.den ^ 50 := by
    have hmul := Nat.mul_le_mul_right (2 ^ 58) hp25
    have hl : 18 ^ 25 * φ.den ^ 50 * 2 ^ 58 = (18 ^ 25 * 2 ^ 58) * φ.den ^ 50 := by
      rw [Nat.mul_assoc, Nat.mul_comm (φ.den ^ 50) (2 ^ 58), ← Nat.mul_assoc]
    rw [hl] at hmul
    exact Nat.le_trans hmul hform
  have hden_pos : 0 < φ.den ^ 50 := Nat.pow_pos φ.den_pos
  have hbad : 18 ^ 25 * 2 ^ 58 ≤ 9 ^ 50 := Nat.le_of_mul_le_mul_right hchain hden_pos
  -- Simplify: 18^25 * 2^58 = 9^25 * 2^83 and 9^50 = 9^25 * 9^25, contradicting 9^25 < 2^83.
  have h18 : 18 ^ 25 * 2 ^ 58 = 9 ^ 25 * 2 ^ 83 := by
    have hsp : (18 : Nat) ^ 25 = 9 ^ 25 * 2 ^ 25 := by
      rw [← Nat.mul_pow]
    rw [hsp, Nat.mul_assoc, ← Nat.pow_add]
  have h9 : (9 : Nat) ^ 50 = 9 ^ 25 * 9 ^ 25 := by rw [← Nat.pow_add]
  rw [h18, h9] at hbad
  have h9pos : 0 < (9 : Nat) ^ 25 := Nat.pow_pos (by omega)
  have hle : 2 ^ 83 ≤ 9 ^ 25 := Nat.le_of_mul_le_mul_left hbad h9pos
  exact Nat.not_le_of_gt t016_exact_formula_core hle

/-- `P2-W15-THETA-RATIO-T004` reported `C9 = 4.2408627025426044`. -/
def t004Reported : Q := Q.mkPos 42408627025426044 10000000000000000 (by omega)
def t004Upper6dp : Q := Q.mkPos 4240863 1000000 (by omega)

theorem t004_reported_sq_lt_18 : Q.sq t004Reported < Q.ofNat 18 := by decide
theorem t004_upper_sq_lt_18 : Q.sq t004Upper6dp < Q.ofNat 18 := by decide

/-- Exact cleared-denominator deficit for `t004Upper6dp`: `18·10¹² - 4240863² = 15081015231`. -/
theorem t004_upper_sq_deficit :
    18 * (1000000 * 1000000) - 4240863 * 4240863 = 15081015231 := by decide

/-- Kill of `P2-W15-THETA-RATIO-T004` from its reported `C9` value (or any `φ ≤ 4.240863`). -/
theorem kills_P2_W15_THETA_RATIO_T004 {φ_C9 : Q} (hφ : φ_C9 ≤ t004Upper6dp) :
    ¬ (Q.ofNat 18 ≤ Q.sq φ_C9) :=
  Q.not_ofNat_le_sq_of_le_upper hφ t004_upper_sq_lt_18

theorem kills_P2_W15_THETA_RATIO_T004_exact_decimal :
    ¬ (Q.ofNat 18 ≤ Q.sq t004Reported) :=
  Q.not_le_of_lt t004_reported_sq_lt_18

/-- Elementary Nat helper: `(B + k)³` monotonicity for `8t³ - 6tD²` when `D ≤ 2B`. -/
private theorem cubic_mono_step (B D k : Nat) (h2B : D ≤ 2 * B) :
    8 * B * B * B + 6 * (B + k) * D * D ≤ 8 * (B + k) * (B + k) * (B + k) + 6 * B * D * D := by
  have hsqB : D * D ≤ 4 * (B * B) := by
    have t := Nat.mul_le_mul h2B h2B
    have hr : 2 * B * (2 * B) = 4 * (B * B) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm B 2 B, ← Nat.mul_assoc]
    rwa [hr] at t
  have hkey : 6 * (D * D) * k ≤ 24 * (B * B) * k := by
    have t1 := Nat.mul_le_mul_left 6 hsqB
    have t2 : 6 * (4 * (B * B)) = 24 * (B * B) := by rw [← Nat.mul_assoc]
    rw [t2] at t1
    exact Nat.mul_le_mul_right k t1
  have h6 : 6 * (B + k) * D * D = 6 * B * D * D + 6 * (D * D) * k := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
    have c : 6 * k * D * D = 6 * (D * D) * k := by
      rw [Nat.mul_assoc 6 k D, Nat.mul_assoc 6 (k * D) D,
          Nat.mul_assoc k D D, Nat.mul_comm k (D * D), ← Nat.mul_assoc]
    rw [c]
  have h8 : 8 * (B + k) * (B + k) * (B + k) =
      8 * B * B * B + 24 * (B * B) * k + (24 * B * k * k + 8 * k * k * k) := by
    have e1 : 8 * (B + k) * (B + k) = 8 * (B * B) + 16 * (B * k) + 8 * (k * k) := by
      simp only [Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
      have c1 : 8 * (k * B) = 8 * (B * k) := by rw [Nat.mul_comm k B]
      rw [c1]; omega
    rw [e1]
    simp only [Nat.mul_add, Nat.add_mul]
    have d1 : 8 * (B * B) * B = 8 * B * B * B := by rw [← Nat.mul_assoc]
    have d2 : 8 * (B * B) * k = 8 * (B * B) * k := rfl
    have d3 : 16 * (B * k) * B = 16 * (B * B) * k := by
      rw [Nat.mul_assoc 16 (B * k) B, Nat.mul_right_comm B k B, ← Nat.mul_assoc]
    have d4 : 16 * (B * k) * k = 16 * B * k * k := by rw [← Nat.mul_assoc]
    have d5 : 8 * (k * k) * B = 8 * B * k * k := by
      calc 8 * (k * k) * B = 8 * (k * k * B) := Nat.mul_assoc _ _ _
        _ = 8 * (B * (k * k)) := by rw [Nat.mul_comm (k * k) B]
        _ = 8 * B * (k * k) := by rw [← Nat.mul_assoc]
        _ = 8 * B * k * k := by rw [← Nat.mul_assoc]
    have d6 : 8 * (k * k) * k = 8 * k * k * k := by
      rw [← Nat.mul_assoc 8 k k]
    rw [d1, d2, d3, d4, d5, d6]
    have s1 : 8 * (B * B) * k + 16 * (B * B) * k = 24 * (B * B) * k := by
      rw [← Nat.add_mul, ← Nat.add_mul]
    have s2 : 16 * B * k * k + 8 * B * k * k = 24 * B * k * k := by
      rw [← Nat.add_mul, ← Nat.add_mul, ← Nat.add_mul]
    omega
  rw [h6, h8]
  omega

/-- Pure polynomial upper bound on `cos(π/9)`:
    since `x = cos(π/9) ≥ 1/2` satisfies the triple-angle cubic `8x³ = 6x + 1`
    and `8·(9397/10000)³ > 6·(9397/10000) + 1`, we get `x < 9397/10000`. -/
theorem cubic_9397_gt_zero :
    6 * 9397 * 10000 * 10000 + 10000 * 10000 * 10000 < 8 * 9397 * 9397 * 9397 := by
  decide

private theorem mul_cubic_scale (c x d : Nat) :
    c * x * x * x * (d * d * d) = c * (x * d) * (x * d) * (x * d) := by
  simp only [Nat.mul_assoc, Nat.mul_left_comm]

private theorem mul_linear_scale (c x y d : Nat) :
    c * x * y * y * (d * d * d) = c * (x * d) * (y * d) * (y * d) := by
  simp only [Nat.mul_assoc, Nat.mul_left_comm]

private theorem mul_const_scale (y d : Nat) :
    y * y * y * (d * d * d) = (y * d) * (y * d) * (y * d) := by
  simp only [Nat.mul_assoc, Nat.mul_left_comm]

theorem cos_pi_9_lt_9397_10000 {x : Q}
    (hx_half : Q.mkPos 1 2 (by omega) ≤ x)
    (hcubic : 8 * x.num * x.num * x.num = 6 * x.num * x.den * x.den + x.den * x.den * x.den) :
    x < Q.mkPos 9397 10000 (by omega) := by
  cases Nat.lt_or_ge (x.num * 10000) (9397 * x.den) with
  | inl hlt => exact hlt
  | inr hge =>
    have h2B : x.den * 10000 ≤ 2 * (9397 * x.den) := by
      have : 10000 ≤ 2 * 9397 := by decide
      calc x.den * 10000 ≤ x.den * (2 * 9397) := Nat.mul_le_mul_left x.den this
        _ = 2 * (9397 * x.den) := by rw [Nat.mul_comm x.den (2 * 9397), Nat.mul_assoc]
    have ⟨k, hk⟩ := Nat.exists_eq_add_of_le hge
    have hmono := cubic_mono_step (9397 * x.den) (x.den * 10000) k h2B
    rw [← hk] at hmono
    have hAeq : 8 * (x.num * 10000) * (x.num * 10000) * (x.num * 10000) =
        6 * (x.num * 10000) * (x.den * 10000) * (x.den * 10000) +
        (x.den * 10000) * (x.den * 10000) * (x.den * 10000) := by
      have t := congrArg (· * (10000 * 10000 * 10000)) hcubic
      rw [Nat.add_mul, mul_cubic_scale, mul_linear_scale, mul_const_scale] at t
      exact t
    have hBlt :
        6 * (9397 * x.den) * (x.den * 10000) * (x.den * 10000) +
        (x.den * 10000) * (x.den * 10000) * (x.den * 10000) <
        8 * (9397 * x.den) * (9397 * x.den) * (9397 * x.den) := by
      have hx3_pos : 0 < x.den * x.den * x.den :=
        Nat.mul_pos (Nat.mul_pos x.den_pos x.den_pos) x.den_pos
      have t := Nat.mul_lt_mul_of_pos_right cubic_9397_gt_zero hx3_pos
      rw [Nat.add_mul, mul_linear_scale, mul_const_scale, mul_cubic_scale] at t
      have hc : 10000 * x.den = x.den * 10000 := Nat.mul_comm 10000 x.den
      rwa [hc] at t
    have _ := hx_half
    omega

/-- Monotonicity of Lovász odd-cycle formula `θ(x) = 9x / (1+x)` gives `ϑ(C₉) < 84573/19397`. -/
theorem lovasz_C9_lt_84573_19397 {x : Q}
    (hx : x < Q.mkPos 9397 10000 (by omega)) :
    Q.div (Q.ofNat 9 * x) (1 + x) (by
      change 0 < 1 * x.den + x.num * 1
      have := x.den_pos
      omega) < Q.mkPos 84573 19397 (by omega) := by
  have hx' : x.num * 10000 < 9397 * x.den := hx
  show (Q.div (Q.ofNat 9 * x) (1 + x) _).num * 19397 <
      84573 * (Q.div (Q.ofNat 9 * x) (1 + x) _).den
  have hnum : (Q.div (Q.ofNat 9 * x) (1 + x) (by
      change 0 < 1 * x.den + x.num * 1
      have := x.den_pos
      omega)).num = 9 * x.num * x.den := by
    change (9 * x.num) * (1 * x.den) = 9 * x.num * x.den
    rw [Nat.one_mul]
  have hden : (Q.div (Q.ofNat 9 * x) (1 + x) (by
      change 0 < 1 * x.den + x.num * 1
      have := x.den_pos
      omega)).den = x.den * (x.den + x.num) := by
    change (1 * x.den) * (1 * x.den + x.num * 1) = x.den * (x.den + x.num)
    rw [Nat.one_mul, Nat.mul_one]
  rw [hnum, hden]
  have hl : 9 * x.num * x.den * 19397 = (174573 * x.num) * x.den := by
    calc 9 * x.num * x.den * 19397
        = (9 * 19397 * x.num) * x.den := by
          rw [Nat.mul_right_comm (9 * x.num) x.den 19397, Nat.mul_right_comm 9 x.num 19397]
      _ = (174573 * x.num) * x.den := rfl
  have hr : 84573 * (x.den * (x.den + x.num)) = (84573 * x.den + 84573 * x.num) * x.den := by
    rw [← Nat.mul_assoc, Nat.mul_right_comm 84573 x.den (x.den + x.num), Nat.mul_add]
  rw [hl, hr]
  apply Nat.mul_lt_mul_of_pos_right _ x.den_pos
  omega

/-- Exact integer core of `P2-W15-THETA-RATIO-T004`:
    `84573⁵⁰ < 4 · 18²⁵ · 19397⁵⁰` (proved via 7-step `pow50Nat` / 6-step `pow25Nat`). -/
theorem t004_exact_formula_core :
    84573 ^ 50 < 4 * 18 ^ 25 * 19397 ^ 50 := by
  have h : pow50Nat 84573 < 4 * pow25Nat 18 * pow50Nat 19397 := by decide
  rwa [pow50Nat_eq_pow, pow25Nat_eq_pow, pow50Nat_eq_pow] at h

/-- Exact formula kill of `P2-W15-THETA-RATIO-T004`:
    for ANY `φ, θ : Q` with `θ ≤ 84573/19397` (in particular, `θ = ϑ(C₉)`)
    and `φ⁵⁰ ≤ θ⁵⁰ / 4` (i.e., `φ = θ · 2^(-1/25)`), we have `¬ (18 ≤ φ²)`. -/
theorem kills_P2_W15_THETA_RATIO_T004_closed_form {φ θ : Q}
    (hθ : θ ≤ Q.mkPos 84573 19397 (by omega))
    (hform : φ.num ^ 50 * (4 * θ.den ^ 50) ≤ θ.num ^ 50 * φ.den ^ 50) :
    ¬ (Q.ofNat 18 ≤ Q.sq φ) := by
  intro hge
  have hp25 := Q.pow_equiv_of_sq_le hge 25
  simp only [Q.ofNat_num, Q.ofNat_den, Q.sq_num, Q.sq_den, Nat.one_pow, Nat.mul_one] at hp25
  have hnum : (φ.num * φ.num) ^ 25 = φ.num ^ 50 := by
    have : φ.num * φ.num = φ.num ^ 2 := by simp [Nat.pow_succ]
    rw [this, ← Nat.pow_mul]
  have hden : (φ.den * φ.den) ^ 25 = φ.den ^ 50 := by
    have : φ.den * φ.den = φ.den ^ 2 := by simp [Nat.pow_succ]
    rw [this, ← Nat.pow_mul]
  rw [hnum, hden] at hp25
  -- From θ ≤ 84573/19397, raise to 50th power: θ.num^50 * 19397^50 ≤ 84573^50 * θ.den^50.
  have hθ50 := Q.pow_equiv_of_sq_le hθ 50
  -- Chain: 4 * 18^25 * 19397^50 * (φ.den^50 * θ.den^50) ≤ 84573^50 * (φ.den^50 * θ.den^50).
  have h1 : (4 * 18 ^ 25 * θ.den ^ 50) * φ.den ^ 50 ≤ θ.num ^ 50 * φ.den ^ 50 := by
    have hm := Nat.mul_le_mul_right (4 * θ.den ^ 50) hp25
    have hl : 18 ^ 25 * φ.den ^ 50 * (4 * θ.den ^ 50) =
        (4 * 18 ^ 25 * θ.den ^ 50) * φ.den ^ 50 := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [hl] at hm
    exact Nat.le_trans hm hform
  have h2 : 4 * 18 ^ 25 * θ.den ^ 50 ≤ θ.num ^ 50 :=
    Nat.le_of_mul_le_mul_right h1 (Nat.pow_pos φ.den_pos)
  have h3 : (4 * 18 ^ 25 * 19397 ^ 50) * θ.den ^ 50 ≤ 84573 ^ 50 * θ.den ^ 50 := by
    have hm := Nat.mul_le_mul_right (19397 ^ 50) h2
    have hl : 4 * 18 ^ 25 * θ.den ^ 50 * 19397 ^ 50 =
        (4 * 18 ^ 25 * 19397 ^ 50) * θ.den ^ 50 := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [hl] at hm
    exact Nat.le_trans hm hθ50
  have hbad : 4 * 18 ^ 25 * 19397 ^ 50 ≤ 84573 ^ 50 :=
    Nat.le_of_mul_le_mul_right h3 (Nat.pow_pos θ.den_pos)
  exact Nat.not_le_of_gt t004_exact_formula_core hbad

/-! ## 6. Pure-Kernel Axiom Audit -/

#print axioms witnessC9Sq18_length
#print axioms witnessC9Sq18_nodup
#print axioms witnessC9Sq18_no_conflict
#print axioms witnessC9Sq18_indep
#print axioms witnessC9Sq18_conflictCount_zero
#print axioms witnessC9Sq18_d9_separation
#print axioms witnessC9Sq18_eq_coset_set
#print axioms witnessC9Sq18_maximal
#print axioms witnessC9Sq18_dominating
#print axioms alpha_C9_sq_ge_18
#print axioms alpha_C9_ge_4
#print axioms eighteen_le_phi_C9_sq
#print axioms eighteen_le_inv_radius_sq
#print axioms phi_C9_gt_four
#print axioms phi_C9_gt_4242640687
#print axioms sqrt18_bracket_5dp
#print axioms sqrt18_bracket_9dp
#print axioms kills_P2_W15_CHIBARF_RATIO_T016
#print axioms kills_P2_W15_CHIBARF_RATIO_T016_exact_decimal
#print axioms kills_P2_W15_CHIBARF_RATIO_T016_closed_form
#print axioms t016_exact_formula_core
#print axioms cos_pi_9_lt_9397_10000
#print axioms lovasz_C9_lt_84573_19397
#print axioms t004_exact_formula_core
#print axioms kills_P2_W15_THETA_RATIO_T004
#print axioms kills_P2_W15_THETA_RATIO_T004_exact_decimal
#print axioms kills_P2_W15_THETA_RATIO_T004_closed_form

end AlphaC9Sq18
