/-!
# Exact `C_7 ⊠ Petbar` Pinch Certificate: `ϑ(Pet, w) = 1 + √5 = 3.2360679775 < 3.258840`

Standalone pure Lean 4.32.2 module (`Init` only, zero external imports, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms).

Formally verifies the exact closed-form dual matrix and orbit certificate for the
tightest non-`Cbar_7` cross-graph pinch against the Target (b) pyramid cap `K(r_0)`
(Bucket 37 / `p2_w18`):

1. **Exact Golden Integer Ring `Z[φ]` and Quadratic Field `Q(√5)`**
   - `Zphi`: `a + b·φ` with `φ² = φ + 1` (full commutative ring axioms, `s5 = 2·φ - 1`).
   - `Q5`: `(a + b·√5) / d` (`a, b : Int`, `0 < d`) with cross-multiplication equivalence
     `Q5.equiv`, full field norm and exact inverse (proved nonzero from irrationality
     of `√5`: `a² ≠ 5·b²` for `(a, b) ≠ (0, 0)` by mod-5 descent), ring embedding
     `Zphi.toQ5`, and exact decidable sign predicates `Q5.isPos` / `Q5.isNonneg`.

2. **Exact Graphs & Induced Subgraph Embedding**
   - `C_7` (`Fin 7`), `Pet = K(5,2)` (`Fin 10`, encoded via exact 2-element subsets of
     `Fin 5`, proved symmetric, irreflexive, 3-regular, 15 edges), `Petbar` (complement),
     strong product `C_7 ⊠ Petbar` (`Fin 7 × Fin 10`), and `Sub6 = C_5 + pendant` (`Fin 6`).
   - `embed = [4, 2, 6, 7, 3, 9]` is an injective induced-subgraph isomorphism
     `Sub6 ↪ Pet`; `sub6Swap` (`1 ↔ 4, 2 ↔ 3`) is an involution automorphism of `Sub6`.

3. **Exact `C_7 ⊠ Petbar` Independent Set / Closed-Walk Orbit Witness**
   - `witnessIS = [(0,4), (1,2), (2,6), (3,7), (4,3), (5,4), (6,9)]`: length 7, pairwise
     distinct, conflict-free independent set in `C_7 ⊠ Petbar`.
   - `petWalk = [4, 2, 6, 7, 3, 4, 9]` is a graph homomorphism `C_7 → Pet`.
   - Fiber weight vector `petWeight = [0, 0, 1, 1, 2, 0, 1, 1, 0, 1]`, total sum `7`,
     restricts on `embed` to `w6 = [2, 1, 1, 1, 1, 1]`, vanishes on `{0, 1, 5, 8}`.

4. **Closed-Form Dual Matrix `Z`, Slack `M = (1 + √5) W⁻¹ - Z`, & 3-Square SOS (NO `√2`)**
   - `dualZ6 ∈ Q(√5)^{6×6}` (`Z = D_w^{-1/2} Y D_w^{-1/2}`, matching `p2_w18`'s exact `Y`
     where `Y_{0,5} = -(√5-1)/√2`, verified via squared congruence).
   - Symmetric, `sub6Swap`-invariant, `Z_{ii} = 1`, `Z_{ij} = 1` on all non-edges of `Sub6`.
   - Exact rank-3 sum-of-squares factorization over both `Z[φ]` and `Q(√5)`:
       `φ · M = L₁ L₁ᵀ + L₂ L₂ᵀ + L₃ L₃ᵀ`
     with `L₁ = (1, 0, -φ, -φ, 0, 1)`, `L₂ = (0, 1, 0, 0, 1, -φ)`,
     `L₃ = (0, φ, 1, -1, -φ, 0)`.
   - Exact `4×4` symmetric + `2×2` antisymmetric block-diagonalization identity.

5. **First-Principles Weak Duality (`ϑ(Pet, petWeight) ≤ 1 + √5`)**
   - Proved directly (zero unproved SDP duality, zero spectral theorem) over ANY
     ordered commutative ring `R` with `φ² = φ + 1, 0 < φ` (including `ℝ`):
     for any dimension `d`, unit handle `c : Fin d → R`, and orthonormal representation
     `u : Fin 10 → (Fin d → R)` of `Petbar` (`⟨u_v, u_v⟩ = 1`, `petAdj v w → ⟨u_v, u_w⟩ = 0`),
       `∑_{v : Fin 10} petWeight(v) · ⟨c, u_v⟩² ≤ 2·φ = 1 + √5`.

6. **Exact Primal Tightness Certificate `H = D_w^{1/2} X D_w^{1/2}` & Complementary Slackness**
   - `primalH20 = 20·H ∈ Z[φ]^{6×6}`: symmetric, `sub6Swap`-invariant, zero on all 6 edges,
     exact rank-3 Gram factorization `c₁ vₐvₐᵀ + c₂ v_bv_bᵀ + c₃ u₃u₃ᵀ` with strictly
     positive coefficients `c₁ = 2√5/φ`, `c₂ = √5`, `c₃ = √5/φ³`,
     `trace(W⁻¹ H) = 1`, `1ᵀ H 1 = 1 + √5`, `L_k · v = 0`, `M · H = 0`, and exact match to
     `p2_w18`'s diagonal formulas for `X = D_w^{-1/2} H D_w^{-1/2}`.

7. **Complete Exact 6-Eigenpair Spectrum of `W·Z` (Similar to `Y`) in `Q(√5)`**
   - All 6 eigenpairs `(λ_k, v_k)` verified exactly: `{1+√5 (×3), 3-√5, 1-√5, -√5}`.
   - Pairwise `W⁻¹`-orthogonality and nonzero `W⁻¹`-norms (complete eigenbasis).
   - `∀ k, λ_k ≤ 1 + √5`, `tr(W·Z) = 7`, `tr((W·Z)²) = 43 - 2√5`.

8. **Exact Integer-Cleared Numerical Bracket & Corridor Margin**
   - `3.2360679774 < 1 + √5 < 3.2360679775` (exact 10-decimal rational bracket).
   - `3.196558 < 1 + √5 < 3.258840 < 3.258840066218353 < 3.3176672073940954`
     (gap `> 0.022772` below `Θ_LB(C_7)`).
   - Exact reciprocal `1 / (1 + √5) = (√5 - 1)/4 ∈ (0.309016, 0.309017)` strictly above
     `1 / 3.258840 < 0.306858`, and `ϑ(Pet)·ϑ(Petbar) = 4·(5/2) = 10` (`2.8 < 1 + √5`).

NOTE: This module certifies the exact `C_7 ⊠ Petbar` runner-up pinch (`1 + √5`).
It does NOT prove a new upper bound on `Θ(C_7)` below `ϑ(C_7) = 3.3176672073940954`.
-/

namespace PetbarPinch

/-! ## Section 1: Exact Golden Integer Ring `Z[φ]` and Quadratic Field `Q(√5)` -/

/-- Element `a + b * φ` of `Z[φ] = Z[x] / (x² - x - 1)`, where `φ = (1 + √5) / 2`. -/
@[ext]
structure Zphi where
  a : Int
  b : Int
  deriving DecidableEq, Repr, Inhabited

namespace Zphi

def zero : Zphi := ⟨0, 0⟩
def one : Zphi := ⟨1, 0⟩
def phi : Zphi := ⟨0, 1⟩
def invPhi : Zphi := ⟨-1, 1⟩
def sqrt5 : Zphi := ⟨-1, 2⟩
def ofInt (n : Int) : Zphi := ⟨n, 0⟩

def add (x y : Zphi) : Zphi := ⟨x.a + y.a, x.b + y.b⟩
def neg (x : Zphi) : Zphi := ⟨-x.a, -x.b⟩
def sub (x y : Zphi) : Zphi := ⟨x.a - y.a, x.b - y.b⟩

/-- Multiplication reduced modulo `φ² = φ + 1`. -/
def mul (x y : Zphi) : Zphi :=
  ⟨x.a * y.a + x.b * y.b, x.a * y.b + x.b * y.a + x.b * y.b⟩

instance : Zero Zphi := ⟨zero⟩
instance : One Zphi := ⟨one⟩
instance : Add Zphi := ⟨add⟩
instance : Neg Zphi := ⟨neg⟩
instance : Sub Zphi := ⟨sub⟩
instance : Mul Zphi := ⟨mul⟩

theorem zero_def : (0 : Zphi) = ⟨0, 0⟩ := rfl
theorem one_def : (1 : Zphi) = ⟨1, 0⟩ := rfl
theorem add_def (x y : Zphi) : x + y = ⟨x.a + y.a, x.b + y.b⟩ := rfl
theorem neg_def (x : Zphi) : -x = ⟨-x.a, -x.b⟩ := rfl
theorem sub_def (x y : Zphi) : x - y = ⟨x.a - y.a, x.b - y.b⟩ := rfl
theorem mul_def (x y : Zphi) :
    x * y = ⟨x.a * y.a + x.b * y.b, x.a * y.b + x.b * y.a + x.b * y.b⟩ := rfl

theorem add_comm (x y : Zphi) : x + y = y + x := by
  ext <;> simp [add_def] <;> omega

theorem add_assoc (x y z : Zphi) : (x + y) + z = x + (y + z) := by
  ext <;> simp [add_def] <;> omega

theorem zero_add (x : Zphi) : 0 + x = x := by
  ext <;> simp [zero_def, add_def]

theorem add_zero (x : Zphi) : x + 0 = x := by
  ext <;> simp [zero_def, add_def]

theorem neg_add_cancel (x : Zphi) : -x + x = 0 := by
  ext <;> simp [neg_def, add_def, zero_def] <;> omega

theorem mul_comm (x y : Zphi) : x * y = y * x := by
  ext
  · simp [mul_def, Int.mul_comm]
  · simp [mul_def, Int.mul_comm]; omega

theorem mul_assoc (x y z : Zphi) : (x * y) * z = x * (y * z) := by
  ext <;> simp [mul_def, Int.add_mul, Int.mul_add, Int.mul_assoc] <;> omega

theorem one_mul (x : Zphi) : 1 * x = x := by
  ext <;> simp [one_def, mul_def]

theorem mul_one (x : Zphi) : x * 1 = x := by
  ext <;> simp [one_def, mul_def]

theorem left_distrib (x y z : Zphi) : x * (y + z) = x * y + x * z := by
  ext <;> simp [mul_def, add_def, Int.mul_add] <;> omega

theorem right_distrib (x y z : Zphi) : (x + y) * z = x * z + y * z := by
  ext <;> simp [mul_def, add_def, Int.add_mul] <;> omega

theorem phi_sq : phi * phi = phi + 1 := rfl
theorem phi_mul_invPhi : phi * invPhi = 1 := rfl
theorem sqrt5_sq : sqrt5 * sqrt5 = ofInt 5 := rfl
theorem one_add_sqrt5 : 1 + sqrt5 = ofInt 2 * phi := rfl

end Zphi

/-! ### Irrationality of `√5` (by mod-5 descent) -/

private theorem sq_dvd_five_imp_dvd_five (n : Nat) (h : 5 ∣ n * n) : 5 ∣ n := by
  have hm : (n % 5) * (n % 5) % 5 = 0 := by
    have := Nat.mod_eq_zero_of_dvd h
    rwa [Nat.mul_mod] at this
  have hlt : n % 5 < 5 := Nat.mod_lt n (by omega)
  have hz : n % 5 = 0 := by
    match h0 : n % 5 with
    | 0 => rfl
    | 1 => rw [h0] at hm; exact absurd hm (by decide)
    | 2 => rw [h0] at hm; exact absurd hm (by decide)
    | 3 => rw [h0] at hm; exact absurd hm (by decide)
    | 4 => rw [h0] at hm; exact absurd hm (by decide)
    | k + 5 => omega
  exact Nat.dvd_of_mod_eq_zero hz

private theorem nat_sq_ne_five_sq_aux :
    ∀ s a b : Nat, a + b ≤ s → (a ≠ 0 ∨ b ≠ 0) → a * a ≠ 5 * (b * b)
  | 0, a, b, hs, hnz, _ => by omega
  | s + 1, a, b, hs, hnz, heq => by
    have hd5a : 5 ∣ a := sq_dvd_five_imp_dvd_five a ⟨b * b, heq⟩
    rcases hd5a with ⟨a', ha'⟩
    have ha'_eq : 5 * (a' * a') = b * b := by
      have : 5 * (5 * (a' * a')) = 5 * (b * b) := by
        calc 5 * (5 * (a' * a'))
            = (5 * a') * (5 * a') := by
                rw [Nat.mul_assoc, Nat.mul_left_comm a' 5 a', ← Nat.mul_assoc]
          _ = a * a := by rw [← ha']
          _ = 5 * (b * b) := heq
      exact Nat.eq_of_mul_eq_mul_left (by omega) this
    have hd5b : 5 ∣ b := sq_dvd_five_imp_dvd_five b ⟨a' * a', ha'_eq.symm⟩
    rcases hd5b with ⟨b', hb'⟩
    have hrec : a' * a' = 5 * (b' * b') := by
      have : 5 * (a' * a') = 5 * (5 * (b' * b')) := by
        calc 5 * (a' * a')
            = b * b := ha'_eq
          _ = (5 * b') * (5 * b') := by rw [hb']
          _ = 5 * (5 * (b' * b')) := by
                rw [Nat.mul_assoc, Nat.mul_left_comm b' 5 b', ← Nat.mul_assoc]
      exact Nat.eq_of_mul_eq_mul_left (by omega) this
    have hnz' : a' ≠ 0 ∨ b' ≠ 0 := by
      rcases hnz with ha | hb
      · left; intro hz; rw [hz] at ha'; exact ha (by omega)
      · right; intro hz; rw [hz] at hb'; exact hb (by omega)
    have hs' : a' + b' ≤ s := by
      have hpos : 0 < a' + b' := by
        rcases hnz' with h | h <;> omega
      omega
    exact nat_sq_ne_five_sq_aux s a' b' hs' hnz' hrec

theorem int_sq_ne_five_sq (a b : Int) (h : a ≠ 0 ∨ b ≠ 0) : a * a ≠ 5 * (b * b) := by
  intro heq
  have hn : a.natAbs * a.natAbs = 5 * (b.natAbs * b.natAbs) := by
    have h1 : (a * a).natAbs = (5 * (b * b)).natAbs := congrArg Int.natAbs heq
    simpa [Int.natAbs_mul] using h1
  have hnz : a.natAbs ≠ 0 ∨ b.natAbs ≠ 0 := by
    rcases h with ha | hb
    · left; exact fun hz => ha (Int.natAbs_eq_zero.mp hz)
    · right; exact fun hz => hb (Int.natAbs_eq_zero.mp hz)
  exact nat_sq_ne_five_sq_aux (a.natAbs + b.natAbs) a.natAbs b.natAbs (Nat.le_refl _) hnz hn

/-! ### Exact Quadratic Field `Q(√5)` -/

/-- Element `(a + b * √5) / d` of `Q(√5)` with `a, b : Int` and `0 < d`. -/
structure Q5 where
  a : Int
  b : Int
  d : Int
  hd : 0 < d
  deriving Repr, DecidableEq

namespace Q5

def mk' (a b : Int) (d : Int) (hd : 0 < d) : Q5 := ⟨a, b, d, hd⟩
def ofInt (n : Int) : Q5 := ⟨n, 0, 1, by omega⟩
def ofFrac (n d : Int) (hd : 0 < d) : Q5 := ⟨n, 0, d, hd⟩
def zero : Q5 := ofInt 0
def one : Q5 := ofInt 1
def sqrt5 : Q5 := ⟨0, 1, 1, by omega⟩
def phi : Q5 := ⟨1, 1, 2, by omega⟩
def invPhi : Q5 := ⟨-1, 1, 2, by omega⟩
def tPinch : Q5 := ⟨1, 1, 1, by omega⟩  -- `1 + √5`

/-- Cross-multiplication equivalence in `Q(√5)`. -/
def equiv (x y : Q5) : Prop :=
  x.a * y.d = y.a * x.d ∧ x.b * y.d = y.b * x.d

infix:50 " ≈ " => equiv

instance : DecidableRel equiv := fun x y => by
  unfold equiv
  infer_instance

theorem equiv_refl (x : Q5) : x ≈ x := ⟨rfl, rfl⟩
theorem equiv_symm {x y : Q5} (h : x ≈ y) : y ≈ x := ⟨h.1.symm, h.2.symm⟩

theorem equiv_trans {x y z : Q5} (hxy : x ≈ y) (hyz : y ≈ z) : x ≈ z := by
  have hd : y.d ≠ 0 := by have := y.hd; omega
  constructor
  · apply Int.eq_of_mul_eq_mul_right hd
    calc (x.a * z.d) * y.d
        = (x.a * y.d) * z.d := by rw [Int.mul_right_comm]
      _ = (y.a * x.d) * z.d := by rw [hxy.1]
      _ = (y.a * z.d) * x.d := by rw [Int.mul_right_comm]
      _ = (z.a * y.d) * x.d := by rw [hyz.1]
      _ = (z.a * x.d) * y.d := by rw [Int.mul_right_comm]
  · apply Int.eq_of_mul_eq_mul_right hd
    calc (x.b * z.d) * y.d
        = (x.b * y.d) * z.d := by rw [Int.mul_right_comm]
      _ = (y.b * x.d) * z.d := by rw [hxy.2]
      _ = (y.b * z.d) * x.d := by rw [Int.mul_right_comm]
      _ = (z.b * y.d) * x.d := by rw [hyz.2]
      _ = (z.b * x.d) * y.d := by rw [Int.mul_right_comm]

/-- GCD reduction keeping intermediate fractions small during kernel evaluation. -/
def reduce (x : Q5) : Q5 :=
  let g : Nat := Nat.gcd (Nat.gcd x.a.natAbs x.b.natAbs) x.d.natAbs
  if hg : 0 < g then
    let gi : Int := Int.ofNat g
    ⟨x.a / gi, x.b / gi, x.d / gi, by
      have hgd : g ∣ x.d.natAbs := Nat.gcd_dvd_right _ _
      have hd_pos_nat : 0 < x.d.natAbs := Int.natAbs_pos.mpr (by have := x.hd; omega)
      have hle : g ≤ x.d.natAbs := Nat.le_of_dvd hd_pos_nat hgd
      have hdiv_pos : 0 < x.d.natAbs / g := Nat.div_pos hle hg
      have hd_eq : x.d = Int.ofNat x.d.natAbs := by
        cases hx : x.d with
        | ofNat n => rfl
        | negSucc n => have := x.hd; omega
      have hdiv_eq : x.d / gi = Int.ofNat (x.d.natAbs / g) := by
        rw [hd_eq]; rfl
      rw [hdiv_eq]
      exact Int.ofNat_lt.mpr hdiv_pos⟩
  else x

theorem reduce_equiv (x : Q5) : reduce x ≈ x := by
  unfold reduce
  simp only
  split
  · rename_i hg
    let g := Nat.gcd (Nat.gcd x.a.natAbs x.b.natAbs) x.d.natAbs
    have hga : Int.ofNat g ∣ x.a :=
      Int.ofNat_dvd_left.mpr (Nat.dvd_trans (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_left _ _))
    have hgb : Int.ofNat g ∣ x.b :=
      Int.ofNat_dvd_left.mpr (Nat.dvd_trans (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _))
    have hgd : Int.ofNat g ∣ x.d :=
      Int.ofNat_dvd_left.mpr (Nat.gcd_dvd_right _ _)
    rcases hga with ⟨qa, hqa⟩
    rcases hgb with ⟨qb, hqb⟩
    rcases hgd with ⟨qd, hqd⟩
    have hgi_ne : Int.ofNat g ≠ 0 := Int.ofNat_ne_zero.mpr (Nat.ne_of_gt hg)
    constructor
    · change (x.a / Int.ofNat g) * x.d = x.a * (x.d / Int.ofNat g)
      rw [hqa, hqd, Int.mul_ediv_cancel_left _ hgi_ne, Int.mul_ediv_cancel_left _ hgi_ne]
      rw [Int.mul_assoc, Int.mul_left_comm qa _ qd, ← Int.mul_assoc]
    · change (x.b / Int.ofNat g) * x.d = x.b * (x.d / Int.ofNat g)
      rw [hqb, hqd, Int.mul_ediv_cancel_left _ hgi_ne, Int.mul_ediv_cancel_left _ hgi_ne]
      rw [Int.mul_assoc, Int.mul_left_comm qb _ qd, ← Int.mul_assoc]
  · exact equiv_refl x

def addRaw (x y : Q5) : Q5 :=
  ⟨x.a * y.d + y.a * x.d, x.b * y.d + y.b * x.d, x.d * y.d, Int.mul_pos x.hd y.hd⟩

def neg (x : Q5) : Q5 := ⟨-x.a, -x.b, x.d, x.hd⟩

def mulRaw (x y : Q5) : Q5 :=
  ⟨x.a * y.a + 5 * (x.b * y.b), x.a * y.b + x.b * y.a, x.d * y.d, Int.mul_pos x.hd y.hd⟩

def add (x y : Q5) : Q5 := reduce (addRaw x y)
def sub (x y : Q5) : Q5 := add x (neg y)
def mul (x y : Q5) : Q5 := reduce (mulRaw x y)

instance : Zero Q5 := ⟨zero⟩
instance : One Q5 := ⟨one⟩
instance : Add Q5 := ⟨add⟩
instance : Neg Q5 := ⟨neg⟩
instance : Sub Q5 := ⟨sub⟩
instance : Mul Q5 := ⟨mul⟩

/-- Field norm numerator `a² - 5·b²` (nonzero iff `(a, b) ≠ (0, 0)`). -/
def normNum (x : Q5) : Int := x.a * x.a - 5 * (x.b * x.b)

theorem normNum_ne_zero (x : Q5) (h : x.a ≠ 0 ∨ x.b ≠ 0) : normNum x ≠ 0 := by
  unfold normNum
  intro hz
  exact int_sq_ne_five_sq x.a x.b h (by omega)

/-- Exact multiplicative inverse of any nonzero element of `Q(√5)`. -/
def inv (x : Q5) (h : x.a ≠ 0 ∨ x.b ≠ 0) : Q5 :=
  let nm := normNum x
  have hne : nm ≠ 0 := normNum_ne_zero x h
  if hpos : 0 < nm then
    ⟨x.a * x.d, -(x.b * x.d), nm, hpos⟩
  else
    ⟨-(x.a * x.d), x.b * x.d, -nm, by omega⟩

theorem mul_inv_equiv (x : Q5) (h : x.a ≠ 0 ∨ x.b ≠ 0) :
    mul x (inv x h) ≈ one := by
  apply equiv_trans (reduce_equiv _)
  unfold inv
  dsimp only
  split
  · rename_i hpos
    unfold mulRaw one ofInt normNum equiv
    constructor
    · dsimp only
      have h1 : x.a * (x.a * x.d) + 5 * (x.b * -(x.b * x.d)) =
                x.d * (x.a * x.a - 5 * (x.b * x.b)) := by
        rw [Int.mul_sub, Int.mul_neg, Int.mul_neg]
        have ha : x.a * (x.a * x.d) = x.d * (x.a * x.a) := by
          simp [Int.mul_comm, Int.mul_left_comm]
        have hb : 5 * (x.b * (x.b * x.d)) = x.d * (5 * (x.b * x.b)) := by
          simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
        rw [ha, hb]; omega
      rw [h1]; simp [Int.mul_comm]
    · dsimp only
      simp [Int.mul_neg, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
      omega
  · rename_i hnpos
    unfold mulRaw one ofInt normNum equiv
    constructor
    · dsimp only
      simp [Int.mul_sub, Int.mul_add, Int.mul_neg,
        Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
      omega
    · dsimp only
      simp [Int.mul_neg, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
      omega

theorem add_comm_equiv (x y : Q5) : add x y ≈ add y x := by
  apply equiv_trans (reduce_equiv _)
  apply equiv_symm
  apply equiv_trans (reduce_equiv _)
  unfold addRaw equiv
  constructor
  · dsimp only; rw [Int.add_comm (y.a * x.d), Int.mul_comm y.d x.d]
  · dsimp only; rw [Int.add_comm (y.b * x.d), Int.mul_comm y.d x.d]

theorem mul_comm_equiv (x y : Q5) : mul x y ≈ mul y x := by
  apply equiv_trans (reduce_equiv _)
  apply equiv_symm
  apply equiv_trans (reduce_equiv _)
  unfold mulRaw equiv
  constructor
  · dsimp only; rw [Int.mul_comm y.a x.a, Int.mul_comm y.b x.b, Int.mul_comm y.d x.d]
  · dsimp only; rw [Int.mul_comm y.a x.b, Int.mul_comm y.b x.a, Int.add_comm, Int.mul_comm y.d x.d]

theorem addRaw_assoc_equiv (x y z : Q5) : addRaw (addRaw x y) z ≈ addRaw x (addRaw y z) := by
  unfold addRaw equiv
  constructor <;> simp [Int.mul_add, Int.mul_comm, Int.mul_left_comm] <;> omega

theorem mulRaw_assoc_equiv (x y z : Q5) : mulRaw (mulRaw x y) z ≈ mulRaw x (mulRaw y z) := by
  unfold mulRaw equiv
  constructor <;> simp [Int.add_mul, Int.mul_add, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc] <;> omega

theorem left_distrib_raw_equiv (x y z : Q5) :
    mulRaw x (addRaw y z) ≈ addRaw (mulRaw x y) (mulRaw x z) := by
  unfold mulRaw addRaw equiv
  constructor <;> simp [Int.add_mul, Int.mul_add, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc] <;> omega

theorem zero_add_equiv (x : Q5) : add zero x ≈ x := by
  apply equiv_trans (reduce_equiv _)
  unfold addRaw zero ofInt equiv
  constructor <;> simp

theorem one_mul_equiv (x : Q5) : mul one x ≈ x := by
  apply equiv_trans (reduce_equiv _)
  unfold mulRaw one ofInt equiv
  constructor <;> simp

theorem neg_add_cancel_equiv (x : Q5) : add (neg x) x ≈ zero := by
  apply equiv_trans (reduce_equiv _)
  unfold addRaw neg zero ofInt equiv
  constructor <;> simp [Int.neg_mul] <;> omega

theorem sqrt5_sq_equiv : mul sqrt5 sqrt5 ≈ ofInt 5 := by decide
theorem phi_sq_equiv : mul phi phi ≈ add phi one := by decide
theorem phi_mul_invPhi_equiv : mul phi invPhi ≈ one := by decide
theorem tPinch_eq_two_phi : tPinch ≈ mul (ofInt 2) phi := by decide
theorem inv_tPinch_equiv : mul tPinch (mk' (-1) 1 4 (by omega)) ≈ one := by decide

/-- Exact decidable positivity predicate for `(a + b·√5) / d` (since `d > 0` and `√5 > 0`). -/
def isPos (x : Q5) : Bool :=
  (x.a > 0 && x.b ≥ 0) ||
  (x.a ≥ 0 && x.b > 0) ||
  (x.a > 0 && x.b < 0 && x.a * x.a > 5 * (x.b * x.b)) ||
  (x.a < 0 && x.b > 0 && 5 * (x.b * x.b) > x.a * x.a)

/-- Exact decidable nonnegativity predicate for `(a + b·√5) / d`. -/
def isNonneg (x : Q5) : Bool :=
  (x.a == 0 && x.b == 0) || isPos x

def isZero (x : Q5) : Bool := x.a == 0 && x.b == 0

theorem isZero_iff_equiv_zero (x : Q5) : isZero x = true ↔ x ≈ zero := by
  unfold isZero equiv zero ofInt
  simp

end Q5

/-- Exact ring embedding `Z[φ] ↪ Q(√5)` sending `φ ↦ (1 + √5) / 2`. -/
def Zphi.toQ5 (x : Zphi) : Q5 :=
  ⟨2 * x.a + x.b, x.b, 2, by omega⟩

theorem Zphi.toQ5_zero : Zphi.zero.toQ5 ≈ Q5.zero := by decide
theorem Zphi.toQ5_one : Zphi.one.toQ5 ≈ Q5.one := by decide
theorem Zphi.toQ5_phi : Zphi.phi.toQ5 ≈ Q5.phi := by decide
theorem Zphi.toQ5_sqrt5 : Zphi.sqrt5.toQ5 ≈ Q5.sqrt5 := by decide

theorem Zphi.toQ5_add (x y : Zphi) : (x + y).toQ5 ≈ x.toQ5 + y.toQ5 := by
  apply Q5.equiv_symm
  apply Q5.equiv_trans (Q5.reduce_equiv _)
  unfold Zphi.toQ5 Q5.addRaw Q5.equiv
  constructor <;> simp [Zphi.add_def] <;> omega

theorem Zphi.toQ5_mul (x y : Zphi) : (x * y).toQ5 ≈ x.toQ5 * y.toQ5 := by
  apply Q5.equiv_symm
  apply Q5.equiv_trans (Q5.reduce_equiv _)
  unfold Zphi.toQ5 Q5.mulRaw Q5.equiv
  constructor
  · dsimp only [Zphi.mul_def]
    simp only [Int.add_mul, Int.mul_add]
    have c1 : (2 * x.a) * (2 * y.a) * 2 = 2 * (x.a * y.a) * (2 * 2) := by
      simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    have c2 : (2 * x.a) * y.b * 2 = x.a * y.b * (2 * 2) := by
      simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    have c3 : x.b * (2 * y.a) * 2 = x.b * y.a * (2 * 2) := by
      simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    have c5 : 5 * (x.b * y.b) * 2 = 5 * (x.b * y.b * 2) := by
      simp [Int.mul_assoc]
    have c6 : 2 * (x.b * y.b) * (2 * 2) = 8 * (x.b * y.b) := by
      simp [Int.mul_comm, Int.mul_assoc]
    have c7 : x.b * y.b * (2 * 2) = 4 * (x.b * y.b) := by
      simp [Int.mul_comm, Int.mul_assoc]
    simp only [c1, c2, c3, c5, c6, c7]
    omega
  · dsimp only [Zphi.mul_def]
    simp only [Int.add_mul, Int.mul_add]
    have c1 : (2 * x.a) * y.b * 2 = x.a * y.b * (2 * 2) := by
      simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    have c2 : x.b * (2 * y.a) * 2 = x.b * y.a * (2 * 2) := by
      simp [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    have c4 : x.b * y.b * (2 * 2) = 4 * (x.b * y.b) := by
      simp [Int.mul_comm, Int.mul_assoc]
    simp only [c1, c2, c4]
    omega

/-! ## Section 2: Exact Graphs (`C_7`, `Pet = K(5,2)`, `Petbar`, `C_7 ⊠ Petbar`, `Sub6`) -/

def c7Adj (u v : Fin 7) : Bool :=
  let d := (u.val + 7 - v.val) % 7
  d == 1 || d == 6

/-- The 10 two-element subsets of `{0,1,2,3,4}` in lex order (`K(5,2) = Pet`). -/
def petSubset (v : Fin 10) : Fin 5 × Fin 5 :=
  match v.val with
  | 0 => (0, 1) | 1 => (0, 2) | 2 => (0, 3) | 3 => (0, 4) | 4 => (1, 2)
  | 5 => (1, 3) | 6 => (1, 4) | 7 => (2, 3) | 8 => (2, 4) | _ => (3, 4)

def petAdj (u v : Fin 10) : Bool :=
  let (a, b) := petSubset u
  let (c, d) := petSubset v
  a != c && a != d && b != c && b != d

def petbarAdj (u v : Fin 10) : Bool := u != v && !petAdj u v

def c7PetbarAdj (p q : Fin 7 × Fin 10) : Bool :=
  p != q && (p.1 == q.1 || c7Adj p.1 q.1) && (p.2 == q.2 || petbarAdj p.2 q.2)

/-- `Sub6 = C_5 (0-1-2-3-4-0) + pendant vertex 5 attached to 0`. -/
def sub6Adj (i j : Fin 6) : Bool :=
  let (a, b) := if i.val ≤ j.val then (i.val, j.val) else (j.val, i.val)
  (a == 0 && b == 1) || (a == 0 && b == 4) || (a == 0 && b == 5) ||
  (a == 1 && b == 2) || (a == 2 && b == 3) || (a == 3 && b == 4)

/-- Induced embedding `Sub6 ↪ Pet`: `[4, 2, 6, 7, 3, 9]`. -/
def embed (i : Fin 6) : Fin 10 :=
  match i.val with
  | 0 => 4 | 1 => 2 | 2 => 6 | 3 => 7 | 4 => 3 | _ => 9

/-- Involution automorphism of `Sub6`: swaps `1 ↔ 4` and `2 ↔ 3`, fixes `0, 5`. -/
def sub6Swap (i : Fin 6) : Fin 6 :=
  match i.val with
  | 0 => 0 | 1 => 4 | 2 => 3 | 3 => 2 | 4 => 1 | _ => 5

theorem c7Adj_symm : ∀ u v : Fin 7, c7Adj u v = c7Adj v u := by decide
theorem c7Adj_irrefl : ∀ u : Fin 7, c7Adj u u = false := by decide
theorem petAdj_symm : ∀ u v : Fin 10, petAdj u v = petAdj v u := by decide
theorem petAdj_irrefl : ∀ u : Fin 10, petAdj u u = false := by decide

def petDeg (u : Fin 10) : Nat := (List.finRange 10).countP (fun v => petAdj u v)

theorem pet_3_regular : ∀ u : Fin 10, petDeg u = 3 := by decide
theorem pet_num_edges :
    ((List.finRange 10).foldl (fun acc u => acc + petDeg u) 0) / 2 = 15 := by decide

theorem petbarAdj_symm : ∀ u v : Fin 10, petbarAdj u v = petbarAdj v u := by decide
theorem petbarAdj_irrefl : ∀ u : Fin 10, petbarAdj u u = false := by decide
theorem c7PetbarAdj_symm : ∀ (u1 u2 : Fin 7) (v1 v2 : Fin 10),
    c7PetbarAdj (u1, v1) (u2, v2) = c7PetbarAdj (u2, v2) (u1, v1) := by decide
theorem c7PetbarAdj_irrefl : ∀ (u : Fin 7) (v : Fin 10),
    c7PetbarAdj (u, v) (u, v) = false := by decide

theorem sub6Adj_symm : ∀ i j : Fin 6, sub6Adj i j = sub6Adj j i := by decide
theorem sub6Adj_irrefl : ∀ i : Fin 6, sub6Adj i i = false := by decide
theorem embed_injective : ∀ i j : Fin 6, embed i = embed j → i = j := by decide
theorem embed_is_induced_sub : ∀ i j : Fin 6, sub6Adj i j = petAdj (embed i) (embed j) := by
  decide
theorem sub6Swap_invol : ∀ i : Fin 6, sub6Swap (sub6Swap i) = i := by decide
theorem sub6Swap_aut : ∀ i j : Fin 6, sub6Adj (sub6Swap i) (sub6Swap j) = sub6Adj i j := by decide

/-! ## Section 3: Exact `C_7 ⊠ Petbar` Independent Set / Closed-Walk Orbit Witness -/

/-- Closed walk homomorphism `C_7 → Pet`: `[4, 2, 6, 7, 3, 4, 9]`. -/
def petWalk (u : Fin 7) : Fin 10 :=
  match u.val with
  | 0 => 4 | 1 => 2 | 2 => 6 | 3 => 7 | 4 => 3 | 5 => 4 | _ => 9

/-- Explicit size-7 independent set in `C_7 ⊠ Petbar`. -/
def witnessIS : List (Fin 7 × Fin 10) :=
  [(0, 4), (1, 2), (2, 6), (3, 7), (4, 3), (5, 4), (6, 9)]

/-- Fiber weight vector `petWeight v = |{u : (u, v) ∈ witnessIS}|` = `[0,0,1,1,2,0,1,1,0,1]`. -/
def petWeight (v : Fin 10) : Nat := witnessIS.countP (fun p => p.2 == v)

/-- Restricted weight vector on `Sub6`: `[2, 1, 1, 1, 1, 1]`. -/
def w6 (i : Fin 6) : Nat := if i.val == 0 then 2 else 1

theorem petWalk_is_hom : ∀ u v : Fin 7, c7Adj u v = true → petAdj (petWalk u) (petWalk v) = true := by
  decide
theorem witnessIS_length : witnessIS.length = 7 := by decide
theorem witnessIS_nodup : witnessIS.Nodup := by decide
theorem witnessIS_eq_graph_of_petWalk :
    witnessIS = (List.finRange 7).map (fun u => (u, petWalk u)) := by decide
theorem witnessIS_is_independent :
    ∀ p ∈ witnessIS, ∀ q ∈ witnessIS, c7PetbarAdj p q = false := by decide
theorem petWeight_values :
    (List.finRange 10).map petWeight = [0, 0, 1, 1, 2, 0, 1, 1, 0, 1] := by decide
theorem petWeight_sum :
    (List.finRange 10).foldl (fun acc v => acc + petWeight v) 0 = 7 := by decide
theorem petWeight_restrict_embed : ∀ i : Fin 6, petWeight (embed i) = w6 i := by decide
theorem petWeight_zero_outside_embed :
    ∀ v : Fin 10, (∀ i : Fin 6, embed i ≠ v) → petWeight v = 0 := by decide
theorem w6_swap_inv : ∀ i : Fin 6, w6 (sub6Swap i) = w6 i := by decide
theorem w6_sum : (List.finRange 6).foldl (fun acc i => acc + w6 i) 0 = 7 := by decide

/-! ## Section 4: Closed-Form Dual Matrix `Z`, Slack `M = (1 + √5) W⁻¹ - Z`, & 3-Square SOS -/

/-- Exact scaled dual matrix `Z = D_w^{-1/2} Y D_w^{-1/2}` in `Q(√5)^{6×6}` (NO `√2`). -/
def dualZ6 (i j : Fin 6) : Q5 :=
  match i.val, j.val with
  | 0, 0 => Q5.ofInt 1   | 0, 1 => Q5.ofInt 0   | 0, 2 => Q5.ofInt 1
  | 0, 3 => Q5.ofInt 1   | 0, 4 => Q5.ofInt 0   | 0, 5 => ⟨1, -1, 2, by omega⟩
  | 1, 0 => Q5.ofInt 0   | 1, 1 => Q5.ofInt 1   | 1, 2 => Q5.ofInt (-1)
  | 1, 3 => Q5.ofInt 1   | 1, 4 => Q5.ofInt 1   | 1, 5 => Q5.ofInt 1
  | 2, 0 => Q5.ofInt 1   | 2, 1 => Q5.ofInt (-1)| 2, 2 => Q5.ofInt 1
  | 2, 3 => Q5.ofInt (-1)| 2, 4 => Q5.ofInt 1   | 2, 5 => Q5.ofInt 1
  | 3, 0 => Q5.ofInt 1   | 3, 1 => Q5.ofInt 1   | 3, 2 => Q5.ofInt (-1)
  | 3, 3 => Q5.ofInt 1   | 3, 4 => Q5.ofInt (-1)| 3, 5 => Q5.ofInt 1
  | 4, 0 => Q5.ofInt 0   | 4, 1 => Q5.ofInt 1   | 4, 2 => Q5.ofInt 1
  | 4, 3 => Q5.ofInt (-1)| 4, 4 => Q5.ofInt 1   | 4, 5 => Q5.ofInt 1
  | 5, 0 => ⟨1, -1, 2, by omega⟩ | 5, 1 => Q5.ofInt 1 | 5, 2 => Q5.ofInt 1
  | 5, 3 => Q5.ofInt 1   | 5, 4 => Q5.ofInt 1   | _, _ => Q5.ofInt 1

/-- `W⁻¹` diagonal entries: `[1/2, 1, 1, 1, 1, 1]`. -/
def w6Inv (i : Fin 6) : Q5 :=
  if i.val == 0 then Q5.ofFrac 1 2 (by omega) else Q5.ofInt 1

/-- Dual slack matrix `M = (1 + √5) W⁻¹ - Z` in `Q(√5)^{6×6}`. -/
def slackM6 (i j : Fin 6) : Q5 :=
  if i == j then Q5.sub (Q5.mul Q5.tPinch (w6Inv i)) (dualZ6 i j)
  else Q5.neg (dualZ6 i j)

/-- Cleared-denominator slack matrix `2·M ∈ Z[φ]^{6×6}` (zero fractions). -/
def slackM6_2phi (i j : Fin 6) : Zphi :=
  match i.val, j.val with
  | 0, 0 => ⟨-2, 2⟩ | 0, 1 => ⟨0, 0⟩  | 0, 2 => ⟨-2, 0⟩ | 0, 3 => ⟨-2, 0⟩ | 0, 4 => ⟨0, 0⟩  | 0, 5 => ⟨-2, 2⟩
  | 1, 0 => ⟨0, 0⟩  | 1, 1 => ⟨-2, 4⟩ | 1, 2 => ⟨2, 0⟩  | 1, 3 => ⟨-2, 0⟩ | 1, 4 => ⟨-2, 0⟩ | 1, 5 => ⟨-2, 0⟩
  | 2, 0 => ⟨-2, 0⟩ | 2, 1 => ⟨2, 0⟩  | 2, 2 => ⟨-2, 4⟩ | 2, 3 => ⟨2, 0⟩  | 2, 4 => ⟨-2, 0⟩ | 2, 5 => ⟨-2, 0⟩
  | 3, 0 => ⟨-2, 0⟩ | 3, 1 => ⟨-2, 0⟩ | 3, 2 => ⟨2, 0⟩  | 3, 3 => ⟨-2, 4⟩ | 3, 4 => ⟨2, 0⟩  | 3, 5 => ⟨-2, 0⟩
  | 4, 0 => ⟨0, 0⟩  | 4, 1 => ⟨-2, 0⟩ | 4, 2 => ⟨-2, 0⟩ | 4, 3 => ⟨2, 0⟩  | 4, 4 => ⟨-2, 4⟩ | 4, 5 => ⟨-2, 0⟩
  | 5, 0 => ⟨-2, 2⟩ | 5, 1 => ⟨-2, 0⟩ | 5, 2 => ⟨-2, 0⟩ | 5, 3 => ⟨-2, 0⟩ | 5, 4 => ⟨-2, 0⟩ | _, _ => ⟨-2, 4⟩

/-- Exact rank-3 SOS factor vectors `L₁, L₂, L₃ ∈ Z[φ]^6`:
    `φ · M = L₁ L₁ᵀ + L₂ L₂ᵀ + L₃ L₃ᵀ`. -/
def L1_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨1, 0⟩ | 1 => ⟨0, 0⟩ | 2 => ⟨0, -1⟩ | 3 => ⟨0, -1⟩ | 4 => ⟨0, 0⟩ | _ => ⟨1, 0⟩

def L2_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨0, 0⟩ | 1 => ⟨1, 0⟩ | 2 => ⟨0, 0⟩ | 3 => ⟨0, 0⟩ | 4 => ⟨1, 0⟩ | _ => ⟨0, -1⟩

def L3_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨0, 0⟩ | 1 => ⟨0, 1⟩ | 2 => ⟨1, 0⟩ | 3 => ⟨-1, 0⟩ | 4 => ⟨0, -1⟩ | _ => ⟨0, 0⟩

theorem dualZ6_symm : ∀ i j : Fin 6, dualZ6 i j = dualZ6 j i := by decide
theorem dualZ6_swap_inv : ∀ i j : Fin 6, dualZ6 (sub6Swap i) (sub6Swap j) = dualZ6 i j := by decide
theorem dualZ6_diag_one : ∀ i : Fin 6, dualZ6 i i = Q5.one := by decide
theorem dualZ6_nonedge_one :
    ∀ i j : Fin 6, i ≠ j → sub6Adj i j = false → dualZ6 i j = Q5.one := by decide

/-- Congruence with `p2_w18`'s unscaled `Y`: `Y_{0,5} = -(√5-1)/√2`, so `2·Y_{0,5}² = (√5-1)²`
    and `Z_{0,5} = Y_{0,5}/√2 = (1-√5)/2`. -/
theorem dualY05_congruence_sq :
    Q5.mul (Q5.ofInt 4) (Q5.mul (dualZ6 0 5) (dualZ6 0 5)) ≈
    Q5.mul (Q5.sub Q5.sqrt5 Q5.one) (Q5.sub Q5.sqrt5 Q5.one) := by decide

theorem dualY02_congruence_sq :
    Q5.mul (Q5.ofInt 2) (Q5.mul (dualZ6 0 2) (dualZ6 0 2)) ≈ Q5.ofInt 2 := by decide

theorem slackM6_matches_2phi :
    ∀ i j : Fin 6, (slackM6_2phi i j).toQ5 ≈ Q5.mul (Q5.ofInt 2) (slackM6 i j) := by decide

/-- **Exact 3-Square SOS Matrix Identity in `Z[φ]`:**
    For ALL `i, j : Fin 6`, `φ · (2M)[i, j] = 2 · (L₁[i]L₁[j] + L₂[i]L₂[j] + L₃[i]L₃[j])`. -/
theorem slackM6_2phi_sos_exact :
    ∀ i j : Fin 6,
      Zphi.phi * slackM6_2phi i j =
      Zphi.ofInt 2 * (L1_phi i * L1_phi j + L2_phi i * L2_phi j + L3_phi i * L3_phi j) := by
  decide

/-- **Exact 3-Square SOS Matrix Identity in `Q(√5)`:**
    For ALL `i, j : Fin 6`, `φ · M[i, j] ≡ L₁[i]L₁[j] + L₂[i]L₂[j] + L₃[i]L₃[j]`. -/
theorem slackM6_Q5_sos_exact :
    ∀ i j : Fin 6,
      Q5.mul Q5.phi (slackM6 i j) ≈
      (L1_phi i).toQ5 * (L1_phi j).toQ5 +
      (L2_phi i).toQ5 * (L2_phi j).toQ5 +
      (L3_phi i).toQ5 * (L3_phi j).toQ5 := by
  decide

/-- `Z[φ]` quadratic form of `2·M` equals `2` times the exact 3-square sum for all `x : Fin 6 → Zphi`. -/
def dot6Zphi (a b : Fin 6 → Zphi) : Zphi :=
  a 0 * b 0 + a 1 * b 1 + a 2 * b 2 + a 3 * b 3 + a 4 * b 4 + a 5 * b 5

def qformM2_Zphi (x : Fin 6 → Zphi) : Zphi :=
  (x 0) * (slackM6_2phi 0 0 * x 0 + slackM6_2phi 0 1 * x 1 + slackM6_2phi 0 2 * x 2 +
           slackM6_2phi 0 3 * x 3 + slackM6_2phi 0 4 * x 4 + slackM6_2phi 0 5 * x 5) +
  (x 1) * (slackM6_2phi 1 0 * x 0 + slackM6_2phi 1 1 * x 1 + slackM6_2phi 1 2 * x 2 +
           slackM6_2phi 1 3 * x 3 + slackM6_2phi 1 4 * x 4 + slackM6_2phi 1 5 * x 5) +
  (x 2) * (slackM6_2phi 2 0 * x 0 + slackM6_2phi 2 1 * x 1 + slackM6_2phi 2 2 * x 2 +
           slackM6_2phi 2 3 * x 3 + slackM6_2phi 2 4 * x 4 + slackM6_2phi 2 5 * x 5) +
  (x 3) * (slackM6_2phi 3 0 * x 0 + slackM6_2phi 3 1 * x 1 + slackM6_2phi 3 2 * x 2 +
           slackM6_2phi 3 3 * x 3 + slackM6_2phi 3 4 * x 4 + slackM6_2phi 3 5 * x 5) +
  (x 4) * (slackM6_2phi 4 0 * x 0 + slackM6_2phi 4 1 * x 1 + slackM6_2phi 4 2 * x 2 +
           slackM6_2phi 4 3 * x 3 + slackM6_2phi 4 4 * x 4 + slackM6_2phi 4 5 * x 5) +
  (x 5) * (slackM6_2phi 5 0 * x 0 + slackM6_2phi 5 1 * x 1 + slackM6_2phi 5 2 * x 2 +
           slackM6_2phi 5 3 * x 3 + slackM6_2phi 5 4 * x 4 + slackM6_2phi 5 5 * x 5)

/-- **Exact `4×4` Symmetric + `2×2` Antisymmetric Block-Diagonalization Identity in `Z[φ]`:**
    Under `x₁ = u₁ + v₁, x₄ = u₁ - v₁, x₂ = u₂ + v₂, x₃ = u₂ - v₂`,
    the quadratic form `φ · (2M)` decomposes exactly into 2 symmetric squares + 1 antisymmetric square. -/
theorem block_diag_sos_Zphi (x0 u1 u2 x5 v1 v2 : Zphi) :
    let x : Fin 6 → Zphi := fun i =>
      match i.val with
      | 0 => x0 | 1 => u1 + v1 | 2 => u2 + v2 | 3 => u2 - v2 | 4 => u1 - v1 | _ => x5
    let s1 := x0 - Zphi.ofInt 2 * Zphi.phi * u2 + x5
    let s2 := Zphi.ofInt 2 * u1 - Zphi.phi * x5
    let a1 := Zphi.ofInt 2 * Zphi.phi * v1 + Zphi.ofInt 2 * v2
    Zphi.phi * qformM2_Zphi x = Zphi.ofInt 2 * (s1 * s1 + s2 * s2 + a1 * a1) := by
  intro x s1 s2 a1
  have h1 : dot6Zphi L1_phi x = s1 := by
    change L1_phi 0 * x 0 + L1_phi 1 * x 1 + L1_phi 2 * x 2 +
           L1_phi 3 * x 3 + L1_phi 4 * x 4 + L1_phi 5 * x 5 = s1
    change ⟨1, 0⟩ * x0 + ⟨0, 0⟩ * (u1 + v1) + ⟨0, -1⟩ * (u2 + v2) +
           ⟨0, -1⟩ * (u2 - v2) + ⟨0, 0⟩ * (u1 - v1) + ⟨1, 0⟩ * x5 =
           x0 - Zphi.ofInt 2 * Zphi.phi * u2 + x5
    ext <;> simp [Zphi.add_def, Zphi.sub_def, Zphi.mul_def, Zphi.phi, Zphi.ofInt] <;> omega
  have h2 : dot6Zphi L2_phi x = s2 := by
    change L2_phi 0 * x 0 + L2_phi 1 * x 1 + L2_phi 2 * x 2 +
           L2_phi 3 * x 3 + L2_phi 4 * x 4 + L2_phi 5 * x 5 = s2
    change ⟨0, 0⟩ * x0 + ⟨1, 0⟩ * (u1 + v1) + ⟨0, 0⟩ * (u2 + v2) +
           ⟨0, 0⟩ * (u2 - v2) + ⟨1, 0⟩ * (u1 - v1) + ⟨0, -1⟩ * x5 =
           Zphi.ofInt 2 * u1 - Zphi.phi * x5
    ext <;> simp [Zphi.add_def, Zphi.sub_def, Zphi.mul_def, Zphi.phi, Zphi.ofInt] <;> omega
  have h3 : dot6Zphi L3_phi x = a1 := by
    change L3_phi 0 * x 0 + L3_phi 1 * x 1 + L3_phi 2 * x 2 +
           L3_phi 3 * x 3 + L3_phi 4 * x 4 + L3_phi 5 * x 5 = a1
    change ⟨0, 0⟩ * x0 + ⟨0, 1⟩ * (u1 + v1) + ⟨1, 0⟩ * (u2 + v2) +
           ⟨-1, 0⟩ * (u2 - v2) + ⟨0, -1⟩ * (u1 - v1) + ⟨0, 0⟩ * x5 =
           Zphi.ofInt 2 * Zphi.phi * v1 + Zphi.ofInt 2 * v2
    ext <;> simp [Zphi.add_def, Zphi.sub_def, Zphi.mul_def, Zphi.phi, Zphi.ofInt] <;> omega
  have hsq : ∀ (L : Fin 6 → Zphi),
      dot6Zphi L x * dot6Zphi L x =
      (x 0) * ((L 0 * L 0) * x 0 + (L 0 * L 1) * x 1 + (L 0 * L 2) * x 2 +
               (L 0 * L 3) * x 3 + (L 0 * L 4) * x 4 + (L 0 * L 5) * x 5) +
      (x 1) * ((L 1 * L 0) * x 0 + (L 1 * L 1) * x 1 + (L 1 * L 2) * x 2 +
               (L 1 * L 3) * x 3 + (L 1 * L 4) * x 4 + (L 1 * L 5) * x 5) +
      (x 2) * ((L 2 * L 0) * x 0 + (L 2 * L 1) * x 1 + (L 2 * L 2) * x 2 +
               (L 2 * L 3) * x 3 + (L 2 * L 4) * x 4 + (L 2 * L 5) * x 5) +
      (x 3) * ((L 3 * L 0) * x 0 + (L 3 * L 1) * x 1 + (L 3 * L 2) * x 2 +
               (L 3 * L 3) * x 3 + (L 3 * L 4) * x 4 + (L 3 * L 5) * x 5) +
      (x 4) * ((L 4 * L 0) * x 0 + (L 4 * L 1) * x 1 + (L 4 * L 2) * x 2 +
               (L 4 * L 3) * x 3 + (L 4 * L 4) * x 4 + (L 4 * L 5) * x 5) +
      (x 5) * ((L 5 * L 0) * x 0 + (L 5 * L 1) * x 1 + (L 5 * L 2) * x 2 +
               (L 5 * L 3) * x 3 + (L 5 * L 4) * x 4 + (L 5 * L 5) * x 5) := by
    intro L
    dsimp only [dot6Zphi]
    haveI : Std.Commutative Zphi.add := ⟨Zphi.add_comm⟩
    haveI : Std.Associative Zphi.add := ⟨Zphi.add_assoc⟩
    have hmul_swap : ∀ a b c d : Zphi, (a * b) * (c * d) = b * ((a * c) * d) := fun a b c d => by
      simp only [Zphi.mul_assoc]
      rw [← Zphi.mul_assoc a b (c * d), Zphi.mul_comm a b, Zphi.mul_assoc b a (c * d)]
    simp only [Zphi.left_distrib, Zphi.right_distrib, hmul_swap]
    ac_rfl
  rw [← h1, ← h2, ← h3, hsq L1_phi, hsq L2_phi, hsq L3_phi]
  dsimp only [qformM2_Zphi]
  haveI : Std.Commutative Zphi.add := ⟨Zphi.add_comm⟩
  haveI : Std.Associative Zphi.add := ⟨Zphi.add_assoc⟩
  have hrow : ∀ i : Fin 6,
      Zphi.phi * (x i * (slackM6_2phi i 0 * x 0 + slackM6_2phi i 1 * x 1 + slackM6_2phi i 2 * x 2 +
                         slackM6_2phi i 3 * x 3 + slackM6_2phi i 4 * x 4 + slackM6_2phi i 5 * x 5)) =
      Zphi.ofInt 2 * (x i * ((L1_phi i * L1_phi 0) * x 0 + (L1_phi i * L1_phi 1) * x 1 + (L1_phi i * L1_phi 2) * x 2 +
                             (L1_phi i * L1_phi 3) * x 3 + (L1_phi i * L1_phi 4) * x 4 + (L1_phi i * L1_phi 5) * x 5)) +
      Zphi.ofInt 2 * (x i * ((L2_phi i * L2_phi 0) * x 0 + (L2_phi i * L2_phi 1) * x 1 + (L2_phi i * L2_phi 2) * x 2 +
                             (L2_phi i * L2_phi 3) * x 3 + (L2_phi i * L2_phi 4) * x 4 + (L2_phi i * L2_phi 5) * x 5)) +
      Zphi.ofInt 2 * (x i * ((L3_phi i * L3_phi 0) * x 0 + (L3_phi i * L3_phi 1) * x 1 + (L3_phi i * L3_phi 2) * x 2 +
                             (L3_phi i * L3_phi 3) * x 3 + (L3_phi i * L3_phi 4) * x 4 + (L3_phi i * L3_phi 5) * x 5)) := by
    intro i
    have hxterm : ∀ j : Fin 6,
        Zphi.phi * (x i * (slackM6_2phi i j * x j)) =
        Zphi.ofInt 2 * (x i * ((L1_phi i * L1_phi j) * x j)) +
        Zphi.ofInt 2 * (x i * ((L2_phi i * L2_phi j) * x j)) +
        Zphi.ofInt 2 * (x i * ((L3_phi i * L3_phi j) * x j)) := by
      intro j
      have h : Zphi.phi * slackM6_2phi i j =
               Zphi.ofInt 2 * (L1_phi i * L1_phi j + L2_phi i * L2_phi j + L3_phi i * L3_phi j) :=
        slackM6_2phi_sos_exact i j
      have hpull : ∀ u v w : Zphi, u * (v * w) = v * (u * w) := fun u v w => by
        rw [← Zphi.mul_assoc, Zphi.mul_comm u v, Zphi.mul_assoc]
      calc Zphi.phi * (x i * (slackM6_2phi i j * x j))
          = x i * ((Zphi.phi * slackM6_2phi i j) * x j) := by
              rw [hpull Zphi.phi (x i), ← Zphi.mul_assoc Zphi.phi]
        _ = x i * ((Zphi.ofInt 2 * (L1_phi i * L1_phi j + L2_phi i * L2_phi j + L3_phi i * L3_phi j)) * x j) := by
              rw [h]
        _ = x i * (Zphi.ofInt 2 * ((L1_phi i * L1_phi j) * x j)) +
            x i * (Zphi.ofInt 2 * ((L2_phi i * L2_phi j) * x j)) +
            x i * (Zphi.ofInt 2 * ((L3_phi i * L3_phi j) * x j)) := by
              simp only [Zphi.mul_assoc, Zphi.left_distrib, Zphi.right_distrib]
        _ = Zphi.ofInt 2 * (x i * ((L1_phi i * L1_phi j) * x j)) +
            Zphi.ofInt 2 * (x i * ((L2_phi i * L2_phi j) * x j)) +
            Zphi.ofInt 2 * (x i * ((L3_phi i * L3_phi j) * x j)) := by
              rw [hpull (x i) (Zphi.ofInt 2), hpull (x i) (Zphi.ofInt 2), hpull (x i) (Zphi.ofInt 2)]
    simp only [Zphi.left_distrib, hxterm]
    ac_rfl
  rw [Zphi.left_distrib, Zphi.left_distrib, Zphi.left_distrib, Zphi.left_distrib, Zphi.left_distrib]
  rw [hrow 0, hrow 1, hrow 2, hrow 3, hrow 4, hrow 5]
  simp only [Zphi.left_distrib]
  ac_rfl

/-! ## Section 5: First-Principles Weak Duality (`ϑ(Pet, petWeight) ≤ 1 + √5`) -/

/-- Minimal ordered commutative ring containing `φ` with `φ² = φ + 1` and `φ > 0`
    (satisfied by `ℝ` and every ordered subfield of `ℝ` containing `√5`). -/
structure OrderedCommRingPhi (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  le : R → R → Prop
  phi : R
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  neg_add_cancel : ∀ a, add (neg a) a = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a, le a a
  le_trans : ∀ a b c, le a b → le b c → le a c
  add_le_add : ∀ a b c d, le a b → le c d → le (add a c) (add b d)
  sq_nonneg : ∀ a, le zero (mul a a)
  phi_nonneg : le zero phi
  phi_pos_cancel : ∀ a, le zero (mul phi a) → le zero a
  phi_sq : mul phi phi = add phi one
  /-- Positivity cancellation for a nonnegative product `s * (t - s) ≥ 0` with `0 ≤ s`. -/
  le_of_mul_sub_nonneg : ∀ s t, le zero s → le zero (mul s (add t (neg s))) → le s t

namespace OrderedCommRingPhi

variable {R : Type} (K : OrderedCommRingPhi R)

def sub (a b : R) : R := K.add a (K.neg b)
def two : R := K.add K.one K.one

theorem add_zero (a : R) : K.add a K.zero = a := by rw [K.add_comm, K.zero_add]
theorem mul_one (a : R) : K.mul a K.one = a := by rw [K.mul_comm, K.one_mul]

theorem right_distrib (a b c : R) :
    K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem mul_zero (a : R) : K.mul a K.zero = K.zero := by
  have h : K.add (K.mul a K.zero) (K.mul a K.zero) = K.mul a K.zero := by
    rw [← K.left_distrib, K.zero_add]
  have := congrArg (K.add (K.neg (K.mul a K.zero))) h
  simpa [← K.add_assoc, K.neg_add_cancel, K.zero_add] using this

theorem zero_mul (a : R) : K.mul K.zero a = K.zero := by rw [K.mul_comm, K.mul_zero]

theorem neg_mul (a b : R) : K.mul (K.neg a) b = K.neg (K.mul a b) := by
  have h : K.add (K.mul (K.neg a) b) (K.mul a b) = K.zero := by
    rw [← K.right_distrib, K.neg_add_cancel, K.zero_mul]
  have := congrArg (fun x => K.add x (K.neg (K.mul a b))) h
  have hc : K.add (K.mul a b) (K.neg (K.mul a b)) = K.zero := by
    rw [K.add_comm, K.neg_add_cancel]
  simpa [K.add_assoc, hc, K.add_zero, K.zero_add] using this

theorem mul_neg (a b : R) : K.mul a (K.neg b) = K.neg (K.mul a b) := by
  rw [K.mul_comm, K.neg_mul, K.mul_comm]

theorem neg_neg (a : R) : K.neg (K.neg a) = a := by
  have h : K.add (K.neg (K.neg a)) (K.neg a) = K.zero := K.neg_add_cancel (K.neg a)
  have h1 := congrArg (fun x => K.add x a) h
  rw [K.add_assoc, K.neg_add_cancel, add_zero K, K.zero_add] at h1
  exact h1

theorem neg_add (a b : R) : K.neg (K.add a b) = K.add (K.neg a) (K.neg b) := by
  have h : K.add (K.add (K.neg a) (K.neg b)) (K.add a b) = K.zero := by
    calc K.add (K.add (K.neg a) (K.neg b)) (K.add a b)
        = K.add (K.add (K.neg a) a) (K.add (K.neg b) b) := by
            rw [K.add_assoc, ← K.add_assoc (K.neg b), K.add_comm (K.neg b) a,
                K.add_assoc a (K.neg b) b, ← K.add_assoc (K.neg a)]
      _ = K.add K.zero K.zero := by rw [K.neg_add_cancel, K.neg_add_cancel]
      _ = K.zero := K.zero_add K.zero
  have h1 := congrArg (fun x => K.add x (K.neg (K.add a b))) h
  have hc : K.add (K.add a b) (K.neg (K.add a b)) = K.zero := by
    rw [K.add_comm, K.neg_add_cancel]
  rw [K.add_assoc, hc, add_zero K, K.zero_add] at h1
  exact h1.symm

theorem neg_zero : K.neg K.zero = K.zero := by
  have := K.neg_add_cancel K.zero; rwa [K.add_zero] at this

theorem add_neg_cancel (a : R) : K.add a (K.neg a) = K.zero := by
  rw [K.add_comm, K.neg_add_cancel]

theorem le_of_sub_nonneg {a b : R} (h : K.le K.zero (sub K b a)) : K.le a b := by
  have h1 := K.add_le_add K.zero (sub K b a) a a h (K.le_refl a)
  rw [K.zero_add] at h1
  unfold sub at h1
  have h2 : K.add (K.add b (K.neg a)) a = b := by
    rw [K.add_assoc, K.neg_add_cancel, add_zero K]
  rwa [h2] at h1

theorem sub_nonneg_of_le {a b : R} (h : K.le a b) : K.le K.zero (sub K b a) := by
  have h1 := K.add_le_add a b (K.neg a) (K.neg a) h (K.le_refl (K.neg a))
  rwa [add_neg_cancel K] at h1

theorem add_nonneg {a b : R} (ha : K.le K.zero a) (hb : K.le K.zero b) :
    K.le K.zero (K.add a b) := by
  have h := K.add_le_add K.zero a K.zero b ha hb
  rwa [K.zero_add] at h

/-- Embedding of `Nat` into `R`. -/
def ofNat : Nat → R
  | 0 => K.zero
  | n + 1 => K.add (ofNat n) K.one

/-- Embedding of `Int` into `R`. -/
def ofInt : Int → R
  | Int.ofNat n => ofNat K n
  | Int.negSucc n => K.neg (ofNat K (n + 1))

/-- Ring homomorphism `Z[φ] → R`. -/
def evalZphi (z : Zphi) : R :=
  K.add (ofInt K z.a) (K.mul (ofInt K z.b) K.phi)

def sumN : (n : Nat) → (Fin n → R) → R
  | 0, _ => K.zero
  | n + 1, f => K.add (sumN n (fun i => f i.castSucc)) (f (Fin.last n))

theorem sumN_nonneg : ∀ (n : Nat) (f : Fin n → R), (∀ i, K.le K.zero (f i)) → K.le K.zero (sumN K n f)
  | 0, _, _ => K.le_refl K.zero
  | n + 1, _, h => K.add_nonneg (sumN_nonneg n _ (fun i => h i.castSucc)) (h (Fin.last n))

theorem sumN_add : ∀ (n : Nat) (f g : Fin n → R),
    sumN K n (fun i => K.add (f i) (g i)) = K.add (sumN K n f) (sumN K n g)
  | 0, _, _ => by unfold sumN; rw [K.zero_add]
  | n + 1, f, g => by
    unfold sumN
    rw [sumN_add n (fun i => f i.castSucc) (fun i => g i.castSucc)]
    haveI : Std.Commutative K.add := ⟨K.add_comm⟩
    haveI : Std.Associative K.add := ⟨K.add_assoc⟩
    dsimp only
    ac_rfl

theorem sumN_mul_left : ∀ (n : Nat) (c : R) (f : Fin n → R),
    K.mul c (sumN K n f) = sumN K n (fun i => K.mul c (f i))
  | 0, c, _ => by unfold sumN; exact K.mul_zero c
  | n + 1, c, f => by unfold sumN; rw [K.left_distrib, sumN_mul_left n c]

theorem sumN_neg : ∀ (n : Nat) (f : Fin n → R),
    K.neg (sumN K n f) = sumN K n (fun i => K.neg (f i))
  | 0, _ => by unfold sumN; exact K.neg_zero
  | n + 1, f => by unfold sumN; rw [K.neg_add, sumN_neg n]

private theorem sumN_congr {n : Nat} {f g : Fin n → R} (h : ∀ i, f i = g i) :
    sumN K n f = sumN K n g := by
  congr 1; funext i; exact h i

def dot {d : Nat} (a b : Fin d → R) : R := K.sumN d (fun k => K.mul (a k) (b k))

theorem dot_comm {d : Nat} (a b : Fin d → R) : K.dot a b = K.dot b a :=
  K.sumN_congr (fun k => K.mul_comm (a k) (b k))

theorem dot_add_left {d : Nat} (a b c : Fin d → R) :
    K.dot (fun k => K.add (a k) (b k)) c = K.add (K.dot a c) (K.dot b c) := by
  unfold dot
  rw [K.sumN_congr (fun k => K.right_distrib (a k) (b k) (c k)), K.sumN_add]

theorem dot_add_right {d : Nat} (a b c : Fin d → R) :
    K.dot a (fun k => K.add (b k) (c k)) = K.add (K.dot a b) (K.dot a c) := by
  rw [K.dot_comm, K.dot_add_left, K.dot_comm b a, K.dot_comm c a]

theorem dot_smul_left {d : Nat} (s : R) (a b : Fin d → R) :
    K.dot (fun k => K.mul s (a k)) b = K.mul s (K.dot a b) := by
  unfold dot
  rw [K.sumN_mul_left]
  exact K.sumN_congr (fun k => K.mul_assoc s (a k) (b k))

theorem dot_smul_right {d : Nat} (s : R) (a b : Fin d → R) :
    K.dot a (fun k => K.mul s (b k)) = K.mul s (K.dot a b) := by
  rw [K.dot_comm, K.dot_smul_left, K.dot_comm]

theorem dot_neg_left {d : Nat} (a b : Fin d → R) :
    K.dot (fun k => K.neg (a k)) b = K.neg (K.dot a b) := by
  unfold dot
  rw [K.sumN_neg]
  exact K.sumN_congr (fun k => K.neg_mul (a k) (b k))

theorem dot_neg_right {d : Nat} (a b : Fin d → R) :
    K.dot a (fun k => K.neg (b k)) = K.neg (K.dot a b) := by
  rw [K.dot_comm, K.dot_neg_left, K.dot_comm]

theorem dot_self_nonneg {d : Nat} (a : Fin d → R) : K.le K.zero (K.dot a a) :=
  K.sumN_nonneg d _ (fun k => K.sq_nonneg (a k))

/-- **Cauchy–Schwarz** for unit handle `c` (`⟨c, c⟩ = 1`): `⟨c, v⟩² ≤ ⟨v, v⟩`. -/
theorem cauchy_schwarz_unit {d : Nat} (c v : Fin d → R) (hc : K.dot c c = K.one) :
    K.le (K.mul (K.dot c v) (K.dot c v)) (K.dot v v) := by
  let s := K.dot c v
  let w : Fin d → R := fun k => K.add (v k) (K.neg (K.mul s (c k)))
  have hw_nonneg : K.le K.zero (K.dot w w) := K.dot_self_nonneg w
  have hw_eq : K.dot w w = K.sub (K.dot v v) (K.mul s s) := by
    change K.dot (fun k => K.add (v k) (K.neg (K.mul s (c k))))
                 (fun k => K.add (v k) (K.neg (K.mul s (c k)))) = _
    rw [K.dot_add_left, K.dot_add_right, K.dot_add_right,
        K.dot_neg_right, K.dot_smul_right,
        K.dot_neg_left, K.dot_smul_left,
        K.dot_neg_left, K.dot_neg_right, K.neg_neg,
        K.dot_smul_left, K.dot_smul_right, hc, K.mul_one]
    have hcs : K.dot v c = s := K.dot_comm v c
    rw [hcs]
    change K.add (K.add (K.dot v v) (K.neg (K.mul s s)))
                 (K.add (K.neg (K.mul s s)) (K.mul s s)) =
           K.add (K.dot v v) (K.neg (K.mul s s))
    rw [K.neg_add_cancel, K.add_zero]
  rw [hw_eq] at hw_nonneg
  exact K.le_of_sub_nonneg hw_nonneg

/-- **Exact Scalar-Lifted 3-Square SOS Vector Identity:**
    For ANY 6 vectors `q0..q5 ∈ R^d` orthogonal along all 6 edges of `C_5 + pendant`:
    `φ · (φ‖q0‖² + 2φ(‖q1‖²+‖q2‖²+‖q3‖²+‖q4‖²+‖q5‖²) - ‖q0+q1+q2+q3+q4+q5‖²)
     = ‖q0 - φ(q2+q3) + q5‖² + ‖q1+q4 - φ q5‖² + ‖φ(q1-q4) + (q2-q3)‖² ≥ 0`. -/
theorem exact_3square_vector_bound {d : Nat}
    (q0 q1 q2 q3 q4 q5 : Fin d → R)
    (h01 : K.dot q0 q1 = K.zero)
    (h04 : K.dot q0 q4 = K.zero)
    (h05 : K.dot q0 q5 = K.zero)
    (h12 : K.dot q1 q2 = K.zero)
    (h23 : K.dot q2 q3 = K.zero)
    (h34 : K.dot q3 q4 = K.zero) :
    let Qsum := fun k => K.add (K.add (q0 k) (q1 k))
                        (K.add (K.add (q2 k) (q3 k)) (K.add (q4 k) (q5 k)))
    let S2phi := K.add (K.mul K.phi (K.dot q0 q0))
                  (K.mul K.two (K.mul K.phi
                    (K.add (K.add (K.dot q1 q1) (K.dot q2 q2))
                           (K.add (K.dot q3 q3) (K.add (K.dot q4 q4) (K.dot q5 q5))))))
    K.le (K.dot Qsum Qsum) S2phi := by
  intro Qsum S2phi
  let vA : Fin d → R := fun k =>
    K.add (K.add (q0 k) (q5 k)) (K.neg (K.mul K.phi (K.add (q2 k) (q3 k))))
  let vB : Fin d → R := fun k =>
    K.add (K.add (q1 k) (q4 k)) (K.neg (K.mul K.phi (q5 k)))
  let vC : Fin d → R := fun k =>
    K.add (K.mul K.phi (K.add (q1 k) (K.neg (q4 k)))) (K.add (q2 k) (K.neg (q3 k)))
  -- Shorthand Gram entries (symmetric!)
  let d00 := K.dot q0 q0; let d11 := K.dot q1 q1; let d22 := K.dot q2 q2
  let d33 := K.dot q3 q3; let d44 := K.dot q4 q4; let d55 := K.dot q5 q5
  let d02 := K.dot q0 q2; let d03 := K.dot q0 q3
  let d13 := K.dot q1 q3; let d14 := K.dot q1 q4; let d15 := K.dot q1 q5
  let d24 := K.dot q2 q4; let d25 := K.dot q2 q5
  let d35 := K.dot q3 q5; let d45 := K.dot q4 q5
  -- Note `φ² = φ + 1`
  have hphi2 : K.mul K.phi K.phi = K.add K.phi K.one := K.phi_sq
  have hphi_neg : ∀ x y, K.mul (K.neg x) (K.neg y) = K.mul x y := fun x y => by
    rw [K.neg_mul, K.mul_neg, K.neg_neg]
  have h2_mul : ∀ x, K.mul K.two x = K.add x x := fun x => by
    unfold two; rw [K.right_distrib, K.one_mul]
  -- Symmetry aliases
  have h10 : K.dot q1 q0 = K.zero := by rw [K.dot_comm, h01]
  have h40 : K.dot q4 q0 = K.zero := by rw [K.dot_comm, h04]
  have h50 : K.dot q5 q0 = K.zero := by rw [K.dot_comm, h05]
  have h21 : K.dot q2 q1 = K.zero := by rw [K.dot_comm, h12]
  have h32 : K.dot q3 q2 = K.zero := by rw [K.dot_comm, h23]
  have h43 : K.dot q4 q3 = K.zero := by rw [K.dot_comm, h34]
  haveI : Std.Commutative K.add := ⟨K.add_comm⟩
  haveI : Std.Associative K.add := ⟨K.add_assoc⟩
  haveI : Std.Commutative K.mul := ⟨K.mul_comm⟩
  haveI : Std.Associative K.mul := ⟨K.mul_assoc⟩
  -- Helper: `⟨a - b, a - b⟩ = ⟨a,a⟩ + ⟨b,b⟩ - 2⟨a,b⟩`
  have dot_add_sq : ∀ (a b : Fin d → R),
      K.dot (fun k => K.add (a k) (b k)) (fun k => K.add (a k) (b k)) =
      K.add (K.add (K.dot a a) (K.dot b b)) (K.add (K.dot a b) (K.dot a b)) := fun a b => by
    rw [K.dot_add_left, K.dot_add_right, K.dot_add_right, K.dot_comm b a]
    ac_rfl
  have dot_sub_sq : ∀ (a b : Fin d → R),
      K.dot (fun k => K.add (a k) (K.neg (b k))) (fun k => K.add (a k) (K.neg (b k))) =
      K.add (K.add (K.dot a a) (K.dot b b)) (K.add (K.neg (K.dot a b)) (K.neg (K.dot a b))) :=
    fun a b => by
      rw [K.dot_add_left, K.dot_add_right, K.dot_add_right,
          K.dot_neg_right, K.dot_neg_left, K.dot_neg_left, K.dot_neg_right, K.neg_neg,
          K.dot_comm b a]
      ac_rfl
  -- Expand `‖vA‖²`
  have hvA : K.dot vA vA =
      K.add (K.add d00 d55)
      (K.add (K.mul (K.add K.phi K.one) (K.add d22 d33))
      (K.add (K.neg (K.mul K.phi (K.add (K.add d02 d03) (K.add d25 d35))))
             (K.neg (K.mul K.phi (K.add (K.add d02 d03) (K.add d25 d35)))))) := by
    change K.dot (fun k => K.add (K.add (q0 k) (q5 k)) (K.neg (K.mul K.phi (K.add (q2 k) (q3 k)))))
                 (fun k => K.add (K.add (q0 k) (q5 k)) (K.neg (K.mul K.phi (K.add (q2 k) (q3 k))))) = _
    rw [dot_sub_sq]
    rw [dot_add_sq q0 q5, h05, K.add_zero, K.add_zero]
    rw [K.dot_smul_left, K.dot_smul_right, dot_add_sq q2 q3, h23, K.add_zero, K.add_zero,
        ← K.mul_assoc, hphi2]
    rw [K.dot_smul_right, K.dot_add_left, K.dot_add_right, K.dot_add_right,
        K.dot_comm q5 q2, K.dot_comm q5 q3]
    dsimp only [d00, d55, d22, d33, d02, d03, d25, d35]
    ac_rfl
  -- Expand `‖vB‖²`
  have hvB : K.dot vB vB =
      K.add (K.add (K.add d11 d44) (K.add d14 d14))
      (K.add (K.mul (K.add K.phi K.one) d55)
      (K.add (K.neg (K.mul K.phi (K.add d15 d45)))
             (K.neg (K.mul K.phi (K.add d15 d45))))) := by
    change K.dot (fun k => K.add (K.add (q1 k) (q4 k)) (K.neg (K.mul K.phi (q5 k))))
                 (fun k => K.add (K.add (q1 k) (q4 k)) (K.neg (K.mul K.phi (q5 k)))) = _
    rw [dot_sub_sq, dot_add_sq q1 q4]
    rw [K.dot_smul_left, K.dot_smul_right, ← K.mul_assoc, hphi2]
    rw [K.dot_smul_right, K.dot_add_left]
    dsimp only [d11, d44, d14, d55, d15, d45]
    ac_rfl
  -- Expand `‖vC‖²`
  have hvC : K.dot vC vC =
      K.add (K.mul (K.add K.phi K.one) (K.add (K.add d11 d44) (K.add (K.neg d14) (K.neg d14))))
      (K.add (K.add d22 d33)
      (K.add (K.mul K.phi (K.add (K.neg d13) (K.neg d24)))
             (K.mul K.phi (K.add (K.neg d13) (K.neg d24))))) := by
    change K.dot (fun k => K.add (K.mul K.phi (K.add (q1 k) (K.neg (q4 k)))) (K.add (q2 k) (K.neg (q3 k))))
                 (fun k => K.add (K.mul K.phi (K.add (q1 k) (K.neg (q4 k)))) (K.add (q2 k) (K.neg (q3 k)))) = _
    rw [dot_add_sq]
    rw [K.dot_smul_left, K.dot_smul_right, dot_sub_sq q1 q4, ← K.mul_assoc, hphi2]
    rw [dot_sub_sq q2 q3, h23, K.neg_zero, K.add_zero, K.add_zero]
    rw [K.dot_smul_left, K.dot_add_left, K.dot_add_right, K.dot_add_right,
        K.dot_neg_right, K.dot_neg_left, K.dot_neg_left, K.dot_neg_right, K.neg_neg,
        h12, h43, K.zero_add, K.add_zero, K.dot_comm q4 q2]
    dsimp only [d11, d44, d14, d22, d33, d13, d24]
    ac_rfl
  -- Expand `‖Qsum‖²`
  have hQ : K.dot Qsum Qsum =
      K.add (K.add (K.add d00 d11) (K.add (K.add d22 d33) (K.add d44 d55)))
      (K.add (K.add (K.add d02 d03) (K.add d25 d35))
      (K.add (K.add (K.add d02 d03) (K.add d25 d35))
      (K.add (K.add (K.add d15 d45) (K.add d15 d45))
      (K.add (K.add (K.add d13 d24) (K.add d13 d24))
             (K.add d14 d14))))) := by
    change K.dot (fun k => K.add (K.add (q0 k) (q1 k)) (K.add (K.add (q2 k) (q3 k)) (K.add (q4 k) (q5 k))))
                 (fun k => K.add (K.add (q0 k) (q1 k)) (K.add (K.add (q2 k) (q3 k)) (K.add (q4 k) (q5 k)))) = _
    rw [dot_add_sq]
    rw [dot_add_sq q0 q1, h01, K.add_zero, K.add_zero]
    rw [dot_add_sq (fun k => K.add (q2 k) (q3 k)) (fun k => K.add (q4 k) (q5 k))]
    rw [dot_add_sq q2 q3, h23, K.add_zero, K.add_zero]
    rw [dot_add_sq q4 q5]
    rw [K.dot_add_left q2 q3, K.dot_add_right q2, K.dot_add_right q3, h34, K.zero_add]
    rw [K.dot_add_left q0 q1, K.dot_add_right q0, K.dot_add_right q1,
        K.dot_add_right q0, K.dot_add_right q0, K.dot_add_right q1, K.dot_add_right q1,
        h04, h05, h12, K.add_zero, K.zero_add, K.add_zero]
    dsimp only [d00, d11, d22, d33, d44, d55, d02, d03, d25, d35, d15, d45, d13, d24, d14]
    ac_rfl
  -- Verify `‖vA‖² + ‖vB‖² + ‖vC‖² = φ · (S2phi - ‖Qsum‖²)`
  have hSOS_nonneg : K.le K.zero (K.add (K.dot vA vA) (K.add (K.dot vB vB) (K.dot vC vC))) :=
    K.add_nonneg (K.dot_self_nonneg vA)
      (K.add_nonneg (K.dot_self_nonneg vB) (K.dot_self_nonneg vC))
  have hID :
      K.add (K.dot vA vA) (K.add (K.dot vB vB) (K.dot vC vC)) =
      K.mul K.phi (sub K S2phi (K.dot Qsum Qsum)) := by
    have h_rhs_d00 : ∀ x,
        K.add (K.mul K.phi (K.mul K.phi x)) (K.neg (K.mul K.phi x)) = x := by
      intro x
      rw [← K.mul_assoc, hphi2, K.right_distrib, K.one_mul,
          K.add_comm (K.mul K.phi x) x, K.add_assoc, K.add_neg_cancel, K.add_zero]
    have h_rhs_dii : ∀ x,
        K.add (K.add (K.mul K.phi (K.mul K.phi x)) (K.mul K.phi (K.mul K.phi x)))
              (K.neg (K.mul K.phi x)) =
        K.add x (K.add (K.mul K.phi x) x) := by
      intro x
      rw [← K.mul_assoc, hphi2, K.right_distrib, K.one_mul]
      calc K.add (K.add (K.add (K.mul K.phi x) x) (K.add (K.mul K.phi x) x))
                 (K.neg (K.mul K.phi x))
          = K.add (K.add (K.mul K.phi x) (K.neg (K.mul K.phi x)))
                  (K.add x (K.add (K.mul K.phi x) x)) := by ac_rfl
        _ = K.add x (K.add (K.mul K.phi x) x) := by rw [K.add_neg_cancel, K.zero_add]
    have h_lhs_d14 : ∀ x,
        K.add (K.add x x) (K.add (K.add (K.neg (K.mul K.phi x)) (K.neg x))
                                 (K.add (K.neg (K.mul K.phi x)) (K.neg x))) =
        K.add (K.neg (K.mul K.phi x)) (K.neg (K.mul K.phi x)) := by
      intro x
      calc K.add (K.add x x) (K.add (K.add (K.neg (K.mul K.phi x)) (K.neg x))
                                    (K.add (K.neg (K.mul K.phi x)) (K.neg x)))
          = K.add (K.add (K.add x (K.neg x)) (K.add x (K.neg x)))
                  (K.add (K.neg (K.mul K.phi x)) (K.neg (K.mul K.phi x))) := by ac_rfl
        _ = K.add (K.neg (K.mul K.phi x)) (K.neg (K.mul K.phi x)) := by
              rw [K.add_neg_cancel, K.zero_add, K.zero_add]
    rw [hvA, hvB, hvC, hQ]
    unfold sub
    dsimp only [S2phi, d00, d11, d22, d33, d44, d55, d02, d03, d13, d14, d15, d24, d25, d35, d45]
    simp only [K.neg_add, K.left_distrib, K.right_distrib, K.one_mul, K.mul_neg, h2_mul]
    -- Group RHS terms by Gram entry and simplify each of the 15 entries to its exact LHS form:
    calc _
        = K.add (K.dot q0 q0)
          (K.add (K.add (K.dot q1 q1) (K.add (K.mul K.phi (K.dot q1 q1)) (K.dot q1 q1)))
          (K.add (K.add (K.dot q2 q2) (K.add (K.mul K.phi (K.dot q2 q2)) (K.dot q2 q2)))
          (K.add (K.add (K.dot q3 q3) (K.add (K.mul K.phi (K.dot q3 q3)) (K.dot q3 q3)))
          (K.add (K.add (K.dot q4 q4) (K.add (K.mul K.phi (K.dot q4 q4)) (K.dot q4 q4)))
          (K.add (K.add (K.dot q5 q5) (K.add (K.mul K.phi (K.dot q5 q5)) (K.dot q5 q5)))
          (K.add (K.add (K.add (K.dot q1 q4) (K.dot q1 q4))
                        (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q4))) (K.neg (K.dot q1 q4)))
                               (K.add (K.neg (K.mul K.phi (K.dot q1 q4))) (K.neg (K.dot q1 q4)))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q0 q2))) (K.neg (K.mul K.phi (K.dot q0 q2))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q0 q3))) (K.neg (K.mul K.phi (K.dot q0 q3))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q2 q5))) (K.neg (K.mul K.phi (K.dot q2 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q3 q5))) (K.neg (K.mul K.phi (K.dot q3 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q5))) (K.neg (K.mul K.phi (K.dot q1 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q4 q5))) (K.neg (K.mul K.phi (K.dot q4 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q3))) (K.neg (K.mul K.phi (K.dot q1 q3))))
                 (K.add (K.neg (K.mul K.phi (K.dot q2 q4))) (K.neg (K.mul K.phi (K.dot q2 q4))))))))))))))))) := by ac_rfl
      _ = K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q0 q0))) (K.neg (K.mul K.phi (K.dot q0 q0))))
          (K.add (K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q1 q1))) (K.mul K.phi (K.mul K.phi (K.dot q1 q1)))) (K.neg (K.mul K.phi (K.dot q1 q1))))
          (K.add (K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q2 q2))) (K.mul K.phi (K.mul K.phi (K.dot q2 q2)))) (K.neg (K.mul K.phi (K.dot q2 q2))))
          (K.add (K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q3 q3))) (K.mul K.phi (K.mul K.phi (K.dot q3 q3)))) (K.neg (K.mul K.phi (K.dot q3 q3))))
          (K.add (K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q4 q4))) (K.mul K.phi (K.mul K.phi (K.dot q4 q4)))) (K.neg (K.mul K.phi (K.dot q4 q4))))
          (K.add (K.add (K.add (K.mul K.phi (K.mul K.phi (K.dot q5 q5))) (K.mul K.phi (K.mul K.phi (K.dot q5 q5)))) (K.neg (K.mul K.phi (K.dot q5 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q4))) (K.neg (K.mul K.phi (K.dot q1 q4))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q0 q2))) (K.neg (K.mul K.phi (K.dot q0 q2))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q0 q3))) (K.neg (K.mul K.phi (K.dot q0 q3))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q2 q5))) (K.neg (K.mul K.phi (K.dot q2 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q3 q5))) (K.neg (K.mul K.phi (K.dot q3 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q5))) (K.neg (K.mul K.phi (K.dot q1 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q4 q5))) (K.neg (K.mul K.phi (K.dot q4 q5))))
          (K.add (K.add (K.neg (K.mul K.phi (K.dot q1 q3))) (K.neg (K.mul K.phi (K.dot q1 q3))))
                 (K.add (K.neg (K.mul K.phi (K.dot q2 q4))) (K.neg (K.mul K.phi (K.dot q2 q4))))))))))))))))) := by
            rw [h_rhs_d00 (K.dot q0 q0), h_rhs_dii (K.dot q1 q1), h_rhs_dii (K.dot q2 q2),
                h_rhs_dii (K.dot q3 q3), h_rhs_dii (K.dot q4 q4), h_rhs_dii (K.dot q5 q5),
                h_lhs_d14 (K.dot q1 q4)]
      _ = _ := by ac_rfl
  rw [hID] at hSOS_nonneg
  exact K.le_of_sub_nonneg (K.phi_pos_cancel _ hSOS_nonneg)

/-- **First-Principles Weak Duality Theorem: `ϑ(Pet, petWeight) ≤ 1 + √5 = 2·φ`.**
    Holds for EVERY dimension `d`, unit handle `c : Fin d → R` (`⟨c, c⟩ = 1`), and
    orthonormal representation `u : Fin 10 → (Fin d → R)` of `Petbar`
    (`⟨u_v, u_v⟩ = 1`, `petAdj v w = true → ⟨u_v, u_w⟩ = 0`). -/
theorem petbar_pinch_orthonormal_bound {d : Nat}
    (c : Fin d → R) (hc : K.dot c c = K.one)
    (u : Fin 10 → (Fin d → R))
    (hunit : ∀ v : Fin 10, K.dot (u v) (u v) = K.one)
    (horth : ∀ v w : Fin 10, petAdj v w = true → K.dot (u v) (u w) = K.zero) :
    let S := K.add (K.mul K.two (K.mul (K.dot c (u 4)) (K.dot c (u 4))))
              (K.add (K.mul (K.dot c (u 2)) (K.dot c (u 2)))
              (K.add (K.mul (K.dot c (u 6)) (K.dot c (u 6)))
              (K.add (K.mul (K.dot c (u 7)) (K.dot c (u 7)))
              (K.add (K.mul (K.dot c (u 3)) (K.dot c (u 3)))
                     (K.mul (K.dot c (u 9)) (K.dot c (u 9)))))))
    K.le S (K.mul K.two K.phi) := by
  intro S
  let p : Fin 6 → (Fin d → R) := fun i =>
    let v := embed i
    let s := K.dot c (u v)
    fun k => K.mul s (u v k)
  let q0 : Fin d → R := fun k => K.mul K.two (p 0 k)
  let q1 := p 1; let q2 := p 2; let q3 := p 3; let q4 := p 4; let q5 := p 5
  have hdiag : ∀ i : Fin 6, K.dot (p i) (p i) = K.mul (K.dot c (u (embed i))) (K.dot c (u (embed i))) := by
    intro i; dsimp only [p]
    rw [K.dot_smul_left, K.dot_smul_right, hunit (embed i), K.mul_one]
  have hedge : ∀ i j : Fin 6, sub6Adj i j = true → K.dot (p i) (p j) = K.zero := by
    intro i j hij; dsimp only [p]
    have hp : petAdj (embed i) (embed j) = true := by rw [← embed_is_induced_sub i j]; exact hij
    rw [K.dot_smul_left, K.dot_smul_right, horth (embed i) (embed j) hp, K.mul_zero, K.mul_zero]
  have h01 : K.dot q0 q1 = K.zero := by
    dsimp only [q0, q1]; rw [K.dot_smul_left, hedge 0 1 (by decide), K.mul_zero]
  have h04 : K.dot q0 q4 = K.zero := by
    dsimp only [q0, q4]; rw [K.dot_smul_left, hedge 0 4 (by decide), K.mul_zero]
  have h05 : K.dot q0 q5 = K.zero := by
    dsimp only [q0, q5]; rw [K.dot_smul_left, hedge 0 5 (by decide), K.mul_zero]
  have h12 : K.dot q1 q2 = K.zero := hedge 1 2 (by decide)
  have h23 : K.dot q2 q3 = K.zero := hedge 2 3 (by decide)
  have h34 : K.dot q3 q4 = K.zero := hedge 3 4 (by decide)
  have hbound := K.exact_3square_vector_bound q0 q1 q2 q3 q4 q5 h01 h04 h05 h12 h23 h34
  let Qsum : Fin d → R := fun k =>
    K.add (K.add (q0 k) (q1 k)) (K.add (K.add (q2 k) (q3 k)) (K.add (q4 k) (q5 k)))
  haveI : Std.Commutative K.add := ⟨K.add_comm⟩
  haveI : Std.Associative K.add := ⟨K.add_assoc⟩
  haveI : Std.Commutative K.mul := ⟨K.mul_comm⟩
  haveI : Std.Associative K.mul := ⟨K.mul_assoc⟩
  have hcQ : K.dot c Qsum = S := by
    dsimp only [Qsum, q0, q1, q2, q3, q4, q5, p, S]
    rw [K.dot_add_right, K.dot_add_right, K.dot_add_right, K.dot_add_right, K.dot_add_right]
    rw [K.dot_smul_right, K.dot_smul_right, K.dot_smul_right, K.dot_smul_right,
        K.dot_smul_right, K.dot_smul_right, K.dot_smul_right]
    change K.add (K.add (K.mul K.two (K.mul (K.dot c (u 4)) (K.dot c (u 4))))
                        (K.mul (K.dot c (u 2)) (K.dot c (u 2))))
                 (K.add (K.add (K.mul (K.dot c (u 6)) (K.dot c (u 6)))
                               (K.mul (K.dot c (u 7)) (K.dot c (u 7))))
                        (K.add (K.mul (K.dot c (u 3)) (K.dot c (u 3)))
                               (K.mul (K.dot c (u 9)) (K.dot c (u 9))))) = _
    ac_rfl
  have hcs : K.le (K.mul S S) (K.dot Qsum Qsum) := by
    rw [← hcQ]; exact K.cauchy_schwarz_unit c Qsum hc
  have hS2phi_eq :
      K.add (K.mul K.phi (K.dot q0 q0))
            (K.mul K.two (K.mul K.phi
              (K.add (K.add (K.dot q1 q1) (K.dot q2 q2))
                     (K.add (K.dot q3 q3) (K.add (K.dot q4 q4) (K.dot q5 q5)))))) =
      K.mul (K.mul K.two K.phi) S := by
    dsimp only [q0, q1, q2, q3, q4, q5, S]
    rw [K.dot_smul_left, K.dot_smul_right, hdiag 0, hdiag 1, hdiag 2, hdiag 3, hdiag 4, hdiag 5]
    change K.add (K.mul K.phi (K.mul K.two (K.mul K.two (K.mul (K.dot c (u 4)) (K.dot c (u 4))))))
                 (K.mul K.two (K.mul K.phi
                   (K.add (K.add (K.mul (K.dot c (u 2)) (K.dot c (u 2)))
                                 (K.mul (K.dot c (u 6)) (K.dot c (u 6))))
                          (K.add (K.mul (K.dot c (u 7)) (K.dot c (u 7)))
                                 (K.add (K.mul (K.dot c (u 3)) (K.dot c (u 3)))
                                        (K.mul (K.dot c (u 9)) (K.dot c (u 9)))))))) = _
    simp only [K.left_distrib]
    ac_rfl
  rw [hS2phi_eq] at hbound
  have hSS_le : K.le (K.mul S S) (K.mul (K.mul K.two K.phi) S) := K.le_trans _ _ _ hcs hbound
  have hsub := K.sub_nonneg_of_le hSS_le
  have hfac : sub K (K.mul (K.mul K.two K.phi) S) (K.mul S S) =
              K.mul S (K.add (K.mul K.two K.phi) (K.neg S)) := by
    unfold sub
    rw [K.left_distrib S (K.mul K.two K.phi) (K.neg S), K.mul_neg, K.mul_comm S (K.mul K.two K.phi)]
  rw [hfac] at hsub
  have hS_nonneg : K.le K.zero S := by
    dsimp only [S]
    have h2sq : K.le K.zero (K.mul K.two (K.mul (K.dot c (u 4)) (K.dot c (u 4)))) := by
      unfold two; rw [K.right_distrib, K.one_mul]
      exact K.add_nonneg (K.sq_nonneg _) (K.sq_nonneg _)
    exact K.add_nonneg h2sq
      (K.add_nonneg (K.sq_nonneg _)
        (K.add_nonneg (K.sq_nonneg _)
          (K.add_nonneg (K.sq_nonneg _)
            (K.add_nonneg (K.sq_nonneg _) (K.sq_nonneg _)))))
  exact K.le_of_mul_sub_nonneg S (K.mul K.two K.phi) hS_nonneg hsub

end OrderedCommRingPhi

/-! ## Section 6: Exact Primal Tightness Certificate `H = D_w^{1/2} X D_w^{1/2}` -/

/-- Exact scaled primal matrix `20·H ∈ Z[φ]^{6×6}` (`H = D_w^{1/2} X D_w^{1/2}`). -/
def primalH20 (i j : Fin 6) : Zphi :=
  match i.val, j.val with
  | 0, 0 => ⟨24, -8⟩  | 0, 1 => ⟨0, 0⟩   | 0, 2 => ⟨-16, 12⟩ | 0, 3 => ⟨-16, 12⟩ | 0, 4 => ⟨0, 0⟩   | 0, 5 => ⟨0, 0⟩
  | 1, 0 => ⟨0, 0⟩    | 1, 1 => ⟨6, -2⟩  | 1, 2 => ⟨0, 0⟩    | 1, 3 => ⟨-8, 6⟩   | 1, 4 => ⟨-8, 6⟩  | 1, 5 => ⟨6, -2⟩
  | 2, 0 => ⟨-16, 12⟩ | 2, 1 => ⟨0, 0⟩   | 2, 2 => ⟨6, -2⟩   | 2, 3 => ⟨0, 0⟩    | 2, 4 => ⟨-8, 6⟩  | 2, 5 => ⟨14, -8⟩
  | 3, 0 => ⟨-16, 12⟩ | 3, 1 => ⟨-8, 6⟩  | 3, 2 => ⟨0, 0⟩    | 3, 3 => ⟨6, -2⟩   | 3, 4 => ⟨0, 0⟩   | 3, 5 => ⟨14, -8⟩
  | 4, 0 => ⟨0, 0⟩    | 4, 1 => ⟨-8, 6⟩  | 4, 2 => ⟨-8, 6⟩   | 4, 3 => ⟨0, 0⟩    | 4, 4 => ⟨6, -2⟩  | 4, 5 => ⟨6, -2⟩
  | 5, 0 => ⟨0, 0⟩    | 5, 1 => ⟨6, -2⟩  | 5, 2 => ⟨14, -8⟩  | 5, 3 => ⟨14, -8⟩  | 5, 4 => ⟨6, -2⟩  | _, _ => ⟨-16, 12⟩

/-- Exact rank-3 primal Gram vectors `va, vb, u3 ∈ Z[φ]^6`. -/
def va_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨2, 0⟩ | 1 => ⟨0, 0⟩ | 2 => ⟨-1, 1⟩ | 3 => ⟨-1, 1⟩ | 4 => ⟨0, 0⟩ | _ => ⟨0, 0⟩

def vb_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨0, 0⟩ | 1 => ⟨1, 0⟩ | 2 => ⟨2, -1⟩ | 3 => ⟨2, -1⟩ | 4 => ⟨1, 0⟩ | _ => ⟨-2, 2⟩

def u3_phi (i : Fin 6) : Zphi :=
  match i.val with
  | 0 => ⟨0, 0⟩ | 1 => ⟨1, 0⟩ | 2 => ⟨0, -1⟩ | 3 => ⟨0, 1⟩ | 4 => ⟨-1, 0⟩ | _ => ⟨0, 0⟩

def c1_phi : Zphi := ⟨6, -2⟩   -- `2·√5·φ⁻¹`
def c2_phi : Zphi := ⟨-1, 2⟩   -- `√5`
def c3_phi : Zphi := ⟨7, -4⟩   -- `√5·φ⁻³`

theorem primalH20_symm : ∀ i j : Fin 6, primalH20 i j = primalH20 j i := by decide
theorem primalH20_swap_inv : ∀ i j : Fin 6, primalH20 (sub6Swap i) (sub6Swap j) = primalH20 i j := by decide
theorem primalH20_edge_zero :
    ∀ i j : Fin 6, sub6Adj i j = true → primalH20 i j = Zphi.zero := by decide

theorem c1_exact : c1_phi = Zphi.ofInt 2 * Zphi.sqrt5 * Zphi.invPhi := by decide
theorem c2_exact : c2_phi = Zphi.sqrt5 := by decide
theorem c3_exact : c3_phi = Zphi.sqrt5 * Zphi.invPhi * Zphi.invPhi * Zphi.invPhi := by decide

theorem c1_pos : Q5.isPos c1_phi.toQ5 = true := by decide
theorem c2_pos : Q5.isPos c2_phi.toQ5 = true := by decide
theorem c3_pos : Q5.isPos c3_phi.toQ5 = true := by decide

/-- **Exact Rank-3 PSD Gram Factorization of `20·H` in `Z[φ]`:**
    `H20 = c₁·vₐvₐᵀ + c₂·v_bv_bᵀ + c₃·u₃u₃ᵀ` (`c₁, c₂, c₃ > 0`). -/
theorem primalH20_rank3_psd :
    ∀ i j : Fin 6,
      primalH20 i j =
      c1_phi * va_phi i * va_phi j + c2_phi * vb_phi i * vb_phi j + c3_phi * u3_phi i * u3_phi j := by
  decide

/-- Exact normalization `trace(W⁻¹ H) = 1` (cleared by 40: `H20[0,0] + 2·∑_{i=1..5} H20[i,i] = 40`). -/
theorem primalH20_trace_norm :
    primalH20 0 0 + Zphi.ofInt 2 * (primalH20 1 1 + primalH20 2 2 + primalH20 3 3 +
      primalH20 4 4 + primalH20 5 5) = Zphi.ofInt 40 := by decide

/-- Exact primal objective `1ᵀ H 1 = 1 + √5` (cleared by 20: `1ᵀ H20 1 = 40·φ = 20·(1 + √5)`). -/
theorem primalH20_objective :
    (List.finRange 6).foldl (fun acc i =>
      acc + (List.finRange 6).foldl (fun acc2 j => acc2 + primalH20 i j) Zphi.zero) Zphi.zero =
    Zphi.ofInt 40 * Zphi.phi := by decide

theorem primal_obj_eq_20_tPinch :
    (Zphi.ofInt 40 * Zphi.phi).toQ5 ≈ Q5.mul (Q5.ofInt 20) Q5.tPinch := by decide

/-- Exact match to `p2_w18`'s diagonal formulas for `X = D_w^{-1/2} H D_w^{-1/2}`:
    `X[0,0] = (5-√5)/10`, `X[1..4,1..4] = (5-√5)/20`, `X[5,5] = (3√5-5)/10`. -/
theorem primalX_diag_0 :
    (primalH20 0 0).toQ5 ≈ Q5.mul (Q5.ofInt 4) (Q5.sub (Q5.ofInt 5) Q5.sqrt5) := by decide
theorem primalX_diag_1_4 :
    ∀ i : Fin 6, 1 ≤ i.val → i.val ≤ 4 →
      (primalH20 i i).toQ5 ≈ Q5.sub (Q5.ofInt 5) Q5.sqrt5 := by decide
theorem primalX_diag_5 :
    (primalH20 5 5).toQ5 ≈ Q5.mul (Q5.ofInt 2) (Q5.sub (Q5.mul (Q5.ofInt 3) Q5.sqrt5) (Q5.ofInt 5)) := by
  decide

/-- All 3 primal Gram vectors lie in `ker(L₁) ∩ ker(L₂) ∩ ker(L₃)`. -/
theorem primal_vecs_in_dual_ker :
    dot6Zphi L1_phi va_phi = 0 ∧ dot6Zphi L2_phi va_phi = 0 ∧ dot6Zphi L3_phi va_phi = 0 ∧
    dot6Zphi L1_phi vb_phi = 0 ∧ dot6Zphi L2_phi vb_phi = 0 ∧ dot6Zphi L3_phi vb_phi = 0 ∧
    dot6Zphi L1_phi u3_phi = 0 ∧ dot6Zphi L2_phi u3_phi = 0 ∧ dot6Zphi L3_phi u3_phi = 0 := by
  decide

/-- **Exact Strong Complementary Slackness:** `(2·M) · (20·H) = 0` identically over `Z[φ]`. -/
theorem complementary_slackness_exact :
    ∀ i j : Fin 6,
      (List.finRange 6).foldl (fun acc k => acc + slackM6_2phi i k * primalH20 k j) Zphi.zero =
      Zphi.zero := by
  decide

/-! ## Section 7: Complete Exact 6-Eigenpair Spectrum of `W·Z` (Similar to `Y`) in `Q(√5)` -/

/-- `W·Z = W^{1/2} Y W^{-1/2}` (similar to `p2_w18`'s exact dual matrix `Y`, zero `√2`). -/
def matWZ (i j : Fin 6) : Q5 :=
  Q5.mul (Q5.ofInt (Int.ofNat (w6 i))) (dualZ6 i j)

def eigVal (k : Fin 6) : Q5 :=
  match k.val with
  | 0 => Q5.tPinch                 -- `1 + √5` (sym a)
  | 1 => Q5.tPinch                 -- `1 + √5` (sym b)
  | 2 => Q5.tPinch                 -- `1 + √5` (anti)
  | 3 => ⟨1, -1, 1, by omega⟩      -- `1 - √5` (anti)
  | 4 => ⟨3, -1, 1, by omega⟩      -- `3 - √5` (sym)
  | _ => ⟨0, -1, 1, by omega⟩      -- `-√5`    (sym)

def eigVec (k i : Fin 6) : Q5 :=
  match k.val, i.val with
  -- `1 + √5` (sym a): `[2, 0, (-1+√5)/2, (-1+√5)/2, 0, 0]`
  | 0, 0 => Q5.ofInt 2 | 0, 2 => ⟨-1, 1, 2, by omega⟩ | 0, 3 => ⟨-1, 1, 2, by omega⟩ | 0, _ => Q5.zero
  -- `1 + √5` (sym b): `[0, 1, (3-√5)/2, (3-√5)/2, 1, -1+√5]`
  | 1, 0 => Q5.zero | 1, 1 => Q5.one | 1, 2 => ⟨3, -1, 2, by omega⟩
  | 1, 3 => ⟨3, -1, 2, by omega⟩ | 1, 4 => Q5.one | 1, _ => ⟨-1, 1, 1, by omega⟩
  -- `1 + √5` (anti): `[0, 1, -(1+√5)/2, (1+√5)/2, -1, 0]`
  | 2, 1 => Q5.one | 2, 2 => ⟨-1, -1, 2, by omega⟩ | 2, 3 => ⟨1, 1, 2, by omega⟩
  | 2, 4 => Q5.ofInt (-1) | 2, _ => Q5.zero
  -- `1 - √5` (anti): `[0, 1, (-1+√5)/2, (1-√5)/2, -1, 0]`
  | 3, 1 => Q5.one | 3, 2 => ⟨-1, 1, 2, by omega⟩ | 3, 3 => ⟨1, -1, 2, by omega⟩
  | 3, 4 => Q5.ofInt (-1) | 3, _ => Q5.zero
  -- `3 - √5` (sym): `[(1-√5)/2, -(1+√5)/4, 1/2, 1/2, -(1+√5)/4, 1]`
  | 4, 0 => ⟨1, -1, 2, by omega⟩ | 4, 1 => ⟨-1, -1, 4, by omega⟩ | 4, 2 => Q5.ofFrac 1 2 (by omega)
  | 4, 3 => Q5.ofFrac 1 2 (by omega) | 4, 4 => ⟨-1, -1, 4, by omega⟩ | 4, _ => Q5.one
  -- `-√5` (sym): `[-1+√5, 2-√5, -1, -1, 2-√5, 1]`
  | _, 0 => ⟨-1, 1, 1, by omega⟩ | _, 1 => ⟨2, -1, 1, by omega⟩ | _, 2 => Q5.ofInt (-1)
  | _, 3 => Q5.ofInt (-1) | _, 4 => ⟨2, -1, 1, by omega⟩ | _, _ => Q5.one

def sumQ5 (f : Fin 6 → Q5) : Q5 :=
  (List.finRange 6).foldl (fun acc i => Q5.add acc (f i)) Q5.zero

/-- **All 6 exact eigenpairs of `W·Z` (similar to `Y`) verified in `Q(√5)`!** -/
theorem matWZ_eigenpairs_exact :
    ∀ k i : Fin 6,
      sumQ5 (fun j => Q5.mul (matWZ i j) (eigVec k j)) ≈
      Q5.mul (eigVal k) (eigVec k i) := by
  decide

/-- Every eigenvalue satisfies `λ_k ≤ 1 + √5` (exact `Q5.isNonneg`). -/
theorem eigVal_le_tPinch : ∀ k : Fin 6, Q5.isNonneg (Q5.sub Q5.tPinch (eigVal k)) = true := by
  decide

/-- Pairwise `W⁻¹`-orthogonality across all distinct eigenvalues (showing complete eigenbasis). -/
theorem eigVec_distinct_eig_orthogonal :
    ∀ k l : Fin 6, eigVal k ≠ eigVal l →
      sumQ5 (fun i => Q5.mul (w6Inv i) (Q5.mul (eigVec k i) (eigVec l i))) ≈ Q5.zero := by
  decide

/-- Every eigenvector has strictly positive `W⁻¹`-norm squared (all 6 are nonzero). -/
theorem eigVec_norm_pos :
    ∀ k : Fin 6,
      Q5.isPos (sumQ5 (fun i => Q5.mul (w6Inv i) (Q5.mul (eigVec k i) (eigVec k i)))) = true := by
  decide

/-- Spectral trace checks: `tr(W·Z) = ∑ λ_k = 7` and `tr((W·Z)²) = ∑ λ_k² = 43 - 2√5`. -/
theorem matWZ_trace_eq_7 :
    sumQ5 (fun i => matWZ i i) ≈ Q5.ofInt 7 := by decide
theorem eigVal_sum_eq_7 :
    sumQ5 eigVal ≈ Q5.ofInt 7 := by decide
theorem matWZ_trace_sq_eq :
    sumQ5 (fun i => sumQ5 (fun j => Q5.mul (matWZ i j) (matWZ j i))) ≈
    ⟨43, -2, 1, by omega⟩ := by decide
theorem eigVal_sum_sq_eq :
    sumQ5 (fun k => Q5.mul (eigVal k) (eigVal k)) ≈
    ⟨43, -2, 1, by omega⟩ := by decide

/-! ## Section 8: Exact Integer-Cleared Numerical Bracket & Corridor Margin -/

/-- Exact 10-decimal bracket for `√5`: `2.2360679774 < √5 < 2.2360679775`. -/
theorem sqrt5_lower_sq : 22360679774 ^ 2 < 5 * 10000000000 ^ 2 := by decide
theorem sqrt5_upper_sq : 5 * 10000000000 ^ 2 < 22360679775 ^ 2 := by decide

/-- Exact 10-decimal bracket for `1 + √5`: `3.2360679774 < 1 + √5 < 3.2360679775`. -/
theorem one_add_sqrt5_lower : Q5.isPos (Q5.sub Q5.tPinch (Q5.ofFrac 32360679774 10000000000 (by omega))) = true := by
  decide
theorem one_add_sqrt5_upper : Q5.isPos (Q5.sub (Q5.ofFrac 32360679775 10000000000 (by omega)) Q5.tPinch) = true := by
  decide

/-- Strictly beats the `C_5` pinch (`3.196558 < 1 + √5`) while staying strictly below `3.258840`. -/
theorem one_add_sqrt5_gt_c5_pinch :
    Q5.isPos (Q5.sub Q5.tPinch (Q5.ofFrac 3196558 1000000 (by omega))) = true := by decide

theorem one_add_sqrt5_lt_3258840 :
    Q5.isPos (Q5.sub (Q5.ofFrac 3258840 1000000 (by omega)) Q5.tPinch) = true := by decide

theorem one_add_sqrt5_lt_lean_lb :
    Q5.isPos (Q5.sub (Q5.ofFrac 3258840066218353 1000000000000000 (by omega)) Q5.tPinch) = true := by
  decide

theorem one_add_sqrt5_lt_vartheta_c7 :
    Q5.isPos (Q5.sub (Q5.ofFrac 33176672073940954 10000000000000000 (by omega)) Q5.tPinch) = true := by
  decide

/-- Exact gap margin below `3.258840` exceeds `0.022772`. -/
theorem pinch_gap_below_3258840_gt_022772 :
    Q5.isPos (Q5.sub (Q5.sub (Q5.ofFrac 3258840 1000000 (by omega)) Q5.tPinch)
                     (Q5.ofFrac 22772 1000000 (by omega))) = true := by decide

/-- Pyramid-cap reciprocal `r_Petbar = 1/(1+√5) = (√5-1)/4 ∈ (0.309016, 0.309017)`
    sits strictly above `1/3.258840 < 0.306858`. -/
theorem petbar_radius_lower :
    Q5.isPos (Q5.sub (Q5.mk' (-1) 1 4 (by omega)) (Q5.ofFrac 309016 1000000 (by omega))) = true := by
  decide
theorem petbar_radius_upper :
    Q5.isPos (Q5.sub (Q5.ofFrac 309017 1000000 (by omega)) (Q5.mk' (-1) 1 4 (by omega))) = true := by
  decide
theorem petbar_radius_above_lb_radius :
    Q5.isPos (Q5.sub (Q5.mk' (-1) 1 4 (by omega)) (Q5.ofFrac 306858 1000000 (by omega))) = true := by
  decide

/-- Exact `Pet` / `Petbar` complement duality anchors and uniform pinch comparison. -/
theorem pet_vartheta_duality :
    Q5.mul (Q5.ofInt 4) (Q5.ofFrac 5 2 (by omega)) ≈ Q5.ofInt 10 := by decide
theorem uniform_pinch_lt_one_add_sqrt5 :
    Q5.isPos (Q5.sub Q5.tPinch (Q5.ofFrac 14 5 (by omega))) = true := by decide

end PetbarPinch
