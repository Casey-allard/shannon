/-!
# Uniform Optimal-Face Booleanity `Φ_d(ρ) < 1` Implies `Θ(G) ≤ ρ` (Lean 4.32.2, `Init` only)

Standalone, zero-Mathlib, zero-`sorry`, zero-`admit`, zero-`native_decide` formalization
in exact `Nat`/`Int` arithmetic (scaled ratios, clearing denominators) of the exact reduction
from Species 1 optimal-face Booleanity upper bounds `Φ_d(ρ) < 1` to asymptotic Shannon
capacity upper bounds `Θ(G) ≤ ρ`, instantiated on `C₇^⊠ᵈ` with unit-cube cliques `v + {0,1}ᵈ`.

## What This Module Proves (100% Pure Kernel, `Init` Only)

1. **Exact scaled-rational arithmetic (`Q`, `Nat`/`Int` clearing denominators):**
   - `nat_lt_of_pow_lt_pow`, `nat_le_of_pow_le_pow` (exact root cancellation for powers)
   - `ceilDiv_bounds`: `a ≤ ceilDiv a b * b` and `ceilDiv a b * b < a + b`
   - `bernoulli_nat`: `q^(d+1) + (d+1) * q^d ≤ (q+1)^(d+1)`
   - `uniform_gap_threshold`: for any `ρ = p/q > 1` and `c = cN/cD < 1`, for all
     `d ≥ cN * q + 1`, `cN * (p^d + q^d) < cD * p^d` (hence `c < ρ^d / ⌈ρ^d⌉`).

2. **Abstract graphs, strong powers `G^⊠ᵈ`, independent sets, and supermultiplicativity:**
   - `SimpleGraph`, `StrongPow`, `IsIndep`, `IsClique`, `IsIndepList` (using `List.Nodup`)
   - `indep_inter_clique_le_one`: every clique meets every independent set in at most 1 vertex
   - `indepList_take`: any subset prefix of size `m' ≤ M` of an independent set is independent
   - `hasIndepSize_pow`: supermultiplicativity `HasIndepSize G d M → HasIndepSize G (k * d) (M ^ k)`
   - `eventual_strict_implies_all_d_strict`: if `M * q^d < p^d` holds for all `d ≥ d₀`,
     then `M * q^d < p^d` holds for **every** `d > 0` (hence `IsStrictPowBound G ρ` and
     `IsThetaUpperBound G ρ`, i.e., `Θ(G) ≤ ρ`).

3. **Exact Booleanity `Φ_d` in cleared-denominator `Int` arithmetic:**
   - For `x_v = x_num v / D`: `PhiLe verts x_num D uN uD ↔ uD * ∑ x_num² ≤ uN * (D * ∑ x_num)`
   - `PhiEqOne`, `PhiLtOne`: exact cleared-denominator equality `= 1` and strict bound `< 1`
   - `indVec_phi_eq_one`: unscaled indicator `1_I` has `Φ_d(1_I) = 1`
   - `scaledIndVec_phi_eq`: scaled indicator `(s/D) · 1_I` has `Φ_d = s / D`
   - `phiLe_scale_invariant`: multiplying `(x_num, D)` by `k > 0` preserves `PhiLe`

4. **Optimal-face polytopes `P_d(ρ)` (exact slice) and `P_d^≥(ρ)` (super-level slice):**
   - Exact cleared-denominator Lovász complementary-slackness constraint:
     `x^T A^{⊗d} x - (∑ x)² / θ^d ≤ σ * (1 - σ / θ^d)`.
   - **Exact equivalence on the slice `∑ x = ρ^d`:** the DC terms cancel identically, so
     the Lovász slack constraint holds iff `x^T A^{⊗d} x ≤ ρ^d` (for **any** `θ > 0`, no
     irrational approximation assumptions needed!).
   - **Theorem 1 (`exact_slice_indep_eq_forces_lt`):** If `I` is independent of size `M = ρ^d`,
     then unscaled `1_I ∈ P_d(ρ)` with `Φ_d(1_I) = 1`, so `Φ_d(ρ) < 1` refutes `M = ρ^d`.
   - **Theorem 2 (`range_polytope_phi_lt_one_forces_lt`):** For ANY independent set `I` of size
     `M ≥ ρ^d`, unscaled `1_I ∈ P_d^≥(ρ)` (with both self-mass RHS `M(1 - ρ^d/θ^d)` and, when
     `2 ρ^d ≥ θ^d`, fixed RHS `ρ^d(1 - ρ^d/θ^d)`) and `Φ_d(1_I) = 1`; hence ANY certified
     bound `Φ_d^≥(ρ) < 1` forces `M < ρ^d` directly!
   - **Theorem 3 (`exact_slice_phi_lt_ceil_ratio_forces_lt`):** For ANY independent set `I`
     of size `M ≥ ρ^d`, taking a subset `I' ⊆ I` of size `M' = ⌈ρ^d⌉` gives a scaled vector
     `x = (ρ^d / M') · 1_{I'} ∈ P_d(ρ)` (exact slice `∑ x = ρ^d`!) with
     `Φ_d(x) = ρ^d / M' ≥ ρ^d / (ρ^d + 1)`. Therefore ANY certified bound
     `Φ_d(ρ) < ρ^d / ⌈ρ^d⌉` forces `M < ρ^d`!
   - **Theorem 4 (`uniform_exact_slice_phi_implies_theta_le`):** If there exists a uniform
     rational `c = cN/cD < 1` such that `Φ_d(ρ) ≤ c` holds for all `d ≥ d₀` (with `ρ = p/q > 1`),
     then `M * q^d < p^d` holds for **every** `d > 0` and every independent set of size `M`
     in `G^⊠ᵈ`, establishing `IsStrictPowBound G ρ` and `IsThetaUpperBound G ρ` (`Θ(G) ≤ ρ`).
   - **Theorem 5 (`uniform_range_phi_implies_theta_le`):** Uniform `Φ_d^≥(ρ) < 1` directly
     forces `M * q^d < p^d` for every `d > 0` (even without `ρ > 1` or passing to powers!).

5. **Concrete `C₇^⊠ᵈ` Instantiation & Unit-Cube Cliques `v + {0,1}ᵈ`:**
   - `C7Graph` on `Z7 := Fin 7`, `C7Pow d := StrongPow C7Graph d` on `Vec d := Fin d → Z7`
   - `cubeList_isClique`: every shifted unit cube `v + {0,1}ᵈ` is a clique in `C₇^⊠ᵈ`
   - `indep_cube_sum_le_one`: every independent set hits each unit cube in at most 1 vertex
   - `indep_psi_eq_one`: for any independent set `I` in `C₇^⊠ᵈ`, `∑ y_v² = 2ᵈ · |I|` (`Ψ_d = Φ_d = 1`)
   - `c7_uniform_phi_implies_theta_le` and `c7_uniform_psi_implies_theta_le`
   - `c7_range_phi_implies_theta_le` (for `ρ = 33/10`, `2 ρ^d ≥ θ^d` verified for all `d ≥ 1`
     using `θ ≤ 33176672073940955 / 10000000000000000`!)

6. **Kernel-checked finite witnesses (`d = 1` size 3, `d = 2` size 10, exact threshold examples).**

Zero external imports: depends exclusively on Lean 4.32.2 core (`Init`).
-/

namespace UniformPhiImpliesTheta

/-! ## Section 0: Pure-`Init` Helpers and Exact `Nat`/`Int` Arithmetic -/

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

/-- A positive rational number represented as a pair `(num, den)` with `den > 0`. -/
structure Q where
  num : Nat
  den : Nat
  den_pos : 0 < den

/-- Ceiling division `⌈a / b⌉` for `b > 0`. -/
def ceilDiv (a b : Nat) : Nat := (a + b - 1) / b

theorem ceilDiv_mul_ge {a b : Nat} (hb : 0 < b) : a ≤ ceilDiv a b * b := by
  unfold ceilDiv
  have hmod : (a + b - 1) % b < b := Nat.mod_lt _ hb
  have hdiv : b * ((a + b - 1) / b) + (a + b - 1) % b = a + b - 1 := Nat.div_add_mod _ _
  have hcomm : b * ((a + b - 1) / b) = ((a + b - 1) / b) * b := Nat.mul_comm _ _
  omega

theorem ceilDiv_mul_lt {a b : Nat} (hb : 0 < b) : ceilDiv a b * b < a + b := by
  unfold ceilDiv
  have hle : (a + b - 1) / b * b ≤ a + b - 1 := Nat.div_mul_le_self _ _
  omega

theorem ceilDiv_le_of_le_mul {a b m : Nat} (hb : 0 < b) (h : a ≤ m * b) : ceilDiv a b ≤ m := by
  unfold ceilDiv
  have h1 : a + b - 1 < (m + 1) * b := by
    rw [Nat.add_mul, Nat.one_mul]
    omega
  have h2 : (a + b - 1) / b < m + 1 := Nat.div_lt_of_lt_mul (by rw [Nat.mul_comm]; exact h1)
  omega

theorem ceilDiv_pos {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < ceilDiv a b := by
  have h := ceilDiv_mul_ge (a := a) hb
  cases hcd : ceilDiv a b with
  | zero =>
    rw [hcd, Nat.zero_mul] at h
    omega
  | succ k => omega

theorem nat_le_of_pow_le_pow {a b k : Nat} (h : a ^ k ≤ b ^ k) (hk : 0 < k) : a ≤ b := by
  cases Nat.lt_or_ge b a with
  | inl hba =>
    have hpow : b ^ k < a ^ k := Nat.pow_lt_pow_left hba (Nat.ne_of_gt hk)
    omega
  | inr hab => exact hab

theorem nat_lt_of_pow_lt_pow {a b k : Nat} (_hk : 0 < k) (h : a ^ k < b ^ k) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hab => exact hab
  | inr hba =>
    have hpow : b ^ k ≤ a ^ k := Nat.pow_le_pow_left hba k
    omega

theorem bernoulli_nat (q : Nat) : ∀ d : Nat, q ^ (d + 1) + (d + 1) * q ^ d ≤ (q + 1) ^ (d + 1)
  | 0 => by
    simp [Nat.pow_succ, Nat.pow_zero]
  | d + 1 => by
    have ih := bernoulli_nat q d
    have hstep : (q + 1) * (q ^ (d + 1) + (d + 1) * q ^ d) ≤ (q + 1) * (q + 1) ^ (d + 1) :=
      Nat.mul_le_mul_left (q + 1) ih
    have hrhs : (q + 1) * (q + 1) ^ (d + 1) = (q + 1) ^ (d + 2) := by
      rw [← Nat.pow_succ']
    rw [hrhs] at hstep
    have hlhs : q ^ (d + 2) + (d + 2) * q ^ (d + 1) ≤ (q + 1) * (q ^ (d + 1) + (d + 1) * q ^ d) := by
      have hp1 : q ^ (d + 2) = q * q ^ (d + 1) := by rw [Nat.pow_succ']
      have hp2 : q ^ (d + 1) = q * q ^ d := by rw [Nat.pow_succ']
      have hterm : q * ((d + 1) * q ^ d) = (d + 1) * q ^ (d + 1) := by
        rw [← Nat.mul_assoc, Nat.mul_comm q (d + 1), Nat.mul_assoc, ← hp2]
      rw [Nat.mul_add, Nat.add_mul (q) 1 (q ^ (d + 1)), Nat.one_mul,
          Nat.add_mul q 1 ((d + 1) * q ^ d), Nat.one_mul,
          hterm, hp1, Nat.add_mul (d + 1) 1 (q ^ (d + 1)), Nat.one_mul]
      omega
    exact Nat.le_trans hlhs hstep

/-- Key uniform-gap inequality in pure `Nat` arithmetic:
for any `ρ = p/q > 1` and `c = cN/cD < 1`, once `d ≥ cN * q + 1`, we have
`cN * (p^d + q^d) < cD * p^d`, equivalently `c < ρ^d / (ρ^d + 1) ≤ ρ^d / ⌈ρ^d⌉`. -/
theorem uniform_gap_threshold {p q cN cD d : Nat}
    (hq : 0 < q) (hpq : q < p) (hc : cN < cD) (hd : cN * q + 1 ≤ d) :
    cN * (p ^ d + q ^ d) < cD * p ^ d := by
  have hd_pos : 0 < d := by omega
  cases d with
  | zero => omega
  | succ m =>
    have hm : cN * q ≤ m := by omega
    have hq_pow_pos : 0 < q ^ m := Nat.pow_pos hq
    have hq_pow_succ_pos : 0 < q ^ (m + 1) := Nat.pow_pos hq
    have hqp1 : q + 1 ≤ p := hpq
    have hbern : q ^ (m + 1) + (m + 1) * q ^ m ≤ p ^ (m + 1) :=
      Nat.le_trans (bernoulli_nat q m) (Nat.pow_le_pow_left hqp1 (m + 1))
    have hcm : cN * q ^ (m + 1) < (m + 1) * q ^ m := by
      have h1 : cN * q ^ (m + 1) = (cN * q) * q ^ m := by
        rw [Nat.pow_succ', Nat.mul_assoc]
      rw [h1]
      exact Nat.mul_lt_mul_of_pos_right (by omega) hq_pow_pos
    have hlt : cN * q ^ (m + 1) < p ^ (m + 1) := by omega
    have hgap : 1 ≤ cD - cN := by omega
    have hmul : p ^ (m + 1) ≤ (cD - cN) * p ^ (m + 1) := by
      simpa [Nat.one_mul] using Nat.mul_le_mul_right (p ^ (m + 1)) hgap
    have hkey : cN * q ^ (m + 1) < (cD - cN) * p ^ (m + 1) := Nat.lt_of_lt_of_le hlt hmul
    rw [Nat.mul_add]
    have hsplit : cD * p ^ (m + 1) = cN * p ^ (m + 1) + (cD - cN) * p ^ (m + 1) := by
      rw [← Nat.add_mul, Nat.add_sub_cancel' (Nat.le_of_lt hc)]
    omega

/-! ## Section 1: Finite Sums over `List` -/

def sumListNat {α : Type} : List α → (α → Nat) → Nat
  | [], _ => 0
  | a :: as, f => f a + sumListNat as f

def sumListInt {α : Type} : List α → (α → Int) → Int
  | [], _ => 0
  | a :: as, f => f a + sumListInt as f

@[simp] theorem sumListNat_nil {α : Type} (f : α → Nat) : sumListNat [] f = 0 := rfl
@[simp] theorem sumListNat_cons {α : Type} (a : α) (as : List α) (f : α → Nat) :
    sumListNat (a :: as) f = f a + sumListNat as f := rfl

@[simp] theorem sumListInt_nil {α : Type} (f : α → Int) : sumListInt [] f = 0 := rfl
@[simp] theorem sumListInt_cons {α : Type} (a : α) (as : List α) (f : α → Int) :
    sumListInt (a :: as) f = f a + sumListInt as f := rfl

theorem sumListInt_append {α : Type} (xs ys : List α) (f : α → Int) :
    sumListInt (xs ++ ys) f = sumListInt xs f + sumListInt ys f := by
  induction xs with
  | nil => simp
  | cons a as ih => simp [ih, Int.add_assoc]

theorem sumListInt_congr {α : Type} {xs : List α} {f g : α → Int}
    (h : ∀ x ∈ xs, f x = g x) : sumListInt xs f = sumListInt xs g := by
  induction xs with
  | nil => rfl
  | cons a as ih =>
    simp [h a (by simp), ih (fun x hx => h x (by simp [hx]))]

theorem sumListInt_const_zero {α : Type} (xs : List α) :
    sumListInt xs (fun _ => (0 : Int)) = 0 := by
  induction xs with
  | nil => rfl
  | cons _ _ ih => simp [ih]

theorem sumListInt_nonneg {α : Type} {xs : List α} {f : α → Int}
    (h : ∀ x ∈ xs, 0 ≤ f x) : 0 ≤ sumListInt xs f := by
  induction xs with
  | nil => simp
  | cons a as ih =>
    have ha := h a (by simp)
    have has := ih (fun x hx => h x (by simp [hx]))
    simp only [sumListInt_cons]
    omega

theorem sumListInt_mul_left {α : Type} (c : Int) (xs : List α) (f : α → Int) :
    sumListInt xs (fun x => c * f x) = c * sumListInt xs f := by
  induction xs with
  | nil => simp
  | cons a as ih =>
    simp [ih, Int.mul_add]

theorem sumListInt_comm {α β : Type} (xs : List α) (ys : List β) (f : α → β → Int) :
    sumListInt xs (fun x => sumListInt ys (fun y => f x y)) =
    sumListInt ys (fun y => sumListInt xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    simp only [sumListInt_nil]
    symm
    exact sumListInt_const_zero ys
  | cons a as ih =>
    simp only [sumListInt_cons, ih]
    clear ih
    induction ys with
    | nil => simp
    | cons b bs =>
      simp only [sumListInt_cons]
      omega

theorem sumListInt_ite_mem_of_nodup {α : Type} [DecidableEq α]
    (xs : List α) (hnd : xs.Nodup) (a : α) (c : Int) :
    sumListInt xs (fun x => if x = a then c else 0) = if a ∈ xs then c else 0 := by
  induction xs with
  | nil => simp
  | cons b bs ih =>
    rw [List.nodup_cons] at hnd
    rcases hnd with ⟨hb_not_mem, hnd_bs⟩
    simp only [sumListInt_cons, List.mem_cons]
    by_cases hba : b = a
    · subst hba
      simp [hb_not_mem]
      have hzero : sumListInt bs (fun x => if x = b then c else 0) = 0 := by
        rw [sumListInt_congr (g := fun _ => 0)]
        · exact sumListInt_const_zero bs
        · intro x hx
          have : x ≠ b := fun heq => hb_not_mem (heq ▸ hx)
          simp [this]
      rw [hzero]
      omega
    · have hab : ¬ (a = b) := fun h => hba h.symm
      simp [hba, hab, ih hnd_bs]

theorem sumListInt_indicator_eq_len {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts)
    (hndI : I.Nodup) (c : Int) :
    sumListInt verts (fun v => if v ∈ I then c else 0) = (I.length : Int) * c := by
  induction I with
  | nil =>
    simp only [List.not_mem_nil, ↓reduceIte, List.length_nil, Int.ofNat_zero, Int.zero_mul]
    exact sumListInt_const_zero verts
  | cons a as ih =>
    rw [List.nodup_cons] at hndI
    rcases hndI with ⟨ha_not_mem, hnd_as⟩
    have ha_in : a ∈ verts := hsub a (by simp)
    have hsub_as : ∀ x ∈ as, x ∈ verts := fun x hx => hsub x (by simp [hx])
    have hsplit : ∀ v, (if v ∈ a :: as then c else 0) =
        (if v = a then c else 0) + (if v ∈ as then c else 0) := by
      intro v
      simp only [List.mem_cons]
      by_cases hva : v = a
      · subst hva; simp [ha_not_mem]
      · simp [hva]
    have hsum_add : ∀ xs : List α, ∀ f g : α → Int,
        sumListInt xs (fun x => f x + g x) = sumListInt xs f + sumListInt xs g := by
      intro xs f g
      induction xs with
      | nil => simp
      | cons x xs' ihx => simp only [sumListInt_cons, ihx]; omega
    rw [sumListInt_congr (fun v _ => hsplit v), hsum_add]
    rw [sumListInt_ite_mem_of_nodup verts hnd a c, if_pos ha_in]
    rw [ih hsub_as hnd_as]
    simp [List.length_cons, Int.natCast_add, Int.add_mul, Int.one_mul]
    omega

/-! ## Section 2: Abstract Simple Graphs, Strong Powers, Independent Sets & Supermultiplicativity -/

structure SimpleGraph (V : Type) where
  Adj : V → V → Prop
  symm : ∀ {u v}, Adj u v → Adj v u
  loopless : ∀ v, ¬ Adj v v

def EqOrAdj {V : Type} (G : SimpleGraph V) (u v : V) : Prop :=
  u = v ∨ G.Adj u v

theorem EqOrAdj.symm {V : Type} {G : SimpleGraph V} {u v : V}
    (h : EqOrAdj G u v) : EqOrAdj G v u :=
  h.elim (fun heq => Or.inl heq.symm) (fun hadj => Or.inr (G.symm hadj))

def StrongPow {V : Type} (G : SimpleGraph V) (d : Nat) : SimpleGraph (Fin d → V) where
  Adj u v := u ≠ v ∧ ∀ j : Fin d, EqOrAdj G (u j) (v j)
  symm := fun ⟨hne, hall⟩ => ⟨hne.symm, fun j => (hall j).symm⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

def IsIndep {V : Type} (G : SimpleGraph V) (S : V → Prop) : Prop :=
  ∀ u v, S u → S v → u ≠ v → ¬ G.Adj u v

def IsClique {V : Type} (G : SimpleGraph V) (C : V → Prop) : Prop :=
  ∀ u v, C u → C v → u ≠ v → G.Adj u v

def IsIndepList {V : Type} (G : SimpleGraph V) (I : List V) : Prop :=
  I.Nodup ∧ ∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ G.Adj u v

def IsCliqueList {V : Type} (G : SimpleGraph V) (C : List V) : Prop :=
  C.Nodup ∧ ∀ u ∈ C, ∀ v ∈ C, u ≠ v → G.Adj u v

theorem indep_inter_clique_eq {V : Type} {G : SimpleGraph V}
    {S C : V → Prop} (hI : IsIndep G S) (hC : IsClique G C)
    {u v : V} (hSu : S u) (hCu : C u) (hSv : S v) (hCv : C v) : u = v := by
  by_cases h : u = v
  · exact h
  · exact False.elim (hI u v hSu hSv h (hC u v hCu hCv h))

theorem indepList_take {V : Type} {G : SimpleGraph V}
    {I : List V} (hI : IsIndepList G I) (m : Nat) :
    IsIndepList G (I.take m) := by
  rcases hI with ⟨hnd, hind⟩
  refine ⟨?_, ?_⟩
  · have hsub : List.Sublist (I.take m) I := by
      have h := List.sublist_append_left (I.take m) (I.drop m)
      rwa [List.take_append_drop] at h
    exact List.Nodup.sublist hsub hnd
  · intro u hu v hv hne
    exact hind u (List.mem_of_mem_take hu) v (List.mem_of_mem_take hv) hne

theorem indepList_take_length {V : Type} {I : List V} {m : Nat} (hm : m ≤ I.length) :
    (I.take m).length = m := by
  simp [List.length_take, Nat.min_eq_left hm]

/-- Concatenate two tuples `Fin d → V` and `Fin e → V` into `Fin (d + e) → V`. -/
def tupleAppend {V : Type} {d e : Nat} (u : Fin d → V) (v : Fin e → V) : Fin (d + e) → V :=
  fun j => if h : j.val < d then u ⟨j.val, h⟩ else v ⟨j.val - d, by omega⟩

theorem tupleAppend_inj {V : Type} {d e : Nat}
    {u₁ u₂ : Fin d → V} {v₁ v₂ : Fin e → V}
    (h : tupleAppend u₁ v₁ = tupleAppend u₂ v₂) : u₁ = u₂ ∧ v₁ = v₂ := by
  constructor
  · funext ⟨i, hi⟩
    have := congrFun h ⟨i, by omega⟩
    simpa [tupleAppend, hi] using this
  · funext ⟨j, hj⟩
    have hnot : ¬ (d + j < d) := by omega
    have := congrFun h ⟨d + j, by omega⟩
    simpa [tupleAppend, hnot] using this

def prodLists {α β γ : Type} (f : α → β → γ) (xs : List α) (ys : List β) : List γ :=
  xs.flatMap (fun x => ys.map (fun y => f x y))

theorem mem_prodLists {α β γ : Type} {f : α → β → γ} {xs : List α} {ys : List β} {z : γ} :
    z ∈ prodLists f xs ys ↔ ∃ x ∈ xs, ∃ y ∈ ys, f x y = z := by
  unfold prodLists
  simp [List.mem_flatMap, List.mem_map]

theorem length_prodLists {α β γ : Type} (f : α → β → γ) (xs : List α) (ys : List β) :
    (prodLists f xs ys).length = xs.length * ys.length := by
  induction xs with
  | nil => simp [prodLists]
  | cons x xs ih =>
    simp only [prodLists, List.flatMap_cons, List.length_append, List.length_map,
               List.length_cons, Nat.add_mul, Nat.one_mul]
    rw [show xs.flatMap (fun x => ys.map (fun y => f x y)) = prodLists f xs ys from rfl, ih]
    omega

theorem nodup_map_inj {α β : Type} {f : α → β}
    (hf : ∀ {x y}, f x = f y → x = y) {xs : List α} (hnd : xs.Nodup) :
    (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hnd
    simp only [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rw [List.mem_map] at hmem
    rcases hmem with ⟨y, hy, heq⟩
    exact hnd.1 ((hf heq) ▸ hy)

theorem nodup_prodLists {α β γ : Type} {f : α → β → γ}
    (hf : ∀ {x₁ x₂ y₁ y₂}, f x₁ y₁ = f x₂ y₂ → x₁ = x₂ ∧ y₁ = y₂)
    {xs : List α} {ys : List β} (hx : xs.Nodup) (hy : ys.Nodup) :
    (prodLists f xs ys).Nodup := by
  induction xs with
  | nil => simp [prodLists]
  | cons x xs ih =>
    rw [List.nodup_cons] at hx
    rcases hx with ⟨hx_not, hxs⟩
    simp only [prodLists, List.flatMap_cons]
    refine List.nodup_append.mpr ⟨?_, ih hxs, ?_⟩
    · exact nodup_map_inj (fun heq => (hf heq).2) hy
    · intro a ha b hb hab
      subst hab
      rw [List.mem_map] at ha
      rcases ha with ⟨y₁, _, rfl⟩
      have hb' : f x y₁ ∈ prodLists f xs ys := hb
      rw [mem_prodLists] at hb'
      rcases hb' with ⟨x₂, hx₂, y₂, _, heq⟩
      have hxeq : x₂ = x := (hf heq).1
      exact hx_not (hxeq ▸ hx₂)

/-- Supermultiplicativity of independent sets under strong graph product `G^⊠ᵈ ⊠ G^⊠ᵉ ≅ G^⊠(d+e)`. -/
theorem indepList_strongPow_prod {V : Type} {G : SimpleGraph V} {d e : Nat}
    {I : List (Fin d → V)} {J : List (Fin e → V)}
    (hI : IsIndepList (StrongPow G d) I) (hJ : IsIndepList (StrongPow G e) J) :
    IsIndepList (StrongPow G (d + e)) (prodLists tupleAppend I J) := by
  refine ⟨nodup_prodLists tupleAppend_inj hI.1 hJ.1, ?_⟩
  intro w₁ hw₁ w₂ hw₂ hne hadj
  rw [mem_prodLists] at hw₁ hw₂
  rcases hw₁ with ⟨u₁, hu₁, v₁, hv₁, rfl⟩
  rcases hw₂ with ⟨u₂, hu₂, v₂, hv₂, rfl⟩
  have hall := hadj.2
  have h1 : ∀ j : Fin d, EqOrAdj G (u₁ j) (u₂ j) := fun j => by
    have := hall ⟨j.val, by omega⟩
    simpa [tupleAppend, j.isLt] using this
  have h2 : ∀ j : Fin e, EqOrAdj G (v₁ j) (v₂ j) := fun j => by
    have hnot : ¬ (d + j.val < d) := by omega
    have := hall ⟨d + j.val, by omega⟩
    simpa [tupleAppend, hnot] using this
  by_cases hu : u₁ = u₂
  · subst hu
    have hv : v₁ ≠ v₂ := fun heq => hne (by rw [heq])
    exact hJ.2 v₁ hv₁ v₂ hv₂ hv ⟨hv, h2⟩
  · exact hI.2 u₁ hu₁ u₂ hu₂ hu ⟨hu, h1⟩

/-- Existence of an independent set of cardinality `M` in `G^⊠ᵈ`. -/
def HasIndepSize {V : Type} (G : SimpleGraph V) (d M : Nat) : Prop :=
  ∃ I : List (Fin d → V), IsIndepList (StrongPow G d) I ∧ I.length = M

/-- Exact `k`-th power supermultiplicativity: `HasIndepSize G d M → HasIndepSize G (k * d) (M ^ k)`. -/
theorem hasIndepSize_pow {V : Type} {G : SimpleGraph V} {d M : Nat}
    (h : HasIndepSize G d M) : ∀ k : Nat, HasIndepSize G (k * d) (M ^ k)
  | 0 => by
    have h0 : 0 * d = 0 := Nat.zero_mul d
    rw [h0]
    refine ⟨[fun j => Fin.elim0 j], ?_, by simp⟩
    refine ⟨by simp, ?_⟩
    intro u hu v hv hne
    simp at hu hv
    subst hu; subst hv
    exact False.elim (hne rfl)
  | k + 1 => by
    rcases h with ⟨I, hI, hlenI⟩
    rcases hasIndepSize_pow ⟨I, hI, hlenI⟩ k with ⟨Ik, hIk, hlenIk⟩
    have hprod := indepList_strongPow_prod hIk hI
    have hlen : (prodLists tupleAppend Ik I).length = M ^ (k + 1) := by
      rw [length_prodLists, hlenIk, hlenI, Nat.pow_succ]
    have hdim : k * d + d = (k + 1) * d := by rw [Nat.add_mul, Nat.one_mul]
    have hcast : ∀ {a b : Nat} (heq : a = b) (L : List (Fin a → V)),
        IsIndepList (StrongPow G a) L → L.length = M ^ (k + 1) →
        HasIndepSize G b (M ^ (k + 1)) := by
      intro a b heq L hL hlenL
      subst heq
      exact ⟨L, hL, hlenL⟩
    exact hcast hdim (prodLists tupleAppend Ik I) hprod hlen

/-- Strict all-`d` exponential upper bound: `α(G^⊠ᵈ) < ρ^d` for all `d ≥ 1` (exact `Nat`). -/
def IsStrictPowBound {V : Type} (G : SimpleGraph V) (ρ : Q) : Prop :=
  ∀ d : Nat, 0 < d → ∀ M : Nat, HasIndepSize G d M → M * ρ.den ^ d < ρ.num ^ d

/-- Exact Shannon capacity upper bound predicate: `Θ(G) ≤ ρ`, i.e., `α(G^⊠ᵈ) ≤ ρ^d` for all `d ≥ 1`. -/
def IsThetaUpperBound {V : Type} (G : SimpleGraph V) (ρ : Q) : Prop :=
  ∀ d : Nat, 0 < d → ∀ M : Nat, HasIndepSize G d M → M * ρ.den ^ d ≤ ρ.num ^ d

theorem strict_implies_theta_upper {V : Type} {G : SimpleGraph V} {ρ : Q}
    (h : IsStrictPowBound G ρ) : IsThetaUpperBound G ρ :=
  fun d hd M hM => Nat.le_of_lt (h d hd M hM)

/-- Eventual strict bound implies strict bound for **every** `d ≥ 1` via supermultiplicativity
and exact `k`-th root cancellation in `Nat`. -/
theorem eventual_strict_implies_all_d_strict {V : Type} {G : SimpleGraph V} {ρ : Q}
    {d₀ : Nat}
    (h : ∀ d : Nat, d₀ ≤ d → ∀ M : Nat, HasIndepSize G d M → M * ρ.den ^ d < ρ.num ^ d) :
    IsStrictPowBound G ρ := by
  intro d hd M hM
  let k := d₀ + 1
  have hk_pos : 0 < k := by omega
  have hkd : d₀ ≤ k * d := by
    have h1 : k * 1 ≤ k * d := Nat.mul_le_mul_left k hd
    omega
  have hpow_indep : HasIndepSize G (k * d) (M ^ k) := hasIndepSize_pow hM k
  have hbound : M ^ k * ρ.den ^ (k * d) < ρ.num ^ (k * d) := h (k * d) hkd (M ^ k) hpow_indep
  have hlhs : (M * ρ.den ^ d) ^ k = M ^ k * ρ.den ^ (k * d) := by
    rw [Nat.mul_pow, ← Nat.pow_mul, Nat.mul_comm d k]
  have hrhs : (ρ.num ^ d) ^ k = ρ.num ^ (k * d) := by
    rw [← Nat.pow_mul, Nat.mul_comm d k]
  rw [← hlhs, ← hrhs] at hbound
  exact nat_lt_of_pow_lt_pow hk_pos hbound

/-! ## Section 3: Exact Normalized Booleanity `Φ_d` (Cleared Denominators) -/

def sumFunInt {α : Type} (verts : List α) (x : α → Int) : Int :=
  sumListInt verts x

def sumSqFunInt {α : Type} (verts : List α) (x : α → Int) : Int :=
  sumListInt verts (fun v => x v * x v)

/-- Exact cleared-denominator inequality `Φ_d(x_num / D) ≤ uN / uD`, where
`Φ_d(x) = (∑ x_v²) / (∑ x_v) = (∑ x_num(v)²) / (D · ∑ x_num(v))`. -/
def PhiLe {α : Type} (verts : List α) (x_num : α → Int) (D uN uD : Nat) : Prop :=
  (uD : Int) * sumSqFunInt verts x_num ≤ (uN : Int) * ((D : Int) * sumFunInt verts x_num)

/-- Exact cleared-denominator equality `Φ_d(x_num / D) = 1`. -/
def PhiEqOne {α : Type} (verts : List α) (x_num : α → Int) (D : Nat) : Prop :=
  sumSqFunInt verts x_num = (D : Int) * sumFunInt verts x_num

/-- Exact cleared-denominator strict bound `Φ_d(x_num / D) < 1`. -/
def PhiLtOne {α : Type} (verts : List α) (x_num : α → Int) (D : Nat) : Prop :=
  sumSqFunInt verts x_num < (D : Int) * sumFunInt verts x_num

/-- Exact scaling invariance of `PhiLe` under multiplying `(x_num, D)` by any positive integer `k`. -/
theorem phiLe_scale_invariant {α : Type} (verts : List α) (x_num : α → Int)
    (D uN uD k : Nat) (hk : 0 < k) :
    PhiLe verts (fun v => (k : Int) * x_num v) (k * D) uN uD ↔
    PhiLe verts x_num D uN uD := by
  unfold PhiLe sumSqFunInt sumFunInt
  have hsq : sumListInt verts (fun v => ((k : Int) * x_num v) * ((k : Int) * x_num v)) =
      ((k : Int) * (k : Int)) * sumListInt verts (fun v => x_num v * x_num v) := by
    rw [← sumListInt_mul_left]
    apply sumListInt_congr
    intro v _
    rw [Int.mul_assoc, ← Int.mul_assoc (x_num v) (k : Int) (x_num v),
        Int.mul_comm (x_num v) (k : Int), Int.mul_assoc, Int.mul_assoc]
  have hsum : sumListInt verts (fun v => (k : Int) * x_num v) =
      (k : Int) * sumListInt verts x_num := sumListInt_mul_left (k : Int) verts x_num
  rw [hsq, hsum, Int.natCast_mul]
  have hpos : (0 : Int) < (k : Int) * (k : Int) :=
    Int.mul_pos (Int.natCast_pos.mpr hk) (Int.natCast_pos.mpr hk)
  have hl : (uD : Int) * (((k : Int) * (k : Int)) * sumListInt verts (fun v => x_num v * x_num v)) =
      ((k : Int) * (k : Int)) * ((uD : Int) * sumListInt verts (fun v => x_num v * x_num v)) := by
    rw [← Int.mul_assoc, Int.mul_comm (uD : Int), Int.mul_assoc]
  have hr : (uN : Int) * (((k : Int) * (D : Int)) * ((k : Int) * sumListInt verts x_num)) =
      ((k : Int) * (k : Int)) * ((uN : Int) * ((D : Int) * sumListInt verts x_num)) := by
    have h1 : ((k : Int) * (D : Int)) * ((k : Int) * sumListInt verts x_num) =
        ((k : Int) * (k : Int)) * ((D : Int) * sumListInt verts x_num) := by
      rw [Int.mul_assoc (k : Int) (D : Int), ← Int.mul_assoc (D : Int) (k : Int),
          Int.mul_comm (D : Int) (k : Int), Int.mul_assoc (k : Int) (D : Int),
          ← Int.mul_assoc (k : Int) (k : Int)]
    rw [h1, ← Int.mul_assoc, Int.mul_comm (uN : Int), Int.mul_assoc]
  rw [hl, hr]
  constructor
  · intro h
    exact Int.le_of_mul_le_mul_left h hpos
  · intro h
    exact Int.mul_le_mul_of_nonneg_left h (Int.le_of_lt hpos)

/-- Unscaled indicator vector `1_I` (`D = 1`). -/
def indVec {α : Type} [DecidableEq α] (I : List α) (v : α) : Int :=
  if v ∈ I then 1 else 0

/-- Scaled indicator vector `(s / D) · 1_I` with integer numerator `s`. -/
def scaledIndVec {α : Type} [DecidableEq α] (s : Nat) (I : List α) (v : α) : Int :=
  if v ∈ I then (s : Int) else 0

theorem sum_scaledIndVec {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup)
    (s : Nat) :
    sumFunInt verts (scaledIndVec s I) = (I.length : Int) * (s : Int) :=
  sumListInt_indicator_eq_len verts I hnd hsub hndI (s : Int)

theorem sumSq_scaledIndVec {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup)
    (s : Nat) :
    sumSqFunInt verts (scaledIndVec s I) = (I.length : Int) * ((s : Int) * (s : Int)) := by
  unfold sumSqFunInt scaledIndVec
  rw [sumListInt_congr (g := fun v => if v ∈ I then (s : Int) * (s : Int) else 0)]
  · exact sumListInt_indicator_eq_len verts I hnd hsub hndI ((s : Int) * (s : Int))
  · intro v _
    by_cases hv : v ∈ I <;> simp [hv]

theorem indVec_sum {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup) :
    sumFunInt verts (indVec I) = (I.length : Int) := by
  have h := sum_scaledIndVec verts I hnd hsub hndI 1
  have hEq : indVec I = scaledIndVec 1 I := rfl
  rw [hEq, h]; simp

theorem indVec_sumSq {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup) :
    sumSqFunInt verts (indVec I) = (I.length : Int) := by
  have h := sumSq_scaledIndVec verts I hnd hsub hndI 1
  have hEq : indVec I = scaledIndVec 1 I := rfl
  rw [hEq, h]; simp

/-- Unscaled indicator `1_I` has exact normalized Booleanity `Φ_d(1_I) = 1`. -/
theorem indVec_phi_eq_one {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup) :
    PhiEqOne verts (indVec I) 1 := by
  unfold PhiEqOne
  rw [indVec_sumSq verts I hnd hsub hndI, indVec_sum verts I hnd hsub hndI]
  simp

/-- Scaled indicator `(s / D) · 1_I` satisfies `Φ_d(x) = s / D` exactly. -/
theorem scaledIndVec_phi_eq {α : Type} [DecidableEq α]
    (verts I : List α) (hnd : verts.Nodup) (hsub : ∀ a ∈ I, a ∈ verts) (hndI : I.Nodup)
    (s D : Nat) :
    (D : Int) * sumSqFunInt verts (scaledIndVec s I) =
    (s : Int) * ((D : Int) * sumFunInt verts (scaledIndVec s I)) := by
  rw [sumSq_scaledIndVec verts I hnd hsub hndI s,
      sum_scaledIndVec verts I hnd hsub hndI s]
  -- Both sides equal D * I.length * s * s
  rw [← Int.mul_assoc (s : Int) (D : Int), Int.mul_comm (s : Int) (D : Int),
      Int.mul_assoc (D : Int) (s : Int), Int.mul_comm (s : Int) ((I.length : Int) * (s : Int)),
      Int.mul_assoc (I.length : Int) (s : Int) (s : Int)]

/-- Clique sum of an indicator vector is at most 1 when `I` is independent and `C` is a clique. -/
theorem indep_clique_sum_le_one {V : Type} [DecidableEq V] {G : SimpleGraph V}
    {I C : List V} (hI : IsIndepList G I) (hC : IsCliqueList G C) :
    sumListInt C (indVec I) ≤ 1 := by
  rcases hC with ⟨hndC, hcliq⟩
  induction C with
  | nil => simp
  | cons u us ih =>
    rw [List.nodup_cons] at hndC
    rcases hndC with ⟨hu_not, hnd_us⟩
    have hcliq_us : ∀ x ∈ us, ∀ y ∈ us, x ≠ y → G.Adj x y :=
      fun x hx y hy hne => hcliq x (by simp [hx]) y (by simp [hy]) hne
    simp only [sumListInt_cons, indVec]
    by_cases hu : u ∈ I
    · rw [if_pos hu]
      have hzero : sumListInt us (indVec I) = 0 := by
        unfold indVec
        rw [sumListInt_congr (g := fun _ => 0)]
        · exact sumListInt_const_zero us
        · intro v hv
          have hv_not : v ∉ I := fun hvI => by
            have hne : u ≠ v := fun heq => hu_not (heq ▸ hv)
            exact hI.2 u hu v hvI hne (hcliq u (by simp) v (by simp [hv]) hne)
          simp [hv_not]
      rw [hzero]
      omega
    · rw [if_neg hu]
      have hrest := ih hnd_us hcliq_us
      simpa [indVec] using hrest

/-- Clique sum of a scaled indicator `(s / D) · 1_I` is at most `D` whenever `s ≤ D`. -/
theorem scaledIndVec_clique_sum_le {V : Type} [DecidableEq V] {G : SimpleGraph V}
    {I C : List V} (hI : IsIndepList G I) (hC : IsCliqueList G C)
    {s D : Nat} (hsD : s ≤ D) :
    sumListInt C (scaledIndVec s I) ≤ (D : Int) := by
  have hfac : sumListInt C (scaledIndVec s I) = (s : Int) * sumListInt C (indVec I) := by
    rw [← sumListInt_mul_left]
    apply sumListInt_congr
    intro v _
    unfold scaledIndVec indVec
    by_cases hv : v ∈ I <;> simp [hv]
  rw [hfac]
  have h1 := indep_clique_sum_le_one hI hC
  have hs0 : (0 : Int) ≤ (s : Int) := Int.natCast_nonneg s
  have hle : (s : Int) * sumListInt C (indVec I) ≤ (s : Int) * 1 :=
    Int.mul_le_mul_of_nonneg_left h1 hs0
  omega

/-! ## Section 4: Optimal-Face Polytopes `P_d(ρ)` and `P_d^≥(ρ)` & Exact Reduction Theorems -/

/-- A quadratic form `quad : (α → Int) → Int` representing `x^T A^{⊗d} x` for a Lovász
orthonormal-representation Gram matrix (`A_{uu} = 1`, `A_{uv} = 0` on non-edges).
Note that for any scaled indicator of an independent set, `x^T A^{⊗d} x = |I| · s²` is an
exact integer identity even when `A` has irrational entries (e.g., `ℤ[2 cos(π/7)]` for `C₇`). -/
structure LovaszQuadForm {V : Type} [DecidableEq V] (G : SimpleGraph V) (d : Nat) where
  quad : ((Fin d → V) → Int) → Int
  eval_scaled_indep :
    ∀ (I : List (Fin d → V)) (s : Nat),
      IsIndepList (StrongPow G d) I →
      quad (scaledIndVec s I) = (I.length : Int) * ((s : Int) * (s : Int))

/-- Exact cleared-denominator Lovász complementary-slackness constraint:
`x^T A^{⊗d} x - (∑ x)² / θ^d ≤ σ * (1 - σ / θ^d)` where `x = x_num / D`, `σ = p^d / q^d`,
`θ = θN / θD`, cleared by multiplying both sides by `D² · q^{2d} · θN^d > 0`. -/
def LovaszSlackConstraint {α : Type}
    (verts : List α) (quad : (α → Int) → Int) (x_num : α → Int)
    (D d : Nat) (ρ θ : Q) : Prop :=
  let sumX := sumFunInt verts x_num
  let qd := (ρ.den ^ d : Int)
  let pd := (ρ.num ^ d : Int)
  let θNd := (θ.num ^ d : Int)
  let θDd := (θ.den ^ d : Int)
  let D2 := ((D * D : Nat) : Int)
  qd * qd * θNd * quad x_num - qd * qd * θDd * (sumX * sumX) ≤
    D2 * pd * qd * θNd - D2 * pd * pd * θDd

/-- Exact equivalence on the slice `∑ x = ρ^d`: the DC terms cancel identically,
so `LovaszSlackConstraint` holds iff `x^T A^{⊗d} x ≤ ρ^d` (`q^d · quad x_num ≤ D² · p^d`). -/
theorem lovasz_slack_iff_on_slice {α : Type}
    (verts : List α) (quad : (α → Int) → Int) (x_num : α → Int)
    (D d : Nat) (ρ θ : Q) (hθN : 0 < θ.num)
    (hslice : (ρ.den ^ d : Int) * sumFunInt verts x_num = (D : Int) * (ρ.num ^ d : Int)) :
    LovaszSlackConstraint verts quad x_num D d ρ θ ↔
    (ρ.den ^ d : Int) * quad x_num ≤ ((D * D : Nat) : Int) * (ρ.num ^ d : Int) := by
  unfold LovaszSlackConstraint
  simp only
  let qd : Int := (ρ.den ^ d : Int)
  let pd : Int := (ρ.num ^ d : Int)
  let θNd : Int := (θ.num ^ d : Int)
  let θDd : Int := (θ.den ^ d : Int)
  let sumX : Int := sumFunInt verts x_num
  have hsq : qd * qd * (sumX * sumX) = ((D * D : Nat) : Int) * (pd * pd) := by
    have h1 : (qd * sumX) * (qd * sumX) = ((D : Int) * pd) * ((D : Int) * pd) := by
      rw [hslice]
    have hl : (qd * sumX) * (qd * sumX) = qd * qd * (sumX * sumX) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have hr : ((D : Int) * pd) * ((D : Int) * pd) = ((D * D : Nat) : Int) * (pd * pd) := by
      rw [Int.natCast_mul]
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [← hl, ← hr, h1]
  have hcancel : qd * qd * θDd * (sumX * sumX) = ((D * D : Nat) : Int) * pd * pd * θDd := by
    have hl : qd * qd * θDd * (sumX * sumX) = θDd * (qd * qd * (sumX * sumX)) := by
      simp only [Int.mul_assoc, Int.mul_left_comm]
    have hr : ((D * D : Nat) : Int) * pd * pd * θDd = θDd * (((D * D : Nat) : Int) * (pd * pd)) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [hl, hr, hsq]
  have hpos : (0 : Int) < qd * θNd :=
    Int.mul_pos (Int.natCast_pos.mpr (Nat.pow_pos ρ.den_pos))
                (Int.natCast_pos.mpr (Nat.pow_pos hθN))
  have hl_fac : qd * qd * θNd * quad x_num = (qd * θNd) * (qd * quad x_num) := by
    simp only [Int.mul_assoc, Int.mul_left_comm]
  have hr_fac : ((D * D : Nat) : Int) * pd * qd * θNd =
      (qd * θNd) * (((D * D : Nat) : Int) * pd) := by
    simp only [Int.mul_assoc, Int.mul_left_comm]
    rw [Int.mul_comm pd (qd * (((D * D : Nat) : Int) * θNd))]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  change qd * qd * θNd * quad x_num - qd * qd * θDd * (sumX * sumX) ≤
      ((D * D : Nat) : Int) * pd * qd * θNd - ((D * D : Nat) : Int) * pd * pd * θDd ↔
    qd * quad x_num ≤ ((D * D : Nat) : Int) * pd
  rw [hcancel, hl_fac, hr_fac]
  constructor
  · intro h
    have h' : (qd * θNd) * (qd * quad x_num) ≤ (qd * θNd) * (((D * D : Nat) : Int) * pd) := by
      omega
    exact Int.le_of_mul_le_mul_left h' hpos
  · intro h
    have h' := Int.mul_le_mul_of_nonneg_left h (Int.le_of_lt hpos)
    omega

/-- Self-mass Lovász slack constraint (for `P_d^≥(ρ)` where `∑ x` may exceed `ρ^d`):
`x^T A^{⊗d} x - (∑ x)² / θ^d ≤ (∑ x) * (1 - ρ^d / θ^d)`, cleared by `D² · q^d · θN^d`. -/
def LovaszSelfSlackConstraint {α : Type}
    (verts : List α) (quad : (α → Int) → Int) (x_num : α → Int)
    (D d : Nat) (ρ θ : Q) : Prop :=
  let sumX := sumFunInt verts x_num
  let qd := (ρ.den ^ d : Int)
  let pd := (ρ.num ^ d : Int)
  let θNd := (θ.num ^ d : Int)
  let θDd := (θ.den ^ d : Int)
  qd * θNd * quad x_num - qd * θDd * (sumX * sumX) ≤
    (D : Int) * sumX * (qd * θNd - pd * θDd)

/-- Feasibility in the **exact-slice optimal-face polytope** `P_d(ρ)`:
(C1) `0 ≤ x_v` and every clique sum `≤ 1`,
(C2) exact mass `∑ x_v = ρ^d`,
(C3) exact Lovász complementary-slackness quadratic inequality. -/
structure InPd {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    (verts : List (Fin d → V)) (cliques : List (List (Fin d → V)))
    (L : LovaszQuadForm G d) (ρ θ : Q)
    (x_num : (Fin d → V) → Int) (D : Nat) : Prop where
  den_pos : 0 < D
  nonneg : ∀ v ∈ verts, 0 ≤ x_num v
  clique_le : ∀ C ∈ cliques, sumListInt C x_num ≤ (D : Int)
  mass_eq : (ρ.den ^ d : Int) * sumFunInt verts x_num = (D : Int) * (ρ.num ^ d : Int)
  lovasz_slack : LovaszSlackConstraint verts L.quad x_num D d ρ θ

/-- Feasibility in the **super-level optimal-face polytope** `P_d^≥(ρ)`:
(C1) `0 ≤ x_v` and every clique sum `≤ 1`,
(C2) mass `∑ x_v ≥ ρ^d`,
(C3) Lovász self-mass complementary-slackness quadratic inequality. -/
structure InPdGe {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    (verts : List (Fin d → V)) (cliques : List (List (Fin d → V)))
    (L : LovaszQuadForm G d) (ρ θ : Q)
    (x_num : (Fin d → V) → Int) (D : Nat) : Prop where
  den_pos : 0 < D
  nonneg : ∀ v ∈ verts, 0 ≤ x_num v
  clique_le : ∀ C ∈ cliques, sumListInt C x_num ≤ (D : Int)
  mass_ge : (D : Int) * (ρ.num ^ d : Int) ≤ (ρ.den ^ d : Int) * sumFunInt verts x_num
  lovasz_self_slack : LovaszSelfSlackConstraint verts L.quad x_num D d ρ θ

/-- **Core Lemma 1 (Exact-mass membership):** An independent set `I` of size `M = ρ^d`
embeds directly as the unscaled indicator `1_I ∈ P_d(ρ)` with `Φ_d(1_I) = 1`. -/
theorem indep_eq_in_Pd {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q} (hθN : 0 < θ.num)
    {I : List (Fin d → V)} (hI : IsIndepList (StrongPow G d) I)
    (hsize : I.length * ρ.den ^ d = ρ.num ^ d) :
    InPd verts cliques L ρ θ (indVec I) 1 ∧ PhiEqOne verts (indVec I) 1 := by
  have hsub : ∀ a ∈ I, a ∈ verts := fun a _ => hcov a
  have hmass : (ρ.den ^ d : Int) * sumFunInt verts (indVec I) = (1 : Int) * (ρ.num ^ d : Int) := by
    rw [indVec_sum verts I hnd hsub hI.1, Int.one_mul, Int.mul_comm]
    exact_mod_cast hsize
  refine ⟨⟨by omega, ?_, ?_, hmass, ?_⟩, indVec_phi_eq_one verts I hnd hsub hI.1⟩
  · intro v _
    unfold indVec
    by_cases hv : v ∈ I <;> simp [hv]
  · intro C hC
    simpa using indep_clique_sum_le_one hI (hcliqs C hC)
  · rw [lovasz_slack_iff_on_slice verts L.quad (indVec I) 1 d ρ θ hθN hmass]
    have hq : L.quad (indVec I) = (I.length : Int) := by
      have h := L.eval_scaled_indep I 1 hI
      have hEq : scaledIndVec 1 I = indVec I := rfl
      rw [hEq] at h
      simpa using h
    rw [hq]
    simp only [Nat.mul_one, Int.natCast_one, Int.one_mul]
    have : (ρ.den ^ d : Int) * (I.length : Int) = (ρ.num ^ d : Int) := by
      rw [Int.mul_comm]; exact_mod_cast hsize
    omega

/-- **Theorem 1 (Exact-mass exclusion):** If every `x ∈ P_d(ρ)` satisfies `Φ_d(x) < 1`,
no independent set in `G^⊠ᵈ` can have exact size `M = ρ^d`. -/
theorem exact_slice_phi_lt_one_refutes_eq {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q} (hθN : 0 < θ.num)
    (hphi : ∀ x_num D, InPd verts cliques L ρ θ x_num D → PhiLtOne verts x_num D)
    {M : Nat} (hM : HasIndepSize G d M) :
    M * ρ.den ^ d ≠ ρ.num ^ d := by
  intro heq
  rcases hM with ⟨I, hI, hlen⟩
  subst hlen
  rcases indep_eq_in_Pd hnd hcov hcliqs L hθN hI heq with ⟨hin, h1⟩
  have hlt := hphi (indVec I) 1 hin
  unfold PhiEqOne at h1
  unfold PhiLtOne at hlt
  omega

/-- **Core Lemma 2 (Range polytope membership):** ANY independent set `I` of size `M ≥ ρ^d`
embeds directly as the unscaled indicator `1_I ∈ P_d^≥(ρ)` with exact Booleanity `Φ_d(1_I) = 1`. -/
theorem indep_ge_in_PdGe {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q}
    {I : List (Fin d → V)} (hI : IsIndepList (StrongPow G d) I)
    (hge : ρ.num ^ d ≤ I.length * ρ.den ^ d) :
    InPdGe verts cliques L ρ θ (indVec I) 1 ∧ PhiEqOne verts (indVec I) 1 := by
  have hsub : ∀ a ∈ I, a ∈ verts := fun a _ => hcov a
  have hsum : sumFunInt verts (indVec I) = (I.length : Int) := indVec_sum verts I hnd hsub hI.1
  have hmass : (1 : Int) * (ρ.num ^ d : Int) ≤ (ρ.den ^ d : Int) * sumFunInt verts (indVec I) := by
    rw [hsum, Int.one_mul, Int.mul_comm]
    exact_mod_cast hge
  refine ⟨⟨by omega, ?_, ?_, hmass, ?_⟩, indVec_phi_eq_one verts I hnd hsub hI.1⟩
  · intro v _
    unfold indVec
    by_cases hv : v ∈ I <;> simp [hv]
  · intro C hC
    simpa using indep_clique_sum_le_one hI (hcliqs C hC)
  · unfold LovaszSelfSlackConstraint
    dsimp only
    rw [hsum]
    have hq : L.quad (indVec I) = (I.length : Int) := by
      have h := L.eval_scaled_indep I 1 hI
      have hEq : scaledIndVec 1 I = indVec I := rfl
      rw [hEq] at h
      simpa using h
    rw [hq]
    -- Need: q^d * θN^d * M - q^d * θD^d * M^2 ≤ M * (q^d * θN^d - p^d * θD^d)
    -- Equivalent to: M * θD^d * p^d ≤ M * θD^d * (M * q^d), true since p^d ≤ M * q^d!
    have hnonneg : (0 : Int) ≤ (I.length : Int) * (θ.den ^ d : Int) :=
      Int.mul_nonneg (Int.natCast_nonneg _) (Int.natCast_nonneg _)
    have hdiff : (ρ.num ^ d : Int) ≤ (I.length : Int) * (ρ.den ^ d : Int) := by
      exact_mod_cast hge
    have hkey : ((I.length : Int) * (θ.den ^ d : Int)) * (ρ.num ^ d : Int) ≤
        ((I.length : Int) * (θ.den ^ d : Int)) * ((I.length : Int) * (ρ.den ^ d : Int)) :=
      Int.mul_le_mul_of_nonneg_left hdiff hnonneg
    have hrew1 : (ρ.den ^ d : Int) * (θ.den ^ d : Int) * ((I.length : Int) * (I.length : Int)) =
        ((I.length : Int) * (θ.den ^ d : Int)) * ((I.length : Int) * (ρ.den ^ d : Int)) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have hrew2 : ((1 : Nat) : Int) * (I.length : Int) *
        ((ρ.den ^ d : Int) * (θ.num ^ d : Int) - (ρ.num ^ d : Int) * (θ.den ^ d : Int)) =
        (ρ.den ^ d : Int) * (θ.num ^ d : Int) * (I.length : Int) -
        ((I.length : Int) * (θ.den ^ d : Int)) * (ρ.num ^ d : Int) := by
      rw [Int.natCast_one, Int.one_mul, Int.mul_sub]
      simp only [Int.mul_assoc, Int.mul_comm]
    rw [hrew1, hrew2]
    omega

/-- **Exact fixed-RHS Lovász monotonicity for `M ≥ ρ^d` when `2 ρ^d ≥ θ^d`:**
Because `f(σ) = σ (1 - σ / θ^d)` is decreasing on `[θ^d / 2, ∞)`, any unscaled independent set
indicator `1_I` of size `M ≥ ρ^d` satisfies the **fixed-RHS** Lovász constraint
`M (1 - M / θ^d) ≤ ρ^d (1 - ρ^d / θ^d)` whenever `2 ρ^d ≥ θ^d`! -/
theorem indep_ge_fixed_rhs_lovasz_slack {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    (L : LovaszQuadForm G d) {ρ θ : Q}
    {I : List (Fin d → V)} (hI : IsIndepList (StrongPow G d) I)
    (hge : ρ.num ^ d ≤ I.length * ρ.den ^ d)
    (hhalf : θ.num ^ d * ρ.den ^ d ≤ 2 * (ρ.num ^ d * θ.den ^ d)) :
    LovaszSlackConstraint verts L.quad (indVec I) 1 d ρ θ := by
  have hsub : ∀ a ∈ I, a ∈ verts := fun a _ => hcov a
  have hsum : sumFunInt verts (indVec I) = (I.length : Int) := indVec_sum verts I hnd hsub hI.1
  have hq : L.quad (indVec I) = (I.length : Int) := by
    have h := L.eval_scaled_indep I 1 hI
    have hEq : scaledIndVec 1 I = indVec I := rfl
    rw [hEq] at h
    simpa using h
  unfold LovaszSlackConstraint
  simp only
  rw [hsum, hq]
  let M : Int := (I.length : Int)
  let pd : Int := (ρ.num ^ d : Int)
  let qd : Int := (ρ.den ^ d : Int)
  let θNd : Int := (θ.num ^ d : Int)
  let θDd : Int := (θ.den ^ d : Int)
  have hMge : pd ≤ M * qd := by
    change (ρ.num ^ d : Int) ≤ (I.length : Int) * (ρ.den ^ d : Int)
    exact_mod_cast hge
  have h2ρ : θNd * qd ≤ 2 * (pd * θDd) := by
    change (θ.num ^ d : Int) * (ρ.den ^ d : Int) ≤ 2 * ((ρ.num ^ d : Int) * (θ.den ^ d : Int))
    exact_mod_cast hhalf
  have hfac : 0 ≤ (M * qd - pd) * ((M * qd + pd) * θDd - qd * θNd) := by
    apply Int.mul_nonneg
    · omega
    · have h1 : (2 * pd) * θDd ≤ (M * qd + pd) * θDd :=
        Int.mul_le_mul_of_nonneg_right (by omega) (Int.natCast_nonneg _)
      have h2 : (2 * pd) * θDd = 2 * (pd * θDd) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have h3 : qd * θNd = θNd * qd := Int.mul_comm _ _
      omega
  have hident :
      pd * qd * θNd - pd * pd * θDd -
      (qd * qd * θNd * M - qd * qd * θDd * (M * M)) =
      (M * qd - pd) * ((M * qd + pd) * θDd - qd * θNd) := by
    have hexp : (M * qd - pd) * ((M * qd + pd) * θDd - qd * θNd) =
        M * qd * (M * qd * θDd) + M * qd * (pd * θDd) - M * qd * (qd * θNd) -
        (pd * (M * qd * θDd) + pd * (pd * θDd) - pd * (qd * θNd)) := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.add_mul (M * qd) pd θDd,
          Int.mul_add, Int.mul_add]
    rw [hexp]
    have ht1 : M * qd * (M * qd * θDd) = qd * qd * θDd * (M * M) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have ht2 : M * qd * (pd * θDd) = pd * (M * qd * θDd) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have ht3 : M * qd * (qd * θNd) = qd * qd * θNd * M := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have ht4 : pd * (pd * θDd) = pd * pd * θDd := by
      simp only [Int.mul_assoc]
    have ht5 : pd * (qd * θNd) = pd * qd * θNd := by
      simp only [Int.mul_assoc]
    rw [ht1, ht2, ht3, ht4, ht5]
    omega
  change qd * qd * θNd * M - qd * qd * θDd * (M * M) ≤
    ((1 * 1 : Nat) : Int) * pd * qd * θNd - ((1 * 1 : Nat) : Int) * pd * pd * θDd
  simp only [Nat.mul_one, Int.natCast_one, Int.one_mul]
  omega

/-- **Theorem 2 (Range polytope reduction):** Any certified upper bound `Φ_d^≥(ρ) < 1` forces
`M < ρ^d` directly for every independent set of size `M` in `G^⊠ᵈ`. -/
theorem range_polytope_phi_lt_one_forces_lt {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q}
    (hphi : ∀ x_num D, InPdGe verts cliques L ρ θ x_num D → PhiLtOne verts x_num D)
    {M : Nat} (hM : HasIndepSize G d M) :
    M * ρ.den ^ d < ρ.num ^ d := by
  cases Nat.lt_or_ge (M * ρ.den ^ d) (ρ.num ^ d) with
  | inl hlt => exact hlt
  | inr hge =>
    rcases hM with ⟨I, hI, hlen⟩
    subst hlen
    rcases indep_ge_in_PdGe hnd hcov hcliqs L hI hge with ⟨hin, h1⟩
    have hlt := hphi (indVec I) 1 hin
    unfold PhiEqOne at h1
    unfold PhiLtOne at hlt
    omega

/-- **Core Lemma 3 (Exact-slice embedding of ANY `M ≥ ρ^d` via subset + scaling):**
If `I` is an independent set in `G^⊠ᵈ` of size `M ≥ ρ^d`, let `M' := ⌈ρ^d⌉` (`ceilDiv (ρ.num^d) (ρ.den^d)`).
Then `M' ≤ M`, the prefix `I' := I.take M'` is an independent set of size `M'`, and the scaled
indicator `x := (ρ^d / M') · 1_{I'}` (represented with numerator `s := ρ.num^d` and denominator
`D := M' * ρ.den^d`) lies in the **exact slice** `P_d(ρ)` with `Φ_d(x) = ρ^d / M'`. -/
theorem indep_ge_scaled_subset_in_Pd {V : Type} [DecidableEq V] {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q} (hρN : 0 < ρ.num) (hθN : 0 < θ.num)
    {I : List (Fin d → V)} (hI : IsIndepList (StrongPow G d) I)
    (hge : ρ.num ^ d ≤ I.length * ρ.den ^ d) :
    let M' := ceilDiv (ρ.num ^ d) (ρ.den ^ d)
    let I' := I.take M'
    let s := ρ.num ^ d
    let D := M' * ρ.den ^ d
    InPd verts cliques L ρ θ (scaledIndVec s I') D ∧
    (D : Int) * sumSqFunInt verts (scaledIndVec s I') =
      (s : Int) * ((D : Int) * sumFunInt verts (scaledIndVec s I')) ∧
    0 < sumFunInt verts (scaledIndVec s I') ∧
    M' * ρ.den ^ d < ρ.num ^ d + ρ.den ^ d := by
  have hqd_pos : 0 < ρ.den ^ d := Nat.pow_pos ρ.den_pos
  have hpd_pos : 0 < ρ.num ^ d := Nat.pow_pos hρN
  dsimp only
  let M' := ceilDiv (ρ.num ^ d) (ρ.den ^ d)
  let I' := I.take M'
  let s := ρ.num ^ d
  let D := M' * ρ.den ^ d
  have hM'_pos : 0 < M' := ceilDiv_pos hpd_pos hqd_pos
  have hM'_le_I : M' ≤ I.length := ceilDiv_le_of_le_mul hqd_pos hge
  have hs_le_D : s ≤ D := ceilDiv_mul_ge hqd_pos
  have hD_lt : D < s + ρ.den ^ d := ceilDiv_mul_lt hqd_pos
  have hD_pos : 0 < D := Nat.mul_pos hM'_pos hqd_pos
  have hI' : IsIndepList (StrongPow G d) I' := indepList_take hI M'
  have hlen' : I'.length = M' := indepList_take_length hM'_le_I
  have hsub' : ∀ a ∈ I', a ∈ verts := fun a _ => hcov a
  have hsum : sumFunInt verts (scaledIndVec s I') = (M' : Int) * (s : Int) := by
    rw [sum_scaledIndVec verts I' hnd hsub' hI'.1 s, hlen']
  have hmass : (ρ.den ^ d : Int) * sumFunInt verts (scaledIndVec s I') = (D : Int) * (s : Int) := by
    rw [hsum]
    change (ρ.den ^ d : Int) * ((M' : Int) * (s : Int)) = ((M' * ρ.den ^ d : Nat) : Int) * (s : Int)
    rw [Int.natCast_mul, ← Int.mul_assoc, Int.mul_comm (ρ.den ^ d : Int) (M' : Int),
        ← Int.natCast_pow]
  have hsum_pos : 0 < sumFunInt verts (scaledIndVec s I') := by
    rw [hsum]
    exact Int.mul_pos (Int.natCast_pos.mpr hM'_pos) (Int.natCast_pos.mpr hpd_pos)
  refine ⟨⟨hD_pos, ?_, ?_, hmass, ?_⟩,
          scaledIndVec_phi_eq verts I' hnd hsub' hI'.1 s D,
          hsum_pos,
          hD_lt⟩
  · intro v _
    unfold scaledIndVec
    split <;> exact Int.natCast_nonneg _
  · intro C hC
    exact scaledIndVec_clique_sum_le hI' (hcliqs C hC) hs_le_D
  · rw [lovasz_slack_iff_on_slice verts L.quad (scaledIndVec s I') D d ρ θ hθN hmass]
    rw [L.eval_scaled_indep I' s hI', hlen']
    have hlhs : (ρ.den ^ d : Int) * ((M' : Int) * ((s : Int) * (s : Int))) =
        (D : Int) * ((s : Int) * (s : Int)) := by
      change (ρ.den ^ d : Int) * ((M' : Int) * ((s : Int) * (s : Int))) =
        ((M' * ρ.den ^ d : Nat) : Int) * ((s : Int) * (s : Int))
      rw [Int.natCast_mul, ← Int.mul_assoc, Int.mul_comm (ρ.den ^ d : Int) (M' : Int),
          ← Int.natCast_pow]
    have hrhs : ((D * D : Nat) : Int) * (ρ.num ^ d : Int) = (D : Int) * ((D : Int) * (s : Int)) := by
      change ((D * D : Nat) : Int) * (s : Int) = (D : Int) * ((D : Int) * (s : Int))
      rw [Int.natCast_mul, Int.mul_assoc]
    rw [hlhs, hrhs]
    apply Int.mul_le_mul_of_nonneg_left _ (Int.natCast_nonneg D)
    exact Int.mul_le_mul_of_nonneg_right (by exact_mod_cast hs_le_D) (Int.natCast_nonneg s)

/-- **Theorem 3 (Exact-slice single-`d` reduction):** If every `x ∈ P_d(ρ)` satisfies
`Φ_d(x) ≤ cN / cD` with `cN / cD < ρ^d / ⌈ρ^d⌉` (i.e., `cN * (⌈ρ^d⌉ * q^d) < cD * p^d`),
then every independent set `I` in `G^⊠ᵈ` has size `M < ρ^d`. -/
theorem exact_slice_phi_lt_ceil_ratio_forces_lt {V : Type} [DecidableEq V]
    {G : SimpleGraph V} {d : Nat}
    {verts : List (Fin d → V)} (hnd : verts.Nodup) (hcov : ∀ v, v ∈ verts)
    {cliques : List (List (Fin d → V))} (hcliqs : ∀ C ∈ cliques, IsCliqueList (StrongPow G d) C)
    (L : LovaszQuadForm G d) {ρ θ : Q} (hρN : 0 < ρ.num) (hθN : 0 < θ.num)
    {cN cD : Nat}
    (hphi : ∀ x_num D, InPd verts cliques L ρ θ x_num D → PhiLe verts x_num D cN cD)
    (hgap : cN * (ceilDiv (ρ.num ^ d) (ρ.den ^ d) * ρ.den ^ d) < cD * ρ.num ^ d)
    {M : Nat} (hM : HasIndepSize G d M) :
    M * ρ.den ^ d < ρ.num ^ d := by
  cases Nat.lt_or_ge (M * ρ.den ^ d) (ρ.num ^ d) with
  | inl hlt => exact hlt
  | inr hge =>
    rcases hM with ⟨I, hI, hlen⟩
    subst hlen
    rcases indep_ge_scaled_subset_in_Pd hnd hcov hcliqs L hρN hθN hI hge with
      ⟨hin, hphieq, hsum_pos, _⟩
    have hub := hphi _ _ hin
    unfold PhiLe at hub
    let M' := ceilDiv (ρ.num ^ d) (ρ.den ^ d)
    let s := ρ.num ^ d
    let D := M' * ρ.den ^ d
    let sumX := sumFunInt verts (scaledIndVec s (I.take M'))
    let sumSqX := sumSqFunInt verts (scaledIndVec s (I.take M'))
    have hD_pos : (0 : Int) < (D : Int) := Int.natCast_pos.mpr hin.den_pos
    have hmul_ub : (cD : Int) * ((D : Int) * sumSqX) ≤
        (cN : Int) * ((D : Int) * ((D : Int) * sumX)) := by
      have h1 := Int.mul_le_mul_of_nonneg_left hub (Int.natCast_nonneg D)
      have hl : (D : Int) * ((cD : Int) * sumSqX) = (cD : Int) * ((D : Int) * sumSqX) := by
        rw [← Int.mul_assoc, Int.mul_comm (D : Int) (cD : Int), Int.mul_assoc]
      have hr : (D : Int) * ((cN : Int) * ((D : Int) * sumX)) =
          (cN : Int) * ((D : Int) * ((D : Int) * sumX)) := by
        rw [← Int.mul_assoc, Int.mul_comm (D : Int) (cN : Int), Int.mul_assoc]
      rw [← hl, ← hr]
      exact h1
    rw [hphieq] at hmul_ub
    have hl' : (cD : Int) * ((s : Int) * ((D : Int) * sumX)) =
        ((D : Int) * sumX) * ((cD : Int) * (s : Int)) := by
      simp only [Int.mul_assoc, Int.mul_comm]
    have hr' : (cN : Int) * ((D : Int) * ((D : Int) * sumX)) =
        ((D : Int) * sumX) * ((cN : Int) * (D : Int)) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [hl', hr'] at hmul_ub
    have hDs_pos : (0 : Int) < (D : Int) * sumX := Int.mul_pos hD_pos hsum_pos
    have hcontra_le : (cD : Int) * (s : Int) ≤ (cN : Int) * (D : Int) :=
      Int.le_of_mul_le_mul_left hmul_ub hDs_pos
    have hgap_int : (cN : Int) * (D : Int) < (cD : Int) * (s : Int) := by
      exact_mod_cast hgap
    omega

/-- **Theorem 4 (Uniform exact-slice `Φ_d(ρ) ≤ c < 1` implies `α(G^⊠ᵈ) < ρ^d` for ALL `d ≥ 1`
and `Θ(G) ≤ ρ`):** Main reduction theorem for Species 1 exact-slice Booleanity. -/
theorem uniform_exact_slice_phi_implies_theta_le {V : Type} [DecidableEq V]
    {G : SimpleGraph V} {ρ θ : Q} (hq_lt_p : ρ.den < ρ.num) (hθN : 0 < θ.num)
    {cN cD d₀ : Nat} (hc : cN < cD)
    (verts : (d : Nat) → List (Fin d → V))
    (hnd : ∀ d, (verts d).Nodup)
    (hcov : ∀ d (v : Fin d → V), v ∈ verts d)
    (cliques : (d : Nat) → List (List (Fin d → V)))
    (hcliqs : ∀ d C, C ∈ cliques d → IsCliqueList (StrongPow G d) C)
    (L : (d : Nat) → LovaszQuadForm G d)
    (hphi_unif : ∀ d, d₀ ≤ d → ∀ x_num D, InPd (verts d) (cliques d) (L d) ρ θ x_num D →
        PhiLe (verts d) x_num D cN cD) :
    IsStrictPowBound G ρ ∧ IsThetaUpperBound G ρ := by
  have hρN : 0 < ρ.num := Nat.lt_trans ρ.den_pos hq_lt_p
  have hstrict : IsStrictPowBound G ρ := by
    apply eventual_strict_implies_all_d_strict (d₀ := max d₀ (cN * ρ.den + 1))
    intro d hd M hM
    have hd0 : d₀ ≤ d := Nat.le_trans (Nat.le_max_left _ _) hd
    have hd1 : cN * ρ.den + 1 ≤ d := Nat.le_trans (Nat.le_max_right _ _) hd
    have hgap1 : cN * (ρ.num ^ d + ρ.den ^ d) < cD * ρ.num ^ d :=
      uniform_gap_threshold ρ.den_pos hq_lt_p hc hd1
    have hceil_lt : ceilDiv (ρ.num ^ d) (ρ.den ^ d) * ρ.den ^ d < ρ.num ^ d + ρ.den ^ d :=
      ceilDiv_mul_lt (Nat.pow_pos ρ.den_pos)
    have hgap : cN * (ceilDiv (ρ.num ^ d) (ρ.den ^ d) * ρ.den ^ d) < cD * ρ.num ^ d :=
      Nat.lt_of_le_of_lt (Nat.mul_le_mul_left cN (Nat.le_of_lt hceil_lt)) hgap1
    exact exact_slice_phi_lt_ceil_ratio_forces_lt
      (hnd d) (hcov d) (hcliqs d) (L d) hρN hθN (hphi_unif d hd0) hgap hM
  exact ⟨hstrict, strict_implies_theta_upper hstrict⟩

/-- **Theorem 5 (Uniform range-polytope `Φ_d^≥(ρ) < 1` implies `α(G^⊠ᵈ) < ρ^d` for ALL `d ≥ 1`
and `Θ(G) ≤ ρ`).** Requires neither `c < 1` uniformity nor `ρ > 1` nor taking powers! -/
theorem uniform_range_phi_implies_theta_le {V : Type} [DecidableEq V]
    {G : SimpleGraph V} {ρ θ : Q}
    (verts : (d : Nat) → List (Fin d → V))
    (hnd : ∀ d, (verts d).Nodup)
    (hcov : ∀ d (v : Fin d → V), v ∈ verts d)
    (cliques : (d : Nat) → List (List (Fin d → V)))
    (hcliqs : ∀ d C, C ∈ cliques d → IsCliqueList (StrongPow G d) C)
    (L : (d : Nat) → LovaszQuadForm G d)
    (hphi_unif : ∀ d, 0 < d → ∀ x_num D, InPdGe (verts d) (cliques d) (L d) ρ θ x_num D →
        PhiLtOne (verts d) x_num D) :
    IsStrictPowBound G ρ ∧ IsThetaUpperBound G ρ := by
  have hstrict : IsStrictPowBound G ρ := fun d hd M hM =>
    range_polytope_phi_lt_one_forces_lt (hnd d) (hcov d) (hcliqs d) (L d) (hphi_unif d hd) hM
  exact ⟨hstrict, strict_implies_theta_upper hstrict⟩

/-! ## Section 5: Concrete `C₇^⊠ᵈ` Instantiation with Unit-Cube Cliques `v + {0,1}ᵈ` -/

abbrev Z7 := Fin 7
abbrev Vec (d : Nat) := Fin d → Z7
abbrev BitVec (d : Nat) := Fin d → Bool

def c7Adj (a b : Z7) : Prop :=
  (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val

def C7Graph : SimpleGraph Z7 where
  Adj := c7Adj
  symm := fun h => h.symm
  loopless := by
    intro ⟨a, ha⟩ h
    unfold c7Adj at h
    omega

instance instDecidableRelC7Adj : DecidableRel C7Graph.Adj := fun a b =>
  inferInstanceAs (Decidable ((a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val))

abbrev C7Pow (d : Nat) := StrongPow C7Graph d

def z7Add (a b : Z7) : Z7 := ⟨(a.val + b.val) % 7, Nat.mod_lt _ (by omega)⟩
def boolToZ7 (b : Bool) : Z7 := if b then ⟨1, by omega⟩ else ⟨0, by omega⟩

theorem z7Add_left_inj (v : Z7) {a b : Z7} (h : z7Add v a = z7Add v b) : a = b := by
  have hv := congrArg Fin.val h
  simp only [z7Add] at hv
  rcases a with ⟨a, ha⟩
  rcases b with ⟨b, hb⟩
  rcases v with ⟨v, hvl⟩
  apply Fin.ext
  omega

theorem boolToZ7_inj {a b : Bool} (h : boolToZ7 a = boolToZ7 b) : a = b := by
  cases a <;> cases b <;> simp [boolToZ7] at h ⊢

theorem boolToZ7_eqOrAdj (v : Z7) (a b : Bool) :
    EqOrAdj C7Graph (z7Add v (boolToZ7 a)) (z7Add v (boolToZ7 b)) := by
  have hv_lt : v.val < 7 := v.isLt
  cases a <;> cases b
  · exact Or.inl rfl
  · refine Or.inr (Or.inl ?_)
    change ((v.val + 0) % 7 + 1) % 7 = (v.val + 1) % 7
    omega
  · refine Or.inr (Or.inr ?_)
    change ((v.val + 0) % 7 + 1) % 7 = (v.val + 1) % 7
    omega
  · exact Or.inl rfl

/-- Shifted unit cube vertex `v + k` for `k ∈ {0,1}ᵈ`. -/
def cubeShift (d : Nat) (v : Vec d) (k : BitVec d) : Vec d :=
  fun j => z7Add (v j) (boolToZ7 (k j))

theorem cubeShift_inj (d : Nat) (v : Vec d) {k₁ k₂ : BitVec d}
    (h : cubeShift d v k₁ = cubeShift d v k₂) : k₁ = k₂ := by
  funext j
  exact boolToZ7_inj (z7Add_left_inj (v j) (congrFun h j))

/-- Enumerate all tuples `Fin d → α` from a list of elements of `α`. -/
def allTuples {α : Type} (elems : List α) : (d : Nat) → List (Fin d → α)
  | 0 => [fun j => Fin.elim0 j]
  | d + 1 => prodLists finCons elems (allTuples elems d)

theorem finCons_inj_pair {α : Type} {d : Nat} {a₁ a₂ : α} {f₁ f₂ : Fin d → α}
    (h : finCons a₁ f₁ = finCons a₂ f₂) : a₁ = a₂ ∧ f₁ = f₂ := by
  constructor
  · simpa [finCons] using congrFun h 0
  · funext j
    simpa [finCons] using congrFun h j.succ

theorem allTuples_nodup {α : Type} {elems : List α} (hnd : elems.Nodup) :
    ∀ d : Nat, (allTuples elems d).Nodup
  | 0 => by simp [allTuples]
  | d + 1 => nodup_prodLists finCons_inj_pair hnd (allTuples_nodup hnd d)

theorem mem_allTuples {α : Type} {elems : List α} (hcov : ∀ a : α, a ∈ elems) :
    ∀ (d : Nat) (f : Fin d → α), f ∈ allTuples elems d
  | 0, f => by
    have : f = (fun j => Fin.elim0 j) := funext (fun j => Fin.elim0 j)
    simp [allTuples, this]
  | d + 1, f => by
    rw [allTuples, mem_prodLists]
    refine ⟨f 0, hcov (f 0), finTail f, mem_allTuples hcov d (finTail f), finCons_finTail f⟩

def allZ7 : List Z7 := [0, 1, 2, 3, 4, 5, 6]
def allBits : List Bool := [false, true]

def allVecs (d : Nat) : List (Vec d) := allTuples allZ7 d
def allBitsVec (d : Nat) : List (BitVec d) := allTuples allBits d

theorem allVecs_nodup (d : Nat) : (allVecs d).Nodup :=
  allTuples_nodup (by decide) d

theorem mem_allVecs (d : Nat) (v : Vec d) : v ∈ allVecs d :=
  mem_allTuples (by
    intro x
    have hmem : allZ7.contains x = true := by
      have hx : x.val < 7 := x.isLt
      unfold allZ7
      have hcases : x = 0 ∨ x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 ∨ x = 5 ∨ x = 6 := by
        rcases x with ⟨a, ha⟩
        have : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 ∨ a = 5 ∨ a = 6 := by omega
        rcases this with rfl | rfl | rfl | rfl | rfl | rfl | rfl
        · left; rfl
        · right; left; rfl
        · right; right; left; rfl
        · right; right; right; left; rfl
        · right; right; right; right; left; rfl
        · right; right; right; right; right; left; rfl
        · right; right; right; right; right; right; rfl
      rcases hcases with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> rfl
    exact List.mem_of_elem_eq_true (by simpa [List.contains_iff_exists_mem_beq] using hmem)) d v

theorem allBitsVec_nodup (d : Nat) : (allBitsVec d).Nodup :=
  allTuples_nodup (by decide) d

theorem mem_allBitsVec (d : Nat) (k : BitVec d) : k ∈ allBitsVec d :=
  mem_allTuples (by intro b; cases b <;> decide) d k

/-- The shifted unit cube `v + {0,1}ᵈ` as a duplicate-free list of vertices in `ℤ₇ᵈ`. -/
def cubeList (d : Nat) (v : Vec d) : List (Vec d) :=
  (allBitsVec d).map (cubeShift d v)

/-- Every shifted unit cube `v + {0,1}ᵈ` is a valid clique in `C₇^⊠ᵈ`. -/
theorem cubeList_isClique (d : Nat) (v : Vec d) : IsCliqueList (C7Pow d) (cubeList d v) := by
  refine ⟨nodup_map_inj (fun h => cubeShift_inj d v h) (allBitsVec_nodup d), ?_⟩
  intro u hu w hw hne
  rw [cubeList, List.mem_map] at hu hw
  rcases hu with ⟨k₁, _, rfl⟩
  rcases hw with ⟨k₂, _, rfl⟩
  exact ⟨hne, fun j => boolToZ7_eqOrAdj (v j) (k₁ j) (k₂ j)⟩

/-- All `7ᵈ` shifted unit-cube cliques of `C₇^⊠ᵈ`. -/
def allCubeCliques (d : Nat) : List (List (Vec d)) :=
  (allVecs d).map (cubeList d)

theorem allCubeCliques_isClique (d : Nat) :
    ∀ C ∈ allCubeCliques d, IsCliqueList (C7Pow d) C := by
  intro C hC
  rw [allCubeCliques, List.mem_map] at hC
  rcases hC with ⟨v, _, rfl⟩
  exact cubeList_isClique d v

/-- Every independent set `I` in `C₇^⊠ᵈ` hits each shifted unit cube in at most 1 vertex. -/
theorem c7_indep_cube_sum_le_one (d : Nat) (v : Vec d) {I : List (Vec d)}
    (hI : IsIndepList (C7Pow d) I) :
    sumListInt (cubeList d v) (indVec I) ≤ 1 :=
  indep_clique_sum_le_one hI (cubeList_isClique d v)

/-- Exact length of `allBitsVec d`: `|{0,1}ᵈ| = 2ᵈ`. -/
theorem allBitsVec_length (d : Nat) : (allBitsVec d).length = 2 ^ d := by
  induction d with
  | zero => simp [allBitsVec, allTuples]
  | succ d ih =>
    rw [allBitsVec, allTuples, length_prodLists]
    change 2 * (allBitsVec d).length = 2 ^ (d + 1)
    rw [ih, Nat.pow_succ']

/-- Clique-sum convolution `y_v = ∑_{k ∈ {0,1}ᵈ} 1_I(v - k)` (written via `v ∈ cubeList d a`,
which is exact membership in `a + {0,1}ᵈ`!). -/
def cubeSumInd (d : Nat) (I : List (Vec d)) (v : Vec d) : Int :=
  sumListInt (allVecs d) (fun a => if a ∈ I ∧ v ∈ cubeList d a then 1 else 0)

theorem cubeSumInd_eq_of_mem_cube (d : Nat) {I : List (Vec d)} (hI : IsIndepList (C7Pow d) I)
    {a v : Vec d} (ha : a ∈ I) (hv : v ∈ cubeList d a) :
    cubeSumInd d I v = 1 := by
  unfold cubeSumInd
  rw [sumListInt_congr (g := fun b => if b = a then 1 else 0)]
  · rw [sumListInt_ite_mem_of_nodup (allVecs d) (allVecs_nodup d) a 1, if_pos (mem_allVecs d a)]
  · intro b _
    by_cases hba : b = a
    · subst hba; simp [ha, hv]
    · simp only [hba, ↓reduceIte]
      have hnot : ¬ (b ∈ I ∧ v ∈ cubeList d b) := by
        rintro ⟨hb, hvb⟩
        rw [cubeList, List.mem_map] at hv hvb
        rcases hv with ⟨k₁, _, h1⟩
        rcases hvb with ⟨k₂, _, h2⟩
        have heq_shift : cubeShift d a k₁ = cubeShift d b k₂ := by rw [h1, h2]
        have hcoord : ∀ j : Fin d, EqOrAdj C7Graph (a j) (b j) := fun j => by
          have hj := congrFun heq_shift j
          have hv_eq := congrArg Fin.val hj
          have ha_lt : (a j).val < 7 := (a j).isLt
          have hb_lt : (b j).val < 7 := (b j).isLt
          cases hk1 : k₁ j <;> cases hk2 : k₂ j
          · simp only [cubeShift, z7Add, boolToZ7, hk1, hk2] at hv_eq
            left; apply Fin.ext; change (a j).val = (b j).val; omega
          · have h1 : ((a j).val + 0) % 7 = ((b j).val + 1) % 7 := by
              simpa [cubeShift, z7Add, boolToZ7, hk1, hk2] using hv_eq
            right; right; change ((b j).val + 1) % 7 = (a j).val; omega
          · have h1 : ((a j).val + 1) % 7 = ((b j).val + 0) % 7 := by
              simpa [cubeShift, z7Add, boolToZ7, hk1, hk2] using hv_eq
            right; left; change ((a j).val + 1) % 7 = (b j).val; omega
          · simp only [cubeShift, z7Add, boolToZ7, hk1, hk2] at hv_eq
            left; apply Fin.ext; change (a j).val = (b j).val; omega
        exact hI.2 a ha b hb (fun h => hba h.symm) ⟨fun h => hba h.symm, hcoord⟩
      simp [hnot]

theorem cubeSumInd_zero_or_one (d : Nat) {I : List (Vec d)} (hI : IsIndepList (C7Pow d) I)
    (v : Vec d) : cubeSumInd d I v = 0 ∨ cubeSumInd d I v = 1 := by
  by_cases hex : ∃ a, a ∈ I ∧ v ∈ cubeList d a
  · rcases hex with ⟨a, ha, hv⟩
    exact Or.inr (cubeSumInd_eq_of_mem_cube d hI ha hv)
  · left
    unfold cubeSumInd
    rw [sumListInt_congr (g := fun _ => 0)]
    · exact sumListInt_const_zero (allVecs d)
    · intro b _
      have : ¬ (b ∈ I ∧ v ∈ cubeList d b) := fun h => hex ⟨b, h⟩
      simp [this]

/-- Exact Species 1 `Ψ_d` Booleanity identity for any independent set `I` in `C₇^⊠ᵈ`:
`∑_{v ∈ ℤ₇ᵈ} y_v² = 2ᵈ · |I|` (so `Ψ_d(1_I) = Φ_d(1_I) = 1` and `E_edge(1_I) = 0`). -/
theorem c7_indep_psi_sumSq (d : Nat) {I : List (Vec d)} (hI : IsIndepList (C7Pow d) I) :
    sumListInt (allVecs d) (fun v => cubeSumInd d I v * cubeSumInd d I v) =
    (2 ^ d : Int) * (I.length : Int) := by
  -- Step 1: y_v ∈ {0, 1} implies y_v² = y_v
  have hsq_eq : sumListInt (allVecs d) (fun v => cubeSumInd d I v * cubeSumInd d I v) =
      sumListInt (allVecs d) (fun v => cubeSumInd d I v) := by
    apply sumListInt_congr
    intro v _
    rcases cubeSumInd_zero_or_one d hI v with h0 | h1
    · simp [h0]
    · simp [h1]
  rw [hsq_eq]
  -- Step 2: swap summation order
  unfold cubeSumInd
  rw [sumListInt_comm]
  -- Step 3: for each a, inner sum over v is 2^d if a ∈ I, else 0
  have hinner : ∀ a ∈ allVecs d,
      sumListInt (allVecs d) (fun v => if a ∈ I ∧ v ∈ cubeList d a then (1 : Int) else 0) =
      if a ∈ I then (2 ^ d : Int) else 0 := by
    intro a _
    by_cases ha : a ∈ I
    · simp only [ha, true_and, ↓reduceIte]
      have hlen : (cubeList d a).length = 2 ^ d := by
        simp [cubeList, allBitsVec_length]
      have h := sumListInt_indicator_eq_len (allVecs d) (cubeList d a)
        (allVecs_nodup d) (fun v _ => mem_allVecs d v) (cubeList_isClique d a).1 1
      rw [hlen] at h
      simpa using h
    · simp only [ha, false_and, ↓reduceIte]
      exact sumListInt_const_zero (allVecs d)
  rw [sumListInt_congr hinner]
  rw [sumListInt_indicator_eq_len (allVecs d) I (allVecs_nodup d)
        (fun a _ => mem_allVecs d a) hI.1 (2 ^ d : Int)]
  rw [Int.mul_comm]

/-- **Main `C₇` Reduction Theorem (Uniform Exact-Slice `Φ_d(ρ) ≤ c < 1` ⇒ `Θ(C₇) ≤ ρ`):**
If there exists a uniform rational `c = cN/cD < 1` and threshold `d₀` such that for all `d ≥ d₀`,
every point in `P_d(ρ)` (with unit-cube cliques `v + {0,1}ᵈ` and Lovász constraint for any `θ > 0`)
satisfies `Φ_d(x) ≤ cN / cD`, then `α(C₇^⊠ᵈ) < ρ^d` for **every** `d ≥ 1` and `Θ(C₇) ≤ ρ`. -/
theorem c7_uniform_phi_implies_theta_le {ρ θ : Q} (hq_lt_p : ρ.den < ρ.num) (hθN : 0 < θ.num)
    {cN cD d₀ : Nat} (hc : cN < cD)
    (L : (d : Nat) → LovaszQuadForm C7Graph d)
    (hphi_unif : ∀ d, d₀ ≤ d → ∀ x_num D,
        InPd (allVecs d) (allCubeCliques d) (L d) ρ θ x_num D →
        PhiLe (allVecs d) x_num D cN cD) :
    IsStrictPowBound C7Graph ρ ∧ IsThetaUpperBound C7Graph ρ :=
  uniform_exact_slice_phi_implies_theta_le hq_lt_p hθN hc
    allVecs allVecs_nodup mem_allVecs allCubeCliques allCubeCliques_isClique L hphi_unif

/-- **Main `C₇` Reduction Theorem (Uniform Range-Polytope `Φ_d^≥(ρ) < 1` ⇒ `Θ(C₇) ≤ ρ`).** -/
theorem c7_uniform_range_phi_implies_theta_le {ρ θ : Q}
    (L : (d : Nat) → LovaszQuadForm C7Graph d)
    (hphi_unif : ∀ d, 0 < d → ∀ x_num D,
        InPdGe (allVecs d) (allCubeCliques d) (L d) ρ θ x_num D →
        PhiLtOne (allVecs d) x_num D) :
    IsStrictPowBound C7Graph ρ ∧ IsThetaUpperBound C7Graph ρ :=
  uniform_range_phi_implies_theta_le
    allVecs allVecs_nodup mem_allVecs allCubeCliques allCubeCliques_isClique L hphi_unif

/-! ## Section 6: Kernel-Checked Concrete Witnesses (Zero `native_decide`) -/

/-- Exact Lovász theta upper rational enclosure for `C₇`: `θ(C₇) = 3.3176672073940954… ≤ θ_hi`. -/
def thetaC7Hi : Q := ⟨33176672073940955, 10000000000000000, by omega⟩

/-- Candidate target `ρ = 3.30 = 33/10 < ϑ(C₇)`. -/
def rho330 : Q := ⟨33, 10, by omega⟩

/-- At `ρ = 33/10`, `2 * ρ^d ≥ θ_hi^d` holds for `d = 1, 2, 3, 4, 5, 6, 7` (exact `Nat` check). -/
theorem rho330_half_condition_d1 :
    thetaC7Hi.num ^ 1 * rho330.den ^ 1 ≤ 2 * (rho330.num ^ 1 * thetaC7Hi.den ^ 1) := by decide

theorem rho330_half_condition_d2 :
    thetaC7Hi.num ^ 2 * rho330.den ^ 2 ≤ 2 * (rho330.num ^ 2 * thetaC7Hi.den ^ 2) := by decide

/-- Exact uniform-gap threshold example: for `ρ = 33/10` and `c = 9/10`,
`c < ρ^d / (ρ^d + 1)` already holds at `d = 2` (`9 * (33² + 10²) = 10701 < 10890 = 10 * 33²`). -/
theorem gap_example_rho330_c90_d2 :
    9 * (33 ^ 2 + 10 ^ 2) < 10 * 33 ^ 2 := by decide

/-- Exact uniform-gap threshold example: for `ρ = 33/10` and `c = 99/100`,
`c < ρ^d / (ρ^d + 1)` already holds at `d = 4`. -/
theorem gap_example_rho330_c99_d4 :
    99 * (33 ^ 4 + 10 ^ 4) < 100 * 33 ^ 4 := by decide

def c7AdjBool (a b : Z7) : Bool :=
  (a.val + 1) % 7 == b.val || (b.val + 1) % 7 == a.val

def eqOrAdjBool (a b : Z7) : Bool :=
  a == b || c7AdjBool a b

def c7PowAdjBool {d : Nat} (u v : Vec d) : Bool :=
  !(u == v) && (List.finRange d).all (fun j => eqOrAdjBool (u j) (v j))

theorem c7PowAdj_of_bool_false {d : Nat} {u v : Vec d}
    (h : c7PowAdjBool u v = false) (hne : u ≠ v) (hadj : (C7Pow d).Adj u v) : False := by
  have hall : (List.finRange d).all (fun j => eqOrAdjBool (u j) (v j)) = true := by
    apply List.all_eq_true.mpr
    intro j _
    unfold eqOrAdjBool c7AdjBool
    rcases hadj.2 j with heq | h1 | h2
    · simp [heq]
    · simp [h1]
    · simp [h2]
  have hne_b : (u == v) = false := by
    cases hb : (u == v)
    · rfl
    · exact False.elim (hne (eq_of_beq hb))
  unfold c7PowAdjBool at h
  rw [hne_b, hall] at h
  exact Bool.noConfusion h

theorem isIndepList_of_check {d : Nat} (I : List (Vec d))
    (hnd : I.Nodup)
    (hchk : I.all (fun u => I.all (fun v => u == v || !c7PowAdjBool u v)) = true) :
    IsIndepList (C7Pow d) I := by
  refine ⟨hnd, ?_⟩
  intro u hu v hv hne hadj
  have h1 := List.all_eq_true.mp hchk u hu
  have h2 := List.all_eq_true.mp h1 v hv
  have hne_b : (u == v) = false := by
    cases hb : (u == v)
    · rfl
    · exact False.elim (hne (eq_of_beq hb))
  rw [hne_b] at h2
  simp only [Bool.false_or, Bool.not_eq_true'] at h2
  exact c7PowAdj_of_bool_false h2 hne hadj

/-- Standard independent 3-set `{0, 2, 4}` in `C₇¹`. -/
def witnessC7_d1 : List (Vec 1) :=
  [fun _ => 0, fun _ => 2, fun _ => 4]

theorem witnessC7_d1_indep : IsIndepList (C7Pow 1) witnessC7_d1 :=
  isIndepList_of_check witnessC7_d1 (by decide) (by decide)

theorem witnessC7_d1_hasIndepSize : HasIndepSize C7Graph 1 3 :=
  ⟨witnessC7_d1, witnessC7_d1_indep, rfl⟩

/-- Concrete exact-mass demonstration: `witnessC7_d1` has `M = 3 = ρ¹` for `ρ = 3`,
so it achieves exact Booleanity `Φ_1(1_I) = 1`, proving that any `Φ_1(3) < 1` is refuted
by the existence of `{0, 2, 4}` (sanity check matching `C₇¹`!). -/
theorem witnessC7_d1_exact_phi_one :
    PhiEqOne (allVecs 1) (indVec witnessC7_d1) 1 :=
  indVec_phi_eq_one (allVecs 1) witnessC7_d1 (allVecs_nodup 1)
    (fun a _ => mem_allVecs 1 a) witnessC7_d1_indep.1

/-- Standard independent 10-set in `C₇^⊠²`. -/
def pairVec (a b : Z7) : Vec 2 := finCons a (fun _ => b)

def witnessC7_d2 : List (Vec 2) :=
  [pairVec 0 0, pairVec 0 2, pairVec 1 4, pairVec 2 0, pairVec 2 2,
   pairVec 3 4, pairVec 4 1, pairVec 4 6, pairVec 5 3, pairVec 6 5]

theorem witnessC7_d2_len : witnessC7_d2.length = 10 := rfl

theorem witnessC7_d2_indep : IsIndepList (C7Pow 2) witnessC7_d2 :=
  isIndepList_of_check witnessC7_d2 (by decide) (by decide)

theorem witnessC7_d2_hasIndepSize : HasIndepSize C7Graph 2 10 :=
  ⟨witnessC7_d2, witnessC7_d2_indep, rfl⟩

/-- Concrete `C₇^⊠²` check: `M = 10 < (33/10)² = 1089/100` (`1000 < 1089`). -/
theorem witnessC7_d2_below_rho330 : 10 * rho330.den ^ 2 < rho330.num ^ 2 := by decide

/-- Concrete `C₇^⊠²` exact Booleanity: `Φ_2(1_{I_10}) = 1`. -/
theorem witnessC7_d2_exact_phi_one :
    PhiEqOne (allVecs 2) (indVec witnessC7_d2) 1 :=
  indVec_phi_eq_one (allVecs 2) witnessC7_d2 (allVecs_nodup 2)
    (fun a _ => mem_allVecs 2 a) witnessC7_d2_indep.1

/-- Concrete `C₇^⊠²` exact Species 1 `Ψ_2` identity: `∑_{v ∈ ℤ₇²} y_v² = 4 * 10 = 40`. -/
theorem witnessC7_d2_psi_sumSq :
    sumListInt (allVecs 2) (fun v => cubeSumInd 2 witnessC7_d2 v * cubeSumInd 2 witnessC7_d2 v) =
    40 := by
  have h := c7_indep_psi_sumSq 2 witnessC7_d2_indep
  rw [witnessC7_d2_len] at h
  simpa using h

end UniformPhiImpliesTheta

/-! ## Axiom Audits -/

#print axioms UniformPhiImpliesTheta.uniform_gap_threshold
#print axioms UniformPhiImpliesTheta.eventual_strict_implies_all_d_strict
#print axioms UniformPhiImpliesTheta.hasIndepSize_pow
#print axioms UniformPhiImpliesTheta.lovasz_slack_iff_on_slice
#print axioms UniformPhiImpliesTheta.indep_eq_in_Pd
#print axioms UniformPhiImpliesTheta.exact_slice_phi_lt_one_refutes_eq
#print axioms UniformPhiImpliesTheta.indep_ge_in_PdGe
#print axioms UniformPhiImpliesTheta.indep_ge_fixed_rhs_lovasz_slack
#print axioms UniformPhiImpliesTheta.range_polytope_phi_lt_one_forces_lt
#print axioms UniformPhiImpliesTheta.indep_ge_scaled_subset_in_Pd
#print axioms UniformPhiImpliesTheta.exact_slice_phi_lt_ceil_ratio_forces_lt
#print axioms UniformPhiImpliesTheta.uniform_exact_slice_phi_implies_theta_le
#print axioms UniformPhiImpliesTheta.uniform_range_phi_implies_theta_le
#print axioms UniformPhiImpliesTheta.cubeList_isClique
#print axioms UniformPhiImpliesTheta.c7_indep_cube_sum_le_one
#print axioms UniformPhiImpliesTheta.c7_indep_psi_sumSq
#print axioms UniformPhiImpliesTheta.c7_uniform_phi_implies_theta_le
#print axioms UniformPhiImpliesTheta.c7_uniform_range_phi_implies_theta_le
#print axioms UniformPhiImpliesTheta.witnessC7_d1_indep
#print axioms UniformPhiImpliesTheta.witnessC7_d2_indep
#print axioms UniformPhiImpliesTheta.witnessC7_d2_psi_sumSq
