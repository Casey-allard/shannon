import ShannonC7.StructuralBounds
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Cellular Sheaf Block-PSD, Octonion Non-Associative, and `S = 2` SFT Barriers

This module formalizes three structural collapse theorems obstructing prospective
extensions of SDP, division-algebra, and automata-theoretic capacity bounds:

1. **Part A — Cellular Sheaf Block-PSD Collapse (`sheaf_block_psd_lovasz_collapse`)**:
   Any rank-`r` (`r > 0`) block-PSD cellular sheaf certificate `M : Matrix (V × Fin r) (V × Fin r) ℝ`
   with zero non-edge blocks, `∑ a, M (v, a) (v, a) ≤ r`, and `t • M - (J_V ⊗ₖ I_r) ⪰ 0`
   satisfies `lovaszTheta G ≤ t`, proved by pairing against `X ⊗ₖ (r⁻¹ • I_r)`.
2. **Part B — Exact Non-Associative Octonion Rank Collapse**:
   Defines integer octonions `OctZ` via the Fano plane triples
   `[(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)]`, verifies non-associativity
   (`octonion_nonassoc_witness`), and proves by `decide` that the `3 × 2` octonion matrix
   `octX` satisfies `octX * conj(octX)^T = 2 I_3` (`octonion_I3_in_O2_exact`), witnessing
   a rank-2 factorization of `2 I_3` impossible over any associative field.
3. **Part C — `S = 2` Delayed-Separation SFT Collapse**:
   For any 2-state zero-error SFT over alphabet `Σ` with irreflexive symmetric separation
   relation `sep` and nonnegative weights `w`, the DAG-pair constraints force the 4 two-entry
   sums `M₀₀ + M₁₁`, `M₀₁ + M₁₀`, `M₀₀ + M₁₀`, `M₀₁ + M₁₁` to each be `≤ indepWeight sep w`,
   collapsing every Collatz–Wielandt sub-eigenvalue, minimum row sum, and real eigenvalue
   modulus to `≤ indepWeight sep w`.
-/

namespace ShannonC7

open scoped BigOperators Kronecker

/-! ## Part A: Cellular Sheaf Block-PSD Collapse -/

/-- Pairing any rank-`r` block-PSD cellular sheaf certificate against `X ⊗ₖ (r⁻¹ • I_r)`
forces `lovaszTheta G ≤ t`. -/
theorem sheaf_block_psd_lovasz_collapse {V : Type*} [Fintype V] [Nonempty V]
    (G : SimpleGraph V) {r : ℕ} (hr : 0 < r)
    (M : Matrix (V × Fin r) (V × Fin r) ℝ) (t : ℝ)
    (hM_psd : M.PosSemidef)
    (hM_nonadj : ∀ u v : V, u ≠ v → ¬ G.Adj u v → ∀ a b : Fin r, M (u, a) (v, b) = 0)
    (hM_diag : ∀ v : V, ∑ a : Fin r, M (v, a) (v, a) ≤ (r : ℝ))
    (h_lmi : (t • M - (Matrix.of (fun _ _ : V => (1 : ℝ)) ⊗ₖ
      (1 : Matrix (Fin r) (Fin r) ℝ))).PosSemidef) :
    lovaszTheta G ≤ t := by
  classical
  have hprimal_ne :
      {s : ℝ | ∃ X : Matrix V V ℝ,
        X.PosSemidef ∧ X.trace = 1 ∧ (∀ i j, G.Adj i j → X i j = 0) ∧
          s = ∑ i, ∑ j, X i j}.Nonempty := by
    have hcard : (0 : ℝ) < (Fintype.card V : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
    let X₀ : Matrix V V ℝ := (Fintype.card V : ℝ)⁻¹ • (1 : Matrix V V ℝ)
    refine ⟨1, X₀, Matrix.PosSemidef.one.smul (inv_nonneg.mpr hcard.le), ?_, ?_, ?_⟩
    · simp [X₀]
    · intro i j hadj
      simp [X₀, hadj.ne]
    · have hrow : ∀ i : V, ∑ j : V, X₀ i j = (Fintype.card V : ℝ)⁻¹ := fun i => by
        simp only [X₀, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
        rw [Finset.sum_eq_single i]
        · simp
        · intro j _ hji
          simp [hji.symm]
        · intro hi
          exact absurd (Finset.mem_univ i) hi
      simp_rw [hrow]
      rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_inv_cancel₀ hcard.ne']
  apply csSup_le hprimal_ne
  rintro s ⟨X, hX_psd, hX_tr, hX_adj, rfl⟩
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have ht_pos : 0 < t := by
    obtain ⟨v₀⟩ := ‹Nonempty V›
    let a₀ : Fin r := ⟨0, hr⟩
    have hdiag_lmi := h_lmi.diag_nonneg (i := (v₀, a₀))
    have hdiag_M : 0 ≤ M (v₀, a₀) (v₀, a₀) := hM_psd.diag_nonneg
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.kronecker_apply,
      Matrix.of_apply, Matrix.one_apply, ↓reduceIte, mul_one, smul_eq_mul] at hdiag_lmi
    nlinarith
  let IrInv : Matrix (Fin r) (Fin r) ℝ := (r : ℝ)⁻¹ • (1 : Matrix (Fin r) (Fin r) ℝ)
  let Y : Matrix (V × Fin r) (V × Fin r) ℝ := X ⊗ₖ IrInv
  have hY_psd : Y.PosSemidef :=
    hX_psd.kronecker (Matrix.PosSemidef.one.smul (inv_nonneg.mpr hr_pos.le))
  let JIr : Matrix (V × Fin r) (V × Fin r) ℝ :=
    Matrix.of (fun _ _ : V => (1 : ℝ)) ⊗ₖ (1 : Matrix (Fin r) (Fin r) ℝ)
  have hquad_lmi := (hY_psd.hadamard h_lmi).dotProduct_mulVec_nonneg (fun _ => (1 : ℝ))
  have hquad_M := (hY_psd.hadamard hM_psd).dotProduct_mulVec_nonneg (fun _ => (1 : ℝ))
  have hsum_lmi :
      0 ≤ t * (∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * M p q) -
        ∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * JIr p q := by
    have h1 :
        star (fun _ : V × Fin r => (1 : ℝ)) ⬝ᵥ
          (Y.hadamard (t • M - JIr)).mulVec (fun _ => (1 : ℝ)) =
          t * (∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * M p q) -
            ∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * JIr p q := by
      simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Matrix.hadamard_apply,
        Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, one_mul, mul_one, mul_sub,
        Finset.sum_sub_distrib, Finset.mul_sum]
      congr 1
      refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => by ring
    rwa [h1] at hquad_lmi
  have hsum_JIr :
      ∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * JIr p q = ∑ u : V, ∑ v : V, X u v := by
    simp_rw [Fintype.sum_prod_type]
    have hswap :
        ∑ u : V, ∑ a : Fin r, ∑ v : V, ∑ b : Fin r, Y (u, a) (v, b) * JIr (u, a) (v, b) =
          ∑ u : V, ∑ v : V, ∑ a : Fin r, ∑ b : Fin r, Y (u, a) (v, b) * JIr (u, a) (v, b) :=
      Finset.sum_congr rfl fun u _ => Finset.sum_comm
    rw [hswap]
    refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
    have hinner : ∀ a : Fin r,
        (∑ b : Fin r, Y (u, a) (v, b) * JIr (u, a) (v, b)) = X u v * (r : ℝ)⁻¹ := fun a => by
      rw [Finset.sum_eq_single a]
      · simp [Y, IrInv, JIr]
      · intro b _ hba
        simp [Y, IrInv, JIr, hba.symm]
      · intro ha
        exact absurd (Finset.mem_univ a) ha
    simp_rw [hinner, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    rw [mul_comm (X u v) (r : ℝ)⁻¹, ← mul_assoc, mul_inv_cancel₀ hr_pos.ne', one_mul]
  have hsum_M_le : ∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * M p q ≤ 1 := by
    simp_rw [Fintype.sum_prod_type]
    have hswap :
        ∑ u : V, ∑ a : Fin r, ∑ v : V, ∑ b : Fin r, Y (u, a) (v, b) * M (u, a) (v, b) =
          ∑ u : V, ∑ v : V, ∑ a : Fin r, ∑ b : Fin r, Y (u, a) (v, b) * M (u, a) (v, b) :=
      Finset.sum_congr rfl fun u _ => Finset.sum_comm
    rw [hswap]
    have hu_eq : ∀ u : V,
        (∑ v : V, ∑ a : Fin r, ∑ b : Fin r, Y (u, a) (v, b) * M (u, a) (v, b)) =
          X u u * ((r : ℝ)⁻¹ * ∑ a : Fin r, M (u, a) (u, a)) := by
      intro u
      rw [Finset.sum_eq_single u]
      · have ha_eq : ∀ a : Fin r,
            (∑ b : Fin r, Y (u, a) (u, b) * M (u, a) (u, b)) =
              X u u * ((r : ℝ)⁻¹ * M (u, a) (u, a)) := fun a => by
          rw [Finset.sum_eq_single a]
          · simp [Y, IrInv, mul_assoc]
          · intro b _ hba
            simp [Y, IrInv, hba.symm]
          · intro ha
            exact absurd (Finset.mem_univ a) ha
        simp_rw [ha_eq, ← Finset.mul_sum]
      · intro v _ hvu
        refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => ?_
        by_cases hadj : G.Adj u v
        · simp [Y, IrInv, hX_adj u v hadj]
        · rw [hM_nonadj u v hvu.symm hadj a b, mul_zero]
      · intro hu
        exact absurd (Finset.mem_univ u) hu
    simp_rw [hu_eq]
    calc ∑ u : V, X u u * ((r : ℝ)⁻¹ * ∑ a : Fin r, M (u, a) (u, a))
        ≤ ∑ u : V, X u u * 1 := by
            refine Finset.sum_le_sum fun u _ => ?_
            refine mul_le_mul_of_nonneg_left ?_ (hX_psd.diag_nonneg)
            rw [inv_mul_le_iff₀ hr_pos, mul_one]
            exact hM_diag u
      _ = X.trace := by simp [Matrix.trace]
      _ = 1 := hX_tr
  rw [hsum_JIr] at hsum_lmi
  have hprod_le : t * ∑ p : V × Fin r, ∑ q : V × Fin r, Y p q * M p q ≤ t * 1 :=
    mul_le_mul_of_nonneg_left hsum_M_le ht_pos.le
  linarith

/-! ## Part B: Exact Non-Associative Octonion Rank Collapse -/

/-- Integer octonions `ℤ[O]` represented as 8 integer coordinates `(c₀, c₁, ..., c₇)`. -/
structure OctZ where
  c0 : ℤ
  c1 : ℤ
  c2 : ℤ
  c3 : ℤ
  c4 : ℤ
  c5 : ℤ
  c6 : ℤ
  c7 : ℤ
  deriving DecidableEq

/-- Zero integer octonion. -/
def octZero : OctZ := ⟨0, 0, 0, 0, 0, 0, 0, 0⟩

/-- Basis octonion `s • eᵢ` (`0` is real unit `1`, `1..7` are imaginary Fano units). -/
def octBasis (i : Fin 8) (s : ℤ := 1) : OctZ :=
  match i with
  | 0 => ⟨s, 0, 0, 0, 0, 0, 0, 0⟩
  | 1 => ⟨0, s, 0, 0, 0, 0, 0, 0⟩
  | 2 => ⟨0, 0, s, 0, 0, 0, 0, 0⟩
  | 3 => ⟨0, 0, 0, s, 0, 0, 0, 0⟩
  | 4 => ⟨0, 0, 0, 0, s, 0, 0, 0⟩
  | 5 => ⟨0, 0, 0, 0, 0, s, 0, 0⟩
  | 6 => ⟨0, 0, 0, 0, 0, 0, s, 0⟩
  | 7 => ⟨0, 0, 0, 0, 0, 0, 0, s⟩

/-- Addition of integer octonions. -/
def octAdd (x y : OctZ) : OctZ :=
  ⟨x.c0 + y.c0, x.c1 + y.c1, x.c2 + y.c2, x.c3 + y.c3,
   x.c4 + y.c4, x.c5 + y.c5, x.c6 + y.c6, x.c7 + y.c7⟩

/-- Octonion conjugation `x ↦ x₀ - ∑_{i=1}^7 xᵢ eᵢ`. -/
def octConj (x : OctZ) : OctZ :=
  ⟨x.c0, -x.c1, -x.c2, -x.c3, -x.c4, -x.c5, -x.c6, -x.c7⟩

/-- Exact Fano-plane octonion multiplication using the cyclic triples
`[(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)]`. -/
def octMul (x y : OctZ) : OctZ :=
  ⟨ x.c0 * y.c0 - x.c1 * y.c1 - x.c2 * y.c2 - x.c3 * y.c3
      - x.c4 * y.c4 - x.c5 * y.c5 - x.c6 * y.c6 - x.c7 * y.c7,
    x.c0 * y.c1 + x.c1 * y.c0 + (x.c2 * y.c4 - x.c4 * y.c2)
      + (x.c5 * y.c6 - x.c6 * y.c5) + (x.c3 * y.c7 - x.c7 * y.c3),
    x.c0 * y.c2 + x.c2 * y.c0 + (x.c4 * y.c1 - x.c1 * y.c4)
      + (x.c3 * y.c5 - x.c5 * y.c3) + (x.c6 * y.c7 - x.c7 * y.c6),
    x.c0 * y.c3 + x.c3 * y.c0 + (x.c5 * y.c2 - x.c2 * y.c5)
      + (x.c4 * y.c6 - x.c6 * y.c4) + (x.c7 * y.c1 - x.c1 * y.c7),
    x.c0 * y.c4 + x.c4 * y.c0 + (x.c1 * y.c2 - x.c2 * y.c1)
      + (x.c6 * y.c3 - x.c3 * y.c6) + (x.c5 * y.c7 - x.c7 * y.c5),
    x.c0 * y.c5 + x.c5 * y.c0 + (x.c2 * y.c3 - x.c3 * y.c2)
      + (x.c7 * y.c4 - x.c4 * y.c7) + (x.c6 * y.c1 - x.c1 * y.c6),
    x.c0 * y.c6 + x.c6 * y.c0 + (x.c3 * y.c4 - x.c4 * y.c3)
      + (x.c1 * y.c5 - x.c5 * y.c1) + (x.c7 * y.c2 - x.c2 * y.c7),
    x.c0 * y.c7 + x.c7 * y.c0 + (x.c4 * y.c5 - x.c5 * y.c4)
      + (x.c2 * y.c6 - x.c6 * y.c2) + (x.c1 * y.c3 - x.c3 * y.c1) ⟩

/-- Explicit `3 × 2` octonion matrix with row 0 = `[e₃, -1]`, row 1 = `[-e₇, -e₁]`,
row 2 = `[e₆, -e₄]`. -/
def octX : Fin 3 → Fin 2 → OctZ
  | 0, 0 => octBasis 3 1
  | 0, 1 => octBasis 0 (-1)
  | 1, 0 => octBasis 7 (-1)
  | 1, 1 => octBasis 1 (-1)
  | 2, 0 => octBasis 6 1
  | 2, 1 => octBasis 4 (-1)

/-- Entry `(i, j)` of the Gram matrix `octX * conj(octX)^T`. -/
def octGram (i j : Fin 3) : OctZ :=
  octAdd (octMul (octX i 0) (octConj (octX j 0)))
    (octMul (octX i 1) (octConj (octX j 1)))

/-- Explicit non-associativity witness in `OctZ`: `(e₁ * e₂) * e₃ ≠ e₁ * (e₂ * e₃)`. -/
theorem octonion_nonassoc_witness :
    octMul (octMul (octBasis 1) (octBasis 2)) (octBasis 3) ≠
      octMul (octBasis 1) (octMul (octBasis 2) (octBasis 3)) := by
  decide

/-- Exact octonionic rank-2 factorization of `2 I₃`: `octX * conj(octX)^T = 2 I₃`,
impossible over any associative division ring. -/
theorem octonion_I3_in_O2_exact :
    ∀ i j : Fin 3, octGram i j = if i = j then octBasis 0 2 else octZero := by
  decide

/-! ## Part C: `S = 2` Delayed-Separation SFT Collapse -/

/-- A subset `S : Finset α` is a `sep`-clique if every two distinct elements are separated. -/
def IsSepClique {α : Type*} (sep : α → α → Prop) (S : Finset α) : Prop :=
  ∀ a ∈ S, ∀ b ∈ S, a ≠ b → sep a b

/-- Maximum weight of a `sep`-clique over `(α, w)`. -/
noncomputable def indepWeight {α : Type*} [Fintype α]
    (sep : α → α → Prop) (w : α → ℝ) : ℝ :=
  sSup {x : ℝ | ∃ S : Finset α, IsSepClique sep S ∧ x = ∑ a ∈ S, w a}

theorem indepWeight_bddAbove {α : Type*} [Fintype α]
    (sep : α → α → Prop) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a) :
    BddAbove {x : ℝ | ∃ S : Finset α, IsSepClique sep S ∧ x = ∑ a ∈ S, w a} := by
  refine ⟨∑ a : α, w a, ?_⟩
  rintro x ⟨S, _, rfl⟩
  exact Finset.sum_le_univ_sum_of_nonneg hw

theorem indepWeight_nonneg {α : Type*} [Fintype α]
    (sep : α → α → Prop) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a) :
    0 ≤ indepWeight sep w := by
  refine le_csSup (indepWeight_bddAbove sep hw) ⟨∅, ?_, by simp⟩
  intro a ha
  exact (Finset.notMem_empty a ha).elim

theorem sum_le_indepWeight {α : Type*} [Fintype α]
    (sep : α → α → Prop) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a)
    {S : Finset α} (hS : IsSepClique sep S) :
    ∑ a ∈ S, w a ≤ indepWeight sep w :=
  le_csSup (indepWeight_bddAbove sep hw) ⟨S, hS, rfl⟩

/-- A 2-state zero-error delayed-separation SFT (`test_sft_trellis.py`, `S = 2`) over
alphabet `α` with separation relation `sep`. -/
structure TwoStateDelayedSFT (α : Type*) (sep : α → α → Prop) where
  active : Fin 2 → α → Fin 2 → Bool
  diag_sep : ∀ p q : Fin 2, ∀ a b : α,
    active p a q = true → active p b q = true → a ≠ b → sep a b
  offdiag_merge : ∀ q : Fin 2, ∀ a b : α,
    active 0 a q = true → active 1 b q = true → sep a b
  offdiag_acyclic : ∀ q₁ q₂ : Fin 2, q₁ ≠ q₂ → ∀ a b : α,
    active 0 a q₁ = true → active 1 b q₂ = true → sep a b

/-- Weighted `2 × 2` transition matrix `M p q = ∑_{p -a-> q} w a` of a 2-state SFT. -/
def TwoStateDelayedSFT.weightMatrix {α : Type*} [Fintype α] {sep : α → α → Prop}
    (sft : TwoStateDelayedSFT α sep) (w : α → ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  Matrix.of fun p q => ∑ a : α, if sft.active p a q = true then w a else 0

private lemma twoState_pair_sum_le {α : Type*} [Fintype α]
    {sep : α → α → Prop} (hsep_irrefl : ∀ a, ¬ sep a a) (hsep_symm : ∀ ⦃a b⦄, sep a b → sep b a)
    (sft : TwoStateDelayedSFT α sep) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a)
    (q₀ q₁ : Fin 2) :
    sft.weightMatrix w 0 q₀ + sft.weightMatrix w 1 q₁ ≤ indepWeight sep w := by
  classical
  let A₀ : Finset α := Finset.univ.filter fun a => sft.active 0 a q₀ = true
  let A₁ : Finset α := Finset.univ.filter fun a => sft.active 1 a q₁ = true
  have hcross : ∀ a ∈ A₀, ∀ b ∈ A₁, sep a b := by
    intro a ha b hb
    have ha' : sft.active 0 a q₀ = true := (Finset.mem_filter.mp ha).2
    have hb' : sft.active 1 b q₁ = true := (Finset.mem_filter.mp hb).2
    by_cases hq : q₀ = q₁
    · subst hq
      exact sft.offdiag_merge q₀ a b ha' hb'
    · exact sft.offdiag_acyclic q₀ q₁ hq a b ha' hb'
  have hdisj : Disjoint A₀ A₁ := by
    rw [Finset.disjoint_left]
    intro a ha0 ha1
    exact hsep_irrefl a (hcross a ha0 a ha1)
  have hclique : IsSepClique sep (A₀ ∪ A₁) := by
    intro a ha b hb hab
    rcases Finset.mem_union.mp ha with ha0 | ha1 <;>
      rcases Finset.mem_union.mp hb with hb0 | hb1
    · exact sft.diag_sep 0 q₀ a b (Finset.mem_filter.mp ha0).2 (Finset.mem_filter.mp hb0).2 hab
    · exact hcross a ha0 b hb1
    · exact hsep_symm (hcross b hb0 a ha1)
    · exact sft.diag_sep 1 q₁ a b (Finset.mem_filter.mp ha1).2 (Finset.mem_filter.mp hb1).2 hab
  have hM0 : sft.weightMatrix w 0 q₀ = ∑ a ∈ A₀, w a := by
    simp [TwoStateDelayedSFT.weightMatrix, A₀, Finset.sum_filter]
  have hM1 : sft.weightMatrix w 1 q₁ = ∑ a ∈ A₁, w a := by
    simp [TwoStateDelayedSFT.weightMatrix, A₁, Finset.sum_filter]
  rw [hM0, hM1, ← Finset.sum_union hdisj]
  exact sum_le_indepWeight sep hw hclique

private lemma twoState_matrix_nonneg {α : Type*} [Fintype α] {sep : α → α → Prop}
    (sft : TwoStateDelayedSFT α sep) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a)
    (p q : Fin 2) : 0 ≤ sft.weightMatrix w p q := by
  refine Finset.sum_nonneg fun a _ => ?_
  split_ifs
  · exact hw a
  · exact le_rfl

/-- Collatz–Wielandt collapse for `S = 2` delayed-separation SFTs: every sub-eigenvector
`v ≥ 0` (`v ≠ 0`) with `M *ᵥ v ≥ λ • v` satisfies `λ ≤ indepWeight sep w`. -/
theorem sft_two_state_perron_le_indepWeight {α : Type*} [Fintype α]
    {sep : α → α → Prop} (hsep_irrefl : ∀ a, ¬ sep a a) (hsep_symm : ∀ ⦃a b⦄, sep a b → sep b a)
    (sft : TwoStateDelayedSFT α sep) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a)
    {v : Fin 2 → ℝ} (hv_nonneg : ∀ i : Fin 2, 0 ≤ v i) (hv_pos : ∃ i : Fin 2, 0 < v i)
    {lam : ℝ} (hsub : ∀ i : Fin 2, lam * v i ≤ (sft.weightMatrix w).mulVec v i) :
    lam ≤ indepWeight sep w := by
  let M := sft.weightMatrix w
  let W := indepWeight sep w
  have h00_11 : M 0 0 + M 1 1 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 0 1
  have h01_10 : M 0 1 + M 1 0 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 1 0
  have h00_10 : M 0 0 + M 1 0 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 0 0
  have h01_11 : M 0 1 + M 1 1 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 1 1
  have ha_nn : 0 ≤ M 0 0 := twoState_matrix_nonneg sft hw 0 0
  have hb_nn : 0 ≤ M 0 1 := twoState_matrix_nonneg sft hw 0 1
  have hc_nn : 0 ≤ M 1 0 := twoState_matrix_nonneg sft hw 1 0
  have hd_nn : 0 ≤ M 1 1 := twoState_matrix_nonneg sft hw 1 1
  have hrow0 : lam * v 0 ≤ M 0 0 * v 0 + M 0 1 * v 1 := by
    simpa [M, Matrix.mulVec, dotProduct, Fin.sum_univ_two] using hsub 0
  have hrow1 : lam * v 1 ≤ M 1 0 * v 0 + M 1 1 * v 1 := by
    simpa [M, Matrix.mulVec, dotProduct, Fin.sum_univ_two] using hsub 1
  by_contra hlt
  push Not at hlt
  have hWa_lt : W - M 0 0 < lam - M 0 0 := by linarith
  have hWd_lt : W - M 1 1 < lam - M 1 1 := by linarith
  have hWa_nn : 0 ≤ W - M 0 0 := by linarith
  have hWd_nn : 0 ≤ W - M 1 1 := by linarith
  have hla_pos : 0 < lam - M 0 0 := by linarith
  have hld_pos : 0 < lam - M 1 1 := by linarith
  have hv0_nn : 0 ≤ v 0 := hv_nonneg 0
  have hv1_nn : 0 ≤ v 1 := hv_nonneg 1
  have hv0_pos : 0 < v 0 := by
    by_contra h0
    have hv0_eq : v 0 = 0 := le_antisymm (not_lt.mp h0) hv0_nn
    have hv1_pos : 0 < v 1 := by
      rcases hv_pos with ⟨i, hi⟩
      fin_cases i
      · exact absurd hv0_eq hi.ne'
      · exact hi
    rw [hv0_eq, mul_zero, zero_add] at hrow1
    nlinarith
  have hv1_pos : 0 < v 1 := by
    by_contra h1
    have hv1_eq : v 1 = 0 := le_antisymm (not_lt.mp h1) hv1_nn
    rw [hv1_eq, mul_zero, add_zero] at hrow0
    nlinarith
  have hmul_lhs : (lam - M 0 0) * v 0 ≤ M 0 1 * v 1 := by linarith
  have hmul_rhs : (lam - M 1 1) * v 1 ≤ M 1 0 * v 0 := by linarith
  have hprod_ineq :
      ((lam - M 0 0) * (lam - M 1 1)) * (v 0 * v 1) ≤ (M 0 1 * M 1 0) * (v 0 * v 1) := by
    have h1 := mul_le_mul hmul_lhs hmul_rhs (by positivity) (by positivity)
    linarith [h1]
  have hvv_pos : 0 < v 0 * v 1 := mul_pos hv0_pos hv1_pos
  have hquad_le : (lam - M 0 0) * (lam - M 1 1) ≤ M 0 1 * M 1 0 :=
    le_of_mul_le_mul_right hprod_ineq hvv_pos
  have hbc_le : M 0 1 * M 1 0 ≤ (W - M 0 0) * (W - M 1 1) := by
    rw [mul_comm (M 0 1) (M 1 0)]
    exact mul_le_mul (by linarith) (by linarith) hb_nn hWa_nn
  have hWW_lt : (W - M 0 0) * (W - M 1 1) < (lam - M 0 0) * (lam - M 1 1) := by
    calc (W - M 0 0) * (W - M 1 1)
        ≤ (W - M 0 0) * (lam - M 1 1) := mul_le_mul_of_nonneg_left hWd_lt.le hWa_nn
      _ < (lam - M 0 0) * (lam - M 1 1) := mul_lt_mul_of_pos_right hWa_lt hld_pos
  linarith

/-- Minimum-row-sum bound for `S = 2` delayed-separation SFTs (`test_sft_trellis.py` objective). -/
theorem sft_two_state_min_row_sum_le_indepWeight {α : Type*} [Fintype α]
    {sep : α → α → Prop} (hsep_irrefl : ∀ a, ¬ sep a a) (hsep_symm : ∀ ⦃a b⦄, sep a b → sep b a)
    (sft : TwoStateDelayedSFT α sep) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a) :
    min (sft.weightMatrix w 0 0 + sft.weightMatrix w 0 1)
        (sft.weightMatrix w 1 0 + sft.weightMatrix w 1 1) ≤ indepWeight sep w := by
  refine sft_two_state_perron_le_indepWeight hsep_irrefl hsep_symm sft hw
    (v := fun _ => (1 : ℝ)) (fun _ => zero_le_one) ⟨0, zero_lt_one⟩ ?_
  intro i
  fin_cases i
  · simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two]

/-- Characteristic-polynomial bound for `S = 2` delayed-separation SFTs: every real root `lam`
of the characteristic polynomial of `sft.weightMatrix w` satisfies `|lam| ≤ indepWeight sep w`. -/
theorem sft_two_state_charpoly_abs_le_indepWeight {α : Type*} [Fintype α]
    {sep : α → α → Prop} (hsep_irrefl : ∀ a, ¬ sep a a) (hsep_symm : ∀ ⦃a b⦄, sep a b → sep b a)
    (sft : TwoStateDelayedSFT α sep) {w : α → ℝ} (hw : ∀ a : α, 0 ≤ w a)
    {lam : ℝ}
    (hchar : lam ^ 2 - (sft.weightMatrix w 0 0 + sft.weightMatrix w 1 1) * lam +
      (sft.weightMatrix w 0 0 * sft.weightMatrix w 1 1 -
        sft.weightMatrix w 0 1 * sft.weightMatrix w 1 0) = 0) :
    |lam| ≤ indepWeight sep w := by
  let M := sft.weightMatrix w
  let W := indepWeight sep w
  have h00_11 : M 0 0 + M 1 1 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 0 1
  have h01_10 : M 0 1 + M 1 0 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 1 0
  have h00_10 : M 0 0 + M 1 0 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 0 0
  have h01_11 : M 0 1 + M 1 1 ≤ W := twoState_pair_sum_le hsep_irrefl hsep_symm sft hw 1 1
  have ha_nn : 0 ≤ M 0 0 := twoState_matrix_nonneg sft hw 0 0
  have hb_nn : 0 ≤ M 0 1 := twoState_matrix_nonneg sft hw 0 1
  have hc_nn : 0 ≤ M 1 0 := twoState_matrix_nonneg sft hw 1 0
  have hd_nn : 0 ≤ M 1 1 := twoState_matrix_nonneg sft hw 1 1
  have hW_nn : 0 ≤ W := indepWeight_nonneg sep hw
  have hWa_nn : 0 ≤ W - M 0 0 := by linarith
  have hWd_nn : 0 ≤ W - M 1 1 := by linarith
  have hbc_le : M 0 1 * M 1 0 ≤ (W - M 0 0) * (W - M 1 1) := by
    rw [mul_comm (M 0 1) (M 1 0)]
    exact mul_le_mul (by linarith) (by linarith) hb_nn hWa_nn
  have hpos_bound : lam ≤ W := by
    by_contra hlt
    push Not at hlt
    have hfac :
        (lam - M 0 0) * (lam - M 1 1) - M 0 1 * M 1 0 = 0 := by
      linear_combination hchar
    have hWW_lt : (W - M 0 0) * (W - M 1 1) < (lam - M 0 0) * (lam - M 1 1) := by
      calc (W - M 0 0) * (W - M 1 1)
          ≤ (W - M 0 0) * (lam - M 1 1) := mul_le_mul_of_nonneg_left (by linarith) hWa_nn
        _ < (lam - M 0 0) * (lam - M 1 1) := mul_lt_mul_of_pos_right (by linarith) (by linarith)
    linarith
  have hneg_bound : -W ≤ lam := by
    by_contra hlt
    push Not at hlt
    have hfac :
        ((-lam) + M 0 0) * ((-lam) + M 1 1) - M 0 1 * M 1 0 = 0 := by
      linear_combination hchar
    have hWW_lt : (W + M 0 0) * (W + M 1 1) < ((-lam) + M 0 0) * ((-lam) + M 1 1) := by
      calc (W + M 0 0) * (W + M 1 1)
          ≤ (W + M 0 0) * ((-lam) + M 1 1) :=
              mul_le_mul_of_nonneg_left (by linarith) (by linarith)
        _ < ((-lam) + M 0 0) * ((-lam) + M 1 1) :=
              mul_lt_mul_of_pos_right (by linarith) (by linarith)
    have hbc_le2 : M 0 1 * M 1 0 ≤ (W + M 0 0) * (W + M 1 1) := by
      rw [mul_comm (M 0 1) (M 1 0)]
      exact mul_le_mul (by linarith) (by linarith) hb_nn (by linarith)
    linarith
  exact abs_le.mpr ⟨hneg_bound, hpos_bound⟩

end ShannonC7
