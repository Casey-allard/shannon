/-
  Bucket30DiagSlice.lean
  Standalone pure Init-only Lean 4.32.2 formalization for Round 2 AGY (r2_p5_w14, pod5_lean).

  Proves Bucket 30's Diagonal-Slice Haemers Embedding Lemma:
    1. For any graph G, any k-tensor T with T_{i,...,i} = 1 and T_{i,j,...,j} = 0 on
       non-edges of G, the diagonal slice M_{ij} = T_{i,j,...,j} is a valid Haemers matrix
       for G (and more generally for any distinguished mode s : Fin k and any bipartition
       p : Fin k → Bool, covering every 1-vs-(k-1) flattening and the 12|34 middle cut).
    2. Covers clique-fitting k-tensors, P_3-fitting 3-tensors (all 3 modes), strong-product
       (G ⊠ H) Kronecker functoriality, and r-block Haemers matrix embeddings.
    3. Embeds every bipartition slice (scalar and r-block) verbatim as a submatrix of the
       corresponding flattening matrix of T, proving rank(flattening T p) ≥ rank(slice).
    4. Develops constructive RREF linear algebra over an arbitrary field F (zero sorry,
       zero Mathlib, zero custom axioms) proving:
         - biorthogonal/independent vectors have length ≤ dim(span),
         - Grassmann/submodular dimension inequality dim(A ∪ B) + dim(I) ≤ dim(A) + dim(B),
         - orthogonality bound dim(U_S) + dim(W_T) ≤ r for non-edge bicliques (A21.2).
    5. Proves the exact fractional Haemers floors over EVERY field F (all characteristics):
         - H_f^F(C_5) ≥ 5/2  (i.e. 5 * m ≤ 2 * r for every m-block Haemers matrix of C_5),
         - H_f^F(C_7) ≥ 7/2  (i.e. 7 * m ≤ 2 * r for every m-block Haemers matrix of C_7),
       yielding unconditional flattening-rank lower bounds:
         - 7 ≤ 2 * r (hence 4 ≤ r) for any scalar k-tensor fitting C_7 across any slice,
           any middle cut F_{12|34} of a clique-fitting 4-tensor, or any mode of a P_3-fitting 3-tensor;
         - 7 * m ≤ 2 * r (rate r / m ≥ 7/2 = 3.5 > ϑ(C_7)) for any m-block k-tensor fitting C_7.
    6. Exhibits a concrete non-vacuous rank-4 witness on C_7 over F_2 lifted to a P_3 3-tensor,
       confirming tightness minrk_{F_2}(C_7) = 4 and diagSlice = M_witness.
-/

namespace Bucket30DiagSlice

universe u v w

/-! ## Section 1: Minimal Algebraic Hierarchy (Ring / CommRing / Field) -/

class RingLike (R : Type u) extends Zero R, One R, Add R, Neg R, Mul R where
  add_assoc     : ∀ a b c : R, (a + b) + c = a + (b + c)
  zero_add      : ∀ a : R, 0 + a = a
  add_zero      : ∀ a : R, a + 0 = a
  add_comm      : ∀ a b : R, a + b = b + a
  add_neg_self  : ∀ a : R, a + (-a) = 0
  mul_assoc     : ∀ a b c : R, (a * b) * c = a * (b * c)
  one_mul       : ∀ a : R, 1 * a = a
  mul_one       : ∀ a : R, a * 1 = a
  left_distrib  : ∀ a b c : R, a * (b + c) = a * b + a * c
  right_distrib : ∀ a b c : R, (a + b) * c = a * c + b * c

class CommRingLike (R : Type u) extends RingLike R where
  mul_comm : ∀ a b : R, a * b = b * a

class FieldLike (F : Type u) extends CommRingLike F where
  inv            : F → F
  zero_ne_one    : (0 : F) ≠ (1 : F)
  mul_inv_cancel : ∀ a : F, a ≠ 0 → a * inv a = 1

namespace RingLike

variable {R : Type u} [RingLike R]

def rsub (a b : R) : R := a + (-b)

theorem neg_add_self (a : R) : (-a) + a = 0 := by
  rw [add_comm, add_neg_self]

theorem add_left_cancel {a b c : R} (h : a + b = a + c) : b = c := by
  have h1 : (-a) + (a + b) = (-a) + (a + c) := congrArg ((-a) + ·) h
  rw [← add_assoc, ← add_assoc, neg_add_self, zero_add, zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : R} (h : a + c = b + c) : a = b := by
  apply add_left_cancel (a := c)
  rw [add_comm c a, add_comm c b]
  exact h

theorem zero_mul (a : R) : (0 : R) * a = 0 := by
  apply add_left_cancel (a := (0 : R) * a)
  rw [← right_distrib, zero_add, add_zero]

theorem mul_zero (a : R) : a * (0 : R) = 0 := by
  apply add_left_cancel (a := a * (0 : R))
  rw [← left_distrib, zero_add, add_zero]

theorem neg_mul (a b : R) : (-a) * b = -(a * b) := by
  apply add_left_cancel (a := a * b)
  rw [← right_distrib, add_neg_self, zero_mul, add_neg_self]

theorem mul_neg (a b : R) : a * (-b) = -(a * b) := by
  apply add_left_cancel (a := a * b)
  rw [← left_distrib, add_neg_self, mul_zero, add_neg_self]

theorem neg_zero : (-(0 : R)) = 0 := by
  apply add_left_cancel (a := (0 : R))
  rw [add_neg_self, add_zero]

theorem neg_neg (a : R) : -(-a) = a := by
  apply add_left_cancel (a := -a)
  rw [add_neg_self, neg_add_self]

theorem neg_add (a b : R) : -(a + b) = (-a) + (-b) := by
  apply add_left_cancel (a := a + b)
  rw [add_neg_self]
  symm
  calc (a + b) + ((-a) + (-b))
      = a + (b + ((-a) + (-b))) := add_assoc _ _ _
    _ = a + (((-a) + (-b)) + b) := by rw [add_comm b ((-a) + (-b))]
    _ = a + ((-a) + ((-b) + b)) := by rw [add_assoc (-a) (-b) b]
    _ = a + ((-a) + 0)          := by rw [neg_add_self]
    _ = a + (-a)                := by rw [add_zero]
    _ = 0                       := add_neg_self a

theorem rsub_self (a : R) : rsub a a = 0 := add_neg_self a

theorem rsub_eq_zero {a b : R} (h : rsub a b = 0) : a = b := by
  apply add_right_cancel (c := -b)
  rw [add_neg_self]
  exact h

theorem rsub_zero (a : R) : rsub a 0 = a := by
  unfold rsub; rw [neg_zero, add_zero]

end RingLike

namespace FieldLike

variable {F : Type u} [FieldLike F]

theorem inv_mul_cancel (a : F) (ha : a ≠ 0) : FieldLike.inv a * a = 1 := by
  rw [CommRingLike.mul_comm]
  exact FieldLike.mul_inv_cancel a ha

end FieldLike

/-! ## Section 2: Simple Graphs, Strong Products, and Haemers Matrices -/

structure SimpleGraph (V : Type u) where
  adj      : V → V → Prop
  symm     : ∀ {u v}, adj u v → adj v u
  loopless : ∀ v, ¬ adj v v

def nonEdge {V : Type u} (G : SimpleGraph V) (u v : V) : Prop :=
  u ≠ v ∧ ¬ G.adj u v

def strongProd {V₁ : Type u} {V₂ : Type v}
    (G₁ : SimpleGraph V₁) (G₂ : SimpleGraph V₂) : SimpleGraph (V₁ × V₂) where
  adj p q := p ≠ q ∧ (p.1 = q.1 ∨ G₁.adj p.1 q.1) ∧ (p.2 = q.2 ∨ G₂.adj p.2 q.2)
  symm := by
    intro p q ⟨hne, h1, h2⟩
    refine ⟨Ne.symm hne, ?_, ?_⟩
    · cases h1 with
      | inl he => exact Or.inl he.symm
      | inr ha => exact Or.inr (G₁.symm ha)
    · cases h2 with
      | inl he => exact Or.inl he.symm
      | inr ha => exact Or.inr (G₂.symm ha)
  loopless := by
    intro p ⟨hne, _⟩
    exact hne rfl

def IsIndepSet {V : Type u} (G : SimpleGraph V) (S : List V) : Prop :=
  S.Nodup ∧ ∀ u, u ∈ S → ∀ v, v ∈ S → ¬ G.adj u v

/-- A scalar matrix `M : V → V → R` is a valid Haemers matrix for `G` (unit diagonal). -/
structure IsHaemersMatrix {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (M : V → V → R) : Prop where
  diag_one     : ∀ i : V, M i i = 1
  nonEdge_zero : ∀ i j : V, i ≠ j → ¬ G.adj i j → M i j = 0

/-- General (nonzero-diagonal) Haemers matrix predicate. -/
structure IsGeneralHaemersMatrix {V : Type u} {R : Type v} [Zero R]
    (G : SimpleGraph V) (M : V → V → R) : Prop where
  diag_ne_zero : ∀ i : V, M i i ≠ 0
  nonEdge_zero : ∀ i j : V, i ≠ j → ¬ G.adj i j → M i j = 0

theorem IsHaemersMatrix.toGeneral {V : Type u} {R : Type v} [FieldLike R]
    {G : SimpleGraph V} {M : V → V → R} (hM : IsHaemersMatrix G M) :
    IsGeneralHaemersMatrix G M where
  diag_ne_zero i := by
    rw [hM.diag_one i]
    exact Ne.symm FieldLike.zero_ne_one
  nonEdge_zero := hM.nonEdge_zero

/-- An `m`-block Haemers matrix for `G`: diagonal blocks are `I_m`, non-edge blocks are `0`. -/
structure IsBlockHaemersMatrix {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (m : Nat) (M : V → V → Fin m → Fin m → R) : Prop where
  diag_id      : ∀ (i : V) (a b : Fin m), M i i a b = if a = b then 1 else 0
  nonEdge_zero : ∀ (i j : V), i ≠ j → ¬ G.adj i j → ∀ (a b : Fin m), M i j a b = 0

/-- A 1-block Haemers matrix is equivalent to a scalar Haemers matrix. -/
theorem isBlockHaemers_one_iff {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (M : V → V → R) :
    IsBlockHaemersMatrix G 1 (fun i j _ _ => M i j) ↔ IsHaemersMatrix G M := by
  constructor
  · intro h
    refine ⟨?_, ?_⟩
    · intro i
      have hi := h.diag_id i 0 0
      simp at hi
      exact hi
    · intro i j hne hnadj
      exact h.nonEdge_zero i j hne hnadj 0 0
  · intro h
    refine ⟨?_, ?_⟩
    · intro i a b
      have hab : a = b := Fin.eq_of_val_eq (by omega)
      simp [hab, h.diag_one i]
    · intro i j hne hnadj _ _
      exact h.nonEdge_zero i j hne hnadj

/-! ## Section 3: k-Tensors, Diagonal Slices, Bipartition Slices, and Fitting Lemmas -/

abbrev Tensor (k : Nat) (V : Type u) (R : Type v) := (Fin k → V) → R

/-- Constant tuple `(v, v, ..., v)`. -/
def constTuple {k : Nat} {V : Type u} (v : V) : Fin k → V := fun _ => v

/-- Bipartition tuple: `i` on slots with `p t = true`, `j` on slots with `p t = false`. -/
def bipartTuple {k : Nat} {V : Type u} (p : Fin k → Bool) (i j : V) : Fin k → V :=
  fun t => if p t then i else j

/-- Distinguished-mode tuple: `i` at slot `s`, `j` at all other slots (for `s = 0`, `(i,j,...,j)`). -/
def sliceTuple {k : Nat} {V : Type u} (s : Fin k) (i j : V) : Fin k → V :=
  fun t => if t = s then i else j

theorem bipartTuple_self {k : Nat} {V : Type u} (p : Fin k → Bool) (i : V) :
    bipartTuple p i i = constTuple i := by
  funext t
  unfold bipartTuple constTuple
  cases p t <;> rfl

theorem sliceTuple_eq_bipartTuple {k : Nat} {V : Type u} (s : Fin k) (i j : V) :
    sliceTuple s i j = bipartTuple (fun t => decide (t = s)) i j := by
  funext t
  unfold sliceTuple bipartTuple
  by_cases h : t = s <;> simp [h]

theorem sliceTuple_self {k : Nat} {V : Type u} (s : Fin k) (i : V) :
    sliceTuple s i i = constTuple i := by
  rw [sliceTuple_eq_bipartTuple, bipartTuple_self]

/-- Bipartition slice matrix `M_{ij} = T(bipartTuple p i j)`. -/
def bipartSlice {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (p : Fin k → Bool) : V → V → R :=
  fun i j => T (bipartTuple p i j)

/-- Diagonal slice matrix at distinguished mode `s`: for `s = 0`, `M_{ij} = T_{i,j,...,j}`. -/
def diagSlice {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (s : Fin k) : V → V → R :=
  fun i j => T (sliceTuple s i j)

theorem diagSlice_eq_bipartSlice {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (s : Fin k) :
    diagSlice T s = bipartSlice T (fun t => decide (t = s)) := by
  funext i j
  unfold diagSlice bipartSlice
  rw [sliceTuple_eq_bipartTuple]

/-- Hypothesis matching Bucket 30: `T_{i,...,i} = 1` and `T(sliceTuple s i j) = 0` on non-edges. -/
structure IsDiagSliceTensor {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (s : Fin k) (T : Tensor k V R) : Prop where
  diag_one     : ∀ i : V, T (constTuple i) = 1
  nonEdge_zero : ∀ i j : V, i ≠ j → ¬ G.adj i j → T (sliceTuple s i j) = 0

/-- Bipartition-slice fitting hypothesis for an arbitrary bipartition `p : Fin k → Bool`. -/
structure IsBipartSliceTensor {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (p : Fin k → Bool) (T : Tensor k V R) : Prop where
  diag_one     : ∀ i : V, T (constTuple i) = 1
  nonEdge_zero : ∀ i j : V, i ≠ j → ¬ G.adj i j → T (bipartTuple p i j) = 0

/-- Full (clique-fitting) `k`-tensor: `T_{i,...,i} = 1` and `T = 0` if any two indices form a non-edge. -/
structure IsCliqueFittingTensor {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (T : Tensor k V R) : Prop where
  diag_one     : ∀ i : V, T (constTuple i) = 1
  nonEdge_zero : ∀ idx : Fin k → V, ∀ a b : Fin k,
    idx a ≠ idx b → ¬ G.adj (idx a) (idx b) → T idx = 0

/-- `P_3`-fitting 3-tensor: `T_{i,i,i} = 1` and `T_{x,y,z} = 0` whenever `(x,y)` or `(y,z)` is a non-edge. -/
structure IsP3FittingTensor {V : Type u} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (T : Tensor 3 V R) : Prop where
  diag_one : ∀ i : V, T (constTuple i) = 1
  zero_01  : ∀ idx : Fin 3 → V, idx 0 ≠ idx 1 → ¬ G.adj (idx 0) (idx 1) → T idx = 0
  zero_12  : ∀ idx : Fin 3 → V, idx 1 ≠ idx 2 → ¬ G.adj (idx 1) (idx 2) → T idx = 0

/-- **Main Theorem 1 (Bipartition Slice):** For any bipartition `p : Fin k → Bool`,
    if `T_{i,...,i} = 1` and `T(bipartTuple p i j) = 0` on non-edges, then `bipartSlice T p`
    is a valid Haemers matrix for `G`. -/
theorem bipartSlice_isHaemers {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {p : Fin k → Bool} {T : Tensor k V R}
    (hT : IsBipartSliceTensor G p T) :
    IsHaemersMatrix G (bipartSlice T p) where
  diag_one i := by
    unfold bipartSlice
    rw [bipartTuple_self, hT.diag_one i]
  nonEdge_zero i j hne hnadj := hT.nonEdge_zero i j hne hnadj

/-- **Main Theorem 1a (Diagonal Slice, arbitrary mode `s`):**
    For any `k`-tensor `T` with `T_{i,...,i} = 1` and `T(sliceTuple s i j) = 0` on non-edges,
    `diagSlice T s` is a valid Haemers matrix for `G`. -/
theorem diagSlice_isHaemers {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {s : Fin k} {T : Tensor k V R}
    (hT : IsDiagSliceTensor G s T) :
    IsHaemersMatrix G (diagSlice T s) where
  diag_one i := by
    unfold diagSlice
    rw [sliceTuple_self, hT.diag_one i]
  nonEdge_zero i j hne hnadj := hT.nonEdge_zero i j hne hnadj

/-- **Main Theorem 1b (Explicit slot-0 specialization `M_{ij} = T_{i,j,...,j}`):** -/
theorem diagSlice0_isHaemers {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor (k + 1) V R}
    (hdiag : ∀ i : V, T (constTuple i) = 1)
    (hoff  : ∀ i j : V, i ≠ j → ¬ G.adj i j → T (sliceTuple 0 i j) = 0) :
    IsHaemersMatrix G (diagSlice T 0) :=
  diagSlice_isHaemers ⟨hdiag, hoff⟩

/-- Any non-constant bipartition turns a clique-fitting `k`-tensor into a valid Haemers matrix. -/
theorem cliqueFitting_isBipartSlice {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor k V R}
    (hT : IsCliqueFittingTensor G T)
    (p : Fin k → Bool)
    (ha : ∃ a : Fin k, p a = true)
    (hb : ∃ b : Fin k, p b = false) :
    IsBipartSliceTensor G p T where
  diag_one := hT.diag_one
  nonEdge_zero i j hne hnadj := by
    rcases ha with ⟨a, hpa⟩
    rcases hb with ⟨b, hpb⟩
    apply hT.nonEdge_zero (bipartTuple p i j) a b
    · simp [bipartTuple, hpa, hpb, hne]
    · simp [bipartTuple, hpa, hpb, hnadj]

theorem cliqueFitting_bipartSlice_isHaemers {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor k V R}
    (hT : IsCliqueFittingTensor G T)
    (p : Fin k → Bool)
    (ha : ∃ a : Fin k, p a = true)
    (hb : ∃ b : Fin k, p b = false) :
    IsHaemersMatrix G (bipartSlice T p) :=
  bipartSlice_isHaemers (cliqueFitting_isBipartSlice hT p ha hb)

theorem cliqueFitting_diagSlice_isHaemers {k : Nat} {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor k V R}
    (hT : IsCliqueFittingTensor G T) (hk : 2 ≤ k) (s : Fin k) :
    IsHaemersMatrix G (diagSlice T s) := by
  rw [diagSlice_eq_bipartSlice]
  apply cliqueFitting_bipartSlice_isHaemers hT
  · exact ⟨s, by simp⟩
  · by_cases hs : s.val = 0
    · exact ⟨⟨1, by omega⟩, by simp only [decide_eq_false_iff_not]; intro h; have hv := congrArg Fin.val h; simp at hv; omega⟩
    · exact ⟨⟨0, by omega⟩, by simp only [decide_eq_false_iff_not]; intro h; have hv := congrArg Fin.val h; simp at hv; omega⟩

/-- Middle-cut bipartition `12|34` on a 4-tensor: `M_{ij} = T_{i,i,j,j}`. -/
def middleCut12_34 : Fin 4 → Bool := fun t => decide (t.val < 2)

theorem middleCut12_34_isHaemers {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor 4 V R}
    (hT : IsCliqueFittingTensor G T) :
    IsHaemersMatrix G (bipartSlice T middleCut12_34) :=
  cliqueFitting_bipartSlice_isHaemers hT middleCut12_34
    ⟨0, by decide⟩ ⟨2, by decide⟩

/-- Every mode `s ∈ {0, 1, 2}` of a `P_3`-fitting 3-tensor yields a valid Haemers matrix. -/
theorem p3Fitting_diagSlice_isHaemers {V : Type u} {R : Type v} [Zero R] [One R]
    {G : SimpleGraph V} {T : Tensor 3 V R}
    (hT : IsP3FittingTensor G T) (s : Fin 3) :
    IsHaemersMatrix G (diagSlice T s) := by
  apply diagSlice_isHaemers
  refine ⟨hT.diag_one, ?_⟩
  intro i j hne hnadj
  match s with
  | ⟨0, _⟩ =>
    exact hT.zero_01 (sliceTuple 0 i j)
      (by simpa [sliceTuple] using hne)
      (by simpa [sliceTuple] using hnadj)
  | ⟨1, _⟩ =>
    exact hT.zero_01 (sliceTuple 1 i j)
      (by simpa [sliceTuple] using Ne.symm hne)
      (by simpa [sliceTuple] using (fun h => hnadj (G.symm h)))
  | ⟨2, _⟩ =>
    exact hT.zero_12 (sliceTuple 2 i j)
      (by simpa [sliceTuple] using Ne.symm hne)
      (by simpa [sliceTuple] using (fun h => hnadj (G.symm h)))

/-! ## Section 4: Strong-Product / Kronecker Functoriality -/

def tensorKron {k : Nat} {V₁ : Type u} {V₂ : Type v} {R : Type w} [Mul R]
    (T₁ : Tensor k V₁ R) (T₂ : Tensor k V₂ R) : Tensor k (V₁ × V₂) R :=
  fun idx => T₁ (fun t => (idx t).1) * T₂ (fun t => (idx t).2)

theorem bipartSlice_kron {k : Nat} {V₁ : Type u} {V₂ : Type v} {R : Type w} [Mul R]
    (T₁ : Tensor k V₁ R) (T₂ : Tensor k V₂ R) (p : Fin k → Bool)
    (i₁ j₁ : V₁) (i₂ j₂ : V₂) :
    bipartSlice (tensorKron T₁ T₂) p (i₁, i₂) (j₁, j₂) =
      bipartSlice T₁ p i₁ j₁ * bipartSlice T₂ p i₂ j₂ := by
  unfold bipartSlice tensorKron
  congr 1
  · congr 1; funext t; unfold bipartTuple; cases p t <;> rfl
  · congr 1; funext t; unfold bipartTuple; cases p t <;> rfl

theorem diagSlice_kron {k : Nat} {V₁ : Type u} {V₂ : Type v} {R : Type w} [Mul R]
    (T₁ : Tensor k V₁ R) (T₂ : Tensor k V₂ R) (s : Fin k)
    (i₁ j₁ : V₁) (i₂ j₂ : V₂) :
    diagSlice (tensorKron T₁ T₂) s (i₁, i₂) (j₁, j₂) =
      diagSlice T₁ s i₁ j₁ * diagSlice T₂ s i₂ j₂ := by
  rw [diagSlice_eq_bipartSlice, diagSlice_eq_bipartSlice, diagSlice_eq_bipartSlice]
  exact bipartSlice_kron T₁ T₂ _ i₁ j₁ i₂ j₂

theorem isBipartSliceTensor_kron {k : Nat} {V₁ : Type u} {V₂ : Type v} {R : Type w}
    [RingLike R] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {p : Fin k → Bool}
    {T₁ : Tensor k V₁ R} {T₂ : Tensor k V₂ R}
    (h₁ : IsBipartSliceTensor G₁ p T₁) (h₂ : IsBipartSliceTensor G₂ p T₂) :
    IsBipartSliceTensor (strongProd G₁ G₂) p (tensorKron T₁ T₂) where
  diag_one := by
    intro ⟨i₁, i₂⟩
    change T₁ (constTuple i₁) * T₂ (constTuple i₂) = 1
    rw [h₁.diag_one i₁, h₂.diag_one i₂, RingLike.one_mul]
  nonEdge_zero := by
    intro ⟨i₁, i₂⟩ ⟨j₁, j₂⟩ hne hnadj
    change bipartSlice (tensorKron T₁ T₂) p (i₁, i₂) (j₁, j₂) = 0
    rw [bipartSlice_kron]
    by_cases he1 : i₁ = j₁
    · have hne2 : i₂ ≠ j₂ := by intro he2; apply hne; rw [he1, he2]
      have hn2 : ¬ G₂.adj i₂ j₂ := fun ha2 => hnadj ⟨hne, Or.inl he1, Or.inr ha2⟩
      rw [show bipartSlice T₂ p i₂ j₂ = 0 from h₂.nonEdge_zero i₂ j₂ hne2 hn2, RingLike.mul_zero]
    · by_cases ha1 : G₁.adj i₁ j₁
      · by_cases he2 : i₂ = j₂
        · exact False.elim (hnadj ⟨hne, Or.inr ha1, Or.inl he2⟩)
        · have hn2 : ¬ G₂.adj i₂ j₂ := fun ha2 => hnadj ⟨hne, Or.inr ha1, Or.inr ha2⟩
          rw [show bipartSlice T₂ p i₂ j₂ = 0 from h₂.nonEdge_zero i₂ j₂ he2 hn2, RingLike.mul_zero]
      · rw [show bipartSlice T₁ p i₁ j₁ = 0 from h₁.nonEdge_zero i₁ j₁ he1 ha1, RingLike.zero_mul]

theorem isDiagSliceTensor_kron {k : Nat} {V₁ : Type u} {V₂ : Type v} {R : Type w}
    [RingLike R] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {s : Fin k}
    {T₁ : Tensor k V₁ R} {T₂ : Tensor k V₂ R}
    (h₁ : IsDiagSliceTensor G₁ s T₁) (h₂ : IsDiagSliceTensor G₂ s T₂) :
    IsDiagSliceTensor (strongProd G₁ G₂) s (tensorKron T₁ T₂) := by
  have hb1 : IsBipartSliceTensor G₁ (fun t => decide (t = s)) T₁ :=
    ⟨h₁.diag_one, fun i j hne hn => by rw [← sliceTuple_eq_bipartTuple]; exact h₁.nonEdge_zero i j hne hn⟩
  have hb2 : IsBipartSliceTensor G₂ (fun t => decide (t = s)) T₂ :=
    ⟨h₂.diag_one, fun i j hne hn => by rw [← sliceTuple_eq_bipartTuple]; exact h₂.nonEdge_zero i j hne hn⟩
  have hb := isBipartSliceTensor_kron hb1 hb2
  exact ⟨hb.diag_one, fun i j hne hn => by rw [sliceTuple_eq_bipartTuple]; exact hb.nonEdge_zero i j hne hn⟩

/-! ## Section 5: r-Block Tensors and Block Haemers Embeddings -/

abbrev BlockTensor (k : Nat) (V : Type u) (m : Nat) (R : Type v) :=
  (Fin k → V) → (Fin k → Fin m) → R

def blockBipartSlice {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    (T : BlockTensor k V m R) (p : Fin k → Bool) : V → V → Fin m → Fin m → R :=
  fun i j a b => T (bipartTuple p i j) (bipartTuple p a b)

def blockDiagSlice {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    (T : BlockTensor k V m R) (s : Fin k) : V → V → Fin m → Fin m → R :=
  fun i j a b => T (sliceTuple s i j) (sliceTuple s a b)

structure IsBlockBipartTensor {k : Nat} {V : Type u} {m : Nat} {R : Type v} [Zero R] [One R]
    (G : SimpleGraph V) (p : Fin k → Bool) (T : BlockTensor k V m R) : Prop where
  diag_id      : ∀ (i : V) (a b : Fin m),
    T (constTuple i) (bipartTuple p a b) = if a = b then 1 else 0
  nonEdge_zero : ∀ (i j : V), i ≠ j → ¬ G.adj i j → ∀ (a b : Fin m),
    T (bipartTuple p i j) (bipartTuple p a b) = 0

theorem blockBipartSlice_isBlockHaemers {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    [Zero R] [One R] {G : SimpleGraph V} {p : Fin k → Bool} {T : BlockTensor k V m R}
    (hT : IsBlockBipartTensor G p T) :
    IsBlockHaemersMatrix G m (blockBipartSlice T p) where
  diag_id i a b := by
    unfold blockBipartSlice
    rw [bipartTuple_self, hT.diag_id i a b]
  nonEdge_zero i j hne hnadj a b := hT.nonEdge_zero i j hne hnadj a b

theorem blockDiagSlice_isBlockHaemers {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    [Zero R] [One R] {G : SimpleGraph V} {s : Fin k} {T : BlockTensor k V m R}
    (hdiag : ∀ (i : V) (a b : Fin m), T (constTuple i) (sliceTuple s a b) = if a = b then 1 else 0)
    (hoff  : ∀ (i j : V), i ≠ j → ¬ G.adj i j → ∀ (a b : Fin m),
      T (sliceTuple s i j) (sliceTuple s a b) = 0) :
    IsBlockHaemersMatrix G m (blockDiagSlice T s) where
  diag_id i a b := by
    unfold blockDiagSlice
    rw [sliceTuple_self, hdiag i a b]
  nonEdge_zero i j hne hnadj a b := hoff i j hne hnadj a b

/-! ## Section 6: Exact Submatrix Embedding into Flattenings -/

abbrev RowIdx {k : Nat} (p : Fin k → Bool) (V : Type u) := { t : Fin k // p t = true } → V
abbrev ColIdx {k : Nat} (p : Fin k → Bool) (V : Type u) := { t : Fin k // p t = false } → V

def mergeBipart {k : Nat} {V : Type u} (p : Fin k → Bool)
    (r : RowIdx p V) (c : ColIdx p V) : Fin k → V :=
  fun t => match hp : p t with
    | true  => r ⟨t, hp⟩
    | false => c ⟨t, hp⟩

def embRow {k : Nat} {V : Type u} (p : Fin k → Bool) (i : V) : RowIdx p V := fun _ => i
def embCol {k : Nat} {V : Type u} (p : Fin k → Bool) (j : V) : ColIdx p V := fun _ => j

theorem mergeBipart_emb {k : Nat} {V : Type u} (p : Fin k → Bool) (i j : V) :
    mergeBipart p (embRow p i) (embCol p j) = bipartTuple p i j := by
  funext t
  unfold mergeBipart embRow embCol bipartTuple
  cases p t <;> rfl

/-- Flattening matrix of a `k`-tensor `T` across bipartition `p`. -/
def flattening {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (p : Fin k → Bool) : RowIdx p V → ColIdx p V → R :=
  fun r c => T (mergeBipart p r c)

/-- Mode-`s` flattening matrix of `T`. -/
def modeFlattening {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (s : Fin k) :
    RowIdx (fun t => decide (t = s)) V → ColIdx (fun t => decide (t = s)) V → R :=
  flattening T (fun t => decide (t = s))

/-- **Exact Submatrix Embedding Theorem:** `bipartSlice T p` is literally a submatrix of `flattening T p`. -/
theorem bipartSlice_submatrix_flattening {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (p : Fin k → Bool) (i j : V) :
    flattening T p (embRow p i) (embCol p j) = bipartSlice T p i j := by
  unfold flattening bipartSlice
  rw [mergeBipart_emb]

theorem diagSlice_submatrix_modeFlattening {k : Nat} {V : Type u} {R : Type v}
    (T : Tensor k V R) (s : Fin k) (i j : V) :
    modeFlattening T s (embRow _ i) (embCol _ j) = diagSlice T s i j := by
  unfold modeFlattening
  rw [bipartSlice_submatrix_flattening, diagSlice_eq_bipartSlice]

/-- Flattening matrix of an `m`-block `k`-tensor `T` across bipartition `p`. -/
def blockFlattening {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    (T : BlockTensor k V m R) (p : Fin k → Bool) :
    (RowIdx p V × RowIdx p (Fin m)) → (ColIdx p V × ColIdx p (Fin m)) → R :=
  fun (rv, rm) (cv, cm) => T (mergeBipart p rv cv) (mergeBipart p rm cm)

theorem blockBipartSlice_submatrix_flattening {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    (T : BlockTensor k V m R) (p : Fin k → Bool) (i j : V) (a b : Fin m) :
    blockFlattening T p (embRow p i, embRow p a) (embCol p j, embCol p b) =
      blockBipartSlice T p i j a b := by
  change T (mergeBipart p (embRow p i) (embCol p j)) (mergeBipart p (embRow p a) (embCol p b)) =
    T (bipartTuple p i j) (bipartTuple p a b)
  rw [mergeBipart_emb, mergeBipart_emb]

/-! ## Section 7: Finite Sums and Factorization Rank -/

def finSum {R : Type u} [Zero R] [Add R] : ∀ {n : Nat}, (Fin n → R) → R
  | 0,     _ => 0
  | _ + 1, f => f 0 + finSum (fun i => f i.succ)

section FinSumLemmas

variable {R : Type u} [RingLike R]

theorem finSum_zero {n : Nat} : finSum (fun _ : Fin n => (0 : R)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change (0 : R) + finSum (fun _ : Fin n => (0 : R)) = 0
    rw [ih, RingLike.add_zero]

theorem finSum_add {n : Nat} (f g : Fin n → R) :
    finSum (fun i => f i + g i) = finSum f + finSum g := by
  induction n with
  | zero =>
    change (0 : R) = 0 + 0
    rw [RingLike.add_zero]
  | succ n ih =>
    change (f 0 + g 0) + finSum (fun i => f i.succ + g i.succ) =
      (f 0 + finSum (fun i => f i.succ)) + (g 0 + finSum (fun i => g i.succ))
    rw [ih]
    calc (f 0 + g 0) + (finSum (fun i => f i.succ) + finSum (fun i => g i.succ))
        = f 0 + (g 0 + (finSum (fun i => f i.succ) + finSum (fun i => g i.succ))) := RingLike.add_assoc _ _ _
      _ = f 0 + ((g 0 + finSum (fun i => f i.succ)) + finSum (fun i => g i.succ)) := by rw [← RingLike.add_assoc (g 0)]
      _ = f 0 + ((finSum (fun i => f i.succ) + g 0) + finSum (fun i => g i.succ)) := by rw [RingLike.add_comm (g 0)]
      _ = f 0 + (finSum (fun i => f i.succ) + (g 0 + finSum (fun i => g i.succ))) := by rw [RingLike.add_assoc]
      _ = (f 0 + finSum (fun i => f i.succ)) + (g 0 + finSum (fun i => g i.succ)) := (RingLike.add_assoc _ _ _).symm

theorem finSum_neg {n : Nat} (f : Fin n → R) :
    finSum (fun i => -(f i)) = -(finSum f) := by
  induction n with
  | zero =>
    change (0 : R) = -(0 : R)
    exact RingLike.neg_zero.symm
  | succ n ih =>
    change -(f 0) + finSum (fun i => -(f i.succ)) = -(f 0 + finSum (fun i => f i.succ))
    rw [ih, RingLike.neg_add]

theorem finSum_mul_left {n : Nat} (c : R) (f : Fin n → R) :
    finSum (fun i => c * f i) = c * finSum f := by
  induction n with
  | zero =>
    change (0 : R) = c * 0
    exact (RingLike.mul_zero c).symm
  | succ n ih =>
    change c * f 0 + finSum (fun i => c * f i.succ) = c * (f 0 + finSum (fun i => f i.succ))
    rw [ih, RingLike.left_distrib]

theorem finSum_mul_right {n : Nat} (f : Fin n → R) (c : R) :
    finSum (fun i => f i * c) = finSum f * c := by
  induction n with
  | zero =>
    change (0 : R) = 0 * c
    exact (RingLike.zero_mul c).symm
  | succ n ih =>
    change f 0 * c + finSum (fun i => f i.succ * c) = (f 0 + finSum (fun i => f i.succ)) * c
    rw [ih, RingLike.right_distrib]

theorem finSum_congr {n : Nat} {f g : Fin n → R} (h : ∀ i, f i = g i) :
    finSum f = finSum g := by
  congr 1; funext i; exact h i

theorem finSum_eq_of_unique {n : Nat} (p : Fin n) (f : Fin n → R)
    (h : ∀ q : Fin n, q ≠ p → f q = 0) :
    finSum f = f p := by
  induction n with
  | zero => exact Fin.elim0 p
  | succ n ih =>
    cases p using Fin.cases with
    | zero =>
      change f 0 + finSum (fun i => f i.succ) = f 0
      have hrest : finSum (fun i => f i.succ) = 0 := by
        rw [finSum_congr (fun i => h i.succ (Fin.succ_ne_zero i))]
        exact finSum_zero
      rw [hrest, RingLike.add_zero]
    | succ p' =>
      change f 0 + finSum (fun i => f i.succ) = f p'.succ
      have h0 : f 0 = 0 := h 0 (Ne.symm (Fin.succ_ne_zero p'))
      rw [h0, RingLike.zero_add]
      exact ih p' (fun i => f i.succ) (fun q hq => h q.succ (fun heq => hq (Fin.eq_of_val_eq (by
        have := congrArg Fin.val heq; simp at this; exact this))))

end FinSumLemmas

/-- Matrix `M : I → J → R` has factorization rank `≤ r` iff `M = U · W` through `Fin r`. -/
def HasFactorRank {I : Type u} {J : Type v} {R : Type w} [Zero R] [Add R] [Mul R]
    (M : I → J → R) (r : Nat) : Prop :=
  ∃ (U : I → Fin r → R) (W : Fin r → J → R), ∀ i j, M i j = finSum (fun q => U i q * W q j)

/-- Factorization rank is monotone under pulling back rows and columns (submatrices). -/
theorem hasFactorRank_submatrix {I : Type u} {J : Type v} {I' : Type _} {J' : Type _}
    {R : Type w} [Zero R] [Add R] [Mul R]
    {M : I → J → R} {r : Nat} (hM : HasFactorRank M r)
    (f : I' → I) (g : J' → J) :
    HasFactorRank (fun i j => M (f i) (g j)) r := by
  rcases hM with ⟨U, W, hUW⟩
  exact ⟨fun i q => U (f i) q, fun q j => W q (g j), fun i j => hUW (f i) (g j)⟩

/-- Any flattening rank upper bound bounds the bipartition slice rank. -/
theorem flattening_rank_ge_bipartSlice_rank {k : Nat} {V : Type u} {R : Type v}
    [Zero R] [Add R] [Mul R] {T : Tensor k V R} {p : Fin k → Bool} {r : Nat}
    (h : HasFactorRank (flattening T p) r) :
    HasFactorRank (bipartSlice T p) r := by
  have hsub := hasFactorRank_submatrix h (embRow p) (embCol p)
  have heq : (fun i j => flattening T p (embRow p i) (embCol p j)) = bipartSlice T p := by
    funext i j; exact bipartSlice_submatrix_flattening T p i j
  rwa [heq] at hsub

/-- Any mode-`s` flattening rank upper bound bounds the diagonal slice rank. -/
theorem modeFlattening_rank_ge_diagSlice_rank {k : Nat} {V : Type u} {R : Type v}
    [Zero R] [Add R] [Mul R] {T : Tensor k V R} {s : Fin k} {r : Nat}
    (h : HasFactorRank (modeFlattening T s) r) :
    HasFactorRank (diagSlice T s) r := by
  rw [diagSlice_eq_bipartSlice]
  exact flattening_rank_ge_bipartSlice_rank h

/-- Any `m`-block flattening rank upper bound bounds the `m`-block slice rank. -/
theorem blockFlattening_rank_ge_blockSlice_rank {k : Nat} {V : Type u} {m : Nat} {R : Type v}
    [Zero R] [Add R] [Mul R] {T : BlockTensor k V m R} {p : Fin k → Bool} {r : Nat}
    (h : HasFactorRank (blockFlattening T p) r) :
    HasFactorRank (fun (p1 : V × Fin m) (p2 : V × Fin m) => blockBipartSlice T p p1.1 p2.1 p1.2 p2.2) r := by
  have hsub := hasFactorRank_submatrix h
    (fun (x : V × Fin m) => (embRow p x.1, embRow p x.2))
    (fun (y : V × Fin m) => (embCol p y.1, embCol p y.2))
  have heq :
      (fun (x : V × Fin m) (y : V × Fin m) =>
        blockFlattening T p (embRow p x.1, embRow p x.2) (embCol p y.1, embCol p y.2)) =
      (fun (x : V × Fin m) (y : V × Fin m) => blockBipartSlice T p x.1 y.1 x.2 y.2) := by
    funext x y; exact blockBipartSlice_submatrix_flattening T p x.1 y.1 x.2 y.2
  rwa [heq] at hsub

/-! ## Section 8: Constructive RREF Linear Algebra over an Arbitrary Field -/

abbrev Vec (r : Nat) (F : Type u) := Fin r → F

section LinearAlgebra

variable {r : Nat} {F : Type u} [FieldLike F]

def vZero : Vec r F := fun _ => 0
def vAdd (u v : Vec r F) : Vec r F := fun q => u q + v q
def vNeg (u : Vec r F) : Vec r F := fun q => -(u q)
def vSub (u v : Vec r F) : Vec r F := fun q => u q + -(v q)
def vSmul (c : F) (u : Vec r F) : Vec r F := fun q => c * u q
def dot (u w : Vec r F) : F := finSum (fun q => u q * w q)

theorem dot_zero_left (w : Vec r F) : dot vZero w = 0 := by
  unfold dot vZero
  rw [finSum_congr (fun q => RingLike.zero_mul (w q))]
  exact finSum_zero

theorem dot_zero_right (u : Vec r F) : dot u vZero = 0 := by
  unfold dot vZero
  rw [finSum_congr (fun q => RingLike.mul_zero (u q))]
  exact finSum_zero

theorem dot_add_left (u₁ u₂ w : Vec r F) : dot (vAdd u₁ u₂) w = dot u₁ w + dot u₂ w := by
  unfold dot vAdd
  rw [finSum_congr (fun q => RingLike.right_distrib (u₁ q) (u₂ q) (w q))]
  exact finSum_add _ _

theorem dot_add_right (u w₁ w₂ : Vec r F) : dot u (vAdd w₁ w₂) = dot u w₁ + dot u w₂ := by
  unfold dot vAdd
  rw [finSum_congr (fun q => RingLike.left_distrib (u q) (w₁ q) (w₂ q))]
  exact finSum_add _ _

theorem dot_neg_left (u w : Vec r F) : dot (vNeg u) w = -(dot u w) := by
  unfold dot vNeg
  rw [finSum_congr (fun q => RingLike.neg_mul (u q) (w q))]
  exact finSum_neg _

theorem dot_neg_right (u w : Vec r F) : dot u (vNeg w) = -(dot u w) := by
  unfold dot vNeg
  rw [finSum_congr (fun q => RingLike.mul_neg (u q) (w q))]
  exact finSum_neg _

theorem dot_sub_left (u₁ u₂ w : Vec r F) : dot (vSub u₁ u₂) w = dot u₁ w + -(dot u₂ w) := by
  change dot (vAdd u₁ (vNeg u₂)) w = dot u₁ w + -(dot u₂ w)
  rw [dot_add_left, dot_neg_left]

theorem dot_sub_right (u w₁ w₂ : Vec r F) : dot u (vSub w₁ w₂) = dot u w₁ + -(dot u w₂) := by
  change dot u (vAdd w₁ (vNeg w₂)) = dot u w₁ + -(dot u w₂)
  rw [dot_add_right, dot_neg_right]

theorem dot_smul_left (c : F) (u w : Vec r F) : dot (vSmul c u) w = c * dot u w := by
  unfold dot vSmul
  rw [finSum_congr (fun q => RingLike.mul_assoc c (u q) (w q))]
  exact finSum_mul_left c _

theorem dot_smul_right (c : F) (u w : Vec r F) : dot u (vSmul c w) = c * dot u w := by
  unfold dot vSmul
  have h : ∀ q : Fin r, u q * (c * w q) = c * (u q * w q) := fun q => by
    rw [← RingLike.mul_assoc, CommRingLike.mul_comm (u q) c, RingLike.mul_assoc]
  rw [finSum_congr h]
  exact finSum_mul_left c _

theorem vSub_self (u : Vec r F) : vSub u u = vZero := by
  funext q; exact RingLike.add_neg_self (u q)

theorem vAdd_zero (u : Vec r F) : vAdd u vZero = u := by
  funext q; exact RingLike.add_zero (u q)

theorem vZero_add (u : Vec r F) : vAdd vZero u = u := by
  funext q; exact RingLike.zero_add (u q)

theorem vAdd_assoc (a b c : Vec r F) : vAdd (vAdd a b) c = vAdd a (vAdd b c) := by
  funext q; exact RingLike.add_assoc (a q) (b q) (c q)

theorem vAdd_comm (a b : Vec r F) : vAdd a b = vAdd b a := by
  funext q; exact RingLike.add_comm (a q) (b q)

theorem vSmul_zero (c : F) : vSmul c (vZero : Vec r F) = vZero := by
  funext q; exact RingLike.mul_zero c

theorem vZero_smul (u : Vec r F) : vSmul (0 : F) u = vZero := by
  funext q; exact RingLike.zero_mul (u q)

theorem vOne_smul (u : Vec r F) : vSmul (1 : F) u = u := by
  funext q; exact RingLike.one_mul (u q)

theorem vNeg_eq_smul (u : Vec r F) : vNeg u = vSmul (-(1 : F)) u := by
  funext q; unfold vNeg vSmul; rw [RingLike.neg_mul, RingLike.one_mul]

/-- Inductive span predicate for a list of vectors. -/
inductive InSpan : List (Vec r F) → Vec r F → Prop
  | zero {S : List (Vec r F)} : InSpan S vZero
  | add_head {v : Vec r F} {S : List (Vec r F)} {w : Vec r F} (c : F) :
      InSpan S w → InSpan (v :: S) (vAdd (vSmul c v) w)

theorem InSpan.head {v : Vec r F} {S : List (Vec r F)} : InSpan (v :: S) v := by
  have h := InSpan.add_head (v := v) (S := S) (w := vZero) (1 : F) InSpan.zero
  rwa [vOne_smul, vAdd_zero] at h

theorem InSpan.tail {v : Vec r F} {S : List (Vec r F)} {w : Vec r F} (hw : InSpan S w) :
    InSpan (v :: S) w := by
  have h := InSpan.add_head (v := v) (S := S) (w := w) (0 : F) hw
  rwa [vZero_smul, vZero_add] at h

theorem InSpan.of_mem {S : List (Vec r F)} {v : Vec r F} (hv : v ∈ S) : InSpan S v := by
  induction S with
  | nil => cases hv
  | cons a S ih =>
    cases hv with
    | head => exact InSpan.head
    | tail _ hmem => exact InSpan.tail (ih hmem)

theorem InSpan.add {S : List (Vec r F)} {u w : Vec r F}
    (hu : InSpan S u) (hw : InSpan S w) : InSpan S (vAdd u w) := by
  induction hu generalizing w with
  | zero => rw [vZero_add]; exact hw
  | @add_head v S' u' c hu' ih =>
    cases hw with
    | zero => rw [vAdd_zero]; exact InSpan.add_head c hu'
    | @add_head _ _ w' d hw' =>
      have heq :
          vAdd (vAdd (vSmul c v) u') (vAdd (vSmul d v) w') =
          vAdd (vSmul (c + d) v) (vAdd u' w') := by
        funext q
        unfold vAdd vSmul
        rw [RingLike.right_distrib]
        calc (c * v q + u' q) + (d * v q + w' q)
            = c * v q + (u' q + (d * v q + w' q)) := RingLike.add_assoc _ _ _
          _ = c * v q + ((u' q + d * v q) + w' q) := by rw [← RingLike.add_assoc (u' q)]
          _ = c * v q + ((d * v q + u' q) + w' q) := by rw [RingLike.add_comm (u' q)]
          _ = c * v q + (d * v q + (u' q + w' q)) := by rw [RingLike.add_assoc]
          _ = (c * v q + d * v q) + (u' q + w' q) := (RingLike.add_assoc _ _ _).symm
      rw [heq]
      exact InSpan.add_head (c + d) (ih hw')

theorem InSpan.smul {S : List (Vec r F)} {u : Vec r F} (c : F) (hu : InSpan S u) :
    InSpan S (vSmul c u) := by
  induction hu with
  | zero => rw [vSmul_zero]; exact InSpan.zero
  | @add_head v S' u' d hu' ih =>
    have heq : vSmul c (vAdd (vSmul d v) u') = vAdd (vSmul (c * d) v) (vSmul c u') := by
      funext q
      dsimp only [vSmul, vAdd]
      rw [RingLike.left_distrib, RingLike.mul_assoc]
    rw [heq]
    exact InSpan.add_head (c * d) ih

theorem InSpan.neg {S : List (Vec r F)} {u : Vec r F} (hu : InSpan S u) :
    InSpan S (vNeg u) := by
  rw [vNeg_eq_smul]; exact InSpan.smul _ hu

theorem InSpan.sub {S : List (Vec r F)} {u w : Vec r F}
    (hu : InSpan S u) (hw : InSpan S w) : InSpan S (vSub u w) :=
  InSpan.add hu (InSpan.neg hw)

theorem InSpan.mono_sub {S T : List (Vec r F)} (hST : ∀ v, v ∈ S → InSpan T v)
    {w : Vec r F} (hw : InSpan S w) : InSpan T w := by
  induction hw with
  | zero => exact InSpan.zero
  | @add_head v S' w' c hw' ih =>
    have hv : InSpan T v := hST v List.mem_cons_self
    have hrest : InSpan T w' := ih (fun x hx => hST x (List.mem_cons_of_mem v hx))
    exact InSpan.add (InSpan.smul c hv) hrest

theorem InSpan.mono_mem {S T : List (Vec r F)} (hST : ∀ v, v ∈ S → v ∈ T)
    {w : Vec r F} (hw : InSpan S w) : InSpan T w :=
  InSpan.mono_sub (fun v hv => InSpan.of_mem (hST v hv)) hw

theorem InSpan.dot_eq_zero_of_all {S : List (Vec r F)} {w : Vec r F}
    (h : ∀ u, u ∈ S → dot u w = 0) {v : Vec r F} (hv : InSpan S v) :
    dot v w = 0 := by
  induction hv with
  | zero => exact dot_zero_left w
  | @add_head u S' v' c hv' ih =>
    rw [dot_add_left, dot_smul_left, h u List.mem_cons_self, RingLike.mul_zero,
        ih (fun x hx => h x (List.mem_cons_of_mem u hx)), RingLike.add_zero]

theorem InSpan.dot_eq_zero_of_all_right {S : List (Vec r F)} {u : Vec r F}
    (h : ∀ w, w ∈ S → dot u w = 0) {v : Vec r F} (hv : InSpan S v) :
    dot u v = 0 := by
  induction hv with
  | zero => exact dot_zero_right u
  | @add_head w S' v' c hv' ih =>
    rw [dot_add_right, dot_smul_right, h w List.mem_cons_self, RingLike.mul_zero,
        ih (fun x hx => h x (List.mem_cons_of_mem w hx)), RingLike.add_zero]

/-- Linearly independent list of vectors. -/
inductive LinIndep : List (Vec r F) → Prop
  | nil : LinIndep []
  | cons {v : Vec r F} {S : List (Vec r F)} :
      ¬ InSpan S v → LinIndep S → LinIndep (v :: S)

/-- RREF basis entry: `(pivot, vec)`. -/
abbrev RrefEntry (r : Nat) (F : Type u) := Fin r × Vec r F

def rrefPivots (B : List (RrefEntry r F)) : List (Fin r) := B.map Prod.fst
def rrefVecs   (B : List (RrefEntry r F)) : List (Vec r F) := B.map Prod.snd

structure IsRref (P : List (Fin r)) (B : List (RrefEntry r F)) : Prop where
  nodup_piv  : (rrefPivots B).Nodup
  piv_in_P   : ∀ p, p ∈ rrefPivots B → p ∈ P
  diag_one   : ∀ e, e ∈ B → e.2 e.1 = 1
  off_zero   : ∀ e₁, e₁ ∈ B → ∀ e₂, e₂ ∈ B → e₁.1 ≠ e₂.1 → e₁.2 e₂.1 = 0

/-- Reduce `w` against an RREF basis `B`: subtract `w p * v` for each `(p, v) ∈ B`. -/
def reduceVec (B : List (RrefEntry r F)) (w : Vec r F) : Vec r F :=
  B.foldl (fun acc e => vSub acc (vSmul (w e.1) e.2)) w

theorem reduceVec_eval (B : List (RrefEntry r F)) (w : Vec r F) (q : Fin r) :
    ∀ acc : Vec r F,
      (B.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) acc) q =
      acc q + (B.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) vZero) q := by
  induction B with
  | nil =>
    intro acc; simp [vZero, RingLike.add_zero]
  | cons e rest ih =>
    intro acc
    simp only [List.foldl_cons]
    rw [ih (vSub acc (vSmul (w e.1) e.2)), ih (vSub vZero (vSmul (w e.1) e.2))]
    unfold vSub vSmul vZero
    rw [RingLike.zero_add, RingLike.add_assoc]

theorem reduceVec_diff_inSpan (B : List (RrefEntry r F)) (w : Vec r F) :
    ∀ acc : Vec r F, InSpan (rrefVecs B) (vSub acc (B.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) acc)) := by
  induction B with
  | nil =>
    intro acc; simp [vSub_self]; exact InSpan.zero
  | cons e rest ih =>
    intro acc
    simp only [List.foldl_cons, rrefVecs, List.map_cons]
    let acc' := vSub acc (vSmul (w e.1) e.2)
    let res := rest.foldl (fun a e' => vSub a (vSmul (w e'.1) e'.2)) acc'
    have hrest : InSpan (rrefVecs rest) (vSub acc' res) := ih acc'
    have heq : vSub acc res = vAdd (vSmul (w e.1) e.2) (vSub acc' res) := by
      funext q
      unfold vSub vAdd vSmul acc'
      calc acc q + -(res q)
          = acc q + (0 + -(res q)) := by rw [RingLike.zero_add]
        _ = acc q + ((-(w e.1 * e.2 q) + w e.1 * e.2 q) + -(res q)) := by rw [RingLike.neg_add_self]
        _ = acc q + (-(w e.1 * e.2 q) + (w e.1 * e.2 q + -(res q))) := by rw [RingLike.add_assoc]
        _ = (acc q + -(w e.1 * e.2 q)) + (w e.1 * e.2 q + -(res q)) := (RingLike.add_assoc _ _ _).symm
        _ = (w e.1 * e.2 q + -(res q)) + (acc q + -(w e.1 * e.2 q)) := RingLike.add_comm _ _
        _ = w e.1 * e.2 q + (-(res q) + (acc q + -(w e.1 * e.2 q))) := RingLike.add_assoc _ _ _
        _ = w e.1 * e.2 q + ((acc q + -(w e.1 * e.2 q)) + -(res q)) := by rw [RingLike.add_comm (-(res q))]
    rw [heq]
    exact InSpan.add_head (w e.1) hrest

theorem reduceVec_inSpan_ext {S : List (Vec r F)} {B : List (RrefEntry r F)} {w : Vec r F}
    (hB : ∀ e, e ∈ B → InSpan S e.2) (hw : InSpan S w) :
    InSpan S (reduceVec B w) := by
  have hfold : ∀ (L : List (RrefEntry r F)) (acc : Vec r F),
      (∀ e, e ∈ L → InSpan S e.2) → InSpan S acc →
      InSpan S (L.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) acc) := by
    intro L
    induction L with
    | nil => intro acc _ hacc; exact hacc
    | cons e rest ih =>
      intro acc hL hacc
      simp only [List.foldl_cons]
      apply ih
      · intro e' he'; exact hL e' (List.mem_cons_of_mem e he')
      · exact InSpan.sub hacc (InSpan.smul (w e.1) (hL e List.mem_cons_self))
  exact hfold B w hB hw

theorem reduceVec_pivot_sum_zero (B : List (RrefEntry r F)) (w : Vec r F) (q : Fin r)
    (hq : ∀ e, e ∈ B → e.2 q = 0) :
    ∀ acc : Vec r F, (B.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) acc) q = acc q := by
  induction B with
  | nil => intro acc; rfl
  | cons e rest ih =>
    intro acc
    simp only [List.foldl_cons]
    rw [ih (fun e' he' => hq e' (List.mem_cons_of_mem e he'))]
    unfold vSub vSmul
    rw [hq e List.mem_cons_self, RingLike.mul_zero, RingLike.neg_zero, RingLike.add_zero]

theorem reduceVec_pivot_zero {P : List (Fin r)} {B : List (RrefEntry r F)} (hB : IsRref P B)
    (w : Vec r F) {e : RrefEntry r F} (he : e ∈ B) :
    reduceVec B w e.1 = 0 := by
  unfold reduceVec
  have hfold : ∀ (L : List (RrefEntry r F)) (acc : Vec r F),
      (∀ x, x ∈ L → x = e ∨ x.2 e.1 = 0) →
      (L.map Prod.fst).Nodup →
      (e ∈ L → (L.foldl (fun a x => vSub a (vSmul (w x.1) x.2)) acc) e.1 = acc e.1 + -(w e.1)) ∧
      (e ∉ L → (L.foldl (fun a x => vSub a (vSmul (w x.1) x.2)) acc) e.1 = acc e.1) := by
    intro L
    induction L with
    | nil =>
      intro acc _ _
      exact And.intro (fun h => by cases h) (fun _ => rfl)
    | cons x rest ih =>
      intro acc hall hnd
      have hrest_all : ∀ y, y ∈ rest → y = e ∨ y.2 e.1 = 0 :=
        fun y hy => hall y (List.mem_cons_of_mem x hy)
      have hnd := List.nodup_cons.mp hnd
      have hx_not_mem : x.1 ∉ rest.map Prod.fst := hnd.1
      have hrest_nd : (rest.map Prod.fst).Nodup := hnd.2
      constructor
      · intro he_in
        simp only [List.foldl_cons]
        cases he_in with
        | head =>
          have he_not_rest : e ∉ rest := fun h => hx_not_mem (List.mem_map_of_mem h)
          rw [(ih _ hrest_all hrest_nd).2 he_not_rest]
          unfold vSub vSmul
          rw [hB.diag_one e he, RingLike.mul_one]
        | tail _ he_rest =>
          rw [(ih _ hrest_all hrest_nd).1 he_rest]
          have hx_ne : x.2 e.1 = 0 := by
            rcases hall x List.mem_cons_self with hxeq | hz
            · exfalso; apply hx_not_mem; rw [hxeq]; exact List.mem_map_of_mem he_rest
            · exact hz
          unfold vSub vSmul
          rw [hx_ne, RingLike.mul_zero, RingLike.neg_zero, RingLike.add_zero]
      · intro he_not_in
        simp only [List.foldl_cons]
        have he_not_rest : e ∉ rest := fun h => he_not_in (List.mem_cons_of_mem x h)
        rw [(ih _ hrest_all hrest_nd).2 he_not_rest]
        have hx_ne : x.2 e.1 = 0 := by
          rcases hall x List.mem_cons_self with hxeq | hz
          · exfalso; apply he_not_in; rw [hxeq]; exact List.mem_cons_self
          · exact hz
        unfold vSub vSmul
        rw [hx_ne, RingLike.mul_zero, RingLike.neg_zero, RingLike.add_zero]
  have hall : ∀ x, x ∈ B → x = e ∨ x.2 e.1 = 0 := by
    intro x hx
    by_cases hxp : x.1 = e.1
    · left
      have huniq : ∀ (L : List (RrefEntry r F)), (L.map Prod.fst).Nodup →
          ∀ a b, a ∈ L → b ∈ L → a.1 = b.1 → a = b := by
        intro L
        induction L with
        | nil => intro _ _ _ h; cases h
        | cons z zs ih =>
          intro hnd a b ha hb heq
          have ⟨hz_not, hzs_nd⟩ := List.nodup_cons.mp hnd
          cases ha with
          | head =>
            cases hb with
            | head => rfl
            | tail _ hbz =>
              exfalso; apply hz_not; rw [heq]; exact List.mem_map_of_mem hbz
          | tail _ haz =>
            cases hb with
            | head =>
              exfalso; apply hz_not; rw [← heq]; exact List.mem_map_of_mem haz
            | tail _ hbz => exact ih hzs_nd a b haz hbz heq
      exact huniq B hB.nodup_piv x e hx he hxp
    · right; exact hB.off_zero x hx e he hxp
  rw [(hfold B w hall hB.nodup_piv).1 he, RingLike.add_neg_self]

theorem reduceVec_of_inSpan_eq_zero {P : List (Fin r)} {B : List (RrefEntry r F)}
    (hB : IsRref P B) {w : Vec r F} (hw : InSpan (rrefVecs B) w) :
    reduceVec B w = vZero := by
  have hlin : ∀ (v₁ v₂ : Vec r F), reduceVec B (vAdd v₁ v₂) = vAdd (reduceVec B v₁) (reduceVec B v₂) := by
    intro v₁ v₂
    have haux : ∀ (L : List (RrefEntry r F)) (a₁ a₂ : Vec r F),
        L.foldl (fun a e => vSub a (vSmul ((vAdd v₁ v₂) e.1) e.2)) (vAdd a₁ a₂) =
        vAdd (L.foldl (fun a e => vSub a (vSmul (v₁ e.1) e.2)) a₁)
             (L.foldl (fun a e => vSub a (vSmul (v₂ e.1) e.2)) a₂) := by
      intro L
      induction L with
      | nil => intro a₁ a₂; rfl
      | cons e rest ih =>
        intro a₁ a₂
        simp only [List.foldl_cons]
        have hstep :
            vSub (vAdd a₁ a₂) (vSmul ((vAdd v₁ v₂) e.1) e.2) =
            vAdd (vSub a₁ (vSmul (v₁ e.1) e.2)) (vSub a₂ (vSmul (v₂ e.1) e.2)) := by
          funext t
          unfold vSub vAdd vSmul
          rw [RingLike.right_distrib, RingLike.neg_add]
          calc (a₁ t + a₂ t) + (-(v₁ e.1 * e.2 t) + -(v₂ e.1 * e.2 t))
              = a₁ t + (a₂ t + (-(v₁ e.1 * e.2 t) + -(v₂ e.1 * e.2 t))) := RingLike.add_assoc _ _ _
            _ = a₁ t + ((a₂ t + -(v₁ e.1 * e.2 t)) + -(v₂ e.1 * e.2 t)) := by rw [← RingLike.add_assoc (a₂ t)]
            _ = a₁ t + ((-(v₁ e.1 * e.2 t) + a₂ t) + -(v₂ e.1 * e.2 t)) := by rw [RingLike.add_comm (a₂ t)]
            _ = a₁ t + (-(v₁ e.1 * e.2 t) + (a₂ t + -(v₂ e.1 * e.2 t))) := by rw [RingLike.add_assoc]
            _ = (a₁ t + -(v₁ e.1 * e.2 t)) + (a₂ t + -(v₂ e.1 * e.2 t)) := (RingLike.add_assoc _ _ _).symm
        rw [hstep, ih]
    exact haux B v₁ v₂
  have hsmul : ∀ (c : F) (v : Vec r F), reduceVec B (vSmul c v) = vSmul c (reduceVec B v) := by
    intro c v
    have haux : ∀ (L : List (RrefEntry r F)) (a : Vec r F),
        L.foldl (fun x e => vSub x (vSmul ((vSmul c v) e.1) e.2)) (vSmul c a) =
        vSmul c (L.foldl (fun x e => vSub x (vSmul (v e.1) e.2)) a) := by
      intro L
      induction L with
      | nil => intro a; rfl
      | cons e rest ih =>
        intro a
        simp only [List.foldl_cons]
        have hstep :
            vSub (vSmul c a) (vSmul ((vSmul c v) e.1) e.2) =
            vSmul c (vSub a (vSmul (v e.1) e.2)) := by
          funext t
          dsimp only [vSub, vSmul]
          rw [RingLike.left_distrib, RingLike.mul_neg, RingLike.mul_assoc]
        rw [hstep, ih]
    exact haux B v
  have hzero_vec : reduceVec B vZero = vZero := by
    have haux : ∀ (L : List (RrefEntry r F)),
        L.foldl (fun x e => vSub x (vSmul ((vZero : Vec r F) e.1) e.2)) vZero = vZero := by
      intro L
      induction L with
      | nil => rfl
      | cons e rest ih =>
        simp only [List.foldl_cons]
        have hstep : vSub (vZero : Vec r F) (vSmul ((vZero : Vec r F) e.1) e.2) = vZero := by
          funext t; dsimp only [vSub, vSmul, vZero]
          rw [RingLike.zero_mul, RingLike.neg_zero, RingLike.add_zero]
        rw [hstep]
        exact ih
    exact haux B
  have hkill_entry : ∀ e, e ∈ B → reduceVec B e.2 = vZero := by
    intro e he
    funext t
    unfold reduceVec
    have hfold : ∀ (L : List (RrefEntry r F)) (acc : Vec r F),
        (∀ x, x ∈ L → x = e ∨ e.2 x.1 = 0) →
        (L.map Prod.fst).Nodup →
        (e ∈ L → (L.foldl (fun a x => vSub a (vSmul (e.2 x.1) x.2)) acc) t = acc t + -(e.2 t)) ∧
        (e ∉ L → (L.foldl (fun a x => vSub a (vSmul (e.2 x.1) x.2)) acc) t = acc t) := by
      intro L
      induction L with
      | nil => intro acc _ _; exact And.intro (fun h => by cases h) (fun _ => rfl)
      | cons x rest ih =>
        intro acc hall hnd
        have hrest_all : ∀ y, y ∈ rest → y = e ∨ e.2 y.1 = 0 :=
          fun y hy => hall y (List.mem_cons_of_mem x hy)
        have hnd' := List.nodup_cons.mp hnd
        have hx_not_mem : x.1 ∉ rest.map Prod.fst := hnd'.1
        have hrest_nd : (rest.map Prod.fst).Nodup := hnd'.2
        constructor
        · intro he_in
          simp only [List.foldl_cons]
          cases he_in with
          | head =>
            have he_not_rest : e ∉ rest := fun h => hx_not_mem (List.mem_map_of_mem h)
            rw [(ih _ hrest_all hrest_nd).2 he_not_rest]
            unfold vSub vSmul
            rw [hB.diag_one e he, RingLike.one_mul]
          | tail _ he_rest =>
            rw [(ih _ hrest_all hrest_nd).1 he_rest]
            have hx_z : e.2 x.1 = 0 := by
              rcases hall x List.mem_cons_self with hxeq | hz
              · exfalso; apply hx_not_mem; rw [hxeq]; exact List.mem_map_of_mem he_rest
              · exact hz
            unfold vSub vSmul
            rw [hx_z, RingLike.zero_mul, RingLike.neg_zero, RingLike.add_zero]
        · intro he_not_in
          simp only [List.foldl_cons]
          have he_not_rest : e ∉ rest := fun h => he_not_in (List.mem_cons_of_mem x h)
          rw [(ih _ hrest_all hrest_nd).2 he_not_rest]
          have hx_z : e.2 x.1 = 0 := by
            rcases hall x List.mem_cons_self with hxeq | hz
            · exfalso; apply he_not_in; rw [hxeq]; exact List.mem_cons_self
            · exact hz
          unfold vSub vSmul
          rw [hx_z, RingLike.zero_mul, RingLike.neg_zero, RingLike.add_zero]
    have hall : ∀ x, x ∈ B → x = e ∨ e.2 x.1 = 0 := by
      intro x hx
      by_cases hxp : e.1 = x.1
      · left
        have huniq : ∀ (L : List (RrefEntry r F)), (L.map Prod.fst).Nodup →
            ∀ a b, a ∈ L → b ∈ L → a.1 = b.1 → a = b := by
          intro L
          induction L with
          | nil => intro _ _ _ h; cases h
          | cons z zs ih =>
            intro hnd a b ha hb heq
            have hnd' := List.nodup_cons.mp hnd
            have hz_not := hnd'.1
            have hzs_nd := hnd'.2
            cases ha with
            | head =>
              cases hb with
              | head => rfl
              | tail _ hbz => exfalso; apply hz_not; rw [heq]; exact List.mem_map_of_mem hbz
            | tail _ haz =>
              cases hb with
              | head => exfalso; apply hz_not; rw [← heq]; exact List.mem_map_of_mem haz
              | tail _ hbz => exact ih hzs_nd a b haz hbz heq
        exact huniq B hB.nodup_piv x e hx he hxp.symm
      · right; exact hB.off_zero e he x hx hxp
    rw [(hfold B e.2 hall hB.nodup_piv).1 he, RingLike.add_neg_self]; rfl
  have hkill_span : ∀ (L : List (Vec r F)), (∀ u, u ∈ L → reduceVec B u = vZero) →
      ∀ v, InSpan L v → reduceVec B v = vZero := by
    intro L hL v hv
    induction hv with
    | zero => exact hzero_vec
    | @add_head u L' v' c hv' ih =>
      rw [hlin, hsmul, hL u List.mem_cons_self, vSmul_zero,
          ih (fun x hx => hL x (List.mem_cons_of_mem u hx)), vZero_add]
  exact hkill_span (rrefVecs B)
    (fun u hu => by rcases List.mem_map.mp hu with ⟨e, he, rfl⟩; exact hkill_entry e he) w hw

theorem inSpan_rref_iff {P : List (Fin r)} {B : List (RrefEntry r F)} (hB : IsRref P B)
    (w : Vec r F) : InSpan (rrefVecs B) w ↔ reduceVec B w = vZero := by
  constructor
  · exact reduceVec_of_inSpan_eq_zero hB
  · intro hz
    have hdiff := reduceVec_diff_inSpan B w w
    change InSpan (rrefVecs B) (vSub w (reduceVec B w)) at hdiff
    rw [hz] at hdiff
    have heq : vSub w vZero = w := by
      funext q; unfold vSub vZero; rw [RingLike.neg_zero, RingLike.add_zero]
    rwa [heq] at hdiff

/-- Find the first coordinate in `P` where `v` is nonzero. -/
def findNonzero [DecidableEq F] (P : List (Fin r)) (v : Vec r F) : Option (Fin r) :=
  P.find? (fun q => decide (v q ≠ 0))

theorem findNonzero_some [DecidableEq F] {P : List (Fin r)} {v : Vec r F} {q : Fin r}
    (h : findNonzero P v = some q) : q ∈ P ∧ v q ≠ 0 := by
  unfold findNonzero at h
  exact ⟨List.mem_of_find?_eq_some h, of_decide_eq_true (List.find?_some (p := fun q => decide (v q ≠ 0)) h)⟩

theorem findNonzero_none [DecidableEq F] {P : List (Fin r)} {v : Vec r F}
    (h : findNonzero P v = none) : ∀ p, p ∈ P → v p = 0 := by
  intro p hp
  unfold findNonzero at h
  have hnot : ¬ decide (v p ≠ 0) = true := List.find?_eq_none.mp h p hp
  by_cases hv : v p = 0
  · exact hv
  · exact False.elim (hnot (decide_eq_true hv))

/-- Insert a vector `w` into an RREF basis `B`, selecting pivots strictly from `P`. -/
def rrefStep [DecidableEq F] (P : List (Fin r)) (B : List (RrefEntry r F)) (w : Vec r F) :
    List (RrefEntry r F) :=
  let w' := reduceVec B w
  match findNonzero P w' with
  | none   => B
  | some q =>
    let u := vSmul (FieldLike.inv (w' q)) w'
    (q, u) :: B.map (fun e => (e.1, vSub e.2 (vSmul (e.2 q) u)))

theorem rrefStep_spec [DecidableEq F] {P : List (Fin r)} {S : List (Vec r F)}
    {B : List (RrefEntry r F)} {w : Vec r F}
    (hB : IsRref P B)
    (hB_sub : ∀ e, e ∈ B → InSpan S e.2)
    (hw_sub : InSpan S w)
    (hvanish : ∀ v, InSpan S v → (∀ p, p ∈ P → v p = 0) → v = vZero) :
    let B' := rrefStep P B w
    IsRref P B' ∧
    (∀ e, e ∈ B' → InSpan S e.2) ∧
    (∀ x, InSpan (rrefVecs B') x ↔ InSpan (w :: rrefVecs B) x) ∧
    (¬ InSpan (rrefVecs B) w → B'.length = B.length + 1) := by
  dsimp only [rrefStep]
  have hw'_sub : InSpan S (reduceVec B w) := reduceVec_inSpan_ext hB_sub hw_sub
  cases hfind : findNonzero P (reduceVec B w) with
  | none =>
    have hw'_zero : reduceVec B w = vZero := hvanish (reduceVec B w) hw'_sub (findNonzero_none hfind)
    have hw_in : InSpan (rrefVecs B) w := (inSpan_rref_iff hB w).mpr hw'_zero
    refine ⟨hB, hB_sub, ?_, fun hnot => False.elim (hnot hw_in)⟩
    intro x
    constructor
    · exact InSpan.tail
    · exact InSpan.mono_sub (fun v hv => by
        cases hv with
        | head => exact hw_in
        | tail _ hmem => exact InSpan.of_mem hmem)
  | some q =>
    rcases findNonzero_some hfind with ⟨hqP, hqnz⟩
    let w' := reduceVec B w
    let u := vSmul (FieldLike.inv (w' q)) w'
    let tail := B.map (fun e => (e.1, vSub e.2 (vSmul (e.2 q) u)))
    change IsRref P ((q, u) :: tail) ∧
      (∀ e, e ∈ (q, u) :: tail → InSpan S e.2) ∧
      (∀ x, InSpan (rrefVecs ((q, u) :: tail)) x ↔ InSpan (w :: rrefVecs B) x) ∧
      (¬ InSpan (rrefVecs B) w → ((q, u) :: tail).length = B.length + 1)
    have hu_q : u q = 1 := by
      unfold u vSmul; exact FieldLike.inv_mul_cancel (w' q) hqnz
    have hu_piv : ∀ e, e ∈ B → u e.1 = 0 := by
      intro e he
      dsimp only [u, vSmul, w']
      rw [reduceVec_pivot_zero hB w he, RingLike.mul_zero]
    have hq_not_piv : q ∉ rrefPivots B := by
      intro hmem
      rcases List.mem_map.mp hmem with ⟨e, he, rfl⟩
      exact hqnz (reduceVec_pivot_zero hB w he)
    have hu_sub : InSpan S u := InSpan.smul _ hw'_sub
    have htail_piv : rrefPivots tail = rrefPivots B := by
      unfold rrefPivots tail; rw [List.map_map]; rfl
    refine ⟨?_, ?_, ?_, fun _ => by simp [tail]⟩
    · refine ⟨?_, ?_, ?_, ?_⟩
      · change (q :: rrefPivots tail).Nodup
        rw [htail_piv]
        exact List.nodup_cons.mpr ⟨hq_not_piv, hB.nodup_piv⟩
      · intro p hp
        change p ∈ q :: rrefPivots tail at hp
        rw [htail_piv] at hp
        cases hp with
        | head => exact hqP
        | tail _ hmem => exact hB.piv_in_P p hmem
      · intro e he
        cases he with
        | head => exact hu_q
        | tail _ hmem =>
          rcases List.mem_map.mp hmem with ⟨e₀, he₀, rfl⟩
          dsimp only [vSub, vSmul]
          rw [hB.diag_one e₀ he₀, hu_piv e₀ he₀, RingLike.mul_zero, RingLike.neg_zero, RingLike.add_zero]
      · intro e₁ he₁ e₂ he₂ hne
        cases he₁ with
        | head =>
          cases he₂ with
          | head => exact False.elim (hne rfl)
          | tail _ hm₂ =>
            rcases List.mem_map.mp hm₂ with ⟨e₂₀, he₂₀, rfl⟩
            exact hu_piv e₂₀ he₂₀
        | tail _ hm₁ =>
          rcases List.mem_map.mp hm₁ with ⟨e₁₀, he₁₀, rfl⟩
          cases he₂ with
          | head =>
            dsimp only [vSub, vSmul]
            rw [hu_q, RingLike.mul_one, RingLike.add_neg_self]
          | tail _ hm₂ =>
            rcases List.mem_map.mp hm₂ with ⟨e₂₀, he₂₀, rfl⟩
            dsimp only [vSub, vSmul]
            rw [hB.off_zero e₁₀ he₁₀ e₂₀ he₂₀ hne, hu_piv e₂₀ he₂₀,
                RingLike.mul_zero, RingLike.neg_zero, RingLike.add_zero]
    · intro e he
      cases he with
      | head => exact hu_sub
      | tail _ hmem =>
        rcases List.mem_map.mp hmem with ⟨e₀, he₀, rfl⟩
        exact InSpan.sub (hB_sub e₀ he₀) (InSpan.smul _ hu_sub)
    · have hw'_in_wB : InSpan (w :: rrefVecs B) w' := by
        have hdiff := reduceVec_diff_inSpan B w w
        change InSpan (rrefVecs B) (vSub w w') at hdiff
        have hsub : InSpan (w :: rrefVecs B) (vSub w (vSub w w')) :=
          InSpan.sub InSpan.head (InSpan.tail hdiff)
        have heq : vSub w (vSub w w') = w' := by
          funext t; unfold vSub
          rw [RingLike.neg_add, RingLike.neg_neg, ← RingLike.add_assoc, RingLike.add_neg_self, RingLike.zero_add]
        rwa [heq] at hsub
      have hB'_sub_wB : ∀ v, v ∈ rrefVecs ((q, u) :: tail) → InSpan (w :: rrefVecs B) v := by
        intro v hv
        cases hv with
        | head => exact InSpan.smul _ hw'_in_wB
        | tail _ hmem =>
          rcases List.mem_map.mp hmem with ⟨e, he, rfl⟩
          rcases List.mem_map.mp he with ⟨e₀, he₀, rfl⟩
          exact InSpan.sub
            (InSpan.tail (InSpan.of_mem (List.mem_map_of_mem he₀)))
            (InSpan.smul _ (InSpan.smul _ hw'_in_wB))
      have hw'_in_B' : InSpan (rrefVecs ((q, u) :: tail)) w' := by
        have hu_in : InSpan (rrefVecs ((q, u) :: tail)) u := InSpan.head
        have hsm : InSpan (rrefVecs ((q, u) :: tail)) (vSmul (w' q) u) := InSpan.smul (w' q) hu_in
        have heq : vSmul (w' q) u = w' := by
          funext t; unfold u vSmul
          rw [← RingLike.mul_assoc, FieldLike.mul_inv_cancel (w' q) hqnz, RingLike.one_mul]
        rwa [heq] at hsm
      have hB_sub_B' : ∀ v, v ∈ rrefVecs B → InSpan (rrefVecs ((q, u) :: tail)) v := by
        intro v hv
        rcases List.mem_map.mp hv with ⟨e₀, he₀, rfl⟩
        have ht_mem : vSub e₀.2 (vSmul (e₀.2 q) u) ∈ rrefVecs ((q, u) :: tail) :=
          List.mem_cons_of_mem u (List.mem_map.mpr ⟨(e₀.1, vSub e₀.2 (vSmul (e₀.2 q) u)),
            List.mem_map.mpr ⟨e₀, he₀, rfl⟩, rfl⟩)
        have hsum := InSpan.add (InSpan.of_mem ht_mem) (InSpan.smul (e₀.2 q) InSpan.head)
        have heq : vAdd (vSub e₀.2 (vSmul (e₀.2 q) u)) (vSmul (e₀.2 q) u) = e₀.2 := by
          funext t; unfold vAdd vSub vSmul
          rw [RingLike.add_assoc, RingLike.neg_add_self, RingLike.add_zero]
        rwa [heq] at hsum
      have hw_in_B' : InSpan (rrefVecs ((q, u) :: tail)) w := by
        have hdiff := reduceVec_diff_inSpan B w w
        change InSpan (rrefVecs B) (vSub w w') at hdiff
        have hsum := InSpan.add (InSpan.mono_sub hB_sub_B' hdiff) hw'_in_B'
        have heq : vAdd (vSub w w') w' = w := by
          funext t; unfold vAdd vSub
          rw [RingLike.add_assoc, RingLike.neg_add_self, RingLike.add_zero]
        rwa [heq] at hsum
      intro x
      constructor
      · exact InSpan.mono_sub hB'_sub_wB
      · exact InSpan.mono_sub (fun v hv => by
          cases hv with
          | head => exact hw_in_B'
          | tail _ hmem => exact hB_sub_B' v hmem)

/-- Build an RREF basis starting from `B` by folding `rrefStep P` over `L`. -/
def rrefExtend [DecidableEq F] (P : List (Fin r)) (B : List (RrefEntry r F)) (L : List (Vec r F)) :
    List (RrefEntry r F) :=
  L.foldl (rrefStep P) B

theorem rrefExtend_spec [DecidableEq F] {P : List (Fin r)} {S : List (Vec r F)}
    {B : List (RrefEntry r F)} {L : List (Vec r F)}
    (hB : IsRref P B)
    (hB_sub : ∀ e, e ∈ B → InSpan S e.2)
    (hL_sub : ∀ v, v ∈ L → InSpan S v)
    (hvanish : ∀ v, InSpan S v → (∀ p, p ∈ P → v p = 0) → v = vZero) :
    let B' := rrefExtend P B L
    IsRref P B' ∧
    (∀ e, e ∈ B' → InSpan S e.2) ∧
    (∀ x, InSpan (rrefVecs B') x ↔ InSpan (L ++ rrefVecs B) x) := by
  induction L generalizing B with
  | nil =>
    exact ⟨hB, hB_sub, fun _ => Iff.rfl⟩
  | cons w rest ih =>
    have hstep := rrefStep_spec hB hB_sub (hL_sub w List.mem_cons_self) hvanish
    have hih := ih hstep.1 hstep.2.1 (fun v hv => hL_sub v (List.mem_cons_of_mem w hv))
    refine ⟨hih.1, hih.2.1, ?_⟩
    intro x
    rw [show rrefExtend P B (w :: rest) = rrefExtend P (rrefStep P B w) rest from rfl]
    rw [hih.2.2 x]
    constructor
    · exact InSpan.mono_sub (fun v hv => by
        cases List.mem_append.mp hv with
        | inl hrest => exact InSpan.of_mem (List.mem_append_left _ (List.mem_cons_of_mem w hrest))
        | inr hb =>
          have hb' := (hstep.2.2.1 v).mp (InSpan.of_mem hb)
          exact InSpan.mono_mem (fun u hu => by
            cases hu with
            | head => exact List.mem_append_left _ List.mem_cons_self
            | tail _ hmem => exact List.mem_append_right _ hmem) hb')
    · exact InSpan.mono_sub (fun v hv => by
        cases List.mem_append.mp hv with
        | inl hwrest =>
          cases hwrest with
          | head =>
            exact InSpan.mono_mem (fun u hu => List.mem_append_right _ hu)
              ((hstep.2.2.1 w).mpr InSpan.head)
          | tail _ hrest => exact InSpan.of_mem (List.mem_append_left _ hrest)
        | inr hb =>
          exact InSpan.mono_mem (fun u hu => List.mem_append_right _ hu)
            ((hstep.2.2.1 v).mpr (InSpan.tail (InSpan.of_mem hb))))

theorem rrefExtend_len_le_add [DecidableEq F] (P : List (Fin r))
    (B : List (RrefEntry r F)) (L : List (Vec r F)) :
    (rrefExtend P B L).length ≤ B.length + L.length := by
  induction L generalizing B with
  | nil => simp [rrefExtend]
  | cons w rest ih =>
    have hstep : (rrefStep P B w).length ≤ B.length + 1 := by
      unfold rrefStep
      dsimp only
      cases findNonzero P (reduceVec B w) with
      | none => exact Nat.le_succ _
      | some q => simp
    have hih := ih (rrefStep P B w)
    change (rrefExtend P (rrefStep P B w) rest).length ≤ B.length + (rest.length + 1)
    omega

theorem rrefExtend_len_of_indep [DecidableEq F] {P : List (Fin r)} {S : List (Vec r F)}
    {B : List (RrefEntry r F)} {L : List (Vec r F)}
    (hB : IsRref P B)
    (hB_sub : ∀ e, e ∈ B → InSpan S e.2)
    (hL_sub : ∀ v, v ∈ L → InSpan S v)
    (hvanish : ∀ v, InSpan S v → (∀ p, p ∈ P → v p = 0) → v = vZero)
    (hindep : LinIndep L)
    (hdisj : ∀ v, InSpan L v → InSpan (rrefVecs B) v → v = vZero) :
    (rrefExtend P B L).length = B.length + L.length := by
  induction L generalizing B with
  | nil => simp [rrefExtend]
  | cons w rest ih =>
    cases hindep with
    | cons hnot_w hrest_ind =>
      have hw_not_B : ¬ InSpan (rrefVecs B) w := by
        intro hwB
        have hzero := hdisj w InSpan.head hwB
        rw [hzero] at hnot_w
        exact hnot_w InSpan.zero
      have hstep := rrefStep_spec hB hB_sub (hL_sub w List.mem_cons_self) hvanish
      have hlen1 : (rrefStep P B w).length = B.length + 1 := hstep.2.2.2 hw_not_B
      have hdisj' : ∀ v, InSpan rest v → InSpan (rrefVecs (rrefStep P B w)) v → v = vZero := by
        intro v hv_rest hv_B'
        have hv_wB : InSpan (w :: rrefVecs B) v := (hstep.2.2.1 v).mp hv_B'
        -- Decompose hv_wB = c • w + b with b ∈ span(B)
        have hdecomp : ∀ x, InSpan (w :: rrefVecs B) x → ∃ c b, InSpan (rrefVecs B) b ∧ x = vAdd (vSmul c w) b := by
          intro x hx
          cases hx with
          | zero => exact ⟨0, vZero, InSpan.zero, by rw [vZero_smul, vZero_add]⟩
          | @add_head _ _ b' c hb' => exact ⟨c, b', hb', rfl⟩
        rcases hdecomp v hv_wB with ⟨c, b, hb, hv_eq⟩
        have hcw_in_L : InSpan (w :: rest) (vSub v (vSmul c w)) :=
          InSpan.sub (InSpan.tail hv_rest) (InSpan.smul c InSpan.head)
        have hb_eq : vSub v (vSmul c w) = b := by
          rw [hv_eq]
          funext t; unfold vSub vAdd vSmul
          rw [RingLike.add_comm (c * w t) (b t), RingLike.add_assoc, RingLike.add_neg_self, RingLike.add_zero]
        rw [hb_eq] at hcw_in_L
        have hb_zero : b = vZero := hdisj b hcw_in_L hb
        rw [hb_zero, vAdd_zero] at hv_eq
        by_cases hc : c = 0
        · rw [hv_eq, hc, vZero_smul]
        · exfalso; apply hnot_w
          have h1 : InSpan rest (vSmul (FieldLike.inv c) v) := InSpan.smul _ hv_rest
          have h2 : vSmul (FieldLike.inv c) v = w := by
            rw [hv_eq]; funext t; unfold vSmul
            rw [← RingLike.mul_assoc, FieldLike.inv_mul_cancel c hc, RingLike.one_mul]
          rwa [h2] at h1
      have hih := ih hstep.1 hstep.2.1 (fun v hv => hL_sub v (List.mem_cons_of_mem w hv)) hrest_ind hdisj'
      change (rrefExtend P (rrefStep P B w) rest).length = B.length + (rest.length + 1)
      omega

theorem list_length_erase_add_one {α : Type u} [DecidableEq α] {a : α} {L : List α}
    (ha : a ∈ L) : (L.erase a).length + 1 = L.length := by
  induction L with
  | nil => cases ha
  | cons x xs ih =>
    by_cases hxa : x = a
    · subst hxa; simp [List.erase_cons_head]
    · have ha' : a ∈ xs := by
        cases ha with
        | head => exact False.elim (hxa rfl)
        | tail _ h => exact h
      have herase : (x :: xs).erase a = x :: xs.erase a := by
        simp [hxa]
      rw [herase, List.length_cons, List.length_cons]
      have := ih ha'; omega

theorem nodup_sublist_len_le {α : Type u} [DecidableEq α] {A B : List α}
    (hA : A.Nodup) (hsub : ∀ x, x ∈ A → x ∈ B) : A.length ≤ B.length := by
  induction A generalizing B with
  | nil => exact Nat.zero_le _
  | cons a rest ih =>
    have hnd := List.nodup_cons.mp hA
    have ha_in : a ∈ B := hsub a List.mem_cons_self
    have hrest_in : ∀ x, x ∈ rest → x ∈ B.erase a := by
      intro x hx
      have hne : x ≠ a := fun heq => hnd.1 (heq ▸ hx)
      exact List.mem_erase_of_ne hne |>.mpr (hsub x (List.mem_cons_of_mem a hx))
    have hle := ih hnd.2 hrest_in
    have hlen_erase : (B.erase a).length + 1 = B.length := list_length_erase_add_one ha_in
    simp only [List.length_cons]
    omega

theorem rref_len_le_P [DecidableEq F] {P : List (Fin r)} {B : List (RrefEntry r F)}
    (hB : IsRref P B) : B.length ≤ P.length := by
  have h := nodup_sublist_len_le hB.nodup_piv hB.piv_in_P
  simpa [rrefPivots] using h

theorem isRref_nil (P : List (Fin r)) : IsRref P ([] : List (RrefEntry r F)) :=
  { nodup_piv := List.nodup_nil
    piv_in_P  := fun _ h => by cases h
    diag_one  := fun _ h => by cases h
    off_zero  := fun _ h => by cases h }

theorem vanishOnAll_finRange (v : Vec r F) (h : ∀ p, p ∈ List.finRange r → v p = 0) :
    v = vZero := by
  funext q; exact h q (List.mem_finRange q)

def rrefBasis [DecidableEq F] (S : List (Vec r F)) : List (RrefEntry r F) :=
  rrefExtend (List.finRange r) [] S

def dimSpan [DecidableEq F] (S : List (Vec r F)) : Nat := (rrefBasis S).length

theorem rrefBasis_spec [DecidableEq F] (S : List (Vec r F)) :
    IsRref (List.finRange r) (rrefBasis S) ∧
    (∀ x, InSpan (rrefVecs (rrefBasis S)) x ↔ InSpan S x) := by
  have h := rrefExtend_spec (F := F) (S := S) (isRref_nil (List.finRange r))
    (fun _ he => by cases he)
    (fun v hv => InSpan.of_mem hv)
    (fun v _ hv => vanishOnAll_finRange v hv)
  refine ⟨h.1, fun x => ?_⟩
  simpa [rrefBasis, rrefVecs] using h.2.2 x

theorem rref_vanishOnPivots_zero {P : List (Fin r)} {B : List (RrefEntry r F)}
    (hB : IsRref P B) {w : Vec r F} (hw : InSpan (rrefVecs B) w)
    (hz : ∀ p, p ∈ rrefPivots B → w p = 0) : w = vZero := by
  have hred_zero : reduceVec B w = vZero := reduceVec_of_inSpan_eq_zero hB hw
  have hred_eq_w : reduceVec B w = w := by
    unfold reduceVec
    have haux : ∀ (L : List (RrefEntry r F)) (acc : Vec r F),
        (∀ e, e ∈ L → w e.1 = 0) →
        L.foldl (fun a e => vSub a (vSmul (w e.1) e.2)) acc = acc := by
      intro L
      induction L with
      | nil => intro acc _; rfl
      | cons e rest ih =>
        intro acc hL
        simp only [List.foldl_cons]
        rw [hL e List.mem_cons_self, vZero_smul]
        have : vSub acc vZero = acc := by funext q; unfold vSub vZero; rw [RingLike.neg_zero, RingLike.add_zero]
        rw [this]
        exact ih acc (fun e' he' => hL e' (List.mem_cons_of_mem e he'))
    exact haux B w (fun e he => hz e.1 (List.mem_map_of_mem he))
  rwa [hred_eq_w] at hred_zero

theorem nodup_map_of_inj {α : Type u} {β : Type v} {L : List α} (f : α → β)
    (hnd : L.Nodup) (hinj : ∀ a b, f a = f b → a = b) : (L.map f).Nodup := by
  induction L with
  | nil => exact List.nodup_nil
  | cons a rest ih =>
    have hnd' := List.nodup_cons.mp hnd
    refine List.nodup_cons.mpr ⟨?_, ih hnd'.2⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨b, hb, hfab⟩
    exact hnd'.1 (hinj a b hfab.symm ▸ hb)

theorem finRange_nodup (n : Nat) : (List.finRange n).Nodup := by
  induction n with
  | zero => simp [List.finRange]
  | succ n ih =>
    rw [List.finRange_succ]
    refine List.nodup_cons.mpr ⟨?_, nodup_map_of_inj Fin.succ ih (fun a b h => Fin.eq_of_val_eq (by
      have := congrArg Fin.val h; simp at this; exact this))⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨a, _, ha⟩
    exact Fin.succ_ne_zero a ha

theorem rref_linIndep {P : List (Fin r)} {L : List (RrefEntry r F)}
    (hL : IsRref P L) : LinIndep (rrefVecs L) := by
  induction L with
  | nil => exact LinIndep.nil
  | cons e rest ih =>
    have hnd := List.nodup_cons.mp hL.nodup_piv
    have hrest : IsRref P rest :=
      ⟨hnd.2,
       fun p hp => hL.piv_in_P p (List.mem_cons_of_mem e.1 hp),
       fun x hx => hL.diag_one x (List.mem_cons_of_mem e hx),
       fun x hx y hy hne => hL.off_zero x (List.mem_cons_of_mem e hx) y (List.mem_cons_of_mem e hy) hne⟩
    apply LinIndep.cons
    · intro hin
      have hkill : ∀ (M : List (Vec r F)) (v : Vec r F),
          (∀ u, u ∈ M → u e.1 = 0) → InSpan M v → v e.1 = 0 := by
        intro M v hM hv; induction hv with
        | zero => rfl
        | @add_head u M' v' c hv' ihv =>
          unfold vAdd vSmul
          rw [hM u List.mem_cons_self, RingLike.mul_zero, RingLike.zero_add]
          exact ihv (fun x hx => hM x (List.mem_cons_of_mem u hx))
      have he0 := hkill (rrefVecs rest) e.2 (fun u hu => by
        rcases List.mem_map.mp hu with ⟨y, hy, rfl⟩
        exact hL.off_zero y (List.mem_cons_of_mem e hy) e List.mem_cons_self
          (fun heq => hnd.1 (heq ▸ List.mem_map_of_mem hy))) hin
      exact FieldLike.zero_ne_one (he0.symm.trans (hL.diag_one e List.mem_cons_self))
    · exact ih hrest

theorem dimSpan_le_len [DecidableEq F] (S : List (Vec r F)) : dimSpan S ≤ S.length := by
  have h := rrefExtend_len_le_add (List.finRange r) [] S
  simpa [dimSpan, rrefBasis] using h

theorem dimSpan_le_r [DecidableEq F] (S : List (Vec r F)) : dimSpan S ≤ r := by
  have h := rref_len_le_P (rrefBasis_spec S).1
  simpa [dimSpan, List.length_finRange] using h

theorem dimSpan_le_of_inSpan [DecidableEq F] {A B : List (Vec r F)}
    (hsub : ∀ v, v ∈ A → InSpan B v) : dimSpan A ≤ dimSpan B := by
  have hA := rrefBasis_spec A
  have hB := rrefBasis_spec B
  have hBA_ind : LinIndep (rrefVecs (rrefBasis A)) := rref_linIndep hA.1
  have hA_in_B : ∀ v, v ∈ rrefVecs (rrefBasis A) → InSpan (rrefVecs (rrefBasis B)) v :=
    fun v hv => (hB.2 v).mpr (InSpan.mono_sub hsub ((hA.2 v).mp (InSpan.of_mem hv)))
  have hlen := rrefExtend_len_of_indep
    (P := rrefPivots (rrefBasis B))
    (S := rrefVecs (rrefBasis B))
    (B := [])
    (L := rrefVecs (rrefBasis A))
    (isRref_nil _) (fun _ h => by cases h) hA_in_B
    (fun v hv hz => rref_vanishOnPivots_zero hB.1 hv hz)
    hBA_ind (fun _ _ hv => by cases hv; rfl)
  have hspec := rrefExtend_spec
    (P := rrefPivots (rrefBasis B))
    (S := rrefVecs (rrefBasis B))
    (B := [])
    (L := rrefVecs (rrefBasis A))
    (isRref_nil _) (fun _ h => by cases h) hA_in_B
    (fun v hv hz => rref_vanishOnPivots_zero hB.1 hv hz)
  have hle_P := rref_len_le_P hspec.1
  simp only [List.length_nil, Nat.zero_add, rrefVecs, rrefPivots, List.length_map] at hlen hle_P
  unfold dimSpan; omega

/-- Any linearly independent list `L` has length `≤ dimSpan S` when `L ⊆ span S`. -/
theorem indep_len_le_dimSpan [DecidableEq F] {L S : List (Vec r F)}
    (hind : LinIndep L) (hsub : ∀ v, v ∈ L → InSpan S v) : L.length ≤ dimSpan S := by
  have hS := rrefBasis_spec S
  have hL_in : ∀ v, v ∈ L → InSpan (rrefVecs (rrefBasis S)) v :=
    fun v hv => (hS.2 v).mpr (hsub v hv)
  have hlen := rrefExtend_len_of_indep
    (P := rrefPivots (rrefBasis S))
    (S := rrefVecs (rrefBasis S))
    (B := []) (L := L)
    (isRref_nil _) (fun _ h => by cases h) hL_in
    (fun v hv hz => rref_vanishOnPivots_zero hS.1 hv hz)
    hind (fun _ _ hv => by cases hv; rfl)
  have hspec := rrefExtend_spec
    (P := rrefPivots (rrefBasis S))
    (S := rrefVecs (rrefBasis S))
    (B := []) (L := L)
    (isRref_nil _) (fun _ h => by cases h) hL_in
    (fun v hv hz => rref_vanishOnPivots_zero hS.1 hv hz)
  have hle_P := rref_len_le_P hspec.1
  simp only [List.length_nil, Nat.zero_add, rrefPivots, List.length_map] at hlen hle_P
  unfold dimSpan; omega

/-- Track the exact vectors from `L` that contributed a new pivot during `rrefExtend`. -/
def rrefExtendAdded [DecidableEq F] (P : List (Fin r))
    (B : List (RrefEntry r F)) : List (Vec r F) → List (Vec r F)
  | [] => []
  | w :: rest =>
    match findNonzero P (reduceVec B w) with
    | none   => rrefExtendAdded P B rest
    | some _ => w :: rrefExtendAdded P (rrefStep P B w) rest

theorem rrefExtendAdded_spec [DecidableEq F] {P : List (Fin r)} {S : List (Vec r F)}
    {B : List (RrefEntry r F)} {L : List (Vec r F)}
    (hB : IsRref P B)
    (hB_sub : ∀ e, e ∈ B → InSpan S e.2)
    (hL_sub : ∀ v, v ∈ L → InSpan S v)
    (hvanish : ∀ v, InSpan S v → (∀ p, p ∈ P → v p = 0) → v = vZero) :
    let added := rrefExtendAdded P B L
    B.length + added.length = (rrefExtend P B L).length ∧
    (∀ v, v ∈ L → InSpan (added ++ rrefVecs B) v) := by
  induction L generalizing B with
  | nil =>
    exact ⟨by simp [rrefExtendAdded, rrefExtend], fun _ h => by cases h⟩
  | cons w rest ih =>
    have hstep := rrefStep_spec hB hB_sub (hL_sub w List.mem_cons_self) hvanish
    unfold rrefExtendAdded
    cases hfind : findNonzero P (reduceVec B w) with
    | none =>
      have hw'_zero : reduceVec B w = vZero :=
        hvanish _ (reduceVec_inSpan_ext hB_sub (hL_sub w List.mem_cons_self)) (findNonzero_none hfind)
      have hw_in : InSpan (rrefVecs B) w := (inSpan_rref_iff hB w).mpr hw'_zero
      have hstep_eq : rrefStep P B w = B := by unfold rrefStep; simp [hfind]
      have hih := ih hB hB_sub (fun v hv => hL_sub v (List.mem_cons_of_mem w hv))
      refine ⟨?_, ?_⟩
      · change B.length + (rrefExtendAdded P B rest).length = (rrefExtend P (rrefStep P B w) rest).length
        rw [hstep_eq]; exact hih.1
      · intro v hv
        cases hv with
        | head => exact InSpan.mono_mem (fun u hu => List.mem_append_right _ hu) hw_in
        | tail _ hrest => exact hih.2 v hrest
    | some q =>
      have hlen1 : (rrefStep P B w).length = B.length + 1 := by
        unfold rrefStep; simp [hfind]
      have hih := ih hstep.1 hstep.2.1 (fun v hv => hL_sub v (List.mem_cons_of_mem w hv))
      refine ⟨?_, ?_⟩
      · change B.length + ((rrefExtendAdded P (rrefStep P B w) rest).length + 1) =
          (rrefExtend P (rrefStep P B w) rest).length
        omega
      · intro v hv
        cases hv with
        | head => exact InSpan.of_mem (List.mem_append_left _ List.mem_cons_self)
        | tail _ hrest =>
          have hv_in := hih.2 v hrest
          exact InSpan.mono_sub (fun u hu => by
            cases List.mem_append.mp hu with
            | inl hadd => exact InSpan.of_mem (List.mem_append_left _ (List.mem_cons_of_mem w hadd))
            | inr hb' =>
              have hbw := (hstep.2.2.1 u).mp (InSpan.of_mem hb')
              exact InSpan.mono_mem (fun z hz => by
                cases hz with
                | head => exact List.mem_append_left _ List.mem_cons_self
                | tail _ hmem => exact List.mem_append_right _ hmem) hbw) hv_in

/-- **Submodular / Grassmann Dimension Inequality:**
    If every vector of `I` lies in both `span A` and `span B`, then
    `dim(span (A ++ B)) + dim(span I) ≤ dim(span A) + dim(span B)`. -/
theorem dimSpan_submod [DecidableEq F] {A B I : List (Vec r F)}
    (hIA : ∀ v, v ∈ I → InSpan A v)
    (hIB : ∀ v, v ∈ I → InSpan B v) :
    dimSpan (A ++ B) + dimSpan I ≤ dimSpan A + dimSpan B := by
  have hI_spec := rrefBasis_spec I
  let BI := rrefBasis I
  have hBI_sub_A : ∀ e, e ∈ BI → InSpan A e.2 :=
    fun e he => InSpan.mono_sub hIA ((hI_spec.2 e.2).mp (InSpan.of_mem (List.mem_map_of_mem he)))
  have hBI_sub_B : ∀ e, e ∈ BI → InSpan B e.2 :=
    fun e he => InSpan.mono_sub hIB ((hI_spec.2 e.2).mp (InSpan.of_mem (List.mem_map_of_mem he)))
  have hA_ext := rrefExtend_spec (P := List.finRange r) (S := A) (B := BI) (L := A)
    hI_spec.1 hBI_sub_A (fun v hv => InSpan.of_mem hv) (fun v _ hz => vanishOnAll_finRange v hz)
  have hB_ext := rrefExtend_spec (P := List.finRange r) (S := B) (B := BI) (L := B)
    hI_spec.1 hBI_sub_B (fun v hv => InSpan.of_mem hv) (fun v _ hz => vanishOnAll_finRange v hz)
  have hB_add := rrefExtendAdded_spec (P := List.finRange r) (S := B) (B := BI) (L := B)
    hI_spec.1 hBI_sub_B (fun v hv => InSpan.of_mem hv) (fun v _ hz => vanishOnAll_finRange v hz)
  let EA := rrefExtend (List.finRange r) BI A
  let EB := rrefExtend (List.finRange r) BI B
  let Badd := rrefExtendAdded (List.finRange r) BI B
  have hEA_len : EA.length ≤ dimSpan A := by
    have hle := indep_len_le_dimSpan (rref_linIndep hA_ext.1) (fun v hv => by
      rcases List.mem_map.mp hv with ⟨e, he, rfl⟩; exact hA_ext.2.1 e he)
    simpa [rrefVecs] using hle
  have hEB_len : EB.length ≤ dimSpan B := by
    have hle := indep_len_le_dimSpan (rref_linIndep hB_ext.1) (fun v hv => by
      rcases List.mem_map.mp hv with ⟨e, he, rfl⟩; exact hB_ext.2.1 e he)
    simpa [rrefVecs] using hle
  have hAB_sub : ∀ v, v ∈ A ++ B → InSpan (Badd ++ rrefVecs EA) v := by
    intro v hv
    cases List.mem_append.mp hv with
    | inl hA =>
      have hv_EA := (hA_ext.2.2 v).mpr (InSpan.of_mem (List.mem_append_left _ hA))
      exact InSpan.mono_mem (fun u hu => List.mem_append_right _ hu) hv_EA
    | inr hB =>
      have hv_B := hB_add.2 v hB
      exact InSpan.mono_sub (fun u hu => by
        cases List.mem_append.mp hu with
        | inl hadd => exact InSpan.of_mem (List.mem_append_left _ hadd)
        | inr hbi =>
          have hbi_A : InSpan A u := InSpan.mono_sub hIA ((hI_spec.2 u).mp (InSpan.of_mem hbi))
          have hbi_EA : InSpan (rrefVecs EA) u :=
            (hA_ext.2.2 u).mpr (InSpan.mono_mem (fun z hz => List.mem_append_left (rrefVecs BI) hz) hbi_A)
          exact InSpan.mono_mem (fun z hz => List.mem_append_right Badd hz) hbi_EA) hv_B
  have hAB_le : dimSpan (A ++ B) ≤ Badd.length + EA.length := by
    have h1 := dimSpan_le_of_inSpan hAB_sub
    have h2 : dimSpan (Badd ++ rrefVecs EA) ≤ Badd.length + EA.length := by
      have h := dimSpan_le_len (Badd ++ rrefVecs EA)
      have hlen_eq : (Badd ++ rrefVecs EA).length = Badd.length + EA.length := by
        simp [rrefVecs]
      rwa [hlen_eq] at h
    omega
  have hI_eq : dimSpan I = BI.length := rfl
  have hadd_eq : BI.length + Badd.length = EB.length := hB_add.1
  omega

/-- **Orthogonality Dimension Bound (A21.2):**
    If every vector of `U` is orthogonal (`dot = 0`) to every vector of `W`, then
    `dimSpan U + dimSpan W ≤ r`. -/
theorem dimSpan_ortho_le [DecidableEq F] {U W : List (Vec r F)}
    (horth : ∀ u, u ∈ U → ∀ w, w ∈ W → dot u w = 0) :
    dimSpan U + dimSpan W ≤ r := by
  have hU_spec := rrefBasis_spec U
  let BU := rrefBasis U
  let PU := rrefPivots BU
  let Pcomp := (List.finRange r).filter (fun q => decide (q ∉ PU))
  have hvanish : ∀ w, InSpan W w → (∀ q, q ∈ Pcomp → w q = 0) → w = vZero := by
    intro w hw hz
    funext q
    by_cases hq : q ∈ PU
    · rcases List.mem_map.mp hq with ⟨e, he, rfl⟩
      have he_in_U : InSpan U e.2 := (hU_spec.2 e.2).mp (InSpan.of_mem (List.mem_map_of_mem he))
      have hdot0 : dot e.2 w = 0 :=
        InSpan.dot_eq_zero_of_all
          (fun u hu => InSpan.dot_eq_zero_of_all_right (fun w' hw' => horth u hu w' hw') hw)
          he_in_U
      have huniq : dot e.2 w = e.2 e.1 * w e.1 := by
        unfold dot
        apply finSum_eq_of_unique e.1 (fun t => e.2 t * w t)
        intro t ht
        by_cases htp : t ∈ PU
        · rcases List.mem_map.mp htp with ⟨e', he', rfl⟩
          rw [hU_spec.1.off_zero e he e' he' (Ne.symm ht), RingLike.zero_mul]
        · have ht_comp : t ∈ Pcomp := List.mem_filter.mpr ⟨List.mem_finRange t, by simp [htp]⟩
          rw [hz t ht_comp, RingLike.mul_zero]
      rw [huniq, hU_spec.1.diag_one e he, RingLike.one_mul] at hdot0
      exact hdot0
    · exact hz q (List.mem_filter.mpr ⟨List.mem_finRange q, by simp [hq]⟩)
  have hW_ext := rrefExtend_spec (P := Pcomp) (S := W) (B := []) (L := W)
    (isRref_nil Pcomp) (fun _ h => by cases h) (fun v hv => InSpan.of_mem hv) hvanish
  let BW := rrefExtend Pcomp [] W
  have hW_le_BW : dimSpan W ≤ BW.length := by
    have hsub : ∀ v, v ∈ W → InSpan (rrefVecs BW) v := fun v hv =>
      (hW_ext.2.2 v).mpr (InSpan.of_mem (List.mem_append_left _ hv))
    have h1 := dimSpan_le_of_inSpan hsub
    have h2 : dimSpan (rrefVecs BW) ≤ BW.length := by
      have h := dimSpan_le_len (rrefVecs BW)
      simpa [rrefVecs] using h
    omega
  have hBW_le_comp : BW.length ≤ Pcomp.length := rref_len_le_P hW_ext.1
  have hsum_P : PU.length + Pcomp.length = r := by
    have hsplit : ((List.finRange r).filter (fun q => decide (q ∈ PU))).length +
        ((List.finRange r).filter (fun q => decide (q ∉ PU))).length = (List.finRange r).length := by
      have haux : ∀ (L : List (Fin r)) (p : Fin r → Bool),
          (L.filter p).length + (L.filter (fun x => !p x)).length = L.length := by
        intro L p; induction L with
        | nil => rfl
        | cons x xs ih =>
          cases hp : p x <;> simp [hp] <;> omega
      have h := haux (List.finRange r) (fun q => decide (q ∈ PU))
      have heq_f : (List.finRange r).filter (fun q => !decide (q ∈ PU)) =
          (List.finRange r).filter (fun q => decide (q ∉ PU)) := by
        congr 1; funext q; by_cases hq : q ∈ PU <;> simp [hq]
      rwa [heq_f] at h
    have hfilt_eq : ((List.finRange r).filter (fun q => decide (q ∈ PU))).length = PU.length := by
      have h1 : PU.length ≤ ((List.finRange r).filter (fun q => decide (q ∈ PU))).length :=
        nodup_sublist_len_le hU_spec.1.nodup_piv (fun q hq =>
          List.mem_filter.mpr ⟨List.mem_finRange q, by simp [hq]⟩)
      have h2 : ((List.finRange r).filter (fun q => decide (q ∈ PU))).length ≤ PU.length :=
        nodup_sublist_len_le ((finRange_nodup r).filter _) (fun q hq =>
          of_decide_eq_true (List.mem_filter.mp hq).2)
      omega
    rw [List.length_finRange] at hsplit
    have hPcomp_eq : Pcomp.length = ((List.finRange r).filter (fun q => decide (q ∉ PU))).length := rfl
    omega
  have hU_eq : dimSpan U = PU.length := by simp [dimSpan, PU, rrefPivots, BU]
  omega

/-- Biorthogonal families are linearly independent: if `dot u_i w_j = δ_{ij}`, then `u` is `LinIndep`. -/
theorem linIndep_of_biorthogonal {n : Nat} (u w : Fin n → Vec r F)
    (hbi : ∀ i j : Fin n, dot (u i) (w j) = if i = j then 1 else 0) :
    LinIndep ((List.finRange n).map u) := by
  have haux : ∀ (L : List (Fin n)), L.Nodup → LinIndep (L.map u) := by
    intro L
    induction L with
    | nil => intro _; exact LinIndep.nil
    | cons i rest ih =>
      intro hnd
      have ⟨hi_not, hrest_nd⟩ := List.nodup_cons.mp hnd
      apply LinIndep.cons
      · intro hin
        have hzero : dot (u i) (w i) = 0 :=
          InSpan.dot_eq_zero_of_all (fun v hv => by
            rcases List.mem_map.mp hv with ⟨j, hj, rfl⟩
            have hne : j ≠ i := fun heq => hi_not (heq ▸ hj)
            simp [hbi j i, hne]) hin
        have hone : dot (u i) (w i) = 1 := by simp [hbi i i]
        exact FieldLike.zero_ne_one (hzero.symm.trans hone)
      · exact ih hrest_nd
  exact haux (List.finRange n) (finRange_nodup n)

/-! ## Section 9: Haemers Lower Bounds & Exact Fractional Haemers Floors on C_5 and C_7 -/

/-- Vectors of a vertex subset `S` from a left factor `U : (V × Fin m) → Vec r F`. -/
def blockVecs {V : Type w} {m : Nat} (U : V × Fin m → Vec r F) (S : List V) : List (Vec r F) :=
  S.flatMap (fun i => (List.finRange m).map (fun a => U (i, a)))

omit [FieldLike F] in
theorem mem_blockVecs {V : Type w} {m : Nat} (U : V × Fin m → Vec r F) (S : List V) (v : Vec r F) :
    v ∈ blockVecs U S ↔ ∃ i, i ∈ S ∧ ∃ a : Fin m, U (i, a) = v := by
  unfold blockVecs
  rw [List.mem_flatMap]
  constructor
  · rintro ⟨i, hi, hv⟩
    rcases List.mem_map.mp hv with ⟨a, _, ha⟩
    exact ⟨i, hi, a, ha⟩
  · rintro ⟨i, hi, a, ha⟩
    exact ⟨i, hi, List.mem_map.mpr ⟨a, List.mem_finRange a, ha⟩⟩

theorem blockVecs_sub_of_subset {V : Type w} {m : Nat} (U : V × Fin m → Vec r F)
    {S T : List V} (h : ∀ i, i ∈ S → i ∈ T) :
    ∀ v, v ∈ blockVecs U S → InSpan (blockVecs U T) v := by
  intro v hv
  rcases (mem_blockVecs U S v).mp hv with ⟨i, hi, a, rfl⟩
  exact InSpan.of_mem ((mem_blockVecs U T _).mpr ⟨i, h i hi, a, rfl⟩)

/-- For any `m`-block Haemers matrix `M = U · W` and any independent set `S`,
    `S.length * m ≤ dimSpan (blockVecs U S)`. -/
theorem blockHaemers_indep_dim_ge [DecidableEq F] {V : Type w} {m : Nat}
    {G : SimpleGraph V} {M : V → V → Fin m → Fin m → F}
    (hM : IsBlockHaemersMatrix G m M)
    (U W : V × Fin m → Vec r F)
    (hUW : ∀ i j a b, M i j a b = dot (U (i, a)) (W (j, b)))
    {S : List V} (hS : IsIndepSet G S) :
    S.length * m ≤ dimSpan (blockVecs U S) := by
  let pairs := S.flatMap (fun i => (List.finRange m).map (fun a => (i, a)))
  have hpairs_nd : pairs.Nodup := by
    have haux : ∀ (L : List V), L.Nodup →
        (L.flatMap (fun i => (List.finRange m).map (fun a => (i, a)))).Nodup := by
      intro L; induction L with
      | nil => intro _; exact List.nodup_nil
      | cons i rest ih =>
        intro hnd
        have hnd' := List.nodup_cons.mp hnd
        simp only [List.flatMap_cons]
        rw [List.nodup_append]
        refine ⟨?_, ih hnd'.2, ?_⟩
        · exact nodup_map_of_inj (fun a => (i, a)) (finRange_nodup m) (fun a b h => congrArg Prod.snd h)
        · intro p hp q hq heq
          rcases List.mem_map.mp hp with ⟨a, _, rfl⟩
          rcases List.mem_flatMap.mp hq with ⟨j, hj, hjq⟩
          rcases List.mem_map.mp hjq with ⟨b, _, rfl⟩
          have hij : i = j := congrArg Prod.fst heq
          exact hnd'.1 (hij ▸ hj)
    exact haux S hS.1
  have hpairs_len : pairs.length = S.length * m := by
    have haux : ∀ (L : List V),
        (L.flatMap (fun i => (List.finRange m).map (fun a => (i, a)))).length = L.length * m := by
      intro L; induction L with
      | nil => simp
      | cons i rest ih =>
        simp only [List.flatMap_cons, List.length_append, List.length_map, List.length_finRange,
                   List.length_cons, ih, Nat.succ_mul]
        omega
    exact haux S
  have hmem_pairs : ∀ p, p ∈ pairs ↔ p.1 ∈ S := by
    intro ⟨i, a⟩
    unfold pairs; rw [List.mem_flatMap]
    constructor
    · rintro ⟨j, hj, hmem⟩
      rcases List.mem_map.mp hmem with ⟨b, _, heq⟩
      have hij : j = i := congrArg Prod.fst heq
      exact hij ▸ hj
    · intro hi
      exact ⟨i, hi, List.mem_map.mpr ⟨a, List.mem_finRange a, rfl⟩⟩
  have hlin : LinIndep (pairs.map U) := by
    have haux : ∀ (L : List (V × Fin m)), L.Nodup → (∀ p, p ∈ L → p.1 ∈ S) → LinIndep (L.map U) := by
      intro L; induction L with
      | nil => intro _ _; exact LinIndep.nil
      | cons p rest ih =>
        intro hnd hsub
        have ⟨hp_not, hrest_nd⟩ := List.nodup_cons.mp hnd
        apply LinIndep.cons
        · intro hin
          have hzero : dot (U p) (W p) = 0 :=
            InSpan.dot_eq_zero_of_all (fun v hv => by
              rcases List.mem_map.mp hv with ⟨q, hq, rfl⟩
              have hne : q ≠ p := fun heq => hp_not (heq ▸ hq)
              rw [← hUW q.1 p.1 q.2 p.2]
              by_cases h1 : q.1 = p.1
              · have h2 : q.2 ≠ p.2 := fun he2 => hne (Prod.ext h1 he2)
                rw [h1, hM.diag_id p.1 q.2 p.2]; simp [h2]
              · exact hM.nonEdge_zero q.1 p.1 h1 (hS.2 q.1 (hsub q (List.mem_cons_of_mem p hq))
                  p.1 (hsub p List.mem_cons_self)) q.2 p.2) hin
          have hone : dot (U p) (W p) = 1 := by
            rw [← hUW p.1 p.1 p.2 p.2, hM.diag_id p.1 p.2 p.2]; simp
          exact FieldLike.zero_ne_one (hzero.symm.trans hone)
        · exact ih hrest_nd (fun q hq => hsub q (List.mem_cons_of_mem p hq))
    exact haux pairs hpairs_nd (fun p hp => (hmem_pairs p).mp hp)
  have hsub : ∀ v, v ∈ pairs.map U → InSpan (blockVecs U S) v := by
    intro v hv
    rcases List.mem_map.mp hv with ⟨⟨i, a⟩, hp, rfl⟩
    exact InSpan.of_mem ((mem_blockVecs U S _).mpr ⟨i, (hmem_pairs (i, a)).mp hp, a, rfl⟩)
  have hle := indep_len_le_dimSpan hlin hsub
  rw [List.length_map, hpairs_len] at hle
  exact hle

/-- Scalar Haemers rank bound: for any field `F`, any Haemers matrix `M` of factorization rank `r`,
    and any independent set `S`, `S.length ≤ r`. -/
theorem haemers_rank_ge_indep [DecidableEq F] {V : Type w} {G : SimpleGraph V}
    {M : V → V → F} (hM : IsHaemersMatrix G M) {r : Nat} (hr : HasFactorRank M r)
    {S : List V} (hS : IsIndepSet G S) : S.length ≤ r := by
  rcases hr with ⟨U, W, hUW⟩
  have hMb : IsBlockHaemersMatrix G 1 (fun i j _ _ => M i j) := (isBlockHaemers_one_iff G M).mpr hM
  have hge := blockHaemers_indep_dim_ge hMb (fun p => U p.1) (fun p q => W q p.1)
    (fun i j _ _ => hUW i j) hS
  have hle := dimSpan_le_r (blockVecs (fun p : V × Fin 1 => U p.1) S)
  omega

/-- General `m`-block Haemers rank bound: `S.length * m ≤ r` for every independent set `S`. -/
theorem blockHaemers_rank_ge_mul_indep [DecidableEq F] {V : Type w} {m : Nat} {G : SimpleGraph V}
    {M : V → V → Fin m → Fin m → F} (hM : IsBlockHaemersMatrix G m M)
    {r : Nat} (hr : HasFactorRank (fun (p1 : V × Fin m) (p2 : V × Fin m) => M p1.1 p2.1 p1.2 p2.2) r)
    {S : List V} (hS : IsIndepSet G S) : S.length * m ≤ r := by
  rcases hr with ⟨U, W, hUW⟩
  have hge := blockHaemers_indep_dim_ge hM U (fun p q => W q p)
    (fun i j a b => hUW (i, a) (j, b)) hS
  have hle := dimSpan_le_r (blockVecs U S)
  omega

/-- **A21.2 Orthogonality Lemma for `m`-block Haemers matrices:**
    If no edge and no equality holds between `S` and `T`, then
    `dimSpan (blockVecs U S) + dimSpan (blockVecs W T) ≤ r`. -/
theorem blockHaemers_ortho_le [DecidableEq F] {V : Type w} {m : Nat} {G : SimpleGraph V}
    {M : V → V → Fin m → Fin m → F} (hM : IsBlockHaemersMatrix G m M)
    (U W : V × Fin m → Vec r F)
    (hUW : ∀ i j a b, M i j a b = dot (U (i, a)) (W (j, b)))
    {S T : List V}
    (hno : ∀ i, i ∈ S → ∀ j, j ∈ T → i ≠ j ∧ ¬ G.adj i j) :
    dimSpan (blockVecs U S) + dimSpan (blockVecs W T) ≤ r := by
  apply dimSpan_ortho_le
  intro u hu w hw
  rcases (mem_blockVecs U S u).mp hu with ⟨i, hi, a, rfl⟩
  rcases (mem_blockVecs W T w).mp hw with ⟨j, hj, b, rfl⟩
  rw [← hUW i j a b]
  have ⟨hne, hnadj⟩ := hno i hi j hj
  exact hM.nonEdge_zero i j hne hnadj a b

/-- Symmetric `blockHaemers_indep_dim_ge` on the right factor `W`. -/
theorem blockHaemers_indep_dim_ge_right [DecidableEq F] {V : Type w} {m : Nat}
    {G : SimpleGraph V} {M : V → V → Fin m → Fin m → F}
    (hM : IsBlockHaemersMatrix G m M)
    (U W : V × Fin m → Vec r F)
    (hUW : ∀ i j a b, M i j a b = dot (U (i, a)) (W (j, b)))
    {S : List V} (hS : IsIndepSet G S) :
    S.length * m ≤ dimSpan (blockVecs W S) := by
  let Grev : SimpleGraph V := G
  let Mrev : V → V → Fin m → Fin m → F := fun i j a b => M j i b a
  have hMrev : IsBlockHaemersMatrix Grev m Mrev := by
    refine ⟨?_, ?_⟩
    · intro i a b; change M i i b a = if a = b then 1 else 0
      rw [hM.diag_id i b a]; by_cases hab : a = b <;> simp [hab, Ne.symm]
    · intro i j hne hnadj a b
      exact hM.nonEdge_zero j i (Ne.symm hne) (fun h => hnadj (G.symm h)) b a
  have hUWrev : ∀ i j a b, Mrev i j a b = dot (W (i, a)) (U (j, b)) := by
    intro i j a b
    change M j i b a = dot (W (i, a)) (U (j, b))
    rw [hUW j i b a]
    unfold dot
    exact finSum_congr (fun q => CommRingLike.mul_comm _ _)
  exact blockHaemers_indep_dim_ge hMrev W U hUWrev hS

end LinearAlgebra

/-! ## Section 10: Exact Fractional Haemers Floors on C_5 and C_7 & Bucket 30 Theorems -/

/-- Odd cycle graph `C_n` on `Fin n` (`n ≥ 2`, used for `C_5` and `C_7`). -/
def cycleGraph (n : Nat) (hn : 2 ≤ n) : SimpleGraph (Fin n) where
  adj u v := (u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val
  symm := fun h => h.symm
  loopless := by
    intro v h
    have hv := v.isLt
    rcases h with h | h <;> (
      by_cases hlast : v.val + 1 = n
      · rw [hlast, Nat.mod_self] at h; omega
      · rw [Nat.mod_eq_of_lt (by omega)] at h; omega)

def C5 : SimpleGraph (Fin 5) := cycleGraph 5 (by decide)
def C7 : SimpleGraph (Fin 7) := cycleGraph 7 (by decide)

instance {n : Nat} {hn : 2 ≤ n} (u v : Fin n) : Decidable ((cycleGraph n hn).adj u v) :=
  inferInstanceAs (Decidable ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val))

instance (u v : Fin 5) : Decidable (C5.adj u v) :=
  inferInstanceAs (Decidable ((u.val + 1) % 5 = v.val ∨ (v.val + 1) % 5 = u.val))

instance (u v : Fin 7) : Decidable (C7.adj u v) :=
  inferInstanceAs (Decidable ((u.val + 1) % 7 = v.val ∨ (v.val + 1) % 7 = u.val))

/-- Predicate: `a / b` is a valid fractional Haemers lower bound for `G` over field `F`
    (i.e. every `m`-block Haemers matrix of factorization rank `r` satisfies `a * m ≤ b * r`). -/
def IsFracHaemersLB {V : Type u} (G : SimpleGraph V) (F : Type v) [FieldLike F]
    (a b : Nat) : Prop :=
  ∀ (m r : Nat) (M : V → V → Fin m → Fin m → F),
    IsBlockHaemersMatrix G m M →
    HasFactorRank (fun (p1 : V × Fin m) (p2 : V × Fin m) => M p1.1 p2.1 p1.2 p2.2) r →
    a * m ≤ b * r

/-- Predicate: `q` is a valid scalar Haemers lower bound `H^F(G) ≥ q`. -/
def IsHaemersLB {V : Type u} (G : SimpleGraph V) (F : Type v) [FieldLike F]
    (q : Nat) : Prop :=
  ∀ (r : Nat) (M : V → V → F),
    IsHaemersMatrix G M →
    HasFactorRank M r →
    q ≤ r

/-- Any fractional Haemers lower bound `H_f^F(G) ≥ a / b` implies `a ≤ b * r` for every
    scalar Haemers matrix of rank `r` (since `H_f^F(G) ≤ H^F(G)`). -/
theorem IsFracHaemersLB.scalar_lb {V : Type u} {G : SimpleGraph V} {F : Type v} [FieldLike F]
    {a b : Nat} (h : IsFracHaemersLB G F a b) :
    ∀ (r : Nat) (M : V → V → F), IsHaemersMatrix G M → HasFactorRank M r → a ≤ b * r := by
  intro r M hM hr
  have hMb : IsBlockHaemersMatrix G 1 (fun i j _ _ => M i j) := (isBlockHaemers_one_iff G M).mpr hM
  have hrb : HasFactorRank (fun (p1 : V × Fin 1) (p2 : V × Fin 1) => M p1.1 p2.1) r :=
    hasFactorRank_submatrix hr Prod.fst Prod.fst
  have := h 1 r (fun i j _ _ => M i j) hMb hrb
  simpa using this

/-- **Bucket 30 Master Transport Theorem (Scalar):**
    For any graph `G`, any field `F`, any `k`-tensor `T` fitting `G` on bipartition `p`,
    and any fractional Haemers lower bound `H_f^F(G) ≥ a / b`:
    every flattening rank `r` of `T` across `p` satisfies `a ≤ b * r` (i.e. `r ≥ H_f^F(G)`). -/
theorem bucket30_bipartSlice_ge_Hf {k : Nat} {V : Type u} {G : SimpleGraph V}
    {F : Type v} [FieldLike F] {a b : Nat} (hHf : IsFracHaemersLB G F a b)
    {p : Fin k → Bool} {T : Tensor k V F} (hT : IsBipartSliceTensor G p T)
    {r : Nat} (hr : HasFactorRank (flattening T p) r) :
    a ≤ b * r :=
  hHf.scalar_lb r (bipartSlice T p) (bipartSlice_isHaemers hT) (flattening_rank_ge_bipartSlice_rank hr)

/-- **Bucket 30 Master Transport Theorem (Diagonal Slice `M_{ij} = T_{i,j,...,j}`):** -/
theorem bucket30_diagSlice_ge_Hf {k : Nat} {V : Type u} {G : SimpleGraph V}
    {F : Type v} [FieldLike F] {a b : Nat} (hHf : IsFracHaemersLB G F a b)
    {s : Fin k} {T : Tensor k V F} (hT : IsDiagSliceTensor G s T)
    {r : Nat} (hr : HasFactorRank (modeFlattening T s) r) :
    a ≤ b * r :=
  hHf.scalar_lb r (diagSlice T s) (diagSlice_isHaemers hT) (modeFlattening_rank_ge_diagSlice_rank hr)

/-- **Bucket 30 Master Transport Theorem (`m`-Block Slice):**
    Every `m`-block flattening rank `r` satisfies `a * m ≤ b * r` (i.e. rate `r / m ≥ H_f^F(G)`). -/
theorem bucket30_blockSlice_ge_Hf {k : Nat} {V : Type u} {m : Nat} {G : SimpleGraph V}
    {F : Type v} [FieldLike F] {a b : Nat} (hHf : IsFracHaemersLB G F a b)
    {p : Fin k → Bool} {T : BlockTensor k V m F} (hT : IsBlockBipartTensor G p T)
    {r : Nat} (hr : HasFactorRank (blockFlattening T p) r) :
    a * m ≤ b * r :=
  hHf m r (blockBipartSlice T p) (blockBipartSlice_isBlockHaemers hT)
    (blockFlattening_rank_ge_blockSlice_rank hr)

/-- **Exact Theorem: `H_f^F(C_5) ≥ 5/2` over EVERY field `F` (all characteristics).**
    4-line submodularity + A21.2 certificate:
      5m ≤ f({0}) + f({4}) + g({2}) + g({1,3})
         ≤ f({0}) + f({4}) + g({1,2}) + g({2,3})
         = (f({0}) + g({2,3})) + (f({4}) + g({1,2})) ≤ 2r. -/
theorem fracHaemers_C5_ge_5_2 {F : Type v} [FieldLike F] [DecidableEq F] :
    IsFracHaemersLB C5 F 5 2 := by
  intro m r M hM hr
  rcases hr with ⟨U, W', hUW'⟩
  let W : Fin 5 × Fin m → Vec r F := fun p q => W' q p
  have hUW : ∀ i j a b, M i j a b = dot (U (i, a)) (W (j, b)) := fun i j a b => hUW' (i, a) (j, b)
  have hf0 : 1 * m ≤ dimSpan (blockVecs U [0]) :=
    blockHaemers_indep_dim_ge (G := C5) hM U W hUW (S := [0]) ⟨by decide, by decide⟩
  have hf4 : 1 * m ≤ dimSpan (blockVecs U [4]) :=
    blockHaemers_indep_dim_ge (G := C5) hM U W hUW (S := [4]) ⟨by decide, by decide⟩
  have hg2 : 1 * m ≤ dimSpan (blockVecs W [2]) :=
    blockHaemers_indep_dim_ge_right (G := C5) hM U W hUW (S := [2]) ⟨by decide, by decide⟩
  have hg13 : 2 * m ≤ dimSpan (blockVecs W [1, 3]) :=
    blockHaemers_indep_dim_ge_right (G := C5) hM U W hUW (S := [1, 3]) ⟨by decide, by decide⟩
  have horth1 : dimSpan (blockVecs U [0]) + dimSpan (blockVecs W [2, 3]) ≤ r :=
    blockHaemers_ortho_le hM U W hUW (by decide)
  have horth2 : dimSpan (blockVecs U [4]) + dimSpan (blockVecs W [1, 2]) ≤ r :=
    blockHaemers_ortho_le hM U W hUW (by decide)
  have hsubmod :
      dimSpan (blockVecs W [1, 2] ++ blockVecs W [2, 3]) + dimSpan (blockVecs W [2]) ≤
      dimSpan (blockVecs W [1, 2]) + dimSpan (blockVecs W [2, 3]) :=
    dimSpan_submod
      (blockVecs_sub_of_subset W (by decide))
      (blockVecs_sub_of_subset W (by decide))
  have hmono : dimSpan (blockVecs W [1, 3]) ≤ dimSpan (blockVecs W [1, 2] ++ blockVecs W [2, 3]) := by
    apply dimSpan_le_of_inSpan
    intro v hv
    rcases (mem_blockVecs W [1, 3] v).mp hv with ⟨i, hi, a, rfl⟩
    apply InSpan.of_mem
    cases hi with
    | head => exact List.mem_append_left _ ((mem_blockVecs W [1, 2] _).mpr ⟨1, by decide, a, rfl⟩)
    | tail _ h3 =>
      cases h3 with
      | head => exact List.mem_append_right _ ((mem_blockVecs W [2, 3] _).mpr ⟨3, by decide, a, rfl⟩)
      | tail _ hnil => cases hnil
  omega

/-- **Exact Theorem: `H_f^F(C_7) ≥ 7/2` over EVERY field `F` (all characteristics).**
    4-line submodularity + A21.2 certificate:
      7m ≤ f({0,2}) + f({1,6}) + g({4}) + g({3,5})
         ≤ f({0,2}) + f({1,6}) + g({3,4}) + g({4,5})
         = (f({0,2}) + g({4,5})) + (f({1,6}) + g({3,4})) ≤ 2r. -/
theorem fracHaemers_C7_ge_7_2 {F : Type v} [FieldLike F] [DecidableEq F] :
    IsFracHaemersLB C7 F 7 2 := by
  intro m r M hM hr
  rcases hr with ⟨U, W', hUW'⟩
  let W : Fin 7 × Fin m → Vec r F := fun p q => W' q p
  have hUW : ∀ i j a b, M i j a b = dot (U (i, a)) (W (j, b)) := fun i j a b => hUW' (i, a) (j, b)
  have hf02 : 2 * m ≤ dimSpan (blockVecs U [0, 2]) :=
    blockHaemers_indep_dim_ge (G := C7) hM U W hUW (S := [0, 2]) ⟨by decide, by decide⟩
  have hf16 : 2 * m ≤ dimSpan (blockVecs U [1, 6]) :=
    blockHaemers_indep_dim_ge (G := C7) hM U W hUW (S := [1, 6]) ⟨by decide, by decide⟩
  have hg4 : 1 * m ≤ dimSpan (blockVecs W [4]) :=
    blockHaemers_indep_dim_ge_right (G := C7) hM U W hUW (S := [4]) ⟨by decide, by decide⟩
  have hg35 : 2 * m ≤ dimSpan (blockVecs W [3, 5]) :=
    blockHaemers_indep_dim_ge_right (G := C7) hM U W hUW (S := [3, 5]) ⟨by decide, by decide⟩
  have horth1 : dimSpan (blockVecs U [0, 2]) + dimSpan (blockVecs W [4, 5]) ≤ r :=
    blockHaemers_ortho_le hM U W hUW (by decide)
  have horth2 : dimSpan (blockVecs U [1, 6]) + dimSpan (blockVecs W [3, 4]) ≤ r :=
    blockHaemers_ortho_le hM U W hUW (by decide)
  have hsubmod :
      dimSpan (blockVecs W [3, 4] ++ blockVecs W [4, 5]) + dimSpan (blockVecs W [4]) ≤
      dimSpan (blockVecs W [3, 4]) + dimSpan (blockVecs W [4, 5]) :=
    dimSpan_submod
      (blockVecs_sub_of_subset W (by decide))
      (blockVecs_sub_of_subset W (by decide))
  have hmono : dimSpan (blockVecs W [3, 5]) ≤ dimSpan (blockVecs W [3, 4] ++ blockVecs W [4, 5]) := by
    apply dimSpan_le_of_inSpan
    intro v hv
    rcases (mem_blockVecs W [3, 5] v).mp hv with ⟨i, hi, a, rfl⟩
    apply InSpan.of_mem
    cases hi with
    | head => exact List.mem_append_left _ ((mem_blockVecs W [3, 4] _).mpr ⟨3, by decide, a, rfl⟩)
    | tail _ h5 =>
      cases h5 with
      | head => exact List.mem_append_right _ ((mem_blockVecs W [4, 5] _).mpr ⟨5, by decide, a, rfl⟩)
      | tail _ hnil => cases hnil
  omega

/-- **Bucket 30 C_7 Corollary 1 (Scalar Diagonal Slice):**
    Any `(k+1)`-tensor `T` over ANY field `F` with `T_{i,...,i} = 1` and `T_{i,j,...,j} = 0` on
    non-edges of `C_7` has every mode-0 flattening rank `r ≥ 4` (`7 ≤ 2 * r`). -/
theorem bucket30_C7_diagSlice_floor {k : Nat} {F : Type v} [FieldLike F] [DecidableEq F]
    {T : Tensor (k + 1) (Fin 7) F}
    (hdiag : ∀ i : Fin 7, T (constTuple i) = 1)
    (hoff  : ∀ i j : Fin 7, i ≠ j → ¬ C7.adj i j → T (sliceTuple 0 i j) = 0)
    {r : Nat} (hr : HasFactorRank (modeFlattening T 0) r) :
    7 ≤ 2 * r ∧ 4 ≤ r := by
  have h7 : 7 ≤ 2 * r := bucket30_diagSlice_ge_Hf fracHaemers_C7_ge_7_2 ⟨hdiag, hoff⟩ hr
  exact ⟨h7, by omega⟩

/-- **Bucket 30 C_7 Corollary 2 (`m`-Block Diagonal/Bipartition Slice):**
    Any `m`-block `k`-tensor fitting `C_7` on bipartition `p` satisfies `7 * m ≤ 2 * r`
    (rate `r / m ≥ 7/2 = 3.5 > ϑ(C_7)`). -/
theorem bucket30_C7_blockSlice_floor {k m : Nat} {F : Type v} [FieldLike F] [DecidableEq F]
    {p : Fin k → Bool} {T : BlockTensor k (Fin 7) m F}
    (hT : IsBlockBipartTensor C7 p T)
    {r : Nat} (hr : HasFactorRank (blockFlattening T p) r) :
    7 * m ≤ 2 * r :=
  bucket30_blockSlice_ge_Hf fracHaemers_C7_ge_7_2 hT hr

/-- **Bucket 30 C_7 Corollary 3 (4-Tensor Middle Cut `F_{12|34}`):**
    Any clique-fitting 4-tensor on `C_7` over ANY field `F` has middle-cut rank `r ≥ 4`. -/
theorem bucket30_C7_middleCut_floor {F : Type v} [FieldLike F] [DecidableEq F]
    {T : Tensor 4 (Fin 7) F} (hT : IsCliqueFittingTensor C7 T)
    {r : Nat} (hr : HasFactorRank (flattening T middleCut12_34) r) :
    7 ≤ 2 * r ∧ 4 ≤ r := by
  have hb := cliqueFitting_isBipartSlice hT middleCut12_34 ⟨0, by decide⟩ ⟨2, by decide⟩
  have h7 : 7 ≤ 2 * r := bucket30_bipartSlice_ge_Hf fracHaemers_C7_ge_7_2 hb hr
  exact ⟨h7, by omega⟩

/-- **Bucket 30 C_7 Corollary 4 (`P_3`-Fitting 3-Tensor, ALL 3 Modes):**
    Any `P_3`-fitting 3-tensor on `C_7` over ANY field `F` has flattening rank `r ≥ 4`
    in EVERY mode `s ∈ {0, 1, 2}`. -/
theorem bucket30_C7_p3_floor {F : Type v} [FieldLike F] [DecidableEq F]
    {T : Tensor 3 (Fin 7) F} (hT : IsP3FittingTensor C7 T) (s : Fin 3)
    {r : Nat} (hr : HasFactorRank (modeFlattening T s) r) :
    7 ≤ 2 * r ∧ 4 ≤ r := by
  have hM : IsHaemersMatrix C7 (diagSlice T s) := p3Fitting_diagSlice_isHaemers hT s
  have h7 : 7 ≤ 2 * r := fracHaemers_C7_ge_7_2.scalar_lb r (diagSlice T s) hM
    (modeFlattening_rank_ge_diagSlice_rank hr)
  exact ⟨h7, by omega⟩

/-! ## Section 11: Non-Vacuity & Exact Tightness Witness over F_2 (rank = 4) -/

instance : FieldLike Bool where
  zero := false
  one := true
  add := Bool.xor
  neg := id
  mul := Bool.and
  inv := id
  add_assoc := by decide
  zero_add := by decide
  add_zero := by decide
  add_comm := by decide
  add_neg_self := by decide
  mul_assoc := by decide
  one_mul := by decide
  mul_one := by decide
  left_distrib := by decide
  right_distrib := by decide
  mul_comm := by decide
  zero_ne_one := by decide
  mul_inv_cancel := by decide

/-- Clique-cover factor on `C_7`: `{0,1} ↦ 0`, `{2,3} ↦ 1`, `{4,5} ↦ 2`, `{6} ↦ 3`. -/
def c7Block (i : Fin 7) : Fin 4 := ⟨i.val / 2, by omega⟩

/-- Explicit rank-4 Haemers matrix for `C_7` over `F_2` (`M_{ij} = 1` iff same clique block). -/
def c7WitnessM (i j : Fin 7) : Bool := decide (c7Block i = c7Block j)

/-- Lift `M` to the `P_3` product 3-tensor `T_{ijk} = M_{ij} * M_{jk}` (cf. Bucket 2). -/
def c7WitnessT : Tensor 3 (Fin 7) Bool :=
  fun idx => Bool.and (c7WitnessM (idx 0) (idx 1)) (c7WitnessM (idx 1) (idx 2))

theorem c7WitnessM_isHaemers : IsHaemersMatrix C7 c7WitnessM := by
  refine ⟨?_, ?_⟩
  · intro i; exact decide_eq_true rfl
  · intro i j hne hnadj
    change c7WitnessM i j = false
    have hcheck : ∀ (a b : Fin 7), a ≠ b → ¬ ((a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val) →
        c7WitnessM a b = false := by decide
    exact hcheck i j hne hnadj

theorem c7WitnessT_isP3 : IsP3FittingTensor C7 c7WitnessT := by
  refine ⟨?_, ?_, ?_⟩
  · intro i; change Bool.and (c7WitnessM i i) (c7WitnessM i i) = true
    rw [c7WitnessM_isHaemers.diag_one i]; rfl
  · intro idx hne hnadj
    change Bool.and (c7WitnessM (idx 0) (idx 1)) (c7WitnessM (idx 1) (idx 2)) = false
    have h0 : c7WitnessM (idx 0) (idx 1) = false := c7WitnessM_isHaemers.nonEdge_zero _ _ hne hnadj
    simp [h0]
  · intro idx hne hnadj
    change Bool.and (c7WitnessM (idx 0) (idx 1)) (c7WitnessM (idx 1) (idx 2)) = false
    have h1 : c7WitnessM (idx 1) (idx 2) = false := c7WitnessM_isHaemers.nonEdge_zero _ _ hne hnadj
    simp [h1]

theorem c7WitnessT_diagSlice_eq : diagSlice c7WitnessT 0 = c7WitnessM := by
  funext i j
  unfold diagSlice sliceTuple c7WitnessT c7WitnessM
  simp [c7Block]

theorem c7WitnessT_mode0_rank4 : HasFactorRank (modeFlattening c7WitnessT 0) 4 := by
  refine ⟨fun row q => decide (c7Block (row ⟨0, by decide⟩) = q),
          fun q col => Bool.and (decide (c7Block (col ⟨1, by decide⟩) = q))
                                (decide (c7Block (col ⟨1, by decide⟩) = c7Block (col ⟨2, by decide⟩))),
          ?_⟩
  intro row col
  unfold modeFlattening flattening mergeBipart c7WitnessT c7WitnessM
  dsimp only
  have haux : ∀ (b0 b1 b2 : Fin 4),
      Bool.and (decide (b0 = b1)) (decide (b1 = b2)) =
        finSum (R := Bool) (fun q => Bool.and (decide (b0 = q)) (Bool.and (decide (b1 = q)) (decide (b1 = b2)))) := by
    decide
  exact haux (c7Block (row ⟨0, by decide⟩)) (c7Block (col ⟨1, by decide⟩)) (c7Block (col ⟨2, by decide⟩))

/-- **Non-vacuity & Exact Tightness:** `c7WitnessT` is a `P_3`-fitting 3-tensor on `C_7` over
    `F_2` attaining exact mode-0 flattening rank `4`, matching the lower bound `4 ≤ r`. -/
theorem c7_f2_diagSlice_tight :
    IsP3FittingTensor C7 c7WitnessT ∧
    diagSlice c7WitnessT 0 = c7WitnessM ∧
    HasFactorRank (modeFlattening c7WitnessT 0) 4 ∧
    (∀ r, HasFactorRank (modeFlattening c7WitnessT 0) r → 4 ≤ r) :=
  ⟨c7WitnessT_isP3,
   c7WitnessT_diagSlice_eq,
   c7WitnessT_mode0_rank4,
   fun _ hr => (bucket30_C7_p3_floor c7WitnessT_isP3 0 hr).2⟩

end Bucket30DiagSlice

#print axioms Bucket30DiagSlice.diagSlice_isHaemers
#print axioms Bucket30DiagSlice.diagSlice0_isHaemers
#print axioms Bucket30DiagSlice.bipartSlice_isHaemers
#print axioms Bucket30DiagSlice.middleCut12_34_isHaemers
#print axioms Bucket30DiagSlice.p3Fitting_diagSlice_isHaemers
#print axioms Bucket30DiagSlice.isDiagSliceTensor_kron
#print axioms Bucket30DiagSlice.blockBipartSlice_isBlockHaemers
#print axioms Bucket30DiagSlice.bipartSlice_submatrix_flattening
#print axioms Bucket30DiagSlice.bucket30_diagSlice_ge_Hf
#print axioms Bucket30DiagSlice.bucket30_blockSlice_ge_Hf
#print axioms Bucket30DiagSlice.fracHaemers_C5_ge_5_2
#print axioms Bucket30DiagSlice.fracHaemers_C7_ge_7_2
#print axioms Bucket30DiagSlice.bucket30_C7_diagSlice_floor
#print axioms Bucket30DiagSlice.bucket30_C7_blockSlice_floor
#print axioms Bucket30DiagSlice.bucket30_C7_middleCut_floor
#print axioms Bucket30DiagSlice.bucket30_C7_p3_floor
#print axioms Bucket30DiagSlice.c7_f2_diagSlice_tight

