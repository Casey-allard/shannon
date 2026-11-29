import ShannonC7.Haemers
import ShannonC7.MinrankLower
import Mathlib.FieldTheory.IsAlgClosed.AlgebraicClosure
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Tactic.Linarith

/-!
# Universal Higher-Order Partition-Rank & Slice-Rank Collapse (`m ≥ 2`, Any Field `F`)

This module formalizes the universal clique-tensor partition-rank and slice-rank collapse
theorem for arbitrary tensor order `m ≥ 2` and arbitrary base field `F`:

1. **Definitions (`IsCliqueTensor`, `IsPartitionRankOne`, `HasPartitionRankLe`, `HasSliceRankLe`)**:
   - `IsCliqueTensor G m T` means `T (fun _ => u) ≠ 0` for every vertex `u : V`, and `T v = 0`
     whenever `Set.range v` is not a clique of `G`.
   - `IsPartitionRankOne m P` means `P` factors as `f v * g v` where `f` depends only on a
     nonempty proper subset `A ⊂ Fin m` and `g` depends only on `Aᶜ`.
   - `HasSliceRankLe m T k → HasPartitionRankLe m T k` for all `m ≥ 2`.
2. **Collapse over Infinite Fields (`cliqueTensor_partitionRank_le_minrank_infinite`)**:
   - By induction on `m ≥ 2`: over any `[Field F] [Infinite F]`, any `IsCliqueTensor G m T`
     with `HasPartitionRankLe m T k` yields a fitting matrix `M : Matrix V V F` of `G`
     with `M.rank ≤ k`.
3. **Arbitrary-Field Base Change via `AlgebraicClosure F`**:
   - Lifting `T` to `AlgebraicClosure F` (which is algebraically closed, hence infinite, for
     every field `F`, finite or infinite) gives `cliqueTensor_partitionRank_ge_minrank_algClosure`
     and `cliqueTensor_sliceRank_ge_minrank_algClosure`.
4. **Universal `C₇`, `C₇^⊠2`, `C₇^⊠3` Obstructions**:
   - Combining with `Haemers.lean` (`minrk ≥ 4`) and `MinrankLower.lean` (`minrk ≥ 12`, `35`),
     every clique tensor of order `m ≥ 2` over every field `F` satisfies `k ≥ 4` on `C₇`,
     `k ≥ 12` on `C₇^⊠2`, and `k ≥ 35` on `C₇^⊠3`.
-/

namespace ShannonC7

open scoped BigOperators

/-! ## 1. Clique Tensors, Partition Rank, and Slice Rank -/

/-- A multilinear-form evaluation tensor `T : (Fin m → V) → F` fits the simple graph `G`
as a clique tensor if every diagonal entry `T (u, ..., u)` is nonzero and every tuple
whose image is not a clique of `G` evaluates to `0`. -/
structure IsCliqueTensor {V F : Type*} [Zero F] (G : SimpleGraph V) (m : ℕ)
    (T : (Fin m → V) → F) : Prop where
  diag_ne_zero : ∀ u : V, T (fun _ => u) ≠ 0
  nonclique_zero : ∀ v : Fin m → V, ¬ G.IsClique (Set.range v) → T v = 0

/-- `f : (Fin m → V) → F` depends only on the coordinates in `S : Finset (Fin m)`. -/
def DependsOnlyOn {V F : Type*} {m : ℕ} (S : Finset (Fin m)) (f : (Fin m → V) → F) : Prop :=
  ∀ x y : Fin m → V, (∀ i ∈ S, x i = y i) → f x = f y

/-- `P : (Fin m → V) → F` has partition rank `≤ 1` if it factors as `f v * g v` across
a nontrivial bipartition `A ⊔ Aᶜ = Fin m`. -/
def IsPartitionRankOne {V F : Type*} [Mul F] (m : ℕ) (P : (Fin m → V) → F) : Prop :=
  ∃ (A : Finset (Fin m)) (f g : (Fin m → V) → F),
    A.Nonempty ∧ Aᶜ.Nonempty ∧ DependsOnlyOn A f ∧ DependsOnlyOn Aᶜ g ∧
      ∀ v : Fin m → V, P v = f v * g v

/-- `T : (Fin m → V) → F` has partition rank `≤ k`. -/
def HasPartitionRankLe {V F : Type*} [AddCommMonoid F] [Mul F] (m : ℕ)
    (T : (Fin m → V) → F) (k : ℕ) : Prop :=
  ∃ P : Fin k → (Fin m → V) → F,
    (∀ r : Fin k, IsPartitionRankOne m (P r)) ∧ ∀ v : Fin m → V, T v = ∑ r : Fin k, P r v

/-- `P : (Fin m → V) → F` is a slice along a single coordinate `i₀ : Fin m`. -/
def IsSliceRankOne {V F : Type*} [Mul F] (m : ℕ) (P : (Fin m → V) → F) : Prop :=
  ∃ (i₀ : Fin m) (a : V → F) (B : (Fin m → V) → F),
    DependsOnlyOn ({i₀}ᶜ) B ∧ ∀ v : Fin m → V, P v = a (v i₀) * B v

/-- `T : (Fin m → V) → F` has slice rank `≤ k`. -/
def HasSliceRankLe {V F : Type*} [AddCommMonoid F] [Mul F] (m : ℕ)
    (T : (Fin m → V) → F) (k : ℕ) : Prop :=
  ∃ P : Fin k → (Fin m → V) → F,
    (∀ r : Fin k, IsSliceRankOne m (P r)) ∧ ∀ v : Fin m → V, T v = ∑ r : Fin k, P r v

theorem IsSliceRankOne.isPartitionRankOne {V F : Type*} [Mul F] {m : ℕ} (hm : 2 ≤ m)
    {P : (Fin m → V) → F} (hP : IsSliceRankOne m P) : IsPartitionRankOne m P := by
  rcases hP with ⟨i₀, a, B, hB, hmul⟩
  let j₀ : Fin m := if h : i₀.val + 1 < m then ⟨i₀.val + 1, h⟩ else ⟨0, by omega⟩
  have hj₀ : j₀ ≠ i₀ := by
    by_cases h : i₀.val + 1 < m
    · simp only [j₀, dif_pos h, ne_eq, Fin.ext_iff]
      omega
    · simp only [j₀, dif_neg h, ne_eq, Fin.ext_iff]
      omega
  refine ⟨{i₀}, fun v => a (v i₀), B, ⟨i₀, Finset.mem_singleton_self i₀⟩,
    ⟨j₀, Finset.mem_compl.mpr (Finset.mem_singleton.not.mpr hj₀)⟩, ?_, hB, hmul⟩
  intro x y hxy
  dsimp only
  rw [hxy i₀ (Finset.mem_singleton_self i₀)]

theorem HasSliceRankLe.hasPartitionRankLe {V F : Type*} [AddCommMonoid F] [Mul F]
    {m : ℕ} (hm : 2 ≤ m) {T : (Fin m → V) → F} {k : ℕ} (hT : HasSliceRankLe m T k) :
    HasPartitionRankLe m T k := by
  rcases hT with ⟨P, hP, hsum⟩
  exact ⟨P, fun r => (hP r).isPartitionRankOne hm, hsum⟩

/-! ## 2. Helper Lemmas: Hyperplane Avoidance, Block-Diagonal Rank, and Base Case `m = 2` -/

private lemma exists_notMem_finset_submodules {F M ι : Type*} [Field F] [Infinite F]
    [AddCommGroup M] [Module F M] (s : Finset ι) (H : ι → Submodule F M)
    (hproper : ∀ i ∈ s, H i ≠ ⊤) :
    ∃ x : M, ∀ i ∈ s, x ∉ H i := by
  classical
  induction s using Finset.induction_on with
  | empty =>
      exact ⟨0, fun _ hi => (Finset.notMem_empty _ hi).elim⟩
  | @insert a s ha ih =>
      have hproper_s : ∀ i ∈ s, H i ≠ ⊤ := fun i hi => hproper i (Finset.mem_insert_of_mem hi)
      obtain ⟨x, hx⟩ := ih hproper_s
      by_cases hxa : x ∉ H a
      · refine ⟨x, fun i hi => ?_⟩
        rcases Finset.mem_insert.mp hi with rfl | his
        · exact hxa
        · exact hx i his
      · push Not at hxa
        have ha_proper : H a ≠ ⊤ := hproper a (Finset.mem_insert_self a s)
        have hex_y : ∃ y : M, y ∉ H a := by
          by_contra hall
          push Not at hall
          apply ha_proper
          rw [eq_top_iff]
          intro z _
          exact hall z
        obtain ⟨y, hy⟩ := hex_y
        have huniq : ∀ j ∈ s, ∃ c₀ : F, ∀ c : F, x + c • y ∈ H j → c = c₀ := by
          intro j hj
          by_cases hex : ∃ c₀ : F, x + c₀ • y ∈ H j
          · obtain ⟨c₀, hc₀⟩ := hex
            refine ⟨c₀, fun c hc => ?_⟩
            by_contra hne
            have hdiff : (c - c₀) • y ∈ H j := by
              have heq : (c - c₀) • y = (x + c • y) - (x + c₀ • y) := by
                rw [sub_smul]
                abel
              rw [heq]
              exact (H j).sub_mem hc hc₀
            have hyj : y ∈ H j := by
              have hinv : (c - c₀)⁻¹ • ((c - c₀) • y) = y := by
                rw [smul_smul, inv_mul_cancel₀ (sub_ne_zero.mpr hne), one_smul]
              rw [← hinv]
              exact (H j).smul_mem _ hdiff
            have hxj : x ∈ H j := by
              have heq : x = (x + c₀ • y) - c₀ • y := by abel
              rw [heq]
              exact (H j).sub_mem hc₀ ((H j).smul_mem _ hyj)
            exact hx j hj hxj
          · refine ⟨0, fun c hc => absurd ⟨c, hc⟩ hex⟩
        choose cBad hcBad using fun j (hj : j ∈ s) => huniq j hj
        let badSet : Finset F := insert 0 (s.attach.image fun j => cBad j.1 j.2)
        obtain ⟨c, hc⟩ := Infinite.exists_notMem_finset badSet
        have hc0 : c ≠ 0 := fun h0 => hc (by rw [h0]; exact Finset.mem_insert_self 0 _)
        refine ⟨x + c • y, fun i hi => ?_⟩
        rcases Finset.mem_insert.mp hi with rfl | his
        · intro hmem
          have hcy : c • y ∈ H i := by
            have heq : c • y = (x + c • y) - x := by abel
            rw [heq]
            exact (H i).sub_mem hmem hxa
          have hy_mem : y ∈ H i := by
            have hinv : c⁻¹ • (c • y) = y := by
              rw [smul_smul, inv_mul_cancel₀ hc0, one_smul]
            rw [← hinv]
            exact (H i).smul_mem _ hcy
          exact hy hy_mem
        · intro hmem
          have hceq : c = cBad i his := hcBad i his c hmem
          apply hc
          refine Finset.mem_insert_of_mem ?_
          rw [Finset.mem_image]
          exact ⟨⟨i, his⟩, Finset.mem_attach _ _, hceq.symm⟩

private lemma rank_block_diag_le {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    (U : Finset V)
    (M₁ : Matrix {v : V // v ∈ U} {v : V // v ∈ U} F)
    (M₂ : Matrix {v : V // v ∉ U} {v : V // v ∉ U} F)
    (M : Matrix V V F)
    (hM : ∀ i j : V, M i j =
      if hi : i ∈ U then (if hj : j ∈ U then M₁ ⟨i, hi⟩ ⟨j, hj⟩ else 0)
      else (if hj : j ∈ U then 0 else M₂ ⟨i, hi⟩ ⟨j, hj⟩)) :
    M.rank ≤ M₁.rank + M₂.rank := by
  classical
  obtain ⟨L₁, R₁, hLR₁⟩ := exists_mul_eq_of_rank M₁
  obtain ⟨L₂, R₂, hLR₂⟩ := exists_mul_eq_of_rank M₂
  let L : Matrix V (Fin M₁.rank ⊕ Fin M₂.rank) F := Matrix.of fun i k =>
    match k with
    | Sum.inl k₁ => if hi : i ∈ U then L₁ ⟨i, hi⟩ k₁ else 0
    | Sum.inr k₂ => if hi : i ∈ U then 0 else L₂ ⟨i, hi⟩ k₂
  let R : Matrix (Fin M₁.rank ⊕ Fin M₂.rank) V F := Matrix.of fun k j =>
    match k with
    | Sum.inl k₁ => if hj : j ∈ U then R₁ k₁ ⟨j, hj⟩ else 0
    | Sum.inr k₂ => if hj : j ∈ U then 0 else R₂ k₂ ⟨j, hj⟩
  have hLR : L * R = M := by
    ext i j
    rw [Matrix.mul_apply, Fintype.sum_sum_type, hM i j]
    by_cases hi : i ∈ U <;> by_cases hj : j ∈ U
    · simp only [hi, hj, ↓reduceDIte]
      have hentry : M₁ ⟨i, hi⟩ ⟨j, hj⟩ = (L₁ * R₁) ⟨i, hi⟩ ⟨j, hj⟩ := by rw [hLR₁]
      rw [hentry, Matrix.mul_apply]
      dsimp only [L, R]
      simp [hi, hj]
    · dsimp only [L, R]
      simp [hi, hj]
    · dsimp only [L, R]
      simp [hi, hj]
    · simp only [hi, hj, ↓reduceDIte]
      have hentry : M₂ ⟨i, hi⟩ ⟨j, hj⟩ = (L₂ * R₂) ⟨i, hi⟩ ⟨j, hj⟩ := by rw [hLR₂]
      rw [hentry, Matrix.mul_apply]
      dsimp only [L, R]
      simp [hi, hj]
  calc M.rank
      = (L * R).rank := by rw [hLR]
    _ ≤ L.rank := Matrix.rank_mul_le_left L R
    _ ≤ Fintype.card (Fin M₁.rank ⊕ Fin M₂.rank) := Matrix.rank_le_card_width L
    _ = M₁.rank + M₂.rank := by simp

private lemma fitting_block_diag {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} (U : Finset V)
    {M₁ : Matrix {v : V // v ∈ U} {v : V // v ∈ U} F}
    {M₂ : Matrix {v : V // v ∉ U} {v : V // v ∉ U} F}
    (hM₁ : IsFittingMatrix (G.induce U) M₁)
    (hM₂ : IsFittingMatrix (G.induce {v : V | v ∉ U}) M₂)
    {k s₀ : ℕ} (hs₀ : s₀ ≤ k) (hr₁ : M₁.rank ≤ s₀) (hr₂ : M₂.rank ≤ k - s₀) :
    ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k := by
  let M : Matrix V V F := Matrix.of fun i j =>
    if hi : i ∈ U then (if hj : j ∈ U then M₁ ⟨i, hi⟩ ⟨j, hj⟩ else 0)
    else (if hj : j ∈ U then 0 else M₂ ⟨i, hi⟩ ⟨j, hj⟩)
  refine ⟨M, ⟨?_, ?_⟩, ?_⟩
  · intro i
    by_cases hi : i ∈ U
    · simp only [M, Matrix.of_apply, hi, ↓reduceDIte]
      exact hM₁.diag_ne_zero ⟨i, hi⟩
    · simp only [M, Matrix.of_apply, hi, ↓reduceDIte]
      exact hM₂.diag_ne_zero ⟨i, hi⟩
  · intro i j hij hnadj
    by_cases hi : i ∈ U <;> by_cases hj : j ∈ U
    · simp only [M, Matrix.of_apply, hi, hj, ↓reduceDIte]
      exact hM₁.nonadj_zero ⟨i, hi⟩ ⟨j, hj⟩ (fun h => hij (congrArg Subtype.val h)) hnadj
    · simp only [M, Matrix.of_apply, hi, hj, ↓reduceDIte]
    · simp only [M, Matrix.of_apply, hi, hj, ↓reduceDIte]
    · simp only [M, Matrix.of_apply, hi, hj, ↓reduceDIte]
      exact hM₂.nonadj_zero ⟨i, hi⟩ ⟨j, hj⟩ (fun h => hij (congrArg Subtype.val h)) hnadj
  · have hblock := rank_block_diag_le U M₁ M₂ M fun i j => by simp [M]
    omega

private lemma cliqueTensor_two_to_fitting {V F : Type*} [Fintype V] [Field F]
    {G : SimpleGraph V} {T : (Fin 2 → V) → F} (hT : IsCliqueTensor G 2 T)
    {k : ℕ} (hk : HasPartitionRankLe 2 T k) :
    ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k := by
  classical
  let M : Matrix V V F := Matrix.of fun i j => T ![i, j]
  refine ⟨M, ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · intro i
      have heq : (![i, i] : Fin 2 → V) = fun _ => i := by
        ext idx
        fin_cases idx <;> rfl
      simpa [M, heq] using hT.diag_ne_zero i
    · intro i j hij hnadj
      apply hT.nonclique_zero ![i, j]
      intro hclq
      exact hnadj (hclq ⟨0, rfl⟩ ⟨1, rfl⟩ hij)
  · by_cases hV : IsEmpty V
    · have h0 : M.rank = 0 := by
        have hle := Matrix.rank_le_card_width M
        rw [Fintype.card_eq_zero] at hle
        omega
      omega
    · rw [not_isEmpty_iff] at hV
      obtain ⟨v₀⟩ := hV
      rcases hk with ⟨P, hP, hsum⟩
      have hfactor : ∀ r : Fin k, ∃ a b : V → F, ∀ i j : V, P r ![i, j] = a i * b j := by
        intro r
        rcases hP r with ⟨A, f, g, ⟨iA, hiA⟩, ⟨iB, hiB⟩, hf, hg, hfg⟩
        have hnot_mem : iB ∉ A := Finset.mem_compl.mp hiB
        by_cases h0 : (0 : Fin 2) ∈ A
        · have h1 : (1 : Fin 2) ∉ A := by
            intro h1A
            fin_cases iB
            · exact hnot_mem h0
            · exact hnot_mem h1A
          have hA : A = {0} := by
            ext x
            fin_cases x <;> simp [h0, h1]
          have hAc : Aᶜ = {1} := by
            ext x
            fin_cases x <;> simp [h0, h1]
          refine ⟨fun i => f ![i, v₀], fun j => g ![v₀, j], fun i j => ?_⟩
          rw [hfg ![i, j]]
          have hf' : f ![i, j] = f ![i, v₀] := hf ![i, j] ![i, v₀] fun x hx => by
            rw [hA, Finset.mem_singleton] at hx
            subst hx
            rfl
          have hg' : g ![i, j] = g ![v₀, j] := hg ![i, j] ![v₀, j] fun x hx => by
            rw [hAc, Finset.mem_singleton] at hx
            subst hx
            rfl
          rw [hf', hg']
        · have h1 : (1 : Fin 2) ∈ A := by
            fin_cases iA
            · exact absurd hiA h0
            · exact hiA
          have hA : A = {1} := by
            ext x
            fin_cases x <;> simp [h0, h1]
          have hAc : Aᶜ = {0} := by
            ext x
            fin_cases x <;> simp [h0, h1]
          refine ⟨fun i => g ![i, v₀], fun j => f ![v₀, j], fun i j => ?_⟩
          rw [hfg ![i, j], mul_comm]
          have hf' : f ![i, j] = f ![v₀, j] := hf ![i, j] ![v₀, j] fun x hx => by
            rw [hA, Finset.mem_singleton] at hx
            subst hx
            rfl
          have hg' : g ![i, j] = g ![i, v₀] := hg ![i, j] ![i, v₀] fun x hx => by
            rw [hAc, Finset.mem_singleton] at hx
            subst hx
            rfl
          rw [hf', hg']
      choose a b hab using hfactor
      let L : Matrix V (Fin k) F := Matrix.of fun i r => a r i
      let R : Matrix (Fin k) V F := Matrix.of fun r j => b r j
      have hLR : L * R = M := by
        ext i j
        rw [Matrix.mul_apply]
        simp only [L, R, M, Matrix.of_apply]
        rw [hsum ![i, j]]
        refine Finset.sum_congr rfl fun r _ => (hab r i j).symm
      calc M.rank
          = (L * R).rank := by rw [hLR]
        _ ≤ L.rank := Matrix.rank_mul_le_left L R
        _ ≤ Fintype.card (Fin k) := Matrix.rank_le_card_width L
        _ = k := Fintype.card_fin k

/-! ## 3. Main Inductive Collapse Theorem over Any Infinite Field -/

private lemma rank_submatrix_le_codom_of_ker {V F W : Type*} [Fintype V] [Fintype W] [Field F]
    (D : Matrix V V F) (U : Finset V) (Φ : (V → F) →ₗ[F] (W → F))
    (hker : LinearMap.ker Φ ≤ LinearMap.ker (D.submatrix (Subtype.val : U → V) id).mulVecLin) :
    (D.submatrix (Subtype.val : U → V) (Subtype.val : U → V)).rank ≤ Fintype.card W := by
  let Drow : Matrix U V F := D.submatrix Subtype.val id
  let M₁ : Matrix U U F := D.submatrix Subtype.val Subtype.val
  have hsub : M₁ = Drow.submatrix id Subtype.val := rfl
  have hle1 : M₁.rank ≤ Drow.rank := by
    rw [hsub]
    exact Matrix.rank_submatrix_le Drow id Subtype.val
  have hrn1 := LinearMap.finrank_range_add_finrank_ker Drow.mulVecLin
  have hrn2 := LinearMap.finrank_range_add_finrank_ker Φ
  have hker_fin : Module.finrank F Φ.ker ≤ Module.finrank F (LinearMap.ker Drow.mulVecLin) :=
    Submodule.finrank_mono hker
  have hrange_le : Module.finrank F (LinearMap.range Φ) ≤ Fintype.card W :=
    (Submodule.finrank_le (LinearMap.range Φ)).trans_eq (Module.finrank_pi F)
  have hDrow_rank : Drow.rank = Module.finrank F (LinearMap.range Drow.mulVecLin) := by
    rw [Matrix.rank]
  have hle2 : Drow.rank ≤ Fintype.card W := by
    have h1 : Drow.rank + Module.finrank F (LinearMap.ker Drow.mulVecLin) =
        Module.finrank F (LinearMap.range Φ) + Module.finrank F Φ.ker := by
      rw [hDrow_rank, hrn1, ← hrn2]
    exact Nat.le_of_add_le_add_right (by
      calc Drow.rank + Module.finrank F Φ.ker
          ≤ Drow.rank + Module.finrank F (LinearMap.ker Drow.mulVecLin) :=
              Nat.add_le_add_left hker_fin _
        _ = Module.finrank F (LinearMap.range Φ) + Module.finrank F Φ.ker := h1
        _ ≤ Fintype.card W + Module.finrank F Φ.ker := Nat.add_le_add_right hrange_le _)
  exact hle1.trans hle2

private lemma contracted_partitionRank_le {V F : Type*} [Fintype V] [Field F]
    {N k : ℕ} (v₀ : V) (x₀ : V → F)
    (U : Finset V)
    (P : Fin k → (Fin (N + 1) → V) → F)
    (A : Fin k → Finset (Fin (N + 1)))
    (f g : Fin k → (Fin (N + 1) → V) → F)
    (h0A : ∀ r, (0 : Fin (N + 1)) ∈ A r)
    (hAcne : ∀ r, (A r)ᶜ.Nonempty)
    (hf : ∀ r, DependsOnlyOn (A r) (f r))
    (hg : ∀ r, DependsOnlyOn (A r)ᶜ (g r))
    (hfg : ∀ r v, P r v = f r v * g r v)
    (T : (Fin (N + 1) → V) → F)
    (hsum : ∀ v, T v = ∑ r : Fin k, P r v)
    (S₀ S₁ : Finset (Fin k))
    (hS₀_def : ∀ r ∈ S₀, A r = {0})
    (hS₁_def : ∀ r ∈ S₁, A r ≠ {0})
    (hdisj : Disjoint S₀ S₁)
    (hunion : S₀ ∪ S₁ = Finset.univ)
    (hx₀ : ∀ r ∈ S₀, (∑ u : V, x₀ u * f r (Fin.cons u (fun _ => v₀))) = 0) :
    HasPartitionRankLe N
      (fun w : Fin N → {v : V // v ∉ U} => ∑ u : V, x₀ u * T (Fin.cons u (fun i => (w i).1)))
      S₁.card := by
  classical
  let eqv : Fin S₁.card ≃ S₁ := (Fintype.equivFinOfCardEq (Fintype.card_coe S₁)).symm
  let Vc := {v : V // v ∉ U}
  let P' : Fin S₁.card → (Fin N → Vc) → F := fun idx w =>
    ∑ u : V, x₀ u * P (eqv idx).1 (Fin.cons u (fun i => (w i).1))
  refine ⟨P', ?_, ?_⟩
  · intro idx
    let r := (eqv idx).1
    have hrne : A r ≠ {0} := hS₁_def r (eqv idx).2
    let A' : Finset (Fin N) := Finset.univ.filter fun i : Fin N => i.succ ∈ A r
    have hA'ne : A'.Nonempty := by
      by_contra hempty
      rw [Finset.not_nonempty_iff_eq_empty] at hempty
      apply hrne
      ext j
      refine Fin.cases (by simp [h0A r]) (fun i => ?_) j
      simp only [Finset.mem_singleton, Fin.succ_ne_zero, iff_false]
      intro hi
      have hi' : i ∈ A' := Finset.mem_filter.mpr ⟨Finset.mem_univ i, hi⟩
      rw [hempty] at hi'
      exact Finset.notMem_empty i hi'
    have hA'cne : A'ᶜ.Nonempty := by
      obtain ⟨j, hj⟩ := hAcne r
      have hj0 : j ≠ 0 := by
        intro h
        rw [h] at hj
        exact (Finset.mem_compl.mp hj) (h0A r)
      obtain ⟨i, rfl⟩ := Fin.exists_succ_eq.mpr hj0
      refine ⟨i, Finset.mem_compl.mpr ?_⟩
      simp only [A', Finset.mem_filter, Finset.mem_univ, true_and]
      exact Finset.mem_compl.mp hj
    let f' : (Fin N → Vc) → F := fun w =>
      ∑ u : V, x₀ u * f r (Fin.cons u (fun i => (w i).1))
    let g' : (Fin N → Vc) → F := fun w =>
      g r (Fin.cons v₀ (fun i => (w i).1))
    refine ⟨A', f', g', hA'ne, hA'cne, ?_, ?_, ?_⟩
    · intro w₁ w₂ hw
      refine Finset.sum_congr rfl fun u _ => congrArg (x₀ u * ·) ?_
      apply hf r
      intro j hj
      refine Fin.cases (fun _ => rfl) (fun i hi => ?_) j hj
      have hiA' : i ∈ A' := Finset.mem_filter.mpr ⟨Finset.mem_univ i, hi⟩
      exact congrArg Subtype.val (hw i hiA')
    · intro w₁ w₂ hw
      apply hg r
      intro j hj
      have hj0 : j ≠ 0 := by
        intro h
        rw [h] at hj
        exact (Finset.mem_compl.mp hj) (h0A r)
      obtain ⟨i, rfl⟩ := Fin.exists_succ_eq.mpr hj0
      have hiA'c : i ∈ A'ᶜ := Finset.mem_compl.mpr fun hi =>
        (Finset.mem_compl.mp hj) (Finset.mem_filter.mp hi).2
      exact congrArg Subtype.val (hw i hiA'c)
    · intro w
      dsimp only [P', f', g']
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun u _ => ?_
      rw [hfg r (Fin.cons u (fun i => (w i).1))]
      have hg_const :
          g r (Fin.cons u (fun i => (w i).1)) = g r (Fin.cons v₀ (fun i => (w i).1)) := by
        apply hg r
        intro j hj
        have hj0 : j ≠ 0 := by
          intro h
          rw [h] at hj
          exact (Finset.mem_compl.mp hj) (h0A r)
        obtain ⟨i, rfl⟩ := Fin.exists_succ_eq.mpr hj0
        rfl
      rw [hg_const, mul_assoc]
  · intro w
    dsimp only [P']
    have hTsum :
        ∑ u : V, x₀ u * T (Fin.cons u (fun i => (w i).1)) =
          ∑ r : Fin k, ∑ u : V, x₀ u * P r (Fin.cons u (fun i => (w i).1)) := by
      calc ∑ u : V, x₀ u * T (Fin.cons u (fun i => (w i).1))
          = ∑ u : V, x₀ u * ∑ r : Fin k, P r (Fin.cons u (fun i => (w i).1)) := by
              refine Finset.sum_congr rfl fun u _ => ?_
              rw [hsum]
        _ = ∑ u : V, ∑ r : Fin k, x₀ u * P r (Fin.cons u (fun i => (w i).1)) := by
              refine Finset.sum_congr rfl fun u _ => Finset.mul_sum _ _ _
        _ = ∑ r : Fin k, ∑ u : V, x₀ u * P r (Fin.cons u (fun i => (w i).1)) :=
              Finset.sum_comm
    rw [hTsum]
    have hS₀_zero : ∀ r ∈ S₀, (∑ u : V, x₀ u * P r (Fin.cons u (fun i => (w i).1))) = 0 := by
      intro r hr
      have ha_eq : ∀ u : V, f r (Fin.cons u (fun i => (w i).1)) =
          f r (Fin.cons u (fun _ => v₀)) := fun u => by
        apply hf r
        intro j hj
        rw [hS₀_def r hr, Finset.mem_singleton] at hj
        subst hj
        rfl
      have hg_const : ∀ u : V,
          g r (Fin.cons u (fun i => (w i).1)) = g r (Fin.cons v₀ (fun i => (w i).1)) := fun u => by
        apply hg r
        intro j hj
        have hj0 : j ≠ 0 := by
          intro h
          rw [h] at hj
          exact (Finset.mem_compl.mp hj) (h0A r)
        obtain ⟨i, rfl⟩ := Fin.exists_succ_eq.mpr hj0
        rfl
      have hfac :
          ∑ u : V, x₀ u * P r (Fin.cons u (fun i => (w i).1)) =
            (∑ u : V, x₀ u * f r (Fin.cons u (fun _ => v₀))) *
              g r (Fin.cons v₀ (fun i => (w i).1)) := by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun u _ => ?_
        rw [hfg r, ha_eq u, hg_const u, mul_assoc]
      rw [hfac, hx₀ r hr, zero_mul]
    rw [← hunion, Finset.sum_union hdisj, Finset.sum_eq_zero hS₀_zero, zero_add]
    rw [← Finset.sum_attach S₁ (fun r => ∑ u : V, x₀ u * P r (Fin.cons u (fun i => (w i).1)))]
    exact (Equiv.sum_comp eqv (fun r : S₁ => ∑ u : V, x₀ u * P r.1 (Fin.cons u (fun i => (w i).1)))).symm

private lemma cliqueTensor_inductive_step.{u, v} {m : ℕ}
    {V : Type u} {F : Type v} [Fintype V] [Field F] [Infinite F]
    (ih : ∀ {V' : Type u} [Fintype V']
      {G' : SimpleGraph V'} {T' : (Fin (m + 2) → V') → F} {k' : ℕ},
      IsCliqueTensor G' (m + 2) T' → HasPartitionRankLe (m + 2) T' k' →
        ∃ M : Matrix V' V' F, IsFittingMatrix G' M ∧ M.rank ≤ k')
    {G : SimpleGraph V} {T : (Fin (m + 3) → V) → F}
    (hT : IsCliqueTensor G (m + 3) T) {k : ℕ} (hk : HasPartitionRankLe (m + 3) T k) :
    ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k := by
  classical
  let N : ℕ := m + 2
  by_cases hV : IsEmpty V
  · refine ⟨0, ⟨fun v => (hV.false v).elim, fun v => (hV.false v).elim⟩, ?_⟩
    rw [Matrix.rank_zero]
    exact Nat.zero_le k
  · rw [not_isEmpty_iff] at hV
    obtain ⟨v₀⟩ := hV
    rcases hk with ⟨P, hP, hsum⟩
    have hP0 : ∀ r : Fin k, ∃ (A : Finset (Fin (N + 1))) (f g : (Fin (N + 1) → V) → F),
        (0 : Fin (N + 1)) ∈ A ∧ Aᶜ.Nonempty ∧ DependsOnlyOn A f ∧ DependsOnlyOn Aᶜ g ∧
          ∀ v, P r v = f v * g v := by
      intro r
      rcases hP r with ⟨A, f, g, hAne, hAcne, hf, hg, hfg⟩
      by_cases h0 : (0 : Fin (N + 1)) ∈ A
      · exact ⟨A, f, g, h0, hAcne, hf, hg, hfg⟩
      · refine ⟨Aᶜ, g, f, Finset.mem_compl.mpr h0, ?_, hg, ?_, fun v => ?_⟩
        · simpa only [compl_compl] using hAne
        · simpa only [compl_compl] using hf
        · rw [hfg v, mul_comm]
    choose A f g h0A hAcne hf hg hfg using hP0
    let S₀ : Finset (Fin k) := Finset.univ.filter fun r => A r = {0}
    let S₁ : Finset (Fin k) := Finset.univ.filter fun r => A r ≠ {0}
    let Φ : (V → F) →ₗ[F] (S₀ → F) :=
      { toFun := fun x r => ∑ u : V, x u * f r.1 (Fin.cons u (fun _ => v₀))
        map_add' := fun x y => by
          ext r
          simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
        map_smul' := fun c x => by
          ext r
          simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum, mul_assoc] }
    let V₀ : Submodule F (V → F) := LinearMap.ker Φ
    let D : Matrix V V F := Matrix.of fun v u => T (Fin.cons u (fun _ => v))
    have hD_fit : IsFittingMatrix G D := by
      refine ⟨?_, ?_⟩
      · intro v
        have heq : Fin.cons v (fun _ : Fin N => v) = fun _ => v := by
          ext idx
          refine Fin.cases rfl (fun _ => rfl) idx
        simp only [D, Matrix.of_apply]
        rw [heq]
        exact hT.diag_ne_zero v
      · intro v u hvu hnadj
        apply hT.nonclique_zero (Fin.cons u (fun _ => v))
        intro hclq
        have h0 : u ∈ Set.range (Fin.cons u (fun _ : Fin N => v)) := ⟨0, rfl⟩
        have h1 : v ∈ Set.range (Fin.cons u (fun _ : Fin N => v)) := ⟨1, rfl⟩
        exact hnadj (hclq h1 h0 hvu)
    let U : Finset V := Finset.univ.filter fun v : V => ∀ x ∈ V₀, D.mulVec x v = 0
    let M₁ : Matrix U U F := D.submatrix Subtype.val Subtype.val
    have hM₁_fit : IsFittingMatrix (G.induce U) M₁ :=
      { diag_ne_zero := fun v => hD_fit.diag_ne_zero v.1
        nonadj_zero := fun u v huv hnadj =>
          hD_fit.nonadj_zero u.1 v.1 (Subtype.val_injective.ne huv) hnadj }
    have hM₁_rank : M₁.rank ≤ S₀.card := by
      have hker_le : V₀ ≤ LinearMap.ker (D.submatrix (Subtype.val : U → V) id).mulVecLin := by
        intro x hx
        rw [LinearMap.mem_ker]
        ext v
        exact (Finset.mem_filter.mp v.2).2 x hx
      exact (rank_submatrix_le_codom_of_ker D U Φ hker_le).trans_eq (Fintype.card_coe S₀)
    let Uc : Finset V := Finset.univ.filter fun v : V => v ∉ U
    have hUc_proper : ∀ v ∈ Uc,
        LinearMap.ker
          ({ toFun := fun x : V₀ => D.mulVec x.1 v
             map_add' := fun x y => by simp [Matrix.mulVec_add]
             map_smul' := fun c x => by simp [Matrix.mulVec_smul] } : V₀ →ₗ[F] F) ≠ ⊤ := by
      intro v hv htop
      apply (Finset.mem_filter.mp hv).2
      rw [Finset.mem_filter]
      refine ⟨Finset.mem_univ v, fun x hx => ?_⟩
      have hmem : (⟨x, hx⟩ : V₀) ∈ (⊤ : Submodule F V₀) := Submodule.mem_top
      rw [← htop, LinearMap.mem_ker] at hmem
      exact hmem
    obtain ⟨⟨x₀, hx₀_mem⟩, hx₀_ne⟩ :=
      exists_notMem_finset_submodules Uc (fun v : V => LinearMap.ker
        ({ toFun := fun x : V₀ => D.mulVec x.1 v
           map_add' := fun x y => by simp [Matrix.mulVec_add]
           map_smul' := fun c x => by simp [Matrix.mulVec_smul] } : V₀ →ₗ[F] F))
        (fun v hv => by simpa using hUc_proper v hv)
    let Vc := {v : V // v ∉ U}
    let T' : (Fin N → Vc) → F := fun w => ∑ u : V, x₀ u * T (Fin.cons u (fun i => (w i).1))
    have hT'_clique : IsCliqueTensor (G.induce {v : V | v ∉ U}) N T' := by
      refine ⟨?_, ?_⟩
      · intro v
        have hvUc : v.1 ∈ Uc := Finset.mem_filter.mpr ⟨Finset.mem_univ v.1, v.2⟩
        have hne := hx₀_ne v.1 hvUc
        rw [LinearMap.mem_ker] at hne
        simpa [T', D, Matrix.mulVec, dotProduct, mul_comm] using hne
      · intro w hnot
        apply Finset.sum_eq_zero
        intro u _
        have hnotG : ¬ G.IsClique (Set.range (Fin.cons u (fun i => (w i).1))) := by
          intro hclq
          apply hnot
          rintro _ ⟨i, rfl⟩ _ ⟨j, rfl⟩ hij
          exact hclq ⟨i.succ, rfl⟩ ⟨j.succ, rfl⟩ (Subtype.val_injective.ne hij)
        rw [hT.nonclique_zero _ hnotG, mul_zero]
    have hdisj : Disjoint S₀ S₁ := by
      rw [Finset.disjoint_left]
      intro r hr0 hr1
      exact (Finset.mem_filter.mp hr1).2 (Finset.mem_filter.mp hr0).2
    have hunion : S₀ ∪ S₁ = Finset.univ := by
      ext r
      simp only [S₀, S₁, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
      exact iff_true_intro (em (A r = {0}))
    have hS₁_card : S₁.card = k - S₀.card := by
      have hadd := Finset.card_union_of_disjoint hdisj
      rw [hunion, Finset.card_univ, Fintype.card_fin] at hadd
      omega
    have hT'_pr : HasPartitionRankLe N T' (k - S₀.card) := by
      rw [← hS₁_card]
      exact contracted_partitionRank_le v₀ x₀ U P A f g h0A hAcne hf hg hfg T hsum S₀ S₁
        (fun r hr => (Finset.mem_filter.mp hr).2)
        (fun r hr => (Finset.mem_filter.mp hr).2)
        hdisj hunion
        (fun r hr => congrFun (LinearMap.mem_ker.mp hx₀_mem) ⟨r, hr⟩)
    obtain ⟨M₂, hM₂_fit, hM₂_rank⟩ := ih hT'_clique hT'_pr
    have hS₀_le : S₀.card ≤ k :=
      (Finset.card_le_univ S₀).trans_eq (Fintype.card_fin k)
    exact fitting_block_diag U hM₁_fit hM₂_fit hS₀_le hM₁_rank hM₂_rank

/-- Universal collapse of partition rank to Haemers minrank over any infinite field `F`
for every tensor order `m ≥ 2`. -/
theorem cliqueTensor_partitionRank_le_minrank_infinite.{u, v} (m : ℕ) :
    ∀ {V : Type u} {F : Type v} [Fintype V] [Field F] [Infinite F]
      {G : SimpleGraph V} {T : (Fin (m + 2) → V) → F} {k : ℕ},
      IsCliqueTensor G (m + 2) T → HasPartitionRankLe (m + 2) T k →
        ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k := by
  induction m with
  | zero =>
      intro V F _ _ _ G T k hT hk
      exact cliqueTensor_two_to_fitting hT hk
  | succ m ih =>
      intro V F _ _ _ G T k hT hk
      exact cliqueTensor_inductive_step (fun hT' hk' => ih hT' hk') hT hk

/-! ## 4. Arbitrary-Field Base Change to `AlgebraicClosure F` & `C₇` Specializations -/

private theorem infinite_of_isAlgClosed (K : Type*) [Field K] [IsAlgClosed K] : Infinite K := by
  classical
  refine Infinite.of_not_fintype fun _ => ?_
  let p : Polynomial K := (∏ a : K, (Polynomial.X - Polynomial.C a)) + 1
  have hdeg : 0 < p.degree := by
    have hprod_natDeg : (∏ a : K, (Polynomial.X - Polynomial.C a)).natDegree = Fintype.card K := by
      rw [Polynomial.natDegree_prod _ _ fun a _ => Polynomial.X_sub_C_ne_zero a]
      simp
    have hcard_pos : 0 < Fintype.card K := Fintype.card_pos
    have hnatDeg : p.natDegree = Fintype.card K := by
      dsimp only [p]
      rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt]
      · exact hprod_natDeg
      · rw [Polynomial.natDegree_one, hprod_natDeg]
        exact hcard_pos
    exact Polynomial.natDegree_pos_iff_degree_pos.mp (by omega)
  obtain ⟨r, hr⟩ := IsAlgClosed.exists_root p (ne_of_gt hdeg)
  have heval : (∏ a : K, (r - a)) + 1 = 0 := by
    simpa [p, Polynomial.IsRoot, Polynomial.eval_add, Polynomial.eval_prod, Polynomial.eval_sub,
      Polynomial.eval_X, Polynomial.eval_C, Polynomial.eval_one] using hr
  have hprod0 : ∏ a : K, (r - a) = 0 :=
    Finset.prod_eq_zero (Finset.mem_univ r) (sub_self r)
  rw [hprod0, zero_add] at heval
  exact one_ne_zero heval

private lemma isCliqueTensor_map {V F K : Type*} [Field F] [Field K]
    (φ : F →+* K) {G : SimpleGraph V} {m : ℕ} {T : (Fin m → V) → F}
    (hT : IsCliqueTensor G m T) :
    IsCliqueTensor G m (fun v => φ (T v)) where
  diag_ne_zero := fun u => by
    rw [ne_eq, map_eq_zero φ]
    exact hT.diag_ne_zero u
  nonclique_zero := fun v hv => by
    rw [hT.nonclique_zero v hv, map_zero]

private lemma dependsOnlyOn_map {V F K : Type*} {m : ℕ} (φ : F → K)
    {S : Finset (Fin m)} {f : (Fin m → V) → F} (hf : DependsOnlyOn S f) :
    DependsOnlyOn S (fun v => φ (f v)) := fun x y hxy =>
  congrArg φ (hf x y hxy)

private lemma hasPartitionRankLe_map {V F K : Type*} [Semiring F] [Semiring K]
    (φ : F →+* K) {m : ℕ} {T : (Fin m → V) → F} {k : ℕ}
    (hT : HasPartitionRankLe m T k) :
    HasPartitionRankLe m (fun v => φ (T v)) k := by
  rcases hT with ⟨P, hP, hsum⟩
  refine ⟨fun r v => φ (P r v), fun r => ?_, fun v => by dsimp only; rw [hsum v, map_sum]⟩
  rcases hP r with ⟨A, f, g, hAne, hAcne, hf, hg, hfg⟩
  exact ⟨A, fun v => φ (f v), fun v => φ (g v), hAne, hAcne,
    dependsOnlyOn_map φ hf, dependsOnlyOn_map φ hg, fun v => by dsimp only; rw [hfg v, map_mul]⟩

/-- Universal base-change collapse over any field `F` (finite or infinite) via `AlgebraicClosure F`:
every clique tensor of order `m ≥ 2` with partition rank `≤ k` induces a fitting matrix of `G`
over `AlgebraicClosure F` of rank `≤ k`. -/
theorem cliqueTensor_partitionRank_ge_minrank_algClosure
    {V F : Type*} [Fintype V] [Field F] {G : SimpleGraph V}
    {m : ℕ} (hm : 2 ≤ m) {T : (Fin m → V) → F}
    (hT : IsCliqueTensor G m T) {k : ℕ} (hk : HasPartitionRankLe m T k) :
    ∃ M : Matrix V V (AlgebraicClosure F), IsFittingMatrix G M ∧ M.rank ≤ k := by
  obtain ⟨m', rfl⟩ : ∃ m', m = m' + 2 := ⟨m - 2, by omega⟩
  haveI : Infinite (AlgebraicClosure F) := infinite_of_isAlgClosed (AlgebraicClosure F)
  let φ := algebraMap F (AlgebraicClosure F)
  exact cliqueTensor_partitionRank_le_minrank_infinite m'
    (isCliqueTensor_map φ hT) (hasPartitionRankLe_map φ hk)

/-- Slice-rank collapse corollary over any field `F` via `AlgebraicClosure F`. -/
theorem cliqueTensor_sliceRank_ge_minrank_algClosure
    {V F : Type*} [Fintype V] [Field F] {G : SimpleGraph V}
    {m : ℕ} (hm : 2 ≤ m) {T : (Fin m → V) → F}
    (hT : IsCliqueTensor G m T) {k : ℕ} (hk : HasSliceRankLe m T k) :
    ∃ M : Matrix V V (AlgebraicClosure F), IsFittingMatrix G M ∧ M.rank ≤ k :=
  cliqueTensor_partitionRank_ge_minrank_algClosure hm hT (hk.hasPartitionRankLe hm)

/-- Universal `C₇` obstruction: every clique tensor of `C₇` of any order `m ≥ 2` over any field `F`
has partition rank (and slice rank) at least `4`. -/
theorem c7_cliqueTensor_partitionRank_ge_four
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 7) → F} (hT : IsCliqueTensor (SimpleGraph.cycleGraph 7) m T)
    {k : ℕ} (hk : HasPartitionRankLe m T k) :
    4 ≤ k := by
  obtain ⟨M, hM_fit, hM_rank⟩ := cliqueTensor_partitionRank_ge_minrank_algClosure hm hT hk
  exact (haemers_minrank_c7_ge_four M hM_fit).trans hM_rank

/-- Universal `C₇` slice-rank obstruction: every clique tensor of `C₇` of order `m ≥ 2`
over any field `F` has slice rank at least `4`. -/
theorem c7_cliqueTensor_sliceRank_ge_four
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 7) → F} (hT : IsCliqueTensor (SimpleGraph.cycleGraph 7) m T)
    {k : ℕ} (hk : HasSliceRankLe m T k) :
    4 ≤ k :=
  c7_cliqueTensor_partitionRank_ge_four hm hT (hk.hasPartitionRankLe hm)

/-- Universal `C₇^⊠2` obstruction: every clique tensor of `strongPowPi (cycleGraph 7) 2`
of any order `m ≥ 2` over any field `F` has partition rank at least `12`. -/
theorem c7_pow2_cliqueTensor_partitionRank_ge_twelve
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 2 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 2) m T)
    {k : ℕ} (hk : HasPartitionRankLe m T k) :
    12 ≤ k := by
  obtain ⟨M, hM_fit, hM_rank⟩ := cliqueTensor_partitionRank_ge_minrank_algClosure hm hT hk
  exact (haemers_minrank_c7_pow2_ge_twelve M hM_fit).trans hM_rank

/-- Universal `C₇^⊠2` slice-rank obstruction (`≥ 12` over every field `F` and every `m ≥ 2`). -/
theorem c7_pow2_cliqueTensor_sliceRank_ge_twelve
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 2 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 2) m T)
    {k : ℕ} (hk : HasSliceRankLe m T k) :
    12 ≤ k :=
  c7_pow2_cliqueTensor_partitionRank_ge_twelve hm hT (hk.hasPartitionRankLe hm)

/-- Universal `C₇^⊠3` obstruction: every clique tensor of `strongPowPi (cycleGraph 7) 3`
of any order `m ≥ 2` over any field `F` has partition rank at least `35`. -/
theorem c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 3 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 3) m T)
    {k : ℕ} (hk : HasPartitionRankLe m T k) :
    35 ≤ k := by
  obtain ⟨M, hM_fit, hM_rank⟩ := cliqueTensor_partitionRank_ge_minrank_algClosure hm hT hk
  exact (haemers_minrank_c7_pow3_ge_thirtyfive M hM_fit).trans hM_rank

/-- Universal `C₇^⊠3` slice-rank obstruction (`≥ 35` over every field `F` and every `m ≥ 2`). -/
theorem c7_pow3_cliqueTensor_sliceRank_ge_thirtyfive
    {F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    {T : (Fin m → Fin 3 → Fin 7) → F}
    (hT : IsCliqueTensor (strongPowPi (SimpleGraph.cycleGraph 7) 3) m T)
    {k : ℕ} (hk : HasSliceRankLe m T k) :
    35 ≤ k :=
  c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive hm hT (hk.hasPartitionRankLe hm)

end ShannonC7
