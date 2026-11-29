import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.AlphaC7Cube
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Two-Cycle Slice-Potential Barrier Lemma (`ShannonC7/SlicePotentialBarrier.lean`)

Formalizes the 1D unanchored slice-potential barrier for strong products `C_p ⊠ G` and `C_7 ⊠ G`:

1. **`SliceCompat G S S'`**: compatibility of consecutive slice independent sets (`Disjoint S S'`
   and `G.IsIndepSet ((S : Set α) ∪ (S' : Set α))`) with basic structural lemmas.
2. **Strong-product bridges**: equivalence between `SliceCompat` and two-slice independence in
   `SimpleGraph.cycleGraph n ⊠ G` and `C7 ⊠ G`, plus extraction from any independent set of the
   strong product.
3. **Telescoping soundness**: any period-`n` (or `ZMod 7`) potential `V` with step cost `≤ μ` on
   compatible pairs bounds `α(cycleGraph n ⊠ G) ≤ n * μ` (resp. `α(C7 ⊠ G) ≤ 7 * μ`).
4. **General 2-cycle barrier**: summing over the alternating 2-cycle `(S*, ∅)` and `(∅, S*)`
   forces `α(G) ≤ 2 * μ` and `(p / 2) * α(G) ≤ p * μ` for every period `p ≥ 1` (plus `Fin 7`,
   `ZMod 7`, and subtype variants).
5. **Exact tightness (`halfCardPotential`)**: `V _ S := S.card / 2` attains `μ = α(G) / 2` for
   every finite graph `G` and period `p ≥ 1`.
6. **Certified `C_7`, `C_7^⊠2`, `C_7^⊠3` instantiations**: yields the exact `21/2` (`10.5`),
   `35`, and `231/2` (`115.5`) period-7 barriers.

This module is a strict leaf module importing only cached upstream files (`Defs`, `CycleC7`,
`SmallPowers`, `AlphaC7Cube`) so it never touches or invalidates `AlphaC7Quad.olean`.
-/

namespace ShannonC7

open scoped BigOperators

/-! ## Section 1: Slice Compatibility (`SliceCompat`) -/

/-- Two finite vertex subsets `S, S'` are slice-compatible in `G` iff they are disjoint and their
union is an independent set in `G`. This is the exact condition for `{i} × S ∪ {i + 1} × S'` to
be independent in `C_n ⊠ G`. -/
def SliceCompat {α : Type*} (G : SimpleGraph α) (S S' : Finset α) : Prop :=
  Disjoint S S' ∧ G.IsIndepSet ((S : Set α) ∪ (S' : Set α))

theorem SliceCompat.left_isIndepSet {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : G.IsIndepSet (S : Set α) :=
  fun _ hu _ hv huv hadj => h.2 (Set.mem_union_left _ hu) (Set.mem_union_left _ hv) huv hadj

theorem SliceCompat.right_isIndepSet {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : G.IsIndepSet (S' : Set α) :=
  fun _ hu _ hv huv hadj => h.2 (Set.mem_union_right _ hu) (Set.mem_union_right _ hv) huv hadj

theorem sliceCompat_iff_union_finset {α : Type*} [DecidableEq α] (G : SimpleGraph α)
    (S S' : Finset α) :
    SliceCompat G S S' ↔ Disjoint S S' ∧ G.IsIndepSet ((S ∪ S' : Finset α) : Set α) := by
  simp [SliceCompat, Finset.coe_union]

theorem sliceCompat_symm {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : SliceCompat G S' S :=
  ⟨h.1.symm, by simpa [Set.union_comm] using h.2⟩

theorem sliceCompat_empty_right {α : Type*} {G : SimpleGraph α} {S : Finset α}
    (hS : G.IsIndepSet (S : Set α)) : SliceCompat G S ∅ :=
  ⟨Finset.disjoint_empty_right S, by simpa using hS⟩

theorem sliceCompat_empty_left {α : Type*} {G : SimpleGraph α} {S : Finset α}
    (hS : G.IsIndepSet (S : Set α)) : SliceCompat G ∅ S :=
  ⟨Finset.disjoint_empty_left S, by simpa using hS⟩

theorem SliceCompat.card_add_le_indepNum {α : Type*} [Fintype α] {G : SimpleGraph α}
    {S S' : Finset α} (h : SliceCompat G S S') :
    S.card + S'.card ≤ G.indepNum := by
  classical
  rw [← Finset.card_union_of_disjoint h.1]
  have hind : G.IsIndepSet ((S ∪ S' : Finset α) : Set α) := by
    simpa [Finset.coe_union] using h.2
  exact hind.card_le_indepNum

/-! ## Section 2: Strong-Product Bridges (`cycleGraph n ⊠ G` and `C7 ⊠ G`) -/

private lemma cycleGraph_adj_add_one {n : ℕ} [NeZero n] (hn : 2 ≤ n) (i : Fin n) :
    (SimpleGraph.cycleGraph n).Adj i (i + 1) := by
  rw [SimpleGraph.cycleGraph_adj']
  refine Or.inr ?_
  have h1 : (i + 1) - i = (1 : Fin n) := add_sub_cancel_left i 1
  rw [h1]
  change 1 % n = 1
  exact Nat.mod_eq_of_lt (by omega)

theorem sliceCompat_of_cycleGraph_strongProd_isIndepSet {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [DecidableEq α] {G : SimpleGraph α} {T : Finset (Fin n × α)}
    (hT : (SimpleGraph.cycleGraph n ⊠ G).IsIndepSet (T : Set (Fin n × α))) (i : Fin n) :
    let slice : Fin n → Finset α := fun j => (T.filter fun p => p.1 = j).image Prod.snd
    SliceCompat G (slice i) (slice (i + 1)) := by
  dsimp only
  have mem_slice : ∀ (j : Fin n) (w : α),
      w ∈ (T.filter fun p => p.1 = j).image Prod.snd ↔ (j, w) ∈ T := by
    intro j w
    simp only [Finset.mem_image, Finset.mem_filter, Prod.exists]
    constructor
    · rintro ⟨a, b, ⟨hab, rfl⟩, rfl⟩
      exact hab
    · intro h
      exact ⟨j, w, ⟨h, rfl⟩, rfl⟩
  have hadj : (SimpleGraph.cycleGraph n).Adj i (i + 1) := cycleGraph_adj_add_one hn i
  have hne : i ≠ i + 1 := hadj.ne
  refine ⟨?_, ?_⟩
  · rw [Finset.disjoint_left]
    intro w hw1 hw2
    have h1 : (i, w) ∈ T := (mem_slice i w).mp hw1
    have h2 : (i + 1, w) ∈ T := (mem_slice (i + 1) w).mp hw2
    have hpair_ne : (i, w) ≠ (i + 1, w) := fun h => hne (congrArg Prod.fst h)
    exact hT h1 h2 hpair_ne ⟨hpair_ne, Or.inr hadj, Or.inl rfl⟩
  · intro u hu v hv huv hGadj
    simp only [Set.mem_union, Finset.mem_coe] at hu hv
    have hu' : ∃ a : Fin n, (a = i ∨ a = i + 1) ∧ (a, u) ∈ T := by
      rcases hu with hu | hu
      · exact ⟨i, Or.inl rfl, (mem_slice i u).mp hu⟩
      · exact ⟨i + 1, Or.inr rfl, (mem_slice (i + 1) u).mp hu⟩
    have hv' : ∃ b : Fin n, (b = i ∨ b = i + 1) ∧ (b, v) ∈ T := by
      rcases hv with hv | hv
      · exact ⟨i, Or.inl rfl, (mem_slice i v).mp hv⟩
      · exact ⟨i + 1, Or.inr rfl, (mem_slice (i + 1) v).mp hv⟩
    rcases hu' with ⟨a, ha, hau⟩
    rcases hv' with ⟨b, hb, hbv⟩
    have hab : a = b ∨ (SimpleGraph.cycleGraph n).Adj a b := by
      rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
      · exact Or.inl rfl
      · exact Or.inr hadj
      · exact Or.inr hadj.symm
      · exact Or.inl rfl
    have hpair_ne : (a, u) ≠ (b, v) := fun h => huv (congrArg Prod.snd h)
    exact hT hau hbv hpair_ne ⟨hpair_ne, hab, Or.inr hGadj⟩

theorem sliceCompat_iff_cycleGraph_twoSlice_isIndepSet {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [DecidableEq α] (G : SimpleGraph α) (i : Fin n) (S S' : Finset α) :
    SliceCompat G S S' ↔
      (SimpleGraph.cycleGraph n ⊠ G).IsIndepSet
        ((((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
          Finset (Fin n × α)) : Set (Fin n × α))) := by
  have hadj : (SimpleGraph.cycleGraph n).Adj i (i + 1) := cycleGraph_adj_add_one hn i
  have hne : i ≠ i + 1 := hadj.ne
  constructor
  · intro h
    rintro ⟨a, u⟩ hau ⟨b, v⟩ hbv hpair ⟨_, _, huv⟩
    simp only [Finset.mem_coe, Finset.mem_union, Finset.mem_product, Finset.mem_singleton]
      at hau hbv
    rcases huv with rfl | hGadj
    · have ha_ne_b : a ≠ b := fun heq => hpair (Prod.ext heq rfl)
      rcases hau with ⟨rfl, huS⟩ | ⟨rfl, huS'⟩ <;>
        rcases hbv with ⟨rfl, hvS⟩ | ⟨rfl, hvS'⟩
      · exact ha_ne_b rfl
      · exact (Finset.disjoint_left.mp h.1) huS hvS'
      · exact (Finset.disjoint_left.mp h.1) hvS huS'
      · exact ha_ne_b rfl
    · have hu : u ∈ (S : Set α) ∪ (S' : Set α) := by
        rcases hau with ⟨_, huS⟩ | ⟨_, huS'⟩
        · exact Set.mem_union_left _ huS
        · exact Set.mem_union_right _ huS'
      have hv : v ∈ (S : Set α) ∪ (S' : Set α) := by
        rcases hbv with ⟨_, hvS⟩ | ⟨_, hvS'⟩
        · exact Set.mem_union_left _ hvS
        · exact Set.mem_union_right _ hvS'
      exact h.2 hu hv hGadj.ne hGadj
  · intro hT
    refine ⟨?_, ?_⟩
    · rw [Finset.disjoint_left]
      intro w hwS hwS'
      have h1 : (i, w) ∈
          ((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
            Finset (Fin n × α)) := by
        simp [hwS]
      have h2 : (i + 1, w) ∈
          ((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
            Finset (Fin n × α)) := by
        simp [hwS']
      have hpair_ne : (i, w) ≠ (i + 1, w) := fun h => hne (congrArg Prod.fst h)
      exact hT h1 h2 hpair_ne ⟨hpair_ne, Or.inr hadj, Or.inl rfl⟩
    · intro u hu v hv huv hGadj
      simp only [Set.mem_union, Finset.mem_coe] at hu hv
      have hu' : ∃ a : Fin n, (a = i ∨ a = i + 1) ∧
          (a, u) ∈ ((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
            Finset (Fin n × α)) := by
        rcases hu with huS | huS'
        · refine ⟨i, Or.inl rfl, ?_⟩
          simp [huS]
        · refine ⟨i + 1, Or.inr rfl, ?_⟩
          simp [huS']
      have hv' : ∃ b : Fin n, (b = i ∨ b = i + 1) ∧
          (b, v) ∈ ((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
            Finset (Fin n × α)) := by
        rcases hv with hvS | hvS'
        · refine ⟨i, Or.inl rfl, ?_⟩
          simp [hvS]
        · refine ⟨i + 1, Or.inr rfl, ?_⟩
          simp [hvS']
      rcases hu' with ⟨a, ha, hau⟩
      rcases hv' with ⟨b, hb, hbv⟩
      have hab : a = b ∨ (SimpleGraph.cycleGraph n).Adj a b := by
        rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr hadj
        · exact Or.inr hadj.symm
        · exact Or.inl rfl
      have hpair_ne : (a, u) ≠ (b, v) := fun h => huv (congrArg Prod.snd h)
      exact hT hau hbv hpair_ne ⟨hpair_ne, hab, Or.inr hGadj⟩

theorem sliceCompat_iff_c7_twoSlice_isIndepSet {α : Type*} [DecidableEq α]
    (G : SimpleGraph α) (i : ZMod 7) (S S' : Finset α) :
    SliceCompat G S S' ↔
      (C7 ⊠ G).IsIndepSet
        ((((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
          Finset (ZMod 7 × α)) : Set (ZMod 7 × α))) := by
  have hadj : C7.Adj i (i + 1) := c7_adj_add_one i
  have hne : i ≠ i + 1 := hadj.ne
  constructor
  · intro h
    rintro ⟨a, u⟩ hau ⟨b, v⟩ hbv hpair ⟨_, _, huv⟩
    simp only [Finset.mem_coe, Finset.mem_union, Finset.mem_product, Finset.mem_singleton]
      at hau hbv
    rcases huv with rfl | hGadj
    · have ha_ne_b : a ≠ b := fun heq => hpair (Prod.ext heq rfl)
      rcases hau with ⟨rfl, huS⟩ | ⟨rfl, huS'⟩ <;>
        rcases hbv with ⟨rfl, hvS⟩ | ⟨rfl, hvS'⟩
      · exact ha_ne_b rfl
      · exact (Finset.disjoint_left.mp h.1) huS hvS'
      · exact (Finset.disjoint_left.mp h.1) hvS huS'
      · exact ha_ne_b rfl
    · have hu : u ∈ (S : Set α) ∪ (S' : Set α) := by
        rcases hau with ⟨_, huS⟩ | ⟨_, huS'⟩
        · exact Set.mem_union_left _ huS
        · exact Set.mem_union_right _ huS'
      have hv : v ∈ (S : Set α) ∪ (S' : Set α) := by
        rcases hbv with ⟨_, hvS⟩ | ⟨_, hvS'⟩
        · exact Set.mem_union_left _ hvS
        · exact Set.mem_union_right _ hvS'
      exact h.2 hu hv hGadj.ne hGadj
  · intro hT
    refine ⟨?_, ?_⟩
    · rw [Finset.disjoint_left]
      intro w hwS hwS'
      have h1 : (i, w) ∈
          ((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
            Finset (ZMod 7 × α)) := by
        simp [hwS]
      have h2 : (i + 1, w) ∈
          ((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
            Finset (ZMod 7 × α)) := by
        simp [hwS']
      have hpair_ne : (i, w) ≠ (i + 1, w) := fun h => hne (congrArg Prod.fst h)
      exact hT h1 h2 hpair_ne ⟨hpair_ne, Or.inr hadj, Or.inl rfl⟩
    · intro u hu v hv huv hGadj
      simp only [Set.mem_union, Finset.mem_coe] at hu hv
      have hu' : ∃ a : ZMod 7, (a = i ∨ a = i + 1) ∧
          (a, u) ∈ ((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
            Finset (ZMod 7 × α)) := by
        rcases hu with huS | huS'
        · refine ⟨i, Or.inl rfl, ?_⟩
          simp [huS]
        · refine ⟨i + 1, Or.inr rfl, ?_⟩
          simp [huS']
      have hv' : ∃ b : ZMod 7, (b = i ∨ b = i + 1) ∧
          (b, v) ∈ ((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
            Finset (ZMod 7 × α)) := by
        rcases hv with hvS | hvS'
        · refine ⟨i, Or.inl rfl, ?_⟩
          simp [hvS]
        · refine ⟨i + 1, Or.inr rfl, ?_⟩
          simp [hvS']
      rcases hu' with ⟨a, ha, hau⟩
      rcases hv' with ⟨b, hb, hbv⟩
      have hab : a = b ∨ C7.Adj a b := by
        rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr hadj
        · exact Or.inr hadj.symm
        · exact Or.inl rfl
      have hpair_ne : (a, u) ≠ (b, v) := fun h => huv (congrArg Prod.snd h)
      exact hT hau hbv hpair_ne ⟨hpair_ne, hab, Or.inr hGadj⟩

/-! ## Section 3: Telescoping Soundness -/

theorem cycleGraph_strongProd_indepNum_le_of_slicePotential {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [Fintype α] {G : SimpleGraph α}
    (V : Fin n → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin n) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((SimpleGraph.cycleGraph n ⊠ G).indepNum : ℝ) ≤ (n : ℝ) * μ := by
  classical
  obtain ⟨T, hT_indep, hT_card⟩ := (SimpleGraph.cycleGraph n ⊠ G).exists_isNIndepSet_indepNum
  rw [← hT_card]
  let slice : Fin n → Finset α := fun j => (T.filter fun p => p.1 = j).image Prod.snd
  have card_slice : ∀ j : Fin n, (slice j).card = (T.filter fun p => p.1 = j).card := by
    intro j
    apply Finset.card_image_of_injOn
    rintro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
    simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
    exact Prod.ext (h₁.2.trans h₂.2.symm) hb
  have hsum_card : ∑ j : Fin n, (slice j).card = T.card := by
    simp_rw [card_slice]
    exact (Finset.card_eq_sum_card_fiberwise (f := Prod.fst) (s := T) (t := Finset.univ)
      (fun _ _ => Finset.mem_univ _)).symm
  have hsum_real : ∑ j : Fin n, ((slice j).card : ℝ) = (T.card : ℝ) := by
    exact_mod_cast hsum_card
  have hstep : ∀ j : Fin n,
      ((slice j).card : ℝ) + V (j + 1) (slice (j + 1)) - V j (slice j) ≤ μ :=
    fun j => hV j (slice j) (slice (j + 1))
      (sliceCompat_of_cycleGraph_strongProd_isIndepSet hn hT_indep j)
  have hsum_le :
      ∑ j : Fin n, (((slice j).card : ℝ) + V (j + 1) (slice (j + 1)) - V j (slice j)) ≤
        ∑ _j : Fin n, μ :=
    Finset.sum_le_sum fun j _ => hstep j
  have hshift :
      ∑ j : Fin n, V (j + 1) (slice (j + 1)) = ∑ j : Fin n, V j (slice j) := by
    simpa only [Equiv.coe_addRight] using
      Equiv.sum_comp (Equiv.addRight (1 : Fin n)) (fun j => V j (slice j))
  have hsum_rhs : (∑ _j : Fin n, μ) = (n : ℝ) * μ := by
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have hsum_lhs :
      ∑ j : Fin n, (((slice j).card : ℝ) + V (j + 1) (slice (j + 1)) - V j (slice j)) =
        (T.card : ℝ) := by
    simp_rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, hshift, hsum_real]
    ring
  linarith

theorem c7_strongProd_indepNum_le_of_slicePotential {α : Type*} [Fintype α] {G : SimpleGraph α}
    (V : ZMod 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : ZMod 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((C7 ⊠ G).indepNum : ℝ) ≤ (7 : ℝ) * μ := by
  classical
  obtain ⟨T, hT_indep, hT_card⟩ := (C7 ⊠ G).exists_isNIndepSet_indepNum
  rw [← hT_card]
  let slice : ZMod 7 → Finset α := fun j => (T.filter fun p => p.1 = j).image Prod.snd
  have mem_slice : ∀ (j : ZMod 7) (w : α), w ∈ slice j ↔ (j, w) ∈ T := by
    intro j w
    simp only [slice, Finset.mem_image, Finset.mem_filter, Prod.exists]
    constructor
    · rintro ⟨a, b, ⟨hab, rfl⟩, rfl⟩
      exact hab
    · intro h
      exact ⟨j, w, ⟨h, rfl⟩, rfl⟩
  have card_slice : ∀ j : ZMod 7, (slice j).card = (T.filter fun p => p.1 = j).card := by
    intro j
    apply Finset.card_image_of_injOn
    rintro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
    simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
    exact Prod.ext (h₁.2.trans h₂.2.symm) hb
  have hsum_card : ∑ j : ZMod 7, (slice j).card = T.card := by
    simp_rw [card_slice]
    exact (Finset.card_eq_sum_card_fiberwise (f := Prod.fst) (s := T) (t := Finset.univ)
      (fun _ _ => Finset.mem_univ _)).symm
  have hsum_real : ∑ j : ZMod 7, ((slice j).card : ℝ) = (T.card : ℝ) := by
    exact_mod_cast hsum_card
  have hcompat : ∀ j : ZMod 7, SliceCompat G (slice j) (slice (j + 1)) := by
    intro j
    have hadj : C7.Adj j (j + 1) := c7_adj_add_one j
    have hne : j ≠ j + 1 := hadj.ne
    refine ⟨?_, ?_⟩
    · rw [Finset.disjoint_left]
      intro w hw1 hw2
      have h1 : (j, w) ∈ T := (mem_slice j w).mp hw1
      have h2 : (j + 1, w) ∈ T := (mem_slice (j + 1) w).mp hw2
      have hpair_ne : (j, w) ≠ (j + 1, w) := fun h => hne (congrArg Prod.fst h)
      exact hT_indep h1 h2 hpair_ne ⟨hpair_ne, Or.inr hadj, Or.inl rfl⟩
    · intro u hu v hv huv hGadj
      simp only [Set.mem_union, Finset.mem_coe] at hu hv
      have hu' : ∃ a : ZMod 7, (a = j ∨ a = j + 1) ∧ (a, u) ∈ T := by
        rcases hu with hu | hu
        · exact ⟨j, Or.inl rfl, (mem_slice j u).mp hu⟩
        · exact ⟨j + 1, Or.inr rfl, (mem_slice (j + 1) u).mp hu⟩
      have hv' : ∃ b : ZMod 7, (b = j ∨ b = j + 1) ∧ (b, v) ∈ T := by
        rcases hv with hv | hv
        · exact ⟨j, Or.inl rfl, (mem_slice j v).mp hv⟩
        · exact ⟨j + 1, Or.inr rfl, (mem_slice (j + 1) v).mp hv⟩
      rcases hu' with ⟨a, ha, hau⟩
      rcases hv' with ⟨b, hb, hbv⟩
      have hab : a = b ∨ C7.Adj a b := by
        rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr hadj
        · exact Or.inr hadj.symm
        · exact Or.inl rfl
      have hpair_ne : (a, u) ≠ (b, v) := fun h => huv (congrArg Prod.snd h)
      exact hT_indep hau hbv hpair_ne ⟨hpair_ne, hab, Or.inr hGadj⟩
  have hsum_le :
      ∑ j : ZMod 7, (((slice j).card : ℝ) + V (j + 1) (slice (j + 1)) - V j (slice j)) ≤
        ∑ _j : ZMod 7, μ :=
    Finset.sum_le_sum fun j _ => hV j (slice j) (slice (j + 1)) (hcompat j)
  have hshift :
      ∑ j : ZMod 7, V (j + 1) (slice (j + 1)) = ∑ j : ZMod 7, V j (slice j) := by
    simpa only [Equiv.coe_addRight] using
      Equiv.sum_comp (Equiv.addRight (1 : ZMod 7)) (fun j => V j (slice j))
  have hsum_rhs : (∑ _j : ZMod 7, μ) = (7 : ℝ) * μ := by
    rw [Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
    norm_num
  have hsum_lhs :
      ∑ j : ZMod 7, (((slice j).card : ℝ) + V (j + 1) (slice (j + 1)) - V j (slice j)) =
        (T.card : ℝ) := by
    simp_rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, hshift, hsum_real]
    ring
  linarith

/-! ## Section 4: General Two-Cycle Slice-Potential Barrier -/

private theorem slicePotential_barrier_aux {ι : Type*} [Fintype ι] [Nonempty ι] [AddCommGroup ι]
    (step : ι) {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : ι → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : ι) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + step) S' - V t S ≤ μ) :
    (G.indepNum : ℝ) ≤ 2 * μ := by
  obtain ⟨S_star, hS_indep, hS_card⟩ := G.exists_isNIndepSet_indepNum
  have h1 : ∀ t : ι, (S_star.card : ℝ) + V (t + step) ∅ - V t S_star ≤ μ :=
    fun t => hV t S_star ∅ (sliceCompat_empty_right hS_indep)
  have h2 : ∀ t : ι, ((∅ : Finset α).card : ℝ) + V (t + step) S_star - V t ∅ ≤ μ :=
    fun t => hV t ∅ S_star (sliceCompat_empty_left hS_indep)
  have hpair : ∀ t : ι,
      (S_star.card : ℝ) + (V (t + step) ∅ - V t ∅) + (V (t + step) S_star - V t S_star) ≤
        2 * μ := by
    intro t
    have ht1 := h1 t
    have ht2 := h2 t
    simp only [Finset.card_empty, Nat.cast_zero, zero_add] at ht2
    linarith
  have hsum_le :
      ∑ t : ι, ((S_star.card : ℝ) + (V (t + step) ∅ - V t ∅) +
          (V (t + step) S_star - V t S_star)) ≤
        ∑ _t : ι, (2 * μ) :=
    Finset.sum_le_sum fun t _ => hpair t
  have hshift_empty : ∑ t : ι, V (t + step) ∅ = ∑ t : ι, V t ∅ := by
    simpa only [Equiv.coe_addRight] using
      Equiv.sum_comp (Equiv.addRight step) (fun t => V t ∅)
  have hshift_star : ∑ t : ι, V (t + step) S_star = ∑ t : ι, V t S_star := by
    simpa only [Equiv.coe_addRight] using
      Equiv.sum_comp (Equiv.addRight step) (fun t => V t S_star)
  have hsum_lhs :
      ∑ t : ι, ((S_star.card : ℝ) + (V (t + step) ∅ - V t ∅) +
          (V (t + step) S_star - V t S_star)) =
        (Fintype.card ι : ℝ) * (S_star.card : ℝ) := by
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
      nsmul_eq_mul, hshift_empty, hshift_star]
    ring
  have hsum_rhs : (∑ _t : ι, (2 * μ)) = (Fintype.card ι : ℝ) * (2 * μ) := by
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  have hmul : (Fintype.card ι : ℝ) * (G.indepNum : ℝ) ≤ (Fintype.card ι : ℝ) * (2 * μ) := by
    rw [← hS_card, ← hsum_lhs, ← hsum_rhs]
    exact hsum_le
  have hcard_pos : (0 : ℝ) < (Fintype.card ι : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  exact le_of_mul_le_mul_left hmul hcard_pos

/-- General 2-cycle barrier (`α(G) ≤ 2 * μ`) for any period `p ≥ 1` (`[NeZero p]`). -/
theorem slicePotential_barrier_two_mul {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (G.indepNum : ℝ) ≤ 2 * μ := by
  letI : Nonempty (Fin p) := ⟨⟨0, Nat.pos_of_ne_zero (NeZero.ne p)⟩⟩
  exact slicePotential_barrier_aux (1 : Fin p) G V μ hV

/-- Period-`p` slice-potential barrier: any periodic 1D slice potential with step bound `μ`
satisfies `(p / 2) * α(G) ≤ p * μ`. -/
theorem slicePotential_barrier {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((p : ℝ) / 2) * (G.indepNum : ℝ) ≤ (p : ℝ) * μ := by
  have h := slicePotential_barrier_two_mul G V μ hV
  have hmul := mul_le_mul_of_nonneg_left h (Nat.cast_nonneg p)
  linarith

/-- Subtype variant of `slicePotential_barrier` for potentials defined only on independent sets. -/
theorem slicePotential_barrier_subtype {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → {S : Finset α // G.IsIndepSet (S : Set α)} → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : {S : Finset α // G.IsIndepSet (S : Set α)}),
      SliceCompat G S.1 S'.1 → (S.1.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((p : ℝ) / 2) * (G.indepNum : ℝ) ≤ (p : ℝ) * μ := by
  classical
  let V' : Fin p → Finset α → ℝ := fun t S =>
    if h : G.IsIndepSet (S : Set α) then V t ⟨S, h⟩ else 0
  refine slicePotential_barrier G V' μ ?_
  intro t S S' hcompat
  have hS : G.IsIndepSet (S : Set α) := hcompat.left_isIndepSet
  have hS' : G.IsIndepSet (S' : Set α) := hcompat.right_isIndepSet
  have hsub := hV t ⟨S, hS⟩ ⟨S', hS'⟩ hcompat
  simpa only [V', dif_pos hS, dif_pos hS'] using hsub

/-- Period-7 slice-potential barrier on `Fin 7`: `(7 / 2) * α(G) ≤ 7 * μ`. -/
theorem c7_slicePotential_barrier {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : Fin 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) * (G.indepNum : ℝ) ≤ (7 : ℝ) * μ := by
  have h := slicePotential_barrier G (p := 7) V μ hV
  norm_num at h
  exact h

/-- Period-7 slice-potential barrier on `ZMod 7`: `(7 / 2) * α(G) ≤ 7 * μ`. -/
theorem c7ZMod_slicePotential_barrier {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : ZMod 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : ZMod 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) * (G.indepNum : ℝ) ≤ (7 : ℝ) * μ := by
  have h := slicePotential_barrier_aux (1 : ZMod 7) G V μ hV
  linarith

/-! ## Section 5: Exact Tightness (`halfCardPotential`) -/

/-- Canonical half-cardinality potential witnessing exact tightness of the 2-cycle barrier. -/
noncomputable def halfCardPotential {α : Type*} (p : ℕ) : Fin p → Finset α → ℝ :=
  fun _ S => (S.card : ℝ) / 2

theorem halfCardPotential_le {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (t : Fin p) (S S' : Finset α) (h : SliceCompat G S S') :
    (S.card : ℝ) + halfCardPotential p (t + 1) S' - halfCardPotential p t S ≤
      (G.indepNum : ℝ) / 2 := by
  unfold halfCardPotential
  have hcard : (S.card : ℝ) + (S'.card : ℝ) ≤ (G.indepNum : ℝ) := by
    exact_mod_cast h.card_add_le_indepNum
  linarith

/-! ## Section 6: Certified `C_7`, `C_7^⊠2`, and `C_7^⊠3` Instantiations -/

/-- Exact independence number `α(cycleGraph 7) = 3` bridged from `alpha_c7_pow1`. -/
theorem cycleGraph7_indepNum_eq_three : (SimpleGraph.cycleGraph 7).indepNum = 3 := by
  let e : SimpleGraph.cycleGraph 7 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 1 :=
    { toEquiv :=
        { toFun := fun v _ => v
          invFun := fun f => f 0
          left_inv := fun _ => rfl
          right_inv := fun f => funext fun i => by rw [Subsingleton.elim i 0] }
      map_rel_iff' := by
        intro a b
        simp only [Equiv.coe_fn_mk, strongPowPi_adj, ne_eq]
        constructor
        · rintro ⟨hne, h⟩
          exact (h 0).resolve_left fun hab => hne (congrArg (fun x _ => x) hab)
        · intro h
          exact ⟨fun hab => h.ne (congr_fun hab 0), fun _ => Or.inr h⟩ }
  rw [iso_indepNum_eq e, alpha_c7_pow1]

/-- Certified `d = 2` (`G = C_7`) 2-cycle barrier: `21 / 2 ≤ 7 * μ` (`10.5`). -/
theorem c7_slicePotential_barrier_d1
    (V : Fin 7 → Finset (Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 7)),
      SliceCompat (SimpleGraph.cycleGraph 7) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (21 / 2 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (SimpleGraph.cycleGraph 7) V μ hV
  rw [cycleGraph7_indepNum_eq_three] at h
  norm_num at h
  exact h

/-- Certified `d = 2` (`G = C_7^⊠1`) 2-cycle barrier: `21 / 2 ≤ 7 * μ` (`10.5`). -/
theorem c7_slicePotential_barrier_pow1
    (V : Fin 7 → Finset (Fin 1 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 1 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 1) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (21 / 2 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (strongPowPi (SimpleGraph.cycleGraph 7) 1) V μ hV
  rw [alpha_c7_pow1] at h
  norm_num at h
  exact h

/-- Certified `d = 3` (`G = C_7^⊠2`) 2-cycle barrier: `35 ≤ 7 * μ`. -/
theorem c7_slicePotential_barrier_pow2
    (V : Fin 7 → Finset (Fin 2 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 2 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 2) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (35 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (strongPowPi (SimpleGraph.cycleGraph 7) 2) V μ hV
  rw [alpha_c7_pow2] at h
  norm_num at h
  exact h

/-- Certified `d = 4` (`G = C_7^⊠3`) 2-cycle barrier: `231 / 2 ≤ 7 * μ` (`115.5`). -/
theorem c7_slicePotential_barrier_pow3
    (V : Fin 7 → Finset (Fin 3 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 3 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 3) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (231 / 2 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (strongPowPi (SimpleGraph.cycleGraph 7) 3) V μ hV
  rw [alpha_c7_pow3] at h
  norm_num at h
  exact h

end ShannonC7
