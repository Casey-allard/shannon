import ShannonC7.SlicePotentialBarrier

/-!
# Unit Tests for `ShannonC7.SlicePotentialBarrier` (`ShannonC7/Tests/SlicePotentialBarrierTests.lean`)

Validates:
1. `ContractChecks`: Verbatim type-signature checks for all 25 public declarations in
   `ShannonC7.SlicePotentialBarrier`.
2. `FunctionalAndEdgeCaseTests`:
   - Edge cases: `⊥ : SimpleGraph Empty` (`0`), `⊥ : SimpleGraph PUnit` (`1`),
     `⊤ : SimpleGraph (Fin 5)` (`1`), and period `p = 1`.
   - Constructive `C7` 2-cycle witness `S* = {0, 2, 4}` (`SliceCompat C7 S* ∅`, `SliceCompat C7 ∅ S*`,
     and two-slice independence in `C7 ⊠ C7`).
   - Exact tightness of `halfCardPotential 7` on `C_7`, `C_7^⊠2`, and `C_7^⊠3` (`21/2`, `35`,
     `231/2`), plus recovery of `((C7 ⊠ C7).indepNum : ℝ) ≤ 21 / 2` via
     `c7_strongProd_indepNum_le_of_slicePotential`.
   - Non-constant periodic potential, time-independent potential, and subtype potential checks.
3. `AxiomChecks`: Explicit `#print axioms` checks for all 25 public declarations in
   `ShannonC7.SlicePotentialBarrier`.
-/

namespace ShannonC7.Tests

open ShannonC7

section ContractChecks

-- Section 1: SliceCompat
example {α : Type*} (G : SimpleGraph α) (S S' : Finset α) : Prop := SliceCompat G S S'

example {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : G.IsIndepSet (S : Set α) :=
  h.left_isIndepSet

example {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : G.IsIndepSet (S' : Set α) :=
  h.right_isIndepSet

example {α : Type*} [DecidableEq α] (G : SimpleGraph α) (S S' : Finset α) :
    SliceCompat G S S' ↔ Disjoint S S' ∧ G.IsIndepSet ((S ∪ S' : Finset α) : Set α) :=
  sliceCompat_iff_union_finset G S S'

example {α : Type*} {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : SliceCompat G S' S :=
  sliceCompat_symm h

example {α : Type*} {G : SimpleGraph α} {S : Finset α}
    (hS : G.IsIndepSet (S : Set α)) : SliceCompat G S ∅ :=
  sliceCompat_empty_right hS

example {α : Type*} {G : SimpleGraph α} {S : Finset α}
    (hS : G.IsIndepSet (S : Set α)) : SliceCompat G ∅ S :=
  sliceCompat_empty_left hS

example {α : Type*} [Fintype α] {G : SimpleGraph α} {S S' : Finset α}
    (h : SliceCompat G S S') : S.card + S'.card ≤ G.indepNum :=
  h.card_add_le_indepNum

-- Section 2: Strong-Product Bridges
example {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [DecidableEq α] {G : SimpleGraph α} {T : Finset (Fin n × α)}
    (hT : (SimpleGraph.cycleGraph n ⊠ G).IsIndepSet (T : Set (Fin n × α))) (i : Fin n) :
    let slice : Fin n → Finset α := fun j => (T.filter fun p => p.1 = j).image Prod.snd
    SliceCompat G (slice i) (slice (i + 1)) :=
  sliceCompat_of_cycleGraph_strongProd_isIndepSet hn hT i

example {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [DecidableEq α] (G : SimpleGraph α) (i : Fin n) (S S' : Finset α) :
    SliceCompat G S S' ↔
      (SimpleGraph.cycleGraph n ⊠ G).IsIndepSet
        ((((({i} : Finset (Fin n)) ×ˢ S) ∪ (({i + 1} : Finset (Fin n)) ×ˢ S') :
          Finset (Fin n × α)) : Set (Fin n × α))) :=
  sliceCompat_iff_cycleGraph_twoSlice_isIndepSet hn G i S S'

example {α : Type*} [DecidableEq α]
    (G : SimpleGraph α) (i : ZMod 7) (S S' : Finset α) :
    SliceCompat G S S' ↔
      (C7 ⊠ G).IsIndepSet
        ((((({i} : Finset (ZMod 7)) ×ˢ S) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ S') :
          Finset (ZMod 7 × α)) : Set (ZMod 7 × α))) :=
  sliceCompat_iff_c7_twoSlice_isIndepSet G i S S'

-- Section 3: Telescoping Soundness
example {n : ℕ} [NeZero n] (hn : 2 ≤ n)
    {α : Type*} [Fintype α] {G : SimpleGraph α}
    (V : Fin n → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin n) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((SimpleGraph.cycleGraph n ⊠ G).indepNum : ℝ) ≤ (n : ℝ) * μ :=
  cycleGraph_strongProd_indepNum_le_of_slicePotential hn V μ hV

example {α : Type*} [Fintype α] {G : SimpleGraph α}
    (V : ZMod 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : ZMod 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((C7 ⊠ G).indepNum : ℝ) ≤ (7 : ℝ) * μ :=
  c7_strongProd_indepNum_le_of_slicePotential V μ hV

-- Section 4: General 2-Cycle Barrier
example {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (G.indepNum : ℝ) ≤ 2 * μ :=
  slicePotential_barrier_two_mul G V μ hV

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((p : ℝ) / 2) * (G.indepNum : ℝ) ≤ (p : ℝ) * μ :=
  slicePotential_barrier G V μ hV

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → {S : Finset α // G.IsIndepSet (S : Set α)} → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : {S : Finset α // G.IsIndepSet (S : Set α)}),
      SliceCompat G S.1 S'.1 → (S.1.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((p : ℝ) / 2) * (G.indepNum : ℝ) ≤ (p : ℝ) * μ :=
  slicePotential_barrier_subtype G V μ hV

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : Fin 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) * (G.indepNum : ℝ) ≤ (7 : ℝ) * μ :=
  c7_slicePotential_barrier G V μ hV

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : ZMod 7 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : ZMod 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) * (G.indepNum : ℝ) ≤ (7 : ℝ) * μ :=
  c7ZMod_slicePotential_barrier G V μ hV

-- Section 5: Exact Tightness
noncomputable example {α : Type*} (p : ℕ) : Fin p → Finset α → ℝ :=
  halfCardPotential p

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (t : Fin p) (S S' : Finset α) (h : SliceCompat G S S') :
    (S.card : ℝ) + halfCardPotential p (t + 1) S' - halfCardPotential p t S ≤
      (G.indepNum : ℝ) / 2 :=
  halfCardPotential_le G t S S' h

-- Section 6: Certified C7, C7^⊠2, C7^⊠3 Instantiations
example : (SimpleGraph.cycleGraph 7).indepNum = 3 :=
  cycleGraph7_indepNum_eq_three

example (V : Fin 7 → Finset (Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 7)),
      SliceCompat (SimpleGraph.cycleGraph 7) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (21 / 2 : ℝ) ≤ (7 : ℝ) * μ :=
  c7_slicePotential_barrier_d1 V μ hV

example (V : Fin 7 → Finset (Fin 1 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 1 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 1) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (21 / 2 : ℝ) ≤ (7 : ℝ) * μ :=
  c7_slicePotential_barrier_pow1 V μ hV

example (V : Fin 7 → Finset (Fin 2 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 2 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 2) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (35 : ℝ) ≤ (7 : ℝ) * μ :=
  c7_slicePotential_barrier_pow2 V μ hV

example (V : Fin 7 → Finset (Fin 3 → Fin 7) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 3 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 3) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (231 / 2 : ℝ) ≤ (7 : ℝ) * μ :=
  c7_slicePotential_barrier_pow3 V μ hV

end ContractChecks

section FunctionalAndEdgeCaseTests

private lemma empty_bot_indepNum : (⊥ : SimpleGraph Empty).indepNum = 0 :=
  Nat.eq_zero_of_le_zero (by simpa using indepNum_le_card (⊥ : SimpleGraph Empty))

private lemma punit_bot_indepNum : (⊥ : SimpleGraph PUnit).indepNum = 1 := by
  have hle : (⊥ : SimpleGraph PUnit).indepNum ≤ 1 := by
    simpa using indepNum_le_card (⊥ : SimpleGraph PUnit)
  have hge : 1 ≤ (⊥ : SimpleGraph PUnit).indepNum := by
    have hind : (⊥ : SimpleGraph PUnit).IsIndepSet (({PUnit.unit} : Finset PUnit) : Set PUnit) := by
      intro x _ y _ hne _
      exact hne (Subsingleton.elim x y)
    simpa using hind.card_le_indepNum
  omega

private lemma top_fin5_indepNum : (⊤ : SimpleGraph (Fin 5)).indepNum = 1 := by
  have hle : (⊤ : SimpleGraph (Fin 5)).indepNum ≤ 1 := by
    obtain ⟨S, hS_indep, hS_card⟩ := (⊤ : SimpleGraph (Fin 5)).exists_isNIndepSet_indepNum
    rw [← hS_card]
    refine Finset.card_le_one.mpr fun a ha b hb => ?_
    by_contra hab
    exact hS_indep ha hb hab (by simp [hab])
  have hge : 1 ≤ (⊤ : SimpleGraph (Fin 5)).indepNum := by
    have hind : (⊤ : SimpleGraph (Fin 5)).IsIndepSet
        (({(0 : Fin 5)} : Finset (Fin 5)) : Set (Fin 5)) := by
      intro x hx y hy hne _
      simp only [Finset.coe_singleton, Set.mem_singleton_iff] at hx hy
      subst hx; subst hy
      exact hne rfl
    simpa using hind.card_le_indepNum
  omega

-- Edge case 1: Empty graph (`α = 0`)
example (V : Fin 7 → Finset Empty → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset Empty),
      SliceCompat (⊥ : SimpleGraph Empty) S S' → (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (0 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (⊥ : SimpleGraph Empty) V μ hV
  simpa [empty_bot_indepNum] using h

example (t : Fin 7) (S S' : Finset Empty) (h : SliceCompat (⊥ : SimpleGraph Empty) S S') :
    (S.card : ℝ) + halfCardPotential 7 (t + 1) S' - halfCardPotential 7 t S ≤ 0 := by
  simpa [empty_bot_indepNum] using halfCardPotential_le (⊥ : SimpleGraph Empty) t S S' h

-- Edge case 2: PUnit empty graph (`α = 1`)
example (V : Fin 7 → Finset PUnit → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset PUnit),
      SliceCompat (⊥ : SimpleGraph PUnit) S S' → (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (⊥ : SimpleGraph PUnit) V μ hV
  rw [punit_bot_indepNum] at h
  norm_num at h
  exact h

example (t : Fin 7) (S S' : Finset PUnit) (h : SliceCompat (⊥ : SimpleGraph PUnit) S S') :
    (S.card : ℝ) + halfCardPotential 7 (t + 1) S' - halfCardPotential 7 t S ≤ 1 / 2 := by
  have hle := halfCardPotential_le (⊥ : SimpleGraph PUnit) t S S' h
  rw [punit_bot_indepNum] at hle
  norm_num at hle
  linarith

-- Edge case 3: Complete graph `K_5` (`α = 1`)
example (V : Fin 7 → Finset (Fin 5) → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 7) (S S' : Finset (Fin 5)),
      SliceCompat (⊤ : SimpleGraph (Fin 5)) S S' → (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (7 / 2 : ℝ) ≤ (7 : ℝ) * μ := by
  have h := c7_slicePotential_barrier (⊤ : SimpleGraph (Fin 5)) V μ hV
  rw [top_fin5_indepNum] at h
  norm_num at h
  exact h

-- Edge case 4: Period `p = 1`
example {α : Type*} [Fintype α] (G : SimpleGraph α)
    (V : Fin 1 → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin 1) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    (1 / 2 : ℝ) * (G.indepNum : ℝ) ≤ μ := by
  simpa using slicePotential_barrier G (p := 1) V μ hV

-- Constructive 2-cycle witness on `C7`: `S* = {0, 2, 4}`
private def c7SStar : Finset (ZMod 7) := {0, 2, 4}

private lemma c7SStar_isIndepSet : C7.IsIndepSet (c7SStar : Set (ZMod 7)) := by
  intro u hu v hv huv hadj
  simp only [c7SStar, Finset.coe_insert, Finset.coe_singleton, Set.mem_insert_iff,
    Set.mem_singleton_iff] at hu hv
  rcases hu with rfl | rfl | rfl <;> rcases hv with rfl | rfl | rfl <;>
    first
    | exact huv rfl
    | exact absurd hadj (by decide)

example : SliceCompat C7 c7SStar ∅ :=
  sliceCompat_empty_right c7SStar_isIndepSet

example : SliceCompat C7 ∅ c7SStar :=
  sliceCompat_empty_left c7SStar_isIndepSet

example (i : ZMod 7) :
    (C7 ⊠ C7).IsIndepSet
      ((((({i} : Finset (ZMod 7)) ×ˢ c7SStar) ∪ (({i + 1} : Finset (ZMod 7)) ×ˢ (∅ : Finset (ZMod 7))) :
        Finset (ZMod 7 × ZMod 7)) : Set (ZMod 7 × ZMod 7))) :=
  (sliceCompat_iff_c7_twoSlice_isIndepSet C7 i c7SStar ∅).mp
    (sliceCompat_empty_right c7SStar_isIndepSet)

-- Exact tightness on `C_7`, `C_7^⊠2`, and `C_7^⊠3`
example :
    (∀ (t : Fin 7) (S S' : Finset (Fin 7)),
      SliceCompat (SimpleGraph.cycleGraph 7) S S' →
      (S.card : ℝ) + halfCardPotential 7 (t + 1) S' - halfCardPotential 7 t S ≤ 3 / 2) ∧
    (7 : ℝ) * (3 / 2 : ℝ) = (21 / 2 : ℝ) := by
  refine ⟨fun t S S' h => ?_, by norm_num⟩
  have hle := halfCardPotential_le (SimpleGraph.cycleGraph 7) t S S' h
  rw [cycleGraph7_indepNum_eq_three] at hle
  norm_num at hle
  linarith

example :
    (∀ (t : Fin 7) (S S' : Finset (Fin 2 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 2) S S' →
      (S.card : ℝ) + halfCardPotential 7 (t + 1) S' - halfCardPotential 7 t S ≤ 5) ∧
    (7 : ℝ) * (5 : ℝ) = (35 : ℝ) := by
  refine ⟨fun t S S' h => ?_, by norm_num⟩
  have hle := halfCardPotential_le (strongPowPi (SimpleGraph.cycleGraph 7) 2) t S S' h
  rw [alpha_c7_pow2] at hle
  norm_num at hle
  linarith

example :
    (∀ (t : Fin 7) (S S' : Finset (Fin 3 → Fin 7)),
      SliceCompat (strongPowPi (SimpleGraph.cycleGraph 7) 3) S S' →
      (S.card : ℝ) + halfCardPotential 7 (t + 1) S' - halfCardPotential 7 t S ≤ 33 / 2) ∧
    (7 : ℝ) * (33 / 2 : ℝ) = (231 / 2 : ℝ) := by
  refine ⟨fun t S S' h => ?_, by norm_num⟩
  have hle := halfCardPotential_le (strongPowPi (SimpleGraph.cycleGraph 7) 3) t S S' h
  rw [alpha_c7_pow3] at hle
  norm_num at hle
  linarith

-- Soundness recovery: `α(C7 ⊠ C7) ≤ 21 / 2` via `c7_strongProd_indepNum_le_of_slicePotential`
example : ((C7 ⊠ C7).indepNum : ℝ) ≤ (21 / 2 : ℝ) := by
  have hα : C7.indepNum = 3 := by
    rw [iso_indepNum_eq c7IsoCycleGraph, cycleGraph7_indepNum_eq_three]
  have h := c7_strongProd_indepNum_le_of_slicePotential (G := C7)
    (fun _ S => (S.card : ℝ) / 2) ((C7.indepNum : ℝ) / 2) (fun _ S S' hcomp => by
      have hcard : (S.card : ℝ) + (S'.card : ℝ) ≤ (C7.indepNum : ℝ) := by
        exact_mod_cast hcomp.card_add_le_indepNum
      linarith)
  rw [hα] at h
  norm_num at h
  exact h

-- Non-constant periodic potential test
example {α : Type*} [Fintype α] (G : SimpleGraph α) :
    let V : Fin 7 → Finset α → ℝ := fun t S => (if t = 0 then 1 else 0) + (S.card : ℝ) / 2
    (∀ (t : Fin 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ (G.indepNum : ℝ) / 2 + 1) ∧
    (7 / 2 : ℝ) * (G.indepNum : ℝ) ≤ (7 : ℝ) * ((G.indepNum : ℝ) / 2 + 1) := by
  let V : Fin 7 → Finset α → ℝ := fun t S => (if t = 0 then 1 else 0) + (S.card : ℝ) / 2
  have hstep : ∀ (t : Fin 7) (S S' : Finset α), SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ (G.indepNum : ℝ) / 2 + 1 := by
    intro t S S' hcomp
    have hcard : (S.card : ℝ) + (S'.card : ℝ) ≤ (G.indepNum : ℝ) := by
      exact_mod_cast hcomp.card_add_le_indepNum
    dsimp only [V]
    by_cases h1 : t + 1 = 0 <;> by_cases h2 : t = 0 <;> simp [h1, h2] <;> linarith
  exact ⟨hstep, c7_slicePotential_barrier G V _ hstep⟩

-- Time-independent potential test on `C_7`
example :
    let V : Fin 7 → Finset (Fin 7) → ℝ := fun _ S => (S.card : ℝ) / 2
    (∀ (t : Fin 7) (S S' : Finset (Fin 7)),
      SliceCompat (SimpleGraph.cycleGraph 7) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ (3 / 2 : ℝ)) ∧
    (21 / 2 : ℝ) ≤ (7 : ℝ) * (3 / 2 : ℝ) := by
  let V : Fin 7 → Finset (Fin 7) → ℝ := fun _ S => (S.card : ℝ) / 2
  have hstep : ∀ (t : Fin 7) (S S' : Finset (Fin 7)),
      SliceCompat (SimpleGraph.cycleGraph 7) S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ (3 / 2 : ℝ) := by
    intro _ S S' h
    have hcard : (S.card : ℝ) + (S'.card : ℝ) ≤ ((SimpleGraph.cycleGraph 7).indepNum : ℝ) := by
      exact_mod_cast h.card_add_le_indepNum
    rw [cycleGraph7_indepNum_eq_three] at hcard
    norm_num at hcard
    dsimp only [V]
    linarith
  exact ⟨hstep, c7_slicePotential_barrier_d1 V (3 / 2 : ℝ) hstep⟩

-- Subtype potential test
example :
    let V : Fin 7 → {S : Finset (Fin 7) // (SimpleGraph.cycleGraph 7).IsIndepSet (S : Set (Fin 7))} → ℝ :=
      fun _ S => (S.1.card : ℝ) / 2
    (∀ (t : Fin 7) (S S' : {S : Finset (Fin 7) // (SimpleGraph.cycleGraph 7).IsIndepSet (S : Set (Fin 7))}),
      SliceCompat (SimpleGraph.cycleGraph 7) S.1 S'.1 →
      (S.1.card : ℝ) + V (t + 1) S' - V t S ≤ (3 / 2 : ℝ)) ∧
    (7 / 2 : ℝ) * ((SimpleGraph.cycleGraph 7).indepNum : ℝ) ≤ (7 : ℝ) * (3 / 2 : ℝ) := by
  let V : Fin 7 → {S : Finset (Fin 7) // (SimpleGraph.cycleGraph 7).IsIndepSet (S : Set (Fin 7))} → ℝ :=
      fun _ S => (S.1.card : ℝ) / 2
  have hstep : ∀ (t : Fin 7)
      (S S' : {S : Finset (Fin 7) // (SimpleGraph.cycleGraph 7).IsIndepSet (S : Set (Fin 7))}),
      SliceCompat (SimpleGraph.cycleGraph 7) S.1 S'.1 →
      (S.1.card : ℝ) + V (t + 1) S' - V t S ≤ (3 / 2 : ℝ) := by
    intro _ S S' h
    have hcard : (S.1.card : ℝ) + (S'.1.card : ℝ) ≤ ((SimpleGraph.cycleGraph 7).indepNum : ℝ) := by
      exact_mod_cast h.card_add_le_indepNum
    rw [cycleGraph7_indepNum_eq_three] at hcard
    norm_num at hcard
    dsimp only [V]
    linarith
  exact ⟨hstep, slicePotential_barrier_subtype (SimpleGraph.cycleGraph 7) (p := 7) V (3 / 2 : ℝ) hstep⟩

end FunctionalAndEdgeCaseTests

section AxiomChecks

#print axioms ShannonC7.SliceCompat
#print axioms ShannonC7.SliceCompat.left_isIndepSet
#print axioms ShannonC7.SliceCompat.right_isIndepSet
#print axioms ShannonC7.sliceCompat_iff_union_finset
#print axioms ShannonC7.sliceCompat_symm
#print axioms ShannonC7.sliceCompat_empty_right
#print axioms ShannonC7.sliceCompat_empty_left
#print axioms ShannonC7.SliceCompat.card_add_le_indepNum
#print axioms ShannonC7.sliceCompat_of_cycleGraph_strongProd_isIndepSet
#print axioms ShannonC7.sliceCompat_iff_cycleGraph_twoSlice_isIndepSet
#print axioms ShannonC7.sliceCompat_iff_c7_twoSlice_isIndepSet
#print axioms ShannonC7.cycleGraph_strongProd_indepNum_le_of_slicePotential
#print axioms ShannonC7.c7_strongProd_indepNum_le_of_slicePotential
#print axioms ShannonC7.slicePotential_barrier_two_mul
#print axioms ShannonC7.slicePotential_barrier
#print axioms ShannonC7.slicePotential_barrier_subtype
#print axioms ShannonC7.c7_slicePotential_barrier
#print axioms ShannonC7.c7ZMod_slicePotential_barrier
#print axioms ShannonC7.halfCardPotential
#print axioms ShannonC7.halfCardPotential_le
#print axioms ShannonC7.cycleGraph7_indepNum_eq_three
#print axioms ShannonC7.c7_slicePotential_barrier_d1
#print axioms ShannonC7.c7_slicePotential_barrier_pow1
#print axioms ShannonC7.c7_slicePotential_barrier_pow2
#print axioms ShannonC7.c7_slicePotential_barrier_pow3

end AxiomChecks

end ShannonC7.Tests
