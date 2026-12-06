import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Decimal
import ShannonC7.ContinuousTorusAndCatalytic
import ShannonC7.LinearPrimeCayley
import ShannonC7.Wave26Lower
import Mathlib.Logic.Equiv.Fin.Basic

/-!
# Stage 15 Top-Down Lower-Bound Skeleton (`Stage15LB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Implements the Alpöge–Claude
top-down reduction (`Target_LB <- Main_Lemma <- Sub-Theorems A, B, C`) for Stage 15 `LB` chains:

1. **Sub-Theorem A (Certified Wave 26 Baseline, Continuous Torus, Linear Gap & Catalytic Ceiling):**
   - Bridges `Wave26Lower` (`3258840066218353 / 10^15 ≤ Θ(C₇)`), `ContinuousTorusAndCatalytic`
     (`Torus7Packing`, `circ7m`), and `LinearPrimeCayley` (`c7_compl_linear_strict_gap`).
   - Proves `catalytic_c7_compl_ceiling` (`3^d * α(G ⊠ (C₇ᶜ)^⊠d) ≤ 7^d * α(G)`, `0` `sorry`).
2. **Sub-Theorem B1 (Nonlinear `PhaseCode`, `FiberPhaseCode`, `Z₄₉` Gray-Map Soundness & Closures):**
   - Formalizes `FiberPhaseCode`, `PhaseCode m r` (`(u, A u + Q u)`), `GrayZ49Code k c`, and
     `LinearZ49GrayCode k c`, proving full `C₇^⊠d` independence & cardinality soundness (`0` `sorry`).
   - Formalizes the Stage 15 `lb-nonlin` obstruction theorems (`0` `sorry`):
     `quadratic_full_domain_no_go` (Theorem L2-A), `zmod49_order7_subgroup_card` (`= 7`),
     `zmod7_prod_order7_card` (`= 49`), and `z49_gray_parseval_sum` (`= 441`).
3. **Sub-Theorem B2 (Asymptotic Packing Limits — Discrete & Continuous Torus):**
   - Formalizes `AsymptoticPackingFamily` and `AsymptoticTorus7Family` and proves
     `lt_shannonCapacity_of_limsup_gt` & `lt_shannonCapacity_of_torus_limsup_gt` (`0` `sorry`).
4. **Sub-Theorem C (`subthm_C_nonlin_witness`, `subthm_C_asymp_limit`) & Targets (`0` `sorry` mod C):**
   - Isolates the two Stage 15 LB existence gates and proves `target_LB_of_nonlin_beats_Wave26`
     and `target_LB_of_asymp_beats_Wave26`.
-/

namespace Stage15Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Sub-Theorem A (Certified Bridges & Catalytic Ceiling — Zero `sorry`) -/

/-- **Sub-Theorem A (Certified Wave 26 Baseline, Continuous Torus, & Linear Cayley Gap):**
Bundles `Wave26Lower`, `ContinuousTorusAndCatalytic`, and `LinearPrimeCayley` (`Zero sorry`). -/
theorem subthm_A_lb_certified_bridges :
    ((c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)) ∧
    (∀ {d : ℕ} {S : Finset (Fin d → ℝ)}, Torus7Packing S →
      S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum) ∧
    (∀ {m : ℕ}, 0 < m → shannonCapacity (circ7m m) = shannonCapacity (SimpleGraph.cycleGraph 7)) ∧
    (linearShannonCapacity C7ᶜ = (7 : ℝ) ^ ((1 : ℝ) / 3) ∧
      linearShannonCapacity C7ᶜ < shannonCapacity C7ᶜ) :=
  ⟨shannon_capacity_c7_lower_w26,
   fun hS => continuous_torus7_packing_le_indepNum hS,
   fun hm => circ7m_shannonCapacity_eq _ hm,
   c7_compl_linear_strict_gap⟩

private lemma c7Compl_triangle_adj (t : ZMod 7) :
    C7ᶜ.Adj t (t + 2) ∧ C7ᶜ.Adj t (t + 4) ∧ C7ᶜ.Adj (t + 2) (t + 4) := by
  revert t
  decide

/-- Single-step `C₇ᶜ` catalytic double-counting bound: `3 * α(C₇ᶜ ⊠ H) ≤ 7 * α(H)` (`Zero sorry`). -/
theorem c7Compl_sliceDoubleCount {W : Type*} [Fintype W] (H : SimpleGraph W) :
    3 * (C7ᶜ ⊠ H).indepNum ≤ 7 * H.indepNum := by
  classical
  obtain ⟨S, hS_indep, hS_card⟩ := (C7ᶜ ⊠ H).exists_isNIndepSet_indepNum
  rw [← hS_card]
  let slice : ZMod 7 → Finset W := fun i => (S.filter fun p => p.1 = i).image Prod.snd
  have mem_slice : ∀ (i : ZMod 7) (w : W), w ∈ slice i ↔ (i, w) ∈ S := by
    intro i w
    simp only [slice, Finset.mem_image, Finset.mem_filter, Prod.exists]
    constructor
    · rintro ⟨a, b, ⟨hab, rfl⟩, rfl⟩; exact hab
    · intro h; exact ⟨i, w, ⟨h, rfl⟩, rfl⟩
  have card_slice : ∀ i : ZMod 7, (slice i).card = (S.filter fun p => p.1 = i).card := by
    intro i
    apply Finset.card_image_of_injOn
    rintro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
    simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
    exact Prod.ext (h₁.2.trans h₂.2.symm) hb
  have hsum_card : ∑ i : ZMod 7, (slice i).card = S.card := by
    simp_rw [card_slice]
    exact (Finset.card_eq_sum_card_fiberwise (f := Prod.fst) (s := S) (t := Finset.univ)
      (fun _ _ => Finset.mem_univ _)).symm
  have htri_bound : ∀ t : ZMod 7,
      (slice t).card + (slice (t + 2)).card + (slice (t + 4)).card ≤ H.indepNum := by
    intro t
    have htri := c7Compl_triangle_adj t
    have hdisj12 : Disjoint (slice t) (slice (t + 2)) := by
      rw [Finset.disjoint_left]
      intro w hw1 hw2
      have h1 := (mem_slice t w).mp hw1
      have h2 := (mem_slice (t + 2) w).mp hw2
      exact hS_indep h1 h2 (fun h => htri.1.ne (congrArg Prod.fst h))
        ⟨fun h => htri.1.ne (congrArg Prod.fst h), Or.inr htri.1, Or.inl rfl⟩
    have hdisj13 : Disjoint (slice t) (slice (t + 4)) := by
      rw [Finset.disjoint_left]
      intro w hw1 hw3
      have h1 := (mem_slice t w).mp hw1
      have h3 := (mem_slice (t + 4) w).mp hw3
      exact hS_indep h1 h3 (fun h => htri.2.1.ne (congrArg Prod.fst h))
        ⟨fun h => htri.2.1.ne (congrArg Prod.fst h), Or.inr htri.2.1, Or.inl rfl⟩
    have hdisj23 : Disjoint (slice (t + 2)) (slice (t + 4)) := by
      rw [Finset.disjoint_left]
      intro w hw2 hw3
      have h2 := (mem_slice (t + 2) w).mp hw2
      have h3 := (mem_slice (t + 4) w).mp hw3
      exact hS_indep h2 h3 (fun h => htri.2.2.ne (congrArg Prod.fst h))
        ⟨fun h => htri.2.2.ne (congrArg Prod.fst h), Or.inr htri.2.2, Or.inl rfl⟩
    have hindep : H.IsIndepSet (((slice t ∪ slice (t + 2)) ∪ slice (t + 4) : Finset W) : Set W) := by
      intro u hu v hv huv hHadj
      simp only [Finset.mem_coe, Finset.mem_union] at hu hv
      have mem_tri : ∀ {w : W}, (w ∈ slice t ∨ w ∈ slice (t + 2)) ∨ w ∈ slice (t + 4) →
          ∃ a : ZMod 7, (a = t ∨ a = t + 2 ∨ a = t + 4) ∧ (a, w) ∈ S := by
        rintro w ((hw | hw) | hw)
        · exact ⟨t, Or.inl rfl, (mem_slice t w).mp hw⟩
        · exact ⟨t + 2, Or.inr (Or.inl rfl), (mem_slice (t + 2) w).mp hw⟩
        · exact ⟨t + 4, Or.inr (Or.inr rfl), (mem_slice (t + 4) w).mp hw⟩
      obtain ⟨a, ha, hau⟩ := mem_tri hu
      obtain ⟨b, hb, hbv⟩ := mem_tri hv
      have hne_pair : (a, u) ≠ (b, v) := fun h => huv (congrArg Prod.snd h)
      have ha_or_adj : a = b ∨ C7ᶜ.Adj a b := by
        rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl
        · exact Or.inl rfl
        · exact Or.inr htri.1
        · exact Or.inr htri.2.1
        · exact Or.inr htri.1.symm
        · exact Or.inl rfl
        · exact Or.inr htri.2.2
        · exact Or.inr htri.2.1.symm
        · exact Or.inr htri.2.2.symm
        · exact Or.inl rfl
      exact hS_indep hau hbv hne_pair ⟨hne_pair, ha_or_adj, Or.inr hHadj⟩
    have hcard_u : ((slice t ∪ slice (t + 2)) ∪ slice (t + 4)).card =
        (slice t).card + (slice (t + 2)).card + (slice (t + 4)).card := by
      rw [Finset.card_union_of_disjoint (Finset.disjoint_union_left.mpr ⟨hdisj13, hdisj23⟩),
        Finset.card_union_of_disjoint hdisj12]
    linarith [hindep.card_le_indepNum]
  have hsum_tri :
      ∑ t : ZMod 7, ((slice t).card + (slice (t + 2)).card + (slice (t + 4)).card) =
      3 * S.card := by
    have hs0 : ∑ t : ZMod 7, (slice t).card = S.card := hsum_card
    have hs2 : ∑ t : ZMod 7, (slice (t + 2)).card = S.card := by
      rw [Fintype.sum_equiv (Equiv.addRight (2 : ZMod 7))
        (fun t => (slice (t + 2)).card) (fun t => (slice t).card) (fun _ => rfl)]
      exact hsum_card
    have hs4 : ∑ t : ZMod 7, (slice (t + 4)).card = S.card := by
      rw [Fintype.sum_equiv (Equiv.addRight (4 : ZMod 7))
        (fun t => (slice (t + 4)).card) (fun t => (slice t).card) (fun _ => rfl)]
      exact hsum_card
    simp_rw [Finset.sum_add_distrib]
    linarith
  have hle_sum :
      ∑ t : ZMod 7, ((slice t).card + (slice (t + 2)).card + (slice (t + 4)).card) ≤
      ∑ _t : ZMod 7, H.indepNum := Finset.sum_le_sum fun t _ => htri_bound t
  rw [Finset.sum_const, Finset.card_univ, ZMod.card, smul_eq_mul] at hle_sum
  linarith

/-- **Exact Catalytic Ceiling (`lb-asymp` Mechanism A2 — Zero `sorry`):**
`3^d * α(G ⊠ (C₇ᶜ)^⊠d) ≤ 7^d * α(G)` for every finite graph `G` and `d : ℕ`. -/
theorem catalytic_c7_compl_ceiling {V : Type*} [Fintype V] (G : SimpleGraph V) (d : ℕ) :
    3 ^ d * (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d).indepNum ≤ 7 ^ d * G.indepNum := by
  induction d with
  | zero =>
    have hiso : G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ 0 ≃g G :=
      (strongProdPUnitRight G).symm
    rw [iso_indepNum_eq hiso]
    simp
  | succ d ih =>
    have hiso1 :
        G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ (d + 1) ≃g
          C7ᶜ ⊠ (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d) := by
      refine (strongProdCongr (.refl)
        (strongProdCongr (isoCompl c7IsoCycleGraph).symm (.refl))).trans ?_
      exact (strongProdAssoc G C7ᶜ _).symm.trans
        (strongProdCongr (strongProdComm G C7ᶜ) (.refl)) |>.trans
        (strongProdAssoc C7ᶜ G _)
    rw [iso_indepNum_eq hiso1]
    have hstep := c7Compl_sliceDoubleCount (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d)
    calc 3 ^ (d + 1) * (C7ᶜ ⊠ (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d)).indepNum
        = 3 ^ d * (3 * (C7ᶜ ⊠ (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d)).indepNum) := by ring
      _ ≤ 3 ^ d * (7 * (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d).indepNum) :=
          Nat.mul_le_mul_left _ hstep
      _ = 7 * (3 ^ d * (G ⊠ strongPow (SimpleGraph.cycleGraph 7)ᶜ d).indepNum) := by ring
      _ ≤ 7 * (7 ^ d * G.indepNum) := Nat.mul_le_mul_left _ ih
      _ = 7 ^ (d + 1) * G.indepNum := by ring

/-! ## Section 2: Nonlinear `FiberPhaseCode`, `PhaseCode`, `GrayZ49Code` & `Wall 28` Obstructions (Zero `sorry`) -/

/-- General nonlinear fiber-gauge packing over a finite base graph `(Fin m → ZMod 7)` in `C₇^⊠(m + r)`,
allowing arbitrary `u`-varying fiber sets `fiber u ⊆ (Fin r → ZMod 7)`. -/
structure FiberPhaseCode (m r : ℕ) where
  fiber : (Fin m → ZMod 7) → Finset (Fin r → ZMod 7)
  fiber_indep : ∀ u : Fin m → ZMod 7,
    (strongPowPi C7 r).IsIndepSet ((fiber u : Finset (Fin r → ZMod 7)) : Set (Fin r → ZMod 7))
  cross_sep : ∀ u₁ u₂ : Fin m → ZMod 7, u₁ ≠ u₂ → (strongPowPi C7 m).Adj u₁ u₂ →
    ∀ v₁ ∈ fiber u₁, ∀ v₂ ∈ fiber u₂,
      ∃ j : Fin r, v₁ j ≠ v₂ j ∧ ¬ C7.Adj (v₁ j) (v₂ j)

noncomputable def FiberPhaseCode.prodSet {m r : ℕ} (code : FiberPhaseCode m r) :
    Finset ((Fin m → ZMod 7) × (Fin r → ZMod 7)) := by
  classical
  exact Finset.univ.biUnion fun u => (code.fiber u).map
    ⟨fun v => (u, v), fun _ _ h => (Prod.ext_iff.mp h).2⟩

theorem FiberPhaseCode.mem_prodSet {m r : ℕ} (code : FiberPhaseCode m r)
    (u : Fin m → ZMod 7) (v : Fin r → ZMod 7) :
    (u, v) ∈ code.prodSet ↔ v ∈ code.fiber u := by
  classical
  simp [FiberPhaseCode.prodSet]

theorem FiberPhaseCode.prodSet_card {m r : ℕ} (code : FiberPhaseCode m r) :
    code.prodSet.card = ∑ u : Fin m → ZMod 7, (code.fiber u).card := by
  classical
  unfold FiberPhaseCode.prodSet
  rw [Finset.card_biUnion]
  · refine Finset.sum_congr rfl fun u _ => Finset.card_map _
  · intro u₁ _ u₂ _ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro ⟨u, v⟩ h₁ h₂
    simp only [Finset.mem_map, Function.Embedding.coeFn_mk] at h₁ h₂
    rcases h₁ with ⟨_, _, h1eq⟩
    rcases h₂ with ⟨_, _, h2eq⟩
    exact hne ((congrArg Prod.fst h1eq).trans (congrArg Prod.fst h2eq).symm)

theorem FiberPhaseCode.prodSet_isIndepSet {m r : ℕ} (code : FiberPhaseCode m r) :
    (strongPowPi C7 m ⊠ strongPowPi C7 r).IsIndepSet
      (code.prodSet : Set ((Fin m → ZMod 7) × (Fin r → ZMod 7))) := by
  rintro ⟨u₁, v₁⟩ h₁ ⟨u₂, v₂⟩ h₂ hne hadj
  rw [Finset.mem_coe, code.mem_prodSet] at h₁ h₂
  rcases hadj with ⟨_, hU, hV⟩
  by_cases hu : u₁ = u₂
  · subst hu
    have hv : v₁ ≠ v₂ := fun h => hne (by subst h; rfl)
    rcases hV with rfl | hVadj
    · exact hv rfl
    · exact code.fiber_indep u₁ h₁ h₂ hv hVadj
  · rcases hU with heq | hUadj
    · exact hu heq
    · obtain ⟨j, hj_ne, hj_nadj⟩ := code.cross_sep u₁ u₂ hu hUadj v₁ h₁ v₂ h₂
      rcases hV with hVeq | hVadj
      · exact hj_ne (congrFun hVeq j)
      · rcases hVadj.2 j with hjeq | hjadj
        · exact hj_ne hjeq
        · exact hj_nadj hjadj

private def strongPowPiAppendIso {V : Type*} (G : SimpleGraph V) (m r : ℕ) :
    (strongPowPi G m ⊠ strongPowPi G r) ≃g strongPowPi G (m + r) :=
  let e : ((Fin m → V) × (Fin r → V)) ≃ (Fin (m + r) → V) :=
    { toFun := fun p => Fin.addCases p.1 p.2
      invFun := fun w => (fun i => w (Fin.castAdd r i), fun j => w (Fin.natAdd m j))
      left_inv := fun p => Prod.ext
        (funext fun i => by simp [Fin.addCases_left])
        (funext fun j => by simp [Fin.addCases_right])
      right_inv := fun w => funext fun k => by
        refine Fin.addCases (fun i => ?_) (fun j => ?_) k
        · exact Fin.addCases_left i
        · exact Fin.addCases_right j }
  { toEquiv := e
    map_rel_iff' := by
      intro ⟨u₁, v₁⟩ ⟨u₂, v₂⟩
      change (strongPowPi G (m + r)).Adj (e (u₁, v₁)) (e (u₂, v₂)) ↔
        (strongPowPi G m ⊠ strongPowPi G r).Adj (u₁, v₁) (u₂, v₂)
      rw [strongPowPi_adj, strongProd_adj, e.injective.ne_iff]
      refine and_congr_right fun _ => ?_
      rw [eq_or_strongPowPi_adj, eq_or_strongPowPi_adj]
      constructor
      · intro h
        refine ⟨fun i => ?_, fun j => ?_⟩
        · simpa [e, Fin.addCases_left] using h (Fin.castAdd r i)
        · simpa [e, Fin.addCases_right] using h (Fin.natAdd m j)
      · rintro ⟨hu, hv⟩ k
        refine Fin.addCases (fun i => ?_) (fun j => ?_) k
        · simpa [e, Fin.addCases_left] using hu i
        · simpa [e, Fin.addCases_right] using hv j }

/-- Exact `Finset` cardinality lower bound on `α(C₇^⊠(m+r))` for any `FiberPhaseCode m r` (`Zero sorry`). -/
theorem FiberPhaseCode.card_le_indepNum {m r : ℕ} (code : FiberPhaseCode m r) :
    (∑ u : Fin m → ZMod 7, (code.fiber u).card) ≤
      (strongPowPi (SimpleGraph.cycleGraph 7) (m + r)).indepNum := by
  have hle : code.prodSet.card ≤ (strongPowPi C7 m ⊠ strongPowPi C7 r).indepNum :=
    code.prodSet_isIndepSet.card_le_indepNum
  rw [code.prodSet_card] at hle
  have hiso : (strongPowPi C7 m ⊠ strongPowPi C7 r).indepNum =
      (strongPowPi (SimpleGraph.cycleGraph 7) (m + r)).indepNum := by
    rw [iso_indepNum_eq (strongPowPiAppendIso C7 m r),
      ← strongPow_indepNum_eq_pi,
      iso_indepNum_eq (strongPowCongr c7IsoCycleGraph (m + r)),
      strongPow_indepNum_eq_pi]
  rwa [hiso] at hle

/-- Nonlinear algebraic phase code `{(u, A u + Q u) : u ∈ active}` in `C₇^⊠(m + r)`. -/
structure PhaseCode (m r : ℕ) where
  A : (Fin m → ZMod 7) →ₗ[ZMod 7] (Fin r → ZMod 7)
  Q : (Fin m → ZMod 7) → (Fin r → ZMod 7)
  active : Finset (Fin m → ZMod 7)
  phase_sep : ∀ u₁ ∈ active, ∀ u₂ ∈ active, u₁ ≠ u₂ →
    (strongPowPi C7 m).Adj u₁ u₂ →
    ∃ j : Fin r, (A u₁ + Q u₁) j ≠ (A u₂ + Q u₂) j ∧ ¬ C7.Adj ((A u₁ + Q u₁) j) ((A u₂ + Q u₂) j)

noncomputable def PhaseCode.toFiberPhaseCode {m r : ℕ} (code : PhaseCode m r) :
    FiberPhaseCode m r where
  fiber u := by
    classical
    exact if u ∈ code.active then {code.A u + code.Q u} else ∅
  fiber_indep u := by
    classical
    split_ifs
    · intro x hx y hy hxy
      simp only [Finset.coe_singleton, Set.mem_singleton_iff] at hx hy
      exact absurd (hx.trans hy.symm) hxy
    · intro x hx
      simp at hx
  cross_sep u₁ u₂ hu hUadj v₁ hv₁ v₂ hv₂ := by
    classical
    by_cases h1 : u₁ ∈ code.active <;> by_cases h2 : u₂ ∈ code.active <;>
      simp [h1, h2] at hv₁ hv₂
    subst hv₁ hv₂
    exact code.phase_sep u₁ h1 u₂ h2 hu hUadj

theorem PhaseCode.card_le_indepNum {m r : ℕ} (code : PhaseCode m r) :
    code.active.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (m + r)).indepNum := by
  classical
  have hsum : (∑ u : Fin m → ZMod 7, (code.toFiberPhaseCode.fiber u).card) = code.active.card := by
    have hterm : ∀ u : Fin m → ZMod 7,
        (code.toFiberPhaseCode.fiber u).card = if u ∈ code.active then 1 else 0 := fun u => by
      dsimp only [PhaseCode.toFiberPhaseCode]
      split_ifs <;> simp
    simp_rw [hterm, ← Finset.card_filter]
    congr 1
    ext u
    simp
  simpa [hsum] using code.toFiberPhaseCode.card_le_indepNum

/-- General homogeneous quadratic map `F_7^m → F_7^r`. -/
def quadForm {m r : ℕ} (M : Fin r → Matrix (Fin m) (Fin m) (ZMod 7))
    (u : Fin m → ZMod 7) (j : Fin r) : ZMod 7 :=
  ∑ a : Fin m, ∑ b : Fin m, u a * M j a b * u b

theorem quadForm_even {m r : ℕ} (M : Fin r → Matrix (Fin m) (Fin m) (ZMod 7))
    (u : Fin m → ZMod 7) :
    quadForm M (-u) = quadForm M u := by
  ext j
  unfold quadForm
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
  simp only [Pi.neg_apply]
  ring

private lemma strongPowPi_c7_translate_adj {m : ℕ} (u₁ u₂ δ : Fin m → ZMod 7)
    (hdiff : u₂ - u₁ = δ) (hδ0 : δ ≠ 0) (hδadj : (strongPowPi C7 m).Adj 0 δ) :
    (strongPowPi C7 m).Adj u₁ u₂ := by
  refine ⟨fun heq => hδ0 (by rw [← hdiff, heq, sub_self]), fun i => ?_⟩
  rcases hδadj.2 i with h0 | hadj0
  · left
    simp only [Pi.zero_apply] at h0
    have hdi : u₂ i - u₁ i = 0 := (congrFun hdiff i).trans h0.symm
    exact (sub_eq_zero.mp hdi).symm
  · right
    rw [c7_adj] at hadj0 ⊢
    simp only [Pi.zero_apply] at hadj0
    have hdi : u₂ i - u₁ i = δ i := congrFun hdiff i
    rcases hadj0 with hneg | hpos
    · left; rw [zero_sub] at hneg
      calc u₁ i - u₂ i = -(u₂ i - u₁ i) := by ring
        _ = -δ i := by rw [hdi]
        _ = 1 := hneg
    · right; rw [sub_zero] at hpos
      rwa [hdi]

/-- **Theorem L2-A (`lb-nonlin` Quadratic Full-Domain Cancellation Identity — Zero `sorry`):**
For ANY `PhaseCode m r` on the full domain `active = Finset.univ` whose nonlinear part `Q` is even
(`∀ u, Q (-u) = Q u`, in particular any `quadForm M`), evaluating at `u₁ = 3•δ, u₂ = 4•δ = -u₁`
forces `A δ` to be a non-edge in `C₇^⊠r` for every close `δ` (`|B_bad(A)| = 0`). -/
theorem quadratic_full_domain_no_go {m r : ℕ} (code : PhaseCode m r)
    (hfull : code.active = Finset.univ)
    (heven : ∀ u : Fin m → ZMod 7, code.Q (-u) = code.Q u)
    {δ : Fin m → ZMod 7} (hδ0 : δ ≠ 0) (hδadj : (strongPowPi C7 m).Adj 0 δ) :
    ∃ j : Fin r, (code.A δ) j ≠ 0 ∧ ¬ C7.Adj ((code.A δ) j) 0 := by
  let u₁ : Fin m → ZMod 7 := (3 : ZMod 7) • δ
  let u₂ : Fin m → ZMod 7 := (4 : ZMod 7) • δ
  have h43 : (4 : ZMod 7) = -(3 : ZMod 7) := by decide
  have hu2_neg : u₂ = -u₁ := by
    ext i
    simp [u₁, u₂, h43]
  have hdiff : u₂ - u₁ = δ := by
    ext i
    simp only [u₁, u₂, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    have h4_3 : (4 : ZMod 7) - 3 = 1 := by decide
    calc (4 : ZMod 7) * δ i - 3 * δ i = (4 - 3) * δ i := by ring
      _ = δ i := by rw [h4_3, one_mul]
  have hne : u₁ ≠ u₂ := fun heq => hδ0 (by rw [← hdiff, heq, sub_self])
  have hadj : (strongPowPi C7 m).Adj u₁ u₂ :=
    strongPowPi_c7_translate_adj u₁ u₂ δ hdiff hδ0 hδadj
  have hu1_mem : u₁ ∈ code.active := by rw [hfull]; exact Finset.mem_univ _
  have hu2_mem : u₂ ∈ code.active := by rw [hfull]; exact Finset.mem_univ _
  obtain ⟨j, hj_ne, hj_nadj⟩ := code.phase_sep u₁ hu1_mem u₂ hu2_mem hne hadj
  have hval_diff : (code.A u₂ + code.Q u₂) - (code.A u₁ + code.Q u₁) = code.A δ := by
    rw [hu2_neg, heven u₁]
    calc (code.A (-u₁) + code.Q u₁) - (code.A u₁ + code.Q u₁)
        = code.A (-u₁) - code.A u₁ := by abel
      _ = code.A (-u₁ - u₁) := (code.A.map_sub (-u₁) u₁).symm
      _ = code.A δ := by
          congr 1
          rw [← hu2_neg]
          exact hdiff
  have hAj : (code.A δ) j = (code.A u₂ + code.Q u₂) j - (code.A u₁ + code.Q u₁) j :=
    congrFun hval_diff.symm j
  refine ⟨j, ?_, ?_⟩
  · intro h0
    apply hj_ne
    have : (code.A u₂ + code.Q u₂) j - (code.A u₁ + code.Q u₁) j = 0 := by rw [← hAj, h0]
    exact (sub_eq_zero.mp this).symm
  · intro hc7
    apply hj_nadj
    rw [c7_adj] at hc7 ⊢
    rw [hAj] at hc7
    rcases hc7 with h1 | h2
    · right
      simpa using h1
    · left
      calc (code.A u₁ + code.Q u₁) j - (code.A u₂ + code.Q u₂) j
          = -((code.A u₂ + code.Q u₂) j - (code.A u₁ + code.Q u₁) j) := by ring
        _ = 1 := by simpa using h2

/-- General `ZMod 49 → Fin c → ZMod 7` Gray-map code in `C₇^⊠(k * c)` (`Zero sorry`). -/
structure GrayZ49Code (k c : ℕ) where
  gray : ZMod 49 → (Fin c → ZMod 7)
  gray_inj : Function.Injective gray
  code : Finset (Fin k → ZMod 49)
  gray_sep : ∀ x₁ ∈ code, ∀ x₂ ∈ code, x₁ ≠ x₂ →
    ∃ i : Fin k, ∃ j : Fin c,
      gray (x₁ i) j ≠ gray (x₂ i) j ∧ ¬ C7.Adj (gray (x₁ i) j) (gray (x₂ i) j)

/-- Embed `GrayZ49Code k c` into `Fin (k * c) → ZMod 7` via `finProdFinEquiv` (`Zero sorry`). -/
def GrayZ49Code.toC7Set {k c : ℕ} (g : GrayZ49Code k c) :
    Finset (Fin (k * c) → ZMod 7) := by
  classical
  let emb : (Fin k → ZMod 49) ↪ (Fin (k * c) → ZMod 7) :=
    { toFun := fun x idx => g.gray (x (finProdFinEquiv.symm idx).1) (finProdFinEquiv.symm idx).2
      inj' := by
        intro x₁ x₂ hx
        ext i
        apply g.gray_inj
        ext j
        have h := congrFun hx (finProdFinEquiv (i, j))
        simpa using h }
  exact g.code.map emb

theorem GrayZ49Code.card_le_indepNum {k c : ℕ} (g : GrayZ49Code k c) :
    g.code.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (k * c)).indepNum := by
  classical
  have hindep : (strongPowPi C7 (k * c)).IsIndepSet (g.toC7Set : Set (Fin (k * c) → ZMod 7)) := by
    intro y₁ hy₁ y₂ hy₂ hy_ne hadj
    simp only [GrayZ49Code.toC7Set, Finset.coe_map, Set.mem_image, Finset.mem_coe] at hy₁ hy₂
    rcases hy₁ with ⟨x₁, hx₁, rfl⟩
    rcases hy₂ with ⟨x₂, hx₂, rfl⟩
    have hx_ne : x₁ ≠ x₂ := fun h => hy_ne (by subst h; rfl)
    obtain ⟨i, j, hne_ij, hnadj_ij⟩ := g.gray_sep x₁ hx₁ x₂ hx₂ hx_ne
    have hinv : finProdFinEquiv.symm (finProdFinEquiv (i, j)) = (i, j) :=
      Equiv.symm_apply_apply finProdFinEquiv (i, j)
    rcases hadj.2 (finProdFinEquiv (i, j)) with heq_ij | hadj_ij
    · rw [Function.Embedding.coeFn_mk, hinv] at heq_ij
      exact hne_ij heq_ij
    · rw [Function.Embedding.coeFn_mk, hinv] at hadj_ij
      exact hnadj_ij hadj_ij
  have hle : g.toC7Set.card ≤ (strongPowPi C7 (k * c)).indepNum := hindep.card_le_indepNum
  have hcard : g.toC7Set.card = g.code.card := by
    unfold GrayZ49Code.toC7Set
    exact Finset.card_map _
  rw [hcard] at hle
  rw [cycleGraph7_strongPowPi_indepNum_eq (k * c), strongPow_indepNum_eq_pi]
  exact hle

/-- Translation-invariant / Lee-metric `ZMod 49`-linear Gray-map code constructor (`Zero sorry`). -/
structure LinearZ49GrayCode (k c : ℕ) where
  L : Submodule (ZMod 49) (Fin k → ZMod 49)
  gray : ZMod 49 → (Fin c → ZMod 7)
  gray_inj : Function.Injective gray
  isAllowedDiff : ZMod 49 → Prop
  diff_sound : ∀ a b : ZMod 49, isAllowedDiff (a - b) →
    ∃ j : Fin c, gray a j ≠ gray b j ∧ ¬ C7.Adj (gray a j) (gray b j)
  nonzero_hits : ∀ w ∈ L, w ≠ 0 → ∃ i : Fin k, isAllowedDiff (w i)

noncomputable def LinearZ49GrayCode.toGrayZ49Code {k c : ℕ} (lz : LinearZ49GrayCode k c) :
    GrayZ49Code k c where
  gray := lz.gray
  gray_inj := lz.gray_inj
  code := by
    classical
    exact Finset.univ.filter fun x => x ∈ lz.L
  gray_sep x₁ hx₁ x₂ hx₂ hx_ne := by
    classical
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx₁ hx₂
    have hw_mem : x₁ - x₂ ∈ lz.L := lz.L.sub_mem hx₁ hx₂
    have hw_ne : x₁ - x₂ ≠ 0 := sub_ne_zero.mpr hx_ne
    obtain ⟨i, hi⟩ := lz.nonzero_hits (x₁ - x₂) hw_mem hw_ne
    exact ⟨i, lz.diff_sound (x₁ i) (x₂ i) hi⟩

theorem LinearZ49GrayCode.card_le_indepNum {k c : ℕ} (lz : LinearZ49GrayCode k c) :
    Nat.card lz.L ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (k * c)).indepNum := by
  classical
  have hcard : Nat.card lz.L = lz.toGrayZ49Code.code.card := by
    rw [Nat.card_eq_fintype_card, Fintype.card_subtype]
    rfl
  rw [hcard]
  exact lz.toGrayZ49Code.card_le_indepNum

/-- **Theorem L1-A (`lb-nonlin` Group Non-Isomorphism — Zero `sorry`):**
`ZMod 49` has `7` elements of order dividing `7` (1 subgroup of order `7`) vs `49` in `(ZMod 7)^2` (`8` subgroups). -/
theorem zmod49_order7_subgroup_card :
    (Finset.univ.filter fun x : ZMod 49 => (7 : ZMod 49) * x = 0).card = 7 := by
  decide

theorem zmod7_prod_order7_card :
    (Finset.univ.filter fun p : Fin 2 → ZMod 7 => (7 : ℕ) • p = 0).card = 49 := by
  decide

private lemma c7_pow2_closed_nbr_card (u : Fin 2 → ZMod 7) :
    (Finset.univ.filter fun v : Fin 2 → ZMod 7 =>
      v = u ∨ (strongPowPi C7 2).Adj u v).card = 9 := by
  revert u
  decide

/-- **Theorem L1-A (`lb-nonlin` Gray Parseval Conservation — Zero `sorry`):**
For ANY bijection `gray : ZMod 49 → (Fin 2 → ZMod 7)`, total conflict pairs over `(x, δ) : ZMod 49 × ZMod 49`
equal `441 = 49 * 9` identically (exact mean conflict fraction `9 / 49`). -/
theorem z49_gray_parseval_sum (gray : ZMod 49 → (Fin 2 → ZMod 7))
    (hbij : Function.Bijective gray) :
    (Finset.univ.filter fun p : ZMod 49 × ZMod 49 =>
      gray (p.1 + p.2) = gray p.1 ∨
        (strongPowPi C7 2).Adj (gray p.1) (gray (p.1 + p.2))).card = 441 := by
  classical
  let s := Finset.univ.filter fun p : ZMod 49 × ZMod 49 =>
    gray (p.1 + p.2) = gray p.1 ∨ (strongPowPi C7 2).Adj (gray p.1) (gray (p.1 + p.2))
  let t := Finset.univ.filter fun q : (Fin 2 → ZMod 7) × (Fin 2 → ZMod 7) =>
    q.2 = q.1 ∨ (strongPowPi C7 2).Adj q.1 q.2
  have hbij_card : s.card = t.card := by
    refine Finset.card_bij (fun p _ => (gray p.1, gray (p.1 + p.2))) ?_ ?_ ?_
    · intro ⟨x, δ⟩ hp
      simp only [s, Finset.mem_filter, Finset.mem_univ, true_and] at hp
      simpa [t] using hp
    · intro ⟨x₁, δ₁⟩ _ ⟨x₂, δ₂⟩ _ heq
      have h1 : x₁ = x₂ := hbij.1 (Prod.ext_iff.mp heq).1
      have h2 : x₁ + δ₁ = x₂ + δ₂ := hbij.1 (Prod.ext_iff.mp heq).2
      subst h1
      exact Prod.ext rfl (add_left_cancel h2)
    · intro ⟨u, v⟩ hq
      simp only [t, Finset.mem_filter, Finset.mem_univ, true_and] at hq
      obtain ⟨x, hx⟩ := hbij.2 u
      obtain ⟨y, hy⟩ := hbij.2 v
      refine ⟨(x, y - x), ?_, ?_⟩
      · simp only [s, Finset.mem_filter, Finset.mem_univ, true_and, add_sub_cancel, hx, hy]
        exact hq
      · simp [hx, hy]
  rw [hbij_card]
  have ht_eq : t.card = ∑ u : Fin 2 → ZMod 7,
      (Finset.univ.filter fun v : Fin 2 → ZMod 7 =>
        v = u ∨ (strongPowPi C7 2).Adj u v).card := by
    rw [Finset.card_eq_sum_card_fiberwise (f := Prod.fst) (s := t) (t := Finset.univ)
      (fun _ _ => Finset.mem_univ _)]
    refine Finset.sum_congr rfl fun u _ => ?_
    refine Finset.card_bij (fun q _ => q.2) ?_ ?_ ?_
    · intro ⟨u', v⟩ hq
      simp only [t, Finset.mem_filter, Finset.mem_univ, true_and] at hq
      rcases hq with ⟨hq', rfl⟩
      exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hq'⟩
    · intro ⟨u₁, v₁⟩ h₁ ⟨u₂, v₂⟩ h₂ hv
      simp only [Finset.mem_filter] at h₁ h₂
      exact Prod.ext (h₁.2.trans h₂.2.symm) hv
    · intro v hv
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv
      exact ⟨(u, v), Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, hv⟩, rfl⟩, rfl⟩
  rw [ht_eq]
  simp_rw [c7_pow2_closed_nbr_card]
  norm_num

/-! ## Section 3: Sub-Theorem B2 (Finite & Asymptotic Limit Soundness — Zero `sorry`) -/

/-- Strict real lower-bound helper from `num ^ d < den ^ d * N` (`Zero sorry`). -/
theorem lt_shannonCapacity_of_nat_pow_pi_strict {d N num den : ℕ}
    (hd : 0 < d) (hden : 0 < den)
    (hN : N ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum)
    (hpow : num ^ d < den ^ d * N) :
    (num : ℝ) / (den : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hden_pos : (0 : ℝ) < (den : ℝ) := Nat.cast_pos.mpr hden
  have hN_nonneg : (0 : ℝ) ≤ (N : ℝ) := Nat.cast_nonneg N
  have hlt_rpow : (num : ℝ) / (den : ℝ) < (N : ℝ) ^ (1 / (d : ℝ)) := by
    rw [one_div,
      Real.lt_rpow_inv_iff_of_pos (div_nonneg (Nat.cast_nonneg num) hden_pos.le)
        hN_nonneg (Nat.cast_pos.mpr hd),
      Real.rpow_natCast, div_pow, div_lt_iff₀ (pow_pos hden_pos d), mul_comm]
    exact_mod_cast hpow
  have hle_cap : (N : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hα : ((N : ℝ) ^ (1 / (d : ℝ))) ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) :=
      Real.rpow_le_rpow hN_nonneg (Nat.cast_le.mpr hN) (by positivity)
    refine hα.trans ?_
    rw [← strongPow_indepNum_eq_pi]
    exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨d, hd, rfl⟩
  exact lt_of_lt_of_le hlt_rpow hle_cap

theorem subthm_B_beats_w26_of_fiberPhase {m r : ℕ} (hmr : 0 < m + r)
    (code : FiberPhaseCode m r)
    (hbeat : c7_lower_num_w26 ^ (m + r) <
      c7_lower_den_w26 ^ (m + r) * (∑ u : Fin m → ZMod 7, (code.fiber u).card)) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hmr (by decide) code.card_le_indepNum hbeat

theorem subthm_B_beats_w26_of_phaseCode {m r : ℕ} (hmr : 0 < m + r)
    (code : PhaseCode m r)
    (hbeat : c7_lower_num_w26 ^ (m + r) < c7_lower_den_w26 ^ (m + r) * code.active.card) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hmr (by decide) code.card_le_indepNum hbeat

theorem subthm_B_beats_w26_of_grayZ49 {k c : ℕ} (hkc : 0 < k * c)
    (g : GrayZ49Code k c)
    (hbeat : c7_lower_num_w26 ^ (k * c) < c7_lower_den_w26 ^ (k * c) * g.code.card) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hkc (by decide) g.card_le_indepNum hbeat

theorem subthm_B_beats_w26_of_torusPacking {d : ℕ} (hd : 0 < d)
    {S : Finset (Fin d → ℝ)} (hS : Torus7Packing S)
    (hbeat : c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * S.card) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hd (by decide)
    (continuous_torus7_packing_le_indepNum hS) hbeat

/-- Growing-dimension family of discrete independent sets `I_n ⊆ C₇^⊠(d_n)` (`lb-asymp`). -/
structure AsymptoticPackingFamily where
  d : ℕ → ℕ
  hd : ∀ n : ℕ, 0 < d n
  I : ∀ n : ℕ, Finset (Fin (d n) → ZMod 7)
  hI : ∀ n : ℕ, (strongPowPi C7 (d n)).IsIndepSet ((I n : Finset (Fin (d n) → ZMod 7)) : Set _)

/-- Growing-dimension family of continuous open-2 torus packings `S_n ⊆ [0, 7)^{d_n}`. -/
structure AsymptoticTorus7Family where
  d : ℕ → ℕ
  hd : ∀ n : ℕ, 0 < d n
  S : ∀ n : ℕ, Finset (Fin (d n) → ℝ)
  hS : ∀ n : ℕ, Torus7Packing (S n)

/-- **Discrete Asymptotic Packing Soundness (`Zero sorry`):**
Any `AsymptoticPackingFamily` with `L < limsup |I_n|^{1/d_n}` proves `L < Θ(C₇)`. -/
theorem lt_shannonCapacity_of_limsup_gt (fam : AsymptoticPackingFamily) {L : ℝ}
    (hlim : L < Filter.limsup
      (fun n : ℕ => ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ))) Filter.atTop) :
    L < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hcobdd : Filter.IsCoboundedUnder (· ≤ ·) Filter.atTop
      (fun n : ℕ => ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ))) := by
    refine ⟨(0 : ℝ), fun a ha => ?_⟩
    have hnn : ∀ᶠ x : ℝ in Filter.map (fun n : ℕ => ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ)))
        Filter.atTop, 0 ≤ x :=
      Filter.eventually_map.mpr (Filter.Eventually.of_forall fun _ =>
        Real.rpow_nonneg (Nat.cast_nonneg _) _)
    obtain ⟨x, hx_le, hx_nn⟩ := (ha.and hnn).exists
    exact hx_nn.trans hx_le
  obtain ⟨n, hn⟩ := (Filter.frequently_lt_of_lt_limsup hcobdd hlim).exists
  have hle_cap : ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ)) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hcard_pi : ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ)) ≤ shannonCapacity C7 :=
      le_shannonCapacity_of_indepSet_pi C7 (fam.hd n) (fam.hI n)
    rwa [shannonCapacity_c7_eq_cycleGraph] at hcard_pi
  exact lt_of_lt_of_le hn hle_cap

/-- **Continuous Torus Asymptotic Soundness (`Zero sorry`):**
Any `AsymptoticTorus7Family` with `L < limsup |S_n|^{1/d_n}` proves `L < Θ(C₇)`. -/
theorem lt_shannonCapacity_of_torus_limsup_gt (fam : AsymptoticTorus7Family) {L : ℝ}
    (hlim : L < Filter.limsup
      (fun n : ℕ => ((fam.S n).card : ℝ) ^ (1 / (fam.d n : ℝ))) Filter.atTop) :
    L < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hcobdd : Filter.IsCoboundedUnder (· ≤ ·) Filter.atTop
      (fun n : ℕ => ((fam.S n).card : ℝ) ^ (1 / (fam.d n : ℝ))) := by
    refine ⟨(0 : ℝ), fun a ha => ?_⟩
    have hnn : ∀ᶠ x : ℝ in Filter.map (fun n : ℕ => ((fam.S n).card : ℝ) ^ (1 / (fam.d n : ℝ)))
        Filter.atTop, 0 ≤ x :=
      Filter.eventually_map.mpr (Filter.Eventually.of_forall fun _ =>
        Real.rpow_nonneg (Nat.cast_nonneg _) _)
    obtain ⟨x, hx_le, hx_nn⟩ := (ha.and hnn).exists
    exact hx_nn.trans hx_le
  obtain ⟨n, hn⟩ := (Filter.frequently_lt_of_lt_limsup hcobdd hlim).exists
  have hcard := continuous_torus7_packing_le_indepNum (fam.hS n)
  have hle_cap : ((fam.S n).card : ℝ) ^ (1 / (fam.d n : ℝ)) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have h1 : ((fam.S n).card : ℝ) ^ (1 / (fam.d n : ℝ)) ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) (fam.d n)).indepNum : ℝ) ^ (1 / (fam.d n : ℝ)) :=
      Real.rpow_le_rpow (Nat.cast_nonneg _) (Nat.cast_le.mpr hcard) (by positivity)
    refine h1.trans ?_
    rw [← strongPow_indepNum_eq_pi]
    exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨fam.d n, fam.hd n, rfl⟩
  exact lt_of_lt_of_le hn hle_cap

/-! ## Section 4: Isolated Open `Sub-Theorem C` Gates & Target Reductions -/

/-- **Sub-Theorem C_nonlin (`lb-nonlin` Isolated Open `sorry`):**
Existence of a nonlinear `FiberPhaseCode m r` (or `PhaseCode` / `GrayZ49Code`) beating `Wave26^(m+r)`. -/
theorem subthm_C_nonlin_witness :
    ∃ m r : ℕ, 0 < m + r ∧
      ∃ code : FiberPhaseCode m r,
        c7_lower_num_w26 ^ (m + r) <
          c7_lower_den_w26 ^ (m + r) * (∑ u : Fin m → ZMod 7, (code.fiber u).card) := by
  sorry

/-- **Target `T_LB1` (Zero `sorry` modulo `subthm_C_nonlin_witness`):** -/
theorem target_LB_of_nonlin_beats_Wave26 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_C_nonlin_witness with ⟨m, r, hmr, code, hbeat⟩
  exact subthm_B_beats_w26_of_fiberPhase hmr code hbeat

/-- **Sub-Theorem C_asymp (`lb-asymp` Isolated Open `sorry`):**
Existence of an `AsymptoticPackingFamily` with `lim sup_{n→∞} |I_n|^{1/d_n} > Wave26`. -/
theorem subthm_C_asymp_limit :
    ∃ fam : AsymptoticPackingFamily,
      (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
        Filter.limsup
          (fun n : ℕ => ((fam.I n).card : ℝ) ^ (1 / (fam.d n : ℝ))) Filter.atTop := by
  sorry

/-- **Target `T_LB2` (Zero `sorry` modulo `subthm_C_asymp_limit`):** -/
theorem target_LB_of_asymp_beats_Wave26 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_C_asymp_limit with ⟨fam, hlim⟩
  exact lt_shannonCapacity_of_limsup_gt fam hlim

end Stage15Proto
