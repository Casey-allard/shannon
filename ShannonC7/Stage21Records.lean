import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.Decimal
import ShannonC7.Haemers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.LayeredSubstLower
import ShannonC7.SmallPowers
import ShannonC7.TandonLower
import ShannonC7.Wave26Lower
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Tauto

/-!
# Stage 21 Pure-Kernel Primal Records & Structural Theorems (`Stage21Records`)

Pure-kernel Lean 4 formalization (zero `sorry`, zero `native_decide`, zero `partial`,
axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`, targeted imports compatible with
`scripts/verify_axioms.sh`).

## Contents
1. **General Vertex-Transitive & Fiber Complement Quadratic Lifting (Sec. 1–2):**
   - `trans_family_compl_quad_lift`, `vt_compl_quad_lift`, `vt_self_compl_het_quad_lift`,
     `vt_self_compl_quad_lift`, `fiber_compl_quad_lift`, `fiber_self_compl_quad_lift`,
     `c5_unbalanced_quad_lift`.
   - `paleyGraph`, `paleyGraph_vt`, `paleyGraphSelfCompl`, `paley_het_quad_lift`,
     `paley_quad_lift`, explicitly certified for `p = 5, 13, 17, 29`
     (plus `paley5IsoCycleGraph5` and `c7_compl_quad_lift` for `C₇` / `C₇ᶜ`).
2. **Wedge D — Co-Normal Product-Predicate Collapse (Sec. 3):**
   - `indepNum_coNormalProd_eq` (`α(G * H) = α(G) · α(H)`) and `alpha_c7_coNormal_sq_eq_9`.
3. **Wedge C — Strict Vector Coloring, Conjecture B2.3 & `d=3` Maximal 32-Sets (Sec. 4):**
   - `svc_clique_lower_bound`, `svc_of_proper_coloring`, `thmC_A3_sandwich_C7`,
     `thmC_B1_single_type`, `thmC_B2_local_split`, and `thmC_C_nonext32` (5 certified witnesses).
4. **Wedge B — Symmetry Obstructions in `C₇^⊠5` (Sec. 5):**
   - `c5_quad_lift_sum_eq`, `no_z10_indep_mod10_c7_pow5`, `no_z10_indep_367_368_369`,
     `no_z5_indep_mod5_c7_pow5`, and `stab_fixes_centroid_of_not_dvd_seven`.
5. **Wedge D — Delsarte Product Obstruction & `ℓ_p` SIP Tensor Identity (Sec. 6):**
   - `d3_1_cos_pi_div_seven_gt_half`, `d3_1_product_extremal_obstruction`,
     `lpDualMap_mul`, and `d2_1a_sip_tensor`.
6. **Wedge A — NEW PRIMAL WORLD RECORDS & Dual Clique-Cover Pincer (Sec. 7):**
   - `c5_baseR5_het_lift` (zero-split `baseR5` embedding into `C₅ ⊠ C₇^⊠5`),
   - **`alpha_c7_pow8_ge_12143`** (`12,143 ≤ α(C₇^⊠8)`, `+24` over `Pow8Lower` / `+16` over Map),
   - **`alpha_c7_pow9_ge_39676`** (`39,676 ≤ α(C₇^⊠9)`, `+24` over `Pow9Lower`),
   - `regular_clique_cover_strongProd_right/left`, `dual_clique_cover_pincer`,
     `cyclic_2slab_c7`, `iterated_2slab_c7_pow3`, and `paley_pincer_below_1109`.
-/

namespace ShannonC7.Stage21Records

open SimpleGraph

/-! ## Section 1: General Vertex-Transitive Complement Quadratic Lift -/

/-- **Uniformly Transitive Automorphism-Family Complement Quadratic Lift:**
If `φ : ι → (H ≃g H)` is a finite family of automorphisms of `H` such that every ordered pair
`(a, b) ∈ W × W` is mapped `φ i a = b` by the same positive number `k` of indices `i : ι`,
then for any finite graphs `G₁, G₂` and independent sets `U₁ ⊆ V(H ⊠ G₁)` and
`U₂ ⊆ V(Hᶜ ⊠ G₂)`, we have `|U₁| · |U₂| ≤ |W| · α(G₁ ⊠ G₂)`. -/
theorem trans_family_compl_quad_lift
    {W V₁ V₂ ι : Type*} [Fintype W] [Fintype V₁] [Fintype V₂] [Fintype ι]
    [DecidableEq W] [DecidableEq V₁] [DecidableEq V₂] [DecidableEq ι]
    {H : SimpleGraph W} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (φ : ι → (H ≃g H)) (k : ℕ) (hk : 0 < k)
    (htrans : ∀ a b : W, (Finset.univ.filter (fun i : ι => φ i a = b)).card = k)
    (U₁ : Finset (W × V₁)) (hU₁ : (H ⊠ G₁).IsIndepSet (U₁ : Set (W × V₁)))
    (U₂ : Finset (W × V₂)) (hU₂ : (Hᶜ ⊠ G₂).IsIndepSet (U₂ : Set (W × V₂))) :
    U₁.card * U₂.card ≤ Fintype.card W * (G₁ ⊠ G₂).indepNum := by
  classical
  rcases isEmpty_or_nonempty W with hEmpty | hNonempty
  · have hU₁_empty : U₁ = ∅ := by
      ext x
      exact (IsEmpty.false x.1).elim
    simp [hU₁_empty]
  · obtain ⟨w₀⟩ := hNonempty
    have hcard_ι : Fintype.card ι = Fintype.card W * k := by
      calc Fintype.card ι
          = (Finset.univ : Finset ι).card := rfl
        _ = ∑ b : W, (Finset.univ.filter (fun i : ι => φ i w₀ = b)).card :=
            Finset.card_eq_sum_card_fiberwise (f := fun i : ι => φ i w₀)
              (t := Finset.univ) (fun _ _ => Finset.mem_univ _)
        _ = ∑ _b : W, k := Finset.sum_congr rfl fun b _ => htrans w₀ b
        _ = Fintype.card W * k := by rw [Finset.sum_const, Finset.card_univ, smul_eq_mul]
    let fiber : ι → Finset ((W × V₁) × (W × V₂)) := fun i =>
      (U₁ ×ˢ U₂).filter (fun p => φ i p.1.1 = p.2.1)
    let slice : ι → Finset (V₁ × V₂) := fun i =>
      (fiber i).image (fun p => (p.1.2, p.2.2))
    have hslice_inj : ∀ i : ι,
        Set.InjOn (fun p : (W × V₁) × (W × V₂) => (p.1.2, p.2.2))
          ((fiber i : Finset _) : Set _) := by
      intro i p₁ hp₁ p₂ hp₂ hpair
      simp only [fiber, Finset.mem_coe, Finset.mem_filter, Finset.mem_product] at hp₁ hp₂
      have hu : p₁.1.2 = p₂.1.2 := congrArg Prod.fst hpair
      have hv : p₁.2.2 = p₂.2.2 := congrArg (Prod.snd : V₁ × V₂ → V₂) hpair
      have ha : p₁.1.1 = p₂.1.1 := by
        by_contra hne
        by_cases hH : H.Adj p₁.1.1 p₂.1.1
        · have hneq1 : p₁.1 ≠ p₂.1 := fun h => hne (congrArg Prod.fst h)
          have hadj1 : (H ⊠ G₁).Adj p₁.1 p₂.1 :=
            ((eq_or_strongProd_adj (G := H) (H := G₁) (x := p₁.1) (y := p₂.1)).mpr
              ⟨Or.inr hH, Or.inl hu⟩).resolve_left hneq1
          exact hU₁ hp₁.1.1 hp₂.1.1 hneq1 hadj1
        · have hbne : p₁.2.1 ≠ p₂.2.1 := by
            rw [← hp₁.2, ← hp₂.2]
            exact fun h => hne ((φ i).injective h)
          have hHc : Hᶜ.Adj p₁.2.1 p₂.2.1 := by
            refine ⟨hbne, ?_⟩
            rw [← hp₁.2, ← hp₂.2, (φ i).map_rel_iff]
            exact hH
          have hneq2 : p₁.2 ≠ p₂.2 := fun h => hbne (congrArg Prod.fst h)
          have hadj2 : (Hᶜ ⊠ G₂).Adj p₁.2 p₂.2 :=
            ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂) (x := p₁.2) (y := p₂.2)).mpr
              ⟨Or.inr hHc, Or.inl hv⟩).resolve_left hneq2
          exact hU₂ hp₁.1.2 hp₂.1.2 hneq2 hadj2
      have hb : p₁.2.1 = p₂.2.1 := by rw [← hp₁.2, ← hp₂.2, ha]
      exact Prod.ext (Prod.ext ha hu) (Prod.ext hb hv)
    have hslice_indep : ∀ i : ι, (G₁ ⊠ G₂).IsIndepSet (slice i : Set (V₁ × V₂)) := by
      intro i x hx y hy hne hadj
      simp only [slice, fiber, Finset.mem_coe, Finset.mem_image, Finset.mem_filter,
        Finset.mem_product] at hx hy
      rcases hx with ⟨⟨⟨a₁, u₁⟩, ⟨b₁, v₁⟩⟩, ⟨⟨hu₁, hv₁⟩, hb₁⟩, hxy₁⟩
      rcases hy with ⟨⟨⟨a₂, u₂⟩, ⟨b₂, v₂⟩⟩, ⟨⟨hu₂, hv₂⟩, hb₂⟩, hxy₂⟩
      dsimp only at hb₁ hb₂ hxy₁ hxy₂
      subst hxy₁; subst hxy₂
      have hclose := (eq_or_strongProd_adj (G := G₁) (H := G₂)
        (x := (u₁, v₁)) (y := (u₂, v₂))).mp (Or.inr hadj)
      by_cases ha : a₁ = a₂
      · have hb : b₁ = b₂ := by rw [← hb₁, ← hb₂, ha]
        by_cases hu : u₁ = u₂
        · have hv : v₁ ≠ v₂ := fun hv => hne (Prod.ext hu hv)
          have hneq2 : (b₁, v₁) ≠ (b₂, v₂) := fun h => hv (congrArg Prod.snd h)
          have hadj2 : (Hᶜ ⊠ G₂).Adj (b₁, v₁) (b₂, v₂) :=
            ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂)
              (x := (b₁, v₁)) (y := (b₂, v₂))).mpr ⟨Or.inl hb, hclose.2⟩).resolve_left hneq2
          exact hU₂ hv₁ hv₂ hneq2 hadj2
        · have hneq1 : (a₁, u₁) ≠ (a₂, u₂) := fun h => hu (congrArg Prod.snd h)
          have hadj1 : (H ⊠ G₁).Adj (a₁, u₁) (a₂, u₂) :=
            ((eq_or_strongProd_adj (G := H) (H := G₁)
              (x := (a₁, u₁)) (y := (a₂, u₂))).mpr ⟨Or.inl ha, hclose.1⟩).resolve_left hneq1
          exact hU₁ hu₁ hu₂ hneq1 hadj1
      · by_cases hH : H.Adj a₁ a₂
        · have hneq1 : (a₁, u₁) ≠ (a₂, u₂) := fun h => ha (congrArg Prod.fst h)
          have hadj1 : (H ⊠ G₁).Adj (a₁, u₁) (a₂, u₂) :=
            ((eq_or_strongProd_adj (G := H) (H := G₁)
              (x := (a₁, u₁)) (y := (a₂, u₂))).mpr ⟨Or.inr hH, hclose.1⟩).resolve_left hneq1
          exact hU₁ hu₁ hu₂ hneq1 hadj1
        · have hbne : b₁ ≠ b₂ := by
            rw [← hb₁, ← hb₂]
            exact fun h => ha ((φ i).injective h)
          have hHc : Hᶜ.Adj b₁ b₂ := by
            refine ⟨hbne, ?_⟩
            rw [← hb₁, ← hb₂, (φ i).map_rel_iff]
            exact hH
          have hneq2 : (b₁, v₁) ≠ (b₂, v₂) := fun h => hbne (congrArg Prod.fst h)
          have hadj2 : (Hᶜ ⊠ G₂).Adj (b₁, v₁) (b₂, v₂) :=
            ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂)
              (x := (b₁, v₁)) (y := (b₂, v₂))).mpr ⟨Or.inr hHc, hclose.2⟩).resolve_left hneq2
          exact hU₂ hv₁ hv₂ hneq2 hadj2
    have hsum : ∑ i : ι, (slice i).card = U₁.card * U₂.card * k := by
      have hcard_eq : ∀ i : ι, (slice i).card = (fiber i).card :=
        fun i => Finset.card_image_of_injOn (hslice_inj i)
      simp_rw [hcard_eq]
      calc ∑ i : ι, (fiber i).card
          = ∑ i : ι, ∑ p ∈ U₁ ×ˢ U₂, if φ i p.1.1 = p.2.1 then 1 else 0 := by
              refine Finset.sum_congr rfl fun i _ => ?_
              exact Finset.card_filter _ _
        _ = ∑ p ∈ U₁ ×ˢ U₂, ∑ i : ι, if φ i p.1.1 = p.2.1 then 1 else 0 := Finset.sum_comm
        _ = ∑ p ∈ U₁ ×ˢ U₂, k := by
              refine Finset.sum_congr rfl fun p _ => ?_
              rw [← Finset.card_filter]
              exact htrans p.1.1 p.2.1
        _ = U₁.card * U₂.card * k := by
              rw [Finset.sum_const, Finset.card_product, smul_eq_mul]
    have hle : ∑ i : ι, (slice i).card ≤ ∑ _i : ι, (G₁ ⊠ G₂).indepNum :=
      Finset.sum_le_sum fun i _ => (hslice_indep i).card_le_indepNum
    rw [hsum, Finset.sum_const, Finset.card_univ, smul_eq_mul, hcard_ι] at hle
    have hle' : U₁.card * U₂.card * k ≤ Fintype.card W * (G₁ ⊠ G₂).indepNum * k := by
      calc U₁.card * U₂.card * k
          ≤ Fintype.card W * k * (G₁ ⊠ G₂).indepNum := hle
        _ = Fintype.card W * (G₁ ⊠ G₂).indepNum * k := by ring
    exact Nat.le_of_mul_le_mul_right hle' hk

/-- **General Vertex-Transitive Complement Quadratic Lift (`vt_compl_quad_lift`):**
For ANY finite vertex-transitive graph `H` on `W`, any finite graphs `G₁, G₂`, and any
independent sets `U₁ ⊆ V(H ⊠ G₁)` and `U₂ ⊆ V(Hᶜ ⊠ G₂)`:
`|U₁| · |U₂| ≤ |W| · α(G₁ ⊠ G₂)`. -/
theorem vt_compl_quad_lift
    {W V₁ V₂ : Type*} [Fintype W] [Fintype V₁] [Fintype V₂]
    [DecidableEq W] [DecidableEq V₁] [DecidableEq V₂]
    {H : SimpleGraph W} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (hvt : ∀ a b : W, ∃ σ : H ≃g H, σ a = b)
    (U₁ : Finset (W × V₁)) (hU₁ : (H ⊠ G₁).IsIndepSet (U₁ : Set (W × V₁)))
    (U₂ : Finset (W × V₂)) (hU₂ : (Hᶜ ⊠ G₂).IsIndepSet (U₂ : Set (W × V₂))) :
    U₁.card * U₂.card ≤ Fintype.card W * (G₁ ⊠ G₂).indepNum := by
  classical
  rcases isEmpty_or_nonempty W with hEmpty | hNonempty
  · have hU₁_empty : U₁ = ∅ := by
      ext x
      exact (IsEmpty.false x.1).elim
    simp [hU₁_empty]
  · obtain ⟨w₀⟩ := hNonempty
    let AutH := { e : Equiv.Perm W // ∀ x y, H.Adj (e x) (e y) ↔ H.Adj x y }
    let φ : AutH → (H ≃g H) := fun i =>
      { toEquiv := i.1
        map_rel_iff' := fun {x y} => i.2 x y }
    let S₀ : Finset AutH := Finset.univ.filter (fun i : AutH => φ i w₀ = w₀)
    have hid : (⟨Equiv.refl W, fun _ _ => Iff.rfl⟩ : AutH) ∈ S₀ := by
      simp [S₀, φ]
    have hk : 0 < S₀.card := Finset.card_pos.mpr ⟨_, hid⟩
    have htrans : ∀ a b : W,
        (Finset.univ.filter (fun i : AutH => φ i a = b)).card = S₀.card := by
      intro a b
      obtain ⟨τ₁, hτ₁⟩ := hvt w₀ a
      obtain ⟨τ₂, hτ₂⟩ := hvt w₀ b
      symm
      refine Finset.card_bij
        (fun i _ => ⟨(τ₁.toEquiv.symm.trans i.1).trans τ₂.toEquiv, by
          intro x y
          change H.Adj (τ₂ (i.1 (τ₁.symm x))) (τ₂ (i.1 (τ₁.symm y))) ↔ H.Adj x y
          rw [τ₂.map_rel_iff, i.2, τ₁.symm.map_rel_iff]⟩)
        ?_ ?_ ?_
      · intro i hi
        simp only [S₀, φ, Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢
        change i.1 w₀ = w₀ at hi
        change τ₂ (i.1 (τ₁.symm a)) = b
        have hinv : τ₁.symm a = w₀ := by
          rw [← hτ₁]
          exact τ₁.symm_apply_apply w₀
        rw [hinv, hi, hτ₂]
      · intro i₁ _ i₂ _ heq
        apply Subtype.ext
        have hval := congrArg Subtype.val heq
        ext x
        have hx := Equiv.congr_fun hval (τ₁ x)
        change τ₂ (i₁.1 (τ₁.symm (τ₁ x))) = τ₂ (i₂.1 (τ₁.symm (τ₁ x))) at hx
        rw [τ₁.symm_apply_apply] at hx
        exact τ₂.injective hx
      · intro j hj
        simp only [φ, Finset.mem_filter, Finset.mem_univ, true_and] at hj
        change j.1 a = b at hj
        let pre : AutH := ⟨(τ₁.toEquiv.trans j.1).trans τ₂.toEquiv.symm, by
          intro x y
          change H.Adj (τ₂.symm (j.1 (τ₁ x))) (τ₂.symm (j.1 (τ₁ y))) ↔ H.Adj x y
          rw [τ₂.symm.map_rel_iff, j.2, τ₁.map_rel_iff]⟩
        refine ⟨pre, ?_, ?_⟩
        · simp only [S₀, φ, pre, Finset.mem_filter, Finset.mem_univ, true_and]
          change τ₂.symm (j.1 (τ₁ w₀)) = w₀
          rw [hτ₁, hj, ← hτ₂]
          exact τ₂.symm_apply_apply w₀
        · apply Subtype.ext
          ext x
          simp [pre]
    exact trans_family_compl_quad_lift φ S₀.card hk htrans U₁ hU₁ U₂ hU₂

/-- Helper isomorphism `(H₁ ⊠ G) ≃g (H₂ ⊠ G)` from `H₁ ≃g H₂`. -/
private def strongProdLeftIso {W₁ W₂ V : Type*}
    {H₁ : SimpleGraph W₁} {H₂ : SimpleGraph W₂} (G : SimpleGraph V) (e : H₁ ≃g H₂) :
    (H₁ ⊠ G) ≃g (H₂ ⊠ G) where
  toEquiv := Equiv.prodCongr e.toEquiv (Equiv.refl V)
  map_rel_iff' := by
    intro ⟨a, b⟩ ⟨a', b'⟩
    simp only [strongProd_adj, Equiv.prodCongr_apply, Equiv.refl_apply, Prod.map_apply,
      ne_eq, Prod.mk.injEq]
    change (¬ (e a = e a' ∧ b = b') ∧ (e a = e a' ∨ H₂.Adj (e a) (e a')) ∧
        (b = b' ∨ G.Adj b b')) ↔ _
    rw [e.injective.eq_iff, e.map_rel_iff]

/-- **General Vertex-Transitive Self-Complementary Heterogeneous Quadratic Lift:**
If `H` is vertex-transitive and self-complementary (`ψ : H ≃g Hᶜ`), then for any finite
graphs `G₁, G₂` and independent sets `U₁ ⊆ V(H ⊠ G₁)` and `U₂ ⊆ V(H ⊠ G₂)`:
`|U₁| · |U₂| ≤ |W| · α(G₁ ⊠ G₂)`. -/
theorem vt_self_compl_het_quad_lift
    {W V₁ V₂ : Type*} [Fintype W] [Fintype V₁] [Fintype V₂]
    [DecidableEq W] [DecidableEq V₁] [DecidableEq V₂]
    {H : SimpleGraph W} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (hvt : ∀ a b : W, ∃ σ : H ≃g H, σ a = b)
    (ψ : H ≃g Hᶜ)
    (U₁ : Finset (W × V₁)) (hU₁ : (H ⊠ G₁).IsIndepSet (U₁ : Set (W × V₁)))
    (U₂ : Finset (W × V₂)) (hU₂ : (H ⊠ G₂).IsIndepSet (U₂ : Set (W × V₂))) :
    U₁.card * U₂.card ≤ Fintype.card W * (G₁ ⊠ G₂).indepNum := by
  classical
  let e₂ : (H ⊠ G₂) ≃g (Hᶜ ⊠ G₂) := strongProdLeftIso G₂ ψ
  let U₂' : Finset (W × V₂) := U₂.map e₂.toEquiv.toEmbedding
  have hU₂' : (Hᶜ ⊠ G₂).IsIndepSet (U₂' : Set (W × V₂)) := isIndepSet_map_iso e₂ hU₂
  have h := vt_compl_quad_lift hvt U₁ hU₁ U₂' hU₂'
  simpa [U₂', Finset.card_map] using h

/-- **General Vertex-Transitive Self-Complementary Homogeneous Quadratic Lift:**
If `H` is vertex-transitive and self-complementary (`ψ : H ≃g Hᶜ`), then for any finite
graph `G` and independent set `U ⊆ V(H ⊠ G)`: `|U|² ≤ |W| · α(G ⊠ G)`. -/
theorem vt_self_compl_quad_lift
    {W V : Type*} [Fintype W] [Fintype V] [DecidableEq W] [DecidableEq V]
    {H : SimpleGraph W} {G : SimpleGraph V}
    (hvt : ∀ a b : W, ∃ σ : H ≃g H, σ a = b)
    (ψ : H ≃g Hᶜ)
    (U : Finset (W × V)) (hU : (H ⊠ G).IsIndepSet (U : Set (W × V))) :
    U.card ^ 2 ≤ Fintype.card W * (G ⊠ G).indepNum := by
  rw [sq]
  exact vt_self_compl_het_quad_lift hvt ψ U hU U hU

/-! ## Section 2: Paley Graphs (`p = 5, 13, 17, 29`) & `C₇`/`C₇ᶜ` Specializations -/

/-- Paley graph on `ZMod p` whenever `-1` is a square in `ZMod p` (e.g. any prime `p ≡ 1 [MOD 4]`):
two distinct vertices `x, y : ZMod p` are adjacent iff `y - x` is a square in `ZMod p`. -/
def paleyGraph (p : ℕ) (hneg1 : ∃ i : ZMod p, i * i = -1) : SimpleGraph (ZMod p) where
  Adj x y := x ≠ y ∧ ∃ t : ZMod p, t * t = y - x
  symm := ⟨by
    intro x y ⟨hne, t, ht⟩
    rcases hneg1 with ⟨i, hi⟩
    refine ⟨hne.symm, i * t, ?_⟩
    calc (i * t) * (i * t) = (i * i) * (t * t) := by ring
      _ = (-1) * (y - x) := by rw [hi, ht]
      _ = x - y := by ring⟩
  loopless := ⟨fun _ h => h.1 rfl⟩

instance instDecidableRelPaleyGraph (p : ℕ) [NeZero p] (hneg1 : ∃ i : ZMod p, i * i = -1) :
    DecidableRel (paleyGraph p hneg1).Adj := fun x y =>
  inferInstanceAs (Decidable (x ≠ y ∧ ∃ t : ZMod p, t * t = y - x))

/-- Every `paleyGraph p` is vertex-transitive via additive translations `x ↦ x + c`. -/
theorem paleyGraph_vt (p : ℕ) (hneg1 : ∃ i : ZMod p, i * i = -1) :
    ∀ a b : ZMod p, ∃ σ : paleyGraph p hneg1 ≃g paleyGraph p hneg1, σ a = b := by
  intro a b
  let c : ZMod p := b - a
  refine ⟨{
    toEquiv :=
      { toFun := fun x => x + c
        invFun := fun x => x - c
        left_inv := fun x => by ring
        right_inv := fun x => by ring }
    map_rel_iff' := by
      intro x y
      simp only [paleyGraph, Equiv.coe_fn_mk, ne_eq]
      constructor
      · intro ⟨hne, t, ht⟩
        refine ⟨fun h => hne (by rw [h]), t, ?_⟩
        calc t * t = (y + c) - (x + c) := ht
          _ = y - x := by ring
      · intro ⟨hne, t, ht⟩
        refine ⟨fun h => hne (add_right_cancel h), t, ?_⟩
        calc t * t = y - x := ht
          _ = (y + c) - (x + c) := by ring
  }, by simp [c]⟩

/-- A quadratic non-residue unit `g ∈ (ZMod p)ˣ` yields a self-complement isomorphism
`paleyGraph p ≃g (paleyGraph p)ᶜ`. -/
def paleyGraphSelfCompl (p : ℕ) (hneg1 : ∃ i : ZMod p, i * i = -1)
    (g ginv : ZMod p) (hginv : g * ginv = 1)
    (hnonres : ∀ d : ZMod p, d ≠ 0 → ((∃ t : ZMod p, t * t = g * d) ↔ ¬ (∃ t : ZMod p, t * t = d))) :
    paleyGraph p hneg1 ≃g (paleyGraph p hneg1)ᶜ where
  toEquiv :=
    { toFun := fun x => g * x
      invFun := fun x => ginv * x
      left_inv := fun x => by
        calc ginv * (g * x) = (g * ginv) * x := by ring
          _ = 1 * x := by rw [hginv]
          _ = x := one_mul x
      right_inv := fun x => by
        calc g * (ginv * x) = (g * ginv) * x := by ring
          _ = 1 * x := by rw [hginv]
          _ = x := one_mul x }
  map_rel_iff' := by
    intro x y
    change (g * x ≠ g * y ∧ ¬ (g * x ≠ g * y ∧ ∃ t : ZMod p, t * t = g * y - g * x)) ↔
      (x ≠ y ∧ ∃ t : ZMod p, t * t = y - x)
    have hmul_inj : g * x = g * y ↔ x = y := by
      constructor
      · intro h
        have h' := congrArg (fun z => ginv * z) h
        calc x = (g * ginv) * x := by rw [hginv, one_mul]
          _ = ginv * (g * x) := by ring
          _ = ginv * (g * y) := h'
          _ = (g * ginv) * y := by ring
          _ = y := by rw [hginv, one_mul]
      · intro h; rw [h]
    constructor
    · intro ⟨hne, hnot⟩
      have hxy : x ≠ y := fun h => hne (hmul_inj.mpr h)
      have hsub : y - x ≠ 0 := sub_ne_zero.mpr hxy.symm
      have hnosq : ¬ (∃ t : ZMod p, t * t = g * (y - x)) := by
        intro hsq
        apply hnot
        refine ⟨hne, ?_⟩
        simpa [mul_sub] using hsq
      exact ⟨hxy, not_not.mp ((hnonres (y - x) hsub).not.mp hnosq)⟩
    · intro ⟨hxy, hsq⟩
      have hne : g * x ≠ g * y := fun h => hxy (hmul_inj.mp h)
      have hsub : y - x ≠ 0 := sub_ne_zero.mpr hxy.symm
      refine ⟨hne, fun ⟨_, hgsq⟩ => ?_⟩
      have hgsq' : ∃ t : ZMod p, t * t = g * (y - x) := by
        simpa [mul_sub] using hgsq
      exact ((hnonres (y - x) hsub).mp hgsq') hsq

/-- **General Paley Heterogeneous Quadratic Lift:** `|U₁| · |U₂| ≤ p · α(G₁ ⊠ G₂)`. -/
theorem paley_het_quad_lift {p : ℕ} [NeZero p]
    (hneg1 : ∃ i : ZMod p, i * i = -1)
    (g ginv : ZMod p) (hginv : g * ginv = 1)
    (hnonres : ∀ d : ZMod p, d ≠ 0 → ((∃ t : ZMod p, t * t = g * d) ↔ ¬ (∃ t : ZMod p, t * t = d)))
    {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂] [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod p × V₁)) (hU₁ : (paleyGraph p hneg1 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod p × V₁)))
    (U₂ : Finset (ZMod p × V₂)) (hU₂ : (paleyGraph p hneg1 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod p × V₂))) :
    U₁.card * U₂.card ≤ p * (G₁ ⊠ G₂).indepNum := by
  have h := vt_self_compl_het_quad_lift (paleyGraph_vt p hneg1)
    (paleyGraphSelfCompl p hneg1 g ginv hginv hnonres) U₁ hU₁ U₂ hU₂
  simpa only [ZMod.card] using h

/-- **General Paley Homogeneous Quadratic Lift:** `|U|² ≤ p · α(G ⊠ G)`. -/
theorem paley_quad_lift {p : ℕ} [NeZero p]
    (hneg1 : ∃ i : ZMod p, i * i = -1)
    (g ginv : ZMod p) (hginv : g * ginv = 1)
    (hnonres : ∀ d : ZMod p, d ≠ 0 → ((∃ t : ZMod p, t * t = g * d) ↔ ¬ (∃ t : ZMod p, t * t = d)))
    {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod p × V)) (hU : (paleyGraph p hneg1 ⊠ G).IsIndepSet (U : Set (ZMod p × V))) :
    U.card ^ 2 ≤ p * (G ⊠ G).indepNum := by
  rw [sq]
  exact paley_het_quad_lift hneg1 g ginv hginv hnonres U hU U hU

/-! ### Explicit Certified Instances: `Paley(5)`, `Paley(13)`, `Paley(17)`, `Paley(29)` & `C₇/C₇ᶜ` -/

theorem neg1_sq_mod5 : ∃ i : ZMod 5, i * i = -1 := ⟨2, by decide⟩
theorem neg1_sq_mod13 : ∃ i : ZMod 13, i * i = -1 := ⟨5, by decide⟩
theorem neg1_sq_mod17 : ∃ i : ZMod 17, i * i = -1 := ⟨4, by decide⟩
theorem neg1_sq_mod29 : ∃ i : ZMod 29, i * i = -1 := ⟨12, by decide⟩

abbrev Paley5 : SimpleGraph (ZMod 5) := paleyGraph 5 neg1_sq_mod5
abbrev Paley13 : SimpleGraph (ZMod 13) := paleyGraph 13 neg1_sq_mod13
abbrev Paley17 : SimpleGraph (ZMod 17) := paleyGraph 17 neg1_sq_mod17
abbrev Paley29 : SimpleGraph (ZMod 29) := paleyGraph 29 neg1_sq_mod29

private theorem nonres_mod5 :
    ∀ d : ZMod 5, d ≠ 0 → ((∃ t : ZMod 5, t * t = 2 * d) ↔ ¬ (∃ t : ZMod 5, t * t = d)) := by
  decide

private theorem nonres_mod13 :
    ∀ d : ZMod 13, d ≠ 0 → ((∃ t : ZMod 13, t * t = 2 * d) ↔ ¬ (∃ t : ZMod 13, t * t = d)) := by
  decide

private theorem nonres_mod17 :
    ∀ d : ZMod 17, d ≠ 0 → ((∃ t : ZMod 17, t * t = 3 * d) ↔ ¬ (∃ t : ZMod 17, t * t = d)) := by
  decide

private theorem nonres_mod29 :
    ∀ d : ZMod 29, d ≠ 0 → ((∃ t : ZMod 29, t * t = 2 * d) ↔ ¬ (∃ t : ZMod 29, t * t = d)) := by
  decide

/-- `Paley(5) ≃g C₅`. -/
def paley5IsoCycleGraph5 : Paley5 ≃g SimpleGraph.cycleGraph 5 where
  toEquiv := (ZMod.finEquiv 5).symm.toEquiv
  map_rel_iff' := by
    intro a b
    revert a b
    decide

theorem paley5_het_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod 5 × V₁)) (hU₁ : (Paley5 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod 5 × V₁)))
    (U₂ : Finset (ZMod 5 × V₂)) (hU₂ : (Paley5 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod 5 × V₂))) :
    U₁.card * U₂.card ≤ 5 * (G₁ ⊠ G₂).indepNum :=
  paley_het_quad_lift neg1_sq_mod5 2 3 (by decide) nonres_mod5 U₁ hU₁ U₂ hU₂

theorem paley5_quad_lift {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod 5 × V)) (hU : (Paley5 ⊠ G).IsIndepSet (U : Set (ZMod 5 × V))) :
    U.card ^ 2 ≤ 5 * (G ⊠ G).indepNum :=
  paley_quad_lift neg1_sq_mod5 2 3 (by decide) nonres_mod5 U hU

theorem paley13_het_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod 13 × V₁)) (hU₁ : (Paley13 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod 13 × V₁)))
    (U₂ : Finset (ZMod 13 × V₂)) (hU₂ : (Paley13 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod 13 × V₂))) :
    U₁.card * U₂.card ≤ 13 * (G₁ ⊠ G₂).indepNum :=
  paley_het_quad_lift neg1_sq_mod13 2 7 (by decide) nonres_mod13 U₁ hU₁ U₂ hU₂

theorem paley13_quad_lift {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod 13 × V)) (hU : (Paley13 ⊠ G).IsIndepSet (U : Set (ZMod 13 × V))) :
    U.card ^ 2 ≤ 13 * (G ⊠ G).indepNum :=
  paley_quad_lift neg1_sq_mod13 2 7 (by decide) nonres_mod13 U hU

theorem paley17_het_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod 17 × V₁)) (hU₁ : (Paley17 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod 17 × V₁)))
    (U₂ : Finset (ZMod 17 × V₂)) (hU₂ : (Paley17 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod 17 × V₂))) :
    U₁.card * U₂.card ≤ 17 * (G₁ ⊠ G₂).indepNum :=
  paley_het_quad_lift neg1_sq_mod17 3 6 (by decide) nonres_mod17 U₁ hU₁ U₂ hU₂

theorem paley17_quad_lift {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod 17 × V)) (hU : (Paley17 ⊠ G).IsIndepSet (U : Set (ZMod 17 × V))) :
    U.card ^ 2 ≤ 17 * (G ⊠ G).indepNum :=
  paley_quad_lift neg1_sq_mod17 3 6 (by decide) nonres_mod17 U hU

theorem paley29_het_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod 29 × V₁)) (hU₁ : (Paley29 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod 29 × V₁)))
    (U₂ : Finset (ZMod 29 × V₂)) (hU₂ : (Paley29 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod 29 × V₂))) :
    U₁.card * U₂.card ≤ 29 * (G₁ ⊠ G₂).indepNum :=
  paley_het_quad_lift neg1_sq_mod29 2 15 (by decide) nonres_mod29 U₁ hU₁ U₂ hU₂

theorem paley29_quad_lift {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod 29 × V)) (hU : (Paley29 ⊠ G).IsIndepSet (U : Set (ZMod 29 × V))) :
    U.card ^ 2 ≤ 29 * (G ⊠ G).indepNum :=
  paley_quad_lift neg1_sq_mod29 2 15 (by decide) nonres_mod29 U hU

/-- `C₇` is vertex-transitive via cyclic translation on `ZMod 7`. -/
theorem c7_vt : ∀ a b : ZMod 7, ∃ σ : C7 ≃g C7, σ a = b := by
  intro a b
  let c : ZMod 7 := b - a
  have hstep : ∀ x y s : ZMod 7, C7.Adj (x + s) (y + s) ↔ C7.Adj x y := by
    intro x y s; revert x y s; decide
  refine ⟨{
    toEquiv :=
      { toFun := fun x => x + c
        invFun := fun x => x - c
        left_inv := fun x => by ring
        right_inv := fun x => by ring }
    map_rel_iff' := fun {x y} => hstep x y c
  }, by simp [c]⟩

/-- **`C₇ / C₇ᶜ` Heterogeneous Complement Quadratic Lift:**
For any finite graphs `G₁, G₂` and independent sets `U₁ ⊆ V(C₇ ⊠ G₁)` and
`U₂ ⊆ V(C₇ᶜ ⊠ G₂)`: `|U₁| · |U₂| ≤ 7 · α(G₁ ⊠ G₂)`. -/
theorem c7_compl_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂] {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (Fin 7 × V₁))
    (hU₁ : (SimpleGraph.cycleGraph 7 ⊠ G₁).IsIndepSet (U₁ : Set (Fin 7 × V₁)))
    (U₂ : Finset (Fin 7 × V₂))
    (hU₂ : ((SimpleGraph.cycleGraph 7)ᶜ ⊠ G₂).IsIndepSet (U₂ : Set (Fin 7 × V₂))) :
    U₁.card * U₂.card ≤ 7 * (G₁ ⊠ G₂).indepNum := by
  classical
  let e₁ : (C7 ⊠ G₁) ≃g (SimpleGraph.cycleGraph 7 ⊠ G₁) :=
    strongProdLeftIso G₁ c7IsoCycleGraph
  let e₂ : (C7ᶜ ⊠ G₂) ≃g ((SimpleGraph.cycleGraph 7)ᶜ ⊠ G₂) :=
    strongProdLeftIso G₂ (isoCompl c7IsoCycleGraph)
  let U₁' : Finset (ZMod 7 × V₁) := U₁.map e₁.symm.toEquiv.toEmbedding
  let U₂' : Finset (ZMod 7 × V₂) := U₂.map e₂.symm.toEquiv.toEmbedding
  have hU₁' : (C7 ⊠ G₁).IsIndepSet (U₁' : Set (ZMod 7 × V₁)) :=
    isIndepSet_map_iso e₁.symm hU₁
  have hU₂' : (C7ᶜ ⊠ G₂).IsIndepSet (U₂' : Set (ZMod 7 × V₂)) :=
    isIndepSet_map_iso e₂.symm hU₂
  have h := vt_compl_quad_lift c7_vt U₁' hU₁' U₂' hU₂'
  simpa only [U₁', U₂', Finset.card_map, ZMod.card] using h

/-- **Single-Automorphism Fiber-Sum Complement Quadratic Lift (`fiber_compl_quad_lift`):**
For ANY finite simple graph `H` (not even necessarily vertex-transitive!), any automorphism
`σ : H ≃g H`, any finite graphs `G₁, G₂`, and independent sets `U₁ ⊆ V(H ⊠ G₁)` and
`U₂ ⊆ V(Hᶜ ⊠ G₂)`, the exact fiber cross-correlation satisfies:
`∑ x : W, |U₁ ∩ ({x} × V₁)| · |U₂ ∩ ({σ x} × V₂)| ≤ α(G₁ ⊠ G₂)`. -/
theorem fiber_compl_quad_lift
    {W V₁ V₂ : Type*} [Fintype W] [Fintype V₁] [Fintype V₂]
    [DecidableEq W] [DecidableEq V₁] [DecidableEq V₂]
    {H : SimpleGraph W} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (σ : H ≃g H)
    (U₁ : Finset (W × V₁)) (hU₁ : (H ⊠ G₁).IsIndepSet (U₁ : Set (W × V₁)))
    (U₂ : Finset (W × V₂)) (hU₂ : (Hᶜ ⊠ G₂).IsIndepSet (U₂ : Set (W × V₂))) :
    ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂.filter (fun q => q.1 = σ x)).card ≤
      (G₁ ⊠ G₂).indepNum := by
  let fiber : Finset ((W × V₁) × (W × V₂)) := (U₁ ×ˢ U₂).filter (fun p => σ p.1.1 = p.2.1)
  let slice : Finset (V₁ × V₂) := fiber.image (fun p => (p.1.2, p.2.2))
  have hslice_inj :
      Set.InjOn (fun p : (W × V₁) × (W × V₂) => (p.1.2, p.2.2)) ((fiber : Finset _) : Set _) := by
    intro p₁ hp₁ p₂ hp₂ hpair
    simp only [fiber, Finset.mem_coe, Finset.mem_filter, Finset.mem_product] at hp₁ hp₂
    have hu : p₁.1.2 = p₂.1.2 := congrArg Prod.fst hpair
    have hv : p₁.2.2 = p₂.2.2 := congrArg (Prod.snd : V₁ × V₂ → V₂) hpair
    have ha : p₁.1.1 = p₂.1.1 := by
      by_contra hne
      by_cases hH : H.Adj p₁.1.1 p₂.1.1
      · have hneq1 : p₁.1 ≠ p₂.1 := fun h => hne (congrArg Prod.fst h)
        have hadj1 : (H ⊠ G₁).Adj p₁.1 p₂.1 :=
          ((eq_or_strongProd_adj (G := H) (H := G₁) (x := p₁.1) (y := p₂.1)).mpr
            ⟨Or.inr hH, Or.inl hu⟩).resolve_left hneq1
        exact hU₁ hp₁.1.1 hp₂.1.1 hneq1 hadj1
      · have hbne : p₁.2.1 ≠ p₂.2.1 := by
          rw [← hp₁.2, ← hp₂.2]
          exact fun h => hne (σ.injective h)
        have hHc : Hᶜ.Adj p₁.2.1 p₂.2.1 := by
          refine ⟨hbne, ?_⟩
          rw [← hp₁.2, ← hp₂.2, σ.map_rel_iff]
          exact hH
        have hneq2 : p₁.2 ≠ p₂.2 := fun h => hbne (congrArg Prod.fst h)
        have hadj2 : (Hᶜ ⊠ G₂).Adj p₁.2 p₂.2 :=
          ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂) (x := p₁.2) (y := p₂.2)).mpr
            ⟨Or.inr hHc, Or.inl hv⟩).resolve_left hneq2
        exact hU₂ hp₁.1.2 hp₂.1.2 hneq2 hadj2
    have hb : p₁.2.1 = p₂.2.1 := by rw [← hp₁.2, ← hp₂.2, ha]
    exact Prod.ext (Prod.ext ha hu) (Prod.ext hb hv)
  have hslice_indep : (G₁ ⊠ G₂).IsIndepSet (slice : Set (V₁ × V₂)) := by
    intro x hx y hy hne hadj
    simp only [slice, fiber, Finset.mem_coe, Finset.mem_image, Finset.mem_filter,
      Finset.mem_product] at hx hy
    rcases hx with ⟨⟨⟨a₁, u₁⟩, ⟨b₁, v₁⟩⟩, ⟨⟨hu₁, hv₁⟩, hb₁⟩, hxy₁⟩
    rcases hy with ⟨⟨⟨a₂, u₂⟩, ⟨b₂, v₂⟩⟩, ⟨⟨hu₂, hv₂⟩, hb₂⟩, hxy₂⟩
    dsimp only at hb₁ hb₂ hxy₁ hxy₂
    subst hxy₁; subst hxy₂
    have hclose := (eq_or_strongProd_adj (G := G₁) (H := G₂)
      (x := (u₁, v₁)) (y := (u₂, v₂))).mp (Or.inr hadj)
    by_cases ha : a₁ = a₂
    · have hb : b₁ = b₂ := by rw [← hb₁, ← hb₂, ha]
      by_cases hu : u₁ = u₂
      · have hv : v₁ ≠ v₂ := fun hv => hne (Prod.ext hu hv)
        have hneq2 : (b₁, v₁) ≠ (b₂, v₂) := fun h => hv (congrArg Prod.snd h)
        have hadj2 : (Hᶜ ⊠ G₂).Adj (b₁, v₁) (b₂, v₂) :=
          ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂)
            (x := (b₁, v₁)) (y := (b₂, v₂))).mpr ⟨Or.inl hb, hclose.2⟩).resolve_left hneq2
        exact hU₂ hv₁ hv₂ hneq2 hadj2
      · have hneq1 : (a₁, u₁) ≠ (a₂, u₂) := fun h => hu (congrArg Prod.snd h)
        have hadj1 : (H ⊠ G₁).Adj (a₁, u₁) (a₂, u₂) :=
          ((eq_or_strongProd_adj (G := H) (H := G₁)
            (x := (a₁, u₁)) (y := (a₂, u₂))).mpr ⟨Or.inl ha, hclose.1⟩).resolve_left hneq1
        exact hU₁ hu₁ hu₂ hneq1 hadj1
    · by_cases hH : H.Adj a₁ a₂
      · have hneq1 : (a₁, u₁) ≠ (a₂, u₂) := fun h => ha (congrArg Prod.fst h)
        have hadj1 : (H ⊠ G₁).Adj (a₁, u₁) (a₂, u₂) :=
          ((eq_or_strongProd_adj (G := H) (H := G₁)
            (x := (a₁, u₁)) (y := (a₂, u₂))).mpr ⟨Or.inr hH, hclose.1⟩).resolve_left hneq1
        exact hU₁ hu₁ hu₂ hneq1 hadj1
      · have hbne : b₁ ≠ b₂ := by
          rw [← hb₁, ← hb₂]
          exact fun h => ha (σ.injective h)
        have hHc : Hᶜ.Adj b₁ b₂ := by
          refine ⟨hbne, ?_⟩
          rw [← hb₁, ← hb₂, σ.map_rel_iff]
          exact hH
        have hneq2 : (b₁, v₁) ≠ (b₂, v₂) := fun h => hbne (congrArg Prod.fst h)
        have hadj2 : (Hᶜ ⊠ G₂).Adj (b₁, v₁) (b₂, v₂) :=
          ((eq_or_strongProd_adj (G := Hᶜ) (H := G₂)
            (x := (b₁, v₁)) (y := (b₂, v₂))).mpr ⟨Or.inr hHc, hclose.2⟩).resolve_left hneq2
        exact hU₂ hv₁ hv₂ hneq2 hadj2
  have hfib_eq : ∀ x : W,
      fiber.filter (fun p => p.1.1 = x) =
        (U₁.filter (fun p => p.1 = x)) ×ˢ (U₂.filter (fun q => q.1 = σ x)) := by
    intro x
    ext ⟨p, q⟩
    simp only [fiber, Finset.mem_filter, Finset.mem_product]
    constructor
    · rintro ⟨⟨⟨hp, hq⟩, hσ⟩, rfl⟩
      exact ⟨⟨hp, rfl⟩, ⟨hq, hσ.symm⟩⟩
    · rintro ⟨⟨hp, rfl⟩, ⟨hq, hqeq⟩⟩
      exact ⟨⟨⟨hp, hq⟩, hqeq.symm⟩, rfl⟩
  have hcard_fiber : fiber.card =
      ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂.filter (fun q => q.1 = σ x)).card := by
    have hfw := Finset.card_eq_sum_card_fiberwise (s := fiber) (t := (Finset.univ : Finset W))
      (f := fun p => p.1.1) (fun _ _ => Finset.mem_univ _)
    rw [hfw]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [hfib_eq x, Finset.card_product]
  calc ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂.filter (fun q => q.1 = σ x)).card
      = fiber.card := hcard_fiber.symm
    _ = slice.card := (Finset.card_image_of_injOn hslice_inj).symm
    _ ≤ (G₁ ⊠ G₂).indepNum := hslice_indep.card_le_indepNum

/-- **Single Anti-Automorphism Self-Complementary Fiber-Sum Lift (`fiber_self_compl_quad_lift`):**
For any `ψ : H ≃g Hᶜ` and independent sets `U₁ ⊆ V(H ⊠ G₁)`, `U₂ ⊆ V(H ⊠ G₂)`:
`∑ x : W, |U₁_x| · |U₂_{ψ.symm x}| ≤ α(G₁ ⊠ G₂)`.
Captures the exact unbalanced slice-variance bonus `Q_{r,c}(u) = ∑_x u_x u_{rx+c}` for all Paley
and `C₅` catalysts (`c₀² + (c₁+c₄)(c₂+c₃)` on `C₅`). -/
theorem fiber_self_compl_quad_lift
    {W V₁ V₂ : Type*} [Fintype W] [Fintype V₁] [Fintype V₂]
    [DecidableEq W] [DecidableEq V₁] [DecidableEq V₂]
    {H : SimpleGraph W} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (ψ : H ≃g Hᶜ)
    (U₁ : Finset (W × V₁)) (hU₁ : (H ⊠ G₁).IsIndepSet (U₁ : Set (W × V₁)))
    (U₂ : Finset (W × V₂)) (hU₂ : (H ⊠ G₂).IsIndepSet (U₂ : Set (W × V₂))) :
    ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂.filter (fun q => q.1 = ψ.symm x)).card ≤
      (G₁ ⊠ G₂).indepNum := by
  let e₂ : (H ⊠ G₂) ≃g (Hᶜ ⊠ G₂) := strongProdLeftIso G₂ ψ
  let U₂' : Finset (W × V₂) := U₂.map e₂.toEquiv.toEmbedding
  have hU₂' : (Hᶜ ⊠ G₂).IsIndepSet (U₂' : Set (W × V₂)) := isIndepSet_map_iso e₂ hU₂
  have h := fiber_compl_quad_lift SimpleGraph.Iso.refl U₁ hU₁ U₂' hU₂'
  have hcard : ∀ x : W,
      (U₂'.filter (fun q => q.1 = x)).card = (U₂.filter (fun q => q.1 = ψ.symm x)).card := by
    intro x
    refine Finset.card_bij (fun q _ => (ψ.symm q.1, q.2)) ?_ ?_ ?_
    · intro q hq
      simp only [U₂', e₂, strongProdLeftIso, Finset.mem_filter, Finset.mem_map,
        Equiv.coe_toEmbedding, Equiv.prodCongr_apply] at hq ⊢
      rcases hq with ⟨⟨⟨a, v⟩, hav, rfl⟩, ha⟩
      rw [← ha]
      exact ⟨by simpa [ψ.symm_apply_apply] using hav, rfl⟩
    · intro q₁ _ q₂ _ heq
      have h12 := Prod.mk.inj heq
      exact Prod.ext (ψ.symm.injective h12.1) h12.2
    · intro r hr
      simp only [U₂', e₂, strongProdLeftIso, Finset.mem_filter, Finset.mem_map,
        Equiv.coe_toEmbedding, Equiv.prodCongr_apply] at hr ⊢
      refine ⟨(ψ r.1, r.2), ⟨⟨r, hr.1, rfl⟩, ?_⟩, ?_⟩
      · dsimp only
        rw [hr.2]
        exact ψ.apply_symm_apply x
      · exact Prod.ext (ψ.symm_apply_apply r.1) rfl
  have hsum_eq :
      ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂'.filter (fun q => q.1 = (SimpleGraph.Iso.refl : H ≃g H) x)).card =
      ∑ x : W, (U₁.filter (fun p => p.1 = x)).card * (U₂.filter (fun q => q.1 = ψ.symm x)).card := by
    refine Finset.sum_congr rfl fun x _ => ?_
    change (U₁.filter (fun p => p.1 = x)).card * (U₂'.filter (fun q => q.1 = x)).card = _
    rw [hcard x]
  rw [← hsum_eq]
  exact h

/-- **Exact `C₅` Unbalanced Quadratic Factorization (`c5_unbalanced_quad_lift`):**
For any independent set `U ⊆ V(Paley5 ⊠ G)` with slice counts `c k = |U_k|` and any shift `k`:
`c k ^ 2 + (c (k + 1) + c (k + 4)) * (c (k + 2) + c (k + 3)) ≤ α(G ⊠ G)`. -/
theorem c5_unbalanced_quad_lift {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V}
    (U : Finset (ZMod 5 × V)) (hU : (Paley5 ⊠ G).IsIndepSet (U : Set (ZMod 5 × V)))
    (k : ZMod 5) :
    let c : ZMod 5 → ℕ := fun x => (U.filter (fun p => p.1 = x)).card
    c k ^ 2 + (c (k + 1) + c (k + 4)) * (c (k + 2) + c (k + 3)) ≤ (G ⊠ G).indepNum := by
  let ψ0 : Paley5 ≃g Paley5ᶜ := paleyGraphSelfCompl 5 neg1_sq_mod5 2 3 (by decide) nonres_mod5
  let τ1 : Paley5 ≃g Paley5 :=
    { toEquiv :=
        { toFun := fun x => x - k
          invFun := fun x => x + k
          left_inv := fun x => by ring
          right_inv := fun x => by ring }
      map_rel_iff' := by
        intro x y
        simp only [Paley5, paleyGraph, Equiv.coe_fn_mk, ne_eq]
        constructor
        · intro ⟨hne, t, ht⟩
          refine ⟨fun h => hne (by rw [h]), t, ?_⟩
          calc t * t = (y - k) - (x - k) := ht
            _ = y - x := by ring
        · intro ⟨hne, t, ht⟩
          refine ⟨fun h => hne (sub_left_inj.mp h), t, ?_⟩
          calc t * t = y - x := ht
            _ = (y - k) - (x - k) := by ring }
  let τ2 : Paley5ᶜ ≃g Paley5ᶜ := isoCompl τ1.symm
  let ψk : Paley5 ≃g Paley5ᶜ := (τ1.trans ψ0).trans τ2
  have hψk_symm : ∀ x : ZMod 5, ψk.symm x = 3 * (x - k) + k := fun _ => rfl
  have h := fiber_self_compl_quad_lift ψk U hU U hU
  let c : ZMod 5 → ℕ := fun x => (U.filter (fun p => p.1 = x)).card
  have hsum : ∑ x : ZMod 5, c x * c (ψk.symm x) =
      c k ^ 2 + (c (k + 1) + c (k + 4)) * (c (k + 2) + c (k + 3)) := by
    have huniv : (Finset.univ : Finset (ZMod 5)) = {k, k + 1, k + 2, k + 3, k + 4} :=
      (by decide : ∀ z : ZMod 5, (Finset.univ : Finset (ZMod 5)) = {z, z + 1, z + 2, z + 3, z + 4}) k
    have hnd0 : k ∉ ({k + 1, k + 2, k + 3, k + 4} : Finset (ZMod 5)) :=
      (by decide : ∀ z : ZMod 5, z ∉ ({z + 1, z + 2, z + 3, z + 4} : Finset (ZMod 5))) k
    have hnd1 : k + 1 ∉ ({k + 2, k + 3, k + 4} : Finset (ZMod 5)) :=
      (by decide : ∀ z : ZMod 5, z + 1 ∉ ({z + 2, z + 3, z + 4} : Finset (ZMod 5))) k
    have hnd2 : k + 2 ∉ ({k + 3, k + 4} : Finset (ZMod 5)) :=
      (by decide : ∀ z : ZMod 5, z + 2 ∉ ({z + 3, z + 4} : Finset (ZMod 5))) k
    have hnd3 : k + 3 ∉ ({k + 4} : Finset (ZMod 5)) :=
      (by decide : ∀ z : ZMod 5, z + 3 ∉ ({z + 4} : Finset (ZMod 5))) k
    have h0 : ψk.symm k = k := by rw [hψk_symm]; ring
    have h1 : ψk.symm (k + 1) = k + 3 := by rw [hψk_symm]; ring
    have h2 : ψk.symm (k + 2) = k + 1 := by
      rw [hψk_symm]; exact (by decide : ∀ z : ZMod 5, 3 * (z + 2 - z) + z = z + 1) k
    have h3 : ψk.symm (k + 3) = k + 4 := by
      rw [hψk_symm]; exact (by decide : ∀ z : ZMod 5, 3 * (z + 3 - z) + z = z + 4) k
    have h4 : ψk.symm (k + 4) = k + 2 := by
      rw [hψk_symm]; exact (by decide : ∀ z : ZMod 5, 3 * (z + 4 - z) + z = z + 2) k
    rw [huniv, Finset.sum_insert hnd0, Finset.sum_insert hnd1, Finset.sum_insert hnd2,
      Finset.sum_insert hnd3, Finset.sum_singleton, h0, h1, h2, h3, h4]
    ring
  simpa only [c, hsum] using h

/-! ## Section 3: Co-Normal (OR) Product Collapse (`D1` Product-Predicate Theorem) -/

private theorem exists_max_indepSet21 {V : Type*} [Fintype V] (G : SimpleGraph V) :
    ∃ s : Finset V, G.IsIndepSet (s : Set V) ∧ s.card = G.indepNum := by
  have hne : {n : ℕ | ∃ s : Finset V, G.IsNIndepSet n s}.Nonempty :=
    ⟨0, ∅, by simp [SimpleGraph.isNIndepSet_iff]⟩
  have hbdd : BddAbove {n : ℕ | ∃ s : Finset V, G.IsNIndepSet n s} :=
    ⟨Fintype.card V, by rintro n ⟨s, hs⟩; exact hs.card_eq ▸ Finset.card_le_univ s⟩
  obtain ⟨s, hs⟩ := Nat.sSup_mem hne hbdd
  exact ⟨s, hs.isIndepSet, hs.card_eq⟩

/-- The co-normal (OR) product `G * H` of two simple graphs, corresponding to running two
independent exclusivity / KCBS games in parallel. -/
def coNormalProd {V W : Type*} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj x y := x ≠ y ∧ (G.Adj x.1 y.1 ∨ H.Adj x.2 y.2)
  symm := ⟨by
    rintro ⟨u₁, v₁⟩ ⟨u₂, v₂⟩ ⟨hne, h⟩
    exact ⟨hne.symm, h.imp SimpleGraph.Adj.symm SimpleGraph.Adj.symm⟩⟩
  loopless := ⟨fun _ h => h.1 rfl⟩

/-- **Exact Multiplicativity of `α` under the Co-Normal (OR) Product (`indepNum_coNormalProd_eq`):**
For ANY finite simple graphs `G, H`, `α(G * H) = α(G) · α(H)`.
Hence parallel independent KCBS exclusivity games (`C₇^{*d}`) have classical value `3^d`,
strictly separated from strong-product Shannon capacity (`α(C₇ ⊠ C₇) = 10 > 9 = α(C₇ * C₇)`). -/
theorem indepNum_coNormalProd_eq {V W : Type*} [Fintype V] [Fintype W]
    [DecidableEq V] [DecidableEq W] (G : SimpleGraph V) (H : SimpleGraph W) :
    (coNormalProd G H).indepNum = G.indepNum * H.indepNum := by
  apply le_antisymm
  · obtain ⟨S, hS_ind, hS_card⟩ := exists_max_indepSet21 (coNormalProd G H)
    let A : Finset V := S.image Prod.fst
    let B : Finset W := S.image Prod.snd
    have hA_ind : G.IsIndepSet (A : Set V) := by
      intro u₁ hu₁ u₂ hu₂ hne hadj
      simp only [A, Finset.mem_coe, Finset.mem_image] at hu₁ hu₂
      rcases hu₁ with ⟨p₁, hp₁, rfl⟩
      rcases hu₂ with ⟨p₂, hp₂, rfl⟩
      have hpne : p₁ ≠ p₂ := fun h => hne (congrArg Prod.fst h)
      exact hS_ind hp₁ hp₂ hpne ⟨hpne, Or.inl hadj⟩
    have hB_ind : H.IsIndepSet (B : Set W) := by
      intro v₁ hv₁ v₂ hv₂ hne hadj
      simp only [B, Finset.mem_coe, Finset.mem_image] at hv₁ hv₂
      rcases hv₁ with ⟨p₁, hp₁, rfl⟩
      rcases hv₂ with ⟨p₂, hp₂, rfl⟩
      have hpne : p₁ ≠ p₂ := fun h => hne (congrArg Prod.snd h)
      exact hS_ind hp₁ hp₂ hpne ⟨hpne, Or.inr hadj⟩
    have hsub : S ⊆ A ×ˢ B := by
      intro p hp
      exact Finset.mem_product.mpr ⟨Finset.mem_image_of_mem _ hp, Finset.mem_image_of_mem _ hp⟩
    calc (coNormalProd G H).indepNum
        = S.card := hS_card.symm
      _ ≤ (A ×ˢ B).card := Finset.card_le_card hsub
      _ = A.card * B.card := Finset.card_product A B
      _ ≤ G.indepNum * H.indepNum :=
          Nat.mul_le_mul hA_ind.card_le_indepNum hB_ind.card_le_indepNum
  · obtain ⟨I, hI_ind, hI_card⟩ := exists_max_indepSet21 G
    obtain ⟨J, hJ_ind, hJ_card⟩ := exists_max_indepSet21 H
    have hIJ_ind : (coNormalProd G H).IsIndepSet ((I ×ˢ J : Finset (V × W)) : Set (V × W)) := by
      intro p₁ hp₁ p₂ hp₂ _ hadj
      simp only [Finset.mem_coe, Finset.mem_product] at hp₁ hp₂
      rcases hadj.2 with hG | hH
      · exact hI_ind hp₁.1 hp₂.1 (G.ne_of_adj hG) hG
      · exact hJ_ind hp₁.2 hp₂.2 (H.ne_of_adj hH) hH
    calc G.indepNum * H.indepNum
        = I.card * J.card := by rw [hI_card, hJ_card]
      _ = (I ×ˢ J).card := (Finset.card_product I J).symm
      _ ≤ (coNormalProd G H).indepNum := hIJ_ind.card_le_indepNum

/-- Exact separation: `α(C₇ * C₇) = 9 < 10 = α(C₇ ⊠ C₇)`. -/
theorem alpha_c7_coNormal_sq_eq_9 :
    (coNormalProd (SimpleGraph.cycleGraph 7) (SimpleGraph.cycleGraph 7)).indepNum = 9 := by
  have hc7 : (SimpleGraph.cycleGraph 7).indepNum = 3 := by
    have hiso : strongPowPi (SimpleGraph.cycleGraph 7) 1 ≃g SimpleGraph.cycleGraph 7 :=
      { toEquiv :=
          { toFun := fun f => f 0
            invFun := fun x _ => x
            left_inv := fun f => by ext i; fin_cases i; rfl
            right_inv := fun _ => rfl }
        map_rel_iff' := by
          intro f g
          simp only [strongPowPi_adj, Equiv.coe_fn_mk]
          constructor
          · intro hadj
            refine ⟨fun h => (SimpleGraph.cycleGraph 7).ne_of_adj hadj (congrFun h 0), fun i => ?_⟩
            fin_cases i; exact Or.inr hadj
          · intro ⟨hne, hall⟩
            rcases hall 0 with heq | hadj
            · exfalso; apply hne; funext i; fin_cases i; exact heq
            · exact hadj }
    rw [← iso_indepNum_eq hiso, alpha_c7_pow1]
  rw [indepNum_coNormalProd_eq, hc7]

/-! ## Section 4: Primal Obstruction Theorems (Wedge C: `P7`, `Conj B2.3`, `d=3→4` Holonomy) -/

/-- A strict vector coloring of `G` in `ℝ^k`: nonzero vectors `v_x ∈ ℝ^k` with
`⟨v_x, v_y⟩ < 0` on every edge `G.Adj x y`. -/
structure StrictVecColoring {V : Type*} (G : SimpleGraph V) (k : ℕ) where
  vec : V → Fin k → ℝ
  ne_zero : ∀ x : V, vec x ≠ 0
  adj_neg : ∀ x y : V, G.Adj x y → ∑ i : Fin k, vec x i * vec y i < 0

/-- Helper: Euclidean dot product on `Fin k → ℝ`. -/
private def dotR {k : ℕ} (u v : Fin k → ℝ) : ℝ := ∑ i : Fin k, u i * v i

private theorem dotR_comm {k : ℕ} (u v : Fin k → ℝ) : dotR u v = dotR v u := by
  simp only [dotR]; refine Finset.sum_congr rfl fun i _ => mul_comm _ _

private theorem dotR_self_pos {k : ℕ} {u : Fin k → ℝ} (hu : u ≠ 0) : 0 < dotR u u := by
  have hex : ∃ i : Fin k, u i ≠ 0 := by
    by_contra h
    push Not at h
    exact hu (funext h)
  rcases hex with ⟨i₀, hi₀⟩
  have hnonneg : ∀ i ∈ (Finset.univ : Finset (Fin k)), 0 ≤ u i * u i := fun i _ => mul_self_nonneg (u i)
  have hpos : 0 < u i₀ * u i₀ := mul_self_pos.mpr hi₀
  exact Finset.sum_pos' hnonneg ⟨i₀, Finset.mem_univ _, hpos⟩

/-- **Abstract Clique Lower Bound on `svc` (`svc_clique_lower_bound`):**
Every finite clique `S` in a graph admitting a strict vector coloring in `ℝ^k` has `|S| ≤ k + 1`
(i.e. `ω(G) - 1 ≤ svc(G)`). Proved directly by induction on `k` via orthogonal projection +
Householder reflection in `ℝ^{k+1}`. -/
theorem svc_clique_lower_bound :
    ∀ (k : ℕ) {V : Type*} [DecidableEq V] {G : SimpleGraph V}
      (_ : StrictVecColoring G k) (S : Finset V),
      G.IsClique (S : Set V) → S.card ≤ k + 1 := by
  intro k
  induction k with
  | zero =>
    intro V _ G c S _
    have hS : S = ∅ := by
      ext x
      simp only [Finset.notMem_empty, iff_false]
      intro _
      exact c.ne_zero x (funext fun i => i.elim0)
    simp [hS]
  | succ k ih =>
    intro V _ G c S hS
    by_cases hEmpty : S = ∅
    · simp [hEmpty]
    · obtain ⟨x₀, hx₀⟩ := Finset.nonempty_iff_ne_empty.mpr hEmpty
      let v₀ : Fin (k + 1) → ℝ := c.vec x₀
      have hnv0_pos : 0 < dotR v₀ v₀ := dotR_self_pos (c.ne_zero x₀)
      let n0 : ℝ := Real.sqrt (dotR v₀ v₀)
      have hn0_pos : 0 < n0 := Real.sqrt_pos.mpr hnv0_pos
      have hn0_sq : n0 * n0 = dotR v₀ v₀ := Real.mul_self_sqrt hnv0_pos.le
      let u : Fin (k + 1) → ℝ := fun i => v₀ i / n0
      have hu_norm : dotR u u = 1 := by
        have h1 : dotR u u = dotR v₀ v₀ / (n0 * n0) := by
          simp only [dotR, u, Finset.sum_div]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [h1, hn0_sq, div_self hnv0_pos.ne']
      let sgn : ℝ := if 0 ≤ u 0 then -1 else 1
      have hsgn_sq : sgn * sgn = 1 := by
        by_cases h0 : 0 ≤ u 0 <;> simp [sgn, h0]
      have hsgn_ne : sgn ≠ 0 := by
        by_cases h0 : 0 ≤ u 0 <;> simp [sgn, h0]
      have hsgn_u0 : sgn * u 0 ≤ 0 := by
        by_cases h0 : 0 ≤ u 0
        · simp [sgn, h0]
        · simp only [sgn, h0, ↓reduceIte, one_mul]; linarith
      let e0 : Fin (k + 1) → ℝ := fun i => if i = 0 then 1 else 0
      let w : Fin (k + 1) → ℝ := fun i => u i - sgn * e0 i
      have hdot_u_e0 : dotR u e0 = u 0 := by
        simp only [dotR, e0]
        rw [Finset.sum_eq_single (0 : Fin (k + 1))]
        · simp
        · intro i _ hi; simp [hi]
        · intro h; exact absurd (Finset.mem_univ 0) h
      have hdot_e0_e0 : dotR e0 e0 = 1 := by
        simp only [dotR, e0]
        rw [Finset.sum_eq_single (0 : Fin (k + 1))]
        · simp
        · intro i _ hi; simp [hi]
        · intro h; exact absurd (Finset.mem_univ 0) h
      have hwnorm : dotR w w = 2 - 2 * (sgn * u 0) := by
        have hexp : dotR w w = dotR u u - 2 * sgn * dotR u e0 + sgn * sgn * dotR e0 e0 := by
          simp only [dotR, w, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [hexp, hu_norm, hdot_u_e0, hsgn_sq, hdot_e0_e0]
        ring
      have hwnorm_pos : 0 < dotR w w := by linarith
      let H : (Fin (k + 1) → ℝ) → (Fin (k + 1) → ℝ) := fun x i =>
        x i - (2 * dotR w x / dotR w w) * w i
      have hH_dot : ∀ x y : Fin (k + 1) → ℝ, dotR (H x) (H y) = dotR x y := by
        intro x y
        let a := 2 * dotR w x / dotR w w
        let b := 2 * dotR w y / dotR w w
        have hexp : dotR (H x) (H y) =
            dotR x y - a * dotR w y - b * dotR w x + a * b * dotR w w := by
          simp only [dotR, H, a, b, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [hexp]
        have hcancel : -a * dotR w y - b * dotR w x + a * b * dotR w w = 0 := by
          simp only [a, b]
          field_simp [hwnorm_pos.ne']
          ring
        linarith
      have hdot_w_u : dotR w u = 1 - sgn * u 0 := by
        have hexp : dotR w u = dotR u u - sgn * dotR u e0 := by
          simp only [dotR, w, Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [hexp, hu_norm, hdot_u_e0]
      have hHu : ∀ i : Fin (k + 1), H u i = sgn * e0 i := by
        intro i
        have hcoef : 2 * dotR w u / dotR w w = 1 := by
          have hnum : 2 * dotR w u = dotR w w := by rw [hdot_w_u, hwnorm]; ring
          rw [hnum, div_self hwnorm_pos.ne']
        simp only [H, hcoef, one_mul, w]
        ring
      have hHz0 : ∀ z : Fin (k + 1) → ℝ, dotR z u = 0 → H z 0 = 0 := by
        intro z hz
        have h1 : dotR (H z) (H u) = 0 := by rw [hH_dot, hz]
        have h2 : dotR (H z) (H u) = sgn * H z 0 := by
          simp only [dotR, hHu, e0]
          rw [Finset.sum_eq_single (0 : Fin (k + 1))]
          · simp; ring
          · intro i _ hi; simp [hi]
          · intro h; exact absurd (Finset.mem_univ 0) h
        rw [h2] at h1
        exact (mul_eq_zero.mp h1).resolve_left hsgn_ne
      let S' : Finset V := S.erase x₀
      let G' : SimpleGraph {x : V // x ∈ S'} := G.induce (S' : Set V)
      let proj : V → Fin (k + 1) → ℝ := fun x i =>
        c.vec x i - (dotR (c.vec x) u) * u i
      have hproj_orth : ∀ x : V, dotR (proj x) u = 0 := by
        intro x
        have hexp : dotR (proj x) u = dotR (c.vec x) u - dotR (c.vec x) u * dotR u u := by
          simp only [dotR, proj, Finset.mul_sum, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [hexp, hu_norm]; ring
      have hproj_dot : ∀ x y : V, dotR (proj x) (proj y) =
          dotR (c.vec x) (c.vec y) - dotR (c.vec x) u * dotR (c.vec y) u := by
        intro x y
        let ax := dotR (c.vec x) u
        let ay := dotR (c.vec y) u
        have hexp : dotR (proj x) (proj y) =
            dotR (c.vec x) (c.vec y) - ax * dotR (c.vec y) u - ay * dotR (c.vec x) u
            + ax * ay * dotR u u := by
          change ∑ i : Fin (k + 1), (c.vec x i - ax * u i) * (c.vec y i - ay * u i) =
            (∑ i : Fin (k + 1), c.vec x i * c.vec y i) -
            ax * (∑ i : Fin (k + 1), c.vec y i * u i) -
            ay * (∑ i : Fin (k + 1), c.vec x i * u i) +
            ax * ay * (∑ i : Fin (k + 1), u i * u i)
          simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun i _ => ?_
          ring
        rw [hexp, hu_norm]
        simp only [ax, ay]
        ring
      have hdot_u_neg : ∀ x ∈ S', dotR (c.vec x) u < 0 := by
        intro x hx
        have hxne : x ≠ x₀ := (Finset.mem_erase.mp hx).1
        have hxS : x ∈ S := (Finset.mem_erase.mp hx).2
        have hadj : G.Adj x x₀ := hS hxS hx₀ hxne
        have hneg : dotR (c.vec x) v₀ < 0 := c.adj_neg x x₀ hadj
        have hdiv : dotR (c.vec x) u = dotR (c.vec x) v₀ / n0 := by
          simp only [dotR, u, Finset.sum_div]
          refine Finset.sum_congr rfl fun i _ => ?_; ring
        rw [hdiv]
        exact div_neg_of_neg_of_pos hneg hn0_pos
      have htail_dot : ∀ x y : V,
          ∑ j : Fin k, H (proj x) j.succ * H (proj y) j.succ = dotR (proj x) (proj y) := by
        intro x y
        rw [← hH_dot (proj x) (proj y)]
        simp only [dotR, Fin.sum_univ_succ]
        rw [hHz0 (proj x) (hproj_orth x), zero_mul, zero_add]
      -- If `S'` has a single vertex `x` whose `proj x = 0`, then `S'.card ≤ 1 ≤ k + 1` immediately!
      by_cases hzero : ∃ x ∈ S', proj x = 0
      · rcases hzero with ⟨x₁, hx₁, hpx1⟩
        have hle1 : S'.card ≤ 1 := by
          refine Finset.card_le_one.mpr ?_
          intro a ha b hb
          have ha_eq : a = x₁ := by
            by_contra hne
            have hadj : G.Adj a x₁ := hS (Finset.mem_erase.mp ha).2 (Finset.mem_erase.mp hx₁).2 hne
            have h1 : dotR (c.vec a) (c.vec x₁) < 0 := c.adj_neg a x₁ hadj
            have h2 : dotR (proj a) (proj x₁) = 0 := by
              simp [dotR, hpx1]
            have h3 := hproj_dot a x₁
            rw [h2] at h3
            have hpa := hdot_u_neg a ha
            have hpx := hdot_u_neg x₁ hx₁
            have hprod : 0 < dotR (c.vec a) u * dotR (c.vec x₁) u := mul_pos_of_neg_of_neg hpa hpx
            linarith
          have hb_eq : b = x₁ := by
            by_contra hne
            have hadj : G.Adj b x₁ := hS (Finset.mem_erase.mp hb).2 (Finset.mem_erase.mp hx₁).2 hne
            have h1 : dotR (c.vec b) (c.vec x₁) < 0 := c.adj_neg b x₁ hadj
            have h2 : dotR (proj b) (proj x₁) = 0 := by
              simp [dotR, hpx1]
            have h3 := hproj_dot b x₁
            rw [h2] at h3
            have hpb := hdot_u_neg b hb
            have hpx := hdot_u_neg x₁ hx₁
            have hprod : 0 < dotR (c.vec b) u * dotR (c.vec x₁) u := mul_pos_of_neg_of_neg hpb hpx
            linarith
          rw [ha_eq, hb_eq]
        have hcard : S.card = S'.card + 1 := (Finset.card_erase_add_one hx₀).symm
        omega
      · push Not at hzero
        let c' : StrictVecColoring G' k :=
          { vec := fun x j => H (proj x.1) j.succ
            ne_zero := fun x h0 => by
              have hdot0 : dotR (proj x.1) (proj x.1) = 0 := by
                rw [← htail_dot x.1 x.1]
                refine Finset.sum_eq_zero fun j _ => ?_
                have hj : H (proj x.1) j.succ = 0 := congrFun h0 j
                rw [hj, zero_mul]
              exact (dotR_self_pos (hzero x.1 x.2)).ne' hdot0
            adj_neg := fun x y hadj => by
              change ∑ j : Fin k, H (proj x.1) j.succ * H (proj y.1) j.succ < 0
              rw [htail_dot x.1 y.1, hproj_dot x.1 y.1]
              have h1 : dotR (c.vec x.1) (c.vec y.1) < 0 := c.adj_neg x.1 y.1 hadj
              have hprod : 0 < dotR (c.vec x.1) u * dotR (c.vec y.1) u :=
                mul_pos_of_neg_of_neg (hdot_u_neg x.1 x.2) (hdot_u_neg y.1 y.2)
              linarith }
        have hcl' : G'.IsClique ((Finset.univ : Finset {x : V // x ∈ S'}) : Set _) := by
          intro a _ b _ hne
          have hval : a.1 ≠ b.1 := fun h => hne (Subtype.ext h)
          exact hS (Finset.mem_erase.mp a.2).2 (Finset.mem_erase.mp b.2).2 hval
        have hih := ih c' Finset.univ hcl'
        rw [Finset.card_univ, Fintype.card_coe] at hih
        have hcard : S.card = S'.card + 1 := (Finset.card_erase_add_one hx₀).symm
        omega

/-- Regular `k`-simplex unit vectors in `ℝ^k` (`k ≥ 1`) with all distinct pairwise inner
products equal to `-1 / k < 0`. -/
private noncomputable def simplexVec : (k : ℕ) → Fin (k + 2) → Fin (k + 1) → ℝ
  | 0 => fun i _ => if i = 0 then 1 else -1
  | k + 1 => fun i =>
      let m : ℝ := (k + 2 : ℕ)
      let scale : ℝ := Real.sqrt (1 - 1 / (m * m))
      Fin.lastCases
        (fun j => Fin.lastCases 1 (fun _ => 0) j)
        (fun i' => fun j => Fin.lastCases (-1 / m) (fun j' => scale * simplexVec k i' j') j)
        i

private theorem simplexVec_spec : ∀ k : ℕ,
    (∀ i : Fin (k + 2), dotR (simplexVec k i) (simplexVec k i) = 1) ∧
    (∀ i j : Fin (k + 2), i ≠ j → dotR (simplexVec k i) (simplexVec k j) = -1 / ((k + 1 : ℕ) : ℝ)) := by
  intro k
  induction k with
  | zero =>
    constructor
    · intro i
      fin_cases i <;> simp [dotR, simplexVec]
    · intro i j hne
      fin_cases i <;> fin_cases j <;> simp [dotR, simplexVec] at hne ⊢
  | succ k ih =>
    rcases ih with ⟨ih_norm, ih_dot⟩
    let m : ℝ := ((k + 2 : ℕ) : ℝ)
    have hm_pos : (0 : ℝ) < m := by positivity
    have hm1 : (1 : ℝ) ≤ m * m := by
      have : (2 : ℝ) ≤ m := by simp [m]
      nlinarith
    have hrad_nonneg : 0 ≤ 1 - 1 / (m * m) := by
      have hle : 1 / (m * m) ≤ 1 := by
        rw [div_le_one (mul_pos hm_pos hm_pos)]
        exact hm1
      linarith
    have hscale_sq : Real.sqrt (1 - 1 / (m * m)) * Real.sqrt (1 - 1 / (m * m)) = 1 - 1 / (m * m) :=
      Real.mul_self_sqrt hrad_nonneg
    have hdot_expand : ∀ (f g : Fin (k + 2) → ℝ),
        dotR f g = (∑ j : Fin (k + 1), f j.castSucc * g j.castSucc) + f (Fin.last (k + 1)) * g (Fin.last (k + 1)) := by
      intro f g
      simp only [dotR, Fin.sum_univ_castSucc]
    constructor
    · intro i
      refine Fin.lastCases ?_ ?_ i
      · rw [hdot_expand]
        simp [simplexVec]
      · intro i'
        rw [hdot_expand]
        simp only [simplexVec, Fin.lastCases_castSucc, Fin.lastCases_last]
        have hsum : ∑ j : Fin (k + 1),
            (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j) *
            (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j) =
            (1 - 1 / (m * m)) * dotR (simplexVec k i') (simplexVec k i') := by
          simp only [dotR, Finset.mul_sum]
          refine Finset.sum_congr rfl fun j _ => ?_
          have : (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j) *
              (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j) =
              (Real.sqrt (1 - 1 / (m * m)) * Real.sqrt (1 - 1 / (m * m))) *
              (simplexVec k i' j * simplexVec k i' j) := by ring
          rw [this, hscale_sq]
        change (∑ j : Fin (k + 1),
            (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j) *
            (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' j)) +
            (-1 / m) * (-1 / m) = 1
        rw [hsum, ih_norm i']
        ring
    · intro i j
      refine Fin.lastCases ?_ (fun i' => ?_) i
      · refine Fin.lastCases (fun hne => absurd rfl hne) (fun j' _ => ?_) j
        rw [hdot_expand]
        simp only [simplexVec, Fin.lastCases_last, Fin.lastCases_castSucc, zero_mul,
          Finset.sum_const_zero, zero_add, one_mul]
      · refine Fin.lastCases (fun _ => ?_) (fun j' hne' => ?_) j
        · rw [hdot_expand]
          simp only [simplexVec, Fin.lastCases_castSucc, Fin.lastCases_last, mul_zero,
            Finset.sum_const_zero, zero_add, mul_one]
        · have hij' : i' ≠ j' := fun h => hne' (congrArg Fin.castSucc h)
          rw [hdot_expand]
          simp only [simplexVec, Fin.lastCases_castSucc, Fin.lastCases_last]
          have hsum : ∑ l : Fin (k + 1),
              (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' l) *
              (Real.sqrt (1 - 1 / (m * m)) * simplexVec k j' l) =
              (1 - 1 / (m * m)) * dotR (simplexVec k i') (simplexVec k j') := by
            simp only [dotR, Finset.mul_sum]
            refine Finset.sum_congr rfl fun l _ => ?_
            have : (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' l) *
                (Real.sqrt (1 - 1 / (m * m)) * simplexVec k j' l) =
                (Real.sqrt (1 - 1 / (m * m)) * Real.sqrt (1 - 1 / (m * m))) *
                (simplexVec k i' l * simplexVec k j' l) := by ring
            rw [this, hscale_sq]
          change (∑ l : Fin (k + 1),
              (Real.sqrt (1 - 1 / (m * m)) * simplexVec k i' l) *
              (Real.sqrt (1 - 1 / (m * m)) * simplexVec k j' l)) +
              (-1 / m) * (-1 / m) = -1 / m
          rw [hsum, ih_dot i' j' hij']
          have hm_sub : ((k + 1 : ℕ) : ℝ) = m - 1 := by simp [m]; ring
          have hk1_ne : ((k + 1 : ℕ) : ℝ) ≠ 0 := by positivity
          rw [hm_sub] at hk1_ne ⊢
          field_simp [hm_pos.ne', hk1_ne]
          ring

/-- **Abstract Chromatic Upper Bound on `svc` (`svc_of_proper_coloring`):**
Any proper `(k + 2)`-coloring of `G` yields a strict vector coloring of `G` in `ℝ^{k+1}`
(i.e. `svc(G) ≤ χ(G) - 1`). -/
noncomputable def svc_of_proper_coloring {V : Type*} {G : SimpleGraph V} {k : ℕ}
    (col : V → Fin (k + 2)) (hcol : ∀ x y : V, G.Adj x y → col x ≠ col y) :
    StrictVecColoring G (k + 1) where
  vec := fun x => simplexVec k (col x)
  ne_zero := fun x h0 => by
    have h1 := (simplexVec_spec k).1 (col x)
    rw [h0] at h1
    simp [dotR] at h1
  adj_neg := fun x y hadj => by
    change dotR (simplexVec k (col x)) (simplexVec k (col y)) < 0
    rw [(simplexVec_spec k).2 (col x) (col y) (hcol x y hadj)]
    have hk_pos : (0 : ℝ) < ((k + 1 : ℕ) : ℝ) := by positivity
    exact div_neg_of_neg_of_pos (by norm_num) hk_pos

/-- **`thmC_A3_sandwich_C7` (Primal P7 Ceiling from `Wave26Lower`):**
The certified Wave 26 primal lower bound `Θ(C₇) ≥ 3.258840066218353` unconditionally pins
the asymptotic chromatic / `svc` rate `7 / Θ(C₇) < 2.148005`. -/
theorem thmC_A3_sandwich_C7 :
    (7 : ℝ) / shannonCapacity (SimpleGraph.cycleGraph 7) < 2148005 / 1000000 := by
  have hw26 : (3258840066218353 : ℝ) / 1000000000000000 ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := shannon_capacity_c7_lower_w26
  have hpos : (0 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by linarith
  rw [div_lt_iff₀ hpos]
  nlinarith

/-- An independent-vanishing 3-tensor (`indep_zero`) over an arbitrary field `F`:
nonzero on the main diagonal `(u, u, u)` and zero on every non-constant triple whose
vertices form an independent set of `G`. -/
structure IsIndepZero3 {V F : Type*} [Zero F] (G : SimpleGraph V) (T : V → V → V → F) : Prop where
  diag_ne_zero : ∀ u : V, T u u u ≠ 0
  indep_zero : ∀ x y z : V,
    (x ≠ y ∨ y ≠ z ∨ x ≠ z) →
    (x ≠ y → ¬ G.Adj x y) →
    (y ≠ z → ¬ G.Adj y z) →
    (x ≠ z → ¬ G.Adj x z) →
    T x y z = 0

/-- **`thmC_B1_single_type` (`Conj B2.3` Single-Type Collapse Over Any Field):**
If an `indep_zero` 3-tensor `T : V³ → F` admits a single-type slice decomposition
`T(x, y, z) = ∑_{i : Fin r} f_i(x) g_i(y, z)` of rank `r`, then `M(x, y) := T(x, y, y)` is a
Haemers fitting matrix of `G` with `rank(M) ≤ r`, forcing `shannonCapacity G ≤ r`. -/
theorem thmC_B1_single_type {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} {r : ℕ}
    (T : V → V → V → F) (hT : IsIndepZero3 G T)
    (f : Fin r → V → F) (g : Fin r → V → V → F)
    (hdecomp : ∀ x y z : V, T x y z = ∑ i : Fin r, f i x * g i y z) :
    let M : Matrix V V F := Matrix.of (fun x y => T x y y)
    IsFittingMatrix G M ∧ M.rank ≤ r := by
  let M : Matrix V V F := Matrix.of (fun x y => T x y y)
  have hfit : IsFittingMatrix G M :=
    { diag_ne_zero := fun u => hT.diag_ne_zero u
      nonadj_zero := fun x y hne hna =>
        hT.indep_zero x y y (Or.inl hne) (fun _ => hna) (fun h => absurd rfl h) (fun _ => hna) }
  let A : Matrix V (Fin r) F := Matrix.of (fun x i => f i x)
  let B : Matrix (Fin r) V F := Matrix.of (fun i y => g i y y)
  have hM_eq : M = A * B := by
    ext x y
    simp only [M, A, B, Matrix.of_apply, Matrix.mul_apply]
    exact hdecomp x y y
  have hrank : M.rank ≤ r := by
    rw [hM_eq]
    calc (A * B).rank
        ≤ A.rank := Matrix.rank_mul_le_left A B
      _ ≤ Fintype.card (Fin r) := Matrix.rank_le_card_width A
      _ = r := Fintype.card_fin r
  exact ⟨hfit, hrank⟩

/-- **`thmC_B2_local_split` (`Conj B2.3` Exact Two-Type Local Splitting Over Any Field):**
For fixed slice bases `f : Fin r₁ → V → F` and `u : Fin r₂ → V → F` (`U₃ = 0`), a global
normalized `indep_zero` 3-tensor `T(x, y, z) = ∑_i f_i(x) G_i(y, z) + ∑_j H_j(x, z) u_j(y)`
exists iff for EVERY `z : V` independently, there exist local vectors `g_z : Fin r₁ → V → F`
and `h_z : Fin r₂ → V → F` solving the slice-`z` condition `M_z(z, z) = 1` and `M_z(x, y) = 0`
on all non-constant independent triples `{x, y, z}`. -/
theorem thmC_B2_local_split {V F : Type*} [Field F] (G : SimpleGraph V) {r₁ r₂ : ℕ}
    (f : Fin r₁ → V → F) (u : Fin r₂ → V → F) :
    (∃ (Gcoef : Fin r₁ → V → V → F) (Hcoef : Fin r₂ → V → V → F),
      let T : V → V → V → F := fun x y z =>
        (∑ i : Fin r₁, f i x * Gcoef i y z) + (∑ j : Fin r₂, Hcoef j x z * u j y)
      (∀ v : V, T v v v = 1) ∧
      (∀ x y z : V, (x ≠ y ∨ y ≠ z ∨ x ≠ z) →
        (x ≠ y → ¬ G.Adj x y) → (y ≠ z → ¬ G.Adj y z) → (x ≠ z → ¬ G.Adj x z) →
        T x y z = 0))
    ↔
    (∀ z : V, ∃ (gz : Fin r₁ → V → F) (hz : Fin r₂ → V → F),
      let Mz : V → V → F := fun x y =>
        (∑ i : Fin r₁, f i x * gz i y) + (∑ j : Fin r₂, hz j x * u j y)
      Mz z z = 1 ∧
      (∀ x y : V, (x ≠ y ∨ y ≠ z ∨ x ≠ z) →
        (x ≠ y → ¬ G.Adj x y) → (y ≠ z → ¬ G.Adj y z) → (x ≠ z → ¬ G.Adj x z) →
        Mz x y = 0)) := by
  constructor
  · rintro ⟨Gcoef, Hcoef, hdiag, hind⟩ z
    exact ⟨fun i y => Gcoef i y z, fun j x => Hcoef j x z, hdiag z,
      fun x y hne h1 h2 h3 => hind x y z hne h1 h2 h3⟩
  · intro hloc
    classical
    choose gz hz hspec using hloc
    refine ⟨fun i y z => gz z i y, fun j x z => hz z j x, ?_, ?_⟩
    · intro v
      exact (hspec v).1
    · intro x y z hne h1 h2 h3
      exact (hspec z).2 x y hne h1 h2 h3

/-! ### `thmC_C_nonext32`: Pure-Kernel Certification of 5 Maximal Non-Extendable 32-Sets in `C₇³` -/

private abbrev Vec3N := ℕ × ℕ × ℕ

private def c7CloseNat (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d == 0 || d == 1 || d == 6

private def vec3C7Close (u v : Vec3N) : Bool :=
  c7CloseNat u.1 v.1 && c7CloseNat u.2.1 v.2.1 && c7CloseNat u.2.2 v.2.2

private def vec3Lt7 (v : Vec3N) : Bool := v.1 < 7 && v.2.1 < 7 && v.2.2 < 7

private def toFin3 (v : Vec3N) : Fin 3 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2 : ZMod 7)

private def pairwiseNoClose {α : Type*} (cl : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !cl x y) && pairwiseNoClose cl xs

private theorem pairwiseNoClose_sound {α : Type*} {cl : α → α → Bool}
    (hsym : ∀ x y, cl x y = cl y x) :
    ∀ {l : List α}, pairwiseNoClose cl l = true →
      ∀ x ∈ l, ∀ y ∈ l, x ≠ y → cl x y = false
  | [], _, x, hx, _, _, _ => by simp at hx
  | a :: rest, h, x, hx, y, hy, hne => by
    simp only [pairwiseNoClose, Bool.and_eq_true] at h
    rcases List.mem_cons.mp hx with rfl | hx'
    · rcases List.mem_cons.mp hy with rfl | hy'
      · exact absurd rfl hne
      · exact (Bool.not_eq_true' _).mp (List.all_eq_true.mp h.1 y hy')
    · rcases List.mem_cons.mp hy with rfl | hy'
      · rw [hsym]
        exact (Bool.not_eq_true' _).mp (List.all_eq_true.mp h.1 x hx')
      · exact pairwiseNoClose_sound hsym h.2 x hx' y hy' hne

private def list7 : List ℕ := [0, 1, 2, 3, 4, 5, 6]

private def allDomC7_3 (l : List Vec3N) : Bool :=
  list7.all fun a =>
    list7.all fun b =>
      list7.all fun c =>
        l.any fun u => vec3C7Close u (a, b, c)

private def isMaximalIndep32C7 (l : List Vec3N) : Bool :=
  (l.length == 32) &&
  (decide l.Nodup) &&
  l.all vec3Lt7 &&
  pairwiseNoClose vec3C7Close l &&
  allDomC7_3 l

private theorem c7CloseNat_iff_zmod (a b : ℕ) (ha : a < 7) (hb : b < 7) :
    c7CloseNat a b = true ↔ ((a : ZMod 7) = (b : ZMod 7) ∨ C7.Adj (a : ZMod 7) (b : ZMod 7)) := by
  interval_cases a <;> interval_cases b <;> decide

private theorem c7CloseNat_symm_all (a b : ℕ) : c7CloseNat a b = c7CloseNat b a := by
  have ha : a % 7 < 7 := Nat.mod_lt a (by decide)
  have hb : b % 7 < 7 := Nat.mod_lt b (by decide)
  have h1 : c7CloseNat a b = c7CloseNat (a % 7) (b % 7) := by
    simp only [c7CloseNat, Nat.mod_mod]
    have : (a + 7 - b % 7) % 7 = (a % 7 + 7 - b % 7) % 7 := by omega
    rw [this]
  have h2 : c7CloseNat b a = c7CloseNat (b % 7) (a % 7) := by
    simp only [c7CloseNat, Nat.mod_mod]
    have : (b + 7 - a % 7) % 7 = (b % 7 + 7 - a % 7) % 7 := by omega
    rw [this]
  rw [h1, h2]
  revert ha hb
  generalize a % 7 = x; generalize b % 7 = y
  intro hx hy
  interval_cases x <;> interval_cases y <;> rfl

private theorem zmod7_nat_inj {a b : ℕ} (ha : a < 7) (hb : b < 7)
    (h : (a : ZMod 7) = (b : ZMod 7)) : a = b := by
  interval_cases a <;> interval_cases b <;> first | rfl | exact absurd h (by decide)

private theorem toFin3_injOn {u v : Vec3N} (hu : vec3Lt7 u = true) (hv : vec3Lt7 v = true)
    (h : toFin3 u = toFin3 v) : u = v := by
  rcases u with ⟨u0, u1, u2⟩; rcases v with ⟨v0, v1, v2⟩
  simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  exact Prod.ext (zmod7_nat_inj hu.1.1 hv.1.1 (congrFun h 0))
    (Prod.ext (zmod7_nat_inj hu.1.2 hv.1.2 (congrFun h 1))
      (zmod7_nat_inj hu.2 hv.2 (congrFun h 2)))

private theorem mem_list7 {a : ℕ} (ha : a < 7) : a ∈ list7 := by
  interval_cases a <;> decide

private theorem isMaximalIndep32C7_sound (l : List Vec3N) (hok : isMaximalIndep32C7 l = true) :
    ∃ S : Finset (Fin 3 → ZMod 7),
      S.card = 32 ∧
      (strongPowPi C7 3).IsIndepSet (S : Set (Fin 3 → ZMod 7)) ∧
      ∀ T : Finset (Fin 3 → ZMod 7),
        (strongPowPi C7 3).IsIndepSet (T : Set (Fin 3 → ZMod 7)) → S ⊆ T → T = S := by
  have h1 := (Bool.and_eq_true _ _).mp hok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have h3 := (Bool.and_eq_true _ _).mp h2.1
  have h4 := (Bool.and_eq_true _ _).mp h3.1
  have hlen : l.length = 32 := of_decide_eq_true h4.1
  have hnd : l.Nodup := of_decide_eq_true h4.2
  have hlt : ∀ u ∈ l, vec3Lt7 u = true := List.all_eq_true.mp h3.2
  have hsym : ∀ u v, vec3C7Close u v = vec3C7Close v u := by
    intro u v; simp only [vec3C7Close]
    rw [c7CloseNat_symm_all u.1, c7CloseNat_symm_all u.2.1, c7CloseNat_symm_all u.2.2]
  have hpair := pairwiseNoClose_sound hsym h2.2
  have hdom : ∀ a b c : ℕ, a < 7 → b < 7 → c < 7 → ∃ u ∈ l, vec3C7Close u (a, b, c) = true := by
    intro a b c ha hb hc
    have h1a := List.all_eq_true.mp h1.2 a (mem_list7 ha)
    have h1b := List.all_eq_true.mp h1a b (mem_list7 hb)
    have h1c := List.all_eq_true.mp h1b c (mem_list7 hc)
    exact List.any_eq_true.mp h1c
  let S : Finset (Fin 3 → ZMod 7) := (l.map toFin3).toFinset
  have hinj : ∀ u ∈ l, ∀ v ∈ l, toFin3 u = toFin3 v → u = v :=
    fun u hu v hv h => toFin3_injOn (hlt u hu) (hlt v hv) h
  have hcard : S.card = 32 := by
    change (l.map toFin3).toFinset.card = 32
    rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map, hlen]
  have hind : (strongPowPi C7 3).IsIndepSet (S : Set (Fin 3 → ZMod 7)) := by
    intro x hx y hy hne hadj
    simp only [S, Finset.mem_coe, List.mem_toFinset, List.mem_map] at hx hy
    rcases hx with ⟨u, hu, rfl⟩
    rcases hy with ⟨v, hv, rfl⟩
    have huv : u ≠ v := fun h => hne (by rw [h])
    have hu' := hlt u hu; have hv' := hlt v hv
    simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
    have hcl : vec3C7Close u v = true := by
      simp only [vec3C7Close, Bool.and_eq_true]
      exact ⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1 hv'.1.1).mpr (hadj.2 0),
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (hadj.2 1)⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (hadj.2 2)⟩
    exact absurd hcl (by rw [hpair u hu v hv huv]; decide)
  refine ⟨S, hcard, hind, ?_⟩
  intro T hT hsub
  apply Finset.Subset.antisymm _ hsub
  intro y hyT
  let v : Vec3N := ((y 0).val, (y 1).val, (y 2).val)
  have hv0 : (y 0).val < 7 := ZMod.val_lt (y 0)
  have hv1 : (y 1).val < 7 := ZMod.val_lt (y 1)
  have hv2 : (y 2).val < 7 := ZMod.val_lt (y 2)
  have hv_eq : toFin3 v = y := by
    funext i
    fin_cases i <;> simp [toFin3, v]
  obtain ⟨u, hu, hcl⟩ := hdom (y 0).val (y 1).val (y 2).val hv0 hv1 hv2
  have huS : toFin3 u ∈ S := by
    simp only [S, List.mem_toFinset, List.mem_map]
    exact ⟨u, hu, rfl⟩
  by_cases heq : toFin3 u = y
  · rw [← heq]; exact huS
  · exfalso
    have hu' := hlt u hu
    simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu'
    simp only [vec3C7Close, Bool.and_eq_true] at hcl
    have hadj : (strongPowPi C7 3).Adj (toFin3 u) y := by
      refine ⟨heq, fun i => ?_⟩
      rw [← hv_eq]
      fin_cases i
      · exact (c7CloseNat_iff_zmod _ _ hu'.1.1 hv0).mp hcl.1.1
      · exact (c7CloseNat_iff_zmod _ _ hu'.1.2 hv1).mp hcl.1.2
      · exact (c7CloseNat_iff_zmod _ _ hu'.2 hv2).mp hcl.2
    exact hT (hsub huS) hyT heq hadj

private def nonext32List0 : List Vec3N := [
  (0,0,1), (0,2,0), (1,0,4), (1,2,2), (1,2,4), (1,4,1), (1,4,3), (2,1,6),
  (2,3,6), (2,5,5), (2,6,0), (2,6,2), (3,1,1), (3,1,3), (3,3,1), (3,3,3),
  (4,0,6), (4,2,5), (4,4,5), (4,5,0), (4,5,2), (4,6,4), (5,0,1), (5,1,3),
  (5,2,0), (6,1,5), (6,3,2), (6,3,4), (6,4,6), (6,5,1), (6,5,3), (6,6,5)
]

private def nonext32List1 : List Vec3N := [
  (0,0,2), (0,1,0), (1,0,4), (1,2,2), (1,2,4), (1,4,1), (1,4,3), (2,1,6),
  (2,3,6), (2,5,5), (2,6,0), (2,6,2), (3,1,1), (3,1,3), (3,3,1), (3,3,3),
  (4,0,6), (4,2,5), (4,4,5), (4,5,0), (4,5,2), (4,6,4), (5,0,1), (5,1,3),
  (5,2,0), (6,1,5), (6,3,2), (6,3,4), (6,4,6), (6,5,1), (6,5,3), (6,6,5)
]

private def nonext32List2 : List Vec3N := [
  (0,0,2), (0,2,0), (1,0,4), (1,2,2), (1,2,4), (1,4,1), (1,4,3), (1,6,0),
  (2,1,6), (2,3,6), (2,5,5), (2,6,2), (3,1,1), (3,1,3), (3,3,1), (3,3,3),
  (4,0,6), (4,2,5), (4,4,5), (4,5,0), (4,5,2), (4,6,4), (5,0,1), (5,1,3),
  (5,2,0), (6,1,5), (6,3,2), (6,3,4), (6,4,6), (6,5,1), (6,5,3), (6,6,5)
]

private def nonext32List3 : List Vec3N := [
  (0,0,2), (0,2,0), (1,0,4), (1,2,2), (1,2,4), (1,4,1), (1,4,3), (2,1,6),
  (2,3,6), (2,5,5), (2,6,0), (2,6,2), (3,1,1), (3,1,3), (3,3,1), (3,3,3),
  (4,0,6), (4,2,5), (4,4,5), (4,5,0), (4,5,2), (4,6,4), (5,1,3), (5,2,0),
  (6,0,0), (6,1,5), (6,3,2), (6,3,4), (6,4,6), (6,5,1), (6,5,3), (6,6,5)
]

private def nonext32List4 : List Vec3N := [
  (0,0,2), (0,2,0), (0,6,0), (1,0,4), (1,2,2), (1,2,4), (1,4,1), (1,4,3),
  (2,1,6), (2,3,6), (2,5,5), (2,6,0), (2,6,2), (3,1,1), (3,1,3), (3,3,1),
  (3,3,3), (4,0,6), (4,2,5), (4,4,5), (4,5,0), (4,5,2), (4,6,4), (5,0,1),
  (5,1,3), (5,2,0), (6,1,5), (6,3,2), (6,3,4), (6,4,6), (6,5,3), (6,6,5)
]

private theorem nonext32_ok0 : isMaximalIndep32C7 nonext32List0 = true := rfl
private theorem nonext32_ok1 : isMaximalIndep32C7 nonext32List1 = true := rfl
private theorem nonext32_ok2 : isMaximalIndep32C7 nonext32List2 = true := rfl
private theorem nonext32_ok3 : isMaximalIndep32C7 nonext32List3 = true := rfl
private theorem nonext32_ok4 : isMaximalIndep32C7 nonext32List4 = true := rfl

/-- **`thmC_C_nonext32` (Refutation of Rigid-Band `d=3→4` Holonomy Lift Premise):**
There exists a maximal independent set of cardinality `32` in `C₇³` (extending to NO `33`-set).
All five witnesses from `wc_c1_3c_max32.json` are certified pure-kernel above (`nonext32_ok0..4`). -/
theorem thmC_C_nonext32 :
    ∃ S : Finset (Fin 3 → Fin 7),
      S.card = 32 ∧
      (strongPowPi (SimpleGraph.cycleGraph 7) 3).IsIndepSet (S : Set (Fin 3 → Fin 7)) ∧
      ∀ T : Finset (Fin 3 → Fin 7),
        (strongPowPi (SimpleGraph.cycleGraph 7) 3).IsIndepSet (T : Set (Fin 3 → Fin 7)) →
        S ⊆ T → T = S := by
  obtain ⟨S, hcard, hind, hmax⟩ := isMaximalIndep32C7_sound nonext32List0 nonext32_ok0
  let e : strongPowPi C7 3 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 3 :=
    { toEquiv := Equiv.piCongrRight (fun _ => c7IsoCycleGraph.toEquiv)
      map_rel_iff' := by
        intro f g
        constructor
        · intro ⟨hne, hall⟩
          refine ⟨fun h => hne (by funext i; exact congrArg c7IsoCycleGraph (congrFun h i)), fun i => ?_⟩
          rcases hall i with heq | hadj
          · exact Or.inl (c7IsoCycleGraph.injective heq)
          · exact Or.inr ((c7IsoCycleGraph.map_rel_iff).mp hadj)
        · intro ⟨hne, hall⟩
          refine ⟨fun h => hne (by funext i; exact c7IsoCycleGraph.injective (congrFun h i)), fun i => ?_⟩
          rcases hall i with heq | hadj
          · exact Or.inl (congrArg c7IsoCycleGraph heq)
          · exact Or.inr ((c7IsoCycleGraph.map_rel_iff).mpr hadj) }
  let S' : Finset (Fin 3 → Fin 7) := S.map e.toEquiv.toEmbedding
  refine ⟨S', by rw [Finset.card_map, hcard], isIndepSet_map_iso e hind, ?_⟩
  intro T hT hsub
  let T0 : Finset (Fin 3 → ZMod 7) := T.map e.symm.toEquiv.toEmbedding
  have hT0 : (strongPowPi C7 3).IsIndepSet (T0 : Set (Fin 3 → ZMod 7)) :=
    isIndepSet_map_iso e.symm hT
  have hsub0 : S ⊆ T0 := by
    intro x hx
    have hx' : e x ∈ T := hsub (Finset.mem_map.mpr ⟨x, hx, rfl⟩)
    exact Finset.mem_map.mpr ⟨e x, hx', e.symm_apply_apply x⟩
  have hEq0 : T0 = S := hmax T0 hT0 hsub0
  ext y
  constructor
  · intro hy
    have hy0 : e.symm y ∈ T0 := Finset.mem_map.mpr ⟨y, hy, rfl⟩
    rw [hEq0] at hy0
    exact Finset.mem_map.mpr ⟨e.symm y, hy0, e.apply_symm_apply y⟩
  · exact fun hy => hsub hy

/-! ## Section 5: Primal `C₇⁵` Symmetry Obstructions (Wedge B: `ℤ₅`/`ℤ₁₀` Mod-10 & Centroid Fixed Point) -/

/-- Exact sum identity for the `C₅` quadratic-lift factors:
`∑_{k ∈ ZMod 5} (c k ^ 2 + (c (k + 1) + c (k + 4)) * (c (k + 2) + c (k + 3))) = (∑_x c x) ^ 2`. -/
theorem c5_quad_lift_sum_eq (c : ZMod 5 → ℕ) :
    (∑ k : ZMod 5, (c k ^ 2 + (c (k + 1) + c (k + 4)) * (c (k + 2) + c (k + 3)))) =
      (∑ x : ZMod 5, c x) ^ 2 := by
  have huniv : (Finset.univ : Finset (ZMod 5)) = {0, 1, 2, 3, 4} := by decide
  have hnd0 : (0 : ZMod 5) ∉ ({1, 2, 3, 4} : Finset (ZMod 5)) := by decide
  have hnd1 : (1 : ZMod 5) ∉ ({2, 3, 4} : Finset (ZMod 5)) := by decide
  have hnd2 : (2 : ZMod 5) ∉ ({3, 4} : Finset (ZMod 5)) := by decide
  have hnd3 : (3 : ZMod 5) ∉ ({4} : Finset (ZMod 5)) := by decide
  simp only [huniv, Finset.sum_insert hnd0, Finset.sum_insert hnd1, Finset.sum_insert hnd2,
    Finset.sum_insert hnd3, Finset.sum_singleton]
  have h01 : (0 : ZMod 5) + 1 = 1 := by decide
  have h02 : (0 : ZMod 5) + 2 = 2 := by decide
  have h03 : (0 : ZMod 5) + 3 = 3 := by decide
  have h04 : (0 : ZMod 5) + 4 = 4 := by decide
  have h11 : (1 : ZMod 5) + 1 = 2 := by decide
  have h12 : (1 : ZMod 5) + 2 = 3 := by decide
  have h13 : (1 : ZMod 5) + 3 = 4 := by decide
  have h14 : (1 : ZMod 5) + 4 = 0 := by decide
  have h21 : (2 : ZMod 5) + 1 = 3 := by decide
  have h22 : (2 : ZMod 5) + 2 = 4 := by decide
  have h23 : (2 : ZMod 5) + 3 = 0 := by decide
  have h24 : (2 : ZMod 5) + 4 = 1 := by decide
  have h31 : (3 : ZMod 5) + 1 = 4 := by decide
  have h32 : (3 : ZMod 5) + 2 = 0 := by decide
  have h33 : (3 : ZMod 5) + 3 = 1 := by decide
  have h34 : (3 : ZMod 5) + 4 = 2 := by decide
  have h41 : (4 : ZMod 5) + 1 = 0 := by decide
  have h42 : (4 : ZMod 5) + 2 = 1 := by decide
  have h43 : (4 : ZMod 5) + 3 = 2 := by decide
  have h44 : (4 : ZMod 5) + 4 = 3 := by decide
  rw [h01, h02, h03, h04, h11, h12, h13, h14, h21, h22, h23, h24,
    h31, h32, h33, h34, h41, h42, h43, h44]
  ring

/-- Cyclic 5-coordinate rotation on `(Fin 5 → ZMod 7)`. -/
def rot5 (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7 := fun i => x (i + 1)

/-- Central inversion `-I₅` on `(Fin 5 → ZMod 7)`. -/
def neg5 (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7 := fun i => -x i

private def actZ10 (g : Fin 2 × Fin 5) (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7 :=
  fun i => if g.1 = 0 then x (i + g.2) else -x (i + g.2)

private theorem actZ10_zero (x : Fin 5 → ZMod 7) : actZ10 (0, 0) x = x := by
  funext i; simp [actZ10]

private theorem fin5_add_assoc (a b c : Fin 5) : a + b + c = a + (b + c) := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;> decide

private theorem actZ10_mul (g h : Fin 2 × Fin 5) (x : Fin 5 → ZMod 7) :
    actZ10 g (actZ10 h x) = actZ10 (g.1 + h.1, g.2 + h.2) x := by
  funext i
  rcases g with ⟨g1, g2⟩; rcases h with ⟨h1, h2⟩
  fin_cases g1 <;> fin_cases h1 <;> simp [actZ10, fin5_add_assoc]

private theorem shift5_mem_of_rot {I : Finset (Fin 5 → ZMod 7)}
    (hrot : ∀ x ∈ I, rot5 x ∈ I) :
    ∀ (k : Fin 5) {x : Fin 5 → ZMod 7}, x ∈ I → (fun i : Fin 5 => x (i + k)) ∈ I := by
  intro k x hx
  have h1 : rot5 x ∈ I := hrot x hx
  have h2 : rot5 (rot5 x) ∈ I := hrot _ h1
  have h3 : rot5 (rot5 (rot5 x)) ∈ I := hrot _ h2
  have h4 : rot5 (rot5 (rot5 (rot5 x))) ∈ I := hrot _ h3
  fin_cases k
  · simpa using hx
  · exact h1
  · convert h2 using 1; funext i; simp [rot5, fin5_add_assoc]
  · convert h3 using 1; funext i; simp [rot5, fin5_add_assoc]
  · convert h4 using 1; funext i; simp [rot5, fin5_add_assoc]

private theorem actZ10_mem_of_inv {I : Finset (Fin 5 → ZMod 7)}
    (hrot : ∀ x ∈ I, rot5 x ∈ I) (hneg : ∀ x ∈ I, neg5 x ∈ I) :
    ∀ (g : Fin 2 × Fin 5) {x : Fin 5 → ZMod 7}, x ∈ I → actZ10 g x ∈ I := by
  rintro ⟨s, k⟩ x hx
  have hk : (fun i : Fin 5 => x (i + k)) ∈ I := shift5_mem_of_rot hrot k hx
  fin_cases s
  · exact hk
  · exact hneg _ hk

private theorem zmod7_eq_neg_imp_zero (a : ZMod 7) (h : -a = a) : a = 0 := by
  revert a h; decide

private theorem actZ10_free_off_diag {x : Fin 5 → ZMod 7}
    (hoff : ¬ ∀ i : Fin 5, x i = x 0) :
    Function.Injective (fun g : Fin 2 × Fin 5 => actZ10 g x) := by
  intro g h hgh
  have hdiff : actZ10 (g.1 - h.1, g.2 - h.2) x = x := by
    have hinv : actZ10 (-h.1, -h.2) (actZ10 g x) = actZ10 (-h.1, -h.2) (actZ10 h x) :=
      congrArg (actZ10 (-h.1, -h.2)) hgh
    rw [actZ10_mul, actZ10_mul] at hinv
    have h1 : (-h.1 + h.1, -h.2 + h.2) = (0, 0) := by
      ext <;> simp
    have h2 : (-h.1 + g.1, -h.2 + g.2) = (g.1 - h.1, g.2 - h.2) := by
      ext <;> simp [sub_eq_add_neg, add_comm]
    rw [h1, h2, actZ10_zero] at hinv
    exact hinv
  have hzero : (g.1 - h.1, g.2 - h.2) = (0, 0) := by
    rcases g with ⟨g1, g2⟩; rcases h with ⟨h1, h2⟩
    dsimp only at hdiff ⊢
    generalize g1 - h1 = s at hdiff ⊢
    generalize g2 - h2 = k at hdiff ⊢
    fin_cases s
    · fin_cases k
      · rfl
      · exfalso; apply hoff; intro i
        have hstep : ∀ j : Fin 5, x (j + 1) = x j := fun j => congrFun hdiff j
        have h1 : x 1 = x 0 := hstep 0
        have h2 : x 2 = x 1 := hstep 1
        have h3 : x 3 = x 2 := hstep 2
        have h4 : x 4 = x 3 := hstep 3
        fin_cases i <;> simp [h1, h2, h3, h4]
      · exfalso; apply hoff; intro i
        have hstep : ∀ j : Fin 5, x (j + 2) = x j := fun j => congrFun hdiff j
        have h2 : x 2 = x 0 := hstep 0
        have h4 : x 4 = x 2 := hstep 2
        have h1 : x 1 = x 4 := hstep 4
        have h3 : x 3 = x 1 := hstep 1
        fin_cases i <;> simp [h1, h2, h3, h4]
      · exfalso; apply hoff; intro i
        have hstep : ∀ j : Fin 5, x (j + 3) = x j := fun j => congrFun hdiff j
        have h3 : x 3 = x 0 := hstep 0
        have h1 : x 1 = x 3 := hstep 3
        have h4 : x 4 = x 1 := hstep 1
        have h2 : x 2 = x 4 := hstep 4
        fin_cases i <;> simp [h1, h2, h3, h4]
      · exfalso; apply hoff; intro i
        have hstep : ∀ j : Fin 5, x (j + 4) = x j := fun j => congrFun hdiff j
        have h4 : x 4 = x 0 := hstep 0
        have h3 : x 3 = x 4 := hstep 4
        have h2 : x 2 = x 3 := hstep 3
        have h1 : x 1 = x 2 := hstep 2
        fin_cases i <;> simp [h1, h2, h3, h4]
    · exfalso; apply hoff
      have hneg_all : ∀ i : Fin 5, -x (i + k) = x i := fun i => congrFun hdiff i
      have h5 : ∀ i : Fin 5, -x i = x i := by
        intro i
        have a1 := hneg_all i
        have a2 := hneg_all (i + k)
        have a3 := hneg_all (i + k + k)
        have a4 := hneg_all (i + k + k + k)
        have a5 := hneg_all (i + k + k + k + k)
        have hwrap : i + k + k + k + k + k = i := by
          have hk5 : k + k + k + k + k = 0 := by fin_cases k <;> decide
          calc i + k + k + k + k + k = i + (k + k + k + k + k) := by abel
            _ = i + 0 := by rw [hk5]
            _ = i := add_zero i
        rw [hwrap] at a5
        have hsym : x i = -x i := by
          calc x i = -x (i + k) := a1.symm
            _ = -(-x (i + k + k)) := by rw [← a2]
            _ = x (i + k + k) := neg_neg _
            _ = -x (i + k + k + k) := a3.symm
            _ = -(-x (i + k + k + k + k)) := by rw [← a4]
            _ = x (i + k + k + k + k) := neg_neg _
            _ = -x i := a5.symm
        exact hsym.symm
      have hz : ∀ i : Fin 5, x i = 0 := fun i => zmod7_eq_neg_imp_zero (x i) (h5 i)
      intro i; rw [hz i, hz 0]
  have h1 : g.1 = h.1 := sub_eq_zero.mp (congrArg Prod.fst hzero)
  have h2 : g.2 = h.2 := sub_eq_zero.mp (congrArg Prod.snd hzero)
  exact Prod.ext h1 h2

private theorem c7_indepNum_le_three : C7.indepNum ≤ 3 := by
  have hiso : strongPowPi (SimpleGraph.cycleGraph 7) 1 ≃g C7 :=
    { toEquiv :=
        { toFun := fun f => c7IsoCycleGraph.symm (f 0)
          invFun := fun x _ => c7IsoCycleGraph x
          left_inv := fun f => by funext i; fin_cases i; exact c7IsoCycleGraph.apply_symm_apply (f 0)
          right_inv := fun x => c7IsoCycleGraph.symm_apply_apply x }
      map_rel_iff' := by
        intro f g
        simp only [strongPowPi_adj, Equiv.coe_fn_mk]
        constructor
        · intro hadj
          have h0 : (SimpleGraph.cycleGraph 7).Adj (f 0) (g 0) :=
            (c7IsoCycleGraph.symm.map_rel_iff).mp hadj
          refine ⟨fun h => (SimpleGraph.cycleGraph 7).ne_of_adj h0 (congrFun h 0), fun i => ?_⟩
          fin_cases i; exact Or.inr h0
        · intro ⟨hne, hall⟩
          rcases hall 0 with heq | hadj
          · exfalso; apply hne; funext i; fin_cases i; exact heq
          · exact (c7IsoCycleGraph.symm.map_rel_iff).mpr hadj }
  rw [← iso_indepNum_eq hiso, alpha_c7_pow1]

/-- **`no_z10_indep_mod10_c7_pow5` (Wedge B Theorem 2A-2 — Pure Algebra):**
Every `ℤ₁₀ = ⟨-I₅⟩ × ℤ₅`-invariant independent set `I ⊆ C₇⁵` satisfies `|I| % 10 ≤ 3`,
unconditionally ruling out `|I| ∈ {367, 368, 369}` (and explaining why `ref367` CANNOT be
centrally symmetric even though its external 1-shell `S₁(ref367)` IS `-I₅`-invariant!). -/
theorem no_z10_indep_mod10_c7_pow5
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hrot : ∀ x ∈ I, rot5 x ∈ I)
    (hneg : ∀ x ∈ I, neg5 x ∈ I) :
    I.card % 10 ≤ 3 := by
  classical
  let Idiag : Finset (Fin 5 → ZMod 7) := I.filter (fun x => ∀ i : Fin 5, x i = x 0)
  let Ioff : Finset (Fin 5 → ZMod 7) := I.filter (fun x => ¬ ∀ i : Fin 5, x i = x 0)
  have hsplit : I.card = Idiag.card + Ioff.card := by
    simpa [Idiag, Ioff] using (Finset.card_filter_add_card_filter_not
      (s := I) (p := fun x : Fin 5 → ZMod 7 => ∀ i : Fin 5, x i = x 0)).symm
  have hdiag_le : Idiag.card ≤ 3 := by
    have hinj : Set.InjOn (fun x : Fin 5 → ZMod 7 => x 0) (Idiag : Set (Fin 5 → ZMod 7)) := by
      intro x hx y hy h0
      simp only [Idiag, Finset.mem_coe, Finset.mem_filter] at hx hy
      funext i
      rw [hx.2 i, hy.2 i]
      exact h0
    have hind : C7.IsIndepSet ((Idiag.image (fun x => x 0) : Finset (ZMod 7)) : Set (ZMod 7)) := by
      intro a ha b hb hne hadj
      simp only [Idiag, Finset.mem_coe, Finset.mem_image, Finset.mem_filter] at ha hb
      rcases ha with ⟨x, ⟨hxI, hxD⟩, rfl⟩
      rcases hb with ⟨y, ⟨hyI, hyD⟩, rfl⟩
      have hxy : x ≠ y := fun h => hne (congrFun h 0)
      have hadj5 : (strongPowPi C7 5).Adj x y := by
        refine ⟨hxy, fun i => Or.inr ?_⟩
        rw [hxD i, hyD i]
        exact hadj
      exact hI hxI hyI hxy hadj5
    calc Idiag.card
        = (Idiag.image (fun x => x 0)).card := (Finset.card_image_of_injOn hinj).symm
      _ ≤ C7.indepNum := hind.card_le_indepNum
      _ ≤ 3 := c7_indepNum_le_three
  let orb : (Fin 5 → ZMod 7) → Finset (Fin 5 → ZMod 7) :=
    fun x => (Finset.univ : Finset (Fin 2 × Fin 5)).image (fun g => actZ10 g x)
  have horb_off : ∀ x ∈ Ioff, orb x ⊆ Ioff := by
    intro x hx y hy
    simp only [Ioff, orb, Finset.mem_filter, Finset.mem_image, Finset.mem_univ, true_and] at hx hy ⊢
    rcases hy with ⟨⟨s, k⟩, rfl⟩
    refine ⟨actZ10_mem_of_inv hrot hneg (s, k) hx.1, ?_⟩
    intro hall
    apply hx.2
    intro i
    have h1 := hall (i - k)
    have h2 := hall (0 - k)
    fin_cases s
    · simp only [actZ10, sub_add_cancel] at h1 h2
      exact h1.trans h2.symm
    · simp only [actZ10, sub_add_cancel] at h1 h2
      exact neg_inj.mp (h1.trans h2.symm)
  have horb_card : ∀ x ∈ Ioff, (orb x).card = 10 := by
    intro x hx
    have hoff : ¬ ∀ i : Fin 5, x i = x 0 := (Finset.mem_filter.mp hx).2
    change ((Finset.univ : Finset (Fin 2 × Fin 5)).image (fun g => actZ10 g x)).card = 10
    rw [Finset.card_image_of_injective _ (actZ10_free_off_diag hoff)]
    decide
  have horb_eq_or_disj : ∀ x y : Fin 5 → ZMod 7, orb x = orb y ∨ Disjoint (orb x) (orb y) := by
    intro x y
    by_cases hne : (orb x ∩ orb y).Nonempty
    · left
      rcases hne with ⟨z, hz⟩
      rw [Finset.mem_inter] at hz
      simp only [orb, Finset.mem_image, Finset.mem_univ, true_and] at hz
      rcases hz with ⟨⟨g, rfl⟩, ⟨h, hEq⟩⟩
      have hxy : y = actZ10 (g.1 - h.1, g.2 - h.2) x := by
        have h1 := congrArg (actZ10 (-h.1, -h.2)) hEq
        rw [actZ10_mul, actZ10_mul] at h1
        have hz1 : (-h.1 + h.1, -h.2 + h.2) = (0, 0) := by ext <;> simp
        have hz2 : (-h.1 + g.1, -h.2 + g.2) = (g.1 - h.1, g.2 - h.2) := by
          ext <;> simp [sub_eq_add_neg, add_comm]
        rw [hz1, hz2, actZ10_zero] at h1
        exact h1
      ext w
      simp only [orb, Finset.mem_image, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨a, rfl⟩
        refine ⟨(a.1 - (g.1 - h.1), a.2 - (g.2 - h.2)), ?_⟩
        rw [hxy, actZ10_mul]
        congr 1; ext <;> simp
      · rintro ⟨b, rfl⟩
        refine ⟨(b.1 + (g.1 - h.1), b.2 + (g.2 - h.2)), ?_⟩
        rw [hxy, actZ10_mul]
    · right
      exact Finset.disjoint_iff_inter_eq_empty.mpr (Finset.not_nonempty_iff_eq_empty.mp hne)
  have hmem_self : ∀ x : Fin 5 → ZMod 7, x ∈ orb x := fun x =>
    Finset.mem_image.mpr ⟨(0, 0), Finset.mem_univ _, actZ10_zero x⟩
  let Orbs : Finset (Finset (Fin 5 → ZMod 7)) := Ioff.image orb
  have hbiUnion : Orbs.biUnion id = Ioff := by
    ext y
    simp only [Orbs, Finset.mem_biUnion, Finset.mem_image, id_eq]
    constructor
    · rintro ⟨O, ⟨x, hx, rfl⟩, hyO⟩
      exact horb_off x hx hyO
    · intro hy
      exact ⟨orb y, ⟨y, hy, rfl⟩, hmem_self y⟩
  have hdisj : Set.PairwiseDisjoint (Orbs : Set (Finset (Fin 5 → ZMod 7))) id := by
    intro O₁ hO₁ O₂ hO₂ hne
    simp only [Orbs, Finset.mem_coe, Finset.mem_image] at hO₁ hO₂
    rcases hO₁ with ⟨x₁, _, rfl⟩
    rcases hO₂ with ⟨x₂, _, rfl⟩
    exact (horb_eq_or_disj x₁ x₂).resolve_left hne
  have hoff_div : Ioff.card = Orbs.card * 10 := by
    calc Ioff.card
        = (Orbs.biUnion id).card := congrArg Finset.card hbiUnion.symm
      _ = ∑ O ∈ Orbs, O.card := Finset.card_biUnion hdisj
      _ = ∑ _O ∈ Orbs, 10 := by
            refine Finset.sum_congr rfl fun O hO => ?_
            rcases Finset.mem_image.mp hO with ⟨x, hx, rfl⟩
            exact horb_card x hx
      _ = Orbs.card * 10 := by rw [Finset.sum_const, smul_eq_mul]
  rw [hsplit, hoff_div]
  omega

/-- Corollary: NO `ℤ₁₀`-invariant independent set in `C₇⁵` has cardinality `367`, `368`, or `369`. -/
theorem no_z10_indep_367_368_369
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hrot : ∀ x ∈ I, rot5 x ∈ I)
    (hneg : ∀ x ∈ I, neg5 x ∈ I) :
    I.card ≠ 367 ∧ I.card ≠ 368 ∧ I.card ≠ 369 := by
  have h := no_z10_indep_mod10_c7_pow5 I hI hrot hneg
  omega

/-- **`no_z5_indep_mod5_c7_pow5` (Wedge B Companion `ℤ₅`-Residue Obstruction):**
Every `ℤ₅`-invariant independent set `I ⊆ C₇⁵` satisfies `|I| % 5 ≤ 3` (forbidding `|I| = 369`). -/
theorem no_z5_indep_mod5_c7_pow5
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hrot : ∀ x ∈ I, rot5 x ∈ I) :
    I.card % 5 ≤ 3 := by
  classical
  let Idiag : Finset (Fin 5 → ZMod 7) := I.filter (fun x => ∀ i : Fin 5, x i = x 0)
  let Ioff : Finset (Fin 5 → ZMod 7) := I.filter (fun x => ¬ ∀ i : Fin 5, x i = x 0)
  have hsplit : I.card = Idiag.card + Ioff.card := by
    simpa [Idiag, Ioff] using (Finset.card_filter_add_card_filter_not
      (s := I) (p := fun x : Fin 5 → ZMod 7 => ∀ i : Fin 5, x i = x 0)).symm
  have hdiag_le : Idiag.card ≤ 3 := by
    have hinj : Set.InjOn (fun x : Fin 5 → ZMod 7 => x 0) (Idiag : Set (Fin 5 → ZMod 7)) := by
      intro x hx y hy h0
      simp only [Idiag, Finset.mem_coe, Finset.mem_filter] at hx hy
      funext i; rw [hx.2 i, hy.2 i]; exact h0
    have hind : C7.IsIndepSet ((Idiag.image (fun x => x 0) : Finset (ZMod 7)) : Set (ZMod 7)) := by
      intro a ha b hb hne hadj
      simp only [Idiag, Finset.mem_coe, Finset.mem_image, Finset.mem_filter] at ha hb
      rcases ha with ⟨x, ⟨hxI, hxD⟩, rfl⟩
      rcases hb with ⟨y, ⟨hyI, hyD⟩, rfl⟩
      have hxy : x ≠ y := fun h => hne (congrFun h 0)
      exact hI hxI hyI hxy ⟨hxy, fun i => Or.inr (by rw [hxD i, hyD i]; exact hadj)⟩
    calc Idiag.card
        = (Idiag.image (fun x => x 0)).card := (Finset.card_image_of_injOn hinj).symm
      _ ≤ C7.indepNum := hind.card_le_indepNum
      _ ≤ 3 := c7_indepNum_le_three
  let act5 : Fin 5 → (Fin 5 → ZMod 7) → (Fin 5 → ZMod 7) := fun k x i => x (i + k)
  have hact_mem : ∀ (k : Fin 5) {x : Fin 5 → ZMod 7}, x ∈ I → act5 k x ∈ I :=
    fun k _ hx => shift5_mem_of_rot hrot k hx
  let orb : (Fin 5 → ZMod 7) → Finset (Fin 5 → ZMod 7) :=
    fun x => (Finset.univ : Finset (Fin 5)).image (fun k => act5 k x)
  have horb_off : ∀ x ∈ Ioff, orb x ⊆ Ioff := by
    intro x hx y hy
    simp only [Ioff, orb, Finset.mem_filter, Finset.mem_image, Finset.mem_univ, true_and] at hx hy ⊢
    rcases hy with ⟨k, rfl⟩
    refine ⟨hact_mem k hx.1, ?_⟩
    intro hall
    apply hx.2
    intro i
    have h1 := hall (i - k)
    have h2 := hall (0 - k)
    simp only [act5, sub_add_cancel] at h1 h2
    rw [h1, ← h2]
  have horb_card : ∀ x ∈ Ioff, (orb x).card = 5 := by
    intro x hx
    have hoff : ¬ ∀ i : Fin 5, x i = x 0 := (Finset.mem_filter.mp hx).2
    have hinj : Function.Injective (fun k : Fin 5 => act5 k x) := by
      intro k₁ k₂ h12
      have h12' : actZ10 (0, k₁) x = actZ10 (0, k₂) x := by
        funext i; simpa [actZ10, act5] using congrFun h12 i
      exact congrArg Prod.snd (actZ10_free_off_diag hoff h12')
    change ((Finset.univ : Finset (Fin 5)).image (fun k => act5 k x)).card = 5
    rw [Finset.card_image_of_injective _ hinj]
    decide
  have horb_eq_or_disj : ∀ x y : Fin 5 → ZMod 7, orb x = orb y ∨ Disjoint (orb x) (orb y) := by
    intro x y
    by_cases hne : (orb x ∩ orb y).Nonempty
    · left
      rcases hne with ⟨z, hz⟩
      rw [Finset.mem_inter] at hz
      simp only [orb, Finset.mem_image, Finset.mem_univ, true_and] at hz
      rcases hz with ⟨⟨g, rfl⟩, ⟨h, hEq⟩⟩
      have hxy : y = act5 (g - h) x := by
        funext i
        have := congrFun hEq (i - h)
        simp only [act5] at this ⊢
        have h1 : i - h + h = i := sub_add_cancel i h
        have h2 : i - h + g = i + (g - h) := by abel
        rw [h1, h2] at this
        exact this
      ext w
      simp only [orb, Finset.mem_image, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨a, rfl⟩
        refine ⟨a - (g - h), ?_⟩
        funext i; simp only [act5, hxy]; congr 1; abel
      · rintro ⟨b, rfl⟩
        refine ⟨b + (g - h), ?_⟩
        funext i; simp only [act5, hxy]; congr 1; abel
    · right
      exact Finset.disjoint_iff_inter_eq_empty.mpr (Finset.not_nonempty_iff_eq_empty.mp hne)
  have hmem_self : ∀ x : Fin 5 → ZMod 7, x ∈ orb x := fun x =>
    Finset.mem_image.mpr ⟨0, Finset.mem_univ _, by funext i; simp [act5]⟩
  let Orbs : Finset (Finset (Fin 5 → ZMod 7)) := Ioff.image orb
  have hbiUnion : Orbs.biUnion id = Ioff := by
    ext y
    simp only [Orbs, Finset.mem_biUnion, Finset.mem_image, id_eq]
    constructor
    · rintro ⟨O, ⟨x, hx, rfl⟩, hyO⟩; exact horb_off x hx hyO
    · intro hy; exact ⟨orb y, ⟨y, hy, rfl⟩, hmem_self y⟩
  have hdisj : Set.PairwiseDisjoint (Orbs : Set (Finset (Fin 5 → ZMod 7))) id := by
    intro O₁ hO₁ O₂ hO₂ hne
    simp only [Orbs, Finset.mem_coe, Finset.mem_image] at hO₁ hO₂
    rcases hO₁ with ⟨x₁, _, rfl⟩
    rcases hO₂ with ⟨x₂, _, rfl⟩
    exact (horb_eq_or_disj x₁ x₂).resolve_left hne
  have hoff_div : Ioff.card = Orbs.card * 5 := by
    calc Ioff.card
        = (Orbs.biUnion id).card := congrArg Finset.card hbiUnion.symm
      _ = ∑ O ∈ Orbs, O.card := Finset.card_biUnion hdisj
      _ = ∑ _O ∈ Orbs, 5 := by
            refine Finset.sum_congr rfl fun O hO => ?_
            rcases Finset.mem_image.mp hO with ⟨x, hx, rfl⟩
            exact horb_card x hx
      _ = Orbs.card * 5 := by rw [Finset.sum_const, smul_eq_mul]
  rw [hsplit, hoff_div]
  omega

/-- **`stab_fixes_centroid_of_not_dvd_seven` (Wedge B Centroid Reduction Theorem):**
For ANY dimension `d`, ANY finite set `I ⊆ (ZMod 7)^d` with `¬ (7 ∣ I.card)` (in particular
`367, 368`), and ANY affine bijection `g(x) = L(x) + b` (with `L` additive + `ZMod 7`-linear,
covering all of `Aut(C₇^d) = ℤ₇^d ⋊ B_d`) stabilizing `I`, `g` fixes the unique centroid
`c(I) = (|I| : ZMod 7)⁻¹ · ∑_{x ∈ I} x`! -/
theorem stab_fixes_centroid_of_not_dvd_seven {d : ℕ}
    (I : Finset (Fin d → ZMod 7)) (hndvd : ¬ (7 ∣ I.card))
    (L : (Fin d → ZMod 7) → (Fin d → ZMod 7))
    (hL_add : ∀ x y, L (x + y) = L x + L y)
    (hL_smul : ∀ (a : ZMod 7) (x : Fin d → ZMod 7), L (fun i => a * x i) = fun i => a * L x i)
    (b : Fin d → ZMod 7)
    (hg_inj : Function.Injective (fun x => L x + b))
    (hstab : I.image (fun x => L x + b) = I) :
    let invN : ZMod 7 := (I.card : ZMod 7) ^ 5
    let cent : Fin d → ZMod 7 := fun i => invN * ∑ x ∈ I, x i
    L cent + b = cent := by
  have hN_ne : (I.card : ZMod 7) ≠ 0 := by
    intro h0
    exact hndvd ((ZMod.natCast_eq_zero_iff I.card 7).mp h0)
  have hL_zero : L 0 = 0 := by
    have h0 := hL_add 0 0
    simp only [add_zero] at h0
    have := congrArg (fun z => z - L 0) h0
    simpa using this.symm
  have hL_sum : ∀ (s : Finset (Fin d → ZMod 7)),
      L (fun i => ∑ x ∈ s, x i) = fun i => ∑ x ∈ s, L x i := by
    intro s
    induction s using Finset.cons_induction with
    | empty =>
      funext i
      simp only [Finset.sum_empty]
      exact congrFun hL_zero i
    | cons a s has ih =>
      have h1 : (fun i => ∑ x ∈ Finset.cons a s has, x i) = a + (fun i => ∑ x ∈ s, x i) := by
        funext i
        change ∑ x ∈ Finset.cons a s has, x i = a i + ∑ x ∈ s, x i
        rw [Finset.sum_cons]
      rw [h1, hL_add, ih]
      funext i
      change L a i + ∑ x ∈ s, L x i = ∑ x ∈ Finset.cons a s has, L x i
      rw [Finset.sum_cons]
  have hsum_eq : (fun i => ∑ x ∈ I, (L x + b) i) = (fun i => ∑ x ∈ I, x i) := by
    funext i
    have himg : ∑ y ∈ I.image (fun x => L x + b), y i = ∑ x ∈ I, (L x + b) i :=
      Finset.sum_image (f := fun y : Fin d → ZMod 7 => y i) (g := fun x => L x + b)
        (fun x _ y _ h => hg_inj h)
    rw [← himg, hstab]
  have hsum_exp : (fun i => ∑ x ∈ I, (L x + b) i) =
      L (fun i => ∑ x ∈ I, x i) + (fun i => (I.card : ZMod 7) * b i) := by
    rw [hL_sum I]
    funext i
    simp only [Pi.add_apply, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul]
  let invN : ZMod 7 := (I.card : ZMod 7) ^ 5
  let cent : Fin d → ZMod 7 := fun i => invN * ∑ x ∈ I, x i
  have hinv_mul : invN * (I.card : ZMod 7) = 1 :=
    (by decide : ∀ a : ZMod 7, a ≠ 0 → a ^ 5 * a = 1) (I.card : ZMod 7) hN_ne
  have hcent_eq : L cent = fun i => invN * L (fun j => ∑ x ∈ I, x j) i := hL_smul invN _
  funext i
  have hi := congrFun (hsum_exp.symm.trans hsum_eq) i
  simp only [Pi.add_apply] at hi ⊢
  rw [congrFun hcent_eq i]
  have hmul := congrArg (fun z => invN * z) hi
  rw [mul_add, ← mul_assoc, hinv_mul, one_mul] at hmul
  exact hmul

/-! ## Section 6: Primal Non-Conic UB & Spectral Obstructions (Wedge D: `D2.1a`, `D3.1`) -/

/-- **`d3_1_cos_pi_div_seven_gt_half` (Load-Bearing Inequality of Wedge D Lemma D3.1):**
`1/2 < cos(π/7)`, forcing `√(2 cos(π/7)) > 1` (hence `1 - √(2 cos(π/7)) < 0`) and
`1 / (4 cos(π/7)²) < 1 / (2 cos(π/7))`, proving the unique product measure on the Delsarte–Lovász
optimal face of `C₇^d` cannot be the power spectrum of any nonnegative function. -/
theorem d3_1_cos_pi_div_seven_gt_half : (1 : ℝ) / 2 < Real.cos (Real.pi / 7) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hlt : Real.pi / 7 < Real.pi / 3 := by linarith
  have hmem1 : Real.pi / 7 ∈ Set.Icc (0 : ℝ) Real.pi := ⟨by linarith, by linarith⟩
  have hmem2 : Real.pi / 3 ∈ Set.Icc (0 : ℝ) Real.pi := ⟨by linarith, by linarith⟩
  have hcos := Real.strictAntiOn_cos hmem1 hmem2 hlt
  rw [Real.cos_pi_div_three] at hcos
  exact hcos

/-- Immediate corollaries of `d3_1_cos_pi_div_seven_gt_half` for Lemma D3.1:
`1 < √(2 cos(π/7))` and `1 / (4 cos(π/7)²) < 1 / (2 cos(π/7))`. -/
theorem d3_1_product_extremal_obstruction :
    let c := Real.cos (Real.pi / 7)
    1 < Real.sqrt (2 * c) ∧ 1 / (4 * c ^ 2) < 1 / (2 * c) := by
  have hc : (1 : ℝ) / 2 < Real.cos (Real.pi / 7) := d3_1_cos_pi_div_seven_gt_half
  have h2c : (1 : ℝ) < 2 * Real.cos (Real.pi / 7) := by linarith
  have hsqrt : (1 : ℝ) < Real.sqrt (2 * Real.cos (Real.pi / 7)) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) h2c
  have hdiv : 1 / (4 * Real.cos (Real.pi / 7) ^ 2) < 1 / (2 * Real.cos (Real.pi / 7)) := by
    have hpos1 : (0 : ℝ) < 2 * Real.cos (Real.pi / 7) := by linarith
    have hpos2 : (0 : ℝ) < 4 * Real.cos (Real.pi / 7) ^ 2 := by positivity
    rw [div_lt_div_iff₀ hpos2 hpos1]
    nlinarith
  exact ⟨hsqrt, hdiv⟩

/-- The signed power duality map `J_p(x) = sgn(x) |x|^{p - 1}` on `ℝ`. -/
noncomputable def lpDualMap (p x : ℝ) : ℝ :=
  if x < 0 then -(|x| ^ (p - 1)) else |x| ^ (p - 1)

/-- `lpDualMap p` is multiplicative for `p > 1`: `J_p(x * y) = J_p(x) * J_p(y)`. -/
theorem lpDualMap_mul {p : ℝ} (hp : 1 < p) (x y : ℝ) :
    lpDualMap p (x * y) = lpDualMap p x * lpDualMap p y := by
  have hp1 : 0 < p - 1 := by linarith
  have habs : |x * y| ^ (p - 1) = |x| ^ (p - 1) * |y| ^ (p - 1) := by
    rw [abs_mul, Real.mul_rpow (abs_nonneg x) (abs_nonneg y)]
  by_cases hx0 : x = 0
  · subst hx0
    simp only [lpDualMap, zero_mul, lt_irrefl, ↓reduceIte, abs_zero, Real.zero_rpow hp1.ne']
  · by_cases hy0 : y = 0
    · subst hy0
      simp only [lpDualMap, mul_zero, lt_irrefl, ↓reduceIte, abs_zero, Real.zero_rpow hp1.ne']
    · rcases lt_or_gt_of_ne hx0 with hxneg | hxpos <;>
      rcases lt_or_gt_of_ne hy0 with hyneg | hypos
      · have hxy : 0 < x * y := mul_pos_of_neg_of_neg hxneg hyneg
        simp only [lpDualMap, hxneg, hyneg, not_lt.mpr hxy.le, ↓reduceIte, neg_mul_neg, habs]
      · have hxy : x * y < 0 := mul_neg_of_neg_of_pos hxneg hypos
        simp only [lpDualMap, hxneg, not_lt.mpr hypos.le, hxy, ↓reduceIte, neg_mul, habs]
      · have hxy : x * y < 0 := mul_neg_of_pos_of_neg hxpos hyneg
        simp only [lpDualMap, not_lt.mpr hxpos.le, hyneg, hxy, ↓reduceIte, mul_neg, habs]
      · have hxy : 0 < x * y := mul_pos hxpos hypos
        simp only [lpDualMap, not_lt.mpr hxpos.le, not_lt.mpr hypos.le, not_lt.mpr hxy.le,
          ↓reduceIte, habs]

/-- **`d2_1a_sip_tensor` (Wedge D Theorem D2.1a — Exact `ℓ_p` Semi-Inner-Product Tensorization):**
For any finite index types `ι₁, ι₂` and `p > 1`, the `ℓ_p` semi-inner product `[x, y]_p = ∑_i x_i J_p(y_i)`
satisfies exact multiplicativity under tensor products:
`[a ⊗ b, c ⊗ e]_p = [a, c]_p · [b, e]_p`. -/
theorem d2_1a_sip_tensor {ι₁ ι₂ : Type*} [Fintype ι₁] [Fintype ι₂] {p : ℝ} (hp : 1 < p)
    (a c : ι₁ → ℝ) (b e : ι₂ → ℝ) :
    (∑ q : ι₁ × ι₂, (a q.1 * b q.2) * lpDualMap p (c q.1 * e q.2)) =
      (∑ i : ι₁, a i * lpDualMap p (c i)) * (∑ j : ι₂, b j * lpDualMap p (e j)) := by
  rw [Fintype.sum_prod_type, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [lpDualMap_mul hp (c i) (e j)]
  ring

/-! ## Section 7: Certified Primal World Records (`α(C₇⁸) ≥ 12,143` & `α(C₇⁹) ≥ 39,676`) & Dual Clique-Cover Pincer -/

private def strongPowPiAddEquiv21 {V : Type*} (G : SimpleGraph V) (d₁ d₂ : ℕ) :
    strongPowPi G (d₁ + d₂) ≃g (strongPowPi G d₁ ⊠ strongPowPi G d₂) where
  toEquiv :=
    { toFun := fun f => (fun i => f (Fin.castAdd d₂ i), fun j => f (Fin.natAdd d₁ j))
      invFun := fun p => Fin.addCases p.1 p.2
      left_inv := fun f => by
        ext k
        refine Fin.addCases (fun i => ?_) (fun j => ?_) k
        · simp [Fin.addCases_left]
        · simp [Fin.addCases_right]
      right_inv := fun _ => by
        ext i <;> simp [Fin.addCases_left, Fin.addCases_right] }
  map_rel_iff' := by
    intro f g
    simp only [strongProd_adj, strongPowPi_adj, Equiv.coe_fn_mk]
    constructor
    · intro ⟨hne, h1, h2⟩
      refine ⟨fun heq => hne (by rw [heq]), fun k => ?_⟩
      refine Fin.addCases (fun i => ?_) (fun j => ?_) k
      · rcases h1 with heq | ⟨_, hall⟩
        · exact Or.inl (congrFun heq i)
        · exact hall i
      · rcases h2 with heq | ⟨_, hall⟩
        · exact Or.inl (congrFun heq j)
        · exact hall j
    · intro ⟨hne, hall⟩
      refine ⟨?_, ?_, ?_⟩
      · intro hpair
        apply hne
        ext k
        refine Fin.addCases (fun i => ?_) (fun j => ?_) k
        · exact congrFun (congrArg Prod.fst hpair) i
        · exact congrFun (congrArg Prod.snd hpair) j
      · by_cases hL : (fun i : Fin d₁ => f (Fin.castAdd d₂ i)) =
            (fun i => g (Fin.castAdd d₂ i))
        · exact Or.inl hL
        · exact Or.inr ⟨hL, fun i => hall (Fin.castAdd d₂ i)⟩
      · by_cases hR : (fun j : Fin d₂ => f (Fin.natAdd d₁ j)) =
            (fun j => g (Fin.natAdd d₁ j))
        · exact Or.inl hR
        · exact Or.inr ⟨hR, fun j => hall (Fin.natAdd d₁ j)⟩

private def strongPowPiCongr21 {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d where
  toEquiv := Equiv.piCongrRight (fun _ => e.toEquiv)
  map_rel_iff' := by
    intro f g
    constructor
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by funext i; exact congrArg e (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (e.injective heq)
      · exact Or.inr ((e.map_rel_iff).mp hadj)
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by funext i; exact e.injective (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (congrArg e heq)
      · exact Or.inr ((e.map_rel_iff).mpr hadj)

/-- Build a 5-fiber subset of `ZMod 5 × V` from five subsets `F : ZMod 5 → Finset V`. -/
private def mkC5FiberSet {V : Type*} [DecidableEq V] (F : ZMod 5 → Finset V) :
    Finset (ZMod 5 × V) :=
  (Finset.univ : Finset (ZMod 5)).biUnion fun h => (F h).image (fun v => (h, v))

private theorem mem_mkC5FiberSet {V : Type*} [DecidableEq V] (F : ZMod 5 → Finset V)
    (p : ZMod 5 × V) : p ∈ mkC5FiberSet F ↔ p.2 ∈ F p.1 := by
  simp only [mkC5FiberSet, Finset.mem_biUnion, Finset.mem_univ, true_and, Finset.mem_image]
  constructor
  · rintro ⟨h, v, hv, hp⟩
    rcases p with ⟨h', v'⟩
    rcases Prod.mk.inj hp with ⟨rfl, rfl⟩
    exact hv
  · intro hp
    exact ⟨p.1, p.2, hp, Prod.eta p⟩

private theorem mkC5FiberSet_filter_card {V : Type*} [DecidableEq V] (F : ZMod 5 → Finset V)
    (h : ZMod 5) :
    ((mkC5FiberSet F).filter (fun p => p.1 = h)).card = (F h).card := by
  refine Finset.card_bij (fun p _ => p.2) ?_ ?_ ?_
  · intro p hp
    simp only [Finset.mem_filter, mem_mkC5FiberSet] at hp
    rw [← hp.2]; exact hp.1
  · intro p₁ hp₁ p₂ hp₂ hv
    simp only [Finset.mem_filter] at hp₁ hp₂
    exact Prod.ext (hp₁.2.trans hp₂.2.symm) hv
  · intro v hv
    refine ⟨(h, v), ?_, rfl⟩
    simp only [Finset.mem_filter, mem_mkC5FiberSet]
    exact ⟨hv, trivial⟩

private theorem mkC5FiberSet_isIndep {V : Type*} [DecidableEq V] {G : SimpleGraph V}
    (F : ZMod 5 → Finset V)
    (hind : ∀ h : ZMod 5, G.IsIndepSet (F h : Set V))
    (hsep : ∀ h₁ h₂ : ZMod 5, Paley5.Adj h₁ h₂ → Sep G (F h₁) (F h₂)) :
    (Paley5 ⊠ G).IsIndepSet (mkC5FiberSet F : Set (ZMod 5 × V)) := by
  intro p hp q hq hne hadj
  rw [Finset.mem_coe, mem_mkC5FiberSet] at hp hq
  rcases hadj with ⟨_, hP, hG⟩
  rcases hP with heq | hadjP
  · have hvne : p.2 ≠ q.2 := fun hv => hne (Prod.ext heq hv)
    have hGadj : G.Adj p.2 q.2 := hG.resolve_left hvne
    rw [heq] at hp
    exact hind q.1 hp hq hvne hGadj
  · exact hsep p.1 q.1 hadjP p.2 hp q.2 hq hG

/-- Zero-split embedding of certified `baseR5` into `Paley5 ⊠ C₇⁵`:
`F 0 = B (359), F 1 = H (8), F 2 = A ∪ N (341), F 3 = D (26), F 4 = V (8)`. -/
private def baseR5Fibers : ZMod 5 → Finset (Fin 5 → ZMod 7)
  | ⟨0, _⟩ => baseR5.P .B
  | ⟨1, _⟩ => baseR5.P .H
  | ⟨2, _⟩ => baseR5.P .A ∪ baseR5.P .N
  | ⟨3, _⟩ => baseR5.P .D
  | ⟨4, _⟩ => baseR5.P .V

private theorem baseR5Fibers_indep :
    (Paley5 ⊠ strongPowPi C7 5).IsIndepSet
      (mkC5FiberSet baseR5Fibers : Set (ZMod 5 × (Fin 5 → ZMod 7))) := by
  apply mkC5FiberSet_isIndep
  · intro h
    fin_cases h
    · exact baseR5.hindep .B
    · exact baseR5.hindep .H
    · -- `A ∪ N` is independent since `Sep A N`
      intro x hx y hy hne hadj
      simp only [baseR5Fibers, Finset.coe_union, Set.mem_union, Finset.mem_coe] at hx hy
      rcases hx with hxA | hxN <;> rcases hy with hyA | hyN
      · exact baseR5.hindep .A hxA hyA hne hadj
      · exact baseR5.hsep .A .N rfl x hxA y hyN (Or.inr hadj)
      · exact baseR5.hsep .N .A rfl x hxN y hyA (Or.inr hadj)
      · exact baseR5.hindep .N hxN hyN hne hadj
    · exact baseR5.hindep .D
    · exact baseR5.hindep .V
  · intro h₁ h₂ hadj
    have hsep_pair : ∀ (A B C : Finset (Fin 5 → ZMod 7)),
        Sep (strongPowPi C7 5) A B → Sep (strongPowPi C7 5) A C →
        Sep (strongPowPi C7 5) A (B ∪ C) := by
      intro A B C hAB hAC x hx y hy
      rcases Finset.mem_union.mp hy with hyB | hyC
      · exact hAB x hx y hyB
      · exact hAC x hx y hyC
    have hsep_pairL : ∀ (A B C : Finset (Fin 5 → ZMod 7)),
        Sep (strongPowPi C7 5) A C → Sep (strongPowPi C7 5) B C →
        Sep (strongPowPi C7 5) (A ∪ B) C := by
      intro A B C hAC hBC x hx y hy
      rcases Finset.mem_union.mp hx with hxA | hxB
      · exact hAC x hxA y hy
      · exact hBC x hxB y hy
    fin_cases h₁ <;> fin_cases h₂ <;>
      first
      | exact absurd hadj (by decide)
      | exact baseR5.hsep _ _ rfl
      | exact hsep_pair _ _ _ (baseR5.hsep _ _ rfl) (baseR5.hsep _ _ rfl)
      | exact hsep_pairL _ _ _ (baseR5.hsep _ _ rfl) (baseR5.hsep _ _ rfl)

private theorem baseR5Fibers_cards :
    (baseR5Fibers 0).card = 359 ∧
    (baseR5Fibers 1).card = 8 ∧
    (baseR5Fibers 2).card = 341 ∧
    (baseR5Fibers 3).card = 26 ∧
    (baseR5Fibers 4).card = 8 := by
  rcases baseR5_w with ⟨hB, hN, hA, hD, _, hH, hV⟩
  have hdisj : Disjoint (baseR5.P .A) (baseR5.P .N) := by
    rw [Finset.disjoint_left]
    intro x hxA hxN
    exact baseR5.hsep .A .N rfl x hxA x hxN (Or.inl rfl)
  refine ⟨hB, hH, ?_, hD, hV⟩
  change (baseR5.P .A ∪ baseR5.P .N).card = 341
  rw [Finset.card_union_of_disjoint hdisj]
  change baseR5.w .A + baseR5.w .N = 341
  omega

private theorem nonres3_mod5 :
    ∀ d : ZMod 5, d ≠ 0 → ((∃ t : ZMod 5, t * t = 3 * d) ↔ ¬ (∃ t : ZMod 5, t * t = d)) := by
  decide

/-- **General Zero-Split `baseR5` Heterogeneous `C₅`-Lift Theorem (`c5_baseR5_het_lift`):**
For ANY dimension `d` and ANY 5-fiber independent set `U` in `Paley5 ⊠ C₇^d`:
`359·|U₀| + 341·|U₁| + 8·|U₂| + 8·|U₃| + 26·|U₄| ≤ α(C₇^{d+5})`. -/
theorem c5_baseR5_het_lift {d : ℕ}
    (U : ZMod 5 → Finset (Fin d → ZMod 7))
    (hind : ∀ h : ZMod 5, (strongPowPi C7 d).IsIndepSet (U h : Set (Fin d → ZMod 7)))
    (hsep : ∀ h₁ h₂ : ZMod 5, Paley5.Adj h₁ h₂ → Sep (strongPowPi C7 d) (U h₁) (U h₂)) :
    359 * (U 0).card + 341 * (U 1).card + 8 * (U 2).card + 8 * (U 3).card + 26 * (U 4).card ≤
      (strongPowPi (SimpleGraph.cycleGraph 7) (d + 5)).indepNum := by
  let ψ3 : Paley5 ≃g Paley5ᶜ := paleyGraphSelfCompl 5 neg1_sq_mod5 3 2 (by decide) nonres3_mod5
  have hlift := fiber_self_compl_quad_lift ψ3 (mkC5FiberSet U)
    (mkC5FiberSet_isIndep U hind hsep) (mkC5FiberSet baseR5Fibers) baseR5Fibers_indep
  have hsum :
      ∑ x : ZMod 5,
        ((mkC5FiberSet U).filter (fun p => p.1 = x)).card *
        ((mkC5FiberSet baseR5Fibers).filter (fun q => q.1 = ψ3.symm x)).card =
      359 * (U 0).card + 341 * (U 1).card + 8 * (U 2).card + 8 * (U 3).card + 26 * (U 4).card := by
    have hrew : ∀ x : ZMod 5,
        ((mkC5FiberSet U).filter (fun p => p.1 = x)).card *
        ((mkC5FiberSet baseR5Fibers).filter (fun q => q.1 = ψ3.symm x)).card =
        (U x).card * (baseR5Fibers (2 * x)).card := fun x => by
      rw [mkC5FiberSet_filter_card, mkC5FiberSet_filter_card]; rfl
    simp_rw [hrew]
    have huniv : (Finset.univ : Finset (ZMod 5)) = {0, 1, 2, 3, 4} := by decide
    have hnd0 : (0 : ZMod 5) ∉ ({1, 2, 3, 4} : Finset (ZMod 5)) := by decide
    have hnd1 : (1 : ZMod 5) ∉ ({2, 3, 4} : Finset (ZMod 5)) := by decide
    have hnd2 : (2 : ZMod 5) ∉ ({3, 4} : Finset (ZMod 5)) := by decide
    have hnd3 : (3 : ZMod 5) ∉ ({4} : Finset (ZMod 5)) := by decide
    rw [huniv, Finset.sum_insert hnd0, Finset.sum_insert hnd1, Finset.sum_insert hnd2,
      Finset.sum_insert hnd3, Finset.sum_singleton]
    have m0 : (2 * 0 : ZMod 5) = 0 := by decide
    have m1 : (2 * 1 : ZMod 5) = 2 := by decide
    have m2 : (2 * 2 : ZMod 5) = 4 := by decide
    have m3 : (2 * 3 : ZMod 5) = 1 := by decide
    have m4 : (2 * 4 : ZMod 5) = 3 := by decide
    rw [m0, m1, m2, m3, m4]
    rcases baseR5Fibers_cards with ⟨c0, c1, c2, c3, c4⟩
    rw [c0, c1, c2, c3, c4]
    ring
  rw [hsum] at hlift
  have hiso1 : strongPowPi C7 (d + 5) ≃g (strongPowPi C7 d ⊠ strongPowPi C7 5) :=
    strongPowPiAddEquiv21 C7 d 5
  have hiso2 : strongPowPi C7 (d + 5) ≃g strongPowPi (SimpleGraph.cycleGraph 7) (d + 5) :=
    strongPowPiCongr21 c7IsoCycleGraph (d + 5)
  rw [← iso_indepNum_eq hiso2, iso_indepNum_eq hiso1]
  exact hlift

/-! ### Pure-Kernel 5-Fiber Checker Infrastructure for `d = 3` (`α(C₇⁸) ≥ 12,143`) & `d = 4` (`α(C₇⁹) ≥ 39,676`) -/

private def crossNoClose {α : Type*} (cl : α → α → Bool) (xs ys : List α) : Bool :=
  xs.all (fun x => ys.all (fun y => !cl x y))

private theorem crossNoClose_sound {α : Type*} {cl : α → α → Bool} {xs ys : List α}
    (h : crossNoClose cl xs ys = true) :
    ∀ x ∈ xs, ∀ y ∈ ys, cl x y = false := by
  intro x hx y hy
  exact (Bool.not_eq_true' _).mp (List.all_eq_true.mp (List.all_eq_true.mp h x hx) y hy)

private abbrev Vec4N := ℕ × ℕ × ℕ × ℕ

private def vec4C7Close (u v : Vec4N) : Bool :=
  c7CloseNat u.1 v.1 && c7CloseNat u.2.1 v.2.1 &&
  c7CloseNat u.2.2.1 v.2.2.1 && c7CloseNat u.2.2.2 v.2.2.2

private def vec4Lt7 (v : Vec4N) : Bool :=
  v.1 < 7 && v.2.1 < 7 && v.2.2.1 < 7 && v.2.2.2 < 7

private def toFin4 (v : Vec4N) : Fin 4 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2.1 : ZMod 7)
  | ⟨3, _⟩ => (v.2.2.2 : ZMod 7)

private theorem toFin4_injOn {u v : Vec4N} (hu : vec4Lt7 u = true) (hv : vec4Lt7 v = true)
    (h : toFin4 u = toFin4 v) : u = v := by
  rcases u with ⟨u0, u1, u2, u3⟩; rcases v with ⟨v0, v1, v2, v3⟩
  simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  exact Prod.ext (zmod7_nat_inj hu.1.1.1 hv.1.1.1 (congrFun h 0))
    (Prod.ext (zmod7_nat_inj hu.1.1.2 hv.1.1.2 (congrFun h 1))
      (Prod.ext (zmod7_nat_inj hu.1.2 hv.1.2 (congrFun h 2))
        (zmod7_nat_inj hu.2 hv.2 (congrFun h 3))))

private theorem list3_indep_and_card (l : List Vec3N) (n : ℕ)
    (hlen : l.length = n) (hnd : l.Nodup)
    (hlt : l.all vec3Lt7 = true) (hpw : pairwiseNoClose vec3C7Close l = true) :
    (l.map toFin3).toFinset.card = n ∧
    (strongPowPi C7 3).IsIndepSet ((l.map toFin3).toFinset : Set (Fin 3 → ZMod 7)) := by
  have hlt' : ∀ u ∈ l, vec3Lt7 u = true := List.all_eq_true.mp hlt
  have hsym : ∀ u v, vec3C7Close u v = vec3C7Close v u := by
    intro u v; simp only [vec3C7Close]
    rw [c7CloseNat_symm_all u.1, c7CloseNat_symm_all u.2.1, c7CloseNat_symm_all u.2.2]
  have hpair := pairwiseNoClose_sound hsym hpw
  have hinj : ∀ u ∈ l, ∀ v ∈ l, toFin3 u = toFin3 v → u = v :=
    fun u hu v hv h => toFin3_injOn (hlt' u hu) (hlt' v hv) h
  constructor
  · rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map, hlen]
  · intro x hx y hy hne hadj
    simp only [Finset.mem_coe, List.mem_toFinset, List.mem_map] at hx hy
    rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
    have huv : u ≠ v := fun h => hne (by rw [h])
    have hu' := hlt' u hu; have hv' := hlt' v hv
    simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
    have hcl : vec3C7Close u v = true := by
      simp only [vec3C7Close, Bool.and_eq_true]
      exact ⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1 hv'.1.1).mpr (hadj.2 0),
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (hadj.2 1)⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (hadj.2 2)⟩
    exact absurd hcl (by rw [hpair u hu v hv huv]; decide)

private theorem list3_sep (l₁ l₂ : List Vec3N)
    (hlt₁ : l₁.all vec3Lt7 = true) (hlt₂ : l₂.all vec3Lt7 = true)
    (hcr : crossNoClose vec3C7Close l₁ l₂ = true) :
    Sep (strongPowPi C7 3) (l₁.map toFin3).toFinset (l₂.map toFin3).toFinset := by
  have hlt₁' : ∀ u ∈ l₁, vec3Lt7 u = true := List.all_eq_true.mp hlt₁
  have hlt₂' : ∀ v ∈ l₂, vec3Lt7 v = true := List.all_eq_true.mp hlt₂
  have hnc := crossNoClose_sound hcr
  intro x hx y hy
  simp only [List.mem_toFinset, List.mem_map] at hx hy
  rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
  have hu' := hlt₁' u hu; have hv' := hlt₂' v hv
  simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
  have hfalse : vec3C7Close u v = false := hnc u hu v hv
  rintro (heq | hadj)
  · have hcl : vec3C7Close u v = true := by
      simp only [vec3C7Close, Bool.and_eq_true]
      exact ⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1 hv'.1.1).mpr (Or.inl (congrFun heq 0)),
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (Or.inl (congrFun heq 1))⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (Or.inl (congrFun heq 2))⟩
    exact absurd hcl (by rw [hfalse]; decide)
  · have hcl : vec3C7Close u v = true := by
      simp only [vec3C7Close, Bool.and_eq_true]
      exact ⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1 hv'.1.1).mpr (hadj.2 0),
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (hadj.2 1)⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (hadj.2 2)⟩
    exact absurd hcl (by rw [hfalse]; decide)

private theorem list4_indep_and_card (l : List Vec4N) (n : ℕ)
    (hlen : l.length = n) (hnd : l.Nodup)
    (hlt : l.all vec4Lt7 = true) (hpw : pairwiseNoClose vec4C7Close l = true) :
    (l.map toFin4).toFinset.card = n ∧
    (strongPowPi C7 4).IsIndepSet ((l.map toFin4).toFinset : Set (Fin 4 → ZMod 7)) := by
  have hlt' : ∀ u ∈ l, vec4Lt7 u = true := List.all_eq_true.mp hlt
  have hsym : ∀ u v, vec4C7Close u v = vec4C7Close v u := by
    intro u v; simp only [vec4C7Close]
    rw [c7CloseNat_symm_all u.1, c7CloseNat_symm_all u.2.1,
      c7CloseNat_symm_all u.2.2.1, c7CloseNat_symm_all u.2.2.2]
  have hpair := pairwiseNoClose_sound hsym hpw
  have hinj : ∀ u ∈ l, ∀ v ∈ l, toFin4 u = toFin4 v → u = v :=
    fun u hu v hv h => toFin4_injOn (hlt' u hu) (hlt' v hv) h
  constructor
  · rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map, hlen]
  · intro x hx y hy hne hadj
    simp only [Finset.mem_coe, List.mem_toFinset, List.mem_map] at hx hy
    rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
    have huv : u ≠ v := fun h => hne (by rw [h])
    have hu' := hlt' u hu; have hv' := hlt' v hv
    simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
    have hcl : vec4C7Close u v = true := by
      simp only [vec4C7Close, Bool.and_eq_true]
      exact ⟨⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1.1 hv'.1.1.1).mpr (hadj.2 0),
               (c7CloseNat_iff_zmod _ _ hu'.1.1.2 hv'.1.1.2).mpr (hadj.2 1)⟩,
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (hadj.2 2)⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (hadj.2 3)⟩
    exact absurd hcl (by rw [hpair u hu v hv huv]; decide)

private theorem list4_sep (l₁ l₂ : List Vec4N)
    (hlt₁ : l₁.all vec4Lt7 = true) (hlt₂ : l₂.all vec4Lt7 = true)
    (hcr : crossNoClose vec4C7Close l₁ l₂ = true) :
    Sep (strongPowPi C7 4) (l₁.map toFin4).toFinset (l₂.map toFin4).toFinset := by
  have hlt₁' : ∀ u ∈ l₁, vec4Lt7 u = true := List.all_eq_true.mp hlt₁
  have hlt₂' : ∀ v ∈ l₂, vec4Lt7 v = true := List.all_eq_true.mp hlt₂
  have hnc := crossNoClose_sound hcr
  intro x hx y hy
  simp only [List.mem_toFinset, List.mem_map] at hx hy
  rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
  have hu' := hlt₁' u hu; have hv' := hlt₂' v hv
  simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
  have hfalse : vec4C7Close u v = false := hnc u hu v hv
  rintro (heq | hadj)
  · have hcl : vec4C7Close u v = true := by
      simp only [vec4C7Close, Bool.and_eq_true]
      exact ⟨⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1.1 hv'.1.1.1).mpr (Or.inl (congrFun heq 0)),
               (c7CloseNat_iff_zmod _ _ hu'.1.1.2 hv'.1.1.2).mpr (Or.inl (congrFun heq 1))⟩,
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (Or.inl (congrFun heq 2))⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (Or.inl (congrFun heq 3))⟩
    exact absurd hcl (by rw [hfalse]; decide)
  · have hcl : vec4C7Close u v = true := by
      simp only [vec4C7Close, Bool.and_eq_true]
      exact ⟨⟨⟨(c7CloseNat_iff_zmod _ _ hu'.1.1.1 hv'.1.1.1).mpr (hadj.2 0),
               (c7CloseNat_iff_zmod _ _ hu'.1.1.2 hv'.1.1.2).mpr (hadj.2 1)⟩,
              (c7CloseNat_iff_zmod _ _ hu'.1.2 hv'.1.2).mpr (hadj.2 2)⟩,
             (c7CloseNat_iff_zmod _ _ hu'.2 hv'.2).mpr (hadj.2 3)⟩
    exact absurd hcl (by rw [hfalse]; decide)

private def w8F0 : List Vec3N := [
  (0, 2, 1), (0, 2, 6), (1, 2, 3), (1, 4, 1), (1, 4, 3), (1, 6, 0), (2, 0, 4), (2, 1, 1),
  (2, 1, 6), (2, 3, 5), (2, 5, 5), (2, 6, 2), (3, 2, 3), (3, 3, 0), (3, 4, 2), (3, 5, 0),
  (4, 0, 6), (4, 1, 1), (4, 2, 5), (4, 4, 4), (4, 6, 2), (4, 6, 4), (5, 1, 3), (5, 3, 0),
  (5, 3, 2), (5, 5, 6), (6, 3, 4), (6, 5, 1)
]
private def w8F1 : List Vec3N := [
  (0, 0, 3), (0, 0, 5), (0, 5, 5), (6, 0, 1), (6, 5, 3)
]
private def w8F2 : List Vec3N := [
  (0, 3, 5), (0, 4, 0), (1, 0, 1), (3, 1, 1), (3, 1, 6), (3, 5, 5), (5, 0, 4), (5, 0, 6),
  (5, 2, 4), (5, 5, 5)
]
private def w8F3 : List Vec3N := [
  (0, 5, 2), (1, 0, 4), (1, 1, 6), (1, 2, 1), (1, 2, 3), (1, 5, 4), (1, 6, 6), (2, 3, 5),
  (2, 4, 0), (2, 4, 2), (3, 0, 4), (3, 2, 3), (3, 6, 0), (3, 6, 2), (4, 3, 1), (4, 3, 6),
  (4, 4, 3), (5, 1, 2), (5, 5, 0), (5, 6, 2), (6, 2, 0), (6, 3, 2)
]
private def w8F4 : List Vec3N := [
  (0, 0, 2), (0, 4, 6), (6, 0, 0), (6, 0, 5), (6, 5, 4)
]

private theorem w8F0_lt : w8F0.all vec3Lt7 = true := rfl
private theorem w8F1_lt : w8F1.all vec3Lt7 = true := rfl
private theorem w8F2_lt : w8F2.all vec3Lt7 = true := rfl
private theorem w8F3_lt : w8F3.all vec3Lt7 = true := rfl
private theorem w8F4_lt : w8F4.all vec3Lt7 = true := rfl

private theorem w8F0_pw : pairwiseNoClose vec3C7Close w8F0 = true := rfl
private theorem w8F1_pw : pairwiseNoClose vec3C7Close w8F1 = true := rfl
private theorem w8F2_pw : pairwiseNoClose vec3C7Close w8F2 = true := rfl
private theorem w8F3_pw : pairwiseNoClose vec3C7Close w8F3 = true := rfl
private theorem w8F4_pw : pairwiseNoClose vec3C7Close w8F4 = true := rfl

private theorem w8_sep01 : crossNoClose vec3C7Close w8F0 w8F1 = true := rfl
private theorem w8_sep12 : crossNoClose vec3C7Close w8F1 w8F2 = true := rfl
private theorem w8_sep23 : crossNoClose vec3C7Close w8F2 w8F3 = true := rfl
private theorem w8_sep34 : crossNoClose vec3C7Close w8F3 w8F4 = true := rfl
private theorem w8_sep40 : crossNoClose vec3C7Close w8F4 w8F0 = true := rfl

private def w8Fibers : ZMod 5 → Finset (Fin 3 → ZMod 7)
  | ⟨0, _⟩ => (w8F0.map toFin3).toFinset
  | ⟨1, _⟩ => (w8F1.map toFin3).toFinset
  | ⟨2, _⟩ => (w8F2.map toFin3).toFinset
  | ⟨3, _⟩ => (w8F3.map toFin3).toFinset
  | ⟨4, _⟩ => (w8F4.map toFin3).toFinset

/-- **NEW PRIMAL WORLD RECORD (`α(C₇⁸) ≥ 12,143`):**
Beats `Pow8Lower.lean` (`12,119`) by `+24` and `CORE_THEORY_MAP.md` (`12,127`) by `+16`!
Certified in pure kernel via the `70`-vertex `[28, 5, 10, 22, 5]` witness in `C₅ ⊠ C₇³`
heterogeneously lifted against zero-split `baseR5` (`[359, 8, 341, 26, 8]`). -/
theorem alpha_c7_pow8_ge_12143 :
    12143 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum := by
  have h0 := list3_indep_and_card w8F0 28 rfl (by decide) w8F0_lt w8F0_pw
  have h1 := list3_indep_and_card w8F1 5 rfl (by decide) w8F1_lt w8F1_pw
  have h2 := list3_indep_and_card w8F2 10 rfl (by decide) w8F2_lt w8F2_pw
  have h3 := list3_indep_and_card w8F3 22 rfl (by decide) w8F3_lt w8F3_pw
  have h4 := list3_indep_and_card w8F4 5 rfl (by decide) w8F4_lt w8F4_pw
  have hs01 := list3_sep w8F0 w8F1 w8F0_lt w8F1_lt w8_sep01
  have hs12 := list3_sep w8F1 w8F2 w8F1_lt w8F2_lt w8_sep12
  have hs23 := list3_sep w8F2 w8F3 w8F2_lt w8F3_lt w8_sep23
  have hs34 := list3_sep w8F3 w8F4 w8F3_lt w8F4_lt w8_sep34
  have hs40 := list3_sep w8F4 w8F0 w8F4_lt w8F0_lt w8_sep40
  have hlift := c5_baseR5_het_lift w8Fibers
    (fun h => by fin_cases h <;> first | exact h0.2 | exact h1.2 | exact h2.2 | exact h3.2 | exact h4.2)
    (fun h₁ h₂ hadj => by
      fin_cases h₁ <;> fin_cases h₂ <;>
        first
        | exact absurd hadj (by decide)
        | exact hs01 | exact hs01.symm
        | exact hs12 | exact hs12.symm
        | exact hs23 | exact hs23.symm
        | exact hs34 | exact hs34.symm
        | exact hs40 | exact hs40.symm)
  change 359 * (w8F0.map toFin3).toFinset.card + 341 * (w8F1.map toFin3).toFinset.card +
    8 * (w8F2.map toFin3).toFinset.card + 8 * (w8F3.map toFin3).toFinset.card +
    26 * (w8F4.map toFin3).toFinset.card ≤ _ at hlift
  rw [h0.1, h1.1, h2.1, h3.1, h4.1] at hlift
  exact hlift

private def w9F0 : List Vec4N := [
  (0, 0, 5, 2), (0, 1, 1, 1), (0, 1, 2, 6), (0, 1, 3, 1), (0, 1, 4, 6), (0, 2, 6, 0), (0, 3, 1, 0), (0, 3, 2, 5),
  (0, 3, 4, 5), (0, 4, 0, 4), (0, 5, 2, 4), (0, 5, 5, 3), (0, 6, 0, 3), (0, 6, 3, 2), (1, 0, 2, 4), (1, 0, 4, 4),
  (1, 1, 0, 3), (1, 2, 2, 3), (1, 2, 5, 2), (1, 3, 0, 2), (1, 3, 3, 0), (1, 4, 2, 2), (1, 4, 5, 1), (1, 4, 6, 6),
  (1, 5, 0, 1), (1, 5, 1, 6), (1, 5, 3, 0), (1, 5, 4, 5), (1, 6, 6, 5), (2, 0, 0, 1), (2, 0, 1, 6), (2, 0, 3, 6),
  (2, 1, 2, 1), (2, 1, 5, 0), (2, 1, 6, 5), (2, 2, 0, 0), (2, 2, 1, 5), (2, 2, 4, 4), (2, 3, 6, 4), (2, 4, 1, 4),
  (2, 4, 4, 3), (2, 5, 6, 3), (2, 6, 2, 2), (2, 6, 4, 2), (3, 0, 6, 3), (3, 1, 1, 3), (3, 1, 4, 2), (3, 2, 3, 6),
  (3, 2, 6, 2), (3, 3, 1, 2), (3, 3, 4, 1), (3, 3, 5, 6), (3, 4, 0, 6), (3, 4, 2, 0), (3, 4, 3, 5), (3, 4, 6, 1),
  (3, 5, 5, 5), (3, 6, 1, 4), (3, 6, 3, 4), (4, 0, 1, 1), (4, 0, 4, 0), (4, 0, 5, 5), (4, 1, 0, 5), (4, 1, 3, 4),
  (4, 1, 6, 0), (4, 2, 5, 4), (4, 3, 0, 4), (4, 3, 3, 3), (4, 4, 5, 3), (4, 5, 1, 2), (4, 5, 3, 2), (4, 5, 4, 0),
  (4, 6, 0, 6), (4, 6, 2, 6), (4, 6, 6, 1), (5, 0, 0, 3), (5, 0, 3, 2), (5, 1, 2, 6), (5, 1, 5, 2), (5, 2, 1, 1),
  (5, 2, 3, 1), (5, 2, 4, 6), (5, 3, 2, 5), (5, 3, 6, 1), (5, 4, 2, 0), (5, 4, 4, 5), (5, 5, 0, 4), (5, 5, 2, 4),
  (5, 6, 5, 3), (6, 0, 2, 4), (6, 0, 6, 0), (6, 2, 0, 3), (6, 3, 5, 3), (6, 4, 1, 2), (6, 4, 3, 2), (6, 4, 4, 0),
  (6, 5, 6, 1), (6, 6, 1, 1), (6, 6, 2, 6), (6, 6, 4, 0), (6, 6, 4, 5)
]
private def w9F1 : List Vec4N := [
  (0, 2, 6, 5), (1, 6, 5, 0), (5, 3, 6, 6), (6, 0, 6, 5), (6, 1, 4, 4), (6, 2, 2, 3), (6, 5, 6, 6)
]
private def w9F2 : List Vec4N := [
  (0, 2, 1, 5), (0, 3, 3, 5), (0, 4, 2, 2), (0, 5, 0, 1), (0, 5, 3, 4), (0, 5, 4, 2), (0, 5, 6, 3), (0, 6, 1, 3),
  (0, 6, 2, 1), (1, 0, 0, 0), (1, 1, 1, 3), (1, 1, 2, 1), (1, 2, 3, 3), (1, 2, 4, 1), (1, 3, 2, 0), (1, 5, 5, 5),
  (2, 0, 2, 6), (2, 1, 0, 5), (2, 2, 2, 5), (2, 2, 4, 6), (2, 2, 6, 2), (2, 3, 0, 4), (2, 4, 3, 2), (2, 4, 4, 0),
  (2, 4, 5, 3), (2, 5, 0, 3), (2, 5, 1, 1), (3, 0, 0, 3), (3, 0, 4, 6), (3, 1, 2, 3), (3, 1, 6, 0), (3, 3, 6, 6),
  (3, 4, 1, 6), (3, 4, 4, 5), (3, 5, 6, 5), (3, 6, 2, 4), (3, 6, 3, 2), (3, 6, 4, 4), (3, 6, 5, 2), (3, 6, 6, 0),
  (4, 0, 6, 5), (4, 1, 1, 5), (4, 1, 4, 4), (4, 2, 6, 4), (4, 3, 1, 4), (4, 3, 2, 2), (4, 3, 4, 3), (4, 3, 5, 1),
  (4, 4, 6, 3), (4, 5, 3, 0), (5, 0, 1, 3), (5, 0, 5, 0), (5, 1, 3, 6), (5, 3, 1, 6), (5, 5, 4, 2), (6, 0, 1, 5),
  (6, 0, 4, 2), (6, 2, 4, 1), (6, 3, 4, 3), (6, 5, 1, 6)
]
private def w9F3 : List Vec4N := [
  (0, 1, 3, 6), (0, 1, 5, 6), (0, 3, 5, 5), (0, 4, 1, 4), (0, 4, 5, 0), (0, 6, 5, 0), (1, 0, 3, 4), (1, 0, 4, 2),
  (1, 0, 5, 4), (1, 0, 6, 2), (1, 2, 0, 0), (1, 4, 0, 6), (1, 5, 2, 6), (1, 6, 0, 5), (2, 2, 5, 4), (2, 3, 1, 2),
  (2, 4, 2, 4), (2, 4, 6, 1), (3, 0, 1, 1), (3, 1, 3, 1), (3, 2, 1, 0), (4, 1, 5, 2), (4, 2, 0, 2), (4, 3, 3, 0),
  (4, 4, 0, 1), (4, 6, 1, 6), (5, 0, 2, 1), (5, 2, 5, 6), (5, 3, 3, 5), (5, 4, 5, 5), (5, 5, 1, 4), (5, 5, 2, 2),
  (5, 5, 3, 4), (5, 5, 5, 0), (5, 6, 0, 1), (5, 6, 6, 3), (6, 0, 3, 4), (6, 1, 0, 0), (6, 1, 6, 2), (6, 2, 1, 3),
  (6, 2, 2, 1), (6, 3, 0, 1), (6, 3, 6, 3), (6, 4, 3, 0), (6, 6, 3, 6), (6, 6, 5, 5)
]
private def w9F4 : List Vec4N := [
  (0, 2, 0, 5), (2, 6, 5, 0), (5, 3, 0, 6), (6, 0, 0, 5), (6, 1, 5, 4), (6, 2, 3, 3), (6, 5, 0, 6)
]

private theorem w9F0_lt : w9F0.all vec4Lt7 = true := rfl
private theorem w9F1_lt : w9F1.all vec4Lt7 = true := rfl
private theorem w9F2_lt : w9F2.all vec4Lt7 = true := rfl
private theorem w9F3_lt : w9F3.all vec4Lt7 = true := rfl
private theorem w9F4_lt : w9F4.all vec4Lt7 = true := rfl

set_option maxRecDepth 4096 in
private theorem w9F0_pw : pairwiseNoClose vec4C7Close w9F0 = true := rfl
private theorem w9F1_pw : pairwiseNoClose vec4C7Close w9F1 = true := rfl
private theorem w9F2_pw : pairwiseNoClose vec4C7Close w9F2 = true := rfl
private theorem w9F3_pw : pairwiseNoClose vec4C7Close w9F3 = true := rfl
private theorem w9F4_pw : pairwiseNoClose vec4C7Close w9F4 = true := rfl

set_option maxRecDepth 4096 in
private theorem w9_sep01 : crossNoClose vec4C7Close w9F0 w9F1 = true := rfl
private theorem w9_sep12 : crossNoClose vec4C7Close w9F1 w9F2 = true := rfl
private theorem w9_sep23 : crossNoClose vec4C7Close w9F2 w9F3 = true := rfl
private theorem w9_sep34 : crossNoClose vec4C7Close w9F3 w9F4 = true := rfl
set_option maxRecDepth 4096 in
private theorem w9_sep40 : crossNoClose vec4C7Close w9F4 w9F0 = true := rfl

private theorem list4_nodup_of_pw {l : List Vec4N} (hpw : pairwiseNoClose vec4C7Close l = true) :
    l.Nodup := by
  have hrefl : ∀ x : Vec4N, vec4C7Close x x = true := fun x => by
    have h1 : ∀ a : ℕ, c7CloseNat a a = true := fun a => by
      simp only [c7CloseNat]
      have : (a + 7 - a % 7) % 7 = 0 := by omega
      simp [this]
    simp [vec4C7Close, h1]
  induction l with
  | nil => exact List.nodup_nil
  | cons a rest ih =>
    simp only [pairwiseNoClose, Bool.and_eq_true] at hpw
    refine List.nodup_cons.mpr ⟨?_, ih hpw.2⟩
    intro hmem
    have hfalse := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpw.1 a hmem)
    exact absurd (hrefl a) (by rw [hfalse]; decide)

private theorem c5_baseR5_het_lift_fibers {d : ℕ}
    (F0 F1 F2 F3 F4 : Finset (Fin d → ZMod 7))
    (h0 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F0 : Set (Fin d → ZMod 7)))
    (h1 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F1 : Set (Fin d → ZMod 7)))
    (h2 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F2 : Set (Fin d → ZMod 7)))
    (h3 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F3 : Set (Fin d → ZMod 7)))
    (h4 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F4 : Set (Fin d → ZMod 7)))
    (hs01 : Sep (strongPowPi (SimpleGraph.cycleGraph 7) d) F0 F1)
    (hs12 : Sep (strongPowPi (SimpleGraph.cycleGraph 7) d) F1 F2)
    (hs23 : Sep (strongPowPi (SimpleGraph.cycleGraph 7) d) F2 F3)
    (hs34 : Sep (strongPowPi (SimpleGraph.cycleGraph 7) d) F3 F4)
    (hs40 : Sep (strongPowPi (SimpleGraph.cycleGraph 7) d) F4 F0) :
    359 * F0.card + 341 * F1.card + 8 * F2.card + 8 * F3.card + 26 * F4.card ≤
      (strongPowPi (SimpleGraph.cycleGraph 7) (d + 5)).indepNum := by
  let fib : ZMod 5 → Finset (Fin d → ZMod 7)
    | ⟨0, _⟩ => F0
    | ⟨1, _⟩ => F1
    | ⟨2, _⟩ => F2
    | ⟨3, _⟩ => F3
    | ⟨4, _⟩ => F4
  exact c5_baseR5_het_lift fib
    (fun h => by fin_cases h <;> first | exact h0 | exact h1 | exact h2 | exact h3 | exact h4)
    (fun h₁ h₂ hadj => by
      fin_cases h₁ <;> fin_cases h₂ <;>
        first
        | exact absurd hadj (by decide)
        | exact hs01 | exact hs01.symm
        | exact hs12 | exact hs12.symm
        | exact hs23 | exact hs23.symm
        | exact hs34 | exact hs34.symm
        | exact hs40 | exact hs40.symm)

/-- **NEW PRIMAL WORLD RECORD (`α(C₇⁹) ≥ 39,676`):**
Beats `Pow9Lower.lean` (`39,652`) by `+24`!
Certified in pure kernel via the `221`-vertex `[101, 7, 60, 46, 7]` witness in `C₅ ⊠ C₇⁴`
heterogeneously lifted against zero-split `baseR5` (`[359, 8, 341, 26, 8]`). -/
theorem alpha_c7_pow9_ge_39676 :
    39676 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum := by
  have h0 := list4_indep_and_card w9F0 101 rfl (list4_nodup_of_pw w9F0_pw) w9F0_lt w9F0_pw
  have h1 := list4_indep_and_card w9F1 7 rfl (list4_nodup_of_pw w9F1_pw) w9F1_lt w9F1_pw
  have h2 := list4_indep_and_card w9F2 60 rfl (list4_nodup_of_pw w9F2_pw) w9F2_lt w9F2_pw
  have h3 := list4_indep_and_card w9F3 46 rfl (list4_nodup_of_pw w9F3_pw) w9F3_lt w9F3_pw
  have h4 := list4_indep_and_card w9F4 7 rfl (list4_nodup_of_pw w9F4_pw) w9F4_lt w9F4_pw
  have hs01 := list4_sep w9F0 w9F1 w9F0_lt w9F1_lt w9_sep01
  have hs12 := list4_sep w9F1 w9F2 w9F1_lt w9F2_lt w9_sep12
  have hs23 := list4_sep w9F2 w9F3 w9F2_lt w9F3_lt w9_sep23
  have hs34 := list4_sep w9F3 w9F4 w9F3_lt w9F4_lt w9_sep34
  have hs40 := list4_sep w9F4 w9F0 w9F4_lt w9F0_lt w9_sep40
  have hlift := c5_baseR5_het_lift_fibers
    (w9F0.map toFin4).toFinset (w9F1.map toFin4).toFinset
    (w9F2.map toFin4).toFinset (w9F3.map toFin4).toFinset
    (w9F4.map toFin4).toFinset
    h0.2 h1.2 h2.2 h3.2 h4.2 hs01 hs12 hs23 hs34 hs40
  rw [h0.1, h1.1, h2.1, h3.1, h4.1] at hlift
  exact hlift

/-! ### Dual Clique-Cover Pincer Theorem (Wedge A Structural Closure of Larger Paley Catalysts) -/

/-- General regular clique-cover bound on strong products: if `S : ι → Finset W` covers each
vertex of `H` exactly `k` times by cliques, then `k · α(G ⊠ H) ≤ |ι| · α(G)`. -/
theorem regular_clique_cover_strongProd_right {V W ι : Type*} [Fintype V] [Fintype W] [Fintype ι]
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W)
    (k : ℕ) (S : ι → Finset W)
    (hclique : ∀ t, ∀ w₁ ∈ S t, ∀ w₂ ∈ S t, w₁ = w₂ ∨ H.Adj w₁ w₂)
    (hdeg : ∀ w : W, (Finset.univ.filter (fun t : ι => w ∈ S t)).card = k) :
    k * (G ⊠ H).indepNum ≤ Fintype.card ι * G.indepNum := by
  classical
  obtain ⟨I, hI_ind, hI_card⟩ := exists_max_indepSet21 (G ⊠ H)
  rw [← hI_card]
  let slab : ι → Finset (V × W) := fun t => I.filter (fun p => p.2 ∈ S t)
  have hslab_le : ∀ t, (slab t).card ≤ G.indepNum := by
    intro t
    have hinj : Set.InjOn Prod.fst ((slab t : Finset (V × W)) : Set (V × W)) := by
      intro p₁ hp₁ p₂ hp₂ hfst
      simp only [slab, Finset.mem_coe, Finset.mem_filter] at hp₁ hp₂
      by_contra hne
      have hadj : (G ⊠ H).Adj p₁ p₂ :=
        ((eq_or_strongProd_adj (G := G) (H := H) (x := p₁) (y := p₂)).mpr
          ⟨Or.inl hfst, hclique t p₁.2 hp₁.2 p₂.2 hp₂.2⟩).resolve_left hne
      exact hI_ind hp₁.1 hp₂.1 hne hadj
    have himg_ind : G.IsIndepSet (((slab t).image Prod.fst : Finset V) : Set V) := by
      intro u hu v hv hne hadj
      simp only [slab, Finset.mem_coe, Finset.mem_image, Finset.mem_filter] at hu hv
      rcases hu with ⟨p₁, ⟨hp₁I, hp₁S⟩, rfl⟩
      rcases hv with ⟨p₂, ⟨hp₂I, hp₂S⟩, rfl⟩
      have hpne : p₁ ≠ p₂ := fun h => hne (congrArg Prod.fst h)
      have hprod : (G ⊠ H).Adj p₁ p₂ :=
        ((eq_or_strongProd_adj (G := G) (H := H) (x := p₁) (y := p₂)).mpr
          ⟨Or.inr hadj, hclique t p₁.2 hp₁S p₂.2 hp₂S⟩).resolve_left hpne
      exact hI_ind hp₁I hp₂I hpne hprod
    rw [← Finset.card_image_of_injOn hinj]
    exact himg_ind.card_le_indepNum
  have hdouble : ∑ t : ι, (slab t).card = k * I.card := by
    calc ∑ t : ι, (slab t).card
        = ∑ t : ι, ∑ p ∈ I, if p.2 ∈ S t then 1 else 0 := by
            refine Finset.sum_congr rfl fun t _ => Finset.card_filter _ _
      _ = ∑ p ∈ I, ∑ t : ι, if p.2 ∈ S t then 1 else 0 := Finset.sum_comm
      _ = ∑ p ∈ I, k := by
            refine Finset.sum_congr rfl fun p _ => ?_
            rw [← Finset.card_filter]; exact hdeg p.2
      _ = k * I.card := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
  have hle : ∑ t : ι, (slab t).card ≤ ∑ _t : ι, G.indepNum :=
    Finset.sum_le_sum fun t _ => hslab_le t
  rw [hdouble, Finset.sum_const, Finset.card_univ, smul_eq_mul] at hle
  exact hle

/-- Symmetric regular clique-cover bound on the left factor: `k · α(H ⊠ G) ≤ |ι| · α(G)`. -/
theorem regular_clique_cover_strongProd_left {V W ι : Type*} [Fintype V] [Fintype W] [Fintype ι]
    [DecidableEq V] [DecidableEq W]
    (H : SimpleGraph W) (G : SimpleGraph V)
    (k : ℕ) (S : ι → Finset W)
    (hclique : ∀ t, ∀ w₁ ∈ S t, ∀ w₂ ∈ S t, w₁ = w₂ ∨ H.Adj w₁ w₂)
    (hdeg : ∀ w : W, (Finset.univ.filter (fun t : ι => w ∈ S t)).card = k) :
    k * (H ⊠ G).indepNum ≤ Fintype.card ι * G.indepNum := by
  have hiso : (H ⊠ G) ≃g (G ⊠ H) :=
    { toEquiv := Equiv.prodComm W V
      map_rel_iff' := by
        intro ⟨a, b⟩ ⟨a', b'⟩
        simp only [strongProd_adj, Equiv.prodComm_apply, Prod.swap_prod_mk, ne_eq, Prod.mk.injEq]
        tauto }
  rw [iso_indepNum_eq hiso]
  exact regular_clique_cover_strongProd_right G H k S hclique hdeg

/-- **Dual Clique-Cover Pincer Theorem (`dual_clique_cover_pincer`):**
If `H` has a `k_H`-fold clique cover by `m_H` cliques AND `G` has a `k_G`-fold clique cover by
`m_G` cliques, then ANY quadratic lift via `H` is simultaneously pinched from both sides:
1. `k_H² · α(H ⊠ G)² ≤ m_H² · α(G)²` (caps gain when `H` has a tight clique cover, e.g. `Paley(q²)` with `κ = 1`),
2. `k_G² · α(H ⊠ G)² ≤ m_G² · α(H)²` (caps gain when `κ(H) = |V(H)|/α(H)²` is too large, closing `Paley(17,29,37,41)` on `C₇³`). -/
theorem dual_clique_cover_pincer {V W ιH ιG : Type*}
    [Fintype V] [Fintype W] [Fintype ιH] [Fintype ιG] [DecidableEq V] [DecidableEq W]
    (H : SimpleGraph W) (G : SimpleGraph V)
    (kH kG : ℕ) (SH : ιH → Finset W) (SG : ιG → Finset V)
    (hH_cl : ∀ t, ∀ w₁ ∈ SH t, ∀ w₂ ∈ SH t, w₁ = w₂ ∨ H.Adj w₁ w₂)
    (hH_deg : ∀ w : W, (Finset.univ.filter (fun t : ιH => w ∈ SH t)).card = kH)
    (hG_cl : ∀ t, ∀ v₁ ∈ SG t, ∀ v₂ ∈ SG t, v₁ = v₂ ∨ G.Adj v₁ v₂)
    (hG_deg : ∀ v : V, (Finset.univ.filter (fun t : ιG => v ∈ SG t)).card = kG) :
    kH ^ 2 * (H ⊠ G).indepNum ^ 2 ≤ Fintype.card ιH ^ 2 * G.indepNum ^ 2 ∧
    kG ^ 2 * (H ⊠ G).indepNum ^ 2 ≤ Fintype.card ιG ^ 2 * H.indepNum ^ 2 := by
  have h1 := regular_clique_cover_strongProd_left H G kH SH hH_cl hH_deg
  have h2 := regular_clique_cover_strongProd_right H G kG SG hG_cl hG_deg
  constructor
  · have hsq := Nat.mul_le_mul h1 h1
    nlinarith
  · have hsq := Nat.mul_le_mul h2 h2
    nlinarith

/-- Cyclic 2-slab bound on `C₇`: `2 · α(H ⊠ C₇) ≤ 7 · α(H)`. -/
theorem cyclic_2slab_c7 {W : Type*} [Fintype W] [DecidableEq W] (H : SimpleGraph W) :
    2 * (H ⊠ C7).indepNum ≤ 7 * H.indepNum := by
  have h := regular_clique_cover_strongProd_right H C7 2
    (fun t : ZMod 7 => ({t, t + 1} : Finset (ZMod 7)))
    (by intro t w₁ hw₁ w₂ hw₂; revert t w₁ w₂ hw₁ hw₂; decide)
    (by intro w; revert w; decide)
  simpa only [ZMod.card] using h

/-- Iterated 2-slab recursion for `H ⊠ C₇³`: if `α(H ⊠ C₇) ≤ u₁`, then
`α(H ⊠ C₇³) ≤ (7 * ((7 * u₁) / 2)) / 2`.
Instantiated to `(p, u₁) ∈ {(17,10), (29,14), (37,14), (41,17)}`, this closes every
larger Paley catalyst strictly below `α(C₇⁶) = 1,109` (`876, 1009, 791, 1036`). -/
theorem iterated_2slab_c7_pow3 {W : Type*} [Fintype W] [DecidableEq W]
    (H : SimpleGraph W) {u₁ : ℕ} (hu₁ : (H ⊠ C7).indepNum ≤ u₁) :
    (H ⊠ strongPowPi C7 3).indepNum ≤ (7 * ((7 * u₁) / 2)) / 2 := by
  have hiso3 : (H ⊠ strongPowPi C7 3) ≃g (((H ⊠ C7) ⊠ C7) ⊠ C7) :=
    { toEquiv :=
        { toFun := fun p => (((p.1, p.2 0), p.2 1), p.2 2)
          invFun := fun q => (q.1.1.1, fun i => match i with | ⟨0, _⟩ => q.1.1.2 | ⟨1, _⟩ => q.1.2 | ⟨2, _⟩ => q.2)
          left_inv := fun ⟨h, f⟩ => by
            apply Prod.ext
            · rfl
            · funext i; fin_cases i <;> rfl
          right_inv := fun ⟨⟨⟨_, _⟩, _⟩, _⟩ => rfl }
      map_rel_iff' := by
        intro ⟨h₁, f₁⟩ ⟨h₂, f₂⟩
        simp only [strongProd_adj, strongPowPi_adj, Equiv.coe_fn_mk, ne_eq, Prod.mk.injEq]
        constructor
        · rintro ⟨hne, h12, h2⟩
          have hpair : (h₁ = h₂ ∨ H.Adj h₁ h₂) ∧ (f₁ 0 = f₂ 0 ∨ C7.Adj (f₁ 0) (f₂ 0)) ∧
              (f₁ 1 = f₂ 1 ∨ C7.Adj (f₁ 1) (f₂ 1)) := by
            rcases h12 with ⟨⟨rfl, e0⟩, e1⟩ | ⟨_, h01, h1'⟩
            · exact ⟨Or.inl rfl, Or.inl e0, Or.inl e1⟩
            · rcases h01 with ⟨rfl, e0⟩ | ⟨_, hh, h0⟩
              · exact ⟨Or.inl rfl, Or.inl e0, h1'⟩
              · exact ⟨hh, h0, h1'⟩
          rcases hpair with ⟨hh, h0, h1⟩
          refine ⟨fun heq => hne (by rcases heq with ⟨rfl, rfl⟩; simp), hh, ?_⟩
          by_cases hf : f₁ = f₂
          · exact Or.inl hf
          · refine Or.inr ⟨hf, fun i => ?_⟩
            fin_cases i
            · exact h0
            · exact h1
            · exact h2
        · rintro ⟨hne, hh, hf⟩
          have hall : ∀ i : Fin 3, f₁ i = f₂ i ∨ C7.Adj (f₁ i) (f₂ i) := by
            rcases hf with rfl | ⟨_, hall⟩
            · exact fun _ => Or.inl rfl
            · exact hall
          have hne' : ¬(((h₁ = h₂ ∧ f₁ 0 = f₂ 0) ∧ f₁ 1 = f₂ 1) ∧ f₁ 2 = f₂ 2) := by
            rintro ⟨⟨⟨rfl, e0⟩, e1⟩, e2⟩
            apply hne
            refine ⟨rfl, ?_⟩
            funext i; fin_cases i <;> assumption
          refine ⟨hne', ?_, hall 2⟩
          by_cases h12 : (h₁ = h₂ ∧ f₁ 0 = f₂ 0) ∧ f₁ 1 = f₂ 1
          · exact Or.inl h12
          · refine Or.inr ⟨h12, ?_, hall 1⟩
            by_cases h01 : h₁ = h₂ ∧ f₁ 0 = f₂ 0
            · exact Or.inl h01
            · exact Or.inr ⟨h01, hh, hall 0⟩ }
  rw [iso_indepNum_eq hiso3]
  have hstep2 : 2 * ((H ⊠ C7) ⊠ C7).indepNum ≤ 7 * (H ⊠ C7).indepNum :=
    cyclic_2slab_c7 (H ⊠ C7)
  have hstep3 : 2 * (((H ⊠ C7) ⊠ C7) ⊠ C7).indepNum ≤ 7 * ((H ⊠ C7) ⊠ C7).indepNum :=
    cyclic_2slab_c7 ((H ⊠ C7) ⊠ C7)
  omega

/-- Arithmetic closure certificates for the Dual Clique-Cover Pincer on `Paley(17, 29, 37, 41)`:
`((7 * ((7 * u₁) / 2)) / 2)^2 / p < 1,109` for all four primes. -/
theorem paley_pincer_below_1109 :
    ((7 * ((7 * 10) / 2)) / 2) ^ 2 < 17 * 1109 ∧
    ((7 * ((7 * 14) / 2)) / 2) ^ 2 < 29 * 1109 ∧
    ((7 * ((7 * 14) / 2)) / 2) ^ 2 < 37 * 1109 ∧
    ((7 * ((7 * 17) / 2)) / 2) ^ 2 < 41 * 1109 := by
  decide

end ShannonC7.Stage21Records
