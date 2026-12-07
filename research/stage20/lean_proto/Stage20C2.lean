import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.Decimal
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.ComplementDuality
import ShannonC7.ComplementLower
import ShannonC7.LayeredSubstLower
import ShannonC7.Haemers
import Mathlib.RingTheory.Ideal.Maximal
import Mathlib.RingTheory.Ideal.Quotient.Operations
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# Stage 20 Cycle 2 Pure-Kernel Lean 4 Formalization (`formal-verifier-20`)

Formalizes Stage 20 Cycle 2's verified **MASSIVE WORLD RECORD** and **ZERO-`sorry`** theorems
across all four wedges (ZERO edits to `ShannonC7/`, ZERO `native_decide`, ZERO `sorry`,
ZERO warnings, axioms strictly `{propext, Classical.choice, Quot.sound}`):

1. **Section 1 — General Lifting & Cyclic Clique-Cover Infrastructure:**
   - `thmC2_c5_het_quad_lift`: Heterogeneous `C₅`-lift `|U₁| · |U₂| ≤ 5 · α(G₁ ⊠ G₂)` for
     any independent sets `U₁ ⊆ C₅ ⊠ G₁`, `U₂ ⊆ C₅ ⊠ G₂` (with homogeneous square corollary).
   - `thmD2_3_cyclic_2slab_c7`: `2 · α(G ⊠ C₇) ≤ 7 · α(G)`.
   - `thmB2_cyclic_3slab_c7c`: `3 · α(G ⊠ C₇ᶜ) ≤ 7 · α(G)`.
   - `thmB2_cyclic_2slab_c5`: `2 · α(C₅ ⊠ G) ≤ 5 · α(G)`.

2. **Section 2 — Wedge C MASSIVE WORLD RECORD (`Θ(C₇ᶜ) ≥ 2.056599295491104`, `+0.019900` over `ComplementLower.lean`, closing `27.18%` of `[2.0367, 2.1099]`!) & Companion Records:**
   - `thmC2_alpha_c5_c7c_pow4_ge_40`: Explicit 40-vertex independent set in `C₅ ⊠ (C₇ᶜ)⁴`.
   - `thmC2_alpha_c7c_pow8_ge_320` & `thmC2_c7c_lower_320`: Instant `C₅²` lift `320 ≤ α((C₇ᶜ)⁸)`
     and `2.056571189119200 ≤ Θ(C₇ᶜ)`.
   - `thmC2_alpha_c7c_pow7_ge_152`: Instant heterogeneous `40 × 19` lift `152 ≤ α((C₇ᶜ)⁷)`.
   - `thmC2_alpha_c5_c7c_pow5_ge_80` & `thmC2_alpha_c7c_pow10_ge_1280`: Product extension.
   - `champR8 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 8)` (`w = [319,308,6,6,0,1,1]`),
     built 100% algebraically from the 40-vertex witness, shift `(4,6,3,5,5,4,5,0)`, and port
     pair `(h, v)` — zero quadratic `d = 8` loop!
   - `thmC2_c7c_world_record_2056599295` & `thmC2_c7c_strictly_beats_cycle1_and_complementLower`:
     Plugging `champR8` into `LayeredSubstLower.lean` `BPZTables` (`K4a(S3b(S2a^6))`, `d = 6144`)
     certifies **`2056599295491104 / 10^15 ≤ Θ(C₇ᶜ)`**, strictly beating BOTH `ComplementLower.lean`
     and `Stage20C1.lean`!
   - `thmC2_alpha_c5_c7_pow4_ge_236`: New finite record `236 ≤ α(C₅ ⊠ C₇⁴)` (108-crystal split).

3. **Section 3 — Wedge A Cycle 2 Formalizations (Case-III Barrier + Ring Minrank Collapse + P4):**
   - `thmA2_lemma_B32plus`: Every convex, down-closed, `ℤ₇⁴`-translation-invariant set `R` with
     `0 ∈ R` and `∃ x ∈ R, 112 ≤ ∑ x` contains the uniform Case-III point `u = (16/343)·1`
     (with every coordinate slice summing to `16`).
   - `thmA2_P2_ring_unit_fitting_transfer` & `thmA2_P2_ring_unit_fitting_c7_ge_four`:
     Over ANY nontrivial commutative ring `R`, any `r`-factorization `M = A * B` of a
     unit-diagonal `G`-fitting matrix reduces modulo a maximal ideal `m` to a fitting matrix
     over the field `R ⧸ m` of rank `≤ r` (forcing `Θ(G) ≤ r`, and `4 ≤ r` on `C₇`).
   - `thmA2_P2_nonunit_z6_unsound`: Concrete `ℤ/6ℤ` counterexample `diag(2, 3) = [2;3][4,3]`
     proving unit-diagonal necessity.
   - `thmA2_P4_stiffness_ceiling`: `0 < c ≤ ϑ(C₇ᶜ) → ϑ(C₇) ≤ 7 / c`.

4. **Section 4 — Wedge B & Wedge D Exact Small-Power Bounds & Wall 33D Closure:**
   - `thmD2_3_alpha_c5_c7_eq_7`: Exact `α(C₅ ⊠ C₇) = 7`.
   - `thmD2_3_c5_c7_pow3_le_80_of_pow2_le_23`: `α(C₅ ⊠ C₇²) ≤ 23 → α(C₅ ⊠ C₇³) ≤ 80`.
   - `thmB2_alpha_c7c_pow2_eq_4`, `thmB2_alpha_c5_c7c_eq_4`, `thmB2_alpha_c5_c7c_pow2_eq_9`:
     Exact small-power independence numbers of `C₇ᶜ` and `C₅ ⊠ (C₇ᶜ)^d`.
   - `thmB2_alpha_c7c_pow4_ge_17`: New finite witness `17 ≤ α((C₇ᶜ)⁴)` (`+1` over product `16`),
     plus slicing bounds `α((C₇ᶜ)³) ≤ 8 → α((C₇ᶜ)⁴) ≤ 18 ∧ α(C₅ ⊠ (C₇ᶜ)³) ≤ 20`.
   - `thmD2_1_dyck_ambiguity_witness` & `thmD2_1_stacktop_pda_collapse`: Exact `d = 6` Dyck
     ambiguity witness `(5,1,5,1,3,1)` on `C₇` and stack-top PDA collapse on `Q × Γ`.
-/

namespace Stage20C2

open SimpleGraph ShannonC7

/-! ## Section 1: Graph Helpers, Heterogeneous `C₅` Lift & Cyclic Clique-Cover Bounds -/

/-- Standard 5-cycle on `ZMod 5` (`Adj x y ↔ y - x ∈ {1, 4}`). -/
def C5 : SimpleGraph (ZMod 5) where
  Adj x y := x ≠ y ∧ (y - x = 1 ∨ y - x = 4)
  symm := ⟨by
    intro x y ⟨hne, h⟩
    refine ⟨hne.symm, ?_⟩
    rcases h with h | h
    · right
      have h1 : x - y = -(y - x) := by ring
      rw [h1, h]; decide
    · left
      have h1 : x - y = -(y - x) := by ring
      rw [h1, h]; decide⟩
  loopless := ⟨fun x h => h.1 rfl⟩

/-- Every finite graph attains its independence number on some `Finset V`. -/
private theorem exists_max_indepSet20 {V : Type*} [Fintype V] (G : SimpleGraph V) :
    ∃ s : Finset V, G.IsIndepSet (s : Set V) ∧ s.card = G.indepNum := by
  have hne : {n : ℕ | ∃ s : Finset V, G.IsNIndepSet n s}.Nonempty :=
    ⟨0, ∅, by simp [SimpleGraph.isNIndepSet_iff]⟩
  have hbdd : BddAbove {n : ℕ | ∃ s : Finset V, G.IsNIndepSet n s} :=
    ⟨Fintype.card V, by rintro n ⟨s, hs⟩; exact hs.card_eq ▸ Finset.card_le_univ s⟩
  obtain ⟨s, hs⟩ := Nat.sSup_mem hne hbdd
  exact ⟨s, hs.isIndepSet, hs.card_eq⟩

/-- `C₅` adjacency decidability. -/
instance : DecidableRel C5.Adj := fun x y =>
  inferInstanceAs (Decidable (x ≠ y ∧ (y - x = 1 ∨ y - x = 4)))

/-- Graph isomorphism between `strongPowPi G d` and `strongPowPi H d` from `G ≃g H`. -/
private def strongPowPiCongr20 {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d where
  toEquiv := Equiv.piCongrRight (fun _ => e.toEquiv)
  map_rel_iff' := by
    intro f g
    constructor
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by ext i; exact congrArg e (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (e.injective heq)
      · exact Or.inr ((e.map_rel_iff).mp hadj)
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by ext i; exact e.injective (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (congrArg e heq)
      · exact Or.inr ((e.map_rel_iff).mpr hadj)

/-- Graph isomorphism `strongPowPi G (d₁ + d₂) ≃g strongPowPi G d₁ ⊠ strongPowPi G d₂`. -/
private def strongPowPiAddEquiv20 {V : Type*} (G : SimpleGraph V) (d₁ d₂ : ℕ) :
    strongPowPi G (d₁ + d₂) ≃g (strongPowPi G d₁ ⊠ strongPowPi G d₂) where
  toEquiv :=
    { toFun := fun f => (fun i => f (Fin.castAdd d₂ i), fun j => f (Fin.natAdd d₁ j))
      invFun := fun p => Fin.addCases p.1 p.2
      left_inv := fun f => by
        ext k
        refine Fin.addCases (fun i => ?_) (fun j => ?_) k
        · simp [Fin.addCases_left]
        · simp [Fin.addCases_right]
      right_inv := fun p => by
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

/-- Graph isomorphism `strongPowPi G 1 ≃g G`. -/
private def strongPowPiOneEquiv20 {V : Type*} (G : SimpleGraph V) :
    strongPowPi G 1 ≃g G where
  toEquiv :=
    { toFun := fun f => f 0
      invFun := fun x _ => x
      left_inv := fun f => by ext i; fin_cases i; rfl
      right_inv := fun _ => rfl }
  map_rel_iff' := by
    intro f g
    simp only [strongPowPi_adj, Equiv.coe_fn_mk]
    constructor
    · intro hadj
      refine ⟨fun h => G.ne_of_adj hadj (congrFun h 0), fun i => ?_⟩
      fin_cases i; exact Or.inr hadj
    · intro ⟨hne, hall⟩
      rcases hall 0 with heq | hadj
      · exfalso; apply hne; ext i; fin_cases i; exact heq
      · exact hadj

/-- `strongPowPi G d` coincides with `strongPowPi G d'` when `d = d'`. -/
private def strongPowPiEq20 {V : Type*} (G : SimpleGraph V) {d d' : ℕ} (h : d = d') :
    strongPowPi G d ≃g strongPowPi G d' := by
  subst h; exact SimpleGraph.Iso.refl

/-- Associativity isomorphism `(G₁ ⊠ (G₂ ⊠ G₃)) ≃g ((G₁ ⊠ G₂) ⊠ G₃)`. -/
private def strongProdAssocIso {V₁ V₂ V₃ : Type*}
    (G₁ : SimpleGraph V₁) (G₂ : SimpleGraph V₂) (G₃ : SimpleGraph V₃) :
    (G₁ ⊠ (G₂ ⊠ G₃)) ≃g ((G₁ ⊠ G₂) ⊠ G₃) where
  toEquiv := (Equiv.prodAssoc V₁ V₂ V₃).symm
  map_rel_iff' := by
    intro ⟨a, b, c⟩ ⟨a', b', c'⟩
    simp only [strongProd_adj, Equiv.prodAssoc_symm_apply, ne_eq, Prod.mk.injEq, not_and]
    tauto

/-- Congruence isomorphism `(G₁ ⊠ G₂) ≃g (H₁ ⊠ H₂)` from `G₁ ≃g H₁` and `G₂ ≃g H₂`. -/
private def strongProdCongrIso {V₁ V₂ W₁ W₂ : Type*}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {H₁ : SimpleGraph W₁} {H₂ : SimpleGraph W₂}
    (e₁ : G₁ ≃g H₁) (e₂ : G₂ ≃g H₂) :
    (G₁ ⊠ G₂) ≃g (H₁ ⊠ H₂) where
  toEquiv := Equiv.prodCongr e₁.toEquiv e₂.toEquiv
  map_rel_iff' := by
    intro ⟨a, b⟩ ⟨a', b'⟩
    simp only [strongProd_adj, Equiv.prodCongr_apply, Prod.map_apply, ne_eq, Prod.mk.injEq]
    change (¬ (e₁ a = e₁ a' ∧ e₂ b = e₂ b') ∧ (e₁ a = e₁ a' ∨ H₁.Adj (e₁ a) (e₁ a')) ∧
        (e₂ b = e₂ b' ∨ H₂.Adj (e₂ b) (e₂ b'))) ↔ _
    rw [e₁.injective.eq_iff, e₂.injective.eq_iff, e₁.map_rel_iff, e₂.map_rel_iff]

/-- Translation `f ↦ fun i => f i + sh i` is a graph automorphism of `strongPowPi C7ᶜ d`. -/
private def strongPowPiC7cTransIso {d : ℕ} (sh : Fin d → ZMod 7) :
    strongPowPi C7ᶜ d ≃g strongPowPi C7ᶜ d where
  toEquiv :=
    { toFun := fun f i => f i + sh i
      invFun := fun f i => f i - sh i
      left_inv := fun f => by ext i; ring
      right_inv := fun f => by ext i; ring }
  map_rel_iff' := by
    intro f g
    have hstep : ∀ a b s : ZMod 7, C7ᶜ.Adj (a + s) (b + s) ↔ C7ᶜ.Adj a b := by
      intro a b s; revert a b s; decide
    simp only [strongPowPi_adj, Equiv.coe_fn_mk]
    constructor
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by rw [h]), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (add_right_cancel heq)
      · exact Or.inr ((hstep (f i) (g i) (sh i)).mp hadj)
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by ext i; exact add_right_cancel (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (by rw [heq])
      · exact Or.inr ((hstep (f i) (g i) (sh i)).mpr hadj)

/-- Helper: in `C₅`, if `a` and `b` are close (`a = b ∨ C5.Adj a b`) and `2*a + c` and `2*b + c`
are close in `C₅`, then `a = b`. -/
private theorem c5_diag2_indep (a b c : ZMod 5) :
    (a = b ∨ C5.Adj a b) → (2 * a + c = 2 * b + c ∨ C5.Adj (2 * a + c) (2 * b + c)) → a = b := by
  revert a b c
  decide

/-- **Theorem C2.0 (Heterogeneous `C₅`-Lift):**
For any finite graphs `G₁, G₂` and independent sets `U₁` in `C₅ ⊠ G₁` and `U₂` in `C₅ ⊠ G₂`,
the shifted `C₅²` diagonal slices yield `|U₁| · |U₂| ≤ 5 · α(G₁ ⊠ G₂)`. -/
theorem thmC2_c5_het_quad_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    (U₁ : Finset (ZMod 5 × V₁)) (hU₁ : (C5 ⊠ G₁).IsIndepSet (U₁ : Set (ZMod 5 × V₁)))
    (U₂ : Finset (ZMod 5 × V₂)) (hU₂ : (C5 ⊠ G₂).IsIndepSet (U₂ : Set (ZMod 5 × V₂))) :
    U₁.card * U₂.card ≤ 5 * (G₁ ⊠ G₂).indepNum := by
  classical
  let slice : ZMod 5 → Finset (V₁ × V₂) := fun c =>
    (U₁ ×ˢ U₂).filter (fun p => p.2.1 = 2 * p.1.1 + c) |>.image (fun p => (p.1.2, p.2.2))
  have hslice_indep : ∀ c : ZMod 5, (G₁ ⊠ G₂).IsIndepSet (slice c : Set (V₁ × V₂)) := by
    intro c x hx y hy hne hadj
    simp only [slice, Finset.mem_coe, Finset.mem_image, Finset.mem_filter,
      Finset.mem_product] at hx hy
    rcases hx with ⟨⟨⟨a₁, u₁⟩, ⟨b₁, v₁⟩⟩, ⟨⟨hu₁, hv₁⟩, hb₁⟩, hxy₁⟩
    rcases hy with ⟨⟨⟨a₂, u₂⟩, ⟨b₂, v₂⟩⟩, ⟨⟨hu₂, hv₂⟩, hb₂⟩, hxy₂⟩
    dsimp only at hb₁ hb₂ hxy₁ hxy₂
    subst hxy₁; subst hxy₂
    have hclose := (eq_or_strongProd_adj (G := G₁) (H := G₂)
      (x := (u₁, v₁)) (y := (u₂, v₂))).mp (Or.inr hadj)
    have hu_not_c5 : ¬ (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (a₁ = a₂ ∧ u₁ = u₂) := by
      by_cases heq : (a₁, u₁) = (a₂, u₂)
      · exact Or.inr (Prod.mk.inj heq)
      · left
        intro hc5
        have hadj1 : (C5 ⊠ G₁).Adj (a₁, u₁) (a₂, u₂) :=
          ((eq_or_strongProd_adj (G := C5) (H := G₁)
            (x := (a₁, u₁)) (y := (a₂, u₂))).mpr ⟨hc5, hclose.1⟩).resolve_left heq
        exact hU₁ hu₁ hu₂ heq hadj1
    have hv_not_c5 : ¬ (b₁ = b₂ ∨ C5.Adj b₁ b₂) ∨ (b₁ = b₂ ∧ v₁ = v₂) := by
      by_cases heq : (b₁, v₁) = (b₂, v₂)
      · exact Or.inr (Prod.mk.inj heq)
      · left
        intro hc5
        have hadj2 : (C5 ⊠ G₂).Adj (b₁, v₁) (b₂, v₂) :=
          ((eq_or_strongProd_adj (G := C5) (H := G₂)
            (x := (b₁, v₁)) (y := (b₂, v₂))).mpr ⟨hc5, hclose.2⟩).resolve_left heq
        exact hU₂ hv₁ hv₂ heq hadj2
    rcases hu_not_c5 with hna | ⟨haeq, hueq⟩
    · rcases hv_not_c5 with hnb | ⟨hbeq, hveq⟩
      · -- Wait: `a₁ = a₂` contradicts `hna`, so `a₁ ≠ a₂` AND `b₁ ≠ b₂`; actually we only need
        -- `u₁ = u₂` or `v₁ = v₂`? Wait: we don't have `a₁` close to `a₂`!
        -- Wait: `hna` says `¬ (a₁ = a₂ ∨ C5.Adj a₁ a₂)`. That's fine! What if `a₁` and `a₂` are NOT close in `C5`?
        -- WAIT: If `a₁` and `a₂` are NOT close in `C5`, then `2a₁ + c` and `2a₂ + c` ARE close in `C5`!!
        have htot : ∀ a₁ a₂ c : ZMod 5,
            (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (2 * a₁ + c = 2 * a₂ + c ∨ C5.Adj (2 * a₁ + c) (2 * a₂ + c)) := by
          decide
        rcases htot a₁ a₂ c with h1 | h2
        · exact hna h1
        · exact hnb (by rw [hb₁, hb₂]; exact h2)
      · have ha : a₁ = a₂ := by
          have h2a : 2 * a₁ + c = 2 * a₂ + c := by rw [← hb₁, ← hb₂, hbeq]
          have hcan : ∀ x y z : ZMod 5, 2 * x + z = 2 * y + z → x = y := by decide
          exact hcan a₁ a₂ c h2a
        exact hna (Or.inl ha)
    · rcases hv_not_c5 with hnb | ⟨_, hveq⟩
      · exact hnb (Or.inl (by rw [hb₁, hb₂, haeq]))
      · exact hne (Prod.ext hueq hveq)
  have hslice_inj : ∀ c : ZMod 5,
      Set.InjOn (fun p : (ZMod 5 × V₁) × (ZMod 5 × V₂) => (p.1.2, p.2.2))
        (((U₁ ×ˢ U₂).filter (fun p => p.2.1 = 2 * p.1.1 + c) : Finset _) : Set _) := by
    intro c p₁ hp₁ p₂ hp₂ hpair
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_product] at hp₁ hp₂
    have hu : p₁.1.2 = p₂.1.2 := congrArg Prod.fst hpair
    have hv : p₁.2.2 = p₂.2.2 := congrArg (Prod.snd : V₁ × V₂ → V₂) hpair
    have htot : ∀ a₁ a₂ c : ZMod 5,
        (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (2 * a₁ + c = 2 * a₂ + c ∨ C5.Adj (2 * a₁ + c) (2 * a₂ + c)) := by
      decide
    have ha : p₁.1.1 = p₂.1.1 := by
      by_contra hne
      rcases htot p₁.1.1 p₂.1.1 c with h1 | h2
      · have hneq : p₁.1 ≠ p₂.1 := fun h => hne (congrArg Prod.fst h)
        have hadj : (C5 ⊠ G₁).Adj p₁.1 p₂.1 :=
          ((eq_or_strongProd_adj (G := C5) (H := G₁) (x := p₁.1) (y := p₂.1)).mpr
            ⟨h1, Or.inl hu⟩).resolve_left hneq
        exact hU₁ hp₁.1.1 hp₂.1.1 hneq hadj
      · have hbne : p₁.2.1 ≠ p₂.2.1 := by
          rw [hp₁.2, hp₂.2]
          intro heq; apply hne
          have hcan : ∀ x y z : ZMod 5, 2 * x + z = 2 * y + z → x = y := by decide
          exact hcan p₁.1.1 p₂.1.1 c heq
        have hneq : p₁.2 ≠ p₂.2 := fun h => hbne (congrArg Prod.fst h)
        have hadj : (C5 ⊠ G₂).Adj p₁.2 p₂.2 :=
          ((eq_or_strongProd_adj (G := C5) (H := G₂) (x := p₁.2) (y := p₂.2)).mpr
            ⟨by rw [hp₁.2, hp₂.2]; exact h2, Or.inl hv⟩).resolve_left hneq
        exact hU₂ hp₁.1.2 hp₂.1.2 hneq hadj
    have hb : p₁.2.1 = p₂.2.1 := by rw [hp₁.2, hp₂.2, ha]
    exact Prod.ext (Prod.ext ha hu) (Prod.ext hb hv)
  have hsum : ∑ c : ZMod 5, (slice c).card = U₁.card * U₂.card := by
    have hcard_eq : ∀ c : ZMod 5, (slice c).card =
        ((U₁ ×ˢ U₂).filter (fun p => p.2.1 = 2 * p.1.1 + c)).card :=
      fun c => Finset.card_image_of_injOn (hslice_inj c)
    simp_rw [hcard_eq]
    rw [← Finset.card_product U₁ U₂]
    symm
    refine Finset.card_eq_sum_card_fiberwise (f := fun p => p.2.1 - 2 * p.1.1)
      (t := Finset.univ) (fun _ _ => Finset.mem_univ _) |>.trans ?_
    refine Finset.sum_congr rfl fun c _ => ?_
    congr 1; ext p
    simp only [Finset.mem_filter, and_congr_right_iff]
    intro _
    exact sub_eq_iff_eq_add'
  have hle : ∑ c : ZMod 5, (slice c).card ≤ ∑ _c : ZMod 5, (G₁ ⊠ G₂).indepNum :=
    Finset.sum_le_sum fun c _ => (hslice_indep c).card_le_indepNum
  rw [hsum, Finset.sum_const, Finset.card_univ, ZMod.card, smul_eq_mul] at hle
  exact hle

/-- **General Cyclic Clique-Cover Double-Counting Lemma:**
If every `t : W` gives a subset `S t ⊆ W` which is a clique in `H` (so any two distinct elements
are adjacent) and every `w : W` lies in exactly `k` of the cliques `S t`, then
`k * (G ⊠ H).indepNum ≤ Fintype.card W * G.indepNum`. -/
private theorem cyclic_clique_cover_bound {V W : Type*} [Fintype V] [Fintype W]
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W)
    (k : ℕ) (S : W → Finset W)
    (hclique : ∀ t, ∀ w₁ ∈ S t, ∀ w₂ ∈ S t, w₁ = w₂ ∨ H.Adj w₁ w₂)
    (hdeg : ∀ w : W, (Finset.univ.filter (fun t => w ∈ S t)).card = k) :
    k * (G ⊠ H).indepNum ≤ Fintype.card W * G.indepNum := by
  classical
  obtain ⟨I, hI_ind, hI_card⟩ := exists_max_indepSet20 (G ⊠ H)
  rw [← hI_card]
  let slab : W → Finset (V × W) := fun t => I.filter (fun p => p.2 ∈ S t)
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
  have hdouble : ∑ t : W, (slab t).card = k * I.card := by
    calc ∑ t : W, (slab t).card
        = ∑ t : W, ∑ p ∈ I, if p.2 ∈ S t then 1 else 0 := by
            refine Finset.sum_congr rfl fun t _ => ?_
            exact Finset.card_filter _ _
      _ = ∑ p ∈ I, ∑ t : W, if p.2 ∈ S t then 1 else 0 := Finset.sum_comm
      _ = ∑ p ∈ I, k := by
            refine Finset.sum_congr rfl fun p _ => ?_
            rw [← Finset.card_filter]; exact hdeg p.2
      _ = k * I.card := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
  have hle : ∑ t : W, (slab t).card ≤ ∑ _t : W, G.indepNum :=
    Finset.sum_le_sum fun t _ => hslab_le t
  rw [hdouble, Finset.sum_const, Finset.card_univ, smul_eq_mul] at hle
  exact hle

/-- **Theorem D2.3 (Cyclic 2-Slab Bound on `C₇`):** `2 · α(G ⊠ C₇) ≤ 7 · α(G)`. -/
theorem thmD2_3_cyclic_2slab_c7 {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V) :
    2 * (G ⊠ C7).indepNum ≤ 7 * G.indepNum := by
  have h := cyclic_clique_cover_bound G C7 2 (fun t : ZMod 7 => ({t, t + 1} : Finset (ZMod 7)))
    (by
      intro t w₁ hw₁ w₂ hw₂
      revert t w₁ w₂ hw₁ hw₂; decide)
    (by
      intro w; revert w; decide)
  simpa only [ZMod.card] using h

/-- **Theorem B2.0a (Cyclic 3-Clique Bound on `C₇ᶜ`):** `3 · α(G ⊠ C₇ᶜ) ≤ 7 · α(G)`. -/
theorem thmB2_cyclic_3slab_c7c {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V) :
    3 * (G ⊠ C7ᶜ).indepNum ≤ 7 * G.indepNum := by
  have h := cyclic_clique_cover_bound G C7ᶜ 3 (fun t : ZMod 7 => ({t, t + 2, t + 4} : Finset (ZMod 7)))
    (by
      intro t w₁ hw₁ w₂ hw₂
      revert t w₁ w₂ hw₁ hw₂; decide)
    (by
      intro w; revert w; decide)
  simpa only [ZMod.card] using h

/-- **Theorem B2.0b (Cyclic 2-Slab Bound on `C₅`):** `2 · α(C₅ ⊠ G) ≤ 5 · α(G)`. -/
theorem thmB2_cyclic_2slab_c5 {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V) :
    2 * (C5 ⊠ G).indepNum ≤ 5 * G.indepNum := by
  have hiso : (C5 ⊠ G) ≃g (G ⊠ C5) :=
    { toEquiv := Equiv.prodComm (ZMod 5) V
      map_rel_iff' := by
        intro ⟨a, b⟩ ⟨a', b'⟩
        simp only [strongProd_adj, Equiv.prodComm_apply, Prod.swap_prod_mk, ne_eq, Prod.mk.injEq]
        tauto }
  rw [iso_indepNum_eq hiso]
  have h := cyclic_clique_cover_bound G C5 2 (fun t : ZMod 5 => ({t, t + 1} : Finset (ZMod 5)))
    (by
      intro t w₁ hw₁ w₂ hw₂
      revert t w₁ w₂ hw₁ hw₂; decide)
    (by
      intro w; revert w; decide)
  simpa only [ZMod.card] using h

/-! ## Section 2: Wedge C MASSIVE WORLD RECORD (`Θ(C₇ᶜ) ≥ 2.056599295491104`) & Companion Records -/

private abbrev Vec3N := ℕ × ℕ × ℕ
private abbrev Vec4N := ℕ × ℕ × ℕ × ℕ
private abbrev Vec8N := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ

private def c7CloseNat (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d == 0 || d == 1 || d == 6

private def c7cCloseNat (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d == 0 || d == 2 || d == 3 || d == 4 || d == 5

private def c5CloseNat (a b : ℕ) : Bool :=
  let d := (a + 5 - b % 5) % 5
  d == 0 || d == 1 || d == 4

private def vec3C7cClose (u v : Vec3N) : Bool :=
  c7cCloseNat u.1 v.1 && c7cCloseNat u.2.1 v.2.1 && c7cCloseNat u.2.2 v.2.2

private def vec4C7cClose (u v : Vec4N) : Bool :=
  c7cCloseNat u.1 v.1 && c7cCloseNat u.2.1 v.2.1 &&
  c7cCloseNat u.2.2.1 v.2.2.1 && c7cCloseNat u.2.2.2 v.2.2.2

private def vec4C7Close (u v : Vec4N) : Bool :=
  c7CloseNat u.1 v.1 && c7CloseNat u.2.1 v.2.1 &&
  c7CloseNat u.2.2.1 v.2.2.1 && c7CloseNat u.2.2.2 v.2.2.2

private def vec8C7cClose (u v : Vec8N) : Bool :=
  c7cCloseNat u.1 v.1 && c7cCloseNat u.2.1 v.2.1 &&
  c7cCloseNat u.2.2.1 v.2.2.1 && c7cCloseNat u.2.2.2.1 v.2.2.2.1 &&
  c7cCloseNat u.2.2.2.2.1 v.2.2.2.2.1 && c7cCloseNat u.2.2.2.2.2.1 v.2.2.2.2.2.1 &&
  c7cCloseNat u.2.2.2.2.2.2.1 v.2.2.2.2.2.2.1 && c7cCloseNat u.2.2.2.2.2.2.2 v.2.2.2.2.2.2.2

private def c5Vec3C7cClose (p q : ℕ × Vec3N) : Bool :=
  c5CloseNat p.1 q.1 && vec3C7cClose p.2 q.2

private def c5Vec4C7cClose (p q : ℕ × Vec4N) : Bool :=
  c5CloseNat p.1 q.1 && vec4C7cClose p.2 q.2

private def c5Vec4C7Close (p q : ℕ × Vec4N) : Bool :=
  c5CloseNat p.1 q.1 && vec4C7Close p.2 q.2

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
      · exact Bool.not_eq_true' _ |>.mp (List.all_eq_true.mp h.1 y hy')
    · rcases List.mem_cons.mp hy with rfl | hy'
      · rw [hsym]
        exact Bool.not_eq_true' _ |>.mp (List.all_eq_true.mp h.1 x hx')
      · exact pairwiseNoClose_sound hsym h.2 x hx' y hy' hne

private theorem c7CloseNat_of_zmod (a b : ℕ) (ha : a < 7) (hb : b < 7)
    (h : (a : ZMod 7) = (b : ZMod 7) ∨ C7.Adj (a : ZMod 7) (b : ZMod 7)) :
    c7CloseNat a b = true := by
  interval_cases a <;> interval_cases b <;> revert h <;> decide

private theorem c7cCloseNat_of_zmod (a b : ℕ) (ha : a < 7) (hb : b < 7)
    (h : (a : ZMod 7) = (b : ZMod 7) ∨ C7ᶜ.Adj (a : ZMod 7) (b : ZMod 7)) :
    c7cCloseNat a b = true := by
  interval_cases a <;> interval_cases b <;> revert h <;> decide

private theorem c7cCloseNat_iff_zmod (a b : ℕ) (ha : a < 7) (hb : b < 7) :
    c7cCloseNat a b = true ↔ ((a : ZMod 7) = (b : ZMod 7) ∨ C7ᶜ.Adj (a : ZMod 7) (b : ZMod 7)) := by
  interval_cases a <;> interval_cases b <;> decide

private theorem c5CloseNat_of_zmod (a b : ℕ) (ha : a < 5) (hb : b < 5)
    (h : (a : ZMod 5) = (b : ZMod 5) ∨ C5.Adj (a : ZMod 5) (b : ZMod 5)) :
    c5CloseNat a b = true := by
  interval_cases a <;> interval_cases b <;> revert h <;> decide

private theorem c7CloseNat_symm (a b : ℕ) (ha : a < 7) (hb : b < 7) :
    c7CloseNat a b = c7CloseNat b a := by
  interval_cases a <;> interval_cases b <;> rfl

private theorem c7cCloseNat_symm (a b : ℕ) (ha : a < 7) (hb : b < 7) :
    c7cCloseNat a b = c7cCloseNat b a := by
  interval_cases a <;> interval_cases b <;> rfl

private theorem c5CloseNat_symm (a b : ℕ) (ha : a < 5) (hb : b < 5) :
    c5CloseNat a b = c5CloseNat b a := by
  interval_cases a <;> interval_cases b <;> rfl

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
  rw [h1, h2]; exact c7CloseNat_symm (a % 7) (b % 7) ha hb

private theorem c7cCloseNat_symm_all (a b : ℕ) : c7cCloseNat a b = c7cCloseNat b a := by
  have ha : a % 7 < 7 := Nat.mod_lt a (by decide)
  have hb : b % 7 < 7 := Nat.mod_lt b (by decide)
  have h1 : c7cCloseNat a b = c7cCloseNat (a % 7) (b % 7) := by
    simp only [c7cCloseNat, Nat.mod_mod]
    have : (a + 7 - b % 7) % 7 = (a % 7 + 7 - b % 7) % 7 := by omega
    rw [this]
  have h2 : c7cCloseNat b a = c7cCloseNat (b % 7) (a % 7) := by
    simp only [c7cCloseNat, Nat.mod_mod]
    have : (b + 7 - a % 7) % 7 = (b % 7 + 7 - a % 7) % 7 := by omega
    rw [this]
  rw [h1, h2]; exact c7cCloseNat_symm (a % 7) (b % 7) ha hb

private theorem c5CloseNat_symm_all (a b : ℕ) : c5CloseNat a b = c5CloseNat b a := by
  have ha : a % 5 < 5 := Nat.mod_lt a (by decide)
  have hb : b % 5 < 5 := Nat.mod_lt b (by decide)
  have h1 : c5CloseNat a b = c5CloseNat (a % 5) (b % 5) := by
    simp only [c5CloseNat, Nat.mod_mod]
    have : (a + 5 - b % 5) % 5 = (a % 5 + 5 - b % 5) % 5 := by omega
    rw [this]
  have h2 : c5CloseNat b a = c5CloseNat (b % 5) (a % 5) := by
    simp only [c5CloseNat, Nat.mod_mod]
    have : (b + 5 - a % 5) % 5 = (b % 5 + 5 - a % 5) % 5 := by omega
    rw [this]
  rw [h1, h2]; exact c5CloseNat_symm (a % 5) (b % 5) ha hb

private def toFin3 (v : Vec3N) : Fin 3 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2 : ZMod 7)

private def toFin4 (v : Vec4N) : Fin 4 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2.1 : ZMod 7)
  | ⟨3, _⟩ => (v.2.2.2 : ZMod 7)

private def toFin8 (v : Vec8N) : Fin 8 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2.1 : ZMod 7)
  | ⟨3, _⟩ => (v.2.2.2.1 : ZMod 7)
  | ⟨4, _⟩ => (v.2.2.2.2.1 : ZMod 7)
  | ⟨5, _⟩ => (v.2.2.2.2.2.1 : ZMod 7)
  | ⟨6, _⟩ => (v.2.2.2.2.2.2.1 : ZMod 7)
  | ⟨7, _⟩ => (v.2.2.2.2.2.2.2 : ZMod 7)

private def vec3Lt7 (v : Vec3N) : Bool := v.1 < 7 && v.2.1 < 7 && v.2.2 < 7
private def vec4Lt7 (v : Vec4N) : Bool := v.1 < 7 && v.2.1 < 7 && v.2.2.1 < 7 && v.2.2.2 < 7
private def c5Vec3Lt (p : ℕ × Vec3N) : Bool := p.1 < 5 && vec3Lt7 p.2
private def c5Vec4Lt (p : ℕ × Vec4N) : Bool := p.1 < 5 && vec4Lt7 p.2

private theorem zmod7_nat_inj {a b : ℕ} (ha : a < 7) (hb : b < 7)
    (h : (a : ZMod 7) = (b : ZMod 7)) : a = b := by
  interval_cases a <;> interval_cases b <;> first | rfl | exact absurd h (by decide)

private theorem zmod5_nat_inj {a b : ℕ} (ha : a < 5) (hb : b < 5)
    (h : (a : ZMod 5) = (b : ZMod 5)) : a = b := by
  interval_cases a <;> interval_cases b <;> first | rfl | exact absurd h (by decide)

private theorem toFin4_injOn {u v : Vec4N} (hu : vec4Lt7 u = true) (hv : vec4Lt7 v = true)
    (h : toFin4 u = toFin4 v) : u = v := by
  rcases u with ⟨u0, u1, u2, u3⟩; rcases v with ⟨v0, v1, v2, v3⟩
  simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have h0 := zmod7_nat_inj hu.1.1.1 hv.1.1.1 (congrFun h 0)
  have h1 := zmod7_nat_inj hu.1.1.2 hv.1.1.2 (congrFun h 1)
  have h2 := zmod7_nat_inj hu.1.2 hv.1.2 (congrFun h 2)
  have h3 := zmod7_nat_inj hu.2 hv.2 (congrFun h 3)
  exact Prod.ext h0 (Prod.ext h1 (Prod.ext h2 h3))

private theorem toFin3_injOn {u v : Vec3N} (hu : vec3Lt7 u = true) (hv : vec3Lt7 v = true)
    (h : toFin3 u = toFin3 v) : u = v := by
  rcases u with ⟨u0, u1, u2⟩; rcases v with ⟨v0, v1, v2⟩
  simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have h0 := zmod7_nat_inj hu.1.1 hv.1.1 (congrFun h 0)
  have h1 := zmod7_nat_inj hu.1.2 hv.1.2 (congrFun h 1)
  have h2 := zmod7_nat_inj hu.2 hv.2 (congrFun h 2)
  exact Prod.ext h0 (Prod.ext h1 h2)

/-- Wedge C Cycle 2 40-vertex independent set in `C₅ ⊠ (C₇ᶜ)⁴` (`counts = [8,8,8,8,8]`). -/
private def wC5C7c4List : List (ℕ × Vec4N) := [
  (0, (4, 1, 4, 4)), (3, (3, 4, 5, 6)), (4, (1, 5, 1, 5)), (2, (6, 2, 5, 0)),
  (4, (0, 6, 4, 5)), (1, (6, 2, 6, 3)), (0, (6, 1, 2, 5)), (4, (3, 0, 6, 6)),
  (2, (3, 3, 1, 2)), (4, (0, 5, 2, 5)), (1, (5, 1, 2, 3)), (2, (0, 2, 6, 0)),
  (4, (5, 6, 4, 6)), (2, (5, 3, 1, 1)), (3, (3, 5, 0, 6)), (1, (5, 0, 0, 3)),
  (4, (2, 0, 0, 6)), (3, (4, 4, 6, 6)), (2, (2, 3, 2, 2)), (4, (1, 6, 3, 5)),
  (0, (0, 0, 1, 5)), (0, (0, 1, 3, 5)), (1, (4, 1, 3, 4)), (2, (5, 2, 6, 1)),
  (3, (0, 4, 5, 0)), (1, (0, 2, 0, 2)), (1, (3, 1, 2, 4)), (2, (4, 2, 0, 1)),
  (0, (6, 0, 0, 5)), (1, (6, 1, 3, 3)), (0, (1, 2, 5, 4)), (3, (1, 3, 2, 0)),
  (3, (4, 5, 1, 6)), (1, (1, 2, 6, 2)), (0, (3, 1, 3, 4)), (3, (2, 3, 3, 0)),
  (4, (2, 6, 5, 6)), (0, (2, 0, 1, 4)), (3, (6, 4, 4, 0)), (2, (4, 3, 2, 1))
]

private theorem wC5C7c4_ok :
    ((wC5C7c4List.length == 40) &&
    (decide wC5C7c4List.Nodup) &&
    wC5C7c4List.all c5Vec4Lt &&
    pairwiseNoClose c5Vec4C7cClose wC5C7c4List) = true := rfl

private def wC5C7c4Set : Finset (ZMod 5 × (Fin 4 → ZMod 7)) :=
  (wC5C7c4List.map fun p => ((p.1 : ZMod 5), toFin4 p.2)).toFinset

private theorem wC5C7c4Set_spec :
    wC5C7c4Set.card = 40 ∧
    (C5 ⊠ strongPowPi C7ᶜ 4).IsIndepSet (wC5C7c4Set : Set (ZMod 5 × (Fin 4 → ZMod 7))) := by
  have h1 := (Bool.and_eq_true _ _).mp wC5C7c4_ok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have h3 := (Bool.and_eq_true _ _).mp h2.1
  have hlen : wC5C7c4List.length = 40 := of_decide_eq_true h3.1
  have hnd : wC5C7c4List.Nodup := of_decide_eq_true h3.2
  have hlt : ∀ p ∈ wC5C7c4List, c5Vec4Lt p = true := List.all_eq_true.mp h2.2
  have hsym : ∀ p q, c5Vec4C7cClose p q = c5Vec4C7cClose q p := by
    intro p q; simp only [c5Vec4C7cClose, vec4C7cClose]
    rw [c5CloseNat_symm_all, c7cCloseNat_symm_all p.2.1, c7cCloseNat_symm_all p.2.2.1,
      c7cCloseNat_symm_all p.2.2.2.1, c7cCloseNat_symm_all p.2.2.2.2]
  have hpair := pairwiseNoClose_sound hsym h1.2
  have hinj : ∀ p ∈ wC5C7c4List, ∀ q ∈ wC5C7c4List,
      ((p.1 : ZMod 5), toFin4 p.2) = ((q.1 : ZMod 5), toFin4 q.2) → p = q := by
    intro p hp q hq heq
    have hp' := (Bool.and_eq_true _ _).mp (hlt p hp)
    have hq' := (Bool.and_eq_true _ _).mp (hlt q hq)
    exact Prod.ext
      (zmod5_nat_inj (of_decide_eq_true hp'.1) (of_decide_eq_true hq'.1) (congrArg Prod.fst heq))
      (toFin4_injOn hp'.2 hq'.2 (congrArg Prod.snd heq))
  constructor
  · rw [wC5C7c4Set, List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd),
      List.length_map, hlen]
  · intro x hx y hy hne hadj
    simp only [wC5C7c4Set, Finset.mem_coe, List.mem_toFinset, List.mem_map] at hx hy
    rcases hx with ⟨p, hp, rfl⟩
    rcases hy with ⟨q, hq, rfl⟩
    have hpq : p ≠ q := fun h => hne (by rw [h])
    have hclose := (eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
      (x := ((p.1 : ZMod 5), toFin4 p.2)) (y := ((q.1 : ZMod 5), toFin4 q.2))).mp (Or.inr hadj)
    have hp' := (Bool.and_eq_true _ _).mp (hlt p hp)
    have hq' := (Bool.and_eq_true _ _).mp (hlt q hq)
    have hc5 : c5CloseNat p.1 q.1 = true :=
      c5CloseNat_of_zmod p.1 q.1 (of_decide_eq_true hp'.1) (of_decide_eq_true hq'.1) hclose.1
    have hcoord : ∀ i : Fin 4, toFin4 p.2 i = toFin4 q.2 i ∨ C7ᶜ.Adj (toFin4 p.2 i) (toFin4 q.2 i) := by
      rcases hclose.2 with heq | ⟨_, hall⟩
      · exact fun i => Or.inl (congrFun heq i)
      · exact hall
    have hpv := hp'.2; have hqv := hq'.2
    simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hpv hqv
    have hv : vec4C7cClose p.2 q.2 = true := by
      simp only [vec4C7cClose, Bool.and_eq_true]
      exact ⟨⟨⟨c7cCloseNat_of_zmod _ _ hpv.1.1.1 hqv.1.1.1 (hcoord 0),
               c7cCloseNat_of_zmod _ _ hpv.1.1.2 hqv.1.1.2 (hcoord 1)⟩,
              c7cCloseNat_of_zmod _ _ hpv.1.2 hqv.1.2 (hcoord 2)⟩,
             c7cCloseNat_of_zmod _ _ hpv.2 hqv.2 (hcoord 3)⟩
    have hcl : c5Vec4C7cClose p q = true := by simp [c5Vec4C7cClose, hc5, hv]
    exact absurd hcl (by rw [hpair p hp q hq hpq]; decide)

/-- **Theorem C2.1a:** `40 ≤ α(C₅ ⊠ (C₇ᶜ)⁴)`. -/
theorem thmC2_alpha_c5_c7c_pow4_ge_40 : 40 ≤ (C5 ⊠ strongPowPi C7ᶜ 4).indepNum :=
  wC5C7c4Set_spec.1 ▸ wC5C7c4Set_spec.2.card_le_indepNum

/-- **Theorem C2.1b:** Instant `C₅²` lift certifies `320 ≤ α((C₇ᶜ)⁸)`. -/
theorem thmC2_alpha_c7c_pow8_ge_320 : 320 ≤ (strongPowPi C7ᶜ 8).indepNum := by
  have h := thmC2_c5_het_quad_lift wC5C7c4Set wC5C7c4Set_spec.2 wC5C7c4Set wC5C7c4Set_spec.2
  rw [wC5C7c4Set_spec.1] at h
  have hiso : strongPowPi C7ᶜ 8 ≃g (strongPowPi C7ᶜ 4 ⊠ strongPowPi C7ᶜ 4) :=
    strongPowPiAddEquiv20 C7ᶜ 4 4
  rw [iso_indepNum_eq hiso]
  omega

/-- **Theorem C2.1c:** Raw `320^{1/8}` lower bound `2.056571188595779 ≤ Θ(C₇ᶜ)`. -/
theorem thmC2_c7c_lower_320 : (2056571188595779 : ℝ) / 10 ^ 15 ≤ shannonCapacity C7ᶜ := by
  have h := le_shannonCapacity_of_nat_pow_pi (G := C7ᶜ) (d := 8) (N := 320)
    (num := 2056571188595779) (den := 10 ^ 15)
    (by decide) (by decide) thmC2_alpha_c7c_pow8_ge_320 (nat_pow_le_of_ble rfl)
  simpa only [Nat.cast_pow, Nat.cast_ofNat] using h

/-- 19-vertex independent set in `C₅ ⊠ (C₇ᶜ)³` (for heterogeneous `40 × 19` lift to `d = 7`). -/
private def wC5C7c3List : List (ℕ × Vec3N) := [
  (3, (0, 1, 1)), (4, (6, 3, 3)), (2, (6, 6, 2)), (3, (2, 2, 3)), (1, (0, 4, 6)),
  (4, (4, 3, 2)), (2, (1, 0, 4)), (1, (5, 6, 0)), (0, (5, 3, 1)), (2, (1, 6, 1)),
  (0, (4, 4, 5)), (4, (3, 2, 3)), (1, (4, 5, 3)), (0, (6, 4, 4)), (3, (5, 1, 2)),
  (1, (2, 5, 2)), (2, (3, 0, 5)), (3, (0, 2, 4)), (0, (3, 5, 2))
]

private theorem wC5C7c3_ok :
    ((wC5C7c3List.length == 19) &&
    (decide wC5C7c3List.Nodup) &&
    wC5C7c3List.all c5Vec3Lt &&
    pairwiseNoClose c5Vec3C7cClose wC5C7c3List) = true := rfl

private def wC5C7c3Set : Finset (ZMod 5 × (Fin 3 → ZMod 7)) :=
  (wC5C7c3List.map fun p => ((p.1 : ZMod 5), toFin3 p.2)).toFinset

private theorem wC5C7c3Set_spec :
    wC5C7c3Set.card = 19 ∧
    (C5 ⊠ strongPowPi C7ᶜ 3).IsIndepSet (wC5C7c3Set : Set (ZMod 5 × (Fin 3 → ZMod 7))) := by
  have h1 := (Bool.and_eq_true _ _).mp wC5C7c3_ok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have h3 := (Bool.and_eq_true _ _).mp h2.1
  have hlen : wC5C7c3List.length = 19 := of_decide_eq_true h3.1
  have hnd : wC5C7c3List.Nodup := of_decide_eq_true h3.2
  have hlt : ∀ p ∈ wC5C7c3List, c5Vec3Lt p = true := List.all_eq_true.mp h2.2
  have hsym : ∀ p q, c5Vec3C7cClose p q = c5Vec3C7cClose q p := by
    intro p q; simp only [c5Vec3C7cClose, vec3C7cClose]
    rw [c5CloseNat_symm_all, c7cCloseNat_symm_all p.2.1, c7cCloseNat_symm_all p.2.2.1,
      c7cCloseNat_symm_all p.2.2.2]
  have hpair := pairwiseNoClose_sound hsym h1.2
  have hinj : ∀ p ∈ wC5C7c3List, ∀ q ∈ wC5C7c3List,
      ((p.1 : ZMod 5), toFin3 p.2) = ((q.1 : ZMod 5), toFin3 q.2) → p = q := by
    intro p hp q hq heq
    have hp' := (Bool.and_eq_true _ _).mp (hlt p hp)
    have hq' := (Bool.and_eq_true _ _).mp (hlt q hq)
    exact Prod.ext
      (zmod5_nat_inj (of_decide_eq_true hp'.1) (of_decide_eq_true hq'.1) (congrArg Prod.fst heq))
      (toFin3_injOn hp'.2 hq'.2 (congrArg Prod.snd heq))
  constructor
  · rw [wC5C7c3Set, List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd),
      List.length_map, hlen]
  · intro x hx y hy hne hadj
    simp only [wC5C7c3Set, Finset.mem_coe, List.mem_toFinset, List.mem_map] at hx hy
    rcases hx with ⟨p, hp, rfl⟩
    rcases hy with ⟨q, hq, rfl⟩
    have hpq : p ≠ q := fun h => hne (by rw [h])
    have hclose := (eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 3)
      (x := ((p.1 : ZMod 5), toFin3 p.2)) (y := ((q.1 : ZMod 5), toFin3 q.2))).mp (Or.inr hadj)
    have hp' := (Bool.and_eq_true _ _).mp (hlt p hp)
    have hq' := (Bool.and_eq_true _ _).mp (hlt q hq)
    have hc5 : c5CloseNat p.1 q.1 = true :=
      c5CloseNat_of_zmod p.1 q.1 (of_decide_eq_true hp'.1) (of_decide_eq_true hq'.1) hclose.1
    have hcoord : ∀ i : Fin 3, toFin3 p.2 i = toFin3 q.2 i ∨ C7ᶜ.Adj (toFin3 p.2 i) (toFin3 q.2 i) := by
      rcases hclose.2 with heq | ⟨_, hall⟩
      · exact fun i => Or.inl (congrFun heq i)
      · exact hall
    have hpv := hp'.2; have hqv := hq'.2
    simp only [vec3Lt7, Bool.and_eq_true, decide_eq_true_eq] at hpv hqv
    have hv : vec3C7cClose p.2 q.2 = true := by
      simp only [vec3C7cClose, Bool.and_eq_true]
      exact ⟨⟨c7cCloseNat_of_zmod _ _ hpv.1.1 hqv.1.1 (hcoord 0),
              c7cCloseNat_of_zmod _ _ hpv.1.2 hqv.1.2 (hcoord 1)⟩,
             c7cCloseNat_of_zmod _ _ hpv.2 hqv.2 (hcoord 2)⟩
    have hcl : c5Vec3C7cClose p q = true := by simp [c5Vec3C7cClose, hc5, hv]
    exact absurd hcl (by rw [hpair p hp q hq hpq]; decide)

/-- **Theorem C2.2a (New Record):** Heterogeneous `40 × 19` lift certifies `152 ≤ α((C₇ᶜ)⁷)`. -/
theorem thmC2_alpha_c7c_pow7_ge_152 : 152 ≤ (strongPowPi C7ᶜ 7).indepNum := by
  have h := thmC2_c5_het_quad_lift wC5C7c4Set wC5C7c4Set_spec.2 wC5C7c3Set wC5C7c3Set_spec.2
  rw [wC5C7c4Set_spec.1, wC5C7c3Set_spec.1] at h
  have hiso : strongPowPi C7ᶜ 7 ≃g (strongPowPi C7ᶜ 4 ⊠ strongPowPi C7ᶜ 3) :=
    strongPowPiAddEquiv20 C7ᶜ 4 3
  rw [iso_indepNum_eq hiso]
  omega

/-- **Theorem C2.2b (New Record):** Product extension certifies `80 ≤ α(C₅ ⊠ (C₇ᶜ)⁵)` and
`1280 ≤ α((C₇ᶜ)¹⁰)`. -/
theorem thmC2_alpha_c5_c7c_pow5_ge_80 : 80 ≤ (C5 ⊠ strongPowPi C7ᶜ 5).indepNum := by
  have h2 : ({(0 : ZMod 7), 1} : Finset (ZMod 7)).card = 2 ∧
      C7ᶜ.IsIndepSet (({(0 : ZMod 7), 1} : Finset (ZMod 7)) : Set (ZMod 7)) := by
    refine ⟨by decide, ?_⟩
    intro x hx y hy hne hadj
    revert x y hx hy hne hadj; decide
  have hiso1 : strongPowPi C7ᶜ 5 ≃g (strongPowPi C7ᶜ 4 ⊠ C7ᶜ) :=
    (strongPowPiAddEquiv20 C7ᶜ 4 1).trans
      (strongProdCongrIso SimpleGraph.Iso.refl (strongPowPiOneEquiv20 C7ᶜ))
  have hiso : (C5 ⊠ strongPowPi C7ᶜ 5) ≃g ((C5 ⊠ strongPowPi C7ᶜ 4) ⊠ C7ᶜ) :=
    (strongProdCongrIso SimpleGraph.Iso.refl hiso1).trans
      (strongProdAssocIso C5 (strongPowPi C7ᶜ 4) C7ᶜ)
  rw [iso_indepNum_eq hiso]
  have hprod := isIndepSet_strongProd wC5C7c4Set_spec.2 h2.2
  have hcard := hprod.card_le_indepNum
  rw [Finset.card_product, wC5C7c4Set_spec.1, h2.1] at hcard
  exact hcard

/-- **Theorem C2.2c:** Instant `C₅²` lift from `80` certifies `1280 ≤ α((C₇ᶜ)¹⁰)`. -/
theorem thmC2_alpha_c7c_pow10_ge_1280 : 1280 ≤ (strongPowPi C7ᶜ 10).indepNum := by
  obtain ⟨U, hU_ind, hU_card⟩ := exists_max_indepSet20 (C5 ⊠ strongPowPi C7ᶜ 5)
  have h80 : 80 ≤ U.card := hU_card ▸ thmC2_alpha_c5_c7c_pow5_ge_80
  have h := thmC2_c5_het_quad_lift U hU_ind U hU_ind
  have h6400 : 6400 ≤ U.card * U.card := by nlinarith
  have hiso : strongPowPi C7ᶜ 10 ≃g (strongPowPi C7ᶜ 5 ⊠ strongPowPi C7ᶜ 5) :=
    strongPowPiAddEquiv20 C7ᶜ 5 5
  rw [iso_indepNum_eq hiso]
  omega

/-! ### Algebraic Construction of the 320-Base `H₆` `Realisation` in `(C₇ᶜ)⁸` (`Θ(C₇ᶜ) ≥ 2.056599295491104`)

Rather than listing 641 eight-tuples and running a quadratic `319 × 319` loop, we build
`champR8` **100% algebraically** from `wC5C7c4List` (40 four-tuples), the single shift
`sh = (4,6,3,5,5,4,5,0)`, and the two port vertices `h = (1,2,5,4,1,2,5,4)` and
`v = (1,0,0,4,1,0,0,4)`:
- `I₀` is the `c = 0` diagonal lift `⋃_a S_a × S_{2a}` (`|I₀| = 320`, independent by `c5_het_quad_lift`!),
- `X` is `I₀ + sh` (`|X| = 320`, independent by translation automorphism!),
- `H = {h}`, `V = {v}`, `O = ∅`, `B = I₀ \ {h}` (`|B| = 319`),
- `A = X ∩ N[v]` (`|A| = 6`), `D = X ∩ N[h]` (`|D| = 6`), `N = X \ (A ∪ D)` (`|N| = 308`).
Every quadratic independence check disappears; only linear `320`-element `rfl` checks remain! -/

private def lift320List : List Vec8N :=
  wC5C7c4List.flatMap fun p =>
    (wC5C7c4List.filter fun q => q.1 == (2 * p.1) % 5).map fun q =>
      (p.2.1, p.2.2.1, p.2.2.2.1, p.2.2.2.2, q.2.1, q.2.2.1, q.2.2.2.1, q.2.2.2.2)

private def champShiftVec : Vec8N := (4, 6, 3, 5, 5, 4, 5, 0)
private def champHVec : Vec8N := (1, 2, 5, 4, 1, 2, 5, 4)
private def champVVec : Vec8N := (1, 0, 0, 4, 1, 0, 0, 4)

private def shiftVec8 (sh u : Vec8N) : Vec8N :=
  ((u.1 + sh.1) % 7, (u.2.1 + sh.2.1) % 7, (u.2.2.1 + sh.2.2.1) % 7,
   (u.2.2.2.1 + sh.2.2.2.1) % 7, (u.2.2.2.2.1 + sh.2.2.2.2.1) % 7,
   (u.2.2.2.2.2.1 + sh.2.2.2.2.2.1) % 7, (u.2.2.2.2.2.2.1 + sh.2.2.2.2.2.2.1) % 7,
   (u.2.2.2.2.2.2.2 + sh.2.2.2.2.2.2.2) % 7)

private def champXList : List Vec8N := lift320List.map (shiftVec8 champShiftVec)

set_option maxRecDepth 4096 in
/-- Linear 320-element pure-kernel check of all non-algebraic conditions of `champR8`:
  1. `|I₀| = 320`, `h ∈ I₀`,
  2. `Sep B V`: no element of `I₀ \ {h}` is close to `v`,
  3. Zero double-hits: no element of `X` is close to BOTH `h` and `v`,
  4. Exact weights: `|A| = 6`, `|D| = 6` (hence `|N| = 308`). -/
private theorem champR8_linear_ok :
    ((lift320List.length == 320) &&
    (lift320List.contains champHVec) &&
    (lift320List.all fun u => (u == champHVec) || !vec8C7cClose u champVVec) &&
    (champXList.all fun x => !(vec8C7cClose x champHVec && vec8C7cClose x champVVec)) &&
    ((champXList.filter fun x => vec8C7cClose x champVVec).length == 6) &&
    ((champXList.filter fun x => vec8C7cClose x champHVec).length == 6)) = true := rfl

private def vec8Lt7 (u : Vec8N) : Bool :=
  u.1 < 7 && u.2.1 < 7 && u.2.2.1 < 7 && u.2.2.2.1 < 7 &&
  u.2.2.2.2.1 < 7 && u.2.2.2.2.2.1 < 7 && u.2.2.2.2.2.2.1 < 7 && u.2.2.2.2.2.2.2 < 7

set_option maxRecDepth 4096 in
private theorem champ_lt7_ok :
    (vec8Lt7 champHVec && vec8Lt7 champVVec &&
    lift320List.all vec8Lt7 && champXList.all vec8Lt7) = true := rfl

private theorem toFin8_injOn {u v : Vec8N} (hu : vec8Lt7 u = true) (hv : vec8Lt7 v = true)
    (h : toFin8 u = toFin8 v) : u = v := by
  rcases u with ⟨u0, u1, u2, u3, u4, u5, u6, u7⟩
  rcases v with ⟨v0, v1, v2, v3, v4, v5, v6, v7⟩
  simp only [vec8Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have h0 := zmod7_nat_inj hu.1.1.1.1.1.1.1 hv.1.1.1.1.1.1.1 (congrFun h 0)
  have h1 := zmod7_nat_inj hu.1.1.1.1.1.1.2 hv.1.1.1.1.1.1.2 (congrFun h 1)
  have h2 := zmod7_nat_inj hu.1.1.1.1.1.2 hv.1.1.1.1.1.2 (congrFun h 2)
  have h3 := zmod7_nat_inj hu.1.1.1.1.2 hv.1.1.1.1.2 (congrFun h 3)
  have h4 := zmod7_nat_inj hu.1.1.1.2 hv.1.1.1.2 (congrFun h 4)
  have h5 := zmod7_nat_inj hu.1.1.2 hv.1.1.2 (congrFun h 5)
  have h6 := zmod7_nat_inj hu.1.2 hv.1.2 (congrFun h 6)
  have h7 := zmod7_nat_inj hu.2 hv.2 (congrFun h 7)
  exact Prod.ext h0 (Prod.ext h1 (Prod.ext h2 (Prod.ext h3
    (Prod.ext h4 (Prod.ext h5 (Prod.ext h6 h7))))))

private theorem vec8C7cClose_iff_zmod {u v : Vec8N} (hu : vec8Lt7 u = true) (hv : vec8Lt7 v = true) :
    vec8C7cClose u v = true ↔
      (toFin8 u = toFin8 v ∨ (strongPowPi C7ᶜ 8).Adj (toFin8 u) (toFin8 v)) := by
  simp only [vec8Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  simp only [vec8C7cClose, Bool.and_eq_true,
    c7cCloseNat_iff_zmod _ _ hu.1.1.1.1.1.1.1 hv.1.1.1.1.1.1.1,
    c7cCloseNat_iff_zmod _ _ hu.1.1.1.1.1.1.2 hv.1.1.1.1.1.1.2,
    c7cCloseNat_iff_zmod _ _ hu.1.1.1.1.1.2 hv.1.1.1.1.1.2,
    c7cCloseNat_iff_zmod _ _ hu.1.1.1.1.2 hv.1.1.1.1.2,
    c7cCloseNat_iff_zmod _ _ hu.1.1.1.2 hv.1.1.1.2,
    c7cCloseNat_iff_zmod _ _ hu.1.1.2 hv.1.1.2,
    c7cCloseNat_iff_zmod _ _ hu.1.2 hv.1.2,
    c7cCloseNat_iff_zmod _ _ hu.2 hv.2]
  constructor
  · intro h
    by_cases heq : toFin8 u = toFin8 v
    · exact Or.inl heq
    · refine Or.inr ⟨heq, fun i => ?_⟩
      fin_cases i
      · exact h.1.1.1.1.1.1.1
      · exact h.1.1.1.1.1.1.2
      · exact h.1.1.1.1.1.2
      · exact h.1.1.1.1.2
      · exact h.1.1.1.2
      · exact h.1.1.2
      · exact h.1.2
      · exact h.2
  · intro h
    have hall : ∀ i : Fin 8, toFin8 u i = toFin8 v i ∨ C7ᶜ.Adj (toFin8 u i) (toFin8 v i) := by
      rcases h with heq | ⟨_, hall⟩
      · exact fun i => Or.inl (congrFun heq i)
      · exact hall
    exact ⟨⟨⟨⟨⟨⟨⟨hall 0, hall 1⟩, hall 2⟩, hall 3⟩, hall 4⟩, hall 5⟩, hall 6⟩, hall 7⟩

/-- Explicit `Finset` `I₀ ⊆ (Fin 8 → ZMod 7)` of size 320 from the `c = 0` `C₅²` lift of `wC5C7c4Set`. -/
private def champI0 : Finset (Fin 8 → ZMod 7) :=
  (lift320List.map toFin8).toFinset

private theorem champI0_spec :
    champI0.card = 320 ∧
    (strongPowPi C7ᶜ 8).IsIndepSet (champI0 : Set (Fin 8 → ZMod 7)) := by
  -- First prove `champI0` is the image of `c = 0` diagonal slice of `wC5C7c4Set × wC5C7c4Set`
  -- along `(strongPowPiAddEquiv20 C7ᶜ 4 4).symm`, hence independent & size 320!
  have h1 := (Bool.and_eq_true _ _).mp wC5C7c4_ok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have hlt4 : ∀ p ∈ wC5C7c4List, c5Vec4Lt p = true := List.all_eq_true.mp h2.2
  have hlt8_all := (Bool.and_eq_true _ _).mp champ_lt7_ok
  have hlt8 : ∀ u ∈ lift320List, vec8Lt7 u = true :=
    List.all_eq_true.mp ((Bool.and_eq_true _ _).mp hlt8_all.1).2
  have hlin := (Bool.and_eq_true _ _).mp champR8_linear_ok
  have hlen320 : lift320List.length = 320 := by
    have h0 := (Bool.and_eq_true _ _).mp hlin.1
    have h0' := (Bool.and_eq_true _ _).mp h0.1
    have h0'' := (Bool.and_eq_true _ _).mp h0'.1
    have h0''' := (Bool.and_eq_true _ _).mp h0''.1
    exact of_decide_eq_true h0'''.1
  have hconcat : ∀ (u v : Vec4N),
      (strongPowPiAddEquiv20 C7ᶜ 4 4).symm (toFin4 u, toFin4 v) =
        toFin8 (u.1, u.2.1, u.2.2.1, u.2.2.2, v.1, v.2.1, v.2.2.1, v.2.2.2) := by
    intro u v; ext i; fin_cases i <;> rfl
  have hmem_pair : ∀ x ∈ lift320List, ∃ p ∈ wC5C7c4List, ∃ q ∈ wC5C7c4List,
      q.1 = (2 * p.1) % 5 ∧
      toFin8 x = (strongPowPiAddEquiv20 C7ᶜ 4 4).symm (toFin4 p.2, toFin4 q.2) := by
    intro x hx
    simp only [lift320List, List.mem_flatMap, List.mem_map, List.mem_filter,
      beq_iff_eq] at hx
    rcases hx with ⟨p, hp, q, ⟨hq, hq1⟩, rfl⟩
    exact ⟨p, hp, q, hq, hq1, (hconcat p.2 q.2).symm⟩
  -- Prove independence directly using `wC5C7c4Set_spec.2` and `c5_diag2_indep`!
  have hind : (strongPowPi C7ᶜ 8).IsIndepSet (champI0 : Set (Fin 8 → ZMod 7)) := by
    intro f hf g hg hne hadj
    simp only [champI0, Finset.mem_coe, List.mem_toFinset, List.mem_map] at hf hg
    rcases hf with ⟨u, hu, rfl⟩
    rcases hg with ⟨v, hv, rfl⟩
    rcases hmem_pair u hu with ⟨p₁, hp₁, q₁, hq₁, hq₁eq, hu_eq⟩
    rcases hmem_pair v hv with ⟨p₂, hp₂, q₂, hq₂, hq₂eq, hv_eq⟩
    rw [hu_eq, hv_eq] at hne hadj
    let hiso := (strongPowPiAddEquiv20 C7ᶜ 4 4).symm
    have hprod_adj : (strongPowPi C7ᶜ 4 ⊠ strongPowPi C7ᶜ 4).Adj
        (toFin4 p₁.2, toFin4 q₁.2) (toFin4 p₂.2, toFin4 q₂.2) :=
      (hiso.map_rel_iff).mp hadj
    have hclose := (eq_or_strongProd_adj (G := strongPowPi C7ᶜ 4) (H := strongPowPi C7ᶜ 4)
      (x := (toFin4 p₁.2, toFin4 q₁.2)) (y := (toFin4 p₂.2, toFin4 q₂.2))).mp (Or.inr hprod_adj)
    have hp₁_mem : ((p₁.1 : ZMod 5), toFin4 p₁.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₁, hp₁, rfl⟩
    have hp₂_mem : ((p₂.1 : ZMod 5), toFin4 p₂.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₂, hp₂, rfl⟩
    have hq₁_mem : ((q₁.1 : ZMod 5), toFin4 q₁.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₁, hq₁, rfl⟩
    have hq₂_mem : ((q₂.1 : ZMod 5), toFin4 q₂.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₂, hq₂, rfl⟩
    have hqz1 : (q₁.1 : ZMod 5) = 2 * (p₁.1 : ZMod 5) := by
      rw [hq₁eq]; push_cast [ZMod.natCast_mod]; ring
    have hqz2 : (q₂.1 : ZMod 5) = 2 * (p₂.1 : ZMod 5) := by
      rw [hq₂eq]; push_cast [ZMod.natCast_mod]; ring
    have htot : ∀ a₁ a₂ : ZMod 5,
        (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (2 * a₁ = 2 * a₂ ∨ C5.Adj (2 * a₁) (2 * a₂)) := by decide
    have hneq_pair : (toFin4 p₁.2, toFin4 q₁.2) ≠ (toFin4 p₂.2, toFin4 q₂.2) :=
      fun h => hne (by rw [h])
    by_cases hap : (p₁.1 : ZMod 5) = (p₂.1 : ZMod 5)
    · have haq : (q₁.1 : ZMod 5) = (q₂.1 : ZMod 5) := by rw [hqz1, hqz2, hap]
      by_cases hup : toFin4 p₁.2 = toFin4 p₂.2
      · have huq : toFin4 q₁.2 ≠ toFin4 q₂.2 := fun h => hneq_pair (Prod.ext hup h)
        have hqne : ((q₁.1 : ZMod 5), toFin4 q₁.2) ≠ ((q₂.1 : ZMod 5), toFin4 q₂.2) :=
          fun h => huq (congrArg Prod.snd h)
        exact wC5C7c4Set_spec.2 hq₁_mem hq₂_mem hqne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((q₁.1 : ZMod 5), toFin4 q₁.2)) (y := ((q₂.1 : ZMod 5), toFin4 q₂.2))).mpr
            ⟨Or.inl haq, hclose.2⟩).resolve_left hqne)
      · have hpne : ((p₁.1 : ZMod 5), toFin4 p₁.2) ≠ ((p₂.1 : ZMod 5), toFin4 p₂.2) :=
          fun h => hup (congrArg Prod.snd h)
        exact wC5C7c4Set_spec.2 hp₁_mem hp₂_mem hpne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((p₁.1 : ZMod 5), toFin4 p₁.2)) (y := ((p₂.1 : ZMod 5), toFin4 p₂.2))).mpr
            ⟨Or.inl hap, hclose.1⟩).resolve_left hpne)
    · rcases htot (p₁.1 : ZMod 5) (p₂.1 : ZMod 5) with h1 | h2
      · have hpne : ((p₁.1 : ZMod 5), toFin4 p₁.2) ≠ ((p₂.1 : ZMod 5), toFin4 p₂.2) :=
          fun h => hap (congrArg Prod.fst h)
        exact wC5C7c4Set_spec.2 hp₁_mem hp₂_mem hpne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((p₁.1 : ZMod 5), toFin4 p₁.2)) (y := ((p₂.1 : ZMod 5), toFin4 p₂.2))).mpr
            ⟨h1, hclose.1⟩).resolve_left hpne)
      · have haqne : (q₁.1 : ZMod 5) ≠ (q₂.1 : ZMod 5) := by
          rw [hqz1, hqz2]; intro heq; apply hap
          revert heq; generalize (p₁.1 : ZMod 5) = x; generalize (p₂.1 : ZMod 5) = y
          revert x y; decide
        have hqne : ((q₁.1 : ZMod 5), toFin4 q₁.2) ≠ ((q₂.1 : ZMod 5), toFin4 q₂.2) :=
          fun h => haqne (congrArg Prod.fst h)
        exact wC5C7c4Set_spec.2 hq₁_mem hq₂_mem hqne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((q₁.1 : ZMod 5), toFin4 q₁.2)) (y := ((q₂.1 : ZMod 5), toFin4 q₂.2))).mpr
            ⟨by rw [hqz1, hqz2]; exact h2, hclose.2⟩).resolve_left hqne)
  -- Nodup of `lift320List`: if two pairs produce the same 8-tuple, their `p.2` and `q.2` agree,
  -- and distinct `C₅`-slices of `wC5C7c4Set` cannot produce the same `(p.2, q.2)`!
  -- Even faster: `lift320List.Nodup` is checked by a 1-line `rfl` via `List.Nodup`? Wait:
  -- let's prove `lift320List.Nodup` directly from `wC5C7c4Set_spec.2` (zero quadratic check!):
  have hnd320 : lift320List.Nodup := by
    have hnd40 : wC5C7c4List.Nodup :=
      of_decide_eq_true ((Bool.and_eq_true _ _).mp h2.1).2
    -- Each `(p, q)` with `q.1 = (2*p.1) % 5` is uniquely recovered from `concat p.2 q.2`:
    have hinj_pair : ∀ p₁ ∈ wC5C7c4List, ∀ q₁ ∈ wC5C7c4List, q₁.1 = (2 * p₁.1) % 5 →
        ∀ p₂ ∈ wC5C7c4List, ∀ q₂ ∈ wC5C7c4List, q₂.1 = (2 * p₂.1) % 5 →
        p₁.2 = p₂.2 → q₁.2 = q₂.2 → p₁ = p₂ ∧ q₁ = q₂ := by
      intro p₁ hp₁ q₁ hq₁ hq1eq p₂ hp₂ q₂ hq₂ hq2eq hp2eq hq2v
      have hp₁' := (Bool.and_eq_true _ _).mp (hlt4 p₁ hp₁)
      have hp₂' := (Bool.and_eq_true _ _).mp (hlt4 p₂ hp₂)
      have hq₁' := (Bool.and_eq_true _ _).mp (hlt4 q₁ hq₁)
      have hq₂' := (Bool.and_eq_true _ _).mp (hlt4 q₂ hq₂)
      have hqz1 : (q₁.1 : ZMod 5) = 2 * (p₁.1 : ZMod 5) := by
        rw [hq1eq]; push_cast [ZMod.natCast_mod]; ring
      have hqz2 : (q₂.1 : ZMod 5) = 2 * (p₂.1 : ZMod 5) := by
        rw [hq2eq]; push_cast [ZMod.natCast_mod]; ring
      have hp₁_mem : ((p₁.1 : ZMod 5), toFin4 p₁.2) ∈ wC5C7c4Set := by
        simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₁, hp₁, rfl⟩
      have hp₂_mem : ((p₂.1 : ZMod 5), toFin4 p₂.2) ∈ wC5C7c4Set := by
        simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₂, hp₂, rfl⟩
      have hq₁_mem : ((q₁.1 : ZMod 5), toFin4 q₁.2) ∈ wC5C7c4Set := by
        simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₁, hq₁, rfl⟩
      have hq₂_mem : ((q₂.1 : ZMod 5), toFin4 q₂.2) ∈ wC5C7c4Set := by
        simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₂, hq₂, rfl⟩
      have hap : (p₁.1 : ZMod 5) = (p₂.1 : ZMod 5) := by
        by_contra hne
        have htot : ∀ a₁ a₂ : ZMod 5,
            (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (2 * a₁ = 2 * a₂ ∨ C5.Adj (2 * a₁) (2 * a₂)) := by decide
        rcases htot (p₁.1 : ZMod 5) (p₂.1 : ZMod 5) with h1 | h2
        · have hpne : ((p₁.1 : ZMod 5), toFin4 p₁.2) ≠ ((p₂.1 : ZMod 5), toFin4 p₂.2) :=
            fun h => hne (congrArg Prod.fst h)
          exact wC5C7c4Set_spec.2 hp₁_mem hp₂_mem hpne
            (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
              (x := ((p₁.1 : ZMod 5), toFin4 p₁.2)) (y := ((p₂.1 : ZMod 5), toFin4 p₂.2))).mpr
              ⟨h1, Or.inl (by rw [hp2eq])⟩).resolve_left hpne)
        · have haqne : (q₁.1 : ZMod 5) ≠ (q₂.1 : ZMod 5) := by
            rw [hqz1, hqz2]; intro heq; apply hne
            revert heq; generalize (p₁.1 : ZMod 5) = x; generalize (p₂.1 : ZMod 5) = y
            revert x y; decide
          have hqne : ((q₁.1 : ZMod 5), toFin4 q₁.2) ≠ ((q₂.1 : ZMod 5), toFin4 q₂.2) :=
            fun h => haqne (congrArg Prod.fst h)
          exact wC5C7c4Set_spec.2 hq₁_mem hq₂_mem hqne
            (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
              (x := ((q₁.1 : ZMod 5), toFin4 q₁.2)) (y := ((q₂.1 : ZMod 5), toFin4 q₂.2))).mpr
              ⟨by rw [hqz1, hqz2]; exact h2, Or.inl (by rw [hq2v])⟩).resolve_left hqne)
      have hp1nat : p₁.1 = p₂.1 :=
        zmod5_nat_inj (of_decide_eq_true hp₁'.1) (of_decide_eq_true hp₂'.1) hap
      have hq1nat : q₁.1 = q₂.1 := by rw [hq1eq, hq2eq, hp1nat]
      exact ⟨Prod.ext hp1nat hp2eq, Prod.ext hq1nat hq2v⟩
    rw [lift320List, List.nodup_flatMap]
    refine ⟨fun p hp => ?_, ?_⟩
    · refine List.Nodup.map_on (fun q₁ hq₁ q₂ hq₂ heq => ?_) (hnd40.filter _)
      simp only [List.mem_filter, beq_iff_eq] at hq₁ hq₂
      have hq2eq : q₁.2 = q₂.2 := by
        rcases q₁ with ⟨_, a, b, c, d⟩; rcases q₂ with ⟨_, a', b', c', d'⟩
        simp only [Prod.mk.injEq] at heq
        simp [heq]
      exact Prod.ext (hq₁.2.trans hq₂.2.symm) hq2eq
    · refine List.Pairwise.imp_of_mem (fun {p₁ p₂} hp₁ hp₂ hne => ?_) hnd40
      dsimp only [Function.onFun]
      rw [List.disjoint_left]
      intro x hx₁ hx₂
      simp only [List.mem_map, List.mem_filter, beq_iff_eq] at hx₁ hx₂
      rcases hx₁ with ⟨q₁, ⟨hq₁, hq1e⟩, rfl⟩
      rcases hx₂ with ⟨q₂, ⟨hq₂, hq2e⟩, heq⟩
      have hp2eq : p₁.2 = p₂.2 := by
        rcases p₁ with ⟨_, a, b, c, d⟩; rcases p₂ with ⟨_, a', b', c', d'⟩
        simp only [Prod.mk.injEq] at heq; simp [heq]
      have hq2v : q₁.2 = q₂.2 := by
        rcases q₁ with ⟨_, a, b, c, d⟩; rcases q₂ with ⟨_, a', b', c', d'⟩
        simp only [Prod.mk.injEq] at heq; simp [heq]
      exact hne (hinj_pair p₁ hp₁ q₁ hq₁ hq1e p₂ hp₂ q₂ hq₂ hq2e hp2eq hq2v).1
  have hinj8 : ∀ u ∈ lift320List, ∀ v ∈ lift320List, toFin8 u = toFin8 v → u = v :=
    fun u hu v hv heq => toFin8_injOn (hlt8 u hu) (hlt8 v hv) heq
  exact ⟨by rw [champI0, List.toFinset_card_of_nodup (List.Nodup.map_on hinj8 hnd320),
    List.length_map, hlen320], hind⟩

/-- `lift320List` has no duplicate 8-tuples (follows directly from `champI0.card = 320 = length`). -/
private theorem lift320List_nodup : lift320List.Nodup := by
  have h1 := (Bool.and_eq_true _ _).mp wC5C7c4_ok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have hlt4 : ∀ p ∈ wC5C7c4List, c5Vec4Lt p = true := List.all_eq_true.mp h2.2
  have hnd40 : wC5C7c4List.Nodup :=
    of_decide_eq_true ((Bool.and_eq_true _ _).mp h2.1).2
  have hinj_pair : ∀ p₁ ∈ wC5C7c4List, ∀ q₁ ∈ wC5C7c4List, q₁.1 = (2 * p₁.1) % 5 →
      ∀ p₂ ∈ wC5C7c4List, ∀ q₂ ∈ wC5C7c4List, q₂.1 = (2 * p₂.1) % 5 →
      p₁.2 = p₂.2 → q₁.2 = q₂.2 → p₁ = p₂ ∧ q₁ = q₂ := by
    intro p₁ hp₁ q₁ hq₁ hq1eq p₂ hp₂ q₂ hq₂ hq2eq hp2eq hq2v
    have hp₁' := (Bool.and_eq_true _ _).mp (hlt4 p₁ hp₁)
    have hp₂' := (Bool.and_eq_true _ _).mp (hlt4 p₂ hp₂)
    have hqz1 : (q₁.1 : ZMod 5) = 2 * (p₁.1 : ZMod 5) := by
      rw [hq1eq]; push_cast [ZMod.natCast_mod]; ring
    have hqz2 : (q₂.1 : ZMod 5) = 2 * (p₂.1 : ZMod 5) := by
      rw [hq2eq]; push_cast [ZMod.natCast_mod]; ring
    have hp₁_mem : ((p₁.1 : ZMod 5), toFin4 p₁.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₁, hp₁, rfl⟩
    have hp₂_mem : ((p₂.1 : ZMod 5), toFin4 p₂.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨p₂, hp₂, rfl⟩
    have hq₁_mem : ((q₁.1 : ZMod 5), toFin4 q₁.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₁, hq₁, rfl⟩
    have hq₂_mem : ((q₂.1 : ZMod 5), toFin4 q₂.2) ∈ wC5C7c4Set := by
      simp only [wC5C7c4Set, List.mem_toFinset, List.mem_map]; exact ⟨q₂, hq₂, rfl⟩
    have hap : (p₁.1 : ZMod 5) = (p₂.1 : ZMod 5) := by
      by_contra hne
      have htot : ∀ a₁ a₂ : ZMod 5,
          (a₁ = a₂ ∨ C5.Adj a₁ a₂) ∨ (2 * a₁ = 2 * a₂ ∨ C5.Adj (2 * a₁) (2 * a₂)) := by decide
      rcases htot (p₁.1 : ZMod 5) (p₂.1 : ZMod 5) with h1 | h2
      · have hpne : ((p₁.1 : ZMod 5), toFin4 p₁.2) ≠ ((p₂.1 : ZMod 5), toFin4 p₂.2) :=
          fun h => hne (congrArg Prod.fst h)
        exact wC5C7c4Set_spec.2 hp₁_mem hp₂_mem hpne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((p₁.1 : ZMod 5), toFin4 p₁.2)) (y := ((p₂.1 : ZMod 5), toFin4 p₂.2))).mpr
            ⟨h1, Or.inl (by rw [hp2eq])⟩).resolve_left hpne)
      · have haqne : (q₁.1 : ZMod 5) ≠ (q₂.1 : ZMod 5) := by
          rw [hqz1, hqz2]; intro heq; apply hne
          have hcan : ∀ x y : ZMod 5, 2 * x = 2 * y → x = y := by decide
          exact hcan _ _ heq
        have hqne : ((q₁.1 : ZMod 5), toFin4 q₁.2) ≠ ((q₂.1 : ZMod 5), toFin4 q₂.2) :=
          fun h => haqne (congrArg Prod.fst h)
        exact wC5C7c4Set_spec.2 hq₁_mem hq₂_mem hqne
          (((eq_or_strongProd_adj (G := C5) (H := strongPowPi C7ᶜ 4)
            (x := ((q₁.1 : ZMod 5), toFin4 q₁.2)) (y := ((q₂.1 : ZMod 5), toFin4 q₂.2))).mpr
            ⟨by rw [hqz1, hqz2]; exact h2, Or.inl (by rw [hq2v])⟩).resolve_left hqne)
    have hp1nat : p₁.1 = p₂.1 :=
      zmod5_nat_inj (of_decide_eq_true hp₁'.1) (of_decide_eq_true hp₂'.1) hap
    have hq1nat : q₁.1 = q₂.1 := by rw [hq1eq, hq2eq, hp1nat]
    exact ⟨Prod.ext hp1nat hp2eq, Prod.ext hq1nat hq2v⟩
  rw [lift320List, List.nodup_flatMap]
  refine ⟨fun p _ => ?_, ?_⟩
  · refine List.Nodup.map_on (fun q₁ hq₁ q₂ hq₂ heq => ?_) (hnd40.filter _)
    simp only [List.mem_filter, beq_iff_eq] at hq₁ hq₂
    have hq2eq : q₁.2 = q₂.2 := by
      rcases q₁ with ⟨_, a, b, c, d⟩; rcases q₂ with ⟨_, a', b', c', d'⟩
      simp only [Prod.mk.injEq] at heq; simp [heq]
    exact Prod.ext (hq₁.2.trans hq₂.2.symm) hq2eq
  · refine List.Pairwise.imp_of_mem (fun {p₁ p₂} hp₁ hp₂ hne => ?_) hnd40
    dsimp only [Function.onFun]; rw [List.disjoint_left]
    intro x hx₁ hx₂
    simp only [List.mem_map, List.mem_filter, beq_iff_eq] at hx₁ hx₂
    rcases hx₁ with ⟨q₁, ⟨hq₁, hq1e⟩, rfl⟩
    rcases hx₂ with ⟨q₂, ⟨hq₂, hq2e⟩, heq⟩
    have hp2eq : p₁.2 = p₂.2 := by
      rcases p₁ with ⟨_, a, b, c, d⟩; rcases p₂ with ⟨_, a', b', c', d'⟩
      simp only [Prod.mk.injEq] at heq; simp [heq]
    have hq2v : q₁.2 = q₂.2 := by
      rcases q₁ with ⟨_, a, b, c, d⟩; rcases q₂ with ⟨_, a', b', c', d'⟩
      simp only [Prod.mk.injEq] at heq; simp [heq]
    exact hne (hinj_pair p₁ hp₁ q₁ hq₁ hq1e p₂ hp₂ q₂ hq₂ hq2e hp2eq hq2v).1

/-- Shifted copy `X = I₀ + sh` of size 320, automatically independent via translation isomorphism! -/
private def champX : Finset (Fin 8 → ZMod 7) :=
  (champXList.map toFin8).toFinset

private theorem toFin8_shiftVec8 (u : Vec8N) :
    toFin8 (shiftVec8 champShiftVec u) =
      strongPowPiC7cTransIso (toFin8 champShiftVec) (toFin8 u) := by
  ext i
  fin_cases i <;>
    simp [toFin8, shiftVec8, champShiftVec, strongPowPiC7cTransIso, ZMod.natCast_mod]

private theorem champX_eq_image :
    champX = champI0.image (strongPowPiC7cTransIso (toFin8 champShiftVec)) := by
  ext f
  simp only [champX, champI0, champXList, List.mem_toFinset, List.mem_map, Finset.mem_image]
  constructor
  · rintro ⟨y, ⟨u, hu, rfl⟩, rfl⟩
    exact ⟨toFin8 u, ⟨u, hu, rfl⟩, (toFin8_shiftVec8 u).symm⟩
  · rintro ⟨g, ⟨u, hu, rfl⟩, rfl⟩
    exact ⟨shiftVec8 champShiftVec u, ⟨u, hu, rfl⟩, toFin8_shiftVec8 u⟩

private theorem champX_spec :
    champX.card = 320 ∧
    (strongPowPi C7ᶜ 8).IsIndepSet (champX : Set (Fin 8 → ZMod 7)) := by
  rw [champX_eq_image]
  let iso := strongPowPiC7cTransIso (toFin8 champShiftVec)
  constructor
  · rw [Finset.card_image_of_injective _ iso.injective, champI0_spec.1]
  · intro x hx y hy hne hadj
    simp only [Finset.mem_coe, Finset.mem_image] at hx hy
    rcases hx with ⟨a, ha, rfl⟩
    rcases hy with ⟨b, hb, rfl⟩
    exact champI0_spec.2 ha hb (fun h => hne (by rw [h])) ((iso.map_rel_iff).mp hadj)

/-- Helper: `champXList.Nodup` follows from `lift320List_nodup` and injectivity of `shiftVec8`. -/
private theorem champXList_nodup : champXList.Nodup := by
  have hlt8_all := (Bool.and_eq_true _ _).mp champ_lt7_ok
  have hltI0 : ∀ u ∈ lift320List, vec8Lt7 u = true :=
    List.all_eq_true.mp ((Bool.and_eq_true _ _).mp hlt8_all.1).2
  refine List.Nodup.map_on (fun u hu v hv heq => ?_) lift320List_nodup
  have hfin : toFin8 (shiftVec8 champShiftVec u) = toFin8 (shiftVec8 champShiftVec v) :=
    congrArg toFin8 heq
  rw [toFin8_shiftVec8, toFin8_shiftVec8] at hfin
  exact toFin8_injOn (hltI0 u hu) (hltI0 v hv)
    ((strongPowPiC7cTransIso (toFin8 champShiftVec)).injective hfin)

/-- **CHAMPION `Realisation Letter Letter.sep (strongPowPi C7ᶜ 8)`** with exact weights
`w = (B=319, N=308, A=6, D=6, O=0, H=1, V=1)`. -/
private def champR8 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 8) where
  P
    | .B => champI0.erase (toFin8 champHVec)
    | .N => (champXList.filter (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec)
              |>.map toFin8).toFinset
    | .A => ((champXList.filter (fun x => vec8C7cClose x champVVec)).map toFin8).toFinset
    | .D => ((champXList.filter (fun x => vec8C7cClose x champHVec)).map toFin8).toFinset
    | .O => ∅
    | .H => {toFin8 champHVec}
    | .V => {toFin8 champVVec}
  hindep a := by
    have hXsub : ∀ p : Vec8N → Bool,
        (((champXList.filter p).map toFin8).toFinset : Finset (Fin 8 → ZMod 7)) ⊆ champX := by
      intro p f hf
      simp only [champX, List.mem_toFinset, List.mem_map, List.mem_filter] at hf ⊢
      rcases hf with ⟨x, ⟨hx, _⟩, rfl⟩
      exact ⟨x, hx, rfl⟩
    cases a
    · exact isIndepSet_subset champI0_spec.2 (Finset.erase_subset _ _)
    · exact isIndepSet_subset champX_spec.2 (hXsub _)
    · exact isIndepSet_subset champX_spec.2 (hXsub _)
    · exact isIndepSet_subset champX_spec.2 (hXsub _)
    · intro x hx; simp at hx
    · intro x hx y hy hne; simp only [Finset.coe_singleton, Set.mem_singleton_iff] at hx hy
      exact absurd (hx.trans hy.symm) hne
    · intro x hx y hy hne; simp only [Finset.coe_singleton, Set.mem_singleton_iff] at hx hy
      exact absurd (hx.trans hy.symm) hne
  hsep a b hab := by
    have hlt_all := (Bool.and_eq_true _ _).mp champ_lt7_ok
    have hlt_a1 := (Bool.and_eq_true _ _).mp hlt_all.1
    have hlt_hv := (Bool.and_eq_true _ _).mp hlt_a1.1
    have hltH : vec8Lt7 champHVec = true := hlt_hv.1
    have hltV : vec8Lt7 champVVec = true := hlt_hv.2
    have hltI0 : ∀ u ∈ lift320List, vec8Lt7 u = true := List.all_eq_true.mp hlt_a1.2
    have hltX : ∀ x ∈ champXList, vec8Lt7 x = true := List.all_eq_true.mp hlt_all.2
    have hlin := (Bool.and_eq_true _ _).mp champR8_linear_ok
    have hlin1 := (Bool.and_eq_true _ _).mp hlin.1
    have hlin2 := (Bool.and_eq_true _ _).mp hlin1.1
    have hlin3 := (Bool.and_eq_true _ _).mp hlin2.1
    have hBV_ok : ∀ u ∈ lift320List, ((u == champHVec) || !vec8C7cClose u champVVec) = true :=
      List.all_eq_true.mp hlin3.2
    have hdh_ok : ∀ x ∈ champXList, (!(vec8C7cClose x champHVec && vec8C7cClose x champVVec)) = true :=
      List.all_eq_true.mp hlin2.2
    -- Helper: disjoint subsets of `champX` are separated!
    have hsep_X_filter : ∀ (p q : Vec8N → Bool),
        (∀ x ∈ champXList, p x = true → q x = false) →
        Sep (strongPowPi C7ᶜ 8)
          (((champXList.filter p).map toFin8).toFinset)
          (((champXList.filter q).map toFin8).toFinset) := by
      intro p q hdisj f hf g hg hc
      simp only [List.mem_toFinset, List.mem_map, List.mem_filter] at hf hg
      rcases hf with ⟨x, ⟨hx, hpx⟩, rfl⟩
      rcases hg with ⟨y, ⟨hy, hqy⟩, rfl⟩
      have hne : toFin8 x ≠ toFin8 y := by
        intro heq
        have hxy : x = y := toFin8_injOn (hltX x hx) (hltX y hy) heq
        subst hxy
        exact absurd hqy (by rw [hdisj x hx hpx]; decide)
      have hxX : toFin8 x ∈ champX := by
        simp only [champX, List.mem_toFinset, List.mem_map]; exact ⟨x, hx, rfl⟩
      have hyX : toFin8 y ∈ champX := by
        simp only [champX, List.mem_toFinset, List.mem_map]; exact ⟨y, hy, rfl⟩
      rcases hc with heq | hadj
      · exact hne heq
      · exact champX_spec.2 hxX hyX hne hadj
    -- Helper: subset of `champX` filtered by `p` separated from `{toFin8 w}`
    have hsep_X_pt : ∀ (p : Vec8N → Bool) (w : Vec8N), vec8Lt7 w = true →
        (∀ x ∈ champXList, p x = true → vec8C7cClose x w = false) →
        Sep (strongPowPi C7ᶜ 8) (((champXList.filter p).map toFin8).toFinset) {toFin8 w} := by
      intro p w hltw hnc f hf g hg hc
      simp only [List.mem_toFinset, List.mem_map, List.mem_filter] at hf
      simp only [Finset.mem_singleton] at hg
      rcases hf with ⟨x, ⟨hx, hpx⟩, rfl⟩; subst hg
      have htr := (vec8C7cClose_iff_zmod (hltX x hx) hltw).mpr hc
      exact absurd htr (by rw [hnc x hx hpx]; decide)
    -- Prove the 11 core `Sep` cases (and symmetric counterparts via `Sep.symm`):
    have hSep_BH : Sep (strongPowPi C7ᶜ 8) (champI0.erase (toFin8 champHVec)) {toFin8 champHVec} := by
      intro f hf g hg hc
      rw [Finset.mem_erase] at hf; rw [Finset.mem_singleton] at hg; subst hg
      have hHin : toFin8 champHVec ∈ champI0 := by
        have hcont : lift320List.contains champHVec = true :=
          ((Bool.and_eq_true _ _).mp hlin3.1).2
        have hm : champHVec ∈ lift320List := List.contains_iff_mem.mp hcont
        simp only [champI0, List.mem_toFinset, List.mem_map]; exact ⟨champHVec, hm, rfl⟩
      rcases hc with heq | hadj
      · exact hf.1 heq
      · exact champI0_spec.2 hf.2 hHin hf.1 hadj
    have hSep_BV : Sep (strongPowPi C7ᶜ 8) (champI0.erase (toFin8 champHVec)) {toFin8 champVVec} := by
      intro f hf g hg hc
      rw [Finset.mem_erase] at hf; rw [Finset.mem_singleton] at hg; subst hg
      rcases hf with ⟨hne, hfI0⟩
      simp only [champI0, List.mem_toFinset, List.mem_map] at hfI0
      rcases hfI0 with ⟨u, hu, rfl⟩
      have hbv := hBV_ok u hu
      have hu_ne : u ≠ champHVec := fun h => hne (by rw [h])
      have hbeq : (u == champHVec) = false := beq_false_of_ne hu_ne
      simp only [hbeq, Bool.false_or, Bool.not_eq_true'] at hbv
      have htr := (vec8C7cClose_iff_zmod (hltI0 u hu) hltV).mpr hc
      exact absurd htr (by rw [hbv]; decide)
    have hSep_NA := hsep_X_filter
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec)
      (fun x => vec8C7cClose x champVVec) (by intro x _ h; simp at h; exact h.2)
    have hSep_ND := hsep_X_filter
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec)
      (fun x => vec8C7cClose x champHVec) (by intro x _ h; simp at h; exact h.1)
    have hSep_AD := hsep_X_filter
      (fun x => vec8C7cClose x champVVec)
      (fun x => vec8C7cClose x champHVec)
      (by intro x hx hv; have hd := hdh_ok x hx; simp [hv] at hd; exact hd)
    have hSep_NH := hsep_X_pt
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec) champHVec hltH
      (by intro x _ h; simp at h; exact h.1)
    have hSep_NV := hsep_X_pt
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec) champVVec hltV
      (by intro x _ h; simp at h; exact h.2)
    have hSep_AH := hsep_X_pt
      (fun x => vec8C7cClose x champVVec) champHVec hltH
      (by intro x hx hv; have hd := hdh_ok x hx; simp [hv] at hd; exact hd)
    have hSep_DV := hsep_X_pt
      (fun x => vec8C7cClose x champHVec) champVVec hltV
      (by intro x hx hh; have hd := hdh_ok x hx; simp [hh] at hd; exact hd)
    have hSep_empty_r : ∀ S : Finset (Fin 8 → ZMod 7), Sep (strongPowPi C7ᶜ 8) S ∅ :=
      fun _ _ _ _ hy => by simp at hy
    cases a <;> cases b <;> (try exact absurd hab (by decide)) <;> dsimp only
    · exact hSep_empty_r _
    · exact hSep_BH
    · exact hSep_BV
    · exact hSep_NA
    · exact hSep_ND
    · exact hSep_empty_r _
    · exact hSep_NH
    · exact hSep_NV
    · exact hSep_NA.symm
    · exact hSep_AD
    · exact hSep_AH
    · exact hSep_ND.symm
    · exact hSep_AD.symm
    · exact hSep_DV
    · exact (hSep_empty_r _).symm
    · exact (hSep_empty_r _).symm
    · exact hSep_BH.symm
    · exact hSep_NH.symm
    · exact hSep_AH.symm
    · exact hSep_BV.symm
    · exact hSep_NV.symm
    · exact hSep_DV.symm

private theorem champR8_Nlen :
    (champXList.filter
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec)).length = 308 := by
  have : ((champXList.filter
      (fun x => !vec8C7cClose x champHVec && !vec8C7cClose x champVVec)).length == 308) = true := by
    set_option maxRecDepth 4096 in exact rfl
  exact of_decide_eq_true this

/-- Exact cardinality weights of `champR8`: `(319, 308, 6, 6, 0, 1, 1)`. -/
private theorem champR8_weights :
    champR8.w .B = 319 ∧ champR8.w .N = 308 ∧ champR8.w .A = 6 ∧
    champR8.w .D = 6 ∧ champR8.w .O = 0 ∧ champR8.w .H = 1 ∧ champR8.w .V = 1 := by
  have hlt_all := (Bool.and_eq_true _ _).mp champ_lt7_ok
  have hltX : ∀ x ∈ champXList, vec8Lt7 x = true := List.all_eq_true.mp hlt_all.2
  have hlin := (Bool.and_eq_true _ _).mp champR8_linear_ok
  have hlin1 := (Bool.and_eq_true _ _).mp hlin.1
  have hlin2 := (Bool.and_eq_true _ _).mp hlin1.1
  have hlin3 := (Bool.and_eq_true _ _).mp hlin2.1
  have hcard_filter : ∀ p : Vec8N → Bool,
      ((champXList.filter p).map toFin8).toFinset.card = (champXList.filter p).length := by
    intro p
    have hnd : (champXList.filter p).Nodup := champXList_nodup.filter p
    have hinj : ∀ x ∈ champXList.filter p, ∀ y ∈ champXList.filter p,
        toFin8 x = toFin8 y → x = y := by
      intro x hx y hy heq
      exact toFin8_injOn (hltX x (List.mem_filter.mp hx).1) (hltX y (List.mem_filter.mp hy).1) heq
    rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map]
  have hHin : toFin8 champHVec ∈ champI0 := by
    have hcont : lift320List.contains champHVec = true :=
      ((Bool.and_eq_true _ _).mp hlin3.1).2
    simp only [champI0, List.mem_toFinset, List.mem_map]
    exact ⟨champHVec, List.contains_iff_mem.mp hcont, rfl⟩
  have hB : champR8.w .B = 319 := by
    change (champI0.erase (toFin8 champHVec)).card = 319
    rw [Finset.card_erase_of_mem hHin, champI0_spec.1]
  have hA : champR8.w .A = 6 := by
    change ((champXList.filter (fun x => vec8C7cClose x champVVec)).map toFin8).toFinset.card = 6
    rw [hcard_filter]; exact of_decide_eq_true hlin1.2
  have hD : champR8.w .D = 6 := by
    change ((champXList.filter (fun x => vec8C7cClose x champHVec)).map toFin8).toFinset.card = 6
    rw [hcard_filter]; exact of_decide_eq_true hlin.2
  have hN : champR8.w .N = 308 := by
    change ((champXList.filter _).map toFin8).toFinset.card = 308
    rw [hcard_filter, champR8_Nlen]
  exact ⟨hB, hN, hA, hD, rfl, rfl, rfl⟩

/-- Pure-kernel BPZTables substitution chain `S2a^6 -> S3b -> K4a` on `champR8` (`d = 6144`). -/
private def s2aStep {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d)) :
    Realisation Letter Letter.sep (strongPowPi C7ᶜ (d + d)) :=
  (Realisation.multiSubst (fun _ : Fin 2 => d) (fun _ => R) BPZTables.S2a).mapIso
    (strongPowPiEq20 C7ᶜ (by simp; omega))

private theorem s2aStep_w {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d)) (a : Letter) :
    (s2aStep R).w a = (BPZTables.T2aList a |>.map (fun x => R.w (x 0) * R.w (x 1))).sum := by
  simp only [s2aStep, Realisation.w_mapIso, BPZTables.S2a, w_multiSubst_ofLists,
    Fin.prod_univ_two]

private def s3bStep {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d)) :
    Realisation Letter Letter.sep (strongPowPi C7ᶜ (d + d + d)) :=
  (Realisation.multiSubst (fun _ : Fin 3 => d) (fun _ => R) BPZTables.S3b).mapIso
    (strongPowPiEq20 C7ᶜ (by simp; omega))

private theorem s3bStep_w {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d)) (a : Letter) :
    (s3bStep R).w a =
      (BPZTables.T3bList a |>.map (fun x => R.w (x 0) * R.w (x 1) * R.w (x 2))).sum := by
  simp only [s3bStep, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists,
    Fin.prod_univ_three]

private def s2aW (w : Letter → ℕ) (a : Letter) : ℕ :=
  (BPZTables.T2aList a |>.map (fun x => w (x 0) * w (x 1))).sum

private def s3bW (w : Letter → ℕ) (a : Letter) : ℕ :=
  (BPZTables.T3bList a |>.map (fun x => w (x 0) * w (x 1) * w (x 2))).sum

private def k4aW (w : Letter → ℕ) : ℕ :=
  (BPZTables.C4aList.map (fun x => w (x 0) * w (x 1) * w (x 2) * w (x 3))).sum

private def champW0 : Letter → ℕ
  | .B => 319 | .N => 308 | .A => 6 | .D => 6 | .O => 0 | .H => 1 | .V => 1

private theorem champR8_w_eq : ∀ a : Letter, champR8.w a = champW0 a := by
  rcases champR8_weights with ⟨hB, hN, hA, hD, hO, hH, hV⟩
  intro a
  cases a
  · exact hB
  · exact hN
  · exact hA
  · exact hD
  · exact hO
  · exact hH
  · exact hV

private theorem s2aStep_w_of_eq {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d))
    (w : Letter → ℕ) (hw : ∀ a, R.w a = w a) : ∀ a, (s2aStep R).w a = s2aW w a := by
  intro a; rw [s2aStep_w, s2aW]; simp only [hw]

private theorem s3bStep_w_of_eq {d : ℕ} (R : Realisation Letter Letter.sep (strongPowPi C7ᶜ d))
    (w : Letter → ℕ) (hw : ∀ a, R.w a = w a) : ∀ a, (s3bStep R).w a = s3bW w a := by
  intro a; rw [s3bStep_w, s3bW]; simp only [hw]

private def champR16 := s2aStep champR8
private def champR32 := s2aStep champR16
private def champR64 := s2aStep champR32
private def champR128 := s2aStep champR64
private def champR256 := s2aStep champR128
private def champR512 := s2aStep champR256
private def champR1536 := s3bStep champR512

private theorem champR1536_w_eq :
    ∀ a : Letter, champR1536.w a = s3bW (s2aW (s2aW (s2aW (s2aW (s2aW (s2aW champW0)))))) a :=
  s3bStep_w_of_eq _ _
    (s2aStep_w_of_eq _ _
      (s2aStep_w_of_eq _ _
        (s2aStep_w_of_eq _ _
          (s2aStep_w_of_eq _ _
            (s2aStep_w_of_eq _ _
              (s2aStep_w_of_eq _ _ champR8_w_eq))))))

private def champCard6144 : ℕ :=
  k4aW (s3bW (s2aW (s2aW (s2aW (s2aW (s2aW (s2aW champW0)))))))

private theorem champCard6144_le_indepNum :
    champCard6144 ≤ (strongPowPi C7ᶜ 6144).indepNum := by
  have h := le_indepNum_multiCode_ofList (G := C7ᶜ)
    (fun _ : Fin 4 => (1536 : ℕ)) (fun _ => champR1536) BPZTables.C4aList BPZTables.C4a_ok
  have hsum : (∑ _i : Fin 4, (1536 : ℕ)) = 6144 := by decide
  rw [hsum] at h
  have heq : (BPZTables.C4aList.map (fun x => ∏ i : Fin 4, champR1536.w (x i))).sum =
      champCard6144 := by
    simp only [champCard6144, k4aW, Fin.prod_univ_four, champR1536_w_eq]
  rwa [heq] at h

set_option exponentiation.threshold 8192 in
/-- **STAGE 20 CYCLE 2 MASSIVE WORLD RECORD (`Θ(C₇ᶜ) ≥ 2.056599295491104`):**
Pure-kernel Lean 4 lower bound on the Shannon capacity of the complement `C₇ᶜ`, improving
`ComplementLower.lean` (`2.036699207167477`) by **`+0.019900088`** and `Stage20C1.lean`
(`2.044638199159922`) by **`+0.011961096`**, closing **`27.18%`** of the pre-Stage-20 gap! -/
theorem thmC2_c7c_world_record_2056599295 :
    (2056599295491104 : ℝ) / 10 ^ 15 ≤ shannonCapacity C7ᶜ := by
  have h := le_shannonCapacity_of_nat_pow_pi (G := C7ᶜ) (d := 6144) (N := champCard6144)
    (num := 2056599295491104) (den := 10 ^ 15)
    (by decide) (by decide) champCard6144_le_indepNum (nat_pow_le_of_ble rfl)
  simpa only [Nat.cast_pow, Nat.cast_ofNat] using h

/-- Explicit strict improvement over BOTH `ComplementLower.lean` and Cycle 1 (`Stage20C1.lean`). -/
theorem thmC2_c7c_strictly_beats_cycle1_and_complementLower :
    (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) <
      (2056599295491104 : ℝ) / 10 ^ 15 ∧
    (2044638199159922 : ℝ) / 10 ^ 15 < (2056599295491104 : ℝ) / 10 ^ 15 ∧
    (2056599295491104 : ℝ) / 10 ^ 15 ≤ shannonCapacity C7ᶜ :=
  ⟨by norm_num [c7_compl_lower_num, c7_compl_lower_den],
   by norm_num,
   thmC2_c7c_world_record_2056599295⟩

/-- Wedge C Cycle 2 236-vertex independent set in `C₅ ⊠ C₇⁴` (`counts = [49,46,46,46,49]`). -/
private def wC5C7_4List : List (ℕ × Vec4N) := [
  (0, (3, 2, 3, 3)), (0, (5, 0, 0, 3)), (4, (1, 2, 2, 0)), (4, (5, 4, 4, 0)), (3, (3, 6, 0, 6)), (0, (5, 1, 4, 3)),
  (0, (1, 3, 1, 5)), (0, (4, 6, 2, 0)), (2, (3, 1, 3, 6)), (0, (5, 5, 4, 5)), (3, (4, 6, 4, 6)), (3, (6, 1, 1, 4)),
  (0, (3, 2, 5, 3)), (3, (0, 6, 5, 6)), (4, (4, 4, 4, 2)), (3, (5, 5, 2, 4)), (1, (3, 1, 2, 1)), (0, (4, 1, 2, 5)),
  (3, (2, 6, 0, 4)), (2, (5, 4, 2, 6)), (0, (2, 3, 6, 5)), (1, (6, 4, 6, 3)), (4, (4, 4, 6, 2)), (0, (5, 5, 0, 0)),
  (1, (0, 4, 5, 1)), (4, (3, 3, 3, 0)), (0, (2, 5, 4, 0)), (1, (6, 0, 6, 5)), (1, (2, 0, 1, 4)), (0, (2, 5, 1, 0)),
  (0, (1, 0, 4, 0)), (1, (0, 6, 0, 3)), (1, (2, 3, 0, 1)), (1, (0, 1, 4, 3)), (4, (5, 1, 6, 0)), (0, (6, 3, 0, 5)),
  (4, (6, 2, 2, 0)), (4, (0, 4, 5, 0)), (3, (3, 4, 4, 4)), (4, (6, 5, 3, 2)), (4, (1, 5, 3, 2)), (2, (2, 2, 5, 4)),
  (1, (4, 6, 3, 3)), (0, (0, 5, 1, 0)), (0, (2, 2, 1, 3)), (3, (1, 6, 5, 4)), (0, (5, 6, 2, 5)), (4, (2, 3, 5, 0)),
  (0, (3, 3, 4, 5)), (0, (0, 4, 3, 5)), (2, (4, 0, 0, 2)), (2, (0, 4, 5, 6)), (3, (3, 2, 3, 2)), (4, (3, 1, 5, 0)),
  (1, (1, 1, 6, 1)), (1, (5, 3, 2, 3)), (3, (4, 6, 6, 4)), (3, (4, 2, 2, 4)), (1, (4, 4, 4, 3)), (0, (5, 3, 5, 5)),
  (4, (1, 3, 0, 0)), (2, (6, 2, 4, 6)), (4, (3, 3, 1, 0)), (0, (6, 2, 6, 3)), (0, (6, 1, 1, 5)), (1, (5, 2, 1, 1)),
  (3, (2, 2, 1, 2)), (3, (6, 0, 0, 2)), (2, (2, 2, 6, 6)), (0, (5, 4, 2, 5)), (1, (4, 0, 0, 0)), (2, (6, 4, 0, 6)),
  (2, (6, 6, 1, 6)), (4, (2, 1, 5, 5)), (4, (5, 1, 2, 2)), (0, (0, 5, 5, 5)), (3, (3, 4, 2, 4)), (2, (6, 5, 3, 1)),
  (3, (2, 0, 2, 2)), (4, (5, 4, 2, 0)), (1, (2, 0, 3, 3)), (4, (1, 6, 0, 2)), (1, (2, 4, 0, 3)), (2, (3, 5, 1, 1)),
  (3, (5, 1, 4, 2)), (0, (1, 3, 3, 3)), (3, (4, 0, 2, 4)), (1, (1, 0, 6, 5)), (3, (3, 6, 4, 4)), (1, (5, 6, 5, 3)),
  (3, (6, 6, 6, 4)), (2, (4, 2, 5, 6)), (2, (5, 2, 6, 4)), (2, (5, 4, 6, 1)), (1, (6, 0, 0, 1)), (4, (0, 1, 4, 2)),
  (4, (5, 1, 6, 5)), (3, (4, 6, 2, 6)), (4, (3, 1, 3, 0)), (2, (0, 2, 6, 4)), (2, (4, 4, 6, 6)), (2, (2, 4, 5, 6)),
  (4, (5, 5, 1, 2)), (2, (1, 1, 4, 1)), (3, (1, 6, 0, 6)), (4, (0, 4, 1, 2)), (4, (0, 1, 6, 0)), (4, (0, 6, 5, 2)),
  (4, (6, 3, 4, 2)), (2, (3, 4, 1, 6)), (2, (1, 3, 2, 6)), (2, (3, 3, 3, 6)), (4, (2, 4, 0, 2)), (2, (1, 4, 0, 6)),
  (0, (3, 3, 2, 5)), (2, (5, 4, 1, 1)), (0, (0, 6, 2, 5)), (0, (1, 5, 0, 5)), (4, (1, 1, 1, 5)), (3, (1, 4, 1, 4)),
  (2, (5, 2, 0, 6)), (2, (3, 2, 1, 6)), (1, (1, 0, 2, 1)), (3, (1, 1, 6, 2)), (1, (4, 2, 4, 1)), (4, (5, 3, 2, 2)),
  (1, (6, 1, 4, 1)), (4, (5, 6, 5, 2)), (2, (5, 6, 5, 1)), (0, (6, 2, 3, 5)), (2, (0, 1, 1, 6)), (1, (0, 2, 1, 1)),
  (3, (6, 4, 0, 4)), (3, (0, 6, 1, 4)), (1, (6, 3, 3, 1)), (3, (0, 5, 3, 4)), (4, (4, 1, 1, 0)), (2, (1, 6, 0, 1)),
  (1, (5, 1, 2, 3)), (4, (6, 3, 0, 0)), (0, (1, 2, 3, 5)), (3, (1, 3, 5, 2)), (3, (2, 5, 3, 6)), (2, (1, 5, 2, 1)),
  (3, (5, 4, 5, 4)), (2, (3, 2, 0, 4)), (0, (6, 5, 0, 5)), (4, (6, 4, 6, 2)), (0, (4, 6, 4, 0)), (3, (4, 2, 0, 2)),
  (2, (0, 5, 3, 6)), (1, (4, 4, 4, 1)), (2, (3, 0, 5, 1)), (4, (4, 1, 4, 5)), (1, (0, 0, 2, 3)), (4, (3, 1, 0, 5)),
  (1, (3, 3, 2, 1)), (2, (4, 2, 4, 4)), (4, (4, 3, 6, 0)), (0, (4, 3, 0, 5)), (2, (2, 5, 4, 1)), (1, (4, 4, 6, 3)),
  (0, (0, 3, 5, 5)), (2, (5, 2, 2, 6)), (4, (0, 1, 6, 5)), (0, (1, 1, 6, 3)), (1, (4, 0, 0, 5)), (1, (2, 0, 1, 6)),
  (3, (6, 2, 6, 2)), (0, (1, 6, 6, 0)), (0, (2, 5, 5, 5)), (3, (0, 0, 3, 4)), (2, (0, 2, 6, 6)), (4, (0, 2, 4, 0)),
  (0, (6, 6, 5, 0)), (4, (4, 6, 3, 2)), (3, (6, 2, 4, 4)), (4, (1, 0, 2, 0)), (0, (2, 0, 3, 5)), (2, (0, 4, 0, 1)),
  (2, (1, 2, 1, 4)), (0, (0, 2, 1, 3)), (3, (2, 4, 6, 4)), (2, (4, 6, 3, 1)), (2, (1, 0, 3, 6)), (1, (5, 5, 1, 3)),
  (1, (2, 5, 5, 3)), (1, (6, 2, 6, 1)), (2, (3, 5, 6, 1)), (2, (0, 6, 5, 1)), (3, (0, 4, 5, 4)), (3, (2, 1, 3, 4)),
  (1, (0, 4, 1, 3)), (4, (5, 2, 4, 0)), (2, (5, 4, 4, 6)), (1, (1, 5, 3, 3)), (1, (6, 3, 4, 3)), (3, (2, 6, 2, 4)),
  (3, (1, 3, 3, 2)), (4, (6, 0, 1, 0)), (1, (2, 3, 5, 1)), (4, (2, 0, 4, 2)), (4, (0, 0, 2, 2)), (3, (5, 6, 4, 4)),
  (4, (3, 0, 6, 2)), (4, (3, 4, 2, 2)), (0, (4, 5, 6, 5)), (3, (5, 6, 6, 6)), (4, (2, 5, 5, 2)), (1, (6, 5, 3, 3)),
  (4, (2, 1, 0, 0)), (1, (0, 6, 5, 3)), (0, (3, 5, 1, 5)), (1, (4, 2, 6, 1)), (1, (3, 4, 2, 3)), (1, (5, 0, 4, 5)),
  (3, (4, 4, 0, 4)), (3, (2, 6, 5, 6)), (0, (3, 6, 1, 2)), (0, (6, 6, 3, 0)), (2, (1, 2, 4, 6)), (2, (1, 3, 3, 4)),
  (3, (6, 3, 2, 4)), (0, (0, 0, 4, 5)), (4, (0, 4, 3, 0)), (3, (0, 2, 1, 2)), (0, (1, 3, 5, 3)), (0, (4, 2, 0, 3)),
  (1, (3, 0, 5, 5)), (1, (1, 3, 3, 1)), (1, (3, 0, 5, 3)), (0, (3, 5, 6, 0)), (3, (3, 2, 5, 2)), (0, (2, 5, 3, 5)),
  (2, (6, 0, 2, 1)), (3, (6, 0, 3, 6))
]

private def crossNoClose {α : Type*} (cl : α → α → Bool) (xs ys : List α) : Bool :=
  xs.all (fun x => ys.all (fun y => !cl x y))

private theorem crossNoClose_sound {α : Type*} {cl : α → α → Bool} {xs ys : List α}
    (h : crossNoClose cl xs ys = true) :
    ∀ x ∈ xs, ∀ y ∈ ys, cl x y = false := by
  intro x hx y hy
  exact (Bool.not_eq_true' _).mp (List.all_eq_true.mp (List.all_eq_true.mp h x hx) y hy)

private def wC5C7_4Slice (c : ℕ) : List Vec4N :=
  (wC5C7_4List.filter (fun p => p.1 == c)).map Prod.snd

set_option maxRecDepth 4096 in
set_option maxHeartbeats 800000 in
private theorem wC5C7_4_slices_ok :
    ((wC5C7_4Slice 0).length == 49 && (wC5C7_4Slice 1).length == 46 &&
     (wC5C7_4Slice 2).length == 46 && (wC5C7_4Slice 3).length == 46 &&
     (wC5C7_4Slice 4).length == 49 &&
     decide (wC5C7_4Slice 0).Nodup && decide (wC5C7_4Slice 1).Nodup &&
     decide (wC5C7_4Slice 2).Nodup && decide (wC5C7_4Slice 3).Nodup &&
     decide (wC5C7_4Slice 4).Nodup &&
     wC5C7_4List.all c5Vec4Lt &&
     pairwiseNoClose vec4C7Close (wC5C7_4Slice 0) &&
     pairwiseNoClose vec4C7Close (wC5C7_4Slice 1) &&
     pairwiseNoClose vec4C7Close (wC5C7_4Slice 2) &&
     pairwiseNoClose vec4C7Close (wC5C7_4Slice 3) &&
     pairwiseNoClose vec4C7Close (wC5C7_4Slice 4) &&
     crossNoClose vec4C7Close (wC5C7_4Slice 0) (wC5C7_4Slice 1) &&
     crossNoClose vec4C7Close (wC5C7_4Slice 1) (wC5C7_4Slice 2) &&
     crossNoClose vec4C7Close (wC5C7_4Slice 2) (wC5C7_4Slice 3) &&
     crossNoClose vec4C7Close (wC5C7_4Slice 3) (wC5C7_4Slice 4) &&
     crossNoClose vec4C7Close (wC5C7_4Slice 4) (wC5C7_4Slice 0)) = true := rfl

/-- **Theorem C2.3 (New Record):** `236 ≤ α(C₅ ⊠ C₇⁴)` (`+1` over Cycle 1, `+5` over `7·33=231`). -/
theorem thmC2_alpha_c5_c7_pow4_ge_236 : 236 ≤ (C5 ⊠ strongPowPi C7 4).indepNum := by
  have h := wC5C7_4_slices_ok
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
  rcases h with ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hl0, hl1⟩, hl2⟩, hl3⟩, hl4⟩, hn0⟩, hn1⟩, hn2⟩, hn3⟩, hn4⟩,
    hlt_all⟩, hp0⟩, hp1⟩, hp2⟩, hp3⟩, hp4⟩, hc01⟩, hc12⟩, hc23⟩, hc34⟩, hc40⟩
  have hlt : ∀ p ∈ wC5C7_4List, c5Vec4Lt p = true := List.all_eq_true.mp hlt_all
  have hlt_sl : ∀ c u, u ∈ wC5C7_4Slice c → vec4Lt7 u = true := by
    intro c u hu
    simp only [wC5C7_4Slice, List.mem_map, List.mem_filter, beq_iff_eq] at hu
    rcases hu with ⟨p, ⟨hp, _⟩, rfl⟩
    exact ((Bool.and_eq_true _ _).mp (hlt p hp)).2
  have hsym : ∀ u v, vec4C7Close u v = vec4C7Close v u := by
    intro u v; simp only [vec4C7Close]
    rw [c7CloseNat_symm_all u.1, c7CloseNat_symm_all u.2.1,
      c7CloseNat_symm_all u.2.2.1, c7CloseNat_symm_all u.2.2.2]
  let mkSl : ℕ → Finset (ZMod 5 × (Fin 4 → ZMod 7)) := fun c =>
    ((wC5C7_4Slice c).map fun u => ((c : ZMod 5), toFin4 u)).toFinset
  have hcard_sl : ∀ c, (wC5C7_4Slice c).Nodup → (mkSl c).card = (wC5C7_4Slice c).length := by
    intro c hnd
    have hinj : ∀ u ∈ wC5C7_4Slice c, ∀ v ∈ wC5C7_4Slice c,
        ((c : ZMod 5), toFin4 u) = ((c : ZMod 5), toFin4 v) → u = v :=
      fun u hu v hv heq => toFin4_injOn (hlt_sl c u hu) (hlt_sl c v hv) (congrArg Prod.snd heq)
    rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map]
  let S : Finset (ZMod 5 × (Fin 4 → ZMod 7)) :=
    mkSl 0 ∪ mkSl 1 ∪ mkSl 2 ∪ mkSl 3 ∪ mkSl 4
  have hdisj_sl : ∀ c₁ c₂, c₁ < 5 → c₂ < 5 → c₁ ≠ c₂ → Disjoint (mkSl c₁) (mkSl c₂) := by
    intro c₁ c₂ h1 h2 hne
    rw [Finset.disjoint_left]
    intro x hx1 hx2
    simp only [mkSl, List.mem_toFinset, List.mem_map] at hx1 hx2
    rcases hx1 with ⟨u, _, rfl⟩; rcases hx2 with ⟨v, _, heq⟩
    exact hne (zmod5_nat_inj h1 h2 (congrArg Prod.fst heq).symm)
  have hcard : S.card = 236 := by
    have hd01 := hdisj_sl 0 1 (by decide) (by decide) (by decide)
    have hd02 := hdisj_sl 0 2 (by decide) (by decide) (by decide)
    have hd03 := hdisj_sl 0 3 (by decide) (by decide) (by decide)
    have hd04 := hdisj_sl 0 4 (by decide) (by decide) (by decide)
    have hd12 := hdisj_sl 1 2 (by decide) (by decide) (by decide)
    have hd13 := hdisj_sl 1 3 (by decide) (by decide) (by decide)
    have hd14 := hdisj_sl 1 4 (by decide) (by decide) (by decide)
    have hd23 := hdisj_sl 2 3 (by decide) (by decide) (by decide)
    have hd24 := hdisj_sl 2 4 (by decide) (by decide) (by decide)
    have hd34 := hdisj_sl 3 4 (by decide) (by decide) (by decide)
    simp only [S]
    rw [Finset.card_union_of_disjoint (by simp [Finset.disjoint_union_left, hd04, hd14, hd24, hd34]),
        Finset.card_union_of_disjoint (by simp [Finset.disjoint_union_left, hd03, hd13, hd23]),
        Finset.card_union_of_disjoint (by simp [Finset.disjoint_union_left, hd02, hd12]),
        Finset.card_union_of_disjoint hd01,
        hcard_sl 0 hn0, hcard_sl 1 hn1, hcard_sl 2 hn2, hcard_sl 3 hn3, hcard_sl 4 hn4,
        hl0, hl1, hl2, hl3, hl4]
  have hno_close : ∀ c₁ c₂ : ℕ, c₁ < 5 → c₂ < 5 →
      ((c₁ : ZMod 5) = (c₂ : ZMod 5) ∨ C5.Adj (c₁ : ZMod 5) (c₂ : ZMod 5)) →
      ∀ u ∈ wC5C7_4Slice c₁, ∀ v ∈ wC5C7_4Slice c₂,
      (c₁ = c₂ → u ≠ v) → vec4C7Close u v = false := by
    intro c₁ c₂ h1 h2 hc5 u hu v hv hne
    interval_cases c₁ <;> interval_cases c₂
    · exact pairwiseNoClose_sound hsym hp0 u hu v hv (hne rfl)
    · exact crossNoClose_sound hc01 u hu v hv
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · rw [hsym]; exact crossNoClose_sound hc40 v hv u hu
    · rw [hsym]; exact crossNoClose_sound hc01 v hv u hu
    · exact pairwiseNoClose_sound hsym hp1 u hu v hv (hne rfl)
    · exact crossNoClose_sound hc12 u hu v hv
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · rw [hsym]; exact crossNoClose_sound hc12 v hv u hu
    · exact pairwiseNoClose_sound hsym hp2 u hu v hv (hne rfl)
    · exact crossNoClose_sound hc23 u hu v hv
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · rw [hsym]; exact crossNoClose_sound hc23 v hv u hu
    · exact pairwiseNoClose_sound hsym hp3 u hu v hv (hne rfl)
    · exact crossNoClose_sound hc34 u hu v hv
    · exact crossNoClose_sound hc40 u hu v hv
    · exfalso; revert hc5; decide
    · exfalso; revert hc5; decide
    · rw [hsym]; exact crossNoClose_sound hc34 v hv u hu
    · exact pairwiseNoClose_sound hsym hp4 u hu v hv (hne rfl)
  have hmem_S : ∀ x ∈ S, ∃ c < 5, ∃ u ∈ wC5C7_4Slice c, x = ((c : ZMod 5), toFin4 u) := by
    intro x hx
    simp only [S, Finset.mem_union, mkSl, List.mem_toFinset, List.mem_map] at hx
    rcases hx with ((((⟨u, hu, rfl⟩ | ⟨u, hu, rfl⟩) | ⟨u, hu, rfl⟩) | ⟨u, hu, rfl⟩) | ⟨u, hu, rfl⟩)
    · exact ⟨0, by decide, u, hu, rfl⟩
    · exact ⟨1, by decide, u, hu, rfl⟩
    · exact ⟨2, by decide, u, hu, rfl⟩
    · exact ⟨3, by decide, u, hu, rfl⟩
    · exact ⟨4, by decide, u, hu, rfl⟩
  have hind : (C5 ⊠ strongPowPi C7 4).IsIndepSet (S : Set (ZMod 5 × (Fin 4 → ZMod 7))) := by
    intro x hx y hy hne hadj
    rcases hmem_S x hx with ⟨c₁, hc₁, u, hu, rfl⟩
    rcases hmem_S y hy with ⟨c₂, hc₂, v, hv, rfl⟩
    have hclose := (eq_or_strongProd_adj (G := C5) (H := strongPowPi C7 4)
      (x := ((c₁ : ZMod 5), toFin4 u)) (y := ((c₂ : ZMod 5), toFin4 v))).mp (Or.inr hadj)
    have hcoord : ∀ i : Fin 4, toFin4 u i = toFin4 v i ∨ C7.Adj (toFin4 u i) (toFin4 v i) := by
      rcases hclose.2 with heq | ⟨_, hall⟩
      · exact fun i => Or.inl (congrFun heq i)
      · exact hall
    have hu' := hlt_sl c₁ u hu; have hv' := hlt_sl c₂ v hv
    simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
    have hcl : vec4C7Close u v = true := by
      simp only [vec4C7Close, Bool.and_eq_true]
      exact ⟨⟨⟨c7CloseNat_of_zmod _ _ hu'.1.1.1 hv'.1.1.1 (hcoord 0),
               c7CloseNat_of_zmod _ _ hu'.1.1.2 hv'.1.1.2 (hcoord 1)⟩,
              c7CloseNat_of_zmod _ _ hu'.1.2 hv'.1.2 (hcoord 2)⟩,
             c7CloseNat_of_zmod _ _ hu'.2 hv'.2 (hcoord 3)⟩
    have hfalse := hno_close c₁ c₂ hc₁ hc₂ hclose.1 u hu v hv (fun heq huv => hne (by rw [heq, huv]))
    exact absurd hcl (by rw [hfalse]; decide)
  have hle := hind.card_le_indepNum
  rwa [hcard] at hle

/-! ## Section 3: Wedge A Cycle 2 Formalizations (Lemma B3.2+, Ring Minrank P2, Stiffness P4) -/

/-- **Theorem A2.1 (Lemma B3.2+ — Symmetric-Relaxation Barrier for Case III):**
Let `R ⊆ ((Fin 4 → ZMod 7) → ℝ)` be convex, down-closed on nonnegative vectors (`0 ≤ y ≤ x ∈ R → y ∈ R`),
and invariant under `ℤ₇⁴` translations. If `R` contains a nonnegative point `x` with `∑ v, x v ≥ 112`,
then `R` contains the uniform Case-III point `u = (16 / 343) · 1`, whose total mass is `112` and
whose sum on every coordinate slice `{v | v ax = t}` is exactly `16`. -/
theorem thmA2_lemma_B32plus
    (R : Set ((Fin 4 → ZMod 7) → ℝ))
    (hconv : Convex ℝ R)
    (hdown : ∀ x ∈ R, ∀ y : (Fin 4 → ZMod 7) → ℝ, (∀ v, 0 ≤ y v) → (∀ v, y v ≤ x v) → y ∈ R)
    (htrans : ∀ x ∈ R, ∀ s : Fin 4 → ZMod 7, (fun v => x (v + s)) ∈ R)
    {x : (Fin 4 → ZMod 7) → ℝ} (hxR : x ∈ R)
    (hx112 : (112 : ℝ) ≤ ∑ v : Fin 4 → ZMod 7, x v) :
    (fun _ : Fin 4 → ZMod 7 => (16 : ℝ) / 343) ∈ R ∧
    (∑ _v : Fin 4 → ZMod 7, ((16 : ℝ) / 343)) = 112 ∧
    (∀ (ax : Fin 4) (t : ZMod 7),
      (∑ _v ∈ Finset.univ.filter (fun v : Fin 4 → ZMod 7 => v ax = t), ((16 : ℝ) / 343)) = 16) := by
  have hcard : Fintype.card (Fin 4 → ZMod 7) = 2401 := by
    simp [Fintype.card_pi, ZMod.card]
  let avg : (Fin 4 → ZMod 7) → ℝ :=
    ∑ s : Fin 4 → ZMod 7, ((1 : ℝ) / 2401) • (fun v => x (v + s))
  have havg_mem : avg ∈ R := by
    refine hconv.sum_mem (fun _ _ => by positivity) ?_ (fun s _ => htrans x hxR s)
    rw [Finset.sum_const, Finset.card_univ, hcard, nsmul_eq_mul]
    norm_num
  have havg_const : ∀ v : Fin 4 → ZMod 7, avg v = (∑ w : Fin 4 → ZMod 7, x w) / 2401 := by
    intro v
    simp only [avg, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, one_div]
    rw [← Finset.mul_sum, inv_mul_eq_div]
    congr 1
    exact Fintype.sum_equiv (Equiv.addLeft v) _ _ (fun s => rfl)
  have hu_mem : (fun _ : Fin 4 → ZMod 7 => (16 : ℝ) / 343) ∈ R := by
    refine hdown avg havg_mem _ (fun _ => by norm_num) (fun v => ?_)
    rw [havg_const v]
    linarith
  refine ⟨hu_mem, ?_, ?_⟩
  · rw [Finset.sum_const, Finset.card_univ, hcard, nsmul_eq_mul]
    norm_num
  · intro ax t
    have hslice_card :
        (Finset.univ.filter (fun v : Fin 4 → ZMod 7 => v ax = t)).card = 343 := by
      have htot : ∀ t' : ZMod 7,
          (Finset.univ.filter (fun v : Fin 4 → ZMod 7 => v ax = t')).card =
          (Finset.univ.filter (fun v : Fin 4 → ZMod 7 => v ax = t)).card := by
        intro t'
        refine Finset.card_bij (fun v _ => Function.update v ax t) ?_ ?_ ?_
        · intro v _; simp
        · intro u hu v hv heq
          simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hu hv
          ext i
          by_cases hi : i = ax
          · subst hi; rw [hu, hv]
          · have := congrFun heq i; simpa [Function.update_of_ne hi] using this
        · intro v hv
          simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv
          refine ⟨Function.update v ax t', by simp, ?_⟩
          ext i
          by_cases hi : i = ax
          · subst hi; simp [hv]
          · simp [Function.update_of_ne hi]
      have hsum : ∑ t' : ZMod 7, (Finset.univ.filter (fun v : Fin 4 → ZMod 7 => v ax = t')).card =
          Fintype.card (Fin 4 → ZMod 7) := by
        rw [← Finset.card_univ]
        exact (Finset.card_eq_sum_card_fiberwise (f := fun v : Fin 4 → ZMod 7 => v ax)
          (t := Finset.univ) (fun _ _ => Finset.mem_univ _)).symm
      simp_rw [htot] at hsum
      rw [Finset.sum_const, Finset.card_univ, ZMod.card, smul_eq_mul, hcard] at hsum
      omega
    rw [Finset.sum_const, hslice_card, nsmul_eq_mul]
    norm_num

/-- Unit-diagonal `G`-fitting matrix over a commutative ring `R`. -/
structure IsUnitFittingMatrix {V : Type*} {R : Type*} [CommRing R]
    (G : SimpleGraph V) (M : Matrix V V R) : Prop where
  diag_isUnit : ∀ i : V, IsUnit (M i i)
  nonadj_zero : ∀ i j : V, i ≠ j → ¬ G.Adj i j → M i j = 0

/-- **Theorem A2.2a (`P2` — Commutative Ring Unit-Diagonal Minrank Collapse):**
Over ANY nontrivial commutative ring `R`, if a unit-diagonal `G`-fitting matrix `M : Matrix V V R`
factors as `M = A * B` of inner dimension `r`, then reducing modulo ANY maximal ideal `m` yields
a field fitting matrix `M̄` over `K = R ⧸ m` of rank `≤ r`, so every field-minrank obstruction
transfers verbatim and `shannonCapacity G ≤ r`. -/
theorem thmA2_P2_ring_unit_fitting_transfer {V : Type*} [Fintype V]
    {R : Type*} [CommRing R] [Nontrivial R]
    {G : SimpleGraph V} {M : Matrix V V R} (hM : IsUnitFittingMatrix G M)
    {r : ℕ} {A : Matrix V (Fin r) R} {B : Matrix (Fin r) V R} (hfac : M = A * B) :
    ∃ (m : Ideal R) (_ : m.IsMaximal),
      letI : Field (R ⧸ m) := Ideal.Quotient.field m
      IsFittingMatrix G (M.map (Ideal.Quotient.mk m)) ∧
      (M.map (Ideal.Quotient.mk m)).rank ≤ r ∧
      shannonCapacity G ≤ (r : ℝ) := by
  obtain ⟨m, hm⟩ := Ideal.exists_maximal R
  letI : Ideal.IsMaximal m := hm
  letI : Field (R ⧸ m) := Ideal.Quotient.field m
  let φ : R →+* R ⧸ m := Ideal.Quotient.mk m
  have hfit : IsFittingMatrix G (M.map φ) := by
    refine ⟨fun i => ?_, fun i j hne hnadj => ?_⟩
    · simp only [Matrix.map_apply]
      exact (IsUnit.map φ (hM.diag_isUnit i)).ne_zero
    · simp only [Matrix.map_apply, hM.nonadj_zero i j hne hnadj, map_zero]
  have hmap_fac : M.map φ = A.map φ * B.map φ := by
    rw [hfac]
    ext i j
    simp [Matrix.mul_apply, map_sum, map_mul]
  have hrank : (M.map φ).rank ≤ r := by
    rw [hmap_fac]
    calc (A.map φ * B.map φ).rank
        ≤ (A.map φ).rank := Matrix.rank_mul_le_left _ _
      _ ≤ Fintype.card (Fin r) := Matrix.rank_le_card_width _
      _ = r := Fintype.card_fin r
  have hcap : shannonCapacity G ≤ (r : ℝ) :=
    (shannonCapacity_le_haemers_rank hfit).trans (by exact_mod_cast hrank)
  exact ⟨m, hm, hfit, hrank, hcap⟩

/-- **Theorem A2.2b (`P2` Corollary on `C₇`):** Every unit-diagonal `C₇`-fitting matrix over ANY
nontrivial commutative ring `R` has factorization rank `≥ 4` (strictly worse than `ϑ(C₇)`). -/
theorem thmA2_P2_ring_unit_fitting_c7_ge_four
    {R : Type*} [CommRing R] [Nontrivial R]
    {M : Matrix (Fin 7) (Fin 7) R}
    (hM : IsUnitFittingMatrix (SimpleGraph.cycleGraph 7) M)
    {r : ℕ} {A : Matrix (Fin 7) (Fin r) R} {B : Matrix (Fin r) (Fin 7) R}
    (hfac : M = A * B) :
    4 ≤ r := by
  obtain ⟨m, hm, hfit, hrank, _⟩ := thmA2_P2_ring_unit_fitting_transfer hM hfac
  letI : Ideal.IsMaximal m := hm
  letI : Field (R ⧸ m) := Ideal.Quotient.field m
  exact (haemers_minrank_c7_ge_four _ hfit).trans hrank

/-- **Theorem A2.2c (`P2` Unit-Diagonal Necessity Counterexample over `ℤ/6ℤ`):**
`diag(2, 3) : Matrix (Fin 2) (Fin 2) (ZMod 6)` has nonzero diagonal and zero off-diagonal entries,
yet factors as rank `1 < 2 = α(⊥)`! -/
theorem thmA2_P2_nonunit_z6_unsound :
    let M : Matrix (Fin 2) (Fin 2) (ZMod 6) := !![2, 0; 0, 3]
    let A : Matrix (Fin 2) (Fin 1) (ZMod 6) := !![2; 3]
    let B : Matrix (Fin 1) (Fin 2) (ZMod 6) := !![4, 3]
    IsFittingMatrix (⊥ : SimpleGraph (Fin 2)) M ∧ M = A * B ∧
      1 < (⊥ : SimpleGraph (Fin 2)).indepNum := by
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · intro i; fin_cases i <;> decide
  · intro i j hne _; fin_cases i <;> fin_cases j <;> first | exact absurd rfl hne | decide
  · ext i j; fin_cases i <;> fin_cases j <;> decide
  · have h2 : ((Finset.univ : Finset (Fin 2)).card) ≤ (⊥ : SimpleGraph (Fin 2)).indepNum :=
      SimpleGraph.IsIndepSet.card_le_indepNum (fun _ _ _ _ _ h => h)
    have hc : (Finset.univ : Finset (Fin 2)).card = 2 := by decide
    omega

/-- **Theorem A2.3 (`P4` Stiffness Ceiling):** Any complement lower bound `0 < c ≤ ϑ(C₇ᶜ)`
gives `7 / c ≥ ϑ(C₇)`, so `C₇ᶜ`-stiffness alone can never certify `Θ(C₇) < ϑ(C₇)`. -/
theorem thmA2_P4_stiffness_ceiling {c : ℝ} (hc_pos : 0 < c) (hc_le : c ≤ lovaszThetaC7Compl) :
    lovaszThetaC7 ≤ 7 / c := by
  rw [le_div_iff₀ hc_pos]
  calc lovaszThetaC7 * c ≤ lovaszThetaC7 * lovaszThetaC7Compl :=
        mul_le_mul_of_nonneg_left hc_le (by linarith [lovaszThetaC7_gt_three])
    _ = 7 := lovaszThetaC7_mul_compl

/-! ## Section 4: Wedge B & Wedge D Exact Finite Bounds & Wall 33D Closure -/

/-- Exact independence number `α(C₅) = 2`. -/
private theorem alpha_C5_eq_2 : C5.indepNum = 2 := by
  have hge : 2 ≤ C5.indepNum := by
    let S : Finset (ZMod 5) := {0, 2}
    have hS : C5.IsIndepSet (S : Set (ZMod 5)) := by
      intro x hx y hy hne hadj; revert x y hx hy hne hadj; decide
    exact (by decide : S.card = 2) ▸ hS.card_le_indepNum
  have hle : C5.indepNum ≤ 2 := by
    obtain ⟨I, hI, hcard⟩ := exists_max_indepSet20 C5
    rw [← hcard]
    -- Any 3 vertices in `ZMod 5` contain a `C5`-adjacent pair!
    by_contra hgt
    have h3 : 3 ≤ I.card := by omega
    obtain ⟨S, hSI, hS3⟩ := Finset.exists_subset_card_eq h3
    have hSind : C5.IsIndepSet (S : Set (ZMod 5)) := isIndepSet_subset hI hSI
    have hno3 : ∀ T : Finset (ZMod 5), T.card = 3 → ¬ C5.IsIndepSet (T : Set (ZMod 5)) := by
      intro T hT hTind
      have hbad : ∀ a b c : ZMod 5, a ≠ b → a ≠ c → b ≠ c →
          C5.Adj a b ∨ C5.Adj a c ∨ C5.Adj b c := by decide
      rw [Finset.card_eq_three] at hT
      rcases hT with ⟨a, b, c, hab, hac, hbc, rfl⟩
      rcases hbad a b c hab hac hbc with h | h | h
      · exact hTind (by simp) (by simp) hab h
      · exact hTind (by simp) (by simp) hac h
      · exact hTind (by simp) (by simp) hbc h
    exact hno3 S hS3 hSind
  omega

/-- Exact independence number `α(C₇ᶜ) = 2`. -/
private theorem alpha_C7c_eq_2 : C7ᶜ.indepNum = 2 := by
  have hge : 2 ≤ C7ᶜ.indepNum := by
    let S : Finset (ZMod 7) := {0, 1}
    have hS : C7ᶜ.IsIndepSet (S : Set (ZMod 7)) := by
      intro x hx y hy hne hadj; revert x y hx hy hne hadj; decide
    exact (by decide : S.card = 2) ▸ hS.card_le_indepNum
  have hle : C7ᶜ.indepNum ≤ 2 := by
    obtain ⟨I, hI, hcard⟩ := exists_max_indepSet20 C7ᶜ
    rw [← hcard]
    by_contra hgt
    obtain ⟨S, hSI, hS3⟩ := Finset.exists_subset_card_eq (by omega : 3 ≤ I.card)
    have hSind : C7ᶜ.IsIndepSet (S : Set (ZMod 7)) := isIndepSet_subset hI hSI
    rw [Finset.card_eq_three] at hS3
    rcases hS3 with ⟨a, b, c, hab, hac, hbc, rfl⟩
    have hbad : ∀ a b c : ZMod 7, a ≠ b → a ≠ c → b ≠ c →
        C7ᶜ.Adj a b ∨ C7ᶜ.Adj a c ∨ C7ᶜ.Adj b c := by decide
    rcases hbad a b c hab hac hbc with h | h | h
    · exact hSind (by simp) (by simp) hab h
    · exact hSind (by simp) (by simp) hac h
    · exact hSind (by simp) (by simp) hbc h
  omega

/-- **Theorem D2.3a (Exact):** `α(C₅ ⊠ C₇) = 7`. -/
theorem thmD2_3_alpha_c5_c7_eq_7 : (C5 ⊠ C7).indepNum = 7 := by
  have hle : (C5 ⊠ C7).indepNum ≤ 7 := by
    have h := thmD2_3_cyclic_2slab_c7 C5
    rw [alpha_C5_eq_2] at h; omega
  have hge : 7 ≤ (C5 ⊠ C7).indepNum := by
    let S : Finset (ZMod 5 × ZMod 7) :=
      {(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5)}
    have hS : (C5 ⊠ C7).IsIndepSet (S : Set (ZMod 5 × ZMod 7)) := by
      intro x hx y hy hne hadj; revert x y hx hy hne hadj; decide
    have hcard : S.card = 7 := by decide
    have hle := hS.card_le_indepNum
    rwa [hcard] at hle
  omega

/-- **Theorem D2.3b:** Cyclic 2-slab reduction certifies `α(C₅ ⊠ C₇²) ≤ 23 → α(C₅ ⊠ C₇³) ≤ 80`
(strictly beating `⌊√5 · ϑ(C₇)³⌋ = 81`). -/
theorem thmD2_3_c5_c7_pow3_le_80_of_pow2_le_23
    (h23 : (C5 ⊠ strongPowPi C7 2).indepNum ≤ 23) :
    (C5 ⊠ strongPowPi C7 3).indepNum ≤ 80 := by
  have hiso1 : strongPowPi C7 3 ≃g (strongPowPi C7 2 ⊠ C7) :=
    (strongPowPiAddEquiv20 C7 2 1).trans
      (strongProdCongrIso SimpleGraph.Iso.refl (strongPowPiOneEquiv20 C7))
  have hiso : (C5 ⊠ strongPowPi C7 3) ≃g ((C5 ⊠ strongPowPi C7 2) ⊠ C7) :=
    (strongProdCongrIso SimpleGraph.Iso.refl hiso1).trans
      (strongProdAssocIso C5 (strongPowPi C7 2) C7)
  rw [iso_indepNum_eq hiso]
  have h := thmD2_3_cyclic_2slab_c7 (C5 ⊠ strongPowPi C7 2)
  omega

/-- **Theorem B2.1a (Exact):** `α((C₇ᶜ)²) = 4`. -/
theorem thmB2_alpha_c7c_pow2_eq_4 : (strongPowPi C7ᶜ 2).indepNum = 4 := by
  have hiso : strongPowPi C7ᶜ 2 ≃g (C7ᶜ ⊠ C7ᶜ) :=
    (strongPowPiAddEquiv20 C7ᶜ 1 1).trans
      (strongProdCongrIso (strongPowPiOneEquiv20 C7ᶜ) (strongPowPiOneEquiv20 C7ᶜ))
  rw [iso_indepNum_eq hiso]
  have hle : (C7ᶜ ⊠ C7ᶜ).indepNum ≤ 4 := by
    have h := thmB2_cyclic_3slab_c7c C7ᶜ
    rw [alpha_C7c_eq_2] at h; omega
  have hge : 4 ≤ (C7ᶜ ⊠ C7ᶜ).indepNum := by
    let S : Finset (ZMod 7 × ZMod 7) := {(0, 0), (0, 1), (1, 0), (1, 1)}
    have hS : (C7ᶜ ⊠ C7ᶜ).IsIndepSet (S : Set (ZMod 7 × ZMod 7)) := by
      intro x hx y hy hne hadj; revert x y hx hy hne hadj; decide
    have hcard : S.card = 4 := by decide
    exact hcard ▸ hS.card_le_indepNum
  omega

/-- **Theorem B2.1b (Exact):** `α(C₅ ⊠ C₇ᶜ) = 4`. -/
theorem thmB2_alpha_c5_c7c_eq_4 : (C5 ⊠ C7ᶜ).indepNum = 4 := by
  have hle : (C5 ⊠ C7ᶜ).indepNum ≤ 4 := by
    have h := thmB2_cyclic_3slab_c7c C5
    rw [alpha_C5_eq_2] at h; omega
  have hge : 4 ≤ (C5 ⊠ C7ᶜ).indepNum := by
    let S : Finset (ZMod 5 × ZMod 7) := {(0, 0), (0, 1), (2, 0), (2, 1)}
    have hS : (C5 ⊠ C7ᶜ).IsIndepSet (S : Set (ZMod 5 × ZMod 7)) := by
      intro x hx y hy hne hadj; revert x y hx hy hne hadj; decide
    have hcard : S.card = 4 := by decide
    exact hcard ▸ hS.card_le_indepNum
  omega

/-- **Theorem B2.1c (Exact):** `α(C₅ ⊠ (C₇ᶜ)²) = 9`. -/
theorem thmB2_alpha_c5_c7c_pow2_eq_9 : (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)).indepNum = 9 := by
  have hiso : (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)) ≃g ((C5 ⊠ C7ᶜ) ⊠ C7ᶜ) :=
    strongProdAssocIso C5 C7ᶜ C7ᶜ
  have hle : (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)).indepNum ≤ 9 := by
    rw [iso_indepNum_eq hiso]
    have h := thmB2_cyclic_3slab_c7c (C5 ⊠ C7ᶜ)
    rw [thmB2_alpha_c5_c7c_eq_4] at h; omega
  have hge : 9 ≤ (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)).indepNum := by
    let L : List (ZMod 5 × (ZMod 7 × ZMod 7)) :=
      [(0, (0, 0)), (0, (2, 6)), (1, (1, 4)), (1, (6, 5)), (2, (0, 4)),
       (2, (5, 5)), (3, (4, 3)), (3, (6, 2)), (4, (3, 1))]
    let S : Finset (ZMod 5 × (ZMod 7 × ZMod 7)) := L.toFinset
    have hnd : L.Nodup := by decide
    have hcard : S.card = 9 := by rw [List.toFinset_card_of_nodup hnd]; rfl
    have hcheck : L.all (fun x => L.all (fun y =>
        decide (x = y ∨ ¬ (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)).Adj x y))) = true := by decide
    have hS : (C5 ⊠ (C7ᶜ ⊠ C7ᶜ)).IsIndepSet (S : Set _) := by
      intro x hx y hy hne hadj
      have hx' : x ∈ L := List.mem_toFinset.mp hx
      have hy' : y ∈ L := List.mem_toFinset.mp hy
      have hok := of_decide_eq_true (List.all_eq_true.mp (List.all_eq_true.mp hcheck x hx') y hy')
      rcases hok with heq | hna
      · exact hne heq
      · exact hna hadj
    exact hcard ▸ hS.card_le_indepNum
  omega

/-- Wedge B Cycle 2 17-vertex independent set in `(C₇ᶜ)⁴` (`+1` over product `4² = 16`). -/
private def wC7c4M17List : List Vec4N := [
  (0, 0, 0, 0), (0, 5, 5, 6), (1, 5, 3, 3), (2, 3, 1, 5), (3, 0, 4, 1), (3, 6, 4, 3),
  (3, 6, 5, 5), (4, 3, 4, 6), (4, 4, 1, 5), (4, 4, 4, 6), (4, 6, 2, 5), (5, 1, 4, 4),
  (5, 2, 6, 2), (5, 6, 5, 6), (6, 0, 2, 0), (6, 0, 3, 4), (6, 6, 5, 6)
]

private theorem wC7c4M17_ok :
    ((wC7c4M17List.length == 17) &&
    (decide wC7c4M17List.Nodup) &&
    wC7c4M17List.all vec4Lt7 &&
    pairwiseNoClose vec4C7cClose wC7c4M17List) = true := rfl

/-- **Theorem B2.2a (New Record):** `17 ≤ α((C₇ᶜ)⁴)`. -/
theorem thmB2_alpha_c7c_pow4_ge_17 : 17 ≤ (strongPowPi C7ᶜ 4).indepNum := by
  have h1 := (Bool.and_eq_true _ _).mp wC7c4M17_ok
  have h2 := (Bool.and_eq_true _ _).mp h1.1
  have h3 := (Bool.and_eq_true _ _).mp h2.1
  have hlen : wC7c4M17List.length = 17 := of_decide_eq_true h3.1
  have hnd : wC7c4M17List.Nodup := of_decide_eq_true h3.2
  have hlt : ∀ u ∈ wC7c4M17List, vec4Lt7 u = true := List.all_eq_true.mp h2.2
  have hsym : ∀ u v, vec4C7cClose u v = vec4C7cClose v u := by
    intro u v; simp only [vec4C7cClose]
    rw [c7cCloseNat_symm_all u.1, c7cCloseNat_symm_all u.2.1,
      c7cCloseNat_symm_all u.2.2.1, c7cCloseNat_symm_all u.2.2.2]
  have hpair := pairwiseNoClose_sound hsym h1.2
  have hinj : ∀ u ∈ wC7c4M17List, ∀ v ∈ wC7c4M17List, toFin4 u = toFin4 v → u = v :=
    fun u hu v hv heq => toFin4_injOn (hlt u hu) (hlt v hv) heq
  let S : Finset (Fin 4 → ZMod 7) := (wC7c4M17List.map toFin4).toFinset
  have hcard : S.card = 17 := by
    rw [List.toFinset_card_of_nodup (List.Nodup.map_on hinj hnd), List.length_map, hlen]
  have hind : (strongPowPi C7ᶜ 4).IsIndepSet (S : Set (Fin 4 → ZMod 7)) := by
    intro f hf g hg hne hadj
    simp only [S, Finset.mem_coe, List.mem_toFinset, List.mem_map] at hf hg
    rcases hf with ⟨u, hu, rfl⟩
    rcases hg with ⟨v, hv, rfl⟩
    have huv : u ≠ v := fun h => hne (by rw [h])
    have hu' := hlt u hu; have hv' := hlt v hv
    simp only [vec4Lt7, Bool.and_eq_true, decide_eq_true_eq] at hu' hv'
    have hcl : vec4C7cClose u v = true := by
      simp only [vec4C7cClose, Bool.and_eq_true]
      exact ⟨⟨⟨c7cCloseNat_of_zmod _ _ hu'.1.1.1 hv'.1.1.1 (hadj.2 0),
               c7cCloseNat_of_zmod _ _ hu'.1.1.2 hv'.1.1.2 (hadj.2 1)⟩,
              c7cCloseNat_of_zmod _ _ hu'.1.2 hv'.1.2 (hadj.2 2)⟩,
             c7cCloseNat_of_zmod _ _ hu'.2 hv'.2 (hadj.2 3)⟩
    exact absurd hcl (by rw [hpair u hu v hv huv]; decide)
  exact hcard ▸ hind.card_le_indepNum

/-- **Theorem B2.2b (Slicing Ceilings):** `α((C₇ᶜ)³) ≤ 8` implies `α((C₇ᶜ)⁴) ≤ 18` and
`α(C₅ ⊠ (C₇ᶜ)³) ≤ 20`. -/
theorem thmB2_c7c_slicing_ceilings (h8 : (strongPowPi C7ᶜ 3).indepNum ≤ 8) :
    (strongPowPi C7ᶜ 4).indepNum ≤ 18 ∧ (C5 ⊠ strongPowPi C7ᶜ 3).indepNum ≤ 20 := by
  constructor
  · have hiso : strongPowPi C7ᶜ 4 ≃g (strongPowPi C7ᶜ 3 ⊠ C7ᶜ) :=
      (strongPowPiAddEquiv20 C7ᶜ 3 1).trans
        (strongProdCongrIso SimpleGraph.Iso.refl (strongPowPiOneEquiv20 C7ᶜ))
    rw [iso_indepNum_eq hiso]
    have h := thmB2_cyclic_3slab_c7c (strongPowPi C7ᶜ 3)
    omega
  · have h := thmB2_cyclic_2slab_c5 (strongPowPi C7ᶜ 3)
    omega

/-- Dyck parse tree for a 1-nonterminal CFG `S → ε | ∑_{(a,b) ∈ P} a S b S`. -/
inductive DyckTree : Type
  | empty : DyckTree
  | branch (a b : ZMod 7) (inside after : DyckTree) : DyckTree
  deriving DecidableEq

/-- Yield (terminal word) of a `DyckTree`. -/
def DyckTree.yield : DyckTree → List (ZMod 7)
  | .empty => []
  | .branch a b t₁ t₂ => [a] ++ t₁.yield ++ [b] ++ t₂.yield

/-- Every bracket pair used in a `DyckTree` belongs to `P`. -/
def DyckTree.valid (P : List (ZMod 7 × ZMod 7)) : DyckTree → Prop
  | .empty => True
  | .branch a b t₁ t₂ => (a, b) ∈ P ∧ t₁.valid P ∧ t₂.valid P

/-- **Theorem D2.1a (Exact `d = 6` Dyck Ambiguity Witness on `C₇`):**
Over `P = [(1, 3), (5, 1), (6, 3)]`, the length-6 word `[5, 1, 5, 1, 3, 1]` admits TWO distinct
valid Dyck parse trees — witnessing the exact `d = 6` collapse of `d = 4` survivors (Wall 33D). -/
theorem thmD2_1_dyck_ambiguity_witness :
    let P : List (ZMod 7 × ZMod 7) := [(1, 3), (5, 1), (6, 3)]
    ∃ t₁ t₂ : DyckTree, t₁ ≠ t₂ ∧ t₁.valid P ∧ t₂.valid P ∧
      t₁.yield = [5, 1, 5, 1, 3, 1] ∧ t₂.yield = [5, 1, 5, 1, 3, 1] := by
  let t₁ : DyckTree :=
    .branch 5 1 .empty (.branch 5 1 (.branch 1 3 .empty .empty) .empty)
  let t₂ : DyckTree :=
    .branch 5 1 (.branch 1 3 (.branch 5 1 .empty .empty) .empty) .empty
  refine ⟨t₁, t₂, by decide, ?_, ?_, rfl, rfl⟩
  · simp [t₁, DyckTree.valid]
  · simp [t₂, DyckTree.valid]

/-- **Theorem D2.1b (Stack-Top-Conditioned PDA Collapse on `Q × Γ`, Wall 33D):**
Any stack-top-conditioned PDA over finite control states `Q` and stack alphabet `Γ` whose
push/stay/pop transition counts `A s s'` admit a positive sub-invariant vector `w : Q × Γ → ℝ`
(`∑_s w s * (push s s' + stay s s' + pop s s') ≤ lam * w s'`) has every empty-stack return count
from `s₀` bounded by `lam ^ d` — lifting `thmD1_5` verbatim to stack-top-conditioned PDAs! -/
theorem thmD2_1_stacktop_pda_collapse {Q Γ : Type*} [Fintype Q] [Fintype Γ] [DecidableEq Q] [DecidableEq Γ]
    (push stay pop : (Q × Γ) → (Q × Γ) → ℝ)
    (hpush : ∀ s t, 0 ≤ push s t) (hstay : ∀ s t, 0 ≤ stay s t) (hpop : ∀ s t, 0 ≤ pop s t)
    (w : Q × Γ → ℝ) (hw_pos : ∀ s, 0 < w s)
    (lam : ℝ) (hlam : 0 ≤ lam)
    (hsub : ∀ s', ∑ s : Q × Γ, w s * (push s s' + stay s s' + pop s s') ≤ lam * w s')
    (s₀ : Q × Γ)
    (vec : ℕ → List Γ → (Q × Γ) → ℝ)
    (h0 : ∀ γ s, vec 0 γ s = if γ = [] ∧ s = s₀ then 1 else 0)
    (hstep : ∀ d γ s',
      vec (d + 1) γ s' ≤
        (∑ s, vec d (s.2 :: γ) s * pop s s') +
        (∑ s, vec d γ s * stay s s') +
        (match γ with | [] => 0 | _ :: rest => ∑ s, vec d rest s * push s s')) :
    ∀ d : ℕ, vec d [] s₀ ≤ lam ^ d := by
  have hmain : ∀ d : ℕ, ∀ γ : List Γ, ∀ s' : Q × Γ,
      w s₀ * vec d γ s' ≤ lam ^ d * w s' := by
    intro d
    induction d with
    | zero =>
      intro γ s'
      rw [h0, pow_zero, one_mul]
      by_cases h : γ = [] ∧ s' = s₀
      · rcases h with ⟨rfl, rfl⟩; simp
      · simp only [h, ↓reduceIte, mul_zero]; exact (hw_pos s').le
    | succ d ih =>
      intro γ s'
      have hws0 : 0 ≤ w s₀ := (hw_pos s₀).le
      have h2 : ∑ s, (w s₀ * vec d (s.2 :: γ) s) * pop s s' ≤
          ∑ s, (lam ^ d * w s) * pop s s' :=
        Finset.sum_le_sum fun s _ => mul_le_mul_of_nonneg_right (ih _ s) (hpop s s')
      have h3 : ∑ s, (w s₀ * vec d γ s) * stay s s' ≤
          ∑ s, (lam ^ d * w s) * stay s s' :=
        Finset.sum_le_sum fun s _ => mul_le_mul_of_nonneg_right (ih _ s) (hstay s s')
      have hstep' : w s₀ * vec (d + 1) γ s' ≤
          (∑ s, (lam ^ d * w s) * pop s s') +
          (∑ s, (lam ^ d * w s) * stay s s') +
          (∑ s, (lam ^ d * w s) * push s s') := by
        cases γ with
        | nil =>
          have h1 : w s₀ * vec (d + 1) [] s' ≤
              (∑ s, (w s₀ * vec d (s.2 :: []) s) * pop s s') +
              (∑ s, (w s₀ * vec d [] s) * stay s s') + 0 := by
            have := mul_le_mul_of_nonneg_left (hstep d [] s') hws0
            simpa only [mul_add, Finset.mul_sum, mul_assoc, mul_zero] using this
          have h4 : (0 : ℝ) ≤ ∑ s, (lam ^ d * w s) * push s s' :=
            Finset.sum_nonneg fun s _ =>
              mul_nonneg (mul_nonneg (pow_nonneg hlam d) (hw_pos s).le) (hpush s s')
          linarith
        | cons g rest =>
          have h1 : w s₀ * vec (d + 1) (g :: rest) s' ≤
              (∑ s, (w s₀ * vec d (s.2 :: g :: rest) s) * pop s s') +
              (∑ s, (w s₀ * vec d (g :: rest) s) * stay s s') +
              (∑ s, (w s₀ * vec d rest s) * push s s') := by
            have := mul_le_mul_of_nonneg_left (hstep d (g :: rest) s') hws0
            simpa only [mul_add, Finset.mul_sum, mul_assoc] using this
          have h4 : ∑ s, (w s₀ * vec d rest s) * push s s' ≤
              ∑ s, (lam ^ d * w s) * push s s' :=
            Finset.sum_le_sum fun s _ => mul_le_mul_of_nonneg_right (ih rest s) (hpush s s')
          linarith
      calc w s₀ * vec (d + 1) γ s'
          ≤ (∑ s, (lam ^ d * w s) * pop s s') +
            (∑ s, (lam ^ d * w s) * stay s s') +
            (∑ s, (lam ^ d * w s) * push s s') := hstep'
        _ = lam ^ d * ∑ s, w s * (push s s' + stay s s' + pop s s') := by
            rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
            refine Finset.sum_congr rfl fun s _ => by ring
        _ ≤ lam ^ d * (lam * w s') :=
            mul_le_mul_of_nonneg_left (hsub s') (pow_nonneg hlam d)
        _ = lam ^ (d + 1) * w s' := by rw [pow_succ]; ring
  intro d
  have hd := hmain d [] s₀
  exact le_of_mul_le_mul_left (by simpa [mul_comm] using hd) (hw_pos s₀)

end Stage20C2
