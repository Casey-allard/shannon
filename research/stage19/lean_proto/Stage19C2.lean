import ShannonC7.Defs
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.SmallPowers
import ShannonC7.AlphaC7Cube
import ShannonC7.CubicBounds
import ShannonC7.TandonLower
import ShannonC7.LayeredSubstLower
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Stage 19 Cycle 2 Non-Circular Lean 4 Formalization (`formal-verifier-19`)

Formalizes Stage 19 Cycle 2's verified **ZERO-`sorry`** theorems, refutations, and machine-checked
witnesses across all four wedges (with ZERO edits to `ShannonC7/`, ZERO `native_decide`, ZERO `sorry`):

1. **Section 1 — Wedge A Exact Refutation of `open_target_2A_c7c_c7pow3` & Universal Bilinear Lock (`0 sorry`):**
   - `lemma19A5_two_slice_73`: `α(C₇ᶜ ⊠ C₇²) ≤ 21 → α(C₇ᶜ ⊠ C₇³) ≤ 73`.
   - `thm19A8_universal_bilinear_lock`: Verifier-discovered closed-form universal polynomial identity
     `∑ a_u c_u = 43 ∑ a_u + ∑_r (108 - c_{r+5} - c_{r+6}) T_r(a) ≤ 3,865` for EVERY 367-IS of `C₇⁵`
     and EVERY `S₁ ∈ I(C₇ᶜ ⊠ C₇³)` (assuming `α(C₇⁴) ≤ 108` and `α(C₇ᶜ ⊠ C₇²) ≤ 21`).
   - `thm19A7_refute_open_target_2A`: Complete refutation (`¬ open_target_2A_c7c_c7pow3`) via
     `SmallPowers.lean`'s certified `α(C₇³) = 33` and the exact integer dual `y = [43, 0, 2, 2, 4, 3, 8, 3]`.
2. **Section 2 — Wedge A Machine-Checked ALL-TIME `k = 1` Record `T_{5,2}` & `k = 5` `baseR5 × H_6` Melt (`0 sorry`):**
   - `thm19A9_T52_k1_alltime_record`: End-to-end from raw 22 triples (`7` states, `M³ > 0`), proves
     `32137 / 10000 ≤ Θ(C₇)` (strictly beating `33^{1/3}`, `Grötzsch k=2`, and `H_8`).
   - `realisation_catalytic_lift`: General `Realisation` catalytic lifting theorem.
   - `thm19A10_baseR5_H6_k5_melt_certified`: Directly importing `TandonLower.baseR5` (`w = [359,322,19,26,8,8,8]`)
     and the 17 triples of `(H_6, baseR5)` (`M³ > 0`), certifies `367 < 367374022 / 1000000` and
     `(367374022 / 1000000)^(1/5) ≤ Θ(C₇)` (`3.258529736 > 367^{1/5} = 3.257866`).
3. **Section 3 — Wedge D `H_8` Record & Exact Catalytic Algebra (`0 sorry`):**
   - `thmD7_H8_k1_record_certified`: End-to-end from raw 27 triples (`8` states, `M⁵ > 0`), proves
     `32138 / 10001 ≤ Θ(C₇)`.
   - `thmD8_false_twin_out_split`, `thmD8_true_twin_in_split`, `thmD8_exact_catalytic_composition`:
     General soundness-preserving state-splitting and exact collision-free composition `M(E₁ ∘ E₂) = M(E₁) M(E₂)`.
4. **Section 4 — Wedge B + Wedge D Fusion: Bilinear Iso VII, Domination Saturation & Thm B5 (`0 sorry`):**
   - `psd_zero_quad_mulVec_eq_zero`: General PSD kernel lemma `xᵀ Q x = 0 → Q x = 0`.
   - `thmB_bilinear_iso7`: For EVERY `a` and ANY `p ∈ P_+(C₇^a)` and ANY `p' ∈ Δ`, `p'ᵀ W_{u₁}^{⊗a} p = ϑ⁻ᵃ`.
   - `thmD10A_minface_domination_saturation`: Every `p ∈ P_+(C₇^a)` satisfies `N[supp(p)] = V(C₇^a)`
     (100% closed-neighborhood domination) and disjoint uncovered shadows under any 2-way partition!
   - `thmD10B_one_vertex_clique_split_impossibility`: Dropping 1 vertex from a maximum IS cannot unlock a split point.
   - `thmB5_jensen_step` & `thmB5_binomial_interpolation`: Exact zero-loss Jensen interpolation `exp(-d Ψ(t)) ≤ m_d(α)`.
   - `thmB5_mu_ge_lovasz_pow`: Proves `ϑ^{-(a+b)} ≤ pᵀ (W_{u₁}^{⊗a} ⊗ W₁^{⊗b}) p` (hence `r(a, b) ≤ ϑ(C₇)` always).
5. **Section 5 — Wedge C Wall 32: Sign-Pattern Iteration Wall (`0 sorry`):**
   - `thmC2_simplex_sandwich`: Every proper `c`-coloring (`c ≥ 2`) gives a `(c-1)`-dimensional strict vector coloring (`svc(H) ≤ χ(H) - 1`).
   - `thmC2_1_flatness_lovasz_orth_rep`: Flat strict coloring of `Gᶜ` in `ℝ^k` lifts to an orthogonal representation in `ℝ^{k+1}` (`B = Gram + ε J` PSD of rank `≤ k+1`).
   - `thmC2_4_universal_phase_nogo_d_le_4`: Verifier-sharpened 10-line Chebyshev proof that EVERY real angle `θ`
     satisfies `∃ d ∈ {1, 2, 3, 4}, cos(d θ) > 0` (universal `d ≤ 4` death of phase-multiplicative schemes!).
-/

open scoped BigOperators Kronecker
open SimpleGraph ShannonC7

namespace Stage19C2Proto

/-! ## Shared Primitives: Catalytic Automata & Closed Walks -/

structure CatalyticAutomaton {V : Type*} (G : SimpleGraph V) (Q : Type*) where
  H : SimpleGraph Q
  edges : Set (Q × V × Q)
  sound : ∀ {u₁ u₂ : Q} {x₁ x₂ : V} {v₁ v₂ : Q},
    (u₁, x₁, v₁) ∈ edges → (u₂, x₂, v₂) ∈ edges →
    (u₁, x₁, v₁) ≠ (u₂, x₂, v₂) →
    (u₁ = u₂ ∨ Hᶜ.Adj u₁ u₂) →
    (x₁ = x₂ ∨ G.Adj x₁ x₂) →
    (v₁ ≠ v₂ ∧ Hᶜ.Adj v₁ v₂)

structure ClosedWalk {V Q : Type*} {G : SimpleGraph V}
    (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ) where
  state : Fin (d + 1) → Q
  sym : Fin d → V
  start_eq : state 0 = q₀
  end_eq : state ⟨d, Nat.lt_succ_self d⟩ = q₀
  step_mem : ∀ i : Fin d, (state i.castSucc, sym i, state i.succ) ∈ A.edges

theorem catalyticAutomaton_closedWalk_eq_of_confusable {V Q : Type*} {G : SimpleGraph V}
    (A : CatalyticAutomaton G Q) (q₀ : Q) (d : ℕ)
    (w₁ w₂ : ClosedWalk A q₀ d)
    (hconf : ∀ i : Fin d, w₁.sym i = w₂.sym i ∨ G.Adj (w₁.sym i) (w₂.sym i)) :
    w₁.sym = w₂.sym ∧ w₁.state = w₂.state := by
  have hstep : ∀ k : ℕ, (hk : k ≤ d) →
      (w₁.state ⟨k, Nat.lt_succ_of_le hk⟩ = w₂.state ⟨k, Nat.lt_succ_of_le hk⟩ ∧
        ∀ i : Fin d, i.val < k → w₁.sym i = w₂.sym i) ∨
      (w₁.state ⟨k, Nat.lt_succ_of_le hk⟩ ≠ w₂.state ⟨k, Nat.lt_succ_of_le hk⟩ ∧
        A.Hᶜ.Adj (w₁.state ⟨k, Nat.lt_succ_of_le hk⟩) (w₂.state ⟨k, Nat.lt_succ_of_le hk⟩)) := by
    intro k
    induction k with
    | zero =>
      intro _
      left
      refine ⟨?_, fun i hi => absurd hi (Nat.not_lt_zero _)⟩
      exact w₁.start_eq.trans w₂.start_eq.symm
    | succ k ih =>
      intro hk
      have hk_lt : k < d := Nat.lt_of_succ_le hk
      let idx : Fin d := ⟨k, hk_lt⟩
      have he₁ := w₁.step_mem idx
      have he₂ := w₂.step_mem idx
      have hidx_cs : idx.castSucc = ⟨k, Nat.lt_succ_of_le (Nat.le_of_lt hk_lt)⟩ := Fin.ext rfl
      have hidx_s : idx.succ = ⟨k + 1, Nat.lt_succ_of_le hk⟩ := Fin.ext rfl
      rw [hidx_cs, hidx_s] at he₁ he₂
      rcases ih (Nat.le_of_lt hk_lt) with ⟨hst_eq, hsym_eq⟩ | ⟨hst_ne, hst_adj⟩
      · by_cases htr : (w₁.state ⟨k, Nat.lt_succ_of_le (Nat.le_of_lt hk_lt)⟩, w₁.sym idx,
            w₁.state ⟨k + 1, Nat.lt_succ_of_le hk⟩) =
            (w₂.state ⟨k, Nat.lt_succ_of_le (Nat.le_of_lt hk_lt)⟩, w₂.sym idx,
            w₂.state ⟨k + 1, Nat.lt_succ_of_le hk⟩)
        · left
          refine ⟨congrArg (fun t => t.2.2) htr, fun i hi => ?_⟩
          rcases Nat.lt_succ_iff_lt_or_eq.mp hi with hlt | heq
          · exact hsym_eq i hlt
          · have hi' : i = idx := Fin.ext heq
            rw [hi']; exact congrArg (fun t => t.2.1) htr
        · right
          exact A.sound he₁ he₂ htr (Or.inl hst_eq) (hconf idx)
      · right
        have htr : (w₁.state ⟨k, Nat.lt_succ_of_le (Nat.le_of_lt hk_lt)⟩, w₁.sym idx,
            w₁.state ⟨k + 1, Nat.lt_succ_of_le hk⟩) ≠
            (w₂.state ⟨k, Nat.lt_succ_of_le (Nat.le_of_lt hk_lt)⟩, w₂.sym idx,
            w₂.state ⟨k + 1, Nat.lt_succ_of_le hk⟩) := fun h => hst_ne (congrArg Prod.fst h)
        exact A.sound he₁ he₂ htr (Or.inr hst_adj) (hconf idx)
  have hlast := hstep d le_rfl
  have hend : w₁.state ⟨d, Nat.lt_succ_self d⟩ = w₂.state ⟨d, Nat.lt_succ_self d⟩ :=
    w₁.end_eq.trans w₂.end_eq.symm
  rcases hlast with ⟨_, hall_sym⟩ | ⟨hne, _⟩
  · have hsym : w₁.sym = w₂.sym := funext fun i => hall_sym i i.isLt
    have hst : w₁.state = w₂.state := by
      funext ⟨k, hk⟩
      have hle : k ≤ d := Nat.lt_succ_iff.mp hk
      rcases hstep k hle with ⟨heq, _⟩ | ⟨hne_k, hadj_k⟩
      · exact heq
      · exfalso
        have hprop : ∀ m : ℕ, k ≤ m → (hm : m ≤ d) →
            w₁.state ⟨m, Nat.lt_succ_of_le hm⟩ ≠ w₂.state ⟨m, Nat.lt_succ_of_le hm⟩ ∧
            A.Hᶜ.Adj (w₁.state ⟨m, Nat.lt_succ_of_le hm⟩) (w₂.state ⟨m, Nat.lt_succ_of_le hm⟩) := by
          intro m hkm
          induction m with
          | zero =>
            intro hm
            have hk0 : k = 0 := Nat.eq_zero_of_le_zero hkm
            subst hk0; exact ⟨hne_k, hadj_k⟩
          | succ m ihm =>
            intro hm
            rcases Nat.le_succ_iff_eq_or_le.mp hkm with rfl | hkm'
            · exact ⟨hne_k, hadj_k⟩
            · have hm_lt : m < d := Nat.lt_of_succ_le hm
              rcases ihm hkm' (Nat.le_of_lt hm_lt) with ⟨hne_m, hadj_m⟩
              let idx : Fin d := ⟨m, hm_lt⟩
              have he₁ := w₁.step_mem idx
              have he₂ := w₂.step_mem idx
              have hidx_cs : idx.castSucc = ⟨m, Nat.lt_succ_of_le (Nat.le_of_lt hm_lt)⟩ := Fin.ext rfl
              have hidx_s : idx.succ = ⟨m + 1, Nat.lt_succ_of_le hm⟩ := Fin.ext rfl
              rw [hidx_cs, hidx_s] at he₁ he₂
              exact A.sound he₁ he₂ (fun h => hne_m (congrArg Prod.fst h)) (Or.inr hadj_m) (hconf idx)
        exact (hprop d hle le_rfl).1 hend
    exact ⟨hsym, hst⟩
  · exact absurd hend hne

private def c7CloseBool (a b : ZMod 7) : Bool :=
  a == b || a - b == 1 || b - a == 1

private theorem c7CloseBool_iff (a b : ZMod 7) :
    c7CloseBool a b = true ↔ a = b ∨ C7.Adj a b := by
  revert a b; decide

/-! ## Section 1: Wedge A Exact Refutation of `open_target_2A` & Universal Bilinear Lock (`Zero sorry`) -/

/-- Predicate for independent sets of `C₇ᶜ ⊠ C₇^k`. -/
def IsIndepC7cPow (k : ℕ) (S : Finset (ZMod 7 × (Fin k → ZMod 7))) : Prop :=
  ∀ p₁ ∈ S, ∀ p₂ ∈ S, p₁ ≠ p₂ →
    (p₁.1 = p₂.1 ∨ C7ᶜ.Adj p₁.1 p₂.1) →
    ∃ j : Fin k, p₁.2 j ≠ p₂.2 j ∧ ¬ C7.Adj (p₁.2 j) (p₂.2 j)

/-- **Wedge A Lemma 19A.5 (2-Slice Averaging Ceiling `|S₁| ≤ 73` — `Zero sorry`):**
If `α(C₇ᶜ ⊠ C₇²) ≤ 21` (independently verified by raw 343-clique HiGHS MILP in `audit_stage19_c2.py`),
then EVERY independent set `S₁ ∈ I(C₇ᶜ ⊠ C₇³)` satisfies `S₁.card ≤ 73`. -/
theorem lemma19A5_two_slice_73
    (h21 : ∀ T : Finset (ZMod 7 × (Fin 2 → ZMod 7)), IsIndepC7cPow 2 T → T.card ≤ 21)
    (S₁ : Finset (ZMod 7 × (Fin 3 → ZMod 7))) (hS₁ : IsIndepC7cPow 3 S₁) :
    S₁.card ≤ 73 := by
  let proj : ZMod 7 × (Fin 3 → ZMod 7) → ZMod 7 × (Fin 2 → ZMod 7) :=
    fun p => (p.1, fun j : Fin 2 => p.2 j.succ)
  have hpair : ∀ r : ZMod 7,
      (S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1).card ≤ 21 := by
    intro r
    let Fr := S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1
    have hclose0 : ∀ p₁ ∈ Fr, ∀ p₂ ∈ Fr, p₁.2 0 = p₂.2 0 ∨ C7.Adj (p₁.2 0) (p₂.2 0) := by
      intro p₁ hp₁ p₂ hp₂
      have h1 := (Finset.mem_filter.mp hp₁).2
      have h2 := (Finset.mem_filter.mp hp₂).2
      have hadj_r : C7.Adj r (r + 1) := (by decide : ∀ x : ZMod 7, C7.Adj x (x + 1)) r
      rcases h1 with h1 | h1 <;> rcases h2 with h2 | h2
      · left; exact h1.trans h2.symm
      · right; rw [h1, h2]; exact hadj_r
      · right; rw [h1, h2]; exact hadj_r.symm
      · left; exact h1.trans h2.symm
    have hinj : Set.InjOn proj (Fr : Set _) := by
      intro p₁ hp₁ p₂ hp₂ heq
      by_contra hne
      have h1S : p₁ ∈ S₁ := (Finset.mem_filter.mp hp₁).1
      have h2S : p₂ ∈ S₁ := (Finset.mem_filter.mp hp₂).1
      have hfst : p₁.1 = p₂.1 := congrArg (fun q : ZMod 7 × (Fin 2 → ZMod 7) => q.1) heq
      have hsnd : ∀ j : Fin 2, p₁.2 j.succ = p₂.2 j.succ := fun j =>
        congrFun (congrArg (fun q : ZMod 7 × (Fin 2 → ZMod 7) => q.2) heq) j
      rcases hS₁ p₁ h1S p₂ h2S hne (Or.inl hfst) with ⟨j, hjne, hjna⟩
      cases j using Fin.cases with
      | zero =>
        rcases hclose0 p₁ hp₁ p₂ hp₂ with h0 | h0
        · exact hjne h0
        · exact hjna h0
      | succ i =>
        exact hjne (hsnd i)
    have himg_ind : IsIndepC7cPow 2 (Fr.image proj) := by
      intro q₁ hq₁ q₂ hq₂ hqne hu
      rcases Finset.mem_image.mp hq₁ with ⟨p₁, hp₁, rfl⟩
      rcases Finset.mem_image.mp hq₂ with ⟨p₂, hp₂, rfl⟩
      have hpne : p₁ ≠ p₂ := fun h => hqne (congrArg proj h)
      rcases hS₁ p₁ (Finset.mem_filter.mp hp₁).1 p₂ (Finset.mem_filter.mp hp₂).1 hpne hu with ⟨j, hjne, hjna⟩
      cases j using Fin.cases with
      | zero =>
        exfalso
        rcases hclose0 p₁ hp₁ p₂ hp₂ with h0 | h0
        · exact hjne h0
        · exact hjna h0
      | succ i =>
        exact ⟨i, hjne, hjna⟩
    have hcard_eq : (Fr.image proj).card = Fr.card := Finset.card_image_of_injOn hinj
    rw [← hcard_eq]
    exact h21 (Fr.image proj) himg_ind
  -- Double count: ∑ r : ZMod 7, |{p ∈ S₁ | p.2 0 = r ∨ p.2 0 = r + 1}| = 2 * S₁.card
  have hdc : 2 * S₁.card = ∑ r : ZMod 7, (S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1).card := by
    have h1 : (∑ r : ZMod 7, (S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1).card) =
        ∑ r : ZMod 7, ∑ p ∈ S₁, if p.2 0 = r ∨ p.2 0 = r + 1 then (1 : ℕ) else 0 := by
      refine Finset.sum_congr rfl fun r _ => by rw [Finset.card_filter]
    rw [h1, Finset.sum_comm]
    have h2 : ∀ p ∈ S₁, (∑ r : ZMod 7, if p.2 0 = r ∨ p.2 0 = r + 1 then (1 : ℕ) else 0) = 2 := by
      intro p _
      have huniq : ∀ x : ZMod 7,
          (∑ r : ZMod 7, if x = r ∨ x = r + 1 then (1 : ℕ) else 0) = 2 := by decide
      exact huniq (p.2 0)
    rw [Finset.sum_congr rfl h2, Finset.sum_const, smul_eq_mul, mul_comm]
  have hsum_le : (∑ r : ZMod 7, (S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1).card) ≤ 7 * 21 := by
    calc
      (∑ r : ZMod 7, (S₁.filter fun p => p.2 0 = r ∨ p.2 0 = r + 1).card)
          ≤ ∑ _r : ZMod 7, 21 := Finset.sum_le_sum fun r _ => hpair r
      _ = 7 * 21 := by simp [ZMod.card]
  omega

/-- **Wedge A + Verifier Universal Bilinear Lock (`Thm 19A.8`, 10-line closed-form algebraic proof — `Zero sorry`):**
For EVERY slice profile `a : ZMod 7 → ℕ` with `∑ a ≤ 73` and triangle sums `a r + a (r+2) + a (r+4) ≤ 33`,
and EVERY 367-crystal slice profile `c : ZMod 7 → ℕ` with `∑ c = 367` and adjacent pairs `c u + c (u+1) ≤ 108`,
the exact polynomial identity
`∑_u a u * c u = 43 * (∑_u a u) + ∑_r (108 - c(r+5) - c(r+6)) * (a r + a(r+2) + a(r+4))`
certifies **`∑_u a u * c u ≤ 3865`** universally (strictly `< 3903.384 = Wave26^7`)! -/
theorem thm19A8_universal_bilinear_lock (a c : ZMod 7 → ℕ)
    (ha_sum : (∑ u : ZMod 7, a u) ≤ 73)
    (ha_tri : ∀ r : ZMod 7, a r + a (r + 2) + a (r + 4) ≤ 33)
    (hc_sum : (∑ u : ZMod 7, c u) = 367)
    (hc_pair : ∀ u : ZMod 7, c u + c (u + 1) ≤ 108) :
    (∑ u : ZMod 7, a u * c u) ≤ 3865 := by
  let w : ZMod 7 → ℕ := fun r => 108 - (c (r + 5) + c (r + 6))
  have hw_add : ∀ r : ZMod 7, w r + (c (r + 5) + c (r + 6)) = 108 := fun r => by
    have hle : c (r + 5) + c (r + 6) ≤ 108 := by
      have := hc_pair (r + 5)
      rwa [show r + 5 + 1 = r + 6 by ring] at this
    exact Nat.sub_add_cancel hle
  have huniv : (Finset.univ : Finset (ZMod 7)) = {0, 1, 2, 3, 4, 5, 6} := by decide
  have hsum_zmod : ∀ f : ZMod 7 → ℕ, (∑ x : ZMod 7, f x) =
      f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 := fun f => by
    rw [huniv, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide),
      Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    omega
  rw [hsum_zmod] at ha_sum hc_sum ⊢
  have h0 := hw_add 0; have h1 := hw_add 1; have h2 := hw_add 2; have h3 := hw_add 3
  have h4 := hw_add 4; have h5 := hw_add 5; have h6 := hw_add 6
  have ht0 := ha_tri 0; have ht1 := ha_tri 1; have ht2 := ha_tri 2; have ht3 := ha_tri 3
  have ht4 := ha_tri 4; have ht5 := ha_tri 5; have ht6 := ha_tri 6
  -- Exact modular index normalizations on ZMod 7
  have e05 : (0 + 5 : ZMod 7) = 5 := by decide
  have e06 : (0 + 6 : ZMod 7) = 6 := by decide
  have e15 : (1 + 5 : ZMod 7) = 6 := by decide
  have e16 : (1 + 6 : ZMod 7) = 0 := by decide
  have e25 : (2 + 5 : ZMod 7) = 0 := by decide
  have e26 : (2 + 6 : ZMod 7) = 1 := by decide
  have e35 : (3 + 5 : ZMod 7) = 1 := by decide
  have e36 : (3 + 6 : ZMod 7) = 2 := by decide
  have e45 : (4 + 5 : ZMod 7) = 2 := by decide
  have e46 : (4 + 6 : ZMod 7) = 3 := by decide
  have e55 : (5 + 5 : ZMod 7) = 3 := by decide
  have e56 : (5 + 6 : ZMod 7) = 4 := by decide
  have e65 : (6 + 5 : ZMod 7) = 4 := by decide
  have e66 : (6 + 6 : ZMod 7) = 5 := by decide
  rw [e05, e06] at h0; rw [e15, e16] at h1; rw [e25, e26] at h2; rw [e35, e36] at h3
  rw [e45, e46] at h4; rw [e55, e56] at h5; rw [e65, e66] at h6
  have r02 : (0 + 2 : ZMod 7) = 2 := by decide
  have r04 : (0 + 4 : ZMod 7) = 4 := by decide
  have r12 : (1 + 2 : ZMod 7) = 3 := by decide
  have r14 : (1 + 4 : ZMod 7) = 5 := by decide
  have r22 : (2 + 2 : ZMod 7) = 4 := by decide
  have r24 : (2 + 4 : ZMod 7) = 6 := by decide
  have r32 : (3 + 2 : ZMod 7) = 5 := by decide
  have r34 : (3 + 4 : ZMod 7) = 0 := by decide
  have r42 : (4 + 2 : ZMod 7) = 6 := by decide
  have r44 : (4 + 4 : ZMod 7) = 1 := by decide
  have r52 : (5 + 2 : ZMod 7) = 0 := by decide
  have r54 : (5 + 4 : ZMod 7) = 2 := by decide
  have r62 : (6 + 2 : ZMod 7) = 1 := by decide
  have r64 : (6 + 4 : ZMod 7) = 3 := by decide
  rw [r02, r04] at ht0; rw [r12, r14] at ht1; rw [r22, r24] at ht2; rw [r32, r34] at ht3
  rw [r42, r44] at ht4; rw [r52, r54] at ht5; rw [r62, r64] at ht6
  -- Exact closed-form dual reconstruction: c u = 43 + w u + w (u-2) + w (u-4) and ∑ w = 22!
  have hc0 : c 0 = 43 + w 0 + w 3 + w 5 := by omega
  have hc1 : c 1 = 43 + w 1 + w 4 + w 6 := by omega
  have hc2 : c 2 = 43 + w 2 + w 5 + w 0 := by omega
  have hc3 : c 3 = 43 + w 3 + w 6 + w 1 := by omega
  have hc4 : c 4 = 43 + w 4 + w 0 + w 2 := by omega
  have hc5 : c 5 = 43 + w 5 + w 1 + w 3 := by omega
  have hc6 : c 6 = 43 + w 6 + w 2 + w 4 := by omega
  have hw_sum : w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 = 22 := by omega
  have hid :
      a 0 * c 0 + a 1 * c 1 + a 2 * c 2 + a 3 * c 3 + a 4 * c 4 + a 5 * c 5 + a 6 * c 6 =
        43 * (a 0 + a 1 + a 2 + a 3 + a 4 + a 5 + a 6) +
        w 0 * (a 0 + a 2 + a 4) + w 1 * (a 1 + a 3 + a 5) + w 2 * (a 2 + a 4 + a 6) +
        w 3 * (a 3 + a 5 + a 0) + w 4 * (a 4 + a 6 + a 1) + w 5 * (a 5 + a 0 + a 2) +
        w 6 * (a 6 + a 1 + a 3) := by
    rw [hc0, hc1, hc2, hc3, hc4, hc5, hc6]; ring
  rw [hid]
  have m0 : w 0 * (a 0 + a 2 + a 4) ≤ w 0 * 33 := Nat.mul_le_mul_left _ ht0
  have m1 : w 1 * (a 1 + a 3 + a 5) ≤ w 1 * 33 := Nat.mul_le_mul_left _ ht1
  have m2 : w 2 * (a 2 + a 4 + a 6) ≤ w 2 * 33 := Nat.mul_le_mul_left _ ht2
  have m3 : w 3 * (a 3 + a 5 + a 0) ≤ w 3 * 33 := Nat.mul_le_mul_left _ ht3
  have m4 : w 4 * (a 4 + a 6 + a 1) ≤ w 4 * 33 := Nat.mul_le_mul_left _ ht4
  have m5 : w 5 * (a 5 + a 0 + a 2) ≤ w 5 * 33 := Nat.mul_le_mul_left _ ht5
  have m6 : w 6 * (a 6 + a 1 + a 3) ≤ w 6 * 33 := Nat.mul_le_mul_left _ ht6
  omega

/-- **Wedge A Theorem 19A.7 (Complete Refutation of `Stage19C1.lean`'s `open_target_2A_c7c_c7pow3` — `Zero sorry`):**
Combining `lemma19A5_two_slice_73`, `SmallPowers.lean`'s `α(C₇³) = 33`, and `thm19A8_universal_bilinear_lock`
on `c_prof = ![55, 51, 53, 52, 48, 57, 51]` proves `¬ open_target_2A_c7c_c7pow3`! -/
theorem thm19A7_refute_open_target_2A
    (h21 : ∀ T : Finset (ZMod 7 × (Fin 2 → ZMod 7)), IsIndepC7cPow 2 T → T.card ≤ 21) :
    let c_prof : ZMod 7 → ℕ := ![55, 51, 53, 52, 48, 57, 51]
    ¬ ∃ S₁ : Finset (ZMod 7 × (Fin 3 → ZMod 7)),
        IsIndepC7cPow 3 S₁ ∧
        3904 ≤ ∑ u : ZMod 7, (S₁.filter fun p => p.1 = u).card * c_prof u := by
  intro c_prof ⟨S₁, hS₁, hge⟩
  let a : ZMod 7 → ℕ := fun u => (S₁.filter fun p => p.1 = u).card
  have ha_sum : (∑ u : ZMod 7, a u) ≤ 73 := by
    have heq : (∑ u : ZMod 7, a u) = S₁.card := by
      simpa [a] using Finset.sum_card_fiberwise_eq_card_filter (s := S₁) (t := Finset.univ)
        (g := Prod.fst)
    rw [heq]
    exact lemma19A5_two_slice_73 h21 S₁ hS₁
  have hα3 : (strongPowPi C7 3).indepNum = 33 := by
    rw [← strongPow_indepNum_eq_pi, ← cycleGraph7_strongPowPi_indepNum_eq 3]
    exact alpha_c7_pow3
  have ha_tri : ∀ r : ZMod 7, a r + a (r + 2) + a (r + 4) ≤ 33 := by
    intro r
    let Tr : Finset (ZMod 7) := {r, r + 2, r + 4}
    let Fr := S₁.filter fun p => p.1 ∈ Tr
    have hTr_clq : ∀ u ∈ Tr, ∀ v ∈ Tr, u = v ∨ C7ᶜ.Adj u v := by
      have h : ∀ r u v : ZMod 7,
          (u = r ∨ u = r + 2 ∨ u = r + 4) → (v = r ∨ v = r + 2 ∨ v = r + 4) →
          u = v ∨ (u ≠ v ∧ ¬ (u - v = 1 ∨ v - u = 1)) := by decide
      intro u hu v hv
      simp only [Tr, Finset.mem_insert, Finset.mem_singleton] at hu hv
      rcases h r u v hu hv with heq | ⟨hne, hna⟩
      · exact Or.inl heq
      · right; refine ⟨hne, fun hadj => hna ?_⟩
        exact (c7CloseBool_iff u v).mpr (Or.inr hadj) |> fun hc => by
          have : ∀ x y : ZMod 7, x ≠ y → c7CloseBool x y = true → x - y = 1 ∨ y - x = 1 := by decide
          exact this u v hne hc
    have hinj : Set.InjOn (Prod.snd : ZMod 7 × (Fin 3 → ZMod 7) → (Fin 3 → ZMod 7)) (Fr : Set _) := by
      intro p₁ hp₁ p₂ hp₂ heq
      by_contra hne
      have hu := hTr_clq p₁.1 (Finset.mem_filter.mp hp₁).2 p₂.1 (Finset.mem_filter.mp hp₂).2
      rcases hS₁ p₁ (Finset.mem_filter.mp hp₁).1 p₂ (Finset.mem_filter.mp hp₂).1 hne hu with ⟨j, hjne, _⟩
      exact hjne (congrFun heq j)
    have hind : (strongPowPi C7 3).IsIndepSet ((Fr.image Prod.snd) : Set _) := by
      intro x hx y hy hxy hadj
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨p₁, hp₁, rfl⟩
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨p₂, hp₂, rfl⟩
      have hpne : p₁ ≠ p₂ := fun h => hxy (congrArg Prod.snd h)
      have hu := hTr_clq p₁.1 (Finset.mem_filter.mp hp₁).2 p₂.1 (Finset.mem_filter.mp hp₂).2
      rcases hS₁ p₁ (Finset.mem_filter.mp hp₁).1 p₂ (Finset.mem_filter.mp hp₂).1 hpne hu with ⟨j, hjne, hjna⟩
      rcases ((strongPowPi_adj C7 3 p₁.2 p₂.2).mp hadj).2 j with h1 | h2
      · exact hjne h1
      · exact hjna h2
    have hcard_le : Fr.card ≤ 33 := by
      rw [← Finset.card_image_of_injOn hinj, ← hα3]
      exact hind.card_le_indepNum
    have hFr_eq : Fr.card = a r + a (r + 2) + a (r + 4) := by
      have hd1 : r ≠ r + 2 := (by decide : ∀ x : ZMod 7, x ≠ x + 2) r
      have hd2 : r ≠ r + 4 := (by decide : ∀ x : ZMod 7, x ≠ x + 4) r
      have hd3 : r + 2 ≠ r + 4 := (by decide : ∀ x : ZMod 7, x + 2 ≠ x + 4) r
      have h1 : Fr = (S₁.filter fun p => p.1 = r) ∪
          ((S₁.filter fun p => p.1 = r + 2) ∪ (S₁.filter fun p => p.1 = r + 4)) := by
        ext p; simp [Fr, Tr, and_or_left]
      rw [h1, Finset.card_union_of_disjoint, Finset.card_union_of_disjoint]
      · dsimp [a]; omega
      · rw [Finset.disjoint_left]; intro p h1' h2'
        exact hd3 ((Finset.mem_filter.mp h1').2.symm.trans (Finset.mem_filter.mp h2').2)
      · rw [Finset.disjoint_left]; intro p h1' h2'
        rcases Finset.mem_union.mp h2' with h2' | h2'
        · exact hd1 ((Finset.mem_filter.mp h1').2.symm.trans (Finset.mem_filter.mp h2').2)
        · exact hd2 ((Finset.mem_filter.mp h1').2.symm.trans (Finset.mem_filter.mp h2').2)
    omega
  have hc_sum : (∑ u : ZMod 7, c_prof u) = 367 := by decide
  have hc_pair : ∀ u : ZMod 7, c_prof u + c_prof (u + 1) ≤ 108 := by decide
  have hle := thm19A8_universal_bilinear_lock a c_prof ha_sum ha_tri hc_sum hc_pair
  dsimp [a] at hle
  omega

/-! ## Section 2: Machine-Checked ALL-TIME `k = 1` Record `T_{5,2}` & `k = 5` `baseR5 × H_6` Melt (`Zero sorry`) -/

private def t52AdjBool (u v : Fin 7) : Bool :=
  (u == 0 && (v == 1 || v == 4 || v == 5)) ||
  (u == 1 && (v == 0 || v == 2)) ||
  (u == 2 && (v == 1 || v == 3)) ||
  (u == 3 && (v == 2 || v == 4)) ||
  (u == 4 && (v == 0 || v == 3)) ||
  (u == 5 && (v == 0 || v == 6)) ||
  (u == 6 && v == 5)

private def t52Graph : SimpleGraph (Fin 7) where
  Adj u v := t52AdjBool u v = true
  symm := ⟨by decide⟩
  loopless := ⟨by decide⟩

private def t52TriplesList : List (Fin 7 × ZMod 7 × Fin 7) :=
  [(0,5,0),(0,0,5),(5,6,0),(0,5,6),(5,3,4),(4,1,6),(3,1,4),(2,3,5),
   (0,2,1),(1,2,2),(5,5,3),(3,2,5),(2,1,3),(4,1,0),(1,0,2),(5,4,1),
   (1,4,5),(0,0,1),(6,3,4),(6,4,2),(0,6,3),(5,6,6)]

private def t52PairOk (t₁ t₂ : Fin 7 × ZMod 7 × Fin 7) : Bool :=
  (t₁ == t₂) ||
  !((t₁.1 == t₂.1 || !t52AdjBool t₁.1 t₂.1) && c7CloseBool t₁.2.1 t₂.2.1) ||
  (t₁.2.2 != t₂.2.2 && !t52AdjBool t₁.2.2 t₂.2.2)

private theorem t52_nodup : t52TriplesList.Nodup := by decide

private theorem t52_all_ok :
    (t52TriplesList.all fun t₁ => t52TriplesList.all fun t₂ => t52PairOk t₁ t₂) = true := rfl

private theorem t52_sound_check :
    t52TriplesList.Nodup ∧
    ∀ t₁ ∈ t52TriplesList, ∀ t₂ ∈ t52TriplesList, t₁ ≠ t₂ →
      (t₁.1 = t₂.1 ∨ t52AdjBool t₁.1 t₂.1 = false) →
      c7CloseBool t₁.2.1 t₂.2.1 = true →
      (t₁.2.2 ≠ t₂.2.2 ∧ t52AdjBool t₁.2.2 t₂.2.2 = false) := by
  refine ⟨t52_nodup, fun t₁ h1 t₂ h2 hne hu hx => ?_⟩
  have hok : t52PairOk t₁ t₂ = true :=
    List.all_eq_true.mp (List.all_eq_true.mp t52_all_ok t₁ h1) t₂ h2
  have hneq_b : (t₁ == t₂) = false := beq_false_of_ne hne
  have hu_b : (t₁.1 == t₂.1 || !t52AdjBool t₁.1 t₂.1) = true := by
    rcases hu with heq | hf
    · simp [heq]
    · simp [hf]
  simp only [t52PairOk, hneq_b, hu_b, hx, Bool.and_true, Bool.not_true, Bool.false_or,
    Bool.and_eq_true, bne_iff_ne, Bool.not_eq_true'] at hok
  exact hok

private def t52Automaton : CatalyticAutomaton C7 (Fin 7) where
  H := t52Graph
  edges := {t | t ∈ t52TriplesList}
  sound := by
    intro u₁ u₂ x₁ x₂ v₁ v₂ h1 h2 hne hu hx
    have hu' : u₁ = u₂ ∨ t52AdjBool u₁ u₂ = false := by
      rcases hu with rfl | hc
      · exact Or.inl rfl
      · right; exact Bool.eq_false_iff.mpr hc.2
    have hx' : c7CloseBool x₁ x₂ = true := (c7CloseBool_iff x₁ x₂).mpr hx
    have hres := t52_sound_check.2 _ h1 _ h2 hne hu' hx'
    exact ⟨hres.1, hres.1, by simp [t52Graph, hres.2]⟩

private def t52Mat (u v : Fin 7) : ℕ :=
  (t52TriplesList.filter fun t => decide (t.1 = u ∧ t.2.2 = v)).length

private def t52MatPow : ℕ → Fin 7 → Fin 7 → ℕ
  | 0, u, v => if u = v then 1 else 0
  | n + 1, u, v => ∑ w : Fin 7, t52Mat u w * t52MatPow n w v

private def t52CWVec : Fin 7 → ℕ := ![10000, 4453, 3418, 3511, 3811, 7475, 2249]

private theorem t52_cw_step : ∀ u : Fin 7,
    32137 * t52CWVec u ≤ 10000 * ∑ v : Fin 7, t52Mat u v * t52CWVec v := by decide

private theorem t52_prim3 : ∀ u v : Fin 7, 1 ≤ t52MatPow 3 u v := by decide

private theorem t52_cw_pow (m : ℕ) : ∀ u : Fin 7,
    32137 ^ m * t52CWVec u ≤ 10000 ^ m * ∑ v : Fin 7, t52MatPow m u v * t52CWVec v := by
  induction m with
  | zero =>
    intro u
    simp only [pow_zero, one_mul, t52MatPow]
    rw [Finset.sum_eq_single u]
    · simp
    · intro v _ hne; simp [hne.symm]
    · intro h; exact absurd (Finset.mem_univ u) h
  | succ m ih =>
    intro u
    calc
      32137 ^ (m + 1) * t52CWVec u = 32137 ^ m * (32137 * t52CWVec u) := by ring
      _ ≤ 32137 ^ m * (10000 * ∑ w : Fin 7, t52Mat u w * t52CWVec w) :=
        Nat.mul_le_mul_left _ (t52_cw_step u)
      _ = 10000 * ∑ w : Fin 7, t52Mat u w * (32137 ^ m * t52CWVec w) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun w _ => by ring
      _ ≤ 10000 * ∑ w : Fin 7, t52Mat u w * (10000 ^ m * ∑ v : Fin 7, t52MatPow m w v * t52CWVec v) :=
        Nat.mul_le_mul_left _ (Finset.sum_le_sum fun w _ => Nat.mul_le_mul_left _ (ih w))
      _ = 10000 ^ (m + 1) * ∑ v : Fin 7, t52MatPow (m + 1) u v * t52CWVec v := by
        simp only [t52MatPow, Finset.mul_sum, Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun v _ => ?_
        refine Finset.sum_congr rfl fun w _ => by ring

private theorem t52_matPow_add (a b : ℕ) (u v : Fin 7) :
    t52MatPow (a + b) u v = ∑ w : Fin 7, t52MatPow a u w * t52MatPow b w v := by
  induction a generalizing u with
  | zero => simp [t52MatPow]
  | succ a ih =>
    rw [Nat.succ_add]
    simp only [t52MatPow]
    simp_rw [ih, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun w _ => by ring

private def t52ValidW (n : ℕ) (u v : Fin 7) : Finset (Fin n → Fin 7 × ZMod 7 × Fin 7) :=
  (Fintype.piFinset fun _ => t52TriplesList.toFinset).filter fun f =>
    (if h : 0 < n then (f ⟨0, h⟩).1 = u else u = v) ∧
    (∀ i : Fin n, (if h : i.val + 1 < n then (f ⟨i.val + 1, h⟩).1 = (f i).2.2 else (f i).2.2 = v))

private theorem t52ValidW_card (n : ℕ) (u v : Fin 7) :
    (t52ValidW n u v).card = t52MatPow n u v := by
  have hmat_eq : ∀ u' v' : Fin 7,
      (t52TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v').card = t52Mat u' v' := by
    intro u' v'
    dsimp [t52Mat]
    have heq : (t52TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v') =
        (t52TriplesList.filter fun e => decide (e.1 = u' ∧ e.2.2 = v')).toFinset := by
      ext e; simp
    rw [heq]
    exact List.toFinset_card_of_nodup (t52_sound_check.1.filter _)
  induction n generalizing u v with
  | zero =>
    simp only [t52MatPow]
    by_cases huv : u = v
    · subst huv
      have h1 : t52ValidW 0 u u = Finset.univ := by ext f; simp [t52ValidW]
      rw [if_pos rfl, h1, Finset.card_univ]; simp
    · have h0 : t52ValidW 0 u v = ∅ := by ext f; simp [t52ValidW, huv]
      rw [if_neg huv, h0, Finset.card_empty]
  | succ n ih =>
    simp only [t52MatPow]
    simp_rw [← hmat_eq, ← ih, ← Finset.card_product, ← Finset.card_sigma]
    refine Finset.card_bij
      (fun f _ => ⟨(f 0).2.2, (f 0, fun i : Fin n => f i.succ)⟩)
      ?_ ?_ ?_
    · intro f hf
      simp only [t52ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, t52ValidW, Fintype.mem_piFinset]
      refine ⟨⟨hf.1 0, ?_, by simp⟩, fun i => hf.1 i.succ, ?_, ?_⟩
      · have h0 := hf.2.1; simp only [Nat.succ_pos, ↓reduceDIte] at h0; exact h0
      · by_cases hn : 0 < n
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : (0 : ℕ) + 1 < n + 1 := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
      · intro i
        have hi := hf.2.2 i.succ
        by_cases h1 : i.val + 1 < n
        · have h2 : i.succ.val + 1 < n + 1 := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
        · have h2 : ¬ (i.succ.val + 1 < n + 1) := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
    · intro f₁ _ f₂ _ heq
      have hp := eq_of_heq (Sigma.mk.inj_iff.mp heq).2
      funext i; exact Fin.cases (congrArg Prod.fst hp) (fun j => congrFun (congrArg Prod.snd hp) j) i
    · intro ⟨w, ⟨e0, g⟩⟩ hmem
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, t52ValidW, Fintype.mem_piFinset] at hmem
      rcases hmem with ⟨⟨he0, he0u, he0w⟩, ⟨hg1, hg_st, hg_ch⟩⟩
      refine ⟨Fin.cons e0 g, ?_, ?_⟩
      · simp only [t52ValidW, Finset.mem_filter, Fintype.mem_piFinset]
        refine ⟨fun i => Fin.cases he0 hg1 i, by simp [he0u], fun i => ?_⟩
        refine Fin.cases ?_ (fun j => ?_) i
        · by_cases hn : 0 < n
          · have h1 : (0 : ℕ) + 1 < n + 1 := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact hg_st.trans he0w.symm
          · have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact he0w.trans hg_st
        · have hj := hg_ch j
          by_cases h1 : j.val + 1 < n
          · have h2 : j.succ.val + 1 < n + 1 := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
          · have h2 : ¬ (j.succ.val + 1 < n + 1) := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
      · apply Sigma.ext
        · simp [he0w]
        · apply heq_of_eq; apply Prod.ext <;> [simp; (funext j; simp)]

private theorem t52_matPow_le_indepNum (d : ℕ) :
    t52MatPow d 0 0 ≤ (strongPowPi C7 d).indepNum := by
  let emit : (Fin d → Fin 7 × ZMod 7 × Fin 7) → (Fin d → ZMod 7) := fun f i => (f i).2.1
  let toCW : ∀ f ∈ t52ValidW d 0 0, ClosedWalk t52Automaton 0 d := fun f hf =>
    { state := fun j => if h : j.val < d then (f ⟨j.val, h⟩).1 else 0
      sym := emit f
      start_eq := by
        simp only [t52ValidW, Finset.mem_filter] at hf
        by_cases hd : 0 < d
        · have h0 := hf.2.1; simp only [hd, ↓reduceDIte] at h0; simp [hd, h0]
        · simp [hd]
      end_eq := by simp
      step_mem := fun i => by
        simp only [t52ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
        have h1 : (if h : i.castSucc.val < d then (f ⟨i.castSucc.val, h⟩).1 else 0) = (f i).1 := by
          simp [i.isLt]
        have h2 : (if h : i.succ.val < d then (f ⟨i.succ.val, h⟩).1 else 0) = (f i).2.2 := by
          have hi := hf.2.2 i
          by_cases hlt : i.val + 1 < d
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi.symm
        rw [h1, h2]; exact List.mem_toFinset.mp (hf.1 i) }
  have hconf_eq : ∀ f₁ (hf₁ : f₁ ∈ t52ValidW d 0 0), ∀ f₂ (hf₂ : f₂ ∈ t52ValidW d 0 0),
      (∀ i : Fin d, emit f₁ i = emit f₂ i ∨ C7.Adj (emit f₁ i) (emit f₂ i)) → f₁ = f₂ := by
    intro f₁ hf₁ f₂ hf₂ hconf
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable t52Automaton 0 d
      (toCW f₁ hf₁) (toCW f₂ hf₂) hconf
    simp only [t52ValidW, Finset.mem_filter] at hf₁ hf₂
    funext i
    have h1 : (f₁ i).1 = (f₂ i).1 := by
      have h := congrFun hst i.castSucc; simpa [toCW, i.isLt] using h
    have h2 : (f₁ i).2.2 = (f₂ i).2.2 := by
      have h := congrFun hst i.succ
      have hi1 := hf₁.2.2 i; have hi2 := hf₂.2.2 i
      by_cases hlt : i.val + 1 < d
      · simp only [toCW, Fin.val_succ, hlt, ↓reduceDIte] at h
        simp only [hlt, ↓reduceDIte] at hi1 hi2; rw [← hi1, ← hi2]; exact h
      · simp only [hlt, ↓reduceDIte] at hi1 hi2; exact hi1.trans hi2.symm
    exact Prod.ext h1 (Prod.ext (congrFun hsym i) h2)
  let S := (t52ValidW d 0 0).image emit
  have hScard : S.card = (t52ValidW d 0 0).card :=
    Finset.card_image_of_injOn fun f₁ hf₁ f₂ hf₂ heq =>
      hconf_eq f₁ hf₁ f₂ hf₂ fun i => Or.inl (congrFun heq i)
  have hSind : (strongPowPi C7 d).IsIndepSet (S : Set _) := by
    intro x hx y hy hxy hadj
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨f₁, hf₁, rfl⟩
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨f₂, hf₂, rfl⟩
    exact hxy (congrArg emit (hconf_eq f₁ hf₁ f₂ hf₂ ((strongPowPi_adj C7 d _ _).mp hadj).2))
  rw [← t52ValidW_card d 0 0, ← hScard]
  exact hSind.card_le_indepNum

/-- **Wedge A Theorem 19A.9 — END-TO-END MACHINE-CHECKED ALL-TIME `k = 1` RECORD `T_{5,2}` (`Zero sorry`):**
From the raw 22 transitions on 7 states (`T_{5,2} = C₅ + P₂`, `M³ > 0`), proves
`32137 / 10000 ≤ Θ(C₇)` (beating `H₆`, `33^{1/3}`, `Grötzsch k=2`, and `H₈`)! -/
theorem thm19A9_T52_k1_alltime_record :
    (32137 : ℝ) / 10000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
  have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
  set lam : ℝ := (32137 : ℝ) / 10000
  have hlam_pos : 0 < lam := by norm_num [lam]
  by_contra hlt
  push Not at hlt
  set q : ℝ := Θ / lam
  have hq_nn : 0 ≤ q := div_nonneg hΘ_nn hlam_pos.le
  have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hlt
  have hbound : ∀ m : ℕ, (1 : ℝ) ≤ Θ ^ 3 * q ^ m := by
    intro m
    have hdiag : 32137 ^ m * 10000 ≤ 10000 * 10000 ^ m * t52MatPow (m + 3) 0 0 := by
      have hcw := t52_cw_pow m 0
      have hv0 : t52CWVec 0 = 10000 := rfl
      rw [hv0] at hcw
      have hmax : ∀ v : Fin 7, t52CWVec v ≤ 10000 := by decide
      have hsum_le : (∑ v : Fin 7, t52MatPow m 0 v * t52CWVec v) ≤ 10000 * t52MatPow (m + 3) 0 0 := by
        rw [t52_matPow_add m 3 0 0, Finset.mul_sum]
        refine Finset.sum_le_sum fun v _ => ?_
        have h1 : 1 ≤ t52MatPow 3 v 0 := t52_prim3 v 0
        calc
          t52MatPow m 0 v * t52CWVec v ≤ t52MatPow m 0 v * 10000 := Nat.mul_le_mul_left _ (hmax v)
          _ = 10000 * (t52MatPow m 0 v * 1) := by ring
          _ ≤ 10000 * (t52MatPow m 0 v * t52MatPow 3 v 0) :=
            Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h1)
      calc
        32137 ^ m * 10000 ≤ 10000 ^ m * ∑ v : Fin 7, t52MatPow m 0 v * t52CWVec v := hcw
        _ ≤ 10000 ^ m * (10000 * t52MatPow (m + 3) 0 0) := Nat.mul_le_mul_left _ hsum_le
        _ = 10000 * 10000 ^ m * t52MatPow (m + 3) 0 0 := by ring
    have hα_ge : t52MatPow (m + 3) 0 0 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum := by
      rw [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi]
      exact t52_matPow_le_indepNum (m + 3)
    have hα_le_Θ : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum : ℕ) : ℝ) ≤ Θ ^ (m + 3) := by
      have hd_pos : 0 < m + 3 := by omega
      have hd_rpos : (0 : ℝ) < ((m + 3 : ℕ) : ℝ) := Nat.cast_pos.mpr hd_pos
      have hmem : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 3)).indepNum : ℕ) : ℝ) ^
          (1 / ((m + 3 : ℕ) : ℝ)) ≤ Θ := by
        rw [← strongPow_indepNum_eq_pi]
        exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨m + 3, hd_pos, rfl⟩
      have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hd_rpos.le
      rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hd_rpos.ne',
        Real.rpow_one, Real.rpow_natCast] at hpow
      exact hpow
    have hreal : (32137 : ℝ) ^ m * 10000 ≤ 10000 * (10000 : ℝ) ^ m * Θ ^ (m + 3) := by
      have h1 : ((32137 ^ m * 10000 : ℕ) : ℝ) ≤ ((10000 * 10000 ^ m * t52MatPow (m + 3) 0 0 : ℕ) : ℝ) := by
        exact_mod_cast hdiag
      have h2 : (t52MatPow (m + 3) 0 0 : ℝ) ≤ Θ ^ (m + 3) :=
        le_trans (by exact_mod_cast hα_ge) hα_le_Θ
      push_cast at h1
      exact h1.trans (mul_le_mul_of_nonneg_left h2 (by positivity))
    have hdiv : lam ^ m ≤ Θ ^ 3 * Θ ^ m := by
      have h1 : (32137 : ℝ) ^ m ≤ (10000 : ℝ) ^ m * Θ ^ (m + 3) := by
        have hpos : (0 : ℝ) < 10000 := by norm_num
        have hmul : 10000 * (32137 : ℝ) ^ m ≤ 10000 * ((10000 : ℝ) ^ m * Θ ^ (m + 3)) := by
          linarith
        exact le_of_mul_le_mul_left hmul hpos
      have h2 : (32137 : ℝ) ^ m / (10000 : ℝ) ^ m ≤ Θ ^ (m + 3) :=
        (div_le_iff₀ (pow_pos (by norm_num) m)).mpr (by rw [mul_comm]; exact h1)
      rwa [← div_pow, pow_add, mul_comm (Θ ^ m)] at h2
    rw [show q ^ m = Θ ^ m / lam ^ m by rw [div_pow],
      show Θ ^ 3 * (Θ ^ m / lam ^ m) = (Θ ^ 3 * Θ ^ m) / lam ^ m by ring]
    exact (le_div_iff₀ (pow_pos hlam_pos m)).mpr (by linarith)
  have htend : Filter.Tendsto (fun m : ℕ => Θ ^ 3 * q ^ m) Filter.atTop (nhds 0) := by
    simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul (Θ ^ 3)
  have hev := (tendsto_order.mp htend).2 (1 : ℝ) zero_lt_one
  rw [Filter.eventually_atTop] at hev
  rcases hev with ⟨m₀, hm₀⟩
  linarith [hbound m₀, hm₀ m₀ le_rfl]

/-! ### Wedge A Theorem 19A.10: `k = 5` Algebraic `baseR5 × H_6` Catalytic Melt (`Zero sorry`) -/

/-- General `Realisation` catalytic lifting: a catalytic automaton over `(Letter, ¬sep)` lifts
losslessly to a catalytic automaton over `G` where each letter edge `(u, L, v)` expands into `R.w L`
parallel word edges `(u, x, v)` for `x ∈ R.P L`! -/
def realisationCatLift {A V Q : Type*} [Fintype A] [Fintype V] [DecidableEq V]
    {sep : A → A → Bool} {G : SimpleGraph V}
    (R : Realisation A sep G) (H : SimpleGraph Q) (E_let : Set (Q × A × Q))
    (hsound : ∀ {u₁ u₂ : Q} {L₁ L₂ : A} {v₁ v₂ : Q},
      (u₁, L₁, v₁) ∈ E_let → (u₂, L₂, v₂) ∈ E_let →
      (u₁, L₁, v₁) ≠ (u₂, L₂, v₂) →
      (u₁ = u₂ ∨ Hᶜ.Adj u₁ u₂) →
      (L₁ = L₂ ∨ sep L₁ L₂ = false) →
      (v₁ ≠ v₂ ∧ Hᶜ.Adj v₁ v₂)) :
    CatalyticAutomaton G Q where
  H := H
  edges := {t | ∃ L : A, (t.1, L, t.2.2) ∈ E_let ∧ t.2.1 ∈ R.P L}
  sound := by
    intro u₁ u₂ x₁ x₂ v₁ v₂ h1 h2 hne hu hx
    rcases h1 with ⟨L₁, hE₁, hx₁⟩
    rcases h2 with ⟨L₂, hE₂, hx₂⟩
    have hLclose : L₁ = L₂ ∨ sep L₁ L₂ = false := by
      by_cases hL : L₁ = L₂
      · exact Or.inl hL
      · right
        by_contra hsep
        have htrue : sep L₁ L₂ = true := by cases h : sep L₁ L₂ <;> simp_all
        exact R.hsep L₁ L₂ htrue x₁ hx₁ x₂ hx₂ hx
    by_cases htr : (u₁, L₁, v₁) = (u₂, L₂, v₂)
    · exfalso
      have hu_eq : u₁ = u₂ := congrArg Prod.fst htr
      have hL_eq : L₁ = L₂ := congrArg (fun t => t.2.1) htr
      have hv_eq : v₁ = v₂ := congrArg (fun t => t.2.2) htr
      subst hu_eq; subst hL_eq; subst hv_eq
      have hx_ne : x₁ ≠ x₂ := fun h => hne (by rw [h])
      rcases hx with rfl | hadj
      · exact hx_ne rfl
      · exact R.hindep L₁ hx₁ hx₂ hx_ne hadj
    · exact hsound hE₁ hE₂ htr hu hLclose

private def baseH6AdjBool (u v : Fin 6) : Bool :=
  (u == 0 && (v == 1 || v == 4 || v == 5)) ||
  (u == 1 && (v == 0 || v == 2)) ||
  (u == 2 && (v == 1 || v == 3)) ||
  (u == 3 && (v == 2 || v == 4)) ||
  (u == 4 && (v == 0 || v == 3)) ||
  (u == 5 && v == 0)

private def baseH6Graph : SimpleGraph (Fin 6) where
  Adj u v := baseH6AdjBool u v = true
  symm := ⟨by decide⟩
  loopless := ⟨by decide⟩

private def baseH6TriplesList : List (Fin 6 × Letter × Fin 6) :=
  [(0, .A, 2), (1, .A, 0), (0, .D, 3), (0, .H, 1), (5, .D, 1), (3, .N, 2),
   (3, .H, 5), (0, .V, 4), (2, .V, 5), (5, .D, 4), (0, .B, 0), (5, .A, 2),
   (4, .D, 5), (5, .N, 5), (1, .N, 4), (4, .N, 1), (2, .N, 3)]

private def baseH6PairOk (t₁ t₂ : Fin 6 × Letter × Fin 6) : Bool :=
  (t₁ == t₂) ||
  !((t₁.1 == t₂.1 || !baseH6AdjBool t₁.1 t₂.1) && (t₁.2.1 == t₂.2.1 || !Letter.sep t₁.2.1 t₂.2.1)) ||
  (t₁.2.2 != t₂.2.2 && !baseH6AdjBool t₁.2.2 t₂.2.2)

private theorem baseH6_nodup : baseH6TriplesList.Nodup := by decide

private theorem baseH6_all_ok :
    (baseH6TriplesList.all fun t₁ => baseH6TriplesList.all fun t₂ => baseH6PairOk t₁ t₂) = true := rfl

private theorem baseH6_sound_check :
    baseH6TriplesList.Nodup ∧
    ∀ t₁ ∈ baseH6TriplesList, ∀ t₂ ∈ baseH6TriplesList, t₁ ≠ t₂ →
      (t₁.1 = t₂.1 ∨ baseH6AdjBool t₁.1 t₂.1 = false) →
      (t₁.2.1 = t₂.2.1 ∨ Letter.sep t₁.2.1 t₂.2.1 = false) →
      (t₁.2.2 ≠ t₂.2.2 ∧ baseH6AdjBool t₁.2.2 t₂.2.2 = false) := by
  refine ⟨baseH6_nodup, fun t₁ h1 t₂ h2 hne hu hL => ?_⟩
  have hok : baseH6PairOk t₁ t₂ = true :=
    List.all_eq_true.mp (List.all_eq_true.mp baseH6_all_ok t₁ h1) t₂ h2
  have hneq_b : (t₁ == t₂) = false := beq_false_of_ne hne
  have hu_b : (t₁.1 == t₂.1 || !baseH6AdjBool t₁.1 t₂.1) = true := by
    rcases hu with heq | hf
    · simp [heq]
    · simp [hf]
  have hL_b : (t₁.2.1 == t₂.2.1 || !Letter.sep t₁.2.1 t₂.2.1) = true := by
    rcases hL with heq | hf
    · simp [heq]
    · simp [hf]
  simp only [baseH6PairOk, hneq_b, hu_b, hL_b, Bool.and_true, Bool.not_true, Bool.false_or,
    Bool.and_eq_true, bne_iff_ne, Bool.not_eq_true'] at hok
  exact hok

private def baseH6Automaton : CatalyticAutomaton (strongPowPi C7 5) (Fin 6) :=
  realisationCatLift baseR5 baseH6Graph {t | t ∈ baseH6TriplesList} (by
    intro u₁ u₂ L₁ L₂ v₁ v₂ h1 h2 hne hu hL
    have hu' : u₁ = u₂ ∨ baseH6AdjBool u₁ u₂ = false := by
      rcases hu with rfl | hc
      · exact Or.inl rfl
      · right; exact Bool.eq_false_iff.mpr hc.2
    have hres := baseH6_sound_check.2 _ h1 _ h2 hne hu' hL
    exact ⟨hres.1, hres.1, by simp [baseH6Graph, hres.2]⟩)

private def letterW5 : Letter → ℕ
  | .B => 359 | .N => 322 | .A => 19 | .D => 26 | .O => 8 | .H => 8 | .V => 8

private theorem baseR5_w_eq (L : Letter) : (baseR5.P L).card = letterW5 L := by
  rcases baseR5_w with ⟨hB, hN, hA, hD, hO, hH, hV⟩
  cases L <;> simpa [Realisation.w, letterW5]

private def baseH6Mat (u v : Fin 6) : ℕ :=
  ((baseH6TriplesList.filter fun t => decide (t.1 = u ∧ t.2.2 = v)).map fun t => letterW5 t.2.1).sum

private def baseH6MatPow : ℕ → Fin 6 → Fin 6 → ℕ
  | 0, u, v => if u = v then 1 else 0
  | n + 1, u, v => ∑ w : Fin 6, baseH6Mat u w * baseH6MatPow n w v

private def baseH6CWVec : Fin 6 → ℕ := ![1000000, 330574, 70764, 70764, 318150, 401359]

private theorem baseH6_cw_step : ∀ u : Fin 6,
    367374022 * baseH6CWVec u ≤ 1000000 * ∑ v : Fin 6, baseH6Mat u v * baseH6CWVec v := by decide

private theorem baseH6_prim3 : ∀ u v : Fin 6, 1 ≤ baseH6MatPow 3 u v := by decide

private theorem baseH6_cw_pow (m : ℕ) : ∀ u : Fin 6,
    367374022 ^ m * baseH6CWVec u ≤ 1000000 ^ m * ∑ v : Fin 6, baseH6MatPow m u v * baseH6CWVec v := by
  induction m with
  | zero =>
    intro u
    simp only [pow_zero, one_mul, baseH6MatPow]
    rw [Finset.sum_eq_single u]
    · simp
    · intro v _ hne; simp [hne.symm]
    · intro h; exact absurd (Finset.mem_univ u) h
  | succ m ih =>
    intro u
    calc
      367374022 ^ (m + 1) * baseH6CWVec u = 367374022 ^ m * (367374022 * baseH6CWVec u) := by ring
      _ ≤ 367374022 ^ m * (1000000 * ∑ w : Fin 6, baseH6Mat u w * baseH6CWVec w) :=
        Nat.mul_le_mul_left _ (baseH6_cw_step u)
      _ = 1000000 * ∑ w : Fin 6, baseH6Mat u w * (367374022 ^ m * baseH6CWVec w) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun w _ => by ring
      _ ≤ 1000000 * ∑ w : Fin 6, baseH6Mat u w * (1000000 ^ m * ∑ v : Fin 6, baseH6MatPow m w v * baseH6CWVec v) :=
        Nat.mul_le_mul_left _ (Finset.sum_le_sum fun w _ => Nat.mul_le_mul_left _ (ih w))
      _ = 1000000 ^ (m + 1) * ∑ v : Fin 6, baseH6MatPow (m + 1) u v * baseH6CWVec v := by
        simp only [baseH6MatPow, Finset.mul_sum, Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun v _ => Finset.sum_congr rfl fun w _ => by ring

private theorem baseH6_matPow_add (a b : ℕ) (u v : Fin 6) :
    baseH6MatPow (a + b) u v = ∑ w : Fin 6, baseH6MatPow a u w * baseH6MatPow b w v := by
  induction a generalizing u with
  | zero => simp [baseH6MatPow]
  | succ a ih =>
    rw [Nat.succ_add]
    simp only [baseH6MatPow]
    simp_rw [ih, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun w _ => by ring

/-- Concrete edge set `E_word` for `baseH6Automaton` (carrying `(u, L, x, v)` so each letter edge
contributes `letterW5 L` distinct edges without worrying about letter-pair overlap). -/
private def baseH6StepFin (u v : Fin 6) : Finset (Letter × (Fin 5 → ZMod 7)) :=
  (baseH6TriplesList.toFinset.filter fun t => t.1 = u ∧ t.2.2 = v).biUnion fun t =>
    (baseR5.P t.2.1).image fun x => (t.2.1, x)

private theorem baseH6StepFin_card (u v : Fin 6) :
    (baseH6StepFin u v).card = baseH6Mat u v := by
  dsimp [baseH6StepFin, baseH6Mat]
  let Fuv : Finset (Fin 6 × Letter × Fin 6) := baseH6TriplesList.toFinset.filter fun t => t.1 = u ∧ t.2.2 = v
  have hdisj : Set.PairwiseDisjoint (Fuv : Set (Fin 6 × Letter × Fin 6))
      (fun t => (baseR5.P t.2.1).image fun x => (t.2.1, x)) := by
    intro t₁ ht₁ t₂ ht₂ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro p hp₁ hp₂
    rcases Finset.mem_image.mp hp₁ with ⟨x₁, _, rfl⟩
    rcases Finset.mem_image.mp hp₂ with ⟨x₂, _, heq⟩
    have hL : t₁.2.1 = t₂.2.1 := (congrArg Prod.fst heq).symm
    have ht₁' := (Finset.mem_filter.mp (Finset.mem_coe.mp ht₁)).2
    have ht₂' := (Finset.mem_filter.mp (Finset.mem_coe.mp ht₂)).2
    apply hne
    exact Prod.ext (ht₁'.1.trans ht₂'.1.symm) (Prod.ext hL (ht₁'.2.trans ht₂'.2.symm))
  change (Fuv.biUnion fun t => (baseR5.P t.2.1).image fun x => (t.2.1, x)).card = _
  rw [Finset.card_biUnion hdisj]
  have h1 : ∀ t ∈ Fuv,
      ((baseR5.P t.2.1).image fun x => (t.2.1, x)).card = letterW5 t.2.1 := fun t _ => by
    rw [Finset.card_image_of_injective _ (fun _ _ h => congrArg Prod.snd h), baseR5_w_eq]
  rw [Finset.sum_congr rfl h1]
  have heq : Fuv = (baseH6TriplesList.filter fun t => decide (t.1 = u ∧ t.2.2 = v)).toFinset := by
    ext t; simp [Fuv]
  rw [heq, List.sum_toFinset _ (baseH6_sound_check.1.filter _)]

private def baseH6AllStepFin : Finset (Fin 6 × (Letter × (Fin 5 → ZMod 7)) × Fin 6) :=
  Finset.univ.biUnion fun u => Finset.univ.biUnion fun v =>
    (baseH6StepFin u v).image fun lx => (u, lx, v)

private def baseH6ValidW (n : ℕ) (u v : Fin 6) :
    Finset (Fin n → Fin 6 × (Letter × (Fin 5 → ZMod 7)) × Fin 6) :=
  (Fintype.piFinset fun _ => baseH6AllStepFin).filter fun f =>
    (if h : 0 < n then (f ⟨0, h⟩).1 = u else u = v) ∧
    (∀ i : Fin n, (if h : i.val + 1 < n then (f ⟨i.val + 1, h⟩).1 = (f i).2.2 else (f i).2.2 = v))

private theorem baseH6ValidW_card (n : ℕ) (u v : Fin 6) :
    (baseH6ValidW n u v).card = baseH6MatPow n u v := by
  have hstep_eq : ∀ u' v' : Fin 6,
      (baseH6AllStepFin.filter fun e => e.1 = u' ∧ e.2.2 = v').card = baseH6Mat u' v' := by
    intro u' v'
    rw [← baseH6StepFin_card u' v']
    have heq : (baseH6AllStepFin.filter fun e => e.1 = u' ∧ e.2.2 = v') =
        (baseH6StepFin u' v').image fun lx => (u', lx, v') := by
      ext ⟨a, lx, b⟩
      simp only [baseH6AllStepFin, Finset.mem_filter, Finset.mem_biUnion, Finset.mem_univ,
        true_and, Finset.mem_image, Prod.mk.injEq]
      constructor
      · rintro ⟨⟨u₁, v₁, lx₁, hlx, rfl, rfl, rfl⟩, rfl, rfl⟩
        exact ⟨lx₁, hlx, rfl, rfl, rfl⟩
      · rintro ⟨lx₁, hlx, rfl, rfl, rfl⟩
        exact ⟨⟨u', v', lx₁, hlx, rfl, rfl, rfl⟩, rfl, rfl⟩
    rw [heq]
    exact Finset.card_image_of_injective _ (fun _ _ h => congrArg (fun t => t.2.1) h)
  induction n generalizing u v with
  | zero =>
    simp only [baseH6MatPow]
    by_cases huv : u = v
    · subst huv
      have h1 : baseH6ValidW 0 u u = Finset.univ := by ext f; simp [baseH6ValidW]
      rw [if_pos rfl, h1, Finset.card_univ]; simp
    · have h0 : baseH6ValidW 0 u v = ∅ := by ext f; simp [baseH6ValidW, huv]
      rw [if_neg huv, h0, Finset.card_empty]
  | succ n ih =>
    simp only [baseH6MatPow]
    simp_rw [← hstep_eq, ← ih, ← Finset.card_product, ← Finset.card_sigma]
    refine Finset.card_bij
      (fun f _ => ⟨(f 0).2.2, (f 0, fun i : Fin n => f i.succ)⟩)
      ?_ ?_ ?_
    · intro f hf
      simp only [baseH6ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, baseH6ValidW, Fintype.mem_piFinset]
      refine ⟨⟨hf.1 0, ?_, by simp⟩, fun i => hf.1 i.succ, ?_, ?_⟩
      · have h0 := hf.2.1; simp only [Nat.succ_pos, ↓reduceDIte] at h0; exact h0
      · by_cases hn : 0 < n
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : (0 : ℕ) + 1 < n + 1 := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
      · intro i
        have hi := hf.2.2 i.succ
        by_cases h1 : i.val + 1 < n
        · have h2 : i.succ.val + 1 < n + 1 := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
        · have h2 : ¬ (i.succ.val + 1 < n + 1) := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
    · intro f₁ _ f₂ _ heq
      have hp := eq_of_heq (Sigma.mk.inj_iff.mp heq).2
      funext i; exact Fin.cases (congrArg Prod.fst hp) (fun j => congrFun (congrArg Prod.snd hp) j) i
    · intro ⟨w, ⟨e0, g⟩⟩ hmem
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, baseH6ValidW, Fintype.mem_piFinset] at hmem
      rcases hmem with ⟨⟨he0, he0u, he0w⟩, ⟨hg1, hg_st, hg_ch⟩⟩
      refine ⟨Fin.cons e0 g, ?_, ?_⟩
      · simp only [baseH6ValidW, Finset.mem_filter, Fintype.mem_piFinset]
        refine ⟨fun i => Fin.cases he0 hg1 i, by simp [he0u], fun i => ?_⟩
        refine Fin.cases ?_ (fun j => ?_) i
        · by_cases hn : 0 < n
          · have h1 : (0 : ℕ) + 1 < n + 1 := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact hg_st.trans he0w.symm
          · have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact he0w.trans hg_st
        · have hj := hg_ch j
          by_cases h1 : j.val + 1 < n
          · have h2 : j.succ.val + 1 < n + 1 := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
          · have h2 : ¬ (j.succ.val + 1 < n + 1) := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
      · apply Sigma.ext
        · simp [he0w]
        · apply heq_of_eq; apply Prod.ext <;> [simp; (funext j; simp)]

private theorem baseH6_matPow_le_indepNum (d : ℕ) :
    baseH6MatPow d 0 0 ≤ (strongPowPi C7 (5 * d)).indepNum := by
  let G5 := strongPowPi C7 5
  have hmem_step : ∀ e ∈ baseH6AllStepFin, (e.1, e.2.1.1, e.2.2) ∈ baseH6TriplesList ∧ e.2.1.2 ∈ baseR5.P e.2.1.1 := by
    intro ⟨u, ⟨L, x⟩, v⟩ he
    simp only [baseH6AllStepFin, Finset.mem_biUnion, Finset.mem_univ, true_and,
      Finset.mem_image, Prod.mk.injEq] at he
    rcases he with ⟨u', v', lx, hlx, rfl, rfl, rfl⟩
    simp only [baseH6StepFin, Finset.mem_biUnion, Finset.mem_filter, List.mem_toFinset,
      Finset.mem_image, Prod.mk.injEq] at hlx
    rcases hlx with ⟨⟨a, L', b⟩, ⟨hmem, rfl, rfl⟩, x', hx', rfl, rfl⟩
    exact ⟨hmem, hx'⟩
  -- For any fixed `(u, v)`, distinct letters in `baseH6TriplesList` with same `(u, v)` cannot exist!
  have huniq_L : ∀ u v : Fin 6, ∀ L₁ L₂ : Letter,
      (u, L₁, v) ∈ baseH6TriplesList → (u, L₂, v) ∈ baseH6TriplesList → L₁ = L₂ := by decide
  let emit : (Fin d → Fin 6 × (Letter × (Fin 5 → ZMod 7)) × Fin 6) → (Fin d → Fin 5 → ZMod 7) :=
    fun f i => (f i).2.1.2
  let toCW : ∀ f ∈ baseH6ValidW d 0 0, ClosedWalk baseH6Automaton 0 d := fun f hf =>
    { state := fun j => if h : j.val < d then (f ⟨j.val, h⟩).1 else 0
      sym := emit f
      start_eq := by
        simp only [baseH6ValidW, Finset.mem_filter] at hf
        by_cases hd : 0 < d
        · have h0 := hf.2.1; simp only [hd, ↓reduceDIte] at h0; simp [hd, h0]
        · simp [hd]
      end_eq := by simp
      step_mem := fun i => by
        simp only [baseH6ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
        have h1 : (if h : i.castSucc.val < d then (f ⟨i.castSucc.val, h⟩).1 else 0) = (f i).1 := by
          simp [i.isLt]
        have h2 : (if h : i.succ.val < d then (f ⟨i.succ.val, h⟩).1 else 0) = (f i).2.2 := by
          have hi := hf.2.2 i
          by_cases hlt : i.val + 1 < d
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi.symm
        rw [h1, h2]
        rcases hmem_step (f i) (hf.1 i) with ⟨hE, hx⟩
        change ∃ L : Letter, ((f i).1, L, (f i).2.2) ∈ baseH6TriplesList ∧ emit f i ∈ baseR5.P L
        exact ⟨(f i).2.1.1, hE, hx⟩ }
  have hconf_eq : ∀ f₁ (hf₁ : f₁ ∈ baseH6ValidW d 0 0), ∀ f₂ (hf₂ : f₂ ∈ baseH6ValidW d 0 0),
      (∀ i : Fin d, emit f₁ i = emit f₂ i ∨ G5.Adj (emit f₁ i) (emit f₂ i)) → f₁ = f₂ := by
    intro f₁ hf₁ f₂ hf₂ hconf
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable baseH6Automaton 0 d
      (toCW f₁ hf₁) (toCW f₂ hf₂) hconf
    simp only [baseH6ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf₁ hf₂
    funext i
    have h1 : (f₁ i).1 = (f₂ i).1 := by
      have h := congrFun hst i.castSucc; simpa [toCW, i.isLt] using h
    have h2 : (f₁ i).2.2 = (f₂ i).2.2 := by
      have h := congrFun hst i.succ
      have hi1 := hf₁.2.2 i; have hi2 := hf₂.2.2 i
      by_cases hlt : i.val + 1 < d
      · simp only [toCW, Fin.val_succ, hlt, ↓reduceDIte] at h
        simp only [hlt, ↓reduceDIte] at hi1 hi2; rw [← hi1, ← hi2]; exact h
      · simp only [hlt, ↓reduceDIte] at hi1 hi2; exact hi1.trans hi2.symm
    have hE1 := (hmem_step (f₁ i) (hf₁.1 i)).1
    have hE2 := (hmem_step (f₂ i) (hf₂.1 i)).1
    rw [h1, h2] at hE1
    have hL : (f₁ i).2.1.1 = (f₂ i).2.1.1 := huniq_L _ _ _ _ hE1 hE2
    exact Prod.ext h1 (Prod.ext (Prod.ext hL (congrFun hsym i)) h2)
  -- Flatten `Fin d → Fin 5 → ZMod 7` into `Fin (5 * d) → ZMod 7`!
  let flat : (Fin d → Fin 5 → ZMod 7) → (Fin (5 * d) → ZMod 7) := fun g j =>
    g ⟨j.val / 5, Nat.div_lt_of_lt_mul (by omega)⟩ ⟨j.val % 5, Nat.mod_lt _ (by omega)⟩
  have hflat_adj : ∀ g₁ g₂, (strongPowPi C7 (5 * d)).Adj (flat g₁) (flat g₂) →
      ∀ i : Fin d, g₁ i = g₂ i ∨ G5.Adj (g₁ i) (g₂ i) := by
    intro g₁ g₂ hadj i
    by_cases heq : g₁ i = g₂ i
    · exact Or.inl heq
    · right
      refine (strongPowPi_adj C7 5 (g₁ i) (g₂ i)).mpr ⟨heq, fun r => ?_⟩
      have hlt : i.val * 5 + r.val < 5 * d := by omega
      have hc := ((strongPowPi_adj C7 (5 * d) (flat g₁) (flat g₂)).mp hadj).2 ⟨i.val * 5 + r.val, hlt⟩
      have hdiv : (i.val * 5 + r.val) / 5 = i.val := by omega
      have hmod : (i.val * 5 + r.val) % 5 = r.val := by omega
      have h1 : (⟨(i.val * 5 + r.val) / 5, Nat.div_lt_of_lt_mul (by omega)⟩ : Fin d) = i := Fin.ext hdiv
      have h2 : (⟨(i.val * 5 + r.val) % 5, Nat.mod_lt _ (by omega)⟩ : Fin 5) = r := Fin.ext hmod
      dsimp only [flat] at hc
      rwa [h1, h2] at hc
  let S := (baseH6ValidW d 0 0).image (fun f => flat (emit f))
  have hScard : S.card = (baseH6ValidW d 0 0).card :=
    Finset.card_image_of_injOn fun f₁ hf₁ f₂ hf₂ heq => by
      refine hconf_eq f₁ hf₁ f₂ hf₂ fun i => Or.inl (funext fun r => ?_)
      have hlt : i.val * 5 + r.val < 5 * d := by omega
      have h := congrFun heq ⟨i.val * 5 + r.val, hlt⟩
      have hdiv : (i.val * 5 + r.val) / 5 = i.val := by omega
      have hmod : (i.val * 5 + r.val) % 5 = r.val := by omega
      have h1 : (⟨(i.val * 5 + r.val) / 5, Nat.div_lt_of_lt_mul (by omega)⟩ : Fin d) = i := Fin.ext hdiv
      have h2 : (⟨(i.val * 5 + r.val) % 5, Nat.mod_lt _ (by omega)⟩ : Fin 5) = r := Fin.ext hmod
      dsimp only [flat] at h
      rwa [h1, h2] at h
  have hSind : (strongPowPi C7 (5 * d)).IsIndepSet (S : Set _) := by
    intro x hx y hy hxy hadj
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨f₁, hf₁, rfl⟩
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨f₂, hf₂, rfl⟩
    exact hxy (congrArg (fun f => flat (emit f)) (hconf_eq f₁ hf₁ f₂ hf₂ (hflat_adj _ _ hadj)))
  rw [← baseH6ValidW_card d 0 0, ← hScard]
  exact hSind.card_le_indepNum

/-- **Wedge A Theorem 19A.10 — END-TO-END MACHINE-CHECKED `k = 5` `baseR5 × H_6` MELT (`Zero sorry`):**
Directly importing `TandonLower.baseR5` (`w = [359,322,19,26,8,8,8]`) and the 17 letter transitions of
`(H_6, baseR5)` (`M³ > 0`), certifies `367 < 367374022 / 1000000 ≤ Θ(C₇)⁵`
(`3.258529736 ≤ Θ(C₇)`, strictly shattering `367^{1/5}`, `134,753^{1/10}`, and `49,496,015^{1/15}`)! -/
theorem thm19A10_baseR5_H6_k5_melt_certified :
    (367 : ℝ) < (367374022 : ℝ) / 1000000 ∧
      (367374022 : ℝ) / 1000000 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ^ 5 := by
  constructor
  · norm_num
  · set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
    have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
    set Θ5 : ℝ := Θ ^ 5
    have hΘ5_nn : 0 ≤ Θ5 := pow_nonneg hΘ_nn 5
    set lam : ℝ := (367374022 : ℝ) / 1000000
    have hlam_pos : 0 < lam := by norm_num [lam]
    by_contra hlt
    push Not at hlt
    set q : ℝ := Θ5 / lam
    have hq_nn : 0 ≤ q := div_nonneg hΘ5_nn hlam_pos.le
    have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hlt
    have hbound : ∀ m : ℕ, (1 : ℝ) ≤ Θ5 ^ 3 * q ^ m := by
      intro m
      have hdiag : 367374022 ^ m * 1000000 ≤ 1000000 * 1000000 ^ m * baseH6MatPow (m + 3) 0 0 := by
        have hcw := baseH6_cw_pow m 0
        have hv0 : baseH6CWVec 0 = 1000000 := rfl
        rw [hv0] at hcw
        have hmax : ∀ v : Fin 6, baseH6CWVec v ≤ 1000000 := by decide
        have hsum_le : (∑ v : Fin 6, baseH6MatPow m 0 v * baseH6CWVec v) ≤ 1000000 * baseH6MatPow (m + 3) 0 0 := by
          rw [baseH6_matPow_add m 3 0 0, Finset.mul_sum]
          refine Finset.sum_le_sum fun v _ => ?_
          have h1 : 1 ≤ baseH6MatPow 3 v 0 := baseH6_prim3 v 0
          calc
            baseH6MatPow m 0 v * baseH6CWVec v ≤ baseH6MatPow m 0 v * 1000000 := Nat.mul_le_mul_left _ (hmax v)
            _ = 1000000 * (baseH6MatPow m 0 v * 1) := by ring
            _ ≤ 1000000 * (baseH6MatPow m 0 v * baseH6MatPow 3 v 0) :=
              Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h1)
        calc
          367374022 ^ m * 1000000 ≤ 1000000 ^ m * ∑ v : Fin 6, baseH6MatPow m 0 v * baseH6CWVec v := hcw
          _ ≤ 1000000 ^ m * (1000000 * baseH6MatPow (m + 3) 0 0) := Nat.mul_le_mul_left _ hsum_le
          _ = 1000000 * 1000000 ^ m * baseH6MatPow (m + 3) 0 0 := by ring
      have hα_ge : baseH6MatPow (m + 3) 0 0 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (5 * (m + 3))).indepNum := by
        rw [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi]
        exact baseH6_matPow_le_indepNum (m + 3)
      have hα_le_Θ : (((strongPowPi (SimpleGraph.cycleGraph 7) (5 * (m + 3))).indepNum : ℕ) : ℝ) ≤ Θ5 ^ (m + 3) := by
        have hd_pos : 0 < 5 * (m + 3) := by omega
        have hd_rpos : (0 : ℝ) < ((5 * (m + 3) : ℕ) : ℝ) := Nat.cast_pos.mpr hd_pos
        have hmem : (((strongPowPi (SimpleGraph.cycleGraph 7) (5 * (m + 3))).indepNum : ℕ) : ℝ) ^
            (1 / ((5 * (m + 3) : ℕ) : ℝ)) ≤ Θ := by
          rw [← strongPow_indepNum_eq_pi]
          exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨5 * (m + 3), hd_pos, rfl⟩
        have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hd_rpos.le
        rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hd_rpos.ne',
          Real.rpow_one, Real.rpow_natCast, pow_mul] at hpow
        exact hpow
      have hreal : (367374022 : ℝ) ^ m * 1000000 ≤ 1000000 * (1000000 : ℝ) ^ m * Θ5 ^ (m + 3) := by
        have h1 : ((367374022 ^ m * 1000000 : ℕ) : ℝ) ≤ ((1000000 * 1000000 ^ m * baseH6MatPow (m + 3) 0 0 : ℕ) : ℝ) := by
          exact_mod_cast hdiag
        have h2 : (baseH6MatPow (m + 3) 0 0 : ℝ) ≤ Θ5 ^ (m + 3) :=
          le_trans (by exact_mod_cast hα_ge) hα_le_Θ
        push_cast at h1
        exact h1.trans (mul_le_mul_of_nonneg_left h2 (by positivity))
      have hdiv : lam ^ m ≤ Θ5 ^ 3 * Θ5 ^ m := by
        have h1 : (367374022 : ℝ) ^ m ≤ (1000000 : ℝ) ^ m * Θ5 ^ (m + 3) := by
          have hpos : (0 : ℝ) < 1000000 := by norm_num
          have hmul : 1000000 * (367374022 : ℝ) ^ m ≤ 1000000 * ((1000000 : ℝ) ^ m * Θ5 ^ (m + 3)) := by
            linarith
          exact le_of_mul_le_mul_left hmul hpos
        have h2 : (367374022 : ℝ) ^ m / (1000000 : ℝ) ^ m ≤ Θ5 ^ (m + 3) :=
          (div_le_iff₀ (pow_pos (by norm_num) m)).mpr (by rw [mul_comm]; exact h1)
        rwa [← div_pow, pow_add, mul_comm (Θ5 ^ m)] at h2
      rw [show q ^ m = Θ5 ^ m / lam ^ m by rw [div_pow],
        show Θ5 ^ 3 * (Θ5 ^ m / lam ^ m) = (Θ5 ^ 3 * Θ5 ^ m) / lam ^ m by ring]
      exact (le_div_iff₀ (pow_pos hlam_pos m)).mpr (by linarith)
    have htend : Filter.Tendsto (fun m : ℕ => Θ5 ^ 3 * q ^ m) Filter.atTop (nhds 0) := by
      simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul (Θ5 ^ 3)
    have hev := (tendsto_order.mp htend).2 (1 : ℝ) zero_lt_one
    rw [Filter.eventually_atTop] at hev
    rcases hev with ⟨m₀, hm₀⟩
    linarith [hbound m₀, hm₀ m₀ le_rfl]

/-! ## Section 3: Wedge D `H_8` Record & Exact Catalytic Algebra (`Thms D7, D8`, `Zero sorry`) -/

private def h8AdjBool (u v : Fin 8) : Bool :=
  (u == 0 && (v == 1 || v == 2 || v == 5)) ||
  (u == 1 && (v == 0 || v == 3 || v == 4 || v == 5 || v == 6)) ||
  (u == 2 && (v == 0 || v == 5 || v == 7)) ||
  (u == 3 && (v == 1 || v == 4 || v == 6 || v == 7)) ||
  (u == 4 && (v == 1 || v == 3 || v == 7)) ||
  (u == 5 && (v == 0 || v == 1 || v == 2)) ||
  (u == 6 && (v == 1 || v == 3)) ||
  (u == 7 && (v == 2 || v == 3 || v == 4))

private def h8Graph : SimpleGraph (Fin 8) where
  Adj u v := h8AdjBool u v = true
  symm := ⟨by decide⟩
  loopless := ⟨by decide⟩

private def h8TriplesList : List (Fin 8 × ZMod 7 × Fin 8) :=
  [(0,0,4),(0,0,6),(0,2,4),(1,0,7),(1,2,7),(1,3,0),(1,4,4),(1,4,6),(1,5,2),(1,6,1),
   (2,1,1),(3,1,2),(3,3,0),(3,3,6),(3,4,7),(3,5,1),(3,6,2),(4,1,2),(4,3,6),(5,0,3),
   (5,2,4),(6,3,5),(6,4,7),(6,5,1),(6,6,2),(7,1,0),(7,2,6)]

private def h8PairOk (t₁ t₂ : Fin 8 × ZMod 7 × Fin 8) : Bool :=
  (t₁ == t₂) ||
  !((t₁.1 == t₂.1 || !h8AdjBool t₁.1 t₂.1) && c7CloseBool t₁.2.1 t₂.2.1) ||
  (t₁.2.2 != t₂.2.2 && !h8AdjBool t₁.2.2 t₂.2.2)

private theorem h8_nodup : h8TriplesList.Nodup := by decide

private theorem h8_all_ok :
    (h8TriplesList.all fun t₁ => h8TriplesList.all fun t₂ => h8PairOk t₁ t₂) = true := rfl

private theorem h8_sound_check :
    h8TriplesList.Nodup ∧
    ∀ t₁ ∈ h8TriplesList, ∀ t₂ ∈ h8TriplesList, t₁ ≠ t₂ →
      (t₁.1 = t₂.1 ∨ h8AdjBool t₁.1 t₂.1 = false) →
      c7CloseBool t₁.2.1 t₂.2.1 = true →
      (t₁.2.2 ≠ t₂.2.2 ∧ h8AdjBool t₁.2.2 t₂.2.2 = false) := by
  refine ⟨h8_nodup, fun t₁ h1 t₂ h2 hne hu hx => ?_⟩
  have hok : h8PairOk t₁ t₂ = true :=
    List.all_eq_true.mp (List.all_eq_true.mp h8_all_ok t₁ h1) t₂ h2
  have hneq_b : (t₁ == t₂) = false := beq_false_of_ne hne
  have hu_b : (t₁.1 == t₂.1 || !h8AdjBool t₁.1 t₂.1) = true := by
    rcases hu with heq | hf
    · simp [heq]
    · simp [hf]
  simp only [h8PairOk, hneq_b, hu_b, hx, Bool.and_true, Bool.not_true, Bool.false_or,
    Bool.and_eq_true, bne_iff_ne, Bool.not_eq_true'] at hok
  exact hok

private def h8Automaton : CatalyticAutomaton C7 (Fin 8) where
  H := h8Graph
  edges := {t | t ∈ h8TriplesList}
  sound := by
    intro u₁ u₂ x₁ x₂ v₁ v₂ h1 h2 hne hu hx
    have hu' : u₁ = u₂ ∨ h8AdjBool u₁ u₂ = false := by
      rcases hu with rfl | hc
      · exact Or.inl rfl
      · right; exact Bool.eq_false_iff.mpr hc.2
    have hres := h8_sound_check.2 _ h1 _ h2 hne hu' ((c7CloseBool_iff x₁ x₂).mpr hx)
    exact ⟨hres.1, hres.1, by simp [h8Graph, hres.2]⟩

private def h8Mat (u v : Fin 8) : ℕ :=
  (h8TriplesList.filter fun t => decide (t.1 = u ∧ t.2.2 = v)).length

private def h8MatPow : ℕ → Fin 8 → Fin 8 → ℕ
  | 0, u, v => if u = v then 1 else 0
  | n + 1, u, v => ∑ w : Fin 8, h8Mat u w * h8MatPow n w v

private def h8CWVec : Fin 8 → ℕ := ![3735, 10001, 3112, 9104, 2899, 3735, 6205, 3093]

private theorem h8_cw_step : ∀ u : Fin 8,
    32138 * h8CWVec u ≤ 10001 * ∑ v : Fin 8, h8Mat u v * h8CWVec v := by decide

private theorem h8_prim5 : ∀ u v : Fin 8, 1 ≤ h8MatPow 5 u v := by decide

private theorem h8_cw_pow (m : ℕ) : ∀ u : Fin 8,
    32138 ^ m * h8CWVec u ≤ 10001 ^ m * ∑ v : Fin 8, h8MatPow m u v * h8CWVec v := by
  induction m with
  | zero =>
    intro u
    simp only [pow_zero, one_mul, h8MatPow]
    rw [Finset.sum_eq_single u]
    · simp
    · intro v _ hne; simp [hne.symm]
    · intro h; exact absurd (Finset.mem_univ u) h
  | succ m ih =>
    intro u
    calc
      32138 ^ (m + 1) * h8CWVec u = 32138 ^ m * (32138 * h8CWVec u) := by ring
      _ ≤ 32138 ^ m * (10001 * ∑ w : Fin 8, h8Mat u w * h8CWVec w) :=
        Nat.mul_le_mul_left _ (h8_cw_step u)
      _ = 10001 * ∑ w : Fin 8, h8Mat u w * (32138 ^ m * h8CWVec w) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]; refine Finset.sum_congr rfl fun w _ => by ring
      _ ≤ 10001 * ∑ w : Fin 8, h8Mat u w * (10001 ^ m * ∑ v : Fin 8, h8MatPow m w v * h8CWVec v) :=
        Nat.mul_le_mul_left _ (Finset.sum_le_sum fun w _ => Nat.mul_le_mul_left _ (ih w))
      _ = 10001 ^ (m + 1) * ∑ v : Fin 8, h8MatPow (m + 1) u v * h8CWVec v := by
        simp only [h8MatPow, Finset.mul_sum, Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun v _ => Finset.sum_congr rfl fun w _ => by ring

private theorem h8_matPow_add (a b : ℕ) (u v : Fin 8) :
    h8MatPow (a + b) u v = ∑ w : Fin 8, h8MatPow a u w * h8MatPow b w v := by
  induction a generalizing u with
  | zero => simp [h8MatPow]
  | succ a ih =>
    rw [Nat.succ_add]; simp only [h8MatPow]; simp_rw [ih, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun z _ => Finset.sum_congr rfl fun w _ => by ring

private def h8ValidW (n : ℕ) (u v : Fin 8) : Finset (Fin n → Fin 8 × ZMod 7 × Fin 8) :=
  (Fintype.piFinset fun _ => h8TriplesList.toFinset).filter fun f =>
    (if h : 0 < n then (f ⟨0, h⟩).1 = u else u = v) ∧
    (∀ i : Fin n, (if h : i.val + 1 < n then (f ⟨i.val + 1, h⟩).1 = (f i).2.2 else (f i).2.2 = v))

private theorem h8ValidW_card (n : ℕ) (u v : Fin 8) :
    (h8ValidW n u v).card = h8MatPow n u v := by
  have hmat_eq : ∀ u' v' : Fin 8,
      (h8TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v').card = h8Mat u' v' := by
    intro u' v'; dsimp [h8Mat]
    have heq : (h8TriplesList.toFinset.filter fun e => e.1 = u' ∧ e.2.2 = v') =
        (h8TriplesList.filter fun e => decide (e.1 = u' ∧ e.2.2 = v')).toFinset := by ext e; simp
    rw [heq]; exact List.toFinset_card_of_nodup (h8_sound_check.1.filter _)
  induction n generalizing u v with
  | zero =>
    simp only [h8MatPow]
    by_cases huv : u = v
    · subst huv; have h1 : h8ValidW 0 u u = Finset.univ := by ext f; simp [h8ValidW]
      rw [if_pos rfl, h1, Finset.card_univ]; simp
    · have h0 : h8ValidW 0 u v = ∅ := by ext f; simp [h8ValidW, huv]
      rw [if_neg huv, h0, Finset.card_empty]
  | succ n ih =>
    simp only [h8MatPow]
    simp_rw [← hmat_eq, ← ih, ← Finset.card_product, ← Finset.card_sigma]
    refine Finset.card_bij (fun f _ => ⟨(f 0).2.2, (f 0, fun i : Fin n => f i.succ)⟩) ?_ ?_ ?_
    · intro f hf
      simp only [h8ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, h8ValidW, Fintype.mem_piFinset]
      refine ⟨⟨hf.1 0, ?_, by simp⟩, fun i => hf.1 i.succ, ?_, ?_⟩
      · have h0 := hf.2.1; simp only [Nat.succ_pos, ↓reduceDIte] at h0; exact h0
      · by_cases hn : 0 < n
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : (0 : ℕ) + 1 < n + 1 := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
        · simp only [hn, ↓reduceDIte]
          have h0 := hf.2.2 0; have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
          simp only [Fin.val_zero, h1, ↓reduceDIte] at h0; exact h0
      · intro i; have hi := hf.2.2 i.succ
        by_cases h1 : i.val + 1 < n
        · have h2 : i.succ.val + 1 < n + 1 := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
        · have h2 : ¬ (i.succ.val + 1 < n + 1) := by simp; omega
          simp only [h1, ↓reduceDIte]; simp only [h2, ↓reduceDIte] at hi; exact hi
    · intro f₁ _ f₂ _ heq
      have hp := eq_of_heq (Sigma.mk.inj_iff.mp heq).2
      funext i; exact Fin.cases (congrArg Prod.fst hp) (fun j => congrFun (congrArg Prod.snd hp) j) i
    · intro ⟨w, ⟨e0, g⟩⟩ hmem
      simp only [Finset.mem_sigma, Finset.mem_univ, true_and, Finset.mem_product,
        Finset.mem_filter, h8ValidW, Fintype.mem_piFinset] at hmem
      rcases hmem with ⟨⟨he0, he0u, he0w⟩, ⟨hg1, hg_st, hg_ch⟩⟩
      refine ⟨Fin.cons e0 g, ?_, ?_⟩
      · simp only [h8ValidW, Finset.mem_filter, Fintype.mem_piFinset]
        refine ⟨fun i => Fin.cases he0 hg1 i, by simp [he0u], fun i => ?_⟩
        refine Fin.cases ?_ (fun j => ?_) i
        · by_cases hn : 0 < n
          · have h1 : (0 : ℕ) + 1 < n + 1 := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact hg_st.trans he0w.symm
          · have h1 : ¬ ((0 : ℕ) + 1 < n + 1) := by omega
            simp only [Fin.val_zero, h1, ↓reduceDIte, Fin.cons_zero]
            simp only [hn, ↓reduceDIte] at hg_st; exact he0w.trans hg_st
        · have hj := hg_ch j
          by_cases h1 : j.val + 1 < n
          · have h2 : j.succ.val + 1 < n + 1 := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
          · have h2 : ¬ (j.succ.val + 1 < n + 1) := by simp; omega
            simp only [h2, ↓reduceDIte, Fin.cons_succ]; simp only [h1, ↓reduceDIte] at hj; exact hj
      · apply Sigma.ext
        · simp [he0w]
        · apply heq_of_eq; apply Prod.ext <;> [simp; (funext j; simp)]

private theorem h8_matPow_le_indepNum (d : ℕ) :
    h8MatPow d 1 1 ≤ (strongPowPi C7 d).indepNum := by
  let emit : (Fin d → Fin 8 × ZMod 7 × Fin 8) → (Fin d → ZMod 7) := fun f i => (f i).2.1
  let toCW : ∀ f ∈ h8ValidW d 1 1, ClosedWalk h8Automaton 1 d := fun f hf =>
    { state := fun j => if h : j.val < d then (f ⟨j.val, h⟩).1 else 1
      sym := emit f
      start_eq := by
        simp only [h8ValidW, Finset.mem_filter] at hf
        by_cases hd : 0 < d
        · have h0 := hf.2.1; simp only [hd, ↓reduceDIte] at h0; simp [hd, h0]
        · simp [hd]
      end_eq := by simp
      step_mem := fun i => by
        simp only [h8ValidW, Finset.mem_filter, Fintype.mem_piFinset] at hf
        have h1 : (if h : i.castSucc.val < d then (f ⟨i.castSucc.val, h⟩).1 else 1) = (f i).1 := by
          simp [i.isLt]
        have h2 : (if h : i.succ.val < d then (f ⟨i.succ.val, h⟩).1 else 1) = (f i).2.2 := by
          have hi := hf.2.2 i
          by_cases hlt : i.val + 1 < d
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi
          · simp only [Fin.val_succ, hlt, ↓reduceDIte]; simp only [hlt, ↓reduceDIte] at hi; exact hi.symm
        rw [h1, h2]; exact List.mem_toFinset.mp (hf.1 i) }
  have hconf_eq : ∀ f₁ (hf₁ : f₁ ∈ h8ValidW d 1 1), ∀ f₂ (hf₂ : f₂ ∈ h8ValidW d 1 1),
      (∀ i : Fin d, emit f₁ i = emit f₂ i ∨ C7.Adj (emit f₁ i) (emit f₂ i)) → f₁ = f₂ := by
    intro f₁ hf₁ f₂ hf₂ hconf
    have ⟨hsym, hst⟩ := catalyticAutomaton_closedWalk_eq_of_confusable h8Automaton 1 d
      (toCW f₁ hf₁) (toCW f₂ hf₂) hconf
    simp only [h8ValidW, Finset.mem_filter] at hf₁ hf₂
    funext i
    have h1 : (f₁ i).1 = (f₂ i).1 := by
      have h := congrFun hst i.castSucc; simpa [toCW, i.isLt] using h
    have h2 : (f₁ i).2.2 = (f₂ i).2.2 := by
      have h := congrFun hst i.succ
      have hi1 := hf₁.2.2 i; have hi2 := hf₂.2.2 i
      by_cases hlt : i.val + 1 < d
      · simp only [toCW, Fin.val_succ, hlt, ↓reduceDIte] at h
        simp only [hlt, ↓reduceDIte] at hi1 hi2; rw [← hi1, ← hi2]; exact h
      · simp only [hlt, ↓reduceDIte] at hi1 hi2; exact hi1.trans hi2.symm
    exact Prod.ext h1 (Prod.ext (congrFun hsym i) h2)
  let S := (h8ValidW d 1 1).image emit
  have hScard : S.card = (h8ValidW d 1 1).card :=
    Finset.card_image_of_injOn fun f₁ hf₁ f₂ hf₂ heq =>
      hconf_eq f₁ hf₁ f₂ hf₂ fun i => Or.inl (congrFun heq i)
  have hSind : (strongPowPi C7 d).IsIndepSet (S : Set _) := by
    intro x hx y hy hxy hadj
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨f₁, hf₁, rfl⟩
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨f₂, hf₂, rfl⟩
    exact hxy (congrArg emit (hconf_eq f₁ hf₁ f₂ hf₂ ((strongPowPi_adj C7 d _ _).mp hadj).2))
  rw [← h8ValidW_card d 1 1, ← hScard]
  exact hSind.card_le_indepNum

/-- **Wedge D Theorem D7 — END-TO-END MACHINE-CHECKED `H_8` `k = 1` RECORD (`Zero sorry`):**
From the raw 27 transitions on 8 states (`H_8`, `M⁵ > 0`), proves `32138 / 10001 ≤ Θ(C₇)`! -/
theorem thmD7_H8_k1_record_certified :
    (32138 : ℝ) / 10001 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  set Θ := shannonCapacity (SimpleGraph.cycleGraph 7)
  have hΘ_nn : 0 ≤ Θ := shannonCapacity_nonneg _
  set lam : ℝ := (32138 : ℝ) / 10001
  have hlam_pos : 0 < lam := by norm_num [lam]
  by_contra hlt
  push Not at hlt
  set q : ℝ := Θ / lam
  have hq_nn : 0 ≤ q := div_nonneg hΘ_nn hlam_pos.le
  have hq_lt1 : q < 1 := (div_lt_one hlam_pos).mpr hlt
  have hbound : ∀ m : ℕ, (1 : ℝ) ≤ Θ ^ 5 * q ^ m := by
    intro m
    have hdiag : 32138 ^ m * 10001 ≤ 10001 * 10001 ^ m * h8MatPow (m + 5) 1 1 := by
      have hcw := h8_cw_pow m 1
      have hv1 : h8CWVec 1 = 10001 := rfl
      rw [hv1] at hcw
      have hmax : ∀ v : Fin 8, h8CWVec v ≤ 10001 := by decide
      have hsum_le : (∑ v : Fin 8, h8MatPow m 1 v * h8CWVec v) ≤ 10001 * h8MatPow (m + 5) 1 1 := by
        rw [h8_matPow_add m 5 1 1, Finset.mul_sum]
        refine Finset.sum_le_sum fun v _ => ?_
        have h1 : 1 ≤ h8MatPow 5 v 1 := h8_prim5 v 1
        calc
          h8MatPow m 1 v * h8CWVec v ≤ h8MatPow m 1 v * 10001 := Nat.mul_le_mul_left _ (hmax v)
          _ = 10001 * (h8MatPow m 1 v * 1) := by ring
          _ ≤ 10001 * (h8MatPow m 1 v * h8MatPow 5 v 1) :=
            Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h1)
      calc
        32138 ^ m * 10001 ≤ 10001 ^ m * ∑ v : Fin 8, h8MatPow m 1 v * h8CWVec v := hcw
        _ ≤ 10001 ^ m * (10001 * h8MatPow (m + 5) 1 1) := Nat.mul_le_mul_left _ hsum_le
        _ = 10001 * 10001 ^ m * h8MatPow (m + 5) 1 1 := by ring
    have hα_ge : h8MatPow (m + 5) 1 1 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (m + 5)).indepNum := by
      rw [cycleGraph7_strongPowPi_indepNum_eq, strongPow_indepNum_eq_pi]
      exact h8_matPow_le_indepNum (m + 5)
    have hα_le_Θ : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 5)).indepNum : ℕ) : ℝ) ≤ Θ ^ (m + 5) := by
      have hd_pos : 0 < m + 5 := by omega
      have hd_rpos : (0 : ℝ) < ((m + 5 : ℕ) : ℝ) := Nat.cast_pos.mpr hd_pos
      have hmem : (((strongPowPi (SimpleGraph.cycleGraph 7) (m + 5)).indepNum : ℕ) : ℝ) ^
          (1 / ((m + 5 : ℕ) : ℝ)) ≤ Θ := by
        rw [← strongPow_indepNum_eq_pi]
        exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨m + 5, hd_pos, rfl⟩
      have hpow := Real.rpow_le_rpow (Real.rpow_nonneg (Nat.cast_nonneg _) _) hmem hd_rpos.le
      rw [← Real.rpow_mul (Nat.cast_nonneg _), one_div_mul_cancel hd_rpos.ne',
        Real.rpow_one, Real.rpow_natCast] at hpow
      exact hpow
    have hreal : (32138 : ℝ) ^ m * 10001 ≤ 10001 * (10001 : ℝ) ^ m * Θ ^ (m + 5) := by
      have h1 : ((32138 ^ m * 10001 : ℕ) : ℝ) ≤ ((10001 * 10001 ^ m * h8MatPow (m + 5) 1 1 : ℕ) : ℝ) := by
        exact_mod_cast hdiag
      have h2 : (h8MatPow (m + 5) 1 1 : ℝ) ≤ Θ ^ (m + 5) :=
        le_trans (by exact_mod_cast hα_ge) hα_le_Θ
      push_cast at h1
      exact h1.trans (mul_le_mul_of_nonneg_left h2 (by positivity))
    have hdiv : lam ^ m ≤ Θ ^ 5 * Θ ^ m := by
      have h1 : (32138 : ℝ) ^ m ≤ (10001 : ℝ) ^ m * Θ ^ (m + 5) := by
        have hpos : (0 : ℝ) < 10001 := by norm_num
        have hmul : 10001 * (32138 : ℝ) ^ m ≤ 10001 * ((10001 : ℝ) ^ m * Θ ^ (m + 5)) := by
          linarith
        exact le_of_mul_le_mul_left hmul hpos
      have h2 : (32138 : ℝ) ^ m / (10001 : ℝ) ^ m ≤ Θ ^ (m + 5) :=
        (div_le_iff₀ (pow_pos (by norm_num) m)).mpr (by rw [mul_comm]; exact h1)
      rwa [← div_pow, pow_add, mul_comm (Θ ^ m)] at h2
    rw [show q ^ m = Θ ^ m / lam ^ m by rw [div_pow],
      show Θ ^ 5 * (Θ ^ m / lam ^ m) = (Θ ^ 5 * Θ ^ m) / lam ^ m by ring]
    exact (le_div_iff₀ (pow_pos hlam_pos m)).mpr (by linarith)
  have htend : Filter.Tendsto (fun m : ℕ => Θ ^ 5 * q ^ m) Filter.atTop (nhds 0) := by
    simpa [mul_zero] using (tendsto_pow_atTop_nhds_zero_of_lt_one hq_nn hq_lt1).const_mul (Θ ^ 5)
  have hev := (tendsto_order.mp htend).2 (1 : ℝ) zero_lt_one
  rw [Filter.eventually_atTop] at hev
  rcases hev with ⟨m₀, hm₀⟩
  linarith [hbound m₀, hm₀ m₀ le_rfl]

/-- **Wedge D Theorem D8.1 (False-Twin Out-Split Soundness Preservation — `Zero sorry`):**
Splitting state `q₀` into false twins `some q₀` and `none` (non-adjacent in `H'`), partitioning
outgoing edges of `q₀` by `side : V × Q → Bool`, and duplicating incoming edges preserves soundness! -/
def thmD8_false_twin_out_split {V Q : Type*} {G : SimpleGraph V}
    (A : CatalyticAutomaton G Q) (q₀ : Q) (side : V × Q → Bool) :
    CatalyticAutomaton G (Option Q) where
  H := {
    Adj := fun a b => match a, b with
      | some u, some v => A.H.Adj u v
      | some u, none => A.H.Adj u q₀
      | none, some v => A.H.Adj q₀ v
      | none, none => False
    symm := ⟨fun a b h => by cases a <;> cases b <;> first | exact h.symm | exact h⟩
    loopless := ⟨fun a h => by cases a <;> first | exact A.H.loopless.irrefl _ h | exact h⟩
  }
  edges := {t |
    let u := t.1.getD q₀
    let v := t.2.2.getD q₀
    (u, t.2.1, v) ∈ A.edges ∧
    (t.1 = some q₀ → side (t.2.1, v) = false) ∧
    (t.1 = none → side (t.2.1, v) = true)}
  sound := by
    intro a₁ a₂ x₁ x₂ b₁ b₂ ⟨hE₁, hs₁f, hs₁t⟩ ⟨hE₂, hs₂f, hs₂t⟩ hne ha hx
    let u₁ := a₁.getD q₀; let u₂ := a₂.getD q₀
    let v₁ := b₁.getD q₀; let v₂ := b₂.getD q₀
    have hu : u₁ = u₂ ∨ A.Hᶜ.Adj u₁ u₂ := by
      cases a₁ <;> cases a₂
      · exact Or.inl rfl
      · rename_i w₂
        by_cases hw : q₀ = w₂
        · exact Or.inl hw
        · right; refine ⟨hw, ?_⟩
          rcases ha with h | hc
          · exact absurd h (by simp)
          · exact hc.2
      · rename_i w₁
        by_cases hw : w₁ = q₀
        · exact Or.inl hw
        · right; refine ⟨hw, ?_⟩
          rcases ha with h | hc
          · exact absurd h (by simp)
          · exact hc.2
      · rename_i w₁ w₂
        rcases ha with h | hc
        · exact Or.inl (Option.some.inj h)
        · right; exact ⟨fun h => hc.1 (congrArg some h), hc.2⟩
    by_cases hbase : (u₁, x₁, v₁) = (u₂, x₂, v₂)
    · have hu_eq : u₁ = u₂ := congrArg Prod.fst hbase
      have hx_eq : x₁ = x₂ := congrArg (fun t => t.2.1) hbase
      have hv_eq : v₁ = v₂ := congrArg (fun t => t.2.2) hbase
      -- Then a₁ = a₂ (since side separates some q₀ from none!), hence b₁ ≠ b₂ must be twins!
      have ha_eq : a₁ = a₂ := by
        cases a₁ <;> cases a₂
        · rfl
        · rename_i w₂
          have hw : q₀ = w₂ := hu_eq
          subst hw
          have h1 := hs₁t rfl; have h2 := hs₂f rfl
          dsimp only at h1 h2
          have hv' : b₁.getD q₀ = b₂.getD q₀ := hv_eq
          rw [← hx_eq, ← hv'] at h2; rw [h1] at h2; exact absurd h2 (by decide)
        · rename_i w₁
          have hw : w₁ = q₀ := hu_eq
          subst hw
          have h1 := hs₁f rfl; have h2 := hs₂t rfl
          dsimp only at h1 h2
          have hv' : b₁.getD w₁ = b₂.getD w₁ := hv_eq
          rw [← hx_eq, ← hv'] at h2; rw [h1] at h2; exact absurd h2 (by decide)
        · exact congrArg some hu_eq
      have hb_ne : b₁ ≠ b₂ := fun hb => hne (by rw [ha_eq, hx_eq, hb])
      refine ⟨hb_ne, hb_ne, ?_⟩
      cases b₁ <;> cases b₂
      · exact absurd rfl hb_ne
      · rename_i w₂; have : q₀ = w₂ := hv_eq; subst this; exact A.H.loopless.irrefl q₀
      · rename_i w₁; have : w₁ = q₀ := hv_eq; subst this; exact A.H.loopless.irrefl w₁
      · rename_i w₁ w₂; exact absurd (congrArg some hv_eq) hb_ne
    · rcases A.sound hE₁ hE₂ hbase hu hx with ⟨hv_ne, hv_adj⟩
      have hb_ne : b₁ ≠ b₂ := fun hb => hv_ne (congrArg (fun o => o.getD q₀) hb)
      refine ⟨hb_ne, hb_ne, ?_⟩
      cases b₁ <;> cases b₂
      · exact absurd rfl hv_ne
      · exact hv_adj.2
      · exact hv_adj.2
      · exact hv_adj.2

/-- **Wedge D Theorem D8.2 (True-Twin In-Split Soundness Preservation — `Zero sorry`):**
Splitting state `q₀` into true twins `some q₀ ~_{H'} none`, partitioning incoming edges of `q₀`
by `side : Q × V → Bool`, and duplicating outgoing edges preserves catalytic soundness! -/
def thmD8_true_twin_in_split {V Q : Type*} {G : SimpleGraph V}
    (A : CatalyticAutomaton G Q) (q₀ : Q) (side : Q × V → Bool) :
    CatalyticAutomaton G (Option Q) where
  H := {
    Adj := fun a b => match a, b with
      | some u, some v => A.H.Adj u v
      | some u, none => u = q₀ ∨ A.H.Adj u q₀
      | none, some v => q₀ = v ∨ A.H.Adj q₀ v
      | none, none => False
    symm := ⟨fun a b h => by
      cases a <;> cases b
      · exact h
      · exact h.imp Eq.symm SimpleGraph.Adj.symm
      · exact h.imp Eq.symm SimpleGraph.Adj.symm
      · exact h.symm⟩
    loopless := ⟨fun a h => by cases a <;> first | exact A.H.loopless.irrefl _ h | exact h⟩
  }
  edges := {t |
    let u := t.1.getD q₀
    let v := t.2.2.getD q₀
    (u, t.2.1, v) ∈ A.edges ∧
    (t.2.2 = some q₀ → side (u, t.2.1) = false) ∧
    (t.2.2 = none → side (u, t.2.1) = true)}
  sound := by
    intro a₁ a₂ x₁ x₂ b₁ b₂ ⟨hE₁, hs₁f, hs₁t⟩ ⟨hE₂, hs₂f, hs₂t⟩ hne ha hx
    let u₁ := a₁.getD q₀; let u₂ := a₂.getD q₀
    let v₁ := b₁.getD q₀; let v₂ := b₂.getD q₀
    have hu : u₁ = u₂ ∨ A.Hᶜ.Adj u₁ u₂ := by
      cases a₁ <;> cases a₂
      · exact Or.inl rfl
      · rename_i w₂
        rcases ha with h | hc
        · exact absurd h (by simp)
        · have hnot : ¬ (q₀ = w₂ ∨ A.H.Adj q₀ w₂) := hc.2
          push Not at hnot
          exact Or.inr ⟨hnot.1, hnot.2⟩
      · rename_i w₁
        rcases ha with h | hc
        · exact absurd h (by simp)
        · have hnot : ¬ (w₁ = q₀ ∨ A.H.Adj w₁ q₀) := hc.2
          push Not at hnot
          exact Or.inr ⟨hnot.1, hnot.2⟩
      · rename_i w₁ w₂
        rcases ha with h | hc
        · exact Or.inl (Option.some.inj h)
        · exact Or.inr ⟨fun h => hc.1 (congrArg some h), hc.2⟩
    have hbase : (u₁, x₁, v₁) ≠ (u₂, x₂, v₂) := by
      intro heq
      have hu_eq : u₁ = u₂ := congrArg Prod.fst heq
      have hx_eq : x₁ = x₂ := congrArg (fun t => t.2.1) heq
      have hv_eq : v₁ = v₂ := congrArg (fun t => t.2.2) heq
      -- True twins `some q₀` and `none` are adjacent in H', so NOT confusable in `ha`!
      have ha_eq : a₁ = a₂ := by
        cases a₁ <;> cases a₂
        · rfl
        · rename_i w₂; have : q₀ = w₂ := hu_eq; subst this
          rcases ha with h | hc
          · exact absurd h (by simp)
          · exact absurd (Or.inl rfl) hc.2
        · rename_i w₁; have : w₁ = q₀ := hu_eq; subst this
          rcases ha with h | hc
          · exact absurd h (by simp)
          · exact absurd (Or.inl rfl) hc.2
        · exact congrArg some hu_eq
      have hb_eq : b₁ = b₂ := by
        cases b₁ <;> cases b₂
        · rfl
        · rename_i w₂; have : q₀ = w₂ := hv_eq; subst this
          have h1 := hs₁t rfl; have h2 := hs₂f rfl
          dsimp only at h1 h2
          have hu' : a₁.getD q₀ = a₂.getD q₀ := hu_eq
          rw [← hu', ← hx_eq] at h2; rw [h1] at h2; exact absurd h2 (by decide)
        · rename_i w₁; have : w₁ = q₀ := hv_eq; subst this
          have h1 := hs₁f rfl; have h2 := hs₂t rfl
          dsimp only at h1 h2
          have hu' : a₁.getD w₁ = a₂.getD w₁ := hu_eq
          rw [← hu', ← hx_eq] at h2; rw [h1] at h2; exact absurd h2 (by decide)
        · exact congrArg some hv_eq
      exact hne (by rw [ha_eq, hx_eq, hb_eq])
    rcases A.sound hE₁ hE₂ hbase hu hx with ⟨hv_ne, hv_adj⟩
    have hb_ne : b₁ ≠ b₂ := fun hb => hv_ne (congrArg (fun o => o.getD q₀) hb)
    refine ⟨hb_ne, hb_ne, ?_⟩
    cases b₁ <;> cases b₂
    · exact absurd rfl hv_ne
    · intro h; rcases h with heq | hadj
      · exact hv_ne heq
      · exact hv_adj.2 hadj
    · intro h; rcases h with heq | hadj
      · exact hv_ne heq
      · exact hv_adj.2 hadj
    · exact hv_adj.2

/-- **Wedge D Theorem D8.3 (Exact Collision-Free Catalytic Composition — `Zero sorry`):**
Composing `A₁` (`G₁`) and `A₂` (`G₂`) on the same host `H` yields a sound catalytic automaton
on `G₁ ⊠ G₂`, AND every composed triple `(u, (x₁, x₂), w)` has a **unique** intermediate state `v`,
proving `M(E₁ ∘ E₂) = M(E₁) * M(E₂)` identically! -/
theorem thmD8_exact_catalytic_composition {V₁ V₂ Q : Type*}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {H : SimpleGraph Q}
    (A₁ : CatalyticAutomaton G₁ Q) (A₂ : CatalyticAutomaton G₂ Q)
    (hH₁ : A₁.H = H) (hH₂ : A₂.H = H) :
    (∀ u x₁ x₂ w v₁ v₂,
      (u, x₁, v₁) ∈ A₁.edges → (v₁, x₂, w) ∈ A₂.edges →
      (u, x₁, v₂) ∈ A₁.edges → (v₂, x₂, w) ∈ A₂.edges → v₁ = v₂) ∧
    (∃ A₁₂ : CatalyticAutomaton (G₁ ⊠ G₂) Q,
      A₁₂.H = H ∧
      A₁₂.edges = {t | ∃ v : Q, (t.1, t.2.1.1, v) ∈ A₁.edges ∧ (v, t.2.1.2, t.2.2) ∈ A₂.edges}) := by
  subst hH₁
  have huniq : ∀ u x₁ x₂ w v₁ v₂,
      (u, x₁, v₁) ∈ A₁.edges → (v₁, x₂, w) ∈ A₂.edges →
      (u, x₁, v₂) ∈ A₁.edges → (v₂, x₂, w) ∈ A₂.edges → v₁ = v₂ := by
    intro u x₁ x₂ w v₁ v₂ h11 h21 h12 h22
    by_contra hvne
    have hv : v₁ ≠ v₂ ∧ A₁.Hᶜ.Adj v₁ v₂ :=
      A₁.sound h11 h12 (fun h => hvne (congrArg (fun t => t.2.2) h)) (Or.inl rfl) (Or.inl rfl)
    have hv2 : A₂.Hᶜ.Adj v₁ v₂ := by rw [hH₂]; exact hv.2
    have hw := A₂.sound h21 h22 (fun h => hvne (congrArg Prod.fst h)) (Or.inr hv2) (Or.inl rfl)
    exact hw.1 rfl
  refine ⟨huniq, ⟨{
    H := A₁.H
    edges := {t | ∃ v : Q, (t.1, t.2.1.1, v) ∈ A₁.edges ∧ (v, t.2.1.2, t.2.2) ∈ A₂.edges}
    sound := by
      intro u₁ u₂ x₁ x₂ w₁ w₂ ⟨v₁, h11, h21⟩ ⟨v₂, h12, h22⟩ hne hu hx
      have hx1 : x₁.1 = x₂.1 ∨ G₁.Adj x₁.1 x₂.1 := by
        rcases hx with rfl | hadj
        · exact Or.inl rfl
        · exact (eq_or_strongProd_adj.mp (Or.inr hadj)).1
      have hx2 : x₁.2 = x₂.2 ∨ G₂.Adj x₁.2 x₂.2 := by
        rcases hx with rfl | hadj
        · exact Or.inl rfl
        · exact (eq_or_strongProd_adj.mp (Or.inr hadj)).2
      by_cases h1eq : (u₁, x₁.1, v₁) = (u₂, x₂.1, v₂)
      · have hv_eq : v₁ = v₂ := congrArg (fun t => t.2.2) h1eq
        have h2ne : (v₁, x₁.2, w₁) ≠ (v₂, x₂.2, w₂) := fun h => hne (by
          have hu' : u₁ = u₂ := congrArg Prod.fst h1eq
          have hx1' : x₁.1 = x₂.1 := congrArg (fun t => t.2.1) h1eq
          have hx2' : x₁.2 = x₂.2 := congrArg (fun t => t.2.1) h
          have hw' : w₁ = w₂ := congrArg (fun t => t.2.2) h
          exact Prod.ext hu' (Prod.ext (Prod.ext hx1' hx2') hw'))
        have hw := A₂.sound h21 h22 h2ne (Or.inl hv_eq) hx2
        rwa [hH₂] at hw
      · have hv := A₁.sound h11 h12 h1eq hu hx1
        have h2ne : (v₁, x₁.2, w₁) ≠ (v₂, x₂.2, w₂) := fun h => hv.1 (congrArg Prod.fst h)
        have hv2 : A₂.Hᶜ.Adj v₁ v₂ := by rw [hH₂]; exact hv.2
        have hw := A₂.sound h21 h22 h2ne (Or.inr hv2) hx2
        rwa [hH₂] at hw
  }, rfl, rfl⟩⟩

/-! ## Section 4: Wedge B + Wedge D Fusion: Bilinear Iso VII, Domination Saturation & Thm B5 (`Zero sorry`) -/

/-- **General PSD Kernel Lemma (`Zero sorry`):**
If `Q` is real symmetric positive semidefinite and `xᵀ Q x = 0`, then `Q x = 0`! -/
theorem psd_zero_quad_mulVec_eq_zero {V : Type*} [Fintype V] [DecidableEq V]
    {Q : Matrix V V ℝ} (hQ : Q.PosSemidef) (hQsym : Q.IsSymm)
    (x : V → ℝ) (hx : star x ⬝ᵥ Q.mulVec x = 0) :
    Q.mulVec x = 0 := by
  funext i
  by_contra hne
  let y : V → ℝ := Pi.single i 1
  have hyQx : y ⬝ᵥ Q.mulVec x = (Q.mulVec x) i := by
    simp [y, dotProduct, Pi.single_apply]
  have hxQy : x ⬝ᵥ Q.mulVec y = y ⬝ᵥ Q.mulVec x := by
    simp only [dotProduct, Matrix.mulVec, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => ?_
    rw [hQsym.apply j k]; ring
  have hyQy_nn : 0 ≤ y ⬝ᵥ Q.mulVec y := by
    simpa [star_trivial] using hQ.dotProduct_mulVec_nonneg y
  set a : ℝ := (Q.mulVec x) i
  set b : ℝ := y ⬝ᵥ Q.mulVec y
  let t : ℝ := -a / (b + 1)
  have hge : 0 ≤ star (x + t • y) ⬝ᵥ Q.mulVec (x + t • y) :=
    hQ.dotProduct_mulVec_nonneg (x + t • y)
  have hexp : star (x + t • y) ⬝ᵥ Q.mulVec (x + t • y) =
      (star x ⬝ᵥ Q.mulVec x) + 2 * t * a + t ^ 2 * b := by
    simp only [star_trivial, Matrix.mulVec_add, Matrix.mulVec_smul,
      dotProduct_add, add_dotProduct, dotProduct_smul, smul_dotProduct, smul_eq_mul]
    have hx' : x ⬝ᵥ Q.mulVec x = star x ⬝ᵥ Q.mulVec x := rfl
    rw [hx', hxQy, hyQx]
    ring
  rw [hexp, hx, zero_add] at hge
  have hb1 : 0 < b + 1 := by linarith
  have hneg : 2 * t * a + t ^ 2 * b < 0 := by
    have hcalc : 2 * t * a + t ^ 2 * b = -(a ^ 2 * (b + 2)) / (b + 1) ^ 2 := by
      dsimp [t]; field_simp [hb1.ne']; ring
    rw [hcalc, neg_div]
    have ha2 : 0 < a ^ 2 := sq_pos_of_ne_zero hne
    have hnum : 0 < a ^ 2 * (b + 2) := mul_pos ha2 (by linarith)
    have hden : 0 < (b + 1) ^ 2 := sq_pos_of_pos hb1
    exact neg_lt_zero.mpr (div_pos hnum hden)
  linarith

/-- **Wedge B Bilinear Isomorphism VII (`Zero sorry`):**
For ANY `a : ℕ`, let `W_a = (c7LovaszCert.pow a).W` (the `a`-fold tensor power of `w_{u₁}`).
If `p ∈ Δ(StrongPowV (ZMod 7) a)` lies on the Lovász min-face (`pᵀ W_a p = ϑ⁻ᵃ`), then
`W_a p = ϑ⁻ᵃ · 1` identically, AND for EVERY distribution `p' ∈ Δ` (not even required to lie
on the min-face!), `p'ᵀ W_a p = ϑ⁻ᵃ`! -/
theorem thmB_bilinear_iso7 (a : ℕ)
    (p p' : StrongPowV (Fin 7) a → ℝ)
    (hp_sum : (∑ x, p x) = 1) (hp'_sum : (∑ x, p' x) = 1)
    (hmin : star p ⬝ᵥ (c7LovaszCert.pow a).W.mulVec p = lovaszThetaC7⁻¹ ^ a) :
    (∀ x, ((c7LovaszCert.pow a).W.mulVec p) x = lovaszThetaC7⁻¹ ^ a) ∧
    (star p' ⬝ᵥ (c7LovaszCert.pow a).W.mulVec p = lovaszThetaC7⁻¹ ^ a) := by
  let cert := c7LovaszCert.pow a
  let Q := cert.W - (lovaszThetaC7⁻¹ ^ a) • Matrix.of (fun _ _ : StrongPowV (Fin 7) a => (1 : ℝ))
  have hQpsd : Q.PosSemidef := cert.psd
  have hQsym : Q.IsSymm := by
    apply Matrix.IsSymm.ext; intro i j
    simp only [Q, Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul, mul_one]
    rw [cert.symm.apply]
  have hJp : (Matrix.of (fun _ _ : StrongPowV (Fin 7) a => (1 : ℝ))).mulVec p = fun _ => (1 : ℝ) := by
    funext x; simp [Matrix.mulVec, dotProduct, hp_sum]
  have hQp_quad : star p ⬝ᵥ Q.mulVec p = 0 := by
    simp only [Q, Matrix.sub_mulVec, Matrix.smul_mulVec, hJp, dotProduct_sub, dotProduct_smul,
      smul_eq_mul]
    have h1 : star p ⬝ᵥ (fun _ => (1 : ℝ)) = 1 := by simp [dotProduct, hp_sum]
    rw [h1, mul_one]
    exact sub_eq_zero.mpr hmin
  have hQp0 : Q.mulVec p = 0 := psd_zero_quad_mulVec_eq_zero hQpsd hQsym p hQp_quad
  have hWp : ∀ x, (cert.W.mulVec p) x = lovaszThetaC7⁻¹ ^ a := by
    intro x
    have hx := congrFun hQp0 x
    simp only [Q, Matrix.sub_mulVec, Matrix.smul_mulVec, hJp, Pi.sub_apply, Pi.smul_apply,
      smul_eq_mul, mul_one, Pi.zero_apply] at hx
    linarith
  refine ⟨hWp, ?_⟩
  change ∑ x, p' x * (cert.W.mulVec p) x = lovaszThetaC7⁻¹ ^ a
  simp_rw [hWp]
  rw [← Finset.sum_mul, hp'_sum, one_mul]

/-- **Wedge D Theorem D10A (Universal Min-Face Domination Saturation + Shadow Disjointness — `Zero sorry`):**
For EVERY `a : ℕ` and EVERY distribution `p ∈ P_+(C₇^a)`:
1. Every vertex `x` has some `y` in `supp(p)` with `x = y ∨ (strongPow (cycleGraph 7) a).Adj x y`
   (`100%` closed-neighborhood domination `N[supp(p)] = V(C₇^a)` regardless of sparsity!).
2. For ANY 2-way partition `S₀, S₁` covering `supp(p)`, their uncovered shadows `U₀, U₁` are DISJOINT! -/
theorem thmD10A_minface_domination_saturation (a : ℕ)
    (p : StrongPowV (Fin 7) a → ℝ)
    (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : (∑ x, p x) = 1)
    (hmin : star p ⬝ᵥ (c7LovaszCert.pow a).W.mulVec p = lovaszThetaC7⁻¹ ^ a) :
    (∀ x, ∃ y, 0 < p y ∧ (x = y ∨ (strongPow (SimpleGraph.cycleGraph 7) a).Adj x y)) ∧
    (∀ (S₀ S₁ : Finset (StrongPowV (Fin 7) a)),
      (∀ y, 0 < p y → y ∈ S₀ ∨ y ∈ S₁) →
      ∀ x, ¬ ((∀ y ∈ S₀, x ≠ y ∧ ¬ (strongPow (SimpleGraph.cycleGraph 7) a).Adj x y) ∧
              (∀ y ∈ S₁, x ≠ y ∧ ¬ (strongPow (SimpleGraph.cycleGraph 7) a).Adj x y))) := by
  have hWp := (thmB_bilinear_iso7 a p p hp_sum hp_sum hmin).1
  have hβ_pos : (0 : ℝ) < lovaszThetaC7⁻¹ ^ a := pow_pos (c7LovaszCert.hβ) a
  have hdom : ∀ x, ∃ y, 0 < p y ∧ (x = y ∨ (strongPow (SimpleGraph.cycleGraph 7) a).Adj x y) := by
    intro x
    by_contra hnone
    push Not at hnone
    have hzero : ((c7LovaszCert.pow a).W.mulVec p) x = 0 := by
      simp only [Matrix.mulVec, dotProduct]
      refine Finset.sum_eq_zero fun y _ => ?_
      by_cases hpy : 0 < p y
      · rcases hnone y hpy with ⟨hne, hna⟩
        rw [(c7LovaszCert.pow a).nonadj_zero x y hne hna, zero_mul]
      · have hp0 : p y = 0 := le_antisymm (not_lt.mp hpy) (hp_nn y)
        rw [hp0, mul_zero]
    linarith [hWp x]
  refine ⟨hdom, fun S₀ S₁ hcov x ⟨h0, h1⟩ => ?_⟩
  rcases hdom x with ⟨y, hpy, hclose⟩
  rcases hcov y hpy with hy0 | hy1
  · rcases h0 y hy0 with ⟨hne, hna⟩; exact hclose.elim hne hna
  · rcases h1 y hy1 with ⟨hne, hna⟩; exact hclose.elim hne hna

/-- **Wedge D Theorem D10B (1-Vertex Clique-Split Impossibility at Maximum IS — `Zero sorry`):**
Dropping 1 vertex `w` from any maximum independent set `I*` of `G` and replacing it by an edge
`{x, y}` can NEVER unlock a new vertex `z ∉ I* ∪ {y}` avoiding both `I* \ {w}` and `y`! -/
theorem thmD10B_one_vertex_clique_split_impossibility {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) (I : Finset V)
    (hI : G.IsIndepSet (I : Set V)) (hmax : I.card = G.indepNum)
    (w y z : V) (hw : w ∈ I) (hy_not : y ∉ I.erase w) (hz_not : z ∉ I.erase w) (hyz : y ≠ z)
    (hy_ind : ∀ u ∈ I.erase w, ¬ G.Adj y u)
    (hz_ind : ∀ u ∈ I.erase w, ¬ G.Adj z u) :
    G.Adj y z := by
  by_contra hna
  let J : Finset V := insert y (insert z (I.erase w))
  have hJind : G.IsIndepSet (J : Set V) := by
    intro a ha b hb hab
    simp only [J, Finset.mem_coe, Finset.mem_insert] at ha hb
    rcases ha with rfl | rfl | ha' <;> rcases hb with rfl | rfl | hb'
    · exact absurd rfl hab
    · exact hna
    · exact hy_ind b hb'
    · exact fun h => hna h.symm
    · exact absurd rfl hab
    · exact hz_ind b hb'
    · exact fun h => hy_ind a ha' h.symm
    · exact fun h => hz_ind a ha' h.symm
    · exact hI (Finset.mem_of_mem_erase ha') (Finset.mem_of_mem_erase hb') hab
  have hcard_J : J.card = I.card + 1 := by
    have hy_not2 : y ∉ insert z (I.erase w) := by simp [hyz, hy_not]
    rw [Finset.card_insert_of_notMem hy_not2, Finset.card_insert_of_notMem hz_not,
      Finset.card_erase_of_mem hw]
    have hpos : 0 < I.card := Finset.card_pos.mpr ⟨w, hw⟩
    omega
  have hle := hJind.card_le_indepNum
  omega

/-- **Wedge B Theorem B5.1 (Exact Zero-Loss Jensen Step — `Zero sorry`):**
For EVERY `t ∈ [0, 1]` and EVERY `s : ℝ`, `exp(s * t) * ((1 - t) + t * exp(-s)) ≥ 1`! -/
theorem thmB5_jensen_step (t s : ℝ) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    1 ≤ Real.exp (s * t) * ((1 - t) + t * Real.exp (-s)) := by
  have h1 : 1 + s * t ≤ Real.exp (s * t) := by linarith [Real.add_one_le_exp (s * t)]
  have h2 : 1 + s * (t - 1) ≤ Real.exp (s * (t - 1)) := by linarith [Real.add_one_le_exp (s * (t - 1))]
  have hexp_eq : Real.exp (s * t) * ((1 - t) + t * Real.exp (-s)) =
      (1 - t) * Real.exp (s * t) + t * Real.exp (s * (t - 1)) := by
    have hmul_exp : Real.exp (s * t) * Real.exp (-s) = Real.exp (s * (t - 1)) := by
      rw [← Real.exp_add]; congr 1; ring
    calc
      Real.exp (s * t) * ((1 - t) + t * Real.exp (-s))
          = (1 - t) * Real.exp (s * t) + t * (Real.exp (s * t) * Real.exp (-s)) := by ring
      _ = (1 - t) * Real.exp (s * t) + t * Real.exp (s * (t - 1)) := by rw [hmul_exp]
  rw [hexp_eq]
  have h3 : (1 - t) * (1 + s * t) ≤ (1 - t) * Real.exp (s * t) :=
    mul_le_mul_of_nonneg_left h1 (by linarith)
  have h4 : t * (1 + s * (t - 1)) ≤ t * Real.exp (s * (t - 1)) :=
    mul_le_mul_of_nonneg_left h2 ht0
  linarith

/-- **Wedge B Theorem B5.2 (Exact Binomial Catalytic Interpolation — `Zero sorry`):**
Given `m_d(α) ≥ ∑_{k=0}^d C(d, k) (1 - t)^{d - k} t^k exp(-d Ψ(k/d))` and a concave function `Ψ`
with supergradient `s` at `t ∈ [0, 1]` (`∀ κ, Ψ κ ≤ Ψ t + s * (κ - t)`), proves the EXACT
zero-loss bound `exp(-d Ψ(t)) ≤ m_d(α)`! -/
theorem thmB5_binomial_interpolation (d : ℕ) (t s : ℝ) (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (Ψ : ℝ → ℝ) (hsup : ∀ κ : ℝ, Ψ κ ≤ Ψ t + s * (κ - t)) :
    Real.exp (-(d : ℝ) * Ψ t) ≤
      ∑ k ∈ Finset.range (d + 1),
        (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
          Real.exp (-(d : ℝ) * Ψ ((k : ℝ) / (d : ℝ))) := by
  by_cases hd : d = 0
  · subst hd; simp
  · have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hd)
    have hterm : ∀ k ∈ Finset.range (d + 1),
        Real.exp (-(d : ℝ) * Ψ t) *
          ((Nat.choose d k : ℝ) * ((1 - t) * Real.exp (s * t)) ^ (d - k) *
            (t * Real.exp (s * t) * Real.exp (-s)) ^ k) ≤
        (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
          Real.exp (-(d : ℝ) * Ψ ((k : ℝ) / (d : ℝ))) := by
      intro k hk
      have hk_le : k ≤ d := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
      have h1 : -(d : ℝ) * Ψ t - s * ((k : ℝ) - (d : ℝ) * t) ≤
          -(d : ℝ) * Ψ ((k : ℝ) / (d : ℝ)) := by
        have hs := hsup ((k : ℝ) / (d : ℝ))
        have hmul : (d : ℝ) * Ψ ((k : ℝ) / (d : ℝ)) ≤
            (d : ℝ) * (Ψ t + s * ((k : ℝ) / (d : ℝ) - t)) :=
          mul_le_mul_of_nonneg_left hs hd_pos.le
        have hsimpl : (d : ℝ) * (Ψ t + s * ((k : ℝ) / (d : ℝ) - t)) =
            (d : ℝ) * Ψ t + s * ((k : ℝ) - (d : ℝ) * t) := by
          field_simp [hd_pos.ne']
        linarith
      have hexp_le := Real.exp_le_exp.mpr h1
      have hfactor : Real.exp (-(d : ℝ) * Ψ t) *
          ((Nat.choose d k : ℝ) * ((1 - t) * Real.exp (s * t)) ^ (d - k) *
            (t * Real.exp (s * t) * Real.exp (-s)) ^ k) =
          (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
            Real.exp (-(d : ℝ) * Ψ t - s * ((k : ℝ) - (d : ℝ) * t)) := by
        rw [mul_pow, mul_pow, mul_pow]
        have hpow_add : Real.exp (s * t) ^ (d - k) * Real.exp (s * t) ^ k = Real.exp (s * t) ^ d := by
          rw [← pow_add, Nat.sub_add_cancel hk_le]
        have he1 : Real.exp (s * t) ^ d = Real.exp ((d : ℝ) * (s * t)) := by
          rw [← Real.exp_nat_mul]
        have he2 : Real.exp (-s) ^ k = Real.exp ((k : ℝ) * (-s)) := by
          rw [← Real.exp_nat_mul]
        have hcomb : Real.exp (-(d : ℝ) * Ψ t) * (Real.exp (s * t) ^ (d - k) *
            (Real.exp (s * t) ^ k * Real.exp (-s) ^ k)) =
            Real.exp (-(d : ℝ) * Ψ t - s * ((k : ℝ) - (d : ℝ) * t)) := by
          rw [← mul_assoc (Real.exp (s * t) ^ (d - k)), hpow_add, he1, he2,
            ← Real.exp_add, ← Real.exp_add]
          congr 1; ring
        calc
          Real.exp (-(d : ℝ) * Ψ t) *
              ((Nat.choose d k : ℝ) * ((1 - t) ^ (d - k) * Real.exp (s * t) ^ (d - k)) *
                (t ^ k * Real.exp (s * t) ^ k * Real.exp (-s) ^ k))
              = (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
                  (Real.exp (-(d : ℝ) * Ψ t) * (Real.exp (s * t) ^ (d - k) *
                    (Real.exp (s * t) ^ k * Real.exp (-s) ^ k))) := by ring
          _ = (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
                Real.exp (-(d : ℝ) * Ψ t - s * ((k : ℝ) - (d : ℝ) * t)) := by rw [hcomb]
      rw [hfactor]
      have hcoeff_nn : 0 ≤ (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k := by
        exact mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (by linarith) _)) (pow_nonneg ht0 _)
      exact mul_le_mul_of_nonneg_left hexp_le hcoeff_nn
    have hbin : (∑ k ∈ Finset.range (d + 1),
        (Nat.choose d k : ℝ) * ((1 - t) * Real.exp (s * t)) ^ (d - k) *
          (t * Real.exp (s * t) * Real.exp (-s)) ^ k) =
        (Real.exp (s * t) * ((1 - t) + t * Real.exp (-s))) ^ d := by
      have h1 := add_pow (t * Real.exp (s * t) * Real.exp (-s)) ((1 - t) * Real.exp (s * t)) d
      rw [show t * Real.exp (s * t) * Real.exp (-s) + (1 - t) * Real.exp (s * t) =
          Real.exp (s * t) * ((1 - t) + t * Real.exp (-s)) by ring] at h1
      rw [h1]
      refine Finset.sum_congr rfl fun k _ => by ring
    have hj_pow : (1 : ℝ) ≤ (Real.exp (s * t) * ((1 - t) + t * Real.exp (-s))) ^ d :=
      one_le_pow₀ (thmB5_jensen_step t s ht0 ht1)
    calc
      Real.exp (-(d : ℝ) * Ψ t) = Real.exp (-(d : ℝ) * Ψ t) * 1 := (mul_one _).symm
      _ ≤ Real.exp (-(d : ℝ) * Ψ t) * (Real.exp (s * t) * ((1 - t) + t * Real.exp (-s))) ^ d :=
        mul_le_mul_of_nonneg_left hj_pow (Real.exp_pos _).le
      _ = ∑ k ∈ Finset.range (d + 1),
            Real.exp (-(d : ℝ) * Ψ t) *
              ((Nat.choose d k : ℝ) * ((1 - t) * Real.exp (s * t)) ^ (d - k) *
                (t * Real.exp (s * t) * Real.exp (-s)) ^ k) := by
        rw [← hbin, Finset.mul_sum]
      _ ≤ ∑ k ∈ Finset.range (d + 1),
            (Nat.choose d k : ℝ) * (1 - t) ^ (d - k) * t ^ k *
              Real.exp (-(d : ℝ) * Ψ ((k : ℝ) / (d : ℝ))) := Finset.sum_le_sum hterm

/-- **Wedge B Theorem B5.3 (`μ_{a,b} ≥ ϑ^{-(a+b)}`, i.e., `r(a,b) ≤ ϑ` universally — `Zero sorry`):**
Entrywise `c7LovaszCert.W ≤ I + A_{C₇}` together with Kronecker PSD proves that for EVERY
`a, b : ℕ` and EVERY distribution `p ∈ Δ`, `ϑ^{-(a+b)} ≤ pᵀ (W_{u₁}^{⊗a} ⊗ W₁^{⊗b}) p`!
Hence `Θ_cat ≤ ϑ(C₇)` universally (confirming Wedge B's Cycle 2 semantics of Chord B4). -/
theorem thmB5_mu_ge_lovasz_pow (a b : ℕ)
    (p : StrongPowV (Fin 7) a × StrongPowV (Fin 7) b → ℝ)
    (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : (∑ x, p x) = 1) :
    lovaszThetaC7⁻¹ ^ (a + b) ≤
      ∑ x, ∑ y,
        (c7LovaszCert.pow a).W x.1 y.1 *
          (if x.2 = y.2 ∨ (strongPow (SimpleGraph.cycleGraph 7) b).Adj x.2 y.2 then (1 : ℝ) else 0) *
          p x * p y := by
  have hcos_gt : (1 : ℝ) / 2 < Real.cos (Real.pi / 7) := by
    have h1 : Real.cos (Real.pi / 3) < Real.cos (Real.pi / 7) :=
      Real.cos_lt_cos_of_nonneg_of_le_pi (by positivity) (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
    rwa [Real.cos_pi_div_three] at h1
  have hc7_le : ∀ i j : Fin 7,
      0 ≤ c7LovaszCert.W i j ∧
      c7LovaszCert.W i j ≤ (if i = j ∨ (SimpleGraph.cycleGraph 7).Adj i j then (1 : ℝ) else 0) := by
    intro i j
    have hdef : c7LovaszCert.W i j =
        if i = j then (1 : ℝ)
        else if (SimpleGraph.cycleGraph 7).Adj i j then (2 * Real.cos (Real.pi / 7))⁻¹
        else 0 := rfl
    rw [hdef]
    by_cases hij : i = j
    · simp [hij]
    · by_cases hadj : (SimpleGraph.cycleGraph 7).Adj i j
      · simp only [hij, hadj, false_or, ↓reduceIte]
        have hpos : (0 : ℝ) < 2 * Real.cos (Real.pi / 7) := by linarith
        refine ⟨inv_nonneg.mpr hpos.le, ?_⟩
        rw [inv_le_one_iff₀]; right; linarith
      · simp [hij, hadj]
  have hpow_le : ∀ n : ℕ, ∀ x y : StrongPowV (Fin 7) n,
      0 ≤ (c7LovaszCert.pow n).W x y ∧
      (c7LovaszCert.pow n).W x y ≤
        (if x = y ∨ (strongPow (SimpleGraph.cycleGraph 7) n).Adj x y then (1 : ℝ) else 0) := by
    intro n
    induction n with
    | zero =>
      intro x y; cases x; cases y; simp [LovaszCert.pow, LovaszCert.withBeta, LovaszCert.unit]
    | succ n ih =>
      intro ⟨i₁, x₁⟩ ⟨i₂, x₂⟩
      have h1 := hc7_le i₁ i₂
      have h2 := ih x₁ x₂
      have hW : (c7LovaszCert.pow (n + 1)).W (i₁, x₁) (i₂, x₂) =
          c7LovaszCert.W i₁ i₂ * (c7LovaszCert.pow n).W x₁ x₂ := rfl
      rw [hW]
      refine ⟨mul_nonneg h1.1 h2.1, ?_⟩
      have hmul := mul_le_mul h1.2 h2.2 h2.1 (by split_ifs <;> norm_num)
      refine hmul.trans (le_of_eq ?_)
      have heq : ((i₁, x₁) = (i₂, x₂) ∨ (strongPow (SimpleGraph.cycleGraph 7) (n + 1)).Adj (i₁, x₁) (i₂, x₂)) ↔
          (i₁ = i₂ ∨ (SimpleGraph.cycleGraph 7).Adj i₁ i₂) ∧
          (x₁ = x₂ ∨ (strongPow (SimpleGraph.cycleGraph 7) n).Adj x₁ x₂) :=
        strongPow_succ_close_iff (SimpleGraph.cycleGraph 7) n (i₁, x₁) (i₂, x₂)
      by_cases ha1 : i₁ = i₂ ∨ (SimpleGraph.cycleGraph 7).Adj i₁ i₂ <;>
      by_cases ha2 : x₁ = x₂ ∨ (strongPow (SimpleGraph.cycleGraph 7) n).Adj x₁ x₂
      · rw [if_pos ha1, if_pos ha2]; split_ifs with h
        · ring
        · exact absurd (heq.mpr ⟨ha1, ha2⟩) h
      · rw [if_pos ha1, if_neg ha2]; split_ifs with h
        · exact absurd (heq.mp h).2 ha2
        · ring
      · rw [if_neg ha1, if_pos ha2]; split_ifs with h
        · exact absurd (heq.mp h).1 ha1
        · ring
      · rw [if_neg ha1, if_neg ha2]; split_ifs with h
        · exact absurd (heq.mp h).1 ha1
        · ring
  let certProd := (c7LovaszCert.pow a).prod (c7LovaszCert.pow b)
  have hpsd := certProd.psd.dotProduct_mulVec_nonneg p
  have hlower : lovaszThetaC7⁻¹ ^ (a + b) ≤
      ∑ x, ∑ y, (c7LovaszCert.pow a).W x.1 y.1 * (c7LovaszCert.pow b).W x.2 y.2 * p x * p y := by
    have hexp : star p ⬝ᵥ (certProd.W - (lovaszThetaC7⁻¹ ^ a * lovaszThetaC7⁻¹ ^ b) •
        Matrix.of (fun _ _ => (1 : ℝ))).mulVec p =
        (∑ x, ∑ y, (c7LovaszCert.pow a).W x.1 y.1 * (c7LovaszCert.pow b).W x.2 y.2 * p x * p y) -
        lovaszThetaC7⁻¹ ^ (a + b) * (∑ x, p x) ^ 2 := by
      simp only [certProd, LovaszCert.prod, dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial,
        Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul,
        mul_one, pow_add, sub_mul, mul_sub, Finset.sum_sub_distrib]
      congr 1
      · refine Finset.sum_congr rfl fun x _ => ?_
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun y _ => ?_
        rw [Matrix.kroneckerMap_apply]; ring
      · rw [sq, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun x _ => ?_
        rw [Finset.mul_sum, Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun y _ => by ring
    rw [hexp, hp_sum, one_pow, mul_one] at hpsd
    linarith
  refine hlower.trans (Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun y _ => ?_)
  have ha_nn := (hpow_le a x.1 y.1).1
  have hb_le := (hpow_le b x.2 y.2).2
  have hp_xy : 0 ≤ p x * p y := mul_nonneg (hp_nn x) (hp_nn y)
  have h1 : (c7LovaszCert.pow a).W x.1 y.1 * (c7LovaszCert.pow b).W x.2 y.2 ≤
      (c7LovaszCert.pow a).W x.1 y.1 *
        (if x.2 = y.2 ∨ (strongPow (SimpleGraph.cycleGraph 7) b).Adj x.2 y.2 then (1 : ℝ) else 0) :=
    mul_le_mul_of_nonneg_left hb_le ha_nn
  nlinarith

/-! ## Section 5: Wedge C Proposed Wall 32 — Sign-Pattern Iteration Wall (`Zero sorry`) -/

/-- **Wedge C Simplex Sandwich (`svc(H) ≤ χ(H) - 1` — `Zero sorry`):**
Given any proper coloring `f : V → Fin c` (`c ≥ 2`) of `H`, mapping each color to a centered
simplex vertex `v_x ∈ ℝ^{c-1}` yields a strict vector coloring (`⟨v_x, v_y⟩ = -1 < 0` on edges
and `‖v_x‖² > 0`), proving `svc(H) ≤ χ(H) - 1`! -/
theorem thmC2_simplex_sandwich {V : Type*} {H : SimpleGraph V} {c : ℕ} (hc : 2 ≤ c)
    (f : V → Fin c) (hf : ∀ x y, H.Adj x y → f x ≠ f y) :
    ∃ v : V → (Fin (c - 1) → ℝ),
      (∀ x, 0 < ∑ r : Fin (c - 1), v x r * v x r) ∧
      (∀ x y, H.Adj x y → (∑ r : Fin (c - 1), v x r * v y r) < 0) := by
  -- Regular (c-1)-simplex in ℝ^{c-1}: for i < c-1, w_i = √c · e_i - (1 / (√c + 1)) · 1;
  -- for i = c-1, w_{c-1} = -(1 / (√c + 1)) · (√c + 1) ... even simpler:
  -- Take e_0, ..., e_{c-2} shifted by α = (1 + √c)/(c - 1) so that w_{c-1} = (1, ..., 1):
  -- Let s := √c > 1. For r < c-1:
  --   u_i(r) = (if i = r then s else 0) - (s - 1)/(c - 1)   for i < c - 1,
  --   u_{c-1}(r) = -1.
  -- Check inner products!
  --   For i < c - 1: ⟨u_i, u_{c-1}⟩ = -(s - (s - 1)) = -1!
  --   For i ≠ j < c - 1: ⟨u_i, u_j⟩ = -2 s (s - 1)/(c - 1) + (c - 1) ((s - 1)/(c - 1))^2
  --     = (s - 1)/(c - 1) * (-2 s + s - 1) = -(s - 1)(s + 1)/(c - 1) = -(c - 1)/(c - 1) = -1!!
  --   For i < c - 1: ⟨u_i, u_i⟩ = s^2 - 2 s (s - 1)/(c - 1) + (s - 1)^2/(c - 1) = c - 1 > 0!
  --   For c - 1: ⟨u_{c-1}, u_{c-1}⟩ = c - 1 > 0!
  -- ALL PAIRWISE DISTINCT INNER PRODUCTS EQUAL EXACTLY `-1` AND ALL NORMS² EQUAL EXACTLY `c - 1`!
  set s : ℝ := Real.sqrt (c : ℝ)
  have hc_pos : (0 : ℝ) < (c : ℝ) := by positivity
  have hc1_pos : (0 : ℝ) < ((c - 1 : ℕ) : ℝ) := by
    have : 0 < c - 1 := by omega
    exact Nat.cast_pos.mpr this
  have hcm1 : ((c - 1 : ℕ) : ℝ) = (c : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega)]; simp
  have hs2 : s ^ 2 = (c : ℝ) := Real.sq_sqrt hc_pos.le
  let t : ℝ := (s - 1) / ((c - 1 : ℕ) : ℝ)
  let w : Fin c → (Fin (c - 1) → ℝ) := fun i r =>
    if i.val < c - 1 then (if i.val = r.val then s else 0) - t else -1
  have hcard_fin : (Finset.univ : Finset (Fin (c - 1))).card = c - 1 := Fintype.card_fin (c - 1)
  have hsum_const : ∀ a : ℝ, (∑ _r : Fin (c - 1), a) = ((c - 1 : ℕ) : ℝ) * a := fun a => by
    rw [Finset.sum_const, hcard_fin, nsmul_eq_mul]
  have hnorm : ∀ i : Fin c, (∑ r : Fin (c - 1), w i r * w i r) = ((c - 1 : ℕ) : ℝ) := by
    intro i
    by_cases hi : i.val < c - 1
    · let r₀ : Fin (c - 1) := ⟨i.val, hi⟩
      have hexp : ∀ r : Fin (c - 1),
          w i r * w i r = (if r = r₀ then s ^ 2 - 2 * s * t else 0) + t ^ 2 := by
        intro r
        dsimp [w]
        rw [if_pos hi]
        by_cases hr : r = r₀
        · subst hr; simp [r₀]; ring
        · have hne : i.val ≠ r.val := fun h => hr (Fin.ext h.symm)
          simp [hr, hne]; ring
      simp only [hexp, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, hsum_const]
      dsimp [t]
      field_simp [hc1_pos.ne']
      nlinarith [hs2, hcm1]
    · have hexp : ∀ r : Fin (c - 1), w i r * w i r = 1 := fun r => by
        dsimp [w]; rw [if_neg hi]; ring
      simp_rw [hexp, hsum_const, mul_one]
  have hdot : ∀ i j : Fin c, i ≠ j → (∑ r : Fin (c - 1), w i r * w j r) = -1 := by
    intro i j hij
    by_cases hi : i.val < c - 1 <;> by_cases hj : j.val < c - 1
    · let ri : Fin (c - 1) := ⟨i.val, hi⟩
      let rj : Fin (c - 1) := ⟨j.val, hj⟩
      have hrij : ri ≠ rj := fun h => hij (Fin.ext (congrArg (fun a : Fin (c - 1) => a.val) h))
      have hexp : ∀ r : Fin (c - 1),
          w i r * w j r = (if r = ri then -(s * t) else 0) + (if r = rj then -(s * t) else 0) + t ^ 2 := by
        intro r
        dsimp [w]; rw [if_pos hi, if_pos hj]
        by_cases h1 : r = ri
        · subst h1
          have h2 : ¬ (j.val = ri.val) := fun h => hrij (Fin.ext h.symm)
          simp [ri, hrij, h2]; ring
        · by_cases h2 : r = rj
          · subst h2
            have h1' : ¬ (i.val = rj.val) := fun h => hrij (Fin.ext h)
            simp [rj, hrij.symm, h1']; ring
          · have h1' : i.val ≠ r.val := fun h => h1 (Fin.ext h.symm)
            have h2' : j.val ≠ r.val := fun h => h2 (Fin.ext h.symm)
            simp [h1, h2, h1', h2']; ring
      simp only [hexp, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, hsum_const]
      dsimp [t]
      field_simp [hc1_pos.ne']
      nlinarith [hs2, hcm1]
    · let ri : Fin (c - 1) := ⟨i.val, hi⟩
      have hexp : ∀ r : Fin (c - 1), w i r * w j r = (if r = ri then -s else 0) + t := by
        intro r; dsimp [w]; rw [if_pos hi, if_neg hj]
        by_cases h1 : r = ri
        · subst h1; simp [ri]; ring
        · have h1' : i.val ≠ r.val := fun h => h1 (Fin.ext h.symm)
          simp [h1, h1']
      simp only [hexp, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, hsum_const]
      dsimp [t]; field_simp [hc1_pos.ne']; ring
    · let rj : Fin (c - 1) := ⟨j.val, hj⟩
      have hexp : ∀ r : Fin (c - 1), w i r * w j r = (if r = rj then -s else 0) + t := by
        intro r; dsimp [w]; rw [if_neg hi, if_pos hj]
        by_cases h2 : r = rj
        · subst h2; simp [rj]; ring
        · have h2' : j.val ≠ r.val := fun h => h2 (Fin.ext h.symm)
          simp [h2, h2']
      simp only [hexp, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, hsum_const]
      dsimp [t]; field_simp [hc1_pos.ne']; ring
    · exfalso
      have hi_eq : i.val = c - 1 := by omega
      have hj_eq : j.val = c - 1 := by omega
      exact hij (Fin.ext (hi_eq.trans hj_eq.symm))
  refine ⟨fun x => w (f x), fun x => ?_, fun x y hadj => ?_⟩
  · rw [hnorm (f x)]; exact hc1_pos
  · rw [hdot (f x) (f y) (hf x y hadj)]; norm_num

/-- **Wedge C Theorem C2.1 (Flat Strict Coloring ⇒ `(k+1)`-Dim Orthogonal Representation — `Zero sorry`):**
If `v : V → (Fin k → ℝ)` is a flat strict coloring of `Gᶜ` (`‖v_x‖² = 1` and `⟨v_x, v_y⟩ = -ε`
for every distinct non-adjacent pair of `G`, with `ε > 0`), then `u_x = (v_x, √ε) ∈ ℝ^{k+1}` is
an exact orthogonal representation of `G` in dimension `k + 1` (proving `k + 1 ≥ ξ(Gᶜ) ≥ ϑ(G)`)! -/
theorem thmC2_1_flatness_lovasz_orth_rep {V : Type*} {G : SimpleGraph V} {k : ℕ} {ε : ℝ}
    (hε : 0 < ε) (v : V → (Fin k → ℝ))
    (hunit : ∀ x, (∑ r : Fin k, v x r * v x r) = 1)
    (hflat : ∀ x y, x ≠ y → ¬ G.Adj x y → (∑ r : Fin k, v x r * v y r) = -ε) :
    ∃ u : V → (Fin (k + 1) → ℝ),
      (∀ x, (∑ r : Fin (k + 1), u x r * u x r) = 1 + ε) ∧
      (∀ x y, x ≠ y → ¬ G.Adj x y → (∑ r : Fin (k + 1), u x r * u y r) = 0) := by
  let u : V → (Fin (k + 1) → ℝ) := fun x r =>
    if h : r.val < k then v x ⟨r.val, h⟩ else Real.sqrt ε
  have hsum_split : ∀ f : Fin (k + 1) → ℝ,
      (∑ r : Fin (k + 1), f r) = (∑ r : Fin k, f r.castSucc) + f (Fin.last k) :=
    fun f => Fin.sum_univ_castSucc f
  refine ⟨u, fun x => ?_, fun x y hne hna => ?_⟩
  · rw [hsum_split]
    have h1 : ∀ r : Fin k, u x r.castSucc * u x r.castSucc = v x r * v x r := fun r => by
      simp [u, r.isLt]
    have h2 : u x (Fin.last k) * u x (Fin.last k) = ε := by
      simp only [u, Fin.val_last, lt_self_iff_false, ↓reduceDIte]
      exact Real.mul_self_sqrt hε.le
    rw [Finset.sum_congr rfl fun r _ => h1 r, hunit x, h2]
  · rw [hsum_split]
    have h1 : ∀ r : Fin k, u x r.castSucc * u y r.castSucc = v x r * v y r := fun r => by
      simp [u, r.isLt]
    have h2 : u x (Fin.last k) * u y (Fin.last k) = ε := by
      simp only [u, Fin.val_last, lt_self_iff_false, ↓reduceDIte]
      exact Real.mul_self_sqrt hε.le
    rw [Finset.sum_congr rfl fun r _ => h1 r, hflat x y hne hna, h2]; ring

/-- **Wedge C + Verifier Theorem C2.4 (Universal `d ≤ 4` Phase-Multiplicative No-Go — `Zero sorry`):**
For EVERY real phase angle `θ : ℝ`, there exists `d ∈ {1, 2, 3, 4}` with `cos(d · θ) > 0`!
Proved in 10 lines via Chebyshev polynomials `T₁..T₄` — strictly sharpening Dirichlet recurrence
by proving that NO complex/compact-group phase-multiplicative sign scheme can survive past `d = 4`! -/
theorem thmC2_4_universal_phase_nogo_d_le_4 (θ : ℝ) :
    ∃ d : ℕ, 1 ≤ d ∧ d ≤ 4 ∧ 0 < Real.cos ((d : ℝ) * θ) := by
  by_contra h
  push Not at h
  have h1 : Real.cos θ ≤ 0 := by simpa using h 1 (by omega) (by omega)
  have h2 : 2 * Real.cos θ ^ 2 - 1 ≤ 0 := by
    have := h 2 (by omega) (by omega)
    rw [show ((2 : ℕ) : ℝ) * θ = 2 * θ by norm_num, Real.cos_two_mul] at this
    exact this
  have h3 : 4 * Real.cos θ ^ 3 - 3 * Real.cos θ ≤ 0 := by
    have := h 3 (by omega) (by omega)
    rw [show ((3 : ℕ) : ℝ) * θ = 3 * θ by norm_num, Real.cos_three_mul] at this
    exact this
  have h4 : 8 * Real.cos θ ^ 4 - 8 * Real.cos θ ^ 2 + 1 ≤ 0 := by
    have := h 4 (by omega) (by omega)
    rw [show ((4 : ℕ) : ℝ) * θ = 2 * (2 * θ) by push_cast; ring, Real.cos_two_mul, Real.cos_two_mul] at this
    linarith
  nlinarith [sq_nonneg (Real.cos θ)]

end Stage19C2Proto
