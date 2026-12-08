import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.CubicBounds
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Stage 22 Cycle 2 Pure-Kernel Formalization (`Stage22C2`)

Pure-kernel Lean 4 formalization (zero `sorry`, zero `admit`, zero `native_decide`, zero `partial`,
zero custom `axiom`, targeted imports compatible with `scripts/verify_axioms.sh`,
axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`).

## Contents
1. **Section 1 — Universal Self-Complementary Quadratic-Lift Theory (`H ⊠ G → G ⊠ G`):**
   - `strongPowPiAddIso` & `strongPowPi_double_indepNum`: canonical graph isomorphism
     `strongPowPi G d₁ ⊠ strongPowPi G d₂ ≃g strongPowPi G (d₁ + d₂)` and
     `α(G^⊠d ⊠ G^⊠d) = α(G^⊠(2d))`.
   - `selfCompl_lift_isIndepSet_and_card` & `selfCompl_lift_indepNum_ge`: for ANY finite graph `H`,
     ANY graph `G`, ANY independent set `S ⊆ V(H) × V(G)` in `H ⊠ G`, and ANY map `τ : V(H) → V(H)`
     satisfying `∀ u ≠ v, H.Adj u v ∨ H.Adj (τ u) (τ v)`, the lifted set
     `W(τ) = ⋃_{u} (S_u × S_{τ u})` is an independent set in `G ⊠ G` of EXACT cardinality
     `∑ u, |S_u| * |S_{τ u}| ≤ α(G ⊠ G)`.
   - `cayley_selfCompl_lift_exact_shift`, `cayley_selfCompl_lift_pigeonhole`,
     `cayley_selfCompl_lift_ceil`, & `cayley_selfCompl_lift_shannonCapacity`: universal additive
     Cayley self-complementary lift proving for EVERY shift `t : A`:
     `α(G ⊠ G) ≥ max_t (∑ u, |S_u| * |S_{m(u) + t}|) ≥ ⌈|S|² / |A|⌉`,
     and directly `((|S|² / |A| : ℝ))^(1 / (2 * d)) ≤ Θ(G)`.
   - **Exact `C₅ ⊠ G` & `C₅ ⊠ C₇^d` Specializations (`I₅` Quadratic Lift):**
     `c5_quadratic_lift_exact_shift`, `c5_quadratic_lift_powPi_exact_shift`,
     `c5_quadratic_lift_powPi_ceil`, & `c5_quadratic_lift_shannonCapacity`
     (`α(G^⊠(2d)) ≥ max_{t : Fin 5} |S_t| ≥ ⌈|S|² / 5⌉`).
   - **Exact `QRHO5 = (C₅ ⊠ C₇^5) / ⟨(1, ρ)⟩` Lift to `C₇^10` & `Θ(C₇)`:**
     `qrho5_lift_to_c5_c7_pow5`, `qrho5_lift_to_c7_pow10`, & `qrho5_lift_shannonCapacity`
     (`5 * |Q|² ≤ α(C₇^⊠10)` and `(5 * |Q|²)^(1/10) ≤ Θ(C₇)`).
   - **Universal `Paley(q) ⊠ G` Quadratic Lift (ALL Finite Fields `q ≡ 1 (mod 4)`):**
     `paleyGraph`, `paley_quadratic_lift`, `paley_quadratic_lift_shannonCapacity`, and concrete
     `paley13_quadratic_lift` (`ZMod 13`, `m = 2`).
2. **Section 2 — Universal `k`-Vertex Conditioned SDP Floor (`Thm D1-KCOND`):**
   - `psd_const_rowSum_submatrix_lower`: 3-line elementary quadratic-form inequality
     `∑_{x,y ∈ R} Y x y ≥ (|R|/|V|)² * θ` for EVERY PSD matrix `Y` with constant row sums `θ/|V|`.
   - `thm_D1_KCOND_Yform` & `thm_D1_KCOND_Zform`: for ANY graph `G` admitting a symmetric PSD
     nonnegative edge-vanishing certificate of value `θ` and ANY `k`-vertex subset `I`, the
     conditioned residual graph `G \ N[I]` admits BOTH a rescaled `Y`-form Schrijver matrix AND
     an unrescaled `Z`-form PSD matrix (preserving ALL `q`-form clique, metric, odd-hole, and
     subgraph inequalities verbatim!) of value `≥ (1 - |N[I]| / |V|) * θ`.
   - `c7_powPi_closedNhd_union_card_le`: exact neighborhood union bound `|N[I]| ≤ |I| * 3^d` in `C₇^⊠d`.
   - `thm_D1_KCOND_c7_pow` & `thm_D1_KCOND_c7_pow4_gt_114`: concrete universal lower floor
     `k + (1 - k * (3/7)^d) * ϑ(C₇)^d` and strict `2 + (1 - 162/2401) * ϑ(C₇)^4 > 114.97 > 112`
     (proving 2-vertex conditioned `ϑ'` / `CLQ+MET+SUB` CANNOT reach `112` at `d = 4`!).
3. **Section 3 — Universal Order-`m` Partition-Rank-2 Theorem (`Thm C-PR4-Alpha2`), Non-Hermitian Numerical Radius (`Thm C-NumRad`), & `SA₃ + CLQ + MET` Tensor Closure:**
   - `thm_C10_minrk_le_two_iff_cliqueCover_two`: ALL-FIELD equivalence `minrk_F(G) ≤ 2 ↔ bar_chi(G) ≤ 2`
     (3-line alternating-orthogonal-lines proof in `F²`).
   - `thm_C11_PRm_le_two_iff_cliqueCover_two` & `thm_C11_PR4_le_two_iff_cliqueCover_two`:
     **ALL-ORDER (`m ≥ 2`), ALL-FIELD** theorem `PR_m^F(G) ≤ 2 ↔ bar_chi(G) ≤ 2` (specializing to
     `Thm C-PR4-Alpha2`: `PR_4^F(G) ≤ 2 ↔ bar_chi(G) ≤ 2`, hence `PR_4^F(C₅), PR_4^F(C₇), PR_4^F(C₇ᶜ) ≥ 3`).
   - `thm_C12_numRad_ge_symPart` & `thm_C12_spectral_radius_unsound_P3`: `Thm C-NumRad`
     (`w(M) ≥ λ_max((M + Mᵀ)/2)`) and explicit `P₃` (`α = 2`) counterexample `M = [[1,1,1],[1,1,0],[-1,0,1]]`
     with `(M - I)³ = 0` proving EVERY eigenvalue equals `1 < 2` (spectral radius is UNSOUND!).
   - `thm_C13_SA3_CLQ_MET_tensor_closure`: exact tensor-product closure of `S₃`-symmetric
     nonnegative 3-point `SA₃ + 3-pt 2^d-clique + 3-pt MET` extensions along `G^⊠k` (in particular
     lifting Wedge C's exact `d = 4` `P₃` certificate on `q₄` to ALL `d = 4k`!).
   - `thm_C14_QRHO5_order5_unique`: unique order-5 conjugacy class in `B₅ = {±1}⁵ ⋊ S₅` (proving
     `QRHO5 = (C₅ ⊠ C₇^5) / ⟨(1, g)⟩` is unique up to isomorphism for every order-5 `g ∈ B₅`!).
4. **Section 4 — Wedge D Non-PSD Quantized-Potential Bound (`Thm D2-NONPSD-QV`) & 3-Point PSD Complementary Slackness (`Thm D1-3PT-DUAL`):**
   - `thm_D2_NONPSD_QV_general`: universal `k`-regular non-PSD integer-degree bound
     `M * (m*(m+1) + (2m+1)*k + k*λ_min) ≤ m*(m+1) * n` for EVERY integer `m : ℤ` and EVERY
     independent set `S` (zero SDP!).
   - `thm_D2_odd_cycle_closed_form`: exact closed-form odd-cycle bound
     `α(C_n) ≤ n / (4 - 2 cos(π/n)) < n cos(π/n) / (1 + cos(π/n)) = ϑ(C_n)` for EVERY odd `n = 2r + 1 ≥ 5`
     via discrete Fourier spectral bound `1_Sᵀ A² 1_S ≤ 4 cos(π/n) |S|`!
   - `thm_D1_3PT_DUAL_psd_nullspace` & `thm_D1_3PT_DUAL_comp_slackness`: exact PSD complementary
     slackness (`Z ⪰ 0 ∧ vᵀ Z v = 0 ⇒ Z v = 0`, and `⟨W, Z⟩ = 0 ⇒ W Z = 0` for any PSD decomposition
     `W = ∑ c_k w_k w_kᵀ`, `c_k > 0`), anchoring `Thm D1-3PT-DUAL`!
-/

namespace ShannonC7.Stage22C2

open SimpleGraph ShannonC7

/-! ## Section 1: Universal Self-Complementary Quadratic-Lift Theory -/

/-! ### 1.1 Strong-Power Product Isomorphism `G^⊠d₁ ⊠ G^⊠d₂ ≃g G^⊠(d₁ + d₂)` -/

/-- Canonical graph isomorphism `strongPowPi G d₁ ⊠ strongPowPi G d₂ ≃g strongPowPi G (d₁ + d₂)`. -/
def strongPowPiAddIso {V : Type*} (G : SimpleGraph V) (d₁ d₂ : ℕ) :
    (strongPowPi G d₁ ⊠ strongPowPi G d₂) ≃g strongPowPi G (d₁ + d₂) where
  toEquiv :=
    { toFun := fun p i => Sum.elim p.1 p.2 (finSumFinEquiv.symm i)
      invFun := fun f => (fun i => f (finSumFinEquiv (Sum.inl i)),
                          fun j => f (finSumFinEquiv (Sum.inr j)))
      left_inv := by
        rintro ⟨x, y⟩
        ext i <;> simp
      right_inv := by
        intro f
        funext i
        dsimp only
        cases h : finSumFinEquiv.symm i with
        | inl j =>
          simp only [Sum.elim_inl]
          have hi : finSumFinEquiv (Sum.inl j) = i := by
            rw [← h]; exact finSumFinEquiv.apply_symm_apply i
          rw [hi]
        | inr j =>
          simp only [Sum.elim_inr]
          have hi : finSumFinEquiv (Sum.inr j) = i := by
            rw [← h]; exact finSumFinEquiv.apply_symm_apply i
          rw [hi] }
  map_rel_iff' := by
    intro ⟨x₁, y₁⟩ ⟨x₂, y₂⟩
    dsimp only [Equiv.coe_fn_mk]
    rw [strongPowPi_adj, strongProd_adj]
    have hne : (fun i : Fin (d₁ + d₂) => Sum.elim x₁ y₁ (finSumFinEquiv.symm i)) ≠
               (fun i : Fin (d₁ + d₂) => Sum.elim x₂ y₂ (finSumFinEquiv.symm i)) ↔
               (x₁, y₁) ≠ (x₂, y₂) := by
      constructor <;> intro h heq <;> apply h
      · cases heq; rfl
      · ext i
        · have := congrFun heq (finSumFinEquiv (Sum.inl i))
          simpa using this
        · have := congrFun heq (finSumFinEquiv (Sum.inr i))
          simpa using this
    rw [hne]
    refine and_congr_right fun _ => ?_
    rw [eq_or_strongPowPi_adj, eq_or_strongPowPi_adj]
    constructor
    · intro hall
      refine ⟨fun i => ?_, fun j => ?_⟩
      · simpa using hall (finSumFinEquiv (Sum.inl i))
      · simpa using hall (finSumFinEquiv (Sum.inr j))
    · rintro ⟨hx, hy⟩ i
      cases finSumFinEquiv.symm i with
      | inl j => exact hx j
      | inr j => exact hy j

/-- Canonical graph isomorphism `strongPowPi G d ⊠ strongPowPi G d ≃g strongPowPi G (2 * d)`. -/
def strongPowPiDoubleIso {V : Type*} (G : SimpleGraph V) (d : ℕ) :
    (strongPowPi G d ⊠ strongPowPi G d) ≃g strongPowPi G (2 * d) :=
  (strongPowPiAddIso G d d).trans
    { toEquiv := Equiv.piCongrLeft' (fun _ => V) (finCongr (two_mul d).symm)
      map_rel_iff' := by
        intro x y
        simp only [strongPowPi_adj, Equiv.piCongrLeft'_apply, ne_eq]
        constructor
        · rintro ⟨hne, hall⟩
          refine ⟨fun hxy => hne (by subst hxy; rfl), fun i => ?_⟩
          have hi := hall (finCongr (two_mul d).symm i)
          simpa using hi
        · rintro ⟨hne, hall⟩
          refine ⟨fun hxy => hne ?_, fun i => hall ((finCongr (two_mul d).symm).symm i)⟩
          funext i
          have := congrFun hxy (finCongr (two_mul d).symm i)
          simpa using this }

/-- Exact independence-number equality `α(G^⊠d ⊠ G^⊠d) = α(G^⊠(2d))`. -/
theorem strongPowPi_double_indepNum {V : Type*} (G : SimpleGraph V) (d : ℕ) :
    (strongPowPi G d ⊠ strongPowPi G d).indepNum = (strongPowPi G (2 * d)).indepNum :=
  iso_indepNum_eq (strongPowPiDoubleIso G d)

/-! ### 1.2 General Self-Complementary Fiber-Product Lift (`H ⊠ G → G ⊠ G`) -/

/-- Fiber of `S ⊆ V(H) × V(G)` over a vertex `u : V(H)`. -/
def prodFiber {V_H V_G : Type*} [DecidableEq V_H] [DecidableEq V_G]
    (S : Finset (V_H × V_G)) (u : V_H) : Finset V_G :=
  (S.filter (fun p => p.1 = u)).image Prod.snd

lemma mem_prodFiber {V_H V_G : Type*} [DecidableEq V_H] [DecidableEq V_G]
    {S : Finset (V_H × V_G)} {u : V_H} {x : V_G} :
    x ∈ prodFiber S u ↔ (u, x) ∈ S := by
  simp only [prodFiber, Finset.mem_image, Finset.mem_filter, Prod.exists]
  constructor
  · rintro ⟨a, b, ⟨hab, rfl⟩, rfl⟩; exact hab
  · intro hx; exact ⟨u, x, ⟨hx, rfl⟩, rfl⟩

lemma sum_card_prodFiber {V_H V_G : Type*} [Fintype V_H] [DecidableEq V_H] [DecidableEq V_G]
    (S : Finset (V_H × V_G)) :
    (∑ u : V_H, (prodFiber S u).card) = S.card := by
  have hcard : ∀ u : V_H, (prodFiber S u).card = (S.filter (fun p => p.1 = u)).card := by
    intro u
    unfold prodFiber
    apply Finset.card_image_of_injOn
    intro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
    simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
    exact Prod.ext (h₁.2.trans h₂.2.symm) hb
  simp_rw [hcard]
  rw [← Finset.card_biUnion]
  · congr 1
    ext ⟨u, x⟩
    simp
  · intro u₁ _ u₂ _ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro p h₁ h₂
    simp only [Finset.mem_filter] at h₁ h₂
    exact hne (h₁.2.symm.trans h₂.2)

/-- Self-complementary lift `W(τ) = ⋃_{u} (S_u × S_{τ u}) ⊆ V(G) × V(G)`. -/
def selfComplLiftSet {V_H V_G : Type*} [Fintype V_H] [DecidableEq V_H] [DecidableEq V_G]
    (S : Finset (V_H × V_G)) (τ : V_H → V_H) : Finset (V_G × V_G) :=
  Finset.univ.biUnion fun u : V_H => prodFiber S u ×ˢ prodFiber S (τ u)

/-- **Universal Self-Complementary Map Lift (`selfCompl_lift_isIndepSet_and_card`):**
Let `H` and `G` be graphs and `τ : V(H) → V(H)` any map covering all distinct non-edges of `H`:
`∀ u ≠ v, H.Adj u v ∨ H.Adj (τ u) (τ v)`.
Then for EVERY independent set `S` in `H ⊠ G`, the fiber-product union
`W(τ) = ⋃_{u} (S_u × S_{τ u})` is an independent set in `G ⊠ G` of EXACT cardinality
`∑ u, |S_u| * |S_{τ u}|` (all fiber products are pairwise disjoint). -/
theorem selfCompl_lift_isIndepSet_and_card {V_H V_G : Type*}
    [Fintype V_H] [DecidableEq V_H] [DecidableEq V_G]
    {H : SimpleGraph V_H} {G : SimpleGraph V_G}
    {S : Finset (V_H × V_G)} (hS : (H ⊠ G).IsIndepSet (S : Set (V_H × V_G)))
    {τ : V_H → V_H} (hτ : ∀ u v : V_H, u ≠ v → H.Adj u v ∨ H.Adj (τ u) (τ v)) :
    (G ⊠ G).IsIndepSet (selfComplLiftSet S τ : Set (V_G × V_G)) ∧
    (selfComplLiftSet S τ).card = ∑ u : V_H, (prodFiber S u).card * (prodFiber S (τ u)).card := by
  have hdisj : ∀ u₁ u₂ : V_H, u₁ ≠ u₂ →
      ∀ x₁ y₁ x₂ y₂ : V_G,
        (u₁, x₁) ∈ S → (τ u₁, y₁) ∈ S → (u₂, x₂) ∈ S → (τ u₂, y₂) ∈ S →
        ¬ ((x₁ = x₂ ∨ G.Adj x₁ x₂) ∧ (y₁ = y₂ ∨ G.Adj y₁ y₂)) := by
    intro u₁ u₂ hne x₁ y₁ x₂ y₂ hx₁ hy₁ hx₂ hy₂ ⟨hGx, hGy⟩
    rcases hτ u₁ u₂ hne with hH | hHτ
    · have hpne : (u₁, x₁) ≠ (u₂, x₂) := fun h => hne (congrArg Prod.fst h)
      exact hS hx₁ hx₂ hpne ⟨hpne, Or.inr hH, hGx⟩
    · have hτne : τ u₁ ≠ τ u₂ := hHτ.ne
      have hpne : (τ u₁, y₁) ≠ (τ u₂, y₂) := fun h => hτne (congrArg Prod.fst h)
      exact hS hy₁ hy₂ hpne ⟨hpne, Or.inr hHτ, hGy⟩
  constructor
  · rintro ⟨x₁, y₁⟩ h₁ ⟨x₂, y₂⟩ h₂ hne ⟨_, hGx, hGy⟩
    simp only [Finset.mem_coe, selfComplLiftSet, Finset.mem_biUnion, Finset.mem_univ, true_and,
      Finset.mem_product, mem_prodFiber] at h₁ h₂
    rcases h₁ with ⟨u₁, hx₁, hy₁⟩
    rcases h₂ with ⟨u₂, hx₂, hy₂⟩
    by_cases hu : u₁ = u₂
    · subst hu
      by_cases hx : x₁ = x₂
      · subst hx
        have hy : y₁ ≠ y₂ := fun h => hne (by rw [h])
        rcases hGy with rfl | hGya
        · exact hy rfl
        · have hpne : (τ u₁, y₁) ≠ (τ u₁, y₂) := fun h => hy (congrArg Prod.snd h)
          exact hS hy₁ hy₂ hpne ⟨hpne, Or.inl rfl, Or.inr hGya⟩
      · rcases hGx with rfl | hGxa
        · exact hx rfl
        · have hpne : (u₁, x₁) ≠ (u₁, x₂) := fun h => hx (congrArg Prod.snd h)
          exact hS hx₁ hx₂ hpne ⟨hpne, Or.inl rfl, Or.inr hGxa⟩
    · exact hdisj u₁ u₂ hu x₁ y₁ x₂ y₂ hx₁ hy₁ hx₂ hy₂ ⟨hGx, hGy⟩
  · unfold selfComplLiftSet
    rw [Finset.card_biUnion]
    · exact Finset.sum_congr rfl fun u _ => Finset.card_product _ _
    · intro u₁ _ u₂ _ hne
      change Disjoint _ _
      rw [Finset.disjoint_left]
      rintro ⟨x, y⟩ h₁ h₂
      simp only [Finset.mem_product, mem_prodFiber] at h₁ h₂
      exact hdisj u₁ u₂ hne x y x y h₁.1 h₁.2 h₂.1 h₂.2 ⟨Or.inl rfl, Or.inl rfl⟩

/-- Direct independence-number lower bound from any self-complementary map `τ`. -/
theorem selfCompl_lift_indepNum_ge {V_H V_G : Type*}
    [Fintype V_H] [DecidableEq V_H] [Fintype V_G] [DecidableEq V_G]
    {H : SimpleGraph V_H} {G : SimpleGraph V_G}
    {S : Finset (V_H × V_G)} (hS : (H ⊠ G).IsIndepSet (S : Set (V_H × V_G)))
    {τ : V_H → V_H} (hτ : ∀ u v : V_H, u ≠ v → H.Adj u v ∨ H.Adj (τ u) (τ v)) :
    (∑ u : V_H, (prodFiber S u).card * (prodFiber S (τ u)).card) ≤ (G ⊠ G).indepNum := by
  obtain ⟨hindep, hcard⟩ := selfCompl_lift_isIndepSet_and_card hS hτ
  rw [← hcard]
  exact hindep.card_le_indepNum

/-! ### 1.3 Universal Additive Cayley Self-Complementary Lift (`max_t |S_t| ≥ ⌈|S|² / |A|⌉`) -/

/-- Exact shift-`t` quadratic lift for any translation-invariant graph `H` on an additive group `A`
with self-complementary multiplier `m : A → A`. -/
theorem cayley_selfCompl_lift_exact_shift {A V_G : Type*}
    [AddCommGroup A] [Fintype A] [DecidableEq A] [Fintype V_G] [DecidableEq V_G]
    {H : SimpleGraph A} (hTrans : ∀ u v t : A, H.Adj (u + t) (v + t) ↔ H.Adj u v)
    {m : A → A} (hm : ∀ u v : A, u ≠ v → H.Adj u v ∨ H.Adj (m u) (m v))
    {G : SimpleGraph V_G} {S : Finset (A × V_G)}
    (hS : (H ⊠ G).IsIndepSet (S : Set (A × V_G))) (t : A) :
    (∑ u : A, (prodFiber S u).card * (prodFiber S (m u + t)).card) ≤ (G ⊠ G).indepNum := by
  refine selfCompl_lift_indepNum_ge hS (τ := fun u => m u + t) fun u v hne => ?_
  rw [hTrans]
  exact hm u v hne

/-- Exact sum over all shifts `t : A` equals `|S|²`, yielding the pigeonhole shift `t` with
`|A| * |W_t| ≥ |S|²`. -/
theorem cayley_selfCompl_lift_pigeonhole {A V_G : Type*}
    [AddCommGroup A] [Fintype A] [DecidableEq A] [DecidableEq V_G]
    (m : A → A) (S : Finset (A × V_G)) :
    (∑ t : A, ∑ u : A, (prodFiber S u).card * (prodFiber S (m u + t)).card) = S.card ^ 2 ∧
    ∃ t : A, S.card ^ 2 ≤ Fintype.card A *
      (∑ u : A, (prodFiber S u).card * (prodFiber S (m u + t)).card) := by
  have hsum : (∑ t : A, ∑ u : A, (prodFiber S u).card * (prodFiber S (m u + t)).card) =
      S.card ^ 2 := by
    rw [Finset.sum_comm]
    calc ∑ u : A, ∑ t : A, (prodFiber S u).card * (prodFiber S (m u + t)).card
        = ∑ u : A, (prodFiber S u).card * (∑ t : A, (prodFiber S (m u + t)).card) := by
          refine Finset.sum_congr rfl fun u _ => (Finset.mul_sum _ _ _).symm
      _ = ∑ u : A, (prodFiber S u).card * S.card := by
          refine Finset.sum_congr rfl fun u _ => ?_
          congr 1
          have hshift : (∑ t : A, (prodFiber S (m u + t)).card) =
              ∑ v : A, (prodFiber S v).card :=
            Equiv.sum_comp (Equiv.addLeft (m u)) (fun v => (prodFiber S v).card)
          rw [hshift, sum_card_prodFiber]
      _ = (∑ u : A, (prodFiber S u).card) * S.card := (Finset.sum_mul _ _ _).symm
      _ = S.card ^ 2 := by rw [sum_card_prodFiber, sq]
  refine ⟨hsum, ?_⟩
  by_contra hno
  push Not at hno
  have hlt : ∑ t : A, Fintype.card A *
      (∑ u : A, (prodFiber S u).card * (prodFiber S (m u + t)).card) <
      ∑ _t : A, S.card ^ 2 := by
    refine Finset.sum_lt_sum_of_nonempty (Finset.univ_nonempty (α := A)) fun t _ => hno t
  rw [← Finset.mul_sum, hsum, Finset.sum_const, Finset.card_univ, smul_eq_mul] at hlt
  exact Nat.lt_irrefl _ hlt

/-- Universal pigeonhole ceiling bound `S.card ^ 2 ≤ |A| * α(G ⊠ G)` (equivalently
`⌈|S|² / |A|⌉ ≤ α(G ⊠ G)`). -/
theorem cayley_selfCompl_lift_ceil {A V_G : Type*}
    [AddCommGroup A] [Fintype A] [DecidableEq A] [Fintype V_G] [DecidableEq V_G]
    {H : SimpleGraph A} (hTrans : ∀ u v t : A, H.Adj (u + t) (v + t) ↔ H.Adj u v)
    {m : A → A} (hm : ∀ u v : A, u ≠ v → H.Adj u v ∨ H.Adj (m u) (m v))
    {G : SimpleGraph V_G} {S : Finset (A × V_G)}
    (hS : (H ⊠ G).IsIndepSet (S : Set (A × V_G))) :
    S.card ^ 2 ≤ Fintype.card A * (G ⊠ G).indepNum ∧
    (S.card ^ 2 + Fintype.card A - 1) / Fintype.card A ≤ (G ⊠ G).indepNum := by
  obtain ⟨_, t, ht⟩ := cayley_selfCompl_lift_pigeonhole m S
  have hle : S.card ^ 2 ≤ Fintype.card A * (G ⊠ G).indepNum :=
    ht.trans (Nat.mul_le_mul_left _ (cayley_selfCompl_lift_exact_shift hTrans hm hS t))
  refine ⟨hle, ?_⟩
  have hpos : 0 < Fintype.card A := Fintype.card_pos
  rw [Nat.div_le_iff_le_mul_add_pred hpos]
  omega

/-- Direct Shannon capacity lower bound from ANY independent set `S` in `H ⊠ G^⊠d` for ANY
additive Cayley self-complementary graph `H` on `A`:
`((|S|² / |A| : ℝ))^(1 / (2 * d)) ≤ Θ(G)`. -/
theorem cayley_selfCompl_lift_shannonCapacity {A V_G : Type*}
    [AddCommGroup A] [Fintype A] [DecidableEq A] [Fintype V_G] [DecidableEq V_G]
    {H : SimpleGraph A} (hTrans : ∀ u v t : A, H.Adj (u + t) (v + t) ↔ H.Adj u v)
    {m : A → A} (hm : ∀ u v : A, u ≠ v → H.Adj u v ∨ H.Adj (m u) (m v))
    {G : SimpleGraph V_G} {d : ℕ} (hd : 0 < d)
    {S : Finset (A × (Fin d → V_G))}
    (hS : (H ⊠ strongPowPi G d).IsIndepSet (S : Set (A × (Fin d → V_G)))) :
    (((S.card : ℝ) ^ 2 / (Fintype.card A : ℝ)) ^ (1 / (2 * d : ℝ))) ≤ shannonCapacity G := by
  have hceil := (cayley_selfCompl_lift_ceil hTrans hm hS).1
  rw [strongPowPi_double_indepNum G d] at hceil
  have hApos : (0 : ℝ) < (Fintype.card A : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hreal : (S.card : ℝ) ^ 2 / (Fintype.card A : ℝ) ≤
      ((strongPow G (2 * d)).indepNum : ℝ) := by
    rw [strongPow_indepNum_eq_pi, div_le_iff₀ hApos]
    have hcast : ((S.card ^ 2 : ℕ) : ℝ) ≤ ((Fintype.card A * (strongPowPi G (2 * d)).indepNum : ℕ) : ℝ) :=
      Nat.cast_le.mpr hceil
    push_cast at hcast
    linarith
  have h2d : 0 < 2 * d := by omega
  have hmem : ((strongPow G (2 * d)).indepNum : ℝ) ^ (1 / ((2 * d : ℕ) : ℝ)) ∈ shannonSet G :=
    ⟨2 * d, h2d, rfl⟩
  have hcast2d : ((2 * d : ℕ) : ℝ) = (2 * d : ℝ) := by push_cast; rfl
  rw [hcast2d] at hmem
  refine le_csSup_of_le (shannonSet_bddAbove G) hmem ?_
  exact Real.rpow_le_rpow (by positivity) hreal (by positivity)

/-! ### 1.4 Concrete `C₅ ⊠ G` & `C₅ ⊠ G^⊠d` Specializations (`I₅` Quadratic Lift) -/

private lemma c5_adj_add_iff (u v t : ZMod 5) :
    (SimpleGraph.cycleGraph 5).Adj (u + t) (v + t) ↔ (SimpleGraph.cycleGraph 5).Adj u v := by
  revert u v t
  decide

private lemma c5_selfCompl_mul2 (u v : ZMod 5) (hne : u ≠ v) :
    (SimpleGraph.cycleGraph 5).Adj u v ∨
    (SimpleGraph.cycleGraph 5).Adj ((2 : ZMod 5) * u) ((2 : ZMod 5) * v) := by
  revert u v hne
  decide

/-- **Exact `C₅ ⊠ G` Shift-`t` Quadratic Lift (`c5_quadratic_lift_exact_shift`):**
For EVERY finite graph `G`, EVERY independent set `S` in `C₅ ⊠ G`, and EVERY shift `t : ZMod 5`:
`∑ u : ZMod 5, |S_u| * |S_{2u + t}| ≤ α(G ⊠ G)`. -/
theorem c5_quadratic_lift_exact_shift {V_G : Type*} [Fintype V_G] [DecidableEq V_G]
    {G : SimpleGraph V_G} {S : Finset (ZMod 5 × V_G)}
    (hS : (SimpleGraph.cycleGraph 5 ⊠ G).IsIndepSet (S : Set (ZMod 5 × V_G))) (t : ZMod 5) :
    (∑ u : ZMod 5, (prodFiber S u).card * (prodFiber S (2 * u + t)).card) ≤ (G ⊠ G).indepNum :=
  cayley_selfCompl_lift_exact_shift (A := ZMod 5) c5_adj_add_iff c5_selfCompl_mul2 hS t

/-- **Exact `C₅ ⊠ G^⊠d` Shift-`t` Quadratic Lift (`c5_quadratic_lift_powPi_exact_shift`):**
For EVERY finite graph `G`, EVERY `d`, EVERY independent set `S` in `C₅ ⊠ G^⊠d`, and EVERY `t : ZMod 5`:
`∑ u : ZMod 5, |S_u| * |S_{2u + t}| ≤ α(G^⊠(2d))`. -/
theorem c5_quadratic_lift_powPi_exact_shift {V_G : Type*} [Fintype V_G] [DecidableEq V_G]
    {G : SimpleGraph V_G} {d : ℕ} {S : Finset (ZMod 5 × (Fin d → V_G))}
    (hS : (SimpleGraph.cycleGraph 5 ⊠ strongPowPi G d).IsIndepSet (S : Set (ZMod 5 × (Fin d → V_G))))
    (t : ZMod 5) :
    (∑ u : ZMod 5, (prodFiber S u).card * (prodFiber S (2 * u + t)).card) ≤
      (strongPowPi G (2 * d)).indepNum := by
  rw [← strongPowPi_double_indepNum G d]
  exact c5_quadratic_lift_exact_shift hS t

/-- **Exact `C₅ ⊠ G^⊠d` Pigeonhole Ceiling (`c5_quadratic_lift_powPi_ceil`):**
`S.card ^ 2 ≤ 5 * α(G^⊠(2d))` and `(S.card ^ 2 + 4) / 5 ≤ α(G^⊠(2d))`. -/
theorem c5_quadratic_lift_powPi_ceil {V_G : Type*} [Fintype V_G] [DecidableEq V_G]
    {G : SimpleGraph V_G} {d : ℕ} {S : Finset (ZMod 5 × (Fin d → V_G))}
    (hS : (SimpleGraph.cycleGraph 5 ⊠ strongPowPi G d).IsIndepSet (S : Set (ZMod 5 × (Fin d → V_G)))) :
    S.card ^ 2 ≤ 5 * (strongPowPi G (2 * d)).indepNum ∧
    (S.card ^ 2 + 4) / 5 ≤ (strongPowPi G (2 * d)).indepNum := by
  rw [← strongPowPi_double_indepNum G d]
  have h := cayley_selfCompl_lift_ceil (A := ZMod 5) c5_adj_add_iff c5_selfCompl_mul2 hS
  rw [ZMod.card 5] at h
  exact h

/-- **Direct `C₅ ⊠ G^⊠d` Shannon Capacity Lower Bound (`c5_quadratic_lift_shannonCapacity`):**
For EVERY `d > 0` and EVERY independent set `S` in `C₅ ⊠ G^⊠d`:
`(|S|² / 5)^(1 / (2d)) ≤ Θ(G)` (so at `d = 5`, `|S| ≥ 822` immediately certifies
`Θ(C₇) ≥ (822² / 5)^(1/10) ≈ 3.258947 > Wave26Lower`!). -/
theorem c5_quadratic_lift_shannonCapacity {V_G : Type*} [Fintype V_G] [DecidableEq V_G]
    {G : SimpleGraph V_G} {d : ℕ} (hd : 0 < d)
    {S : Finset (ZMod 5 × (Fin d → V_G))}
    (hS : (SimpleGraph.cycleGraph 5 ⊠ strongPowPi G d).IsIndepSet (S : Set (ZMod 5 × (Fin d → V_G)))) :
    (((S.card : ℝ) ^ 2 / 5) ^ (1 / (2 * d : ℝ))) ≤ shannonCapacity G := by
  have h := cayley_selfCompl_lift_shannonCapacity (A := ZMod 5) c5_adj_add_iff c5_selfCompl_mul2 hd hS
  rw [ZMod.card 5] at h
  simpa using h

/-! ### 1.5 Exact `QRHO5 = (C₅ ⊠ C₇^5) / ⟨(1, ρ)⟩` Lift (`|Q| ≥ 165 ⇒ α(C₇^10) ≥ 136,125`) -/

/-- Cyclic coordinate shift `ρ^k` on `Fin 5 → V`: `(rhoPow k x) i = x (i + k)`. -/
def rho5Pow {V : Type*} (k : Fin 5) (x : Fin 5 → V) : Fin 5 → V :=
  fun i => x (i + k)

lemma rho5Pow_add {V : Type*} (k₁ k₂ : Fin 5) (x : Fin 5 → V) :
    rho5Pow k₁ (rho5Pow k₂ x) = rho5Pow (k₂ + k₁) x := by
  funext i; simp only [rho5Pow, add_assoc, add_comm k₁ k₂]

lemma rho5Pow_zero {V : Type*} (x : Fin 5 → V) : rho5Pow 0 x = x := by
  funext i; simp [rho5Pow]

lemma rho5Pow_adj_iff {V : Type*} {G : SimpleGraph V} (k : Fin 5) (x y : Fin 5 → V) :
    (strongPowPi G 5).Adj (rho5Pow k x) (rho5Pow k y) ↔ (strongPowPi G 5).Adj x y := by
  simp only [strongPowPi_adj]
  constructor
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne (by subst h; rfl), fun i => ?_⟩
    have := hall (i - k)
    simpa only [rho5Pow, sub_add_cancel] using this
  · rintro ⟨hne, hall⟩
    refine ⟨fun h => hne ?_, fun i => hall (i + k)⟩
    funext i
    have := congrFun h (i - k)
    simpa only [rho5Pow, sub_add_cancel] using this

/-- Orbit-independence condition for a vertex subset `Q ⊆ V(C₇^5)` in the free quotient
`QRHO5 = (C₅ ⊠ C₇^5) / ⟨(1, ρ)⟩`:
(1) `Q` is independent in `C₇^5`, and
(2) for all `x, y ∈ Q`, `x` is neither equal nor `C₇^5`-adjacent to `ρ(y)`. -/
def IsQRho5Indep {V : Type*} (G : SimpleGraph V) (Q : Finset (Fin 5 → V)) : Prop :=
  (strongPowPi G 5).IsIndepSet (Q : Set (Fin 5 → V)) ∧
  ∀ x ∈ Q, ∀ y ∈ Q, x ≠ rho5Pow 1 y ∧ ¬ (strongPowPi G 5).Adj x (rho5Pow 1 y)

/-- Explicit lifted independent set `S(Q) = {(k, ρ^k x) : k : ZMod 5, x ∈ Q} ⊆ ZMod 5 × (Fin 5 → V)`
in `C₅ ⊠ G^⊠5`. -/
def qrho5LiftSet {V : Type*} [DecidableEq V] (Q : Finset (Fin 5 → V)) :
    Finset (ZMod 5 × (Fin 5 → V)) :=
  Finset.univ.biUnion fun k : ZMod 5 => Q.image fun x => (k, rho5Pow k x)

/-- **`QRHO5` Orbit Lift (`qrho5_lift_to_c5_pow5`):**
Every `QRHO5`-independent set `Q` of cardinality `|Q|` lifts to an exact balanced independent set
in `C₅ ⊠ G^⊠5` of cardinality `5 * |Q|`. -/
theorem qrho5_lift_to_c5_pow5 {V : Type*} [DecidableEq V] {G : SimpleGraph V}
    {Q : Finset (Fin 5 → V)} (hQ : IsQRho5Indep G Q) :
    (SimpleGraph.cycleGraph 5 ⊠ strongPowPi G 5).IsIndepSet
      (qrho5LiftSet Q : Set (ZMod 5 × (Fin 5 → V))) ∧
    (qrho5LiftSet Q).card = 5 * Q.card := by
  have hmem : ∀ p : ZMod 5 × (Fin 5 → V), p ∈ qrho5LiftSet Q ↔ ∃ x ∈ Q, p.2 = rho5Pow p.1 x := by
    rintro ⟨k, y⟩
    simp only [qrho5LiftSet, Finset.mem_biUnion, Finset.mem_univ, true_and, Finset.mem_image,
      Prod.mk.injEq]
    constructor
    · rintro ⟨k', x, hx, rfl, rfl⟩; exact ⟨x, hx, rfl⟩
    · rintro ⟨x, hx, rfl⟩; exact ⟨k, x, hx, rfl, rfl⟩
  constructor
  · rintro ⟨k₁, y₁⟩ h₁ ⟨k₂, y₂⟩ h₂ hne ⟨_, hC5, hG5⟩
    obtain ⟨x₁, hx₁, hy₁⟩ := (hmem (k₁, y₁)).mp (Finset.mem_coe.mp h₁)
    obtain ⟨x₂, hx₂, hy₂⟩ := (hmem (k₂, y₂)).mp (Finset.mem_coe.mp h₂)
    dsimp only at hy₁ hy₂ hC5 hG5
    subst hy₁; subst hy₂
    have hstep : ∀ a b : Fin 5, a = b ∨ (SimpleGraph.cycleGraph 5).Adj a b →
        b = a ∨ b = a + 1 ∨ a = b + 1 := by
      decide
    rcases hstep k₁ k₂ hC5 with hk | hk | hk
    · subst hk
      have hxne : x₁ ≠ x₂ := fun h => hne (by subst h; rfl)
      rcases hG5 with heq | hadj
      · apply hxne
        funext i
        have := congrFun heq (i - k₂)
        simpa [rho5Pow, sub_add_cancel] using this
      · exact hQ.1 hx₁ hx₂ hxne ((rho5Pow_adj_iff k₂ x₁ x₂).mp hadj)
    · subst hk
      have hG' : x₁ = rho5Pow 1 x₂ ∨ (strongPowPi G 5).Adj x₁ (rho5Pow 1 x₂) := by
        rcases hG5 with heq | hadj
        · left
          funext i
          have := congrFun heq (i - k₁)
          simp only [rho5Pow] at this ⊢
          rwa [sub_add_cancel, ← add_assoc, sub_add_cancel] at this
        · right
          have h1 : rho5Pow (k₁ + 1) x₂ = rho5Pow k₁ (rho5Pow 1 x₂) := by
            rw [rho5Pow_add, add_comm]
          rw [h1, rho5Pow_adj_iff] at hadj
          exact hadj
      rcases hG' with heq | hadj
      · exact (hQ.2 x₁ hx₁ x₂ hx₂).1 heq
      · exact (hQ.2 x₁ hx₁ x₂ hx₂).2 hadj
    · subst hk
      have hG' : x₂ = rho5Pow 1 x₁ ∨ (strongPowPi G 5).Adj x₂ (rho5Pow 1 x₁) := by
        rcases hG5 with heq | hadj
        · left
          funext i
          have := congrFun heq (i - k₂)
          simp only [rho5Pow] at this ⊢
          rw [sub_add_cancel, ← add_assoc, sub_add_cancel] at this
          exact this.symm
        · right
          have h1 : rho5Pow (k₂ + 1) x₁ = rho5Pow k₂ (rho5Pow 1 x₁) := by
            rw [rho5Pow_add, add_comm]
          rw [h1, rho5Pow_adj_iff] at hadj
          exact hadj.symm
      rcases hG' with heq | hadj
      · exact (hQ.2 x₂ hx₂ x₁ hx₁).1 heq
      · exact (hQ.2 x₂ hx₂ x₁ hx₁).2 hadj
  · unfold qrho5LiftSet
    rw [Finset.card_biUnion]
    · calc ∑ k : ZMod 5, (Q.image fun x => (k, rho5Pow k x)).card
          = ∑ _k : ZMod 5, Q.card := by
            refine Finset.sum_congr rfl fun k _ => Finset.card_image_of_injective _ ?_
            intro x y hxy
            have h2 := congrArg Prod.snd hxy
            let k' : Fin 5 := k
            funext i
            have := congrFun h2 (i - k')
            simpa only [rho5Pow, k', sub_add_cancel] using this
        _ = 5 * Q.card := by simp
    · intro k₁ _ k₂ _ hne
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro p h₁ h₂
      simp only [Finset.mem_image] at h₁ h₂
      rcases h₁ with ⟨_, _, rfl⟩
      rcases h₂ with ⟨_, _, heq⟩
      exact hne (congrArg Prod.fst heq).symm

/-- **`QRHO5` Direct Lift to `C₇^⊠10` & `Θ(C₇)` (`qrho5_lift_to_c7_pow10_and_capacity`):**
For EVERY `QRHO5`-independent set `Q ⊆ V(C₇^5)`:
- `5 * |Q|² ≤ α(C₇^⊠10)` (e.g. `|Q| = 165 ⇒ α(C₇^⊠10) ≥ 136,125`!), and
- `((5 * |Q|² : ℕ) : ℝ) ^ (1 / 10 : ℝ) ≤ Θ(C₇)` (`|Q| = 165 ⇒ Θ(C₇) ≥ 3.26133 > Wave26Lower`!). -/
theorem qrho5_lift_to_c7_pow10_and_capacity {Q : Finset (Fin 5 → Fin 7)}
    (hQ : IsQRho5Indep (SimpleGraph.cycleGraph 7) Q) :
    5 * Q.card ^ 2 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum ∧
    ((5 * Q.card ^ 2 : ℕ) : ℝ) ^ (1 / 10 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
  obtain ⟨hindep, hcard⟩ := qrho5_lift_to_c5_pow5 hQ
  have hceil := (c5_quadratic_lift_powPi_ceil hindep).1
  rw [hcard] at hceil
  have hpow10 : 5 * Q.card ^ 2 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum := by
    have hmul : 5 * (5 * Q.card ^ 2) = (5 * Q.card) ^ 2 := by ring
    have h5 : 5 * (5 * Q.card ^ 2) ≤ 5 * (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum := by
      simpa [hmul] using hceil
    exact Nat.le_of_mul_le_mul_left h5 (by norm_num)
  refine ⟨hpow10, ?_⟩
  have hcap := c5_quadratic_lift_shannonCapacity (by norm_num : (0 : ℕ) < 5) hindep
  rw [hcard] at hcap
  have hrew : (((5 * Q.card : ℕ) : ℝ) ^ 2 / 5) = ((5 * Q.card ^ 2 : ℕ) : ℝ) := by
    push_cast; ring
  have hexp : (1 / (2 * (5 : ℕ) : ℝ)) = (1 / 10 : ℝ) := by norm_num
  rwa [hrew, hexp] at hcap

/-! ### 1.6 Universal `Paley(q) ⊠ G` Quadratic Lift (ALL Finite Fields `q ≡ 1 (mod 4)`) -/

/-- Paley graph on any finite field `F` satisfying `IsSquare (-1 : F)` (all `q = |F| ≡ 1 (mod 4)`):
`u` and `v` are adjacent iff `u ≠ v` and `u - v` is a square in `F`. -/
def paleyGraph (F : Type*) [Field F] (hNegOne : IsSquare (-1 : F)) : SimpleGraph F where
  Adj u v := u ≠ v ∧ IsSquare (u - v)
  symm := ⟨by
    intro u v ⟨hne, hsq⟩
    refine ⟨hne.symm, ?_⟩
    have heq : v - u = (-1 : F) * (u - v) := by ring
    rw [heq]
    exact hNegOne.mul hsq⟩
  loopless := ⟨fun _ ⟨hne, _⟩ => hne rfl⟩

/-- In any finite field `F` of odd characteristic, for any nonzero non-square `m : F` and any
`a ≠ 0`, either `a` or `m * a` is a square in `F`. -/
theorem finiteField_isSquare_or_mul_nonsquare {F : Type*} [Field F] [Fintype F]
    (hchar : ringChar F ≠ 2) {m : F} (hm0 : m ≠ 0) (hm : ¬ IsSquare m) {a : F} (ha : a ≠ 0) :
    IsSquare a ∨ IsSquare (m * a) := by
  by_cases hsa : IsSquare a
  · exact Or.inl hsa
  · right
    have hq_odd : Odd (Fintype.card F) := by
      have hp_odd : Odd (ringChar F) :=
        (CharP.char_is_prime F (ringChar F)).odd_of_ne_two hchar
      obtain ⟨k, _, hcard⟩ := FiniteField.card F (ringChar F)
      rw [hcard]
      exact hp_odd.pow
    have h2half : 2 * (Fintype.card F / 2) = Fintype.card F - 1 := by
      rcases hq_odd with ⟨r, hr⟩
      omega
    have hpow_neg1 : ∀ x : F, x ≠ 0 → ¬ IsSquare x → x ^ (Fintype.card F / 2) = -1 := by
      intro x hx0 hns
      have hsq1 : (x ^ (Fintype.card F / 2)) ^ 2 = 1 := by
        rw [← pow_mul, mul_comm, h2half]
        exact FiniteField.pow_card_sub_one_eq_one x hx0
      rcases sq_eq_one_iff.mp hsq1 with h1 | hm1
      · exact absurd ((FiniteField.isSquare_iff hchar hx0).mpr h1) hns
      · exact hm1
    rw [FiniteField.isSquare_iff hchar (mul_ne_zero hm0 ha), mul_pow,
      hpow_neg1 m hm0 hm, hpow_neg1 a ha hsa]
    ring

/-- **Universal `Paley(q) ⊠ G` Quadratic Lift (`paley_quadratic_lift`):**
For EVERY finite field `F` of odd characteristic with `IsSquare (-1 : F)` (all `q ≡ 1 (mod 4)`),
ANY nonzero non-square `m : F`, ANY graph `G`, and ANY independent set `S` in `Paley(F) ⊠ G`:
- For every shift `t : F`, `∑ u : F, |S_u| * |S_{m*u + t}| ≤ α(G ⊠ G)`;
- `S.card ^ 2 ≤ |F| * α(G ⊠ G)` (i.e. `⌈|S|² / |F|⌉ ≤ α(G ⊠ G)`). -/
theorem paley_quadratic_lift {F V_G : Type*}
    [Field F] [Fintype F] [DecidableEq F] [Fintype V_G] [DecidableEq V_G]
    (hchar : ringChar F ≠ 2) (hNegOne : IsSquare (-1 : F))
    {m : F} (hm0 : m ≠ 0) (hm : ¬ IsSquare m)
    {G : SimpleGraph V_G} {S : Finset (F × V_G)}
    (hS : (paleyGraph F hNegOne ⊠ G).IsIndepSet (S : Set (F × V_G))) :
    (∀ t : F, (∑ u : F, (prodFiber S u).card * (prodFiber S (m * u + t)).card) ≤ (G ⊠ G).indepNum) ∧
    S.card ^ 2 ≤ Fintype.card F * (G ⊠ G).indepNum ∧
    (S.card ^ 2 + Fintype.card F - 1) / Fintype.card F ≤ (G ⊠ G).indepNum := by
  have hTrans : ∀ u v t : F,
      (paleyGraph F hNegOne).Adj (u + t) (v + t) ↔ (paleyGraph F hNegOne).Adj u v := by
    intro u v t
    simp [paleyGraph]
  have hmul : ∀ u v : F, u ≠ v →
      (paleyGraph F hNegOne).Adj u v ∨ (paleyGraph F hNegOne).Adj (m * u) (m * v) := by
    intro u v hne
    have hsub : u - v ≠ 0 := sub_ne_zero.mpr hne
    rcases finiteField_isSquare_or_mul_nonsquare hchar hm0 hm hsub with hs | hms
    · exact Or.inl ⟨hne, hs⟩
    · refine Or.inr ⟨fun h => hne (mul_left_cancel₀ hm0 h), ?_⟩
      rwa [← mul_sub]
  have hceil := cayley_selfCompl_lift_ceil (A := F) hTrans hmul hS
  exact ⟨fun t => cayley_selfCompl_lift_exact_shift (A := F) hTrans hmul hS t, hceil.1, hceil.2⟩

/-- Direct Shannon capacity lower bound for ANY `Paley(F) ⊠ G^⊠d` (`q = |F| ≡ 1 (mod 4)`). -/
theorem paley_quadratic_lift_shannonCapacity {F V_G : Type*}
    [Field F] [Fintype F] [DecidableEq F] [Fintype V_G] [DecidableEq V_G]
    (hchar : ringChar F ≠ 2) (hNegOne : IsSquare (-1 : F))
    {m : F} (hm0 : m ≠ 0) (hm : ¬ IsSquare m)
    {G : SimpleGraph V_G} {d : ℕ} (hd : 0 < d)
    {S : Finset (F × (Fin d → V_G))}
    (hS : (paleyGraph F hNegOne ⊠ strongPowPi G d).IsIndepSet (S : Set _)) :
    (((S.card : ℝ) ^ 2 / (Fintype.card F : ℝ)) ^ (1 / (2 * d : ℝ))) ≤ shannonCapacity G := by
  have hTrans : ∀ u v t : F,
      (paleyGraph F hNegOne).Adj (u + t) (v + t) ↔ (paleyGraph F hNegOne).Adj u v := by
    intro u v t; simp [paleyGraph]
  have hmul : ∀ u v : F, u ≠ v →
      (paleyGraph F hNegOne).Adj u v ∨ (paleyGraph F hNegOne).Adj (m * u) (m * v) := by
    intro u v hne
    have hsub : u - v ≠ 0 := sub_ne_zero.mpr hne
    rcases finiteField_isSquare_or_mul_nonsquare hchar hm0 hm hsub with hs | hms
    · exact Or.inl ⟨hne, hs⟩
    · refine Or.inr ⟨fun h => hne (mul_left_cancel₀ hm0 h), ?_⟩
      rwa [← mul_sub]
  exact cayley_selfCompl_lift_shannonCapacity (A := F) hTrans hmul hd hS

private lemma prime_13 : Nat.Prime 13 := by decide

private instance : Fact (Nat.Prime 13) := ⟨prime_13⟩

private lemma zmod13_isSquare_neg_one : IsSquare (-1 : ZMod 13) :=
  ⟨5, by decide⟩

private lemma zmod13_two_ne_zero : (2 : ZMod 13) ≠ 0 := by decide

private lemma zmod13_two_not_isSquare : ¬ IsSquare (2 : ZMod 13) := by
  rintro ⟨r, hr⟩
  revert r hr
  decide

/-- Concrete `Paley(13)` graph on `ZMod 13` (ready for `Paley(13) ⊠ C₇^{3,4}` probes!). -/
def paley13Graph : SimpleGraph (ZMod 13) :=
  paleyGraph (ZMod 13) zmod13_isSquare_neg_one

/-- **Concrete `Paley(13) ⊠ G^⊠d` Quadratic Lift (`paley13_quadratic_lift`):**
For EVERY independent set `S` in `Paley(13) ⊠ G^⊠d` (`d > 0`):
- `S.card ^ 2 ≤ 13 * α(G^⊠(2d))`, and
- `(|S|² / 13)^(1 / (2d)) ≤ Θ(G)`. -/
theorem paley13_quadratic_lift {V_G : Type*} [Fintype V_G] [DecidableEq V_G]
    {G : SimpleGraph V_G} {d : ℕ} (hd : 0 < d)
    {S : Finset (ZMod 13 × (Fin d → V_G))}
    (hS : (paley13Graph ⊠ strongPowPi G d).IsIndepSet (S : Set _)) :
    S.card ^ 2 ≤ 13 * (strongPowPi G (2 * d)).indepNum ∧
    (((S.card : ℝ) ^ 2 / 13) ^ (1 / (2 * d : ℝ))) ≤ shannonCapacity G := by
  have hchar : ringChar (ZMod 13) ≠ 2 := by
    rw [ZMod.ringChar_zmod_n]; norm_num
  have h1 := (paley_quadratic_lift hchar zmod13_isSquare_neg_one
    zmod13_two_ne_zero zmod13_two_not_isSquare hS).2.1
  rw [strongPowPi_double_indepNum G d, ZMod.card] at h1
  have h2 := paley_quadratic_lift_shannonCapacity hchar zmod13_isSquare_neg_one
    zmod13_two_ne_zero zmod13_two_not_isSquare hd hS
  rw [ZMod.card] at h2
  simpa using And.intro h1 h2

/-! ## Section 2: Universal `k`-Vertex Conditioned SDP Floor (`Thm D1-KCOND`) -/

/-- **Elementary 3-Line Spectral Floor (`psd_const_rowSum_submatrix_lower`):**
For ANY finite type `V` (`|V| = n > 0`), ANY symmetric PSD kernel `Q : V → V → ℝ` with
constant row sums `∀ x, ∑ y, Q x y = θ`, and ANY vector `w : V → ℝ` with sum `S = ∑ x, w x`:
`∑ x, ∑ y, w x * Q x y * w y ≥ (θ / n) * S²`.
(3-line proof: evaluate `0 ≤ vᵀ Q v` at the zero-mean vector `v x := w x - S / n`!) -/
theorem psd_const_rowSum_submatrix_lower {V : Type*} [Fintype V] [Nonempty V]
    {Q : V → V → ℝ} (hSym : ∀ x y, Q x y = Q y x)
    (hPSD : ∀ v : V → ℝ, 0 ≤ ∑ x : V, ∑ y : V, v x * Q x y * v y)
    {θ : ℝ} (hRow : ∀ x : V, (∑ y : V, Q x y) = θ) (w : V → ℝ) :
    (θ / (Fintype.card V : ℝ)) * (∑ x : V, w x) ^ 2 ≤
      ∑ x : V, ∑ y : V, w x * Q x y * w y := by
  set n : ℝ := (Fintype.card V : ℝ)
  have hn_pos : 0 < n := Nat.cast_pos.mpr Fintype.card_pos
  have hn_ne : n ≠ 0 := hn_pos.ne'
  set S : ℝ := ∑ x : V, w x
  let v : V → ℝ := fun x => w x - S / n
  have hv_nonneg := hPSD v
  have hCol : ∀ y : V, (∑ x : V, Q x y) = θ := fun y => by
    simp_rw [hSym]; exact hRow y
  have h1 : (∑ x : V, ∑ y : V, w x * Q x y * (S / n)) = θ * S ^ 2 / n := by
    calc ∑ x : V, ∑ y : V, w x * Q x y * (S / n)
        = ∑ x : V, (w x * (S / n)) * (∑ y : V, Q x y) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun y _ => by ring
      _ = ∑ x : V, (w x * (S / n)) * θ := by simp_rw [hRow]
      _ = (∑ x : V, w x) * ((S / n) * θ) := by
          rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun x _ => by ring
      _ = θ * S ^ 2 / n := by change S * ((S / n) * θ) = θ * S ^ 2 / n; ring
  have h2 : (∑ x : V, ∑ y : V, (S / n) * Q x y * w y) = θ * S ^ 2 / n := by
    rw [Finset.sum_comm]
    calc ∑ y : V, ∑ x : V, (S / n) * Q x y * w y
        = ∑ y : V, ((S / n) * w y) * (∑ x : V, Q x y) := by
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun x _ => by ring
      _ = ∑ y : V, ((S / n) * w y) * θ := by simp_rw [hCol]
      _ = (∑ y : V, w y) * ((S / n) * θ) := by
          rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun y _ => by ring
      _ = θ * S ^ 2 / n := by change S * ((S / n) * θ) = θ * S ^ 2 / n; ring
  have h3 : (∑ x : V, ∑ y : V, (S / n) * Q x y * (S / n)) = θ * S ^ 2 / n := by
    calc ∑ x : V, ∑ y : V, (S / n) * Q x y * (S / n)
        = ∑ x : V, ((S / n) * (S / n)) * (∑ y : V, Q x y) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun y _ => by ring
      _ = ∑ _x : V, ((S / n) * (S / n)) * θ := by simp_rw [hRow]
      _ = n * (((S / n) * (S / n)) * θ) := by simp [n]
      _ = θ * S ^ 2 / n := by field_simp [hn_ne]
  have hexpand : (∑ x : V, ∑ y : V, v x * Q x y * v y) =
      (∑ x : V, ∑ y : V, w x * Q x y * w y) -
      (∑ x : V, ∑ y : V, w x * Q x y * (S / n)) -
      (∑ x : V, ∑ y : V, (S / n) * Q x y * w y) +
      (∑ x : V, ∑ y : V, (S / n) * Q x y * (S / n)) := by
    simp only [v]
    have hstep : ∀ x y : V, (w x - S / n) * Q x y * (w y - S / n) =
        w x * Q x y * w y - w x * Q x y * (S / n) - (S / n) * Q x y * w y +
        (S / n) * Q x y * (S / n) := fun x y => by ring
    simp_rw [hstep, Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [hexpand, h1, h2, h3] at hv_nonneg
  have hrew : θ / n * S ^ 2 = θ * S ^ 2 / n := by ring
  linarith

/-- **`Thm D1-KCOND` (`Y`-Form Schrijver Restriction):**
Given ANY symmetric PSD nonnegative edge-vanishing matrix `Y` on `G` with constant diagonal `1/n`
and constant row sums `θ/n`, restricting `Y` to ANY nonempty subset `R ⊆ V` and rescaling by
`n / |R|` produces a valid Schrijver `ϑ'` matrix `Y_R` on `G[R]` (`Tr(Y_R) = 1`, PSD, `≥ 0`,
zero on edges of `G[R]`) with objective `∑_{x,y ∈ R} Y_R x y ≥ (|R| / n) * θ`! -/
theorem thm_D1_KCOND_Yform {V : Type*} [Fintype V] [Nonempty V] [DecidableEq V]
    {G : SimpleGraph V} {Y : V → V → ℝ} {θ : ℝ}
    (hSym : ∀ x y, Y x y = Y y x)
    (hPSD : ∀ v : V → ℝ, 0 ≤ ∑ x : V, ∑ y : V, v x * Y x y * v y)
    (hNN : ∀ x y, 0 ≤ Y x y)
    (hEdge : ∀ x y, G.Adj x y → Y x y = 0)
    (hDiag : ∀ x, Y x x = 1 / (Fintype.card V : ℝ))
    (hRow : ∀ x, (∑ y : V, Y x y) = θ / (Fintype.card V : ℝ))
    {R : Finset V} (hR : R.Nonempty) :
    let Y_R : R → R → ℝ := fun x y => ((Fintype.card V : ℝ) / (R.card : ℝ)) * Y x.1 y.1
    (∀ x y, Y_R x y = Y_R y x) ∧
    (∀ v : R → ℝ, 0 ≤ ∑ x : R, ∑ y : R, v x * Y_R x y * v y) ∧
    (∀ x y, 0 ≤ Y_R x y) ∧
    (∀ x y, G.Adj x.1 y.1 → Y_R x y = 0) ∧
    (∑ x : R, Y_R x x) = 1 ∧
    ((R.card : ℝ) / (Fintype.card V : ℝ)) * θ ≤ ∑ x : R, ∑ y : R, Y_R x y := by
  intro Y_R
  set n : ℝ := (Fintype.card V : ℝ)
  set r : ℝ := (R.card : ℝ)
  have hn_pos : 0 < n := Nat.cast_pos.mpr Fintype.card_pos
  have hr_pos : 0 < r := Nat.cast_pos.mpr hR.card_pos
  have hscale_nonneg : 0 ≤ n / r := by positivity
  refine ⟨fun x y => by simp only [Y_R, hSym], ?_, fun x y => mul_nonneg hscale_nonneg (hNN x.1 y.1),
    fun x y hadj => by simp only [Y_R, hEdge x.1 y.1 hadj, mul_zero], ?_, ?_⟩
  · intro v
    let w : V → ℝ := fun x => if hx : x ∈ R then v ⟨x, hx⟩ else 0
    have hsum_eq : (∑ x : R, ∑ y : R, v x * Y_R x y * v y) =
        (n / r) * (∑ x : V, ∑ y : V, w x * Y x y * w y) := by
      have hinner : ∀ x : V, (∑ y : V, w x * Y x y * w y) =
          if hx : x ∈ R then ∑ y : R, v ⟨x, hx⟩ * Y x y.1 * v y else 0 := by
        intro x
        by_cases hx : x ∈ R
        · simp only [hx, dif_pos]
          rw [← Finset.sum_subset (Finset.subset_univ R)]
          · rw [← Finset.sum_coe_sort R]
            refine Finset.sum_congr rfl fun y _ => ?_
            simp only [w, hx, y.2, dif_pos]
          · intro y _ hy; simp only [w, hy, dif_neg, not_false_eq_true, mul_zero]
        · simp only [hx, dif_neg, not_false_eq_true]
          refine Finset.sum_eq_zero fun y _ => by simp [w, hx]
      simp_rw [hinner]
      rw [← Finset.sum_subset (Finset.subset_univ R)]
      · rw [← Finset.sum_coe_sort R, Finset.mul_sum]
        refine Finset.sum_congr rfl fun x _ => ?_
        simp only [x.2, dif_pos, Finset.mul_sum]
        refine Finset.sum_congr rfl fun y _ => by simp only [Y_R]; ring
      · intro x _ hx; simp [hx]
    rw [hsum_eq]
    exact mul_nonneg hscale_nonneg (hPSD w)
  · calc ∑ x : R, Y_R x x
        = ∑ _x : R, (n / r) * (1 / n) := by
          refine Finset.sum_congr rfl fun x _ => by simp only [Y_R, hDiag, n, r]
      _ = r * ((n / r) * (1 / n)) := by simp [r]
      _ = 1 := by field_simp [hn_pos.ne', hr_pos.ne']
  · let w : V → ℝ := fun x => if x ∈ R then 1 else 0
    have hw_sum : (∑ x : V, w x) = r := by
      simp [w, r]
    have hlow := psd_const_rowSum_submatrix_lower hSym hPSD hRow w
    rw [hw_sum] at hlow
    have hquad_eq : (∑ x : V, ∑ y : V, w x * Y x y * w y) = ∑ x : R, ∑ y : R, Y x.1 y.1 := by
      have h1 : ∀ x : V, (∑ y : V, w x * Y x y * w y) =
          if x ∈ R then ∑ y : R, Y x y.1 else 0 := by
        intro x
        by_cases hx : x ∈ R
        · simp only [hx, ite_true]
          rw [← Finset.sum_subset (Finset.subset_univ R)]
          · rw [← Finset.sum_coe_sort R]
            refine Finset.sum_congr rfl fun y _ => by simp [w, hx, y.2]
          · intro y _ hy; simp [w, hy]
        · simp only [hx, ite_false]
          refine Finset.sum_eq_zero fun y _ => by simp [w, hx]
      simp_rw [h1]
      rw [← Finset.sum_subset (Finset.subset_univ R)]
      · rw [← Finset.sum_coe_sort R]
        refine Finset.sum_congr rfl fun x _ => by simp [x.2]
      · intro x _ hx; simp [hx]
    rw [hquad_eq] at hlow
    have hYR_sum : (∑ x : R, ∑ y : R, Y_R x y) = (n / r) * (∑ x : R, ∑ y : R, Y x.1 y.1) := by
      simp only [Y_R, n, r, Finset.mul_sum]
    rw [hYR_sum]
    have hmul := mul_le_mul_of_nonneg_left hlow hscale_nonneg
    have hsimp : (n / r) * (θ / n / n * r ^ 2) = (r / n) * θ := by
      field_simp [hn_pos.ne', hr_pos.ne']
    linarith

/-- **`Thm D1-KCOND` (`Z`-Form Exact Unrescaled Restriction — Preserves ALL `q`-Form Cuts!):**
Given ANY symmetric PSD nonnegative edge-vanishing autocorrelation `q : V → V → ℝ` (`q x x = 1`,
`∀ x, ∑ y, q x y = θ ≥ 0`) and ANY subset `R ⊆ V`, the lifted `(1 + |R|) × (1 + |R|)` Gram matrix
`Z_R` on `Option R` defined by `Z_R none none = 1`, `Z_R none (some x) = Z_R (some x) none = θ / n`,
`Z_R (some x) (some y) = (θ / n) * q x y` is **EXACTLY PSD**, preserves `Z_{0x} = Z_{xx} = θ / n`,
preserves EVERY `q`-form clique/metric/odd-hole/subgraph constraint verbatim (no rescaling!),
and attains objective `∑_{x ∈ R} Z_R none (some x) = (|R| / n) * θ`! -/
theorem thm_D1_KCOND_Zform {V : Type*} [Fintype V] [Nonempty V] [DecidableEq V]
    {q : V → V → ℝ} {θ : ℝ} (hθ : 0 ≤ θ)
    (hSym : ∀ x y, q x y = q y x)
    (hPSD : ∀ v : V → ℝ, 0 ≤ ∑ x : V, ∑ y : V, v x * q x y * v y)
    (hDiag : ∀ x, q x x = 1)
    (hRow : ∀ x, (∑ y : V, q x y) = θ)
    (R : Finset V) :
    let n : ℝ := (Fintype.card V : ℝ)
    let Z : Option R → Option R → ℝ := fun a b =>
      match a, b with
      | none, none => 1
      | none, some _ => θ / n
      | some _, none => θ / n
      | some x, some y => (θ / n) * q x.1 y.1
    (∀ x : R, Z none (some x) = Z (some x) (some x)) ∧
    (∑ x : R, Z none (some x)) = ((R.card : ℝ) / n) * θ ∧
    (∀ u : Option R → ℝ, 0 ≤ ∑ a : Option R, ∑ b : Option R, u a * Z a b * u b) := by
  intro n Z
  have hn_pos : 0 < n := Nat.cast_pos.mpr Fintype.card_pos
  have hθn_nonneg : 0 ≤ θ / n := by positivity
  refine ⟨fun x => by simp [Z, hDiag], ?_, ?_⟩
  · calc ∑ _x : R, (θ / n) = (R.card : ℝ) * (θ / n) := by simp
      _ = ((R.card : ℝ) / n) * θ := by ring
  · intro u
    set c : ℝ := u none
    let w : V → ℝ := fun x => if hx : x ∈ R then u (some ⟨x, hx⟩) else 0
    set S : ℝ := ∑ x : V, w x
    have hS_eq : S = ∑ x : R, u (some x) := by
      simp only [S]
      rw [← Finset.sum_subset (Finset.subset_univ R)]
      · rw [← Finset.sum_coe_sort R]
        refine Finset.sum_congr rfl fun x _ => by simp [w, x.2]
      · intro x _ hx; simp [w, hx]
    have hQ_eq : (∑ x : R, ∑ y : R, u (some x) * q x.1 y.1 * u (some y)) =
        ∑ x : V, ∑ y : V, w x * q x y * w y := by
      symm
      have h1 : ∀ x : V, (∑ y : V, w x * q x y * w y) =
          if hx : x ∈ R then ∑ y : R, u (some ⟨x, hx⟩) * q x y.1 * u (some y) else 0 := by
        intro x
        by_cases hx : x ∈ R
        · simp only [hx, dif_pos]
          rw [← Finset.sum_subset (Finset.subset_univ R)]
          · rw [← Finset.sum_coe_sort R]
            refine Finset.sum_congr rfl fun y _ => by simp [w, hx, y.2]
          · intro y _ hy; simp [w, hy]
        · simp only [hx, dif_neg, not_false_eq_true]
          refine Finset.sum_eq_zero fun y _ => by simp [w, hx]
      simp_rw [h1]
      rw [← Finset.sum_subset (Finset.subset_univ R)]
      · rw [← Finset.sum_coe_sort R]
        refine Finset.sum_congr rfl fun x _ => by simp [x.2]
      · intro x _ hx; simp [hx]
    have hZ_expand : (∑ a : Option R, ∑ b : Option R, u a * Z a b * u b) =
        c ^ 2 + 2 * c * (θ / n) * S + (θ / n) * (∑ x : V, ∑ y : V, w x * q x y * w y) := by
      simp only [Fintype.sum_option, Z]
      have hnone_some : (∑ b : R, u none * (θ / n) * u (some b)) = c * (θ / n) * S := by
        rw [hS_eq, Finset.mul_sum]
      have hsome_none : (∑ a : R, u (some a) * (θ / n) * u none) = c * (θ / n) * S := by
        rw [hS_eq, Finset.mul_sum]; refine Finset.sum_congr rfl fun a _ => by simp [c]; ring
      have hsome_some : (∑ a : R, ∑ b : R, u (some a) * ((θ / n) * q a.1 b.1) * u (some b)) =
          (θ / n) * (∑ x : V, ∑ y : V, w x * q x y * w y) := by
        rw [← hQ_eq, Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun b _ => by ring
      rw [Finset.sum_add_distrib, hnone_some, hsome_none, hsome_some]
      simp only [c]; ring
    rw [hZ_expand]
    have hlow := psd_const_rowSum_submatrix_lower hSym hPSD hRow w
    have hsq : 0 ≤ (c + (θ / n) * S) ^ 2 := sq_nonneg _
    have hrem : 0 ≤ (θ / n) * ((∑ x : V, ∑ y : V, w x * q x y * w y) - (θ / n) * S ^ 2) :=
      mul_nonneg hθn_nonneg (by linarith)
    nlinarith

/-- Exact closed neighborhood size in `C₇^⊠d`: every vertex has `|N[x]| = 3^d`. -/
theorem c7_powPi_closedNhd_card (d : ℕ) (x : Fin d → Fin 7) :
    (Finset.univ.filter fun y : Fin d → Fin 7 =>
      y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y).card = 3 ^ d := by
  have h1 : ∀ a : Fin 7,
      (Finset.univ.filter fun b : Fin 7 => a = b ∨ (SimpleGraph.cycleGraph 7).Adj a b).card = 3 := by
    decide
  let f : Fin d → Finset (Fin 7) := fun i =>
    Finset.univ.filter fun b : Fin 7 => x i = b ∨ (SimpleGraph.cycleGraph 7).Adj (x i) b
  have hset : (Finset.univ.filter fun y : Fin d → Fin 7 =>
      y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y) =
      Fintype.piFinset f := by
    ext y
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Fintype.mem_piFinset, f]
    rw [eq_comm, eq_or_strongPowPi_adj]
  rw [hset, Fintype.card_piFinset]
  calc ∏ i : Fin d, (f i).card = ∏ _i : Fin d, 3 := Finset.prod_congr rfl fun i _ => h1 (x i)
    _ = 3 ^ d := by simp

/-- Exact union bound on `|N[I]| ≤ |I| * 3^d` in `C₇^⊠d` for any `k`-vertex set `I`. -/
theorem c7_powPi_closedNhd_union_card_le (d : ℕ) (I : Finset (Fin d → Fin 7)) :
    (I.biUnion fun x => Finset.univ.filter fun y : Fin d → Fin 7 =>
      y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y).card ≤ I.card * 3 ^ d := by
  calc (I.biUnion fun x => Finset.univ.filter fun y : Fin d → Fin 7 =>
          y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y).card
      ≤ ∑ x ∈ I, (Finset.univ.filter fun y : Fin d → Fin 7 =>
          y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y).card :=
        Finset.card_biUnion_le
    _ = ∑ _x ∈ I, 3 ^ d := Finset.sum_congr rfl fun x _ => c7_powPi_closedNhd_card d x
    _ = I.card * 3 ^ d := by simp

private theorem lovaszThetaC7_gt_of_cubic_neg {q : ℝ} (hq : 3 ≤ q)
    (hp : q ^ 3 + 7 * q ^ 2 - 49 * q + 49 < 0) : q < lovaszThetaC7 := by
  have hfac :
      (lovaszThetaC7 - q) *
        (q ^ 2 + q * lovaszThetaC7 + lovaszThetaC7 ^ 2 + 7 * (q + lovaszThetaC7) - 49) =
        -(q ^ 3 + 7 * q ^ 2 - 49 * q + 49) := by
    linear_combination lovaszThetaC7_cubic
  have hpos :
      0 < q ^ 2 + q * lovaszThetaC7 + lovaszThetaC7 ^ 2 + 7 * (q + lovaszThetaC7) - 49 := by
    nlinarith [lovaszThetaC7_gt_three]
  nlinarith [hfac, hpos]

/-- **Concrete `d = 4, k = 2` Conditioned-SDP Impossibility Floor (`thm_D1_KCOND_c7_pow4_gt_114`):**
For EVERY pair of vertices `{x, y} ⊆ V(C₇^⊠4)`, letting `R = V(C₇^⊠4) \ (N[x] ∪ N[y])`:
`2 + (|R| / 7⁴) * ϑ(C₇)⁴ > 114.97 > 112`!
Combined with `thm_D1_KCOND_Zform` and `Stage22C1.thm_D1_CLQ_MET_SUBGRAPH_all_d_ge_4`, this proves
unconditionally that 2-vertex conditioned `ϑ'` / `CLQ+MET+SUB` CANNOT sharpen `α(C₇^⊠4) ≤ 112`! -/
theorem thm_D1_KCOND_c7_pow4_gt_114 (I : Finset (Fin 4 → Fin 7)) (hI : I.card ≤ 2) :
    let N_I := I.biUnion fun x => Finset.univ.filter fun y : Fin 4 → Fin 7 =>
      y = x ∨ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj x y
    let R := Finset.univ \ N_I
    (11497 : ℝ) / 100 < (2 : ℝ) + ((R.card : ℝ) / (7 ^ 4 : ℝ)) * lovaszThetaC7 ^ 4 := by
  intro N_I R
  have hNI : N_I.card ≤ 162 := by
    have h := c7_powPi_closedNhd_union_card_le 4 I
    have h2 : I.card * 3 ^ 4 ≤ 2 * 3 ^ 4 := Nat.mul_le_mul_right _ hI
    change N_I.card ≤ I.card * 3 ^ 4 at h
    omega
  have hR_card : 2239 ≤ R.card := by
    have htot : (Finset.univ : Finset (Fin 4 → Fin 7)).card = 2401 := by
      simp
    have hsub : R.card = (Finset.univ : Finset (Fin 4 → Fin 7)).card - N_I.card := by
      simp only [R, Finset.card_sdiff_of_subset (Finset.subset_univ N_I)]
    omega
  have hth : (331766 : ℝ) / 100000 < lovaszThetaC7 :=
    lovaszThetaC7_gt_of_cubic_neg (by norm_num) (by norm_num)
  have hth4 : ((331766 : ℝ) / 100000) ^ 4 < lovaszThetaC7 ^ 4 :=
    pow_lt_pow_left₀ hth (by norm_num) (by norm_num)
  have hR_real : (2239 : ℝ) ≤ (R.card : ℝ) := Nat.cast_le.mpr hR_card
  have hpow4 : (0 : ℝ) < lovaszThetaC7 ^ 4 := by positivity
  nlinarith

/-! ## Section 3: Universal `PR_m ≤ 2 ⇔ bar_chi ≤ 2`, `Thm C-NumRad`, & `SA₃` Tensor Closure -/

/-! ### 3.1 `minrk_F(G) ≤ 2 ⇔ bar_chi(G) ≤ 2` Over Every Field `F` -/

/-- A graph `G` has clique cover number `bar_chi(G) ≤ 2` iff its vertex set is covered by
two cliques `C₁, C₂`. -/
def HasCliqueCoverLeTwo {V : Type*} (G : SimpleGraph V) : Prop :=
  ∃ C₁ C₂ : Set V, G.IsClique C₁ ∧ G.IsClique C₂ ∧ ∀ x : V, x ∈ C₁ ∨ x ∈ C₂

/-- A rank-`≤ 2` fitting matrix of `G` over a field `F`. -/
def HasMinrkLeTwo {V F : Type*} [Field F] (G : SimpleGraph V) : Prop :=
  ∃ u₁ u₂ v₁ v₂ : V → F,
    (∀ x, u₁ x * v₁ x + u₂ x * v₂ x ≠ 0) ∧
    (∀ x y, x ≠ y → ¬ G.Adj x y → u₁ x * v₁ y + u₂ x * v₂ y = 0)

/-- **Universal 3-Line Rank-2 Clique-Cover Theorem (`thm_C10_minrk_le_two_iff_cliqueCover_two`):**
Over EVERY `[Field F]` and EVERY graph `G`, `minrk_F(G) ≤ 2 ↔ bar_chi(G) ≤ 2`!
(Proof: on `Gᶜ`, non-edge orthogonality in `F²` forces 1D lines `[u(x)]` to alternate along every
connected component of `Gᶜ`, so `Gᶜ` is bipartite!) -/
theorem thm_C10_minrk_le_two_iff_cliqueCover_two {V F : Type*} [Field F] (G : SimpleGraph V) :
    HasMinrkLeTwo (F := F) G ↔ HasCliqueCoverLeTwo G := by
  classical
  constructor
  · rintro ⟨u₁, u₂, v₁, v₂, hdiag, hne_zero⟩
    -- Define the binary relation "u(x) is proportional to u(y)" on V via 2×2 determinant = 0:
    let para : V → V → Prop := fun x y => u₁ x * u₂ y = u₂ x * u₁ y
    have hu_nz : ∀ x, u₁ x ≠ 0 ∨ u₂ x ≠ 0 := by
      intro x
      by_contra h
      push Not at h
      exact hdiag x (by simp [h.1, h.2])
    have hv_nz : ∀ x, v₁ x ≠ 0 ∨ v₂ x ≠ 0 := by
      intro x
      by_contra h
      push Not at h
      exact hdiag x (by simp [h.1, h.2])
    -- Two non-adjacent vertices cannot have parallel u-vectors:
    have hnonedge_npara : ∀ x y, x ≠ y → ¬ G.Adj x y → ¬ para x y := by
      intro x y hxy hna hp
      have h0 : u₁ x * v₁ y + u₂ x * v₂ y = 0 := hne_zero x y hxy hna
      have hd : u₁ y * v₁ y + u₂ y * v₂ y ≠ 0 := hdiag y
      rcases hu_nz x with hx1 | hx2
      · apply hd
        have hmul : u₁ x * (u₁ y * v₁ y + u₂ y * v₂ y) =
            u₁ y * (u₁ x * v₁ y + u₂ x * v₂ y) + (u₁ x * u₂ y - u₂ x * u₁ y) * v₂ y := by ring
        have hzero : u₁ x * (u₁ y * v₁ y + u₂ y * v₂ y) = 0 := by
          rw [hmul, h0, sub_eq_zero.mpr hp]; ring
        exact (mul_eq_zero.mp hzero).resolve_left hx1
      · apply hd
        have hmul : u₂ x * (u₁ y * v₁ y + u₂ y * v₂ y) =
            u₂ y * (u₁ x * v₁ y + u₂ x * v₂ y) - (u₁ x * u₂ y - u₂ x * u₁ y) * v₁ y := by ring
        have hzero : u₂ x * (u₁ y * v₁ y + u₂ y * v₂ y) = 0 := by
          rw [hmul, h0, sub_eq_zero.mpr hp]; ring
        exact (mul_eq_zero.mp hzero).resolve_left hx2
    -- Any two vertices both non-adjacent to a common vertex z must have parallel u-vectors!
    have h2step_para : ∀ x y z, x ≠ z → ¬ G.Adj x z → y ≠ z → ¬ G.Adj y z → para x y := by
      intro x y z hxz hnaxz hyz hnayz
      have hx0 : u₁ x * v₁ z + u₂ x * v₂ z = 0 := hne_zero x z hxz hnaxz
      have hy0 : u₁ y * v₁ z + u₂ y * v₂ z = 0 := hne_zero y z hyz hnayz
      rcases hv_nz z with hz1 | hz2
      · have hmul : (u₁ x * u₂ y - u₂ x * u₁ y) * v₁ z =
            u₂ y * (u₁ x * v₁ z + u₂ x * v₂ z) - u₂ x * (u₁ y * v₁ z + u₂ y * v₂ z) := by ring
        rw [hx0, hy0, mul_zero, mul_zero, sub_self] at hmul
        exact sub_eq_zero.mp ((mul_eq_zero.mp hmul).resolve_right hz1)
      · have hmul : (u₁ x * u₂ y - u₂ x * u₁ y) * v₂ z =
            u₁ x * (u₁ y * v₁ z + u₂ y * v₂ z) - u₁ y * (u₁ x * v₁ z + u₂ x * v₂ z) := by ring
        rw [hx0, hy0, mul_zero, mul_zero, sub_self] at hmul
        exact sub_eq_zero.mp ((mul_eq_zero.mp hmul).resolve_right hz2)
    -- `para` is an equivalence relation on V:
    have hpara_refl : ∀ x, para x x := fun x => by ring
    have hpara_symm : ∀ x y, para x y → para y x := fun x y h => by
      dsimp only [para] at h ⊢
      rw [mul_comm (u₁ y), mul_comm (u₂ y), h.symm]
    have hpara_trans : ∀ x y z, para x y → para y z → para x z := by
      intro x y z hxy hyz
      rcases hu_nz y with hy1 | hy2
      · have hmul : u₁ y * (u₁ x * u₂ z - u₂ x * u₁ z) =
            u₁ x * (u₁ y * u₂ z - u₂ y * u₁ z) + u₁ z * (u₁ x * u₂ y - u₂ x * u₁ y) := by ring
        have hz : u₁ y * (u₁ x * u₂ z - u₂ x * u₁ z) = 0 := by
          rw [hmul, sub_eq_zero.mpr hyz, sub_eq_zero.mpr hxy]; ring
        exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left hy1)
      · have hmul : u₂ y * (u₁ x * u₂ z - u₂ x * u₁ z) =
            u₂ x * (u₁ y * u₂ z - u₂ y * u₁ z) + u₂ z * (u₁ x * u₂ y - u₂ x * u₁ y) := by ring
        have hz : u₂ y * (u₁ x * u₂ z - u₂ x * u₁ z) = 0 := by
          rw [hmul, sub_eq_zero.mpr hyz, sub_eq_zero.mpr hxy]; ring
        exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left hy2)
    -- Partition Gᶜ into its connected components: within each component, pick a base vertex r;
    -- put x in C₁ iff para x r, else in C₂!
    -- Even simpler: since Gᶜ is bipartite iff every connected component of Gᶜ has ≤ 2 para-classes!
    -- Wait: if x is connected to y in Gᶜ by a path, each edge flips between two fixed para-classes!
    -- Use `Gᶜ.Reachable` and pick one representative per connected component via `Quotient.out`:
    let H := Gᶜ
    have hadj_H : ∀ x y, H.Adj x y ↔ x ≠ y ∧ ¬ G.Adj x y := fun x y => by
      simp [H, SimpleGraph.compl_adj]
    -- Every non-edge (edge of H) connects vertices in DIFFERENT para-classes, and every 2-step path
    -- in H returns to the SAME para-class; hence within any H-component, any two vertices are either
    -- parallel or have a common non-edge pattern!
    have hreach_or : ∀ {x y : V}, H.Reachable x y →
        para x y ∨ ∃ z, H.Adj x z ∧ para z y := by
      intro x y hxy
      obtain ⟨p⟩ := hxy
      induction p with
      | nil => exact Or.inl (hpara_refl _)
      | @cons a b c hab _ ih =>
        rcases ih with hbc | ⟨z, hbz, hzc⟩
        · exact Or.inr ⟨b, hab, hbc⟩
        · left
          have h1 := (hadj_H a b).mp hab
          have h2 := (hadj_H b z).mp hbz
          have haz : para a z := h2step_para a z b h1.1 h1.2 h2.1.symm (fun h => h2.2 h.symm)
          exact hpara_trans a z c haz hzc
    -- Choose a representative `rep x` in the connected component of `x` in `H`:
    let rep : V → V := fun x => (H.connectedComponentMk x).nonempty_supp.some
    have hrep_reach : ∀ x, H.Reachable (rep x) x := fun x =>
      SimpleGraph.ConnectedComponent.exact (H.connectedComponentMk x).nonempty_supp.some_mem
    have hrep_eq : ∀ {x y}, H.Adj x y → rep x = rep y := fun hab => by
      simp only [rep, SimpleGraph.ConnectedComponent.sound hab.reachable]
    let C₁ : Set V := {x | para x (rep x)}
    let C₂ : Set V := {x | ¬ para x (rep x)}
    refine ⟨C₁, C₂, ?_, ?_, fun x => em (para x (rep x))⟩
    · intro x hx y hy hxy
      by_contra hna
      have hab : H.Adj x y := (hadj_H x y).mpr ⟨hxy, hna⟩
      have hr : rep x = rep y := hrep_eq hab
      have hpxy : para x y := hpara_trans x (rep x) y hx (hr ▸ hpara_symm y (rep y) hy)
      exact hnonedge_npara x y hxy hna hpxy
    · intro x hx y hy hxy
      by_contra hna
      have hab : H.Adj x y := (hadj_H x y).mpr ⟨hxy, hna⟩
      have hr : rep x = rep y := hrep_eq hab
      -- Since `rep x` is reachable from `x` and `y` in `H`, and neither is parallel to `rep x`:
      rcases hreach_or (hrep_reach x) with hrx | ⟨z₁, hrz₁, hz₁x⟩
      · exact hx (hpara_symm _ _ hrx)
      · rcases hreach_or (hr ▸ hrep_reach y) with hry | ⟨z₂, hrz₂, hz₂y⟩
        · exact hy (hr ▸ hpara_symm _ _ hry)
        · -- Both z₁ and z₂ are H-adjacent to `rep x`, so `para z₁ z₂`, hence `para x y`!
          have h1 := (hadj_H (rep x) z₁).mp hrz₁
          have h2 := (hadj_H (rep x) z₂).mp hrz₂
          have hz12 : para z₁ z₂ :=
            h2step_para z₁ z₂ (rep x) h1.1.symm (fun h => h1.2 h.symm) h2.1.symm (fun h => h2.2 h.symm)
          have hpxy : para x y :=
            hpara_trans x z₁ y (hpara_symm _ _ hz₁x) (hpara_trans z₁ z₂ y hz12 hz₂y)
          exact hnonedge_npara x y hxy hna hpxy
  · rintro ⟨C₁, C₂, hC₁, hC₂, hcov⟩
    let u₁ : V → F := fun x => if x ∈ C₁ then 1 else 0
    let u₂ : V → F := fun x => if x ∉ C₁ ∧ x ∈ C₂ then 1 else 0
    refine ⟨u₁, u₂, u₁, u₂, ?_, ?_⟩
    · intro x
      by_cases hx1 : x ∈ C₁
      · simp [u₁, u₂, hx1]
      · have hx2 : x ∈ C₂ := (hcov x).resolve_left hx1
        simp [u₁, u₂, hx1, hx2]
    · intro x y hxy hna
      have h1 : ¬ (x ∈ C₁ ∧ y ∈ C₁) := fun ⟨hx, hy⟩ => hna (hC₁ hx hy hxy)
      have h2 : ¬ (x ∈ C₂ ∧ y ∈ C₂) := fun ⟨hx, hy⟩ => hna (hC₂ hx hy hxy)
      have ht1 : u₁ x * u₁ y = 0 := by
        by_cases hx : x ∈ C₁
        · have hy : y ∉ C₁ := fun hy => h1 ⟨hx, hy⟩
          simp [u₁, hx, hy]
        · simp [u₁, hx]
      have ht2 : u₂ x * u₂ y = 0 := by
        by_cases hx : x ∉ C₁ ∧ x ∈ C₂
        · have hy : y ∉ C₂ := fun hy => h2 ⟨hx.2, hy⟩
          simp [u₂, hx, hy]
        · simp [u₂, hx]
      rw [ht1, ht2, add_zero]

/-! ### 3.2 Universal Order-`m` Partition-Rank-2 Theorem (`PR_m^F(G) ≤ 2 ⇔ bar_chi(G) ≤ 2`, ALL `m ≥ 2`, ALL Fields `F`) -/

/-- An order-`m` tensor `T : (Fin m → V) → F` is `indep_zero` for a graph `G` iff it is nonzero
on every constant tuple `(x, ..., x)` and vanishes on every non-constant tuple whose entries form
an independent set in `G`. -/
def IsIndepZeroM {V F : Type*} [Field F] {m : ℕ} (G : SimpleGraph V) (T : (Fin m → V) → F) : Prop :=
  (∀ x : V, T (fun _ => x) ≠ 0) ∧
  (∀ t : Fin m → V, (∃ i j : Fin m, t i ≠ t j) →
    (∀ i j : Fin m, ¬ G.Adj (t i) (t j)) → T t = 0)

/-- A partition-rank-1 order-`m` tensor along a proper nonempty bipartition `S ⊆ Fin m`. -/
structure PartRankOneM {V F : Type*} [Field F] (m : ℕ) where
  S : Finset (Fin m)
  hS_nonempty : S.Nonempty
  hS_proper : Sᶜ.Nonempty
  f : ({i : Fin m // i ∈ S} → V) → F
  g : ({i : Fin m // i ∉ S} → V) → F

/-- Evaluation of a partition-rank-1 order-`m` tensor at a tuple `t : Fin m → V`. -/
def PartRankOneM.eval {V F : Type*} [Field F] {m : ℕ}
    (P : PartRankOneM (V := V) (F := F) m) (t : Fin m → V) : F :=
  P.f (fun i => t i.1) * P.g (fun i => t i.1)

/-- Partition rank `PR_m^F(G) ≤ 2`: existence of an `indep_zero` order-`m` tensor `T = P₁ + P₂`. -/
def HasPartRankMLeTwo {V F : Type*} [Field F] (m : ℕ) (G : SimpleGraph V) : Prop :=
  ∃ P₁ P₂ : PartRankOneM (V := V) (F := F) m,
    IsIndepZeroM G (fun t => P₁.eval t + P₂.eval t)

/-- Swap the two sides `(S, Sᶜ)` of a partition-rank-1 tensor without changing its values. -/
private def PartRankOneM.swap {V F : Type*} [Field F] {m : ℕ}
    (P : PartRankOneM (V := V) (F := F) m) : PartRankOneM (V := V) (F := F) m where
  S := P.Sᶜ
  hS_nonempty := P.hS_proper
  hS_proper := by simpa [compl_compl] using P.hS_nonempty
  f := fun a => P.g (fun i => a ⟨i.1, Finset.mem_compl.mpr i.2⟩)
  g := fun b => P.f (fun i => b ⟨i.1, by simp [i.2]⟩)

private lemma PartRankOneM.swap_eval {V F : Type*} [Field F] {m : ℕ}
    (P : PartRankOneM (V := V) (F := F) m) (t : Fin m → V) :
    P.swap.eval t = P.eval t := by
  simp only [PartRankOneM.eval, PartRankOneM.swap, mul_comm]

/-- Helper: when two bipartitions satisfy `S₁ \ S₂ ≠ ∅`, `S₂ \ S₁ ≠ ∅`, and `(S₁ ∪ S₂)ᶜ ≠ ∅`,
the support `C₁ = {x | P₁(x,...,x) ≠ 0}` is AUTOMATICALLY a clique! (5-line universal identity.) -/
private lemma prm_support_isClique_of_three_regions {V F : Type*} [Field F] {m : ℕ}
    {G : SimpleGraph V} {P₁ P₂ : PartRankOneM (V := V) (F := F) m}
    (hT : IsIndepZeroM G (fun t => P₁.eval t + P₂.eval t))
    (hB : (P₁.S \ P₂.S).Nonempty)
    (hC : (P₂.S \ P₁.S).Nonempty)
    (hD : (P₁.S ∪ P₂.S)ᶜ.Nonempty) :
    G.IsClique {x : V | P₁.eval (fun _ => x) ≠ 0} := by
  intro x hx y hy hxy
  by_contra hna
  -- Helper: any tuple taking values only in {x, y} with both x and y attained gives T(t) = 0!
  have hvan : ∀ t : Fin m → V, (∀ i, t i = x ∨ t i = y) →
      (∃ i, t i = x) → (∃ j, t j = y) → P₁.eval t + P₂.eval t = 0 := by
    intro t hxy_mem ⟨ix, hix⟩ ⟨iy, hiy⟩
    refine hT.2 t ⟨ix, iy, by rw [hix, hiy]; exact hxy⟩ fun i j => ?_
    rcases hxy_mem i with hi | hi <;> rcases hxy_mem j with hj | hj
    · rw [hi, hj]; exact G.loopless.irrefl x
    · rw [hi, hj]; exact hna
    · rw [hi, hj]; exact fun h => hna h.symm
    · rw [hi, hj]; exact G.loopless.irrefl y
  -- Define tuples by assigning values on the 4 Venn regions:
  -- A = S₁ ∩ S₂, B = S₁ \ S₂, C = S₂ \ S₁, D = (S₁ ∪ S₂)ᶜ.
  let mkT : V → V → V → V → (Fin m → V) := fun a b c d i =>
    if i ∈ P₁.S then (if i ∈ P₂.S then a else b)
    else (if i ∈ P₂.S then c else d)
  have hmk_const : ∀ z : V, mkT z z z z = fun _ => z := by
    intro z; funext i; dsimp only [mkT]; split_ifs <;> rfl
  -- Note `P₁.f` on `mkT a b c d` depends ONLY on `(a, b)`, `P₁.g` ONLY on `(c, d)`,
  -- `P₂.f` ONLY on `(a, c)`, `P₂.g` ONLY on `(b, d)`!
  let f1 : V → V → F := fun a b => P₁.f (fun i => if i.1 ∈ P₂.S then a else b)
  let g1 : V → V → F := fun c d => P₁.g (fun i => if i.1 ∈ P₂.S then c else d)
  let f2 : V → V → F := fun a c => P₂.f (fun i => if i.1 ∈ P₁.S then a else c)
  let g2 : V → V → F := fun b d => P₂.g (fun i => if i.1 ∈ P₁.S then b else d)
  have heval1 : ∀ a b c d, P₁.eval (mkT a b c d) = f1 a b * g1 c d := by
    intro a b c d
    unfold PartRankOneM.eval f1 g1
    congr 1
    · congr 1; funext i; simp only [mkT, i.2, ↓reduceIte]
    · congr 1; funext i; simp only [mkT, i.2, ↓reduceIte]
  have heval2 : ∀ a b c d, P₂.eval (mkT a b c d) = f2 a c * g2 b d := by
    intro a b c d
    unfold PartRankOneM.eval f2 g2
    congr 1
    · congr 1; funext i; simp only [mkT, i.2, ↓reduceIte]
    · congr 1; funext i; simp only [mkT, i.2, ↓reduceIte]
  obtain ⟨iB, hiB⟩ := hB
  obtain ⟨iC, hiC⟩ := hC
  obtain ⟨iD, hiD⟩ := hD
  have hiB1 : iB ∈ P₁.S := (Finset.mem_sdiff.mp hiB).1
  have hiB2 : iB ∉ P₂.S := (Finset.mem_sdiff.mp hiB).2
  have hiC1 : iC ∉ P₁.S := (Finset.mem_sdiff.mp hiC).2
  have hiC2 : iC ∈ P₂.S := (Finset.mem_sdiff.mp hiC).1
  have hiD1 : iD ∉ P₁.S := fun h => (Finset.mem_compl.mp hiD) (Finset.mem_union_left _ h)
  have hiD2 : iD ∉ P₂.S := fun h => (Finset.mem_compl.mp hiD) (Finset.mem_union_right _ h)
  have hmk_B : ∀ a b c d, mkT a b c d iB = b := fun a b c d => by simp [mkT, hiB1, hiB2]
  have hmk_C : ∀ a b c d, mkT a b c d iC = c := fun a b c d => by simp [mkT, hiC1, hiC2]
  have hmk_D : ∀ a b c d, mkT a b c d iD = d := fun a b c d => by simp [mkT, hiD1, hiD2]
  have hmk_mem : ∀ a b c d, (a = x ∨ a = y) → (b = x ∨ b = y) → (c = x ∨ c = y) → (d = x ∨ d = y) →
      ∀ i, mkT a b c d i = x ∨ mkT a b c d i = y := by
    intro a b c d ha hb hc hd i; dsimp only [mkT]; split_ifs <;> assumption
  have hx_ne : f1 x x * g1 x x ≠ 0 := by
    have h0 : P₁.eval (fun _ => x) ≠ 0 := hx
    rw [← hmk_const x, heval1] at h0; exact h0
  have hy_ne : f1 y y * g1 y y ≠ 0 := by
    have h0 : P₁.eval (fun _ => y) ≠ 0 := hy
    rw [← hmk_const y, heval1] at h0; exact h0
  have hf1x : f1 x x ≠ 0 := left_ne_zero_of_mul hx_ne
  have hg1x : g1 x x ≠ 0 := right_ne_zero_of_mul hx_ne
  have hf1y : f1 y y ≠ 0 := left_ne_zero_of_mul hy_ne
  have hg1y : g1 y y ≠ 0 := right_ne_zero_of_mul hy_ne
  have hTx : f1 x x * g1 x x + f2 x x * g2 x x ≠ 0 := by
    have h0 : P₁.eval (fun _ => x) + P₂.eval (fun _ => x) ≠ 0 := hT.1 x
    rw [← hmk_const x, heval1, heval2] at h0; exact h0
  -- Evaluate the 5 vanishing tuples:
  have eq_xxyy : f1 x x * g1 y y + f2 x y * g2 x y = 0 := by
    rw [← heval1, ← heval2]
    exact hvan _ (hmk_mem _ _ _ _ (Or.inl rfl) (Or.inl rfl) (Or.inr rfl) (Or.inr rfl))
      ⟨iB, hmk_B _ _ _ _⟩ ⟨iD, hmk_D _ _ _ _⟩
  have eq_xxyx : f1 x x * g1 y x + f2 x y * g2 x x = 0 := by
    rw [← heval1, ← heval2]
    exact hvan _ (hmk_mem _ _ _ _ (Or.inl rfl) (Or.inl rfl) (Or.inr rfl) (Or.inl rfl))
      ⟨iB, hmk_B _ _ _ _⟩ ⟨iC, hmk_C _ _ _ _⟩
  have eq_xyyx : f1 x y * g1 y x + f2 x y * g2 y x = 0 := by
    rw [← heval1, ← heval2]
    exact hvan _ (hmk_mem _ _ _ _ (Or.inl rfl) (Or.inr rfl) (Or.inr rfl) (Or.inl rfl))
      ⟨iD, hmk_D _ _ _ _⟩ ⟨iB, hmk_B _ _ _ _⟩
  have eq_xyxx : f1 x y * g1 x x + f2 x x * g2 y x = 0 := by
    rw [← heval1, ← heval2]
    exact hvan _ (hmk_mem _ _ _ _ (Or.inl rfl) (Or.inr rfl) (Or.inl rfl) (Or.inl rfl))
      ⟨iD, hmk_D _ _ _ _⟩ ⟨iB, hmk_B _ _ _ _⟩
  have eq_yyxx : f1 y y * g1 x x + f2 y x * g2 y x = 0 := by
    rw [← heval1, ← heval2]
    exact hvan _ (hmk_mem _ _ _ _ (Or.inr rfl) (Or.inr rfl) (Or.inl rfl) (Or.inl rfl))
      ⟨iD, hmk_D _ _ _ _⟩ ⟨iB, hmk_B _ _ _ _⟩
  -- Step 1: f2 x y ≠ 0 (from eq_xxyy since f1 x x * g1 y y ≠ 0):
  have hf2xy : f2 x y ≠ 0 := by
    intro h0; rw [h0, zero_mul, add_zero] at eq_xxyy
    exact (mul_ne_zero hf1x hg1y) eq_xxyy
  -- Step 2: f1 x y * g2 x x = f1 x x * g2 y x (eliminate g1 y x from eq_xxyx and eq_xyyx):
  have hcross : f1 x y * g2 x x = f1 x x * g2 y x := by
    have hmul : f2 x y * (f1 x y * g2 x x - f1 x x * g2 y x) =
        f1 x y * (f1 x x * g1 y x + f2 x y * g2 x x) -
        f1 x x * (f1 x y * g1 y x + f2 x y * g2 y x) := by ring
    rw [eq_xxyx, eq_xyyx, mul_zero, mul_zero, sub_self] at hmul
    exact sub_eq_zero.mp ((mul_eq_zero.mp hmul).resolve_left hf2xy)
  -- Step 3: f1 x y = 0 (multiply eq_xyxx by f1 x x and substitute hcross):
  have hf1xy : f1 x y = 0 := by
    have hmul : f1 x y * (f1 x x * g1 x x + f2 x x * g2 x x) =
        f1 x x * (f1 x y * g1 x x + f2 x x * g2 y x) +
        f2 x x * (f1 x y * g2 x x - f1 x x * g2 y x) := by ring
    rw [eq_xyxx, sub_eq_zero.mpr hcross, mul_zero, mul_zero, add_zero] at hmul
    exact (mul_eq_zero.mp hmul).resolve_right hTx
  -- Step 4: g2 y x = 0 (from hcross + hf1xy + hf1x):
  have hg2yx : g2 y x = 0 := by
    rw [hf1xy, zero_mul] at hcross
    exact (mul_eq_zero.mp hcross.symm).resolve_left hf1x
  -- Step 5: Contradict eq_yyxx!
  rw [hg2yx, mul_zero, add_zero] at eq_yyxx
  exact (mul_ne_zero hf1y hg1x) eq_yyxx

/-- **Universal All-Order, All-Field Partition-Rank-2 Theorem (`thm_C11_PRm_le_two_iff_cliqueCover_two`):**
For EVERY tensor order `m ≥ 2`, EVERY `[Field F]`, and EVERY graph `G`:
**`PR_m^F(G) ≤ 2 ↔ bar_chi(G) ≤ 2`**!
(Zero characteristic assumptions; unifies `minrk_F(G) ≤ 2`, `SR_F(G) ≤ 2`, and Wedge C's
`Thm C-PR4-Alpha2` `PR_4^F(G) ≤ 2` into one single theorem!) -/
theorem thm_C11_PRm_le_two_iff_cliqueCover_two {V F : Type*} [Field F] {m : ℕ} (hm : 2 ≤ m)
    (G : SimpleGraph V) :
    HasPartRankMLeTwo (F := F) m G ↔ HasCliqueCoverLeTwo G := by
  classical
  constructor
  · rintro ⟨P₁, P₂, hT⟩
    -- Case 1: Same bipartition (P₂.S = P₁.S or P₂.S = P₁.Sᶜ) => reduces directly to `minrk_F ≤ 2`!
    by_cases hsame : P₂.S = P₁.S ∨ P₂.S = P₁.Sᶜ
    · rw [← thm_C10_minrk_le_two_iff_cliqueCover_two (F := F)]
      -- Replace P₂ by P₂.swap if P₂.S = P₁.Sᶜ so both share the exact same S = P₁.S:
      suffices hcommon : ∀ Q₁ Q₂ : PartRankOneM (V := V) (F := F) m, Q₂.S = Q₁.S →
          IsIndepZeroM G (fun t => Q₁.eval t + Q₂.eval t) → HasMinrkLeTwo (F := F) G by
        rcases hsame with h1 | h2
        · exact hcommon P₁ P₂ h1 hT
        · refine hcommon P₁ P₂.swap (by simp [PartRankOneM.swap, h2]) ?_
          simpa [PartRankOneM.swap_eval] using hT
      intro Q₁ Q₂ hS hTQ
      let u₁ : V → F := fun x => Q₁.f (fun _ => x)
      let v₁ : V → F := fun y => Q₁.g (fun _ => y)
      let u₂ : V → F := fun x => Q₂.f (fun _ => x)
      let v₂ : V → F := fun y => Q₂.g (fun _ => y)
      refine ⟨u₁, u₂, v₁, v₂, ?_, ?_⟩
      · intro x; exact hTQ.1 x
      · intro x y hxy hna
        let t : Fin m → V := fun i => if i ∈ Q₁.S then x else y
        obtain ⟨i1, hi1⟩ := Q₁.hS_nonempty
        obtain ⟨i2, hi2⟩ := Q₁.hS_proper
        have hi2' : i2 ∉ Q₁.S := Finset.mem_compl.mp hi2
        have ht0 : Q₁.eval t + Q₂.eval t = 0 := by
          refine hTQ.2 t ⟨i1, i2, by simp [t, hi1, hi2', hxy]⟩ fun i j => ?_
          dsimp only [t]
          split_ifs
          · exact G.loopless.irrefl x
          · exact hna
          · exact fun h => hna h.symm
          · exact G.loopless.irrefl y
        have hQ1 : Q₁.eval t = u₁ x * v₁ y := by
          unfold PartRankOneM.eval u₁ v₁
          congr 1
          · congr 1; funext i; simp [t, i.2]
          · congr 1; funext i; simp [t, i.2]
        have hQ2 : Q₂.eval t = u₂ x * v₂ y := by
          unfold PartRankOneM.eval u₂ v₂
          congr 1
          · congr 1; funext i; have hi : i.1 ∈ Q₁.S := hS ▸ i.2; simp [t, hi]
          · congr 1; funext i; have hi : i.1 ∉ Q₁.S := hS ▸ i.2; simp [t, hi]
        rw [← hQ1, ← hQ2]; exact ht0
    · -- Case 2: Distinct bipartitions (`P₂.S ≠ P₁.S` and `P₂.S ≠ P₁.Sᶜ`)!
      -- Show BOTH `{x | P₁(x,...,x) ≠ 0}` and `{x | P₂(x,...,x) ≠ 0}` are cliques!
      push Not at hsame
      -- Helper: for ANY two distinct bipartitions `Q₁, Q₂`, we can swap sides of Q₁/Q₂ so that
      -- `Q₁'.S \ Q₂'.S ≠ ∅`, `Q₂'.S \ Q₁'.S ≠ ∅`, and `(Q₁'.S ∪ Q₂'.S)ᶜ ≠ ∅`!
      have hclique_first : ∀ Q₁ Q₂ : PartRankOneM (V := V) (F := F) m,
          Q₂.S ≠ Q₁.S → Q₂.S ≠ Q₁.Sᶜ →
          IsIndepZeroM G (fun t => Q₁.eval t + Q₂.eval t) →
          G.IsClique {x : V | Q₁.eval (fun _ => x) ≠ 0} := by
        intro Q₁ Q₂ hne1 hne2 hTQ
        -- Consider the 4 Venn regions A = Q₁.S ∩ Q₂.S, B = Q₁.S \ Q₂.S, C = Q₂.S \ Q₁.S, D = (Q₁.S ∪ Q₂.S)ᶜ:
        -- At least 3 of {A, B, C, D} are nonempty!
        by_cases hB : (Q₁.S \ Q₂.S).Nonempty
        · by_cases hC : (Q₂.S \ Q₁.S).Nonempty
          · by_cases hD : (Q₁.S ∪ Q₂.S)ᶜ.Nonempty
            · exact prm_support_isClique_of_three_regions hTQ hB hC hD
            · -- D = ∅ => Q₁.S ∪ Q₂.S = univ, so Q₁.Sᶜ = C ≠ ∅, Q₂.Sᶜ = B ≠ ∅, and A = Q₁.S ∩ Q₂.S ≠ ∅
              -- (else Q₂.S = Q₁.Sᶜ)! Swap BOTH Q₁ and Q₂ so B'=C, C'=B, D'=A are all nonempty!
              have hA : (Q₁.S ∩ Q₂.S).Nonempty := by
                by_contra hA
                rw [Finset.not_nonempty_iff_eq_empty] at hA
                rw [Finset.not_nonempty_iff_eq_empty] at hD
                apply hne2
                ext i
                simp only [Finset.mem_compl]
                constructor
                · intro hi2 hi1
                  have : i ∈ Q₁.S ∩ Q₂.S := Finset.mem_inter.mpr ⟨hi1, hi2⟩
                  rw [hA] at this; exact Finset.notMem_empty _ this
                · intro hni1
                  by_contra hni2
                  have : i ∈ (Q₁.S ∪ Q₂.S)ᶜ := Finset.mem_compl.mpr (by simp [hni1, hni2])
                  rw [hD] at this; exact Finset.notMem_empty _ this
              have hcl := prm_support_isClique_of_three_regions
                (P₁ := Q₁.swap) (P₂ := Q₂.swap)
                (by simpa [PartRankOneM.swap_eval] using hTQ)
                (by
                  obtain ⟨i, hi⟩ := hC; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
                  simp [PartRankOneM.swap, Finset.mem_sdiff.mp hi])
                (by
                  obtain ⟨i, hi⟩ := hB; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
                  simp [PartRankOneM.swap, Finset.mem_sdiff.mp hi])
                (by
                  obtain ⟨i, hi⟩ := hA; refine ⟨i, Finset.mem_compl.mpr ?_⟩
                  simp [PartRankOneM.swap, Finset.mem_inter.mp hi])
              simpa [PartRankOneM.swap_eval] using hcl
          · -- C = ∅ => Q₂.S ⊂ Q₁.S (proper since Q₂.S ≠ Q₁.S), so A = Q₂.S ≠ ∅, B = Q₁.S \ Q₂.S ≠ ∅, D = Q₁.Sᶜ ≠ ∅!
            -- Swap Q₁ only: Q₁' = Q₁ᶜ has B' = D ≠ ∅, C' = A ≠ ∅, D' = B ≠ ∅!
            have hA : (Q₁.S ∩ Q₂.S).Nonempty := by
              obtain ⟨i, hi⟩ := Q₂.hS_nonempty
              have hi1 : i ∈ Q₁.S := by
                by_contra hni1
                exact hC ⟨i, Finset.mem_sdiff.mpr ⟨hi, hni1⟩⟩
              exact ⟨i, Finset.mem_inter.mpr ⟨hi1, hi⟩⟩
            have hD : (Q₁.S ∪ Q₂.S)ᶜ.Nonempty := by
              obtain ⟨i, hi⟩ := Q₁.hS_proper
              have hni1 : i ∉ Q₁.S := Finset.mem_compl.mp hi
              have hni2 : i ∉ Q₂.S := fun hi2 => hC ⟨i, Finset.mem_sdiff.mpr ⟨hi2, hni1⟩⟩
              exact ⟨i, Finset.mem_compl.mpr (by simp [hni1, hni2])⟩
            have hcl := prm_support_isClique_of_three_regions
              (P₁ := Q₁.swap) (P₂ := Q₂)
              (by simpa [PartRankOneM.swap_eval] using hTQ)
              (by
                obtain ⟨i, hi⟩ := hD; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
                have h := Finset.mem_compl.mp hi; simp only [Finset.mem_union, not_or] at h
                simp [PartRankOneM.swap, h])
              (by
                obtain ⟨i, hi⟩ := hA; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
                simp [PartRankOneM.swap, Finset.mem_inter.mp hi])
              (by
                obtain ⟨i, hi⟩ := hB; refine ⟨i, Finset.mem_compl.mpr ?_⟩
                simp [PartRankOneM.swap, Finset.mem_sdiff.mp hi])
            simpa [PartRankOneM.swap_eval] using hcl
        · -- B = ∅ => Q₁.S ⊂ Q₂.S (proper since Q₂.S ≠ Q₁.S), so A = Q₁.S ≠ ∅, C = Q₂.S \ Q₁.S ≠ ∅, D = Q₂.Sᶜ ≠ ∅!
          -- Swap Q₂ only: Q₂' = Q₂ᶜ has B' = A ≠ ∅, C' = D ≠ ∅, D' = C ≠ ∅!
          have hA : (Q₁.S ∩ Q₂.S).Nonempty := by
            obtain ⟨i, hi⟩ := Q₁.hS_nonempty
            have hi2 : i ∈ Q₂.S := by
              by_contra hni2
              exact hB ⟨i, Finset.mem_sdiff.mpr ⟨hi, hni2⟩⟩
            exact ⟨i, Finset.mem_inter.mpr ⟨hi, hi2⟩⟩
          have hC : (Q₂.S \ Q₁.S).Nonempty := by
            by_contra hC
            apply hne1
            ext i
            constructor
            · intro hi2; by_contra hni1; exact hC ⟨i, Finset.mem_sdiff.mpr ⟨hi2, hni1⟩⟩
            · intro hi1; by_contra hni2; exact hB ⟨i, Finset.mem_sdiff.mpr ⟨hi1, hni2⟩⟩
          have hD : (Q₁.S ∪ Q₂.S)ᶜ.Nonempty := by
            obtain ⟨i, hi⟩ := Q₂.hS_proper
            have hni2 : i ∉ Q₂.S := Finset.mem_compl.mp hi
            have hni1 : i ∉ Q₁.S := fun hi1 => hB ⟨i, Finset.mem_sdiff.mpr ⟨hi1, hni2⟩⟩
            exact ⟨i, Finset.mem_compl.mpr (by simp [hni1, hni2])⟩
          have hcl := prm_support_isClique_of_three_regions
            (P₁ := Q₁) (P₂ := Q₂.swap)
            (by simpa [PartRankOneM.swap_eval] using hTQ)
            (by
              obtain ⟨i, hi⟩ := hA; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
              simp [PartRankOneM.swap, Finset.mem_inter.mp hi])
            (by
              obtain ⟨i, hi⟩ := hD; refine ⟨i, Finset.mem_sdiff.mpr ?_⟩
              have h := Finset.mem_compl.mp hi; simp only [Finset.mem_union, not_or] at h
              simp [PartRankOneM.swap, h])
            (by
              obtain ⟨i, hi⟩ := hC; refine ⟨i, Finset.mem_compl.mpr ?_⟩
              simp [PartRankOneM.swap, Finset.mem_sdiff.mp hi])
          exact hcl
      have hC1 := hclique_first P₁ P₂ hsame.1 hsame.2 hT
      have hC2 := hclique_first P₂ P₁ hsame.1.symm
        (fun h => hsame.2 (by rw [h, compl_compl]))
        (by
          refine ⟨fun x => ?_, fun t h1 h2 => ?_⟩
          · dsimp only; rw [add_comm]; exact hT.1 x
          · dsimp only; rw [add_comm]; exact hT.2 t h1 h2)
      refine ⟨{x | P₁.eval (fun _ => x) ≠ 0}, {x | P₂.eval (fun _ => x) ≠ 0}, hC1, hC2, fun x => ?_⟩
      by_contra h
      push Not at h
      have h1 : P₁.eval (fun _ => x) = 0 := of_not_not h.1
      have h2 : P₂.eval (fun _ => x) = 0 := of_not_not h.2
      have h0 : P₁.eval (fun _ => x) + P₂.eval (fun _ => x) = 0 := by
        rw [h1, h2, add_zero]
      exact hT.1 x h0
  · -- Reverse direction `bar_chi(G) ≤ 2 ⇒ PR_m^F(G) ≤ 2` (for every m ≥ 2):
    rintro ⟨C₁, C₂, hC₁, hC₂, hcov⟩
    let i0 : Fin m := ⟨0, by omega⟩
    let i1 : Fin m := ⟨1, by omega⟩
    have hi01 : i0 ≠ i1 := by intro h; exact absurd (congrArg Fin.val h) (by norm_num)
    let S0 : Finset (Fin m) := {i0}
    have hS0_ne : S0.Nonempty := ⟨i0, Finset.mem_singleton_self i0⟩
    have hS0_pr : S0ᶜ.Nonempty := ⟨i1, Finset.mem_compl.mpr (by simp [S0, hi01.symm])⟩
    let P₁ : PartRankOneM (V := V) (F := F) m :=
      { S := S0, hS_nonempty := hS0_ne, hS_proper := hS0_pr
        f := fun a => if ∀ i, a i ∈ C₁ then 1 else 0
        g := fun b => if ∀ i, b i ∈ C₁ then 1 else 0 }
    let P₂ : PartRankOneM (V := V) (F := F) m :=
      { S := S0, hS_nonempty := hS0_ne, hS_proper := hS0_pr
        f := fun a => if ∀ i, a i ∉ C₁ ∧ a i ∈ C₂ then 1 else 0
        g := fun b => if ∀ i, b i ∉ C₁ ∧ b i ∈ C₂ then 1 else 0 }
    refine ⟨P₁, P₂, ?_, ?_⟩
    · intro x
      by_cases hx1 : x ∈ C₁
      · simp [PartRankOneM.eval, P₁, P₂, hx1]
      · have hx2 : x ∈ C₂ := (hcov x).resolve_left hx1
        simp [PartRankOneM.eval, P₁, P₂, hx1, hx2]
    · intro t ⟨ia, ib, hab⟩ hna
      have hnotC1 : ¬ (∀ i, t i ∈ C₁) := fun hall => hna ia ib (hC₁ (hall ia) (hall ib) hab)
      have hnotC2 : ¬ (∀ i, t i ∉ C₁ ∧ t i ∈ C₂) := fun hall =>
        hna ia ib (hC₂ (hall ia).2 (hall ib).2 hab)
      have hP1 : P₁.eval t = 0 := by
        dsimp only [PartRankOneM.eval, P₁]
        by_cases h1 : ∀ i : {i : Fin m // i ∈ S0}, t i.1 ∈ C₁
        · have h2 : ¬ ∀ i : {i : Fin m // i ∉ S0}, t i.1 ∈ C₁ := by
            intro h2; apply hnotC1; intro i
            by_cases hi : i ∈ S0
            · exact h1 ⟨i, hi⟩
            · exact h2 ⟨i, hi⟩
          rw [if_pos h1, if_neg h2, mul_zero]
        · rw [if_neg h1, zero_mul]
      have hP2 : P₂.eval t = 0 := by
        dsimp only [PartRankOneM.eval, P₂]
        by_cases h1 : ∀ i : {i : Fin m // i ∈ S0}, t i.1 ∉ C₁ ∧ t i.1 ∈ C₂
        · have h2 : ¬ ∀ i : {i : Fin m // i ∉ S0}, t i.1 ∉ C₁ ∧ t i.1 ∈ C₂ := by
            intro h2; apply hnotC2; intro i
            by_cases hi : i ∈ S0
            · exact h1 ⟨i, hi⟩
            · exact h2 ⟨i, hi⟩
          rw [if_pos h1, if_neg h2, mul_zero]
        · rw [if_neg h1, zero_mul]
      change P₁.eval t + P₂.eval t = 0
      rw [hP1, hP2, add_zero]

private lemma c5_no_triangle :
    ∀ a b c : Fin 5,
      (SimpleGraph.cycleGraph 5).Adj a b →
      (SimpleGraph.cycleGraph 5).Adj b c →
      (SimpleGraph.cycleGraph 5).Adj a c → False := by
  decide

/-- **Theorem C-PR4-Alpha2 (`thm_C11_PR4_le_two_iff_cliqueCover_two`):**
Exact 4-tensor specialization of `thm_C11_PRm_le_two_iff_cliqueCover_two`:
over EVERY `[Field F]` and EVERY graph `G`, `PR_4^F(G) ≤ 2 ↔ bar_chi(G) ≤ 2`!
In particular, `PR_4^F(C₅) ≥ 3`, `PR_4^F(C₇) ≥ 3`, and `PR_4^F(C₇ᶜ) ≥ 3` over EVERY field `F`! -/
theorem thm_C11_PR4_le_two_iff_cliqueCover_two {V F : Type*} [Field F] (G : SimpleGraph V) :
    HasPartRankMLeTwo (F := F) 4 G ↔ HasCliqueCoverLeTwo G :=
  thm_C11_PRm_le_two_iff_cliqueCover_two (by norm_num) G

/-- Concrete corollary: `PR_4^F(C₅) ≥ 3` (cannot be `≤ 2`) over EVERY `[Field F]`. -/
theorem thm_C11_PR4_c5_gt_two (F : Type*) [Field F] :
    ¬ HasPartRankMLeTwo (F := F) 4 (SimpleGraph.cycleGraph 5) := by
  rw [thm_C11_PR4_le_two_iff_cliqueCover_two]
  rintro ⟨C₁, C₂, hC₁, hC₂, hcov⟩
  have hno3 : ∀ C : Set (Fin 5), (SimpleGraph.cycleGraph 5).IsClique C →
      ∀ a b c : Fin 5, a ∈ C → b ∈ C → c ∈ C → a ≠ b → b ≠ c → a ≠ c → False := by
    intro C hC a b c ha hb hc hab hbc hac
    exact c5_no_triangle a b c (hC ha hb hab) (hC hb hc hbc) (hC ha hc hac)
  rcases hcov 0 with h0 | h0 <;> rcases hcov 1 with h1 | h1 <;>
    rcases hcov 2 with h2 | h2 <;> rcases hcov 3 with h3 | h3 <;>
    rcases hcov 4 with h4 | h4
  all_goals first
    | exact hno3 C₁ hC₁ 0 1 2 h0 h1 h2 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 0 1 3 h0 h1 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 0 1 4 h0 h1 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 0 2 3 h0 h2 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 0 2 4 h0 h2 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 0 3 4 h0 h3 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 1 2 3 h1 h2 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 1 2 4 h1 h2 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 1 3 4 h1 h3 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₁ hC₁ 2 3 4 h2 h3 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 1 2 h0 h1 h2 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 1 3 h0 h1 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 1 4 h0 h1 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 2 3 h0 h2 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 2 4 h0 h2 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 0 3 4 h0 h3 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 1 2 3 h1 h2 h3 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 1 2 4 h1 h2 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 1 3 4 h1 h3 h4 (by decide) (by decide) (by decide)
    | exact hno3 C₂ hC₂ 2 3 4 h2 h3 h4 (by decide) (by decide) (by decide)

/-! ### 3.3 `Thm C-NumRad` & Non-Hermitian Spectral-Radius Counterexample on `P₃` (`α = 2`) -/

/-- **Theorem C-NumRad (`thm_C12_numRad_ge_symPart`):**
For ANY real matrix `M : V → V → ℝ` and ANY vector `x : V → ℝ`, the real Rayleigh quotient of
`M` equals the Rayleigh quotient of its symmetric part `H = (M + Mᵀ) / 2`!
Hence the numerical radius `w(M) := sup_{‖x‖=1} |xᵀ M x|` ALWAYS satisfies
`w(M) ≥ λ_max((M + Mᵀ)/2) ≥ ϑ(G)` whenever `M = J + A` vanishes on diagonal & non-edges! -/
theorem thm_C12_numRad_ge_symPart {V : Type*} [Fintype V] (M : V → V → ℝ) (x : V → ℝ) :
    (∑ i : V, ∑ j : V, x i * ((M i j + M j i) / 2) * x j) =
      ∑ i : V, ∑ j : V, x i * M i j * x j := by
  have hswap : (∑ i : V, ∑ j : V, x i * M j i * x j) = ∑ i : V, ∑ j : V, x i * M i j * x j := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have hsplit : ∀ i j : V, x i * ((M i j + M j i) / 2) * x j =
      (1 / 2 : ℝ) * (x i * M i j * x j) + (1 / 2 : ℝ) * (x i * M j i * x j) := fun i j => by ring
  simp_rw [hsplit, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [hswap]
  ring

/-- Explicit path graph `P₃` on `Fin 3` (`edges: (0,2) and (1,2); non-edge: (0,1); α(P₃) = 2`). -/
def pathP3 : SimpleGraph (Fin 3) where
  Adj u v := (u = 0 ∧ v = 2) ∨ (u = 2 ∧ v = 0) ∨ (u = 1 ∧ v = 2) ∨ (u = 2 ∧ v = 1)
  symm := ⟨by intro u v h; rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> simp⟩
  loopless := ⟨by intro u h; rcases h with ⟨rfl, h⟩ | ⟨rfl, h⟩ | ⟨rfl, h⟩ | ⟨rfl, h⟩ <;> exact absurd h (by decide)⟩

/-- Explicit non-Hermitian `J + A` counterexample matrix `M = [[1,1,1],[1,1,0],[-1,0,1]]` on `P₃`. -/
def p3CounterexMat : Matrix (Fin 3) (Fin 3) ℤ :=
  !![1, 1, 1; 1, 1, 0; -1, 0, 1]

/-- **Non-Hermitian Spectral Radius Is UNSOUND (`thm_C12_spectral_radius_unsound_P3`):**
On `P₃` (`α(P₃) = 2`), the valid `J + A` matrix `M = [[1,1,1],[1,1,0],[-1,0,1]]` (having entry `1`
on the diagonal and on the sole non-edge `(0, 1)`) satisfies `(M - I)³ = 0`!
Consequently EVERY eigenvalue `λ` over ANY field `F` satisfies `(λ - 1)³ = 0 ⇒ λ = 1 < 2 = α(P₃)`,
proving non-Hermitian spectral radius `ρ(J + A)` is NOT a valid upper bound on `α(G)`! -/
theorem thm_C12_spectral_radius_unsound_P3 :
    (∀ i j : Fin 3, ¬ pathP3.Adj i j → p3CounterexMat i j = 1) ∧
    (∃ S : Finset (Fin 3), pathP3.IsIndepSet (S : Set (Fin 3)) ∧ S.card = 2) ∧
    (p3CounterexMat - (1 : Matrix (Fin 3) (Fin 3) ℤ)) ^ 3 = 0 ∧
    (∀ (F : Type*) [Field F] (lam : F) (v : Fin 3 → F), v ≠ 0 →
      (p3CounterexMat.map (Int.castRingHom F)).mulVec v = lam • v → lam = 1) := by
  have hfit : ∀ i j : Fin 3, ¬ pathP3.Adj i j → p3CounterexMat i j = 1 := by
    intro i j hna
    fin_cases i <;> fin_cases j <;> simp_all [pathP3, p3CounterexMat]
  have hind : ∃ S : Finset (Fin 3), pathP3.IsIndepSet (S : Set (Fin 3)) ∧ S.card = 2 := by
    refine ⟨{0, 1}, ?_, by decide⟩
    intro x hx y hy hxy hadj
    simp only [Finset.coe_insert, Finset.coe_singleton, Set.mem_insert_iff, Set.mem_singleton_iff] at hx hy
    rcases hx with rfl | rfl <;> rcases hy with rfl | rfl
    · exact hxy rfl
    · simp [pathP3] at hadj
    · simp [pathP3] at hadj
    · exact hxy rfl
  have hnil : (p3CounterexMat - (1 : Matrix (Fin 3) (Fin 3) ℤ)) ^ 3 = 0 := by
    decide
  refine ⟨hfit, hind, hnil, ?_⟩
  intro F _ lam v hv heig
  -- Let N = M - I over F; then N v = (lam - 1) • v and N³ = 0, hence (lam - 1)³ • v = 0 => lam = 1!
  let f := Int.castRingHom F
  let M_F : Matrix (Fin 3) (Fin 3) F := p3CounterexMat.map f
  let N_F : Matrix (Fin 3) (Fin 3) F := M_F - 1
  have hN_pow : N_F ^ 3 = 0 := by
    have hmap : N_F = (p3CounterexMat - 1).map f := by
      ext i j; simp [N_F, M_F, Matrix.one_apply]
    rw [hmap]
    have hpow_map : ∀ k : ℕ, ((p3CounterexMat - 1) ^ k).map f = ((p3CounterexMat - 1).map f) ^ k := by
      intro k
      induction k with
      | zero => ext i j; simp [Matrix.one_apply]
      | succ k ih => rw [pow_succ, pow_succ, ← ih, Matrix.map_mul]
    rw [← hpow_map 3, hnil]
    ext i j; simp
  have hNv : N_F.mulVec v = (lam - 1) • v := by
    ext i
    have hi := congrFun heig i
    simp only [N_F, Matrix.sub_mulVec, Matrix.one_mulVec, Pi.sub_apply, Pi.smul_apply, smul_eq_mul] at hi ⊢
    rw [hi]; ring
  have hN3v : (N_F ^ 3).mulVec v = ((lam - 1) ^ 3) • v := by
    have h2 : (N_F ^ 2).mulVec v = ((lam - 1) ^ 2) • v := by
      rw [sq, ← Matrix.mulVec_mulVec, hNv, Matrix.mulVec_smul, hNv, smul_smul, sq]
    rw [pow_succ, ← Matrix.mulVec_mulVec, hNv, Matrix.mulVec_smul, h2, smul_smul]
    congr 1; ring
  rw [hN_pow, Matrix.zero_mulVec] at hN3v
  have hlam3 : (lam - 1) ^ 3 = 0 := by
    by_contra hnz
    apply hv
    have := congrArg (fun w => ((lam - 1) ^ 3)⁻¹ • w) hN3v.symm
    simpa [smul_smul, inv_mul_cancel₀ hnz] using this
  exact sub_eq_zero.mp (eq_zero_of_pow_eq_zero hlam3)

/-! ### 3.4 Exact Tensor-Product Closure of `SA₃ + 3-pt 2^d-Cliques + 3-pt MET` (`d = 4k`) -/

/-- A 3-point extended nonnegative probability/correlation witness `(q, P₃)` on a finite graph `G`
of value `θ > 2` satisfying:
- `q : V → V → ℝ` nonnegative, `q x x = 1`, `q x y = 0` on edges, `∑ y, q x y = θ`;
- `P₃ : V → V → V → ℝ` nonnegative, `S₃`-symmetric, supported on pairwise non-adjacent triples,
  with exact 3-point marginal `∑_{z ∉ N[x] ∪ N[y], z ≠ x, y} P₃ x y z = (θ - 2) * q x y`
  — packaged cleanly in the **extended `SA₃` tensor** `R(x, y, z)` (including equal coordinates:
  `R(x,x,x) = 1`, `R(x,x,y) = R(x,y,x) = R(y,x,x) = q x y` for `x ≠ y`, `R(x,y,z) = P₃ x y z`
  for pairwise distinct `x, y, z`)!
Notice: in the extended `R(x, y, z)` form, **EVERY** property — `S₃`-symmetry, nonnegativity,
independent-triple support, exact marginal `∑_z R(x, y, z) = θ * q(x, y)`, AND **ALL 3-point
clique inequalities** `∑_{z ∈ C} R(x, y, z) ≤ q(x, y)` (which include `R(x, y, z) ≤ q(x, y)` as
size-1 cliques and all 3-pt `SA₃` / `MET` cuts!) — is **EXACTLY CLOSED UNDER TENSOR PRODUCT**
`R_{G ⊠ H}((x₁,x₂), (y₁,y₂), (z₁,z₂)) := R_G(x₁, y₁, z₁) * R_H(x₂, y₂, z₂)`!! -/
structure ExtendedSA3Cert {V : Type*} [Fintype V] (G : SimpleGraph V) (θ : ℝ) where
  q : V → V → ℝ
  R : V → V → V → ℝ
  q_nonneg : ∀ x y, 0 ≤ q x y
  q_diag : ∀ x, q x x = 1
  q_symm : ∀ x y, q x y = q y x
  q_edge : ∀ x y, G.Adj x y → q x y = 0
  q_sum : ∀ x, (∑ y : V, q x y) = θ
  R_nonneg : ∀ x y z, 0 ≤ R x y z
  R_diag : ∀ x, R x x x = 1
  R_pair_xy : ∀ x y, R x x y = q x y
  R_symm_12 : ∀ x y z, R x y z = R y x z
  R_symm_23 : ∀ x y z, R x y z = R x z y
  R_edge_12 : ∀ x y z, G.Adj x y → R x y z = 0
  R_marginal : ∀ x y, (∑ z : V, R x y z) = θ * q x y
  R_clique : ∀ x y, ∀ C : Finset V, G.IsClique (C : Set V) → (∑ z ∈ C, R x y z) ≤ q x y

/-- **Universal `SA₃ + ALL 3-pt Cliques + ALL 3-pt MET` Tensor-Product Closure Theorem
(`thm_C13_SA3_CLQ_MET_tensor_closure`):**
If `G₁` admits an `ExtendedSA3Cert` of value `θ₁` and `G₂` admits an `ExtendedSA3Cert` of value `θ₂`,
then the strong product `G₁ ⊠ G₂` admits an `ExtendedSA3Cert` of EXACT value `θ₁ * θ₂` satisfying:
- exact `S₃`-symmetry, nonnegativity, diagonal `1`, and edge vanishing,
- exact 3-point marginal `∑_z R(x, y, z) = (θ₁ * θ₂) * q(x, y)`, AND
- **ALL 3-point clique inequalities** `∑_{z ∈ C} R(x, y, z) ≤ q(x, y)` for EVERY clique `C` of `G₁ ⊠ G₂`
  (since every clique `C ⊆ V₁ × V₂` is contained in `π₁(C) × π₂(C)` where `π₁(C), π₂(C)` are cliques!!)!
In particular, lifting Wedge C's exact `d = 4` `P₃` certificate on `q₄` (`θ = ϑ(C₇)⁴`) proves
universal collapse along ALL `d = 4k` to exact `ϑ(C₇)^{4k}`! -/
theorem thm_C13_SA3_CLQ_MET_tensor_closure {V₁ V₂ : Type*}
    [Fintype V₁] [Fintype V₂] [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {θ₁ θ₂ : ℝ}
    (c₁ : ExtendedSA3Cert G₁ θ₁) (c₂ : ExtendedSA3Cert G₂ θ₂) :
    Nonempty (ExtendedSA3Cert (G₁ ⊠ G₂) (θ₁ * θ₂)) := by
  refine ⟨{
    q := fun x y => c₁.q x.1 y.1 * c₂.q x.2 y.2
    R := fun x y z => c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2
    q_nonneg := fun x y => mul_nonneg (c₁.q_nonneg _ _) (c₂.q_nonneg _ _)
    q_diag := fun x => by simp [c₁.q_diag, c₂.q_diag]
    q_symm := fun x y => by rw [c₁.q_symm, c₂.q_symm]
    q_edge := by
      rintro ⟨x₁, x₂⟩ ⟨y₁, y₂⟩ ⟨hne, h1, h2⟩
      rcases h1 with rfl | h1a
      · have h2ne : x₂ ≠ y₂ := fun h => hne (by rw [h])
        rcases h2 with rfl | h2a
        · exact absurd rfl h2ne
        · simp [c₂.q_edge _ _ h2a]
      · simp [c₁.q_edge _ _ h1a]
    q_sum := fun x => by
      rw [Fintype.sum_prod_type]
      calc ∑ a : V₁, ∑ b : V₂, c₁.q x.1 a * c₂.q x.2 b
          = ∑ a : V₁, c₁.q x.1 a * (∑ b : V₂, c₂.q x.2 b) :=
            Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm
        _ = (∑ a : V₁, c₁.q x.1 a) * θ₂ := by simp_rw [c₂.q_sum, ← Finset.sum_mul]
        _ = θ₁ * θ₂ := by rw [c₁.q_sum]
    R_nonneg := fun x y z => mul_nonneg (c₁.R_nonneg _ _ _) (c₂.R_nonneg _ _ _)
    R_diag := fun x => by simp [c₁.R_diag, c₂.R_diag]
    R_pair_xy := fun x y => by simp [c₁.R_pair_xy, c₂.R_pair_xy]
    R_symm_12 := fun x y z => by rw [c₁.R_symm_12, c₂.R_symm_12]
    R_symm_23 := fun x y z => by rw [c₁.R_symm_23, c₂.R_symm_23]
    R_edge_12 := by
      rintro ⟨x₁, x₂⟩ ⟨y₁, y₂⟩ ⟨z₁, z₂⟩ ⟨hne, h1, h2⟩
      rcases h1 with rfl | h1a
      · have h2ne : x₂ ≠ y₂ := fun h => hne (by rw [h])
        rcases h2 with rfl | h2a
        · exact absurd rfl h2ne
        · simp [c₂.R_edge_12 _ _ _ h2a]
      · simp [c₁.R_edge_12 _ _ _ h1a]
    R_marginal := fun x y => by
      rw [Fintype.sum_prod_type]
      calc ∑ a : V₁, ∑ b : V₂, c₁.R x.1 y.1 a * c₂.R x.2 y.2 b
          = ∑ a : V₁, c₁.R x.1 y.1 a * (∑ b : V₂, c₂.R x.2 y.2 b) :=
            Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm
        _ = (∑ a : V₁, c₁.R x.1 y.1 a) * (θ₂ * c₂.q x.2 y.2) := by
            simp_rw [c₂.R_marginal, ← Finset.sum_mul]
        _ = (θ₁ * c₁.q x.1 y.1) * (θ₂ * c₂.q x.2 y.2) := by rw [c₁.R_marginal]
        _ = (θ₁ * θ₂) * (c₁.q x.1 y.1 * c₂.q x.2 y.2) := by ring
    R_clique := by
      intro x y C hC
      let C₁ : Finset V₁ := C.image Prod.fst
      let C₂ : Finset V₂ := C.image Prod.snd
      have hC₁ : G₁.IsClique (C₁ : Set V₁) := by
        intro a ha b hb hab
        simp only [C₁, Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
        rcases ha with ⟨p, hp, rfl⟩
        rcases hb with ⟨q, hq, rfl⟩
        have hpq : p ≠ q := fun h => hab (congrArg Prod.fst h)
        rcases (hC hp hq hpq).2.1 with heq | hadj
        · exact absurd heq hab
        · exact hadj
      have hC₂ : G₂.IsClique (C₂ : Set V₂) := by
        intro a ha b hb hab
        simp only [C₂, Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
        rcases ha with ⟨p, hp, rfl⟩
        rcases hb with ⟨q, hq, rfl⟩
        have hpq : p ≠ q := fun h => hab (congrArg Prod.snd h)
        rcases (hC hp hq hpq).2.2 with heq | hadj
        · exact absurd heq hab
        · exact hadj
      have hsub : C ⊆ C₁ ×ˢ C₂ := by
        intro p hp
        exact Finset.mem_product.mpr ⟨Finset.mem_image_of_mem _ hp, Finset.mem_image_of_mem _ hp⟩
      calc ∑ z ∈ C, c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2
          ≤ ∑ z ∈ C₁ ×ˢ C₂, c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2 :=
            Finset.sum_le_sum_of_subset_of_nonneg hsub fun z _ _ =>
              mul_nonneg (c₁.R_nonneg _ _ _) (c₂.R_nonneg _ _ _)
        _ = (∑ a ∈ C₁, c₁.R x.1 y.1 a) * (∑ b ∈ C₂, c₂.R x.2 y.2 b) := by
            rw [Finset.sum_product, Finset.sum_mul]
            refine Finset.sum_congr rfl fun a _ => by
              dsimp only
              exact (Finset.mul_sum _ _ _).symm
        _ ≤ c₁.q x.1 y.1 * c₂.q x.2 y.2 :=
            mul_le_mul (c₁.R_clique x.1 y.1 C₁ hC₁) (c₂.R_clique x.2 y.2 C₂ hC₂)
              (Finset.sum_nonneg fun b _ => c₂.R_nonneg _ _ _) (c₁.q_nonneg _ _)
  }⟩

/-! ### 3.5 `Thm C-QRHO5-Unique`: Unique Order-5 Conjugacy Class in `B₅ = {±1}⁵ ⋊ S₅` -/

/-- Element of the 5D hyperoctahedral group `B₅ = (ZMod 2)⁵ ⋊ S₅`, acting on `Fin 5 → ZMod 7`
by `(g • x) i = (-1)^(g.s i) * x (g.σ i)`. -/
@[ext]
structure B5Elem where
  σ : Equiv.Perm (Fin 5)
  s : Fin 5 → ZMod 2

/-- Group multiplication on `B₅`: `(g * h).σ = g.σ.trans h.σ`, `(g * h).s i = g.s i + h.s (g.σ i)`
(exact associative semidirect product `(ZMod 2)⁵ ⋊ S₅`). -/
def B5Elem.mul (g h : B5Elem) : B5Elem :=
  ⟨g.σ.trans h.σ, fun i => g.s i + h.s (g.σ i)⟩

/-- Identity element of `B₅`. -/
def B5Elem.one : B5Elem := ⟨Equiv.refl (Fin 5), fun _ => 0⟩

/-- Inverse element in `B₅` (`g.inv.mul g = g.mul g.inv = one`). -/
def B5Elem.inv (g : B5Elem) : B5Elem :=
  ⟨g.σ.symm, fun i => g.s (g.σ.symm i)⟩

/-- Standard positive 5-cycle `ρ ∈ B₅`: `ρ.σ i = i + 1`, `ρ.s = 0`. -/
def B5Elem.rho : B5Elem := ⟨Equiv.addRight (1 : Fin 5), fun _ => 0⟩

/-- Fifth power in `B₅`. -/
def B5Elem.pow5 (g : B5Elem) : B5Elem :=
  g.mul (g.mul (g.mul (g.mul g)))

private lemma s5_order5_conj_rho
    (σ : Equiv.Perm (Fin 5))
    (h5 : ∀ i : Fin 5, σ (σ (σ (σ (σ i)))) = i)
    (hne : ∃ i : Fin 5, σ i ≠ i) :
    ∃ p : Equiv.Perm (Fin 5), ∀ i : Fin 5, p.symm (σ (p i)) = i + 1 := by
  obtain ⟨a, ha⟩ := hne
  -- Orbit map `f i = σ^[i.val] a` is injective on `Fin 5` (since 5 is prime and σ a ≠ a)!
  let f : Fin 5 → Fin 5 := fun i => σ^[i.val] a
  have hf_succ : ∀ i : Fin 5, σ (f i) = f (i + 1) := by
    intro i
    fin_cases i
    · rfl
    · rfl
    · rfl
    · rfl
    · change σ (σ (σ (σ (σ a)))) = a; exact h5 a
  have hf_inj : Function.Injective f := by
    -- Show σ^[k] a ≠ a for k = 1, 2, 3, 4 (since gcd(k, 5) = 1 => σ a = a):
    have hno1 : σ a ≠ a := ha
    have hno2 : σ (σ a) ≠ a := by
      intro h2
      have h4 : σ (σ (σ (σ a))) = a := by rw [h2, h2]
      have h1 : σ a = a := by
        have := h5 a
        rw [h4] at this
        exact this
      exact hno1 h1
    have hno3 : σ (σ (σ a)) ≠ a := by
      intro h3
      have h2 : σ (σ a) = a := by
        have := congrArg (fun x => σ (σ x)) h3
        rw [h5 a] at this; exact this.symm
      exact hno2 h2
    have hno4 : σ (σ (σ (σ a))) ≠ a := by
      intro h4
      have h1 : σ a = a := by
        have := h5 a
        rw [h4] at this
        exact this
      exact hno1 h1
    intro i j hij
    -- If f i = f j with i ≠ j, then applying σ.symm `min(i,j)` times gives σ^[|i-j|] a = a!
    by_contra hne_ij
    have hcancel : ∀ n x y, σ^[n] x = σ^[n] y → x = y := fun n x y h =>
      (σ.injective.iterate n) h
    fin_cases i <;> fin_cases j <;> simp only [f, Function.iterate_zero, id_eq,
      Function.iterate_succ_apply'] at hij
    all_goals first
      | exact hne_ij rfl
      | exact hno1 hij
      | exact hno1 hij.symm
      | exact hno2 hij
      | exact hno2 hij.symm
      | exact hno3 hij
      | exact hno3 hij.symm
      | exact hno4 hij
      | exact hno4 hij.symm
      | exact hno1 (hcancel 1 _ _ hij)
      | exact hno1 (hcancel 1 _ _ hij).symm
      | exact hno2 (hcancel 1 _ _ hij)
      | exact hno2 (hcancel 1 _ _ hij).symm
      | exact hno3 (hcancel 1 _ _ hij)
      | exact hno3 (hcancel 1 _ _ hij).symm
      | exact hno1 (hcancel 2 _ _ hij)
      | exact hno1 (hcancel 2 _ _ hij).symm
      | exact hno2 (hcancel 2 _ _ hij)
      | exact hno2 (hcancel 2 _ _ hij).symm
      | exact hno1 (hcancel 3 _ _ hij)
      | exact hno1 (hcancel 3 _ _ hij).symm
  let p : Equiv.Perm (Fin 5) := Equiv.ofBijective f (Finite.injective_iff_bijective.mp hf_inj)
  refine ⟨p, fun i => ?_⟩
  apply p.injective
  simp only [Equiv.apply_symm_apply]
  exact hf_succ i

/-- **Theorem C-QRHO5-Unique (`thm_C14_QRHO5_order5_unique`):**
Every order-5 element `g ∈ B₅ = {±1}⁵ ⋊ S₅` (`g ≠ 1`, `g⁵ = 1`) is conjugate inside `B₅` to the
standard positive cyclic shift `ρ : i ↦ i + 1`!
Hence the free quotient `QRHO5 = (C₅ ⊠ C₇^5) / ⟨(1, g)⟩` is **UNIQUE up to graph isomorphism**
over ALL order-5 signed permutations `g ∈ B₅`! -/
theorem thm_C14_QRHO5_order5_unique (g : B5Elem) (hne : g ≠ B5Elem.one)
    (h5 : g.pow5 = B5Elem.one) :
    ∃ h : B5Elem, (h.inv.mul (g.mul h)) = B5Elem.rho := by
  -- Extract permutation part σ^5 = 1 and sign sum = 0:
  have hσ5 : ∀ i : Fin 5, g.σ (g.σ (g.σ (g.σ (g.σ i)))) = i := by
    intro i
    have hi := congrArg (fun e : B5Elem => e.σ i) h5
    simpa [B5Elem.pow5, B5Elem.mul, B5Elem.one] using hi
  have hs5 : ∀ i : Fin 5,
      g.s i + g.s (g.σ i) + g.s (g.σ (g.σ i)) + g.s (g.σ (g.σ (g.σ i))) +
      g.s (g.σ (g.σ (g.σ (g.σ i)))) = 0 := by
    intro i
    have hi := congrArg (fun e : B5Elem => e.s i) h5
    simp only [B5Elem.pow5, B5Elem.mul, B5Elem.one] at hi
    linear_combination hi
  -- Step 1: g.σ ≠ 1 (otherwise 5 * g.s i = g.s i = 0 in ZMod 2, forcing g = 1!):
  have hσ_ne : ∃ i : Fin 5, g.σ i ≠ i := by
    by_contra hall
    push Not at hall
    apply hne
    apply B5Elem.ext
    · ext i; exact congrArg Fin.val (hall i)
    · funext i
      have h0 := hs5 i
      simp only [hall] at h0
      have h5z : g.s i + g.s i + g.s i + g.s i + g.s i = g.s i := by
        have h2 : ∀ a : ZMod 2, a + a + a + a + a = a := by decide
        exact h2 (g.s i)
      rw [h5z] at h0
      exact h0
  -- Step 2: Conjugate permutation g.σ to standard 5-cycle (i ↦ i + 1) inside S₅:
  obtain ⟨p, hp⟩ := s5_order5_conj_rho g.σ hσ5 hσ_ne
  let s' : Fin 5 → ZMod 2 := fun i => g.s (p i)
  have hgp : ∀ i : Fin 5, g.σ (p i) = p (i + 1) := by
    intro i
    have := congrArg p (hp i)
    simpa using this
  have hsum_s' : s' 0 + s' 1 + s' 2 + s' 3 + s' 4 = 0 := by
    have h0 := hs5 (p 0)
    have h1 : g.σ (p 0) = p 1 := hgp 0
    have h2 : g.σ (p 1) = p 2 := hgp 1
    have h3 : g.σ (p 2) = p 3 := hgp 2
    have h4 : g.σ (p 3) = p 4 := hgp 3
    simp only [h1, h2, h3, h4] at h0
    exact h0
  -- Step 3: Prefix-sum sign vector `t : Fin 5 → ZMod 2` cancels all 5 signs!
  let t : Fin 5 → ZMod 2 := ![0, s' 0, s' 0 + s' 1, s' 0 + s' 1 + s' 2, s' 0 + s' 1 + s' 2 + s' 3]
  have ht_eq : ∀ i : Fin 5, t i + s' i + t (i + 1) = 0 := by
    intro i
    have hchar2 : ∀ a : ZMod 2, a + a = 0 := by decide
    fin_cases i
    · simp only [t, Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, zero_add]
      change s' 0 + s' 0 = 0; exact hchar2 _
    · simp only [t, Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_zero]
      change s' 0 + s' 1 + (s' 0 + s' 1) = 0; exact hchar2 _
    · simp only [t, Fin.reduceFinMk, Fin.isValue]
      change (s' 0 + s' 1) + s' 2 + (s' 0 + s' 1 + s' 2) = 0; exact hchar2 _
    · simp only [t, Fin.reduceFinMk, Fin.isValue]
      change (s' 0 + s' 1 + s' 2) + s' 3 + (s' 0 + s' 1 + s' 2 + s' 3) = 0; exact hchar2 _
    · simp only [t, Fin.reduceFinMk, Fin.isValue]
      change (s' 0 + s' 1 + s' 2 + s' 3) + s' 4 + 0 = 0
      simpa using hsum_s'
  -- Assemble conjugator `h = (p.symm, t ∘ p.symm)` so `(h⁻¹ * g * h) = (i ↦ i + 1, 0)`!
  refine ⟨⟨p.symm, fun i => t (p.symm i)⟩, ?_⟩
  apply B5Elem.ext
  · ext i
    change (p.symm (g.σ (p i))).val = (i + 1).val
    exact congrArg Fin.val (hp i)
  · funext i
    change t (p.symm (p i)) + (g.s (p i) + t (p.symm (g.σ (p i)))) = 0
    rw [Equiv.symm_apply_apply, hp i]
    have hadd : t i + (s' i + t (i + 1)) = t i + s' i + t (i + 1) := by ring
    change t i + (s' i + t (i + 1)) = 0
    rw [hadd]
    exact ht_eq i

/-! ## Section 4: Wedge D Non-PSD Quantized-Potential Bound (`Thm D2-NONPSD-QV`) & `Thm D1-3PT-DUAL` -/

/-! ### 4.1 Universal `k`-Regular Non-PSD Quantized-Potential Bound (`Thm D2-NONPSD-QV`) -/

/-- For EVERY integer `d : ℤ` and EVERY integer `m : ℤ`, `0 ≤ (d - m) * (d - (m + 1))`
(there is no integer strictly between `m` and `m + 1`). -/
private lemma int_mul_pred_nonneg (d m : ℤ) : 0 ≤ (d - m) * (d - (m + 1)) := by
  by_cases h : d ≤ m
  · have h1 : d - m ≤ 0 := by omega
    have h2 : d - (m + 1) ≤ 0 := by omega
    exact mul_nonneg_of_nonpos_of_nonpos h1 h2
  · have h1 : 0 ≤ d - m := by omega
    have h2 : 0 ≤ d - (m + 1) := by omega
    exact mul_nonneg h1 h2

/-- **Theorem D2-NONPSD-QV (`thm_D2_NONPSD_QV_general`, 5-Line Zero-SDP Bound):**
Let `G` be ANY finite `k`-regular graph on `n = |V|` vertices whose adjacency operator satisfies
the spectral quadratic bound `∑_{x : V} (deg_S x)² ≤ (-k * λ_min) * |S|` on an independent set `S`
(which follows automatically from `A² ⪯ (k + λ_min) A - k λ_min I` since `1_Sᵀ A 1_S = 0`!).
Then for EVERY integer `m : ℤ`:
`|S| * (m*(m+1) + (2m+1)*k + k*λ_min) ≤ m*(m+1) * n`!
(Note: works for ALL independent sets `S`, not even requiring maximality, because
`(d - m)(d - (m+1)) ≥ 0` holds for `d = 0` as well as all `d ≥ 1`!) -/
theorem thm_D2_NONPSD_QV_general {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj]
    (k : ℕ) (hReg : ∀ x : V, (Finset.univ.filter (G.Adj x)).card = k)
    (lamMin : ℝ)
    (S : Finset V) (hS : G.IsIndepSet (S : Set V))
    (hSpec : (∑ x : V, ((S.filter (G.Adj x)).card : ℝ) ^ 2) ≤ (- (k : ℝ) * lamMin) * (S.card : ℝ))
    (m : ℤ) :
    (S.card : ℝ) * ((m : ℝ) * ((m : ℝ) + 1) + (2 * (m : ℝ) + 1) * (k : ℝ) + (k : ℝ) * lamMin) ≤
      (m : ℝ) * ((m : ℝ) + 1) * (Fintype.card V : ℝ) := by
  let d : V → ℕ := fun x => (S.filter (G.Adj x)).card
  -- For every x ∈ S, d x = 0 since S is an independent set:
  have hd_in_S : ∀ x ∈ S, d x = 0 := by
    intro x hx
    simp only [d, Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro y hy hadj
    exact hS hx hy hadj.ne hadj
  -- Sum of d x over V \ S equals k * |S| (double-counting edges between S and V \ S):
  have hsum_d_all : (∑ x : V, d x) = k * S.card := by
    calc ∑ x : V, (S.filter (G.Adj x)).card
        = ∑ x : V, ∑ y ∈ S, if G.Adj x y then 1 else 0 := by
          refine Finset.sum_congr rfl fun x _ => by rw [Finset.card_filter]
      _ = ∑ y ∈ S, ∑ x : V, if G.Adj x y then 1 else 0 := Finset.sum_comm
      _ = ∑ y ∈ S, (Finset.univ.filter (G.Adj y)).card := by
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.card_filter]
          refine Finset.sum_congr rfl fun x _ => by
            simp only [G.adj_comm]
      _ = ∑ _y ∈ S, k := Finset.sum_congr rfl fun y _ => hReg y
      _ = k * S.card := by simp [mul_comm]
  let U : Finset V := Finset.univ \ S
  have hsum_d_U : (∑ x ∈ U, (d x : ℝ)) = (k : ℝ) * (S.card : ℝ) := by
    have hsplit : (∑ x : V, d x) = (∑ x ∈ U, d x) + (∑ x ∈ S, d x) := by
      rw [← Finset.sum_union (Finset.sdiff_disjoint)]
      have hunion : U ∪ S = Finset.univ := Finset.sdiff_union_of_subset (Finset.subset_univ S)
      rw [hunion]
    have hS0 : (∑ x ∈ S, d x) = 0 := Finset.sum_eq_zero fun x hx => hd_in_S x hx
    rw [hS0, add_zero] at hsplit
    have hnat : (∑ x ∈ U, d x) = k * S.card := hsplit.symm.trans hsum_d_all
    exact_mod_cast hnat
  have hsum_d2_U : (∑ x ∈ U, (d x : ℝ) ^ 2) ≤ (- (k : ℝ) * lamMin) * (S.card : ℝ) := by
    have hle : (∑ x ∈ U, (d x : ℝ) ^ 2) ≤ (∑ x : V, (d x : ℝ) ^ 2) :=
      Finset.sum_le_univ_sum_of_nonneg fun x => sq_nonneg _
    exact hle.trans hSpec
  -- Pointwise integer quantization: for every x ∈ U, 0 ≤ (d x - m) * (d x - (m + 1))!
  have hquant : 0 ≤ ∑ x ∈ U, (((d x : ℝ) - (m : ℝ)) * ((d x : ℝ) - ((m : ℝ) + 1))) := by
    refine Finset.sum_nonneg fun x _ => ?_
    have hint : (0 : ℤ) ≤ ((d x : ℤ) - m) * ((d x : ℤ) - (m + 1)) := int_mul_pred_nonneg (d x) m
    exact_mod_cast hint
  have hexpand : (∑ x ∈ U, (((d x : ℝ) - (m : ℝ)) * ((d x : ℝ) - ((m : ℝ) + 1)))) =
      (∑ x ∈ U, (d x : ℝ) ^ 2) - (2 * (m : ℝ) + 1) * (∑ x ∈ U, (d x : ℝ)) +
      (m : ℝ) * ((m : ℝ) + 1) * (U.card : ℝ) := by
    have hpt : ∀ x : V, ((d x : ℝ) - (m : ℝ)) * ((d x : ℝ) - ((m : ℝ) + 1)) =
        (d x : ℝ) ^ 2 - (2 * (m : ℝ) + 1) * (d x : ℝ) + (m : ℝ) * ((m : ℝ) + 1) := fun x => by ring
    simp_rw [hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      Finset.sum_const, nsmul_eq_mul]
    ring
  have hU_card : (U.card : ℝ) = (Fintype.card V : ℝ) - (S.card : ℝ) := by
    have hle : S.card ≤ Fintype.card V := Finset.card_le_univ S
    have hnat : U.card + S.card = Fintype.card V := by
      have := Finset.card_sdiff_add_card_eq_card (Finset.subset_univ S)
      simpa [U] using this
    have hcast : (U.card : ℝ) + (S.card : ℝ) = (Fintype.card V : ℝ) := by exact_mod_cast hnat
    linarith
  rw [hexpand, hsum_d_U, hU_card] at hquant
  linarith

/-! ### 4.2 Exact Closed-Form Odd-Cycle Bound `α(C_n) ≤ n / (4 - 2 cos(π/n)) < ϑ(C_n)` (All Odd `n ≥ 5`) -/

private lemma oddCycle_cos_ge_neg_cos_pi_div (r : ℕ) (hr : 2 ≤ r) (j : Fin (2 * r + 1)) :
    -Real.cos (Real.pi / (2 * r + 1 : ℝ)) ≤
      Real.cos (2 * Real.pi * (j.val : ℝ) / (2 * r + 1 : ℝ)) := by
  set n : ℝ := (2 * r + 1 : ℝ)
  have hn_pos : 0 < n := by positivity
  -- Use `cos(θ) = cos(2π - θ)` and symmetry around π:
  -- For `j.val ≤ r`: `2π j / n ≤ 2π r / n = π - π/n`, so `cos(2π j / n) ≥ cos(π - π/n) = -cos(π/n)`.
  -- For `j.val > r`: `2π - 2π j / n = 2π(n - j)/n ≤ 2π r / n = π - π/n`!
  have hcos_pi_sub : Real.cos (Real.pi - Real.pi / n) = -Real.cos (Real.pi / n) :=
    Real.cos_pi_sub (Real.pi / n)
  have hpi_sub_le : Real.pi - Real.pi / n ≤ Real.pi := by
    have : 0 < Real.pi / n := div_pos Real.pi_pos hn_pos
    linarith
  by_cases hj : j.val ≤ r
  · have hθ_nonneg : 0 ≤ 2 * Real.pi * (j.val : ℝ) / n := by positivity
    have hθ_le : 2 * Real.pi * (j.val : ℝ) / n ≤ Real.pi - Real.pi / n := by
      rw [le_sub_iff_add_le]
      have h1 : 2 * Real.pi * (j.val : ℝ) / n + Real.pi / n =
          Real.pi * (2 * (j.val : ℝ) + 1) / n := by ring
      rw [h1, div_le_iff₀ hn_pos]
      have hjr : (j.val : ℝ) ≤ (r : ℝ) := Nat.cast_le.mpr hj
      have h2 : 2 * (j.val : ℝ) + 1 ≤ n := by simp only [n]; linarith
      nlinarith [Real.pi_pos]
    rw [← hcos_pi_sub]
    exact Real.strictAntiOn_cos.antitoneOn
      ⟨hθ_nonneg, hθ_le.trans hpi_sub_le⟩
      ⟨hθ_nonneg.trans hθ_le, hpi_sub_le⟩ hθ_le
  · push Not at hj
    have hj_ge : r + 1 ≤ j.val := hj
    have hrem : 2 * r + 1 - j.val ≤ r := by omega
    let k : ℕ := 2 * r + 1 - j.val
    have hk_eq : (k : ℝ) = n - (j.val : ℝ) := by
      have hj_le : j.val ≤ 2 * r + 1 := j.isLt.le
      simp only [k, n]
      rw [Nat.cast_sub hj_le]
      push_cast; ring
    have hcos_eq : Real.cos (2 * Real.pi * (j.val : ℝ) / n) =
        Real.cos (2 * Real.pi * (k : ℝ) / n) := by
      have hangle : 2 * Real.pi * (k : ℝ) / n = 2 * Real.pi - 2 * Real.pi * (j.val : ℝ) / n := by
        rw [hk_eq]; field_simp [hn_pos.ne']
      rw [hangle, Real.cos_two_pi_sub]
    rw [hcos_eq, ← hcos_pi_sub]
    have hθ_nonneg : 0 ≤ 2 * Real.pi * (k : ℝ) / n := by positivity
    have hθ_le : 2 * Real.pi * (k : ℝ) / n ≤ Real.pi - Real.pi / n := by
      rw [le_sub_iff_add_le]
      have h1 : 2 * Real.pi * (k : ℝ) / n + Real.pi / n =
          Real.pi * (2 * (k : ℝ) + 1) / n := by ring
      rw [h1, div_le_iff₀ hn_pos]
      have hkr : (k : ℝ) ≤ (r : ℝ) := Nat.cast_le.mpr hrem
      have h2 : 2 * (k : ℝ) + 1 ≤ n := by simp only [n]; linarith
      nlinarith [Real.pi_pos]
    exact Real.strictAntiOn_cos.antitoneOn
      ⟨hθ_nonneg, hθ_le.trans hpi_sub_le⟩
      ⟨hθ_nonneg.trans hθ_le, hpi_sub_le⟩ hθ_le

/-- Helper: adjacency in `cycleGraph (m + 1)` for `m ≥ 2` is `y = x + 1 ∨ y = x - 1`. -/
private lemma cycleGraph_adj_iff_succ {m : ℕ} (hm : 2 ≤ m) (x y : Fin (m + 1)) :
    (SimpleGraph.cycleGraph (m + 1)).Adj x y ↔ y = x + 1 ∨ y = x - 1 := by
  cases m with
  | zero => omega
  | succ k =>
    rw [SimpleGraph.cycleGraph_adj]
    constructor
    · rintro (h | h)
      · right; calc y = x - (x - y) := by abel
          _ = x - 1 := by rw [h]
      · left; calc y = x + (y - x) := by abel
          _ = x + 1 := by rw [h]
    · rintro (h | h)
      · right; rw [h]; abel
      · left; rw [h]; abel

/-- Helper: in `Fin (m + 1)` with `m ≥ 2`, `x + 1 ≠ x - 1`. -/
private lemma fin_add_one_ne_sub_one_succ {m : ℕ} (hm : 2 ≤ m) (x : Fin (m + 1)) :
    x + 1 ≠ x - 1 := by
  intro h
  have h2 : (1 : Fin (m + 1)) + 1 = 0 := by
    calc (1 : Fin (m + 1)) + 1 = (x + 1) - (x - 1) := by abel
      _ = 0 := sub_eq_zero.mpr h
  have hval : ((1 : Fin (m + 1)) + 1).val = 0 := congrArg Fin.val h2
  have h2lt : 2 < m + 1 := by omega
  have h1lt : 1 < m + 1 := by omega
  rw [Fin.val_add] at hval
  simp [Nat.mod_eq_of_lt h1lt, Nat.mod_eq_of_lt h2lt] at hval

/-- Discrete Fourier spectral bound for EVERY odd cycle `C_n` (`n = 2r + 1 ≥ 5`) and EVERY
independent set `S`: `∑_x |N(x) ∩ S|² ≤ 4 cos(π/n) * |S|`. -/
private lemma oddCycle_indepSet_deg_sq_le (r : ℕ) (hr : 2 ≤ r)
    (S : Finset (Fin (2 * r + 1)))
    (hS : (SimpleGraph.cycleGraph (2 * r + 1)).IsIndepSet (S : Set (Fin (2 * r + 1)))) :
    (∑ x : Fin (2 * r + 1), ((S.filter ((SimpleGraph.cycleGraph (2 * r + 1)).Adj x)).card : ℝ) ^ 2) ≤
      (4 * Real.cos (Real.pi / (2 * r + 1 : ℝ))) * (S.card : ℝ) := by
  let m : ℕ := 2 * r + 1
  have h2r_ge2 : 2 ≤ 2 * r := by omega
  have hm_pos : 0 < m := by omega
  let n : ℝ := (m : ℝ)
  have hmn : n = 2 * (r : ℝ) + 1 := by simp [n, m]
  have hn_pos : 0 < n := by positivity
  have hn_ne : n ≠ 0 := hn_pos.ne'
  have hadj_iff : ∀ x y : Fin m, (SimpleGraph.cycleGraph m).Adj x y ↔ y = x + 1 ∨ y = x - 1 :=
    cycleGraph_adj_iff_succ h2r_ge2
  have h1ne_m1 : ∀ x : Fin m, x + 1 ≠ x - 1 := fin_add_one_ne_sub_one_succ h2r_ge2
  -- Define indicator `v : Fin m → ℝ` of `S` and `Av x := v (x + 1) + v (x - 1) = deg_S(x)`:
  let v : Fin m → ℝ := fun x => if x ∈ S then 1 else 0
  let Av : Fin m → ℝ := fun x => v (x + 1) + v (x - 1)
  have hAv_eq : ∀ x : Fin m, Av x = ((S.filter ((SimpleGraph.cycleGraph m).Adj x)).card : ℝ) := by
    intro x
    have hfilt : S.filter ((SimpleGraph.cycleGraph m).Adj x) =
        (if x + 1 ∈ S then {x + 1} else ∅) ∪ (if x - 1 ∈ S then {x - 1} else ∅) := by
      ext y
      simp only [Finset.mem_filter, hadj_iff, Finset.mem_union]
      constructor
      · rintro ⟨hy, rfl | rfl⟩
        · left; simp [hy]
        · right; simp [hy]
      · rintro (h | h)
        · split_ifs at h with h1
          · rw [Finset.mem_singleton.mp h]; exact ⟨h1, Or.inl rfl⟩
          · exact False.elim (Finset.notMem_empty _ h)
        · split_ifs at h with h2
          · rw [Finset.mem_singleton.mp h]; exact ⟨h2, Or.inr rfl⟩
          · exact False.elim (Finset.notMem_empty _ h)
    rw [hfilt, Finset.card_union_of_disjoint]
    · by_cases h1 : x + 1 ∈ S <;> by_cases h2 : x - 1 ∈ S <;> (simp [Av, v, h1, h2]; try norm_num)
    · rw [Finset.disjoint_left]
      intro y hy1 hy2
      by_cases h1 : x + 1 ∈ S <;> by_cases h2 : x - 1 ∈ S <;> simp_all [h1ne_m1 x]
  have hsum_v2 : (∑ x : Fin m, v x ^ 2) = (S.card : ℝ) := by
    have : ∀ x : Fin m, v x ^ 2 = if x ∈ S then 1 else 0 := fun x => by
      by_cases hx : x ∈ S <;> simp [v, hx]
    simp [this]
  have hsum_vAv : (∑ x : Fin m, v x * Av x) = 0 := by
    refine Finset.sum_eq_zero fun x _ => ?_
    by_cases hx : x ∈ S
    · have hx1 : x + 1 ∉ S := fun h =>
        hS hx h ((hadj_iff x (x + 1)).mpr (Or.inl rfl)).ne ((hadj_iff x (x + 1)).mpr (Or.inl rfl))
      have hx2 : x - 1 ∉ S := fun h =>
        hS hx h ((hadj_iff x (x - 1)).mpr (Or.inr rfl)).ne ((hadj_iff x (x - 1)).mpr (Or.inr rfl))
      simp [Av, v, hx, hx1, hx2]
    · simp [v, hx]
  -- Discrete Fourier transform on `Fin m` using clean real phases `θ j x`:
  let θ : Fin m → Fin m → ℝ := fun j x => 2 * Real.pi * (j.val : ℝ) * (x.val : ℝ) / n
  let ω : Fin m → Fin m → ℂ := fun j x => Complex.exp (((θ j x : ℝ) : ℂ) * Complex.I)
  have hω_unit : ∀ j x : Fin m, ‖ω j x‖ = 1 := fun j x =>
    Complex.norm_exp_ofReal_mul_I (θ j x)
  have hω_add : ∀ j x y : Fin m, ω j (x + y) = ω j x * ω j y := by
    intro j x y
    simp only [ω, ← Complex.exp_add]
    have hmod : ((x + y).val : ℝ) = (x.val : ℝ) + (y.val : ℝ) -
        (if x.val + y.val < m then 0 else n) := by
      have hlt : x.val + y.val < 2 * m := by omega
      rw [Fin.val_add]
      split_ifs with h
      · rw [Nat.mod_eq_of_lt h]; push_cast; ring
      · have hsub : (x.val + y.val) % m = x.val + y.val - m := by
          rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
        rw [hsub, Nat.cast_sub (by omega)]
        simp only [n]; push_cast; ring
    have hθ_diff : θ j (x + y) = θ j x + θ j y +
        ((-(if x.val + y.val < m then (0 : ℤ) else (j.val : ℤ)) : ℤ) : ℝ) * (2 * Real.pi) := by
      simp only [θ, hmod]
      split_ifs <;> push_cast <;> field_simp [hn_ne] <;> ring
    have hexp_diff : ((θ j (x + y) : ℝ) : ℂ) * Complex.I =
        (((θ j x : ℝ) : ℂ) * Complex.I + ((θ j y : ℝ) : ℂ) * Complex.I) +
        ((-(if x.val + y.val < m then (0 : ℤ) else (j.val : ℤ)) : ℤ) : ℂ) * (2 * ↑Real.pi * Complex.I) := by
      rw [hθ_diff]; split_ifs <;> push_cast <;> ring
    rw [hexp_diff, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]
  -- Orthogonality: `∑ j : Fin m, ω j x * star (ω j y) = if x = y then m else 0`!
  have horth : ∀ x y : Fin m,
      (∑ j : Fin m, ω j x * star (ω j y)) = if x = y then (m : ℂ) else 0 := by
    intro x y
    have hconj : ∀ j : Fin m, ω j x * star (ω j y) = ω j (x - y) := by
      intro j
      have h1 : ω j (x - y) * ω j y = ω j x := by
        rw [← hω_add, sub_add_cancel]
      have h2 : ω j y * star (ω j y) = 1 := by
        rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq, hω_unit]; norm_num
      calc ω j x * star (ω j y) = (ω j (x - y) * ω j y) * star (ω j y) := by rw [h1]
        _ = ω j (x - y) * (ω j y * star (ω j y)) := mul_assoc _ _ _
        _ = ω j (x - y) := by rw [h2, mul_one]
    simp_rw [hconj]
    by_cases hxy : x = y
    · subst hxy
      simp [ω, θ, sub_self]
    · rw [if_neg hxy]
      set z : Fin m := x - y
      have hz0 : z.val ≠ 0 := fun h => hxy (sub_eq_zero.mp (Fin.ext h))
      have hz_lt : z.val < m := z.isLt
      -- Geometric series sum of `q^j` where `q = exp(2πi z / m) ≠ 1` and `q^m = 1`:
      let α : ℝ := 2 * Real.pi * (z.val : ℝ) / n
      let q : ℂ := Complex.exp ((α : ℂ) * Complex.I)
      have hω_pow : ∀ j : Fin m, ω j z = q ^ j.val := by
        intro j
        simp only [ω, q, ← Complex.exp_nat_mul]
        congr 1
        have hθ_eq : θ j z = (j.val : ℝ) * α := by simp only [θ, α]; ring
        rw [hθ_eq]; push_cast; ring
      have hqm : q ^ m = 1 := by
        simp only [q, ← Complex.exp_nat_mul]
        have hmα : (m : ℝ) * α = ((z.val : ℤ) : ℝ) * (2 * Real.pi) := by
          simp only [α, n]
          have hmR : (m : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hm_pos.ne'
          push_cast; field_simp [hmR]
        have harg : (m : ℂ) * ((α : ℂ) * Complex.I) =
            ((z.val : ℤ) : ℂ) * (2 * ↑Real.pi * Complex.I) := by
          have := congrArg (fun t : ℝ => (t : ℂ) * Complex.I) hmα
          push_cast at this
          linear_combination this
        rw [harg, Complex.exp_int_mul_two_pi_mul_I]
      have hq_ne1 : q ≠ 1 := by
        intro hq1
        have hre : q.re = 1 := by rw [hq1]; simp
        have hcos_eq : Real.cos α = 1 := by
          rw [Complex.exp_ofReal_mul_I_re] at hre
          exact hre
        have hpos_ang : 0 < α := by
          have : (0 : ℝ) < (z.val : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hz0)
          simp only [α]; positivity
        have hlt_2pi : α < 2 * Real.pi := by
          simp only [α]
          rw [div_lt_iff₀ hn_pos]
          have hzm : (z.val : ℝ) < (m : ℝ) := by exact_mod_cast hz_lt
          nlinarith [Real.pi_pos]
        -- cos θ = 1 for θ ∈ (0, 2π) is impossible since cos θ < 1 on (0, π] and cos(2π-θ) < 1 on [π, 2π)!
        by_cases hpi : α ≤ Real.pi
        · have hlt := Real.strictAntiOn_cos ⟨le_refl 0, Real.pi_pos.le⟩ ⟨hpos_ang.le, hpi⟩ hpos_ang
          rw [Real.cos_zero, hcos_eq] at hlt
          exact lt_irrefl _ hlt
        · push Not at hpi
          have h2 : 0 < 2 * Real.pi - α := by linarith
          have h2le : 2 * Real.pi - α ≤ Real.pi := by linarith
          have hlt := Real.strictAntiOn_cos ⟨le_refl 0, Real.pi_pos.le⟩ ⟨h2.le, h2le⟩ h2
          rw [Real.cos_zero, Real.cos_two_pi_sub, hcos_eq] at hlt
          exact lt_irrefl _ hlt
      have hgeom : (q - 1) * (∑ j : Fin m, ω j z) = 0 := by
        simp_rw [hω_pow]
        rw [Fin.sum_univ_eq_sum_range (fun k => q ^ k) m]
        rw [mul_geom_sum q m, hqm, sub_self]
      exact (mul_eq_zero.mp hgeom).resolve_left (sub_ne_zero.mpr hq_ne1)
  -- Define DFT `vhat j = ∑ x, v x * ω j x` and `Avhat j = ∑ x, Av x * ω j x`:
  let vhat : Fin m → ℂ := fun j => ∑ x : Fin m, (v x : ℂ) * ω j x
  let Avhat : Fin m → ℂ := fun j => ∑ x : Fin m, (Av x : ℂ) * ω j x
  -- Mode-by-mode eigenvalue identity: `Avhat j = (2 cos(2π j / m)) * vhat j`!
  have hAvhat : ∀ j : Fin m, Avhat j = ((2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n) : ℝ) : ℂ) * vhat j := by
    intro j
    have hshift1 : (∑ x : Fin m, (v (x + 1) : ℂ) * ω j x) = ω j (-1) * vhat j := by
      calc ∑ x : Fin m, (v (x + 1) : ℂ) * ω j x
          = ∑ x : Fin m, (v (x + 1) : ℂ) * ω j ((x + 1) + (-1)) :=
            Finset.sum_congr rfl fun x _ => by congr 2; abel
        _ = ∑ y : Fin m, (v y : ℂ) * ω j (y + (-1)) :=
            Equiv.sum_comp (Equiv.addRight (1 : Fin m)) (fun y => (v y : ℂ) * ω j (y + (-1)))
        _ = ω j (-1) * vhat j := by
            simp_rw [hω_add, vhat, Finset.mul_sum]
            refine Finset.sum_congr rfl fun y _ => by ring
    have hshift2 : (∑ x : Fin m, (v (x - 1) : ℂ) * ω j x) = ω j 1 * vhat j := by
      calc ∑ x : Fin m, (v (x - 1) : ℂ) * ω j x
          = ∑ x : Fin m, (v (x - 1) : ℂ) * ω j ((x - 1) + 1) :=
            Finset.sum_congr rfl fun x _ => by congr 2; abel
        _ = ∑ y : Fin m, (v y : ℂ) * ω j (y + 1) :=
            Equiv.sum_comp (Equiv.subRight (1 : Fin m)) (fun y => (v y : ℂ) * ω j (y + 1))
        _ = ω j 1 * vhat j := by
            simp_rw [hω_add, vhat, Finset.mul_sum]
            refine Finset.sum_congr rfl fun y _ => by ring
    have hsum_ω : ω j (-1) + ω j 1 = ((2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n) : ℝ) : ℂ) := by
      have h1val : ((1 : Fin m).val : ℝ) = 1 := by
        have hlt : 1 < m := by omega
        simp [Nat.mod_eq_of_lt hlt]
      have hconj_m1 : ω j (-1) = star (ω j 1) := by
        have h1 : ω j (-1) * ω j 1 = 1 := by
          rw [← hω_add, neg_add_cancel]; simp [ω, θ]
        have h2 : ω j 1 * star (ω j 1) = 1 := by
          rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq, hω_unit]; norm_num
        calc ω j (-1) = ω j (-1) * (ω j 1 * star (ω j 1)) := by rw [h2, mul_one]
          _ = (ω j (-1) * ω j 1) * star (ω j 1) := by rw [← mul_assoc]
          _ = star (ω j 1) := by rw [h1, one_mul]
      rw [hconj_m1, add_comm]
      have hadd_conj : ω j 1 + star (ω j 1) = ((2 * (ω j 1).re : ℝ) : ℂ) := by
        apply Complex.ext <;> simp [two_mul]
      rw [hadd_conj]
      congr 1
      have hre1 : (ω j 1).re = Real.cos (2 * Real.pi * (j.val : ℝ) / n) := by
        have hθ1 : θ j 1 = 2 * Real.pi * (j.val : ℝ) / n := by
          simp only [θ, h1val, mul_one]
        rw [show (ω j 1).re = Real.cos (θ j 1) from Complex.exp_ofReal_mul_I_re (θ j 1), hθ1]
      rw [hre1]
    have hsplit : Avhat j = (∑ x : Fin m, (v (x + 1) : ℂ) * ω j x) +
        (∑ x : Fin m, (v (x - 1) : ℂ) * ω j x) := by
      simp only [Avhat, Av, Complex.ofReal_add, add_mul, Finset.sum_add_distrib]
    rw [hsplit, hshift1, hshift2, ← add_mul, hsum_ω]
  -- Parseval for any real vectors `f, g : Fin m → ℝ`:
  have hparseval : ∀ f g : Fin m → ℝ,
      (∑ j : Fin m, (∑ x : Fin m, (f x : ℂ) * ω j x) * star (∑ y : Fin m, (g y : ℂ) * ω j y)) =
        (m : ℂ) * ∑ x : Fin m, ((f x * g x : ℝ) : ℂ) := by
    intro f g
    simp_rw [Complex.star_def, map_sum, map_mul, Complex.conj_ofReal, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    calc ∑ x : Fin m, ∑ j : Fin m, ∑ y : Fin m, (f x : ℂ) * ω j x * ((g y : ℂ) * (starRingEnd ℂ) (ω j y))
        = ∑ x : Fin m, ∑ y : Fin m, ((f x * g y : ℝ) : ℂ) * (∑ j : Fin m, ω j x * star (ω j y)) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun j _ => by
            simp only [Complex.star_def]; push_cast; ring
      _ = ∑ x : Fin m, ((f x * g x : ℝ) : ℂ) * (m : ℂ) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          simp_rw [horth]
          simp
      _ = ∑ x : Fin m, (m : ℂ) * ((f x * g x : ℝ) : ℂ) :=
          Finset.sum_congr rfl fun x _ => mul_comm _ _
  -- Extract real Parseval identities for `(Av, Av)`, `(Av, v)`, and `(v, v)`:
  let c : ℝ := Real.cos (Real.pi / n)
  have hspec_mode : ∀ j : Fin m,
      (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) ^ 2 ≤
        (2 - 2 * c) * (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) + 4 * c := by
    intro j
    have hlo : -c ≤ Real.cos (2 * Real.pi * (j.val : ℝ) / n) := by
      simpa only [c, hmn] using oddCycle_cos_ge_neg_cos_pi_div r hr j
    have hhi : Real.cos (2 * Real.pi * (j.val : ℝ) / n) ≤ 1 := Real.cos_le_one _
    nlinarith
  have hsum_norm :
      (∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) ^ 2 * Complex.normSq (vhat j)) ≤
      (2 - 2 * c) * (∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) * Complex.normSq (vhat j)) +
      (4 * c) * (∑ j : Fin m, Complex.normSq (vhat j)) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun j _ => ?_
    have hns : 0 ≤ Complex.normSq (vhat j) := Complex.normSq_nonneg _
    have hm_le := mul_le_mul_of_nonneg_right (hspec_mode j) hns
    linarith
  -- Relate the 3 spectral sums to spatial sums via `hparseval` + `hAvhat`:
  have hP_Av2 : (∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) ^ 2 * Complex.normSq (vhat j)) =
      n * ∑ x : Fin m, Av x ^ 2 := by
    have hC := hparseval Av Av
    have hlhs : (∑ j : Fin m, Avhat j * star (Avhat j)) =
        ((∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) ^ 2 * Complex.normSq (vhat j) : ℝ) : ℂ) := by
      rw [Complex.ofReal_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      set lam : ℝ := 2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)
      rw [hAvhat j, Complex.star_def, map_mul, Complex.conj_ofReal]
      have hmul : (vhat j) * (starRingEnd ℂ) (vhat j) = (Complex.normSq (vhat j) : ℂ) :=
        Complex.mul_conj (vhat j)
      calc ((lam : ℂ) * vhat j) * ((lam : ℂ) * (starRingEnd ℂ) (vhat j))
          = (lam : ℂ) ^ 2 * (vhat j * (starRingEnd ℂ) (vhat j)) := by ring
        _ = ((lam ^ 2 * Complex.normSq (vhat j) : ℝ) : ℂ) := by rw [hmul]; push_cast; ring
    have hrhs : (m : ℂ) * ∑ x : Fin m, ((Av x * Av x : ℝ) : ℂ) =
        ((n * ∑ x : Fin m, Av x ^ 2 : ℝ) : ℂ) := by
      simp only [n, sq, Complex.ofReal_mul, Complex.ofReal_sum, Complex.ofReal_natCast]
    change (∑ j : Fin m, Avhat j * star (Avhat j)) = _ at hC
    rw [hlhs, hrhs] at hC
    exact Complex.ofReal_injective hC
  have hP_vAv : (∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) * Complex.normSq (vhat j)) =
      n * ∑ x : Fin m, Av x * v x := by
    have hC := hparseval Av v
    have hlhs : (∑ j : Fin m, Avhat j * star (vhat j)) =
        ((∑ j : Fin m, (2 * Real.cos (2 * Real.pi * (j.val : ℝ) / n)) * Complex.normSq (vhat j) : ℝ) : ℂ) := by
      rw [Complex.ofReal_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [hAvhat j, mul_assoc, Complex.star_def, Complex.mul_conj, ← Complex.ofReal_mul]
    have hrhs : (m : ℂ) * ∑ x : Fin m, ((Av x * v x : ℝ) : ℂ) =
        ((n * ∑ x : Fin m, Av x * v x : ℝ) : ℂ) := by
      simp only [n, Complex.ofReal_mul, Complex.ofReal_sum, Complex.ofReal_natCast]
    change (∑ j : Fin m, Avhat j * star (vhat j)) = _ at hC
    rw [hlhs, hrhs] at hC
    exact Complex.ofReal_injective hC
  have hP_v2 : (∑ j : Fin m, Complex.normSq (vhat j)) = n * ∑ x : Fin m, v x ^ 2 := by
    have hC := hparseval v v
    have hlhs : (∑ j : Fin m, vhat j * star (vhat j)) =
        ((∑ j : Fin m, Complex.normSq (vhat j) : ℝ) : ℂ) := by
      rw [Complex.ofReal_sum]
      refine Finset.sum_congr rfl fun j _ => by rw [Complex.star_def, Complex.mul_conj]
    have hrhs : (m : ℂ) * ∑ x : Fin m, ((v x * v x : ℝ) : ℂ) =
        ((n * ∑ x : Fin m, v x ^ 2 : ℝ) : ℂ) := by
      simp only [n, sq, Complex.ofReal_mul, Complex.ofReal_sum, Complex.ofReal_natCast]
    change (∑ j : Fin m, vhat j * star (vhat j)) = _ at hC
    rw [hlhs, hrhs] at hC
    exact Complex.ofReal_injective hC
  rw [hP_Av2, hP_vAv, hP_v2] at hsum_norm
  have hAv_v0 : (∑ x : Fin m, Av x * v x) = 0 := by
    calc ∑ x : Fin m, Av x * v x = ∑ x : Fin m, v x * Av x :=
          Finset.sum_congr rfl fun x _ => mul_comm _ _
      _ = 0 := hsum_vAv
  rw [hAv_v0, hsum_v2, mul_zero, mul_zero, zero_add] at hsum_norm
  have hcancel : (∑ x : Fin m, Av x ^ 2) ≤ (4 * c) * (S.card : ℝ) := by
    nlinarith [hn_pos]
  simpa only [hAv_eq, c, hmn] using hcancel

/-- **Closed-Form Odd-Cycle Non-PSD Bound (`thm_D2_odd_cycle_closed_form`):**
For EVERY odd cycle `C_n` (`n = 2r + 1 ≥ 5`, i.e. `r ≥ 2`) and EVERY independent set `S`:
1. `(S.card : ℝ) ≤ n / (4 - 2 cos(π/n))` (zero-SDP closed-form bound!), AND
2. `n / (4 - 2 cos(π/n)) < n cos(π/n) / (1 + cos(π/n)) = ϑ(C_n)` (strictly beats Lovász `ϑ(C_n)`
   for EVERY odd `n ≥ 5`, e.g. `C_7: 3.18462 < 3.31767`)! -/
theorem thm_D2_odd_cycle_closed_form (r : ℕ) (hr : 2 ≤ r)
    (S : Finset (Fin (2 * r + 1)))
    (hS : (SimpleGraph.cycleGraph (2 * r + 1)).IsIndepSet (S : Set (Fin (2 * r + 1)))) :
    let n : ℝ := (2 * r + 1 : ℝ)
    let c : ℝ := Real.cos (Real.pi / n)
    (S.card : ℝ) ≤ n / (4 - 2 * c) ∧
    n / (4 - 2 * c) < (n * c) / (1 + c) := by
  intro n c
  let m : ℕ := 2 * r + 1
  have hm_ge5 : 5 ≤ m := by omega
  have h2r_ge2 : 2 ≤ 2 * r := by omega
  have hcard_n : (m : ℝ) = n := by simp [m, n]
  have hn_pos : 0 < n := by positivity
  -- Prove 1/2 < c < 1 since 0 < π / n ≤ π / 5 < π / 3:
  have hpi_n_pos : 0 < Real.pi / n := div_pos Real.pi_pos hn_pos
  have hpi_n_lt_pi3 : Real.pi / n < Real.pi / 3 := by
    apply div_lt_div_of_pos_left Real.pi_pos (by norm_num)
    have h5m : (5 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm_ge5
    linarith
  have hc_gt_half : (1 / 2 : ℝ) < c := by
    have hlt := Real.strictAntiOn_cos
      ⟨hpi_n_pos.le, hpi_n_lt_pi3.le.trans (by linarith [Real.pi_pos])⟩
      ⟨by positivity, by linarith [Real.pi_pos]⟩ hpi_n_lt_pi3
    rw [Real.cos_pi_div_three] at hlt
    exact hlt
  have hc_lt_one : c < 1 := by
    have hlt := Real.strictAntiOn_cos
      ⟨le_refl 0, Real.pi_pos.le⟩
      ⟨hpi_n_pos.le, hpi_n_lt_pi3.le.trans (by linarith [Real.pi_pos])⟩ hpi_n_pos
    rw [Real.cos_zero] at hlt
    exact hlt
  have hden1 : 0 < 4 - 2 * c := by linarith
  have hden2 : 0 < 1 + c := by linarith
  -- Part 1: Apply `thm_D2_NONPSD_QV_general` at k = 2, lamMin = -2c, m = 1!
  have hReg : ∀ x : Fin m, (Finset.univ.filter ((SimpleGraph.cycleGraph m).Adj x)).card = 2 := by
    intro x
    have hfilt : Finset.univ.filter ((SimpleGraph.cycleGraph m).Adj x) = {x + 1, x - 1} := by
      ext y
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert,
        Finset.mem_singleton]
      exact cycleGraph_adj_iff_succ h2r_ge2 x y
    rw [hfilt, Finset.card_pair (fin_add_one_ne_sub_one_succ h2r_ge2 x)]
  have hSpec : (∑ x : Fin m, ((S.filter ((SimpleGraph.cycleGraph m).Adj x)).card : ℝ) ^ 2) ≤
      (-(2 : ℕ) * (-2 * c)) * (S.card : ℝ) := by
    have h := oddCycle_indepSet_deg_sq_le r hr S hS
    have hrew : (-(2 : ℕ) * (-2 * c) : ℝ) = 4 * c := by push_cast; ring
    rw [hrew]; exact h
  have hqv := thm_D2_NONPSD_QV_general (SimpleGraph.cycleGraph m) 2 hReg (-2 * c) S hS hSpec 1
  simp only [Int.cast_one, Nat.cast_ofNat, Fintype.card_fin] at hqv
  rw [hcard_n] at hqv
  constructor
  · rw [le_div_iff₀ hden1]
    linarith
  · rw [div_lt_div_iff₀ hden1 hden2]
    have hfact : n * c * (4 - 2 * c) - n * (1 + c) = n * (2 * c - 1) * (1 - c) := by ring
    have h2c : 0 < 2 * c - 1 := by linarith
    have h1c : 0 < 1 - c := by linarith
    have hpos : 0 < n * (2 * c - 1) * (1 - c) := by positivity
    linarith

/-! ### 4.3 Exact PSD Complementary Slackness (`Thm D1-3PT-DUAL` Core Kernel) -/

/-- **PSD Nullspace Lemma (`thm_D1_3PT_DUAL_psd_nullspace`):**
For ANY symmetric real PSD matrix `Z : V → V → ℝ`, if `vᵀ Z v = 0`, then `Z v = 0`!
(3-line proof: `0 ≤ (v + t u)ᵀ Z (v + t u) = 2 t (uᵀ Z v) + t² (uᵀ Z u)` for all `t ∈ ℝ`!) -/
theorem thm_D1_3PT_DUAL_psd_nullspace {V : Type*} [Fintype V]
    {Z : V → V → ℝ} (hSym : ∀ x y, Z x y = Z y x)
    (hPSD : ∀ u : V → ℝ, 0 ≤ ∑ x : V, ∑ y : V, u x * Z x y * u y)
    {v : V → ℝ} (hv0 : (∑ x : V, ∑ y : V, v x * Z x y * v y) = 0) :
    ∀ x : V, (∑ y : V, Z x y * v y) = 0 := by
  -- For ANY vector `u : V → ℝ`, `∑ x, ∑ y, u x * Z x y * v y = 0`:
  have horth : ∀ u : V → ℝ, (∑ x : V, ∑ y : V, u x * Z x y * v y) = 0 := by
    intro u
    set b : ℝ := ∑ x : V, ∑ y : V, u x * Z x y * v y
    set a : ℝ := ∑ x : V, ∑ y : V, u x * Z x y * u y
    have hquad : ∀ t : ℝ, 0 ≤ 2 * t * b + t ^ 2 * a := by
      intro t
      have h := hPSD (fun x => v x + t * u x)
      have hswap : (∑ x : V, ∑ y : V, v x * Z x y * u y) = b := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun x _ => by
          rw [hSym]; ring
      have hexp : (∑ x : V, ∑ y : V, (v x + t * u x) * Z x y * (v y + t * u y)) =
          (∑ x : V, ∑ y : V, v x * Z x y * v y) +
          t * (∑ x : V, ∑ y : V, v x * Z x y * u y) +
          t * (∑ x : V, ∑ y : V, u x * Z x y * v y) +
          t ^ 2 * (∑ x : V, ∑ y : V, u x * Z x y * u y) := by
        have hpt : ∀ x y : V, (v x + t * u x) * Z x y * (v y + t * u y) =
            v x * Z x y * v y + t * (v x * Z x y * u y) + t * (u x * Z x y * v y) +
            t ^ 2 * (u x * Z x y * u y) := fun x y => by ring
        simp_rw [hpt, Finset.sum_add_distrib, ← Finset.mul_sum]
      rw [hexp, hv0, hswap] at h
      change 0 ≤ 0 + t * b + t * b + t ^ 2 * a at h
      linarith
    have ha_nonneg : 0 ≤ a := hPSD u
    by_contra hb
    -- Evaluate at `t = -b / (a + 1)` so `2 t b + t² a = -b² (a + 2) / (a + 1)² < 0`!
    have hden : 0 < a + 1 := by linarith
    have hval := hquad (-b / (a + 1))
    have hident : 2 * (-b / (a + 1)) * b + (-b / (a + 1)) ^ 2 * a =
        -(b ^ 2 * (a + 2) / (a + 1) ^ 2) := by
      field_simp [hden.ne']; ring
    rw [hident] at hval
    have hpos : 0 < b ^ 2 * (a + 2) / (a + 1) ^ 2 := by
      have hb2 : 0 < b ^ 2 := sq_pos_of_ne_zero hb
      have ha2 : 0 < a + 2 := by linarith
      positivity
    linarith
  intro x₀
  classical
  let e : V → ℝ := fun x => if x = x₀ then 1 else 0
  have he := horth e
  have hsimp : (∑ x : V, ∑ y : V, e x * Z x y * v y) = ∑ y : V, Z x₀ y * v y := by
    have h1 : ∀ x : V, (∑ y : V, e x * Z x y * v y) = if x = x₀ then ∑ y : V, Z x y * v y else 0 := by
      intro x
      by_cases hx : x = x₀
      · simp [e, hx]
      · simp [e, hx]
    simp_rw [h1]
    simp
  rw [hsimp] at he
  exact he

/-- **PSD Complementary Slackness (`thm_D1_3PT_DUAL_comp_slackness`):**
If `Z ⪰ 0` is symmetric PSD and `W = ∑_k c_k w_k w_kᵀ` (`c_k > 0`) satisfies `⟨W, Z⟩ = 0`, then
`W Z = 0` identically! (This is the exact complementary-slackness kernel of `Thm D1-3PT-DUAL`
forcing `M̂^{(0)}(a, b) = 0` on `a, b, a - b ∈ B_d \ {0}` whenever a 3-point PSD matrix hits `ϑ^d`.) -/
theorem thm_D1_3PT_DUAL_comp_slackness {V ι : Type*} [Fintype V] [Fintype ι]
    {Z : V → V → ℝ} (hSym : ∀ x y, Z x y = Z y x)
    (hPSD : ∀ u : V → ℝ, 0 ≤ ∑ x : V, ∑ y : V, u x * Z x y * u y)
    (c : ι → ℝ) (hc : ∀ k, 0 < c k) (w : ι → V → ℝ)
    (hTrace0 : (∑ k : ι, c k * (∑ x : V, ∑ y : V, w k x * Z x y * w k y)) = 0) :
    ∀ x z : V, (∑ y : V, (∑ k : ι, c k * w k x * w k y) * Z y z) = 0 := by
  have hall0 : ∀ k : ι, (∑ x : V, ∑ y : V, w k x * Z x y * w k y) = 0 := by
    intro k
    have hnonneg : ∀ j ∈ (Finset.univ : Finset ι),
        0 ≤ c j * (∑ x : V, ∑ y : V, w j x * Z x y * w j y) := fun j _ =>
      mul_nonneg (hc j).le (hPSD (w j))
    have hkj : c k * (∑ x : V, ∑ y : V, w k x * Z x y * w k y) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg hnonneg).mp hTrace0 k (Finset.mem_univ k)
    exact (mul_eq_zero.mp hkj).resolve_left (hc k).ne'
  have hZw0 : ∀ k : ι, ∀ z : V, (∑ y : V, Z z y * w k y) = 0 := fun k z =>
    thm_D1_3PT_DUAL_psd_nullspace hSym hPSD (hall0 k) z
  intro x z
  calc ∑ y : V, (∑ k : ι, c k * w k x * w k y) * Z y z
      = ∑ y : V, ∑ k : ι, (c k * w k x) * (Z z y * w k y) := by
        refine Finset.sum_congr rfl fun y _ => ?_
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun k _ => by rw [hSym y z]; ring
    _ = ∑ k : ι, (c k * w k x) * (∑ y : V, Z z y * w k y) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => (Finset.mul_sum _ _ _).symm
    _ = 0 := by simp [hZw0]

/-!
================================================================================
## Section 5: Wedge B Cycle 2 Theorems — Sheared-Box `C_5`-Synergy Collapse,
    Unique `W_{(1,2,3,-1)}({0,3})` Dihedral Profile, and `W_L ⊠ W_L` Supermultiplicativity
================================================================================
-/

/-! ### 5.1 Universal Clique-Cover Bound `α(C_5 ⊠ G) ≤ 2 · χ̄(G)` -/

private lemma c5_indepSet_card_le_two (T : Finset (ZMod 5))
    (hT : (SimpleGraph.cycleGraph 5).IsIndepSet (T : Set (ZMod 5))) : T.card ≤ 2 := by
  by_contra hgt
  push Not at hgt
  -- Double-count `∑ i : ZMod 5, (1_{i ∈ T} + 1_{i+1 ∈ T}) = 2 * |T| ≥ 6 > 5`:
  let f : ZMod 5 → ℕ := fun i => (if i ∈ T then 1 else 0) + (if i + 1 ∈ T then 1 else 0)
  have hsum : (∑ i : ZMod 5, f i) = 2 * T.card := by
    simp only [f, Finset.sum_add_distrib]
    have h1 : (∑ i : ZMod 5, if i ∈ T then (1 : ℕ) else 0) = T.card := by simp
    have h2 : (∑ i : ZMod 5, if i + 1 ∈ T then (1 : ℕ) else 0) = T.card := by
      have heq := Equiv.sum_comp (Equiv.addRight (1 : ZMod 5)) (fun y : ZMod 5 => if y ∈ T then (1 : ℕ) else 0)
      exact heq.trans h1
    rw [h1, h2]; omega
  have hlt : (∑ _i : ZMod 5, (1 : ℕ)) < ∑ i : ZMod 5, f i := by
    have h5 : (∑ _i : ZMod 5, (1 : ℕ)) = 5 := by simp
    omega
  obtain ⟨i, _, hi⟩ := Finset.exists_lt_of_sum_lt hlt
  have hi1 : i ∈ T := by
    by_contra hni; simp only [f, hni, ↓reduceIte, zero_add] at hi; split_ifs at hi <;> omega
  have hi2 : i + 1 ∈ T := by
    by_contra hni; simp only [f, hi1, hni, ↓reduceIte, add_zero] at hi; omega
  have hadj : (SimpleGraph.cycleGraph 5).Adj i (i + (1 : ZMod 5)) := by
    fin_cases i <;> decide
  exact hT hi1 hi2 hadj.ne hadj

/-- **Universal `C_5`-Clique-Cover Bound (`thm_B2_c5_strongProd_le_two_mul_cliqueCover`):**
For ANY finite graph `G` covered by `|ι|` cliques `K : ι → Finset V`, EVERY independent set `S`
in `C_5 ⊠ G` satisfies `|S| ≤ 2 · |ι|` (hence `α(C_5 ⊠ G) ≤ 2 · χ̄(G)`). -/
theorem thm_B2_c5_strongProd_le_two_mul_cliqueCover {V ι : Type*} [Fintype V] [Fintype ι]
    [DecidableEq V] (G : SimpleGraph V)
    (K : ι → Finset V) (hClique : ∀ i : ι, G.IsClique (K i : Set V))
    (hCover : ∀ v : V, ∃ i : ι, v ∈ K i)
    (S : Finset (ZMod 5 × V))
    (hS : ((SimpleGraph.cycleGraph 5) ⊠ G).IsIndepSet (S : Set (ZMod 5 × V))) :
    S.card ≤ 2 * Fintype.card ι := by
  have hsub : S ⊆ Finset.univ.biUnion (fun i : ι => S.filter (fun p => p.2 ∈ K i)) := by
    intro p hp
    obtain ⟨i, hi⟩ := hCover p.2
    exact Finset.mem_biUnion.mpr ⟨i, Finset.mem_univ i, Finset.mem_filter.mpr ⟨hp, hi⟩⟩
  have hle_sum : S.card ≤ ∑ i : ι, (S.filter (fun p => p.2 ∈ K i)).card :=
    (Finset.card_le_card hsub).trans Finset.card_biUnion_le
  have heach : ∀ i : ι, (S.filter (fun p => p.2 ∈ K i)).card ≤ 2 := by
    intro i
    let Si := S.filter (fun p => p.2 ∈ K i)
    -- `Prod.fst` is injective on `Si` and maps `Si` into an independent set of `C_5`:
    have hinj : Set.InjOn Prod.fst (Si : Set (ZMod 5 × V)) := by
      intro p hp q hq hfst
      rcases Finset.mem_filter.mp hp with ⟨hpS, hpK⟩
      rcases Finset.mem_filter.mp hq with ⟨hqS, hqK⟩
      by_contra hne
      have h2ne : p.2 ≠ q.2 := fun h2 => hne (Prod.ext hfst h2)
      have hadjG : G.Adj p.2 q.2 := hClique i hpK hqK h2ne
      have hadjP : ((SimpleGraph.cycleGraph 5) ⊠ G).Adj p q := by
        rw [strongProd_adj]
        exact ⟨hne, Or.inl hfst, Or.inr hadjG⟩
      exact hS hpS hqS hne hadjP
    have hindC5 : (SimpleGraph.cycleGraph 5).IsIndepSet ((Si.image Prod.fst : Finset (ZMod 5)) : Set (ZMod 5)) := by
      intro a ha b hb hab hadj5
      rcases Finset.mem_image.mp ha with ⟨p, hpSi, rfl⟩
      rcases Finset.mem_image.mp hb with ⟨q, hqSi, rfl⟩
      rcases Finset.mem_filter.mp hpSi with ⟨hpS, hpK⟩
      rcases Finset.mem_filter.mp hqSi with ⟨hqS, hqK⟩
      have hpq : p ≠ q := fun h => hab (congrArg Prod.fst h)
      have hadjP : ((SimpleGraph.cycleGraph 5) ⊠ G).Adj p q := by
        rw [strongProd_adj]
        by_cases h2 : p.2 = q.2
        · exact ⟨hpq, Or.inr hadj5, Or.inl h2⟩
        · exact ⟨hpq, Or.inr hadj5, Or.inr (hClique i hpK hqK h2)⟩
      exact hS hpS hqS hpq hadjP
    have hcard_eq : Si.card = (Si.image Prod.fst).card := (Finset.card_image_of_injOn hinj).symm
    rw [hcard_eq]
    exact c5_indepSet_card_le_two (Si.image Prod.fst) hindC5
  calc S.card ≤ ∑ i : ι, (S.filter (fun p => p.2 ∈ K i)).card := hle_sum
    _ ≤ ∑ _i : ι, 2 := Finset.sum_le_sum fun i _ => heach i
    _ = 2 * Fintype.card ι := by simp [mul_comm]

/-! ### 5.2 Exact Sheared-Box Clique Covers: `W_L` (`χ̄ ≤ 35`, `C_5 ⊠ W_L ≤ 70`) & `W_5555` (`χ̄ ≤ 110`, `C_5 ⊠ W_5555 ≤ 220 < 247`) -/

/-- Shorthand for the `d`-fold strong power `C_7^{\boxtimes d}` on `Fin d → Fin 7`. -/
abbrev c7PowPi (d : ℕ) : SimpleGraph (Fin d → Fin 7) := strongPowPi (SimpleGraph.cycleGraph 7) d

private lemma c7_box_isClique {d : ℕ} (a : Fin d → Fin 7) :
    (c7PowPi d).IsClique {x : Fin d → Fin 7 | ∀ i, x i = a i ∨ x i = a i + 1} := by
  intro x hx y hy hne
  rw [strongPowPi_adj]
  refine ⟨hne, fun i => ?_⟩
  rcases hx i with hxi | hxi <;> rcases hy i with hyi | hyi
  · left; rw [hxi, hyi]
  · right; rw [hxi, hyi, SimpleGraph.cycleGraph_adj]; right; abel
  · right; rw [hxi, hyi, SimpleGraph.cycleGraph_adj]; left; abel
  · left; rw [hxi, hyi]

/-- Decidable membership in the `d = 3` sheared circulant waveguide `W_L = circ(1,3,6)` (`125` vertices). -/
def inWL3 (a b c : Fin 7) : Bool :=
  ((a.val + 3 * b.val + 6 * c.val) % 7 < 5) &&
  ((6 * a.val + b.val + 3 * c.val) % 7 < 5) &&
  ((3 * a.val + 6 * b.val + c.val) % 7 < 5)

/-- The vertex subset & induced graph on `W_L ⊆ C_7^3`. -/
abbrev WL3Set : Set (Fin 3 → Fin 7) := {x | inWL3 (x 0) (x 1) (x 2) = true}
abbrev WL3Vert := WL3Set
abbrev WL3Graph : SimpleGraph WL3Vert := (c7PowPi 3).induce WL3Set

private def wlAnchors35 : List (Fin 7 × Fin 7 × Fin 7) :=
  [(0, 6, 0), (6, 0, 2), (0, 1, 0), (0, 2, 2), (6, 1, 4), (6, 2, 6), (0, 3, 4),
   (6, 4, 1), (6, 5, 5), (6, 5, 3), (1, 6, 3), (1, 0, 5), (1, 2, 0), (1, 4, 1),
   (1, 4, 6), (2, 6, 1), (2, 0, 3), (2, 2, 5), (2, 4, 4), (2, 5, 6), (3, 0, 6),
   (3, 1, 1), (3, 3, 0), (2, 2, 2), (3, 4, 2), (3, 6, 4), (4, 6, 2), (4, 1, 3),
   (4, 2, 5), (4, 4, 5), (4, 5, 0), (5, 1, 0), (5, 2, 1), (5, 3, 3), (5, 6, 5)]

private theorem wlAnchors35_len : wlAnchors35.length = 35 := by decide

private theorem wlAnchors35_covers :
    ∀ a b c : Fin 7, inWL3 a b c = true →
      wlAnchors35.any (fun p =>
        (a == p.1 || a == p.1 + 1) &&
        (b == p.2.1 || b == p.2.1 + 1) &&
        (c == p.2.2 || c == p.2.2 + 1)) = true := by
  decide

/-- **Exact `W_L` Clique-Cover & `C_5 ⊠ W_L` Upper Bound (`thm_B2_WL_cliqueCover_35_and_c5_le_70`):**
`W_L = circ(1,3,6)` (`125`v) is covered by `35` `2^3`-box cliques (`χ̄(W_L) ≤ 35`), and consequently
EVERY independent set `S` in `C_5 ⊠ W_L` satisfies `|S| ≤ 70` (zero-float pure-kernel proof!). -/
theorem thm_B2_WL_cliqueCover_35_and_c5_le_70 :
    (∃ K : Fin 35 → Finset WL3Vert,
      (∀ i, WL3Graph.IsClique (K i : Set WL3Vert)) ∧ (∀ v, ∃ i, v ∈ K i)) ∧
    (∀ S : Finset (ZMod 5 × WL3Vert),
      ((SimpleGraph.cycleGraph 5) ⊠ WL3Graph).IsIndepSet (S : Set (ZMod 5 × WL3Vert)) →
      S.card ≤ 70) := by
  classical
  let anc (i : Fin 35) : Fin 3 → Fin 7 :=
    let p := wlAnchors35.get ⟨i.val, by rw [wlAnchors35_len]; exact i.isLt⟩
    ![p.1, p.2.1, p.2.2]
  let K : Fin 35 → Finset WL3Vert := fun i =>
    Finset.univ.filter fun v : WL3Vert => ∀ j : Fin 3, v.1 j = anc i j ∨ v.1 j = anc i j + 1
  have hClique : ∀ i : Fin 35, WL3Graph.IsClique (K i : Set WL3Vert) := by
    intro i u hu v hv huv
    have hu' : ∀ j : Fin 3, u.1 j = anc i j ∨ u.1 j = anc i j + 1 := (Finset.mem_filter.mp hu).2
    have hv' : ∀ j : Fin 3, v.1 j = anc i j ∨ v.1 j = anc i j + 1 := (Finset.mem_filter.mp hv).2
    exact c7_box_isClique (anc i) hu' hv' (fun h => huv (Subtype.ext h))
  have hCover : ∀ v : WL3Vert, ∃ i : Fin 35, v ∈ K i := by
    intro v
    have hcov := wlAnchors35_covers (v.1 0) (v.1 1) (v.1 2) v.2
    rw [List.any_eq_true] at hcov
    rcases hcov with ⟨p, hp_mem, hp_ok⟩
    rcases List.mem_iff_get.mp hp_mem with ⟨idx, rfl⟩
    let i : Fin 35 := ⟨idx.val, by rw [← wlAnchors35_len]; exact idx.isLt⟩
    refine ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ v, ?_⟩⟩
    have hget : wlAnchors35.get ⟨i.val, by rw [wlAnchors35_len]; exact i.isLt⟩ = wlAnchors35.get idx := rfl
    simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hp_ok
    intro j
    fin_cases j
    · simpa [anc, hget] using hp_ok.1.1
    · simpa [anc, hget] using hp_ok.1.2
    · simpa [anc, hget] using hp_ok.2
  refine ⟨⟨K, hClique, hCover⟩, fun S hS => ?_⟩
  have h := thm_B2_c5_strongProd_le_two_mul_cliqueCover WL3Graph K hClique hCover S hS
  simpa using h

/-- Decidable membership in the `d = 4` full-rank sheared waveguide `W_5555` (`625` vertices). -/
def inW5555 (a b c d : Fin 7) : Bool :=
  let r0 := (3 * b.val + c.val + d.val) % 7
  let r1 := (a.val + c.val + 4 * d.val) % 7
  let r2 := (a.val + 6 * b.val + 3 * c.val) % 7
  let r3 := (3 * a.val + 6 * b.val + 6 * c.val + d.val) % 7
  (r0 != 1 && r0 != 2) &&
  (r1 != 2 && r1 != 3) &&
  (r2 != 3 && r2 != 4) &&
  (r3 != 4 && r3 != 5)

/-- The vertex subset & induced graph on `W_5555 ⊆ C_7^4`. -/
abbrev W5555Set : Set (Fin 4 → Fin 7) := {x | inW5555 (x 0) (x 1) (x 2) (x 3) = true}
abbrev W5555Vert := W5555Set
abbrev W5555Graph : SimpleGraph W5555Vert := (c7PowPi 4).induce W5555Set

private def w5555Anchors110 : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  [(0, 6, 6, 0), (6, 0, 0, 2), (0, 0, 2, 1), (6, 6, 2, 3), (6, 0, 2, 5), (0, 6, 1, 5),
   (6, 6, 2, 5), (0, 0, 4, 6), (0, 0, 4, 4), (0, 6, 4, 4), (0, 1, 0, 0), (0, 1, 2, 3),
   (6, 1, 5, 1), (6, 1, 0, 5), (0, 2, 0, 3), (6, 2, 3, 1), (0, 2, 5, 6), (6, 3, 1, 0),
   (0, 3, 3, 6), (0, 2, 5, 4), (6, 3, 4, 3), (0, 3, 5, 2), (0, 4, 1, 5), (6, 4, 2, 2),
   (0, 4, 3, 1), (6, 5, 6, 4), (6, 5, 1, 0), (6, 4, 6, 6), (0, 5, 6, 2), (6, 6, 4, 1),
   (6, 5, 4, 6), (1, 0, 6, 3), (1, 6, 6, 5), (1, 6, 4, 2), (1, 1, 2, 6), (1, 1, 4, 2),
   (1, 2, 0, 5), (1, 2, 2, 1), (1, 3, 0, 0), (1, 4, 1, 3), (1, 4, 3, 4), (1, 4, 5, 0),
   (1, 5, 3, 6), (1, 5, 1, 1), (1, 6, 1, 3), (2, 0, 1, 1), (2, 0, 3, 0), (2, 6, 5, 0),
   (2, 1, 6, 1), (2, 1, 4, 5), (2, 2, 0, 3), (2, 2, 2, 4), (2, 2, 4, 0), (2, 3, 2, 6),
   (2, 3, 5, 2), (2, 2, 5, 5), (2, 4, 0, 5), (2, 4, 3, 1), (2, 4, 5, 5), (2, 6, 3, 4),
   (2, 5, 2, 6), (2, 6, 3, 2), (3, 6, 0, 6), (3, 0, 3, 0), (3, 0, 5, 3), (3, 0, 5, 5),
   (3, 1, 1, 6), (3, 1, 3, 2), (3, 2, 6, 6), (3, 2, 1, 2), (3, 3, 0, 1), (3, 3, 4, 5),
   (3, 4, 0, 3), (3, 4, 2, 4), (3, 4, 4, 0), (3, 5, 0, 1), (3, 5, 5, 3), (3, 5, 5, 5),
   (4, 0, 0, 2), (4, 6, 0, 4), (4, 6, 0, 6), (4, 0, 3, 5), (4, 6, 5, 1), (4, 1, 1, 4),
   (4, 1, 5, 1), (4, 2, 6, 3), (4, 2, 3, 0), (4, 3, 1, 0), (4, 3, 4, 3), (4, 4, 0, 6),
   (4, 4, 2, 2), (4, 5, 5, 3), (4, 5, 2, 0), (4, 6, 2, 2), (4, 5, 2, 5), (5, 0, 0, 4),
   (5, 0, 2, 0), (5, 0, 5, 6), (5, 0, 5, 4), (5, 1, 0, 0), (5, 1, 3, 3), (5, 2, 1, 2),
   (5, 2, 3, 5), (5, 2, 5, 6), (5, 3, 6, 1), (5, 2, 6, 4), (5, 3, 1, 4), (5, 4, 0, 4),
   (5, 4, 4, 1), (5, 5, 0, 2)]

private theorem w5555Anchors110_len : w5555Anchors110.length = 110 := by decide

private def w5555Hit (a b c d : Fin 7) (p : Fin 7 × Fin 7 × Fin 7 × Fin 7) : Bool :=
  (a == p.1 || a == p.1 + 1) &&
  (b == p.2.1 || b == p.2.1 + 1) &&
  (c == p.2.2.1 || c == p.2.2.1 + 1) &&
  (d == p.2.2.2 || d == p.2.2.2 + 1)

private theorem w5555_cov_0 :
    ∀ b c d : Fin 7, inW5555 0 b c d = true → w5555Anchors110.any (w5555Hit 0 b c d) = true := by decide
private theorem w5555_cov_1 :
    ∀ b c d : Fin 7, inW5555 1 b c d = true → w5555Anchors110.any (w5555Hit 1 b c d) = true := by decide
private theorem w5555_cov_2 :
    ∀ b c d : Fin 7, inW5555 2 b c d = true → w5555Anchors110.any (w5555Hit 2 b c d) = true := by decide
private theorem w5555_cov_3 :
    ∀ b c d : Fin 7, inW5555 3 b c d = true → w5555Anchors110.any (w5555Hit 3 b c d) = true := by decide
private theorem w5555_cov_4 :
    ∀ b c d : Fin 7, inW5555 4 b c d = true → w5555Anchors110.any (w5555Hit 4 b c d) = true := by decide
private theorem w5555_cov_5 :
    ∀ b c d : Fin 7, inW5555 5 b c d = true → w5555Anchors110.any (w5555Hit 5 b c d) = true := by decide
private theorem w5555_cov_6 :
    ∀ b c d : Fin 7, inW5555 6 b c d = true → w5555Anchors110.any (w5555Hit 6 b c d) = true := by decide

private theorem w5555Anchors110_covers :
    ∀ a b c d : Fin 7, inW5555 a b c d = true → w5555Anchors110.any (w5555Hit a b c d) = true := by
  intro a b c d
  fin_cases a
  · exact w5555_cov_0 b c d
  · exact w5555_cov_1 b c d
  · exact w5555_cov_2 b c d
  · exact w5555_cov_3 b c d
  · exact w5555_cov_4 b c d
  · exact w5555_cov_5 b c d
  · exact w5555_cov_6 b c d

/-- **Exact `W_5555` Clique-Cover & `C_5 ⊠ W_5555` Collapse (`thm_B2_W5555_cliqueCover_110_and_c5_le_220`):**
`W_5555` (`625`v) is covered by `110` `2^4`-box cliques (`χ̄(W_5555) ≤ 110`), proving in pure kernel that
EVERY independent set `S` in `C_5 ⊠ W_5555` satisfies `|S| ≤ 220 < 247` (closing the `C_5 ⊠ W_5555`
route to `Wave 27` completely without floating-point SDP/LP bounds!). -/
theorem thm_B2_W5555_cliqueCover_110_and_c5_le_220 :
    (∃ K : Fin 110 → Finset W5555Vert,
      (∀ i, W5555Graph.IsClique (K i : Set W5555Vert)) ∧ (∀ v, ∃ i, v ∈ K i)) ∧
    (∀ S : Finset (ZMod 5 × W5555Vert),
      ((SimpleGraph.cycleGraph 5) ⊠ W5555Graph).IsIndepSet (S : Set (ZMod 5 × W5555Vert)) →
      S.card ≤ 220) := by
  classical
  let anc (i : Fin 110) : Fin 4 → Fin 7 :=
    let p := w5555Anchors110.get ⟨i.val, by rw [w5555Anchors110_len]; exact i.isLt⟩
    ![p.1, p.2.1, p.2.2.1, p.2.2.2]
  let K : Fin 110 → Finset W5555Vert := fun i =>
    Finset.univ.filter fun v : W5555Vert => ∀ j : Fin 4, v.1 j = anc i j ∨ v.1 j = anc i j + 1
  have hClique : ∀ i : Fin 110, W5555Graph.IsClique (K i : Set W5555Vert) := by
    intro i u hu v hv huv
    have hu' : ∀ j : Fin 4, u.1 j = anc i j ∨ u.1 j = anc i j + 1 := (Finset.mem_filter.mp hu).2
    have hv' : ∀ j : Fin 4, v.1 j = anc i j ∨ v.1 j = anc i j + 1 := (Finset.mem_filter.mp hv).2
    exact c7_box_isClique (anc i) hu' hv' (fun h => huv (Subtype.ext h))
  have hCover : ∀ v : W5555Vert, ∃ i : Fin 110, v ∈ K i := by
    intro v
    have hcov := w5555Anchors110_covers (v.1 0) (v.1 1) (v.1 2) (v.1 3) v.2
    rw [List.any_eq_true] at hcov
    rcases hcov with ⟨p, hp_mem, hp_ok⟩
    rcases List.mem_iff_get.mp hp_mem with ⟨idx, rfl⟩
    let i : Fin 110 := ⟨idx.val, by rw [← w5555Anchors110_len]; exact idx.isLt⟩
    refine ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ v, ?_⟩⟩
    have hget : w5555Anchors110.get ⟨i.val, by rw [w5555Anchors110_len]; exact i.isLt⟩ =
        w5555Anchors110.get idx := rfl
    simp only [w5555Hit, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hp_ok
    intro j
    fin_cases j
    · simpa [anc, hget] using hp_ok.1.1.1
    · simpa [anc, hget] using hp_ok.1.1.2
    · simpa [anc, hget] using hp_ok.1.2
    · simpa [anc, hget] using hp_ok.2
  refine ⟨⟨K, hClique, hCover⟩, fun S hS => ?_⟩
  have h := thm_B2_c5_strongProd_le_two_mul_cliqueCover W5555Graph K hClique hCover S hS
  simpa using h

/-! ### 5.3 Unique Dihedral Slice Profile for `W_{(1,2,3,-1)}({0,3})` at `M = 108` -/

/-- **Unique Dihedral Profile Lemma (`thm_B2_W123m1_M108_unique_profile`):**
If a 7-tuple `s : Fin 7 → ℕ` satisfies `∑ t, s t = 108` and every adjacent 2-band sum satisfies
`s t + s (t + 1) ≤ 31`, then `s` is a cyclic shift of `(16, 15, 16, 15, 16, 15, 15)`. -/
theorem thm_B2_W123m1_M108_unique_profile (s : Fin 7 → ℕ)
    (hsum : (∑ t : Fin 7, s t) = 108)
    (hband : ∀ t : Fin 7, s t + s (t + 1) ≤ 31) :
    ∃ k : Fin 7, ∀ t : Fin 7, s (t + k) = ![16, 15, 16, 15, 16, 15, 15] t := by
  have hsum' : s 0 + s 1 + s 2 + s 3 + s 4 + s 5 + s 6 = 108 := by
    rw [Fin.sum_univ_seven] at hsum; exact hsum
  have h01 : s 0 + s 1 ≤ 31 := hband 0
  have h12 : s 1 + s 2 ≤ 31 := hband 1
  have h23 : s 2 + s 3 ≤ 31 := hband 2
  have h34 : s 3 + s 4 ≤ 31 := hband 3
  have h45 : s 4 + s 5 ≤ 31 := hband 4
  have h56 : s 5 + s 6 ≤ 31 := hband 5
  have h60 : s 6 + s 0 ≤ 31 := hband 6
  -- Since ∑(s_t + s_{t+1}) = 2 * 108 = 216 = 7*31 - 1, at least one adjacent pair has sum ≤ 30:
  have hex : s 5 + s 6 ≤ 30 ∨ s 6 + s 0 ≤ 30 ∨ s 0 + s 1 ≤ 30 ∨ s 1 + s 2 ≤ 30 ∨
      s 2 + s 3 ≤ 30 ∨ s 3 + s 4 ≤ 30 ∨ s 4 + s 5 ≤ 30 := by omega
  rcases hex with h | h | h | h | h | h | h
  · refine ⟨0, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨1, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨2, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨3, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨4, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨5, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega
  · refine ⟨6, fun t => ?_⟩; fin_cases t <;> dsimp <;> omega

/-! ### 5.4 Pure-Kernel Supermultiplicativity Certificate `α(W_L ⊠ W_L) ≥ 1,090 > 33² = 1,089` -/

private def c7DistGe2B (a b : Fin 7) : Bool :=
  let d := (a.val + 7 - b.val) % 7
  d != 0 && d != 1 && d != 6

private lemma c7DistGe2B_ne_adj {a b : Fin 7} (h : c7DistGe2B a b = true) :
    a ≠ b ∧ ¬(SimpleGraph.cycleGraph 7).Adj a b := by
  revert h; revert a b; decide

private def wlSq1090B0 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 3 => [(0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 3, 2), (4, 4, 1), (5, 0, 2), (5, 3, 4), (5, 6, 0), (6, 1, 0)]
  | 1, 2 => [(1, 4, 4)]
  | 1, 3 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 3, 3), (3, 4, 5), (3, 6, 0), (4, 1, 6), (4, 6, 5), (5, 3, 6), (6, 2, 2), (6, 4, 2), (6, 5, 4)]
  | 2, 2 => [(6, 1, 0)]
  | 2, 3 => [(0, 5, 6), (4, 1, 4), (4, 4, 1), (4, 5, 3), (5, 6, 0), (6, 0, 5)]
  | 2, 4 => [(0, 6, 1), (1, 0, 6), (1, 3, 2), (1, 4, 4), (4, 2, 1), (5, 0, 2), (5, 3, 4), (6, 1, 0)]
  | 2, 5 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 5, 6), (1, 1, 1), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 0), (2, 6, 2), (2, 6, 4), (3, 0, 0), (3, 3, 3), (3, 4, 5), (4, 1, 4), (4, 4, 1), (4, 6, 5), (5, 4, 6), (5, 6, 0), (6, 0, 5), (6, 2, 2), (6, 4, 1), (6, 5, 3)]
  | 3, 0 => [(0, 2, 4), (0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 3, 0), (2, 1, 3), (2, 2, 5), (2, 5, 0), (3, 0, 0), (3, 2, 1), (3, 6, 5), (4, 1, 4), (4, 2, 6), (4, 4, 0), (5, 2, 2), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 3, 6), (6, 4, 1)]
  | 3, 6 => [(1, 4, 2), (4, 0, 2), (5, 3, 4)]
  | 4, 4 => [(2, 4, 0), (2, 6, 4), (4, 5, 3)]
  | 5, 6 => [(0, 2, 3), (0, 2, 5), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 4, 2), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 1), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 4, 6), (5, 6, 0), (5, 6, 5), (6, 0, 3), (6, 1, 0), (6, 4, 1), (6, 5, 3)]
  | 6, 1 => [(0, 2, 3), (0, 2, 5), (0, 4, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 4, 2), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 4), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 2, 2), (5, 5, 5), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 3, 0), (6, 4, 2)]
  | 6, 3 => [(0, 1, 3), (0, 2, 5), (0, 4, 4), (0, 6, 1), (0, 6, 3), (2, 1, 4), (2, 2, 6), (2, 4, 5), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 3, 3), (3, 6, 0), (4, 1, 6), (4, 3, 6), (5, 5, 5), (6, 3, 0)]
  | _, _ => []

private def wlSq1090B1 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 1 => [(5, 3, 4)]
  | 0, 5 => [(6, 1, 0)]
  | 0, 6 => [(0, 1, 2), (0, 2, 4), (0, 4, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 2, 5), (2, 4, 0), (2, 4, 5), (2, 5, 2), (3, 2, 1), (3, 3, 3), (3, 6, 4), (3, 6, 6), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 3, 6), (4, 5, 2), (5, 2, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 3, 6), (6, 4, 1), (6, 6, 3)]
  | 1, 0 => [(6, 1, 0)]
  | 1, 1 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 4, 2), (1, 5, 6), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 6, 2), (2, 6, 4), (3, 3, 3), (3, 6, 0), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 2, 1), (4, 4, 1), (4, 5, 3), (4, 6, 5), (5, 3, 6), (5, 6, 0), (6, 0, 5), (6, 2, 2), (6, 4, 1), (6, 5, 3), (6, 5, 5)]
  | 2, 0 => [(1, 4, 4), (3, 4, 5)]
  | 3, 0 => [(0, 6, 1), (1, 6, 4), (2, 6, 2), (3, 3, 3), (4, 5, 3), (5, 5, 5), (6, 1, 0)]
  | 3, 2 => [(0, 0, 3), (0, 2, 5), (0, 3, 0), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (2, 2, 5), (2, 3, 0), (2, 5, 0), (2, 5, 2), (2, 6, 4), (3, 0, 0), (3, 0, 2), (3, 3, 3), (3, 4, 5), (4, 2, 1), (4, 2, 6), (4, 6, 5), (5, 0, 2), (5, 3, 4), (5, 4, 6), (6, 2, 2), (6, 5, 4)]
  | 4, 2 => [(0, 5, 6), (4, 1, 4), (4, 5, 3), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 2)]
  | 4, 4 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 5, 1), (0, 5, 6), (1, 0, 1), (1, 0, 6), (1, 3, 2), (1, 4, 4), (2, 1, 3), (2, 2, 0), (2, 2, 5), (2, 5, 2), (3, 0, 1), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 0, 4), (4, 1, 6), (4, 2, 1), (4, 4, 1), (5, 0, 2), (5, 2, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 3)]
  | 6, 4 => [(2, 4, 0), (3, 2, 1), (4, 1, 4), (4, 5, 3), (5, 2, 2), (6, 0, 5), (6, 4, 2)]
  | _, _ => []

private def wlSq1090B2 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 1 => [(1, 4, 4)]
  | 1, 3 => [(0, 4, 4), (0, 6, 1), (1, 6, 4), (2, 6, 2), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 1, 4), (4, 5, 3), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0)]
  | 1, 4 => [(0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 4, 2), (2, 1, 3), (2, 2, 5), (2, 4, 0), (3, 6, 0), (4, 0, 2), (4, 1, 6), (4, 4, 1), (5, 2, 2), (5, 3, 6), (6, 4, 2), (6, 6, 3)]
  | 2, 0 => [(5, 3, 4)]
  | 2, 5 => [(0, 4, 4), (0, 6, 1), (1, 6, 4), (2, 6, 2), (3, 2, 1), (3, 3, 3), (3, 4, 5), (4, 5, 3), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 1, 0)]
  | 2, 6 => [(0, 2, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 4, 2), (2, 1, 3), (2, 2, 6), (2, 4, 0), (3, 6, 0), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 4, 1), (5, 2, 2), (5, 3, 6), (6, 0, 5), (6, 4, 2), (6, 6, 3)]
  | 3, 0 => [(3, 2, 1), (5, 6, 0)]
  | 4, 0 => [(0, 2, 2), (0, 2, 4), (1, 0, 6), (1, 2, 0), (1, 4, 2), (2, 1, 3), (2, 2, 5), (2, 4, 0), (3, 6, 0), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 3, 6), (4, 4, 1), (5, 2, 2), (5, 3, 4), (6, 0, 3), (6, 0, 5), (6, 3, 6), (6, 4, 1), (6, 5, 3)]
  | 4, 5 => [(2, 6, 4), (4, 5, 3)]
  | 5, 0 => [(0, 6, 1), (1, 4, 4), (1, 6, 4), (2, 6, 2), (3, 2, 1), (3, 3, 3), (4, 5, 3), (5, 5, 5), (5, 6, 0), (6, 1, 0)]
  | 5, 2 => [(0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 4, 4), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 2), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 4, 5), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 2, 1), (3, 3, 3), (3, 6, 0), (4, 2, 6), (4, 4, 1), (4, 6, 5), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 4, 6)]
  | 6, 2 => [(0, 5, 6), (4, 1, 4), (4, 5, 3), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 2)]
  | 6, 4 => [(0, 1, 3), (0, 2, 5), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (2, 1, 4), (2, 2, 6), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 3, 3), (3, 4, 5), (3, 6, 0), (4, 2, 6), (4, 4, 1), (4, 6, 5), (5, 0, 2), (5, 3, 4), (5, 4, 6), (5, 6, 0), (6, 5, 4)]
  | _, _ => []

private def wlSq1090B3 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(1, 0, 6), (4, 5, 3), (5, 2, 2), (5, 6, 0), (6, 1, 0)]
  | 0, 1 => [(0, 6, 1), (1, 6, 4), (2, 6, 2), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 5), (5, 3, 4), (5, 5, 5)]
  | 0, 2 => [(0, 1, 3), (0, 2, 5), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 4, 2), (2, 1, 3), (2, 2, 5), (2, 5, 0), (3, 0, 0), (4, 0, 2), (4, 2, 6), (4, 4, 0), (5, 2, 2), (6, 3, 0), (6, 6, 3)]
  | 0, 6 => [(0, 5, 6), (0, 6, 1), (1, 4, 4), (1, 6, 4), (2, 6, 2), (3, 3, 3), (5, 5, 5)]
  | 1, 2 => [(0, 5, 6)]
  | 2, 1 => [(0, 2, 2), (0, 2, 4), (0, 6, 1), (1, 0, 5), (1, 3, 0), (1, 4, 2), (1, 4, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 2, 2), (5, 5, 5), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 5, 3)]
  | 3, 1 => [(0, 5, 6)]
  | 3, 3 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 5), (1, 1, 0), (1, 3, 0), (1, 3, 2), (1, 4, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 5, 2), (3, 0, 1), (3, 0, 6), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 4), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 0), (6, 4, 2)]
  | 4, 5 => [(0, 2, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 4, 2), (1, 4, 4), (2, 1, 3), (2, 2, 6), (2, 4, 0), (2, 6, 2), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 0), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 4, 1), (4, 6, 5), (5, 2, 2), (5, 3, 4), (5, 4, 6), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 4, 2), (6, 5, 4)]
  | 5, 0 => [(0, 5, 6)]
  | 6, 0 => [(0, 2, 3), (1, 1, 1), (1, 4, 2), (2, 2, 5), (2, 4, 0), (3, 6, 0), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 4, 1), (5, 3, 6), (6, 0, 3), (6, 0, 5), (6, 4, 1), (6, 5, 3)]
  | 6, 4 => [(6, 1, 0)]
  | 6, 5 => [(0, 3, 0), (2, 4, 0), (3, 2, 1), (4, 1, 4), (4, 5, 3), (5, 2, 2), (6, 4, 2)]
  | 6, 6 => [(0, 2, 5), (2, 1, 3), (3, 4, 5), (3, 6, 5), (5, 3, 4)]
  | _, _ => []

private def wlSq1090B4 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 2 => [(1, 4, 4), (4, 1, 4), (4, 5, 3), (6, 0, 5), (6, 4, 2)]
  | 0, 4 => [(0, 2, 5), (0, 6, 1), (1, 3, 2), (1, 4, 4), (2, 1, 4), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 4, 5), (4, 6, 5), (5, 3, 4), (6, 5, 4)]
  | 1, 4 => [(0, 0, 3), (0, 3, 0), (0, 5, 6), (1, 0, 6), (1, 1, 1), (2, 2, 6), (2, 4, 0), (4, 1, 4), (4, 2, 1), (4, 2, 6), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 4, 6), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 2)]
  | 1, 6 => [(0, 2, 4), (0, 3, 6), (1, 3, 2), (2, 1, 3), (2, 2, 6), (2, 4, 0), (3, 2, 1), (3, 4, 5), (3, 6, 0), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 4, 1), (5, 3, 4), (6, 0, 3), (6, 0, 5), (6, 4, 1), (6, 5, 3)]
  | 2, 1 => [(1, 1, 0), (3, 2, 1), (5, 3, 4), (5, 6, 0)]
  | 2, 6 => [(0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 4, 4), (1, 6, 4), (3, 3, 3), (4, 5, 3), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 1, 0), (6, 2, 2)]
  | 4, 0 => [(0, 6, 1), (1, 4, 4), (6, 1, 0)]
  | 4, 1 => [(0, 2, 4), (0, 3, 6), (1, 0, 6), (1, 1, 1), (1, 3, 2), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 0), (2, 5, 2), (2, 6, 4), (3, 0, 0), (3, 3, 3), (3, 4, 5), (4, 0, 2), (4, 1, 4), (4, 2, 1), (4, 2, 6), (4, 4, 1), (4, 5, 3), (4, 6, 5), (5, 3, 4), (5, 4, 6), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 2, 2), (6, 4, 1), (6, 5, 4)]
  | 4, 6 => [(2, 6, 4), (4, 5, 3)]
  | 5, 2 => [(0, 5, 6), (0, 6, 1), (1, 4, 4), (6, 1, 0)]
  | 5, 3 => [(0, 2, 4), (0, 3, 6), (1, 0, 6), (1, 1, 1), (1, 4, 2), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 0), (2, 6, 2), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 2, 1), (4, 4, 1), (4, 5, 3), (5, 3, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 2, 2), (6, 4, 1), (6, 5, 3)]
  | 6, 4 => [(0, 5, 6)]
  | 6, 5 => [(0, 1, 3), (1, 0, 6), (1, 1, 1), (2, 2, 6), (3, 6, 0), (4, 1, 6), (4, 4, 1), (5, 0, 2), (5, 3, 6), (5, 6, 0), (6, 0, 5)]
  | _, _ => []

private def wlSq1090B5 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 2 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 2), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 5, 2), (2, 6, 4), (3, 0, 2), (3, 4, 5), (4, 1, 6), (4, 4, 1), (4, 6, 5), (5, 0, 2), (5, 3, 4), (5, 3, 6), (5, 6, 0), (6, 1, 0), (6, 2, 2), (6, 5, 4)]
  | 0, 3 => [(3, 3, 3), (3, 6, 0)]
  | 1, 0 => [(2, 5, 2)]
  | 2, 2 => [(0, 2, 4), (0, 5, 6), (1, 3, 0), (1, 3, 2), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 5, 2), (3, 0, 1), (3, 0, 6), (3, 3, 3), (3, 4, 5), (3, 6, 4), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 5, 5), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 3, 6), (6, 4, 1), (6, 5, 3)]
  | 2, 4 => [(0, 2, 4), (0, 6, 1), (1, 4, 4), (2, 1, 4), (2, 5, 2), (2, 6, 4), (3, 0, 0), (3, 0, 2), (3, 3, 3), (3, 4, 5), (4, 6, 5), (6, 5, 4)]
  | 3, 4 => [(0, 0, 3), (0, 3, 6), (0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 3, 2), (2, 2, 6), (2, 4, 0), (4, 1, 4), (4, 2, 1), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 3, 4), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 1)]
  | 3, 6 => [(0, 3, 6), (1, 3, 2), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 0), (2, 5, 2), (3, 4, 5), (4, 0, 2), (4, 1, 4), (4, 2, 1), (4, 4, 1), (5, 3, 4), (6, 0, 3), (6, 4, 1), (6, 5, 3)]
  | 4, 6 => [(0, 2, 4), (0, 5, 6), (1, 0, 6), (1, 1, 1), (3, 0, 0), (4, 2, 6), (4, 6, 5), (5, 4, 6), (5, 6, 0), (6, 0, 5), (6, 2, 2)]
  | 5, 5 => [(0, 3, 6), (0, 6, 1), (0, 6, 3), (1, 3, 2), (1, 4, 4), (2, 4, 0), (2, 5, 2), (3, 0, 2), (3, 4, 5), (5, 2, 4), (6, 1, 0), (6, 4, 1), (6, 4, 3)]
  | 5, 6 => [(3, 3, 3), (4, 2, 1)]
  | 6, 0 => [(0, 2, 4), (0, 3, 6), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (1, 6, 4), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 5, 2), (3, 0, 2), (3, 4, 5), (3, 6, 5), (4, 1, 4), (4, 1, 6), (4, 4, 1), (4, 5, 3), (5, 3, 4), (5, 3, 6), (5, 5, 6), (5, 6, 1), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 1), (6, 5, 3)]
  | 6, 1 => [(3, 3, 3), (3, 6, 0), (4, 2, 1)]
  | 6, 5 => [(4, 5, 3)]
  | _, _ => []

private def wlSq1090B6 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 3 => [(3, 2, 1), (4, 1, 4), (6, 0, 5)]
  | 0, 5 => [(0, 1, 3), (0, 2, 5), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 3, 2), (1, 4, 4), (2, 1, 4), (2, 5, 0), (2, 5, 2), (2, 6, 4), (3, 0, 1), (3, 1, 6), (3, 2, 1), (3, 3, 3), (3, 4, 5), (4, 0, 4), (4, 4, 1), (5, 0, 2), (5, 2, 2), (5, 2, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 1), (6, 4, 3)]
  | 1, 0 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 3, 0), (1, 3, 2), (1, 4, 4), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 2, 5), (2, 5, 6), (3, 0, 6), (3, 2, 1), (3, 3, 3), (3, 5, 4), (4, 0, 2), (4, 0, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 2, 2), (5, 2, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 4, 3), (6, 6, 3)]
  | 1, 5 => [(4, 5, 3)]
  | 2, 2 => [(0, 6, 1), (1, 0, 6), (1, 1, 1), (3, 2, 1), (5, 3, 4)]
  | 2, 5 => [(4, 2, 6)]
  | 3, 0 => [(1, 6, 4), (3, 3, 3)]
  | 3, 6 => [(0, 6, 1), (1, 4, 4), (4, 5, 3), (6, 1, 0)]
  | 4, 1 => [(0, 6, 1), (1, 3, 2), (1, 4, 4), (2, 6, 2), (3, 4, 5), (4, 0, 2), (4, 5, 2), (5, 3, 4), (5, 5, 5), (6, 1, 0), (6, 5, 3)]
  | 4, 2 => [(0, 2, 4), (0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 0), (3, 0, 6), (3, 3, 3), (3, 6, 4), (4, 1, 4), (4, 2, 1), (4, 2, 6), (4, 4, 0), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 2, 2), (6, 3, 6), (6, 4, 1)]
  | 4, 3 => [(0, 6, 1), (1, 4, 4), (2, 5, 2), (3, 0, 1), (3, 4, 5), (5, 5, 5), (6, 5, 3)]
  | 4, 4 => [(0, 2, 4), (2, 1, 4), (3, 3, 3), (3, 6, 6), (4, 1, 6), (5, 3, 6)]
  | 5, 3 => [(1, 3, 2), (5, 3, 4), (6, 1, 0)]
  | 5, 4 => [(0, 5, 6), (1, 0, 6), (1, 1, 1), (3, 2, 1), (4, 0, 4), (4, 4, 1), (5, 0, 2), (5, 2, 2), (5, 6, 0), (6, 0, 5)]
  | 6, 3 => [(4, 5, 3), (6, 4, 2)]
  | _, _ => []

private def wlSq1090Bucket (x0 x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x0.val with
  | 0 => wlSq1090B0 x1 x2
  | 1 => wlSq1090B1 x1 x2
  | 2 => wlSq1090B2 x1 x2
  | 3 => wlSq1090B3 x1 x2
  | 4 => wlSq1090B4 x1 x2
  | 5 => wlSq1090B5 x1 x2
  | 6 => wlSq1090B6 x1 x2
  | _ => []

private theorem wlSq1090_card_ok :
    (∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (wlSq1090Bucket x0 x1 x2).length) = 1090 := by
  decide

private theorem wlSq1090_nodup :
    ∀ x0 x1 x2 : Fin 7, (wlSq1090Bucket x0 x1 x2).Nodup := by
  decide

private theorem wlSq1090_inWL :
    ∀ x0 x1 x2 : Fin 7, (wlSq1090Bucket x0 x1 x2).all
      (fun t => inWL3 x0 x1 x2 && inWL3 t.1 t.2.1 t.2.2) = true := by
  decide

private theorem wlSq1090_indep_0 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 0
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_1 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 1
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_2 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 2
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_3 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 3
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_4 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 4
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_5 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 5
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep_6 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 6
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  decide

private theorem wlSq1090_indep :
    ∀ x0 x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (wlSq1090Bucket x0 x1 x2).all (fun a =>
        (wlSq1090Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
          c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2)) = true := by
  intro x0 x1 x2 d0 d1 d2
  fin_cases x0
  · exact wlSq1090_indep_0 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_1 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_2 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_3 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_4 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_5 x1 x2 d0 d1 d2
  · exact wlSq1090_indep_6 x1 x2 d0 d1 d2

private def wlSq1090ToVec6 (x0 x1 x2 : Fin 7) (t : Fin 7 × Fin 7 × Fin 7) : Fin 6 → Fin 7 :=
  ![x0, x1, x2, t.1, t.2.1, t.2.2]

private lemma c7_eq_or_adj_offset (x y : Fin 7)
    (h : x = y ∨ (SimpleGraph.cycleGraph 7).Adj x y) :
    ∃ d : Fin 3, y = x + (if d = 0 then 0 else if d = 1 then 1 else 6) := by
  rcases h with rfl | hadj
  · exact ⟨0, by simp⟩
  · rw [SimpleGraph.cycleGraph_adj] at hadj
    rcases hadj with h1 | h2
    · refine ⟨2, ?_⟩
      have h6 : (6 : Fin 7) = -1 := by decide
      calc y = x - (x - y) := by abel
        _ = x - 1 := by rw [h1]
        _ = x + -1 := sub_eq_add_neg x 1
        _ = x + 6 := by rw [← h6]
        _ = _ := by simp
    · refine ⟨1, ?_⟩
      calc y = x + (y - x) := by abel
        _ = x + 1 := by rw [h2]
        _ = _ := by simp

/-- **Supermultiplicativity of Sheared Box Square (`thm_B1_WL_strongSq_supermult_1090`):**
There exists a certified `1,090`-vertex independent set inside `W_L × W_L ⊆ C_7^6`, proving
strict supermultiplicativity `α(W_L ⊠ W_L) ≥ 1,090 > 33² = 1,089 = α(W_L)²` in pure kernel! -/
theorem thm_B1_WL_strongSq_supermult_1090 :
    ∃ S : Finset (Fin 6 → Fin 7),
      (∀ x ∈ S, inWL3 (x 0) (x 1) (x 2) = true ∧ inWL3 (x 3) (x 4) (x 5) = true) ∧
      (c7PowPi 6).IsIndepSet (S : Set (Fin 6 → Fin 7)) ∧
      S.card = 1090 ∧ 33 ^ 2 < S.card := by
  classical
  let S : Finset (Fin 6 → Fin 7) :=
    Finset.univ.biUnion fun x0 : Fin 7 =>
      Finset.univ.biUnion fun x1 : Fin 7 =>
        Finset.univ.biUnion fun x2 : Fin 7 =>
          ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset
  have hmem : ∀ x : Fin 6 → Fin 7,
      x ∈ S ↔ (x 3, x 4, x 5) ∈ wlSq1090Bucket (x 0) (x 1) (x 2) := by
    intro x
    simp only [S, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨x0, x1, x2, t, ht, hxt⟩
      have h0 : x0 = x 0 := congrFun hxt 0
      have h1 : x1 = x 1 := congrFun hxt 1
      have h2 : x2 = x 2 := congrFun hxt 2
      have h3 : t.1 = x 3 := congrFun hxt 3
      have h4 : t.2.1 = x 4 := congrFun hxt 4
      have h5 : t.2.2 = x 5 := congrFun hxt 5
      subst h0; subst h1; subst h2
      have hteq : t = (x 3, x 4, x 5) := Prod.ext h3 (Prod.ext h4 h5)
      rwa [← hteq]
    · intro hx
      refine ⟨x 0, x 1, x 2, (x 3, x 4, x 5), hx, ?_⟩
      ext i; fin_cases i <;> rfl
  have hWL : ∀ x ∈ S, inWL3 (x 0) (x 1) (x 2) = true ∧ inWL3 (x 3) (x 4) (x 5) = true := by
    intro x hx
    have hbx := (hmem x).mp hx
    have hall := List.all_eq_true.mp (wlSq1090_inWL (x 0) (x 1) (x 2)) (x 3, x 4, x 5) hbx
    exact Bool.and_eq_true_iff.mp hall
  have hInd : (c7PowPi 6).IsIndepSet (S : Set (Fin 6 → Fin 7)) := by
    intro x hx y hy hxy hadj
    have hbx := (hmem x).mp hx
    have hby := (hmem y).mp hy
    rw [strongPowPi_adj] at hadj
    obtain ⟨_, hcoord⟩ := hadj
    obtain ⟨d0, hy0⟩ := c7_eq_or_adj_offset (x 0) (y 0) (hcoord 0)
    obtain ⟨d1, hy1⟩ := c7_eq_or_adj_offset (x 1) (y 1) (hcoord 1)
    obtain ⟨d2, hy2⟩ := c7_eq_or_adj_offset (x 2) (y 2) (hcoord 2)
    have hchk := wlSq1090_indep (x 0) (x 1) (x 2) d0 d1 d2
    dsimp only at hchk
    rw [← hy0, ← hy1, ← hy2] at hchk
    have h1 := List.all_eq_true.mp hchk (x 3, x 4, x 5) hbx
    have h2 := List.all_eq_true.mp h1 (y 3, y 4, y 5) hby
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
    rcases h2 with (((⟨⟨⟨h0eq, h1eq⟩, h2eq⟩, hteq⟩ | hd3) | hd4) | hd5)
    · apply hxy
      funext i
      fin_cases i
      · exact h0eq
      · exact h1eq
      · exact h2eq
      · exact congrArg Prod.fst hteq
      · exact congrArg (fun p => p.2.1) hteq
      · exact congrArg (fun p => p.2.2) hteq
    · rcases c7DistGe2B_ne_adj hd3 with ⟨hne3, hna3⟩
      rcases hcoord 3 with heq3 | hadj3
      · exact hne3 heq3
      · exact hna3 hadj3
    · rcases c7DistGe2B_ne_adj hd4 with ⟨hne4, hna4⟩
      rcases hcoord 4 with heq4 | hadj4
      · exact hne4 heq4
      · exact hna4 hadj4
    · rcases c7DistGe2B_ne_adj hd5 with ⟨hne5, hna5⟩
      rcases hcoord 5 with heq5 | hadj5
      · exact hne5 heq5
      · exact hna5 hadj5
  have hCard : S.card = 1090 := by
    have hinj_toVec : ∀ x0 x1 x2 : Fin 7, Function.Injective (wlSq1090ToVec6 x0 x1 x2) := by
      intro x0 x1 x2 a b hab
      exact Prod.ext (congrFun hab 3) (Prod.ext (congrFun hab 4) (congrFun hab 5))
    have hdisj0 : Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x0 => Finset.univ.biUnion fun x1 : Fin 7 =>
          Finset.univ.biUnion fun x2 : Fin 7 =>
            ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro a _ b _ hab
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, _, h1⟩
      rcases hvb with ⟨_, _, _, _, h2⟩
      exact hab ((congrFun h1 0).trans (congrFun h2 0).symm)
    have hdisj1 : ∀ x0 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x1 => Finset.univ.biUnion fun x2 : Fin 7 =>
          ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro x0 a _ b _ hab
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, h1⟩
      rcases hvb with ⟨_, _, _, h2⟩
      exact hab ((congrFun h1 1).trans (congrFun h2 1).symm)
    have hdisj2 : ∀ x0 x1 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x2 => ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro x0 x1 a _ b _ hab
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro v hva hvb
      simp only [List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, h1⟩
      rcases hvb with ⟨_, _, h2⟩
      exact hab ((congrFun h1 2).trans (congrFun h2 2).symm)
    have hleaf : ∀ x0 x1 x2 : Fin 7,
        (((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card =
        (wlSq1090Bucket x0 x1 x2).length := by
      intro x0 x1 x2
      rw [List.toFinset_card_of_nodup ((wlSq1090_nodup x0 x1 x2).map (hinj_toVec x0 x1 x2)),
          List.length_map]
    calc S.card = ∑ x0 : Fin 7, (Finset.univ.biUnion fun x1 : Fin 7 =>
            Finset.univ.biUnion fun x2 : Fin 7 =>
              ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.card_biUnion hdisj0
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, (Finset.univ.biUnion fun x2 : Fin 7 =>
            ((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.card_biUnion (hdisj1 x0)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7,
            (((wlSq1090Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.card_biUnion (hdisj2 x0 x1)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (wlSq1090Bucket x0 x1 x2).length :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.sum_congr rfl fun x2 _ => hleaf x0 x1 x2
      _ = 1090 := wlSq1090_card_ok
  exact ⟨S, hWL, hInd, hCard, by omega⟩


/-!
================================================================================
## Section 6: Wedge A Cycle 2 Verified Primal & Structural Records
    (`C_5 ⊠ C_7^3 ≥ 74 ⇒ Q = 1,097`, `QRHO5 ≥ 148 ⇒ Q_10 = 109,520`,
     `W_L ⊠ W_L ≥ 1,108`, and Pure `K_{7/2}` Function-Graph `d = 7 ≥ 3,684`)
================================================================================
-/

/-! ### 6.1 `C_5 ⊠ C_7^3 ≥ 74` & Exact Shift-4 Quadratic Lift `α(C_7^6) ≥ 1,097` -/

private def c5DistGe2B (a b : ZMod 5) : Bool :=
  let d := (a.val + 5 - b.val) % 5
  d != 0 && d != 1 && d != 4

private lemma c5DistGe2B_ne_adj {a b : ZMod 5} (h : c5DistGe2B a b = true) :
    a ≠ b ∧ ¬(SimpleGraph.cycleGraph 5).Adj a b := by
  revert h; revert a b; decide

private def waC5D3Slice (h : ZMod 5) : List (Fin 7 × Fin 7 × Fin 7) :=
  match h.val with
  | 0 => [(0, 0, 4), (0, 2, 2), (0, 5, 5), (1, 0, 2), (1, 3, 0), (2, 3, 2), (3, 1, 2), (3, 4, 0), (4, 4, 2), (4, 6, 2), (5, 0, 4), (5, 2, 2), (5, 5, 4), (6, 0, 2)]
  | 1 => [(0, 4, 3), (1, 1, 6), (1, 2, 4), (1, 5, 0), (2, 4, 4), (2, 5, 2), (3, 1, 4), (3, 1, 6), (3, 6, 4), (3, 6, 6), (4, 3, 4), (5, 0, 6), (5, 5, 6), (6, 2, 4), (6, 2, 6), (6, 4, 1)]
  | 2 => [(0, 2, 1), (0, 4, 5), (0, 6, 3), (1, 0, 1), (1, 6, 5), (2, 2, 1), (2, 3, 6), (3, 0, 1), (4, 3, 1), (4, 3, 6), (4, 5, 1), (5, 0, 3), (5, 1, 1), (5, 5, 3), (6, 6, 1)]
  | 3 => [(0, 1, 3), (0, 4, 0), (1, 1, 5), (1, 3, 3), (2, 1, 3), (2, 4, 1), (3, 4, 3), (3, 6, 3), (4, 0, 5), (4, 2, 3), (4, 5, 5), (6, 1, 5), (6, 3, 3), (6, 6, 5)]
  | 4 => [(0, 3, 5), (0, 6, 0), (1, 1, 0), (1, 5, 3), (2, 4, 5), (2, 6, 0), (2, 6, 5), (3, 2, 0), (3, 2, 5), (4, 0, 0), (5, 3, 0), (5, 3, 5), (5, 5, 0), (6, 1, 0), (6, 5, 2)]
  | _ => []

private theorem waC5D3_card_ok : (∑ h : ZMod 5, (waC5D3Slice h).length) = 74 := by decide
private theorem waC5D3_nodup : ∀ h : ZMod 5, (waC5D3Slice h).Nodup := by decide
private theorem waC5D3_quad4 :
    (∑ u : ZMod 5, (waC5D3Slice u).length * (waC5D3Slice (2 * u + 4)).length) = 1097 := by decide

private theorem waC5D3_indep :
    ∀ h1 h2 : ZMod 5,
      c5DistGe2B h1 h2 = true ∨
      (waC5D3Slice h1).all (fun u =>
        (waC5D3Slice h2).all (fun v =>
          (h1 == h2 && u == v) ||
          c7DistGe2B u.1 v.1 || c7DistGe2B u.2.1 v.2.1 || c7DistGe2B u.2.2 v.2.2)) = true := by
  decide

private def waC5D3ToPt (h : ZMod 5) (p : Fin 7 × Fin 7 × Fin 7) : ZMod 5 × (Fin 3 → Fin 7) :=
  (h, ![p.1, p.2.1, p.2.2])

/-- **Certified `C_5 ⊠ C_7^3` (`|S| = 74`) & Exact Quadratic Lift `Q = 1,097` (`thm_A1_c5_x_c7_pow3_ge_74_and_lift_1097`):**
Instantiates Section 1's `c5_quadratic_lift_powPi_exact_shift` on Wedge A's `74`-vertex cold
independent set in `C_5 ⊠ C_7^3`, certifying `|S| = 74` and shift-`4` lift `1,097 ≤ α(C_7^6)`. -/
theorem thm_A1_c5_x_c7_pow3_ge_74_and_lift_1097 :
    ∃ S : Finset (ZMod 5 × (Fin 3 → Fin 7)),
      (SimpleGraph.cycleGraph 5 ⊠ c7PowPi 3).IsIndepSet (S : Set (ZMod 5 × (Fin 3 → Fin 7))) ∧
      S.card = 74 ∧
      1097 ≤ (c7PowPi 6).indepNum := by
  classical
  let S : Finset (ZMod 5 × (Fin 3 → Fin 7)) :=
    Finset.univ.biUnion fun h : ZMod 5 => ((waC5D3Slice h).map (waC5D3ToPt h)).toFinset
  have hinj : ∀ h : ZMod 5, Function.Injective (waC5D3ToPt h) := by
    intro h a b hab
    have h2 : (![a.1, a.2.1, a.2.2] : Fin 3 → Fin 7) = ![b.1, b.2.1, b.2.2] :=
      congrArg (fun p : ZMod 5 × (Fin 3 → Fin 7) => p.2) hab
    exact Prod.ext (congrFun h2 0) (Prod.ext (congrFun h2 1) (congrFun h2 2))
  have hmem : ∀ p : ZMod 5 × (Fin 3 → Fin 7),
      p ∈ S ↔ (p.2 0, p.2 1, p.2 2) ∈ waC5D3Slice p.1 := by
    rintro ⟨h, x⟩
    simp only [S, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨h', t, ht, hpt⟩
      have hh : h' = h := congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.1) hpt
      have hx : (![t.1, t.2.1, t.2.2] : Fin 3 → Fin 7) = x :=
        congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.2) hpt
      subst hh
      have hteq : t = (x 0, x 1, x 2) := Prod.ext (congrFun hx 0) (Prod.ext (congrFun hx 1) (congrFun hx 2))
      rwa [← hteq]
    · intro hx
      refine ⟨h, (x 0, x 1, x 2), hx, Prod.ext rfl ?_⟩
      funext i; fin_cases i <;> rfl
  have hdisj : Set.PairwiseDisjoint (Finset.univ : Finset (ZMod 5))
      (fun h => ((waC5D3Slice h).map (waC5D3ToPt h)).toFinset) := by
    intro a _ b _ hab
    change Disjoint _ _; rw [Finset.disjoint_left]
    intro p ha hb
    simp only [List.mem_toFinset, List.mem_map] at ha hb
    rcases ha with ⟨_, _, h1⟩; rcases hb with ⟨_, _, h2⟩
    have h1' : a = p.1 := congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.1) h1
    have h2' : b = p.1 := congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.1) h2
    exact hab (h1'.trans h2'.symm)
  have hCard : S.card = 74 := by
    rw [Finset.card_biUnion hdisj]
    calc ∑ h : ZMod 5, (((waC5D3Slice h).map (waC5D3ToPt h)).toFinset).card
        = ∑ h : ZMod 5, (waC5D3Slice h).length := Finset.sum_congr rfl fun h _ => by
            rw [List.toFinset_card_of_nodup ((waC5D3_nodup h).map (hinj h)), List.length_map]
      _ = 74 := waC5D3_card_ok
  have hInd : (SimpleGraph.cycleGraph 5 ⊠ c7PowPi 3).IsIndepSet (S : Set (ZMod 5 × (Fin 3 → Fin 7))) := by
    intro p hp q hq hpq hadj
    have hpm : (p.2 0, p.2 1, p.2 2) ∈ waC5D3Slice p.1 := (hmem p).mp (Finset.mem_coe.mp hp)
    have hqm : (q.2 0, q.2 1, q.2 2) ∈ waC5D3Slice q.1 := (hmem q).mp (Finset.mem_coe.mp hq)
    rw [strongProd_adj] at hadj
    rcases hadj with ⟨_, h5, h3⟩
    rcases waC5D3_indep p.1 q.1 with h5bad | hall
    · rcases c5DistGe2B_ne_adj h5bad with ⟨hne, hna⟩
      rcases h5 with heq | ha
      · exact hne heq
      · exact hna ha
    · have hc3 : ∀ i : Fin 3, p.2 i = q.2 i ∨ (SimpleGraph.cycleGraph 7).Adj (p.2 i) (q.2 i) := by
        intro i; rcases h3 with heq | ha3
        · left; exact congrFun heq i
        · rw [strongPowPi_adj] at ha3; exact ha3.2 i
      have h1 := List.all_eq_true.mp hall (p.2 0, p.2 1, p.2 2) hpm
      have h2 := List.all_eq_true.mp h1 (q.2 0, q.2 1, q.2 2) hqm
      simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
      rcases h2 with (((⟨h1eq, hteq⟩ | hd0) | hd1) | hd2)
      · apply hpq
        refine Prod.ext h1eq ?_
        funext i; fin_cases i
        · exact congrArg Prod.fst hteq
        · exact congrArg (fun t => t.2.1) hteq
        · exact congrArg (fun t => t.2.2) hteq
      · rcases c7DistGe2B_ne_adj hd0 with ⟨hne, hna⟩; rcases hc3 0 with e | a; exact hne e; exact hna a
      · rcases c7DistGe2B_ne_adj hd1 with ⟨hne, hna⟩; rcases hc3 1 with e | a; exact hne e; exact hna a
      · rcases c7DistGe2B_ne_adj hd2 with ⟨hne, hna⟩; rcases hc3 2 with e | a; exact hne e; exact hna a
  have hfiber : ∀ u : ZMod 5, (prodFiber S u).card = (waC5D3Slice u).length := by
    intro u
    have h1 : (prodFiber S u).card = (S.filter (fun p => p.1 = u)).card := by
      unfold prodFiber
      apply Finset.card_image_of_injOn
      intro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
      simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
      exact Prod.ext (h₁.2.trans h₂.2.symm) hb
    have hset : S.filter (fun p => p.1 = u) = ((waC5D3Slice u).map (waC5D3ToPt u)).toFinset := by
      ext ⟨h, x⟩
      simp only [Finset.mem_filter, hmem, List.mem_toFinset, List.mem_map]
      constructor
      · rintro ⟨hx, rfl⟩
        refine ⟨(x 0, x 1, x 2), hx, Prod.ext rfl ?_⟩
        funext i; fin_cases i <;> rfl
      · rintro ⟨t, ht, hpt⟩
        have hh : u = h := congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.1) hpt
        have hx : (![t.1, t.2.1, t.2.2] : Fin 3 → Fin 7) = x :=
          congrArg (fun q : ZMod 5 × (Fin 3 → Fin 7) => q.2) hpt
        subst hh
        have hteq : t = (x 0, x 1, x 2) := Prod.ext (congrFun hx 0) (Prod.ext (congrFun hx 1) (congrFun hx 2))
        exact ⟨by rwa [← hteq], rfl⟩
    rw [h1, hset, List.toFinset_card_of_nodup ((waC5D3_nodup u).map (hinj u)), List.length_map]
  have hlift := c5_quadratic_lift_powPi_exact_shift hInd 4
  have hsum : (∑ u : ZMod 5, (prodFiber S u).card * (prodFiber S (2 * u + 4)).card) = 1097 := by
    simp_rw [hfiber]
    exact waC5D3_quad4
  rw [hsum] at hlift
  exact ⟨S, hInd, hCard, hlift⟩

/-! ### 6.2 `QRHO5` (`|Q| = 148`) & Exact Quadratic Lift `α(C_7^10) ≥ 109,520` -/

private def waQrho5Bucket (x0 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x0.val with
  | 0 => [(0, 2, 3, 3), (1, 1, 0, 5), (1, 1, 2, 5), (1, 6, 0, 5), (2, 2, 0, 1), (2, 3, 5, 5), (2, 4, 0, 5), (2, 4, 5, 0), (3, 0, 0, 5), (3, 1, 2, 4), (3, 1, 5, 0), (3, 2, 0, 6), (3, 6, 4, 0), (4, 4, 2, 3), (6, 4, 4, 2)]
  | 1 => [(0, 2, 0, 0), (0, 2, 1, 2), (0, 3, 6, 2), (0, 4, 5, 0), (1, 0, 0, 3), (1, 0, 2, 3), (1, 1, 5, 2), (1, 4, 0, 0), (1, 4, 4, 2), (1, 5, 0, 2), (2, 6, 5, 2), (3, 5, 0, 3), (3, 6, 2, 3), (5, 0, 2, 3), (5, 2, 1, 2), (5, 2, 3, 0), (5, 2, 5, 0), (5, 2, 5, 4), (5, 4, 5, 0), (6, 0, 0, 0), (6, 0, 0, 2), (6, 0, 1, 5), (6, 0, 6, 4), (6, 5, 0, 0), (6, 5, 1, 5), (6, 5, 3, 6)]
  | 2 => [(1, 0, 6, 5), (1, 3, 1, 5), (1, 4, 4, 4), (1, 5, 2, 3), (1, 5, 6, 5), (2, 6, 4, 4), (3, 1, 1, 5), (3, 1, 4, 4), (3, 2, 0, 0), (3, 2, 3, 1), (3, 2, 3, 6), (3, 2, 5, 0), (3, 3, 6, 5), (3, 6, 3, 1), (4, 0, 3, 6), (4, 3, 6, 2), (6, 1, 5, 2)]
  | 3 => [(1, 2, 2, 0), (1, 2, 3, 2), (1, 3, 0, 0), (1, 5, 5, 0), (1, 6, 5, 2), (3, 4, 4, 2), (4, 0, 0, 2), (4, 0, 1, 0), (4, 4, 2, 1), (4, 5, 0, 2), (6, 0, 6, 5), (6, 1, 1, 1), (6, 2, 3, 3), (6, 2, 5, 4), (6, 3, 5, 0), (6, 4, 1, 5), (6, 4, 4, 4), (6, 5, 3, 6), (6, 5, 5, 0), (6, 6, 0, 0), (6, 6, 1, 5)]
  | 4 => [(0, 0, 3, 1), (0, 0, 4, 4), (1, 5, 2, 0), (1, 5, 2, 2), (1, 5, 4, 4), (1, 6, 0, 4), (2, 1, 2, 4), (2, 3, 4, 4), (2, 4, 6, 4), (4, 1, 5, 2), (4, 2, 0, 5), (4, 2, 1, 0), (4, 2, 3, 2), (4, 3, 5, 4), (4, 3, 6, 0), (4, 3, 6, 2), (4, 4, 4, 0), (5, 0, 4, 6), (5, 4, 4, 2), (5, 6, 4, 4), (6, 1, 5, 2), (6, 5, 0, 2), (6, 5, 2, 1), (6, 5, 2, 3), (6, 6, 5, 2)]
  | 5 => [(0, 0, 2, 5), (0, 0, 4, 6), (0, 1, 0, 5), (0, 2, 3, 3), (0, 2, 5, 5), (0, 3, 1, 4), (0, 4, 4, 2), (1, 5, 4, 6), (2, 1, 0, 1), (2, 1, 3, 6), (2, 1, 5, 1), (2, 3, 0, 6), (2, 3, 3, 1), (2, 3, 5, 1), (2, 3, 5, 6), (3, 6, 2, 0), (3, 6, 4, 6), (4, 4, 2, 2)]
  | 6 => [(0, 0, 3, 3), (0, 3, 1, 2), (0, 3, 6, 2), (1, 1, 6, 3), (1, 5, 2, 0), (1, 6, 0, 3), (2, 1, 4, 3), (2, 3, 5, 3), (3, 0, 0, 3), (3, 2, 0, 3), (3, 6, 2, 3), (4, 4, 0, 6), (4, 4, 4, 1), (4, 4, 5, 6), (5, 0, 2, 2), (5, 0, 3, 0), (5, 0, 6, 6), (5, 2, 0, 6), (5, 2, 1, 1), (5, 2, 3, 2), (5, 2, 5, 6), (5, 6, 4, 3), (5, 6, 4, 5), (5, 6, 5, 1), (6, 5, 0, 1), (6, 5, 2, 2)]
  | _ => []

private theorem waQrho5_card_ok : (∑ x0 : Fin 7, (waQrho5Bucket x0).length) = 148 := by decide
private theorem waQrho5_nodup : ∀ x0 : Fin 7, (waQrho5Bucket x0).Nodup := by decide

private theorem waQrho5_indep0 :
    ∀ x0 y0 : Fin 7,
      c7DistGe2B x0 y0 = true ∨
      (waQrho5Bucket x0).all (fun u =>
        (waQrho5Bucket y0).all (fun v =>
          (x0 == y0 && u == v) ||
          c7DistGe2B u.1 v.1 || c7DistGe2B u.2.1 v.2.1 ||
          c7DistGe2B u.2.2.1 v.2.2.1 || c7DistGe2B u.2.2.2 v.2.2.2)) = true := by
  decide

private theorem waQrho5_indep1 :
    ∀ x0 y0 : Fin 7,
      (waQrho5Bucket x0).all (fun u =>
        (waQrho5Bucket y0).all (fun v =>
          c7DistGe2B x0 v.1 || c7DistGe2B u.1 v.2.1 ||
          c7DistGe2B u.2.1 v.2.2.1 || c7DistGe2B u.2.2.1 v.2.2.2 ||
          c7DistGe2B u.2.2.2 y0)) = true := by
  decide

private def waQrho5ToVec5 (x0 : Fin 7) (t : Fin 7 × Fin 7 × Fin 7 × Fin 7) : Fin 5 → Fin 7 :=
  ![x0, t.1, t.2.1, t.2.2.1, t.2.2.2]

/-- **Certified `QRHO5` (`|Q| = 148`) & Exact `d = 10` Lift `109,520 ≤ α(C_7^10)` (`thm_A1_qrho5_ge_148_and_lift_109520`):**
Instantiates Section 1's `qrho5_lift_to_c7_pow10_and_capacity` on Wedge A's translation-aligned
`148`-orbit `QRHO5` witness, proving `5 * 148² = 109,520 ≤ α(C_7^10)`. -/
theorem thm_A1_qrho5_ge_148_and_lift_109520 :
    ∃ Q : Finset (Fin 5 → Fin 7),
      IsQRho5Indep (SimpleGraph.cycleGraph 7) Q ∧
      Q.card = 148 ∧
      109520 ≤ (c7PowPi 10).indepNum := by
  classical
  let Q : Finset (Fin 5 → Fin 7) :=
    Finset.univ.biUnion fun x0 : Fin 7 => ((waQrho5Bucket x0).map (waQrho5ToVec5 x0)).toFinset
  have hinj : ∀ x0 : Fin 7, Function.Injective (waQrho5ToVec5 x0) := fun x0 a b hab =>
    Prod.ext (congrFun hab 1) (Prod.ext (congrFun hab 2) (Prod.ext (congrFun hab 3) (congrFun hab 4)))
  have hmem : ∀ x : Fin 5 → Fin 7, x ∈ Q ↔ (x 1, x 2, x 3, x 4) ∈ waQrho5Bucket (x 0) := by
    intro x
    simp only [Q, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨x0, t, ht, hxt⟩
      have h0 : x0 = x 0 := congrFun hxt 0
      subst h0
      have hteq : t = (x 1, x 2, x 3, x 4) :=
        Prod.ext (congrFun hxt 1) (Prod.ext (congrFun hxt 2) (Prod.ext (congrFun hxt 3) (congrFun hxt 4)))
      rwa [← hteq]
    · intro hx
      refine ⟨x 0, (x 1, x 2, x 3, x 4), hx, ?_⟩
      funext i; fin_cases i <;> rfl
  have hdisj : Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
      (fun x0 => ((waQrho5Bucket x0).map (waQrho5ToVec5 x0)).toFinset) := by
    intro a _ b _ hab
    change Disjoint _ _; rw [Finset.disjoint_left]
    intro v ha hb
    simp only [List.mem_toFinset, List.mem_map] at ha hb
    rcases ha with ⟨_, _, h1⟩; rcases hb with ⟨_, _, h2⟩
    exact hab ((congrFun h1 0).trans (congrFun h2 0).symm)
  have hCard : Q.card = 148 := by
    rw [Finset.card_biUnion hdisj]
    calc ∑ x0 : Fin 7, (((waQrho5Bucket x0).map (waQrho5ToVec5 x0)).toFinset).card
        = ∑ x0 : Fin 7, (waQrho5Bucket x0).length := Finset.sum_congr rfl fun x0 _ => by
            rw [List.toFinset_card_of_nodup ((waQrho5_nodup x0).map (hinj x0)), List.length_map]
      _ = 148 := waQrho5_card_ok
  have hQ : IsQRho5Indep (SimpleGraph.cycleGraph 7) Q := by
    constructor
    · intro x hx y hy hxy hadj
      have hxm := (hmem x).mp (Finset.mem_coe.mp hx)
      have hym := (hmem y).mp (Finset.mem_coe.mp hy)
      rw [strongPowPi_adj] at hadj
      rcases hadj with ⟨_, hc⟩
      rcases waQrho5_indep0 (x 0) (y 0) with h0bad | hall
      · rcases c7DistGe2B_ne_adj h0bad with ⟨hn, ha⟩; rcases hc 0 with e | a; exact hn e; exact ha a
      · have h1 := List.all_eq_true.mp hall (x 1, x 2, x 3, x 4) hxm
        have h2 := List.all_eq_true.mp h1 (y 1, y 2, y 3, y 4) hym
        simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
        rcases h2 with ((((⟨h0eq, hteq⟩ | hd1) | hd2) | hd3) | hd4)
        · apply hxy; funext i; fin_cases i
          · exact h0eq
          · exact congrArg Prod.fst hteq
          · exact congrArg (fun p => p.2.1) hteq
          · exact congrArg (fun p => p.2.2.1) hteq
          · exact congrArg (fun p => p.2.2.2) hteq
        · rcases c7DistGe2B_ne_adj hd1 with ⟨hn, ha⟩; rcases hc 1 with e | a; exact hn e; exact ha a
        · rcases c7DistGe2B_ne_adj hd2 with ⟨hn, ha⟩; rcases hc 2 with e | a; exact hn e; exact ha a
        · rcases c7DistGe2B_ne_adj hd3 with ⟨hn, ha⟩; rcases hc 3 with e | a; exact hn e; exact ha a
        · rcases c7DistGe2B_ne_adj hd4 with ⟨hn, ha⟩; rcases hc 4 with e | a; exact hn e; exact ha a
    · intro x hx y hy
      have hxm := (hmem x).mp hx
      have hym := (hmem y).mp hy
      have hall := waQrho5_indep1 (x 0) (y 0)
      have h1 := List.all_eq_true.mp hall (x 1, x 2, x 3, x 4) hxm
      have h2 := List.all_eq_true.mp h1 (y 1, y 2, y 3, y 4) hym
      simp only [Bool.or_eq_true] at h2
      have hnot : ∃ i : Fin 5, x i ≠ rho5Pow 1 y i ∧ ¬(SimpleGraph.cycleGraph 7).Adj (x i) (rho5Pow 1 y i) := by
        rcases h2 with ((((h0 | h1') | h2') | h3') | h4')
        · exact ⟨0, c7DistGe2B_ne_adj h0⟩
        · exact ⟨1, c7DistGe2B_ne_adj h1'⟩
        · exact ⟨2, c7DistGe2B_ne_adj h2'⟩
        · exact ⟨3, c7DistGe2B_ne_adj h3'⟩
        · exact ⟨4, c7DistGe2B_ne_adj h4'⟩
      rcases hnot with ⟨i, hne, hna⟩
      refine ⟨fun heq => hne (congrFun heq i), fun hadj => ?_⟩
      rw [strongPowPi_adj] at hadj
      rcases hadj.2 i with heq | ha
      · exact hne heq
      · exact hna ha
  have hlift := (qrho5_lift_to_c7_pow10_and_capacity hQ).1
  rw [hCard] at hlift
  norm_num at hlift
  exact ⟨Q, hQ, hCard, hlift⟩

/-! ### 6.3 New `d = 6` Zero-Triple Sheared-Square Record `α(W_L ⊠ W_L) ≥ 1,108 > 33² = 1,089` -/

private def wlSq1108B0 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 3 => [(0, 5, 6), (5, 6, 0), (6, 0, 5), (6, 1, 0)]
  | 1, 2 => [(0, 2, 3), (2, 1, 3), (2, 4, 0), (3, 2, 1), (3, 6, 5), (4, 0, 2), (4, 4, 1), (5, 3, 6), (6, 5, 3)]
  | 1, 3 => [(0, 2, 5), (0, 3, 0), (1, 1, 1), (1, 4, 2), (1, 4, 4), (1, 6, 4), (2, 2, 5), (2, 6, 2), (3, 3, 3), (3, 4, 5), (3, 6, 0), (4, 1, 4), (4, 1, 6), (4, 5, 3), (5, 2, 2), (5, 3, 4), (6, 0, 3)]
  | 2, 3 => [(0, 6, 1), (5, 6, 0), (6, 0, 5)]
  | 2, 4 => [(0, 2, 3), (0, 5, 6), (1, 0, 6), (2, 1, 3), (2, 4, 0), (3, 2, 1), (3, 6, 5), (4, 4, 1), (5, 3, 6), (5, 5, 5), (6, 1, 0), (6, 4, 2)]
  | 2, 5 => [(0, 2, 5), (0, 3, 0), (0, 4, 4), (0, 6, 1), (1, 1, 1), (1, 4, 2), (1, 6, 4), (2, 2, 6), (2, 4, 5), (2, 6, 2), (3, 6, 0), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 0), (6, 0, 5), (6, 6, 3)]
  | 3, 0 => [(0, 5, 6), (5, 6, 0), (6, 0, 5)]
  | 3, 6 => [(5, 5, 5)]
  | 4, 4 => [(0, 2, 4), (0, 4, 4), (0, 6, 1), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 5, 2), (3, 3, 3), (3, 6, 4), (4, 0, 2), (5, 2, 2), (6, 6, 3)]
  | 5, 6 => [(0, 2, 3), (0, 2, 5), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 4, 2), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 2, 1), (3, 3, 3), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 1), (4, 4, 6), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 3, 0), (6, 4, 2), (6, 5, 4)]
  | 6, 1 => [(0, 1, 2), (0, 2, 4), (0, 3, 6), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 3, 2), (1, 4, 4), (2, 0, 1), (2, 1, 3), (2, 2, 0), (2, 2, 5), (2, 4, 0), (2, 5, 2), (2, 6, 4), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 0, 4), (4, 1, 0), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 2, 2), (5, 2, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 1), (6, 4, 3)]
  | 6, 3 => [(0, 1, 2), (0, 2, 4), (0, 3, 6), (0, 6, 3), (1, 4, 4), (2, 1, 3), (2, 2, 0), (2, 2, 5), (2, 5, 2), (3, 4, 5), (3, 6, 6), (4, 0, 4), (4, 1, 6), (4, 5, 3), (5, 0, 2), (5, 2, 4)]
  | _, _ => []

private def wlSq1108B1 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 5 => [(6, 1, 0)]
  | 0, 6 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 3, 0), (1, 3, 2), (1, 4, 4), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 5, 2), (3, 0, 6), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 4), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 2, 2), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 3, 6), (6, 4, 1), (6, 4, 3), (6, 6, 3)]
  | 1, 1 => [(0, 3, 6), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 4, 4), (1, 6, 4), (2, 2, 5), (2, 5, 2), (3, 3, 3), (3, 4, 5), (3, 6, 0), (4, 1, 4), (4, 1, 6), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 4, 1)]
  | 2, 0 => [(0, 2, 4), (1, 3, 2), (2, 1, 3), (2, 3, 0), (3, 6, 5), (4, 0, 2), (4, 4, 1), (5, 3, 6), (6, 5, 3)]
  | 3, 0 => [(0, 3, 6), (1, 0, 6), (1, 1, 1), (1, 4, 4), (1, 6, 4), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 3, 3), (3, 4, 5), (4, 1, 4), (4, 2, 1), (4, 5, 3), (5, 3, 4), (6, 0, 3), (6, 1, 0), (6, 2, 2), (6, 4, 1)]
  | 3, 2 => [(0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (2, 1, 3), (2, 2, 6), (2, 4, 0), (2, 5, 2), (2, 6, 4), (3, 0, 1), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 0, 4), (4, 1, 6), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 2, 2), (5, 2, 4), (5, 3, 6), (6, 1, 0), (6, 4, 2), (6, 4, 4)]
  | 4, 2 => [(0, 6, 1), (5, 5, 6), (6, 0, 5)]
  | 4, 4 => [(0, 1, 2), (0, 5, 6), (1, 0, 6), (2, 2, 5), (2, 5, 0), (3, 0, 6), (3, 2, 1), (3, 4, 5), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1)]
  | 6, 4 => [(0, 6, 1), (1, 0, 6), (1, 3, 2), (2, 0, 1), (2, 4, 0), (2, 6, 4), (3, 3, 3), (4, 4, 1), (5, 2, 2), (5, 3, 6), (5, 5, 5), (6, 4, 1), (6, 4, 3)]
  | _, _ => []

private def wlSq1108B2 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 1 => [(1, 3, 2), (2, 4, 0), (3, 0, 2), (3, 2, 1), (3, 6, 5), (4, 4, 1), (5, 3, 6), (6, 5, 3)]
  | 1, 3 => [(0, 0, 3), (0, 2, 4), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 3, 2), (1, 4, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 5, 2), (2, 6, 4), (3, 0, 1), (3, 0, 6), (3, 3, 3), (3, 4, 5), (4, 1, 4), (4, 2, 1), (4, 2, 6), (4, 4, 0), (4, 5, 2), (4, 6, 4), (5, 0, 2), (5, 3, 4), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 3, 6), (6, 4, 1), (6, 5, 3)]
  | 1, 4 => [(5, 6, 0), (6, 5, 5)]
  | 2, 5 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (1, 5, 6), (2, 1, 3), (2, 2, 5), (2, 3, 0), (2, 5, 2), (2, 6, 4), (3, 0, 1), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 1, 4), (4, 1, 6), (4, 2, 1), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 3, 4), (5, 3, 6), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 1), (6, 5, 3)]
  | 2, 6 => [(5, 5, 5), (5, 6, 0)]
  | 3, 0 => [(0, 5, 6), (6, 0, 5)]
  | 4, 0 => [(0, 2, 4), (0, 6, 1), (1, 4, 2), (2, 1, 3), (2, 3, 0), (3, 6, 5), (4, 0, 2), (4, 2, 6), (4, 4, 0), (5, 5, 5), (5, 6, 0), (6, 5, 3)]
  | 4, 5 => [(0, 2, 4), (0, 6, 1), (1, 2, 0), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 5, 2), (3, 3, 3), (3, 6, 4), (4, 0, 2), (5, 2, 2), (6, 6, 3)]
  | 5, 0 => [(0, 5, 6), (1, 0, 6), (1, 1, 1), (1, 4, 4), (1, 6, 4), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 3, 3), (3, 4, 5), (4, 1, 4), (4, 2, 1), (4, 5, 2), (5, 3, 4), (6, 0, 3), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 3, 6), (6, 4, 1)]
  | 5, 2 => [(0, 1, 3), (0, 2, 5), (0, 4, 4), (0, 5, 6), (1, 1, 1), (1, 3, 2), (1, 6, 4), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 4, 5), (2, 5, 2), (3, 0, 2), (3, 2, 1), (3, 6, 0), (3, 6, 5), (4, 1, 4), (4, 1, 6), (4, 3, 6), (4, 4, 1), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 1), (6, 1, 0), (6, 3, 0), (6, 4, 2), (6, 6, 3)]
  | 6, 2 => [(0, 6, 1), (1, 0, 6), (3, 3, 3), (5, 5, 5), (6, 0, 5)]
  | 6, 4 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (1, 2, 0), (1, 4, 4), (2, 1, 3), (2, 2, 5), (2, 5, 2), (3, 2, 1), (3, 4, 5), (3, 6, 6), (4, 0, 2), (4, 0, 4), (4, 1, 6), (4, 5, 3), (5, 2, 4), (5, 6, 0), (6, 0, 5), (6, 6, 3)]
  | _, _ => []

private def wlSq1108B3 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0, 5, 6), (1, 0, 6), (3, 3, 3), (6, 0, 5)]
  | 0, 1 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (1, 1, 1), (1, 4, 4), (2, 1, 4), (2, 2, 6), (2, 5, 2), (3, 4, 5), (3, 6, 0), (4, 1, 4), (4, 1, 6), (4, 5, 3), (5, 0, 2), (5, 3, 4), (6, 1, 0), (6, 2, 2), (6, 4, 1)]
  | 0, 2 => [(0, 5, 6), (5, 6, 0)]
  | 0, 6 => [(0, 2, 2), (1, 4, 4), (2, 0, 1), (2, 2, 5), (2, 5, 0), (3, 0, 6), (3, 2, 1), (3, 4, 5), (4, 1, 4), (4, 5, 2), (5, 2, 2), (5, 3, 4), (6, 0, 3), (6, 1, 0), (6, 3, 6), (6, 4, 1)]
  | 2, 1 => [(0, 1, 3), (0, 2, 5), (0, 4, 4), (0, 6, 1), (1, 1, 1), (1, 3, 0), (1, 3, 2), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 4, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 2, 1), (3, 3, 3), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 1), (4, 4, 6), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 0), (6, 1, 0), (6, 3, 0), (6, 4, 2), (6, 6, 3)]
  | 3, 3 => [(0, 1, 3), (0, 2, 5), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 3, 2), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 5, 2), (3, 0, 1), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 1, 4), (4, 1, 6), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 1), (6, 5, 3)]
  | 4, 5 => [(0, 1, 2), (0, 5, 6), (1, 0, 6), (1, 3, 2), (2, 0, 1), (2, 2, 5), (2, 4, 0), (3, 2, 1), (3, 6, 6), (4, 1, 4), (4, 1, 6), (4, 3, 5), (4, 5, 2), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 4, 3)]
  | 5, 4 => [(4, 4, 0)]
  | 6, 0 => [(0, 6, 1), (5, 5, 5), (5, 6, 0)]
  | 6, 4 => [(1, 3, 2), (2, 0, 1), (2, 4, 0), (5, 2, 2), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 4, 3)]
  | 6, 5 => [(0, 6, 1), (1, 0, 6), (1, 6, 4), (3, 3, 3), (5, 5, 5)]
  | 6, 6 => [(0, 2, 4), (1, 3, 0), (1, 4, 2), (2, 1, 3), (3, 6, 4), (4, 0, 2), (4, 2, 6), (4, 4, 0), (6, 5, 3)]
  | _, _ => []

private def wlSq1108B4 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 2 => [(0, 6, 1), (1, 0, 6), (1, 3, 2), (2, 4, 0), (2, 6, 4), (3, 0, 2), (3, 3, 3), (4, 2, 1), (4, 4, 1), (5, 3, 6), (5, 5, 5), (6, 5, 3)]
  | 0, 4 => [(0, 1, 3), (2, 1, 3), (2, 2, 5), (2, 4, 5), (2, 5, 2), (3, 2, 1), (3, 6, 6), (4, 0, 4), (4, 1, 6), (4, 3, 6), (4, 4, 1), (4, 5, 3)]
  | 1, 4 => [(0, 2, 5), (0, 4, 4), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 0), (1, 3, 2), (2, 6, 4), (3, 0, 1), (3, 3, 3), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 0), (6, 4, 2)]
  | 1, 6 => [(0, 2, 4), (0, 6, 1), (1, 2, 0), (1, 6, 4), (2, 1, 3), (2, 5, 2), (3, 6, 4), (4, 0, 2), (4, 2, 6), (4, 4, 0), (5, 5, 5), (5, 6, 0), (6, 5, 3)]
  | 2, 1 => [(0, 5, 6), (1, 0, 6), (5, 6, 5)]
  | 2, 6 => [(0, 1, 2), (0, 5, 6), (1, 0, 6), (1, 3, 2), (1, 4, 4), (2, 0, 1), (2, 2, 5), (2, 4, 0), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 1, 4), (4, 5, 2), (5, 2, 2), (5, 3, 4), (6, 0, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1)]
  | 3, 6 => [(0, 2, 4), (0, 6, 1), (1, 2, 0), (1, 6, 4), (2, 1, 3), (2, 5, 2), (3, 6, 4), (4, 0, 2), (4, 4, 0), (6, 6, 3)]
  | 4, 0 => [(0, 4, 4), (1, 0, 6), (1, 3, 2), (2, 0, 1), (2, 4, 0), (3, 2, 1), (3, 6, 6), (4, 1, 4), (4, 5, 2), (5, 2, 2), (5, 3, 4), (6, 1, 0), (6, 3, 0), (6, 4, 2)]
  | 4, 1 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (0, 6, 1), (1, 2, 0), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 4, 5), (2, 5, 2), (3, 3, 3), (3, 6, 4), (4, 0, 2), (4, 1, 6), (4, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 6, 3)]
  | 4, 6 => [(2, 4, 5), (3, 3, 3)]
  | 5, 2 => [(1, 3, 2), (2, 0, 1), (2, 4, 0), (4, 4, 1), (5, 2, 2), (5, 2, 4), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 4, 3)]
  | 5, 3 => [(0, 1, 2), (0, 2, 4), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 2, 0), (1, 4, 4), (2, 1, 3), (2, 2, 5), (2, 5, 2), (2, 6, 4), (3, 0, 6), (3, 2, 1), (3, 3, 3), (3, 4, 5), (4, 0, 2), (4, 0, 4), (4, 2, 6), (4, 5, 3), (5, 5, 5), (5, 6, 0), (6, 0, 5)]
  | 6, 4 => [(5, 2, 4)]
  | 6, 5 => [(0, 5, 6), (5, 6, 0), (6, 0, 5)]
  | _, _ => []

private def wlSq1108B5 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 2 => [(0, 0, 3), (0, 2, 4), (0, 3, 6), (0, 5, 6), (1, 1, 1), (1, 4, 4), (2, 1, 4), (2, 2, 6), (2, 5, 2), (3, 4, 5), (3, 6, 6), (4, 0, 4), (4, 1, 6), (4, 5, 3), (5, 0, 2), (5, 2, 4), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 2, 2), (6, 4, 1)]
  | 2, 2 => [(0, 2, 3), (0, 6, 1), (1, 1, 1), (1, 3, 0), (1, 4, 2), (1, 4, 4), (1, 6, 4), (2, 1, 3), (2, 2, 5), (2, 5, 0), (2, 6, 2), (3, 0, 0), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 0), (6, 0, 3), (6, 1, 5), (6, 3, 6), (6, 4, 1), (6, 5, 3)]
  | 2, 4 => [(0, 1, 3), (2, 2, 5), (2, 4, 5), (2, 5, 0), (3, 0, 6), (3, 2, 1), (4, 1, 4), (4, 2, 6), (4, 4, 0), (4, 5, 2)]
  | 3, 4 => [(0, 2, 5), (0, 4, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 5, 2), (3, 3, 3), (3, 6, 4), (4, 0, 2), (5, 2, 2), (5, 3, 4), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 3, 0), (6, 4, 2), (6, 6, 3)]
  | 3, 6 => [(4, 1, 6), (5, 5, 5)]
  | 4, 6 => [(0, 5, 6), (5, 6, 0), (6, 0, 5)]
  | 5, 5 => [(0, 1, 2), (0, 2, 4), (0, 4, 4), (0, 6, 1), (1, 0, 6), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 2, 5), (2, 4, 0), (2, 5, 2), (3, 2, 1), (3, 6, 4), (3, 6, 6), (4, 0, 2), (4, 1, 6), (4, 3, 6), (4, 4, 1), (5, 2, 2), (5, 4, 3), (5, 5, 5), (6, 1, 0), (6, 3, 6), (6, 4, 1), (6, 6, 3)]
  | 6, 0 => [(0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (2, 1, 4), (2, 2, 6), (2, 5, 0), (2, 5, 2), (2, 6, 4), (3, 0, 0), (3, 0, 2), (3, 2, 1), (3, 3, 3), (3, 4, 5), (4, 1, 4), (4, 2, 6), (4, 4, 1), (4, 5, 3), (4, 6, 5), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 4, 6), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 2)]
  | 6, 5 => [(3, 3, 3)]
  | _, _ => []

private def wlSq1108B6 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 3 => [(1, 0, 6), (5, 5, 5)]
  | 0, 5 => [(0, 1, 1), (0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 4, 4), (0, 5, 6), (0, 6, 1), (1, 0, 6), (1, 3, 2), (1, 6, 4), (2, 0, 2), (2, 1, 4), (2, 2, 6), (2, 4, 0), (2, 5, 2), (3, 2, 1), (3, 4, 5), (3, 6, 0), (3, 6, 5), (4, 0, 2), (4, 1, 4), (4, 1, 6), (4, 4, 1), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 4, 2), (6, 6, 3)]
  | 1, 0 => [(0, 1, 3), (0, 2, 5), (0, 3, 0), (0, 5, 6), (0, 6, 1), (0, 6, 3), (1, 0, 6), (1, 1, 1), (1, 3, 2), (1, 4, 4), (2, 1, 3), (2, 2, 6), (2, 4, 0), (2, 5, 2), (2, 6, 4), (3, 0, 1), (3, 2, 1), (3, 3, 3), (3, 4, 5), (3, 6, 6), (4, 1, 4), (4, 1, 6), (4, 4, 1), (4, 5, 3), (5, 0, 2), (5, 2, 2), (5, 3, 4), (5, 3, 6), (5, 5, 5), (5, 6, 0), (6, 0, 5), (6, 1, 0), (6, 4, 2)]
  | 1, 5 => [(3, 3, 3)]
  | 2, 2 => [(0, 5, 6), (1, 0, 6), (5, 5, 5), (6, 1, 0)]
  | 3, 0 => [(0, 2, 5), (0, 4, 4), (0, 6, 1), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 2), (2, 4, 5), (2, 5, 2), (3, 6, 0), (4, 0, 2), (4, 1, 4), (4, 5, 3), (5, 2, 2), (5, 3, 4), (6, 3, 0), (6, 6, 3)]
  | 3, 6 => [(0, 1, 3), (1, 0, 6), (2, 1, 4), (2, 4, 0), (3, 2, 1), (3, 3, 3), (3, 6, 5), (4, 3, 6), (4, 4, 1), (6, 1, 0), (6, 4, 2)]
  | 4, 1 => [(0, 1, 2), (1, 0, 6), (2, 2, 5), (2, 4, 0), (3, 2, 1), (3, 3, 3), (3, 6, 5), (4, 1, 6), (4, 3, 6), (4, 4, 1), (5, 5, 5), (6, 1, 0), (6, 4, 2)]
  | 4, 2 => [(0, 2, 4), (0, 4, 4), (0, 5, 6), (0, 6, 1), (1, 2, 0), (1, 3, 2), (1, 6, 4), (2, 0, 1), (2, 1, 3), (2, 4, 5), (2, 5, 2), (4, 0, 2), (4, 1, 4), (4, 5, 3), (5, 2, 2), (5, 3, 4), (5, 6, 0), (6, 0, 5), (6, 3, 6), (6, 6, 3)]
  | 4, 3 => [(0, 1, 2), (2, 2, 5), (2, 4, 0), (3, 2, 1), (3, 6, 6), (4, 1, 6), (4, 3, 6), (4, 4, 1)]
  | 4, 4 => [(2, 4, 5), (4, 1, 4)]
  | 5, 3 => [(1, 0, 6), (5, 5, 5), (6, 1, 0), (6, 4, 1)]
  | 5, 4 => [(0, 5, 6), (5, 6, 0), (6, 0, 5)]
  | 6, 3 => [(0, 6, 1), (1, 3, 2), (2, 4, 0), (2, 6, 4), (3, 0, 1), (3, 3, 3), (4, 2, 1), (4, 4, 1), (5, 3, 6), (6, 4, 3)]
  | _, _ => []

private def wlSq1108Bucket (x0 x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x0.val with
  | 0 => wlSq1108B0 x1 x2
  | 1 => wlSq1108B1 x1 x2
  | 2 => wlSq1108B2 x1 x2
  | 3 => wlSq1108B3 x1 x2
  | 4 => wlSq1108B4 x1 x2
  | 5 => wlSq1108B5 x1 x2
  | 6 => wlSq1108B6 x1 x2
  | _ => []

private theorem wlSq1108_card_ok :
    (∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (wlSq1108Bucket x0 x1 x2).length) = 1108 := by decide
private theorem wlSq1108_nodup :
    ∀ x0 x1 x2 : Fin 7, (wlSq1108Bucket x0 x1 x2).Nodup := by decide
private theorem wlSq1108_inWL :
    ∀ x0 x1 x2 : Fin 7, (wlSq1108Bucket x0 x1 x2).all
      (fun t => inWL3 x0 x1 x2 && inWL3 t.1 t.2.1 t.2.2) = true := by decide

private def wlSq1108PairCheck (x0 x1 x2 : Fin 7) (d0 d1 d2 : Fin 3) : Bool :=
  let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
  let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
  let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
  (wlSq1108Bucket x0 x1 x2).all (fun a =>
    (wlSq1108Bucket y0 y1 y2).all (fun b =>
      (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
      c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 || c7DistGe2B a.2.2 b.2.2))

private theorem wlSq1108_indep_0 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 0 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_1 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 1 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_2 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 2 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_3 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 3 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_4 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 4 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_5 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 5 x1 x2 d0 d1 d2 = true := by decide
private theorem wlSq1108_indep_6 : ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck 6 x1 x2 d0 d1 d2 = true := by decide

private theorem wlSq1108_indep :
    ∀ x0 x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3, wlSq1108PairCheck x0 x1 x2 d0 d1 d2 = true := by
  intro x0 x1 x2 d0 d1 d2
  fin_cases x0
  · exact wlSq1108_indep_0 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_1 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_2 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_3 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_4 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_5 x1 x2 d0 d1 d2
  · exact wlSq1108_indep_6 x1 x2 d0 d1 d2

/-- **Certified `d = 6` Sheared-Square Supermultiplicativity `α(W_L ⊠ W_L) ≥ 1,108` (`thm_A2_WL_strongSq_ge_1108`):**
Pure-kernel verification of Wedge A's `1,108`-vertex independent set inside `W_L × W_L ⊆ C_7^6`
(`13.3%` torus volume, `+19` above `33² = 1,089` and `+18` above Wedge B's cold `1,090`). -/
theorem thm_A2_WL_strongSq_ge_1108 :
    ∃ S : Finset (Fin 6 → Fin 7),
      (∀ x ∈ S, inWL3 (x 0) (x 1) (x 2) = true ∧ inWL3 (x 3) (x 4) (x 5) = true) ∧
      (c7PowPi 6).IsIndepSet (S : Set (Fin 6 → Fin 7)) ∧
      S.card = 1108 ∧ 1090 < S.card ∧ 33 ^ 2 < S.card := by
  classical
  let S : Finset (Fin 6 → Fin 7) :=
    Finset.univ.biUnion fun x0 : Fin 7 =>
      Finset.univ.biUnion fun x1 : Fin 7 =>
        Finset.univ.biUnion fun x2 : Fin 7 =>
          ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset
  have hmem : ∀ x : Fin 6 → Fin 7,
      x ∈ S ↔ (x 3, x 4, x 5) ∈ wlSq1108Bucket (x 0) (x 1) (x 2) := by
    intro x
    simp only [S, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨x0, x1, x2, t, ht, hxt⟩
      have h0 : x0 = x 0 := congrFun hxt 0
      have h1 : x1 = x 1 := congrFun hxt 1
      have h2 : x2 = x 2 := congrFun hxt 2
      subst h0; subst h1; subst h2
      have hteq : t = (x 3, x 4, x 5) :=
        Prod.ext (congrFun hxt 3) (Prod.ext (congrFun hxt 4) (congrFun hxt 5))
      rwa [← hteq]
    · intro hx
      refine ⟨x 0, x 1, x 2, (x 3, x 4, x 5), hx, ?_⟩
      funext i; fin_cases i <;> rfl
  have hWL : ∀ x ∈ S, inWL3 (x 0) (x 1) (x 2) = true ∧ inWL3 (x 3) (x 4) (x 5) = true := by
    intro x hx
    exact Bool.and_eq_true_iff.mp (List.all_eq_true.mp (wlSq1108_inWL (x 0) (x 1) (x 2)) (x 3, x 4, x 5) ((hmem x).mp hx))
  have hInd : (c7PowPi 6).IsIndepSet (S : Set (Fin 6 → Fin 7)) := by
    intro x hx y hy hxy hadj
    have hbx := (hmem x).mp (Finset.mem_coe.mp hx)
    have hby := (hmem y).mp (Finset.mem_coe.mp hy)
    rw [strongPowPi_adj] at hadj
    obtain ⟨_, hcoord⟩ := hadj
    obtain ⟨d0, hy0⟩ := c7_eq_or_adj_offset (x 0) (y 0) (hcoord 0)
    obtain ⟨d1, hy1⟩ := c7_eq_or_adj_offset (x 1) (y 1) (hcoord 1)
    obtain ⟨d2, hy2⟩ := c7_eq_or_adj_offset (x 2) (y 2) (hcoord 2)
    have hchk := wlSq1108_indep (x 0) (x 1) (x 2) d0 d1 d2
    dsimp only [wlSq1108PairCheck] at hchk
    rw [← hy0, ← hy1, ← hy2] at hchk
    have h1 := List.all_eq_true.mp hchk (x 3, x 4, x 5) hbx
    have h2 := List.all_eq_true.mp h1 (y 3, y 4, y 5) hby
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
    rcases h2 with (((⟨⟨⟨h0eq, h1eq⟩, h2eq⟩, hteq⟩ | hd3) | hd4) | hd5)
    · apply hxy; funext i; fin_cases i
      · exact h0eq
      · exact h1eq
      · exact h2eq
      · exact congrArg Prod.fst hteq
      · exact congrArg (fun p => p.2.1) hteq
      · exact congrArg (fun p => p.2.2) hteq
    · rcases c7DistGe2B_ne_adj hd3 with ⟨hn, ha⟩; rcases hcoord 3 with e | a; exact hn e; exact ha a
    · rcases c7DistGe2B_ne_adj hd4 with ⟨hn, ha⟩; rcases hcoord 4 with e | a; exact hn e; exact ha a
    · rcases c7DistGe2B_ne_adj hd5 with ⟨hn, ha⟩; rcases hcoord 5 with e | a; exact hn e; exact ha a
  have hCard : S.card = 1108 := by
    have hinj_toVec : ∀ x0 x1 x2 : Fin 7, Function.Injective (wlSq1090ToVec6 x0 x1 x2) := fun x0 x1 x2 a b hab =>
      Prod.ext (congrFun hab 3) (Prod.ext (congrFun hab 4) (congrFun hab 5))
    have hdisj0 : Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x0 => Finset.univ.biUnion fun x1 : Fin 7 =>
          Finset.univ.biUnion fun x2 : Fin 7 =>
            ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, _, h1⟩; rcases hvb with ⟨_, _, _, _, h2⟩
      exact hab ((congrFun h1 0).trans (congrFun h2 0).symm)
    have hdisj1 : ∀ x0 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x1 => Finset.univ.biUnion fun x2 : Fin 7 =>
          ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro x0 a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, h1⟩; rcases hvb with ⟨_, _, _, h2⟩
      exact hab ((congrFun h1 1).trans (congrFun h2 1).symm)
    have hdisj2 : ∀ x0 x1 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x2 => ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset) := by
      intro x0 x1 a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, h1⟩; rcases hvb with ⟨_, _, h2⟩
      exact hab ((congrFun h1 2).trans (congrFun h2 2).symm)
    have hleaf : ∀ x0 x1 x2 : Fin 7,
        (((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card =
        (wlSq1108Bucket x0 x1 x2).length := fun x0 x1 x2 => by
      rw [List.toFinset_card_of_nodup ((wlSq1108_nodup x0 x1 x2).map (hinj_toVec x0 x1 x2)), List.length_map]
    calc S.card = ∑ x0 : Fin 7, (Finset.univ.biUnion fun x1 : Fin 7 =>
            Finset.univ.biUnion fun x2 : Fin 7 =>
              ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.card_biUnion hdisj0
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, (Finset.univ.biUnion fun x2 : Fin 7 =>
            ((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.card_biUnion (hdisj1 x0)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7,
            (((wlSq1108Bucket x0 x1 x2).map (wlSq1090ToVec6 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.card_biUnion (hdisj2 x0 x1)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (wlSq1108Bucket x0 x1 x2).length :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.sum_congr rfl fun x2 _ => hleaf x0 x1 x2
      _ = 1108 := wlSq1108_card_ok
  exact ⟨S, hWL, hInd, hCard, by omega, by omega⟩

/-! ### 6.4 New `d = 7` Pure `K_{7/2}` Function-Graph Record `α_func(C_7^7) ≥ 3,684` -/

private def func3684B0 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(3, 0, 4, 5), (3, 1, 1, 5), (3, 1, 6, 5), (3, 2, 3, 5), (3, 3, 1, 5), (3, 3, 5, 5), (3, 4, 3, 5), (3, 5, 5, 5), (3, 6, 0, 5), (3, 6, 2, 5), (4, 3, 0, 0), (4, 6, 1, 0)]
  | 0, 1 => [(0, 3, 0, 1), (0, 6, 1, 1), (2, 0, 6, 3), (2, 1, 1, 3), (2, 1, 3, 3), (2, 2, 5, 3), (2, 4, 2, 3), (2, 4, 4, 3), (2, 5, 6, 3), (2, 6, 4, 3)]
  | 0, 2 => [(1, 0, 4, 1), (1, 1, 1, 1), (1, 1, 6, 1), (1, 2, 3, 1), (1, 3, 5, 1), (1, 4, 2, 1), (1, 5, 4, 1), (1, 6, 6, 1), (5, 3, 0, 1), (5, 6, 1, 1)]
  | 0, 3 => [(0, 0, 5, 6), (0, 1, 0, 6), (0, 1, 2, 6), (0, 2, 5, 6), (0, 4, 2, 6), (0, 4, 4, 6), (0, 5, 6, 6), (0, 6, 3, 6), (1, 3, 0, 2), (1, 6, 1, 2)]
  | 0, 4 => [(0, 0, 3, 4), (0, 1, 1, 4), (0, 1, 5, 4), (0, 2, 3, 4), (0, 3, 5, 4), (0, 4, 2, 4), (0, 5, 4, 4), (0, 6, 6, 4), (5, 0, 5, 4), (5, 1, 0, 4), (5, 1, 2, 4), (5, 2, 4, 4), (5, 3, 2, 4), (5, 4, 4, 4), (5, 5, 6, 4), (5, 6, 3, 4)]
  | 0, 5 => [(2, 3, 0, 4), (2, 6, 1, 4), (3, 3, 0, 6), (3, 6, 1, 6), (4, 0, 3, 2), (4, 0, 5, 2), (4, 1, 0, 2), (4, 2, 3, 2), (4, 2, 5, 2), (4, 4, 2, 2), (4, 5, 4, 2), (4, 5, 6, 2)]
  | 0, 6 => [(3, 0, 3, 0), (3, 0, 5, 0), (3, 1, 0, 0), (3, 2, 3, 0), (3, 3, 5, 0), (3, 4, 2, 0), (3, 5, 4, 0), (3, 5, 6, 0), (6, 4, 0, 0), (6, 6, 1, 0)]
  | 1, 0 => [(4, 0, 3, 3), (4, 1, 1, 3), (4, 1, 6, 3), (4, 2, 3, 3), (4, 3, 5, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 6, 6, 3), (5, 3, 0, 2), (5, 6, 1, 2)]
  | 1, 1 => [(1, 3, 0, 3), (1, 6, 1, 3), (3, 0, 3, 1), (3, 0, 5, 1), (3, 1, 1, 1), (3, 2, 3, 1), (3, 3, 5, 1), (3, 4, 2, 1), (3, 5, 4, 1), (3, 5, 6, 1)]
  | 1, 2 => [(2, 0, 5, 6), (2, 1, 0, 6), (2, 1, 2, 6), (2, 2, 4, 6), (2, 3, 2, 6), (2, 4, 4, 6), (2, 5, 6, 6), (2, 6, 3, 6)]
  | 1, 3 => [(2, 0, 1, 4), (2, 0, 3, 4), (2, 1, 5, 4), (2, 2, 0, 4), (2, 2, 2, 4), (2, 3, 4, 4), (2, 4, 6, 4), (2, 5, 1, 4), (2, 5, 3, 4), (2, 6, 6, 4), (3, 3, 0, 6), (3, 6, 1, 6)]
  | 1, 4 => [(6, 4, 0, 1), (6, 6, 1, 1)]
  | 1, 5 => [(4, 3, 0, 1), (4, 6, 1, 1), (5, 0, 4, 0), (5, 1, 1, 0), (5, 1, 6, 0), (5, 2, 3, 0), (5, 3, 5, 0), (5, 4, 2, 0), (5, 5, 4, 0), (5, 6, 6, 0), (6, 0, 3, 2), (6, 1, 1, 2), (6, 1, 5, 2), (6, 2, 3, 2), (6, 3, 5, 2), (6, 4, 2, 2), (6, 5, 4, 2), (6, 6, 6, 2)]
  | 1, 6 => [(0, 3, 0, 2), (0, 6, 1, 2), (5, 0, 5, 5), (5, 1, 0, 5), (5, 1, 2, 5), (5, 2, 5, 5), (5, 3, 2, 5), (5, 4, 4, 5), (5, 5, 6, 5), (5, 6, 3, 5)]
  | 2, 0 => [(5, 0, 4, 1), (5, 1, 1, 1), (5, 1, 6, 1), (5, 2, 3, 1), (5, 3, 5, 1), (5, 4, 2, 1), (5, 5, 4, 1), (5, 5, 6, 1), (6, 0, 3, 3), (6, 0, 5, 3), (6, 1, 0, 3), (6, 2, 3, 3), (6, 2, 5, 3), (6, 4, 2, 3), (6, 5, 4, 3), (6, 5, 6, 3)]
  | 2, 1 => [(2, 3, 0, 5), (2, 6, 1, 5), (3, 3, 0, 0), (3, 6, 1, 0), (4, 0, 3, 6), (4, 0, 5, 6), (4, 1, 0, 6), (4, 2, 2, 6), (4, 3, 4, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 5, 6, 6)]
  | 2, 2 => [(4, 0, 3, 4), (4, 1, 0, 4), (4, 1, 5, 4), (4, 2, 2, 4), (4, 3, 5, 4), (4, 4, 2, 4), (4, 5, 4, 4), (4, 6, 6, 4), (6, 3, 0, 1), (6, 6, 1, 1)]
  | 2, 3 => [(3, 0, 3, 2), (3, 1, 0, 2), (3, 1, 5, 2), (3, 2, 2, 2), (3, 3, 5, 2), (3, 4, 2, 2), (3, 5, 4, 2), (3, 6, 6, 2), (4, 3, 0, 1), (4, 6, 1, 1)]
  | 2, 4 => [(0, 3, 0, 3), (0, 6, 1, 3), (1, 0, 5, 2), (1, 1, 0, 2), (1, 1, 3, 2), (1, 2, 5, 2), (1, 3, 2, 2), (1, 4, 4, 2), (1, 5, 6, 2), (1, 6, 3, 2)]
  | 2, 5 => [(0, 0, 3, 0), (0, 1, 0, 0), (0, 1, 5, 0), (0, 2, 2, 0), (0, 3, 5, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 6, 0), (5, 3, 0, 3), (5, 6, 1, 3)]
  | 2, 6 => [(0, 0, 5, 5), (0, 1, 0, 5), (0, 1, 2, 5), (0, 2, 5, 5), (0, 3, 2, 5), (0, 4, 4, 5), (0, 5, 6, 5), (0, 6, 3, 5), (1, 3, 0, 4), (1, 6, 1, 4), (2, 3, 0, 6), (2, 6, 1, 6)]
  | 3, 0 => [(0, 0, 6, 1), (0, 1, 1, 1), (0, 2, 3, 1), (0, 2, 5, 1), (0, 4, 2, 1), (0, 4, 4, 1), (0, 5, 6, 1), (0, 6, 3, 1), (6, 3, 0, 2), (6, 6, 1, 2)]
  | 3, 1 => [(4, 3, 0, 2), (4, 6, 1, 2), (6, 0, 6, 6), (6, 1, 1, 6), (6, 2, 3, 6), (6, 2, 5, 6), (6, 4, 2, 6), (6, 4, 4, 6), (6, 5, 6, 6), (6, 6, 4, 6)]
  | 3, 2 => [(0, 3, 0, 3), (0, 6, 1, 3), (5, 0, 3, 2), (5, 1, 0, 2), (5, 1, 5, 2), (5, 2, 2, 2), (5, 3, 5, 2), (5, 4, 2, 2), (5, 5, 4, 2), (5, 6, 6, 2), (6, 0, 5, 4), (6, 1, 0, 4), (6, 2, 2, 4), (6, 2, 5, 4), (6, 4, 2, 4), (6, 4, 4, 4), (6, 5, 6, 4), (6, 6, 3, 4)]
  | 3, 3 => [(4, 0, 3, 0), (4, 0, 5, 0), (4, 1, 0, 0), (4, 2, 2, 0), (4, 2, 4, 0), (4, 4, 2, 0), (4, 4, 4, 0), (4, 5, 6, 0), (5, 3, 0, 3), (5, 6, 1, 3)]
  | 3, 4 => [(1, 3, 0, 5), (1, 6, 1, 5), (2, 0, 1, 0), (2, 0, 3, 0), (2, 1, 6, 0), (2, 2, 1, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 0, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0)]
  | 3, 5 => [(2, 0, 5, 5), (2, 1, 0, 5), (2, 1, 2, 5), (2, 2, 5, 5), (2, 3, 2, 5), (2, 4, 4, 5), (2, 5, 6, 5), (2, 6, 3, 5)]
  | 3, 6 => [(1, 0, 5, 3), (1, 1, 0, 3), (1, 1, 2, 3), (1, 2, 5, 3), (1, 3, 2, 3), (1, 4, 4, 3), (1, 5, 6, 3), (1, 6, 3, 3), (3, 3, 0, 1), (3, 6, 1, 1)]
  | 4, 0 => [(0, 3, 0, 4), (0, 6, 1, 4), (1, 0, 5, 6), (1, 1, 0, 6), (1, 2, 2, 6), (1, 2, 4, 6), (1, 3, 6, 6), (1, 4, 1, 6), (1, 4, 3, 6), (1, 5, 6, 6), (1, 6, 1, 6), (1, 6, 3, 6)]
  | 4, 1 => [(1, 0, 3, 4), (1, 1, 0, 4), (1, 1, 5, 4), (1, 2, 2, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4), (5, 3, 0, 4), (5, 6, 1, 4)]
  | 4, 2 => [(0, 0, 3, 2), (0, 1, 0, 2), (0, 1, 5, 2), (0, 2, 2, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (1, 3, 0, 5), (1, 6, 1, 5), (2, 4, 0, 0), (2, 6, 1, 0)]
  | 4, 3 => [(6, 0, 5, 0), (6, 1, 0, 0), (6, 1, 2, 0), (6, 2, 5, 0), (6, 3, 2, 0), (6, 4, 4, 0), (6, 5, 6, 0), (6, 6, 3, 0)]
  | 4, 4 => [(3, 3, 0, 2), (3, 6, 1, 2), (4, 0, 3, 5), (4, 0, 5, 5), (4, 1, 0, 5), (4, 2, 2, 5), (4, 2, 5, 5), (4, 4, 2, 5), (4, 5, 4, 5), (4, 5, 6, 5), (6, 5, 6, 5)]
  | 4, 5 => [(3, 0, 3, 3), (3, 1, 1, 3), (3, 1, 5, 3), (3, 2, 3, 3), (3, 3, 5, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 6, 6, 3), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 4, 6 => [(2, 0, 3, 1), (2, 0, 5, 1), (2, 1, 0, 1), (2, 2, 3, 1), (2, 2, 5, 1), (2, 4, 2, 1), (2, 5, 4, 1), (2, 5, 6, 1), (4, 3, 0, 3), (4, 6, 1, 3)]
  | 5, 0 => [(2, 3, 0, 1), (2, 6, 1, 1), (3, 0, 3, 4), (3, 1, 0, 4), (3, 1, 5, 4), (3, 2, 3, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 6, 4)]
  | 5, 1 => [(2, 0, 3, 2), (2, 1, 0, 2), (2, 1, 5, 2), (2, 2, 2, 2), (2, 3, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 5, 6, 2)]
  | 5, 2 => [(1, 0, 3, 0), (1, 1, 1, 0), (1, 1, 5, 0), (1, 2, 3, 0), (1, 3, 5, 0), (1, 4, 2, 0), (1, 5, 4, 0), (1, 6, 6, 0), (3, 3, 0, 2), (3, 6, 1, 2)]
  | 5, 3 => [(1, 0, 3, 5), (1, 1, 1, 5), (1, 1, 6, 5), (1, 2, 3, 5), (1, 3, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 6, 6, 5), (4, 0, 5, 1), (4, 1, 0, 1), (4, 1, 2, 1), (4, 2, 5, 1), (4, 3, 2, 1), (4, 4, 4, 1), (4, 5, 6, 1), (4, 6, 3, 1), (6, 0, 3, 5), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 5, 4 => [(4, 3, 0, 4), (4, 6, 1, 4), (5, 0, 5, 3), (5, 1, 0, 3), (5, 1, 2, 3), (5, 2, 4, 3), (5, 3, 2, 3), (5, 4, 4, 3), (5, 5, 6, 3), (5, 6, 3, 3)]
  | 5, 5 => [(0, 3, 0, 5), (0, 4, 0, 0), (0, 6, 1, 0), (0, 6, 2, 5), (4, 0, 3, 1), (4, 0, 5, 1), (4, 1, 0, 1), (4, 2, 2, 1), (4, 3, 4, 1), (4, 4, 2, 1), (4, 5, 4, 1), (4, 5, 6, 1)]
  | 5, 6 => [(3, 0, 4, 6), (3, 1, 1, 6), (3, 1, 6, 6), (3, 2, 3, 6), (3, 3, 5, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 6, 6), (5, 4, 0, 5), (5, 6, 1, 5)]
  | 6, 0 => [(1, 0, 3, 0), (1, 0, 5, 0), (1, 1, 0, 0), (1, 2, 3, 0), (1, 2, 5, 0), (1, 4, 2, 0), (1, 4, 4, 0), (1, 5, 6, 0), (2, 3, 0, 3), (2, 6, 1, 3)]
  | 6, 1 => [(1, 0, 4, 5), (1, 0, 6, 5), (1, 1, 1, 5), (1, 2, 3, 5), (1, 2, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 5, 6, 5), (5, 3, 0, 4), (5, 6, 1, 4), (6, 3, 0, 6), (6, 6, 1, 6)]
  | 6, 2 => [(0, 0, 3, 3), (0, 1, 0, 3), (0, 1, 5, 3), (0, 2, 2, 3), (0, 3, 4, 3), (0, 4, 2, 3), (0, 5, 4, 3), (0, 5, 6, 3), (3, 3, 0, 4), (3, 6, 1, 4), (4, 3, 0, 6), (4, 6, 1, 6)]
  | 6, 3 => [(0, 3, 0, 0), (0, 6, 1, 0), (6, 0, 3, 1), (6, 1, 0, 1), (6, 1, 5, 1), (6, 2, 2, 1), (6, 3, 5, 1), (6, 4, 2, 1), (6, 5, 4, 1), (6, 6, 6, 1)]
  | 6, 4 => [(3, 0, 4, 6), (3, 1, 1, 6), (3, 1, 6, 6), (3, 2, 3, 6), (3, 3, 5, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 6, 6), (5, 0, 0, 6), (5, 0, 5, 6), (5, 3, 0, 1), (5, 3, 4, 6), (5, 4, 2, 6), (5, 5, 0, 6), (5, 6, 1, 1)]
  | 6, 5 => [(1, 4, 0, 2), (1, 6, 1, 2), (3, 0, 3, 4), (3, 1, 0, 4), (3, 1, 5, 4), (3, 2, 2, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 6, 4)]
  | 6, 6 => [(2, 0, 3, 2), (2, 1, 1, 2), (2, 1, 5, 2), (2, 2, 3, 2), (2, 3, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 6, 6, 2)]
  | _, _ => []

private def func3684B1 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(5, 0, 3, 0), (5, 1, 0, 0), (5, 1, 5, 0), (5, 2, 2, 0), (5, 3, 5, 0), (5, 4, 2, 0), (5, 5, 4, 0), (5, 6, 6, 0), (6, 0, 3, 2), (6, 0, 5, 2), (6, 1, 0, 2), (6, 2, 2, 2), (6, 2, 5, 2), (6, 4, 2, 2), (6, 5, 4, 2), (6, 5, 6, 2)]
  | 0, 1 => [(1, 3, 0, 5), (1, 6, 1, 5), (2, 3, 0, 0), (2, 6, 1, 0), (5, 0, 4, 5), (5, 0, 6, 5), (5, 1, 1, 5), (5, 2, 3, 5), (5, 3, 5, 5), (5, 4, 2, 5), (5, 5, 4, 5), (5, 5, 6, 5)]
  | 0, 2 => [(4, 0, 4, 3), (4, 0, 6, 3), (4, 1, 1, 3), (4, 2, 3, 3), (4, 3, 5, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 5, 6, 3)]
  | 0, 3 => [(3, 0, 4, 1), (3, 1, 6, 1), (3, 2, 1, 1), (3, 2, 3, 1), (3, 3, 5, 1), (3, 4, 0, 1), (3, 4, 2, 1), (3, 5, 5, 1), (3, 6, 0, 1), (3, 6, 2, 1)]
  | 0, 4 => [(1, 0, 3, 1), (1, 1, 1, 1), (1, 1, 6, 1), (1, 2, 3, 1), (1, 3, 5, 1), (1, 4, 2, 1), (1, 5, 4, 1), (1, 6, 6, 1), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 0, 5 => [(0, 0, 3, 6), (0, 1, 0, 6), (0, 1, 5, 6), (0, 2, 2, 6), (0, 3, 4, 6), (0, 4, 2, 6), (0, 5, 4, 6), (0, 6, 6, 6), (4, 3, 0, 3), (4, 6, 1, 3)]
  | 0, 6 => [(0, 0, 5, 4), (0, 1, 0, 4), (0, 1, 2, 4), (0, 2, 5, 4), (0, 3, 0, 4), (0, 3, 2, 4), (0, 4, 4, 4), (0, 5, 1, 4), (0, 5, 6, 4), (0, 6, 3, 4), (1, 3, 0, 6), (1, 6, 1, 6)]
  | 1, 0 => [(0, 0, 3, 0), (0, 1, 0, 0), (0, 1, 5, 0), (0, 2, 2, 0), (0, 3, 4, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 6, 0)]
  | 1, 1 => [(0, 0, 4, 5), (0, 0, 6, 5), (0, 1, 1, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 5, 6, 5), (3, 3, 0, 2), (3, 6, 1, 2)]
  | 1, 2 => [(5, 0, 6, 1), (5, 1, 1, 1), (5, 1, 3, 1), (5, 2, 5, 1), (5, 4, 2, 1), (5, 4, 4, 1), (5, 5, 6, 1), (5, 6, 4, 1), (6, 0, 1, 3), (6, 0, 6, 3), (6, 1, 3, 3), (6, 2, 0, 3), (6, 2, 5, 3), (6, 3, 2, 3), (6, 4, 5, 3), (6, 5, 0, 3), (6, 5, 2, 3), (6, 6, 4, 3)]
  | 1, 3 => [(4, 0, 4, 6), (4, 1, 1, 6), (4, 1, 6, 6), (4, 2, 3, 6), (4, 3, 0, 3), (4, 3, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 6, 1, 3), (4, 6, 6, 6)]
  | 1, 4 => [(0, 3, 0, 5), (0, 6, 1, 5), (1, 3, 0, 0), (1, 6, 1, 0), (2, 0, 3, 6), (2, 1, 0, 6), (2, 1, 5, 6), (2, 2, 2, 6), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 6, 6)]
  | 1, 5 => [(2, 0, 3, 4), (2, 0, 5, 4), (2, 1, 0, 4), (2, 2, 2, 4), (2, 2, 4, 4), (2, 4, 2, 4), (2, 5, 4, 4), (2, 5, 6, 4), (5, 3, 0, 5), (5, 6, 1, 5)]
  | 1, 6 => [(1, 0, 5, 2), (1, 1, 0, 2), (1, 1, 2, 2), (1, 2, 5, 2), (1, 3, 2, 2), (1, 4, 4, 2), (1, 5, 6, 2), (1, 6, 3, 2), (2, 3, 0, 1), (2, 6, 1, 1)]
  | 2, 0 => [(0, 3, 0, 6), (0, 6, 1, 6), (2, 0, 4, 5), (2, 1, 1, 5), (2, 1, 6, 5), (2, 2, 3, 5), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 6, 5), (6, 3, 0, 4), (6, 6, 1, 4)]
  | 2, 1 => [(1, 0, 3, 3), (1, 1, 1, 3), (1, 1, 5, 3), (1, 2, 3, 3), (1, 3, 5, 3), (1, 4, 2, 3), (1, 5, 4, 3), (1, 6, 6, 3), (4, 4, 0, 4), (4, 6, 1, 4), (5, 3, 0, 6), (5, 6, 1, 6)]
  | 2, 2 => [(0, 0, 4, 1), (0, 1, 1, 1), (0, 1, 6, 1), (0, 2, 3, 1), (0, 3, 0, 5), (0, 3, 5, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 6, 1, 5), (0, 6, 6, 1), (1, 3, 0, 0), (1, 6, 1, 0)]
  | 2, 3 => [(5, 3, 0, 5), (5, 6, 1, 5), (6, 0, 4, 6), (6, 0, 6, 6), (6, 1, 1, 6), (6, 2, 3, 6), (6, 3, 5, 6), (6, 4, 2, 6), (6, 5, 4, 6), (6, 5, 6, 6)]
  | 2, 4 => [(2, 3, 0, 2), (2, 6, 1, 2), (4, 0, 3, 4), (4, 0, 5, 4), (4, 1, 0, 4), (4, 2, 3, 4), (4, 2, 5, 4), (4, 4, 2, 4), (4, 5, 4, 4), (4, 5, 6, 4), (6, 0, 3, 4), (6, 0, 5, 4), (6, 1, 0, 4), (6, 2, 2, 4), (6, 2, 5, 4), (6, 4, 2, 4), (6, 5, 4, 4), (6, 5, 6, 4)]
  | 2, 5 => [(3, 0, 5, 2), (3, 1, 0, 2), (3, 1, 3, 2), (3, 2, 5, 2), (3, 3, 2, 2), (3, 4, 4, 2), (3, 5, 6, 2), (3, 6, 3, 2)]
  | 2, 6 => [(2, 0, 3, 0), (2, 0, 5, 0), (2, 1, 0, 0), (2, 2, 3, 0), (2, 2, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 5, 6, 0), (3, 3, 0, 3), (3, 6, 1, 3)]
  | 3, 0 => [(1, 3, 0, 1), (1, 6, 1, 1), (3, 0, 3, 3), (3, 1, 1, 3), (3, 1, 5, 3), (3, 2, 3, 3), (3, 3, 5, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 6, 6, 3)]
  | 3, 1 => [(2, 0, 4, 1), (2, 1, 1, 1), (2, 1, 6, 1), (2, 2, 3, 1), (2, 3, 5, 1), (2, 4, 2, 1), (2, 5, 4, 1), (2, 6, 6, 1)]
  | 3, 2 => [(1, 0, 3, 6), (1, 1, 1, 6), (1, 1, 5, 6), (1, 2, 3, 6), (1, 3, 5, 6), (1, 4, 2, 6), (1, 5, 4, 6), (1, 6, 6, 6), (2, 3, 0, 2), (2, 6, 1, 2)]
  | 3, 3 => [(1, 0, 4, 4), (1, 1, 1, 4), (1, 1, 6, 4), (1, 2, 3, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4)]
  | 3, 4 => [(3, 3, 0, 4), (3, 6, 1, 4), (5, 0, 5, 2), (5, 1, 0, 2), (5, 1, 3, 2), (5, 2, 5, 2), (5, 3, 2, 2), (5, 4, 4, 2), (5, 5, 6, 2), (5, 6, 3, 2)]
  | 3, 5 => [(0, 3, 0, 0), (0, 6, 1, 0), (4, 0, 3, 0), (4, 0, 5, 0), (4, 1, 0, 0), (4, 2, 3, 0), (4, 2, 5, 0), (4, 4, 2, 0), (4, 5, 4, 0), (4, 5, 6, 0), (6, 3, 0, 5), (6, 6, 1, 5)]
  | 3, 6 => [(4, 0, 3, 5), (4, 0, 5, 5), (4, 1, 0, 5), (4, 2, 2, 5), (4, 2, 4, 5), (4, 3, 6, 5), (4, 4, 1, 5), (4, 5, 4, 5), (4, 5, 6, 5), (4, 6, 1, 5), (5, 3, 0, 0), (5, 6, 1, 0)]
  | 4, 0 => [(2, 3, 0, 3), (2, 6, 1, 3), (4, 0, 3, 1), (4, 1, 1, 1), (4, 1, 6, 1), (4, 2, 3, 1), (4, 3, 5, 1), (4, 4, 2, 1), (4, 5, 4, 1), (4, 6, 6, 1)]
  | 4, 1 => [(3, 0, 3, 6), (3, 1, 0, 6), (3, 1, 5, 6), (3, 2, 2, 6), (3, 3, 4, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 6, 6), (6, 3, 0, 6), (6, 6, 1, 6)]
  | 4, 2 => [(3, 0, 0, 4), (3, 0, 2, 4), (3, 1, 4, 4), (3, 2, 1, 4), (3, 2, 6, 4), (3, 3, 3, 4), (3, 4, 6, 4), (3, 5, 1, 4), (3, 5, 3, 4), (3, 6, 5, 4), (4, 3, 0, 6), (4, 6, 1, 6)]
  | 4, 3 => [(0, 3, 0, 0), (0, 6, 1, 0), (2, 0, 3, 2), (2, 1, 0, 2), (2, 1, 5, 2), (2, 2, 2, 2), (2, 3, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 6, 6, 2), (6, 3, 0, 5), (6, 6, 1, 5)]
  | 4, 4 => [(0, 0, 4, 2), (0, 1, 1, 2), (0, 1, 6, 2), (0, 2, 3, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (4, 3, 0, 6), (4, 6, 1, 6), (5, 3, 0, 1), (5, 6, 1, 1)]
  | 4, 5 => [(1, 3, 0, 2), (1, 6, 1, 2), (6, 0, 3, 0), (6, 0, 6, 5), (6, 1, 0, 0), (6, 1, 1, 5), (6, 1, 3, 5), (6, 1, 5, 0), (6, 2, 3, 0), (6, 2, 5, 5), (6, 3, 2, 5), (6, 3, 5, 0), (6, 4, 2, 0), (6, 4, 4, 5), (6, 5, 4, 0), (6, 6, 4, 5), (6, 6, 6, 0)]
  | 4, 6 => [(5, 0, 5, 3), (5, 1, 0, 3), (5, 1, 2, 3), (5, 2, 5, 3), (5, 4, 2, 3), (5, 4, 4, 3), (5, 5, 6, 3), (5, 6, 3, 3)]
  | 5, 0 => [(3, 3, 0, 5), (3, 6, 1, 5), (4, 4, 0, 0), (4, 6, 1, 0), (5, 0, 3, 6), (5, 1, 1, 6), (5, 1, 6, 6), (5, 2, 3, 6), (5, 3, 5, 6), (5, 4, 2, 6), (5, 5, 4, 6), (5, 6, 6, 6), (6, 0, 3, 1), (6, 0, 5, 1), (6, 1, 0, 1), (6, 2, 3, 1), (6, 2, 5, 1), (6, 4, 2, 1), (6, 5, 4, 1), (6, 5, 6, 1)]
  | 5, 1 => [(0, 3, 0, 1), (0, 6, 1, 1), (5, 0, 3, 4), (5, 0, 6, 4), (5, 1, 1, 4), (5, 2, 3, 4), (5, 3, 5, 4), (5, 4, 2, 4), (5, 5, 4, 4), (5, 5, 6, 4)]
  | 5, 2 => [(5, 3, 0, 1), (5, 6, 1, 1)]
  | 5, 3 => [(1, 3, 0, 2), (1, 6, 1, 2)]
  | 5, 4 => [(1, 0, 4, 0), (1, 1, 1, 0), (1, 1, 6, 0), (1, 2, 3, 0), (1, 3, 5, 0), (1, 4, 2, 0), (1, 5, 4, 0), (1, 6, 6, 0)]
  | 5, 5 => [(1, 0, 4, 5), (1, 1, 1, 5), (1, 1, 6, 5), (1, 2, 3, 5), (1, 3, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 6, 6, 5), (2, 3, 0, 6), (2, 4, 0, 4), (2, 6, 1, 4), (2, 6, 2, 6)]
  | 5, 6 => [(0, 0, 4, 3), (0, 1, 1, 3), (0, 1, 6, 3), (0, 2, 3, 3), (0, 3, 5, 3), (0, 4, 2, 3), (0, 5, 4, 3), (0, 6, 6, 3)]
  | 6, 0 => [(4, 0, 1, 2), (4, 0, 3, 2), (4, 1, 5, 2), (4, 2, 1, 2), (4, 2, 3, 2), (4, 3, 5, 2), (4, 4, 0, 2), (4, 5, 2, 2), (4, 5, 4, 2), (4, 6, 6, 2)]
  | 6, 1 => [(0, 3, 0, 3), (0, 6, 1, 3), (3, 0, 3, 0), (3, 1, 1, 0), (3, 1, 6, 0), (3, 2, 3, 0), (3, 3, 5, 0), (3, 4, 2, 0), (3, 5, 4, 0), (3, 6, 6, 0)]
  | 6, 2 => [(3, 0, 4, 5), (3, 0, 6, 5), (3, 1, 1, 5), (3, 2, 3, 5), (3, 2, 5, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 5, 6, 5)]
  | 6, 3 => [(1, 3, 0, 4), (1, 6, 1, 4), (2, 0, 3, 3), (2, 0, 5, 3), (2, 1, 0, 3), (2, 2, 3, 3), (2, 3, 0, 6), (2, 3, 5, 3), (2, 4, 2, 3), (2, 5, 4, 3), (2, 5, 6, 3), (2, 6, 1, 6)]
  | 6, 5 => [(3, 3, 0, 1), (3, 6, 1, 1), (5, 1, 3, 6), (5, 2, 1, 6), (5, 2, 6, 6), (5, 5, 5, 6), (5, 6, 3, 6), (6, 0, 4, 1), (6, 1, 1, 1), (6, 1, 6, 1), (6, 2, 3, 1), (6, 3, 5, 1), (6, 4, 2, 1), (6, 5, 4, 1), (6, 6, 6, 1)]
  | 6, 6 => [(5, 0, 4, 4), (5, 1, 1, 4), (5, 1, 6, 4), (5, 2, 3, 4), (5, 3, 5, 4), (5, 4, 2, 4), (5, 5, 4, 4), (5, 6, 6, 4), (6, 3, 0, 2), (6, 6, 1, 2)]
  | _, _ => []

private def func3684B2 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(2, 0, 3, 4), (2, 1, 0, 4), (2, 1, 5, 4), (2, 2, 2, 4), (2, 3, 4, 4), (2, 4, 2, 4), (2, 5, 4, 4), (2, 6, 6, 4), (5, 3, 0, 4), (5, 6, 1, 4), (6, 3, 0, 6), (6, 6, 1, 6)]
  | 0, 1 => [(1, 0, 4, 2), (1, 1, 1, 2), (1, 1, 6, 2), (1, 2, 3, 2), (1, 3, 5, 2), (1, 4, 2, 2), (1, 5, 4, 2), (1, 6, 6, 2), (3, 3, 0, 4), (3, 6, 1, 4), (4, 3, 0, 6), (4, 6, 1, 6)]
  | 0, 2 => [(0, 0, 4, 0), (0, 0, 6, 0), (0, 1, 2, 0), (0, 2, 4, 0), (0, 3, 1, 0), (0, 3, 6, 0), (0, 4, 3, 0), (0, 5, 0, 0), (0, 5, 5, 0), (0, 6, 2, 0), (6, 3, 0, 5), (6, 6, 1, 5)]
  | 0, 3 => [(0, 0, 4, 5), (0, 1, 1, 5), (0, 1, 6, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (4, 3, 0, 5), (4, 6, 2, 5), (5, 3, 0, 0), (5, 6, 2, 0)]
  | 0, 4 => [(1, 3, 0, 2), (1, 6, 1, 2), (4, 0, 4, 3), (4, 1, 1, 3), (4, 1, 6, 3), (4, 2, 3, 3), (4, 3, 5, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 6, 6, 3), (6, 0, 6, 3), (6, 1, 1, 3), (6, 2, 3, 3), (6, 2, 5, 3), (6, 4, 2, 3), (6, 4, 4, 3), (6, 5, 6, 3), (6, 6, 4, 3)]
  | 0, 5 => [(3, 0, 4, 1), (3, 1, 1, 1), (3, 1, 6, 1), (3, 2, 3, 1), (3, 3, 5, 1), (3, 4, 2, 1), (3, 5, 4, 1), (3, 6, 6, 1)]
  | 0, 6 => [(2, 0, 3, 6), (2, 1, 0, 6), (2, 1, 5, 6), (2, 2, 2, 6), (2, 3, 0, 3), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 1, 3), (2, 6, 6, 6)]
  | 1, 0 => [(0, 3, 0, 1), (0, 6, 1, 1), (3, 0, 3, 2), (3, 1, 0, 2), (3, 1, 5, 2), (3, 2, 2, 2), (3, 3, 5, 2), (3, 4, 2, 2), (3, 5, 4, 2), (3, 6, 6, 2)]
  | 1, 1 => [(2, 0, 4, 0), (2, 0, 6, 0), (2, 1, 1, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 5, 6, 0), (5, 3, 0, 1), (5, 6, 1, 1)]
  | 1, 2 => [(1, 4, 0, 2), (1, 6, 1, 2), (2, 0, 4, 5), (2, 1, 1, 5), (2, 1, 6, 5), (2, 2, 3, 5), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 6, 5)]
  | 1, 3 => [(1, 0, 4, 3), (1, 1, 1, 3), (1, 1, 6, 3), (1, 2, 3, 3), (1, 3, 5, 3), (1, 4, 2, 3), (1, 5, 4, 3), (1, 6, 6, 3)]
  | 1, 4 => [(2, 3, 0, 4), (2, 6, 1, 4), (5, 0, 4, 1), (5, 0, 6, 1), (5, 1, 1, 1), (5, 2, 3, 1), (5, 2, 5, 1), (5, 4, 2, 1), (5, 4, 4, 1), (5, 5, 6, 1)]
  | 1, 5 => [(4, 0, 4, 6), (4, 1, 1, 6), (4, 1, 6, 6), (4, 2, 3, 6), (4, 3, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 6, 6, 6), (6, 3, 0, 0), (6, 6, 1, 0)]
  | 1, 6 => [(3, 3, 0, 5), (3, 6, 1, 5), (4, 0, 3, 4), (4, 1, 1, 4), (4, 1, 6, 4), (4, 2, 3, 4), (4, 3, 0, 0), (4, 3, 5, 4), (4, 4, 2, 4), (4, 5, 4, 4), (4, 6, 1, 0), (4, 6, 6, 4)]
  | 2, 0 => [(1, 3, 0, 3), (1, 6, 1, 3), (4, 0, 6, 0), (4, 1, 1, 0), (4, 1, 3, 0), (4, 2, 5, 0), (4, 4, 2, 0), (4, 4, 4, 0), (4, 5, 6, 0), (4, 6, 4, 0)]
  | 2, 1 => [(4, 0, 4, 5), (4, 1, 1, 5), (4, 1, 6, 5), (4, 2, 3, 5), (4, 3, 5, 5), (4, 4, 2, 5), (4, 5, 4, 5), (4, 6, 6, 5)]
  | 2, 2 => [(2, 4, 0, 4), (2, 6, 1, 4), (3, 0, 3, 3), (3, 1, 0, 3), (3, 1, 5, 3), (3, 2, 2, 3), (3, 3, 0, 6), (3, 3, 5, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 6, 2, 6), (3, 6, 6, 3)]
  | 2, 3 => [(2, 0, 4, 1), (2, 1, 1, 1), (2, 1, 6, 1), (2, 2, 3, 1), (2, 3, 5, 1), (2, 4, 2, 1), (2, 5, 4, 1), (2, 6, 6, 1), (6, 3, 0, 0), (6, 6, 1, 0)]
  | 2, 4 => [(0, 0, 4, 1), (0, 1, 1, 1), (0, 1, 6, 1), (0, 2, 3, 1), (0, 3, 5, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 6, 6, 1), (4, 3, 0, 0), (4, 6, 1, 0)]
  | 2, 5 => [(0, 3, 0, 2), (0, 6, 1, 2), (6, 0, 5, 6), (6, 1, 0, 6), (6, 1, 2, 6), (6, 2, 5, 6), (6, 3, 2, 6), (6, 4, 4, 6), (6, 5, 6, 6), (6, 6, 3, 6)]
  | 2, 6 => [(5, 0, 0, 2), (5, 0, 5, 2), (5, 1, 2, 2), (5, 2, 4, 2), (5, 2, 6, 2), (5, 3, 1, 2), (5, 4, 3, 2), (5, 4, 5, 2), (5, 5, 0, 2), (5, 6, 3, 2), (6, 0, 3, 4), (6, 1, 1, 4), (6, 1, 5, 4), (6, 2, 3, 4), (6, 3, 5, 4), (6, 4, 2, 4), (6, 5, 4, 4), (6, 6, 6, 4)]
  | 3, 0 => [(2, 4, 0, 5), (2, 6, 1, 5), (3, 3, 0, 0), (3, 6, 1, 0), (6, 0, 3, 0), (6, 0, 5, 0), (6, 1, 0, 0), (6, 2, 3, 0), (6, 2, 5, 0), (6, 4, 2, 0), (6, 4, 4, 0), (6, 5, 6, 0)]
  | 3, 1 => [(5, 0, 4, 3), (5, 1, 1, 3), (5, 1, 6, 3), (5, 2, 3, 3), (5, 3, 5, 3), (5, 4, 2, 3), (5, 5, 4, 3), (5, 6, 6, 3), (6, 3, 0, 1), (6, 6, 1, 1)]
  | 3, 2 => [(4, 0, 1, 1), (4, 0, 6, 1), (4, 1, 3, 1), (4, 2, 6, 1), (4, 3, 1, 1), (4, 3, 3, 1), (4, 4, 5, 1), (4, 5, 0, 1), (4, 5, 2, 1), (4, 6, 4, 1)]
  | 3, 3 => [(0, 4, 0, 2), (0, 6, 1, 2), (3, 0, 6, 6), (3, 1, 1, 6), (3, 1, 3, 6), (3, 2, 5, 6), (3, 3, 2, 6), (3, 4, 4, 6), (3, 5, 6, 6), (3, 6, 4, 6)]
  | 3, 4 => [(1, 0, 3, 6), (1, 1, 0, 6), (1, 1, 5, 6), (1, 2, 2, 6), (1, 3, 5, 6), (1, 4, 2, 6), (1, 5, 4, 6), (1, 6, 6, 6), (5, 3, 0, 3), (5, 6, 1, 3)]
  | 3, 5 => [(1, 0, 2, 4), (1, 1, 4, 4), (1, 1, 6, 4), (1, 2, 1, 4), (1, 3, 3, 4), (1, 3, 5, 4), (1, 4, 0, 4), (1, 5, 3, 4), (1, 6, 0, 4), (1, 6, 5, 4), (2, 3, 0, 6), (2, 6, 1, 6)]
  | 3, 6 => [(0, 0, 3, 2), (0, 0, 5, 2), (0, 1, 0, 2), (0, 2, 3, 2), (0, 2, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 5, 6, 2)]
  | 4, 0 => [(0, 0, 4, 5), (0, 1, 1, 5), (0, 1, 6, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (4, 3, 0, 2), (4, 6, 1, 2)]
  | 4, 1 => [(0, 0, 0, 3), (0, 0, 5, 3), (0, 1, 2, 3), (0, 2, 4, 3), (0, 2, 6, 3), (0, 3, 1, 3), (0, 4, 4, 3), (0, 4, 6, 3), (0, 5, 1, 3), (0, 6, 3, 3)]
  | 4, 2 => [(5, 0, 4, 6), (5, 1, 1, 6), (5, 1, 6, 6), (5, 2, 3, 6), (5, 3, 0, 3), (5, 3, 5, 6), (5, 4, 2, 6), (5, 5, 4, 6), (5, 6, 1, 3), (5, 6, 6, 6), (6, 0, 3, 1), (6, 1, 1, 1), (6, 1, 6, 1), (6, 2, 3, 1), (6, 3, 5, 1), (6, 4, 2, 1), (6, 5, 4, 1), (6, 6, 6, 1)]
  | 4, 3 => [(1, 4, 0, 4), (1, 6, 1, 4), (2, 3, 0, 6), (2, 6, 1, 6), (5, 0, 4, 4), (5, 1, 1, 4), (5, 1, 6, 4), (5, 2, 3, 4), (5, 3, 5, 4), (5, 4, 2, 4), (5, 5, 4, 4), (5, 6, 6, 4)]
  | 4, 4 => [(3, 0, 3, 4), (3, 1, 1, 4), (3, 1, 6, 4), (3, 2, 3, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 6, 4)]
  | 4, 5 => [(2, 0, 3, 2), (2, 0, 5, 2), (2, 1, 0, 2), (2, 2, 3, 2), (2, 2, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 5, 6, 2), (3, 3, 0, 1), (3, 6, 1, 1)]
  | 4, 6 => [(1, 0, 6, 0), (1, 1, 1, 0), (1, 1, 3, 0), (1, 2, 5, 0), (1, 3, 2, 0), (1, 4, 4, 0), (1, 5, 6, 0), (1, 6, 4, 0), (6, 3, 0, 2), (6, 6, 1, 2)]
  | 5, 0 => [(2, 0, 4, 3), (2, 0, 6, 3), (2, 1, 1, 3), (2, 2, 3, 3), (2, 2, 5, 3), (2, 4, 2, 3), (2, 4, 4, 3), (2, 5, 6, 3), (5, 3, 0, 4), (5, 6, 1, 4)]
  | 5, 1 => [(1, 0, 3, 1), (1, 1, 1, 1), (1, 1, 6, 1), (1, 2, 3, 1), (1, 3, 0, 5), (1, 3, 5, 1), (1, 4, 2, 1), (1, 5, 4, 1), (1, 6, 1, 5), (1, 6, 6, 1), (2, 4, 0, 0), (2, 6, 1, 0)]
  | 5, 2 => [(0, 0, 4, 6), (0, 1, 1, 6), (0, 1, 6, 6), (0, 2, 3, 6), (0, 3, 5, 6), (0, 4, 2, 6), (0, 5, 4, 6), (0, 5, 6, 6), (4, 0, 3, 2), (4, 0, 5, 2), (4, 1, 0, 2), (4, 2, 3, 2), (4, 2, 5, 2), (4, 4, 2, 2), (4, 4, 4, 2), (4, 5, 6, 2)]
  | 5, 3 => [(0, 0, 4, 4), (0, 1, 1, 4), (0, 1, 6, 4), (0, 2, 3, 4), (0, 3, 5, 4), (0, 4, 2, 4), (0, 5, 4, 4), (0, 6, 6, 4), (3, 0, 5, 0), (3, 1, 0, 0), (3, 1, 2, 0), (3, 2, 5, 0), (3, 3, 0, 1), (3, 3, 2, 0), (3, 4, 4, 0), (3, 5, 6, 0), (3, 6, 1, 1), (3, 6, 3, 0)]
  | 5, 4 => [(4, 0, 3, 2), (4, 0, 5, 2), (4, 1, 0, 2), (4, 2, 3, 2), (4, 2, 5, 2), (4, 4, 2, 2), (4, 5, 4, 2), (4, 5, 6, 2), (6, 3, 0, 3), (6, 6, 2, 3)]
  | 5, 5 => [(3, 0, 6, 0), (3, 1, 1, 0), (3, 2, 3, 0), (3, 2, 5, 0), (3, 4, 2, 0), (3, 4, 4, 0), (3, 5, 6, 0), (3, 6, 4, 0), (4, 3, 0, 3), (4, 6, 1, 3)]
  | 5, 6 => [(0, 3, 0, 6), (0, 4, 0, 4), (0, 6, 1, 6), (0, 6, 2, 4), (3, 0, 4, 5), (3, 1, 1, 5), (3, 1, 6, 5), (3, 2, 3, 5), (3, 3, 5, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 6, 6, 5)]
  | 6, 0 => [(0, 0, 4, 6), (0, 0, 6, 6), (0, 1, 1, 6), (0, 2, 3, 6), (0, 2, 5, 6), (0, 4, 2, 6), (0, 4, 4, 6), (0, 5, 6, 6)]
  | 6, 1 => [(0, 0, 4, 4), (0, 0, 6, 4), (0, 1, 1, 4), (0, 2, 3, 4), (0, 2, 5, 4), (0, 4, 2, 4), (0, 4, 4, 4), (0, 5, 6, 4), (2, 3, 0, 2), (2, 6, 1, 2)]
  | 6, 2 => [(5, 0, 4, 0), (5, 1, 1, 0), (5, 1, 6, 0), (5, 2, 3, 0), (5, 3, 0, 3), (5, 3, 5, 0), (5, 4, 2, 0), (5, 5, 4, 0), (5, 6, 1, 3), (5, 6, 6, 0), (6, 0, 5, 2), (6, 1, 0, 2), (6, 2, 2, 2), (6, 2, 4, 2), (6, 4, 2, 2), (6, 4, 4, 2), (6, 5, 6, 2), (6, 6, 3, 2)]
  | 6, 3 => [(3, 3, 0, 3), (3, 6, 1, 3), (5, 0, 4, 5), (5, 1, 1, 5), (5, 1, 6, 5), (5, 2, 3, 5), (5, 3, 5, 5), (5, 4, 2, 5), (5, 5, 4, 5), (5, 6, 6, 5)]
  | 6, 4 => [(0, 4, 0, 0), (0, 6, 1, 0), (3, 1, 1, 5), (3, 1, 5, 5), (3, 2, 3, 5), (3, 3, 5, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 6, 6, 5), (6, 4, 0, 5), (6, 6, 1, 5)]
  | 6, 5 => [(2, 0, 3, 3), (2, 1, 1, 3), (2, 1, 5, 3), (2, 2, 3, 3), (2, 3, 5, 3), (2, 4, 2, 3), (2, 5, 4, 3), (2, 6, 6, 3), (4, 4, 0, 5), (4, 6, 1, 5), (5, 4, 0, 0), (5, 6, 1, 0)]
  | 6, 6 => [(1, 0, 4, 1), (1, 1, 1, 1), (1, 1, 6, 1), (1, 2, 3, 1), (1, 3, 0, 1), (1, 3, 5, 1), (1, 4, 3, 1), (1, 5, 5, 1), (1, 6, 0, 1), (1, 6, 2, 1)]
  | _, _ => []

private def func3684B3 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0, 3, 0, 3), (0, 6, 2, 3), (4, 0, 5, 6), (4, 1, 0, 6), (4, 1, 3, 6), (4, 2, 5, 6), (4, 3, 2, 6), (4, 4, 4, 6), (4, 5, 6, 6), (4, 6, 3, 6)]
  | 0, 1 => [(4, 0, 3, 4), (4, 1, 0, 4), (4, 1, 5, 4), (4, 2, 2, 4), (4, 3, 5, 4), (4, 4, 2, 4), (4, 5, 4, 4), (4, 6, 6, 4)]
  | 0, 2 => [(1, 3, 0, 4), (1, 6, 1, 4), (2, 3, 0, 6), (2, 6, 1, 6), (3, 0, 4, 2), (3, 0, 6, 2), (3, 1, 1, 2), (3, 2, 3, 2), (3, 2, 5, 2), (3, 4, 2, 2), (3, 4, 4, 2), (3, 5, 6, 2)]
  | 0, 3 => [(2, 0, 3, 0), (2, 1, 0, 0), (2, 1, 5, 0), (2, 2, 2, 0), (2, 3, 4, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0)]
  | 0, 4 => [(0, 0, 4, 0), (0, 1, 1, 0), (0, 1, 6, 0), (0, 2, 3, 0), (0, 3, 5, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 6, 0), (3, 4, 0, 0), (3, 6, 1, 0)]
  | 0, 5 => [(0, 0, 4, 5), (0, 1, 1, 5), (0, 1, 6, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (6, 3, 0, 2), (6, 6, 1, 2)]
  | 0, 6 => [(4, 3, 0, 2), (4, 6, 1, 2), (5, 0, 3, 1), (5, 1, 0, 1), (5, 1, 5, 1), (5, 2, 3, 1), (5, 3, 5, 1), (5, 4, 2, 1), (5, 5, 4, 1), (5, 6, 6, 1), (6, 0, 6, 3), (6, 1, 1, 3), (6, 1, 3, 3), (6, 2, 5, 3), (6, 4, 2, 3), (6, 4, 4, 3), (6, 5, 6, 3), (6, 6, 4, 3)]
  | 1, 0 => [(1, 4, 0, 5), (1, 6, 1, 5), (2, 3, 0, 0), (2, 6, 1, 0), (6, 0, 4, 6), (6, 0, 6, 6), (6, 1, 1, 6), (6, 2, 3, 6), (6, 3, 5, 6), (6, 4, 2, 6), (6, 5, 4, 6), (6, 5, 6, 6)]
  | 1, 1 => [(5, 0, 3, 2), (5, 1, 0, 2), (5, 1, 5, 2), (5, 2, 2, 2), (5, 3, 5, 2), (5, 4, 2, 2), (5, 5, 4, 2), (5, 6, 6, 2), (6, 0, 4, 4), (6, 1, 1, 4), (6, 1, 6, 4), (6, 2, 3, 4), (6, 3, 5, 4), (6, 4, 2, 4), (6, 5, 4, 4), (6, 6, 6, 4)]
  | 1, 2 => [(3, 3, 0, 1), (3, 6, 1, 1), (4, 0, 6, 0), (4, 1, 1, 0), (4, 1, 3, 0), (4, 2, 5, 0), (4, 3, 2, 0), (4, 4, 4, 0), (4, 5, 6, 0), (4, 6, 4, 0)]
  | 1, 3 => [(4, 0, 0, 5), (4, 0, 5, 5), (4, 1, 3, 5), (4, 3, 4, 5), (4, 4, 2, 5), (4, 5, 0, 5), (4, 5, 5, 5), (6, 3, 0, 2), (6, 6, 2, 2)]
  | 1, 4 => [(2, 0, 4, 5), (2, 1, 1, 5), (2, 1, 6, 5), (2, 2, 3, 5), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 6, 5), (4, 3, 0, 2), (4, 6, 2, 2)]
  | 1, 5 => [(0, 3, 0, 4), (0, 6, 1, 4), (1, 0, 5, 3), (1, 1, 0, 3), (1, 1, 2, 3), (1, 2, 4, 3), (1, 4, 0, 6), (1, 4, 2, 3), (1, 4, 4, 3), (1, 5, 6, 3), (1, 6, 1, 6), (1, 6, 3, 3), (5, 3, 0, 4), (5, 6, 1, 4)]
  | 1, 6 => [(0, 0, 3, 1), (0, 0, 5, 1), (0, 1, 0, 1), (0, 2, 2, 1), (0, 3, 5, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 5, 6, 1)]
  | 2, 0 => [(1, 0, 3, 4), (1, 1, 1, 4), (1, 1, 5, 4), (1, 2, 3, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4), (3, 3, 0, 2), (3, 6, 1, 2)]
  | 2, 1 => [(0, 0, 3, 2), (0, 1, 1, 2), (0, 1, 5, 2), (0, 2, 3, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 2, 2 => [(4, 3, 0, 3), (4, 6, 1, 3), (6, 0, 3, 0), (6, 0, 5, 0), (6, 1, 0, 0), (6, 2, 2, 0), (6, 3, 4, 0), (6, 4, 2, 0), (6, 5, 4, 0), (6, 5, 6, 0)]
  | 2, 3 => [(0, 4, 0, 4), (0, 6, 1, 4), (1, 4, 0, 6), (1, 6, 1, 6), (5, 0, 4, 3), (5, 1, 1, 3), (5, 1, 6, 3), (5, 2, 1, 5), (5, 2, 3, 3), (5, 2, 6, 5), (5, 3, 5, 3), (5, 4, 2, 3), (5, 5, 4, 3), (5, 6, 3, 5), (5, 6, 6, 3)]
  | 2, 4 => [(3, 0, 4, 3), (3, 1, 1, 3), (3, 1, 6, 3), (3, 2, 3, 3), (3, 3, 5, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 5, 6, 3)]
  | 2, 5 => [(2, 0, 5, 1), (2, 1, 0, 1), (2, 1, 2, 1), (2, 2, 4, 1), (2, 3, 6, 1), (2, 4, 1, 1), (2, 4, 4, 1), (2, 5, 6, 1), (2, 6, 1, 1), (2, 6, 3, 1)]
  | 2, 6 => [(1, 0, 3, 6), (1, 1, 1, 6), (1, 1, 5, 6), (1, 2, 3, 6), (1, 3, 5, 6), (1, 4, 2, 6), (1, 5, 4, 6), (1, 6, 6, 6)]
  | 3, 0 => [(2, 0, 3, 2), (2, 1, 0, 2), (2, 1, 5, 2), (2, 2, 2, 2), (2, 3, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 6, 6, 2), (4, 3, 0, 4), (4, 6, 1, 4), (5, 3, 0, 6), (5, 6, 1, 6)]
  | 3, 1 => [(0, 3, 0, 5), (0, 6, 1, 5), (1, 0, 2, 0), (1, 0, 4, 0), (1, 1, 0, 0), (1, 2, 2, 0), (1, 2, 4, 0), (1, 3, 6, 0), (1, 4, 1, 0), (1, 5, 3, 0), (1, 5, 5, 0), (1, 6, 0, 0)]
  | 3, 2 => [(0, 0, 4, 5), (0, 1, 1, 5), (0, 1, 6, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (5, 4, 0, 5), (5, 6, 1, 5)]
  | 3, 3 => [(0, 0, 3, 3), (0, 1, 5, 3), (0, 2, 0, 3), (0, 2, 2, 3), (0, 3, 4, 3), (0, 4, 2, 3), (0, 5, 4, 3), (0, 6, 6, 3), (2, 3, 0, 1), (2, 6, 1, 1)]
  | 3, 4 => [(4, 0, 3, 1), (4, 1, 0, 1), (4, 1, 5, 1), (4, 2, 2, 1), (4, 3, 4, 1), (4, 4, 2, 1), (4, 5, 4, 1), (4, 6, 6, 1)]
  | 3, 5 => [(3, 0, 4, 6), (3, 1, 1, 6), (3, 1, 6, 6), (3, 2, 3, 6), (3, 3, 0, 3), (3, 3, 5, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 1, 3), (3, 6, 6, 6)]
  | 3, 6 => [(0, 3, 0, 6), (0, 6, 1, 6), (3, 0, 3, 4), (3, 1, 0, 4), (3, 1, 5, 4), (3, 2, 3, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 6, 4), (6, 4, 0, 4), (6, 6, 1, 4)]
  | 4, 0 => [(3, 0, 4, 0), (3, 1, 1, 0), (3, 1, 6, 0), (3, 2, 3, 0), (3, 3, 5, 0), (3, 4, 2, 0), (3, 5, 4, 0), (3, 6, 6, 0)]
  | 4, 1 => [(2, 0, 3, 5), (2, 1, 1, 5), (2, 1, 6, 5), (2, 2, 3, 5), (2, 3, 0, 2), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 1, 2), (2, 6, 6, 5)]
  | 4, 2 => [(2, 0, 4, 3), (2, 1, 1, 3), (2, 1, 6, 3), (2, 2, 3, 3), (2, 3, 5, 3), (2, 4, 2, 3), (2, 5, 4, 3), (2, 6, 6, 3)]
  | 4, 3 => [(1, 0, 3, 1), (1, 1, 1, 1), (1, 1, 5, 1), (1, 2, 3, 1), (1, 3, 5, 1), (1, 4, 2, 1), (1, 5, 4, 1), (1, 6, 6, 1), (3, 3, 0, 3), (3, 6, 1, 3)]
  | 4, 4 => [(0, 4, 0, 0), (0, 6, 1, 0), (5, 0, 3, 6), (5, 1, 1, 6), (5, 1, 5, 6), (5, 2, 3, 6), (5, 3, 5, 6), (5, 4, 2, 6), (5, 5, 4, 6), (5, 6, 6, 6), (6, 1, 3, 1), (6, 2, 1, 1), (6, 2, 6, 1), (6, 4, 0, 5), (6, 4, 2, 1), (6, 5, 5, 1), (6, 6, 1, 5), (6, 6, 3, 1)]
  | 4, 5 => [(4, 4, 0, 5), (4, 6, 1, 5), (5, 0, 4, 4), (5, 1, 1, 4), (5, 1, 6, 4), (5, 2, 3, 4), (5, 3, 5, 4), (5, 4, 0, 0), (5, 4, 2, 4), (5, 5, 4, 4), (5, 6, 1, 0), (5, 6, 6, 4)]
  | 4, 6 => [(1, 3, 0, 1), (1, 6, 1, 1), (4, 0, 4, 2), (4, 1, 1, 2), (4, 1, 6, 2), (4, 2, 3, 2), (4, 3, 5, 2), (4, 4, 2, 2), (4, 5, 4, 2), (4, 6, 6, 2)]
  | 5, 0 => [(5, 0, 0, 6), (5, 3, 4, 6), (5, 5, 0, 6), (5, 5, 5, 6)]
  | 5, 1 => [(3, 3, 0, 4), (3, 6, 1, 4), (4, 0, 4, 4), (4, 0, 6, 4), (4, 1, 1, 4), (4, 2, 3, 4), (4, 2, 5, 4), (4, 3, 0, 6), (4, 4, 2, 4), (4, 5, 4, 4), (4, 5, 6, 4), (4, 6, 2, 6)]
  | 5, 2 => [(0, 3, 0, 0), (0, 6, 1, 0), (6, 3, 0, 5), (6, 6, 2, 5)]
  | 5, 3 => [(4, 3, 0, 5), (4, 6, 1, 5), (5, 4, 0, 0), (5, 6, 1, 0)]
  | 5, 4 => [(0, 0, 4, 6), (0, 1, 1, 6), (0, 1, 6, 6), (0, 2, 3, 6), (0, 3, 5, 6), (0, 4, 2, 6), (0, 5, 4, 6), (0, 6, 6, 6), (1, 3, 0, 2), (1, 6, 1, 2), (6, 0, 0, 2), (6, 0, 5, 2), (6, 3, 4, 2), (6, 5, 0, 2)]
  | 5, 5 => [(0, 0, 4, 4), (0, 1, 1, 4), (0, 1, 6, 4), (0, 2, 3, 4), (0, 3, 5, 4), (0, 4, 2, 4), (0, 5, 4, 4), (0, 6, 6, 4)]
  | 5, 6 => [(2, 3, 0, 3), (2, 6, 1, 3), (5, 0, 5, 0), (5, 1, 3, 0), (5, 2, 1, 0), (5, 2, 6, 0), (5, 4, 2, 0), (5, 6, 3, 0), (6, 0, 4, 2), (6, 1, 1, 2), (6, 1, 6, 2), (6, 2, 3, 2), (6, 3, 5, 2), (6, 4, 2, 2), (6, 5, 4, 2), (6, 6, 6, 2)]
  | 6, 0 => [(3, 0, 3, 1), (3, 1, 0, 1), (3, 1, 5, 1), (3, 2, 2, 1), (3, 3, 4, 1), (3, 4, 2, 1), (3, 5, 4, 1), (3, 6, 6, 1), (6, 4, 0, 1), (6, 6, 1, 1)]
  | 6, 1 => [(2, 0, 3, 6), (2, 1, 1, 6), (2, 1, 6, 6), (2, 2, 3, 6), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 6, 6), (4, 3, 0, 1), (4, 6, 1, 1)]
  | 6, 2 => [(0, 3, 0, 2), (0, 6, 1, 2), (2, 0, 3, 4), (2, 1, 0, 4), (2, 1, 5, 4), (2, 2, 2, 4), (2, 3, 5, 4), (2, 4, 2, 4), (2, 5, 4, 4), (2, 5, 6, 4)]
  | 6, 3 => [(1, 0, 3, 2), (1, 1, 0, 2), (1, 1, 5, 2), (1, 2, 2, 2), (1, 3, 4, 2), (1, 4, 2, 2), (1, 5, 4, 2), (1, 6, 6, 2)]
  | 6, 4 => [(1, 4, 0, 4), (1, 6, 1, 4), (2, 0, 3, 5), (5, 0, 4, 0), (5, 1, 1, 0), (5, 1, 6, 0), (5, 2, 3, 0), (5, 3, 5, 0), (5, 4, 2, 0), (5, 5, 4, 0), (5, 6, 6, 0)]
  | 6, 5 => [(5, 0, 4, 5), (5, 1, 1, 5), (5, 1, 6, 5), (5, 2, 3, 5), (5, 3, 5, 5), (5, 4, 2, 5), (5, 5, 4, 5), (5, 6, 6, 5)]
  | 6, 6 => [(2, 3, 0, 5), (2, 6, 1, 5), (3, 3, 0, 0), (3, 6, 1, 0), (4, 0, 4, 3), (4, 0, 6, 3), (4, 1, 1, 3), (4, 2, 3, 3), (4, 3, 5, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 5, 6, 3)]
  | _, _ => []

private def func3684B4 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(1, 0, 4, 4), (1, 1, 1, 4), (1, 1, 6, 4), (1, 2, 3, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4)]
  | 0, 1 => [(0, 0, 4, 2), (0, 1, 1, 2), (0, 1, 6, 2), (0, 2, 3, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (3, 3, 0, 3), (3, 6, 1, 3)]
  | 0, 2 => [(0, 4, 0, 6), (0, 6, 1, 6), (6, 0, 4, 0), (6, 1, 1, 0), (6, 1, 6, 0), (6, 2, 3, 0), (6, 3, 0, 4), (6, 3, 5, 0), (6, 4, 2, 0), (6, 5, 4, 0), (6, 6, 2, 4), (6, 6, 6, 0)]
  | 0, 3 => [(4, 3, 0, 4), (4, 6, 2, 4), (5, 0, 0, 3), (5, 0, 5, 3), (5, 3, 0, 6), (5, 3, 4, 3), (5, 5, 0, 3), (5, 6, 2, 6), (6, 0, 4, 5), (6, 1, 1, 5), (6, 1, 6, 5), (6, 2, 3, 5), (6, 3, 5, 5), (6, 4, 2, 5), (6, 5, 4, 5), (6, 6, 6, 5)]
  | 0, 4 => [(1, 4, 0, 1), (1, 6, 1, 1), (3, 0, 4, 3), (3, 1, 1, 3), (3, 1, 6, 3), (3, 2, 3, 3), (3, 3, 5, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 6, 6, 3)]
  | 0, 5 => [(2, 0, 3, 0), (2, 1, 0, 0), (2, 1, 5, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0)]
  | 0, 6 => [(2, 3, 0, 2), (2, 6, 1, 2)]
  | 1, 0 => [(0, 3, 0, 0), (0, 6, 1, 0), (2, 0, 3, 2), (2, 0, 6, 2), (2, 1, 1, 2), (2, 2, 3, 2), (2, 2, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 5, 6, 2), (6, 3, 0, 5), (6, 6, 1, 5)]
  | 1, 1 => [(1, 0, 3, 0), (1, 1, 0, 0), (1, 1, 5, 0), (1, 2, 2, 0), (1, 3, 4, 0), (1, 4, 2, 0), (1, 5, 4, 0), (1, 6, 6, 0), (4, 3, 0, 5), (4, 6, 1, 5), (5, 3, 0, 0), (5, 6, 1, 0)]
  | 1, 2 => [(1, 0, 3, 5), (1, 1, 0, 5), (1, 1, 5, 5), (1, 2, 3, 5), (1, 3, 0, 1), (1, 3, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 6, 1, 1), (1, 6, 6, 5)]
  | 1, 3 => [(0, 0, 4, 3), (0, 1, 1, 3), (0, 1, 6, 3), (0, 2, 3, 3), (0, 3, 5, 3), (0, 4, 2, 3), (0, 5, 4, 3), (0, 6, 6, 3)]
  | 1, 4 => [(2, 3, 0, 3), (2, 6, 1, 3), (4, 0, 4, 1), (4, 1, 1, 1), (4, 1, 6, 1), (4, 2, 3, 1), (4, 3, 5, 1), (4, 4, 2, 1), (4, 5, 4, 1), (4, 6, 6, 1)]
  | 1, 5 => [(4, 0, 4, 6), (4, 1, 1, 6), (4, 1, 6, 6), (4, 2, 3, 6), (4, 3, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 6, 6, 6), (6, 3, 0, 6), (6, 6, 2, 6)]
  | 1, 6 => [(3, 0, 4, 4), (3, 1, 1, 4), (3, 1, 6, 4), (3, 2, 3, 4), (3, 3, 0, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 0, 4), (3, 6, 2, 4), (4, 3, 0, 6), (4, 6, 1, 6)]
  | 2, 0 => [(1, 3, 0, 2), (1, 6, 1, 2), (3, 0, 3, 0), (3, 1, 0, 0), (3, 1, 5, 0), (3, 2, 3, 0), (3, 3, 5, 0), (3, 4, 2, 0), (3, 5, 4, 0), (3, 6, 6, 0)]
  | 2, 1 => [(3, 0, 3, 5), (3, 1, 0, 5), (3, 1, 5, 5), (3, 2, 2, 5), (3, 3, 4, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 6, 6, 5)]
  | 2, 2 => [(2, 0, 5, 3), (2, 1, 0, 3), (2, 2, 2, 3), (2, 2, 4, 3), (2, 3, 6, 3), (2, 4, 1, 3), (2, 4, 4, 3), (2, 5, 6, 3), (2, 6, 1, 3), (2, 6, 3, 3)]
  | 2, 3 => [(1, 0, 3, 1), (1, 1, 1, 1), (1, 1, 6, 1), (1, 2, 3, 1), (1, 3, 5, 1), (1, 4, 2, 1), (1, 5, 4, 1), (1, 5, 6, 1)]
  | 2, 4 => [(3, 3, 0, 5), (3, 6, 2, 5), (4, 4, 0, 0), (4, 6, 1, 0), (6, 0, 0, 6), (6, 0, 4, 1), (6, 1, 1, 1), (6, 1, 6, 1), (6, 2, 3, 1), (6, 3, 5, 1), (6, 4, 2, 1), (6, 5, 0, 6), (6, 5, 4, 1), (6, 5, 5, 6), (6, 6, 6, 1)]
  | 2, 5 => [(0, 3, 0, 1), (0, 6, 1, 1), (5, 0, 3, 4), (5, 1, 0, 4), (5, 1, 5, 4), (5, 2, 2, 4), (5, 3, 4, 4), (5, 4, 2, 4), (5, 5, 4, 4), (5, 6, 6, 4)]
  | 2, 6 => [(4, 0, 6, 2), (4, 1, 1, 2), (4, 1, 3, 2), (4, 2, 5, 2), (4, 4, 2, 2), (4, 4, 4, 2), (4, 5, 6, 2), (4, 6, 4, 2), (5, 3, 0, 1), (5, 6, 1, 1)]
  | 3, 0 => [(2, 3, 0, 4), (2, 6, 1, 4), (3, 4, 0, 6), (3, 6, 1, 6), (5, 0, 4, 5), (5, 1, 1, 5), (5, 1, 6, 5), (5, 2, 3, 5), (5, 3, 5, 5), (5, 4, 2, 5), (5, 5, 4, 5), (5, 6, 6, 5)]
  | 3, 1 => [(4, 0, 3, 3), (4, 0, 5, 3), (4, 1, 0, 3), (4, 2, 2, 3), (4, 3, 4, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 5, 6, 3)]
  | 3, 2 => [(3, 0, 5, 1), (3, 1, 0, 1), (3, 1, 3, 1), (3, 2, 5, 1), (3, 3, 2, 1), (3, 4, 0, 5), (3, 4, 4, 1), (3, 5, 6, 1), (3, 6, 1, 5), (3, 6, 3, 1), (4, 3, 0, 0), (4, 6, 1, 0), (6, 3, 0, 0), (6, 6, 1, 0)]
  | 3, 3 => [(2, 0, 4, 6), (2, 1, 1, 6), (2, 1, 6, 6), (2, 2, 3, 6), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 6, 6)]
  | 3, 4 => [(0, 0, 5, 6), (0, 1, 3, 6), (0, 2, 1, 6), (0, 2, 6, 6), (0, 3, 4, 6), (0, 4, 2, 6), (0, 6, 3, 6), (5, 4, 0, 2), (5, 6, 1, 2)]
  | 3, 5 => [(0, 0, 3, 4), (0, 1, 1, 4), (0, 1, 5, 4), (0, 2, 3, 4), (0, 3, 5, 4), (0, 4, 2, 4), (0, 5, 4, 4), (0, 6, 6, 4), (1, 4, 0, 3), (1, 6, 1, 3)]
  | 3, 6 => [(5, 0, 3, 0), (5, 1, 1, 0), (5, 1, 6, 0), (5, 2, 3, 0), (5, 3, 5, 0), (5, 4, 2, 0), (5, 5, 4, 0), (5, 6, 6, 0), (6, 0, 3, 2), (6, 1, 1, 2), (6, 1, 6, 2), (6, 2, 3, 2), (6, 3, 5, 2), (6, 4, 2, 2), (6, 5, 4, 2), (6, 6, 6, 2)]
  | 4, 0 => [(0, 0, 3, 5), (0, 1, 0, 5), (0, 1, 5, 5), (0, 2, 3, 5), (0, 3, 5, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (4, 4, 0, 1), (4, 6, 1, 1), (6, 4, 0, 1), (6, 6, 1, 1)]
  | 4, 1 => [(5, 0, 3, 1), (5, 1, 1, 1), (5, 1, 6, 1), (5, 2, 3, 1), (5, 3, 5, 1), (5, 4, 2, 1), (5, 5, 4, 1), (5, 6, 6, 1), (6, 0, 4, 3), (6, 1, 1, 3), (6, 1, 6, 3), (6, 2, 3, 3), (6, 3, 5, 3), (6, 4, 2, 3), (6, 5, 4, 3), (6, 6, 6, 3)]
  | 4, 2 => [(0, 4, 0, 2), (0, 6, 1, 2), (4, 0, 4, 6), (4, 1, 1, 6), (4, 1, 6, 6), (4, 2, 3, 6), (4, 3, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 6, 6, 6), (5, 3, 0, 2), (5, 6, 1, 2)]
  | 4, 3 => [(1, 4, 0, 4), (1, 6, 1, 4), (4, 0, 3, 4), (4, 1, 0, 4), (4, 1, 5, 4), (4, 2, 2, 4), (4, 3, 4, 4), (4, 4, 2, 4), (4, 5, 4, 4), (4, 6, 6, 4)]
  | 4, 4 => [(2, 0, 3, 4), (2, 1, 1, 4), (2, 1, 5, 4), (2, 2, 3, 4), (2, 3, 5, 4), (2, 4, 2, 4), (2, 5, 4, 4), (2, 6, 6, 4)]
  | 4, 5 => [(1, 0, 3, 2), (1, 1, 1, 2), (1, 1, 6, 2), (1, 2, 3, 2), (1, 3, 5, 2), (1, 4, 2, 2), (1, 5, 4, 2), (1, 6, 6, 2), (2, 4, 0, 5), (2, 6, 1, 5), (3, 3, 0, 0), (3, 6, 1, 0)]
  | 4, 6 => [(0, 0, 4, 0), (0, 1, 1, 0), (0, 1, 6, 0), (0, 2, 3, 0), (0, 3, 5, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 6, 0)]
  | 5, 0 => [(1, 0, 5, 3), (1, 1, 0, 3), (1, 2, 3, 3), (1, 2, 5, 3), (1, 4, 2, 3), (1, 4, 4, 3), (1, 5, 6, 3), (1, 6, 3, 3), (5, 3, 0, 3), (5, 6, 2, 3)]
  | 5, 1 => [(0, 0, 4, 1), (0, 1, 1, 1), (0, 1, 6, 1), (0, 2, 3, 1), (0, 3, 5, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 6, 6, 1), (1, 3, 0, 4), (1, 6, 1, 4), (2, 4, 0, 6), (2, 6, 1, 6)]
  | 5, 2 => [(6, 0, 4, 6), (6, 1, 1, 6), (6, 1, 6, 6), (6, 2, 3, 6), (6, 3, 5, 6), (6, 4, 2, 6), (6, 5, 4, 6), (6, 6, 6, 6)]
  | 5, 3 => [(2, 0, 0, 6), (2, 3, 4, 6), (2, 4, 2, 6), (2, 5, 0, 6), (3, 3, 0, 0), (3, 6, 2, 0), (6, 0, 4, 4), (6, 1, 1, 4), (6, 1, 6, 4), (6, 2, 3, 4), (6, 3, 5, 4), (6, 4, 2, 4), (6, 5, 4, 4), (6, 6, 6, 4)]
  | 5, 4 => [(3, 0, 4, 2), (3, 1, 1, 2), (3, 1, 6, 2), (3, 2, 3, 2), (3, 3, 5, 2), (3, 4, 2, 2), (3, 5, 4, 2), (3, 5, 6, 2)]
  | 5, 5 => [(2, 0, 4, 0), (2, 1, 1, 0), (2, 1, 6, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0), (4, 3, 0, 2), (4, 6, 1, 2)]
  | 5, 6 => [(0, 3, 0, 3), (0, 6, 1, 3), (2, 0, 3, 5), (2, 1, 0, 5), (2, 1, 5, 5), (2, 2, 2, 5), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 6, 5)]
  | 6, 0 => [(6, 2, 1, 5), (6, 2, 6, 5), (6, 4, 2, 5), (6, 6, 3, 5)]
  | 6, 1 => [(2, 3, 0, 1), (2, 6, 1, 1), (5, 0, 4, 2), (5, 1, 1, 2), (5, 1, 6, 2), (5, 2, 3, 2), (5, 3, 5, 2), (5, 4, 2, 2), (5, 5, 4, 2), (5, 6, 6, 2), (6, 0, 0, 4), (6, 0, 5, 4), (6, 1, 3, 4), (6, 3, 4, 4), (6, 5, 0, 4), (6, 5, 5, 4)]
  | 6, 2 => [(4, 0, 4, 0), (4, 1, 1, 0), (4, 1, 6, 0), (4, 2, 3, 0), (4, 3, 5, 0), (4, 4, 2, 0), (4, 5, 4, 0), (4, 6, 6, 0)]
  | 6, 3 => [(3, 3, 0, 2), (3, 6, 1, 2), (4, 0, 6, 5), (4, 1, 1, 5), (4, 1, 3, 5), (4, 2, 5, 5), (4, 4, 2, 5), (4, 4, 4, 5), (4, 5, 6, 5), (4, 6, 4, 5), (5, 1, 3, 2), (5, 2, 1, 2), (5, 2, 6, 2), (5, 4, 2, 2), (5, 5, 5, 2), (5, 6, 3, 2)]
  | 6, 4 => [(0, 4, 0, 6), (0, 6, 1, 6), (6, 3, 0, 4), (6, 6, 2, 4)]
  | 6, 5 => [(1, 0, 3, 2), (1, 1, 1, 2), (1, 1, 6, 2), (1, 2, 3, 2), (1, 3, 5, 2), (1, 4, 2, 2), (1, 5, 4, 2), (1, 6, 6, 2), (4, 3, 0, 4), (4, 6, 1, 4), (5, 4, 0, 6), (5, 6, 1, 6)]
  | 6, 6 => [(0, 0, 3, 0), (0, 1, 0, 0), (0, 1, 5, 0), (0, 2, 2, 0), (0, 3, 5, 0), (0, 4, 0, 5), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 1, 5), (0, 6, 6, 0), (1, 3, 0, 0), (1, 6, 1, 0)]
  | _, _ => []

private def func3684B5 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0, 3, 0, 2), (0, 6, 1, 2), (3, 0, 3, 6), (3, 1, 0, 6), (3, 1, 5, 6), (3, 2, 2, 6), (3, 3, 5, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 6, 6)]
  | 0, 1 => [(3, 0, 5, 4), (3, 1, 0, 4), (3, 1, 2, 4), (3, 2, 5, 4), (3, 3, 2, 4), (3, 4, 4, 4), (3, 5, 6, 4), (3, 6, 3, 4), (5, 3, 0, 2), (5, 6, 1, 2)]
  | 0, 2 => [(1, 3, 0, 3), (1, 6, 1, 3), (2, 0, 3, 2), (2, 0, 5, 2), (2, 1, 0, 2), (2, 2, 3, 2), (2, 2, 5, 2), (2, 3, 0, 5), (2, 4, 2, 2), (2, 5, 4, 2), (2, 5, 6, 2), (2, 6, 1, 5)]
  | 0, 3 => [(1, 0, 3, 0), (1, 1, 0, 0), (1, 1, 5, 0), (1, 2, 3, 0), (1, 3, 5, 0), (1, 4, 2, 0), (1, 5, 4, 0), (1, 6, 6, 0)]
  | 0, 4 => [(2, 4, 0, 5), (2, 6, 1, 5), (3, 3, 0, 0), (3, 6, 1, 0), (6, 0, 4, 0), (6, 1, 1, 0), (6, 1, 6, 0), (6, 2, 3, 0), (6, 3, 5, 0), (6, 4, 2, 0), (6, 5, 4, 0), (6, 6, 6, 0)]
  | 0, 5 => [(5, 0, 6, 3), (5, 1, 1, 3), (5, 1, 3, 3), (5, 2, 5, 3), (5, 4, 2, 3), (5, 4, 4, 3), (5, 5, 6, 3), (5, 6, 4, 3), (6, 0, 4, 5), (6, 1, 1, 5), (6, 1, 6, 5), (6, 2, 3, 5), (6, 3, 0, 1), (6, 3, 5, 5), (6, 4, 2, 5), (6, 5, 4, 5), (6, 6, 1, 1), (6, 6, 6, 5)]
  | 0, 6 => [(4, 0, 4, 1), (4, 0, 6, 1), (4, 1, 1, 1), (4, 2, 4, 1), (4, 2, 6, 1), (4, 3, 1, 1), (4, 4, 3, 1), (4, 5, 0, 1), (4, 5, 5, 1), (4, 6, 2, 1)]
  | 1, 0 => [(1, 3, 0, 4), (1, 6, 1, 4), (2, 3, 0, 6), (2, 6, 1, 6), (5, 0, 3, 6), (5, 0, 5, 4), (5, 1, 0, 4), (5, 1, 1, 6), (5, 1, 3, 4), (5, 1, 6, 6), (5, 2, 4, 6), (5, 2, 5, 4), (5, 3, 2, 6), (5, 4, 2, 4), (5, 4, 4, 4), (5, 4, 5, 6), (5, 5, 3, 6), (5, 5, 6, 4), (5, 6, 3, 4), (5, 6, 6, 6)]
  | 1, 1 => [(4, 0, 3, 2), (4, 1, 1, 2), (4, 1, 6, 2), (4, 2, 3, 2), (4, 3, 5, 2), (4, 4, 2, 2), (4, 5, 4, 2), (4, 5, 6, 2)]
  | 1, 2 => [(3, 0, 5, 0), (3, 1, 0, 0), (3, 1, 2, 0), (3, 2, 5, 0), (3, 3, 0, 0), (3, 3, 2, 0), (3, 4, 4, 0), (3, 5, 6, 0), (3, 6, 1, 0), (3, 6, 3, 0)]
  | 1, 3 => [(3, 0, 4, 5), (3, 1, 1, 5), (3, 1, 6, 5), (3, 2, 3, 5), (3, 3, 5, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 6, 6, 5), (6, 4, 0, 1), (6, 6, 1, 1)]
  | 1, 4 => [(1, 0, 3, 5), (1, 1, 1, 5), (1, 1, 5, 5), (1, 2, 3, 5), (1, 3, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 6, 6, 5), (4, 3, 0, 2), (4, 6, 2, 2)]
  | 1, 5 => [(0, 0, 0, 3), (0, 0, 2, 3), (0, 1, 4, 3), (0, 2, 6, 3), (0, 3, 1, 3), (0, 3, 4, 3), (0, 4, 6, 3), (0, 5, 1, 3), (0, 5, 3, 3), (0, 6, 5, 3)]
  | 1, 6 => [(5, 3, 0, 3), (5, 6, 1, 3), (6, 0, 5, 1), (6, 1, 0, 1), (6, 1, 2, 1), (6, 2, 5, 1), (6, 3, 2, 1), (6, 4, 4, 1), (6, 5, 6, 1), (6, 6, 3, 1)]
  | 2, 0 => [(0, 0, 5, 4), (0, 1, 0, 4), (0, 1, 3, 4), (0, 2, 5, 4), (0, 4, 2, 4), (0, 4, 4, 4), (0, 5, 6, 4), (0, 6, 3, 4), (3, 3, 0, 1), (3, 6, 1, 1)]
  | 2, 1 => [(6, 0, 0, 2), (6, 1, 3, 2), (6, 1, 5, 2), (6, 2, 0, 2), (6, 3, 2, 2), (6, 4, 4, 2), (6, 4, 6, 2), (6, 5, 1, 2), (6, 6, 3, 2), (6, 6, 5, 2)]
  | 2, 2 => [(4, 3, 0, 2), (4, 6, 1, 2), (5, 0, 3, 0), (5, 0, 6, 5), (5, 1, 0, 0), (5, 1, 1, 5), (5, 1, 3, 5), (5, 1, 5, 0), (5, 2, 2, 0), (5, 2, 5, 5), (5, 3, 2, 5), (5, 3, 4, 0), (5, 4, 2, 0), (5, 4, 4, 5), (5, 5, 4, 0), (5, 5, 6, 5), (5, 6, 3, 5), (5, 6, 6, 0)]
  | 2, 3 => [(0, 3, 0, 3), (0, 6, 1, 3), (1, 4, 0, 5), (1, 6, 1, 5), (4, 0, 4, 3), (4, 1, 1, 3), (4, 1, 6, 3), (4, 2, 3, 3), (4, 3, 5, 3), (4, 4, 2, 3), (4, 5, 4, 3), (4, 6, 6, 3)]
  | 2, 4 => [(2, 0, 3, 3), (2, 1, 0, 3), (2, 1, 5, 3), (2, 2, 2, 3), (2, 3, 5, 3), (2, 4, 2, 3), (2, 5, 4, 3), (2, 6, 6, 3), (5, 3, 0, 4), (5, 6, 1, 4)]
  | 2, 5 => [(1, 0, 3, 1), (1, 1, 0, 1), (1, 1, 5, 1), (1, 2, 2, 1), (1, 3, 5, 1), (1, 4, 0, 5), (1, 4, 2, 1), (1, 5, 4, 1), (1, 6, 1, 5), (1, 6, 6, 1), (2, 3, 0, 0), (2, 6, 1, 0)]
  | 2, 6 => [(0, 0, 4, 6), (0, 1, 1, 6), (0, 1, 6, 6), (0, 2, 3, 6), (0, 3, 5, 6), (0, 4, 2, 6), (0, 5, 4, 6), (0, 6, 6, 6)]
  | 3, 0 => [(1, 0, 5, 2), (1, 1, 0, 2), (1, 1, 2, 2), (1, 2, 5, 2), (1, 3, 2, 2), (1, 4, 4, 2), (1, 5, 6, 2), (1, 6, 3, 2), (4, 3, 0, 3), (4, 6, 1, 3)]
  | 3, 1 => [(0, 0, 3, 0), (0, 1, 1, 0), (0, 1, 5, 0), (0, 2, 3, 0), (0, 3, 0, 4), (0, 3, 5, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 1, 4), (0, 6, 6, 0), (1, 4, 0, 6), (1, 6, 1, 6)]
  | 3, 2 => [(0, 0, 3, 5), (0, 1, 0, 5), (0, 1, 5, 5), (0, 2, 2, 5), (0, 3, 4, 5), (0, 4, 2, 5), (0, 5, 4, 5), (0, 6, 6, 5), (5, 3, 0, 4), (5, 6, 1, 4)]
  | 3, 3 => [(2, 3, 0, 0), (2, 6, 1, 0), (6, 0, 3, 3), (6, 1, 1, 3), (6, 1, 5, 3), (6, 2, 3, 3), (6, 3, 5, 3), (6, 4, 2, 3), (6, 5, 4, 3), (6, 6, 6, 3)]
  | 3, 4 => [(3, 0, 3, 1), (3, 1, 0, 1), (3, 1, 5, 1), (3, 2, 2, 1), (3, 3, 5, 1), (3, 4, 2, 1), (3, 5, 4, 1), (3, 6, 6, 1)]
  | 3, 5 => [(2, 0, 4, 6), (2, 1, 1, 6), (2, 1, 6, 6), (2, 2, 3, 6), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 6, 6), (3, 3, 0, 2), (3, 6, 1, 2)]
  | 3, 6 => [(2, 0, 4, 4), (2, 1, 1, 4), (2, 1, 6, 4), (2, 2, 3, 4), (2, 3, 5, 4), (2, 4, 2, 4), (2, 5, 4, 4), (2, 6, 6, 4), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 4, 0 => [(2, 0, 3, 0), (2, 1, 1, 0), (2, 1, 6, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0), (5, 3, 0, 5), (5, 6, 1, 5)]
  | 4, 1 => [(2, 0, 3, 5), (2, 1, 0, 5), (2, 1, 5, 5), (2, 2, 2, 5), (2, 3, 0, 1), (2, 3, 5, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 1, 1), (2, 6, 6, 5)]
  | 4, 2 => [(1, 0, 3, 3), (1, 1, 1, 3), (1, 1, 5, 3), (1, 2, 3, 3), (1, 3, 5, 3), (1, 4, 2, 3), (1, 5, 4, 3), (1, 6, 6, 3)]
  | 4, 3 => [(0, 0, 3, 1), (0, 1, 0, 1), (0, 1, 5, 1), (0, 2, 2, 1), (0, 3, 4, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 6, 6, 1), (3, 3, 0, 2), (3, 6, 1, 2), (5, 0, 3, 1), (5, 1, 0, 1), (5, 1, 5, 1), (5, 2, 2, 1), (5, 3, 5, 1), (5, 4, 2, 1), (5, 5, 4, 1), (5, 6, 6, 1)]
  | 4, 4 => [(0, 4, 0, 6), (0, 6, 1, 6), (4, 0, 4, 6), (4, 0, 6, 6), (4, 1, 1, 6), (4, 2, 3, 6), (4, 2, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 5, 6, 6), (6, 3, 0, 4), (6, 6, 1, 4)]
  | 4, 5 => [(4, 0, 2, 4), (4, 0, 4, 4), (4, 1, 6, 4), (4, 2, 2, 4), (4, 3, 4, 4), (4, 3, 6, 4), (4, 4, 1, 4), (4, 5, 3, 4), (4, 5, 5, 4), (4, 6, 0, 4), (5, 3, 0, 6), (5, 6, 1, 6)]
  | 4, 6 => [(0, 3, 0, 5), (0, 6, 1, 5), (1, 3, 0, 0), (1, 6, 1, 0), (3, 0, 4, 2), (3, 1, 1, 2), (3, 1, 6, 2), (3, 2, 3, 2), (3, 3, 5, 2), (3, 4, 2, 2), (3, 5, 4, 2), (3, 6, 6, 2)]
  | 5, 0 => [(4, 0, 3, 5), (4, 1, 0, 5), (4, 1, 5, 5), (4, 2, 3, 5), (4, 3, 5, 5), (4, 4, 2, 5), (4, 5, 4, 5), (4, 6, 6, 5)]
  | 5, 1 => [(3, 0, 3, 3), (3, 0, 5, 3), (3, 1, 0, 3), (3, 2, 3, 3), (3, 2, 5, 3), (3, 3, 0, 3), (3, 4, 2, 3), (3, 5, 4, 3), (3, 5, 6, 3), (3, 6, 1, 3)]
  | 5, 2 => [(0, 4, 0, 6), (0, 6, 1, 6), (2, 0, 4, 1), (2, 1, 1, 1), (2, 1, 6, 1), (2, 2, 3, 1), (2, 3, 5, 1), (2, 4, 2, 1), (2, 5, 4, 1), (2, 6, 6, 1), (6, 3, 0, 4), (6, 6, 2, 4)]
  | 5, 3 => [(1, 0, 5, 6), (1, 1, 3, 6), (1, 2, 1, 6), (1, 2, 6, 6), (1, 5, 5, 6), (1, 6, 3, 6), (4, 3, 0, 4), (4, 6, 1, 4), (5, 3, 0, 6), (5, 6, 1, 6)]
  | 5, 4 => [(1, 4, 0, 1), (1, 6, 1, 1), (6, 0, 3, 6), (6, 1, 0, 6), (6, 1, 5, 6), (6, 2, 2, 6), (6, 3, 4, 6), (6, 4, 2, 6), (6, 5, 4, 6), (6, 6, 6, 6)]
  | 5, 5 => [(5, 0, 3, 2), (5, 1, 1, 2), (5, 1, 5, 2), (5, 2, 3, 2), (5, 3, 5, 2), (5, 4, 2, 2), (5, 5, 4, 2), (5, 6, 6, 2), (6, 0, 4, 4), (6, 1, 1, 4), (6, 1, 6, 4), (6, 2, 3, 4), (6, 3, 5, 4), (6, 4, 0, 1), (6, 4, 2, 4), (6, 5, 4, 4), (6, 6, 1, 1), (6, 6, 6, 4)]
  | 5, 6 => [(2, 3, 0, 2), (2, 6, 1, 2), (4, 0, 4, 0), (4, 1, 1, 0), (4, 1, 6, 0), (4, 2, 3, 0), (4, 3, 5, 0), (4, 4, 2, 0), (4, 5, 4, 0), (4, 6, 6, 0)]
  | 6, 0 => [(2, 0, 6, 1), (2, 1, 1, 1), (2, 1, 3, 1), (2, 2, 5, 1), (2, 4, 2, 1), (2, 4, 4, 1), (2, 5, 6, 1), (2, 6, 3, 1), (6, 4, 0, 0), (6, 6, 1, 0)]
  | 6, 1 => [(1, 0, 4, 6), (1, 1, 1, 6), (1, 1, 6, 6), (1, 2, 3, 6), (1, 3, 5, 6), (1, 4, 2, 6), (1, 5, 4, 6), (1, 6, 6, 6), (4, 3, 0, 5), (4, 4, 0, 0), (4, 6, 1, 0)]
  | 6, 2 => [(0, 4, 0, 1), (0, 6, 1, 1), (1, 0, 3, 4), (1, 1, 0, 4), (1, 1, 5, 4), (1, 2, 2, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4)]
  | 6, 3 => [(0, 0, 3, 2), (0, 1, 0, 2), (0, 1, 5, 2), (0, 2, 2, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (5, 4, 0, 1), (5, 6, 1, 1)]
  | 6, 4 => [(1, 0, 3, 4), (1, 1, 1, 4), (1, 1, 5, 4), (1, 2, 3, 4), (1, 3, 0, 3), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 1, 3), (1, 6, 6, 4), (4, 0, 4, 0), (4, 1, 1, 0), (4, 1, 6, 0), (4, 2, 3, 0), (4, 3, 5, 0), (4, 4, 2, 0), (4, 5, 4, 0), (4, 6, 6, 0)]
  | 6, 5 => [(4, 0, 4, 5), (4, 1, 1, 5), (4, 1, 6, 5), (4, 2, 3, 5), (4, 3, 5, 5), (4, 4, 2, 5), (4, 5, 4, 5), (4, 6, 6, 5)]
  | 6, 6 => [(2, 3, 0, 4), (2, 6, 1, 4), (3, 0, 5, 3), (3, 1, 0, 3), (3, 1, 2, 3), (3, 2, 5, 3), (3, 3, 2, 3), (3, 4, 0, 6), (3, 4, 4, 3), (3, 5, 6, 3), (3, 6, 1, 6), (3, 6, 3, 3)]
  | _, _ => []

private def func3684B6 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0, 0, 5, 3), (0, 1, 0, 3), (0, 1, 2, 3), (0, 2, 5, 3), (0, 3, 2, 3), (0, 4, 4, 3), (0, 5, 6, 3), (0, 6, 3, 3), (2, 3, 0, 1), (2, 6, 1, 1)]
  | 0, 1 => [(6, 0, 3, 1), (6, 1, 0, 1), (6, 1, 5, 1), (6, 2, 2, 1), (6, 3, 5, 1), (6, 4, 2, 1), (6, 5, 4, 1), (6, 6, 6, 1)]
  | 0, 2 => [(3, 3, 0, 2), (3, 6, 1, 2), (5, 0, 3, 4), (5, 0, 4, 6), (5, 0, 5, 4), (5, 1, 0, 6), (5, 1, 1, 4), (5, 1, 2, 6), (5, 2, 3, 4), (5, 2, 4, 6), (5, 2, 5, 4), (5, 3, 2, 6), (5, 4, 2, 4), (5, 4, 5, 6), (5, 5, 3, 6), (5, 5, 4, 4), (5, 5, 6, 4), (5, 6, 6, 6)]
  | 0, 3 => [(0, 3, 0, 5), (0, 6, 1, 5), (4, 0, 4, 2), (4, 1, 1, 2), (4, 1, 6, 2), (4, 2, 3, 2), (4, 3, 5, 2), (4, 4, 2, 2), (4, 5, 4, 2), (4, 6, 6, 2), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 0, 4 => [(2, 0, 4, 2), (2, 1, 1, 2), (2, 1, 6, 2), (2, 2, 3, 2), (2, 3, 5, 2), (2, 4, 2, 2), (2, 5, 4, 2), (2, 6, 6, 2), (4, 3, 0, 4), (4, 6, 1, 4), (5, 3, 0, 6), (5, 6, 2, 6)]
  | 0, 5 => [(0, 4, 0, 5), (0, 6, 1, 5), (1, 0, 4, 0), (1, 0, 6, 0), (1, 1, 1, 0), (1, 2, 3, 0), (1, 2, 6, 0), (1, 3, 1, 0), (1, 4, 3, 0), (1, 4, 5, 0), (1, 5, 0, 0), (1, 6, 2, 0)]
  | 0, 6 => [(1, 0, 3, 5), (1, 1, 0, 5), (1, 1, 5, 5), (1, 2, 2, 5), (1, 3, 5, 5), (1, 4, 2, 5), (1, 5, 4, 5), (1, 6, 6, 5), (5, 3, 0, 5), (5, 6, 1, 5)]
  | 1, 0 => [(1, 0, 5, 1), (1, 1, 0, 1), (1, 2, 3, 1), (1, 2, 5, 1), (1, 4, 2, 1), (1, 4, 4, 1), (1, 5, 6, 1), (1, 6, 3, 1), (3, 3, 0, 3), (3, 6, 1, 3)]
  | 1, 1 => [(0, 0, 4, 6), (0, 0, 6, 6), (0, 1, 1, 6), (0, 2, 3, 6), (0, 3, 1, 6), (0, 3, 6, 6), (0, 4, 3, 6), (0, 5, 0, 6), (0, 5, 5, 6), (0, 6, 2, 6), (6, 3, 0, 4), (6, 6, 1, 4)]
  | 1, 2 => [(0, 0, 3, 4), (0, 1, 1, 4), (0, 1, 5, 4), (0, 2, 3, 4), (0, 3, 5, 4), (0, 4, 2, 4), (0, 5, 4, 4), (0, 6, 6, 4), (4, 3, 0, 4), (4, 6, 1, 4), (5, 3, 0, 6), (5, 6, 1, 6)]
  | 1, 3 => [(1, 3, 0, 0), (1, 6, 1, 0), (6, 0, 3, 2), (6, 1, 0, 2), (6, 1, 5, 2), (6, 2, 2, 2), (6, 3, 4, 2), (6, 4, 2, 2), (6, 5, 4, 2), (6, 6, 6, 2)]
  | 1, 4 => [(3, 0, 3, 0), (3, 1, 1, 0), (3, 1, 5, 0), (3, 2, 3, 0), (3, 3, 5, 0), (3, 4, 2, 0), (3, 5, 4, 0), (3, 6, 6, 0)]
  | 1, 5 => [(2, 3, 0, 2), (2, 6, 1, 2), (3, 0, 4, 5), (3, 1, 1, 5), (3, 1, 6, 5), (3, 2, 3, 5), (3, 3, 5, 5), (3, 4, 2, 5), (3, 5, 4, 5), (3, 6, 6, 5)]
  | 1, 6 => [(2, 0, 3, 3), (2, 1, 1, 3), (2, 1, 5, 3), (2, 2, 3, 3), (2, 3, 5, 3), (2, 4, 2, 3), (2, 5, 4, 3), (2, 5, 6, 3)]
  | 2, 0 => [(2, 0, 3, 6), (2, 1, 0, 6), (2, 1, 5, 6), (2, 2, 2, 6), (2, 3, 5, 6), (2, 4, 2, 6), (2, 5, 4, 6), (2, 6, 6, 6), (4, 3, 0, 5), (4, 6, 1, 5), (5, 3, 0, 0), (5, 6, 1, 0)]
  | 2, 1 => [(1, 3, 0, 1), (1, 6, 1, 1), (2, 0, 5, 4), (2, 1, 0, 4), (2, 1, 2, 4), (2, 2, 4, 4), (2, 3, 2, 4), (2, 4, 4, 4), (2, 5, 6, 4), (2, 6, 3, 4)]
  | 2, 2 => [(1, 0, 3, 2), (1, 0, 5, 2), (1, 1, 0, 2), (1, 2, 3, 2), (1, 3, 5, 2), (1, 4, 2, 2), (1, 5, 4, 2), (1, 5, 6, 2)]
  | 2, 3 => [(0, 0, 3, 0), (0, 1, 0, 0), (0, 1, 5, 0), (0, 2, 3, 0), (0, 3, 5, 0), (0, 4, 2, 0), (0, 5, 4, 0), (0, 6, 6, 0), (2, 3, 0, 2), (2, 6, 1, 2)]
  | 2, 4 => [(5, 0, 3, 5), (5, 1, 0, 5), (5, 1, 5, 5), (5, 2, 2, 5), (5, 3, 5, 5), (5, 4, 2, 5), (5, 5, 4, 5), (5, 6, 6, 5), (6, 4, 0, 6), (6, 6, 1, 6)]
  | 2, 5 => [(3, 3, 0, 4), (3, 6, 1, 4), (4, 0, 6, 3), (4, 1, 1, 3), (4, 1, 3, 3), (4, 2, 5, 3), (4, 3, 0, 6), (4, 3, 2, 3), (4, 4, 4, 3), (4, 5, 6, 3), (4, 6, 1, 6), (4, 6, 4, 3)]
  | 2, 6 => [(0, 3, 0, 0), (0, 6, 1, 0), (3, 0, 3, 1), (3, 1, 0, 1), (3, 1, 5, 1), (3, 2, 2, 1), (3, 3, 4, 1), (3, 4, 2, 1), (3, 5, 4, 1), (3, 6, 6, 1), (6, 3, 0, 5), (6, 6, 1, 5)]
  | 3, 0 => [(4, 0, 5, 4), (4, 1, 0, 4), (4, 1, 3, 4), (4, 2, 5, 4), (4, 3, 2, 4), (4, 4, 4, 4), (4, 5, 6, 4), (4, 6, 3, 4)]
  | 3, 1 => [(2, 3, 0, 3), (2, 6, 1, 3), (3, 0, 5, 2), (3, 1, 0, 2), (3, 1, 2, 2), (3, 2, 5, 2), (3, 3, 2, 2), (3, 4, 4, 2), (3, 5, 6, 2), (3, 6, 3, 2)]
  | 3, 2 => [(2, 0, 3, 0), (2, 1, 0, 0), (2, 1, 5, 0), (2, 2, 3, 0), (2, 3, 5, 0), (2, 4, 2, 0), (2, 5, 4, 0), (2, 6, 6, 0), (6, 3, 0, 6), (6, 6, 1, 6)]
  | 3, 3 => [(2, 0, 3, 5), (2, 1, 0, 5), (2, 1, 5, 5), (2, 2, 2, 5), (2, 3, 4, 5), (2, 4, 2, 5), (2, 5, 4, 5), (2, 6, 6, 5), (3, 3, 0, 4), (3, 6, 1, 4), (4, 3, 0, 6), (4, 6, 1, 6)]
  | 3, 4 => [(0, 0, 6, 5), (0, 1, 1, 5), (0, 1, 3, 5), (0, 2, 5, 5), (0, 3, 0, 1), (0, 3, 2, 5), (0, 4, 4, 5), (0, 6, 1, 1), (0, 6, 4, 5)]
  | 3, 5 => [(5, 0, 1, 1), (5, 1, 3, 1), (5, 1, 5, 1), (5, 2, 0, 1), (5, 3, 2, 1), (5, 4, 4, 1), (5, 4, 6, 1), (5, 5, 1, 1), (5, 6, 3, 1), (5, 6, 6, 1), (6, 0, 5, 3), (6, 1, 0, 3), (6, 1, 2, 3), (6, 2, 5, 3), (6, 3, 2, 3), (6, 4, 4, 3), (6, 5, 6, 3), (6, 6, 3, 3)]
  | 3, 6 => [(1, 3, 0, 2), (1, 6, 1, 2), (4, 0, 3, 6), (4, 0, 5, 6), (4, 1, 0, 6), (4, 2, 2, 6), (4, 3, 5, 6), (4, 4, 2, 6), (4, 5, 4, 6), (4, 5, 6, 6)]
  | 4, 0 => [(5, 0, 3, 2), (5, 0, 5, 2), (5, 1, 0, 2), (5, 2, 3, 2), (5, 2, 5, 2), (5, 4, 2, 2), (5, 5, 4, 2), (5, 5, 6, 2), (6, 0, 3, 4), (6, 1, 0, 4), (6, 1, 5, 4), (6, 2, 2, 4), (6, 3, 0, 0), (6, 3, 5, 4), (6, 4, 2, 4), (6, 5, 4, 4), (6, 6, 1, 0), (6, 6, 6, 4)]
  | 4, 1 => [(3, 3, 0, 5), (3, 6, 1, 5), (4, 0, 3, 0), (4, 1, 0, 0), (4, 1, 5, 0), (4, 2, 2, 0), (4, 3, 4, 0), (4, 3, 6, 0), (4, 4, 1, 0), (4, 5, 4, 0), (4, 5, 6, 0), (4, 6, 1, 0)]
  | 4, 2 => [(0, 3, 0, 1), (0, 6, 1, 1), (4, 0, 5, 5), (4, 1, 0, 5), (4, 1, 2, 5), (4, 2, 5, 5), (4, 3, 2, 5), (4, 4, 4, 5), (4, 5, 6, 5), (4, 6, 3, 5)]
  | 4, 3 => [(3, 0, 5, 3), (3, 1, 0, 3), (3, 1, 2, 3), (3, 2, 5, 3), (3, 3, 2, 3), (3, 4, 4, 3), (3, 5, 6, 3), (3, 6, 3, 3), (5, 3, 0, 1), (5, 6, 1, 1)]
  | 4, 4 => [(1, 0, 1, 3), (1, 1, 3, 3), (1, 2, 0, 3), (1, 2, 5, 3), (1, 3, 2, 3), (1, 4, 4, 3), (1, 4, 6, 3), (1, 5, 2, 3), (1, 6, 4, 3), (1, 6, 6, 3)]
  | 4, 5 => [(0, 0, 3, 1), (0, 1, 0, 1), (0, 1, 5, 1), (0, 2, 2, 1), (0, 3, 5, 1), (0, 4, 2, 1), (0, 5, 4, 1), (0, 6, 6, 1)]
  | 4, 6 => [(2, 3, 0, 4), (2, 6, 1, 4), (3, 3, 0, 6), (3, 6, 1, 6), (6, 0, 4, 6), (6, 1, 1, 6), (6, 1, 6, 6), (6, 2, 3, 6), (6, 3, 5, 6), (6, 4, 2, 6), (6, 5, 4, 6), (6, 6, 6, 6)]
  | 5, 0 => [(0, 0, 5, 2), (0, 1, 0, 2), (0, 1, 2, 2), (0, 2, 4, 2), (0, 3, 1, 2), (0, 3, 6, 2), (0, 4, 3, 2), (0, 5, 6, 2), (0, 6, 1, 2), (0, 6, 3, 2)]
  | 5, 1 => [(5, 3, 0, 2), (5, 6, 1, 2), (6, 0, 3, 0), (6, 1, 1, 0), (6, 1, 5, 0), (6, 2, 3, 0), (6, 3, 5, 0), (6, 4, 2, 0), (6, 5, 4, 0), (6, 6, 6, 0)]
  | 5, 2 => [(1, 3, 0, 3), (1, 6, 1, 3), (5, 0, 4, 3), (5, 0, 6, 3), (5, 1, 1, 3), (5, 2, 3, 3), (5, 2, 5, 3), (5, 4, 2, 3), (5, 5, 4, 3), (5, 5, 6, 3), (6, 1, 0, 5), (6, 1, 5, 5), (6, 2, 2, 5), (6, 3, 5, 5), (6, 4, 2, 5), (6, 5, 4, 5), (6, 6, 6, 5)]
  | 5, 4 => [(2, 0, 3, 1), (2, 1, 0, 1), (2, 1, 5, 1), (2, 2, 2, 1), (2, 3, 5, 1), (2, 4, 0, 5), (2, 4, 2, 1), (2, 5, 4, 1), (2, 6, 1, 5), (2, 6, 6, 1), (3, 3, 0, 0), (3, 6, 1, 0)]
  | 5, 5 => [(1, 0, 4, 6), (1, 1, 1, 6), (1, 1, 6, 6), (1, 2, 3, 6), (1, 3, 5, 6), (1, 4, 2, 6), (1, 5, 4, 6), (1, 6, 6, 6)]
  | 5, 6 => [(1, 0, 4, 4), (1, 1, 1, 4), (1, 1, 6, 4), (1, 2, 3, 4), (1, 3, 5, 4), (1, 4, 2, 4), (1, 5, 4, 4), (1, 6, 6, 4), (4, 3, 0, 1), (4, 6, 1, 1)]
  | 6, 0 => [(0, 3, 0, 4), (0, 6, 1, 4), (1, 3, 0, 6), (1, 6, 1, 6), (5, 0, 6, 3), (5, 1, 1, 3), (5, 1, 3, 3), (5, 2, 5, 3), (5, 4, 2, 3), (5, 4, 4, 3), (5, 5, 6, 3), (5, 6, 3, 3), (6, 0, 3, 5), (6, 1, 1, 5), (6, 1, 6, 5), (6, 2, 3, 5), (6, 3, 5, 5), (6, 4, 2, 5), (6, 5, 4, 5), (6, 6, 6, 5)]
  | 6, 1 => [(4, 0, 4, 1), (4, 1, 1, 1), (4, 1, 6, 1), (4, 2, 3, 1), (4, 3, 5, 1), (4, 4, 2, 1), (4, 5, 4, 1), (4, 6, 6, 1)]
  | 6, 2 => [(2, 4, 0, 0), (2, 6, 1, 0), (3, 0, 3, 6), (3, 1, 1, 6), (3, 1, 6, 6), (3, 2, 3, 6), (3, 3, 5, 6), (3, 4, 2, 6), (3, 5, 4, 6), (3, 6, 6, 6)]
  | 6, 3 => [(3, 0, 3, 4), (3, 1, 1, 4), (3, 1, 5, 4), (3, 2, 3, 4), (3, 3, 5, 4), (3, 4, 2, 4), (3, 5, 4, 4), (3, 6, 6, 4)]
  | 6, 4 => [(3, 3, 0, 2), (3, 6, 1, 2)]
  | 6, 5 => [(0, 0, 3, 2), (0, 1, 0, 2), (0, 1, 5, 2), (0, 2, 3, 2), (0, 3, 5, 2), (0, 4, 2, 2), (0, 5, 4, 2), (0, 6, 6, 2), (6, 3, 0, 3), (6, 6, 1, 3)]
  | 6, 6 => [(4, 3, 0, 3), (4, 6, 1, 3), (6, 0, 3, 0), (6, 1, 0, 0), (6, 1, 5, 0), (6, 2, 2, 0), (6, 3, 5, 0), (6, 4, 2, 0), (6, 5, 4, 0), (6, 6, 6, 0)]
  | _, _ => []

private def func3684Bucket (x0 x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) :=
  match x0.val with
  | 0 => func3684B0 x1 x2
  | 1 => func3684B1 x1 x2
  | 2 => func3684B2 x1 x2
  | 3 => func3684B3 x1 x2
  | 4 => func3684B4 x1 x2
  | 5 => func3684B5 x1 x2
  | 6 => func3684B6 x1 x2
  | _ => []

private theorem func3684_card_ok :
    (∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (func3684Bucket x0 x1 x2).length) = 3684 := by decide

private theorem func3684_nodup_base :
    ∀ x0 x1 x2 : Fin 7, (func3684Bucket x0 x1 x2).Pairwise
      (fun a b => a.1 ≠ b.1 ∨ a.2.1 ≠ b.2.1 ∨ a.2.2.1 ≠ b.2.2.1) := by decide

-- Use undirected symmetry `d0 ∈ {0, 1}` (since `y0 = x0 + 6` <=> `x0 = y0 + 1`!) split by `(x0, x1, d0)`:
private def func3684PairCheck2 (x0 x1 x2 : Fin 7) (d0 : Fin 2) (d1 d2 : Fin 3) : Bool :=
  let y0 := x0 + if d0 = 0 then 0 else 1
  let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
  let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
  (func3684Bucket x0 x1 x2).all (fun a =>
    (func3684Bucket y0 y1 y2).all (fun b =>
      (x0 == y0 && x1 == y1 && x2 == y2 && a == b) ||
      c7DistGe2B a.1 b.1 || c7DistGe2B a.2.1 b.2.1 ||
      c7DistGe2B a.2.2.1 b.2.2.1 || c7DistGe2B a.2.2.2 b.2.2.2))

private theorem func3684_indep_0_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_0_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_0_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 0 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_1_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_1_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 1 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_2_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_2_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 2 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_3_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_3_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 3 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_4_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_4_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 4 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_5_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_5_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 5 6 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_0_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 0 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_0_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 0 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_1_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 1 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_1_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 1 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_2_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 2 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_2_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 2 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_3_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 3 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_3_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 3 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_4_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 4 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_4_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 4 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_5_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 5 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_5_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 5 x2 1 d1 d2 = true := by decide
private theorem func3684_indep_6_6_0 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 6 x2 0 d1 d2 = true := by decide
private theorem func3684_indep_6_6_1 : ∀ x2 : Fin 7, ∀ d1 d2 : Fin 3, func3684PairCheck2 6 6 x2 1 d1 d2 = true := by decide

private theorem func3684_indep_sym :
    ∀ x0 x1 x2 : Fin 7, ∀ d0 : Fin 2, ∀ d1 d2 : Fin 3, func3684PairCheck2 x0 x1 x2 d0 d1 d2 = true := by
  intro x0 x1 x2 d0 d1 d2
  fin_cases x0 <;> fin_cases x1 <;> fin_cases d0
  · exact func3684_indep_0_0_0 x2 d1 d2
  · exact func3684_indep_0_0_1 x2 d1 d2
  · exact func3684_indep_0_1_0 x2 d1 d2
  · exact func3684_indep_0_1_1 x2 d1 d2
  · exact func3684_indep_0_2_0 x2 d1 d2
  · exact func3684_indep_0_2_1 x2 d1 d2
  · exact func3684_indep_0_3_0 x2 d1 d2
  · exact func3684_indep_0_3_1 x2 d1 d2
  · exact func3684_indep_0_4_0 x2 d1 d2
  · exact func3684_indep_0_4_1 x2 d1 d2
  · exact func3684_indep_0_5_0 x2 d1 d2
  · exact func3684_indep_0_5_1 x2 d1 d2
  · exact func3684_indep_0_6_0 x2 d1 d2
  · exact func3684_indep_0_6_1 x2 d1 d2
  · exact func3684_indep_1_0_0 x2 d1 d2
  · exact func3684_indep_1_0_1 x2 d1 d2
  · exact func3684_indep_1_1_0 x2 d1 d2
  · exact func3684_indep_1_1_1 x2 d1 d2
  · exact func3684_indep_1_2_0 x2 d1 d2
  · exact func3684_indep_1_2_1 x2 d1 d2
  · exact func3684_indep_1_3_0 x2 d1 d2
  · exact func3684_indep_1_3_1 x2 d1 d2
  · exact func3684_indep_1_4_0 x2 d1 d2
  · exact func3684_indep_1_4_1 x2 d1 d2
  · exact func3684_indep_1_5_0 x2 d1 d2
  · exact func3684_indep_1_5_1 x2 d1 d2
  · exact func3684_indep_1_6_0 x2 d1 d2
  · exact func3684_indep_1_6_1 x2 d1 d2
  · exact func3684_indep_2_0_0 x2 d1 d2
  · exact func3684_indep_2_0_1 x2 d1 d2
  · exact func3684_indep_2_1_0 x2 d1 d2
  · exact func3684_indep_2_1_1 x2 d1 d2
  · exact func3684_indep_2_2_0 x2 d1 d2
  · exact func3684_indep_2_2_1 x2 d1 d2
  · exact func3684_indep_2_3_0 x2 d1 d2
  · exact func3684_indep_2_3_1 x2 d1 d2
  · exact func3684_indep_2_4_0 x2 d1 d2
  · exact func3684_indep_2_4_1 x2 d1 d2
  · exact func3684_indep_2_5_0 x2 d1 d2
  · exact func3684_indep_2_5_1 x2 d1 d2
  · exact func3684_indep_2_6_0 x2 d1 d2
  · exact func3684_indep_2_6_1 x2 d1 d2
  · exact func3684_indep_3_0_0 x2 d1 d2
  · exact func3684_indep_3_0_1 x2 d1 d2
  · exact func3684_indep_3_1_0 x2 d1 d2
  · exact func3684_indep_3_1_1 x2 d1 d2
  · exact func3684_indep_3_2_0 x2 d1 d2
  · exact func3684_indep_3_2_1 x2 d1 d2
  · exact func3684_indep_3_3_0 x2 d1 d2
  · exact func3684_indep_3_3_1 x2 d1 d2
  · exact func3684_indep_3_4_0 x2 d1 d2
  · exact func3684_indep_3_4_1 x2 d1 d2
  · exact func3684_indep_3_5_0 x2 d1 d2
  · exact func3684_indep_3_5_1 x2 d1 d2
  · exact func3684_indep_3_6_0 x2 d1 d2
  · exact func3684_indep_3_6_1 x2 d1 d2
  · exact func3684_indep_4_0_0 x2 d1 d2
  · exact func3684_indep_4_0_1 x2 d1 d2
  · exact func3684_indep_4_1_0 x2 d1 d2
  · exact func3684_indep_4_1_1 x2 d1 d2
  · exact func3684_indep_4_2_0 x2 d1 d2
  · exact func3684_indep_4_2_1 x2 d1 d2
  · exact func3684_indep_4_3_0 x2 d1 d2
  · exact func3684_indep_4_3_1 x2 d1 d2
  · exact func3684_indep_4_4_0 x2 d1 d2
  · exact func3684_indep_4_4_1 x2 d1 d2
  · exact func3684_indep_4_5_0 x2 d1 d2
  · exact func3684_indep_4_5_1 x2 d1 d2
  · exact func3684_indep_4_6_0 x2 d1 d2
  · exact func3684_indep_4_6_1 x2 d1 d2
  · exact func3684_indep_5_0_0 x2 d1 d2
  · exact func3684_indep_5_0_1 x2 d1 d2
  · exact func3684_indep_5_1_0 x2 d1 d2
  · exact func3684_indep_5_1_1 x2 d1 d2
  · exact func3684_indep_5_2_0 x2 d1 d2
  · exact func3684_indep_5_2_1 x2 d1 d2
  · exact func3684_indep_5_3_0 x2 d1 d2
  · exact func3684_indep_5_3_1 x2 d1 d2
  · exact func3684_indep_5_4_0 x2 d1 d2
  · exact func3684_indep_5_4_1 x2 d1 d2
  · exact func3684_indep_5_5_0 x2 d1 d2
  · exact func3684_indep_5_5_1 x2 d1 d2
  · exact func3684_indep_5_6_0 x2 d1 d2
  · exact func3684_indep_5_6_1 x2 d1 d2
  · exact func3684_indep_6_0_0 x2 d1 d2
  · exact func3684_indep_6_0_1 x2 d1 d2
  · exact func3684_indep_6_1_0 x2 d1 d2
  · exact func3684_indep_6_1_1 x2 d1 d2
  · exact func3684_indep_6_2_0 x2 d1 d2
  · exact func3684_indep_6_2_1 x2 d1 d2
  · exact func3684_indep_6_3_0 x2 d1 d2
  · exact func3684_indep_6_3_1 x2 d1 d2
  · exact func3684_indep_6_4_0 x2 d1 d2
  · exact func3684_indep_6_4_1 x2 d1 d2
  · exact func3684_indep_6_5_0 x2 d1 d2
  · exact func3684_indep_6_5_1 x2 d1 d2
  · exact func3684_indep_6_6_0 x2 d1 d2
  · exact func3684_indep_6_6_1 x2 d1 d2

private def func3684ToVec7 (x0 x1 x2 : Fin 7) (t : Fin 7 × Fin 7 × Fin 7 × Fin 7) : Fin 7 → Fin 7 :=
  ![x0, x1, x2, t.1, t.2.1, t.2.2.1, t.2.2.2]

private lemma c7_eq_or_adj_oriented (x y : Fin 7)
    (h : x = y ∨ (SimpleGraph.cycleGraph 7).Adj x y) :
    (∃ d : Fin 2, y = x + (if d = 0 then 0 else 1)) ∨ (x = y + 1) := by
  rcases h with rfl | hadj
  · exact Or.inl ⟨0, by simp⟩
  · rw [SimpleGraph.cycleGraph_adj] at hadj
    rcases hadj with h1 | h2
    · right; calc x = y + (x - y) := by abel
        _ = y + 1 := by rw [h1]
    · left; refine ⟨1, ?_⟩
      calc y = x + (y - x) := by abel
        _ = x + 1 := by rw [h2]
        _ = _ := by simp

/-- **New `d = 7` Pure `K_{7/2}` Function-Graph Record `α_func(C_7^7) ≥ 3,684` (`thm_A2_func_c7_pow7_ge_3684`):**
Extends Cycle 1's zero-loss pure `K_{7/2}` function-graph ladder (`d=3..6: 33, 108, 367, 1,109`)
to `d = 7` via Wedge A's certified `3,684`-vertex singleton-fiber independent set (`+14` above
`367 * 10 = 3,670`, `99.946%` of `α(C_7^7) ≥ 3,686`)! -/
theorem thm_A2_func_c7_pow7_ge_3684 :
    ∃ S : Finset (Fin 7 → Fin 7),
      (c7PowPi 7).IsIndepSet (S : Set (Fin 7 → Fin 7)) ∧
      (∀ x ∈ S, ∀ y ∈ S, (∀ i : Fin 6, x i.castSucc = y i.castSucc) → x = y) ∧
      S.card = 3684 ∧ 367 * 10 < S.card := by
  classical
  let S : Finset (Fin 7 → Fin 7) :=
    Finset.univ.biUnion fun x0 : Fin 7 =>
      Finset.univ.biUnion fun x1 : Fin 7 =>
        Finset.univ.biUnion fun x2 : Fin 7 =>
          ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset
  have hmem : ∀ x : Fin 7 → Fin 7,
      x ∈ S ↔ (x 3, x 4, x 5, x 6) ∈ func3684Bucket (x 0) (x 1) (x 2) := by
    intro x
    simp only [S, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨x0, x1, x2, t, ht, hxt⟩
      have h0 : x0 = x 0 := congrFun hxt 0
      have h1 : x1 = x 1 := congrFun hxt 1
      have h2 : x2 = x 2 := congrFun hxt 2
      subst h0; subst h1; subst h2
      have hteq : t = (x 3, x 4, x 5, x 6) :=
        Prod.ext (congrFun hxt 3) (Prod.ext (congrFun hxt 4) (Prod.ext (congrFun hxt 5) (congrFun hxt 6)))
      rwa [← hteq]
    · intro hx
      refine ⟨x 0, x 1, x 2, (x 3, x 4, x 5, x 6), hx, ?_⟩
      funext i; fin_cases i <;> rfl
  have hFunc : ∀ x ∈ S, ∀ y ∈ S, (∀ i : Fin 6, x i.castSucc = y i.castSucc) → x = y := by
    intro x hx y hy hbase
    have h0 : x 0 = y 0 := hbase 0
    have h1 : x 1 = y 1 := hbase 1
    have h2 : x 2 = y 2 := hbase 2
    have h3 : x 3 = y 3 := hbase 3
    have h4 : x 4 = y 4 := hbase 4
    have h5 : x 5 = y 5 := hbase 5
    have hbx := (hmem x).mp hx
    have hby := (hmem y).mp hy
    rw [← h0, ← h1, ← h2] at hby
    have hpw := func3684_nodup_base (x 0) (x 1) (x 2)
    by_contra hne
    have h6ne : x 6 ≠ y 6 := by
      intro h6; apply hne; funext i; fin_cases i <;> assumption
    have htne : (x 3, x 4, x 5, x 6) ≠ (y 3, y 4, y 5, y 6) :=
      fun h => h6ne (congrArg (fun p => p.2.2.2) h)
    have hpw_mem : ∀ {l : List (Fin 7 × Fin 7 × Fin 7 × Fin 7)}
        {R : (Fin 7 × Fin 7 × Fin 7 × Fin 7) → (Fin 7 × Fin 7 × Fin 7 × Fin 7) → Prop},
        l.Pairwise R → (∀ a b, R a b → R b a) →
        ∀ {a b}, a ∈ l → b ∈ l → a ≠ b → R a b := by
      intro l R hP hS
      induction hP with
      | nil => intro _ _ ha; cases ha
      | @cons hd tl hhd _ ih =>
        intro a b ha hb hne
        rcases List.mem_cons.mp ha with rfl | ha' <;> rcases List.mem_cons.mp hb with rfl | hb'
        · exact absurd rfl hne
        · exact hhd b hb'
        · exact hS b a (hhd a ha')
        · exact ih ha' hb' hne
    have hrel := hpw_mem hpw (fun a b hab => by
      rcases hab with h | h | h
      · exact Or.inl h.symm
      · exact Or.inr (Or.inl h.symm)
      · exact Or.inr (Or.inr h.symm)) hbx hby htne
    rcases hrel with hn3 | hn4 | hn5
    · exact hn3 h3
    · exact hn4 h4
    · exact hn5 h5
  -- Oriented helper: rules out any adjacent pair `(x, y)` in `S` with `y 0 = x 0 + (0 or 1)`:
  have hInd_dir : ∀ x y : Fin 7 → Fin 7, x ∈ S → y ∈ S → x ≠ y →
      (c7PowPi 7).Adj x y → (∃ d0 : Fin 2, y 0 = x 0 + if d0 = 0 then 0 else 1) → False := by
    intro x y hx hy hxy hadj ⟨d0, hy0⟩
    have hbx := (hmem x).mp hx
    have hby := (hmem y).mp hy
    rw [strongPowPi_adj] at hadj
    obtain ⟨_, hcoord⟩ := hadj
    obtain ⟨d1, hy1⟩ := c7_eq_or_adj_offset (x 1) (y 1) (hcoord 1)
    obtain ⟨d2, hy2⟩ := c7_eq_or_adj_offset (x 2) (y 2) (hcoord 2)
    have hchk := func3684_indep_sym (x 0) (x 1) (x 2) d0 d1 d2
    dsimp only [func3684PairCheck2] at hchk
    rw [← hy0, ← hy1, ← hy2] at hchk
    have h1 := List.all_eq_true.mp hchk (x 3, x 4, x 5, x 6) hbx
    have h2 := List.all_eq_true.mp h1 (y 3, y 4, y 5, y 6) hby
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
    rcases h2 with ((((⟨⟨⟨h0eq, h1eq⟩, h2eq⟩, hteq⟩ | hd3) | hd4) | hd5) | hd6)
    · apply hxy; funext i; fin_cases i
      · exact h0eq
      · exact h1eq
      · exact h2eq
      · exact congrArg Prod.fst hteq
      · exact congrArg (fun p => p.2.1) hteq
      · exact congrArg (fun p => p.2.2.1) hteq
      · exact congrArg (fun p => p.2.2.2) hteq
    · rcases c7DistGe2B_ne_adj hd3 with ⟨hn, ha⟩; rcases hcoord 3 with e | a; exact hn e; exact ha a
    · rcases c7DistGe2B_ne_adj hd4 with ⟨hn, ha⟩; rcases hcoord 4 with e | a; exact hn e; exact ha a
    · rcases c7DistGe2B_ne_adj hd5 with ⟨hn, ha⟩; rcases hcoord 5 with e | a; exact hn e; exact ha a
    · rcases c7DistGe2B_ne_adj hd6 with ⟨hn, ha⟩; rcases hcoord 6 with e | a; exact hn e; exact ha a
  have hInd : (c7PowPi 7).IsIndepSet (S : Set (Fin 7 → Fin 7)) := by
    intro x hx y hy hxy hadj
    have h0 := ((strongPowPi_adj _ _ _ _).mp hadj).2 0
    rcases c7_eq_or_adj_oriented (x 0) (y 0) h0 with hdir | hrev
    · exact hInd_dir x y (Finset.mem_coe.mp hx) (Finset.mem_coe.mp hy) hxy hadj hdir
    · exact hInd_dir y x (Finset.mem_coe.mp hy) (Finset.mem_coe.mp hx) hxy.symm hadj.symm ⟨1, by simpa using hrev⟩
  have hCard : S.card = 3684 := by
    have hinj_toVec : ∀ x0 x1 x2 : Fin 7, Function.Injective (func3684ToVec7 x0 x1 x2) := fun x0 x1 x2 a b hab =>
      Prod.ext (congrFun hab 3) (Prod.ext (congrFun hab 4) (Prod.ext (congrFun hab 5) (congrFun hab 6)))
    have hnodup : ∀ x0 x1 x2 : Fin 7, (func3684Bucket x0 x1 x2).Nodup := fun x0 x1 x2 =>
      (func3684_nodup_base x0 x1 x2).imp fun {a b} hor heq => by
        subst heq; rcases hor with h | h | h <;> exact h rfl
    have hdisj0 : Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x0 => Finset.univ.biUnion fun x1 : Fin 7 =>
          Finset.univ.biUnion fun x2 : Fin 7 =>
            ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset) := by
      intro a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, _, h1⟩; rcases hvb with ⟨_, _, _, _, h2⟩
      exact hab ((congrFun h1 0).trans (congrFun h2 0).symm)
    have hdisj1 : ∀ x0 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x1 => Finset.univ.biUnion fun x2 : Fin 7 =>
          ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset) := by
      intro x0 a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, _, h1⟩; rcases hvb with ⟨_, _, _, h2⟩
      exact hab ((congrFun h1 1).trans (congrFun h2 1).symm)
    have hdisj2 : ∀ x0 x1 : Fin 7, Set.PairwiseDisjoint (Finset.univ : Finset (Fin 7))
        (fun x2 => ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset) := by
      intro x0 x1 a _ b _ hab; change Disjoint _ _; rw [Finset.disjoint_left]; intro v hva hvb
      simp only [List.mem_toFinset, List.mem_map] at hva hvb
      rcases hva with ⟨_, _, h1⟩; rcases hvb with ⟨_, _, h2⟩
      exact hab ((congrFun h1 2).trans (congrFun h2 2).symm)
    have hleaf : ∀ x0 x1 x2 : Fin 7,
        (((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset).card =
        (func3684Bucket x0 x1 x2).length := fun x0 x1 x2 => by
      rw [List.toFinset_card_of_nodup ((hnodup x0 x1 x2).map (hinj_toVec x0 x1 x2)), List.length_map]
    calc S.card = ∑ x0 : Fin 7, (Finset.univ.biUnion fun x1 : Fin 7 =>
            Finset.univ.biUnion fun x2 : Fin 7 =>
              ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset).card :=
          Finset.card_biUnion hdisj0
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, (Finset.univ.biUnion fun x2 : Fin 7 =>
            ((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.card_biUnion (hdisj1 x0)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7,
            (((func3684Bucket x0 x1 x2).map (func3684ToVec7 x0 x1 x2)).toFinset).card :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.card_biUnion (hdisj2 x0 x1)
      _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (func3684Bucket x0 x1 x2).length :=
          Finset.sum_congr rfl fun x0 _ => Finset.sum_congr rfl fun x1 _ =>
            Finset.sum_congr rfl fun x2 _ => hleaf x0 x1 x2
      _ = 3684 := func3684_card_ok
  exact ⟨S, hInd, hFunc, hCard, by omega⟩

end ShannonC7.Stage22C2
