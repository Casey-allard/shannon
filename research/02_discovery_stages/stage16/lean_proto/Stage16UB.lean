import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.FinitePowerUpper
import ShannonC7.StructuralBounds
import ShannonC7.ComplementDuality
import Mathlib.Tactic.FinCases

/-!
# Stage 16 Top-Down Upper-Bound Skeleton (`Stage16UB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes all Stage 16
verified Cycle 1–3 upper-bound breakthroughs (`Zero sorry` in Sections 1–2) and isolates the
remaining `Sub-Theorem C1'` / `C2'` frontier doors in Section 3:

1. **Section 1 (`@phase-engine` Cycle 3): Sum-Free `{±3}^d` Cubic-Skewness Law (`0 sorry`):**
   - `zmod7_top_sum_free_3` & `zmod7_top_pair_sum`: `{3, 4} ⊂ ZMod 7` is 3-sum-free (`a+b+c ≠ 0`)
     and `{3, 4} + {3, 4} ⊆ {0, 1, 6}` (disjoint from `{3, 4}`).
   - `topBand_sum_free_TTT`, `z7_topBand_sum_free_PTT`, `pBand_topBand_sum_free_PPT`:
     exact `TTT = 0`, `PTT = 0`, and Pigeonhole `PPT = 0` Fourier triad vanishing theorems.
   - `cubic_moment_ge_of_nonneg` & `centered_cubic_identity` & `cubic_skewness_lower_of_nonneg`:
     for ANY `σ ≥ 0` with `∑ σ = ∑ σ² = M > 0`, `(∑ T³) / M ≥ 1 - 3μ + 2μ²`, so any spectrum
     with `|∑ T³| / M < 1 - 3μ + 2μ²` (e.g. `triad_UB_over_M` on Stage 15 Ghost `d=4..7` and
     mutated `Ghost_n3dm1` `d=5..7`) analytically refutes `σ ≥ 0` for ALL Hermitian Fourier phases.

2. **Section 2 (`@d4-anatomist` Cycles 2–3): Box Cross-Correlation, Void Second-Moment,
   Maximal-IS Box Cover, & `P₆ ⊠ G` / `C₇^⊠3` Slice Trap (`0 sorry`):**
   - `boxCrossCorr_le_one`: `(B_d f)(z) ≤ 1` for EVERY nonempty independent set `I ⊆ C₇^⊠d`.
   - `lovaszProd_violates_boxCrossCorr`: `f_lov^⊗d` violates `(B_d f) ≤ 1` exponentially for ALL
     `d ≥ 1` (`((lovaszThetaC7 - 1) / 2)^d > 1` at `(3,...,3)` and `(lovaszThetaC7 - 1)^d > 2^d > 1`
     at `(4,...,4)`).
   - `voidAutocorr_nonneg_of_indep`: `0 ≤ ∑ x, V(x) * V(x + z)` (`G_V(z) ≥ 0`) for every IS `I`.
   - `maximal_indep_boxTranspose_ge_one`: `(B_dᵀ S)(x) ≥ 1` everywhere (0 empty `2^d`-boxes) for
     every maximal independent set `I ⊆ C₇^⊠d`.
   - `p6_strongProd_indepNum_le` & `c7_pow3_slice_trap_ge_four`: `(P₆ ⊠ G).indepNum ≤ 3 * G.indepNum`
     for every finite graph `G`, forcing every slice `s_t` of any `≥ 34`-point IS in `C₇^⊠3` to
     satisfy `s_t ≥ 4`.

3. **Section 3: Isolated Stage 16 `Sub-Theorem C1'` & `Sub-Theorem C2'` Gates (`sorry` isolated).**
-/

namespace Stage16Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Sum-Free `{±3}^d` Cubic-Skewness Law (`Zero sorry`) -/

/-- Top-frequency modes `{±3} = {3, 4}` in `ZMod 7`. -/
def IsTopMode (k : ZMod 7) : Prop := k = 3 ∨ k = 4

instance : DecidablePred IsTopMode := fun k => inferInstanceAs (Decidable (k = 3 ∨ k = 4))

/-- Exact 3-sum-freeness of `{3, 4} ⊂ ZMod 7`: `a + b + c ≠ 0` (`TTT = 0`). -/
theorem zmod7_top_sum_free_3 (a b c : ZMod 7)
    (ha : IsTopMode a) (hb : IsTopMode b) (hc : IsTopMode c) :
    a + b + c ≠ 0 := by
  revert a b c ha hb hc
  decide

/-- Pair-sum closure: `{3, 4} + {3, 4} ⊆ {0, 1, 6}`, disjoint from `{3, 4}` (`PTT = 0`). -/
theorem zmod7_top_pair_sum (a b : ZMod 7) (ha : IsTopMode a) (hb : IsTopMode b) :
    a + b = 0 ∨ a + b = 1 ∨ a + b = 6 := by
  revert a b ha hb
  decide

theorem isTopMode_neg_iff (a : ZMod 7) : IsTopMode (-a) ↔ IsTopMode a := by
  revert a
  decide

theorem isTopMode_ne_zero {a : ZMod 7} (ha : IsTopMode a) : a ≠ 0 := by
  revert a ha
  decide

/-- `n_3 = d` Fourier band `{±3}^d ⊂ (ZMod 7)^d`. -/
def TopBand {d : ℕ} (ξ : Fin d → ZMod 7) : Prop := ∀ i : Fin d, IsTopMode (ξ i)

/-- `n_3 ≥ 1` band `Z_7^d ⊂ (ZMod 7)^d`. -/
def Z7Band {d : ℕ} (ξ : Fin d → ZMod 7) : Prop := ∃ i : Fin d, IsTopMode (ξ i)

/-- High-zero-count band `c_0(ξ) > d / 2`. -/
def PBand {d : ℕ} (ξ : Fin d → ZMod 7) : Prop :=
  d < 2 * (Finset.univ.filter fun i : Fin d => ξ i = 0).card

/-- **`TTT = 0` Theorem (`0 < d`):** no three vectors in `{±3}^d` sum to `0`. -/
theorem topBand_sum_free_TTT {d : ℕ} (hd : 0 < d) {ξ₁ ξ₂ ξ₃ : Fin d → ZMod 7}
    (h1 : TopBand ξ₁) (h2 : TopBand ξ₂) (h3 : TopBand ξ₃) :
    ξ₁ + ξ₂ + ξ₃ ≠ 0 := by
  intro heq
  let i0 : Fin d := ⟨0, hd⟩
  have hcoord : ξ₁ i0 + ξ₂ i0 + ξ₃ i0 = 0 := congrFun heq i0
  exact zmod7_top_sum_free_3 (ξ₁ i0) (ξ₂ i0) (ξ₃ i0) (h1 i0) (h2 i0) (h3 i0) hcoord

/-- **`PTT = 0` Theorem:** no `(Z_7^d, {±3}^d, {±3}^d)` triple sums to `0`. -/
theorem z7_topBand_sum_free_PTT {d : ℕ} {ξ₁ ξ₂ ξ₃ : Fin d → ZMod 7}
    (h1 : Z7Band ξ₁) (h2 : TopBand ξ₂) (h3 : TopBand ξ₃) :
    ξ₁ + ξ₂ + ξ₃ ≠ 0 := by
  rcases h1 with ⟨i, hi⟩
  intro heq
  have hcoord : ξ₁ i + ξ₂ i + ξ₃ i = 0 := congrFun heq i
  exact zmod7_top_sum_free_3 (ξ₁ i) (ξ₂ i) (ξ₃ i) hi (h2 i) (h3 i) hcoord

/-- **`PPT = 0` Pigeonhole Theorem:** no `(PBand, PBand, {±3}^d)` triple sums to `0`. -/
theorem pBand_topBand_sum_free_PPT {d : ℕ} {ξ₁ ξ₂ ξ₃ : Fin d → ZMod 7}
    (h1 : PBand ξ₁) (h2 : PBand ξ₂) (h3 : TopBand ξ₃) :
    ξ₁ + ξ₂ + ξ₃ ≠ 0 := by
  classical
  let s1 := Finset.univ.filter fun i : Fin d => ξ₁ i = 0
  let s2 := Finset.univ.filter fun i : Fin d => ξ₂ i = 0
  have hinter_nonempty : (s1 ∩ s2).Nonempty := by
    by_contra hempty
    rw [Finset.not_nonempty_iff_eq_empty] at hempty
    have hdisj : Disjoint s1 s2 := Finset.disjoint_iff_inter_eq_empty.mpr hempty
    have hcard_union : (s1 ∪ s2).card = s1.card + s2.card := Finset.card_union_of_disjoint hdisj
    have hle_d : (s1 ∪ s2).card ≤ d := by
      simpa using Finset.card_le_univ (s1 ∪ s2)
    have hsum_gt : 2 * d < 2 * (s1.card + s2.card) := by
      have h1' : d < 2 * s1.card := h1
      have h2' : d < 2 * s2.card := h2
      omega
    omega
  rcases hinter_nonempty with ⟨i, hi⟩
  have hi1 : ξ₁ i = 0 := (Finset.mem_filter.mp (Finset.mem_inter.mp hi).1).2
  have hi2 : ξ₂ i = 0 := (Finset.mem_filter.mp (Finset.mem_inter.mp hi).2).2
  intro heq
  have hcoord : ξ₁ i + ξ₂ i + ξ₃ i = 0 := congrFun heq i
  rw [hi1, hi2, zero_add, zero_add] at hcoord
  exact isTopMode_ne_zero (h3 i) hcoord

/-- Any nonnegative real function with `∑ σ = M` and `∑ σ² = M` obeys `M ≤ ∑ σ³`. -/
theorem cubic_moment_ge_of_nonneg {α : Type*} [Fintype α] (σ : α → ℝ) (M : ℝ)
    (hnn : ∀ x, 0 ≤ σ x) (hsum : ∑ x, σ x = M) (hsq : ∑ x, (σ x) ^ 2 = M) :
    M ≤ ∑ x, (σ x) ^ 3 := by
  have hcub_nn : 0 ≤ ∑ x : α, σ x * (σ x - 1) ^ 2 :=
    Finset.sum_nonneg fun x _ => mul_nonneg (hnn x) (sq_nonneg _)
  have hexp : ∑ x : α, σ x * (σ x - 1) ^ 2 =
      (∑ x, (σ x) ^ 3) - 2 * (∑ x, (σ x) ^ 2) + ∑ x, σ x := by
    have hpt : ∀ x : α, σ x * (σ x - 1) ^ 2 = (σ x) ^ 3 - 2 * (σ x) ^ 2 + σ x := fun x => by ring
    simp_rw [hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  linarith

/-- Exact centered cubic decomposition `∑ σ³ = M (3μ - 2μ²) + ∑ (σ - μ)³`. -/
theorem centered_cubic_identity {α : Type*} [Fintype α] [Nonempty α] (σ : α → ℝ) (M : ℝ)
    (hsum : ∑ x, σ x = M) (hsq : ∑ x, (σ x) ^ 2 = M) :
    let μ : ℝ := M / (Fintype.card α : ℝ)
    ∑ x, (σ x) ^ 3 = M * (3 * μ - 2 * μ ^ 2) + ∑ x, (σ x - μ) ^ 3 := by
  dsimp only
  set N : ℝ := (Fintype.card α : ℝ)
  set μ : ℝ := M / N
  have hN_pos : 0 < N := Nat.cast_pos.mpr Fintype.card_pos
  have hμN : μ * N = M := div_mul_cancel₀ M hN_pos.ne'
  have hpt : ∀ x : α, (σ x) ^ 3 = (σ x - μ) ^ 3 + 3 * μ * (σ x) ^ 2 - 3 * μ ^ 2 * σ x + μ ^ 3 :=
    fun x => by ring
  have hs1 : ∑ x : α, 3 * μ * (σ x) ^ 2 = 3 * μ * M := by
    rw [← Finset.mul_sum, hsq]
  have hs2 : ∑ x : α, 3 * μ ^ 2 * σ x = 3 * μ ^ 2 * M := by
    rw [← Finset.mul_sum, hsum]
  have hs3 : ∑ _x : α, μ ^ 3 = N * μ ^ 3 := by
    simp [N]
  calc ∑ x, (σ x) ^ 3
      = ∑ x, ((σ x - μ) ^ 3 + 3 * μ * (σ x) ^ 2 - 3 * μ ^ 2 * σ x + μ ^ 3) :=
        Finset.sum_congr rfl fun x _ => hpt x
    _ = (∑ x, (σ x - μ) ^ 3) + (∑ x, 3 * μ * (σ x) ^ 2) -
          (∑ x, 3 * μ ^ 2 * σ x) + ∑ _x : α, μ ^ 3 := by
        simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib]
    _ = (∑ x, (σ x - μ) ^ 3) + 3 * μ * M - 3 * μ ^ 2 * M + N * μ ^ 3 := by
        rw [hs1, hs2, hs3]
    _ = M * (3 * μ - 2 * μ ^ 2) + ∑ x, (σ x - μ) ^ 3 := by
        have hN_mu3 : N * μ ^ 3 = M * μ ^ 2 := by
          calc N * μ ^ 3 = (μ * N) * μ ^ 2 := by ring
            _ = M * μ ^ 2 := by rw [hμN]
        linarith

/-- **Cubic-Skewness Lower Bound (`Zero sorry`):**
any `σ ≥ 0` with `∑ σ = ∑ σ² = M > 0` satisfies `1 - 3μ + 2μ² ≤ (∑ (σ - μ)³) / M`. -/
theorem cubic_skewness_lower_of_nonneg {α : Type*} [Fintype α] [Nonempty α] (σ : α → ℝ) (M : ℝ)
    (hM : 0 < M) (hnn : ∀ x, 0 ≤ σ x) (hsum : ∑ x, σ x = M) (hsq : ∑ x, (σ x) ^ 2 = M) :
    let μ : ℝ := M / (Fintype.card α : ℝ)
    1 - 3 * μ + 2 * μ ^ 2 ≤ (∑ x, (σ x - μ) ^ 3) / M := by
  dsimp only
  have hcub := cubic_moment_ge_of_nonneg σ M hnn hsum hsq
  have hid := centered_cubic_identity σ M hsum hsq
  dsimp only at hid
  rw [le_div_iff₀ hM]
  linarith

/-- **Triad Refutation Theorem (`Zero sorry`):**
any spectrum/field with `|∑ (σ - μ)³| / M < 1 - 3μ + 2μ²` (such as Stage 15's Ghost `d=4..7`
and `Ghost_n3dm1` `d=5..7` via `triad_UB_over_M`) cannot admit ANY `σ ≥ 0` realization. -/
theorem triad_refutes_nonneg {α : Type*} [Fintype α] [Nonempty α] (σ : α → ℝ) (M : ℝ)
    (hM : 0 < M) (hsum : ∑ x, σ x = M) (hsq : ∑ x, (σ x) ^ 2 = M)
    (htriad : |∑ x, (σ x - M / (Fintype.card α : ℝ)) ^ 3| / M <
      1 - 3 * (M / (Fintype.card α : ℝ)) + 2 * (M / (Fintype.card α : ℝ)) ^ 2) :
    ¬ (∀ x, 0 ≤ σ x) := by
  intro hnn
  have hlow := cubic_skewness_lower_of_nonneg σ M hM hnn hsum hsq
  dsimp only at hlow
  have hle_abs : (∑ x, (σ x - M / (Fintype.card α : ℝ)) ^ 3) / M ≤
      |∑ x, (σ x - M / (Fintype.card α : ℝ)) ^ 3| / M :=
    div_le_div_of_nonneg_right (le_abs_self _) hM.le
  linarith

/-! ## Section 2: Box Cross-Correlation `(B_d f) ≤ 1`, Void `G_V ≥ 0`, Maximal-IS Cover, & `P₆ ⊠ G` (`Zero sorry`) -/

/-- Binary hypercube offset `q ∈ {0,1}^d` inside `(ZMod 7)^d`. -/
def boxVec {d : ℕ} (q : Fin d → Fin 2) : Fin d → ZMod 7 :=
  fun i => ((q i).val : ZMod 7)

lemma boxVec_injective (d : ℕ) : Function.Injective (boxVec (d := d)) := by
  intro q₁ q₂ hq
  ext i
  have hval : ((q₁ i).val : ZMod 7) = ((q₂ i).val : ZMod 7) := congrFun hq i
  have hfin : q₁ i = q₂ i := by
    revert hval
    cases q₁ i using Fin.cases with
    | zero =>
      cases q₂ i using Fin.cases with
      | zero => intro _; rfl
      | succ b =>
        have hb : b = 0 := Fin.eq_zero b
        subst hb
        intro hc
        exfalso
        revert hc
        decide
    | succ a =>
      have ha : a = 0 := Fin.eq_zero a
      subst ha
      cases q₂ i using Fin.cases with
      | zero =>
        intro hc
        exfalso
        revert hc
        decide
      | succ b =>
        have hb : b = 0 := Fin.eq_zero b
        subst hb
        intro _; rfl
  exact congrArg Fin.val hfin

def boxMap (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) (x : Fin d → ZMod 7) : ℝ :=
  ∑ q : Fin d → Fin 2, σ (x - boxVec q)

def boxTransposeMap (d : ℕ) (S : (Fin d → ZMod 7) → ℝ) (x : Fin d → ZMod 7) : ℝ :=
  ∑ q : Fin d → Fin 2, S (x + boxVec q)

def indVec {d : ℕ} (I : Finset (Fin d → ZMod 7)) (x : Fin d → ZMod 7) : ℝ :=
  if x ∈ I then 1 else 0

private lemma boxVec_diff_close (a b : Fin 2) :
    ((a.val : ZMod 7) - (b.val : ZMod 7)) = 0 ∨
      C7.Adj ((b.val : ZMod 7)) ((a.val : ZMod 7)) := by
  fin_cases a <;> fin_cases b <;> decide

lemma box_unique_hit_of_indep {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (x : Fin d → ZMod 7) {q₁ q₂ : Fin d → Fin 2}
    (hq₁ : x - boxVec q₁ ∈ I) (hq₂ : x - boxVec q₂ ∈ I) :
    q₁ = q₂ := by
  by_contra hne
  have hne_pt : x - boxVec q₁ ≠ x - boxVec q₂ := by
    intro heq
    apply hne
    apply boxVec_injective d
    have h1 : boxVec q₁ = x - (x - boxVec q₁) := (sub_sub_cancel x (boxVec q₁)).symm
    have h2 : boxVec q₂ = x - (x - boxVec q₂) := (sub_sub_cancel x (boxVec q₂)).symm
    rw [h1, h2, heq]
  have hadj : (strongPowPi C7 d).Adj (x - boxVec q₁) (x - boxVec q₂) := by
    refine ⟨hne_pt, fun i => ?_⟩
    rcases boxVec_diff_close (q₁ i) (q₂ i) with h0 | hadj_i
    · left
      change x i - ((q₁ i).val : ZMod 7) = x i - ((q₂ i).val : ZMod 7)
      rw [sub_eq_zero.mp h0]
    · right
      change C7.Adj (x i - ((q₁ i).val : ZMod 7)) (x i - ((q₂ i).val : ZMod 7))
      rw [c7_adj] at hadj_i ⊢
      have hsub₁ : (x i - ((q₁ i).val : ZMod 7)) - (x i - ((q₂ i).val : ZMod 7)) =
          ((q₂ i).val : ZMod 7) - ((q₁ i).val : ZMod 7) := by ring
      have hsub₂ : (x i - ((q₂ i).val : ZMod 7)) - (x i - ((q₁ i).val : ZMod 7)) =
          ((q₁ i).val : ZMod 7) - ((q₂ i).val : ZMod 7) := by ring
      rw [hsub₁, hsub₂]
      exact hadj_i
  exact hI hq₁ hq₂ hne_pt hadj

theorem boxMap_indVec_le_one {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (x : Fin d → ZMod 7) :
    boxMap d (indVec I) x ≤ 1 := by
  classical
  by_cases hex : ∃ q₀ : Fin d → Fin 2, x - boxVec q₀ ∈ I
  · rcases hex with ⟨q₀, hq₀⟩
    unfold boxMap
    rw [Finset.sum_eq_single q₀]
    · simp [indVec, hq₀]
    · intro q _ hq_ne
      by_cases hmem : x - boxVec q ∈ I
      · exact absurd (box_unique_hit_of_indep hI x hmem hq₀) hq_ne
      · simp [indVec, hmem]
    · intro hnot
      exact absurd (Finset.mem_univ q₀) hnot
  · push Not at hex
    unfold boxMap
    have h0 : (∑ q : Fin d → Fin 2, indVec I (x - boxVec q)) = 0 :=
      Finset.sum_eq_zero fun q _ => by simp [indVec, hex q]
    linarith

/-- Normalized autocorrelation `f_I(z) = M⁻¹ ∑_x 1_I(x) 1_I(x + z)` of an independent set `I`. -/
noncomputable def indepAutocorr (d : ℕ) (I : Finset (Fin d → ZMod 7))
    (z : Fin d → ZMod 7) : ℝ :=
  (I.card : ℝ)⁻¹ * ∑ x : Fin d → ZMod 7, indVec I x * indVec I (x + z)

/-- Box cross-correlation operator `(B_d f)(z) = ∑_{q ∈ {0,1}^d} f(z - q)`. -/
def boxCrossCorr (d : ℕ) (f : (Fin d → ZMod 7) → ℝ) (z : Fin d → ZMod 7) : ℝ :=
  ∑ q : Fin d → Fin 2, f (z - boxVec q)

/-- **Sound Box Cross-Correlation Inequality (`Zero sorry`):**
for EVERY nonempty independent set `I ⊆ C₇^⊠d` and EVERY `z`, `(B_d f_I)(z) ≤ 1`. -/
theorem boxCrossCorr_le_one {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (hne : I.Nonempty) (z : Fin d → ZMod 7) :
    boxCrossCorr d (indepAutocorr d I) z ≤ 1 := by
  have hcard_pos : (0 : ℝ) < (I.card : ℝ) := Nat.cast_pos.mpr hne.card_pos
  have hrew : boxCrossCorr d (indepAutocorr d I) z =
      (I.card : ℝ)⁻¹ * ∑ x : Fin d → ZMod 7,
        indVec I x * boxMap d (indVec I) (x + z) := by
    unfold boxCrossCorr indepAutocorr boxMap
    rw [← Finset.mul_sum]
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [show x + (z - boxVec q) = (x + z) - boxVec q by ring]
  rw [hrew]
  have hpt : ∀ x : Fin d → ZMod 7,
      indVec I x * boxMap d (indVec I) (x + z) ≤ indVec I x := fun x => by
    have hx_nn : 0 ≤ indVec I x := by unfold indVec; split_ifs <;> norm_num
    simpa [mul_one] using mul_le_mul_of_nonneg_left (boxMap_indVec_le_one hI (x + z)) hx_nn
  have hsum_le : (∑ x : Fin d → ZMod 7, indVec I x * boxMap d (indVec I) (x + z)) ≤
      (I.card : ℝ) := by
    calc (∑ x : Fin d → ZMod 7, indVec I x * boxMap d (indVec I) (x + z))
        ≤ ∑ x : Fin d → ZMod 7, indVec I x := Finset.sum_le_sum fun x _ => hpt x
      _ = (I.card : ℝ) := by simp [indVec]
  calc (I.card : ℝ)⁻¹ * ∑ x : Fin d → ZMod 7, indVec I x * boxMap d (indVec I) (x + z)
      ≤ (I.card : ℝ)⁻¹ * (I.card : ℝ) :=
        mul_le_mul_of_nonneg_left hsum_le (inv_nonneg.mpr hcard_pos.le)
    _ = 1 := inv_mul_cancel₀ hcard_pos.ne'

/-- 1D Lovász product autocorrelation `f_lov(0)=1, f_lov(±3)=(ϑ-1)/2, else 0`. -/
noncomputable def fLov1D (z : ZMod 7) : ℝ :=
  if z = 0 then 1 else if z = 3 ∨ z = 4 then (lovaszThetaC7 - 1) / 2 else 0

/-- `d`-fold product `f_lov^⊗d`. -/
noncomputable def fLovProd (d : ℕ) (z : Fin d → ZMod 7) : ℝ :=
  ∏ i : Fin d, fLov1D (z i)

private lemma boxCrossCorr_prod {d : ℕ} (g : ZMod 7 → ℝ) (c : ZMod 7) :
    boxCrossCorr d (fun z => ∏ i : Fin d, g (z i)) (fun _ => c) =
      (g c + g (c - 1)) ^ d := by
  unfold boxCrossCorr boxVec
  have hrew :
      (∑ q : Fin d → Fin 2, ∏ i : Fin d, g (((fun _ : Fin d => c) - fun i => ((q i).val : ZMod 7)) i)) =
      ∑ q : Fin d → Fin 2, ∏ i : Fin d, g (c - ((q i).val : ZMod 7)) := rfl
  have hsplit : (∑ q : Fin d → Fin 2, ∏ i : Fin d, g (c - ((q i).val : ZMod 7))) =
      ∏ _i : Fin d, ∑ q : Fin 2, g (c - ((q.val : ZMod 7))) := by
    symm
    exact Fintype.prod_sum (fun (_ : Fin d) (q : Fin 2) => g (c - ((q.val : ZMod 7))))
  rw [hrew, hsplit, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  have h1d : (∑ q : Fin 2, g (c - ((q.val : ZMod 7)))) = g c + g (c - 1) := by
    rw [Fin.sum_univ_two]
    simp
  rw [h1d]

/-- **Exponential Violation of `(B_d f) ≤ 1` by `f_lov^⊗d` (`Zero sorry`):**
for EVERY `d ≥ 1`, `(B_d f_lov^⊗d)(3,...,3) = ((ϑ-1)/2)^d > 1` and `(B_d f_lov^⊗d)(4,...,4) = (ϑ-1)^d > 2^d > 1`. -/
theorem lovaszProd_violates_boxCrossCorr {d : ℕ} (hd : 1 ≤ d) :
    1 < boxCrossCorr d (fLovProd d) (fun _ => 3) ∧
    (2 : ℝ) ^ d < boxCrossCorr d (fLovProd d) (fun _ => 4) := by
  have hth3 : (3 : ℝ) < lovaszThetaC7 := lovaszThetaC7_gt_three
  have hf3 : fLov1D 3 + fLov1D (3 - 1) = (lovaszThetaC7 - 1) / 2 := by
    have h2 : (3 : ZMod 7) - 1 = 2 := by decide
    have h30 : (3 : ZMod 7) ≠ 0 := by decide
    have h20 : (2 : ZMod 7) ≠ 0 := by decide
    have h234 : ¬ ((2 : ZMod 7) = 3 ∨ (2 : ZMod 7) = 4) := by decide
    rw [h2]
    simp [fLov1D, h30, h20, h234]
  have hf4 : fLov1D 4 + fLov1D (4 - 1) = lovaszThetaC7 - 1 := by
    have h3 : (4 : ZMod 7) - 1 = 3 := by decide
    have h40 : (4 : ZMod 7) ≠ 0 := by decide
    have h30 : (3 : ZMod 7) ≠ 0 := by decide
    rw [h3]
    simp [fLov1D, h40, h30]
  have hgt1 : 1 < (lovaszThetaC7 - 1) / 2 := by linarith
  have hgt2 : (2 : ℝ) < lovaszThetaC7 - 1 := by linarith
  constructor
  · change 1 < boxCrossCorr d (fun z => ∏ i, fLov1D (z i)) (fun _ => 3)
    rw [boxCrossCorr_prod fLov1D 3, hf3]
    exact one_lt_pow₀ hgt1 (by omega)
  · change (2 : ℝ) ^ d < boxCrossCorr d (fun z => ∏ i, fLov1D (z i)) (fun _ => 4)
    rw [boxCrossCorr_prod fLov1D 4, hf4]
    exact pow_lt_pow_left₀ hgt2 (by norm_num) (by omega)

/-- **Void Second-Moment Nonnegativity (`Zero sorry`):** `G_V(z) ≥ 0` for every IS `I ⊆ C₇^⊠d`. -/
theorem voidAutocorr_nonneg_of_indep {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (z : Fin d → ZMod 7) :
    0 ≤ ∑ x : Fin d → ZMod 7,
      (1 - boxMap d (indVec I) x) * (1 - boxMap d (indVec I) (x + z)) := by
  refine Finset.sum_nonneg fun x _ => mul_nonneg ?_ ?_
  · linarith [boxMap_indVec_le_one hI x]
  · linarith [boxMap_indVec_le_one hI (x + z)]

private lemma c7_eq_or_adj_box_step {a b : ZMod 7} (h : a = b ∨ C7.Adj a b) :
    ∃ q r : Fin 2, a + (q.val : ZMod 7) - (r.val : ZMod 7) = b := by
  revert a b h
  decide

/-- **Maximal Independent Set Box-Cover Non-Vacancy (`Zero sorry`):**
for EVERY maximal independent set `I ⊆ C₇^⊠d` and EVERY `x ∈ (ZMod 7)^d`,
`(B_dᵀ S)(x) ≥ 1` (zero empty `2^d`-boxes `x + {0,1}^d` inside the void `V_d`). -/
theorem maximal_indep_boxTranspose_ge_one {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hmax : ∀ x : Fin d → ZMod 7, x ∉ I → ∃ y ∈ I, (strongPowPi C7 d).Adj x y)
    (x : Fin d → ZMod 7) :
    1 ≤ boxTransposeMap d (boxMap d (indVec I)) x := by
  classical
  have hy : ∃ y ∈ I, ∀ i : Fin d, x i = y i ∨ C7.Adj (x i) (y i) := by
    by_cases hx : x ∈ I
    · exact ⟨x, hx, fun _ => Or.inl rfl⟩
    · obtain ⟨y, hyI, hadj⟩ := hmax x hx
      exact ⟨y, hyI, hadj.2⟩
  rcases hy with ⟨y, hyI, hcoord⟩
  have hstep : ∀ i : Fin d, ∃ q r : Fin 2,
      x i + (q.val : ZMod 7) - (r.val : ZMod 7) = y i := fun i => by
    obtain ⟨q, r, hqr⟩ := c7_eq_or_adj_box_step (hcoord i)
    exact ⟨q, r, hqr⟩
  choose q r hqr using hstep
  have hpt : x + boxVec q - boxVec r = y := by
    ext i
    simpa [boxVec] using hqr i
  have hbox_nn : ∀ q' : Fin d → Fin 2, 0 ≤ boxMap d (indVec I) (x + boxVec q') := fun q' =>
    Finset.sum_nonneg fun r' _ => by unfold indVec; split_ifs <;> norm_num
  have hS_ge1 : 1 ≤ boxMap d (indVec I) (x + boxVec q) := by
    unfold boxMap
    have hind_nn : ∀ r' : Fin d → Fin 2, 0 ≤ indVec I ((x + boxVec q) - boxVec r') := fun r' => by
      unfold indVec; split_ifs <;> norm_num
    calc (1 : ℝ) = indVec I y := by simp [indVec, hyI]
      _ = indVec I ((x + boxVec q) - boxVec r) := by rw [hpt]
      _ ≤ ∑ r' : Fin d → Fin 2, indVec I ((x + boxVec q) - boxVec r') :=
        Finset.single_le_sum (fun r' _ => hind_nn r') (Finset.mem_univ r)
  calc (1 : ℝ) ≤ boxMap d (indVec I) (x + boxVec q) := hS_ge1
    _ ≤ ∑ q' : Fin d → Fin 2, boxMap d (indVec I) (x + boxVec q') :=
      Finset.single_le_sum (fun q' _ => hbox_nn q') (Finset.mem_univ q)

/-- Path graph `P₆` on `Fin 6`. -/
def P6 : SimpleGraph (Fin 6) where
  Adj a b := (a.val + 1 = b.val) ∨ (b.val + 1 = a.val)
  symm := ⟨fun _ _ h => h.symm⟩
  loopless := ⟨fun a h => by rcases h with h | h <;> omega⟩

private theorem p6_pair_adj (k : Fin 3) :
    P6.Adj ⟨2 * k.val, by omega⟩ ⟨2 * k.val + 1, by omega⟩ :=
  Or.inl rfl

/-- **`P₆ ⊠ G` Packing Bound (`@d4-anatomist` Cycle 3 `C₇^⊠3` Slice Trap — Zero `sorry`):**
for EVERY finite graph `G`, `α(P₆ ⊠ G) ≤ 3 * α(G)`. -/
theorem p6_strongProd_indepNum_le {W : Type*} [Fintype W] (G : SimpleGraph W) :
    (P6 ⊠ G).indepNum ≤ 3 * G.indepNum := by
  classical
  obtain ⟨S, hS_indep, hS_card⟩ := (P6 ⊠ G).exists_isNIndepSet_indepNum
  rw [← hS_card]
  let slice : Fin 6 → Finset W := fun i => (S.filter fun p => p.1 = i).image Prod.snd
  have mem_slice : ∀ (i : Fin 6) (w : W), w ∈ slice i ↔ (i, w) ∈ S := by
    intro i w
    simp only [slice, Finset.mem_image, Finset.mem_filter, Prod.exists]
    exact ⟨fun ⟨a, b, ⟨hab, heq⟩, hbw⟩ => by subst heq hbw; exact hab,
      fun h => ⟨i, w, ⟨h, rfl⟩, rfl⟩⟩
  have card_slice : ∀ i : Fin 6, (slice i).card = (S.filter fun p => p.1 = i).card := fun i => by
    apply Finset.card_image_of_injOn
    rintro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hb
    simp only [Finset.mem_coe, Finset.mem_filter] at h₁ h₂
    exact Prod.ext (h₁.2.trans h₂.2.symm) hb
  have hsum : ∑ i : Fin 6, (slice i).card = S.card := by
    simp_rw [card_slice]
    exact (Finset.card_eq_sum_card_fiberwise (f := Prod.fst) (s := S) (t := Finset.univ)
      (fun _ _ => Finset.mem_univ _)).symm
  have hpair : ∀ k : Fin 3,
      (slice ⟨2 * k.val, by omega⟩).card + (slice ⟨2 * k.val + 1, by omega⟩).card ≤
        G.indepNum := by
    intro k
    let a : Fin 6 := ⟨2 * k.val, by omega⟩
    let b : Fin 6 := ⟨2 * k.val + 1, by omega⟩
    have hab : P6.Adj a b := p6_pair_adj k
    have hdisj : Disjoint (slice a) (slice b) := by
      rw [Finset.disjoint_left]
      intro w hwa hwb
      exact hS_indep ((mem_slice a w).mp hwa) ((mem_slice b w).mp hwb)
        (fun h => hab.ne (congrArg Prod.fst h))
        ⟨fun h => hab.ne (congrArg Prod.fst h), Or.inr hab, Or.inl rfl⟩
    have hindep : G.IsIndepSet ((slice a ∪ slice b : Finset W) : Set W) := by
      intro u hu v hv huv hGadj
      simp only [Finset.mem_coe, Finset.mem_union] at hu hv
      rcases hu with hu | hu <;> rcases hv with hv | hv
      · exact hS_indep ((mem_slice a u).mp hu) ((mem_slice a v).mp hv)
          (fun h => huv (congrArg Prod.snd h))
          ⟨fun h => huv (congrArg Prod.snd h), Or.inl rfl, Or.inr hGadj⟩
      · exact hS_indep ((mem_slice a u).mp hu) ((mem_slice b v).mp hv)
          (fun h => hab.ne (congrArg Prod.fst h))
          ⟨fun h => hab.ne (congrArg Prod.fst h), Or.inr hab, Or.inr hGadj⟩
      · exact hS_indep ((mem_slice b u).mp hu) ((mem_slice a v).mp hv)
          (fun h => hab.symm.ne (congrArg Prod.fst h))
          ⟨fun h => hab.symm.ne (congrArg Prod.fst h), Or.inr hab.symm, Or.inr hGadj⟩
      · exact hS_indep ((mem_slice b u).mp hu) ((mem_slice b v).mp hv)
          (fun h => huv (congrArg Prod.snd h))
          ⟨fun h => huv (congrArg Prod.snd h), Or.inl rfl, Or.inr hGadj⟩
    rw [← Finset.card_union_of_disjoint hdisj]
    exact hindep.card_le_indepNum
  have hsum_pair :
      (∑ i : Fin 6, (slice i).card) =
        ∑ k : Fin 3, ((slice ⟨2 * k.val, by omega⟩).card +
          (slice ⟨2 * k.val + 1, by omega⟩).card) := by
    rw [Fin.sum_univ_six, Fin.sum_univ_three]
    simp
    ring
  calc S.card = ∑ i : Fin 6, (slice i).card := hsum.symm
    _ = ∑ k : Fin 3, ((slice ⟨2 * k.val, by omega⟩).card +
          (slice ⟨2 * k.val + 1, by omega⟩).card) := hsum_pair
    _ ≤ ∑ _k : Fin 3, G.indepNum := Finset.sum_le_sum fun k _ => hpair k
    _ = 3 * G.indepNum := by simp

/-- **Slice Trap Lower Bound for `C₇ ⊠ G` (`Zero sorry`):**
for any independent set `S` in `C₇ ⊠ G` and any slice `t : ZMod 7`,
`|S| ≤ |(S.filter (·.1 = t))| + 3 * α(G)`. -/
theorem c7_prod_slice_ge_sub_three_alpha {W : Type*} [Fintype W] {G : SimpleGraph W}
    {S : Finset (ZMod 7 × W)} (hS : (C7 ⊠ G).IsIndepSet (S : Set (ZMod 7 × W)))
    (t : ZMod 7) :
    S.card ≤ (S.filter fun p => p.1 = t).card + 3 * G.indepNum := by
  classical
  let S_rest := S.filter fun p => p.1 ≠ t
  have hsplit : S.card = (S.filter fun p => p.1 = t).card + S_rest.card := by
    simpa [S_rest] using (Finset.card_filter_add_card_filter_not (s := S) (p := fun p => p.1 = t)).symm
  let emb : Fin 6 → ZMod 7 := fun k => t + ((k.val + 1 : ℕ) : ZMod 7)
  have hemb_adj : ∀ a b : Fin 6, P6.Adj a b → C7.Adj (emb a) (emb b) := by
    intro a b hab
    rw [c7_adj]
    rcases hab with h1 | h2
    · right
      have hba : ((b.val + 1 : ℕ) : ZMod 7) = ((a.val + 1 : ℕ) : ZMod 7) + 1 := by
        rw [← h1]; push_cast; ring
      calc emb b - emb a = (t + ((b.val + 1 : ℕ) : ZMod 7)) - (t + ((a.val + 1 : ℕ) : ZMod 7)) := rfl
        _ = ((b.val + 1 : ℕ) : ZMod 7) - ((a.val + 1 : ℕ) : ZMod 7) := by ring
        _ = 1 := by rw [hba]; ring
    · left
      have hab' : ((a.val + 1 : ℕ) : ZMod 7) = ((b.val + 1 : ℕ) : ZMod 7) + 1 := by
        rw [← h2]; push_cast; ring
      calc emb a - emb b = (t + ((a.val + 1 : ℕ) : ZMod 7)) - (t + ((b.val + 1 : ℕ) : ZMod 7)) := rfl
        _ = ((a.val + 1 : ℕ) : ZMod 7) - ((b.val + 1 : ℕ) : ZMod 7) := by ring
        _ = 1 := by rw [hab']; ring
  let inv : ZMod 7 → Fin 6 := fun z =>
    if hz : z = t then 0
    else ⟨((z - t).val - 1), by
      have hne0 : z - t ≠ 0 := sub_ne_zero.mpr hz
      have hpos : 0 < (z - t).val := Nat.pos_of_ne_zero fun hv =>
        hne0 ((ZMod.val_eq_zero _).mp hv)
      have hlt7 : (z - t).val < 7 := ZMod.val_lt _
      omega⟩
  have hinv_left : ∀ {z : ZMod 7}, z ≠ t → emb (inv z) = z := by
    intro z hz
    simp only [inv, dif_neg hz, emb]
    have hpos : 0 < (z - t).val := Nat.pos_of_ne_zero fun hv =>
      hz (sub_eq_zero.mp ((ZMod.val_eq_zero _).mp hv))
    have hsub : ((z - t).val - 1 + 1 : ℕ) = (z - t).val := Nat.sub_add_cancel hpos
    rw [hsub, ZMod.natCast_zmod_val, add_sub_cancel]
  let S_p6 : Finset (Fin 6 × W) :=
    S_rest.attach.image fun ⟨p, _⟩ => (inv p.1, p.2)
  have hS_p6_card : S_p6.card = S_rest.card := by
    rw [← Finset.card_attach (s := S_rest)]
    apply Finset.card_image_of_injOn
    rintro ⟨⟨z₁, w₁⟩, h₁⟩ _ ⟨⟨z₂, w₂⟩, h₂⟩ _ heq
    have hz1 : z₁ ≠ t := (Finset.mem_filter.mp h₁).2
    have hz2 : z₂ ≠ t := (Finset.mem_filter.mp h₂).2
    have hinv_eq : inv z₁ = inv z₂ := congrArg Prod.fst heq
    have hw_eq : w₁ = w₂ := congrArg Prod.snd heq
    have hz_eq : z₁ = z₂ := by
      rw [← hinv_left hz1, ← hinv_left hz2, hinv_eq]
    exact Subtype.ext (Prod.ext hz_eq hw_eq)
  have hS_p6_indep : (P6 ⊠ G).IsIndepSet (S_p6 : Set (Fin 6 × W)) := by
    intro ⟨a₁, w₁⟩ h₁ ⟨a₂, w₂⟩ h₂ hne hadj
    simp only [S_p6, Finset.coe_image, Set.mem_image, Finset.mem_coe, Finset.mem_attach,
      true_and, Subtype.exists] at h₁ h₂
    rcases h₁ with ⟨⟨z₁, w₁'⟩, hz₁mem, heq1⟩
    rcases h₂ with ⟨⟨z₂, w₂'⟩, hz₂mem, heq2⟩
    have hz₁_ne : z₁ ≠ t := (Finset.mem_filter.mp hz₁mem).2
    have hz₂_ne : z₂ ≠ t := (Finset.mem_filter.mp hz₂mem).2
    have hz₁_in : (z₁, w₁') ∈ S := (Finset.mem_filter.mp hz₁mem).1
    have hz₂_in : (z₂, w₂') ∈ S := (Finset.mem_filter.mp hz₂mem).1
    have ha1 : inv z₁ = a₁ := congrArg Prod.fst heq1
    have hw1 : w₁' = w₁ := congrArg Prod.snd heq1
    have ha2 : inv z₂ = a₂ := congrArg Prod.fst heq2
    have hw2 : w₂' = w₂ := congrArg Prod.snd heq2
    subst hw1 hw2
    have hne_z : (z₁, w₁') ≠ (z₂, w₂') := by
      intro hzw
      apply hne
      have hz_eq : z₁ = z₂ := congrArg Prod.fst hzw
      have hw_eq : w₁' = w₂' := congrArg Prod.snd hzw
      exact Prod.ext (by rw [← ha1, ← ha2, hz_eq]) hw_eq
    have hC7_adj : (C7 ⊠ G).Adj (z₁, w₁') (z₂, w₂') := by
      refine ⟨hne_z, ?_, hadj.2.2⟩
      rcases hadj.2.1 with hpa | hpadj
      · left
        have haeq : a₁ = a₂ := hpa
        rw [← hinv_left hz₁_ne, ← hinv_left hz₂_ne, ha1, ha2, haeq]
      · right
        rw [← hinv_left hz₁_ne, ← hinv_left hz₂_ne, ha1, ha2]
        exact hemb_adj a₁ a₂ hpadj
    exact hS hz₁_in hz₂_in hne_z hC7_adj
  have hle_p6 : S_p6.card ≤ (P6 ⊠ G).indepNum := hS_p6_indep.card_le_indepNum
  have hle_rest : S_rest.card ≤ 3 * G.indepNum := by
    rw [← hS_p6_card]
    exact hle_p6.trans (p6_strongProd_indepNum_le G)
  omega

/-- **`C₇^⊠3` Slice Trap (`Zero sorry`):** any IS in `C₇ ⊠ C₇^⊠2` of size `≥ 34` has every slice `≥ 4`. -/
theorem c7_pow3_slice_trap_ge_four
    {S : Finset (ZMod 7 × (Fin 2 → ZMod 7))}
    (hS : (C7 ⊠ strongPowPi C7 2).IsIndepSet (S : Set _))
    (h34 : 34 ≤ S.card) (t : ZMod 7) :
    4 ≤ (S.filter fun p => p.1 = t).card := by
  have h := c7_prod_slice_ge_sub_three_alpha hS t
  rw [← strongPow_indepNum_eq_pi, ← cycleGraph7_strongPowPi_indepNum_eq 2, alpha_c7_pow2] at h
  omega

/-! ## Section 3: Stage 16 Isolated Open Frontier Gates (`Sub-Theorem C1'` & `Sub-Theorem C2'`) -/

/-- Remaining `Sub-Theorem C1'` gate (`Stage15UB.lean:1145`):
an exponential-order analytical coupling from `σ ≥ 0 ∧ B_d σ ∈ {0,1} ∧ Δ_Lov ≥ 0`
(now augmented with `triadUB`, `H_box_def = 0`, `B_d f ≤ 1`, and `B_dᵀ S ≥ 1`)
that breaks `ϑ(C₇)^d` asymptotically. -/
theorem subthm_C1_prime_stage16_open :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, 1 ≤ d₀ ∧ ∀ d : ℕ, d₀ ≤ d →
      ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤
        lovaszThetaC7 * Real.exp (-η₀) := by
  sorry

theorem target_UB_of_C1_prime :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  rcases subthm_C1_prime_stage16_open with ⟨η₀, hη₀, d₀, _, hle⟩
  have htend := shannonCapacity_tendsto (SimpleGraph.cycleGraph 7)
  have hlim : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    le_of_tendsto htend (Filter.eventually_atTop.mpr ⟨d₀, hle⟩)
  have hexp : Real.exp (-η₀) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hth_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hstrict : lovaszThetaC7 * Real.exp (-η₀) < lovaszThetaC7 := by
    simpa [mul_one] using mul_lt_mul_of_pos_left hexp hth_pos
  exact lt_of_le_of_lt hlim hstrict

/-- Isomorphism-invariant submultiplicative functional calibrated to `C₅ = √5` and `< ϑ(C₇)`. -/
structure ValidClass6Functional extends SubmultGraphFunctional where
  iso_invariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W}, (G ≃g H) → val G = val H
  c5_eq_sqrt5 : val (SimpleGraph.cycleGraph 5) = Real.sqrt 5
  beats_c7 : val (SimpleGraph.cycleGraph 7) < lovaszThetaC7

private def strongPow1Iso {V : Type*} (G : SimpleGraph V) : strongPow G 1 ≃g G :=
  (strongPowEquivPi G 1).trans
    { toEquiv :=
        { toFun := fun f => f 0
          invFun := fun v _ => v
          left_inv := fun f => by ext i; rw [Fin.eq_zero i]
          right_inv := fun _ => rfl }
      map_rel_iff' := by
        intro f g
        simp only [strongPowPi_adj, Equiv.coe_fn_mk, ne_eq]
        constructor
        · intro h
          refine ⟨fun heq => h.ne (congrFun heq 0), fun i => ?_⟩
          rw [Fin.eq_zero i]
          exact Or.inr h
        · rintro ⟨hne, h⟩
          rcases h 0 with h0 | h0
          · exact absurd (by ext i; rw [Fin.eq_zero i]; exact h0) hne
          · exact h0 }

private theorem validClass6_pow_le {V : Type} [Fintype V] (F : ValidClass6Functional)
    (G : SimpleGraph V) :
    ∀ d : ℕ, 1 ≤ d → F.val (strongPow G d) ≤ (F.val G) ^ d
  | 0, hd => absurd hd (by decide)
  | 1, _ => by
    rw [F.iso_invariant (strongPow1Iso G), pow_one]
  | d + 2, _ => by
    have ih := validClass6_pow_le F G (d + 1) (by omega)
    have hnn_G : 0 ≤ F.val G := (Nat.cast_nonneg _).trans (F.ge_indepNum G)
    have hiso : F.val (strongPow G (d + 2)) = F.val (strongPow G (d + 1) ⊠ G) :=
      F.iso_invariant ((strongPowAddEquiv G (d + 1) 1).trans (strongProdCongr (.refl) (strongPow1Iso G)))
    rw [hiso, pow_succ]
    exact (F.submult (strongPow G (d + 1)) G).trans (mul_le_mul_of_nonneg_right ih hnn_G)

/-- Remaining `Sub-Theorem C2'` gate (`Stage15UB.lean:1189`):
existence of a non-monotone, non-`C*`, non-matrix `ValidClass6Functional`. -/
theorem subthm_C2_prime_stage16_open : Nonempty ValidClass6Functional := by
  sorry

theorem target_UB_of_C2_prime (F : ValidClass6Functional) :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  have hnn : 0 ≤ F.val (SimpleGraph.cycleGraph 7) :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum _)
  have hcap : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ F.val (SimpleGraph.cycleGraph 7) :=
    shannonCapacity_le (SimpleGraph.cycleGraph 7) hnn fun d hd =>
      (F.ge_indepNum _).trans (validClass6_pow_le F (SimpleGraph.cycleGraph 7) d hd)
  exact lt_of_le_of_lt hcap F.beats_c7

end Stage16Proto
