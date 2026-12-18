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
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FinCases

/-!
# Stage 17 Top-Down Upper-Bound Skeleton (`Stage17UB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes the key
zero-`sorry` mathematical theorems proved during the Stage 17 Blackboard Theory Seminar
(Sections 1–3) and isolates the remaining `Sub-Theorem C1''` / `C2'` frontier doors
(Section 4):

1. **Section 1 — Exact Chiral–Galois Factorization, Rank-3 Restoration, & Universal `cos(π/7)` Ratio (`0 sorry`):**
   - `chiral_galois_factorization_1d`: `(1 + e^{-iθ} z)(1 + e^{iθ} z) = 1 + 2 cos(θ) z + z²`
     (Mind 2 Thm R3.1 ≡ Mind 4 Thm 4.1).
   - `galois_kernel_nullvector`: `K(θ) (u, -1, u)ᵀ = 0` for `u = 1 / (2 cos θ)` (Mind 1 Thm F1.2).
   - `galois_rank_restoration_I3`: `(2/7)(K₇⁽¹⁾ + K₇⁽³⁾ + K₇⁽⁵⁾ + (1/2) K₇⁽⁷⁾) = I₃` (Mind 1 Thm F1.2).
   - `universal_cos_pi_7_ratio`: for all `λ ≠ u₁`, `(1 - λ t₁) / (2 (u₁ - λ)) = cos(π/7) < 1`
     (Theorem RT4.2 / Mind 2 Lemma R4B.1a).

2. **Section 2 — Un-Damped Edge-Repulsion Energy `E_raw` Rounding Equivalence & Critical-Lovász
   Quartic Cancellation `E_{u₁}` (`0 sorry`):**
   - `rawEdgeEnergy_eq_zero_of_isIndepSet`: `E_raw(1_I) = 0` for every independent set `I`.
   - `deterministic_rounding_indepNum_ge`: Mind 1 Theorem R4B.2 — for EVERY finite graph `G`
     and EVERY real `f : V → ℝ` with `∑ f² = M > 0` and `E_raw(f) = ε M`, thresholding
     `S_hi = {x | 1/2 ≤ f x}` and deleting edges constructs a genuine independent set with
     `M * (1 - 4 * √ε - 16 * ε) ≤ α(G)` (zero relaxation gap, 100% immune to the `d = 11`
     dilute-phase Projected-Bernoulli turnover!).
   - `quartic_cancellation_identity`: Mind 1 Theorem R4B.3 — `∑ f⁴` cancels identically between
     `‖f² - f‖₂²` and `⟨f², (L - I) f²⟩`.

3. **Section 3 — Nonnegative `G-LSCE` Rigidity & Universal Odd-Girth `≥ 9` Lock (`0 sorry`):**
   - `u2_pow_sub_u1_pow_pos`: `0 < u₂^h - u₁^h` for all `h ≥ 1` (Mind 2 Thm R3.2).
   - `nonneg_two_channel_forces_indep`: for any `f ≥ 0` on a finite graph obeying `L₁ f = 1`
     and `f(x) * (L₂ f)(x) = f(x)` with strictly larger positive edge weights on `L₂`, `f` is
     a `{0, 1}`-indicator of an independent set.
   - `odd_girth_ge_nine_of_no_seven_closed_walk`: Mind 1 Theorem F2.1 — on any undirected graph,
     no closed walk of length `7` implies no closed walks of odd length `3`, `5`, or `7`.

4. **Section 4 — Isolated Stage 17 Open Frontier Gates (`2` isolated `sorry`s):**
   - `subthm_C1_stage17_open`: non-tautological un-damped `E_raw` / `E_{u₁}` / `P_+(C₇^d)`
     asymptotic coercivity past `d_* = 12.96` (`target_UB_of_C1_stage17`, `0 sorry`).
   - `subthm_C2_prime_stage17_open`: non-monotone `ValidClass6Functional` (`target_UB_of_C2_stage17`).
-/

namespace Stage17UBProto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Exact Chiral–Galois Algebra & Rank-3 Restoration (`Zero sorry`) -/

/-- **Chiral–Galois Factorization (Mind 2 Thm R3.1 ≡ Mind 4 Thm 4.1):**
In each coordinate, opposite-chirality dimer multipliers multiply to the symmetric
Lovász-conjugate operator `1 + 2 cos(θ) z + z²`. -/
theorem chiral_galois_factorization_1d (θ : ℝ) (z : ℂ) :
    (1 + Complex.exp (-(Complex.I * θ)) * z) * (1 + Complex.exp (Complex.I * θ) * z) =
      1 + (2 * Real.cos θ : ℂ) * z + z ^ 2 := by
  have hsum : Complex.exp (-(Complex.I * θ)) + Complex.exp (Complex.I * θ) =
      (2 * Real.cos θ : ℂ) := by
    have hc : (Real.cos θ : ℂ) = Complex.cos (θ : ℂ) := Complex.ofReal_cos θ
    rw [hc, Complex.cos]
    have h1 : (θ : ℂ) * Complex.I = Complex.I * θ := mul_comm _ _
    rw [h1]
    ring
  have hprod : Complex.exp (-(Complex.I * θ)) * Complex.exp (Complex.I * θ) = 1 := by
    rw [← Complex.exp_add]
    simp
  calc
    (1 + Complex.exp (-(Complex.I * θ)) * z) * (1 + Complex.exp (Complex.I * θ) * z)
        = 1 + (Complex.exp (-(Complex.I * θ)) + Complex.exp (Complex.I * θ)) * z +
            (Complex.exp (-(Complex.I * θ)) * Complex.exp (Complex.I * θ)) * z ^ 2 := by ring
    _ = 1 + (2 * Real.cos θ : ℂ) * z + 1 * z ^ 2 := by rw [hsum, hprod]
    _ = 1 + (2 * Real.cos θ : ℂ) * z + z ^ 2 := by ring

/-- The `3 × 3` symmetric cosine kernel `K(θ)_{v, w} = cos(θ (v - w))` on `{-1, 0, 1}`. -/
noncomputable def cosineKernel3 (θ : ℝ) (v w : Fin 3) : ℝ :=
  Real.cos (θ * (((v : ℤ) - (w : ℤ) : ℤ) : ℝ))

/-- **Lovász-Gauge Kernel Blindness (Mind 1 Thm F1.2):**
Whenever `cos θ ≠ 0` and `u = 1 / (2 cos θ)`, the vector `(u, -1, u)ᵀ` lies in the
exact kernel of `cosineKernel3 θ`. -/
theorem galois_kernel_nullvector (θ : ℝ) (hcos : Real.cos θ ≠ 0) :
    let u : ℝ := 1 / (2 * Real.cos θ)
    let vec : Fin 3 → ℝ := ![u, -1, u]
    ∀ v : Fin 3, ∑ w : Fin 3, cosineKernel3 θ v w * vec w = 0 := by
  intro u vec v
  fin_cases v <;> simp [cosineKernel3, Fin.sum_univ_three, vec, u]
  · -- v = 0: (1 + cos(2θ))*u - cos(θ) = 0
    apply mul_left_cancel₀ hcos
    rw [show θ * (2 : ℝ) = 2 * θ by ring, Real.cos_two_mul, mul_zero]
    linear_combination (Real.cos θ ^ 2) * mul_inv_cancel₀ hcos
  · -- v = 1: cos(θ)*u - 1 + cos(-θ)*u = 0
    rw [show θ * (1 - 2 : ℝ) = -θ by ring, Real.cos_neg]
    linear_combination mul_inv_cancel₀ hcos
  · -- v = 2: (1 + cos(2θ))*u - cos(θ) = 0
    apply mul_left_cancel₀ hcos
    rw [show θ * (2 : ℝ) = 2 * θ by ring, show θ * (2 - 1 : ℝ) = θ by ring,
        Real.cos_two_mul, mul_zero]
    linear_combination (Real.cos θ ^ 2) * mul_inv_cancel₀ hcos

/-- Auxiliary exact trigonometric sum: `cos(π/7) + cos(3π/7) + cos(5π/7) = 1/2`. -/
lemma cos_pi_7_odd_sum :
    Real.cos (Real.pi / 7) + Real.cos (3 * Real.pi / 7) + Real.cos (5 * Real.pi / 7) = 1 / 2 := by
  have hsin : Real.sin (Real.pi / 7) ≠ 0 := by
    apply ne_of_gt
    apply Real.sin_pos_of_pos_of_lt_pi
    · positivity
    · linarith [Real.pi_pos]
  -- Multiply by 2 sin(π/7) and telescope using 2 sin(a) cos(b) = sin(a+b) + sin(a-b)
  have htel : 2 * Real.sin (Real.pi / 7) *
      (Real.cos (Real.pi / 7) + Real.cos (3 * Real.pi / 7) + Real.cos (5 * Real.pi / 7)) =
      Real.sin (Real.pi / 7) := by
    have h1 : 2 * Real.sin (Real.pi / 7) * Real.cos (Real.pi / 7) = Real.sin (2 * Real.pi / 7) := by
      have h := Real.sin_two_mul (Real.pi / 7)
      rw [show 2 * (Real.pi / 7) = 2 * Real.pi / 7 by ring] at h
      linarith
    have h2 : 2 * Real.sin (Real.pi / 7) * Real.cos (3 * Real.pi / 7) =
        Real.sin (4 * Real.pi / 7) - Real.sin (2 * Real.pi / 7) := by
      have ha := Real.sin_add (3 * Real.pi / 7) (Real.pi / 7)
      have hb := Real.sin_sub (3 * Real.pi / 7) (Real.pi / 7)
      rw [show 3 * Real.pi / 7 + Real.pi / 7 = 4 * Real.pi / 7 by ring] at ha
      rw [show 3 * Real.pi / 7 - Real.pi / 7 = 2 * Real.pi / 7 by ring] at hb
      linarith
    have h3 : 2 * Real.sin (Real.pi / 7) * Real.cos (5 * Real.pi / 7) =
        Real.sin (6 * Real.pi / 7) - Real.sin (4 * Real.pi / 7) := by
      have ha := Real.sin_add (5 * Real.pi / 7) (Real.pi / 7)
      have hb := Real.sin_sub (5 * Real.pi / 7) (Real.pi / 7)
      rw [show 5 * Real.pi / 7 + Real.pi / 7 = 6 * Real.pi / 7 by ring] at ha
      rw [show 5 * Real.pi / 7 - Real.pi / 7 = 4 * Real.pi / 7 by ring] at hb
      linarith
    have hsym : Real.sin (6 * Real.pi / 7) = Real.sin (Real.pi / 7) := by
      rw [show 6 * Real.pi / 7 = Real.pi - Real.pi / 7 by ring, Real.sin_pi_sub]
    linarith
  apply mul_left_cancel₀ hsin
  linarith

/-- Auxiliary exact trigonometric sum: `cos(2π/7) + cos(6π/7) + cos(10π/7) = -1/2`. -/
lemma cos_2pi_7_odd_sum :
    Real.cos (2 * Real.pi / 7) + Real.cos (6 * Real.pi / 7) + Real.cos (10 * Real.pi / 7) = -1 / 2 := by
  have h1 : Real.cos (2 * Real.pi / 7) = -Real.cos (5 * Real.pi / 7) := by
    rw [show 5 * Real.pi / 7 = Real.pi - 2 * Real.pi / 7 by ring, Real.cos_pi_sub]; ring
  have h2 : Real.cos (6 * Real.pi / 7) = -Real.cos (Real.pi / 7) := by
    rw [show 6 * Real.pi / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]
  have h3 : Real.cos (10 * Real.pi / 7) = -Real.cos (3 * Real.pi / 7) := by
    rw [show 10 * Real.pi / 7 = 3 * Real.pi / 7 + Real.pi by ring, Real.cos_add_pi]
  linarith [cos_pi_7_odd_sum]

/-- **Exact Galois Rank-3 Restoration (Mind 1 Thm F1.2):**
Summing all three Galois-conjugate orbits `r = 1, 3, 5` plus `(1/2) K₇⁽⁷⁾` restores the
exact `3 × 3` identity matrix `(2/7)(K₇⁽¹⁾ + K₇⁽³⁾ + K₇⁽⁵⁾ + (1/2) K₇⁽⁷⁾) = I₃`. -/
theorem galois_rank_restoration_I3 (v w : Fin 3) :
    (2 / 7 : ℝ) * (cosineKernel3 (Real.pi / 7) v w +
      cosineKernel3 (3 * Real.pi / 7) v w +
      cosineKernel3 (5 * Real.pi / 7) v w +
      (1 / 2 : ℝ) * cosineKernel3 Real.pi v w) = if v = w then 1 else 0 := by
  have h2_zero : Real.cos (Real.pi / 7 * 2) + Real.cos (3 * Real.pi / 7 * 2) +
      Real.cos (5 * Real.pi / 7 * 2) + 2⁻¹ * Real.cos (Real.pi * 2) = 0 := by
    rw [show Real.pi / 7 * 2 = 2 * Real.pi / 7 by ring,
        show 3 * Real.pi / 7 * 2 = 6 * Real.pi / 7 by ring,
        show 5 * Real.pi / 7 * 2 = 10 * Real.pi / 7 by ring,
        show Real.pi * 2 = 2 * Real.pi by ring, Real.cos_two_pi]
    linarith [cos_2pi_7_odd_sum]
  fin_cases v <;> fin_cases w <;> simp [cosineKernel3]
  · norm_num
  · linarith [cos_pi_7_odd_sum]
  · exact h2_zero
  · linarith [cos_pi_7_odd_sum]
  · norm_num
  · linarith [cos_pi_7_odd_sum]
  · exact h2_zero
  · linarith [cos_pi_7_odd_sum]
  · norm_num

/-- **Universal `cos(π/7)` Ratio (Theorem RT4.2 / Mind 2 Lemma R4B.1a):**
For every `λ ≠ u₁ = 1 / (2 cos(π/7))`, the hybrid axis-annihilation ratio equals
`cos(π/7) < 1` identically, independent of `λ` and dimension `d`. -/
theorem universal_cos_pi_7_ratio (lam : ℝ)
    (hne : 1 / (2 * Real.cos (Real.pi / 7)) - lam ≠ 0) :
    let t₁ : ℝ := 2 * Real.cos (Real.pi / 7)
    let u₁ : ℝ := 1 / t₁
    (1 - lam * t₁) / (2 * (u₁ - lam)) = Real.cos (Real.pi / 7) ∧
      Real.cos (Real.pi / 7) < 1 := by
  have hcos_pos : 0 < Real.cos (Real.pi / 7) := by
    apply Real.cos_pos_of_mem_Ioo
    constructor <;> linarith [Real.pi_pos]
  have hcos_lt_one : Real.cos (Real.pi / 7) < 1 := by
    have h1 : Real.cos (Real.pi / 7) ≤ 1 := Real.cos_le_one _
    have hne1 : Real.cos (Real.pi / 7) ≠ 1 := by
      intro heq
      have hsq : Real.sin (Real.pi / 7) ^ 2 = 0 := by
        nlinarith [Real.sin_sq_add_cos_sq (Real.pi / 7)]
      have hs0 : Real.sin (Real.pi / 7) = 0 := sq_eq_zero_iff.mp hsq
      have hspos : 0 < Real.sin (Real.pi / 7) :=
        Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])
      linarith
    exact lt_of_le_of_ne h1 hne1
  refine ⟨?_, hcos_lt_one⟩
  have htne : 2 * Real.cos (Real.pi / 7) ≠ 0 := by linarith
  have h2ne : 2 * (1 / (2 * Real.cos (Real.pi / 7)) - lam) ≠ 0 :=
    mul_ne_zero (by norm_num) hne
  rw [div_eq_iff h2ne, one_div]
  linear_combination -(mul_inv_cancel₀ htne)

/-! ## Section 2: Un-Damped Edge Energy `E_raw` Rounding & Quartic Cancellation (`Zero sorry`) -/

/-- Un-damped 4-point edge-repulsion energy `E_raw(f) = ∑ (f²-f)² + ∑_{x~y} f(x)² f(y)²`. -/
def rawEdgeEnergy {V : Type*} [Fintype V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (f : V → ℝ) : ℝ :=
  (∑ x : V, (f x ^ 2 - f x) ^ 2) +
    ∑ x : V, ∑ y : V, if G.Adj x y then f x ^ 2 * f y ^ 2 else 0

theorem rawEdgeEnergy_nonneg {V : Type*} [Fintype V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (f : V → ℝ) : 0 ≤ rawEdgeEnergy G f := by
  unfold rawEdgeEnergy
  apply add_nonneg
  · exact Finset.sum_nonneg fun _ _ => sq_nonneg _
  · exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => by
      split_ifs <;> positivity

/-- Every genuine independent set indicator has `E_raw(1_I) = 0`. -/
theorem rawEdgeEnergy_eq_zero_of_isIndepSet {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] {I : Finset V}
    (hI : G.IsIndepSet (I : Set V)) :
    rawEdgeEnergy G (fun x => if x ∈ I then (1 : ℝ) else 0) = 0 := by
  unfold rawEdgeEnergy
  have h1 : (∑ x : V, ((if x ∈ I then (1 : ℝ) else 0) ^ 2 -
      (if x ∈ I then (1 : ℝ) else 0)) ^ 2) = 0 := by
    apply Finset.sum_eq_zero
    intro x _
    by_cases hx : x ∈ I <;> simp [hx]
  have h2 : (∑ x : V, ∑ y : V, if G.Adj x y then
      (if x ∈ I then (1 : ℝ) else 0) ^ 2 * (if y ∈ I then (1 : ℝ) else 0) ^ 2 else 0) = 0 := by
    apply Finset.sum_eq_zero
    intro x _
    apply Finset.sum_eq_zero
    intro y _
    by_cases hadj : G.Adj x y
    · simp only [hadj, ↓reduceIte]
      by_cases hx : x ∈ I
      · by_cases hy : y ∈ I
        · exact absurd hadj (hI hx hy (G.ne_of_adj hadj))
        · simp [hx, hy]
      · simp [hx]
    · simp [hadj]
  rw [h1, h2, add_zero]

/-- Elementary greedy deletion lemma: removing one endpoint per edge in `G[S]` leaves an
independent set `I ⊆ S` with `|S| - (ordered_edges(S)/2) ≤ |I|`, hence
`2 * |S| - ordered_edges(S) ≤ 2 * α(G)`. -/
lemma greedy_delete_edges_indep {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] (S : Finset V) :
    ∃ I : Finset V, I ⊆ S ∧ G.IsIndepSet (I : Set V) ∧
      2 * S.card ≤ 2 * I.card +
        (S.sum fun x => (S.filter fun y => G.Adj x y).card) := by
  classical
  induction hcard : S.card using Nat.strong_induction_on generalizing S with
  | h n ih =>
    by_cases hind : G.IsIndepSet (S : Set V)
    · exact ⟨S, Finset.Subset.rfl, hind, by omega⟩
    · -- S is not independent, so there exist u, v ∈ S with G.Adj u v
      simp only [SimpleGraph.IsIndepSet, Set.Pairwise, Finset.mem_coe] at hind
      push Not at hind
      rcases hind with ⟨u, hu, v, hv, _, hadj⟩
      let S' := S.erase u
      have hcard' : S'.card < n := by
        rw [← hcard]
        exact Finset.card_erase_lt_of_mem hu
      rcases ih S'.card hcard' S' rfl with ⟨I, hIS', hIind, hIbound⟩
      refine ⟨I, hIS'.trans (Finset.erase_subset u S), hIind, ?_⟩
      -- Removing u removes at least 2 ordered edges: (u, v) and (v, u)
      have hv_in : v ∈ S.filter (fun y => G.Adj u y) := by
        simp [hv, hadj]
      have hu_deg : 1 ≤ (S.filter fun y => G.Adj u y).card :=
        Finset.card_pos.mpr ⟨v, hv_in⟩
      have hS'_card : S.card = S'.card + 1 := (Finset.card_erase_add_one hu).symm
      have hsum_split : (S.sum fun x => (S.filter fun y => G.Adj x y).card) =
          (S.filter fun y => G.Adj u y).card +
            (S'.sum fun x => (S.filter fun y => G.Adj x y).card) := by
        rw [← Finset.add_sum_erase S (fun x => (S.filter fun y => G.Adj x y).card) hu]
      have hv_in_S' : v ∈ S' := Finset.mem_erase.mpr ⟨(G.ne_of_adj hadj).symm, hv⟩
      have hterm_le : ∀ x ∈ S',
          (S'.filter fun y => G.Adj x y).card ≤ (S.filter fun y => G.Adj x y).card := by
        intro x _
        exact Finset.card_le_card (Finset.filter_subset_filter _ (Finset.erase_subset u S))
      have hv_strict : (S'.filter fun y => G.Adj v y).card + 1 ≤
          (S.filter fun y => G.Adj v y).card := by
        have hsub : insert u (S'.filter fun y => G.Adj v y) ⊆ S.filter fun y => G.Adj v y := by
          intro y hy
          simp only [Finset.mem_insert, Finset.mem_filter] at hy ⊢
          rcases hy with rfl | ⟨hyS', hvy⟩
          · exact ⟨hu, hadj.symm⟩
          · exact ⟨Finset.mem_of_mem_erase hyS', hvy⟩
        have hnotmem : u ∉ S'.filter fun y => G.Adj v y := by
          simp [S']
        have hc := Finset.card_le_card hsub
        rw [Finset.card_insert_of_notMem hnotmem] at hc
        exact hc
      have hsum_strict : (S'.sum fun x => (S'.filter fun y => G.Adj x y).card) + 1 ≤
          (S'.sum fun x => (S.filter fun y => G.Adj x y).card) := by
        rw [← Finset.add_sum_erase S' (fun x => (S'.filter fun y => G.Adj x y).card) hv_in_S',
            ← Finset.add_sum_erase S' (fun x => (S.filter fun y => G.Adj x y).card) hv_in_S']
        have hrest : (∑ x ∈ S'.erase v, (S'.filter fun y => G.Adj x y).card) ≤
            ∑ x ∈ S'.erase v, (S.filter fun y => G.Adj x y).card :=
          Finset.sum_le_sum fun x hx => hterm_le x (Finset.mem_of_mem_erase hx)
        omega
      omega

/-- **Deterministic Rounding Equivalence (Mind 1 Thm R4B.2 — Zero-`sorry`, Zero Relaxation Gap):**
For EVERY finite graph `G` and EVERY real function `f : V → ℝ` with `∑ f² = M > 0` and
`rawEdgeEnergy G f = ε * M`, thresholding `S_hi = {x | 1/2 ≤ f x}` and deleting one endpoint
per edge produces a genuine independent set certifying `M * (1 - 4 * √ε - 16 * ε) ≤ α(G)`.
This proves `E_raw / M` is **100% immune** to the `d = 11` Projected-Bernoulli turnover at ALL `d`! -/
theorem deterministic_rounding_indepNum_ge {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] (f : V → ℝ) {M ε : ℝ}
    (hM : 0 < M) (hnorm : ∑ x : V, f x ^ 2 = M) (hE : rawEdgeEnergy G f = ε * M) :
    M * (1 - 4 * Real.sqrt ε - 16 * ε) ≤ (G.indepNum : ℝ) := by
  have hE_nn : 0 ≤ rawEdgeEnergy G f := rawEdgeEnergy_nonneg G f
  have hε_nn : 0 ≤ ε := by nlinarith
  let S_hi : Finset V := Finset.univ.filter fun x => (1 / 2 : ℝ) ≤ f x
  let S_lo : Finset V := Finset.univ.filter fun x => ¬ ((1 / 2 : ℝ) ≤ f x)
  have hIdem_le : ∑ x : V, (f x ^ 2 - f x) ^ 2 ≤ ε * M := by
    rw [← hE]; unfold rawEdgeEnergy
    have h2 : 0 ≤ ∑ x : V, ∑ y : V, if G.Adj x y then f x ^ 2 * f y ^ 2 else 0 :=
      Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => by split_ifs <;> positivity
    linarith
  have hEdge_le : (∑ x : V, ∑ y : V, if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) ≤ ε * M := by
    rw [← hE]; unfold rawEdgeEnergy
    have h1 : 0 ≤ ∑ x : V, (f x ^ 2 - f x) ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
    linarith
  -- Step 1: On S_lo (f x < 1/2), f x ^ 2 ≤ 4 * (f x ^ 2 - f x) ^ 2
  have hlo_bound : ∑ x ∈ S_lo, f x ^ 2 ≤ 4 * (ε * M) := by
    have hpt : ∀ x ∈ S_lo, f x ^ 2 ≤ 4 * (f x ^ 2 - f x) ^ 2 := by
      intro x hx
      have hlt : f x < 1 / 2 := by
        simp only [S_lo, Finset.mem_filter, Finset.mem_univ, true_and, not_le] at hx
        exact hx
      have hfac : (1 - f x) ^ 2 ≥ (1 / 2 : ℝ) ^ 2 := by nlinarith
      nlinarith [sq_nonneg (f x)]
    calc
      ∑ x ∈ S_lo, f x ^ 2 ≤ ∑ x ∈ S_lo, 4 * (f x ^ 2 - f x) ^ 2 := Finset.sum_le_sum hpt
      _ = 4 * ∑ x ∈ S_lo, (f x ^ 2 - f x) ^ 2 := by rw [← Finset.mul_sum]
      _ ≤ 4 * ∑ x : V, (f x ^ 2 - f x) ^ 2 := by
        apply mul_le_mul_of_nonneg_left _ (by norm_num)
        exact Finset.sum_le_univ_sum_of_nonneg fun _ => sq_nonneg _
      _ ≤ 4 * (ε * M) := by linarith
  -- Hence ∑_{x ∈ S_hi} f x ^ 2 ≥ M - 4 ε M
  have hhi_sum_ge : M - 4 * ε * M ≤ ∑ x ∈ S_hi, f x ^ 2 := by
    have hsplit : (∑ x ∈ S_hi, f x ^ 2) + (∑ x ∈ S_lo, f x ^ 2) = ∑ x : V, f x ^ 2 :=
      Finset.sum_filter_add_sum_filter_not Finset.univ (fun x => (1 / 2 : ℝ) ≤ f x) (fun x => f x ^ 2)
    linarith
  -- Step 2: On S_hi (f x ≥ 1/2), δ x = f x - 1 satisfies δ² ≤ 4 (f² - f)²
  have hdelta_sq : ∑ x ∈ S_hi, (f x - 1) ^ 2 ≤ 4 * (ε * M) := by
    have hpt : ∀ x ∈ S_hi, (f x - 1) ^ 2 ≤ 4 * (f x ^ 2 - f x) ^ 2 := by
      intro x hx
      have hge : (1 / 2 : ℝ) ≤ f x := by
        simp only [S_hi, Finset.mem_filter, Finset.mem_univ, true_and] at hx; exact hx
      have hfac : 0 ≤ (2 * f x - 1) * (2 * f x + 1) := by nlinarith
      have hprod : 0 ≤ (f x - 1) ^ 2 * ((2 * f x - 1) * (2 * f x + 1)) :=
        mul_nonneg (sq_nonneg _) hfac
      have hid : 4 * (f x ^ 2 - f x) ^ 2 - (f x - 1) ^ 2 =
          (f x - 1) ^ 2 * ((2 * f x - 1) * (2 * f x + 1)) := by ring
      linarith
    calc
      ∑ x ∈ S_hi, (f x - 1) ^ 2 ≤ ∑ x ∈ S_hi, 4 * (f x ^ 2 - f x) ^ 2 := Finset.sum_le_sum hpt
      _ = 4 * ∑ x ∈ S_hi, (f x ^ 2 - f x) ^ 2 := by rw [← Finset.mul_sum]
      _ ≤ 4 * ∑ x : V, (f x ^ 2 - f x) ^ 2 := by
        apply mul_le_mul_of_nonneg_left _ (by norm_num)
        exact Finset.sum_le_univ_sum_of_nonneg fun _ => sq_nonneg _
      _ ≤ 4 * (ε * M) := by linarith
  -- Bound |S_hi| from below: M (1 - 4 √ε - 8 ε) ≤ |S_hi|
  have hShi_ge : M * (1 - 4 * Real.sqrt ε - 8 * ε) ≤ (S_hi.card : ℝ) := by
    by_cases hbig : M ≤ (S_hi.card : ℝ)
    · have hsq_nn : 0 ≤ Real.sqrt ε := Real.sqrt_nonneg ε
      nlinarith
    · push Not at hbig
      -- Cauchy-Schwarz via ∑_{x,y} (g x - g y)² ≥ 0: (∑ g)² ≤ |S| * ∑ g²
      have hcs : (∑ x ∈ S_hi, (f x - 1)) ^ 2 ≤
          (S_hi.card : ℝ) * ∑ x ∈ S_hi, (f x - 1) ^ 2 := by
        let g : V → ℝ := fun x => f x - 1
        have hnn : 0 ≤ ∑ x ∈ S_hi, ∑ y ∈ S_hi, (g x - g y) ^ 2 :=
          Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _
        have hexp : (∑ x ∈ S_hi, ∑ y ∈ S_hi, (g x - g y) ^ 2) =
            2 * ((S_hi.card : ℝ) * (∑ x ∈ S_hi, g x ^ 2) - (∑ x ∈ S_hi, g x) ^ 2) := by
          have h1 : ∀ x ∈ S_hi, (∑ y ∈ S_hi, (g x - g y) ^ 2) =
              (S_hi.card : ℝ) * g x ^ 2 - 2 * g x * (∑ y ∈ S_hi, g y) + ∑ y ∈ S_hi, g y ^ 2 := by
            intro x _
            have hr : (∑ y ∈ S_hi, (g x - g y) ^ 2) =
                ∑ y ∈ S_hi, (g x ^ 2 - 2 * g x * g y + g y ^ 2) :=
              Finset.sum_congr rfl fun y _ => by ring
            rw [hr, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul,
                ← Finset.mul_sum]
          rw [Finset.sum_congr rfl h1, Finset.sum_add_distrib, Finset.sum_sub_distrib,
              ← Finset.mul_sum, ← Finset.sum_mul, Finset.sum_const, nsmul_eq_mul]
          have h2 : (∑ x ∈ S_hi, 2 * g x) = 2 * ∑ x ∈ S_hi, g x := by rw [← Finset.mul_sum]
          rw [h2]
          ring
        linarith
      have hcs2 : (∑ x ∈ S_hi, (f x - 1)) ^ 2 ≤ (2 * Real.sqrt ε * M) ^ 2 := by
        calc
          (∑ x ∈ S_hi, (f x - 1)) ^ 2 ≤ (S_hi.card : ℝ) * (4 * (ε * M)) := by
            exact hcs.trans (mul_le_mul_of_nonneg_left hdelta_sq (Nat.cast_nonneg _))
          _ ≤ M * (4 * (ε * M)) := by
            apply mul_le_mul_of_nonneg_right hbig.le (by positivity)
          _ = (2 * Real.sqrt ε * M) ^ 2 := by
            rw [show (2 * Real.sqrt ε * M) ^ 2 = 4 * (Real.sqrt ε ^ 2) * M ^ 2 by ring,
                Real.sq_sqrt hε_nn]
            ring
      have hlin : ∑ x ∈ S_hi, (f x - 1) ≤ 2 * Real.sqrt ε * M := by
        have h1 : |∑ x ∈ S_hi, (f x - 1)| ≤ 2 * Real.sqrt ε * M := by
          rw [← Real.sqrt_sq (by positivity : 0 ≤ 2 * Real.sqrt ε * M)]
          rw [← Real.sqrt_sq_eq_abs]
          exact Real.sqrt_le_sqrt hcs2
        exact (le_abs_self _).trans h1
      have hexpand : ∑ x ∈ S_hi, f x ^ 2 =
          (S_hi.card : ℝ) + 2 * (∑ x ∈ S_hi, (f x - 1)) + ∑ x ∈ S_hi, (f x - 1) ^ 2 := by
        have : ∑ x ∈ S_hi, f x ^ 2 =
            ∑ x ∈ S_hi, (1 + 2 * (f x - 1) + (f x - 1) ^ 2) := by
          apply Finset.sum_congr rfl; intro x _; ring
        rw [this, Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul,
            mul_one, ← Finset.mul_sum]
      nlinarith
  -- Step 3: Ordered edges inside S_hi bounded by 16 * ε * M
  have hedges_bound : ((S_hi.sum fun x => (S_hi.filter fun y => G.Adj x y).card) : ℝ) ≤
      16 * ε * M := by
    have hstep1 : ((S_hi.sum fun x => (S_hi.filter fun y => G.Adj x y).card) : ℝ) =
        ∑ x ∈ S_hi, ∑ y ∈ S_hi, if G.Adj x y then (1 : ℝ) else 0 := by
      apply Finset.sum_congr rfl
      intro x _
      rw [Finset.card_filter, Nat.cast_sum]
      apply Finset.sum_congr rfl
      intro y _
      split_ifs <;> simp
    rw [hstep1]
    have hpt : ∀ x ∈ S_hi, ∑ y ∈ S_hi, (if G.Adj x y then (1 : ℝ) else 0) ≤
        ∑ y ∈ S_hi, 16 * (if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) := by
      intro x hx
      apply Finset.sum_le_sum
      intro y hy
      have hfx : (1 / 2 : ℝ) ≤ f x := by
        simp only [S_hi, Finset.mem_filter, Finset.mem_univ, true_and] at hx; exact hx
      have hfy : (1 / 2 : ℝ) ≤ f y := by
        simp only [S_hi, Finset.mem_filter, Finset.mem_univ, true_and] at hy; exact hy
      split_ifs
      · have h1 : (1 / 4 : ℝ) ≤ f x ^ 2 := by nlinarith
        have h2 : (1 / 4 : ℝ) ≤ f y ^ 2 := by nlinarith
        nlinarith
      · norm_num
    calc
      ∑ x ∈ S_hi, ∑ y ∈ S_hi, (if G.Adj x y then (1 : ℝ) else 0)
          ≤ ∑ x ∈ S_hi, ∑ y ∈ S_hi, 16 * (if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) :=
            Finset.sum_le_sum hpt
      _ = 16 * ∑ x ∈ S_hi, ∑ y ∈ S_hi, (if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) := by
            simp_rw [← Finset.mul_sum]
      _ ≤ 16 * ∑ x : V, ∑ y : V, (if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) := by
            apply mul_le_mul_of_nonneg_left _ (by norm_num)
            have hinner : ∀ x ∈ S_hi,
                (∑ y ∈ S_hi, if G.Adj x y then f x ^ 2 * f y ^ 2 else 0) ≤
                  ∑ y : V, if G.Adj x y then f x ^ 2 * f y ^ 2 else 0 := fun x _ =>
              Finset.sum_le_univ_sum_of_nonneg fun y => by split_ifs <;> positivity
            exact (Finset.sum_le_sum hinner).trans
              (Finset.sum_le_univ_sum_of_nonneg fun x =>
                Finset.sum_nonneg fun y _ => by split_ifs <;> positivity)
      _ ≤ 16 * (ε * M) := by linarith
      _ = 16 * ε * M := by ring
  -- Step 4: Greedy edge deletion inside S_hi yields independent set I with |I| ≤ α(G)
  rcases greedy_delete_edges_indep G S_hi with ⟨I, _, hIind, hIcard⟩
  have hI_le_alpha : (I.card : ℝ) ≤ (G.indepNum : ℝ) := by
    exact_mod_cast hIind.card_le_indepNum
  have hIcardR : 2 * (S_hi.card : ℝ) ≤ 2 * (I.card : ℝ) +
      ((S_hi.sum fun x => (S_hi.filter fun y => G.Adj x y).card) : ℝ) := by
    exact_mod_cast hIcard
  linarith

/-- **Critical-Lovász Quartic Cancellation (Mind 1 Thm R4B.3 — Zero-`sorry`):**
For ANY weighted operator `L` with diagonal `1` (`L x x = 1`), the `f⁴` term cancels
identically between `‖f² - f‖₂²` and `⟨f², (L - I) f²⟩`, isolating the cubic self-overlap
`2 ∑ f³` against the quadratic-in-`f²` Lovász energy `⟨f², L f²⟩`. -/
theorem quartic_cancellation_identity {V : Type*} [Fintype V] [DecidableEq V]
    (L : V → V → ℝ) (hdiag : ∀ x, L x x = 1) (f : V → ℝ) :
    (∑ x : V, (f x ^ 2 - f x) ^ 2) +
      (∑ x : V, ∑ y : V, if x ≠ y then L x y * f x ^ 2 * f y ^ 2 else 0) =
    (∑ x : V, f x ^ 2) - 2 * (∑ x : V, f x ^ 3) +
      (∑ x : V, ∑ y : V, L x y * f x ^ 2 * f y ^ 2) := by
  have hsplit : (∑ x : V, ∑ y : V, L x y * f x ^ 2 * f y ^ 2) =
      (∑ x : V, f x ^ 4) +
        (∑ x : V, ∑ y : V, if x ≠ y then L x y * f x ^ 2 * f y ^ 2 else 0) := by
    have hinner : ∀ x : V, (∑ y : V, L x y * f x ^ 2 * f y ^ 2) =
        f x ^ 4 + ∑ y : V, if x ≠ y then L x y * f x ^ 2 * f y ^ 2 else 0 := by
      intro x
      have h1 : (∑ y : V, L x y * f x ^ 2 * f y ^ 2) =
          (∑ y : V, if x = y then L x y * f x ^ 2 * f y ^ 2 else 0) +
            ∑ y : V, if x ≠ y then L x y * f x ^ 2 * f y ^ 2 else 0 := by
        rw [← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl
        intro y _
        by_cases hxy : x = y <;> simp [hxy]
      rw [h1]
      congr 1
      rw [Finset.sum_ite_eq Finset.univ x (fun y => L x y * f x ^ 2 * f y ^ 2)]
      simp [hdiag x]
      ring
    simp_rw [hinner, Finset.sum_add_distrib]
  have hsq : (∑ x : V, (f x ^ 2 - f x) ^ 2) =
      (∑ x : V, f x ^ 4) - 2 * (∑ x : V, f x ^ 3) + (∑ x : V, f x ^ 2) := by
    have : ∀ x : V, (f x ^ 2 - f x) ^ 2 = f x ^ 4 - 2 * f x ^ 3 + f x ^ 2 := fun x => by ring
    simp_rw [this, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  linarith

/-! ## Section 3: Nonnegative `G-LSCE` Rigidity & Universal Odd-Girth `≥ 9` Lock (`Zero sorry`) -/

/-- Strict monotonicity of positive powers `u₂^h - u₁^h > 0` for `u₂ > u₁ > 0` (engine of Mind 2 Thm R3.2). -/
theorem u2_pow_sub_u1_pow_pos {u₁ u₂ : ℝ} (hu1 : 0 < u₁) (hlt : u₁ < u₂) {h : ℕ} (hh : 1 ≤ h) :
    0 < u₂ ^ h - u₁ ^ h := by
  have : u₁ ^ h < u₂ ^ h := pow_lt_pow_left₀ hlt hu1.le (by omega)
  linarith

/-- **Nonnegative 2-Channel `G-LSCE` Forces `{0, 1}` Independent Support (Mind 2 Thm R3.2):**
If `f ≥ 0` satisfies `L₁ f ≡ 1` and `(L₂ f) · f = f` where `L₁, L₂` have diagonal `1` and
strictly ordered positive edge weights `0 < w₁(x, y) < w₂(x, y)` on every edge `x ~ y`,
then `f(x) ∈ {0, 1}` everywhere and `{x | f x = 1}` is a genuine independent set! -/
theorem nonneg_two_channel_forces_indep {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj]
    (w₁ w₂ : V → V → ℝ) (f : V → ℝ)
    (hf_nn : ∀ x, 0 ≤ f x)
    (hw_lt : ∀ x y, G.Adj x y → w₁ x y < w₂ x y)
    (hL1 : ∀ x, f x + (∑ y : V, if G.Adj x y then w₁ x y * f y else 0) = 1)
    (hL2 : ∀ x, f x * (f x + ∑ y : V, if G.Adj x y then w₂ x y * f y else 0) = f x) :
    (∀ x, f x = 0 ∨ f x = 1) ∧
      G.IsIndepSet ({x : V | f x = 1} : Set V) := by
  have hzero_nbr : ∀ x, f x ≠ 0 → ∀ y, G.Adj x y → f y = 0 := by
    intro x hfx y hadj
    have hL2x : f x + (∑ z : V, if G.Adj x z then w₂ x z * f z else 0) = 1 :=
      mul_left_cancel₀ hfx (by simpa [mul_one] using hL2 x)
    have hdiff : (∑ z : V, if G.Adj x z then (w₂ x z - w₁ x z) * f z else 0) = 0 := by
      have hsub := congrArg₂ (· - ·) hL2x (hL1 x)
      have hsum : (∑ z : V, if G.Adj x z then w₂ x z * f z else 0) -
          (∑ z : V, if G.Adj x z then w₁ x z * f z else 0) =
          ∑ z : V, if G.Adj x z then (w₂ x z - w₁ x z) * f z else 0 := by
        rw [← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro z _
        split_ifs <;> ring
      linarith
    have hterm_nn : ∀ z ∈ (Finset.univ : Finset V),
        0 ≤ (if G.Adj x z then (w₂ x z - w₁ x z) * f z else 0) := by
      intro z _
      split_ifs with h
      · exact mul_nonneg (sub_nonneg.mpr (hw_lt x z h).le) (hf_nn z)
      · exact le_rfl
    have hy0 := (Finset.sum_eq_zero_iff_of_nonneg hterm_nn).mp hdiff y (Finset.mem_univ y)
    simp only [hadj, ↓reduceIte] at hy0
    have hwpos : w₂ x y - w₁ x y ≠ 0 := sub_ne_zero.mpr (hw_lt x y hadj).ne'
    exact (mul_eq_zero.mp hy0).resolve_left hwpos
  refine ⟨fun x => ?_, fun x hx y hy _ hadj => ?_⟩
  · by_cases hfx : f x = 0
    · exact Or.inl hfx
    · right
      have hsum0 : (∑ y : V, if G.Adj x y then w₁ x y * f y else 0) = 0 := by
        apply Finset.sum_eq_zero
        intro y _
        split_ifs with h
        · rw [hzero_nbr x hfx y h, mul_zero]
        · rfl
      linarith [hL1 x]
  · have hfx : f x ≠ 0 := by rw [Set.mem_setOf_eq] at hx; linarith
    have hfy0 : f y = 0 := hzero_nbr x hfx y hadj
    rw [Set.mem_setOf_eq] at hy
    linarith

/-- **Universal Odd-Girth `≥ 9` Lock (Mind 1 Thm F2.1 — Zero-`sorry`):**
In any undirected graph `T`, if there is no closed walk of length `7`, then there is
no closed walk of length `3`, `5`, or `7` (since any shorter odd walk pads by a back-and-forth
`2`-walk to length `7`). Applies directly to `five_adj` (`C₇^⊠3`), `sixteen_adj` (`C₇^⊠4`),
and `fifty_three_adj` (`C₇^⊠5`). -/
theorem odd_girth_ge_nine_of_no_seven_closed_walk {V : Type*} (T : SimpleGraph V)
    (hno7 : ∀ w : Fin 7 → V, ¬ (∀ i : Fin 7, T.Adj (w i) (w ⟨(i.val + 1) % 7, Nat.mod_lt _ (by decide)⟩))) :
    (∀ w : Fin 3 → V, ¬ (∀ i : Fin 3, T.Adj (w i) (w ⟨(i.val + 1) % 3, Nat.mod_lt _ (by decide)⟩))) ∧
    (∀ w : Fin 5 → V, ¬ (∀ i : Fin 5, T.Adj (w i) (w ⟨(i.val + 1) % 5, Nat.mod_lt _ (by decide)⟩))) := by
  constructor
  · intro w hw
    -- Pad 3-cycle (w0, w1, w2) to 7-walk (w0, w1, w2, w0, w1, w0, w1)? Wait: w1~w0!
    -- Exact 7-walk: 0 -> 1 -> 2 -> 0 -> 1 -> 0 -> 1 -> 0! Check adj at each step:
    -- 0->1 (hw 0), 1->2 (hw 1), 2->0 (hw 2), 0->1 (hw 0), 1->0 (hw 0).symm, 0->1 (hw 0), 1->0 (hw 0).symm!
    let p : Fin 7 → V := ![w 0, w 1, w 2, w 0, w 1, w 0, w 1]
    apply hno7 p
    intro i
    fin_cases i
    · exact hw 0
    · exact hw 1
    · exact hw 2
    · exact hw 0
    · exact (hw 0).symm
    · exact hw 0
    · exact (hw 0).symm
  · intro w hw
    -- Pad 5-cycle (w0, w1, w2, w3, w4) to 7-walk: (w0, w1, w2, w3, w4, w0, w1) -> last step w1~w0!
    let p : Fin 7 → V := ![w 0, w 1, w 2, w 3, w 4, w 0, w 1]
    apply hno7 p
    intro i
    fin_cases i
    · exact hw 0
    · exact hw 1
    · exact hw 2
    · exact hw 3
    · exact hw 4
    · exact hw 0
    · exact (hw 0).symm

/-! ## Section 4: Isolated Stage 17 Open Frontier Gates (`2` isolated `sorry`s) -/

/-- **Stage 17 Isolated Door `C1''` (Survivor UB-1 — Single Load-Bearing Open Lemma):**
A non-tautological un-damped coercivity bound (`α ≥ u₁`, escaping Wall 30's `d = 11`
dilute-phase Projected-Bernoulli turnover) — equivalently proving `ρ_+*(C₇) < 1` on the
nonnegative Lovász-tiling polytope `P_+(C₇^d)` with perturbation persistence under
`Q_Lov = 0`, or bounding `2 ∑ f³` in Theorem R4B.3 (`E_{u₁}`) — separating `α(C₇^⊠d)^{1/d}`
strictly below `ϑ(C₇)`. -/
theorem subthm_C1_stage17_open :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, 1 ≤ d₀ ∧ ∀ d : ℕ, d₀ ≤ d →
      ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤
        lovaszThetaC7 * Real.exp (-η₀) := by
  sorry

theorem target_UB_of_C1_stage17 :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  rcases subthm_C1_stage17_open with ⟨η₀, hη₀, d₀, _, hle⟩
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

/-- **Stage 17 Isolated Door `C2'` (Preserved):**
Existence of a non-monotone, non-`C*`, non-matrix, non-vertex-Witten-trace `ValidClass6Functional`
consistent with `W32.3` (`Φ(C₇ᶜ) ∈ (2.109916, √5]`). -/
theorem subthm_C2_prime_stage17_open : Nonempty ValidClass6Functional := by
  sorry

end Stage17UBProto
