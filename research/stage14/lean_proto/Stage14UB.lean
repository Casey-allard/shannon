import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.FinitePowerUpper
import ShannonC7.Haemers
import ShannonC7.ComplementDuality
import ShannonC7.ConicSubmultCollapse
import ShannonC7.ConvexCornerAndQuad113Reduction
import Mathlib.Tactic.FinCases

/-!
# Stage 14 Top-Down Upper-Bound Skeleton (`Stage14UB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Implements the Alpöge–Claude
top-down reduction (`Target_UB <- Main_Lemma <- Sub-Theorems A, B, C`) for Stage 14 Chain 2:
1. **Pathway UB-1 (`Track 1B` High-Moment Idempotence Sifting):**
   Proves cleanly (zero `sorry`) that every independent set `I` of `C₇^⊠d` induces an indicator
   `σ = indVec I` whose `B_d`-box convolution `S = boxMap d σ` takes values in `{0, 1}` and
   satisfies all moment equations `∑ x, (S x)^k = 2^d * |I|`. Reduces `Θ(C₇) < ϑ(C₇)` to the
   single load-bearing open lemma `subthm_C_ub1_track1B`.
2. **Pathway UB-2 (`[GAP-UB2]` Non-Matrix Convex Corner):**
   Packages the certified `W32.3` complement-duality bottleneck (`ComplementDuality`) and conic
   collapse (`ConicSubmultCollapse`) as Sub-Theorem A, `C₅ = √5` as Sub-Theorem B, and reduces
   `Θ(C₇) < ϑ(C₇)` to the single load-bearing open lemma `subthm_C_gap_ub2_exists`.
-/

namespace Stage14Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Exact `B_d` Box Convolution & `{0,1}`-Idempotence (Zero `sorry`) -/

/-- Map a binary hypercube offset `q : Fin d → Fin 2` into `Fin d → ZMod 7`. -/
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

/-- The 1D+d-tensor box convolution `(B_d σ)(x) = ∑_{q ∈ {0,1}^d} σ(x - q)` on `(ZMod 7)^d`. -/
def boxMap (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) (x : Fin d → ZMod 7) : ℝ :=
  ∑ q : Fin d → Fin 2, σ (x - boxVec q)

/-- Indicator vector of a finite vertex subset `I ⊆ (Fin d → ZMod 7)`. -/
def indVec {d : ℕ} (I : Finset (Fin d → ZMod 7)) (x : Fin d → ZMod 7) : ℝ :=
  if x ∈ I then 1 else 0

lemma indVec_nonneg {d : ℕ} (I : Finset (Fin d → ZMod 7)) (x : Fin d → ZMod 7) :
    0 ≤ indVec I x := by
  unfold indVec
  split_ifs <;> norm_num

lemma indVec_sum {d : ℕ} (I : Finset (Fin d → ZMod 7)) :
    ∑ x : Fin d → ZMod 7, indVec I x = (I.card : ℝ) := by
  simp [indVec]

lemma indVec_sq_sum {d : ℕ} (I : Finset (Fin d → ZMod 7)) :
    ∑ x : Fin d → ZMod 7, (indVec I x) ^ 2 = (I.card : ℝ) := by
  have hsq : ∀ x, (indVec I x) ^ 2 = indVec I x := fun x => by
    unfold indVec; split_ifs <;> norm_num
  simp_rw [hsq]
  exact indVec_sum I

private lemma boxVec_diff_close (a b : Fin 2) :
    ((a.val : ZMod 7) - (b.val : ZMod 7)) = 0 ∨
      C7.Adj ((b.val : ZMod 7)) ((a.val : ZMod 7)) := by
  fin_cases a <;> fin_cases b <;> decide

/-- At most one offset `q ∈ {0,1}^d` can hit an independent set `I` from `x`. -/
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
      have heq_val : ((q₁ i).val : ZMod 7) = ((q₂ i).val : ZMod 7) := sub_eq_zero.mp h0
      rw [heq_val]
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

/-- Exact `{0, 1}`-idempotence of `S = B_d (1_I)` for any independent set `I` of `C₇^⊠d`. -/
theorem boxMap_indVec_zero_or_one {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    (x : Fin d → ZMod 7) :
    boxMap d (indVec I) x = 0 ∨ boxMap d (indVec I) x = 1 := by
  classical
  by_cases hex : ∃ q₀ : Fin d → Fin 2, x - boxVec q₀ ∈ I
  · right
    rcases hex with ⟨q₀, hq₀⟩
    unfold boxMap
    rw [Finset.sum_eq_single q₀]
    · simp [indVec, hq₀]
    · intro q _ hq_ne
      by_cases hmem : x - boxVec q ∈ I
      · exfalso
        exact hq_ne (box_unique_hit_of_indep hI x hmem hq₀)
      · simp [indVec, hmem]
    · intro hnot
      exact absurd (Finset.mem_univ q₀) hnot
  · left
    push Not at hex
    unfold boxMap
    refine Finset.sum_eq_zero fun q _ => ?_
    simp [indVec, hex q]

/-- Exact total mass `∑ x, (B_d σ)(x) = 2^d * ∑ x, σ x` for arbitrary `σ`. -/
theorem boxMap_sum (d : ℕ) (σ : (Fin d → ZMod 7) → ℝ) :
    ∑ x : Fin d → ZMod 7, boxMap d σ x = (2 : ℝ) ^ d * ∑ x : Fin d → ZMod 7, σ x := by
  unfold boxMap
  rw [Finset.sum_comm]
  have hshift : ∀ q : Fin d → Fin 2,
      ∑ x : Fin d → ZMod 7, σ (x - boxVec q) = ∑ y : Fin d → ZMod 7, σ y := by
    intro q
    exact Fintype.sum_equiv (Equiv.subRight (boxVec q)) _ _ fun _ => rfl
  simp_rw [hshift]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_fin,
    Fintype.card_fin, nsmul_eq_mul, Nat.cast_pow, Nat.cast_ofNat]

/-- All positive moments of `S = B_d(1_I)` equal `2^d * |I|` (covering `‖S‖_{2m}^{2m} = 2^d M`). -/
theorem boxMap_indVec_moment_eq {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)))
    {k : ℕ} (hk : 1 ≤ k) :
    ∑ x : Fin d → ZMod 7, (boxMap d (indVec I) x) ^ k = (2 : ℝ) ^ d * (I.card : ℝ) := by
  have hpow : ∀ x : Fin d → ZMod 7, (boxMap d (indVec I) x) ^ k = boxMap d (indVec I) x := by
    intro x
    rcases boxMap_indVec_zero_or_one hI x with h0 | h1
    · rw [h0, zero_pow (by omega)]
    · rw [h1, one_pow]
  simp_rw [hpow]
  rw [boxMap_sum, indVec_sum]

/-! ## Section 2: Track 1B Moment System & Top-Down Reduction (Zero `sorry` in wiring) -/

/-- Exact `Track 1B` feasibility predicate for `(d, M, σ)` on `(ZMod 7)^d`:
nonnegativity (`σ ≥ 0`), total mass `M`, `L₂` mass `M`, all positive box moments `2^d * M`,
and Lovász ceiling `M ≤ ϑ(C₇)^d`. -/
structure IsTrack1BSystem (d : ℕ) (M : ℝ) (σ : (Fin d → ZMod 7) → ℝ) : Prop where
  nonneg : ∀ x, 0 ≤ σ x
  sum_eq : ∑ x, σ x = M
  sq_eq : ∑ x, (σ x) ^ 2 = M
  moment_eq : ∀ k : ℕ, 1 ≤ k → ∑ x, (boxMap d σ x) ^ k = (2 : ℝ) ^ d * M
  lovasz_le : M ≤ lovaszThetaC7 ^ d

/-- Every independent set `I` of `C₇^⊠d` produces a `Track 1B` system at `M = |I|`. -/
theorem indVec_isTrack1BSystem {d : ℕ} {I : Finset (Fin d → ZMod 7)}
    (hI : (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7))) :
    IsTrack1BSystem d (I.card : ℝ) (indVec I) where
  nonneg := indVec_nonneg I
  sum_eq := indVec_sum I
  sq_eq := indVec_sq_sum I
  moment_eq := fun _ hk => boxMap_indVec_moment_eq hI hk
  lovasz_le := by
    have hcard : (I.card : ℝ) ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) := by
      have h1 : I.card ≤ (strongPowPi C7 d).indepNum := hI.card_le_indepNum
      rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
      exact_mod_cast h1
    exact hcard.trans (alpha_c7_pow_le_lovasz_pow d)

/-! ## Section 3: Sub-Theorems A & B (Certified Seals & `C₅` Calibration — Zero `sorry`) -/

/-- **Sub-Theorem A (Certified Barriers & `W32.3` Lock):**
No `⊗`-closed copositive matrix cone (`TensorClosedCopositiveFamily`) or Haemers minrank
(`minrk_F(C₇) ≥ 4 > ϑ(C₇)`) can beat `ϑ(C₇)`, and any submultiplicative functional beating
`ϑ(C₇)` must strictly exceed `ϑ(C₇ᶜ)` on `C₇ᶜ` (`W32.3`). -/
theorem subthm_A_ub_seals :
    (∀ (F : TensorClosedCopositiveFamily) (M : Matrix (Fin 7) (Fin 7) ℝ) (t : ℝ),
      (∀ i : Fin 7, M i i ≤ t) →
      (∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0) →
      F.mem 7 (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) →
      lovaszThetaC7 ≤ t) ∧
    (∀ (F : SubmultGraphFunctional),
      F.val (SimpleGraph.cycleGraph 7) < lovaszThetaC7 →
      lovaszThetaC7Compl < F.val (SimpleGraph.cycleGraph 7)ᶜ) :=
  ⟨conic_family_collapse_c7_ge_lovasz, complement_duality_bottleneck⟩

/-- **Sub-Theorem B (Toy Calibration on `C₅`):**
Any candidate upper bound must calibrate tightly to `√5` on `C₅`. -/
theorem subthm_B_c5_calibration :
    shannonCapacity (SimpleGraph.cycleGraph 5) = Real.sqrt 5 :=
  c5_shannonCapacity_eq_sqrt_five

/-! ## Section 4: Sub-Theorem C (Single Load-Bearing `sorry`) & Target Reductions -/

/-- **Sub-Theorem C1 (`Track 1B` Single Open `sorry`):**
Explicit non-quadratic Galois phase-locking inequality showing that every `Track 1B` system
at sufficiently large `d ≥ d₀` suffers an exponential rate gap `η₀ > 0` below `ϑ(C₇)`
(closing `Bernoulli`, `n_3 ≤ 2`, `{0, ±2}^d`, and `n_3 ≈ 0.10 d` phase cancellation on `C₇`). -/
theorem subthm_C_ub1_track1B :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, ∀ d : ℕ, d₀ ≤ d →
      ∀ (M : ℝ) (σ : (Fin d → ZMod 7) → ℝ),
        IsTrack1BSystem d M σ → M ≤ (lovaszThetaC7 * Real.exp (-η₀)) ^ d := by
  sorry

/-- **Main Lemma `M_UB1` (Zero `sorry`):**
`subthm_C_ub1_track1B` implies `α(C₇^⊠d)^(1/d) ≤ ϑ(C₇) e^{-η₀}` for all `d ≥ max d₀ 1`. -/
theorem main_lemma_M_UB1_of_subthm_C :
    ∃ η₀ : ℝ, 0 < η₀ ∧ ∃ d₀ : ℕ, 1 ≤ d₀ ∧
      ∀ d : ℕ, d₀ ≤ d →
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤
          lovaszThetaC7 * Real.exp (-η₀) := by
  rcases subthm_C_ub1_track1B with ⟨η₀, hη₀, d₀, hbound⟩
  refine ⟨η₀, hη₀, max d₀ 1, le_max_right _ _, fun d hd => ?_⟩
  have hd_pos : 0 < d := lt_of_lt_of_le Nat.zero_lt_one (le_trans (le_max_right _ _) hd)
  obtain ⟨I, hI_indep, hI_card⟩ := (strongPowPi C7 d).exists_isNIndepSet_indepNum
  have hsys := indVec_isTrack1BSystem hI_indep
  have hM := hbound d (le_trans (le_max_left _ _) hd) (I.card : ℝ) (indVec I) hsys
  have hcard_eq : (I.card : ℝ) = ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) := by
    rw [hI_card, cycleGraph7_strongPowPi_indepNum_eq d, ← strongPow_indepNum_eq_pi]
  rw [hcard_eq] at hM
  have hbase_pos : 0 ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    mul_nonneg (by linarith [lovaszThetaC7_gt_three]) (Real.exp_pos _).le
  rw [one_div,
    Real.rpow_inv_le_iff_of_pos (Nat.cast_nonneg _) hbase_pos (Nat.cast_pos.mpr hd_pos),
    Real.rpow_natCast]
  exact hM

/-- **Target `T_UB1` (Zero `sorry` modulo `subthm_C_ub1_track1B`):**
`Θ(C₇) < ϑ(C₇)` via Fekete limit convergence (`shannonCapacity_tendsto`). -/
theorem target_UB_of_track1B :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  rcases main_lemma_M_UB1_of_subthm_C with ⟨η₀, hη₀, d₀, _, hle⟩
  have htend := shannonCapacity_tendsto (SimpleGraph.cycleGraph 7)
  have hlim : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 * Real.exp (-η₀) :=
    le_of_tendsto htend (Filter.eventually_atTop.mpr ⟨d₀, hle⟩)
  have hexp : Real.exp (-η₀) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hth_pos : 0 < lovaszThetaC7 := by linarith [lovaszThetaC7_gt_three]
  have hstrict : lovaszThetaC7 * Real.exp (-η₀) < lovaszThetaC7 := by
    simpa [mul_one] using mul_lt_mul_of_pos_left hexp hth_pos
  exact lt_of_le_of_lt hlim hstrict

/-- **Sub-Theorem C2 (`[GAP-UB2]` Single Open `sorry`):**
A sound, isomorphism-invariant, submultiplicative classical functional calibrated to `√5` on `C₅`
and strictly below `ϑ(C₇)` on `C₇` (escaping all 5 sealed classical `[GAP-UB2]` classes:
matrix/conic, field/tensor-rank, Sibson–Rényi/polymatroidal `Thm U1`, signed clique LP `Thm U2`,
and non-Hilbert/interpolation corners). -/
structure ValidUB2Functional extends SubmultGraphFunctional where
  iso_invariant : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W}, (G ≃g H) → val G = val H
  c5_eq_sqrt5 : val (SimpleGraph.cycleGraph 5) = Real.sqrt 5
  beats_c7 : val (SimpleGraph.cycleGraph 7) < lovaszThetaC7

theorem subthm_C_gap_ub2_exists : Nonempty ValidUB2Functional := by
  sorry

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

private theorem validUB2_pow_le {V : Type} [Fintype V] (F : ValidUB2Functional)
    (G : SimpleGraph V) :
    ∀ d : ℕ, 1 ≤ d → F.val (strongPow G d) ≤ (F.val G) ^ d
  | 0, hd => absurd hd (by decide)
  | 1, _ => by
    rw [F.iso_invariant (strongPow1Iso G), pow_one]
  | d + 2, _ => by
    have ih := validUB2_pow_le F G (d + 1) (by omega)
    have hnn_G : 0 ≤ F.val G := (Nat.cast_nonneg _).trans (F.ge_indepNum G)
    have hiso : F.val (strongPow G (d + 2)) =
        F.val (strongPow G (d + 1) ⊠ G) := by
      apply F.iso_invariant
      exact (strongPowAddEquiv G (d + 1) 1).trans (strongProdCongr (.refl) (strongPow1Iso G))
    rw [hiso, pow_succ]
    exact (F.submult (strongPow G (d + 1)) G).trans
      (mul_le_mul_of_nonneg_right ih hnn_G)

/-- **`W32.3` Complement-Duality Lock on any `ValidUB2Functional` (Zero `sorry`).** -/
theorem gap_ub2_forces_W32_3 (F : ValidUB2Functional) :
    lovaszThetaC7Compl < F.val (SimpleGraph.cycleGraph 7)ᶜ :=
  complement_duality_bottleneck F.toSubmultGraphFunctional F.beats_c7

/-- **Target `T_UB2` (Zero `sorry` modulo `subthm_C_gap_ub2_exists`).** -/
theorem target_UB_of_gap_ub2 (F : ValidUB2Functional) :
    shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7 := by
  have hnn : 0 ≤ F.val (SimpleGraph.cycleGraph 7) :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum _)
  have hcap : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ F.val (SimpleGraph.cycleGraph 7) :=
    shannonCapacity_le (SimpleGraph.cycleGraph 7) hnn fun d hd =>
      (F.ge_indepNum _).trans (validUB2_pow_le F (SimpleGraph.cycleGraph 7) d hd)
  exact lt_of_le_of_lt hcap F.beats_c7

/-! ## Section 5: Formalized `[GAP-UB2]` Impossibility Reduction Lemmas (Zero `sorry`) -/

/-- **Class 1a (`W32.3` Global Dominance Obstruction):**
No `ValidUB2Functional` can be bounded above by `lovaszTheta` across finite nonempty graphs. -/
theorem gap_ub2_not_le_lovasz (F : ValidUB2Functional) :
    ¬ (∀ {V : Type} [Fintype V] [Nonempty V] (G : SimpleGraph V),
        F.val G ≤ lovaszTheta G) := by
  intro hle
  have hge := no_functional_le_lovasz_beats_c7 F.toSubmultGraphFunctional hle
  exact not_lt_of_ge hge F.beats_c7

/-- **Class 1b (`⊗`-Closed Copositive Conic Obstruction):**
No `ValidUB2Functional` value on `C₇` can be realized by a `TensorClosedCopositiveFamily`. -/
theorem gap_ub2_not_conic_copositive (F : ValidUB2Functional)
    (K : TensorClosedCopositiveFamily) (M : Matrix (Fin 7) (Fin 7) ℝ)
    (hM_diag : ∀ i : Fin 7, M i i ≤ F.val (SimpleGraph.cycleGraph 7))
    (hM_nonadj : ∀ i j : Fin 7, i ≠ j → ¬ (SimpleGraph.cycleGraph 7).Adj i j → M i j = 0) :
    ¬ K.mem 7 (M - Matrix.of (fun _ _ : Fin 7 => (1 : ℝ))) := by
  intro hmem
  have hge := conic_family_collapse_c7_ge_lovasz K M (F.val (SimpleGraph.cycleGraph 7))
    hM_diag hM_nonadj hmem
  exact not_lt_of_ge hge F.beats_c7

/-- **Class 2 (`Haemers Minrank` Obstruction):**
Every `ValidUB2Functional` beats `(M.rank : ℝ)` for every fitting matrix `M` of `C₇` over any field. -/
theorem gap_ub2_strictly_below_minrank (F : ValidUB2Functional)
    {K : Type*} [Field K] (M : Matrix (Fin 7) (Fin 7) K)
    (hM : IsFittingMatrix (SimpleGraph.cycleGraph 7) M) :
    F.val (SimpleGraph.cycleGraph 7) < (M.rank : ℝ) := by
  have h4 : (4 : ℕ) ≤ M.rank := haemers_minrank_c7_ge_four M hM
  have h4r : (4 : ℝ) ≤ (M.rank : ℝ) := by exact_mod_cast h4
  have hlt : lovaszThetaC7 < 4 := by
    have hr := lovaszThetaC7_lt_rational
    linarith
  exact lt_of_lt_of_le (lt_trans F.beats_c7 hlt) h4r

/-- **Class 4a (`√5` Irrationality Filter):**
No rational-valued functional on `C₅` can satisfy `ValidUB2Functional.c5_eq_sqrt5`. -/
theorem gap_ub2_c5_irrational (F : ValidUB2Functional) (q : ℚ) :
    F.val (SimpleGraph.cycleGraph 5) ≠ (q : ℝ) := by
  rw [F.c5_eq_sqrt5]
  intro hq
  have hsq : ((q : ℝ)) ^ 2 = 5 := by
    rw [← hq, Real.sq_sqrt (by norm_num)]
  have hq_sq : q ^ 2 = 5 := by exact_mod_cast hsq
  have hnum_den : (q.num) ^ 2 = 5 * (q.den : ℤ) ^ 2 := by
    have hden_ne : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
    have h1 : (q.num : ℚ) = q * (q.den : ℚ) := (div_eq_iff hden_ne).mp q.num_div_den
    have h2 : (q.num : ℚ) ^ 2 = 5 * (q.den : ℚ) ^ 2 := by
      calc (q.num : ℚ) ^ 2
          = (q * (q.den : ℚ)) ^ 2 := by rw [h1]
        _ = q ^ 2 * (q.den : ℚ) ^ 2 := by ring
        _ = 5 * (q.den : ℚ) ^ 2 := by rw [hq_sq]
    exact_mod_cast h2
  have hmod5 : ((q.num : ZMod 5)) ^ 2 = 0 := by
    have h := congrArg (Int.cast : ℤ → ZMod 5) hnum_den
    push_cast at h
    rw [show (5 : ZMod 5) = 0 from rfl, zero_mul] at h
    exact h
  have hz5 : ∀ x : ZMod 5, x ^ 2 = 0 → x = 0 := by decide
  have hq5 : (q.num : ZMod 5) = 0 := hz5 _ hmod5
  have h5_num : 5 ∣ q.num.natAbs :=
    Int.ofNat_dvd_left.mp ((ZMod.intCast_zmod_eq_zero_iff_dvd q.num 5).mp hq5)
  rcases h5_num with ⟨k, hk⟩
  have hden5 : (5 : ℤ) ∣ (q.den : ℤ) ^ 2 := by
    have hnum_eq : q.num ^ 2 = 25 * (k : ℤ) ^ 2 := by
      have habs : (q.num.natAbs : ℤ) ^ 2 = q.num ^ 2 := Int.natAbs_sq q.num
      rw [← habs, hk]
      push_cast
      ring
    have : 5 * (q.den : ℤ) ^ 2 = 25 * (k : ℤ) ^ 2 := hnum_den.symm.trans hnum_eq
    exact ⟨(k : ℤ) ^ 2, by omega⟩
  have hmod_den : ((q.den : ZMod 5)) ^ 2 = 0 := by
    rcases hden5 with ⟨t, ht⟩
    have h := congrArg (Int.cast : ℤ → ZMod 5) ht
    push_cast at h
    rw [show (5 : ZMod 5) = 0 from rfl, zero_mul] at h
    exact h
  have h5_den : 5 ∣ q.den := (ZMod.natCast_eq_zero_iff q.den 5).mp (hz5 _ hmod_den)
  have hgcd : 5 ∣ Nat.gcd q.num.natAbs q.den := Nat.dvd_gcd ⟨k, hk⟩ h5_den
  rw [q.reduced] at hgcd
  omega

/-- **Class 4b (`ub-corner` Exact `C₅^⊠2` Odd-Cycle Subtraction Counterexample):**
Calibrating `χ̄_f(C₅) - c = √5` forces `χ̄_f(C₅^⊠2) - 5 c < 5 = α(C₅^⊠2)`. -/
theorem gap_ub2_odd_cycle_credit_unsound :
    let c : ℝ := (5 : ℝ) / 2 - Real.sqrt 5
    0 < c ∧ ((5 : ℝ) / 2) ^ 2 - 5 * c < 5 := by
  dsimp only
  have hs : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hlt : Real.sqrt 5 < (5 : ℝ) / 2 := by nlinarith [Real.sqrt_nonneg 5]
  refine ⟨by linarith, ?_⟩
  nlinarith [Real.sqrt_nonneg 5]

end Stage14Proto
