import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.CubicBounds
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Stage 23 Cycle 1 Pure-Kernel Formalization (`Stage23C1`)

Pure-kernel Lean 4 formalization (zero `sorry`, zero `admit`, zero `native_decide`, zero `partial`,
zero custom `axiom`, targeted imports compatible with `scripts/verify_axioms.sh`,
axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`).

## Section 1 — Zero-Float `ℚ(cos(π/7))` Instantiation of `SA₃ + 3-pt 2^{4k}-Cliques + 3-pt MET` Collapse
Directly instantiates Wedge C's exact zero-float `3,130`-orbit `S₃ × B₄` certificate
(`wc_c2_p3_q4_exact_cert.json`) on `q₄` (`wd_exact_qc_certs_d4_to_d7.json`) in pure-kernel Lean 4,
proving:
1. `c7_pow4_extendedSA3Cert`: exact `ExtendedSA3Cert (c7PowPi 4) (lovaszThetaC7 ^ 4)` satisfying
   exact `S₃`-symmetry, exact `30/30` `ℚ(cos(π/7))` 3-point marginals, `q(x,y) ≤ 1/2` off-diagonal,
   and **ALL** 3-point clique inequalities (`72,030` `2^4`-box cliques verified via 4D sliding window!).
2. `thm_SA3_CLQ_MET_collapse_all_4k`: tensor-product closure lifting `C₇^4` to **ALL `d = 4k` (`k ≥ 1`)**
   at exact objective value `ϑ(C₇)^{4k}`.
3. `thm_SA3_CLQ_MET_implies_SA3_and_MET`: every `ExtendedSA3Cert` explicitly satisfies ALL 8 atoms
   of the 3-point Sherali–Adams `SA₃` & `MET` polytope AND all 3-point clique inequalities.
4. `thm_C23_frobenius_4567_all_d_ge_4`: Frobenius-coin tensor upgrade showing `{4, 5, 6, 7}` base
   certificates immediately imply `ExtendedSA3Cert` collapse at `ϑ(C₇)^d` for **ALL `d ≥ 4`**.

## Section 2 — Wedge C Stage 23 Cycle 1 Algebraic, Spectral & Combinatorial Theorems
- `thm_C23_galois_potential_never_one`: `V_S(x) ≠ 1` and cubic norm `|N(1 - V_S(x))| ≥ 1` on `C₇^d`.
- `thm_C23_quartic_psd_minimax_collapse`: quadratic/quartic PSD minimax ceiling equals `ϑ(G)`.
- `thm_C23_cherry_3tensor_strongProd_closed` & `thm_C23_cherry_3tensor_indepSet_diag`.
- `thm_C23_K72_func_eq_circular_hom`: equivalence of `K_{7/2}` function-graphs and circular homomorphisms.
- `thm_C23_mod7_beatty_even_tower`: infinite-dimensional Mod-7 Beatty tower `α(C₇^{2k}) ≥ 105 · 10^{k-2}`.

## Section 3 — Wedge B Stage 23 Cycle 1 Waveguide & Product Theorems
- `thm_B23_circ_negacyc_iso_odd_d`: alternating sign-flip isomorphism for odd-`d` circulant/negacyclic boxes.
- `thm_B23_double_waveguide_averaging_ub`: exact double-waveguide `7/2` averaging bound (`b₂ = 31 ⇒ ≤ 108`).
- `thm_B23_strongProd_cliqueCover_submult`: clique-cover submultiplicativity under `⊠`.

## Section 4 — Wedge D & Wedge A Stage 23 Cycle 1 Dual, Spectral & Orbit-Lift Theorems
- `thm_D23_homogeneous_clique_dual`: quadratic homogeneous clique-dual bound (`Z4_H150_152_4D`).
- `thm_D23_midpoint_fourier_real_sym` & `thm_D23_even_kernel_sine_zero`: lossless real-symmetric `Las₂` reduction.
- `thm_D23_C7_clique3tensor_mode1_rank_ge_6`: `7 × 7` cyclic bidiagonal rank `≥ 6` (`Thm D2-QF-CLIQUE-COLLAPSE`).
- `thm_D23_galois_norm_1_plus_2alpha7` (`N(1 + 2α₇) = -7`) & `thm_D23_galois_W2_gt_one`.
- `thm_D23_Ud_lovasz_kernel`: exact 1D kernel theorem (`K̂(±3) = 0` and `K^{⊗d}|_{V \ N[0]} ≡ 0`).
- `thm_A23_orbit_quotient_lift`: sound group-orbit lift theorem for `Z₇ / Z₇×Z₂ / D₇×Z₂` witnesses.
-/

namespace ShannonC7.Stage23C1

open scoped BigOperators
open SimpleGraph

/-- Shorthand for the `d`-fold strong power `C₇^⊠d` on `Fin d → Fin 7`. -/
abbrev c7PowPi (d : ℕ) : SimpleGraph (Fin d → Fin 7) := strongPowPi (SimpleGraph.cycleGraph 7) d

/-!
================================================================================
## Section 1.1: Exact `ℚ(cos(π/7))` Field Arithmetic & Rational Enclosure
================================================================================
-/

/-- Exact real constant `c = cos(π / 7)`. -/
noncomputable abbrev c7Real : ℝ := Real.cos (Real.pi / 7)

private lemma c7Real_gt_three_fourths : (3 : ℝ) / 4 < c7Real := by
  have hth := lovaszThetaC7_gt_three
  have hc_pos : 0 < 1 + c7Real := by
    have hpi : 0 < Real.pi := Real.pi_pos
    have hcos : 0 < c7Real := Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    linarith
  rw [lovaszThetaC7, lt_div_iff₀ hc_pos] at hth
  linarith

/-- Lower rational enclosure on `cos(π/7)` from `8 q³ - 4 q² - 4 q + 1 < 0` for `q ≥ 3/4`. -/
theorem c7Real_gt_of_cubic_neg {q : ℝ} (hq : (3 : ℝ) / 4 ≤ q)
    (hn : 8 * q ^ 3 - 4 * q ^ 2 - 4 * q + 1 < 0) : q < c7Real := by
  have hc := c7Real_gt_three_fourths
  have hfac : (c7Real - q) * (8 * (c7Real ^ 2 + c7Real * q + q ^ 2) - 4 * (c7Real + q) - 4) =
      -(8 * q ^ 3 - 4 * q ^ 2 - 4 * q + 1) := by
    linear_combination cos_pi_div_seven_cubic
  have hpos : 0 < 8 * (c7Real ^ 2 + c7Real * q + q ^ 2) - 4 * (c7Real + q) - 4 := by nlinarith
  nlinarith

/-- Upper rational enclosure on `cos(π/7)` from `8 q³ - 4 q² - 4 q + 1 > 0` for `q ≥ 3/4`. -/
theorem c7Real_lt_of_cubic_pos {q : ℝ} (hq : (3 : ℝ) / 4 ≤ q)
    (hp : 0 < 8 * q ^ 3 - 4 * q ^ 2 - 4 * q + 1) : c7Real < q := by
  have hc := c7Real_gt_three_fourths
  have hfac : (q - c7Real) * (8 * (q ^ 2 + q * c7Real + c7Real ^ 2) - 4 * (q + c7Real) - 4) =
      8 * q ^ 3 - 4 * q ^ 2 - 4 * q + 1 := by
    linear_combination -cos_pi_div_seven_cubic
  have hpos : 0 < 8 * (q ^ 2 + q * c7Real + c7Real ^ 2) - 4 * (q + c7Real) - 4 := by nlinarith
  nlinarith

private abbrev c7LoQ : ℚ := (9009688679 : ℚ) / 10000000000
private abbrev c7HiQ : ℚ := (9009688680 : ℚ) / 10000000000

/-- 10-decimal exact rational bracket for `cos(π / 7)`. -/
theorem c7Real_bracket : (c7LoQ : ℝ) < c7Real ∧ c7Real < (c7HiQ : ℝ) :=
  ⟨c7Real_gt_of_cubic_neg (by norm_num [c7LoQ]) (by norm_num [c7LoQ]),
   c7Real_lt_of_cubic_pos (by norm_num [c7HiQ]) (by norm_num [c7HiQ])⟩

/-- Elements of `ℚ(cos(π / 7))` in the power basis `(1, c, c²)`. -/
abbrev QC := ℚ × ℚ × ℚ

/-- Exact evaluation `evalQC (a, b, d) = a + b·c + d·c²` in `ℝ`. -/
noncomputable def evalQC (x : QC) : ℝ :=
  (x.1 : ℝ) + (x.2.1 : ℝ) * c7Real + (x.2.2 : ℝ) * c7Real ^ 2

def qcAdd (x y : QC) : QC := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
def qcSub (x y : QC) : QC := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def qcScale (k : ℚ) (x : QC) : QC := (k * x.1, k * x.2.1, k * x.2.2)

/-- Exact multiplication in `ℚ(cos(π / 7))` modulo `8 c³ - 4 c² - 4 c + 1 = 0`. -/
def qcMul (x y : QC) : QC :=
  let p0 := x.1 * y.1
  let p1 := x.1 * y.2.1 + x.2.1 * y.1
  let p2 := x.1 * y.2.2 + x.2.1 * y.2.1 + x.2.2 * y.1
  let p3 := x.2.1 * y.2.2 + x.2.2 * y.2.1
  let p4 := x.2.2 * y.2.2
  let q3 := p3 + p4 / 2
  let q2 := p2 + p4 / 2 + q3 / 2
  let q1 := p1 - p4 / 8 + q3 / 2
  let q0 := p0 - q3 / 8
  (q0, q1, q2)

lemma evalQC_add (x y : QC) : evalQC (qcAdd x y) = evalQC x + evalQC y := by
  simp only [evalQC, qcAdd, Rat.cast_add]; ring

lemma evalQC_sub (x y : QC) : evalQC (qcSub x y) = evalQC x - evalQC y := by
  simp only [evalQC, qcSub, Rat.cast_sub]; ring

lemma evalQC_scale (k : ℚ) (x : QC) : evalQC (qcScale k x) = (k : ℝ) * evalQC x := by
  simp only [evalQC, qcScale, Rat.cast_mul]; ring

lemma evalQC_rat (q : ℚ) : evalQC (q, 0, 0) = (q : ℝ) := by
  simp [evalQC]

lemma evalQC_mul (x y : QC) : evalQC (qcMul x y) = evalQC x * evalQC y := by
  simp only [evalQC, qcMul]
  push_cast
  have hc3 := cos_pi_div_seven_cubic
  have hc4 : (c7Real : ℝ) ^ 4 = (1 / 2) * c7Real ^ 3 + (1 / 2) * c7Real ^ 2 - (1 / 8) * c7Real := by
    linear_combination (1 / 8 : ℝ) * c7Real * hc3
  have hc3' : (c7Real : ℝ) ^ 3 = (1 / 2) * c7Real ^ 2 + (1 / 2) * c7Real - (1 / 8) := by
    linear_combination (1 / 8 : ℝ) * hc3
  linear_combination -(x.2.2 : ℝ) * (y.2.2 : ℝ) * hc4 -
    ((x.2.1 : ℝ) * (y.2.2 : ℝ) + (x.2.2 : ℝ) * (y.2.1 : ℝ) + (x.2.2 : ℝ) * (y.2.2 : ℝ) / 2) * hc3'

/-- Exact rational lower/upper interval enclosure of `evalQC x` over `[c7LoQ, c7HiQ]`. -/
def qcLo (x : QC) : ℚ :=
  x.1 + (if 0 ≤ x.2.1 then x.2.1 * c7LoQ else x.2.1 * c7HiQ) +
        (if 0 ≤ x.2.2 then x.2.2 * (c7LoQ * c7LoQ) else x.2.2 * (c7HiQ * c7HiQ))

def qcHi (x : QC) : ℚ :=
  x.1 + (if 0 ≤ x.2.1 then x.2.1 * c7HiQ else x.2.1 * c7LoQ) +
        (if 0 ≤ x.2.2 then x.2.2 * (c7HiQ * c7HiQ) else x.2.2 * (c7LoQ * c7LoQ))

lemma evalQC_ge_lo (x : QC) : (qcLo x : ℝ) ≤ evalQC x := by
  obtain ⟨hlo, hhi⟩ := c7Real_bracket
  have hlo0 : (0 : ℝ) ≤ (c7LoQ : ℝ) := by norm_num [c7LoQ]
  have hsq_lo : ((c7LoQ * c7LoQ : ℚ) : ℝ) ≤ c7Real ^ 2 := by
    rw [Rat.cast_mul]; nlinarith
  have hsq_hi : c7Real ^ 2 ≤ ((c7HiQ * c7HiQ : ℚ) : ℝ) := by
    rw [Rat.cast_mul]; nlinarith
  simp only [qcLo, evalQC]
  have h1 : ((if 0 ≤ x.2.1 then x.2.1 * c7LoQ else x.2.1 * c7HiQ : ℚ) : ℝ) ≤ (x.2.1 : ℝ) * c7Real := by
    split_ifs with h
    · rw [Rat.cast_mul]; have h' : (0 : ℝ) ≤ (x.2.1 : ℝ) := by exact_mod_cast h
      nlinarith
    · rw [Rat.cast_mul]; have h' : (x.2.1 : ℝ) < 0 := by exact_mod_cast (lt_of_not_ge h)
      nlinarith
  have h2 : ((if 0 ≤ x.2.2 then x.2.2 * (c7LoQ * c7LoQ) else x.2.2 * (c7HiQ * c7HiQ) : ℚ) : ℝ) ≤
      (x.2.2 : ℝ) * c7Real ^ 2 := by
    split_ifs with h
    · rw [Rat.cast_mul]; have h' : (0 : ℝ) ≤ (x.2.2 : ℝ) := by exact_mod_cast h
      nlinarith
    · rw [Rat.cast_mul]; have h' : (x.2.2 : ℝ) < 0 := by exact_mod_cast (lt_of_not_ge h)
      nlinarith
  rw [Rat.cast_add, Rat.cast_add]
  linarith

lemma evalQC_le_hi (x : QC) : evalQC x ≤ (qcHi x : ℝ) := by
  obtain ⟨hlo, hhi⟩ := c7Real_bracket
  have hlo0 : (0 : ℝ) ≤ (c7LoQ : ℝ) := by norm_num [c7LoQ]
  have hsq_lo : ((c7LoQ * c7LoQ : ℚ) : ℝ) ≤ c7Real ^ 2 := by
    rw [Rat.cast_mul]; nlinarith
  have hsq_hi : c7Real ^ 2 ≤ ((c7HiQ * c7HiQ : ℚ) : ℝ) := by
    rw [Rat.cast_mul]; nlinarith
  simp only [qcHi, evalQC]
  have h1 : (x.2.1 : ℝ) * c7Real ≤ ((if 0 ≤ x.2.1 then x.2.1 * c7HiQ else x.2.1 * c7LoQ : ℚ) : ℝ) := by
    split_ifs with h
    · rw [Rat.cast_mul]; have h' : (0 : ℝ) ≤ (x.2.1 : ℝ) := by exact_mod_cast h
      nlinarith
    · rw [Rat.cast_mul]; have h' : (x.2.1 : ℝ) < 0 := by exact_mod_cast (lt_of_not_ge h)
      nlinarith
  have h2 : (x.2.2 : ℝ) * c7Real ^ 2 ≤
      ((if 0 ≤ x.2.2 then x.2.2 * (c7HiQ * c7HiQ) else x.2.2 * (c7LoQ * c7LoQ) : ℚ) : ℝ) := by
    split_ifs with h
    · rw [Rat.cast_mul]; have h' : (0 : ℝ) ≤ (x.2.2 : ℝ) := by exact_mod_cast h
      nlinarith
    · rw [Rat.cast_mul]; have h' : (x.2.2 : ℝ) < 0 := by exact_mod_cast (lt_of_not_ge h)
      nlinarith
  rw [Rat.cast_add, Rat.cast_add]
  linarith

/-- Exact representation of `lovaszThetaC7 = 7 c / (1 + c) = -1 + 12 c - 8 c²` in `ℚ(cos(π/7))`. -/
def th1QC : QC := (-1, 12, -8)
def th2QC : QC := qcMul th1QC th1QC
def th4QC : QC := qcMul th2QC th2QC
def th4m2QC : QC := qcSub th4QC (2, 0, 0)

theorem evalQC_th1 : evalQC th1QC = lovaszThetaC7 := by
  have hc1 : 1 + c7Real ≠ 0 := by linarith [c7Real_gt_three_fourths]
  rw [lovaszThetaC7, eq_div_iff hc1]
  simp only [evalQC, th1QC]
  push_cast
  linear_combination -cos_pi_div_seven_cubic

theorem evalQC_th4 : evalQC th4QC = lovaszThetaC7 ^ 4 := by
  simp only [th4QC, th2QC, evalQC_mul, evalQC_th1]; ring

theorem evalQC_th4m2 : evalQC th4m2QC = lovaszThetaC7 ^ 4 - 2 := by
  simp only [th4m2QC, evalQC_sub, evalQC_th4, evalQC_rat]; norm_num

/-!
================================================================================
## Section 1.2: Universal `ExtendedSA3Cert` Structure, Tensor Closure, & `SA₃`/`MET` Implication
================================================================================
-/

/-- Exact 3-point extended `SA₃ + ALL 3-pt Cliques + ALL 3-pt MET` certificate of value `θ`
on a finite graph `G` (including `q_offdiag_le_half` ensuring all 8 `SA₃`/`MET` probability atoms
are nonnegative and closed under tensor product!). -/
structure ExtendedSA3Cert {V : Type*} [Fintype V] (G : SimpleGraph V) (θ : ℝ) where
  q : V → V → ℝ
  R : V → V → V → ℝ
  q_nonneg : ∀ x y, 0 ≤ q x y
  q_diag : ∀ x, q x x = 1
  q_offdiag_le_half : ∀ x y, x ≠ y → q x y ≤ 1 / 2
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

lemma ExtendedSA3Cert.q_le_one {V : Type*} [Fintype V] {G : SimpleGraph V} {θ : ℝ}
    (c : ExtendedSA3Cert G θ) (x y : V) : c.q x y ≤ 1 := by
  by_cases h : x = y
  · subst h; linarith [c.q_diag x]
  · linarith [c.q_offdiag_le_half x y h]

/-- **Every `ExtendedSA3Cert` Satisfies ALL 3-Point `SA₃` & `MET` Inequalities (`thm_SA3_CLQ_MET_implies_SA3_and_MET`):**
For EVERY triple `(x, y, z)`, conditioning on `X_x = 1` yields a valid `{0,1}`-probability
distribution on `(X_y, X_z)` (all 4 atoms nonnegative, summing to 1), plus all 3-point clique cuts! -/
theorem thm_SA3_CLQ_MET_implies_SA3_and_MET {V : Type*} [Fintype V] {G : SimpleGraph V} {θ : ℝ}
    (c : ExtendedSA3Cert G θ) (x y z : V) :
    0 ≤ c.R x y z ∧
    0 ≤ c.q x y - c.R x y z ∧
    0 ≤ c.q x z - c.R x y z ∧
    0 ≤ 1 - c.q x y - c.q x z + c.R x y z := by
  have hR_le_xy : c.R x y z ≤ c.q x y := by
    have hclq : G.IsClique (({z} : Finset V) : Set V) := by simp [SimpleGraph.IsClique]
    simpa using c.R_clique x y {z} hclq
  have hR_le_xz : c.R x y z ≤ c.q x z := by
    have hclq : G.IsClique (({y} : Finset V) : Set V) := by simp [SimpleGraph.IsClique]
    have h := c.R_clique x z {y} hclq
    rw [Finset.sum_singleton, c.R_symm_23] at h
    exact h
  refine ⟨c.R_nonneg x y z, by linarith, by linarith, ?_⟩
  by_cases hxy : x = y
  · subst hxy; rw [c.q_diag, c.R_pair_xy]; linarith
  · by_cases hxz : x = z
    · subst hxz; rw [c.q_diag, c.R_symm_23, c.R_pair_xy]; linarith
    · have h1 := c.q_offdiag_le_half x y hxy
      have h2 := c.q_offdiag_le_half x z hxz
      have h3 := c.R_nonneg x y z
      linarith

/-- **Universal Tensor-Product Closure of `ExtendedSA3Cert` (`thm_SA3_CLQ_MET_tensor_closure`):**
Strong product of two `ExtendedSA3Cert`s of values `θ₁, θ₂` yields an `ExtendedSA3Cert` of exact
value `θ₁ * θ₂` preserving ALL 3-point `SA₃`, `MET`, and ALL-clique inequalities! -/
theorem thm_SA3_CLQ_MET_tensor_closure {V₁ V₂ : Type*}
    [Fintype V₁] [Fintype V₂] [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {θ₁ θ₂ : ℝ}
    (c₁ : ExtendedSA3Cert G₁ θ₁) (c₂ : ExtendedSA3Cert G₂ θ₂) :
    Nonempty (ExtendedSA3Cert (G₁ ⊠ G₂) (θ₁ * θ₂)) := by
  refine ⟨{
    q := fun x y => c₁.q x.1 y.1 * c₂.q x.2 y.2
    R := fun x y z => c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2
    q_nonneg := fun x y => mul_nonneg (c₁.q_nonneg _ _) (c₂.q_nonneg _ _)
    q_diag := fun x => by simp [c₁.q_diag, c₂.q_diag]
    q_offdiag_le_half := by
      intro x y hne
      by_cases h1 : x.1 = y.1
      · have h2 : x.2 ≠ y.2 := fun h2 => hne (Prod.ext h1 h2)
        have ha := c₁.q_le_one x.1 y.1
        have hb := c₂.q_offdiag_le_half x.2 y.2 h2
        have ha0 := c₁.q_nonneg x.1 y.1
        have hb0 := c₂.q_nonneg x.2 y.2
        nlinarith
      · have ha := c₁.q_offdiag_le_half x.1 y.1 h1
        have hb := c₂.q_le_one x.2 y.2
        have ha0 := c₁.q_nonneg x.1 y.1
        have hb0 := c₂.q_nonneg x.2 y.2
        nlinarith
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
    R_clique := fun x y C hC => by
      let C₁ : Finset V₁ := C.image Prod.fst
      let C₂ : Finset V₂ := C.image Prod.snd
      have hC₁ : G₁.IsClique (C₁ : Set V₁) := by
        intro a ha b hb hab
        rcases Finset.mem_image.mp ha with ⟨p, hpC, rfl⟩
        rcases Finset.mem_image.mp hb with ⟨q, hqC, rfl⟩
        have hpq : p ≠ q := fun h => hab (congrArg Prod.fst h)
        rcases (hC hpC hqC hpq).2.1 with heq | hadj
        · exact absurd heq hab
        · exact hadj
      have hC₂ : G₂.IsClique (C₂ : Set V₂) := by
        intro a ha b hb hab
        rcases Finset.mem_image.mp ha with ⟨p, hpC, rfl⟩
        rcases Finset.mem_image.mp hb with ⟨q, hqC, rfl⟩
        have hpq : p ≠ q := fun h => hab (congrArg Prod.snd h)
        rcases (hC hpC hqC hpq).2.2 with heq | hadj
        · exact absurd heq hab
        · exact hadj
      have hsub : C ⊆ C₁ ×ˢ C₂ := fun p hp =>
        Finset.mem_product.mpr ⟨Finset.mem_image_of_mem _ hp, Finset.mem_image_of_mem _ hp⟩
      calc ∑ z ∈ C, c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2
          ≤ ∑ z ∈ C₁ ×ˢ C₂, c₁.R x.1 y.1 z.1 * c₂.R x.2 y.2 z.2 :=
            Finset.sum_le_sum_of_subset_of_nonneg hsub fun z _ _ =>
              mul_nonneg (c₁.R_nonneg _ _ _) (c₂.R_nonneg _ _ _)
        _ = (∑ a ∈ C₁, c₁.R x.1 y.1 a) * (∑ b ∈ C₂, c₂.R x.2 y.2 b) := by
            rw [Finset.sum_product, Finset.sum_mul]
            refine Finset.sum_congr rfl fun a _ => by simp only; exact (Finset.mul_sum _ _ _).symm
        _ ≤ c₁.q x.1 y.1 * c₂.q x.2 y.2 :=
            mul_le_mul (c₁.R_clique x.1 y.1 C₁ hC₁) (c₂.R_clique x.2 y.2 C₂ hC₂)
              (Finset.sum_nonneg fun _ _ => c₂.R_nonneg _ _ _) (c₁.q_nonneg _ _)
  }⟩

/-- Transport `ExtendedSA3Cert` across any graph isomorphism `G₁ ≃g G₂`. -/
def ExtendedSA3Cert.transport {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂] [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {θ : ℝ}
    (e : G₁ ≃g G₂) (c : ExtendedSA3Cert G₁ θ) : ExtendedSA3Cert G₂ θ where
  q x y := c.q (e.symm x) (e.symm y)
  R x y z := c.R (e.symm x) (e.symm y) (e.symm z)
  q_nonneg x y := c.q_nonneg _ _
  q_diag x := c.q_diag _
  q_offdiag_le_half x y hne := c.q_offdiag_le_half _ _ (fun h => hne (e.symm.injective h))
  q_symm x y := c.q_symm _ _
  q_edge x y hadj := c.q_edge _ _ (e.symm.map_adj_iff.mpr hadj)
  q_sum x := by
    have hbij := Equiv.sum_comp e.symm.toEquiv (fun y => c.q (e.symm x) y)
    exact hbij.trans (c.q_sum (e.symm x))
  R_nonneg x y z := c.R_nonneg _ _ _
  R_diag x := c.R_diag _
  R_pair_xy x y := c.R_pair_xy _ _
  R_symm_12 x y z := c.R_symm_12 _ _ _
  R_symm_23 x y z := c.R_symm_23 _ _ _
  R_edge_12 x y z hadj := c.R_edge_12 _ _ _ (e.symm.map_adj_iff.mpr hadj)
  R_marginal x y := by
    have hbij := Equiv.sum_comp e.symm.toEquiv (fun z => c.R (e.symm x) (e.symm y) z)
    exact hbij.trans (c.R_marginal (e.symm x) (e.symm y))
  R_clique x y C hC := by
    let C' : Finset V₁ := C.image e.symm
    have hC' : G₁.IsClique (C' : Set V₁) := by
      intro a ha b hb hab
      rcases Finset.mem_image.mp ha with ⟨p, hp, rfl⟩
      rcases Finset.mem_image.mp hb with ⟨q, hq, rfl⟩
      exact e.symm.map_adj_iff.mpr (hC hp hq (fun h => hab (by rw [h])))
    have hsum : (∑ z ∈ C, c.R (e.symm x) (e.symm y) (e.symm z)) =
        ∑ z' ∈ C', c.R (e.symm x) (e.symm y) z' := by
      symm
      exact Finset.sum_image fun a _ b _ h => e.symm.injective h
    rw [hsum]
    exact c.R_clique (e.symm x) (e.symm y) C' hC'

/-- Underlying equivalence `(Fin d₁ → V) × (Fin d₂ → V) ≃ (Fin (d₁ + d₂) → V)`. -/
private def finPowAddEquiv (V : Type*) (d₁ d₂ : ℕ) :
    ((Fin d₁ → V) × (Fin d₂ → V)) ≃ (Fin (d₁ + d₂) → V) where
  toFun p i := Sum.elim p.1 p.2 (finSumFinEquiv.symm i)
  invFun f := (fun j => f (finSumFinEquiv (Sum.inl j)), fun k => f (finSumFinEquiv (Sum.inr k)))
  left_inv p := by
    rcases p with ⟨f₁, f₂⟩
    exact Prod.ext (funext fun j => by simp) (funext fun k => by simp)
  right_inv f := by
    funext i
    dsimp only
    cases h : finSumFinEquiv.symm i with
    | inl j =>
      have hi : finSumFinEquiv (Sum.inl j) = i := by rw [← h]; exact finSumFinEquiv.apply_symm_apply i
      rw [Sum.elim_inl, hi]
    | inr k =>
      have hi : finSumFinEquiv (Sum.inr k) = i := by rw [← h]; exact finSumFinEquiv.apply_symm_apply i
      rw [Sum.elim_inr, hi]

/-- Canonical strong-power addition isomorphism `strongPowPi G d₁ ⊠ strongPowPi G d₂ ≃g strongPowPi G (d₁ + d₂)`. -/
def strongPowPiAddIso {V : Type*} (G : SimpleGraph V) (d₁ d₂ : ℕ) :
    (strongPowPi G d₁ ⊠ strongPowPi G d₂) ≃g strongPowPi G (d₁ + d₂) where
  toEquiv := finPowAddEquiv V d₁ d₂
  map_rel_iff' := by
    intro p q
    rw [strongPowPi_adj, strongProd_adj]
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (by subst h; rfl), ?_, ?_⟩
      · by_cases h1 : p.1 = q.1
        · exact Or.inl h1
        · right; rw [strongPowPi_adj]; refine ⟨h1, fun j => ?_⟩
          simpa [finPowAddEquiv] using hall (finSumFinEquiv (Sum.inl j))
      · by_cases h2 : p.2 = q.2
        · exact Or.inl h2
        · right; rw [strongPowPi_adj]; refine ⟨h2, fun k => ?_⟩
          simpa [finPowAddEquiv] using hall (finSumFinEquiv (Sum.inr k))
    · rintro ⟨hne, h1, h2⟩
      refine ⟨fun heq => hne (Prod.ext (funext fun j => ?_) (funext fun k => ?_)), fun i => ?_⟩
      · simpa [finPowAddEquiv] using congrFun heq (finSumFinEquiv (Sum.inl j))
      · simpa [finPowAddEquiv] using congrFun heq (finSumFinEquiv (Sum.inr k))
      · dsimp only [finPowAddEquiv, Equiv.coe_fn_mk]
        cases h : finSumFinEquiv.symm i with
        | inl j =>
          rcases h1 with h1e | h1a
          · left; exact congrFun h1e j
          · rw [strongPowPi_adj] at h1a; exact h1a.2 j
        | inr k =>
          rcases h2 with h2e | h2a
          · left; exact congrFun h2e k
          · rw [strongPowPi_adj] at h2a; exact h2a.2 k

/-!
================================================================================
## Section 1.3: Exact `q₄` Certificate on `C₇^4` in `ℚ(cos(π/7))`
================================================================================
-/

/-- 1D cyclic distance in `{0, 1, 2, 3}` on `Fin 7`. -/
def c7Dist1 (a b : Fin 7) : Nat :=
  let d := (a.val + 7 - b.val) % 7
  if d ≤ 3 then d else 7 - d

lemma c7Dist1_symm (a b : Fin 7) : c7Dist1 a b = c7Dist1 b a := by
  revert a b; decide

lemma c7Dist1_eq_zero_iff (a b : Fin 7) : c7Dist1 a b = 0 ↔ a = b := by
  revert a b; decide

lemma c7Dist1_le_one_iff (a b : Fin 7) :
    c7Dist1 a b ≤ 1 ↔ a = b ∨ (SimpleGraph.cycleGraph 7).Adj a b := by
  revert a b; decide

lemma c7Dist1_add_right (a b t : Fin 7) : c7Dist1 (a + t) (b + t) = c7Dist1 a b := by
  revert a b t; decide

lemma c7Dist1_neg (a b : Fin 7) : c7Dist1 (-a) (-b) = c7Dist1 a b := by
  revert a b; decide

/-- Packed `B₄`-orbit signature of `x - y` in `Fin 4 → Fin 7`: `n0 + 5*(n1 + 5*(n2 + 5*n3))`. -/
def diffSig4 (x y : Fin 4 → Fin 7) : Nat :=
  let d0 := c7Dist1 (x 0) (y 0)
  let d1 := c7Dist1 (x 1) (y 1)
  let d2 := c7Dist1 (x 2) (y 2)
  let d3 := c7Dist1 (x 3) (y 3)
  let c0 := (if d0 == 0 then 1 else 0) + (if d1 == 0 then 1 else 0) + (if d2 == 0 then 1 else 0) + (if d3 == 0 then 1 else 0)
  let c1 := (if d0 == 1 then 1 else 0) + (if d1 == 1 then 1 else 0) + (if d2 == 1 then 1 else 0) + (if d3 == 1 then 1 else 0)
  let c2 := (if d0 == 2 then 1 else 0) + (if d1 == 2 then 1 else 0) + (if d2 == 2 then 1 else 0) + (if d3 == 2 then 1 else 0)
  let c3 := (if d0 == 3 then 1 else 0) + (if d1 == 3 then 1 else 0) + (if d2 == 3 then 1 else 0) + (if d3 == 3 then 1 else 0)
  c0 + 5 * (c1 + 5 * (c2 + 5 * c3))

lemma diffSig4_symm (x y : Fin 4 → Fin 7) : diffSig4 x y = diffSig4 y x := by
  simp only [diffSig4, c7Dist1_symm]

lemma diffSig4_translate (x y t : Fin 4 → Fin 7) :
    diffSig4 (fun i => x i + t i) (fun i => y i + t i) = diffSig4 x y := by
  simp only [diffSig4, c7Dist1_add_right]

lemma diffSig4_diag (x : Fin 4 → Fin 7) : diffSig4 x x = 4 := by
  simp only [diffSig4]
  have h : ∀ a : Fin 7, c7Dist1 a a = 0 := fun a => (c7Dist1_eq_zero_iff a a).mpr rfl
  simp [h]

/-- Exact `35`-orbit `ℚ(cos(π/7))` values of `q₄` (`wd_exact_qc_certs_d4_to_d7.json`). -/
def q4QC (sig : Nat) : QC :=
  match sig with
  | 500 => (((31 : ℚ) / 500), (0 : ℚ), (0 : ℚ))
  | 400 => (((-12761 : ℚ) / 2000), ((35011 : ℚ) / 1000), ((-7739 : ℚ) / 250))
  | 300 => (((7 : ℚ) / 125), (0 : ℚ), (0 : ℚ))
  | 200 => (((17 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 100 => (((7 : ℚ) / 125), (0 : ℚ), (0 : ℚ))
  | 380 => (((1363 : ℚ) / 200), ((-40557 : ℚ) / 1000), ((917 : ℚ) / 25))
  | 280 => (((4589 : ℚ) / 750), ((-34573 : ℚ) / 1000), ((3863 : ℚ) / 125))
  | 180 => (((10601 : ℚ) / 3000), ((-23953 : ℚ) / 1500), ((67 : ℚ) / 5))
  | 80 => (((157 : ℚ) / 100), ((-8031 : ℚ) / 500), ((3991 : ℚ) / 250))
  | 260 => (((3 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 160 => (((33 : ℚ) / 500), (0 : ℚ), (0 : ℚ))
  | 60 => (((3 : ℚ) / 100), (0 : ℚ), (0 : ℚ))
  | 140 => (((11 : ℚ) / 250), (0 : ℚ), (0 : ℚ))
  | 40 => (((17 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 20 => ((0 : ℚ), (0 : ℚ), (0 : ℚ))
  | 376 => (((17239 : ℚ) / 4000), ((-1867 : ℚ) / 80), ((20621 : ℚ) / 1000))
  | 276 => (((3257 : ℚ) / 600), ((-62609 : ℚ) / 2000), ((84487 : ℚ) / 3000))
  | 176 => (((-1369 : ℚ) / 750), ((20421 : ℚ) / 2000), ((-5419 : ℚ) / 600))
  | 76 => (((67 : ℚ) / 1000), (0 : ℚ), (0 : ℚ))
  | 256 => (((-4621 : ℚ) / 6000), ((5937 : ℚ) / 2000), ((-3427 : ℚ) / 1500))
  | 156 => (((-4091 : ℚ) / 4800), ((22111 : ℚ) / 12000), ((-2747 : ℚ) / 3000))
  | 56 => (((2843 : ℚ) / 750), ((-1667 : ℚ) / 125), ((61 : ℚ) / 6))
  | 136 => (((-71 : ℚ) / 500), ((1279 : ℚ) / 3000), ((-359 : ℚ) / 1500))
  | 36 => (((17 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 16 => ((0 : ℚ), (0 : ℚ), (0 : ℚ))
  | 252 => (((17 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 152 => (((17 : ℚ) / 500), (0 : ℚ), (0 : ℚ))
  | 52 => (((509 : ℚ) / 60), ((-18377 : ℚ) / 375), ((10991 : ℚ) / 250))
  | 132 => (((3 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 32 => (((-68 : ℚ) / 75), ((-557 : ℚ) / 600), ((169 : ℚ) / 75))
  | 12 => ((0 : ℚ), (0 : ℚ), (0 : ℚ))
  | 128 => (((7 : ℚ) / 100), (0 : ℚ), (0 : ℚ))
  | 28 => (((17 : ℚ) / 200), (0 : ℚ), (0 : ℚ))
  | 8 => ((0 : ℚ), (0 : ℚ), (0 : ℚ))
  | 4 => ((1 : ℚ), (0 : ℚ), (0 : ℚ))
  | _ => (0, 0, 0)

private def q4HiInt (sig : Nat) : Nat :=
  match sig with
  | 500 => 62000
  | 400 => 34946
  | 300 => 56000
  | 200 => 85000
  | 100 => 56000
  | 380 => 49209
  | 280 => 55635
  | 180 => 23777
  | 80 => 57334
  | 260 => 15000
  | 160 => 66000
  | 60 => 30000
  | 140 => 44000
  | 40 => 85000
  | 20 => 0
  | 376 => 22381
  | 276 => 84584
  | 176 => 42600
  | 76 => 67000
  | 256 => 49793
  | 156 => 64531
  | 56 => 28086
  | 136 => 47836
  | 36 => 85000
  | 16 => 0
  | 252 => 85000
  | 152 => 34000
  | 52 => 18607
  | 132 => 15000
  | 32 => 86066
  | 12 => 0
  | 128 => 70000
  | 28 => 85000
  | 8 => 0
  | 4 => 1000000
  | _ => 0

private def allSig4Codes : List Nat := [500, 400, 300, 200, 100, 380, 280, 180, 80, 260, 160, 60, 140, 40, 20, 376, 276, 176, 76, 256, 156, 56, 136, 36, 16, 252, 152, 52, 132, 32, 12, 128, 28, 8, 4]
private def allSig4Mults : List (Nat × Nat) := [(500, 16), (400, 64), (300, 96), (200, 64), (100, 16), (380, 64), (280, 192), (180, 192), (80, 64), (260, 96), (160, 192), (60, 96), (140, 64), (40, 64), (20, 16), (376, 32), (276, 96), (176, 96), (76, 32), (256, 96), (156, 192), (56, 96), (136, 96), (36, 96), (16, 32), (252, 24), (152, 48), (52, 24), (132, 48), (32, 48), (12, 24), (128, 8), (28, 8), (8, 8), (4, 1)]

/-- Exact real-valued `q₄(x, y)` on `C₇^4`. -/
noncomputable def q4Real (x y : Fin 4 → Fin 7) : ℝ := evalQC (q4QC (diffSig4 x y))

private theorem q4QC_nonneg_all :
    ∀ s ∈ allSig4Codes, (0 : ℚ) ≤ qcLo (q4QC s) := by
  intro s hs
  simp only [allSig4Codes, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl <;>
    norm_num [q4QC, qcLo, c7LoQ, c7HiQ]

private theorem q4QC_offdiag_half :
    ∀ s ∈ allSig4Codes, s ≠ 4 → qcHi (q4QC s) ≤ 1 / 2 := by
  intro s hs hne
  simp only [allSig4Codes, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl <;>
    first | exact absurd rfl hne | norm_num [q4QC, qcHi, c7LoQ, c7HiQ]

private theorem q4QC_hi_bound_all :
    ∀ s ∈ allSig4Codes, qcHi (q4QC s) ≤ (q4HiInt s : ℚ) / 1000000 := by
  intro s hs
  simp only [allSig4Codes, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl |
    rfl | rfl | rfl | rfl | rfl <;>
    norm_num [q4QC, qcHi, q4HiInt, c7LoQ, c7HiQ]

private theorem q4QC_sum_eq_th4 :
    (allSig4Mults.foldl (fun acc p => qcAdd acc (qcScale (p.2 : ℚ) (q4QC p.1))) (0, 0, 0)) = th4QC := by
  simp only [allSig4Mults, List.foldl_cons, List.foldl_nil, q4QC, qcAdd, qcScale,
    th4QC, th2QC, th1QC, qcMul]
  ext <;> norm_num

private def diffSig4Coords (a0 a1 a2 a3 : Fin 7) : Nat :=
  diffSig4 (fun _ => 0) ![a0, a1, a2, a3]

private def sig4FromDists (d0 d1 d2 d3 : Nat) : Nat :=
  let c0 := (if d0 == 0 then 1 else 0) + (if d1 == 0 then 1 else 0) + (if d2 == 0 then 1 else 0) + (if d3 == 0 then 1 else 0)
  let c1 := (if d0 == 1 then 1 else 0) + (if d1 == 1 then 1 else 0) + (if d2 == 1 then 1 else 0) + (if d3 == 1 then 1 else 0)
  let c2 := (if d0 == 2 then 1 else 0) + (if d1 == 2 then 1 else 0) + (if d2 == 2 then 1 else 0) + (if d3 == 2 then 1 else 0)
  let c3 := (if d0 == 3 then 1 else 0) + (if d1 == 3 then 1 else 0) + (if d2 == 3 then 1 else 0) + (if d3 == 3 then 1 else 0)
  c0 + 5 * (c1 + 5 * (c2 + 5 * c3))

private def mult4 (d : Fin 4) : Nat := if d.val == 0 then 1 else 2

private theorem sig4FromDists_mem_all :
    ∀ d0 d1 d2 d3 : Fin 4, sig4FromDists d0.val d1.val d2.val d3.val ∈ allSig4Codes := by decide

private theorem sig4FromDists_eq_4 :
    ∀ d0 d1 d2 d3 : Fin 4, sig4FromDists d0.val d1.val d2.val d3.val = 4 →
      d0.val = 0 ∧ d1.val = 0 ∧ d2.val = 0 ∧ d3.val = 0 := by decide

private theorem diffSig4_mem_all :
    ∀ a0 a1 a2 a3 : Fin 7, diffSig4Coords a0 a1 a2 a3 ∈ allSig4Codes := by
  intro a0 a1 a2 a3
  have hb : ∀ a : Fin 7, c7Dist1 0 a < 4 := fun a => by revert a; decide
  exact sig4FromDists_mem_all ⟨c7Dist1 0 a0, hb a0⟩ ⟨c7Dist1 0 a1, hb a1⟩
    ⟨c7Dist1 0 a2, hb a2⟩ ⟨c7Dist1 0 a3, hb a3⟩

private theorem sig4_counts_ok :
    allSig4Mults.all (fun p =>
      (∑ d0 : Fin 4, ∑ d1 : Fin 4, ∑ d2 : Fin 4, ∑ d3 : Fin 4,
        if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then
          mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3
        else 0) == p.2) = true := by decide

private theorem q4_edge_zero :
    ∀ a0 a1 a2 a3 : Fin 7,
      c7Dist1 0 a0 ≤ 1 → c7Dist1 0 a1 ≤ 1 → c7Dist1 0 a2 ≤ 1 → c7Dist1 0 a3 ≤ 1 →
      (a0 ≠ 0 ∨ a1 ≠ 0 ∨ a2 ≠ 0 ∨ a3 ≠ 0) → q4QC (diffSig4Coords a0 a1 a2 a3) = (0, 0, 0) := by decide

lemma q4Real_symm (x y : Fin 4 → Fin 7) : q4Real x y = q4Real y x := by
  simp only [q4Real, diffSig4_symm]

lemma q4Real_diag (x : Fin 4 → Fin 7) : q4Real x x = 1 := by
  simp only [q4Real, diffSig4_diag, q4QC, evalQC]; norm_num

lemma q4Real_translate (x y t : Fin 4 → Fin 7) :
    q4Real (fun i => x i + t i) (fun i => y i + t i) = q4Real x y := by
  simp only [q4Real, diffSig4_translate]

lemma q4Real_nonneg (x y : Fin 4 → Fin 7) : 0 ≤ q4Real x y := by
  have htr : diffSig4 x y = diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3) := by
    have h := diffSig4_translate x y (fun i => -x i)
    have h1 : (fun i : Fin 4 => x i + -x i) = (fun _ => 0) := funext fun i => add_neg_cancel (x i)
    have h2 : (fun i : Fin 4 => y i + -x i) = ![y 0 - x 0, y 1 - x 1, y 2 - x 2, y 3 - x 3] := by
      funext i; fin_cases i <;> simp [sub_eq_add_neg]
    rw [h1, h2] at h; exact h.symm
  rw [q4Real, htr]
  have hmem := diffSig4_mem_all (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3)
  have hlo : (0 : ℚ) ≤ qcLo (q4QC (diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3))) :=
    q4QC_nonneg_all _ hmem
  exact (show (0 : ℝ) ≤ (qcLo _ : ℝ) by exact_mod_cast hlo).trans (evalQC_ge_lo _)

lemma q4Real_offdiag_le_half (x y : Fin 4 → Fin 7) (hne : x ≠ y) : q4Real x y ≤ 1 / 2 := by
  have htr : diffSig4 x y = diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3) := by
    have h := diffSig4_translate x y (fun i => -x i)
    have h1 : (fun i : Fin 4 => x i + -x i) = (fun _ => 0) := funext fun i => add_neg_cancel (x i)
    have h2 : (fun i : Fin 4 => y i + -x i) = ![y 0 - x 0, y 1 - x 1, y 2 - x 2, y 3 - x 3] := by
      funext i; fin_cases i <;> simp [sub_eq_add_neg]
    rw [h1, h2] at h; exact h.symm
  have hne4 : diffSig4 x y ≠ 4 := by
    intro h4
    apply hne
    have hb : ∀ a b : Fin 7, c7Dist1 a b < 4 := fun a b => by revert a b; decide
    have hz := sig4FromDists_eq_4 ⟨c7Dist1 (x 0) (y 0), hb _ _⟩ ⟨c7Dist1 (x 1) (y 1), hb _ _⟩
      ⟨c7Dist1 (x 2) (y 2), hb _ _⟩ ⟨c7Dist1 (x 3) (y 3), hb _ _⟩ h4
    funext i; fin_cases i
    · exact (c7Dist1_eq_zero_iff _ _).mp hz.1
    · exact (c7Dist1_eq_zero_iff _ _).mp hz.2.1
    · exact (c7Dist1_eq_zero_iff _ _).mp hz.2.2.1
    · exact (c7Dist1_eq_zero_iff _ _).mp hz.2.2.2
  rw [q4Real, htr]
  rw [htr] at hne4
  have hmem := diffSig4_mem_all (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3)
  have hhi : qcHi (q4QC (diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3))) ≤ 1 / 2 :=
    q4QC_offdiag_half _ hmem hne4
  have hhiR : (qcHi (q4QC (diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3))) : ℝ) ≤
      ((1 / 2 : ℚ) : ℝ) := by exact_mod_cast hhi
  have hhalf : ((1 / 2 : ℚ) : ℝ) = 1 / 2 := by norm_num
  linarith [evalQC_le_hi (q4QC (diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3)))]

lemma q4Real_edge (x y : Fin 4 → Fin 7) (hadj : (c7PowPi 4).Adj x y) : q4Real x y = 0 := by
  have htr : diffSig4 x y = diffSig4Coords (y 0 - x 0) (y 1 - x 1) (y 2 - x 2) (y 3 - x 3) := by
    have h := diffSig4_translate x y (fun i => -x i)
    have h1 : (fun i : Fin 4 => x i + -x i) = (fun _ => 0) := funext fun i => add_neg_cancel (x i)
    have h2 : (fun i : Fin 4 => y i + -x i) = ![y 0 - x 0, y 1 - x 1, y 2 - x 2, y 3 - x 3] := by
      funext i; fin_cases i <;> simp [sub_eq_add_neg]
    rw [h1, h2] at h; exact h.symm
  rw [strongPowPi_adj] at hadj
  rcases hadj with ⟨hne, hcoord⟩
  have hd : ∀ i : Fin 4, c7Dist1 0 (y i - x i) ≤ 1 := fun i => by
    have h := (c7Dist1_le_one_iff (x i) (y i)).mpr (hcoord i)
    have hs := c7Dist1_add_right (x i) (y i) (-x i)
    simpa [add_neg_cancel, sub_eq_add_neg] using hs.trans_le h
  have hnz : y 0 - x 0 ≠ 0 ∨ y 1 - x 1 ≠ 0 ∨ y 2 - x 2 ≠ 0 ∨ y 3 - x 3 ≠ 0 := by
    by_contra hall
    push Not at hall
    apply hne; funext i; fin_cases i
    · exact (sub_eq_zero.mp hall.1).symm
    · exact (sub_eq_zero.mp hall.2.1).symm
    · exact (sub_eq_zero.mp hall.2.2.1).symm
    · exact (sub_eq_zero.mp hall.2.2.2).symm
  rw [q4Real, htr, q4_edge_zero _ _ _ _ (hd 0) (hd 1) (hd 2) (hd 3) hnz]
  simp [evalQC]

/-!
================================================================================
## Section 1.4: Exact `S₃ × (ℤ₇⁴ ⋊ B₄)` Triple Code & `3,130`-Orbit Certificate Lookup
================================================================================
-/

/-- Canonical 1D pair code `(a, b) mod {±1}` in `{0..48}` as a fast pure `Nat`. -/
def pair1dNat (a b : Nat) : Nat :=
  let a' := a % 7
  let b' := b % 7
  let c1 := 7 * a' + b'
  let c2 := 7 * ((7 - a') % 7) + ((7 - b') % 7)
  if c1 ≤ c2 then c1 else c2

/-- 5-comparator sorting network packing 4 numbers `< 49` into one collision-free `Nat`. -/
def sort4Pack (c0 c1 c2 c3 : Nat) : Nat :=
  let a0 := min c0 c1
  let a1 := max c0 c1
  let a2 := min c2 c3
  let a3 := max c2 c3
  let b0 := min a0 a2
  let b2 := max a0 a2
  let b1 := min a1 a3
  let b3 := max a1 a3
  let d1 := min b1 b2
  let d2 := max b1 b2
  b0 + 49 * (d1 + 49 * (d2 + 49 * b3))

private lemma sort4Pack_swap01 (a b c d : Nat) : sort4Pack b a c d = sort4Pack a b c d := by
  simp only [sort4Pack, Nat.min_comm b a, Nat.max_comm b a]

private lemma sort4Pack_swap23 (a b c d : Nat) : sort4Pack a b d c = sort4Pack a b c d := by
  simp only [sort4Pack, Nat.min_comm d c, Nat.max_comm d c]

private lemma sort4Pack_swap12 (a b c d : Nat) : sort4Pack a c b d = sort4Pack a b c d := by
  dsimp only [sort4Pack]
  by_cases h1 : a ≤ b <;> by_cases h2 : a ≤ c <;> by_cases h3 : a ≤ d <;>
    by_cases h4 : b ≤ c <;> by_cases h5 : b ≤ d <;> by_cases h6 : c ≤ d <;> omega

private lemma sort4Pack_swap02 (a b c d : Nat) : sort4Pack c b a d = sort4Pack a b c d := by
  rw [sort4Pack_swap01 b c a d, sort4Pack_swap12 b a c d, sort4Pack_swap01 a b c d]

private lemma sort4Pack_swap13 (a b c d : Nat) : sort4Pack a d c b = sort4Pack a b c d := by
  rw [sort4Pack_swap23 a d b c, sort4Pack_swap12 a b d c, sort4Pack_swap23 a b c d]

private lemma sort4Pack_swap03 (a b c d : Nat) : sort4Pack d b c a = sort4Pack a b c d := by
  rw [sort4Pack_swap01 b d c a, sort4Pack_swap23 b d a c, sort4Pack_swap12 b a d c,
      sort4Pack_swap01 a b d c, sort4Pack_swap23 a b c d]

private lemma sort4Pack_swap_any (i j : Fin 4) (f : Fin 4 → Nat) :
    sort4Pack (f (Equiv.swap i j 0)) (f (Equiv.swap i j 1))
              (f (Equiv.swap i j 2)) (f (Equiv.swap i j 3)) =
    sort4Pack (f 0) (f 1) (f 2) (f 3) := by
  fin_cases i <;> fin_cases j <;> dsimp [Equiv.swap_apply_def]
  all_goals first
    | rfl
    | exact sort4Pack_swap01 _ _ _ _
    | exact sort4Pack_swap12 _ _ _ _
    | exact sort4Pack_swap23 _ _ _ _
    | exact sort4Pack_swap02 _ _ _ _
    | exact sort4Pack_swap13 _ _ _ _
    | exact sort4Pack_swap03 _ _ _ _

lemma sort4Pack_perm (σ : Equiv.Perm (Fin 4)) (f : Fin 4 → Nat) :
    sort4Pack (f (σ 0)) (f (σ 1)) (f (σ 2)) (f (σ 3)) =
    sort4Pack (f 0) (f 1) (f 2) (f 3) := by
  induction σ using Equiv.Perm.swap_induction_on generalizing f with
  | one => rfl
  | swap_mul σ x y _ ih =>
    simpa [Equiv.Perm.mul_apply] using (ih (f ∘ Equiv.swap x y)).trans (sort4Pack_swap_any x y f)

/-- Directed 4D code for ordered triple `(u, v, w)`. -/
def dirCode (u v w : Fin 4 → Fin 7) : Nat :=
  sort4Pack
    (pair1dNat ((v 0).val + 7 - (u 0).val) ((w 0).val + 7 - (u 0).val))
    (pair1dNat ((v 1).val + 7 - (u 1).val) ((w 1).val + 7 - (u 1).val))
    (pair1dNat ((v 2).val + 7 - (u 2).val) ((w 2).val + 7 - (u 2).val))
    (pair1dNat ((v 3).val + 7 - (u 3).val) ((w 3).val + 7 - (u 3).val))

/-- Manifestly `S₃ × (ℤ₇⁴ ⋊ B₄)`-invariant canonical `Nat` code for ANY triple `(u, v, w)` in `C₇^4`. -/
def tripleCode (u v w : Fin 4 → Fin 7) : Nat :=
  min (min (min (dirCode u v w) (dirCode u w v)) (min (dirCode v u w) (dirCode v w u)))
      (min (dirCode w u v) (dirCode w v u))

lemma tripleCode_symm_12 (u v w : Fin 4 → Fin 7) : tripleCode u v w = tripleCode v u w := by
  simp only [tripleCode]; omega

lemma tripleCode_symm_23 (u v w : Fin 4 → Fin 7) : tripleCode u v w = tripleCode u w v := by
  simp only [tripleCode]; omega

private lemma pair1dNat_sub_add (a b c t : Fin 7) :
    pair1dNat ((b + t).val + 7 - (a + t).val) ((c + t).val + 7 - (a + t).val) =
    pair1dNat (b.val + 7 - a.val) (c.val + 7 - a.val) := by
  revert a b c t; decide

private lemma pair1dNat_sub_neg (a b c : Fin 7) :
    pair1dNat ((-b).val + 7 - (-a).val) ((-c).val + 7 - (-a).val) =
    pair1dNat (b.val + 7 - a.val) (c.val + 7 - a.val) := by
  revert a b c; decide

lemma tripleCode_translate (u v w t : Fin 4 → Fin 7) :
    tripleCode (fun i => u i + t i) (fun i => v i + t i) (fun i => w i + t i) = tripleCode u v w := by
  have hd : ∀ a b c : Fin 4 → Fin 7,
      dirCode (fun i => a i + t i) (fun i => b i + t i) (fun i => c i + t i) = dirCode a b c :=
    fun a b c => by simp only [dirCode, pair1dNat_sub_add]
  simp only [tripleCode, hd]

lemma tripleCode_signFlip (s : Fin 4 → Bool) (u v w : Fin 4 → Fin 7) :
    let act (x : Fin 4 → Fin 7) : Fin 4 → Fin 7 := fun i => if s i then -x i else x i
    tripleCode (act u) (act v) (act w) = tripleCode u v w := by
  intro act
  have h1 : ∀ (b : Bool) (x y z : Fin 7),
      pair1dNat ((if b then -y else y).val + 7 - (if b then -x else x).val)
                ((if b then -z else z).val + 7 - (if b then -x else x).val) =
      pair1dNat (y.val + 7 - x.val) (z.val + 7 - x.val) := fun b x y z => by
    cases b
    · rfl
    · exact pair1dNat_sub_neg x y z
  have hd : ∀ a b c : Fin 4 → Fin 7, dirCode (act a) (act b) (act c) = dirCode a b c :=
    fun a b c => by simp only [dirCode, act, h1]
  simp only [tripleCode, hd]

lemma tripleCode_perm (σ : Equiv.Perm (Fin 4)) (u v w : Fin 4 → Fin 7) :
    tripleCode (u ∘ σ) (v ∘ σ) (w ∘ σ) = tripleCode u v w := by
  have hd : ∀ a b c : Fin 4 → Fin 7, dirCode (a ∘ σ) (b ∘ σ) (c ∘ σ) = dirCode a b c := fun a b c => by
    simpa only [dirCode, Function.comp_apply] using
      sort4Pack_perm σ (fun i => pair1dNat ((b i).val + 7 - (a i).val) ((c i).val + 7 - (a i).val))
  simp only [tripleCode, hd]

/-- Exact `30` pivot values in `ℚ(cos(π/7))` from `wc_c2_p3_q4_exact_cert.json`. -/
def p3PivotQC (p : Fin 30) : QC :=
  match p.val with
  | 0 => (((6911953 : ℚ) / 2000000), ((-1519 : ℚ) / 75), ((4557 : ℚ) / 250))
  | 1 => (((-3529439749 : ℚ) / 750000), ((632888213 : ℚ) / 24000), ((-28165897 : ℚ) / 1200))
  | 2 => (((-151417969603 : ℚ) / 96000000), ((3393152021 : ℚ) / 384000), ((-4529966917 : ℚ) / 576000))
  | 3 => (((149556445673 : ℚ) / 96000000), ((-670566007 : ℚ) / 76800), ((895319527 : ℚ) / 115200))
  | 4 => (((-762521702431 : ℚ) / 192000000), ((4273139563 : ℚ) / 192000), ((-7428643 : ℚ) / 375))
  | 5 => (((153967429711 : ℚ) / 38400000), ((-1078593619 : ℚ) / 48000), ((5760332257 : ℚ) / 288000))
  | 6 => (((22742521 : ℚ) / 2400000), ((-833 : ℚ) / 15), ((2499 : ℚ) / 50))
  | 7 => (((3742753 : ℚ) / 1200000), ((-1372 : ℚ) / 75), ((2058 : ℚ) / 125))
  | 8 => (((227192411 : ℚ) / 32000000), ((-833 : ℚ) / 20), ((7497 : ℚ) / 200))
  | 9 => (((346702190349 : ℚ) / 64000000), ((-242863953 : ℚ) / 8000), ((54042569 : ℚ) / 2000))
  | 10 => (((113846053 : ℚ) / 48000000), ((-833 : ℚ) / 60), ((2499 : ℚ) / 200))
  | 11 => (((187463191 : ℚ) / 96000000), ((-343 : ℚ) / 30), ((1029 : ℚ) / 100))
  | 12 => (((85237959193 : ℚ) / 48000000), ((-76419763 : ℚ) / 7680), ((850232581 : ℚ) / 96000))
  | 13 => (((2502035272133 : ℚ) / 288000000), ((-5608804817 : ℚ) / 115200), ((12480967643 : ℚ) / 288000))
  | 14 => (((22032963247 : ℚ) / 32000000), ((-741179309 : ℚ) / 192000), ((109965163 : ℚ) / 32000))
  | 15 => (((90431896519 : ℚ) / 32000000), ((-2026959627 : ℚ) / 128000), ((8118622513 : ℚ) / 576000))
  | 16 => (((152134342739 : ℚ) / 96000000), ((-3409960981 : ℚ) / 384000), ((4552659013 : ℚ) / 576000))
  | 17 => (((49917696397 : ℚ) / 24000000), ((-46629563 : ℚ) / 4000), ((20752939 : ℚ) / 2000))
  | 18 => (((236270084063 : ℚ) / 48000000), ((-110337431 : ℚ) / 4000), ((589259651 : ℚ) / 24000))
  | 19 => (((-47205894067 : ℚ) / 19200000), ((110219831 : ℚ) / 8000), ((-588624611 : ℚ) / 48000))
  | 20 => (((-11388636409 : ℚ) / 19200000), ((637787089 : ℚ) / 192000), ((-283795889 : ℚ) / 96000))
  | 21 => (((-618494665279 : ℚ) / 384000000), ((1444071 : ℚ) / 160), ((-385597577 : ℚ) / 48000))
  | 22 => (((862298578603 : ℚ) / 1152000000), ((-805893643 : ℚ) / 192000), ((119571659 : ℚ) / 32000))
  | 23 => (((-302112121 : ℚ) / 256000), ((211647431 : ℚ) / 32000), ((-141291653 : ℚ) / 24000))
  | 24 => (((113623580489 : ℚ) / 48000000), ((-636886613 : ℚ) / 48000), ((1133833 : ℚ) / 96))
  | 25 => (((-78599820337 : ℚ) / 32000000), ((330322373 : ℚ) / 24000), ((-117603559 : ℚ) / 9600))
  | 26 => (((227354131 : ℚ) / 24000000), ((-833 : ℚ) / 15), ((2499 : ℚ) / 50))
  | 27 => (((12083161721 : ℚ) / 1920000), ((-3385943933 : ℚ) / 96000), ((502307339 : ℚ) / 16000))
  | 28 => (((-17957476849 : ℚ) / 192000000), ((25122241 : ℚ) / 48000), ((-447061 : ℚ) / 960))
  | 29 => (((-1362052913389 : ℚ) / 576000000), ((1907921023 : ℚ) / 144000), ((-84907399 : ℚ) / 7200))
  | _ => (0, 0, 0)

def p3PivotHiInt (p : Fin 30) : Nat :=
  match p.val with
  | 0 => 4840
  | 1 => 1645
  | 2 => 1978
  | 3 => 1315
  | 4 => 2696
  | 5 => 1494
  | 6 => 13257
  | 7 => 1806
  | 8 => 2668
  | 9 => 4040
  | 10 => 6095
  | 11 => 4520
  | 12 => 405
  | 13 => 2784
  | 14 => 1348
  | 15 => 1258
  | 16 => 1337
  | 17 => 4078
  | 18 => 725
  | 19 => 1178
  | 20 => 1125
  | 21 => 4254
  | 22 => 7572
  | 23 => 814
  | 24 => 3084
  | 25 => 3578
  | 26 => 10295
  | 27 => 5639
  | 28 => 281
  | 29 => 8696
  | _ => 0

private theorem p3PivotQC_pos_all : ∀ p : Fin 30, (0 : ℚ) < qcLo (p3PivotQC p) := by
  intro p; fin_cases p <;> norm_num [p3PivotQC, qcLo, c7LoQ, c7HiQ]

private theorem p3PivotQC_hi_all :
    ∀ p : Fin 30, qcHi (p3PivotQC p) ≤ (p3PivotHiInt p : ℚ) / 1000000 := by
  intro p; fin_cases p <;> norm_num [p3PivotQC, qcHi, p3PivotHiInt, c7LoQ, c7HiQ]

-- 64 balanced pure-Bool BST buckets (depth ≤ 6, ZERO Decidable overhead!) for ALL 3,130 S₃ × B₄ orbits:
private def p3BST_0 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276992) (cond (Nat.blt k 2031744) (cond (Nat.blt k 1916096) (cond (Nat.blt k 1781888) (cond (Nat.blt k 1671488) (cond (Nat.beq k 1666688) (0, 1059) (0, 0)) (cond (Nat.beq k 1671488) (0, 1688) (cond (Nat.beq k 1678848) (0, 6369) (0, 0)))) (cond (Nat.beq k 1781888) (0, 1092) (cond (Nat.blt k 1798848) (cond (Nat.beq k 1791296) (0, 3557) (0, 0)) (cond (Nat.beq k 1798848) (0, 1855) ((0, 0)))))) (cond (Nat.beq k 1916096) (0, 230) (cond (Nat.blt k 2026944) (cond (Nat.blt k 2024192) (cond (Nat.beq k 1916544) (0, 1223) (0, 0)) (cond (Nat.beq k 2024192) (0, 2694) ((0, 0)))) (cond (Nat.beq k 2026944) (0, 1560) (cond (Nat.blt k 2029440) (cond (Nat.beq k 2028992) (0, 7205) (0, 0)) (cond (Nat.beq k 2029440) (0, 653) ((0, 0)))))))) (cond (Nat.beq k 2031744) (0, 1050) (cond (Nat.blt k 2151936) (cond (Nat.blt k 2146944) (cond (Nat.blt k 2144192) (cond (Nat.beq k 2039040) (0, 1855) (0, 0)) (cond (Nat.beq k 2144192) (0, 2014) (cond (Nat.beq k 2144640) (0, 4822) (0, 0)))) (cond (Nat.beq k 2146944) (0, 7548) (cond (Nat.blt k 2151744) (cond (Nat.beq k 2151296) (0, 584) (0, 0)) (cond (Nat.beq k 2151744) (0, 906) ((0, 0)))))) (cond (Nat.beq k 2151936) (0, 2128) (cond (Nat.blt k 2161600) (cond (Nat.blt k 2161344) (cond (Nat.beq k 2159040) (0, 1173) (0, 0)) (cond (Nat.beq k 2161344) (0, 730) ((0, 0)))) (cond (Nat.beq k 2161600) (0, 2446) (cond (Nat.blt k 2276736) (cond (Nat.beq k 2161792) (0, 3954) (0, 0)) (cond (Nat.beq k 2276736) (0, 871) ((0, 0)))))))))) (cond (Nat.beq k 2276992) (0, 383) (cond (Nat.blt k 2519296) (cond (Nat.blt k 2507136) (cond (Nat.blt k 2394496) (cond (Nat.blt k 2281792) (cond (Nat.beq k 2279040) (0, 1107) (0, 0)) (cond (Nat.beq k 2281792) (0, 515) (cond (Nat.beq k 2394240) (0, 1177) (0, 0)))) (cond (Nat.beq k 2394496) (0, 1099) (cond (Nat.blt k 2500032) (cond (Nat.beq k 2489984) (0, 750) (0, 0)) (cond (Nat.beq k 2500032) (0, 2380) ((0, 0)))))) (cond (Nat.beq k 2507136) (0, 1212) (cond (Nat.blt k 2512192) (cond (Nat.blt k 2511936) (cond (Nat.beq k 2509440) (0, 5161) (0, 0)) (cond (Nat.beq k 2511936) (0, 4699) ((0, 0)))) (cond (Nat.beq k 2512192) (0, 729) (cond (Nat.blt k 2514496) (cond (Nat.beq k 2514240) (0, 2519) (0, 0)) (cond (Nat.beq k 2514496) (0, 2758) ((0, 0)))))))) (cond (Nat.beq k 2519296) (0, 5595) (cond (Nat.blt k 2968128) (cond (Nat.blt k 2624832) (cond (Nat.blt k 2522048) (cond (Nat.beq k 2521600) (0, 631) (0, 0)) (cond (Nat.beq k 2522048) (0, 944) (cond (Nat.beq k 2620032) (0, 4583) (0, 0)))) (cond (Nat.beq k 2624832) (0, 1418) (cond (Nat.blt k 2757184) (cond (Nat.beq k 2634496) (0, 1163) (0, 0)) (cond (Nat.beq k 2757184) (0, 585) ((0, 0)))))) (cond (Nat.beq k 2968128) (0, 773) (cond (Nat.blt k 2987392) (cond (Nat.blt k 2986944) (cond (Nat.beq k 2982592) (0, 868) (0, 0)) (cond (Nat.beq k 2986944) (0, 1011) ((0, 0)))) (cond (Nat.beq k 2987392) (0, 854) (cond (Nat.blt k 2992192) (cond (Nat.beq k 2987776) (0, 404) (0, 0)) (cond (Nat.beq k 2992192) (0, 683) ((0, 0)))))))))))
private def p3BST_1 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2281793) (cond (Nat.blt k 2036737) (cond (Nat.blt k 1800897) (cond (Nat.blt k 1678849) (cond (Nat.blt k 1671489) (cond (Nat.beq k 1666689) (0, 2960) (0, 0)) (cond (Nat.beq k 1671489) (0, 1371) ((0, 0)))) (cond (Nat.beq k 1678849) (0, 3634) (cond (Nat.blt k 1798849) (cond (Nat.beq k 1791489) (0, 824) (0, 0)) (cond (Nat.beq k 1798849) (0, 823) ((0, 0)))))) (cond (Nat.beq k 1800897) (0, 688) (cond (Nat.blt k 2028993) (cond (Nat.blt k 2024193) (cond (Nat.beq k 1916097) (0, 709) (0, 0)) (cond (Nat.beq k 2024193) (0, 8845) ((0, 0)))) (cond (Nat.beq k 2028993) (0, 1092) (cond (Nat.blt k 2031745) (cond (Nat.beq k 2029441) (0, 1342) (0, 0)) (cond (Nat.beq k 2031745) (0, 2695) ((0, 0)))))))) (cond (Nat.beq k 2036737) (0, 4727) (cond (Nat.blt k 2159041) (cond (Nat.blt k 2148993) (cond (Nat.blt k 2144641) (cond (Nat.beq k 2144193) (0, 7702) (0, 0)) (cond (Nat.beq k 2144641) (0, 2725) ((0, 0)))) (cond (Nat.beq k 2148993) (0, 10101) (cond (Nat.blt k 2156737) (cond (Nat.beq k 2149441) (0, 1925) (0, 0)) (cond (Nat.beq k 2156737) (0, 1486) ((0, 0)))))) (cond (Nat.beq k 2159041) (0, 1670) (cond (Nat.blt k 2276737) (cond (Nat.blt k 2161793) (cond (Nat.beq k 2161537) (0, 527) (0, 0)) (cond (Nat.beq k 2161793) (0, 4100) ((0, 0)))) (cond (Nat.beq k 2276737) (0, 821) (cond (Nat.blt k 2279041) (cond (Nat.beq k 2276993) (0, 382) (0, 0)) (cond (Nat.beq k 2279041) (0, 2685) ((0, 0)))))))))) (cond (Nat.beq k 2281793) (0, 2989) (cond (Nat.blt k 2519297) (cond (Nat.blt k 2507137) (cond (Nat.blt k 2489985) (cond (Nat.blt k 2394497) (cond (Nat.beq k 2394241) (0, 748) (0, 0)) (cond (Nat.beq k 2394497) (0, 696) ((0, 0)))) (cond (Nat.beq k 2489985) (0, 839) (cond (Nat.blt k 2497537) (cond (Nat.beq k 2497089) (0, 994) (0, 0)) (cond (Nat.beq k 2497537) (0, 5817) ((0, 0)))))) (cond (Nat.beq k 2507137) (0, 3272) (cond (Nat.blt k 2514241) (cond (Nat.blt k 2512193) (cond (Nat.beq k 2511937) (0, 4058) (0, 0)) (cond (Nat.beq k 2512193) (0, 775) ((0, 0)))) (cond (Nat.beq k 2514241) (0, 3561) (cond (Nat.blt k 2516993) (cond (Nat.beq k 2514497) (0, 7657) (0, 0)) (cond (Nat.beq k 2516993) (0, 1067) ((0, 0)))))))) (cond (Nat.beq k 2519297) (0, 1600) (cond (Nat.blt k 2759297) (cond (Nat.blt k 2624833) (cond (Nat.blt k 2620033) (cond (Nat.beq k 2519489) (0, 1346) (0, 0)) (cond (Nat.beq k 2620033) (0, 534) ((0, 0)))) (cond (Nat.beq k 2624833) (0, 1819) (cond (Nat.blt k 2642049) (cond (Nat.beq k 2632193) (0, 2035) (0, 0)) (cond (Nat.beq k 2642049) (0, 5742) ((0, 0)))))) (cond (Nat.beq k 2759297) (0, 789) (cond (Nat.blt k 2987777) (cond (Nat.blt k 2987393) (cond (Nat.beq k 2968129) (0, 3008) (0, 0)) (cond (Nat.beq k 2987393) (0, 2474) ((0, 0)))) (cond (Nat.beq k 2987777) (0, 2762) (cond (Nat.beq k 3237441) (0, 1707) (0, 0)))))))))
private def p3BST_2 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276994) (cond (Nat.blt k 2029442) (cond (Nat.blt k 1791490) (cond (Nat.blt k 1681346) (cond (Nat.blt k 1671490) (cond (Nat.beq k 1654338) (0, 1143) (0, 0)) (cond (Nat.beq k 1671490) (0, 11025) (cond (Nat.beq k 1676290) (0, 6060) (0, 0)))) (cond (Nat.beq k 1681346) (0, 2360) (cond (Nat.blt k 1789186) (cond (Nat.beq k 1786690) (0, 3301) (0, 0)) (cond (Nat.beq k 1789186) (0, 8350) ((0, 0)))))) (cond (Nat.beq k 1791490) (0, 3230) (cond (Nat.blt k 1916546) (cond (Nat.blt k 1916098) (cond (Nat.beq k 1800898) (0, 762) (0, 0)) (cond (Nat.beq k 1916098) (0, 425) ((0, 0)))) (cond (Nat.beq k 1916546) (0, 1852) (cond (Nat.blt k 2028994) (cond (Nat.beq k 2024386) (0, 9588) (0, 0)) (cond (Nat.beq k 2028994) (0, 8559) ((0, 0)))))))) (cond (Nat.beq k 2029442) (0, 847) (cond (Nat.blt k 2151746) (cond (Nat.blt k 2144642) (cond (Nat.blt k 2033794) (cond (Nat.beq k 2031746) (0, 3279) (0, 0)) (cond (Nat.beq k 2033794) (0, 1115) (cond (Nat.beq k 2034242) (0, 1539) (0, 0)))) (cond (Nat.beq k 2144642) (0, 7960) (cond (Nat.blt k 2149442) (cond (Nat.beq k 2148994) (0, 6493) (0, 0)) (cond (Nat.beq k 2149442) (0, 1035) ((0, 0)))))) (cond (Nat.beq k 2151746) (0, 450) (cond (Nat.blt k 2161538) (cond (Nat.blt k 2156738) (cond (Nat.beq k 2154434) (0, 1068) (0, 0)) (cond (Nat.beq k 2156738) (0, 1454) ((0, 0)))) (cond (Nat.beq k 2161538) (0, 388) (cond (Nat.blt k 2276738) (cond (Nat.beq k 2161794) (0, 748) (0, 0)) (cond (Nat.beq k 2276738) (0, 1875) ((0, 0)))))))))) (cond (Nat.beq k 2276994) (0, 2498) (cond (Nat.blt k 2516994) (cond (Nat.blt k 2497538) (cond (Nat.blt k 2489986) (cond (Nat.blt k 2279298) (cond (Nat.beq k 2279042) (0, 1742) (0, 0)) (cond (Nat.beq k 2279298) (0, 1238) (cond (Nat.beq k 2281794) (0, 2275) (0, 0)))) (cond (Nat.beq k 2489986) (0, 568) (cond (Nat.blt k 2497090) (cond (Nat.beq k 2494786) (0, 1233) (0, 0)) (cond (Nat.beq k 2497090) (0, 850) ((0, 0)))))) (cond (Nat.beq k 2497538) (0, 4068) (cond (Nat.blt k 2514242) (cond (Nat.blt k 2511938) (cond (Nat.beq k 2504834) (0, 2531) (0, 0)) (cond (Nat.beq k 2511938) (0, 1636) ((0, 0)))) (cond (Nat.beq k 2514242) (0, 6082) (cond (Nat.blt k 2516738) (cond (Nat.beq k 2514690) (0, 804) (0, 0)) (cond (Nat.beq k 2516738) (0, 1883) ((0, 0)))))))) (cond (Nat.beq k 2516994) (0, 1073) (cond (Nat.blt k 2759298) (cond (Nat.blt k 2629890) (cond (Nat.blt k 2624834) (cond (Nat.beq k 2519490) (0, 297) (0, 0)) (cond (Nat.beq k 2624834) (0, 1178) (cond (Nat.beq k 2629634) (0, 2815) (0, 0)))) (cond (Nat.beq k 2629890) (0, 1109) (cond (Nat.blt k 2639298) (cond (Nat.beq k 2632194) (0, 1849) (0, 0)) (cond (Nat.beq k 2639298) (0, 833) ((0, 0)))))) (cond (Nat.beq k 2759298) (0, 761) (cond (Nat.blt k 2987394) (cond (Nat.blt k 2874946) (cond (Nat.beq k 2874882) (0, 1189) (0, 0)) (cond (Nat.beq k 2874946) (0, 5138) ((0, 0)))) (cond (Nat.beq k 2987394) (0, 1459) (cond (Nat.blt k 2992194) (cond (Nat.beq k 2987778) (0, 1829) (0, 0)) (cond (Nat.beq k 2992194) (0, 657) ((0, 0)))))))))))
private def p3BST_3 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276547) (cond (Nat.blt k 2028995) (cond (Nat.blt k 1791491) (cond (Nat.blt k 1676291) (cond (Nat.blt k 1671491) (cond (Nat.beq k 1654339) (0, 8216) (0, 0)) (cond (Nat.beq k 1671491) (0, 3955) (cond (Nat.beq k 1673987) (0, 5296) (0, 0)))) (cond (Nat.beq k 1676291) (0, 10521) (cond (Nat.blt k 1789187) (cond (Nat.beq k 1681347) (0, 585) (0, 0)) (cond (Nat.beq k 1789187) (0, 11148) ((0, 0)))))) (cond (Nat.beq k 1791491) (0, 9924) (cond (Nat.blt k 1916547) (cond (Nat.blt k 1801347) (cond (Nat.beq k 1800899) (0, 330) (0, 0)) (cond (Nat.beq k 1801347) (0, 1509) ((0, 0)))) (cond (Nat.beq k 1916547) (0, 2595) (cond (Nat.blt k 2024387) (cond (Nat.beq k 2019587) (0, 4053) (0, 0)) (cond (Nat.beq k 2024387) (0, 3163) ((0, 0)))))))) (cond (Nat.beq k 2028995) (0, 2266) (cond (Nat.blt k 2149443) (cond (Nat.blt k 2041539) (cond (Nat.blt k 2033795) (cond (Nat.beq k 2029443) (0, 4144) (0, 0)) (cond (Nat.beq k 2033795) (0, 1133) (cond (Nat.beq k 2034243) (0, 1615) (0, 0)))) (cond (Nat.beq k 2041539) (0, 632) (cond (Nat.blt k 2148995) (cond (Nat.beq k 2144643) (0, 1920) (0, 0)) (cond (Nat.beq k 2148995) (0, 1583) ((0, 0)))))) (cond (Nat.beq k 2149443) (0, 1377) (cond (Nat.blt k 2154435) (cond (Nat.blt k 2154243) (cond (Nat.beq k 2153795) (0, 710) (0, 0)) (cond (Nat.beq k 2154243) (0, 1693) ((0, 0)))) (cond (Nat.beq k 2154435) (0, 433) (cond (Nat.blt k 2161795) (cond (Nat.beq k 2161539) (0, 1084) (0, 0)) (cond (Nat.beq k 2161795) (0, 1168) ((0, 0)))))))))) (cond (Nat.beq k 2276547) (0, 2018) (cond (Nat.blt k 2516739) (cond (Nat.blt k 2494787) (cond (Nat.blt k 2279299) (cond (Nat.blt k 2276995) (cond (Nat.beq k 2276739) (0, 1640) (0, 0)) (cond (Nat.beq k 2276995) (0, 5664) (cond (Nat.beq k 2279235) (0, 1605) (0, 0)))) (cond (Nat.beq k 2279299) (0, 2153) (cond (Nat.blt k 2489987) (cond (Nat.beq k 2281795) (0, 3417) (0, 0)) (cond (Nat.beq k 2489987) (0, 623) ((0, 0)))))) (cond (Nat.beq k 2494787) (0, 598) (cond (Nat.blt k 2511939) (cond (Nat.blt k 2502339) (cond (Nat.beq k 2497539) (0, 4458) (0, 0)) (cond (Nat.beq k 2502339) (0, 497) ((0, 0)))) (cond (Nat.beq k 2511939) (0, 1250) (cond (Nat.blt k 2514691) (cond (Nat.beq k 2514435) (0, 1883) (0, 0)) (cond (Nat.beq k 2514691) (0, 1138) ((0, 0)))))))) (cond (Nat.beq k 2516739) (0, 4270) (cond (Nat.blt k 2634691) (cond (Nat.blt k 2615235) (cond (Nat.blt k 2521795) (cond (Nat.beq k 2519491) (0, 782) (0, 0)) (cond (Nat.beq k 2521795) (0, 753) (cond (Nat.beq k 2614787) (0, 667) (0, 0)))) (cond (Nat.beq k 2615235) (0, 4510) (cond (Nat.blt k 2629635) (cond (Nat.beq k 2624835) (0, 709) (0, 0)) (cond (Nat.beq k 2629635) (0, 771) ((0, 0)))))) (cond (Nat.beq k 2634691) (0, 630) (cond (Nat.blt k 2759299) (cond (Nat.blt k 2637187) (cond (Nat.beq k 2636995) (0, 335) (0, 0)) (cond (Nat.beq k 2637187) (0, 155) ((0, 0)))) (cond (Nat.beq k 2759299) (0, 172) (cond (Nat.blt k 2992195) (cond (Nat.beq k 2985091) (0, 1078) (0, 0)) (cond (Nat.beq k 2992195) (0, 949) ((0, 0)))))))))))
private def p3BST_4 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161348) (cond (Nat.blt k 2033796) (cond (Nat.blt k 1800900) (cond (Nat.blt k 1772036) (cond (Nat.blt k 1676292) (cond (Nat.beq k 1673988) (0, 1499) (0, 0)) (cond (Nat.beq k 1676292) (0, 2043) (cond (Nat.beq k 1681348) (0, 932) (0, 0)))) (cond (Nat.beq k 1772036) (0, 6949) (cond (Nat.blt k 1791492) (cond (Nat.beq k 1789188) (0, 1599) (0, 0)) (cond (Nat.beq k 1791492) (0, 1474) (cond (Nat.beq k 1793988) (0, 2665) (0, 0)))))) (cond (Nat.beq k 1800900) (0, 195) (cond (Nat.blt k 2024388) (cond (Nat.blt k 1916548) (cond (Nat.beq k 1801348) (0, 411) (0, 0)) (cond (Nat.beq k 1916548) (0, 847) (cond (Nat.beq k 2007236) (0, 772) (0, 0)))) (cond (Nat.beq k 2024388) (0, 3392) (cond (Nat.blt k 2029444) (cond (Nat.beq k 2029188) (0, 1) (0, 0)) (cond (Nat.beq k 2029444) (0, 3800) ((0, 0)))))))) (cond (Nat.beq k 2033796) (0, 1523) (cond (Nat.blt k 2137284) (cond (Nat.blt k 2039044) (cond (Nat.blt k 2036548) (cond (Nat.beq k 2034244) (0, 1722) (0, 0)) (cond (Nat.beq k 2036548) (0, 929) (cond (Nat.beq k 2038596) (0, 874) (0, 0)))) (cond (Nat.beq k 2039044) (0, 896) (cond (Nat.blt k 2120132) (cond (Nat.beq k 2039236) (0, 488) (0, 0)) (cond (Nat.beq k 2120132) (0, 5693) ((0, 0)))))) (cond (Nat.beq k 2137284) (0, 912) (cond (Nat.blt k 2153796) (cond (Nat.blt k 2149444) (cond (Nat.beq k 2142084) (0, 756) (0, 0)) (cond (Nat.beq k 2149444) (0, 8088) (cond (Nat.beq k 2151940) (0, 972) (0, 0)))) (cond (Nat.beq k 2153796) (0, 1296) (cond (Nat.blt k 2160900) (cond (Nat.beq k 2154244) (0, 753) (0, 0)) (cond (Nat.beq k 2160900) (0, 91) ((0, 0)))))))))) (cond (Nat.beq k 2161348) (0, 649) (cond (Nat.blt k 2514692) (cond (Nat.blt k 2281796) (cond (Nat.blt k 2276932) (cond (Nat.blt k 2161796) (cond (Nat.beq k 2161540) (0, 1366) (0, 0)) (cond (Nat.beq k 2161796) (0, 201) (cond (Nat.beq k 2276548) (0, 1046) (0, 0)))) (cond (Nat.beq k 2276932) (0, 664) (cond (Nat.blt k 2279236) (cond (Nat.beq k 2276996) (0, 884) (0, 0)) (cond (Nat.beq k 2279236) (0, 1418) ((0, 0)))))) (cond (Nat.beq k 2281796) (0, 513) (cond (Nat.blt k 2502340) (cond (Nat.blt k 2497540) (cond (Nat.beq k 2494788) (0, 825) (0, 0)) (cond (Nat.beq k 2497540) (0, 913) (cond (Nat.beq k 2499588) (0, 960) (0, 0)))) (cond (Nat.beq k 2502340) (0, 1679) (cond (Nat.blt k 2514436) (cond (Nat.beq k 2509636) (0, 1392) (0, 0)) (cond (Nat.beq k 2514436) (0, 5401) ((0, 0)))))))) (cond (Nat.beq k 2514692) (0, 1500) (cond (Nat.blt k 2629636) (cond (Nat.blt k 2521796) (cond (Nat.blt k 2519492) (cond (Nat.beq k 2516740) (0, 1986) (0, 0)) (cond (Nat.beq k 2519492) (0, 1165) (cond (Nat.beq k 2521540) (0, 6132) (0, 0)))) (cond (Nat.beq k 2521796) (0, 235) (cond (Nat.blt k 2615236) (cond (Nat.beq k 2614788) (0, 753) (0, 0)) (cond (Nat.beq k 2615236) (0, 758) ((0, 0)))))) (cond (Nat.beq k 2629636) (0, 1018) (cond (Nat.blt k 2987588) (cond (Nat.blt k 2634692) (cond (Nat.beq k 2634436) (0, 6241) (0, 0)) (cond (Nat.beq k 2634692) (0, 1759) (cond (Nat.beq k 2756996) (0, 688) (0, 0)))) (cond (Nat.beq k 2987588) (0, 1143) (cond (Nat.blt k 2992580) (cond (Nat.beq k 2992196) (0, 509) (0, 0)) (cond (Nat.beq k 2992580) (0, 4633) ((0, 0)))))))))))
private def p3BST_5 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276997) (cond (Nat.blt k 2033797) (cond (Nat.blt k 1791685) (cond (Nat.blt k 1681349) (cond (Nat.blt k 1676293) (cond (Nat.beq k 1673989) (0, 13472) (0, 0)) (cond (Nat.beq k 1676293) (0, 12243) (cond (Nat.beq k 1678789) (0, 1341) (0, 0)))) (cond (Nat.beq k 1681349) (0, 2095) (cond (Nat.blt k 1789189) (cond (Nat.beq k 1772037) (0, 9812) (0, 0)) (cond (Nat.beq k 1789189) (0, 7952) ((0, 0)))))) (cond (Nat.beq k 1791685) (0, 3451) (cond (Nat.blt k 2026885) (cond (Nat.blt k 1799045) (cond (Nat.beq k 1793989) (0, 2955) (0, 0)) (cond (Nat.beq k 1799045) (0, 398) (cond (Nat.beq k 2024389) (0, 1655) (0, 0)))) (cond (Nat.beq k 2026885) (0, 6520) (cond (Nat.blt k 2029445) (cond (Nat.beq k 2029189) (0, 1) (0, 0)) (cond (Nat.beq k 2029445) (0, 3017) ((0, 0)))))))) (cond (Nat.beq k 2033797) (0, 824) (cond (Nat.blt k 2149445) (cond (Nat.blt k 2120133) (cond (Nat.blt k 2038597) (cond (Nat.beq k 2034245) (0, 1695) (0, 0)) (cond (Nat.beq k 2038597) (0, 1244) (cond (Nat.beq k 2039045) (0, 839) (0, 0)))) (cond (Nat.beq k 2120133) (0, 4601) (cond (Nat.blt k 2142085) (cond (Nat.beq k 2137285) (0, 880) (0, 0)) (cond (Nat.beq k 2142085) (0, 953) ((0, 0)))))) (cond (Nat.beq k 2149445) (0, 5366) (cond (Nat.blt k 2159045) (cond (Nat.blt k 2153797) (cond (Nat.beq k 2151941) (0, 1375) (0, 0)) (cond (Nat.beq k 2153797) (0, 668) (cond (Nat.beq k 2154245) (0, 1534) (0, 0)))) (cond (Nat.beq k 2159045) (0, 1016) (cond (Nat.blt k 2276933) (cond (Nat.beq k 2159237) (0, 4716) (0, 0)) (cond (Nat.beq k 2276933) (0, 1547) ((0, 0)))))))))) (cond (Nat.beq k 2276997) (0, 2620) (cond (Nat.blt k 2614789) (cond (Nat.blt k 2502341) (cond (Nat.blt k 2394245) (cond (Nat.blt k 2281797) (cond (Nat.beq k 2279237) (0, 5975) (0, 0)) (cond (Nat.beq k 2281797) (0, 2376) (cond (Nat.beq k 2393797) (0, 457) (0, 0)))) (cond (Nat.beq k 2394245) (0, 1661) (cond (Nat.blt k 2499589) (cond (Nat.beq k 2494789) (0, 797) (0, 0)) (cond (Nat.beq k 2499589) (0, 900) ((0, 0)))))) (cond (Nat.beq k 2502341) (0, 963) (cond (Nat.blt k 2517189) (cond (Nat.blt k 2514437) (cond (Nat.beq k 2507141) (0, 428) (0, 0)) (cond (Nat.beq k 2514437) (0, 4072) (cond (Nat.beq k 2516741) (0, 3142) (0, 0)))) (cond (Nat.beq k 2517189) (0, 715) (cond (Nat.blt k 2521541) (cond (Nat.beq k 2519493) (0, 972) (0, 0)) (cond (Nat.beq k 2521541) (0, 422) ((0, 0)))))))) (cond (Nat.beq k 2614789) (0, 407) (cond (Nat.blt k 2641797) (cond (Nat.blt k 2632389) (cond (Nat.blt k 2620037) (cond (Nat.beq k 2615237) (0, 1770) (0, 0)) (cond (Nat.beq k 2620037) (0, 2164) (cond (Nat.beq k 2629637) (0, 4232) (0, 0)))) (cond (Nat.beq k 2632389) (0, 996) (cond (Nat.blt k 2637189) (cond (Nat.beq k 2634437) (0, 5447) (0, 0)) (cond (Nat.beq k 2637189) (0, 605) ((0, 0)))))) (cond (Nat.beq k 2641797) (0, 365) (cond (Nat.blt k 2987589) (cond (Nat.blt k 2968133) (cond (Nat.beq k 2967685) (0, 505) (0, 0)) (cond (Nat.beq k 2968133) (0, 1243) ((0, 0)))) (cond (Nat.beq k 2987589) (0, 1027) (cond (Nat.blt k 3002181) (cond (Nat.beq k 2989893) (0, 716) (0, 0)) (cond (Nat.beq k 3002181) (0, 3394) ((0, 0)))))))))))
private def p3BST_6 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279238) (cond (Nat.blt k 2039046) (cond (Nat.blt k 1799046) (cond (Nat.blt k 1772038) (cond (Nat.blt k 1676486) (cond (Nat.beq k 1673990) (0, 2320) (0, 0)) (cond (Nat.beq k 1676486) (0, 1191) (cond (Nat.beq k 1678790) (0, 6961) (0, 0)))) (cond (Nat.beq k 1772038) (0, 1324) (cond (Nat.blt k 1793990) (cond (Nat.beq k 1791686) (0, 654) (0, 0)) (cond (Nat.beq k 1793990) (0, 10043) ((0, 0)))))) (cond (Nat.beq k 1799046) (0, 622) (cond (Nat.blt k 2029190) (cond (Nat.blt k 2026886) (cond (Nat.beq k 2022086) (0, 4304) (0, 0)) (cond (Nat.beq k 2026886) (0, 4628) ((0, 0)))) (cond (Nat.beq k 2029190) (0, 4122) (cond (Nat.blt k 2038598) (cond (Nat.beq k 2034246) (0, 2287) (0, 0)) (cond (Nat.beq k 2038598) (0, 1467) ((0, 0)))))))) (cond (Nat.beq k 2039046) (0, 2892) (cond (Nat.blt k 2159046) (cond (Nat.blt k 2146886) (cond (Nat.blt k 2124934) (cond (Nat.beq k 2041350) (0, 597) (0, 0)) (cond (Nat.beq k 2124934) (0, 7510) (cond (Nat.beq k 2142086) (0, 7944) (0, 0)))) (cond (Nat.beq k 2146886) (0, 3215) (cond (Nat.blt k 2154246) (cond (Nat.beq k 2151942) (0, 1774) (0, 0)) (cond (Nat.beq k 2154246) (0, 1163) ((0, 0)))))) (cond (Nat.beq k 2159046) (0, 1460) (cond (Nat.blt k 2276998) (cond (Nat.blt k 2276934) (cond (Nat.beq k 2161350) (0, 271) (0, 0)) (cond (Nat.beq k 2276934) (0, 10725) ((0, 0)))) (cond (Nat.beq k 2276998) (0, 1413) (cond (Nat.blt k 2279046) (cond (Nat.beq k 2278598) (0, 355) (0, 0)) (cond (Nat.beq k 2279046) (0, 1557) ((0, 0)))))))))) (cond (Nat.beq k 2279238) (0, 8803) (cond (Nat.blt k 2620038) (cond (Nat.blt k 2507142) (cond (Nat.blt k 2494982) (cond (Nat.blt k 2394246) (cond (Nat.beq k 2281798) (0, 508) (0, 0)) (cond (Nat.beq k 2394246) (0, 1077) (cond (Nat.beq k 2394630) (0, 3885) (0, 0)))) (cond (Nat.beq k 2494982) (0, 3901) (cond (Nat.blt k 2502342) (cond (Nat.beq k 2499590) (0, 809) (0, 0)) (cond (Nat.beq k 2502342) (0, 3605) ((0, 0)))))) (cond (Nat.beq k 2507142) (0, 4273) (cond (Nat.blt k 2519494) (cond (Nat.blt k 2517190) (cond (Nat.beq k 2514438) (0, 3427) (0, 0)) (cond (Nat.beq k 2517190) (0, 724) ((0, 0)))) (cond (Nat.beq k 2519494) (0, 1172) (cond (Nat.blt k 2615238) (cond (Nat.beq k 2521542) (0, 1607) (0, 0)) (cond (Nat.beq k 2615238) (0, 2741) ((0, 0)))))))) (cond (Nat.beq k 2620038) (26, 3578) (cond (Nat.blt k 2967686) (cond (Nat.blt k 2639238) (cond (Nat.blt k 2634438) (cond (Nat.beq k 2632390) (0, 893) (0, 0)) (cond (Nat.beq k 2634438) (0, 939) (cond (Nat.beq k 2637190) (0, 1107) (0, 0)))) (cond (Nat.beq k 2639238) (0, 738) (cond (Nat.blt k 2874694) (cond (Nat.beq k 2639494) (0, 6699) (0, 0)) (cond (Nat.beq k 2874694) (0, 9467) ((0, 0)))))) (cond (Nat.beq k 2967686) (0, 995) (cond (Nat.blt k 2987590) (cond (Nat.blt k 2987334) (cond (Nat.beq k 2968134) (0, 4068) (0, 0)) (cond (Nat.beq k 2987334) (0, 6241) ((0, 0)))) (cond (Nat.beq k 2987590) (0, 704) (cond (Nat.blt k 3002182) (cond (Nat.beq k 2996998) (0, 604) (0, 0)) (cond (Nat.beq k 3002182) (0, 6016) ((0, 0)))))))))))
private def p3BST_7 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279431) (cond (Nat.blt k 2124935) (cond (Nat.blt k 1799047) (cond (Nat.blt k 1681095) (cond (Nat.blt k 1676487) (cond (Nat.beq k 1671495) (0, 650) (0, 0)) (cond (Nat.beq k 1676487) (0, 2417) (cond (Nat.beq k 1678791) (0, 5071) (0, 0)))) (cond (Nat.beq k 1681095) (0, 418) (cond (Nat.blt k 1793991) (cond (Nat.beq k 1791687) (0, 3954) (0, 0)) (cond (Nat.beq k 1793991) (0, 671) ((0, 0)))))) (cond (Nat.beq k 1799047) (0, 1469) (cond (Nat.blt k 2034247) (cond (Nat.blt k 2029191) (cond (Nat.beq k 2026887) (0, 8545) (0, 0)) (cond (Nat.beq k 2029191) (0, 1169) ((0, 0)))) (cond (Nat.beq k 2034247) (0, 806) (cond (Nat.blt k 2039047) (cond (Nat.beq k 2038599) (0, 789) (0, 0)) (cond (Nat.beq k 2039047) (0, 2118) ((0, 0)))))))) (cond (Nat.beq k 2124935) (0, 1099) (cond (Nat.blt k 2159047) (cond (Nat.blt k 2146887) (cond (Nat.blt k 2144583) (cond (Nat.beq k 2142087) (0, 4356) (0, 0)) (cond (Nat.beq k 2144583) (0, 889) ((0, 0)))) (cond (Nat.beq k 2146887) (0, 6719) (cond (Nat.blt k 2154247) (cond (Nat.beq k 2151943) (8, 1806) (0, 0)) (cond (Nat.beq k 2154247) (0, 834) ((0, 0)))))) (cond (Nat.beq k 2159047) (0, 1908) (cond (Nat.blt k 2276935) (cond (Nat.blt k 2276743) (cond (Nat.beq k 2276295) (0, 870) (0, 0)) (cond (Nat.beq k 2276743) (0, 783) ((0, 0)))) (cond (Nat.beq k 2276935) (0, 3910) (cond (Nat.blt k 2279047) (cond (Nat.beq k 2278599) (0, 330) (0, 0)) (cond (Nat.beq k 2279047) (0, 1611) ((0, 0)))))))))) (cond (Nat.beq k 2279431) (0, 1516) (cond (Nat.blt k 2615239) (cond (Nat.blt k 2507143) (cond (Nat.blt k 2494983) (cond (Nat.blt k 2394247) (cond (Nat.beq k 2281799) (0, 5137) (0, 0)) (cond (Nat.beq k 2394247) (0, 768) (cond (Nat.beq k 2394631) (0, 729) (0, 0)))) (cond (Nat.beq k 2494983) (0, 442) (cond (Nat.blt k 2500039) (cond (Nat.beq k 2499591) (0, 802) (0, 0)) (cond (Nat.beq k 2500039) (0, 1490) ((0, 0)))))) (cond (Nat.beq k 2507143) (0, 7840) (cond (Nat.blt k 2519495) (cond (Nat.blt k 2512135) (cond (Nat.beq k 2511943) (0, 8312) (0, 0)) (cond (Nat.beq k 2512135) (0, 5372) ((0, 0)))) (cond (Nat.beq k 2519495) (0, 1417) (cond (Nat.blt k 2521991) (cond (Nat.beq k 2521543) (0, 2976) (0, 0)) (cond (Nat.beq k 2521991) (0, 1405) ((0, 0)))))))) (cond (Nat.beq k 2615239) (0, 1339) (cond (Nat.blt k 2759495) (cond (Nat.blt k 2634439) (cond (Nat.blt k 2624839) (cond (Nat.beq k 2620039) (0, 731) (0, 0)) (cond (Nat.beq k 2624839) (0, 2820) ((0, 0)))) (cond (Nat.beq k 2634439) (0, 1489) (cond (Nat.blt k 2639239) (cond (Nat.beq k 2637191) (0, 846) (0, 0)) (cond (Nat.beq k 2639239) (0, 3809) ((0, 0)))))) (cond (Nat.beq k 2759495) (0, 2499) (cond (Nat.blt k 2987591) (cond (Nat.blt k 2987335) (cond (Nat.beq k 2968135) (0, 1795) (0, 0)) (cond (Nat.beq k 2987335) (0, 3905) ((0, 0)))) (cond (Nat.beq k 2987591) (0, 834) (cond (Nat.blt k 3002183) (cond (Nat.beq k 2987783) (0, 337) (0, 0)) (cond (Nat.beq k 3002183) (0, 3671) ((0, 0)))))))))))
private def p3BST_8 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279432) (cond (Nat.blt k 2029384) (cond (Nat.blt k 1791496) (cond (Nat.blt k 1676488) (cond (Nat.blt k 1671496) (cond (Nat.beq k 1668744) (0, 15106) (0, 0)) (cond (Nat.beq k 1671496) (0, 1455) ((0, 0)))) (cond (Nat.beq k 1676488) (0, 4905) (cond (Nat.blt k 1681288) (cond (Nat.beq k 1678792) (0, 5971) (0, 0)) (cond (Nat.beq k 1681288) (0, 2331) ((0, 0)))))) (cond (Nat.beq k 1791496) (0, 1275) (cond (Nat.blt k 1801096) (cond (Nat.blt k 1798792) (cond (Nat.beq k 1791688) (0, 4178) (0, 0)) (cond (Nat.beq k 1798792) (0, 832) ((0, 0)))) (cond (Nat.beq k 1801096) (0, 1824) (cond (Nat.blt k 2026888) (cond (Nat.beq k 1916488) (0, 755) (0, 0)) (cond (Nat.beq k 2026888) (0, 1286) ((0, 0)))))))) (cond (Nat.beq k 2029384) (0, 3479) (cond (Nat.blt k 2161544) (cond (Nat.blt k 2146888) (cond (Nat.blt k 2144584) (cond (Nat.beq k 2039048) (0, 1159) (0, 0)) (cond (Nat.beq k 2144584) (0, 1418) ((0, 0)))) (cond (Nat.beq k 2146888) (0, 1737) (cond (Nat.blt k 2159048) (cond (Nat.beq k 2151944) (0, 2838) (0, 0)) (cond (Nat.beq k 2159048) (0, 1803) ((0, 0)))))) (cond (Nat.beq k 2161544) (0, 931) (cond (Nat.blt k 2276296) (cond (Nat.blt k 2161800) (cond (Nat.beq k 2161736) (0, 1525) (0, 0)) (cond (Nat.beq k 2161800) (0, 684) ((0, 0)))) (cond (Nat.beq k 2276296) (0, 1025) (cond (Nat.blt k 2279048) (cond (Nat.beq k 2276744) (0, 1234) (0, 0)) (cond (Nat.beq k 2279048) (0, 1385) ((0, 0)))))))))) (cond (Nat.beq k 2279432) (0, 668) (cond (Nat.blt k 2521992) (cond (Nat.blt k 2504392) (cond (Nat.blt k 2477832) (cond (Nat.blt k 2394632) (cond (Nat.beq k 2281800) (0, 270) (0, 0)) (cond (Nat.beq k 2394632) (0, 3346) ((0, 0)))) (cond (Nat.beq k 2477832) (0, 5012) (cond (Nat.blt k 2500040) (cond (Nat.beq k 2494984) (0, 1038) (0, 0)) (cond (Nat.beq k 2500040) (0, 2902) ((0, 0)))))) (cond (Nat.beq k 2504392) (0, 1226) (cond (Nat.blt k 2509832) (cond (Nat.blt k 2509192) (cond (Nat.beq k 2507144) (0, 617) (0, 0)) (cond (Nat.beq k 2509192) (0, 1455) ((0, 0)))) (cond (Nat.beq k 2509832) (0, 1994) (cond (Nat.blt k 2519496) (cond (Nat.beq k 2519240) (0, 4906) (0, 0)) (cond (Nat.beq k 2519496) (0, 1088) ((0, 0)))))))) (cond (Nat.beq k 2521992) (0, 2104) (cond (Nat.blt k 2968136) (cond (Nat.blt k 2637192) (cond (Nat.blt k 2624840) (cond (Nat.beq k 2620040) (0, 893) (0, 0)) (cond (Nat.beq k 2624840) (0, 2300) ((0, 0)))) (cond (Nat.beq k 2637192) (0, 1085) (cond (Nat.blt k 2757192) (cond (Nat.beq k 2639240) (0, 3361) (0, 0)) (cond (Nat.beq k 2757192) (0, 863) ((0, 0)))))) (cond (Nat.beq k 2968136) (0, 400) (cond (Nat.blt k 3001800) (cond (Nat.blt k 2987784) (cond (Nat.beq k 2987336) (0, 1121) (0, 0)) (cond (Nat.beq k 2987784) (0, 556) ((0, 0)))) (cond (Nat.beq k 3001800) (0, 326) (cond (Nat.beq k 3002184) (0, 537) (0, 0)))))))))
private def p3BST_9 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276297) (cond (Nat.blt k 2029385) (cond (Nat.blt k 1788745) (cond (Nat.blt k 1676297) (cond (Nat.blt k 1668745) (cond (Nat.beq k 1666441) (0, 1286) (0, 0)) (cond (Nat.beq k 1668745) (0, 17756) ((0, 0)))) (cond (Nat.beq k 1676297) (0, 9774) (cond (Nat.blt k 1681289) (cond (Nat.beq k 1676489) (0, 3041) (0, 0)) (cond (Nat.beq k 1681289) (0, 1644) ((0, 0)))))) (cond (Nat.beq k 1788745) (0, 984) (cond (Nat.blt k 1801289) (cond (Nat.blt k 1798793) (cond (Nat.beq k 1789193) (27, 10295) (0, 0)) (cond (Nat.beq k 1798793) (0, 1597) ((0, 0)))) (cond (Nat.beq k 1801289) (0, 668) (cond (Nat.blt k 2024393) (cond (Nat.beq k 1916489) (0, 1539) (0, 0)) (cond (Nat.beq k 2024393) (0, 9334) ((0, 0)))))))) (cond (Nat.beq k 2029385) (0, 534) (cond (Nat.blt k 2149385) (cond (Nat.blt k 2039049) (cond (Nat.blt k 2036745) (cond (Nat.beq k 2033993) (0, 3117) (0, 0)) (cond (Nat.beq k 2036745) (0, 3775) ((0, 0)))) (cond (Nat.beq k 2039049) (0, 1577) (cond (Nat.blt k 2146889) (cond (Nat.beq k 2144585) (0, 4064) (0, 0)) (cond (Nat.beq k 2146889) (0, 8814) ((0, 0)))))) (cond (Nat.beq k 2149385) (0, 3717) (cond (Nat.blt k 2156745) (cond (Nat.blt k 2151945) (cond (Nat.beq k 2151689) (0, 1313) (0, 0)) (cond (Nat.beq k 2151945) (0, 2147) ((0, 0)))) (cond (Nat.beq k 2156745) (0, 2026) (cond (Nat.blt k 2161545) (cond (Nat.beq k 2159049) (0, 1498) (0, 0)) (cond (Nat.beq k 2161545) (0, 443) ((0, 0)))))))))) (cond (Nat.beq k 2276297) (0, 1076) (cond (Nat.blt k 2516745) (cond (Nat.blt k 2497481) (cond (Nat.blt k 2279433) (cond (Nat.blt k 2279049) (cond (Nat.beq k 2276745) (0, 1039) (0, 0)) (cond (Nat.beq k 2279049) (0, 1574) ((0, 0)))) (cond (Nat.beq k 2279433) (0, 5479) (cond (Nat.blt k 2494985) (cond (Nat.beq k 2394633) (0, 421) (0, 0)) (cond (Nat.beq k 2494985) (0, 6664) ((0, 0)))))) (cond (Nat.beq k 2497481) (0, 940) (cond (Nat.blt k 2509193) (cond (Nat.blt k 2504841) (cond (Nat.beq k 2504393) (0, 2511) (0, 0)) (cond (Nat.beq k 2504841) (0, 2680) ((0, 0)))) (cond (Nat.beq k 2509193) (0, 1750) (cond (Nat.blt k 2514633) (cond (Nat.beq k 2511945) (0, 5897) (0, 0)) (cond (Nat.beq k 2514633) (0, 1812) ((0, 0)))))))) (cond (Nat.beq k 2516745) (0, 2001) (cond (Nat.blt k 2639241) (cond (Nat.blt k 2624841) (cond (Nat.blt k 2620041) (cond (Nat.beq k 2519497) (0, 1215) (0, 0)) (cond (Nat.beq k 2620041) (0, 389) ((0, 0)))) (cond (Nat.beq k 2624841) (23, 7572) (cond (Nat.blt k 2637193) (cond (Nat.beq k 2629641) (0, 4087) (0, 0)) (cond (Nat.beq k 2637193) (0, 1008) ((0, 0)))))) (cond (Nat.beq k 2639241) (0, 2637) (cond (Nat.blt k 2987337) (cond (Nat.blt k 2874441) (cond (Nat.beq k 2641993) (0, 519) (0, 0)) (cond (Nat.beq k 2874441) (0, 3960) ((0, 0)))) (cond (Nat.beq k 2987337) (0, 2434) (cond (Nat.blt k 2990089) (cond (Nat.beq k 2987785) (0, 626) (0, 0)) (cond (Nat.beq k 2990089) (0, 787) ((0, 0)))))))))))
private def p3BST_10 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276298) (cond (Nat.blt k 2034186) (cond (Nat.blt k 1789194) (cond (Nat.blt k 1673994) (cond (Nat.blt k 1673546) (cond (Nat.beq k 1666442) (0, 5641) (0, 0)) (cond (Nat.beq k 1673546) (0, 714) ((0, 0)))) (cond (Nat.beq k 1673994) (0, 3074) (cond (Nat.blt k 1681290) (cond (Nat.beq k 1676298) (0, 4888) (0, 0)) (cond (Nat.beq k 1681290) (0, 933) ((0, 0)))))) (cond (Nat.beq k 1789194) (0, 10681) (cond (Nat.blt k 2029386) (cond (Nat.blt k 1916490) (cond (Nat.beq k 1801290) (0, 891) (0, 0)) (cond (Nat.beq k 1916490) (0, 1917) ((0, 0)))) (cond (Nat.beq k 2029386) (0, 5250) (cond (Nat.beq k 2031690) (0, 4818) (0, 0)))))) (cond (Nat.beq k 2034186) (0, 1779) (cond (Nat.blt k 2151690) (cond (Nat.blt k 2144586) (cond (Nat.blt k 2134538) (cond (Nat.beq k 2036746) (0, 5785) (0, 0)) (cond (Nat.beq k 2134538) (0, 2457) ((0, 0)))) (cond (Nat.beq k 2144586) (0, 6250) (cond (Nat.blt k 2149386) (cond (Nat.beq k 2147082) (0, 4065) (0, 0)) (cond (Nat.beq k 2149386) (0, 828) ((0, 0)))))) (cond (Nat.beq k 2151690) (0, 1859) (cond (Nat.blt k 2156746) (cond (Nat.blt k 2154442) (cond (Nat.beq k 2151946) (0, 2790) (0, 0)) (cond (Nat.beq k 2154442) (0, 382) ((0, 0)))) (cond (Nat.beq k 2156746) (0, 1611) (cond (Nat.beq k 2161546) (0, 766) (0, 0)))))))) (cond (Nat.beq k 2276298) (0, 773) (cond (Nat.blt k 2514442) (cond (Nat.blt k 2497482) (cond (Nat.blt k 2279434) (cond (Nat.blt k 2279242) (cond (Nat.beq k 2276746) (0, 1450) (0, 0)) (cond (Nat.beq k 2279242) (0, 1325) ((0, 0)))) (cond (Nat.beq k 2279434) (0, 1940) (cond (Nat.blt k 2492682) (cond (Nat.beq k 2399498) (0, 2562) (0, 0)) (cond (Nat.beq k 2492682) (0, 812) ((0, 0)))))) (cond (Nat.beq k 2497482) (0, 770) (cond (Nat.blt k 2511946) (cond (Nat.blt k 2509194) (cond (Nat.beq k 2504842) (0, 2793) (0, 0)) (cond (Nat.beq k 2509194) (0, 2354) ((0, 0)))) (cond (Nat.beq k 2511946) (0, 754) (cond (Nat.beq k 2513994) (0, 3236) (0, 0)))))) (cond (Nat.beq k 2514442) (0, 1378) (cond (Nat.blt k 2629642) (cond (Nat.blt k 2517130) (cond (Nat.blt k 2516746) (cond (Nat.beq k 2514634) (28, 5639) (0, 0)) (cond (Nat.beq k 2516746) (0, 9379) ((0, 0)))) (cond (Nat.beq k 2517130) (0, 1849) (cond (Nat.blt k 2624842) (cond (Nat.beq k 2519498) (0, 5781) (0, 0)) (cond (Nat.beq k 2624842) (0, 788) ((0, 0)))))) (cond (Nat.beq k 2629642) (0, 771) (cond (Nat.blt k 2874890) (cond (Nat.blt k 2639690) (cond (Nat.beq k 2637194) (0, 2031) (0, 0)) (cond (Nat.beq k 2639690) (0, 1309) ((0, 0)))) (cond (Nat.beq k 2874890) (0, 1831) (cond (Nat.beq k 2987786) (0, 729) (0, 0)))))))))
private def p3BST_11 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161547) (cond (Nat.blt k 2034187) (cond (Nat.blt k 1789195) (cond (Nat.blt k 1673547) (cond (Nat.blt k 1671243) (cond (Nat.beq k 1666443) (0, 2013) (0, 0)) (cond (Nat.beq k 1671243) (0, 6933) ((0, 0)))) (cond (Nat.beq k 1673547) (0, 3764) (cond (Nat.blt k 1681291) (cond (Nat.beq k 1673995) (0, 4764) (0, 0)) (cond (Nat.beq k 1681291) (0, 1094) ((0, 0)))))) (cond (Nat.beq k 1789195) (0, 2121) (cond (Nat.blt k 1916491) (cond (Nat.blt k 1801291) (cond (Nat.beq k 1793995) (0, 1885) (0, 0)) (cond (Nat.beq k 1801291) (0, 371) ((0, 0)))) (cond (Nat.beq k 1916491) (0, 2316) (cond (Nat.blt k 2029387) (cond (Nat.beq k 2029195) (0, 1) (0, 0)) (cond (Nat.beq k 2029387) (0, 2739) ((0, 0)))))))) (cond (Nat.beq k 2034187) (0, 1675) (cond (Nat.blt k 2149387) (cond (Nat.blt k 2134539) (cond (Nat.blt k 2041547) (cond (Nat.beq k 2038795) (0, 2525) (0, 0)) (cond (Nat.beq k 2041547) (0, 678) ((0, 0)))) (cond (Nat.beq k 2134539) (0, 9286) (cond (Nat.blt k 2147083) (cond (Nat.beq k 2142091) (0, 1894) (0, 0)) (cond (Nat.beq k 2147083) (0, 1858) ((0, 0)))))) (cond (Nat.beq k 2149387) (0, 7727) (cond (Nat.blt k 2154443) (cond (Nat.blt k 2154187) (cond (Nat.beq k 2151691) (0, 1573) (0, 0)) (cond (Nat.beq k 2154187) (0, 893) ((0, 0)))) (cond (Nat.beq k 2154443) (0, 372) (cond (Nat.beq k 2156747) (0, 1196) (0, 0)))))))) (cond (Nat.beq k 2161547) (0, 1343) (cond (Nat.blt k 2514443) (cond (Nat.blt k 2497483) (cond (Nat.blt k 2276939) (cond (Nat.blt k 2276747) (cond (Nat.beq k 2276491) (0, 1435) (0, 0)) (cond (Nat.beq k 2276747) (0, 2220) ((0, 0)))) (cond (Nat.beq k 2276939) (0, 3312) (cond (Nat.blt k 2394443) (cond (Nat.beq k 2279243) (0, 3349) (0, 0)) (cond (Nat.beq k 2394443) (0, 822) ((0, 0)))))) (cond (Nat.beq k 2497483) (0, 2481) (cond (Nat.blt k 2509643) (cond (Nat.blt k 2509195) (cond (Nat.beq k 2499787) (0, 2257) (0, 0)) (cond (Nat.beq k 2509195) (0, 839) ((0, 0)))) (cond (Nat.beq k 2509643) (0, 4753) (cond (Nat.beq k 2513995) (0, 1461) (0, 0)))))) (cond (Nat.beq k 2514443) (0, 8389) (cond (Nat.blt k 2624843) (cond (Nat.blt k 2519499) (cond (Nat.blt k 2517131) (cond (Nat.beq k 2516747) (0, 2375) (0, 0)) (cond (Nat.beq k 2517131) (0, 3350) ((0, 0)))) (cond (Nat.beq k 2519499) (0, 519) (cond (Nat.blt k 2615179) (cond (Nat.beq k 2521547) (0, 1027) (0, 0)) (cond (Nat.beq k 2615179) (0, 26) ((0, 0)))))) (cond (Nat.beq k 2624843) (0, 358) (cond (Nat.blt k 2987787) (cond (Nat.blt k 2634443) (cond (Nat.beq k 2629643) (0, 4999) (0, 0)) (cond (Nat.beq k 2634443) (0, 5447) ((0, 0)))) (cond (Nat.beq k 2987787) (0, 869) (cond (Nat.beq k 2992587) (0, 6155) (0, 0)))))))))
private def p3BST_12 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276492) (cond (Nat.blt k 2036492) (cond (Nat.blt k 1791692) (cond (Nat.blt k 1673996) (cond (Nat.blt k 1671244) (cond (Nat.beq k 1666444) (0, 3670) (0, 0)) (cond (Nat.beq k 1671244) (0, 1207) ((0, 0)))) (cond (Nat.beq k 1673996) (0, 1730) (cond (Nat.blt k 1791244) (cond (Nat.beq k 1678796) (0, 1127) (0, 0)) (cond (Nat.beq k 1791244) (0, 7083) ((0, 0)))))) (cond (Nat.beq k 1791692) (0, 848) (cond (Nat.blt k 2026444) (cond (Nat.blt k 1801292) (cond (Nat.beq k 1793996) (0, 2137) (0, 0)) (cond (Nat.beq k 1801292) (0, 282) ((0, 0)))) (cond (Nat.beq k 2026444) (0, 809) (cond (Nat.blt k 2034188) (cond (Nat.beq k 2026892) (0, 5262) (0, 0)) (cond (Nat.beq k 2034188) (0, 1650) ((0, 0)))))))) (cond (Nat.beq k 2036492) (0, 1369) (cond (Nat.blt k 2147084) (cond (Nat.blt k 2041548) (cond (Nat.blt k 2039244) (cond (Nat.beq k 2038988) (0, 773) (0, 0)) (cond (Nat.beq k 2039244) (0, 267) ((0, 0)))) (cond (Nat.beq k 2041548) (0, 4449) (cond (Nat.blt k 2142092) (cond (Nat.beq k 2139340) (0, 11662) (0, 0)) (cond (Nat.beq k 2142092) (0, 759) ((0, 0)))))) (cond (Nat.beq k 2147084) (0, 7529) (cond (Nat.blt k 2154188) (cond (Nat.blt k 2151884) (cond (Nat.beq k 2149388) (0, 8536) (0, 0)) (cond (Nat.beq k 2151884) (0, 935) ((0, 0)))) (cond (Nat.beq k 2154188) (0, 795) (cond (Nat.blt k 2161548) (cond (Nat.beq k 2154444) (0, 2855) (0, 0)) (cond (Nat.beq k 2161548) (0, 1534) ((0, 0)))))))))) (cond (Nat.beq k 2276492) (0, 991) (cond (Nat.blt k 2517196) (cond (Nat.blt k 2507340) (cond (Nat.blt k 2279244) (cond (Nat.blt k 2276940) (cond (Nat.beq k 2276748) (0, 1534) (0, 0)) (cond (Nat.beq k 2276940) (0, 607) ((0, 0)))) (cond (Nat.beq k 2279244) (0, 1145) (cond (Nat.blt k 2499980) (cond (Nat.beq k 2497484) (0, 4784) (0, 0)) (cond (Nat.beq k 2499980) (0, 1101) ((0, 0)))))) (cond (Nat.beq k 2507340) (0, 717) (cond (Nat.blt k 2514444) (cond (Nat.blt k 2513996) (cond (Nat.beq k 2509644) (0, 1381) (0, 0)) (cond (Nat.beq k 2513996) (0, 3512) ((0, 0)))) (cond (Nat.beq k 2514444) (0, 3087) (cond (Nat.blt k 2517132) (cond (Nat.beq k 2516748) (0, 5014) (0, 0)) (cond (Nat.beq k 2517132) (5, 2696) ((0, 0)))))))) (cond (Nat.beq k 2517196) (0, 2685) (cond (Nat.blt k 2634444) (cond (Nat.blt k 2615180) (cond (Nat.blt k 2521932) (cond (Nat.beq k 2521548) (0, 695) (0, 0)) (cond (Nat.beq k 2521932) (0, 9531) ((0, 0)))) (cond (Nat.beq k 2615180) (0, 521) (cond (Nat.blt k 2629644) (cond (Nat.beq k 2622540) (0, 5081) (0, 0)) (cond (Nat.beq k 2629644) (0, 1181) ((0, 0)))))) (cond (Nat.beq k 2634444) (0, 11458) (cond (Nat.blt k 2987532) (cond (Nat.blt k 2970636) (cond (Nat.beq k 2757388) (0, 1411) (0, 0)) (cond (Nat.beq k 2970636) (0, 3464) ((0, 0)))) (cond (Nat.beq k 2987532) (0, 597) (cond (Nat.blt k 2992588) (cond (Nat.beq k 2987788) (0, 285) (0, 0)) (cond (Nat.beq k 2992588) (0, 5508) ((0, 0)))))))))))
private def p3BST_13 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276493) (cond (Nat.blt k 2039245) (cond (Nat.blt k 1793997) (cond (Nat.blt k 1676493) (cond (Nat.blt k 1673997) (cond (Nat.beq k 1671245) (0, 13190) (0, 0)) (cond (Nat.beq k 1673997) (0, 1579) (cond (Nat.beq k 1676045) (0, 3545) (0, 0)))) (cond (Nat.beq k 1676493) (0, 1526) (cond (Nat.blt k 1791245) (cond (Nat.beq k 1678797) (0, 6694) (0, 0)) (cond (Nat.beq k 1791245) (0, 9513) ((0, 0)))))) (cond (Nat.beq k 1793997) (0, 4094) (cond (Nat.blt k 2026893) (cond (Nat.blt k 2024141) (cond (Nat.beq k 1798989) (0, 1459) (0, 0)) (cond (Nat.beq k 2024141) (0, 2684) ((0, 0)))) (cond (Nat.beq k 2026893) (0, 5691) (cond (Nat.blt k 2038989) (cond (Nat.beq k 2034189) (0, 1416) (0, 0)) (cond (Nat.beq k 2038989) (0, 1943) ((0, 0)))))))) (cond (Nat.beq k 2039245) (0, 1064) (cond (Nat.blt k 2154189) (cond (Nat.blt k 2146893) (cond (Nat.blt k 2139341) (cond (Nat.beq k 2137037) (0, 2866) (0, 0)) (cond (Nat.beq k 2139341) (0, 12144) ((0, 0)))) (cond (Nat.beq k 2146893) (0, 8917) (cond (Nat.blt k 2151885) (cond (Nat.beq k 2147085) (0, 2732) (0, 0)) (cond (Nat.beq k 2151885) (0, 1189) ((0, 0)))))) (cond (Nat.beq k 2154189) (0, 1385) (cond (Nat.blt k 2159245) (cond (Nat.blt k 2158989) (cond (Nat.beq k 2156493) (0, 1654) (0, 0)) (cond (Nat.beq k 2158989) (0, 387) ((0, 0)))) (cond (Nat.beq k 2159245) (0, 3834) (cond (Nat.blt k 2161549) (cond (Nat.beq k 2161293) (0, 202) (0, 0)) (cond (Nat.beq k 2161549) (0, 1405) ((0, 0)))))))))) (cond (Nat.beq k 2276493) (0, 1551) (cond (Nat.blt k 2521933) (cond (Nat.blt k 2507341) (cond (Nat.blt k 2394637) (cond (Nat.blt k 2279245) (cond (Nat.beq k 2276941) (0, 3518) (0, 0)) (cond (Nat.beq k 2279245) (0, 9710) ((0, 0)))) (cond (Nat.beq k 2394637) (0, 3838) (cond (Nat.blt k 2499981) (cond (Nat.beq k 2494989) (0, 2848) (0, 0)) (cond (Nat.beq k 2499981) (0, 2792) ((0, 0)))))) (cond (Nat.beq k 2507341) (0, 832) (cond (Nat.blt k 2517133) (cond (Nat.blt k 2514445) (cond (Nat.beq k 2513997) (0, 907) (0, 0)) (cond (Nat.beq k 2514445) (0, 7192) ((0, 0)))) (cond (Nat.beq k 2517133) (0, 3481) (cond (Nat.blt k 2521549) (cond (Nat.beq k 2517197) (0, 2235) (0, 0)) (cond (Nat.beq k 2521549) (0, 403) ((0, 0)))))))) (cond (Nat.beq k 2521933) (0, 682) (cond (Nat.blt k 2968077) (cond (Nat.blt k 2634445) (cond (Nat.blt k 2629645) (cond (Nat.beq k 2615181) (0, 3727) (0, 0)) (cond (Nat.beq k 2629645) (0, 2136) ((0, 0)))) (cond (Nat.beq k 2634445) (0, 984) (cond (Nat.blt k 2642189) (cond (Nat.beq k 2639245) (0, 1137) (0, 0)) (cond (Nat.beq k 2642189) (0, 1058) ((0, 0)))))) (cond (Nat.beq k 2968077) (0, 2108) (cond (Nat.blt k 2987533) (cond (Nat.blt k 2987341) (cond (Nat.beq k 2986893) (0, 2033) (0, 0)) (cond (Nat.beq k 2987341) (0, 8135) ((0, 0)))) (cond (Nat.beq k 2987533) (0, 3648) (cond (Nat.blt k 3002445) (cond (Nat.beq k 3002189) (0, 4082) (0, 0)) (cond (Nat.beq k 3002445) (0, 654) ((0, 0)))))))))))
private def p3BST_14 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279246) (cond (Nat.blt k 2144142) (cond (Nat.blt k 2024142) (cond (Nat.blt k 1678798) (cond (Nat.blt k 1676046) (cond (Nat.beq k 1671246) (0, 1617) (0, 0)) (cond (Nat.beq k 1676046) (0, 6780) (cond (Nat.beq k 1676494) (0, 2760) (0, 0)))) (cond (Nat.beq k 1678798) (0, 7002) (cond (Nat.blt k 1791694) (cond (Nat.beq k 1791246) (0, 1001) (0, 0)) (cond (Nat.beq k 1791694) (0, 934) ((0, 0)))))) (cond (Nat.beq k 2024142) (0, 2569) (cond (Nat.blt k 2038990) (cond (Nat.blt k 2031886) (cond (Nat.beq k 2026894) (0, 2303) (0, 0)) (cond (Nat.beq k 2031886) (0, 771) ((0, 0)))) (cond (Nat.beq k 2038990) (0, 1188) (cond (Nat.blt k 2137038) (cond (Nat.beq k 2041294) (0, 1176) (0, 0)) (cond (Nat.beq k 2137038) (0, 1180) ((0, 0)))))))) (cond (Nat.beq k 2144142) (0, 5907) (cond (Nat.blt k 2159246) (cond (Nat.blt k 2154190) (cond (Nat.blt k 2146894) (cond (Nat.beq k 2144590) (0, 1600) (0, 0)) (cond (Nat.beq k 2146894) (0, 2716) (cond (Nat.beq k 2151886) (0, 2560) (0, 0)))) (cond (Nat.beq k 2154190) (0, 1193) (cond (Nat.blt k 2158990) (cond (Nat.beq k 2156686) (0, 935) (0, 0)) (cond (Nat.beq k 2158990) (0, 1669) ((0, 0)))))) (cond (Nat.beq k 2159246) (0, 4757) (cond (Nat.blt k 2276494) (cond (Nat.blt k 2161550) (cond (Nat.beq k 2161294) (0, 909) (0, 0)) (cond (Nat.beq k 2161550) (0, 248) ((0, 0)))) (cond (Nat.beq k 2276494) (0, 981) (cond (Nat.blt k 2278990) (cond (Nat.beq k 2276942) (0, 4275) (0, 0)) (cond (Nat.beq k 2278990) (0, 833) ((0, 0)))))))))) (cond (Nat.beq k 2279246) (0, 7284) (cond (Nat.blt k 2627342) (cond (Nat.blt k 2514190) (cond (Nat.blt k 2502286) (cond (Nat.blt k 2394638) (cond (Nat.beq k 2279438) (0, 822) (0, 0)) (cond (Nat.beq k 2394638) (0, 912) (cond (Nat.beq k 2499982) (0, 1614) (0, 0)))) (cond (Nat.beq k 2502286) (0, 2271) (cond (Nat.blt k 2512142) (cond (Nat.beq k 2504782) (0, 8264) (0, 0)) (cond (Nat.beq k 2512142) (0, 1284) ((0, 0)))))) (cond (Nat.beq k 2514190) (0, 6573) (cond (Nat.blt k 2521934) (cond (Nat.blt k 2521550) (cond (Nat.beq k 2514446) (0, 3612) (0, 0)) (cond (Nat.beq k 2521550) (0, 353) ((0, 0)))) (cond (Nat.beq k 2521934) (0, 2082) (cond (Nat.blt k 2615182) (cond (Nat.beq k 2521998) (0, 1556) (0, 0)) (cond (Nat.beq k 2615182) (0, 1877) ((0, 0)))))))) (cond (Nat.beq k 2627342) (0, 3310) (cond (Nat.blt k 2975438) (cond (Nat.blt k 2639246) (cond (Nat.blt k 2637134) (cond (Nat.beq k 2634446) (0, 5710) (0, 0)) (cond (Nat.beq k 2637134) (0, 634) (cond (Nat.beq k 2637198) (0, 332) (0, 0)))) (cond (Nat.beq k 2639246) (0, 936) (cond (Nat.blt k 2968078) (cond (Nat.beq k 2762190) (0, 387) (0, 0)) (cond (Nat.beq k 2968078) (0, 2194) ((0, 0)))))) (cond (Nat.beq k 2975438) (0, 6322) (cond (Nat.blt k 2987726) (cond (Nat.blt k 2987342) (cond (Nat.beq k 2986894) (0, 1805) (0, 0)) (cond (Nat.beq k 2987342) (0, 3187) ((0, 0)))) (cond (Nat.beq k 2987726) (0, 2667) (cond (Nat.blt k 3002190) (cond (Nat.beq k 2997390) (0, 767) (0, 0)) (cond (Nat.beq k 3002190) (0, 4672) ((0, 0)))))))))))
private def p3BST_15 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276943) (cond (Nat.blt k 2029391) (cond (Nat.blt k 1681295) (cond (Nat.blt k 1676495) (cond (Nat.blt k 1676047) (cond (Nat.beq k 1671439) (0, 3388) (0, 0)) (cond (Nat.beq k 1676047) (0, 1827) ((0, 0)))) (cond (Nat.beq k 1676495) (0, 5451) (cond (Nat.blt k 1680847) (cond (Nat.beq k 1678799) (0, 4360) (0, 0)) (cond (Nat.beq k 1680847) (0, 1014) ((0, 0)))))) (cond (Nat.beq k 1681295) (0, 1989) (cond (Nat.blt k 1916687) (cond (Nat.blt k 1916495) (cond (Nat.beq k 1791695) (0, 2601) (0, 0)) (cond (Nat.beq k 1916495) (0, 1449) ((0, 0)))) (cond (Nat.beq k 1916687) (0, 1458) (cond (Nat.blt k 2028943) (cond (Nat.beq k 2024143) (0, 8108) (0, 0)) (cond (Nat.beq k 2028943) (0, 3249) ((0, 0)))))))) (cond (Nat.beq k 2029391) (0, 924) (cond (Nat.blt k 2151887) (cond (Nat.blt k 2141839) (cond (Nat.blt k 2137039) (cond (Nat.beq k 2038991) (0, 1507) (0, 0)) (cond (Nat.beq k 2137039) (0, 5082) ((0, 0)))) (cond (Nat.beq k 2141839) (0, 1425) (cond (Nat.blt k 2144591) (cond (Nat.beq k 2144143) (0, 842) (0, 0)) (cond (Nat.beq k 2144591) (0, 4398) ((0, 0)))))) (cond (Nat.beq k 2151887) (0, 2415) (cond (Nat.blt k 2161295) (cond (Nat.blt k 2158991) (cond (Nat.beq k 2156687) (0, 824) (0, 0)) (cond (Nat.beq k 2158991) (0, 1765) ((0, 0)))) (cond (Nat.beq k 2161295) (0, 834) (cond (Nat.blt k 2276687) (cond (Nat.beq k 2161743) (0, 4339) (0, 0)) (cond (Nat.beq k 2276687) (0, 1220) ((0, 0)))))))))) (cond (Nat.beq k 2276943) (0, 3537) (cond (Nat.blt k 2519247) (cond (Nat.blt k 2504783) (cond (Nat.blt k 2279439) (cond (Nat.blt k 2279247) (cond (Nat.beq k 2278991) (0, 1177) (0, 0)) (cond (Nat.beq k 2279247) (0, 2984) ((0, 0)))) (cond (Nat.beq k 2279439) (0, 1543) (cond (Nat.blt k 2499983) (cond (Nat.beq k 2394639) (0, 3713) (0, 0)) (cond (Nat.beq k 2499983) (1, 4840) ((0, 0)))))) (cond (Nat.beq k 2504783) (0, 453) (cond (Nat.blt k 2514191) (cond (Nat.blt k 2512143) (cond (Nat.beq k 2509839) (0, 687) (0, 0)) (cond (Nat.beq k 2512143) (0, 2224) ((0, 0)))) (cond (Nat.beq k 2514191) (0, 838) (cond (Nat.blt k 2518799) (cond (Nat.beq k 2514447) (0, 1125) (0, 0)) (cond (Nat.beq k 2518799) (0, 2523) ((0, 0)))))))) (cond (Nat.beq k 2519247) (0, 2749) (cond (Nat.blt k 2968079) (cond (Nat.blt k 2625039) (cond (Nat.blt k 2521999) (cond (Nat.beq k 2521935) (0, 3270) (0, 0)) (cond (Nat.beq k 2521999) (0, 1426) ((0, 0)))) (cond (Nat.beq k 2625039) (0, 1113) (cond (Nat.blt k 2639247) (cond (Nat.beq k 2634447) (0, 1292) (0, 0)) (cond (Nat.beq k 2639247) (0, 748) ((0, 0)))))) (cond (Nat.beq k 2968079) (0, 4777) (cond (Nat.blt k 2987791) (cond (Nat.blt k 2987727) (cond (Nat.beq k 2987343) (0, 5388) (0, 0)) (cond (Nat.beq k 2987727) (0, 3087) ((0, 0)))) (cond (Nat.beq k 2987791) (0, 3006) (cond (Nat.beq k 3002191) (0, 1230) (0, 0)))))))))
private def p3BST_16 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276688) (cond (Nat.blt k 2028944) (cond (Nat.blt k 1681296) (cond (Nat.blt k 1676048) (cond (Nat.blt k 1669136) (cond (Nat.beq k 1666640) (0, 800) (0, 0)) (cond (Nat.beq k 1669136) (0, 757) (cond (Nat.beq k 1671440) (0, 1342) (0, 0)))) (cond (Nat.beq k 1676048) (0, 3490) (cond (Nat.blt k 1680848) (cond (Nat.beq k 1676496) (0, 2888) (0, 0)) (cond (Nat.beq k 1680848) (0, 821) ((0, 0)))))) (cond (Nat.beq k 1681296) (0, 1448) (cond (Nat.blt k 1801296) (cond (Nat.blt k 1796496) (cond (Nat.beq k 1791696) (0, 1445) (0, 0)) (cond (Nat.beq k 1796496) (0, 9913) ((0, 0)))) (cond (Nat.beq k 1801296) (0, 1827) (cond (Nat.blt k 1916496) (cond (Nat.beq k 1801488) (0, 1370) (0, 0)) (cond (Nat.beq k 1916496) (0, 1289) ((0, 0)))))))) (cond (Nat.beq k 2028944) (0, 1510) (cond (Nat.blt k 2148944) (cond (Nat.blt k 2137040) (cond (Nat.blt k 2036688) (cond (Nat.beq k 2029392) (0, 1953) (0, 0)) (cond (Nat.beq k 2036688) (0, 775) ((0, 0)))) (cond (Nat.beq k 2137040) (0, 4958) (cond (Nat.blt k 2144592) (cond (Nat.beq k 2141840) (0, 2287) (0, 0)) (cond (Nat.beq k 2144592) (0, 1992) ((0, 0)))))) (cond (Nat.beq k 2148944) (0, 2218) (cond (Nat.blt k 2158992) (cond (Nat.blt k 2156688) (cond (Nat.beq k 2149392) (0, 5762) (0, 0)) (cond (Nat.beq k 2156688) (0, 2216) ((0, 0)))) (cond (Nat.beq k 2158992) (0, 1682) (cond (Nat.blt k 2161744) (cond (Nat.beq k 2161488) (0, 579) (0, 0)) (cond (Nat.beq k 2161744) (0, 1197) ((0, 0)))))))))) (cond (Nat.beq k 2276688) (0, 745) (cond (Nat.blt k 2514192) (cond (Nat.blt k 2497488) (cond (Nat.blt k 2279440) (cond (Nat.blt k 2278992) (cond (Nat.beq k 2276944) (0, 5331) (0, 0)) (cond (Nat.beq k 2278992) (0, 1949) (cond (Nat.beq k 2279248) (0, 7643) (0, 0)))) (cond (Nat.beq k 2279440) (0, 687) (cond (Nat.blt k 2497040) (cond (Nat.beq k 2394640) (0, 2283) (0, 0)) (cond (Nat.beq k 2497040) (0, 745) ((0, 0)))))) (cond (Nat.beq k 2497488) (0, 769) (cond (Nat.blt k 2509584) (cond (Nat.blt k 2507088) (cond (Nat.beq k 2504784) (0, 1281) (0, 0)) (cond (Nat.beq k 2507088) (0, 404) ((0, 0)))) (cond (Nat.beq k 2509584) (0, 2759) (cond (Nat.blt k 2512144) (cond (Nat.beq k 2509840) (0, 1050) (0, 0)) (cond (Nat.beq k 2512144) (0, 1256) ((0, 0)))))))) (cond (Nat.beq k 2514192) (0, 1407) (cond (Nat.blt k 2970576) (cond (Nat.blt k 2632144) (cond (Nat.blt k 2519248) (cond (Nat.beq k 2516944) (0, 1196) (0, 0)) (cond (Nat.beq k 2519248) (0, 6117) ((0, 0)))) (cond (Nat.beq k 2632144) (0, 1009) (cond (Nat.blt k 2968080) (cond (Nat.beq k 2639248) (0, 568) (0, 0)) (cond (Nat.beq k 2968080) (0, 970) ((0, 0)))))) (cond (Nat.beq k 2970576) (0, 3633) (cond (Nat.blt k 2987728) (cond (Nat.blt k 2987344) (cond (Nat.beq k 2980240) (0, 2941) (0, 0)) (cond (Nat.beq k 2987344) (0, 690) ((0, 0)))) (cond (Nat.beq k 2987728) (0, 1209) (cond (Nat.blt k 3002192) (cond (Nat.beq k 2987792) (0, 588) (0, 0)) (cond (Nat.beq k 3002192) (0, 414) ((0, 0)))))))))))
private def p3BST_17 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276689) (cond (Nat.blt k 2034193) (cond (Nat.blt k 1680849) (cond (Nat.blt k 1671441) (cond (Nat.blt k 1669137) (cond (Nat.beq k 1654289) (0, 2985) (0, 0)) (cond (Nat.beq k 1669137) (0, 2024) ((0, 0)))) (cond (Nat.beq k 1671441) (0, 3048) (cond (Nat.blt k 1676497) (cond (Nat.beq k 1676241) (0, 9681) (0, 0)) (cond (Nat.beq k 1676497) (0, 2462) ((0, 0)))))) (cond (Nat.beq k 1680849) (0, 975) (cond (Nat.blt k 1916497) (cond (Nat.blt k 1789137) (cond (Nat.beq k 1681297) (0, 710) (0, 0)) (cond (Nat.beq k 1789137) (0, 7894) ((0, 0)))) (cond (Nat.beq k 1916497) (0, 1556) (cond (Nat.blt k 2029393) (cond (Nat.beq k 2028945) (0, 2220) (0, 0)) (cond (Nat.beq k 2029393) (0, 1198) ((0, 0)))))))) (cond (Nat.beq k 2034193) (0, 3711) (cond (Nat.blt k 2149393) (cond (Nat.blt k 2146641) (cond (Nat.blt k 2144593) (cond (Nat.beq k 2141841) (0, 4880) (0, 0)) (cond (Nat.beq k 2144593) (0, 9936) ((0, 0)))) (cond (Nat.beq k 2146641) (0, 16335) (cond (Nat.blt k 2148945) (cond (Nat.beq k 2147089) (0, 4768) (0, 0)) (cond (Nat.beq k 2148945) (0, 3465) ((0, 0)))))) (cond (Nat.beq k 2149393) (0, 910) (cond (Nat.blt k 2161489) (cond (Nat.blt k 2156689) (cond (Nat.beq k 2154385) (0, 6927) (0, 0)) (cond (Nat.beq k 2156689) (0, 2252) ((0, 0)))) (cond (Nat.beq k 2161489) (0, 554) (cond (Nat.beq k 2161745) (0, 549) (0, 0)))))))) (cond (Nat.beq k 2276689) (0, 1330) (cond (Nat.blt k 2514641) (cond (Nat.blt k 2494737) (cond (Nat.blt k 2279249) (cond (Nat.blt k 2278993) (cond (Nat.beq k 2276945) (0, 1178) (0, 0)) (cond (Nat.beq k 2278993) (0, 1139) ((0, 0)))) (cond (Nat.beq k 2279249) (0, 2417) (cond (Nat.blt k 2394641) (cond (Nat.beq k 2279441) (0, 2181) (0, 0)) (cond (Nat.beq k 2394641) (0, 388) ((0, 0)))))) (cond (Nat.beq k 2494737) (0, 405) (cond (Nat.blt k 2509585) (cond (Nat.blt k 2504785) (cond (Nat.beq k 2497489) (0, 587) (0, 0)) (cond (Nat.beq k 2504785) (0, 4498) ((0, 0)))) (cond (Nat.beq k 2509585) (0, 2732) (cond (Nat.beq k 2514193) (0, 8423) (0, 0)))))) (cond (Nat.beq k 2514641) (0, 1619) (cond (Nat.blt k 2639697) (cond (Nat.blt k 2629841) (cond (Nat.blt k 2517137) (cond (Nat.beq k 2516945) (0, 1296) (0, 0)) (cond (Nat.beq k 2517137) (0, 1256) ((0, 0)))) (cond (Nat.beq k 2629841) (0, 789) (cond (Nat.blt k 2639249) (cond (Nat.beq k 2632145) (0, 9435) (0, 0)) (cond (Nat.beq k 2639249) (0, 456) ((0, 0)))))) (cond (Nat.beq k 2639697) (0, 3668) (cond (Nat.blt k 2987793) (cond (Nat.blt k 2987729) (cond (Nat.beq k 2970577) (0, 564) (0, 0)) (cond (Nat.beq k 2987729) (0, 2104) ((0, 0)))) (cond (Nat.beq k 2987793) (0, 5471) (cond (Nat.beq k 3002193) (0, 413) (0, 0)))))))))
private def p3BST_18 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276690) (cond (Nat.blt k 2029394) (cond (Nat.blt k 1676498) (cond (Nat.blt k 1671442) (cond (Nat.blt k 1669138) (cond (Nat.beq k 1651986) (0, 1092) (0, 0)) (cond (Nat.beq k 1669138) (0, 2485) ((0, 0)))) (cond (Nat.beq k 1671442) (0, 3423) (cond (Nat.blt k 1676242) (cond (Nat.beq k 1673938) (0, 2681) (0, 0)) (cond (Nat.beq k 1676242) (0, 12541) ((0, 0)))))) (cond (Nat.beq k 1676498) (0, 973) (cond (Nat.blt k 1789138) (cond (Nat.blt k 1681298) (cond (Nat.beq k 1680850) (0, 588) (0, 0)) (cond (Nat.beq k 1681298) (0, 1650) ((0, 0)))) (cond (Nat.beq k 1789138) (0, 7048) (cond (Nat.blt k 1916498) (cond (Nat.beq k 1801298) (0, 984) (0, 0)) (cond (Nat.beq k 1916498) (0, 1505) ((0, 0)))))))) (cond (Nat.beq k 2029394) (0, 3324) (cond (Nat.blt k 2147090) (cond (Nat.blt k 2137234) (cond (Nat.blt k 2041490) (cond (Nat.beq k 2034194) (0, 1771) (0, 0)) (cond (Nat.beq k 2041490) (0, 800) ((0, 0)))) (cond (Nat.beq k 2137234) (0, 5534) (cond (Nat.blt k 2146642) (cond (Nat.beq k 2141842) (0, 4384) (0, 0)) (cond (Nat.beq k 2146642) (0, 5978) ((0, 0)))))) (cond (Nat.beq k 2147090) (0, 1873) (cond (Nat.blt k 2154386) (cond (Nat.blt k 2154194) (cond (Nat.beq k 2149394) (0, 6170) (0, 0)) (cond (Nat.beq k 2154194) (0, 1554) ((0, 0)))) (cond (Nat.beq k 2154386) (0, 1362) (cond (Nat.blt k 2276498) (cond (Nat.beq k 2161490) (0, 1446) (0, 0)) (cond (Nat.beq k 2276498) (0, 1587) ((0, 0)))))))))) (cond (Nat.beq k 2276690) (0, 1649) (cond (Nat.blt k 2521746) (cond (Nat.blt k 2502482) (cond (Nat.blt k 2394642) (cond (Nat.blt k 2279442) (cond (Nat.beq k 2276946) (0, 4048) (0, 0)) (cond (Nat.beq k 2279442) (0, 1667) ((0, 0)))) (cond (Nat.beq k 2394642) (0, 358) (cond (Nat.blt k 2497490) (cond (Nat.beq k 2494738) (0, 514) (0, 0)) (cond (Nat.beq k 2497490) (0, 605) ((0, 0)))))) (cond (Nat.beq k 2502482) (0, 564) (cond (Nat.blt k 2514386) (cond (Nat.blt k 2511890) (cond (Nat.beq k 2509586) (0, 3541) (0, 0)) (cond (Nat.beq k 2511890) (0, 994) ((0, 0)))) (cond (Nat.beq k 2514386) (0, 9894) (cond (Nat.blt k 2517138) (cond (Nat.beq k 2514642) (0, 2193) (0, 0)) (cond (Nat.beq k 2517138) (0, 1661) ((0, 0)))))))) (cond (Nat.beq k 2521746) (0, 6040) (cond (Nat.blt k 2975378) (cond (Nat.blt k 2636946) (cond (Nat.blt k 2615186) (cond (Nat.beq k 2614738) (0, 1200) (0, 0)) (cond (Nat.beq k 2615186) (0, 305) ((0, 0)))) (cond (Nat.beq k 2636946) (0, 1979) (cond (Nat.blt k 2970578) (cond (Nat.beq k 2759698) (0, 705) (0, 0)) (cond (Nat.beq k 2970578) (0, 2119) ((0, 0)))))) (cond (Nat.beq k 2975378) (0, 4699) (cond (Nat.blt k 2992594) (cond (Nat.blt k 2987794) (cond (Nat.beq k 2985042) (0, 2045) (0, 0)) (cond (Nat.beq k 2987794) (0, 959) ((0, 0)))) (cond (Nat.beq k 2992594) (0, 972) (cond (Nat.beq k 3002194) (0, 1155) (0, 0)))))))))
private def p3BST_19 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276883) (cond (Nat.blt k 2039187) (cond (Nat.blt k 1771987) (cond (Nat.blt k 1673939) (cond (Nat.blt k 1669139) (cond (Nat.beq k 1651987) (0, 1973) (0, 0)) (cond (Nat.beq k 1669139) (0, 3092) ((0, 0)))) (cond (Nat.beq k 1673939) (0, 7613) (cond (Nat.blt k 1681299) (cond (Nat.beq k 1676243) (0, 1589) (0, 0)) (cond (Nat.beq k 1681299) (0, 1225) ((0, 0)))))) (cond (Nat.beq k 1771987) (0, 2715) (cond (Nat.blt k 2029395) (cond (Nat.blt k 1801299) (cond (Nat.beq k 1789139) (0, 1980) (0, 0)) (cond (Nat.beq k 1801299) (0, 382) ((0, 0)))) (cond (Nat.beq k 2029395) (0, 2574) (cond (Nat.blt k 2038995) (cond (Nat.beq k 2034195) (0, 2517) (0, 0)) (cond (Nat.beq k 2038995) (0, 2587) ((0, 0)))))))) (cond (Nat.beq k 2039187) (0, 3658) (cond (Nat.blt k 2149395) (cond (Nat.blt k 2142035) (cond (Nat.blt k 2137235) (cond (Nat.beq k 2120083) (0, 1112) (0, 0)) (cond (Nat.beq k 2137235) (0, 573) ((0, 0)))) (cond (Nat.beq k 2142035) (0, 3298) (cond (Nat.blt k 2147091) (cond (Nat.beq k 2146643) (0, 6084) (0, 0)) (cond (Nat.beq k 2147091) (0, 7954) ((0, 0)))))) (cond (Nat.beq k 2149395) (0, 4960) (cond (Nat.blt k 2154195) (cond (Nat.blt k 2151891) (cond (Nat.beq k 2151443) (0, 1064) (0, 0)) (cond (Nat.beq k 2151891) (0, 1376) ((0, 0)))) (cond (Nat.beq k 2154195) (0, 718) (cond (Nat.beq k 2161491) (0, 1133) (0, 0)))))))) (cond (Nat.beq k 2276883) (0, 4395) (cond (Nat.blt k 2521747) (cond (Nat.blt k 2509587) (cond (Nat.blt k 2394643) (cond (Nat.blt k 2279443) (cond (Nat.beq k 2276947) (0, 1406) (0, 0)) (cond (Nat.beq k 2279443) (0, 3141) ((0, 0)))) (cond (Nat.beq k 2394643) (0, 344) (cond (Nat.blt k 2499987) (cond (Nat.beq k 2494739) (0, 718) (0, 0)) (cond (Nat.beq k 2499987) (0, 1688) ((0, 0)))))) (cond (Nat.beq k 2509587) (0, 1669) (cond (Nat.blt k 2517139) (cond (Nat.blt k 2514643) (cond (Nat.beq k 2514387) (0, 2629) (0, 0)) (cond (Nat.beq k 2514643) (0, 1668) ((0, 0)))) (cond (Nat.beq k 2517139) (0, 1076) (cond (Nat.beq k 2519443) (0, 1727) (0, 0)))))) (cond (Nat.beq k 2521747) (0, 2372) (cond (Nat.blt k 2756947) (cond (Nat.blt k 2615187) (cond (Nat.blt k 2614739) (cond (Nat.beq k 2521939) (0, 4431) (0, 0)) (cond (Nat.beq k 2614739) (0, 651) ((0, 0)))) (cond (Nat.beq k 2615187) (0, 463) (cond (Nat.blt k 2634643) (cond (Nat.beq k 2634387) (0, 959) (0, 0)) (cond (Nat.beq k 2634643) (0, 1027) ((0, 0)))))) (cond (Nat.beq k 2756947) (0, 735) (cond (Nat.blt k 2987539) (cond (Nat.blt k 2975379) (cond (Nat.beq k 2970579) (0, 2827) (0, 0)) (cond (Nat.beq k 2975379) (0, 4847) ((0, 0)))) (cond (Nat.beq k 2987539) (0, 1145) (cond (Nat.beq k 2992595) (0, 7290) (0, 0)))))))))
private def p3BST_20 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2159188) (cond (Nat.blt k 2034196) (cond (Nat.blt k 1771988) (cond (Nat.blt k 1676244) (cond (Nat.blt k 1673940) (cond (Nat.beq k 1651988) (0, 4341) (0, 0)) (cond (Nat.beq k 1673940) (0, 1779) ((0, 0)))) (cond (Nat.beq k 1676244) (0, 3505) (cond (Nat.blt k 1681300) (cond (Nat.beq k 1678740) (0, 3330) (0, 0)) (cond (Nat.beq k 1681300) (0, 380) ((0, 0)))))) (cond (Nat.beq k 1771988) (0, 3351) (cond (Nat.blt k 1798996) (cond (Nat.blt k 1791636) (cond (Nat.beq k 1789140) (0, 1299) (0, 0)) (cond (Nat.beq k 1791636) (0, 6412) ((0, 0)))) (cond (Nat.beq k 1798996) (0, 1474) (cond (Nat.blt k 2026836) (cond (Nat.beq k 1801300) (0, 139) (0, 0)) (cond (Nat.beq k 2026836) (0, 1549) ((0, 0)))))))) (cond (Nat.beq k 2034196) (0, 1552) (cond (Nat.blt k 2147092) (cond (Nat.blt k 2139732) (cond (Nat.blt k 2137236) (cond (Nat.beq k 2038996) (0, 593) (0, 0)) (cond (Nat.beq k 2137236) (0, 3029) ((0, 0)))) (cond (Nat.beq k 2139732) (0, 2836) (cond (Nat.blt k 2146644) (cond (Nat.beq k 2142036) (0, 2151) (0, 0)) (cond (Nat.beq k 2146644) (0, 1346) ((0, 0)))))) (cond (Nat.beq k 2147092) (0, 3444) (cond (Nat.blt k 2154196) (cond (Nat.blt k 2151892) (cond (Nat.beq k 2151444) (0, 1048) (0, 0)) (cond (Nat.beq k 2151892) (0, 1625) ((0, 0)))) (cond (Nat.beq k 2154196) (0, 1614) (cond (Nat.beq k 2158996) (0, 748) (0, 0)))))))) (cond (Nat.beq k 2159188) (17, 1337) (cond (Nat.blt k 2615188) (cond (Nat.blt k 2499988) (cond (Nat.blt k 2279444) (cond (Nat.blt k 2276948) (cond (Nat.beq k 2276884) (0, 5091) (0, 0)) (cond (Nat.beq k 2276948) (0, 465) ((0, 0)))) (cond (Nat.beq k 2279444) (0, 4717) (cond (Nat.blt k 2394644) (cond (Nat.beq k 2394196) (0, 1) (0, 0)) (cond (Nat.beq k 2394644) (0, 3587) ((0, 0)))))) (cond (Nat.beq k 2499988) (0, 1241) (cond (Nat.blt k 2517140) (cond (Nat.blt k 2516692) (cond (Nat.beq k 2514388) (0, 7526) (0, 0)) (cond (Nat.beq k 2516692) (0, 2994) ((0, 0)))) (cond (Nat.beq k 2517140) (0, 1670) (cond (Nat.blt k 2519444) (cond (Nat.beq k 2519188) (0, 826) (0, 0)) (cond (Nat.beq k 2519444) (0, 1030) ((0, 0)))))))) (cond (Nat.beq k 2615188) (0, 1407) (cond (Nat.blt k 2968084) (cond (Nat.blt k 2634388) (cond (Nat.blt k 2632340) (cond (Nat.beq k 2632084) (0, 1918) (0, 0)) (cond (Nat.beq k 2632340) (0, 1226) ((0, 0)))) (cond (Nat.beq k 2634388) (0, 1178) (cond (Nat.blt k 2967636) (cond (Nat.beq k 2641748) (0, 661) (0, 0)) (cond (Nat.beq k 2967636) (0, 336) ((0, 0)))))) (cond (Nat.beq k 2968084) (0, 1946) (cond (Nat.blt k 2989844) (cond (Nat.blt k 2987540) (cond (Nat.beq k 2975380) (0, 1420) (0, 0)) (cond (Nat.beq k 2987540) (0, 1697) ((0, 0)))) (cond (Nat.beq k 2989844) (0, 3941) (cond (Nat.beq k 2997396) (0, 3639) (0, 0)))))))))
private def p3BST_21 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2278549) (cond (Nat.blt k 2124885) (cond (Nat.blt k 2022037) (cond (Nat.blt k 1678741) (cond (Nat.blt k 1676437) (cond (Nat.beq k 1673941) (0, 8016) (0, 0)) (cond (Nat.beq k 1676437) (0, 1993) ((0, 0)))) (cond (Nat.beq k 1678741) (25, 3084) (cond (Nat.blt k 1798997) (cond (Nat.beq k 1791637) (0, 886) (0, 0)) (cond (Nat.beq k 1798997) (0, 1786) ((0, 0)))))) (cond (Nat.beq k 2022037) (0, 3229) (cond (Nat.blt k 2031893) (cond (Nat.blt k 2026837) (cond (Nat.beq k 2024533) (0, 1143) (0, 0)) (cond (Nat.beq k 2026837) (0, 898) ((0, 0)))) (cond (Nat.beq k 2031893) (0, 711) (cond (Nat.blt k 2038997) (cond (Nat.beq k 2034197) (0, 695) (0, 0)) (cond (Nat.beq k 2038997) (0, 1879) ((0, 0)))))))) (cond (Nat.beq k 2124885) (0, 3742) (cond (Nat.blt k 2151893) (cond (Nat.blt k 2146837) (cond (Nat.blt k 2142037) (cond (Nat.beq k 2139733) (0, 2346) (0, 0)) (cond (Nat.beq k 2142037) (0, 10376) ((0, 0)))) (cond (Nat.beq k 2146837) (0, 1744) (cond (Nat.blt k 2151445) (cond (Nat.beq k 2147093) (0, 2029) (0, 0)) (cond (Nat.beq k 2151445) (0, 1627) ((0, 0)))))) (cond (Nat.beq k 2151893) (0, 1196) (cond (Nat.blt k 2156693) (cond (Nat.blt k 2156245) (cond (Nat.beq k 2154197) (0, 889) (0, 0)) (cond (Nat.beq k 2156245) (0, 898) ((0, 0)))) (cond (Nat.beq k 2156693) (0, 1259) (cond (Nat.blt k 2276885) (cond (Nat.beq k 2156885) (0, 1573) (0, 0)) (cond (Nat.beq k 2276885) (0, 1406) ((0, 0)))))))))) (cond (Nat.beq k 2278549) (0, 100) (cond (Nat.blt k 2632085) (cond (Nat.blt k 2514197) (cond (Nat.blt k 2394645) (cond (Nat.blt k 2279445) (cond (Nat.beq k 2278997) (0, 1722) (0, 0)) (cond (Nat.beq k 2279445) (0, 8075) ((0, 0)))) (cond (Nat.beq k 2394645) (0, 689) (cond (Nat.blt k 2504789) (cond (Nat.beq k 2499989) (0, 3090) (0, 0)) (cond (Nat.beq k 2504789) (0, 3716) ((0, 0)))))) (cond (Nat.beq k 2514197) (0, 8455) (cond (Nat.blt k 2519189) (cond (Nat.blt k 2517141) (cond (Nat.beq k 2514389) (0, 1257) (0, 0)) (cond (Nat.beq k 2517141) (0, 1793) ((0, 0)))) (cond (Nat.beq k 2519189) (0, 3363) (cond (Nat.blt k 2615189) (cond (Nat.beq k 2521941) (0, 548) (0, 0)) (cond (Nat.beq k 2615189) (0, 3074) ((0, 0)))))))) (cond (Nat.beq k 2632085) (0, 1178) (cond (Nat.blt k 2987285) (cond (Nat.blt k 2637141) (cond (Nat.blt k 2634389) (cond (Nat.beq k 2632341) (0, 1141) (0, 0)) (cond (Nat.beq k 2634389) (0, 1537) ((0, 0)))) (cond (Nat.beq k 2637141) (0, 417) (cond (Nat.blt k 2975381) (cond (Nat.beq k 2639445) (0, 651) (0, 0)) (cond (Nat.beq k 2975381) (0, 1160) ((0, 0)))))) (cond (Nat.beq k 2987285) (0, 2469) (cond (Nat.blt k 2997397) (cond (Nat.blt k 2987733) (cond (Nat.beq k 2987541) (0, 1575) (0, 0)) (cond (Nat.beq k 2987733) (0, 1645) ((0, 0)))) (cond (Nat.beq k 2997397) (0, 5715) (cond (Nat.beq k 3002197) (0, 2791) (0, 0)))))))))
private def p3BST_22 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276694) (cond (Nat.blt k 2122582) (cond (Nat.blt k 1916694) (cond (Nat.blt k 1681046) (cond (Nat.blt k 1676438) (cond (Nat.beq k 1671446) (0, 2980) (0, 0)) (cond (Nat.beq k 1676438) (0, 5519) (cond (Nat.beq k 1678742) (0, 2608) (0, 0)))) (cond (Nat.beq k 1681046) (0, 1692) (cond (Nat.blt k 1798998) (cond (Nat.beq k 1791638) (0, 2256) (0, 0)) (cond (Nat.beq k 1798998) (0, 2027) ((0, 0)))))) (cond (Nat.beq k 1916694) (0, 1554) (cond (Nat.blt k 2031894) (cond (Nat.blt k 2026838) (cond (Nat.beq k 2024534) (0, 2487) (0, 0)) (cond (Nat.beq k 2026838) (0, 6304) ((0, 0)))) (cond (Nat.beq k 2031894) (0, 723) (cond (Nat.blt k 2041686) (cond (Nat.beq k 2038998) (0, 1318) (0, 0)) (cond (Nat.beq k 2041686) (0, 2275) ((0, 0)))))))) (cond (Nat.beq k 2122582) (0, 4729) (cond (Nat.blt k 2151894) (cond (Nat.blt k 2146838) (cond (Nat.blt k 2142038) (cond (Nat.beq k 2139734) (0, 2972) (0, 0)) (cond (Nat.beq k 2142038) (0, 2044) (cond (Nat.beq k 2144534) (0, 10821) (0, 0)))) (cond (Nat.beq k 2146838) (0, 8115) (cond (Nat.blt k 2151446) (cond (Nat.beq k 2147094) (0, 1127) (0, 0)) (cond (Nat.beq k 2151446) (0, 930) ((0, 0)))))) (cond (Nat.beq k 2151894) (0, 3379) (cond (Nat.blt k 2158998) (cond (Nat.blt k 2156694) (cond (Nat.beq k 2156246) (0, 1076) (0, 0)) (cond (Nat.beq k 2156694) (0, 1313) ((0, 0)))) (cond (Nat.beq k 2158998) (0, 1088) (cond (Nat.blt k 2276246) (cond (Nat.beq k 2161686) (0, 2605) (0, 0)) (cond (Nat.beq k 2276246) (0, 700) ((0, 0)))))))))) (cond (Nat.beq k 2276694) (0, 955) (cond (Nat.blt k 2634390) (cond (Nat.blt k 2504790) (cond (Nat.blt k 2279446) (cond (Nat.blt k 2278998) (cond (Nat.beq k 2276886) (0, 767) (0, 0)) (cond (Nat.beq k 2278998) (0, 947) (cond (Nat.beq k 2279382) (0, 7078) (0, 0)))) (cond (Nat.beq k 2279446) (0, 799) (cond (Nat.blt k 2499990) (cond (Nat.beq k 2394646) (0, 4811) (0, 0)) (cond (Nat.beq k 2499990) (0, 2162) ((0, 0)))))) (cond (Nat.beq k 2504790) (0, 510) (cond (Nat.blt k 2519190) (cond (Nat.blt k 2517142) (cond (Nat.beq k 2512086) (0, 4178) (0, 0)) (cond (Nat.beq k 2517142) (0, 1124) ((0, 0)))) (cond (Nat.beq k 2519190) (0, 936) (cond (Nat.blt k 2632086) (cond (Nat.beq k 2521942) (0, 6579) (0, 0)) (cond (Nat.beq k 2632086) (0, 1914) ((0, 0)))))))) (cond (Nat.beq k 2634390) (0, 4164) (cond (Nat.blt k 2984982) (cond (Nat.blt k 2759446) (cond (Nat.blt k 2637142) (cond (Nat.beq k 2634838) (0, 372) (0, 0)) (cond (Nat.beq k 2637142) (0, 701) ((0, 0)))) (cond (Nat.beq k 2759446) (0, 1109) (cond (Nat.blt k 2980182) (cond (Nat.beq k 2968086) (0, 2081) (0, 0)) (cond (Nat.beq k 2980182) (0, 2363) ((0, 0)))))) (cond (Nat.beq k 2984982) (0, 388) (cond (Nat.blt k 2987734) (cond (Nat.blt k 2987542) (cond (Nat.beq k 2987286) (0, 931) (0, 0)) (cond (Nat.beq k 2987542) (0, 1076) ((0, 0)))) (cond (Nat.beq k 2987734) (0, 1109) (cond (Nat.blt k 3002198) (cond (Nat.beq k 2994646) (0, 688) (0, 0)) (cond (Nat.beq k 3002198) (0, 1931) ((0, 0)))))))))))
private def p3BST_23 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161495) (cond (Nat.blt k 2031895) (cond (Nat.blt k 1801495) (cond (Nat.blt k 1678743) (cond (Nat.blt k 1669143) (cond (Nat.beq k 1668695) (0, 6618) (0, 0)) (cond (Nat.beq k 1669143) (0, 648) (cond (Nat.beq k 1676439) (0, 3592) (0, 0)))) (cond (Nat.beq k 1678743) (0, 1815) (cond (Nat.blt k 1791639) (cond (Nat.beq k 1681239) (0, 2019) (0, 0)) (cond (Nat.beq k 1791639) (0, 6072) ((0, 0)))))) (cond (Nat.beq k 1801495) (0, 2484) (cond (Nat.blt k 2024535) (cond (Nat.blt k 2007383) (cond (Nat.beq k 1916695) (0, 1288) (0, 0)) (cond (Nat.beq k 2007383) (0, 2014) ((0, 0)))) (cond (Nat.beq k 2024535) (0, 3226) (cond (Nat.blt k 2029335) (cond (Nat.beq k 2026839) (0, 7244) (0, 0)) (cond (Nat.beq k 2029335) (0, 9928) ((0, 0)))))))) (cond (Nat.beq k 2031895) (0, 1016) (cond (Nat.blt k 2151639) (cond (Nat.blt k 2139735) (cond (Nat.blt k 2038999) (cond (Nat.beq k 2036695) (0, 392) (0, 0)) (cond (Nat.beq k 2038999) (0, 1094) (cond (Nat.beq k 2122583) (0, 1635) (0, 0)))) (cond (Nat.beq k 2139735) (0, 6503) (cond (Nat.blt k 2146839) (cond (Nat.beq k 2144535) (0, 6632) (0, 0)) (cond (Nat.beq k 2146839) (0, 1462) ((0, 0)))))) (cond (Nat.beq k 2151639) (0, 2024) (cond (Nat.blt k 2156695) (cond (Nat.blt k 2156247) (cond (Nat.beq k 2151895) (0, 2771) (0, 0)) (cond (Nat.beq k 2156247) (0, 1215) ((0, 0)))) (cond (Nat.beq k 2156695) (0, 2877) (cond (Nat.blt k 2161047) (cond (Nat.beq k 2158999) (0, 2452) (0, 0)) (cond (Nat.beq k 2161047) (0, 430) ((0, 0)))))))))) (cond (Nat.beq k 2161495) (0, 848) (cond (Nat.blt k 2519639) (cond (Nat.blt k 2394647) (cond (Nat.blt k 2278999) (cond (Nat.blt k 2276247) (cond (Nat.beq k 2161687) (0, 1754) (0, 0)) (cond (Nat.beq k 2276247) (0, 1390) (cond (Nat.beq k 2276695) (0, 1753) (0, 0)))) (cond (Nat.beq k 2278999) (0, 1467) (cond (Nat.blt k 2279447) (cond (Nat.beq k 2279383) (0, 6691) (0, 0)) (cond (Nat.beq k 2279447) (0, 2366) ((0, 0)))))) (cond (Nat.beq k 2394647) (0, 1918) (cond (Nat.blt k 2509591) (cond (Nat.blt k 2504791) (cond (Nat.beq k 2499991) (0, 4425) (0, 0)) (cond (Nat.beq k 2504791) (0, 2335) ((0, 0)))) (cond (Nat.beq k 2509591) (0, 2528) (cond (Nat.blt k 2519191) (cond (Nat.beq k 2517143) (0, 989) (0, 0)) (cond (Nat.beq k 2519191) (0, 2772) ((0, 0)))))))) (cond (Nat.beq k 2519639) (0, 1365) (cond (Nat.blt k 2980183) (cond (Nat.blt k 2756887) (cond (Nat.blt k 2632087) (cond (Nat.beq k 2521943) (0, 2811) (0, 0)) (cond (Nat.beq k 2632087) (0, 5756) (cond (Nat.beq k 2634839) (0, 747) (0, 0)))) (cond (Nat.beq k 2756887) (0, 1520) (cond (Nat.blt k 2970583) (cond (Nat.beq k 2757143) (0, 3128) (0, 0)) (cond (Nat.beq k 2970583) (0, 813) ((0, 0)))))) (cond (Nat.beq k 2980183) (0, 2590) (cond (Nat.blt k 2987735) (cond (Nat.blt k 2987287) (cond (Nat.beq k 2984983) (0, 4919) (0, 0)) (cond (Nat.beq k 2987287) (0, 9611) ((0, 0)))) (cond (Nat.beq k 2987735) (0, 1058) (cond (Nat.blt k 3002199) (cond (Nat.beq k 2992343) (0, 3642) (0, 0)) (cond (Nat.beq k 3002199) (0, 1667) ((0, 0)))))))))))
private def p3BST_24 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276248) (cond (Nat.blt k 2029336) (cond (Nat.blt k 1798744) (cond (Nat.blt k 1676440) (cond (Nat.blt k 1676248) (cond (Nat.beq k 1666392) (0, 1663) (0, 0)) (cond (Nat.beq k 1676248) (0, 7083) ((0, 0)))) (cond (Nat.beq k 1676440) (0, 6404) (cond (Nat.blt k 1789144) (cond (Nat.beq k 1681240) (0, 632) (0, 0)) (cond (Nat.beq k 1789144) (0, 9134) ((0, 0)))))) (cond (Nat.beq k 1798744) (0, 1749) (cond (Nat.blt k 1916696) (cond (Nat.blt k 1801496) (cond (Nat.beq k 1801240) (0, 2439) (0, 0)) (cond (Nat.beq k 1801496) (0, 1133) ((0, 0)))) (cond (Nat.beq k 1916696) (0, 675) (cond (Nat.blt k 2024536) (cond (Nat.beq k 2007384) (0, 1046) (0, 0)) (cond (Nat.beq k 2024536) (0, 1834) ((0, 0)))))))) (cond (Nat.beq k 2029336) (0, 6473) (cond (Nat.blt k 2151640) (cond (Nat.blt k 2144536) (cond (Nat.blt k 2122584) (cond (Nat.beq k 2036696) (0, 763) (0, 0)) (cond (Nat.beq k 2122584) (0, 6363) ((0, 0)))) (cond (Nat.beq k 2144536) (0, 1742) (cond (Nat.blt k 2149336) (cond (Nat.beq k 2146840) (0, 8770) (0, 0)) (cond (Nat.beq k 2149336) (0, 2566) ((0, 0)))))) (cond (Nat.beq k 2151640) (0, 967) (cond (Nat.blt k 2156696) (cond (Nat.blt k 2156248) (cond (Nat.beq k 2151896) (0, 1082) (0, 0)) (cond (Nat.beq k 2156248) (0, 915) ((0, 0)))) (cond (Nat.beq k 2156696) (0, 1839) (cond (Nat.blt k 2161496) (cond (Nat.beq k 2161048) (0, 721) (0, 0)) (cond (Nat.beq k 2161496) (0, 806) ((0, 0)))))))))) (cond (Nat.beq k 2276248) (0, 943) (cond (Nat.blt k 2521944) (cond (Nat.blt k 2504792) (cond (Nat.blt k 2279448) (cond (Nat.blt k 2279384) (cond (Nat.beq k 2276696) (0, 762) (0, 0)) (cond (Nat.beq k 2279384) (0, 1644) ((0, 0)))) (cond (Nat.beq k 2279448) (0, 947) (cond (Nat.blt k 2497432) (cond (Nat.beq k 2393944) (0, 372) (0, 0)) (cond (Nat.beq k 2497432) (0, 1064) ((0, 0)))))) (cond (Nat.beq k 2504792) (0, 9474) (cond (Nat.blt k 2516888) (cond (Nat.blt k 2514584) (cond (Nat.beq k 2509592) (0, 9175) (0, 0)) (cond (Nat.beq k 2514584) (0, 922) ((0, 0)))) (cond (Nat.beq k 2516888) (0, 1545) (cond (Nat.blt k 2519640) (cond (Nat.beq k 2517144) (0, 3341) (0, 0)) (cond (Nat.beq k 2519640) (0, 681) ((0, 0)))))))) (cond (Nat.beq k 2521944) (0, 1458) (cond (Nat.blt k 2984984) (cond (Nat.blt k 2641944) (cond (Nat.blt k 2639192) (cond (Nat.beq k 2617688) (0, 1046) (0, 0)) (cond (Nat.beq k 2639192) (0, 1992) ((0, 0)))) (cond (Nat.beq k 2641944) (0, 381) (cond (Nat.blt k 2970584) (cond (Nat.beq k 2756888) (0, 810) (0, 0)) (cond (Nat.beq k 2970584) (0, 2414) ((0, 0)))))) (cond (Nat.beq k 2984984) (0, 1050) (cond (Nat.blt k 2989784) (cond (Nat.blt k 2987736) (cond (Nat.beq k 2987288) (0, 886) (0, 0)) (cond (Nat.beq k 2987736) (0, 1494) ((0, 0)))) (cond (Nat.beq k 2989784) (0, 2938) (cond (Nat.blt k 3002200) (cond (Nat.beq k 2990040) (0, 1165) (0, 0)) (cond (Nat.beq k 3002200) (0, 120) ((0, 0)))))))))))
private def p3BST_25 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279449) (cond (Nat.blt k 2034137) (cond (Nat.blt k 1798937) (cond (Nat.blt k 1673945) (cond (Nat.blt k 1669145) (cond (Nat.beq k 1666393) (0, 3914) (0, 0)) (cond (Nat.beq k 1669145) (0, 4154) (cond (Nat.beq k 1673497) (0, 2620) (0, 0)))) (cond (Nat.beq k 1673945) (0, 3413) (cond (Nat.blt k 1789145) (cond (Nat.beq k 1681241) (0, 1467) (0, 0)) (cond (Nat.beq k 1789145) (0, 7603) ((0, 0)))))) (cond (Nat.beq k 1798937) (0, 3167) (cond (Nat.blt k 2007385) (cond (Nat.blt k 1916441) (cond (Nat.beq k 1801241) (0, 1980) (0, 0)) (cond (Nat.beq k 1916441) (0, 1013) ((0, 0)))) (cond (Nat.beq k 2007385) (0, 3854) (cond (Nat.blt k 2031641) (cond (Nat.beq k 2029337) (0, 2171) (0, 0)) (cond (Nat.beq k 2031641) (0, 984) ((0, 0)))))))) (cond (Nat.beq k 2034137) (0, 886) (cond (Nat.blt k 2154393) (cond (Nat.blt k 2147033) (cond (Nat.blt k 2134489) (cond (Nat.beq k 2036697) (0, 1644) (0, 0)) (cond (Nat.beq k 2134489) (0, 9402) (cond (Nat.beq k 2144537) (0, 3637) (0, 0)))) (cond (Nat.beq k 2147033) (0, 13160) (cond (Nat.blt k 2151641) (cond (Nat.beq k 2149337) (0, 2772) (0, 0)) (cond (Nat.beq k 2151641) (0, 1537) ((0, 0)))))) (cond (Nat.beq k 2154393) (18, 4078) (cond (Nat.blt k 2161497) (cond (Nat.blt k 2161049) (cond (Nat.beq k 2156697) (0, 2355) (0, 0)) (cond (Nat.beq k 2161049) (0, 971) ((0, 0)))) (cond (Nat.beq k 2161497) (0, 712) (cond (Nat.blt k 2279385) (cond (Nat.beq k 2276697) (0, 1689) (0, 0)) (cond (Nat.beq k 2279385) (0, 2732) ((0, 0)))))))))) (cond (Nat.beq k 2279449) (0, 953) (cond (Nat.blt k 2517145) (cond (Nat.blt k 2504793) (cond (Nat.blt k 2495129) (cond (Nat.blt k 2399449) (cond (Nat.beq k 2393945) (0, 781) (0, 0)) (cond (Nat.beq k 2399449) (0, 471) (cond (Nat.beq k 2492633) (0, 1785) (0, 0)))) (cond (Nat.beq k 2495129) (0, 3624) (cond (Nat.blt k 2502489) (cond (Nat.beq k 2497433) (29, 281) (0, 0)) (cond (Nat.beq k 2502489) (0, 2122) ((0, 0)))))) (cond (Nat.beq k 2504793) (0, 2797) (cond (Nat.blt k 2514393) (cond (Nat.blt k 2513945) (cond (Nat.beq k 2509593) (0, 2945) (0, 0)) (cond (Nat.beq k 2513945) (0, 1522) ((0, 0)))) (cond (Nat.beq k 2514393) (0, 8994) (cond (Nat.blt k 2517081) (cond (Nat.beq k 2514585) (0, 1644) (0, 0)) (cond (Nat.beq k 2517081) (0, 1429) ((0, 0)))))))) (cond (Nat.beq k 2517145) (0, 7527) (cond (Nat.blt k 2970585) (cond (Nat.blt k 2639641) (cond (Nat.blt k 2617689) (cond (Nat.beq k 2521945) (0, 329) (0, 0)) (cond (Nat.beq k 2617689) (0, 827) ((0, 0)))) (cond (Nat.beq k 2639641) (0, 1625) (cond (Nat.blt k 2874841) (cond (Nat.beq k 2756889) (0, 2296) (0, 0)) (cond (Nat.beq k 2874841) (0, 1242) ((0, 0)))))) (cond (Nat.beq k 2970585) (0, 696) (cond (Nat.blt k 2987481) (cond (Nat.blt k 2984985) (cond (Nat.beq k 2975385) (0, 5728) (0, 0)) (cond (Nat.beq k 2984985) (0, 3734) ((0, 0)))) (cond (Nat.beq k 2987481) (0, 2262) (cond (Nat.blt k 2989785) (cond (Nat.beq k 2987737) (0, 1277) (0, 0)) (cond (Nat.beq k 2989785) (0, 1121) ((0, 0)))))))))))
private def p3BST_26 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276698) (cond (Nat.blt k 2031834) (cond (Nat.blt k 1798938) (cond (Nat.blt k 1673946) (cond (Nat.blt k 1671194) (cond (Nat.beq k 1666394) (0, 1503) (0, 0)) (cond (Nat.beq k 1671194) (0, 2306) ((0, 0)))) (cond (Nat.beq k 1673946) (0, 9949) (cond (Nat.blt k 1681242) (cond (Nat.beq k 1678938) (0, 5323) (0, 0)) (cond (Nat.beq k 1681242) (0, 1781) ((0, 0)))))) (cond (Nat.beq k 1798938) (0, 2516) (cond (Nat.blt k 2007386) (cond (Nat.blt k 1916442) (cond (Nat.beq k 1801242) (0, 776) (0, 0)) (cond (Nat.beq k 1916442) (0, 1665) ((0, 0)))) (cond (Nat.beq k 2007386) (0, 6087) (cond (Nat.beq k 2029338) (0, 3475) (0, 0)))))) (cond (Nat.beq k 2031834) (0, 8934) (cond (Nat.blt k 2151642) (cond (Nat.blt k 2142042) (cond (Nat.blt k 2041498) (cond (Nat.beq k 2034138) (0, 1474) (0, 0)) (cond (Nat.beq k 2041498) (0, 889) ((0, 0)))) (cond (Nat.beq k 2142042) (0, 3138) (cond (Nat.blt k 2149338) (cond (Nat.beq k 2147034) (0, 3583) (0, 0)) (cond (Nat.beq k 2149338) (0, 1544) ((0, 0)))))) (cond (Nat.beq k 2151642) (0, 1943) (cond (Nat.blt k 2161050) (cond (Nat.blt k 2156698) (cond (Nat.beq k 2154394) (0, 1196) (0, 0)) (cond (Nat.beq k 2156698) (0, 1904) ((0, 0)))) (cond (Nat.beq k 2161050) (0, 829) (cond (Nat.beq k 2161498) (0, 1631) (0, 0)))))))) (cond (Nat.beq k 2276698) (0, 1115) (cond (Nat.blt k 2517082) (cond (Nat.blt k 2502490) (cond (Nat.blt k 2394394) (cond (Nat.blt k 2393946) (cond (Nat.beq k 2276890) (0, 4349) (0, 0)) (cond (Nat.beq k 2393946) (0, 617) ((0, 0)))) (cond (Nat.beq k 2394394) (0, 809) (cond (Nat.blt k 2497434) (cond (Nat.beq k 2495130) (0, 944) (0, 0)) (cond (Nat.beq k 2497434) (0, 5281) ((0, 0)))))) (cond (Nat.beq k 2502490) (0, 3032) (cond (Nat.blt k 2513946) (cond (Nat.blt k 2512282) (cond (Nat.beq k 2509594) (0, 11843) (0, 0)) (cond (Nat.beq k 2512282) (0, 485) ((0, 0)))) (cond (Nat.beq k 2513946) (0, 1322) (cond (Nat.beq k 2514394) (0, 7159) (0, 0)))))) (cond (Nat.beq k 2517082) (0, 677) (cond (Nat.blt k 2759642) (cond (Nat.blt k 2615130) (cond (Nat.blt k 2521946) (cond (Nat.beq k 2517146) (0, 5674) (0, 0)) (cond (Nat.beq k 2521946) (0, 5162) ((0, 0)))) (cond (Nat.beq k 2615130) (0, 4890) (cond (Nat.blt k 2756890) (cond (Nat.beq k 2622490) (0, 10516) (0, 0)) (cond (Nat.beq k 2756890) (0, 5616) ((0, 0)))))) (cond (Nat.beq k 2759642) (0, 958) (cond (Nat.blt k 2987738) (cond (Nat.blt k 2987482) (cond (Nat.beq k 2970586) (0, 2559) (0, 0)) (cond (Nat.beq k 2987482) (0, 7840) ((0, 0)))) (cond (Nat.beq k 2987738) (0, 1065) (cond (Nat.beq k 2989786) (0, 4646) (0, 0)))))))))
private def p3BST_27 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279195) (cond (Nat.blt k 2039195) (cond (Nat.blt k 1798939) (cond (Nat.blt k 1678939) (cond (Nat.blt k 1673947) (cond (Nat.beq k 1671195) (0, 5490) (0, 0)) (cond (Nat.beq k 1673947) (0, 3335) (cond (Nat.beq k 1678747) (0, 4222) (0, 0)))) (cond (Nat.beq k 1678939) (0, 3991) (cond (Nat.blt k 1791643) (cond (Nat.beq k 1791195) (0, 3538) (0, 0)) (cond (Nat.beq k 1791643) (0, 6235) ((0, 0)))))) (cond (Nat.beq k 1798939) (16, 1258) (cond (Nat.blt k 2031835) (cond (Nat.blt k 2016987) (cond (Nat.beq k 1801243) (0, 388) (0, 0)) (cond (Nat.beq k 2016987) (0, 7108) (cond (Nat.beq k 2026843) (0, 7195) (0, 0)))) (cond (Nat.beq k 2031835) (0, 10454) (cond (Nat.blt k 2036443) (cond (Nat.beq k 2034139) (0, 2195) (0, 0)) (cond (Nat.beq k 2036443) (0, 715) ((0, 0)))))))) (cond (Nat.beq k 2039195) (0, 2065) (cond (Nat.blt k 2154395) (cond (Nat.blt k 2147035) (cond (Nat.blt k 2139291) (cond (Nat.beq k 2041499) (0, 767) (0, 0)) (cond (Nat.beq k 2139291) (0, 2750) (cond (Nat.beq k 2139739) (0, 2834) (0, 0)))) (cond (Nat.beq k 2147035) (0, 4397) (cond (Nat.blt k 2151835) (cond (Nat.beq k 2149339) (0, 916) (0, 0)) (cond (Nat.beq k 2151835) (0, 1662) ((0, 0)))))) (cond (Nat.beq k 2154395) (0, 1064) (cond (Nat.blt k 2161243) (cond (Nat.blt k 2159195) (cond (Nat.beq k 2156443) (0, 780) (0, 0)) (cond (Nat.beq k 2159195) (0, 663) ((0, 0)))) (cond (Nat.beq k 2161243) (0, 444) (cond (Nat.blt k 2276891) (cond (Nat.beq k 2161499) (0, 1269) (0, 0)) (cond (Nat.beq k 2276891) (0, 5667) ((0, 0)))))))))) (cond (Nat.beq k 2279195) (0, 630) (cond (Nat.blt k 2519195) (cond (Nat.blt k 2507291) (cond (Nat.blt k 2495131) (cond (Nat.blt k 2394395) (cond (Nat.beq k 2393947) (0, 356) (0, 0)) (cond (Nat.beq k 2394395) (0, 712) (cond (Nat.beq k 2477979) (0, 1702) (0, 0)))) (cond (Nat.beq k 2495131) (0, 6220) (cond (Nat.blt k 2499931) (cond (Nat.beq k 2497435) (0, 1612) (0, 0)) (cond (Nat.beq k 2499931) (0, 2669) ((0, 0)))))) (cond (Nat.beq k 2507291) (0, 555) (cond (Nat.blt k 2514395) (cond (Nat.blt k 2513947) (cond (Nat.beq k 2509595) (0, 946) (0, 0)) (cond (Nat.beq k 2513947) (0, 2117) ((0, 0)))) (cond (Nat.beq k 2514395) (0, 6776) (cond (Nat.blt k 2517147) (cond (Nat.beq k 2517083) (0, 3197) (0, 0)) (cond (Nat.beq k 2517147) (0, 9573) ((0, 0)))))))) (cond (Nat.beq k 2519195) (0, 685) (cond (Nat.blt k 2970587) (cond (Nat.blt k 2634395) (cond (Nat.blt k 2622491) (cond (Nat.beq k 2615131) (0, 1993) (0, 0)) (cond (Nat.beq k 2622491) (0, 6580) (cond (Nat.beq k 2632091) (0, 1178) (0, 0)))) (cond (Nat.beq k 2634395) (0, 1655) (cond (Nat.blt k 2757339) (cond (Nat.beq k 2634779) (0, 1865) (0, 0)) (cond (Nat.beq k 2757339) (0, 2641) ((0, 0)))))) (cond (Nat.beq k 2970587) (0, 2427) (cond (Nat.blt k 2987739) (cond (Nat.blt k 2987483) (cond (Nat.beq k 2975387) (0, 5897) (0, 0)) (cond (Nat.beq k 2987483) (0, 1103) ((0, 0)))) (cond (Nat.beq k 2987739) (0, 1141) (cond (Nat.blt k 2992539) (cond (Nat.beq k 2989787) (10, 4040) (0, 0)) (cond (Nat.beq k 2992539) (0, 532) ((0, 0)))))))))))
private def p3BST_28 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2159196) (cond (Nat.blt k 2031836) (cond (Nat.blt k 1791644) (cond (Nat.blt k 1678748) (cond (Nat.blt k 1675996) (cond (Nat.beq k 1671196) (0, 2846) (0, 0)) (cond (Nat.beq k 1675996) (0, 966) (cond (Nat.beq k 1676444) (0, 2825) (0, 0)))) (cond (Nat.beq k 1678748) (0, 2442) (cond (Nat.blt k 1791196) (cond (Nat.beq k 1788892) (0, 7299) (0, 0)) (cond (Nat.beq k 1791196) (0, 2343) ((0, 0)))))) (cond (Nat.beq k 1791644) (0, 1169) (cond (Nat.blt k 2024092) (cond (Nat.blt k 2016988) (cond (Nat.beq k 1798940) (0, 1500) (0, 0)) (cond (Nat.beq k 2016988) (0, 4634) ((0, 0)))) (cond (Nat.beq k 2024092) (0, 4200) (cond (Nat.blt k 2026844) (cond (Nat.beq k 2024540) (0, 1514) (0, 0)) (cond (Nat.beq k 2026844) (0, 1090) ((0, 0)))))))) (cond (Nat.beq k 2031836) (0, 2054) (cond (Nat.blt k 2149532) (cond (Nat.blt k 2136988) (cond (Nat.blt k 2036636) (cond (Nat.beq k 2034140) (0, 1579) (0, 0)) (cond (Nat.beq k 2036636) (0, 1507) (cond (Nat.beq k 2039196) (0, 1440) (0, 0)))) (cond (Nat.beq k 2136988) (0, 796) (cond (Nat.blt k 2147036) (cond (Nat.beq k 2146844) (0, 1756) (0, 0)) (cond (Nat.beq k 2147036) (2, 1645) ((0, 0)))))) (cond (Nat.beq k 2149532) (0, 3640) (cond (Nat.blt k 2154396) (cond (Nat.blt k 2154140) (cond (Nat.beq k 2151836) (0, 1218) (0, 0)) (cond (Nat.beq k 2154140) (0, 1227) ((0, 0)))) (cond (Nat.beq k 2154396) (0, 4284) (cond (Nat.blt k 2156892) (cond (Nat.beq k 2156444) (0, 2311) (0, 0)) (cond (Nat.beq k 2156892) (0, 745) ((0, 0)))))))))) (cond (Nat.beq k 2159196) (0, 1358) (cond (Nat.blt k 2615132) (cond (Nat.blt k 2499932) (cond (Nat.blt k 2394140) (cond (Nat.blt k 2161500) (cond (Nat.beq k 2161244) (0, 636) (0, 0)) (cond (Nat.beq k 2161500) (0, 632) (cond (Nat.beq k 2276892) (0, 1524) (0, 0)))) (cond (Nat.beq k 2394140) (0, 1) (cond (Nat.blt k 2495132) (cond (Nat.beq k 2477980) (0, 5727) (0, 0)) (cond (Nat.beq k 2495132) (0, 1250) ((0, 0)))))) (cond (Nat.beq k 2499932) (0, 2734) (cond (Nat.blt k 2517084) (cond (Nat.blt k 2514396) (cond (Nat.beq k 2507292) (0, 5015) (0, 0)) (cond (Nat.beq k 2514396) (0, 1651) ((0, 0)))) (cond (Nat.beq k 2517084) (0, 4593) (cond (Nat.blt k 2519196) (cond (Nat.beq k 2517148) (0, 6512) (0, 0)) (cond (Nat.beq k 2519196) (0, 1381) ((0, 0)))))))) (cond (Nat.beq k 2615132) (0, 849) (cond (Nat.blt k 2975388) (cond (Nat.blt k 2634396) (cond (Nat.blt k 2632092) (cond (Nat.beq k 2627292) (0, 876) (0, 0)) (cond (Nat.beq k 2632092) (0, 3075) ((0, 0)))) (cond (Nat.beq k 2634396) (0, 1211) (cond (Nat.blt k 2642140) (cond (Nat.beq k 2634780) (0, 1145) (0, 0)) (cond (Nat.beq k 2642140) (0, 3120) ((0, 0)))))) (cond (Nat.beq k 2975388) (0, 1319) (cond (Nat.blt k 2987484) (cond (Nat.blt k 2987292) (cond (Nat.beq k 2986844) (0, 197) (0, 0)) (cond (Nat.beq k 2987292) (0, 1747) ((0, 0)))) (cond (Nat.beq k 2987484) (0, 3245) (cond (Nat.blt k 2990236) (cond (Nat.beq k 2987740) (0, 2455) (0, 0)) (cond (Nat.beq k 2990236) (0, 411) ((0, 0)))))))))))
private def p3BST_29 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276893) (cond (Nat.blt k 2041245) (cond (Nat.blt k 2021789) (cond (Nat.blt k 1788893) (cond (Nat.blt k 1676445) (cond (Nat.beq k 1675997) (0, 1581) (0, 0)) (cond (Nat.beq k 1676445) (0, 11519) (cond (Nat.beq k 1678749) (0, 1481) (0, 0)))) (cond (Nat.beq k 1788893) (0, 1143) (cond (Nat.blt k 2016989) (cond (Nat.beq k 1791645) (0, 9141) (0, 0)) (cond (Nat.beq k 2016989) (0, 9452) ((0, 0)))))) (cond (Nat.beq k 2021789) (0, 5824) (cond (Nat.blt k 2031837) (cond (Nat.blt k 2024541) (cond (Nat.beq k 2024093) (0, 767) (0, 0)) (cond (Nat.beq k 2024541) (0, 2324) ((0, 0)))) (cond (Nat.beq k 2031837) (0, 7558) (cond (Nat.blt k 2038941) (cond (Nat.beq k 2036637) (0, 2116) (0, 0)) (cond (Nat.beq k 2038941) (0, 991) ((0, 0)))))))) (cond (Nat.beq k 2041245) (0, 2123) (cond (Nat.blt k 2151837) (cond (Nat.blt k 2144093) (cond (Nat.blt k 2139741) (cond (Nat.beq k 2136989) (0, 2367) (0, 0)) (cond (Nat.beq k 2139741) (0, 8080) ((0, 0)))) (cond (Nat.beq k 2144093) (0, 2102) (cond (Nat.blt k 2149533) (cond (Nat.beq k 2144541) (0, 12709) (0, 0)) (cond (Nat.beq k 2149533) (0, 4914) ((0, 0)))))) (cond (Nat.beq k 2151837) (0, 2913) (cond (Nat.blt k 2156893) (cond (Nat.blt k 2156637) (cond (Nat.beq k 2154141) (0, 1386) (0, 0)) (cond (Nat.beq k 2156637) (0, 1284) ((0, 0)))) (cond (Nat.beq k 2156893) (0, 1174) (cond (Nat.blt k 2161245) (cond (Nat.beq k 2159197) (0, 1524) (0, 0)) (cond (Nat.beq k 2161245) (0, 1124) ((0, 0)))))))))) (cond (Nat.beq k 2276893) (0, 4996) (cond (Nat.blt k 2627293) (cond (Nat.blt k 2504733) (cond (Nat.blt k 2477981) (cond (Nat.blt k 2394141) (cond (Nat.beq k 2279389) (0, 8095) (0, 0)) (cond (Nat.beq k 2394141) (0, 1) ((0, 0)))) (cond (Nat.beq k 2477981) (0, 3081) (cond (Nat.blt k 2502237) (cond (Nat.beq k 2499933) (0, 2173) (0, 0)) (cond (Nat.beq k 2502237) (0, 1768) ((0, 0)))))) (cond (Nat.beq k 2504733) (0, 5662) (cond (Nat.blt k 2519197) (cond (Nat.blt k 2514397) (cond (Nat.beq k 2512093) (0, 1234) (0, 0)) (cond (Nat.beq k 2514397) (0, 829) ((0, 0)))) (cond (Nat.beq k 2519197) (0, 3920) (cond (Nat.blt k 2617629) (cond (Nat.beq k 2615133) (0, 3099) (0, 0)) (cond (Nat.beq k 2617629) (0, 2009) ((0, 0)))))))) (cond (Nat.beq k 2627293) (0, 1645) (cond (Nat.blt k 2975389) (cond (Nat.blt k 2634781) (cond (Nat.blt k 2634397) (cond (Nat.beq k 2632093) (0, 1211) (0, 0)) (cond (Nat.beq k 2634397) (0, 4718) ((0, 0)))) (cond (Nat.beq k 2634781) (0, 1956) (cond (Nat.blt k 2968029) (cond (Nat.beq k 2875037) (0, 1314) (0, 0)) (cond (Nat.beq k 2968029) (0, 253) ((0, 0)))))) (cond (Nat.beq k 2975389) (0, 647) (cond (Nat.blt k 2987677) (cond (Nat.blt k 2987293) (cond (Nat.beq k 2984989) (0, 703) (0, 0)) (cond (Nat.beq k 2987293) (0, 1865) ((0, 0)))) (cond (Nat.beq k 2987677) (0, 2558) (cond (Nat.blt k 2994589) (cond (Nat.beq k 2987741) (0, 8875) (0, 0)) (cond (Nat.beq k 2994589) (0, 3296) ((0, 0)))))))))))
private def p3BST_30 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276894) (cond (Nat.blt k 2041694) (cond (Nat.blt k 2021790) (cond (Nat.blt k 1788894) (cond (Nat.blt k 1676446) (cond (Nat.beq k 1675998) (0, 10299) (0, 0)) (cond (Nat.beq k 1676446) (0, 4326) (cond (Nat.beq k 1681246) (0, 1691) (0, 0)))) (cond (Nat.beq k 1788894) (0, 2132) (cond (Nat.blt k 2016990) (cond (Nat.beq k 1791646) (0, 1460) (0, 0)) (cond (Nat.beq k 2016990) (0, 835) ((0, 0)))))) (cond (Nat.beq k 2021790) (0, 4435) (cond (Nat.blt k 2036638) (cond (Nat.blt k 2028894) (cond (Nat.beq k 2024542) (0, 1735) (0, 0)) (cond (Nat.beq k 2028894) (0, 1) (cond (Nat.beq k 2029342) (0, 16528) (0, 0)))) (cond (Nat.beq k 2036638) (0, 1177) (cond (Nat.blt k 2041438) (cond (Nat.beq k 2038942) (0, 1907) (0, 0)) (cond (Nat.beq k 2041438) (0, 2177) ((0, 0)))))))) (cond (Nat.beq k 2041694) (0, 2681) (cond (Nat.blt k 2154334) (cond (Nat.blt k 2149534) (cond (Nat.blt k 2141790) (cond (Nat.beq k 2136990) (0, 1503) (0, 0)) (cond (Nat.beq k 2141790) (0, 10924) (cond (Nat.beq k 2144542) (0, 7308) (0, 0)))) (cond (Nat.beq k 2149534) (0, 8385) (cond (Nat.blt k 2151838) (cond (Nat.beq k 2151646) (0, 1888) (0, 0)) (cond (Nat.beq k 2151838) (4, 1315) ((0, 0)))))) (cond (Nat.beq k 2154334) (0, 239) (cond (Nat.blt k 2161246) (cond (Nat.blt k 2156894) (cond (Nat.beq k 2156638) (0, 1500) (0, 0)) (cond (Nat.beq k 2156894) (0, 1836) ((0, 0)))) (cond (Nat.beq k 2161246) (0, 789) (cond (Nat.blt k 2276638) (cond (Nat.beq k 2161694) (0, 1605) (0, 0)) (cond (Nat.beq k 2276638) (0, 1181) ((0, 0)))))))))) (cond (Nat.beq k 2276894) (0, 701) (cond (Nat.blt k 2624990) (cond (Nat.blt k 2512094) (cond (Nat.blt k 2499934) (cond (Nat.blt k 2394142) (cond (Nat.beq k 2279390) (0, 3902) (0, 0)) (cond (Nat.beq k 2394142) (0, 1597) (cond (Nat.beq k 2477982) (0, 1545) (0, 0)))) (cond (Nat.beq k 2499934) (0, 1452) (cond (Nat.blt k 2509790) (cond (Nat.beq k 2504734) (0, 744) (0, 0)) (cond (Nat.beq k 2509790) (0, 1192) ((0, 0)))))) (cond (Nat.beq k 2512094) (0, 4179) (cond (Nat.blt k 2521886) (cond (Nat.blt k 2519646) (cond (Nat.beq k 2519198) (0, 1918) (0, 0)) (cond (Nat.beq k 2519646) (0, 4601) ((0, 0)))) (cond (Nat.beq k 2521886) (0, 5221) (cond (Nat.blt k 2617630) (cond (Nat.beq k 2521950) (0, 2040) (0, 0)) (cond (Nat.beq k 2617630) (0, 2334) ((0, 0)))))))) (cond (Nat.beq k 2624990) (0, 1436) (cond (Nat.blt k 2973086) (cond (Nat.blt k 2756894) (cond (Nat.blt k 2634782) (cond (Nat.beq k 2632094) (0, 7824) (0, 0)) (cond (Nat.beq k 2634782) (0, 3106) (cond (Nat.beq k 2634846) (0, 890) (0, 0)))) (cond (Nat.beq k 2756894) (20, 1178) (cond (Nat.blt k 2968030) (cond (Nat.beq k 2759838) (0, 590) (0, 0)) (cond (Nat.beq k 2968030) (0, 3322) ((0, 0)))))) (cond (Nat.beq k 2973086) (0, 594) (cond (Nat.blt k 2987678) (cond (Nat.blt k 2987294) (cond (Nat.beq k 2980190) (0, 2232) (0, 0)) (cond (Nat.beq k 2987294) (0, 5861) ((0, 0)))) (cond (Nat.beq k 2987678) (0, 1755) (cond (Nat.blt k 2995038) (cond (Nat.beq k 2987742) (0, 5959) (0, 0)) (cond (Nat.beq k 2995038) (0, 284) ((0, 0)))))))))))
private def p3BST_31 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276639) (cond (Nat.blt k 2041439) (cond (Nat.blt k 2021791) (cond (Nat.blt k 1796447) (cond (Nat.blt k 1681247) (cond (Nat.beq k 1676447) (0, 9169) (0, 0)) (cond (Nat.beq k 1681247) (0, 340) (cond (Nat.beq k 1788895) (0, 5534) (0, 0)))) (cond (Nat.beq k 1796447) (0, 2581) (cond (Nat.blt k 1801439) (cond (Nat.beq k 1801247) (0, 2407) (0, 0)) (cond (Nat.beq k 1801439) (0, 5130) ((0, 0)))))) (cond (Nat.beq k 2021791) (0, 7092) (cond (Nat.blt k 2028895) (cond (Nat.blt k 2026591) (cond (Nat.beq k 2024543) (0, 4581) (0, 0)) (cond (Nat.beq k 2026591) (0, 2762) ((0, 0)))) (cond (Nat.beq k 2028895) (0, 71) (cond (Nat.blt k 2036639) (cond (Nat.beq k 2029343) (0, 8858) (0, 0)) (cond (Nat.beq k 2036639) (0, 748) ((0, 0)))))))) (cond (Nat.beq k 2041439) (0, 2345) (cond (Nat.blt k 2149535) (cond (Nat.blt k 2144543) (cond (Nat.blt k 2141791) (cond (Nat.beq k 2041695) (0, 1039) (0, 0)) (cond (Nat.beq k 2141791) (0, 3653) ((0, 0)))) (cond (Nat.beq k 2144543) (0, 6584) (cond (Nat.blt k 2149343) (cond (Nat.beq k 2148895) (0, 768) (0, 0)) (cond (Nat.beq k 2149343) (0, 3570) ((0, 0)))))) (cond (Nat.beq k 2149535) (0, 802) (cond (Nat.blt k 2158943) (cond (Nat.blt k 2156639) (cond (Nat.beq k 2154335) (0, 736) (0, 0)) (cond (Nat.beq k 2156639) (0, 1187) ((0, 0)))) (cond (Nat.beq k 2158943) (0, 1383) (cond (Nat.blt k 2161695) (cond (Nat.beq k 2161439) (0, 380) (0, 0)) (cond (Nat.beq k 2161695) (0, 1116) ((0, 0)))))))))) (cond (Nat.beq k 2276639) (0, 1309) (cond (Nat.blt k 2622431) (cond (Nat.blt k 2509791) (cond (Nat.blt k 2497439) (cond (Nat.blt k 2279391) (cond (Nat.beq k 2276895) (0, 774) (0, 0)) (cond (Nat.beq k 2279391) (0, 6139) (cond (Nat.beq k 2394143) (0, 830) (0, 0)))) (cond (Nat.beq k 2497439) (0, 921) (cond (Nat.blt k 2509535) (cond (Nat.beq k 2504735) (0, 3274) (0, 0)) (cond (Nat.beq k 2509535) (0, 1556) ((0, 0)))))) (cond (Nat.beq k 2509791) (0, 1316) (cond (Nat.blt k 2519199) (cond (Nat.blt k 2516895) (cond (Nat.beq k 2512095) (0, 5447) (0, 0)) (cond (Nat.beq k 2516895) (0, 6298) ((0, 0)))) (cond (Nat.beq k 2519199) (0, 4177) (cond (Nat.blt k 2617631) (cond (Nat.beq k 2519647) (0, 3848) (0, 0)) (cond (Nat.beq k 2617631) (0, 1085) ((0, 0)))))))) (cond (Nat.beq k 2622431) (0, 381) (cond (Nat.blt k 2987679) (cond (Nat.blt k 2968031) (cond (Nat.blt k 2756895) (cond (Nat.beq k 2632095) (0, 5455) (0, 0)) (cond (Nat.beq k 2756895) (0, 812) ((0, 0)))) (cond (Nat.beq k 2968031) (0, 1956) (cond (Nat.blt k 2984991) (cond (Nat.beq k 2980191) (0, 1459) (0, 0)) (cond (Nat.beq k 2984991) (0, 1368) ((0, 0)))))) (cond (Nat.beq k 2987679) (0, 2345) (cond (Nat.blt k 2999391) (cond (Nat.blt k 2989791) (cond (Nat.beq k 2987743) (0, 4142) (0, 0)) (cond (Nat.beq k 2989791) (0, 793) ((0, 0)))) (cond (Nat.beq k 2999391) (0, 2069) (cond (Nat.blt k 3237087) (cond (Nat.beq k 3105375) (0, 302) (0, 0)) (cond (Nat.beq k 3237087) (0, 510) ((0, 0)))))))))))
private def p3BST_32 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2394336) (cond (Nat.blt k 2034336) (cond (Nat.blt k 1798496) (cond (Nat.blt k 1681248) (cond (Nat.blt k 1676448) (cond (Nat.beq k 1669088) (0, 10070) (0, 0)) (cond (Nat.beq k 1676448) (0, 3608) (cond (Nat.beq k 1680800) (0, 298) (0, 0)))) (cond (Nat.beq k 1681248) (0, 688) (cond (Nat.blt k 1794144) (cond (Nat.beq k 1789088) (0, 2048) (0, 0)) (cond (Nat.beq k 1794144) (0, 618) ((0, 0)))))) (cond (Nat.beq k 1798496) (0, 1133) (cond (Nat.blt k 2026592) (cond (Nat.blt k 1801248) (cond (Nat.beq k 1798944) (0, 3272) (0, 0)) (cond (Nat.beq k 1801248) (0, 2833) (cond (Nat.beq k 2021792) (0, 907) (0, 0)))) (cond (Nat.beq k 2026592) (0, 1180) (cond (Nat.blt k 2034144) (cond (Nat.beq k 2029344) (0, 6394) (0, 0)) (cond (Nat.beq k 2034144) (0, 1669) ((0, 0)))))))) (cond (Nat.beq k 2034336) (0, 1334) (cond (Nat.blt k 2156640) (cond (Nat.blt k 2147040) (cond (Nat.blt k 2141792) (cond (Nat.beq k 2041440) (0, 870) (0, 0)) (cond (Nat.beq k 2141792) (0, 6495) (cond (Nat.beq k 2146592) (0, 3869) (0, 0)))) (cond (Nat.beq k 2147040) (0, 7362) (cond (Nat.blt k 2154336) (cond (Nat.beq k 2149344) (0, 3199) (0, 0)) (cond (Nat.beq k 2154336) (0, 1482) ((0, 0)))))) (cond (Nat.beq k 2156640) (0, 1854) (cond (Nat.blt k 2276640) (cond (Nat.blt k 2161696) (cond (Nat.beq k 2161440) (0, 630) (0, 0)) (cond (Nat.beq k 2161696) (0, 1648) ((0, 0)))) (cond (Nat.beq k 2276640) (0, 1373) (cond (Nat.blt k 2279392) (cond (Nat.beq k 2276896) (0, 5710) (0, 0)) (cond (Nat.beq k 2279392) (0, 1252) ((0, 0)))))))))) (cond (Nat.beq k 2394336) (0, 467) (cond (Nat.blt k 2632096) (cond (Nat.blt k 2514592) (cond (Nat.blt k 2497440) (cond (Nat.blt k 2494688) (cond (Nat.beq k 2487584) (0, 823) (0, 0)) (cond (Nat.beq k 2494688) (0, 821) (cond (Nat.beq k 2495136) (0, 1577) (0, 0)))) (cond (Nat.beq k 2497440) (0, 5133) (cond (Nat.blt k 2509536) (cond (Nat.beq k 2504736) (0, 7278) (0, 0)) (cond (Nat.beq k 2509536) (30, 8696) ((0, 0)))))) (cond (Nat.beq k 2514592) (0, 1188) (cond (Nat.blt k 2617632) (cond (Nat.blt k 2517088) (cond (Nat.beq k 2516896) (0, 2605) (0, 0)) (cond (Nat.beq k 2517088) (0, 880) ((0, 0)))) (cond (Nat.beq k 2617632) (0, 409) (cond (Nat.blt k 2629792) (cond (Nat.beq k 2622432) (0, 952) (0, 0)) (cond (Nat.beq k 2629792) (0, 1160) ((0, 0)))))))) (cond (Nat.beq k 2632096) (0, 550) (cond (Nat.blt k 2984992) (cond (Nat.blt k 2756896) (cond (Nat.blt k 2639584) (cond (Nat.beq k 2636896) (0, 3415) (0, 0)) (cond (Nat.beq k 2639584) (0, 6096) (cond (Nat.beq k 2639648) (0, 4420) (0, 0)))) (cond (Nat.beq k 2756896) (0, 976) (cond (Nat.blt k 2977888) (cond (Nat.beq k 2874144) (0, 5536) (0, 0)) (cond (Nat.beq k 2977888) (0, 372) ((0, 0)))))) (cond (Nat.beq k 2984992) (0, 2353) (cond (Nat.blt k 2989792) (cond (Nat.blt k 2987744) (cond (Nat.beq k 2987680) (0, 708) (0, 0)) (cond (Nat.beq k 2987744) (0, 1096) ((0, 0)))) (cond (Nat.beq k 2989792) (0, 796) (cond (Nat.blt k 3237088) (cond (Nat.beq k 3105376) (0, 630) (0, 0)) (cond (Nat.beq k 3237088) (0, 575) ((0, 0)))))))))))
private def p3BST_33 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2487585) (cond (Nat.blt k 2031393) (cond (Nat.blt k 1789089) (cond (Nat.blt k 1678945) (cond (Nat.blt k 1669089) (cond (Nat.beq k 1651937) (0, 3688) (0, 0)) (cond (Nat.beq k 1669089) (0, 2180) (cond (Nat.beq k 1673889) (0, 953) (0, 0)))) (cond (Nat.beq k 1678945) (0, 11899) (cond (Nat.blt k 1784289) (cond (Nat.beq k 1681249) (0, 2433) (0, 0)) (cond (Nat.beq k 1784289) (0, 1753) ((0, 0)))))) (cond (Nat.beq k 1789089) (0, 9465) (cond (Nat.blt k 1801249) (cond (Nat.blt k 1798945) (cond (Nat.beq k 1798497) (0, 1471) (0, 0)) (cond (Nat.beq k 1798945) (0, 2712) ((0, 0)))) (cond (Nat.beq k 1801249) (0, 1905) (cond (Nat.blt k 2029345) (cond (Nat.beq k 2026593) (0, 3271) (0, 0)) (cond (Nat.beq k 2029345) (0, 1432) ((0, 0)))))))) (cond (Nat.beq k 2031393) (0, 7328) (cond (Nat.blt k 2154337) (cond (Nat.blt k 2146593) (cond (Nat.blt k 2041441) (cond (Nat.beq k 2031841) (0, 11862) (0, 0)) (cond (Nat.beq k 2041441) (0, 444) ((0, 0)))) (cond (Nat.beq k 2146593) (0, 2130) (cond (Nat.blt k 2149345) (cond (Nat.beq k 2147041) (0, 7154) (0, 0)) (cond (Nat.beq k 2149345) (0, 1128) ((0, 0)))))) (cond (Nat.beq k 2154337) (0, 821) (cond (Nat.blt k 2276897) (cond (Nat.blt k 2276641) (cond (Nat.beq k 2161441) (0, 1505) (0, 0)) (cond (Nat.beq k 2276641) (0, 1290) ((0, 0)))) (cond (Nat.beq k 2276897) (0, 7084) (cond (Nat.blt k 2394337) (cond (Nat.beq k 2279393) (0, 1977) (0, 0)) (cond (Nat.beq k 2394337) (0, 564) ((0, 0)))))))))) (cond (Nat.beq k 2487585) (13, 405) (cond (Nat.blt k 2622433) (cond (Nat.blt k 2514337) (cond (Nat.blt k 2502433) (cond (Nat.blt k 2494689) (cond (Nat.beq k 2492385) (0, 674) (0, 0)) (cond (Nat.beq k 2494689) (0, 628) (cond (Nat.beq k 2495137) (0, 2816) (0, 0)))) (cond (Nat.beq k 2502433) (0, 1448) (cond (Nat.blt k 2511841) (cond (Nat.beq k 2509537) (0, 3304) (0, 0)) (cond (Nat.beq k 2511841) (0, 3799) ((0, 0)))))) (cond (Nat.beq k 2514337) (0, 4042) (cond (Nat.blt k 2521697) (cond (Nat.blt k 2517089) (cond (Nat.beq k 2514593) (0, 1009) (0, 0)) (cond (Nat.beq k 2517089) (0, 1019) ((0, 0)))) (cond (Nat.beq k 2521697) (0, 633) (cond (Nat.blt k 2615137) (cond (Nat.beq k 2614689) (0, 586) (0, 0)) (cond (Nat.beq k 2615137) (0, 3849) ((0, 0)))))))) (cond (Nat.beq k 2622433) (0, 9675) (cond (Nat.blt k 2984993) (cond (Nat.blt k 2636897) (cond (Nat.blt k 2627489) (cond (Nat.beq k 2627233) (0, 1406) (0, 0)) (cond (Nat.beq k 2627489) (0, 720) ((0, 0)))) (cond (Nat.beq k 2636897) (0, 2082) (cond (Nat.blt k 2874145) (cond (Nat.beq k 2756897) (0, 840) (0, 0)) (cond (Nat.beq k 2874145) (0, 3756) ((0, 0)))))) (cond (Nat.beq k 2984993) (0, 4700) (cond (Nat.blt k 3105377) (cond (Nat.blt k 2989793) (cond (Nat.beq k 2987489) (0, 3920) (0, 0)) (cond (Nat.beq k 2989793) (0, 716) ((0, 0)))) (cond (Nat.beq k 3105377) (0, 4257) (cond (Nat.blt k 3237089) (cond (Nat.beq k 3119841) (0, 2883) (0, 0)) (cond (Nat.beq k 3237089) (0, 2075) ((0, 0)))))))))))
private def p3BST_34 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279394) (cond (Nat.blt k 2026594) (cond (Nat.blt k 1771938) (cond (Nat.blt k 1673890) (cond (Nat.blt k 1669090) (cond (Nat.beq k 1651938) (0, 3597) (0, 0)) (cond (Nat.beq k 1669090) (0, 9343) (cond (Nat.beq k 1671586) (0, 10352) (0, 0)))) (cond (Nat.beq k 1673890) (0, 2728) (cond (Nat.blt k 1681250) (cond (Nat.beq k 1678946) (0, 5704) (0, 0)) (cond (Nat.beq k 1681250) (0, 1081) ((0, 0)))))) (cond (Nat.beq k 1771938) (0, 516) (cond (Nat.blt k 1798946) (cond (Nat.blt k 1798498) (cond (Nat.beq k 1789090) (0, 2600) (0, 0)) (cond (Nat.beq k 1798498) (0, 1440) ((0, 0)))) (cond (Nat.beq k 1798946) (0, 1553) (cond (Nat.blt k 2017186) (cond (Nat.beq k 1801250) (0, 196) (0, 0)) (cond (Nat.beq k 2017186) (0, 5623) ((0, 0)))))))) (cond (Nat.beq k 2026594) (0, 4155) (cond (Nat.blt k 2151394) (cond (Nat.blt k 2039138) (cond (Nat.blt k 2031842) (cond (Nat.beq k 2031394) (0, 1206) (0, 0)) (cond (Nat.beq k 2031842) (0, 13012) (cond (Nat.beq k 2034146) (0, 1299) (0, 0)))) (cond (Nat.beq k 2039138) (0, 10471) (cond (Nat.blt k 2147042) (cond (Nat.beq k 2146594) (0, 15360) (0, 0)) (cond (Nat.beq k 2147042) (0, 6436) ((0, 0)))))) (cond (Nat.beq k 2151394) (0, 825) (cond (Nat.blt k 2161442) (cond (Nat.blt k 2161250) (cond (Nat.beq k 2151842) (0, 1927) (0, 0)) (cond (Nat.beq k 2161250) (0, 495) ((0, 0)))) (cond (Nat.beq k 2161442) (0, 2018) (cond (Nat.blt k 2276898) (cond (Nat.beq k 2276834) (0, 1638) (0, 0)) (cond (Nat.beq k 2276898) (0, 4565) ((0, 0)))))))))) (cond (Nat.beq k 2279394) (0, 3653) (cond (Nat.blt k 2521698) (cond (Nat.blt k 2512034) (cond (Nat.blt k 2495138) (cond (Nat.blt k 2487586) (cond (Nat.beq k 2394338) (0, 644) (0, 0)) (cond (Nat.beq k 2487586) (0, 410) (cond (Nat.beq k 2492386) (0, 1161) (0, 0)))) (cond (Nat.beq k 2495138) (0, 1438) (cond (Nat.blt k 2509538) (cond (Nat.beq k 2499938) (0, 2563) (0, 0)) (cond (Nat.beq k 2509538) (0, 11103) ((0, 0)))))) (cond (Nat.beq k 2512034) (0, 1463) (cond (Nat.blt k 2514594) (cond (Nat.blt k 2514338) (cond (Nat.beq k 2512290) (0, 515) (0, 0)) (cond (Nat.beq k 2514338) (0, 1316) ((0, 0)))) (cond (Nat.beq k 2514594) (0, 905) (cond (Nat.blt k 2519394) (cond (Nat.beq k 2517090) (0, 720) (0, 0)) (cond (Nat.beq k 2519394) (0, 2087) ((0, 0)))))))) (cond (Nat.beq k 2521698) (0, 723) (cond (Nat.blt k 2756898) (cond (Nat.blt k 2627234) (cond (Nat.blt k 2622434) (cond (Nat.beq k 2615138) (0, 4730) (0, 0)) (cond (Nat.beq k 2622434) (0, 3707) ((0, 0)))) (cond (Nat.beq k 2627234) (0, 7931) (cond (Nat.blt k 2634786) (cond (Nat.beq k 2634594) (0, 920) (0, 0)) (cond (Nat.beq k 2634786) (0, 1011) ((0, 0)))))) (cond (Nat.beq k 2756898) (0, 497) (cond (Nat.blt k 2989794) (cond (Nat.blt k 2987490) (cond (Nat.beq k 2874146) (0, 13164) (0, 0)) (cond (Nat.beq k 2987490) (0, 1097) ((0, 0)))) (cond (Nat.beq k 2989794) (0, 3644) (cond (Nat.blt k 3237090) (cond (Nat.beq k 3105378) (0, 2545) (0, 0)) (cond (Nat.beq k 3237090) (0, 2430) ((0, 0)))))))))))
private def p3BST_35 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2492387) (cond (Nat.blt k 2036195) (cond (Nat.blt k 1798499) (cond (Nat.blt k 1678947) (cond (Nat.blt k 1673891) (cond (Nat.beq k 1671587) (0, 4663) (0, 0)) (cond (Nat.beq k 1673891) (0, 4487) ((0, 0)))) (cond (Nat.beq k 1678947) (0, 7377) (cond (Nat.blt k 1791587) (cond (Nat.beq k 1789091) (0, 5947) (0, 0)) (cond (Nat.beq k 1791587) (0, 1605) ((0, 0)))))) (cond (Nat.beq k 1798499) (0, 681) (cond (Nat.blt k 2031395) (cond (Nat.blt k 2026787) (cond (Nat.beq k 1798947) (0, 1229) (0, 0)) (cond (Nat.beq k 2026787) (0, 9484) ((0, 0)))) (cond (Nat.beq k 2031395) (0, 2284) (cond (Nat.blt k 2034147) (cond (Nat.beq k 2031843) (0, 1363) (0, 0)) (cond (Nat.beq k 2034147) (0, 725) ((0, 0)))))))) (cond (Nat.beq k 2036195) (0, 753) (cond (Nat.blt k 2159139) (cond (Nat.blt k 2149539) (cond (Nat.blt k 2147043) (cond (Nat.beq k 2036643) (0, 2100) (0, 0)) (cond (Nat.beq k 2147043) (0, 2570) ((0, 0)))) (cond (Nat.beq k 2149539) (0, 4959) (cond (Nat.blt k 2151843) (cond (Nat.beq k 2151395) (0, 1343) (0, 0)) (cond (Nat.beq k 2151843) (0, 1616) ((0, 0)))))) (cond (Nat.beq k 2159139) (0, 1261) (cond (Nat.blt k 2394147) (cond (Nat.blt k 2279395) (cond (Nat.beq k 2276835) (0, 7374) (0, 0)) (cond (Nat.beq k 2279395) (0, 1027) ((0, 0)))) (cond (Nat.beq k 2394147) (0, 56) (cond (Nat.blt k 2394595) (cond (Nat.beq k 2394339) (0, 859) (0, 0)) (cond (Nat.beq k 2394595) (0, 2396) ((0, 0)))))))))) (cond (Nat.beq k 2492387) (0, 835) (cond (Nat.blt k 2519395) (cond (Nat.blt k 2512291) (cond (Nat.blt k 2499939) (cond (Nat.blt k 2497187) (cond (Nat.beq k 2495139) (0, 704) (0, 0)) (cond (Nat.beq k 2497187) (0, 851) ((0, 0)))) (cond (Nat.beq k 2499939) (0, 6496) (cond (Nat.blt k 2512035) (cond (Nat.beq k 2507235) (0, 5000) (0, 0)) (cond (Nat.beq k 2512035) (0, 804) ((0, 0)))))) (cond (Nat.beq k 2512291) (0, 503) (cond (Nat.blt k 2516643) (cond (Nat.blt k 2514595) (cond (Nat.beq k 2514339) (0, 11594) (0, 0)) (cond (Nat.beq k 2514595) (0, 1324) ((0, 0)))) (cond (Nat.beq k 2516643) (0, 475) (cond (Nat.blt k 2519139) (cond (Nat.beq k 2517091) (0, 1575) (0, 0)) (cond (Nat.beq k 2519139) (0, 907) ((0, 0)))))))) (cond (Nat.beq k 2519395) (0, 682) (cond (Nat.blt k 2641699) (cond (Nat.blt k 2632035) (cond (Nat.blt k 2627235) (cond (Nat.beq k 2615139) (0, 369) (0, 0)) (cond (Nat.beq k 2627235) (0, 1227) ((0, 0)))) (cond (Nat.beq k 2632035) (0, 2008) (cond (Nat.blt k 2634787) (cond (Nat.beq k 2632291) (0, 1076) (0, 0)) (cond (Nat.beq k 2634787) (0, 1145) ((0, 0)))))) (cond (Nat.beq k 2641699) (0, 427) (cond (Nat.blt k 2989795) (cond (Nat.blt k 2987491) (cond (Nat.beq k 2874147) (0, 747) (0, 0)) (cond (Nat.beq k 2987491) (0, 925) ((0, 0)))) (cond (Nat.beq k 2989795) (0, 2341) (cond (Nat.beq k 2990179) (0, 2008) (0, 0)))))))))
private def p3BST_36 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2156836) (cond (Nat.blt k 2031396) (cond (Nat.blt k 1786788) (cond (Nat.blt k 1673892) (cond (Nat.blt k 1671588) (cond (Nat.beq k 1654436) (0, 13592) (0, 0)) (cond (Nat.beq k 1671588) (0, 6075) ((0, 0)))) (cond (Nat.beq k 1673892) (0, 5589) (cond (Nat.blt k 1678948) (cond (Nat.beq k 1676388) (0, 1819) (0, 0)) (cond (Nat.beq k 1678948) (0, 17576) ((0, 0)))))) (cond (Nat.beq k 1786788) (0, 1867) (cond (Nat.blt k 2021988) (cond (Nat.blt k 1798948) (cond (Nat.beq k 1791588) (0, 4067) (0, 0)) (cond (Nat.beq k 1798948) (0, 1483) ((0, 0)))) (cond (Nat.beq k 2021988) (0, 5041) (cond (Nat.blt k 2026788) (cond (Nat.beq k 2024484) (0, 12050) (0, 0)) (cond (Nat.beq k 2026788) (0, 4944) ((0, 0)))))))) (cond (Nat.beq k 2031396) (0, 4444) (cond (Nat.blt k 2149540) (cond (Nat.blt k 2036644) (cond (Nat.blt k 2036196) (cond (Nat.beq k 2031844) (0, 1311) (0, 0)) (cond (Nat.beq k 2036196) (19, 725) ((0, 0)))) (cond (Nat.beq k 2036644) (0, 524) (cond (Nat.blt k 2147044) (cond (Nat.beq k 2139684) (0, 9327) (0, 0)) (cond (Nat.beq k 2147044) (0, 2520) ((0, 0)))))) (cond (Nat.beq k 2149540) (0, 3289) (cond (Nat.blt k 2156196) (cond (Nat.blt k 2151844) (cond (Nat.beq k 2151396) (0, 836) (0, 0)) (cond (Nat.beq k 2151844) (0, 1695) ((0, 0)))) (cond (Nat.beq k 2156196) (0, 517) (cond (Nat.beq k 2156644) (0, 2647) (0, 0)))))))) (cond (Nat.beq k 2156836) (0, 6249) (cond (Nat.blt k 2519140) (cond (Nat.blt k 2497188) (cond (Nat.blt k 2279396) (cond (Nat.blt k 2278948) (cond (Nat.beq k 2276836) (0, 1455) (0, 0)) (cond (Nat.beq k 2278948) (0, 842) ((0, 0)))) (cond (Nat.beq k 2279396) (0, 1825) (cond (Nat.blt k 2492388) (cond (Nat.beq k 2394532) (0, 2668) (0, 0)) (cond (Nat.beq k 2492388) (0, 669) ((0, 0)))))) (cond (Nat.beq k 2497188) (0, 699) (cond (Nat.blt k 2512036) (cond (Nat.blt k 2504740) (cond (Nat.beq k 2499940) (0, 1990) (0, 0)) (cond (Nat.beq k 2504740) (0, 2129) ((0, 0)))) (cond (Nat.beq k 2512036) (0, 3083) (cond (Nat.blt k 2517092) (cond (Nat.beq k 2514340) (0, 1205) (0, 0)) (cond (Nat.beq k 2517092) (0, 1729) ((0, 0)))))))) (cond (Nat.beq k 2519140) (0, 4505) (cond (Nat.blt k 2639396) (cond (Nat.blt k 2632036) (cond (Nat.blt k 2627236) (cond (Nat.beq k 2617636) (0, 1796) (0, 0)) (cond (Nat.beq k 2627236) (0, 7910) ((0, 0)))) (cond (Nat.beq k 2632036) (0, 821) (cond (Nat.blt k 2634788) (cond (Nat.beq k 2632292) (0, 1186) (0, 0)) (cond (Nat.beq k 2634788) (0, 1325) ((0, 0)))))) (cond (Nat.beq k 2639396) (0, 253) (cond (Nat.blt k 2987684) (cond (Nat.blt k 2987492) (cond (Nat.beq k 2987236) (0, 144) (0, 0)) (cond (Nat.beq k 2987492) (0, 3272) ((0, 0)))) (cond (Nat.beq k 2987684) (0, 1365) (cond (Nat.beq k 2999780) (0, 696) (0, 0)))))))))
private def p3BST_37 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161637) (cond (Nat.blt k 2038949) (cond (Nat.blt k 1798949) (cond (Nat.blt k 1678693) (cond (Nat.blt k 1671589) (cond (Nat.beq k 1654437) (0, 4031) (0, 0)) (cond (Nat.beq k 1671589) (0, 2004) (cond (Nat.beq k 1676389) (0, 861) (0, 0)))) (cond (Nat.beq k 1678693) (0, 11535) (cond (Nat.blt k 1796389) (cond (Nat.beq k 1791589) (0, 2571) (0, 0)) (cond (Nat.beq k 1796389) (0, 8552) ((0, 0)))))) (cond (Nat.beq k 1798949) (0, 728) (cond (Nat.blt k 2031845) (cond (Nat.blt k 2026789) (cond (Nat.beq k 2024485) (0, 8304) (0, 0)) (cond (Nat.beq k 2026789) (0, 11704) ((0, 0)))) (cond (Nat.beq k 2031845) (0, 6109) (cond (Nat.blt k 2036645) (cond (Nat.beq k 2036197) (0, 1075) (0, 0)) (cond (Nat.beq k 2036645) (0, 574) ((0, 0)))))))) (cond (Nat.beq k 2038949) (0, 975) (cond (Nat.blt k 2144485) (cond (Nat.blt k 2041637) (cond (Nat.blt k 2041445) (cond (Nat.beq k 2040997) (0, 1060) (0, 0)) (cond (Nat.beq k 2041445) (0, 3144) ((0, 0)))) (cond (Nat.beq k 2041637) (0, 1871) (cond (Nat.blt k 2139685) (cond (Nat.beq k 2122533) (0, 3142) (0, 0)) (cond (Nat.beq k 2139685) (0, 1945) ((0, 0)))))) (cond (Nat.beq k 2144485) (0, 3659) (cond (Nat.blt k 2154341) (cond (Nat.blt k 2151845) (cond (Nat.beq k 2149541) (0, 4995) (0, 0)) (cond (Nat.beq k 2151845) (0, 2024) ((0, 0)))) (cond (Nat.beq k 2154341) (0, 595) (cond (Nat.blt k 2156645) (cond (Nat.beq k 2156197) (0, 1312) (0, 0)) (cond (Nat.beq k 2156645) (0, 1898) ((0, 0)))))))))) (cond (Nat.beq k 2161637) (0, 3345) (cond (Nat.blt k 2519141) (cond (Nat.blt k 2499941) (cond (Nat.blt k 2279397) (cond (Nat.blt k 2276645) (cond (Nat.beq k 2276197) (0, 620) (0, 0)) (cond (Nat.beq k 2276645) (0, 2517) (cond (Nat.beq k 2276837) (0, 7128) (0, 0)))) (cond (Nat.beq k 2279397) (0, 6237) (cond (Nat.blt k 2497189) (cond (Nat.beq k 2394533) (0, 2572) (0, 0)) (cond (Nat.beq k 2497189) (0, 1022) ((0, 0)))))) (cond (Nat.beq k 2499941) (0, 2026) (cond (Nat.blt k 2512037) (cond (Nat.blt k 2504741) (cond (Nat.beq k 2501989) (0, 456) (0, 0)) (cond (Nat.beq k 2504741) (0, 318) ((0, 0)))) (cond (Nat.beq k 2512037) (0, 6464) (cond (Nat.blt k 2517093) (cond (Nat.beq k 2514533) (0, 1354) (0, 0)) (cond (Nat.beq k 2517093) (0, 1147) ((0, 0)))))))) (cond (Nat.beq k 2519141) (0, 5192) (cond (Nat.blt k 2637093) (cond (Nat.blt k 2632037) (cond (Nat.blt k 2617637) (cond (Nat.beq k 2521893) (0, 3078) (0, 0)) (cond (Nat.beq k 2617637) (0, 1978) ((0, 0)))) (cond (Nat.beq k 2632037) (0, 6685) (cond (Nat.blt k 2636837) (cond (Nat.beq k 2634789) (0, 1599) (0, 0)) (cond (Nat.beq k 2636837) (0, 2920) ((0, 0)))))) (cond (Nat.beq k 2637093) (0, 1632) (cond (Nat.blt k 2987685) (cond (Nat.blt k 2987493) (cond (Nat.beq k 2987237) (0, 1243) (0, 0)) (cond (Nat.beq k 2987493) (0, 1027) ((0, 0)))) (cond (Nat.beq k 2987685) (0, 505) (cond (Nat.blt k 2999781) (cond (Nat.beq k 2994597) (0, 375) (0, 0)) (cond (Nat.beq k 2999781) (0, 7175) ((0, 0)))))))))))
private def p3BST_38 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161446) (cond (Nat.blt k 2036198) (cond (Nat.blt k 1801446) (cond (Nat.blt k 1681190) (cond (Nat.blt k 1676390) (cond (Nat.beq k 1654438) (0, 6496) (0, 0)) (cond (Nat.beq k 1676390) (0, 4865) (cond (Nat.beq k 1678694) (0, 5696) (0, 0)))) (cond (Nat.beq k 1681190) (0, 2595) (cond (Nat.blt k 1796390) (cond (Nat.beq k 1791590) (0, 1639) (0, 0)) (cond (Nat.beq k 1796390) (0, 14293) ((0, 0)))))) (cond (Nat.beq k 1801446) (0, 574) (cond (Nat.blt k 2026790) (cond (Nat.blt k 2024486) (cond (Nat.beq k 2007334) (0, 10864) (0, 0)) (cond (Nat.beq k 2024486) (0, 3460) ((0, 0)))) (cond (Nat.beq k 2026790) (0, 1360) (cond (Nat.blt k 2031846) (cond (Nat.beq k 2029286) (0, 3696) (0, 0)) (cond (Nat.beq k 2031846) (0, 1233) ((0, 0)))))))) (cond (Nat.beq k 2036198) (0, 602) (cond (Nat.blt k 2144486) (cond (Nat.blt k 2122534) (cond (Nat.blt k 2040998) (cond (Nat.beq k 2036646) (0, 1464) (0, 0)) (cond (Nat.beq k 2040998) (0, 1378) (cond (Nat.beq k 2041446) (0, 3598) (0, 0)))) (cond (Nat.beq k 2122534) (0, 3006) (cond (Nat.blt k 2142182) (cond (Nat.beq k 2139686) (0, 6889) (0, 0)) (cond (Nat.beq k 2142182) (0, 1270) ((0, 0)))))) (cond (Nat.beq k 2144486) (0, 1296) (cond (Nat.blt k 2156198) (cond (Nat.blt k 2151846) (cond (Nat.beq k 2149542) (0, 833) (0, 0)) (cond (Nat.beq k 2151846) (0, 660) ((0, 0)))) (cond (Nat.beq k 2156198) (0, 943) (cond (Nat.blt k 2160998) (cond (Nat.beq k 2156646) (0, 1580) (0, 0)) (cond (Nat.beq k 2160998) (0, 461) ((0, 0)))))))))) (cond (Nat.beq k 2161446) (0, 776) (cond (Nat.blt k 2519590) (cond (Nat.blt k 2501990) (cond (Nat.blt k 2279398) (cond (Nat.blt k 2276198) (cond (Nat.beq k 2161638) (0, 745) (0, 0)) (cond (Nat.beq k 2276198) (0, 711) (cond (Nat.beq k 2276646) (0, 1576) (0, 0)))) (cond (Nat.beq k 2279398) (0, 4127) (cond (Nat.blt k 2497190) (cond (Nat.beq k 2394534) (0, 4976) (0, 0)) (cond (Nat.beq k 2497190) (0, 1250) ((0, 0)))))) (cond (Nat.beq k 2501990) (0, 756) (cond (Nat.blt k 2514534) (cond (Nat.blt k 2509542) (cond (Nat.beq k 2504742) (0, 1325) (0, 0)) (cond (Nat.beq k 2509542) (0, 2644) ((0, 0)))) (cond (Nat.beq k 2514534) (0, 685) (cond (Nat.blt k 2519142) (cond (Nat.beq k 2517094) (0, 1109) (0, 0)) (cond (Nat.beq k 2519142) (0, 2182) ((0, 0)))))))) (cond (Nat.beq k 2519590) (0, 1378) (cond (Nat.blt k 2757094) (cond (Nat.blt k 2632038) (cond (Nat.blt k 2617638) (cond (Nat.beq k 2521894) (0, 4906) (0, 0)) (cond (Nat.beq k 2617638) (0, 1390) (cond (Nat.beq k 2622438) (0, 612) (0, 0)))) (cond (Nat.beq k 2632038) (0, 2740) (cond (Nat.blt k 2636838) (cond (Nat.beq k 2634790) (0, 1271) (0, 0)) (cond (Nat.beq k 2636838) (0, 2880) ((0, 0)))))) (cond (Nat.beq k 2757094) (0, 748) (cond (Nat.blt k 2987686) (cond (Nat.blt k 2987494) (cond (Nat.beq k 2987238) (0, 1191) (0, 0)) (cond (Nat.beq k 2987494) (0, 274) ((0, 0)))) (cond (Nat.beq k 2987686) (0, 398) (cond (Nat.blt k 2999782) (cond (Nat.beq k 2992294) (0, 770) (0, 0)) (cond (Nat.beq k 2999782) (0, 5783) ((0, 0)))))))))))
private def p3BST_39 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279399) (cond (Nat.blt k 2036647) (cond (Nat.blt k 1798695) (cond (Nat.blt k 1681191) (cond (Nat.blt k 1676391) (cond (Nat.beq k 1654439) (0, 1405) (0, 0)) (cond (Nat.beq k 1676391) (0, 6295) (cond (Nat.beq k 1678887) (0, 6059) (0, 0)))) (cond (Nat.beq k 1681191) (0, 636) (cond (Nat.blt k 1796391) (cond (Nat.beq k 1789095) (0, 1430) (0, 0)) (cond (Nat.beq k 1796391) (0, 2157) ((0, 0)))))) (cond (Nat.beq k 1798695) (0, 818) (cond (Nat.blt k 2026983) (cond (Nat.blt k 2007335) (cond (Nat.beq k 1801447) (0, 4562) (0, 0)) (cond (Nat.beq k 2007335) (11, 6095) (cond (Nat.beq k 2024487) (0, 4190) (0, 0)))) (cond (Nat.beq k 2026983) (0, 1497) (cond (Nat.blt k 2034343) (cond (Nat.beq k 2029287) (0, 1980) (0, 0)) (cond (Nat.beq k 2034343) (0, 3469) ((0, 0)))))))) (cond (Nat.beq k 2036647) (0, 736) (cond (Nat.blt k 2154343) (cond (Nat.blt k 2144487) (cond (Nat.blt k 2041447) (cond (Nat.beq k 2040999) (0, 687) (0, 0)) (cond (Nat.beq k 2041447) (0, 1648) (cond (Nat.beq k 2142183) (0, 6503) (0, 0)))) (cond (Nat.beq k 2144487) (0, 4174) (cond (Nat.blt k 2149543) (cond (Nat.beq k 2149287) (0, 1682) (0, 0)) (cond (Nat.beq k 2149543) (0, 691) ((0, 0)))))) (cond (Nat.beq k 2154343) (0, 862) (cond (Nat.blt k 2160999) (cond (Nat.blt k 2159335) (cond (Nat.beq k 2156647) (0, 1525) (0, 0)) (cond (Nat.beq k 2159335) (0, 7221) ((0, 0)))) (cond (Nat.beq k 2160999) (0, 639) (cond (Nat.blt k 2276647) (cond (Nat.beq k 2161447) (0, 928) (0, 0)) (cond (Nat.beq k 2276647) (0, 2086) ((0, 0)))))))))) (cond (Nat.beq k 2279399) (0, 1822) (cond (Nat.blt k 2521895) (cond (Nat.blt k 2504743) (cond (Nat.blt k 2397031) (cond (Nat.blt k 2394343) (cond (Nat.beq k 2393895) (0, 355) (0, 0)) (cond (Nat.beq k 2394343) (0, 818) (cond (Nat.beq k 2394535) (0, 537) (0, 0)))) (cond (Nat.beq k 2397031) (0, 3314) (cond (Nat.blt k 2501991) (cond (Nat.beq k 2497383) (0, 4446) (0, 0)) (cond (Nat.beq k 2501991) (0, 698) ((0, 0)))))) (cond (Nat.beq k 2504743) (0, 10034) (cond (Nat.blt k 2516839) (cond (Nat.blt k 2514535) (cond (Nat.beq k 2509543) (0, 2644) (0, 0)) (cond (Nat.beq k 2514535) (0, 3477) ((0, 0)))) (cond (Nat.beq k 2516839) (0, 3306) (cond (Nat.blt k 2519591) (cond (Nat.beq k 2517095) (0, 3629) (0, 0)) (cond (Nat.beq k 2519591) (0, 1792) ((0, 0)))))))) (cond (Nat.beq k 2521895) (0, 1254) (cond (Nat.blt k 2967783) (cond (Nat.blt k 2636839) (cond (Nat.blt k 2622439) (cond (Nat.beq k 2617639) (0, 1327) (0, 0)) (cond (Nat.beq k 2622439) (0, 2262) (cond (Nat.beq k 2634791) (6, 1494) (0, 0)))) (cond (Nat.beq k 2636839) (0, 3478) (cond (Nat.blt k 2641895) (cond (Nat.beq k 2641639) (0, 2697) (0, 0)) (cond (Nat.beq k 2641895) (0, 1544) ((0, 0)))))) (cond (Nat.beq k 2967783) (0, 1067) (cond (Nat.blt k 2989991) (cond (Nat.blt k 2987687) (cond (Nat.beq k 2987239) (0, 2732) (0, 0)) (cond (Nat.beq k 2987687) (0, 1053) ((0, 0)))) (cond (Nat.beq k 2989991) (0, 1141) (cond (Nat.blt k 2999783) (cond (Nat.beq k 2999399) (0, 787) (0, 0)) (cond (Nat.beq k 2999783) (0, 2714) ((0, 0)))))))))))
private def p3BST_40 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2278696) (cond (Nat.blt k 2041000) (cond (Nat.blt k 1801448) (cond (Nat.blt k 1681192) (cond (Nat.blt k 1673896) (cond (Nat.beq k 1664040) (0, 8177) (0, 0)) (cond (Nat.beq k 1673896) (0, 753) (cond (Nat.beq k 1678888) (0, 1962) (0, 0)))) (cond (Nat.beq k 1681192) (0, 1299) (cond (Nat.blt k 1798888) (cond (Nat.beq k 1796392) (0, 9393) (0, 0)) (cond (Nat.beq k 1798888) (0, 696) ((0, 0)))))) (cond (Nat.beq k 1801448) (0, 7583) (cond (Nat.blt k 2031592) (cond (Nat.blt k 2026984) (cond (Nat.beq k 2007336) (0, 2486) (0, 0)) (cond (Nat.beq k 2026984) (0, 770) (cond (Nat.beq k 2029288) (0, 13104) (0, 0)))) (cond (Nat.beq k 2031592) (0, 5642) (cond (Nat.blt k 2036648) (cond (Nat.beq k 2034344) (0, 1251) (0, 0)) (cond (Nat.beq k 2036648) (0, 404) ((0, 0)))))))) (cond (Nat.beq k 2041000) (0, 632) (cond (Nat.blt k 2149544) (cond (Nat.blt k 2144488) (cond (Nat.blt k 2125032) (cond (Nat.beq k 2041448) (0, 974) (0, 0)) (cond (Nat.beq k 2125032) (0, 1936) (cond (Nat.beq k 2142184) (0, 3504) (0, 0)))) (cond (Nat.beq k 2144488) (0, 5923) (cond (Nat.blt k 2149288) (cond (Nat.beq k 2146984) (0, 4544) (0, 0)) (cond (Nat.beq k 2149288) (0, 2898) ((0, 0)))))) (cond (Nat.beq k 2149544) (0, 10894) (cond (Nat.blt k 2161000) (cond (Nat.blt k 2156648) (cond (Nat.beq k 2154344) (0, 763) (0, 0)) (cond (Nat.beq k 2156648) (0, 1484) ((0, 0)))) (cond (Nat.beq k 2161000) (0, 460) (cond (Nat.blt k 2276648) (cond (Nat.beq k 2161448) (0, 715) (0, 0)) (cond (Nat.beq k 2276648) (0, 715) ((0, 0)))))))))) (cond (Nat.beq k 2278696) (0, 498) (cond (Nat.blt k 2617640) (cond (Nat.blt k 2502440) (cond (Nat.blt k 2495080) (cond (Nat.blt k 2397032) (cond (Nat.beq k 2393896) (0, 660) (0, 0)) (cond (Nat.beq k 2397032) (0, 830) (cond (Nat.beq k 2492584) (0, 530) (0, 0)))) (cond (Nat.beq k 2495080) (0, 1659) (cond (Nat.blt k 2501992) (cond (Nat.beq k 2497384) (0, 1037) (0, 0)) (cond (Nat.beq k 2501992) (0, 628) ((0, 0)))))) (cond (Nat.beq k 2502440) (0, 1431) (cond (Nat.blt k 2514344) (cond (Nat.blt k 2513896) (cond (Nat.beq k 2509544) (0, 3423) (0, 0)) (cond (Nat.beq k 2513896) (0, 896) ((0, 0)))) (cond (Nat.beq k 2514344) (0, 2411) (cond (Nat.blt k 2517096) (cond (Nat.beq k 2514536) (0, 5586) (0, 0)) (cond (Nat.beq k 2517096) (0, 1071) ((0, 0)))))))) (cond (Nat.beq k 2617640) (0, 676) (cond (Nat.blt k 2874536) (cond (Nat.blt k 2636840) (cond (Nat.blt k 2627240) (cond (Nat.beq k 2622440) (0, 1178) (0, 0)) (cond (Nat.beq k 2627240) (0, 7102) (cond (Nat.beq k 2634792) (0, 1805) (0, 0)))) (cond (Nat.beq k 2636840) (0, 719) (cond (Nat.blt k 2641640) (cond (Nat.beq k 2639592) (0, 4950) (0, 0)) (cond (Nat.beq k 2641640) (0, 1192) ((0, 0)))))) (cond (Nat.beq k 2874536) (0, 4310) (cond (Nat.blt k 2987688) (cond (Nat.blt k 2987432) (cond (Nat.beq k 2967784) (0, 933) (0, 0)) (cond (Nat.beq k 2987432) (0, 2008) ((0, 0)))) (cond (Nat.beq k 2987688) (0, 872) (cond (Nat.blt k 3237096) (cond (Nat.beq k 3105384) (0, 1011) (0, 0)) (cond (Nat.beq k 3237096) (0, 534) ((0, 0)))))))))))
private def p3BST_41 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2495081) (cond (Nat.blt k 2125033) (cond (Nat.blt k 1798889) (cond (Nat.blt k 1673897) (cond (Nat.blt k 1671145) (cond (Nat.beq k 1664041) (21, 1125) (0, 0)) (cond (Nat.beq k 1671145) (0, 1000) (cond (Nat.beq k 1671593) (0, 10581) (0, 0)))) (cond (Nat.beq k 1673897) (0, 3680) (cond (Nat.blt k 1681193) (cond (Nat.beq k 1678889) (0, 3382) (0, 0)) (cond (Nat.beq k 1681193) (0, 2287) ((0, 0)))))) (cond (Nat.beq k 1798889) (0, 1334) (cond (Nat.blt k 2031785) (cond (Nat.blt k 2029289) (cond (Nat.beq k 2026985) (0, 2563) (0, 0)) (cond (Nat.beq k 2029289) (0, 1322) ((0, 0)))) (cond (Nat.beq k 2031785) (0, 4288) (cond (Nat.blt k 2041449) (cond (Nat.beq k 2034345) (0, 662) (0, 0)) (cond (Nat.beq k 2041449) (0, 438) ((0, 0)))))))) (cond (Nat.beq k 2125033) (0, 6211) (cond (Nat.blt k 2276841) (cond (Nat.blt k 2149545) (cond (Nat.blt k 2146985) (cond (Nat.beq k 2142185) (0, 9538) (0, 0)) (cond (Nat.beq k 2146985) (0, 1722) (cond (Nat.beq k 2149289) (0, 9273) (0, 0)))) (cond (Nat.beq k 2149545) (0, 2959) (cond (Nat.blt k 2161449) (cond (Nat.beq k 2154345) (0, 809) (0, 0)) (cond (Nat.beq k 2161449) (0, 3092) ((0, 0)))))) (cond (Nat.beq k 2276841) (0, 2476) (cond (Nat.blt k 2394345) (cond (Nat.blt k 2393897) (cond (Nat.beq k 2278697) (0, 617) (0, 0)) (cond (Nat.beq k 2393897) (0, 365) ((0, 0)))) (cond (Nat.beq k 2394345) (0, 736) (cond (Nat.blt k 2397097) (cond (Nat.beq k 2397033) (0, 1336) (0, 0)) (cond (Nat.beq k 2397097) (0, 749) ((0, 0)))))))))) (cond (Nat.beq k 2495081) (0, 3207) (cond (Nat.blt k 2622441) (cond (Nat.blt k 2513897) (cond (Nat.blt k 2511593) (cond (Nat.blt k 2502441) (cond (Nat.beq k 2497385) (0, 1964) (0, 0)) (cond (Nat.beq k 2502441) (0, 1543) (cond (Nat.beq k 2509545) (0, 2535) (0, 0)))) (cond (Nat.beq k 2511593) (0, 2816) (cond (Nat.blt k 2512233) (cond (Nat.beq k 2512041) (0, 830) (0, 0)) (cond (Nat.beq k 2512233) (0, 5022) ((0, 0)))))) (cond (Nat.beq k 2513897) (0, 3088) (cond (Nat.blt k 2517097) (cond (Nat.blt k 2514729) (cond (Nat.beq k 2514345) (0, 3287) (0, 0)) (cond (Nat.beq k 2514729) (0, 731) ((0, 0)))) (cond (Nat.beq k 2517097) (0, 4090) (cond (Nat.blt k 2615081) (cond (Nat.beq k 2522089) (0, 2199) (0, 0)) (cond (Nat.beq k 2615081) (0, 3313) ((0, 0)))))))) (cond (Nat.beq k 2622441) (0, 6329) (cond (Nat.blt k 2874537) (cond (Nat.blt k 2639593) (cond (Nat.blt k 2634793) (cond (Nat.beq k 2627241) (0, 2247) (0, 0)) (cond (Nat.beq k 2634793) (7, 13257) (cond (Nat.beq k 2637289) (0, 988) (0, 0)))) (cond (Nat.beq k 2639593) (0, 4112) (cond (Nat.blt k 2759593) (cond (Nat.beq k 2641641) (0, 3776) (0, 0)) (cond (Nat.beq k 2759593) (0, 4619) ((0, 0)))))) (cond (Nat.beq k 2874537) (0, 3060) (cond (Nat.blt k 2987689) (cond (Nat.blt k 2987433) (cond (Nat.beq k 2967785) (0, 1087) (0, 0)) (cond (Nat.beq k 2987433) (0, 821) ((0, 0)))) (cond (Nat.beq k 2987689) (0, 869) (cond (Nat.blt k 3237097) (cond (Nat.beq k 3105385) (0, 2184) (0, 0)) (cond (Nat.beq k 3237097) (0, 742) ((0, 0)))))))))))
private def p3BST_42 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2397034) (cond (Nat.blt k 2039146) (cond (Nat.blt k 1791594) (cond (Nat.blt k 1671594) (cond (Nat.blt k 1668842) (cond (Nat.beq k 1664042) (15, 1348) (0, 0)) (cond (Nat.beq k 1668842) (0, 4116) (cond (Nat.beq k 1671146) (0, 3069) (0, 0)))) (cond (Nat.beq k 1671594) (0, 5076) (cond (Nat.blt k 1791146) (cond (Nat.beq k 1678890) (0, 4903) (0, 0)) (cond (Nat.beq k 1791146) (0, 382) ((0, 0)))))) (cond (Nat.beq k 1791594) (0, 1004) (cond (Nat.blt k 2026986) (cond (Nat.blt k 1801194) (cond (Nat.beq k 1798890) (0, 1145) (0, 0)) (cond (Nat.beq k 1801194) (0, 1365) (cond (Nat.beq k 2026794) (0, 7219) (0, 0)))) (cond (Nat.beq k 2026986) (0, 2758) (cond (Nat.blt k 2036394) (cond (Nat.beq k 2031786) (0, 1178) (0, 0)) (cond (Nat.beq k 2036394) (0, 2003) ((0, 0)))))))) (cond (Nat.beq k 2039146) (0, 9080) (cond (Nat.blt k 2159146) (cond (Nat.blt k 2149290) (cond (Nat.blt k 2125034) (cond (Nat.beq k 2041450) (0, 218) (0, 0)) (cond (Nat.beq k 2125034) (0, 2314) (cond (Nat.beq k 2146986) (0, 7978) (0, 0)))) (cond (Nat.beq k 2149290) (0, 818) (cond (Nat.blt k 2154346) (cond (Nat.beq k 2151786) (0, 1937) (0, 0)) (cond (Nat.beq k 2154346) (0, 1147) ((0, 0)))))) (cond (Nat.beq k 2159146) (0, 1777) (cond (Nat.blt k 2279146) (cond (Nat.blt k 2276842) (cond (Nat.beq k 2161450) (0, 1334) (0, 0)) (cond (Nat.beq k 2276842) (0, 4101) (cond (Nat.beq k 2278698) (0, 691) (0, 0)))) (cond (Nat.beq k 2279146) (0, 2440) (cond (Nat.blt k 2394346) (cond (Nat.beq k 2281898) (0, 1747) (0, 0)) (cond (Nat.beq k 2394346) (0, 1540) ((0, 0)))))))))) (cond (Nat.beq k 2397034) (0, 4133) (cond (Nat.blt k 2622442) (cond (Nat.blt k 2512042) (cond (Nat.blt k 2506794) (cond (Nat.blt k 2495082) (cond (Nat.beq k 2477930) (0, 3516) (0, 0)) (cond (Nat.beq k 2495082) (0, 1379) (cond (Nat.beq k 2497386) (9, 2668) (0, 0)))) (cond (Nat.beq k 2506794) (0, 1362) (cond (Nat.blt k 2511594) (cond (Nat.beq k 2507242) (0, 4948) (0, 0)) (cond (Nat.beq k 2511594) (0, 811) ((0, 0)))))) (cond (Nat.beq k 2512042) (0, 4459) (cond (Nat.blt k 2519146) (cond (Nat.blt k 2514730) (cond (Nat.beq k 2514346) (0, 1645) (0, 0)) (cond (Nat.beq k 2514730) (0, 618) (cond (Nat.beq k 2517098) (0, 642) (0, 0)))) (cond (Nat.beq k 2519146) (0, 1342) (cond (Nat.blt k 2615082) (cond (Nat.beq k 2522090) (0, 5323) (0, 0)) (cond (Nat.beq k 2615082) (0, 7848) ((0, 0)))))))) (cond (Nat.beq k 2622442) (0, 2999) (cond (Nat.blt k 2967786) (cond (Nat.blt k 2641642) (cond (Nat.blt k 2632042) (cond (Nat.beq k 2627242) (0, 1178) (0, 0)) (cond (Nat.beq k 2632042) (0, 1234) (cond (Nat.beq k 2634794) (0, 1868) (0, 0)))) (cond (Nat.beq k 2641642) (0, 443) (cond (Nat.blt k 2874538) (cond (Nat.beq k 2757290) (0, 2559) (0, 0)) (cond (Nat.beq k 2874538) (0, 3354) ((0, 0)))))) (cond (Nat.beq k 2967786) (0, 1047) (cond (Nat.blt k 2990186) (cond (Nat.blt k 2987690) (cond (Nat.beq k 2987434) (0, 6170) (0, 0)) (cond (Nat.beq k 2987690) (0, 1027) ((0, 0)))) (cond (Nat.beq k 2990186) (0, 958) (cond (Nat.blt k 3237098) (cond (Nat.beq k 3105386) (0, 826) (0, 0)) (cond (Nat.beq k 3237098) (0, 203) ((0, 0)))))))))))
private def p3BST_43 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2394347) (cond (Nat.blt k 2039147) (cond (Nat.blt k 1791595) (cond (Nat.blt k 1675947) (cond (Nat.blt k 1668843) (cond (Nat.beq k 1664043) (0, 6488) (0, 0)) (cond (Nat.beq k 1668843) (0, 11628) (cond (Nat.beq k 1671595) (0, 9288) (0, 0)))) (cond (Nat.beq k 1675947) (0, 13662) (cond (Nat.blt k 1788843) (cond (Nat.beq k 1676395) (0, 1812) (0, 0)) (cond (Nat.beq k 1788843) (0, 1764) ((0, 0)))))) (cond (Nat.beq k 1791595) (0, 1376) (cond (Nat.blt k 2031787) (cond (Nat.blt k 2024043) (cond (Nat.beq k 1798891) (0, 1578) (0, 0)) (cond (Nat.beq k 2024043) (0, 5251) (cond (Nat.beq k 2024491) (0, 14536) (0, 0)))) (cond (Nat.beq k 2031787) (0, 1799) (cond (Nat.blt k 2036587) (cond (Nat.beq k 2034091) (0, 2248) (0, 0)) (cond (Nat.beq k 2036587) (0, 1234) ((0, 0)))))))) (cond (Nat.beq k 2039147) (0, 2942) (cond (Nat.blt k 2154347) (cond (Nat.blt k 2149483) (cond (Nat.blt k 2136939) (cond (Nat.beq k 2125035) (0, 2291) (0, 0)) (cond (Nat.beq k 2136939) (0, 3356) (cond (Nat.beq k 2146987) (0, 2654) (0, 0)))) (cond (Nat.beq k 2149483) (0, 2565) (cond (Nat.blt k 2154091) (cond (Nat.beq k 2151787) (0, 1674) (0, 0)) (cond (Nat.beq k 2154091) (0, 1425) ((0, 0)))))) (cond (Nat.beq k 2154347) (0, 1467) (cond (Nat.blt k 2276843) (cond (Nat.blt k 2159147) (cond (Nat.beq k 2156843) (0, 1385) (0, 0)) (cond (Nat.beq k 2159147) (0, 1231) ((0, 0)))) (cond (Nat.beq k 2276843) (0, 3090) (cond (Nat.blt k 2279147) (cond (Nat.beq k 2278699) (0, 371) (0, 0)) (cond (Nat.beq k 2279147) (0, 904) ((0, 0)))))))))) (cond (Nat.beq k 2394347) (0, 478) (cond (Nat.blt k 2519147) (cond (Nat.blt k 2511595) (cond (Nat.blt k 2497579) (cond (Nat.blt k 2477931) (cond (Nat.beq k 2394539) (0, 2375) (0, 0)) (cond (Nat.beq k 2477931) (12, 4520) (cond (Nat.beq k 2495083) (0, 6121) (0, 0)))) (cond (Nat.beq k 2497579) (0, 648) (cond (Nat.blt k 2507243) (cond (Nat.beq k 2504939) (0, 2171) (0, 0)) (cond (Nat.beq k 2507243) (0, 4341) ((0, 0)))))) (cond (Nat.beq k 2511595) (0, 3345) (cond (Nat.blt k 2514731) (cond (Nat.blt k 2514347) (cond (Nat.beq k 2512043) (0, 763) (0, 0)) (cond (Nat.beq k 2514347) (0, 1062) ((0, 0)))) (cond (Nat.beq k 2514731) (0, 3836) (cond (Nat.blt k 2517035) (cond (Nat.beq k 2516395) (0, 453) (0, 0)) (cond (Nat.beq k 2517035) (0, 540) ((0, 0)))))))) (cond (Nat.beq k 2519147) (0, 5775) (cond (Nat.blt k 2642091) (cond (Nat.blt k 2627243) (cond (Nat.blt k 2615083) (cond (Nat.beq k 2519531) (0, 633) (0, 0)) (cond (Nat.beq k 2615083) (0, 907) (cond (Nat.beq k 2620139) (0, 4145) (0, 0)))) (cond (Nat.beq k 2627243) (0, 3087) (cond (Nat.blt k 2634795) (cond (Nat.beq k 2632043) (0, 763) (0, 0)) (cond (Nat.beq k 2634795) (0, 1627) ((0, 0)))))) (cond (Nat.beq k 2642091) (0, 1) (cond (Nat.blt k 2987435) (cond (Nat.blt k 2967979) (cond (Nat.beq k 2874539) (0, 850) (0, 0)) (cond (Nat.beq k 2967979) (0, 153) ((0, 0)))) (cond (Nat.beq k 2987435) (0, 3625) (cond (Nat.blt k 2990187) (cond (Nat.beq k 2987691) (0, 13420) (0, 0)) (cond (Nat.beq k 2990187) (0, 935) ((0, 0)))))))))))
private def p3BST_44 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2497580) (cond (Nat.blt k 2136940) (cond (Nat.blt k 1788844) (cond (Nat.blt k 1673644) (cond (Nat.blt k 1671596) (cond (Nat.beq k 1668844) (0, 2319) (0, 0)) (cond (Nat.beq k 1671596) (0, 651) ((0, 0)))) (cond (Nat.beq k 1673644) (0, 13021) (cond (Nat.blt k 1676396) (cond (Nat.beq k 1675948) (0, 12361) (0, 0)) (cond (Nat.beq k 1676396) (0, 4511) ((0, 0)))))) (cond (Nat.beq k 1788844) (0, 2475) (cond (Nat.blt k 2036588) (cond (Nat.blt k 2031788) (cond (Nat.beq k 1791596) (0, 1852) (0, 0)) (cond (Nat.beq k 2031788) (0, 5874) ((0, 0)))) (cond (Nat.beq k 2036588) (0, 758) (cond (Nat.blt k 2134636) (cond (Nat.beq k 2041196) (0, 1506) (0, 0)) (cond (Nat.beq k 2134636) (0, 12176) ((0, 0)))))))) (cond (Nat.beq k 2136940) (0, 5785) (cond (Nat.blt k 2156844) (cond (Nat.blt k 2151788) (cond (Nat.blt k 2149484) (cond (Nat.beq k 2144492) (0, 6881) (0, 0)) (cond (Nat.beq k 2149484) (0, 1191) ((0, 0)))) (cond (Nat.beq k 2151788) (0, 2486) (cond (Nat.blt k 2156588) (cond (Nat.beq k 2154092) (0, 759) (0, 0)) (cond (Nat.beq k 2156588) (0, 852) ((0, 0)))))) (cond (Nat.beq k 2156844) (0, 4407) (cond (Nat.blt k 2278892) (cond (Nat.blt k 2276844) (cond (Nat.beq k 2159148) (0, 1077) (0, 0)) (cond (Nat.beq k 2276844) (0, 1599) ((0, 0)))) (cond (Nat.beq k 2278892) (0, 958) (cond (Nat.beq k 2477932) (0, 4736) (0, 0)))))))) (cond (Nat.beq k 2497580) (0, 3115) (cond (Nat.blt k 2632044) (cond (Nat.blt k 2516396) (cond (Nat.blt k 2512044) (cond (Nat.blt k 2511596) (cond (Nat.beq k 2504940) (0, 1612) (0, 0)) (cond (Nat.beq k 2511596) (0, 842) ((0, 0)))) (cond (Nat.beq k 2512044) (0, 8000) (cond (Nat.blt k 2514732) (cond (Nat.beq k 2514540) (0, 1214) (0, 0)) (cond (Nat.beq k 2514732) (0, 848) ((0, 0)))))) (cond (Nat.beq k 2516396) (0, 1875) (cond (Nat.blt k 2615084) (cond (Nat.blt k 2519532) (cond (Nat.beq k 2519148) (0, 5447) (0, 0)) (cond (Nat.beq k 2519532) (0, 649) ((0, 0)))) (cond (Nat.beq k 2615084) (0, 949) (cond (Nat.blt k 2627244) (cond (Nat.beq k 2617580) (0, 4008) (0, 0)) (cond (Nat.beq k 2627244) (0, 4000) ((0, 0)))))))) (cond (Nat.beq k 2632044) (0, 1027) (cond (Nat.blt k 2987692) (cond (Nat.blt k 2967980) (cond (Nat.blt k 2636844) (cond (Nat.beq k 2634796) (0, 1596) (0, 0)) (cond (Nat.beq k 2636844) (0, 1) ((0, 0)))) (cond (Nat.beq k 2967980) (0, 1) (cond (Nat.blt k 2987628) (cond (Nat.beq k 2987244) (0, 319) (0, 0)) (cond (Nat.beq k 2987628) (0, 317) ((0, 0)))))) (cond (Nat.beq k 2987692) (0, 3230) (cond (Nat.blt k 2999788) (cond (Nat.blt k 2994988) (cond (Nat.beq k 2990188) (0, 647) (0, 0)) (cond (Nat.beq k 2994988) (0, 387) ((0, 0)))) (cond (Nat.beq k 2999788) (0, 692) (cond (Nat.beq k 3000044) (0, 344) (0, 0)))))))))
private def p3BST_45 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276845) (cond (Nat.blt k 2041645) (cond (Nat.blt k 2024493) (cond (Nat.blt k 1681197) (cond (Nat.blt k 1673645) (cond (Nat.beq k 1668845) (0, 6796) (0, 0)) (cond (Nat.beq k 1673645) (0, 3729) (cond (Nat.beq k 1676397) (0, 1056) (0, 0)))) (cond (Nat.beq k 1681197) (0, 2406) (cond (Nat.blt k 1788845) (cond (Nat.beq k 1681389) (0, 6587) (0, 0)) (cond (Nat.beq k 1788845) (0, 1488) ((0, 0)))))) (cond (Nat.beq k 2024493) (0, 4814) (cond (Nat.blt k 2036589) (cond (Nat.blt k 2029293) (cond (Nat.beq k 2028845) (0, 172) (0, 0)) (cond (Nat.beq k 2029293) (0, 3529) ((0, 0)))) (cond (Nat.beq k 2036589) (0, 1386) (cond (Nat.blt k 2041389) (cond (Nat.beq k 2038893) (0, 1792) (0, 0)) (cond (Nat.beq k 2041389) (0, 930) ((0, 0)))))))) (cond (Nat.beq k 2041645) (0, 1420) (cond (Nat.blt k 2151789) (cond (Nat.blt k 2142189) (cond (Nat.blt k 2141741) (cond (Nat.beq k 2134637) (0, 5250) (0, 0)) (cond (Nat.beq k 2141741) (0, 1552) ((0, 0)))) (cond (Nat.beq k 2142189) (0, 1738) (cond (Nat.blt k 2149485) (cond (Nat.beq k 2144493) (0, 868) (0, 0)) (cond (Nat.beq k 2149485) (0, 2326) ((0, 0)))))) (cond (Nat.beq k 2151789) (0, 1830) (cond (Nat.blt k 2156845) (cond (Nat.blt k 2156589) (cond (Nat.beq k 2154285) (0, 856) (0, 0)) (cond (Nat.beq k 2156589) (0, 1446) ((0, 0)))) (cond (Nat.beq k 2156845) (0, 1178) (cond (Nat.blt k 2276589) (cond (Nat.beq k 2161645) (0, 2282) (0, 0)) (cond (Nat.beq k 2276589) (0, 1910) ((0, 0)))))))))) (cond (Nat.beq k 2276845) (0, 6958) (cond (Nat.blt k 2624941) (cond (Nat.blt k 2512045) (cond (Nat.blt k 2499885) (cond (Nat.blt k 2394541) (cond (Nat.beq k 2278893) (0, 1500) (0, 0)) (cond (Nat.beq k 2394541) (0, 947) (cond (Nat.beq k 2497581) (0, 3518) (0, 0)))) (cond (Nat.beq k 2499885) (0, 3338) (cond (Nat.blt k 2509741) (cond (Nat.beq k 2502381) (0, 677) (0, 0)) (cond (Nat.beq k 2509741) (0, 1251) ((0, 0)))))) (cond (Nat.beq k 2512045) (0, 6057) (cond (Nat.blt k 2519533) (cond (Nat.blt k 2519149) (cond (Nat.beq k 2516397) (0, 1863) (0, 0)) (cond (Nat.beq k 2519149) (0, 3064) ((0, 0)))) (cond (Nat.beq k 2519533) (0, 1963) (cond (Nat.blt k 2617581) (cond (Nat.beq k 2519597) (0, 5815) (0, 0)) (cond (Nat.beq k 2617581) (0, 2076) ((0, 0)))))))) (cond (Nat.beq k 2624941) (0, 859) (cond (Nat.blt k 2967981) (cond (Nat.blt k 2634797) (cond (Nat.blt k 2634733) (cond (Nat.beq k 2632045) (0, 6664) (0, 0)) (cond (Nat.beq k 2634733) (0, 2865) ((0, 0)))) (cond (Nat.beq k 2634797) (0, 6934) (cond (Nat.blt k 2759789) (cond (Nat.beq k 2636845) (0, 4405) (0, 0)) (cond (Nat.beq k 2759789) (0, 4292) ((0, 0)))))) (cond (Nat.beq k 2967981) (0, 5399) (cond (Nat.blt k 2987693) (cond (Nat.blt k 2987629) (cond (Nat.beq k 2973037) (0, 912) (0, 0)) (cond (Nat.beq k 2987629) (0, 1104) ((0, 0)))) (cond (Nat.beq k 2987693) (0, 5521) (cond (Nat.blt k 2999789) (cond (Nat.beq k 2994989) (14, 2784) (0, 0)) (cond (Nat.beq k 2999789) (0, 4970) ((0, 0)))))))))))
private def p3BST_46 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161646) (cond (Nat.blt k 2041646) (cond (Nat.blt k 1796398) (cond (Nat.blt k 1678446) (cond (Nat.blt k 1673646) (cond (Nat.beq k 1669038) (0, 15176) (0, 0)) (cond (Nat.beq k 1673646) (0, 8410) (cond (Nat.beq k 1676398) (0, 12701) (0, 0)))) (cond (Nat.beq k 1678446) (0, 1118) (cond (Nat.blt k 1681198) (cond (Nat.beq k 1678894) (0, 2288) (0, 0)) (cond (Nat.beq k 1681198) (0, 627) ((0, 0)))))) (cond (Nat.beq k 1796398) (0, 1856) (cond (Nat.blt k 2029294) (cond (Nat.blt k 2026990) (cond (Nat.beq k 2026542) (0, 11645) (0, 0)) (cond (Nat.beq k 2026990) (0, 929) ((0, 0)))) (cond (Nat.beq k 2029294) (0, 1535) (cond (Nat.blt k 2041390) (cond (Nat.beq k 2036590) (0, 768) (0, 0)) (cond (Nat.beq k 2041390) (0, 1203) ((0, 0)))))))) (cond (Nat.beq k 2041646) (0, 6287) (cond (Nat.blt k 2149486) (cond (Nat.blt k 2141742) (cond (Nat.blt k 2139438) (cond (Nat.beq k 2134638) (0, 2422) (0, 0)) (cond (Nat.beq k 2139438) (0, 9123) ((0, 0)))) (cond (Nat.beq k 2141742) (0, 628) (cond (Nat.blt k 2149294) (cond (Nat.beq k 2142190) (0, 6598) (0, 0)) (cond (Nat.beq k 2149294) (0, 999) ((0, 0)))))) (cond (Nat.beq k 2149486) (0, 7692) (cond (Nat.blt k 2156590) (cond (Nat.blt k 2154286) (cond (Nat.beq k 2151982) (0, 3799) (0, 0)) (cond (Nat.beq k 2154286) (0, 1483) ((0, 0)))) (cond (Nat.beq k 2156590) (3, 1978) (cond (Nat.blt k 2161390) (cond (Nat.beq k 2158894) (0, 1663) (0, 0)) (cond (Nat.beq k 2161390) (0, 438) ((0, 0)))))))))) (cond (Nat.beq k 2161646) (0, 590) (cond (Nat.blt k 2516846) (cond (Nat.blt k 2497582) (cond (Nat.blt k 2394542) (cond (Nat.blt k 2276846) (cond (Nat.beq k 2276590) (0, 1432) (0, 0)) (cond (Nat.beq k 2276846) (0, 2820) (cond (Nat.beq k 2278894) (0, 1226) (0, 0)))) (cond (Nat.beq k 2394542) (0, 728) (cond (Nat.blt k 2497390) (cond (Nat.beq k 2397038) (0, 3989) (0, 0)) (cond (Nat.beq k 2497390) (0, 907) ((0, 0)))))) (cond (Nat.beq k 2497582) (0, 1668) (cond (Nat.blt k 2512046) (cond (Nat.blt k 2509742) (cond (Nat.beq k 2502382) (0, 3094) (0, 0)) (cond (Nat.beq k 2509742) (0, 1554) ((0, 0)))) (cond (Nat.beq k 2512046) (0, 1744) (cond (Nat.blt k 2516398) (cond (Nat.beq k 2514542) (0, 720) (0, 0)) (cond (Nat.beq k 2516398) (0, 2898) ((0, 0)))))))) (cond (Nat.beq k 2516846) (0, 2300) (cond (Nat.blt k 2641646) (cond (Nat.blt k 2617582) (cond (Nat.blt k 2519598) (cond (Nat.beq k 2519534) (0, 1384) (0, 0)) (cond (Nat.beq k 2519598) (0, 3035) ((0, 0)))) (cond (Nat.beq k 2617582) (0, 2607) (cond (Nat.blt k 2636846) (cond (Nat.beq k 2632046) (0, 2878) (0, 0)) (cond (Nat.beq k 2636846) (0, 4760) ((0, 0)))))) (cond (Nat.beq k 2641646) (0, 755) (cond (Nat.blt k 2987694) (cond (Nat.blt k 2987630) (cond (Nat.beq k 2967982) (0, 911) (0, 0)) (cond (Nat.beq k 2987630) (0, 4640) ((0, 0)))) (cond (Nat.beq k 2987694) (0, 3235) (cond (Nat.blt k 2999790) (cond (Nat.beq k 2992686) (0, 2737) (0, 0)) (cond (Nat.beq k 2999790) (0, 1556) ((0, 0)))))))))))
private def p3BST_47 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161647) (cond (Nat.blt k 2041391) (cond (Nat.blt k 1794095) (cond (Nat.blt k 1678447) (cond (Nat.blt k 1669039) (cond (Nat.beq k 1664239) (0, 6441) (0, 0)) (cond (Nat.beq k 1669039) (0, 10235) (cond (Nat.beq k 1673647) (0, 1479) (0, 0)))) (cond (Nat.beq k 1678447) (0, 2408) (cond (Nat.blt k 1681199) (cond (Nat.beq k 1678895) (0, 4768) (0, 0)) (cond (Nat.beq k 1681199) (0, 1004) ((0, 0)))))) (cond (Nat.beq k 1794095) (0, 871) (cond (Nat.blt k 2026991) (cond (Nat.blt k 2026543) (cond (Nat.beq k 1798895) (0, 757) (0, 0)) (cond (Nat.beq k 2026543) (0, 7749) ((0, 0)))) (cond (Nat.beq k 2026991) (0, 7089) (cond (Nat.blt k 2034287) (cond (Nat.beq k 2029295) (0, 5553) (0, 0)) (cond (Nat.beq k 2034287) (0, 1265) ((0, 0)))))))) (cond (Nat.beq k 2041391) (0, 939) (cond (Nat.blt k 2151983) (cond (Nat.blt k 2146543) (cond (Nat.blt k 2139439) (cond (Nat.beq k 2134639) (0, 1369) (0, 0)) (cond (Nat.beq k 2139439) (0, 3996) (cond (Nat.beq k 2142191) (0, 2020) (0, 0)))) (cond (Nat.beq k 2146543) (0, 7440) (cond (Nat.blt k 2149295) (cond (Nat.beq k 2146991) (0, 2439) (0, 0)) (cond (Nat.beq k 2149295) (0, 1381) ((0, 0)))))) (cond (Nat.beq k 2151983) (0, 307) (cond (Nat.blt k 2159087) (cond (Nat.blt k 2156591) (cond (Nat.beq k 2154287) (0, 1291) (0, 0)) (cond (Nat.beq k 2156591) (0, 1714) ((0, 0)))) (cond (Nat.beq k 2159087) (0, 1181) (cond (Nat.blt k 2161391) (cond (Nat.beq k 2159343) (0, 5980) (0, 0)) (cond (Nat.beq k 2161391) (0, 800) ((0, 0)))))))))) (cond (Nat.beq k 2161647) (0, 513) (cond (Nat.blt k 2516847) (cond (Nat.blt k 2494639) (cond (Nat.blt k 2394287) (cond (Nat.blt k 2276847) (cond (Nat.beq k 2276591) (0, 2500) (0, 0)) (cond (Nat.beq k 2276847) (0, 1178) (cond (Nat.beq k 2278895) (0, 2059) (0, 0)))) (cond (Nat.beq k 2394287) (0, 895) (cond (Nat.blt k 2397039) (cond (Nat.beq k 2394543) (0, 533) (0, 0)) (cond (Nat.beq k 2397039) (0, 776) ((0, 0)))))) (cond (Nat.beq k 2494639) (0, 913) (cond (Nat.blt k 2504687) (cond (Nat.blt k 2502383) (cond (Nat.beq k 2495087) (0, 2786) (0, 0)) (cond (Nat.beq k 2502383) (0, 2080) ((0, 0)))) (cond (Nat.beq k 2504687) (0, 2503) (cond (Nat.blt k 2514543) (cond (Nat.beq k 2507183) (0, 552) (0, 0)) (cond (Nat.beq k 2514543) (0, 2959) ((0, 0)))))))) (cond (Nat.beq k 2516847) (0, 4035) (cond (Nat.blt k 2968175) (cond (Nat.blt k 2639535) (cond (Nat.blt k 2629743) (cond (Nat.beq k 2617583) (0, 3788) (0, 0)) (cond (Nat.beq k 2629743) (0, 789) (cond (Nat.beq k 2636847) (0, 820) (0, 0)))) (cond (Nat.beq k 2639535) (0, 5077) (cond (Nat.blt k 2874543) (cond (Nat.beq k 2641647) (0, 593) (0, 0)) (cond (Nat.beq k 2874543) (0, 1117) ((0, 0)))))) (cond (Nat.beq k 2968175) (0, 1017) (cond (Nat.blt k 2987439) (cond (Nat.blt k 2986991) (cond (Nat.beq k 2977839) (0, 716) (0, 0)) (cond (Nat.beq k 2986991) (0, 1940) ((0, 0)))) (cond (Nat.beq k 2987439) (0, 763) (cond (Nat.blt k 2999791) (cond (Nat.beq k 2987631) (0, 2620) (0, 0)) (cond (Nat.beq k 2999791) (0, 2398) ((0, 0)))))))))))
private def p3BST_48 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276592) (cond (Nat.blt k 2041392) (cond (Nat.blt k 1794096) (cond (Nat.blt k 1678448) (cond (Nat.blt k 1669040) (cond (Nat.beq k 1651888) (0, 791) (0, 0)) (cond (Nat.beq k 1669040) (0, 1679) (cond (Nat.beq k 1673840) (0, 7028) (0, 0)))) (cond (Nat.beq k 1678448) (0, 11251) (cond (Nat.blt k 1681200) (cond (Nat.beq k 1678896) (0, 1963) (0, 0)) (cond (Nat.beq k 1681200) (0, 1197) ((0, 0)))))) (cond (Nat.beq k 1794096) (0, 4893) (cond (Nat.blt k 2026544) (cond (Nat.blt k 1919088) (cond (Nat.beq k 1798896) (0, 1048) (0, 0)) (cond (Nat.beq k 1919088) (0, 5361) ((0, 0)))) (cond (Nat.beq k 2026544) (0, 1252) (cond (Nat.blt k 2031792) (cond (Nat.beq k 2026992) (0, 693) (0, 0)) (cond (Nat.beq k 2031792) (0, 5600) ((0, 0)))))))) (cond (Nat.beq k 2041392) (0, 814) (cond (Nat.blt k 2151984) (cond (Nat.blt k 2144240) (cond (Nat.blt k 2139440) (cond (Nat.beq k 2134832) (0, 11347) (0, 0)) (cond (Nat.beq k 2139440) (0, 2031) (cond (Nat.beq k 2142192) (0, 5842) (0, 0)))) (cond (Nat.beq k 2144240) (0, 2235) (cond (Nat.blt k 2146992) (cond (Nat.beq k 2146544) (0, 5220) (0, 0)) (cond (Nat.beq k 2146992) (0, 5345) ((0, 0)))))) (cond (Nat.beq k 2151984) (0, 1983) (cond (Nat.blt k 2159344) (cond (Nat.blt k 2159088) (cond (Nat.beq k 2154288) (0, 1289) (0, 0)) (cond (Nat.beq k 2159088) (0, 1386) ((0, 0)))) (cond (Nat.beq k 2159344) (0, 828) (cond (Nat.blt k 2161648) (cond (Nat.beq k 2161392) (0, 1337) (0, 0)) (cond (Nat.beq k 2161648) (0, 186) ((0, 0)))))))))) (cond (Nat.beq k 2276592) (0, 814) (cond (Nat.blt k 2521648) (cond (Nat.blt k 2507184) (cond (Nat.blt k 2397040) (cond (Nat.blt k 2279088) (cond (Nat.beq k 2276848) (0, 948) (0, 0)) (cond (Nat.beq k 2279088) (0, 753) (cond (Nat.beq k 2394288) (0, 739) (0, 0)))) (cond (Nat.beq k 2397040) (0, 4996) (cond (Nat.blt k 2502384) (cond (Nat.beq k 2495088) (0, 3928) (0, 0)) (cond (Nat.beq k 2502384) (0, 2987) ((0, 0)))))) (cond (Nat.beq k 2507184) (0, 634) (cond (Nat.blt k 2514544) (cond (Nat.blt k 2514288) (cond (Nat.beq k 2511792) (0, 1330) (0, 0)) (cond (Nat.beq k 2514288) (0, 703) ((0, 0)))) (cond (Nat.beq k 2514544) (0, 2410) (cond (Nat.blt k 2521200) (cond (Nat.beq k 2514736) (0, 571) (0, 0)) (cond (Nat.beq k 2521200) (0, 5217) ((0, 0)))))))) (cond (Nat.beq k 2521648) (0, 474) (cond (Nat.blt k 2641648) (cond (Nat.blt k 2634544) (cond (Nat.blt k 2627440) (cond (Nat.beq k 2615088) (0, 8099) (0, 0)) (cond (Nat.beq k 2627440) (0, 1178) ((0, 0)))) (cond (Nat.beq k 2634544) (0, 5810) (cond (Nat.blt k 2637296) (cond (Nat.beq k 2636848) (0, 422) (0, 0)) (cond (Nat.beq k 2637296) (0, 2733) ((0, 0)))))) (cond (Nat.beq k 2641648) (0, 394) (cond (Nat.blt k 2986992) (cond (Nat.blt k 2975536) (cond (Nat.beq k 2968176) (0, 464) (0, 0)) (cond (Nat.beq k 2975536) (0, 429) ((0, 0)))) (cond (Nat.beq k 2986992) (0, 604) (cond (Nat.blt k 2999792) (cond (Nat.beq k 2987440) (0, 1234) (0, 0)) (cond (Nat.beq k 2999792) (0, 3567) ((0, 0)))))))))))
private def p3BST_49 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2495089) (cond (Nat.blt k 2139441) (cond (Nat.blt k 1798897) (cond (Nat.blt k 1673841) (cond (Nat.blt k 1671537) (cond (Nat.beq k 1669041) (0, 4751) (0, 0)) (cond (Nat.beq k 1671537) (0, 2084) ((0, 0)))) (cond (Nat.beq k 1673841) (0, 756) (cond (Nat.blt k 1678897) (cond (Nat.beq k 1678449) (0, 1879) (0, 0)) (cond (Nat.beq k 1678897) (0, 11648) ((0, 0)))))) (cond (Nat.beq k 1798897) (0, 1775) (cond (Nat.blt k 2031793) (cond (Nat.blt k 2026993) (cond (Nat.beq k 1916145) (0, 400) (0, 0)) (cond (Nat.beq k 2026993) (0, 4067) ((0, 0)))) (cond (Nat.beq k 2031793) (0, 1068) (cond (Nat.blt k 2134833) (cond (Nat.beq k 2039089) (0, 1500) (0, 0)) (cond (Nat.beq k 2134833) (0, 1458) ((0, 0)))))))) (cond (Nat.beq k 2139441) (0, 2586) (cond (Nat.blt k 2159089) (cond (Nat.blt k 2151345) (cond (Nat.blt k 2146993) (cond (Nat.beq k 2144241) (0, 4033) (0, 0)) (cond (Nat.beq k 2146993) (0, 1880) ((0, 0)))) (cond (Nat.beq k 2151345) (0, 1015) (cond (Nat.blt k 2151985) (cond (Nat.beq k 2151793) (0, 3464) (0, 0)) (cond (Nat.beq k 2151985) (0, 10342) ((0, 0)))))) (cond (Nat.beq k 2159089) (0, 1206) (cond (Nat.blt k 2279089) (cond (Nat.blt k 2276785) (cond (Nat.beq k 2161393) (0, 2703) (0, 0)) (cond (Nat.beq k 2276785) (0, 856) ((0, 0)))) (cond (Nat.beq k 2279089) (0, 644) (cond (Nat.blt k 2397041) (cond (Nat.beq k 2394289) (0, 1107) (0, 0)) (cond (Nat.beq k 2397041) (0, 1135) ((0, 0)))))))))) (cond (Nat.beq k 2495089) (0, 2413) (cond (Nat.blt k 2641649) (cond (Nat.blt k 2514545) (cond (Nat.blt k 2511985) (cond (Nat.blt k 2509489) (cond (Nat.beq k 2507185) (0, 5273) (0, 0)) (cond (Nat.beq k 2509489) (0, 3208) ((0, 0)))) (cond (Nat.beq k 2511985) (0, 5717) (cond (Nat.blt k 2514289) (cond (Nat.beq k 2512241) (0, 1604) (0, 0)) (cond (Nat.beq k 2514289) (0, 7027) ((0, 0)))))) (cond (Nat.beq k 2514545) (0, 1603) (cond (Nat.blt k 2522097) (cond (Nat.blt k 2521649) (cond (Nat.beq k 2519345) (0, 1100) (0, 0)) (cond (Nat.beq k 2521649) (0, 959) ((0, 0)))) (cond (Nat.beq k 2522097) (0, 1294) (cond (Nat.blt k 2634545) (cond (Nat.beq k 2615089) (0, 2564) (0, 0)) (cond (Nat.beq k 2634545) (0, 6198) ((0, 0)))))))) (cond (Nat.beq k 2641649) (0, 679) (cond (Nat.blt k 2982641) (cond (Nat.blt k 2874545) (cond (Nat.blt k 2757297) (cond (Nat.beq k 2757233) (0, 10217) (0, 0)) (cond (Nat.beq k 2757297) (0, 2223) ((0, 0)))) (cond (Nat.beq k 2874545) (0, 1016) (cond (Nat.blt k 2972977) (cond (Nat.beq k 2968177) (0, 2812) (0, 0)) (cond (Nat.beq k 2972977) (0, 3090) ((0, 0)))))) (cond (Nat.beq k 2982641) (0, 856) (cond (Nat.blt k 2990193) (cond (Nat.blt k 2987441) (cond (Nat.beq k 2986993) (0, 2250) (0, 0)) (cond (Nat.beq k 2987441) (0, 1066) ((0, 0)))) (cond (Nat.beq k 2990193) (0, 949) (cond (Nat.blt k 3105393) (cond (Nat.beq k 2999793) (0, 2534) (0, 0)) (cond (Nat.beq k 3105393) (0, 3995) ((0, 0)))))))))))
private def p3BST_50 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2394290) (cond (Nat.blt k 2139634) (cond (Nat.blt k 2026994) (cond (Nat.blt k 1678898) (cond (Nat.blt k 1673842) (cond (Nat.beq k 1671538) (0, 2658) (0, 0)) (cond (Nat.beq k 1673842) (0, 1963) ((0, 0)))) (cond (Nat.beq k 1678898) (0, 5786) (cond (Nat.blt k 1916146) (cond (Nat.beq k 1798898) (0, 1063) (0, 0)) (cond (Nat.beq k 1916146) (0, 358) ((0, 0)))))) (cond (Nat.beq k 2026994) (0, 1918) (cond (Nat.blt k 2036786) (cond (Nat.blt k 2036594) (cond (Nat.beq k 2031794) (0, 6740) (0, 0)) (cond (Nat.beq k 2036594) (0, 1488) ((0, 0)))) (cond (Nat.beq k 2036786) (0, 581) (cond (Nat.blt k 2134834) (cond (Nat.beq k 2117682) (0, 2041) (0, 0)) (cond (Nat.beq k 2134834) (0, 2437) ((0, 0)))))))) (cond (Nat.beq k 2139634) (0, 5069) (cond (Nat.blt k 2151794) (cond (Nat.blt k 2149042) (cond (Nat.blt k 2146994) (cond (Nat.beq k 2144242) (0, 3049) (0, 0)) (cond (Nat.beq k 2146994) (0, 3014) ((0, 0)))) (cond (Nat.beq k 2149042) (0, 2843) (cond (Nat.blt k 2151346) (cond (Nat.beq k 2149490) (0, 1485) (0, 0)) (cond (Nat.beq k 2151346) (0, 1286) ((0, 0)))))) (cond (Nat.beq k 2151794) (0, 2047) (cond (Nat.blt k 2161586) (cond (Nat.blt k 2159090) (cond (Nat.beq k 2156786) (0, 2648) (0, 0)) (cond (Nat.beq k 2159090) (0, 1435) ((0, 0)))) (cond (Nat.beq k 2161586) (0, 2984) (cond (Nat.blt k 2279090) (cond (Nat.beq k 2276786) (0, 1356) (0, 0)) (cond (Nat.beq k 2279090) (0, 564) ((0, 0)))))))))) (cond (Nat.beq k 2394290) (0, 1391) (cond (Nat.blt k 2519346) (cond (Nat.blt k 2511986) (cond (Nat.blt k 2497138) (cond (Nat.blt k 2397042) (cond (Nat.beq k 2394546) (0, 4973) (0, 0)) (cond (Nat.beq k 2397042) (0, 3147) ((0, 0)))) (cond (Nat.beq k 2497138) (0, 732) (cond (Nat.blt k 2507186) (cond (Nat.beq k 2497586) (0, 2689) (0, 0)) (cond (Nat.beq k 2507186) (0, 4116) ((0, 0)))))) (cond (Nat.beq k 2511986) (0, 831) (cond (Nat.blt k 2514546) (cond (Nat.blt k 2514290) (cond (Nat.beq k 2512242) (0, 892) (0, 0)) (cond (Nat.beq k 2514290) (0, 1227) ((0, 0)))) (cond (Nat.beq k 2514546) (0, 1196) (cond (Nat.blt k 2517042) (cond (Nat.beq k 2514738) (0, 440) (0, 0)) (cond (Nat.beq k 2517042) (0, 1694) ((0, 0)))))))) (cond (Nat.beq k 2519346) (0, 802) (cond (Nat.blt k 2968178) (cond (Nat.blt k 2641650) (cond (Nat.blt k 2632242) (cond (Nat.beq k 2519538) (0, 487) (0, 0)) (cond (Nat.beq k 2632242) (0, 834) ((0, 0)))) (cond (Nat.beq k 2641650) (0, 301) (cond (Nat.blt k 2967986) (cond (Nat.beq k 2874546) (0, 1066) (0, 0)) (cond (Nat.beq k 2967986) (0, 1280) ((0, 0)))))) (cond (Nat.beq k 2968178) (0, 3445) (cond (Nat.blt k 2987442) (cond (Nat.blt k 2986994) (cond (Nat.beq k 2972978) (0, 862) (0, 0)) (cond (Nat.beq k 2986994) (0, 1498) ((0, 0)))) (cond (Nat.beq k 2987442) (0, 4833) (cond (Nat.beq k 2990194) (0, 7564) (0, 0)))))))))
private def p3BST_51 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2278899) (cond (Nat.blt k 2031795) (cond (Nat.blt k 1681395) (cond (Nat.blt k 1673843) (cond (Nat.blt k 1671539) (cond (Nat.beq k 1654387) (0, 2740) (0, 0)) (cond (Nat.beq k 1671539) (0, 5207) ((0, 0)))) (cond (Nat.beq k 1673843) (0, 6398) (cond (Nat.blt k 1678899) (cond (Nat.beq k 1676339) (0, 967) (0, 0)) (cond (Nat.beq k 1678899) (0, 1150) ((0, 0)))))) (cond (Nat.beq k 1681395) (0, 3346) (cond (Nat.blt k 1798899) (cond (Nat.blt k 1789235) (cond (Nat.beq k 1786739) (0, 3409) (0, 0)) (cond (Nat.beq k 1789235) (0, 1415) ((0, 0)))) (cond (Nat.beq k 1798899) (0, 876) (cond (Nat.blt k 1916595) (cond (Nat.beq k 1916147) (0, 690) (0, 0)) (cond (Nat.beq k 1916595) (0, 2267) ((0, 0)))))))) (cond (Nat.beq k 2031795) (0, 1982) (cond (Nat.blt k 2149491) (cond (Nat.blt k 2139635) (cond (Nat.blt k 2134835) (cond (Nat.beq k 2036595) (0, 1021) (0, 0)) (cond (Nat.beq k 2134835) (0, 11291) ((0, 0)))) (cond (Nat.beq k 2139635) (0, 11508) (cond (Nat.blt k 2149043) (cond (Nat.beq k 2144243) (0, 4090) (0, 0)) (cond (Nat.beq k 2149043) (0, 961) ((0, 0)))))) (cond (Nat.beq k 2149491) (0, 4072) (cond (Nat.blt k 2156787) (cond (Nat.blt k 2156595) (cond (Nat.beq k 2151795) (0, 2516) (0, 0)) (cond (Nat.beq k 2156595) (0, 2267) ((0, 0)))) (cond (Nat.beq k 2156787) (0, 4119) (cond (Nat.blt k 2276787) (cond (Nat.beq k 2161587) (0, 2709) (0, 0)) (cond (Nat.beq k 2276787) (0, 1291) ((0, 0)))))))))) (cond (Nat.beq k 2278899) (0, 1004) (cond (Nat.blt k 2516787) (cond (Nat.blt k 2497139) (cond (Nat.blt k 2394483) (cond (Nat.blt k 2279347) (cond (Nat.beq k 2279091) (0, 1058) (0, 0)) (cond (Nat.beq k 2279347) (0, 1719) ((0, 0)))) (cond (Nat.beq k 2394483) (0, 650) (cond (Nat.blt k 2397043) (cond (Nat.beq k 2394547) (0, 1) (0, 0)) (cond (Nat.beq k 2397043) (0, 4369) ((0, 0)))))) (cond (Nat.beq k 2497139) (0, 681) (cond (Nat.blt k 2514291) (cond (Nat.blt k 2511987) (cond (Nat.beq k 2497587) (0, 920) (0, 0)) (cond (Nat.beq k 2511987) (0, 7242) ((0, 0)))) (cond (Nat.beq k 2514291) (0, 7225) (cond (Nat.blt k 2514739) (cond (Nat.beq k 2514547) (0, 9229) (0, 0)) (cond (Nat.beq k 2514739) (0, 1113) ((0, 0)))))))) (cond (Nat.beq k 2516787) (0, 841) (cond (Nat.blt k 2632243) (cond (Nat.blt k 2617587) (cond (Nat.blt k 2519539) (cond (Nat.beq k 2517043) (0, 1330) (0, 0)) (cond (Nat.beq k 2519539) (0, 1260) ((0, 0)))) (cond (Nat.beq k 2617587) (0, 2017) (cond (Nat.blt k 2629939) (cond (Nat.beq k 2629683) (0, 1508) (0, 0)) (cond (Nat.beq k 2629939) (0, 562) ((0, 0)))))) (cond (Nat.beq k 2632243) (0, 1211) (cond (Nat.blt k 2972979) (cond (Nat.blt k 2874547) (cond (Nat.beq k 2639347) (0, 664) (0, 0)) (cond (Nat.beq k 2874547) (0, 306) ((0, 0)))) (cond (Nat.beq k 2972979) (0, 1630) (cond (Nat.blt k 2994995) (cond (Nat.beq k 2987443) (0, 4233) (0, 0)) (cond (Nat.beq k 2994995) (0, 4876) ((0, 0)))))))))))
private def p3BST_52 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276596) (cond (Nat.blt k 2041396) (cond (Nat.blt k 1916148) (cond (Nat.blt k 1676340) (cond (Nat.blt k 1671540) (cond (Nat.beq k 1654388) (0, 1707) (0, 0)) (cond (Nat.beq k 1671540) (0, 2040) (cond (Nat.beq k 1674036) (0, 7881) (0, 0)))) (cond (Nat.beq k 1676340) (0, 2733) (cond (Nat.blt k 1789236) (cond (Nat.beq k 1681396) (0, 5695) (0, 0)) (cond (Nat.beq k 1789236) (0, 822) ((0, 0)))))) (cond (Nat.beq k 1916148) (0, 498) (cond (Nat.blt k 2024436) (cond (Nat.blt k 2019636) (cond (Nat.beq k 1916596) (0, 783) (0, 0)) (cond (Nat.beq k 2019636) (0, 969) ((0, 0)))) (cond (Nat.beq k 2024436) (0, 734) (cond (Nat.blt k 2036596) (cond (Nat.beq k 2031796) (0, 4509) (0, 0)) (cond (Nat.beq k 2036596) (0, 2056) ((0, 0)))))))) (cond (Nat.beq k 2041396) (0, 1091) (cond (Nat.blt k 2151796) (cond (Nat.blt k 2144436) (cond (Nat.blt k 2122484) (cond (Nat.beq k 2041588) (0, 2251) (0, 0)) (cond (Nat.beq k 2122484) (0, 1137) (cond (Nat.beq k 2139636) (0, 2388) (0, 0)))) (cond (Nat.beq k 2144436) (0, 11493) (cond (Nat.blt k 2149492) (cond (Nat.beq k 2149044) (0, 7588) (0, 0)) (cond (Nat.beq k 2149492) (0, 1264) ((0, 0)))))) (cond (Nat.beq k 2151796) (0, 978) (cond (Nat.blt k 2156596) (cond (Nat.blt k 2154292) (cond (Nat.beq k 2153844) (0, 727) (0, 0)) (cond (Nat.beq k 2154292) (0, 1775) ((0, 0)))) (cond (Nat.beq k 2156596) (0, 1308) (cond (Nat.blt k 2276148) (cond (Nat.beq k 2161588) (0, 6684) (0, 0)) (cond (Nat.beq k 2276148) (0, 509) ((0, 0)))))))))) (cond (Nat.beq k 2276596) (0, 2065) (cond (Nat.blt k 2521844) (cond (Nat.blt k 2502388) (cond (Nat.blt k 2397044) (cond (Nat.blt k 2279284) (cond (Nat.beq k 2276788) (0, 1177) (0, 0)) (cond (Nat.beq k 2279284) (0, 2680) (cond (Nat.beq k 2394484) (0, 3268) (0, 0)))) (cond (Nat.beq k 2397044) (0, 761) (cond (Nat.blt k 2497588) (cond (Nat.beq k 2497140) (0, 382) (0, 0)) (cond (Nat.beq k 2497588) (0, 3757) ((0, 0)))))) (cond (Nat.beq k 2502388) (0, 1147) (cond (Nat.blt k 2514740) (cond (Nat.blt k 2514484) (cond (Nat.beq k 2511988) (0, 1473) (0, 0)) (cond (Nat.beq k 2514484) (0, 643) ((0, 0)))) (cond (Nat.beq k 2514740) (0, 877) (cond (Nat.blt k 2519540) (cond (Nat.beq k 2516788) (0, 5270) (0, 0)) (cond (Nat.beq k 2519540) (0, 1008) ((0, 0)))))))) (cond (Nat.beq k 2521844) (0, 1728) (cond (Nat.blt k 2985140) (cond (Nat.blt k 2634740) (cond (Nat.blt k 2617588) (cond (Nat.beq k 2614836) (0, 799) (0, 0)) (cond (Nat.beq k 2617588) (0, 5210) (cond (Nat.beq k 2629684) (0, 7840) (0, 0)))) (cond (Nat.beq k 2634740) (0, 1141) (cond (Nat.blt k 2972980) (cond (Nat.beq k 2637044) (0, 331) (0, 0)) (cond (Nat.beq k 2972980) (0, 2975) ((0, 0)))))) (cond (Nat.beq k 2985140) (0, 804) (cond (Nat.blt k 2987636) (cond (Nat.blt k 2987444) (cond (Nat.beq k 2987188) (0, 683) (0, 0)) (cond (Nat.beq k 2987444) (0, 4020) ((0, 0)))) (cond (Nat.beq k 2987636) (0, 698) (cond (Nat.blt k 2999796) (cond (Nat.beq k 2994996) (0, 1304) (0, 0)) (cond (Nat.beq k 2999796) (0, 703) ((0, 0)))))))))))
private def p3BST_53 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161397) (cond (Nat.blt k 2029237) (cond (Nat.blt k 1681397) (cond (Nat.blt k 1676341) (cond (Nat.blt k 1669045) (cond (Nat.beq k 1654389) (0, 5069) (0, 0)) (cond (Nat.beq k 1669045) (0, 13311) (cond (Nat.beq k 1674037) (0, 3031) (0, 0)))) (cond (Nat.beq k 1676341) (0, 1690) (cond (Nat.blt k 1681141) (cond (Nat.beq k 1678645) (0, 1185) (0, 0)) (cond (Nat.beq k 1681141) (0, 1163) ((0, 0)))))) (cond (Nat.beq k 1681397) (0, 5100) (cond (Nat.blt k 1794037) (cond (Nat.blt k 1789237) (cond (Nat.beq k 1772085) (0, 2958) (0, 0)) (cond (Nat.beq k 1789237) (0, 6109) ((0, 0)))) (cond (Nat.beq k 1794037) (0, 4296) (cond (Nat.blt k 2024437) (cond (Nat.beq k 2007285) (0, 5790) (0, 0)) (cond (Nat.beq k 2024437) (0, 2502) ((0, 0)))))))) (cond (Nat.beq k 2029237) (0, 1) (cond (Nat.blt k 2149493) (cond (Nat.blt k 2142133) (cond (Nat.blt k 2041397) (cond (Nat.beq k 2036597) (0, 1778) (0, 0)) (cond (Nat.beq k 2041397) (0, 1099) (cond (Nat.beq k 2139637) (0, 9257) (0, 0)))) (cond (Nat.beq k 2142133) (0, 1807) (cond (Nat.blt k 2149045) (cond (Nat.beq k 2144437) (0, 6939) (0, 0)) (cond (Nat.beq k 2149045) (0, 3608) ((0, 0)))))) (cond (Nat.beq k 2149493) (0, 9385) (cond (Nat.blt k 2154293) (cond (Nat.blt k 2153845) (cond (Nat.beq k 2151989) (0, 2525) (0, 0)) (cond (Nat.beq k 2153845) (0, 1053) ((0, 0)))) (cond (Nat.beq k 2154293) (0, 1775) (cond (Nat.blt k 2160949) (cond (Nat.beq k 2156597) (0, 1826) (0, 0)) (cond (Nat.beq k 2160949) (0, 319) ((0, 0)))))))))) (cond (Nat.beq k 2161397) (0, 725) (cond (Nat.blt k 2519541) (cond (Nat.blt k 2497589) (cond (Nat.blt k 2279285) (cond (Nat.blt k 2276597) (cond (Nat.beq k 2161589) (0, 1199) (0, 0)) (cond (Nat.beq k 2276597) (0, 1894) (cond (Nat.beq k 2276981) (0, 3572) (0, 0)))) (cond (Nat.beq k 2279285) (0, 4975) (cond (Nat.blt k 2397045) (cond (Nat.beq k 2394485) (0, 1488) (0, 0)) (cond (Nat.beq k 2397045) (0, 1502) ((0, 0)))))) (cond (Nat.beq k 2497589) (0, 716) (cond (Nat.blt k 2514485) (cond (Nat.blt k 2509685) (cond (Nat.beq k 2502389) (0, 5106) (0, 0)) (cond (Nat.beq k 2509685) (0, 5789) ((0, 0)))) (cond (Nat.beq k 2514485) (0, 1527) (cond (Nat.blt k 2516789) (cond (Nat.beq k 2514741) (0, 961) (0, 0)) (cond (Nat.beq k 2516789) (0, 1437) ((0, 0)))))))) (cond (Nat.beq k 2519541) (0, 975) (cond (Nat.blt k 2757045) (cond (Nat.blt k 2617589) (cond (Nat.blt k 2521845) (cond (Nat.beq k 2521589) (0, 1830) (0, 0)) (cond (Nat.beq k 2521845) (0, 774) (cond (Nat.beq k 2614837) (0, 947) (0, 0)))) (cond (Nat.beq k 2617589) (0, 1305) (cond (Nat.blt k 2634741) (cond (Nat.beq k 2629685) (0, 1224) (0, 0)) (cond (Nat.beq k 2634741) (0, 958) ((0, 0)))))) (cond (Nat.beq k 2757045) (0, 2036) (cond (Nat.blt k 2987637) (cond (Nat.blt k 2987189) (cond (Nat.beq k 2977781) (0, 5447) (0, 0)) (cond (Nat.beq k 2987189) (0, 3350) ((0, 0)))) (cond (Nat.beq k 2987637) (0, 2507) (cond (Nat.blt k 2999797) (cond (Nat.beq k 2992245) (0, 873) (0, 0)) (cond (Nat.beq k 2999797) (0, 3575) ((0, 0)))))))))))
private def p3BST_54 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161782) (cond (Nat.blt k 2036598) (cond (Nat.blt k 1789238) (cond (Nat.blt k 1681142) (cond (Nat.blt k 1676342) (cond (Nat.beq k 1674038) (0, 8985) (0, 0)) (cond (Nat.beq k 1676342) (0, 3349) (cond (Nat.beq k 1678838) (0, 900) (0, 0)))) (cond (Nat.beq k 1681142) (0, 1614) (cond (Nat.blt k 1772086) (cond (Nat.beq k 1681398) (0, 5793) (0, 0)) (cond (Nat.beq k 1772086) (0, 628) ((0, 0)))))) (cond (Nat.beq k 1789238) (0, 2029) (cond (Nat.blt k 2026934) (cond (Nat.blt k 2007286) (cond (Nat.beq k 1794038) (0, 5160) (0, 0)) (cond (Nat.beq k 2007286) (0, 1131) (cond (Nat.beq k 2024438) (0, 4421) (0, 0)))) (cond (Nat.beq k 2026934) (0, 812) (cond (Nat.blt k 2034294) (cond (Nat.beq k 2029238) (0, 1) (0, 0)) (cond (Nat.beq k 2034294) (0, 1803) ((0, 0)))))))) (cond (Nat.beq k 2036598) (0, 378) (cond (Nat.blt k 2154294) (cond (Nat.blt k 2149238) (cond (Nat.blt k 2142134) (cond (Nat.beq k 2041398) (0, 912) (0, 0)) (cond (Nat.beq k 2142134) (0, 1904) (cond (Nat.beq k 2144438) (0, 2175) (0, 0)))) (cond (Nat.beq k 2149238) (0, 760) (cond (Nat.blt k 2153846) (cond (Nat.beq k 2149494) (0, 5489) (0, 0)) (cond (Nat.beq k 2153846) (0, 1106) ((0, 0)))))) (cond (Nat.beq k 2154294) (0, 1147) (cond (Nat.blt k 2159286) (cond (Nat.blt k 2158646) (cond (Nat.beq k 2156598) (0, 1174) (0, 0)) (cond (Nat.beq k 2158646) (0, 870) (cond (Nat.beq k 2159094) (0, 2448) (0, 0)))) (cond (Nat.beq k 2159286) (0, 3019) (cond (Nat.blt k 2161398) (cond (Nat.beq k 2160950) (0, 308) (0, 0)) (cond (Nat.beq k 2161398) (0, 1135) ((0, 0)))))))))) (cond (Nat.beq k 2161782) (0, 81) (cond (Nat.blt k 2519542) (cond (Nat.blt k 2397046) (cond (Nat.blt k 2393846) (cond (Nat.blt k 2276982) (cond (Nat.beq k 2276598) (0, 2249) (0, 0)) (cond (Nat.beq k 2276982) (0, 2929) (cond (Nat.beq k 2279286) (0, 760) (0, 0)))) (cond (Nat.beq k 2393846) (0, 1) (cond (Nat.blt k 2394486) (cond (Nat.beq k 2394294) (0, 1718) (0, 0)) (cond (Nat.beq k 2394486) (0, 4323) ((0, 0)))))) (cond (Nat.beq k 2397046) (0, 913) (cond (Nat.blt k 2514486) (cond (Nat.blt k 2502390) (cond (Nat.beq k 2497590) (0, 870) (0, 0)) (cond (Nat.beq k 2502390) (0, 2340) (cond (Nat.beq k 2507190) (0, 1249) (0, 0)))) (cond (Nat.beq k 2514486) (0, 9705) (cond (Nat.blt k 2516790) (cond (Nat.beq k 2514742) (0, 982) (0, 0)) (cond (Nat.beq k 2516790) (0, 8067) ((0, 0)))))))) (cond (Nat.beq k 2519542) (0, 1353) (cond (Nat.blt k 2968182) (cond (Nat.blt k 2629686) (cond (Nat.blt k 2614838) (cond (Nat.beq k 2521590) (0, 439) (0, 0)) (cond (Nat.beq k 2614838) (0, 357) (cond (Nat.beq k 2617590) (0, 3419) (0, 0)))) (cond (Nat.beq k 2629686) (0, 4690) (cond (Nat.blt k 2967734) (cond (Nat.beq k 2641846) (0, 871) (0, 0)) (cond (Nat.beq k 2967734) (0, 764) ((0, 0)))))) (cond (Nat.beq k 2968182) (0, 622) (cond (Nat.blt k 2987638) (cond (Nat.blt k 2987190) (cond (Nat.beq k 2977782) (0, 809) (0, 0)) (cond (Nat.beq k 2987190) (0, 994) ((0, 0)))) (cond (Nat.beq k 2987638) (0, 1390) (cond (Nat.blt k 2999798) (cond (Nat.beq k 2989942) (0, 1013) (0, 0)) (cond (Nat.beq k 2999798) (0, 1933) ((0, 0)))))))))))
private def p3BST_55 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276983) (cond (Nat.blt k 2134839) (cond (Nat.blt k 1798839) (cond (Nat.blt k 1681143) (cond (Nat.blt k 1674039) (cond (Nat.beq k 1673847) (0, 8997) (0, 0)) (cond (Nat.beq k 1674039) (0, 1583) (cond (Nat.beq k 1678839) (0, 1737) (0, 0)))) (cond (Nat.beq k 1681143) (0, 684) (cond (Nat.blt k 1794039) (cond (Nat.beq k 1772087) (0, 6595) (0, 0)) (cond (Nat.beq k 1794039) (0, 562) ((0, 0)))))) (cond (Nat.beq k 1798839) (0, 1104) (cond (Nat.blt k 2034295) (cond (Nat.blt k 2026935) (cond (Nat.beq k 1919095) (0, 1596) (0, 0)) (cond (Nat.beq k 2026935) (0, 4119) (cond (Nat.beq k 2029239) (0, 1482) (0, 0)))) (cond (Nat.beq k 2034295) (0, 1201) (cond (Nat.blt k 2124983) (cond (Nat.beq k 2041399) (0, 2255) (0, 0)) (cond (Nat.beq k 2124983) (0, 7473) ((0, 0)))))))) (cond (Nat.beq k 2134839) (0, 5570) (cond (Nat.blt k 2153847) (cond (Nat.blt k 2149239) (cond (Nat.blt k 2144439) (cond (Nat.beq k 2142135) (0, 7662) (0, 0)) (cond (Nat.beq k 2144439) (0, 1842) (cond (Nat.beq k 2146935) (0, 2419) (0, 0)))) (cond (Nat.beq k 2149239) (0, 1655) (cond (Nat.blt k 2151991) (cond (Nat.beq k 2149495) (0, 1704) (0, 0)) (cond (Nat.beq k 2151991) (0, 619) ((0, 0)))))) (cond (Nat.beq k 2153847) (0, 664) (cond (Nat.blt k 2159095) (cond (Nat.blt k 2158647) (cond (Nat.beq k 2154295) (0, 1077) (0, 0)) (cond (Nat.beq k 2158647) (0, 886) ((0, 0)))) (cond (Nat.beq k 2159095) (0, 1664) (cond (Nat.blt k 2161783) (cond (Nat.beq k 2161399) (0, 977) (0, 0)) (cond (Nat.beq k 2161783) (0, 982) ((0, 0)))))))))) (cond (Nat.beq k 2276983) (0, 3931) (cond (Nat.blt k 2514743) (cond (Nat.blt k 2397047) (cond (Nat.blt k 2281783) (cond (Nat.blt k 2279095) (cond (Nat.beq k 2278647) (0, 345) (0, 0)) (cond (Nat.beq k 2279095) (0, 2406) (cond (Nat.beq k 2279287) (0, 3156) (0, 0)))) (cond (Nat.beq k 2281783) (0, 1186) (cond (Nat.blt k 2394295) (cond (Nat.beq k 2393847) (0, 38) (0, 0)) (cond (Nat.beq k 2394295) (0, 796) ((0, 0)))))) (cond (Nat.beq k 2397047) (0, 4817) (cond (Nat.blt k 2513847) (cond (Nat.blt k 2502391) (cond (Nat.beq k 2495031) (0, 643) (0, 0)) (cond (Nat.beq k 2502391) (0, 4007) (cond (Nat.beq k 2507191) (0, 2056) (0, 0)))) (cond (Nat.beq k 2513847) (0, 2338) (cond (Nat.blt k 2514487) (cond (Nat.beq k 2514295) (0, 1052) (0, 0)) (cond (Nat.beq k 2514487) (0, 3982) ((0, 0)))))))) (cond (Nat.beq k 2514743) (0, 12310) (cond (Nat.blt k 2967735) (cond (Nat.blt k 2636791) (cond (Nat.blt k 2521591) (cond (Nat.beq k 2519543) (0, 892) (0, 0)) (cond (Nat.beq k 2521591) (0, 1560) (cond (Nat.beq k 2614839) (0, 759) (0, 0)))) (cond (Nat.beq k 2636791) (0, 717) (cond (Nat.blt k 2874743) (cond (Nat.beq k 2639543) (0, 2733) (0, 0)) (cond (Nat.beq k 2874743) (0, 2606) ((0, 0)))))) (cond (Nat.beq k 2967735) (0, 856) (cond (Nat.blt k 2987639) (cond (Nat.blt k 2987383) (cond (Nat.beq k 2968183) (0, 1985) (0, 0)) (cond (Nat.beq k 2987383) (0, 3838) ((0, 0)))) (cond (Nat.beq k 2987639) (0, 1437) (cond (Nat.blt k 2999799) (cond (Nat.beq k 2997047) (0, 500) (0, 0)) (cond (Nat.beq k 2999799) (0, 1836) ((0, 0)))))))))))
private def p3BST_56 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161784) (cond (Nat.blt k 2031736) (cond (Nat.blt k 1794040) (cond (Nat.blt k 1678840) (cond (Nat.blt k 1671096) (cond (Nat.beq k 1663992) (0, 2583) (0, 0)) (cond (Nat.beq k 1671096) (0, 1618) (cond (Nat.beq k 1671544) (0, 2529) (0, 0)))) (cond (Nat.beq k 1678840) (0, 11487) (cond (Nat.blt k 1772088) (cond (Nat.beq k 1681144) (0, 703) (0, 0)) (cond (Nat.beq k 1772088) (0, 3289) ((0, 0)))))) (cond (Nat.beq k 1794040) (0, 3912) (cond (Nat.blt k 1919096) (cond (Nat.blt k 1916344) (cond (Nat.beq k 1798840) (0, 1925) (0, 0)) (cond (Nat.beq k 1916344) (0, 1114) ((0, 0)))) (cond (Nat.beq k 1919096) (0, 3331) (cond (Nat.blt k 2029240) (cond (Nat.beq k 2026936) (0, 1596) (0, 0)) (cond (Nat.beq k 2029240) (0, 4467) ((0, 0)))))))) (cond (Nat.beq k 2031736) (0, 2747) (cond (Nat.blt k 2149240) (cond (Nat.blt k 2142136) (cond (Nat.blt k 2041400) (cond (Nat.beq k 2034296) (0, 1229) (0, 0)) (cond (Nat.beq k 2041400) (0, 426) (cond (Nat.beq k 2124984) (0, 2453) (0, 0)))) (cond (Nat.beq k 2142136) (0, 2231) (cond (Nat.blt k 2146936) (cond (Nat.beq k 2144632) (0, 1207) (0, 0)) (cond (Nat.beq k 2146936) (0, 970) ((0, 0)))))) (cond (Nat.beq k 2149240) (0, 6379) (cond (Nat.blt k 2158648) (cond (Nat.blt k 2154296) (cond (Nat.beq k 2151992) (0, 7043) (0, 0)) (cond (Nat.beq k 2154296) (0, 1423) ((0, 0)))) (cond (Nat.beq k 2158648) (0, 1331) (cond (Nat.blt k 2161400) (cond (Nat.beq k 2159096) (0, 1360) (0, 0)) (cond (Nat.beq k 2161400) (0, 1774) ((0, 0)))))))))) (cond (Nat.beq k 2161784) (0, 772) (cond (Nat.blt k 2519544) (cond (Nat.blt k 2490232) (cond (Nat.blt k 2281784) (cond (Nat.blt k 2276984) (cond (Nat.beq k 2276792) (0, 1775) (0, 0)) (cond (Nat.beq k 2276984) (0, 438) (cond (Nat.beq k 2278648) (0, 730) (0, 0)))) (cond (Nat.beq k 2281784) (0, 456) (cond (Nat.blt k 2397048) (cond (Nat.beq k 2394296) (0, 1534) (0, 0)) (cond (Nat.beq k 2397048) (0, 3505) ((0, 0)))))) (cond (Nat.beq k 2490232) (0, 3334) (cond (Nat.blt k 2507192) (cond (Nat.blt k 2502392) (cond (Nat.beq k 2495032) (0, 1) (0, 0)) (cond (Nat.beq k 2502392) (0, 2502) ((0, 0)))) (cond (Nat.beq k 2507192) (0, 776) (cond (Nat.blt k 2512184) (cond (Nat.beq k 2511992) (0, 1303) (0, 0)) (cond (Nat.beq k 2512184) (0, 564) ((0, 0)))))))) (cond (Nat.beq k 2519544) (0, 557) (cond (Nat.blt k 2968184) (cond (Nat.blt k 2637240) (cond (Nat.blt k 2522040) (cond (Nat.beq k 2521592) (0, 7679) (0, 0)) (cond (Nat.beq k 2522040) (0, 367) (cond (Nat.beq k 2615032) (0, 1506) (0, 0)))) (cond (Nat.beq k 2637240) (0, 1268) (cond (Nat.blt k 2967736) (cond (Nat.beq k 2759288) (0, 1408) (0, 0)) (cond (Nat.beq k 2967736) (0, 605) ((0, 0)))))) (cond (Nat.beq k 2968184) (0, 608) (cond (Nat.blt k 2985336) (cond (Nat.blt k 2982584) (cond (Nat.beq k 2972984) (0, 2595) (0, 0)) (cond (Nat.beq k 2982584) (0, 1507) ((0, 0)))) (cond (Nat.beq k 2985336) (0, 547) (cond (Nat.blt k 2987640) (cond (Nat.beq k 2987384) (0, 545) (0, 0)) (cond (Nat.beq k 2987640) (0, 1685) ((0, 0)))))))))))
private def p3BST_57 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2161785) (cond (Nat.blt k 2039097) (cond (Nat.blt k 1791545) (cond (Nat.blt k 1671545) (cond (Nat.blt k 1668793) (cond (Nat.beq k 1663993) (0, 997) (0, 0)) (cond (Nat.beq k 1668793) (0, 1612) ((0, 0)))) (cond (Nat.beq k 1671545) (0, 2657) (cond (Nat.blt k 1781689) (cond (Nat.beq k 1678841) (0, 3601) (0, 0)) (cond (Nat.beq k 1781689) (0, 1053) ((0, 0)))))) (cond (Nat.beq k 1791545) (0, 4638) (cond (Nat.blt k 2026937) (cond (Nat.blt k 1916537) (cond (Nat.beq k 1798841) (0, 1501) (0, 0)) (cond (Nat.beq k 1916537) (0, 530) ((0, 0)))) (cond (Nat.beq k 2026937) (0, 5594) (cond (Nat.blt k 2031737) (cond (Nat.beq k 2029433) (0, 3056) (0, 0)) (cond (Nat.beq k 2031737) (0, 1119) ((0, 0)))))))) (cond (Nat.beq k 2039097) (0, 1664) (cond (Nat.blt k 2151737) (cond (Nat.blt k 2144633) (cond (Nat.blt k 2139641) (cond (Nat.beq k 2124985) (0, 8917) (0, 0)) (cond (Nat.beq k 2139641) (0, 3295) ((0, 0)))) (cond (Nat.beq k 2144633) (0, 3824) (cond (Nat.blt k 2149241) (cond (Nat.beq k 2146937) (0, 2366) (0, 0)) (cond (Nat.beq k 2149241) (0, 1467) ((0, 0)))))) (cond (Nat.beq k 2151737) (0, 478) (cond (Nat.blt k 2158649) (cond (Nat.blt k 2154297) (cond (Nat.beq k 2151993) (0, 7331) (0, 0)) (cond (Nat.beq k 2154297) (0, 539) ((0, 0)))) (cond (Nat.beq k 2158649) (0, 1208) (cond (Nat.blt k 2161593) (cond (Nat.beq k 2159097) (0, 1313) (0, 0)) (cond (Nat.beq k 2161593) (0, 3469) ((0, 0)))))))))) (cond (Nat.beq k 2161785) (0, 4921) (cond (Nat.blt k 2519545) (cond (Nat.blt k 2394297) (cond (Nat.blt k 2279097) (cond (Nat.blt k 2278649) (cond (Nat.beq k 2276793) (0, 1630) (0, 0)) (cond (Nat.beq k 2278649) (0, 578) ((0, 0)))) (cond (Nat.beq k 2279097) (0, 1636) (cond (Nat.blt k 2281849) (cond (Nat.beq k 2281785) (0, 5540) (0, 0)) (cond (Nat.beq k 2281849) (0, 4816) ((0, 0)))))) (cond (Nat.beq k 2394297) (0, 616) (cond (Nat.blt k 2507193) (cond (Nat.blt k 2495033) (cond (Nat.beq k 2477881) (0, 1011) (0, 0)) (cond (Nat.beq k 2495033) (0, 2200) ((0, 0)))) (cond (Nat.beq k 2507193) (0, 2848) (cond (Nat.blt k 2514297) (cond (Nat.beq k 2511993) (22, 4254) (0, 0)) (cond (Nat.beq k 2514297) (0, 828) ((0, 0)))))))) (cond (Nat.beq k 2519545) (0, 974) (cond (Nat.blt k 2968185) (cond (Nat.blt k 2620089) (cond (Nat.blt k 2615033) (cond (Nat.beq k 2522041) (0, 644) (0, 0)) (cond (Nat.beq k 2615033) (0, 9875) ((0, 0)))) (cond (Nat.beq k 2620089) (0, 7150) (cond (Nat.blt k 2759289) (cond (Nat.beq k 2757241) (0, 6835) (0, 0)) (cond (Nat.beq k 2759289) (0, 2456) ((0, 0)))))) (cond (Nat.beq k 2968185) (0, 4445) (cond (Nat.blt k 2987641) (cond (Nat.blt k 2987385) (cond (Nat.beq k 2972985) (0, 767) (0, 0)) (cond (Nat.beq k 2987385) (0, 4839) ((0, 0)))) (cond (Nat.beq k 2987641) (0, 646) (cond (Nat.beq k 2992185) (0, 2654) (0, 0)))))))))
private def p3BST_58 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2281786) (cond (Nat.blt k 2036794) (cond (Nat.blt k 1789242) (cond (Nat.blt k 1676346) (cond (Nat.blt k 1671546) (cond (Nat.beq k 1668794) (0, 2627) (0, 0)) (cond (Nat.beq k 1671546) (0, 2058) (cond (Nat.beq k 1675898) (0, 3976) (0, 0)))) (cond (Nat.beq k 1676346) (0, 1637) (cond (Nat.blt k 1788794) (cond (Nat.beq k 1781690) (0, 2513) (0, 0)) (cond (Nat.beq k 1788794) (0, 8221) ((0, 0)))))) (cond (Nat.beq k 1789242) (0, 2354) (cond (Nat.blt k 2029434) (cond (Nat.blt k 1916538) (cond (Nat.beq k 1798842) (0, 1144) (0, 0)) (cond (Nat.beq k 1916538) (0, 53) ((0, 0)))) (cond (Nat.beq k 2029434) (0, 883) (cond (Nat.blt k 2034042) (cond (Nat.beq k 2031738) (0, 7017) (0, 0)) (cond (Nat.beq k 2034042) (0, 1573) ((0, 0)))))))) (cond (Nat.beq k 2036794) (0, 669) (cond (Nat.blt k 2151994) (cond (Nat.blt k 2146938) (cond (Nat.blt k 2144634) (cond (Nat.beq k 2039098) (0, 1229) (0, 0)) (cond (Nat.beq k 2144634) (0, 3247) ((0, 0)))) (cond (Nat.beq k 2146938) (0, 6977) (cond (Nat.blt k 2151738) (cond (Nat.beq k 2149434) (0, 3686) (0, 0)) (cond (Nat.beq k 2151738) (0, 1546) ((0, 0)))))) (cond (Nat.beq k 2151994) (0, 2067) (cond (Nat.blt k 2159098) (cond (Nat.blt k 2156794) (cond (Nat.beq k 2154042) (0, 1498) (0, 0)) (cond (Nat.beq k 2156794) (0, 9778) ((0, 0)))) (cond (Nat.beq k 2159098) (0, 1601) (cond (Nat.blt k 2279098) (cond (Nat.beq k 2276794) (0, 1147) (0, 0)) (cond (Nat.beq k 2279098) (0, 1804) ((0, 0)))))))))) (cond (Nat.beq k 2281786) (0, 3540) (cond (Nat.blt k 2519546) (cond (Nat.blt k 2497530) (cond (Nat.blt k 2401850) (cond (Nat.blt k 2394490) (cond (Nat.beq k 2281850) (0, 1461) (0, 0)) (cond (Nat.beq k 2394490) (0, 879) ((0, 0)))) (cond (Nat.beq k 2401850) (0, 165) (cond (Nat.blt k 2495034) (cond (Nat.beq k 2477882) (0, 826) (0, 0)) (cond (Nat.beq k 2495034) (0, 5313) ((0, 0)))))) (cond (Nat.beq k 2497530) (0, 7263) (cond (Nat.blt k 2511994) (cond (Nat.blt k 2507194) (cond (Nat.beq k 2504890) (0, 967) (0, 0)) (cond (Nat.beq k 2507194) (0, 2305) ((0, 0)))) (cond (Nat.beq k 2511994) (0, 961) (cond (Nat.blt k 2519482) (cond (Nat.beq k 2516794) (0, 2648) (0, 0)) (cond (Nat.beq k 2519482) (0, 399) ((0, 0)))))))) (cond (Nat.beq k 2519546) (0, 1439) (cond (Nat.blt k 2874490) (cond (Nat.blt k 2642042) (cond (Nat.blt k 2620090) (cond (Nat.beq k 2615034) (0, 1105) (0, 0)) (cond (Nat.beq k 2620090) (0, 4050) ((0, 0)))) (cond (Nat.beq k 2642042) (0, 3258) (cond (Nat.blt k 2759290) (cond (Nat.beq k 2757242) (0, 1432) (0, 0)) (cond (Nat.beq k 2759290) (0, 674) ((0, 0)))))) (cond (Nat.beq k 2874490) (0, 1516) (cond (Nat.blt k 2987386) (cond (Nat.blt k 2972986) (cond (Nat.beq k 2968186) (0, 1571) (0, 0)) (cond (Nat.beq k 2972986) (0, 4729) ((0, 0)))) (cond (Nat.beq k 2987386) (0, 1820) (cond (Nat.blt k 2992186) (cond (Nat.beq k 2990138) (0, 1020) (0, 0)) (cond (Nat.beq k 2992186) (0, 848) ((0, 0)))))))))))
private def p3BST_59 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2159099) (cond (Nat.blt k 2031739) (cond (Nat.blt k 1786491) (cond (Nat.blt k 1674043) (cond (Nat.blt k 1673595) (cond (Nat.beq k 1668795) (0, 8516) (0, 0)) (cond (Nat.beq k 1673595) (0, 3393) ((0, 0)))) (cond (Nat.beq k 1674043) (0, 5545) (cond (Nat.blt k 1781691) (cond (Nat.beq k 1676347) (0, 2801) (0, 0)) (cond (Nat.beq k 1781691) (0, 6874) ((0, 0)))))) (cond (Nat.beq k 1786491) (0, 5260) (cond (Nat.blt k 1916539) (cond (Nat.blt k 1789243) (cond (Nat.beq k 1788795) (0, 7194) (0, 0)) (cond (Nat.beq k 1789243) (0, 789) ((0, 0)))) (cond (Nat.beq k 1916539) (0, 809) (cond (Nat.beq k 2029435) (0, 8107) (0, 0)))))) (cond (Nat.beq k 2031739) (0, 2006) (cond (Nat.blt k 2149435) (cond (Nat.blt k 2134587) (cond (Nat.blt k 2036795) (cond (Nat.beq k 2034235) (0, 958) (0, 0)) (cond (Nat.beq k 2036795) (0, 575) ((0, 0)))) (cond (Nat.beq k 2134587) (0, 2878) (cond (Nat.blt k 2144635) (cond (Nat.beq k 2144443) (0, 10427) (0, 0)) (cond (Nat.beq k 2144635) (0, 4597) ((0, 0)))))) (cond (Nat.beq k 2149435) (0, 1036) (cond (Nat.blt k 2154043) (cond (Nat.blt k 2151995) (cond (Nat.beq k 2151739) (0, 1550) (0, 0)) (cond (Nat.beq k 2151995) (0, 771) ((0, 0)))) (cond (Nat.beq k 2154043) (0, 1505) (cond (Nat.beq k 2156795) (0, 4658) (0, 0)))))))) (cond (Nat.beq k 2159099) (0, 988) (cond (Nat.blt k 2514747) (cond (Nat.blt k 2497531) (cond (Nat.blt k 2279099) (cond (Nat.blt k 2276795) (cond (Nat.beq k 2161595) (0, 2224) (0, 0)) (cond (Nat.beq k 2276795) (0, 1077) ((0, 0)))) (cond (Nat.beq k 2279099) (0, 637) (cond (Nat.blt k 2394491) (cond (Nat.beq k 2279291) (0, 4547) (0, 0)) (cond (Nat.beq k 2394491) (0, 3349) ((0, 0)))))) (cond (Nat.beq k 2497531) (0, 2612) (cond (Nat.blt k 2514491) (cond (Nat.blt k 2511995) (cond (Nat.beq k 2504891) (0, 875) (0, 0)) (cond (Nat.beq k 2511995) (0, 1258) ((0, 0)))) (cond (Nat.beq k 2514491) (0, 1254) (cond (Nat.beq k 2514683) (0, 946) (0, 0)))))) (cond (Nat.beq k 2514747) (0, 237) (cond (Nat.blt k 2634747) (cond (Nat.blt k 2519547) (cond (Nat.blt k 2519483) (cond (Nat.beq k 2516795) (0, 1440) (0, 0)) (cond (Nat.beq k 2519483) (0, 493) ((0, 0)))) (cond (Nat.beq k 2519547) (0, 11884) (cond (Nat.blt k 2624891) (cond (Nat.beq k 2615035) (0, 3877) (0, 0)) (cond (Nat.beq k 2624891) (0, 1096) ((0, 0)))))) (cond (Nat.beq k 2634747) (0, 4558) (cond (Nat.blt k 2972987) (cond (Nat.blt k 2759291) (cond (Nat.beq k 2639739) (0, 629) (0, 0)) (cond (Nat.beq k 2759291) (0, 2152) ((0, 0)))) (cond (Nat.beq k 2972987) (0, 695) (cond (Nat.beq k 2992187) (0, 5591) (0, 0)))))))))
private def p3BST_60 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2154236) (cond (Nat.blt k 2029244) (cond (Nat.blt k 1781692) (cond (Nat.blt k 1676348) (cond (Nat.blt k 1674044) (cond (Nat.beq k 1673596) (0, 2310) (0, 0)) (cond (Nat.beq k 1674044) (0, 5320) ((0, 0)))) (cond (Nat.beq k 1676348) (0, 7881) (cond (Nat.blt k 1681340) (cond (Nat.beq k 1681148) (0, 1482) (0, 0)) (cond (Nat.beq k 1681340) (0, 489) ((0, 0)))))) (cond (Nat.beq k 1781692) (0, 806) (cond (Nat.blt k 1794044) (cond (Nat.blt k 1789244) (cond (Nat.beq k 1786492) (0, 5362) (0, 0)) (cond (Nat.beq k 1789244) (0, 1429) ((0, 0)))) (cond (Nat.beq k 1794044) (0, 11479) (cond (Nat.blt k 2019388) (cond (Nat.beq k 1916540) (0, 1506) (0, 0)) (cond (Nat.beq k 2019388) (0, 1155) ((0, 0)))))))) (cond (Nat.beq k 2029244) (0, 1) (cond (Nat.blt k 2134588) (cond (Nat.blt k 2036540) (cond (Nat.blt k 2034236) (cond (Nat.beq k 2029436) (0, 5193) (0, 0)) (cond (Nat.beq k 2034236) (0, 1440) ((0, 0)))) (cond (Nat.beq k 2036540) (0, 1456) (cond (Nat.blt k 2041596) (cond (Nat.beq k 2038844) (0, 670) (0, 0)) (cond (Nat.beq k 2041596) (0, 1396) ((0, 0)))))) (cond (Nat.beq k 2134588) (0, 2327) (cond (Nat.blt k 2149436) (cond (Nat.blt k 2142140) (cond (Nat.beq k 2141692) (0, 707) (0, 0)) (cond (Nat.beq k 2142140) (0, 3335) ((0, 0)))) (cond (Nat.beq k 2149436) (0, 10430) (cond (Nat.blt k 2151996) (cond (Nat.beq k 2151740) (0, 1725) (0, 0)) (cond (Nat.beq k 2151996) (0, 3017) ((0, 0)))))))))) (cond (Nat.beq k 2154236) (0, 895) (cond (Nat.blt k 2514492) (cond (Nat.blt k 2394492) (cond (Nat.blt k 2276540) (cond (Nat.blt k 2161596) (cond (Nat.beq k 2156796) (0, 3086) (0, 0)) (cond (Nat.beq k 2161596) (0, 831) ((0, 0)))) (cond (Nat.beq k 2276540) (0, 1231) (cond (Nat.blt k 2276988) (cond (Nat.beq k 2276796) (0, 1295) (0, 0)) (cond (Nat.beq k 2276988) (0, 3715) ((0, 0)))))) (cond (Nat.beq k 2394492) (0, 5791) (cond (Nat.blt k 2502332) (cond (Nat.blt k 2499836) (cond (Nat.beq k 2497532) (0, 3304) (0, 0)) (cond (Nat.beq k 2499836) (0, 1842) ((0, 0)))) (cond (Nat.beq k 2502332) (0, 782) (cond (Nat.blt k 2511996) (cond (Nat.beq k 2509692) (0, 3419) (0, 0)) (cond (Nat.beq k 2511996) (0, 740) ((0, 0)))))))) (cond (Nat.beq k 2514492) (0, 3423) (cond (Nat.blt k 2624892) (cond (Nat.blt k 2519548) (cond (Nat.blt k 2519484) (cond (Nat.beq k 2516796) (0, 3441) (0, 0)) (cond (Nat.beq k 2519484) (0, 2639) ((0, 0)))) (cond (Nat.beq k 2519548) (0, 5748) (cond (Nat.blt k 2615228) (cond (Nat.beq k 2521596) (0, 719) (0, 0)) (cond (Nat.beq k 2615228) (0, 5652) ((0, 0)))))) (cond (Nat.beq k 2624892) (0, 4995) (cond (Nat.blt k 2972988) (cond (Nat.blt k 2637180) (cond (Nat.beq k 2629692) (0, 1097) (0, 0)) (cond (Nat.beq k 2637180) (0, 571) ((0, 0)))) (cond (Nat.beq k 2972988) (0, 3521) (cond (Nat.blt k 2992188) (cond (Nat.beq k 2987644) (0, 529) (0, 0)) (cond (Nat.beq k 2992188) (0, 1211) ((0, 0)))))))))))
private def p3BST_61 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2158845) (cond (Nat.blt k 2034237) (cond (Nat.blt k 1789245) (cond (Nat.blt k 1678397) (cond (Nat.blt k 1674045) (cond (Nat.beq k 1673597) (0, 2970) (0, 0)) (cond (Nat.beq k 1674045) (0, 5968) ((0, 0)))) (cond (Nat.beq k 1678397) (0, 10955) (cond (Nat.blt k 1786493) (cond (Nat.beq k 1678845) (0, 1128) (0, 0)) (cond (Nat.beq k 1786493) (0, 3098) ((0, 0)))))) (cond (Nat.beq k 1789245) (0, 2295) (cond (Nat.blt k 2026493) (cond (Nat.blt k 2019389) (cond (Nat.beq k 1791293) (0, 6307) (0, 0)) (cond (Nat.beq k 2019389) (0, 1117) ((0, 0)))) (cond (Nat.beq k 2026493) (0, 4357) (cond (Nat.blt k 2029245) (cond (Nat.beq k 2026941) (0, 1479) (0, 0)) (cond (Nat.beq k 2029245) (0, 1) ((0, 0)))))))) (cond (Nat.beq k 2034237) (0, 1226) (cond (Nat.blt k 2142141) (cond (Nat.blt k 2041597) (cond (Nat.blt k 2039037) (cond (Nat.beq k 2036541) (0, 1539) (0, 0)) (cond (Nat.beq k 2039037) (0, 549) ((0, 0)))) (cond (Nat.beq k 2041597) (0, 4335) (cond (Nat.blt k 2139389) (cond (Nat.beq k 2134589) (0, 3389) (0, 0)) (cond (Nat.beq k 2139389) (0, 2418) ((0, 0)))))) (cond (Nat.beq k 2142141) (0, 2336) (cond (Nat.blt k 2151933) (cond (Nat.blt k 2149437) (cond (Nat.beq k 2149245) (0, 593) (0, 0)) (cond (Nat.beq k 2149437) (0, 4641) ((0, 0)))) (cond (Nat.beq k 2151933) (0, 587) (cond (Nat.blt k 2156541) (cond (Nat.beq k 2154237) (0, 775) (0, 0)) (cond (Nat.beq k 2156541) (0, 1249) ((0, 0)))))))))) (cond (Nat.beq k 2158845) (0, 971) (cond (Nat.blt k 2509693) (cond (Nat.blt k 2276989) (cond (Nat.blt k 2161789) (cond (Nat.blt k 2161597) (cond (Nat.beq k 2161341) (0, 295) (0, 0)) (cond (Nat.beq k 2161597) (0, 937) ((0, 0)))) (cond (Nat.beq k 2161789) (0, 117) (cond (Nat.blt k 2276797) (cond (Nat.beq k 2276541) (0, 2396) (0, 0)) (cond (Nat.beq k 2276797) (0, 1077) ((0, 0)))))) (cond (Nat.beq k 2276989) (0, 1511) (cond (Nat.blt k 2497533) (cond (Nat.blt k 2394493) (cond (Nat.beq k 2279293) (0, 1096) (0, 0)) (cond (Nat.beq k 2394493) (0, 1234) ((0, 0)))) (cond (Nat.beq k 2497533) (0, 722) (cond (Nat.blt k 2507389) (cond (Nat.beq k 2502333) (0, 1185) (0, 0)) (cond (Nat.beq k 2507389) (0, 269) ((0, 0)))))))) (cond (Nat.beq k 2509693) (0, 10019) (cond (Nat.blt k 2615229) (cond (Nat.blt k 2519485) (cond (Nat.blt k 2516797) (cond (Nat.beq k 2514493) (0, 1078) (0, 0)) (cond (Nat.beq k 2516797) (0, 3376) ((0, 0)))) (cond (Nat.beq k 2519485) (0, 2557) (cond (Nat.blt k 2521597) (cond (Nat.beq k 2519549) (0, 4494) (0, 0)) (cond (Nat.beq k 2521597) (0, 819) ((0, 0)))))) (cond (Nat.beq k 2615229) (0, 566) (cond (Nat.blt k 2637181) (cond (Nat.blt k 2629693) (cond (Nat.beq k 2622589) (0, 473) (0, 0)) (cond (Nat.beq k 2629693) (0, 1027) ((0, 0)))) (cond (Nat.beq k 2637181) (0, 815) (cond (Nat.blt k 2992637) (cond (Nat.beq k 2977789) (0, 4187) (0, 0)) (cond (Nat.beq k 2992637) (0, 3805) ((0, 0)))))))))))
private def p3BST_62 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2276798) (cond (Nat.blt k 2034238) (cond (Nat.blt k 1794046) (cond (Nat.blt k 1681150) (cond (Nat.blt k 1678398) (cond (Nat.beq k 1674046) (0, 1465) (0, 0)) (cond (Nat.beq k 1678398) (0, 8758) (cond (Nat.beq k 1678846) (0, 4030) (0, 0)))) (cond (Nat.beq k 1681150) (0, 173) (cond (Nat.blt k 1791294) (cond (Nat.beq k 1786494) (0, 893) (0, 0)) (cond (Nat.beq k 1791294) (0, 1124) ((0, 0)))))) (cond (Nat.beq k 1794046) (0, 1073) (cond (Nat.blt k 2024190) (cond (Nat.blt k 1799038) (cond (Nat.beq k 1798846) (24, 814) (0, 0)) (cond (Nat.beq k 1799038) (0, 674) (cond (Nat.beq k 2019390) (0, 4074) (0, 0)))) (cond (Nat.beq k 2024190) (0, 1487) (cond (Nat.blt k 2026942) (cond (Nat.beq k 2026494) (0, 620) (0, 0)) (cond (Nat.beq k 2026942) (0, 2816) ((0, 0)))))))) (cond (Nat.beq k 2034238) (0, 2151) (cond (Nat.blt k 2154238) (cond (Nat.blt k 2146494) (cond (Nat.blt k 2139390) (cond (Nat.beq k 2039038) (0, 754) (0, 0)) (cond (Nat.beq k 2139390) (0, 1977) (cond (Nat.beq k 2142142) (0, 1864) (0, 0)))) (cond (Nat.beq k 2146494) (0, 1374) (cond (Nat.blt k 2151934) (cond (Nat.beq k 2146942) (0, 3788) (0, 0)) (cond (Nat.beq k 2151934) (0, 964) ((0, 0)))))) (cond (Nat.beq k 2154238) (0, 1107) (cond (Nat.blt k 2161342) (cond (Nat.blt k 2159038) (cond (Nat.beq k 2156542) (0, 1870) (0, 0)) (cond (Nat.beq k 2159038) (0, 775) (cond (Nat.beq k 2159294) (0, 1815) (0, 0)))) (cond (Nat.beq k 2161342) (0, 728) (cond (Nat.blt k 2276542) (cond (Nat.beq k 2161598) (0, 6547) (0, 0)) (cond (Nat.beq k 2276542) (0, 1259) ((0, 0)))))))))) (cond (Nat.beq k 2276798) (0, 573) (cond (Nat.blt k 2615230) (cond (Nat.blt k 2502334) (cond (Nat.blt k 2394238) (cond (Nat.blt k 2279294) (cond (Nat.beq k 2276990) (0, 2009) (0, 0)) (cond (Nat.beq k 2279294) (0, 1027) (cond (Nat.beq k 2281790) (0, 381) (0, 0)))) (cond (Nat.beq k 2394238) (0, 1454) (cond (Nat.blt k 2495038) (cond (Nat.beq k 2394494) (0, 3407) (0, 0)) (cond (Nat.beq k 2495038) (0, 274) ((0, 0)))))) (cond (Nat.beq k 2502334) (0, 4448) (cond (Nat.blt k 2516798) (cond (Nat.blt k 2507390) (cond (Nat.beq k 2507134) (0, 972) (0, 0)) (cond (Nat.beq k 2507390) (0, 824) (cond (Nat.beq k 2514494) (0, 5860) (0, 0)))) (cond (Nat.beq k 2516798) (0, 8267) (cond (Nat.blt k 2521598) (cond (Nat.beq k 2517182) (0, 569) (0, 0)) (cond (Nat.beq k 2521598) (0, 434) ((0, 0)))))))) (cond (Nat.beq k 2615230) (0, 2026) (cond (Nat.blt k 2977790) (cond (Nat.blt k 2637182) (cond (Nat.blt k 2629694) (cond (Nat.beq k 2620030) (0, 4545) (0, 0)) (cond (Nat.beq k 2629694) (0, 4619) (cond (Nat.beq k 2636798) (0, 533) (0, 0)))) (cond (Nat.beq k 2637182) (0, 4062) (cond (Nat.blt k 2968126) (cond (Nat.beq k 2877438) (0, 4548) (0, 0)) (cond (Nat.beq k 2968126) (0, 919) ((0, 0)))))) (cond (Nat.beq k 2977790) (0, 388) (cond (Nat.blt k 2987582) (cond (Nat.blt k 2987390) (cond (Nat.beq k 2986942) (0, 1372) (0, 0)) (cond (Nat.beq k 2987390) (0, 961) ((0, 0)))) (cond (Nat.beq k 2987582) (0, 640) (cond (Nat.blt k 3002494) (cond (Nat.beq k 2996990) (0, 828) (0, 0)) (cond (Nat.beq k 3002494) (0, 319) ((0, 0)))))))))))
private def p3BST_63 (k : Nat) : Nat × Nat :=
  cond (Nat.blt k 2279039) (cond (Nat.blt k 2139391) (cond (Nat.blt k 2019391) (cond (Nat.blt k 1791295) (cond (Nat.blt k 1678399) (cond (Nat.beq k 1674047) (0, 578) (0, 0)) (cond (Nat.beq k 1678399) (0, 2161) (cond (Nat.beq k 1678847) (0, 2058) (0, 0)))) (cond (Nat.beq k 1791295) (0, 7026) (cond (Nat.blt k 1798847) (cond (Nat.beq k 1794047) (0, 806) (0, 0)) (cond (Nat.beq k 1798847) (0, 1170) ((0, 0)))))) (cond (Nat.beq k 2019391) (0, 4684) (cond (Nat.blt k 2031743) (cond (Nat.blt k 2026943) (cond (Nat.beq k 2024191) (0, 6460) (0, 0)) (cond (Nat.beq k 2026943) (0, 3948) ((0, 0)))) (cond (Nat.beq k 2031743) (0, 3915) (cond (Nat.blt k 2041343) (cond (Nat.beq k 2039039) (0, 2634) (0, 0)) (cond (Nat.beq k 2041343) (0, 1775) ((0, 0)))))))) (cond (Nat.beq k 2139391) (0, 9366) (cond (Nat.blt k 2159295) (cond (Nat.blt k 2151935) (cond (Nat.blt k 2144639) (cond (Nat.beq k 2144191) (0, 5662) (0, 0)) (cond (Nat.beq k 2144639) (0, 1425) (cond (Nat.beq k 2146943) (0, 1547) (0, 0)))) (cond (Nat.beq k 2151935) (0, 1483) (cond (Nat.blt k 2159039) (cond (Nat.beq k 2154239) (0, 1503) (0, 0)) (cond (Nat.beq k 2159039) (0, 1024) ((0, 0)))))) (cond (Nat.beq k 2159295) (0, 5448) (cond (Nat.blt k 2161791) (cond (Nat.blt k 2161599) (cond (Nat.beq k 2161343) (0, 873) (0, 0)) (cond (Nat.beq k 2161599) (0, 3335) ((0, 0)))) (cond (Nat.beq k 2161791) (0, 228) (cond (Nat.blt k 2276991) (cond (Nat.beq k 2276543) (0, 1501) (0, 0)) (cond (Nat.beq k 2276991) (0, 1367) ((0, 0)))))))))) (cond (Nat.beq k 2279039) (0, 1158) (cond (Nat.blt k 2620031) (cond (Nat.blt k 2507135) (cond (Nat.blt k 2394495) (cond (Nat.blt k 2281791) (cond (Nat.beq k 2279295) (0, 2308) (0, 0)) (cond (Nat.beq k 2281791) (0, 617) (cond (Nat.beq k 2394239) (0, 1754) (0, 0)))) (cond (Nat.beq k 2394495) (0, 4740) (cond (Nat.blt k 2502335) (cond (Nat.beq k 2495039) (0, 2057) (0, 0)) (cond (Nat.beq k 2502335) (0, 4153) ((0, 0)))))) (cond (Nat.beq k 2507135) (0, 4515) (cond (Nat.blt k 2522047) (cond (Nat.blt k 2521599) (cond (Nat.beq k 2514495) (0, 4441) (0, 0)) (cond (Nat.beq k 2521599) (0, 669) ((0, 0)))) (cond (Nat.beq k 2522047) (0, 589) (cond (Nat.blt k 2615231) (cond (Nat.beq k 2615039) (0, 1169) (0, 0)) (cond (Nat.beq k 2615231) (0, 3448) ((0, 0)))))))) (cond (Nat.beq k 2620031) (0, 1367) (cond (Nat.blt k 2968127) (cond (Nat.blt k 2637183) (cond (Nat.blt k 2629695) (cond (Nat.beq k 2627391) (0, 1227) (0, 0)) (cond (Nat.beq k 2629695) (0, 514) (cond (Nat.beq k 2634495) (0, 1152) (0, 0)))) (cond (Nat.beq k 2637183) (0, 742) (cond (Nat.blt k 2759295) (cond (Nat.beq k 2637247) (0, 8274) (0, 0)) (cond (Nat.beq k 2759295) (0, 776) ((0, 0)))))) (cond (Nat.beq k 2968127) (0, 3366) (cond (Nat.blt k 2986943) (cond (Nat.blt k 2982591) (cond (Nat.beq k 2975487) (0, 1234) (0, 0)) (cond (Nat.beq k 2982591) (0, 2808) ((0, 0)))) (cond (Nat.beq k 2986943) (0, 1325) (cond (Nat.blt k 2987775) (cond (Nat.beq k 2987391) (0, 2372) (0, 0)) (cond (Nat.beq k 2987775) (0, 489) ((0, 0)))))))))))

def p3Lookup (k : Nat) : Nat × Nat :=
  match k % 64 with
  | 0 => p3BST_0 k
  | 1 => p3BST_1 k
  | 2 => p3BST_2 k
  | 3 => p3BST_3 k
  | 4 => p3BST_4 k
  | 5 => p3BST_5 k
  | 6 => p3BST_6 k
  | 7 => p3BST_7 k
  | 8 => p3BST_8 k
  | 9 => p3BST_9 k
  | 10 => p3BST_10 k
  | 11 => p3BST_11 k
  | 12 => p3BST_12 k
  | 13 => p3BST_13 k
  | 14 => p3BST_14 k
  | 15 => p3BST_15 k
  | 16 => p3BST_16 k
  | 17 => p3BST_17 k
  | 18 => p3BST_18 k
  | 19 => p3BST_19 k
  | 20 => p3BST_20 k
  | 21 => p3BST_21 k
  | 22 => p3BST_22 k
  | 23 => p3BST_23 k
  | 24 => p3BST_24 k
  | 25 => p3BST_25 k
  | 26 => p3BST_26 k
  | 27 => p3BST_27 k
  | 28 => p3BST_28 k
  | 29 => p3BST_29 k
  | 30 => p3BST_30 k
  | 31 => p3BST_31 k
  | 32 => p3BST_32 k
  | 33 => p3BST_33 k
  | 34 => p3BST_34 k
  | 35 => p3BST_35 k
  | 36 => p3BST_36 k
  | 37 => p3BST_37 k
  | 38 => p3BST_38 k
  | 39 => p3BST_39 k
  | 40 => p3BST_40 k
  | 41 => p3BST_41 k
  | 42 => p3BST_42 k
  | 43 => p3BST_43 k
  | 44 => p3BST_44 k
  | 45 => p3BST_45 k
  | 46 => p3BST_46 k
  | 47 => p3BST_47 k
  | 48 => p3BST_48 k
  | 49 => p3BST_49 k
  | 50 => p3BST_50 k
  | 51 => p3BST_51 k
  | 52 => p3BST_52 k
  | 53 => p3BST_53 k
  | 54 => p3BST_54 k
  | 55 => p3BST_55 k
  | 56 => p3BST_56 k
  | 57 => p3BST_57 k
  | 58 => p3BST_58 k
  | 59 => p3BST_59 k
  | 60 => p3BST_60 k
  | 61 => p3BST_61 k
  | 62 => p3BST_62 k
  | 63 => p3BST_63 k
  | _ => (0, 0)

private noncomputable def p3ValOfEntry (res : Nat × Nat) : ℝ :=
  if h : 1 ≤ res.1 ∧ res.1 ≤ 30 then evalQC (p3PivotQC ⟨res.1 - 1, by omega⟩)
  else (res.2 : ℝ) / 1000000

/-- Exact `ℚ(cos(π/7))` real-valued 3-point certificate `P₃(u, v, w)` on pairwise non-adjacent
distinct triples `(u, v, w)` in `C₇^4` (and `0` otherwise). -/
noncomputable def p3Real (u v w : Fin 4 → Fin 7) : ℝ :=
  if u ≠ v ∧ u ≠ w ∧ v ≠ w ∧ ¬(c7PowPi 4).Adj u v ∧ ¬(c7PowPi 4).Adj u w ∧ ¬(c7PowPi 4).Adj v w then
    p3ValOfEntry (p3Lookup (tripleCode u v w))
  else 0

/-- Pure-`Nat` upper bound `p3HiNat u v w` (`p3Real u v w ≤ p3HiNat u v w / 10^6`). -/
def p3EntryNat (u v w : Fin 4 → Fin 7) : Nat × Nat :=
  if (c7Dist1 (u 0) (v 0) ≥ 2 || c7Dist1 (u 1) (v 1) ≥ 2 || c7Dist1 (u 2) (v 2) ≥ 2 || c7Dist1 (u 3) (v 3) ≥ 2) &&
     (c7Dist1 (u 0) (w 0) ≥ 2 || c7Dist1 (u 1) (w 1) ≥ 2 || c7Dist1 (u 2) (w 2) ≥ 2 || c7Dist1 (u 3) (w 3) ≥ 2) &&
     (c7Dist1 (v 0) (w 0) ≥ 2 || c7Dist1 (v 1) (w 1) ≥ 2 || c7Dist1 (v 2) (w 2) ≥ 2 || c7Dist1 (v 3) (w 3) ≥ 2) then
    p3Lookup (tripleCode u v w)
  else (0, 0)

/-!
================================================================================
## Section 1.5: 4D Sliding-Window `Vec7` Engine (`O(2,401)` Marginal + ALL `72,030` Cliques!)
================================================================================
-/

/-- Fixed-length 7-tuple (zero list allocation in kernel reduction). -/
structure Vec7 (α : Type*) where
  v0 : α
  v1 : α
  v2 : α
  v3 : α
  v4 : α
  v5 : α
  v6 : α

def Vec7.get {α : Type*} (v : Vec7 α) (i : Fin 7) : α :=
  match i.val with
  | 0 => v.v0 | 1 => v.v1 | 2 => v.v2 | 3 => v.v3 | 4 => v.v4 | 5 => v.v5 | _ => v.v6

def Vec7.ofFn {α : Type*} (f : Fin 7 → α) : Vec7 α :=
  ⟨f 0, f 1, f 2, f 3, f 4, f 5, f 6⟩

def Vec7.map {α β : Type*} (g : α → β) (v : Vec7 α) : Vec7 β :=
  ⟨g v.v0, g v.v1, g v.v2, g v.v3, g v.v4, g v.v5, g v.v6⟩

def Vec7.all {α : Type*} (p : α → Bool) (v : Vec7 α) : Bool :=
  p v.v0 && p v.v1 && p v.v2 && p v.v3 && p v.v4 && p v.v5 && p v.v6

def Vec7.sumNat (v : Vec7 Nat) : Nat :=
  v.v0 + v.v1 + v.v2 + v.v3 + v.v4 + v.v5 + v.v6

def Vec7.winSum (v : Vec7 Nat) : Vec7 Nat :=
  ⟨v.v0 + v.v1, v.v1 + v.v2, v.v2 + v.v3, v.v3 + v.v4, v.v4 + v.v5, v.v5 + v.v6, v.v6 + v.v0⟩

def Vec7.winAdd {α : Type*} (add : α → α → α) (v : Vec7 α) : Vec7 α :=
  ⟨add v.v0 v.v1, add v.v1 v.v2, add v.v2 v.v3, add v.v3 v.v4, add v.v4 v.v5, add v.v5 v.v6, add v.v6 v.v0⟩

lemma Vec7.get_ofFn {α : Type*} (f : Fin 7 → α) (i : Fin 7) : (Vec7.ofFn f).get i = f i := by
  fin_cases i <;> rfl

lemma Vec7.get_map {α β : Type*} (g : α → β) (v : Vec7 α) (i : Fin 7) :
    (v.map g).get i = g (v.get i) := by
  fin_cases i <;> rfl

lemma Vec7.all_true_iff {α : Type*} {p : α → Bool} {v : Vec7 α} :
    v.all p = true ↔ ∀ i : Fin 7, p (v.get i) = true := by
  simp only [Vec7.all, Bool.and_eq_true]
  constructor
  · rintro ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩ i
    fin_cases i <;> assumption
  · intro h
    exact ⟨⟨⟨⟨⟨⟨h 0, h 1⟩, h 2⟩, h 3⟩, h 4⟩, h 5⟩, h 6⟩

lemma Vec7.sumNat_eq (v : Vec7 Nat) : v.sumNat = ∑ i : Fin 7, v.get i := by
  rw [Fin.sum_univ_seven]; rfl

lemma Vec7.get_winAdd {α : Type*} (add : α → α → α) (v : Vec7 α) (i : Fin 7) :
    (v.winAdd add).get i = add (v.get i) (v.get (i + 1)) := by
  fin_cases i <;> rfl

abbrev Grid4 (α : Type*) := Vec7 (Vec7 (Vec7 (Vec7 α)))

def Grid4.ofFn {α : Type*} (f : Fin 7 → Fin 7 → Fin 7 → Fin 7 → α) : Grid4 α :=
  Vec7.ofFn fun a0 => Vec7.ofFn fun a1 => Vec7.ofFn fun a2 => Vec7.ofFn fun a3 => f a0 a1 a2 a3

def Grid4.get {α : Type*} (g : Grid4 α) (a0 a1 a2 a3 : Fin 7) : α :=
  Vec7.get (Vec7.get (Vec7.get (Vec7.get g a0) a1) a2) a3

def Grid4.map {α β : Type*} (h : α → β) (g : Grid4 α) : Grid4 β :=
  Vec7.map (Vec7.map (Vec7.map (Vec7.map h))) g

def Grid4.all {α : Type*} (p : α → Bool) (g : Grid4 α) : Bool :=
  Vec7.all (Vec7.all (Vec7.all (Vec7.all p))) g

def Grid4.sumNat (g : Grid4 Nat) : Nat :=
  Vec7.sumNat (Vec7.map (fun g1 => Vec7.sumNat (Vec7.map (fun g2 => Vec7.sumNat (Vec7.map Vec7.sumNat g2)) g1)) g)

lemma Grid4.get_ofFn {α : Type*} (f : Fin 7 → Fin 7 → Fin 7 → Fin 7 → α) (a0 a1 a2 a3 : Fin 7) :
    (Grid4.ofFn f).get a0 a1 a2 a3 = f a0 a1 a2 a3 := by
  simp only [Grid4.ofFn, Grid4.get, Vec7.get_ofFn]

lemma Grid4.get_map {α β : Type*} (h : α → β) (g : Grid4 α) (a0 a1 a2 a3 : Fin 7) :
    (Grid4.map h g).get a0 a1 a2 a3 = h (g.get a0 a1 a2 a3) := by
  simp only [Grid4.map, Grid4.get, Vec7.get_map]

lemma Grid4.all_true_iff {α : Type*} {p : α → Bool} {g : Grid4 α} :
    Grid4.all p g = true ↔ ∀ a0 a1 a2 a3 : Fin 7, p (g.get a0 a1 a2 a3) = true := by
  simp only [Grid4.all, Grid4.get, Vec7.all_true_iff]

lemma Grid4.sumNat_eq (g : Grid4 Nat) :
    Grid4.sumNat g = ∑ a0 : Fin 7, ∑ a1 : Fin 7, ∑ a2 : Fin 7, ∑ a3 : Fin 7, g.get a0 a1 a2 a3 := by
  simp only [Grid4.sumNat, Grid4.get, Vec7.sumNat_eq, Vec7.get_map]

private def vec7Add1 (u v : Vec7 Nat) : Vec7 Nat :=
  ⟨u.v0+v.v0, u.v1+v.v1, u.v2+v.v2, u.v3+v.v3, u.v4+v.v4, u.v5+v.v5, u.v6+v.v6⟩

private def vec7Add2 (u v : Vec7 (Vec7 Nat)) : Vec7 (Vec7 Nat) :=
  ⟨vec7Add1 u.v0 v.v0, vec7Add1 u.v1 v.v1, vec7Add1 u.v2 v.v2, vec7Add1 u.v3 v.v3,
   vec7Add1 u.v4 v.v4, vec7Add1 u.v5 v.v5, vec7Add1 u.v6 v.v6⟩

private def vec7Add3 (u v : Vec7 (Vec7 (Vec7 Nat))) : Vec7 (Vec7 (Vec7 Nat)) :=
  ⟨vec7Add2 u.v0 v.v0, vec7Add2 u.v1 v.v1, vec7Add2 u.v2 v.v2, vec7Add2 u.v3 v.v3,
   vec7Add2 u.v4 v.v4, vec7Add2 u.v5 v.v5, vec7Add2 u.v6 v.v6⟩

private lemma vec7Add1_get (u v : Vec7 Nat) (k : Fin 7) :
    (vec7Add1 u v).get k = u.get k + v.get k := by fin_cases k <;> rfl

private lemma vec7Add2_get (u v : Vec7 (Vec7 Nat)) (j k : Fin 7) :
    ((vec7Add2 u v).get j).get k = (u.get j).get k + (v.get j).get k := by
  fin_cases j <;> exact vec7Add1_get _ _ k

private lemma vec7Add3_get (u v : Vec7 (Vec7 (Vec7 Nat))) (i j k : Fin 7) :
    (((vec7Add3 u v).get i).get j).get k = ((u.get i).get j).get k + ((v.get i).get j).get k := by
  fin_cases i <;> exact vec7Add2_get _ _ j k

private lemma Vec7.get_winSum (v : Vec7 Nat) (k : Fin 7) :
    v.winSum.get k = v.get k + v.get (k + 1) := by fin_cases k <;> rfl

def Grid4.boxSumFast (g : Grid4 Nat) : Grid4 Nat :=
  let s3 := Vec7.map (Vec7.map (Vec7.map Vec7.winSum)) g
  let s2 := Vec7.map (Vec7.map (Vec7.winAdd vec7Add1)) s3
  let s1 := Vec7.map (Vec7.winAdd vec7Add2) s2
  Vec7.winAdd vec7Add3 s1

/-- Exact 4D sliding-window box-sum identity (0.05s pure structural proof!). -/
lemma Grid4.get_boxSumFast (g : Grid4 Nat) (a0 a1 a2 a3 : Fin 7) :
    (Grid4.boxSumFast g).get a0 a1 a2 a3 =
      ∑ b0 : Fin 2, ∑ b1 : Fin 2, ∑ b2 : Fin 2, ∑ b3 : Fin 2,
        g.get (a0 + (if b0 = 0 then 0 else 1)) (a1 + (if b1 = 0 then 0 else 1))
              (a2 + (if b2 = 0 then 0 else 1)) (a3 + (if b3 = 0 then 0 else 1)) := by
  have h10 : ((1 : Fin 2) = 0) = False := by decide
  simp only [Grid4.boxSumFast, Grid4.get, Vec7.get_winAdd, vec7Add3_get, vec7Add2_get, vec7Add1_get,
    Vec7.get_map, Vec7.get_winSum, Fin.sum_univ_two, Fin.isValue, h10, ↓reduceIte, add_zero]

-- Verify ALL 2,401 `2^4`-box cliques on `q₄` (excluding `0` which contributes `1` alone):
private def q4OffZeroGrid : Grid4 Nat :=
  Grid4.ofFn fun a0 a1 a2 a3 =>
    if a0 == 0 && a1 == 0 && a2 == 0 && a3 == 0 then 0 else q4HiInt (diffSig4Coords a0 a1 a2 a3)

private theorem q4_box_clq_ok :
    Grid4.all (fun s => decide (s ≤ 1000000)) (Grid4.boxSumFast q4OffZeroGrid) = true := by rfl

-- Canonical `30` non-neighbor `B₄`-orbit representatives `xRep 0 .. xRep 29`:
def xRep (i : Fin 30) : Fin 4 → Fin 7 :=
  match i.val with
  | 0 => ![0, 0, 0, 2]
  | 1 => ![0, 0, 0, 3]
  | 2 => ![0, 0, 1, 2]
  | 3 => ![0, 0, 1, 3]
  | 4 => ![0, 0, 2, 2]
  | 5 => ![0, 0, 2, 3]
  | 6 => ![0, 0, 3, 3]
  | 7 => ![0, 1, 1, 2]
  | 8 => ![0, 1, 1, 3]
  | 9 => ![0, 1, 2, 2]
  | 10 => ![0, 1, 2, 3]
  | 11 => ![0, 1, 3, 3]
  | 12 => ![0, 2, 2, 2]
  | 13 => ![0, 2, 2, 3]
  | 14 => ![0, 2, 3, 3]
  | 15 => ![0, 3, 3, 3]
  | 16 => ![1, 1, 1, 2]
  | 17 => ![1, 1, 1, 3]
  | 18 => ![1, 1, 2, 2]
  | 19 => ![1, 1, 2, 3]
  | 20 => ![1, 1, 3, 3]
  | 21 => ![1, 2, 2, 2]
  | 22 => ![1, 2, 2, 3]
  | 23 => ![1, 2, 3, 3]
  | 24 => ![1, 3, 3, 3]
  | 25 => ![2, 2, 2, 2]
  | 26 => ![2, 2, 2, 3]
  | 27 => ![2, 2, 3, 3]
  | 28 => ![2, 3, 3, 3]
  | 29 => ![3, 3, 3, 3]
  | _ => ![0, 0, 0, 2]

def q4RepLoInt (i : Fin 30) : Nat :=
  match i.val with
  | 0 => 85000
  | 1 => 70000
  | 2 => 86065
  | 3 => 15000
  | 4 => 18606
  | 5 => 34000
  | 6 => 85000
  | 7 => 85000
  | 8 => 47835
  | 9 => 28085
  | 10 => 64530
  | 11 => 49792
  | 12 => 67000
  | 13 => 42599
  | 14 => 84583
  | 15 => 22380
  | 16 => 85000
  | 17 => 44000
  | 18 => 30000
  | 19 => 66000
  | 20 => 15000
  | 21 => 57333
  | 22 => 23776
  | 23 => 55634
  | 24 => 49208
  | 25 => 56000
  | 26 => 85000
  | 27 => 56000
  | 28 => 34945
  | 29 => 62000
  | _ => 0

def repFreeSumTarget (i : Fin 30) : Nat :=
  match i.val with
  | 0 => 9542894
  | 1 => 7906809
  | 2 => 10215384
  | 3 => 1749839
  | 4 => 2193958
  | 5 => 4004368
  | 6 => 10042589
  | 7 => 10065493
  | 8 => 5635156
  | 9 => 3300068
  | 10 => 7456234
  | 11 => 5815603
  | 12 => 7903716
  | 13 => 4959116
  | 14 => 9949513
  | 15 => 2603147
  | 16 => 9880869
  | 17 => 5148237
  | 18 => 3522461
  | 19 => 7727317
  | 20 => 1762712
  | 21 => 6733603
  | 22 => 2805392
  | 23 => 6551591
  | 24 => 5734465
  | 25 => 6585880
  | 26 => 9809790
  | 27 => 6612739
  | 28 => 4124468
  | 29 => 7155128
  | _ => 0

def repPivTargets (i : Fin 30) : List (Fin 30 × Nat) :=
  match i.val with
  | 0 => [(10, 96)]
  | 1 => [(11, 96)]
  | 2 => [(14, 16), (20, 16)]
  | 3 => [(12, 16), (20, 16), (23, 16)]
  | 4 => [(18, 32)]
  | 5 => [(12, 16), (14, 16), (19, 16)]
  | 6 => [(8, 32)]
  | 7 => [(1, 8), (24, 16)]
  | 8 => [(0, 8), (8, 8), (28, 16)]
  | 9 => [(2, 8), (3, 8), (15, 16)]
  | 10 => [(6, 4), (9, 4), (11, 4), (26, 4), (29, 12)]
  | 11 => [(7, 8), (17, 8), (21, 16), (28, 8)]
  | 12 => [(2, 24), (16, 24)]
  | 13 => [(4, 16), (25, 8), (27, 8)]
  | 14 => [(0, 8), (27, 16)]
  | 15 => [(3, 24), (16, 24)]
  | 16 => [(26, 24)]
  | 17 => [(18, 12), (25, 24)]
  | 18 => [(7, 8), (23, 16), (24, 8)]
  | 19 => [(10, 4), (20, 4), (21, 4), (22, 12)]
  | 20 => [(18, 8), (19, 16)]
  | 21 => [(17, 24)]
  | 22 => [(5, 8), (14, 4), (15, 4), (16, 4)]
  | 23 => [(10, 4), (11, 4), (12, 4), (13, 12)]
  | 24 => [(8, 12), (9, 24)]
  | 25 => [(7, 48)]
  | 26 => [(6, 24)]
  | 27 => [(2, 8), (3, 8), (4, 8), (5, 8)]
  | 28 => [(1, 24)]
  | 29 => [(0, 48)]
  | _ => []

def repPivTargetCount (i : Fin 30) (p : Fin 30) : Nat :=
  match (repPivTargets i).find? (fun kv => kv.1 == p) with
  | some kv => kv.2
  | none => 0

def xRepSig (i : Fin 30) : Nat :=
  match i.val with
  | 0 => 28
  | 1 => 128
  | 2 => 32
  | 3 => 132
  | 4 => 52
  | 5 => 152
  | 6 => 252
  | 7 => 36
  | 8 => 136
  | 9 => 56
  | 10 => 156
  | 11 => 256
  | 12 => 76
  | 13 => 176
  | 14 => 276
  | 15 => 376
  | 16 => 40
  | 17 => 140
  | 18 => 60
  | 19 => 160
  | 20 => 260
  | 21 => 80
  | 22 => 180
  | 23 => 280
  | 24 => 380
  | 25 => 100
  | 26 => 200
  | 27 => 300
  | 28 => 400
  | 29 => 500
  | _ => 0

private theorem xRepSig_eq : ∀ i : Fin 30, diffSig4 (fun _ => 0) (xRep i) = xRepSig i := by decide

private theorem q4RepLo_ok :
    ∀ i : Fin 30, (q4RepLoInt i : ℚ) / 1000000 ≤ qcLo (q4QC (diffSig4 (fun _ => 0) (xRep i))) := by
  intro i
  rw [xRepSig_eq i]
  fin_cases i <;> norm_num [q4RepLoInt, xRepSig, q4QC, qcLo, c7LoQ, c7HiQ]

private theorem th4m2QC_eq : th4m2QC = (2791, -15680, 14112) := by
  simp only [th4m2QC, th4QC, th2QC, th1QC, qcMul, qcSub]
  ext <;> norm_num

private def repMargLHS (i : Fin 30) : QC :=
  (repPivTargets i).foldl (fun acc kv => qcAdd acc (qcScale (kv.2 : ℚ) (p3PivotQC kv.1)))
    ((repFreeSumTarget i : ℚ) / 1000000, 0, 0)

private def repMargRHS (i : Fin 30) : QC :=
  qcMul (2791, -15680, 14112) (q4QC (xRepSig i))

private lemma rep_marg_one (i : Fin 30) :
    (repMargLHS i = repMargRHS i) →
    ((repPivTargets i).foldl (fun acc kv => qcAdd acc (qcScale (kv.2 : ℚ) (p3PivotQC kv.1)))
      ((repFreeSumTarget i : ℚ) / 1000000, 0, 0)) =
    qcMul th4m2QC (q4QC (diffSig4 (fun _ => 0) (xRep i))) := by
  intro h; rw [xRepSig_eq i, th4m2QC_eq]; exact h

private theorem rep_marg_qc_0_9 : ∀ k : Fin 10, repMargLHS ⟨k.val, by omega⟩ = repMargRHS ⟨k.val, by omega⟩ := by
  intro k; fin_cases k <;>
    simp only [repMargLHS, repMargRHS, repPivTargets, repFreeSumTarget, List.foldl_cons, List.foldl_nil,
      p3PivotQC, xRepSig, q4QC, qcAdd, qcScale, qcMul] <;>
    ext <;> norm_num

private theorem rep_marg_qc_10_19 : ∀ k : Fin 10, repMargLHS ⟨k.val + 10, by omega⟩ = repMargRHS ⟨k.val + 10, by omega⟩ := by
  intro k; fin_cases k <;>
    simp only [repMargLHS, repMargRHS, repPivTargets, repFreeSumTarget, List.foldl_cons, List.foldl_nil,
      p3PivotQC, xRepSig, q4QC, qcAdd, qcScale, qcMul] <;>
    ext <;> norm_num

private theorem rep_marg_qc_20_29 : ∀ k : Fin 10, repMargLHS ⟨k.val + 20, by omega⟩ = repMargRHS ⟨k.val + 20, by omega⟩ := by
  intro k; fin_cases k <;>
    simp only [repMargLHS, repMargRHS, repPivTargets, repFreeSumTarget, List.foldl_cons, List.foldl_nil,
      p3PivotQC, xRepSig, q4QC, qcAdd, qcScale, qcMul] <;>
    ext <;> norm_num

private theorem rep_marg_qc_ok :
    ∀ i : Fin 30,
      ((repPivTargets i).foldl (fun acc kv => qcAdd acc (qcScale (kv.2 : ℚ) (p3PivotQC kv.1)))
        ((repFreeSumTarget i : ℚ) / 1000000, 0, 0)) =
      qcMul th4m2QC (q4QC (diffSig4 (fun _ => 0) (xRep i))) := by
  intro i
  apply rep_marg_one
  by_cases h1 : i.val < 10
  · exact rep_marg_qc_0_9 ⟨i.val, h1⟩
  · by_cases h2 : i.val < 20
    · simpa [Fin.ext_iff, show i.val - 10 + 10 = i.val by omega] using rep_marg_qc_10_19 ⟨i.val - 10, by omega⟩
    · simpa [Fin.ext_iff, show i.val - 20 + 20 = i.val by omega] using rep_marg_qc_20_29 ⟨i.val - 20, by omega⟩

-- Fast zero-Decidable pure-Bool engine for p3EntryNat (400x faster kernel WHNF!):
private lemma cond_ble_eq {α : Type*} (a b : Nat) (x y : α) :
    cond (Nat.ble a b) x y = if a ≤ b then x else y := by
  cases h : Nat.ble a b
  · have h' : ¬(a ≤ b) := fun hle => by rw [Nat.ble_eq.mpr hle] at h; cases h
    simp [h']
  · have h' : a ≤ b := Nat.ble_eq.mp h
    simp [h']

private def pack4 (a b c d : Nat) : Nat := a + 49 * (b + 49 * (c + 49 * d))

private def ins4 (a b c d : Nat) : Nat :=
  cond (Nat.ble d b)
    (cond (Nat.ble d a) (pack4 d a b c) (pack4 a d b c))
    (cond (Nat.ble d c) (pack4 a b d c) (pack4 a b c d))

private def sort4Flat (c0 c1 c2 c3 : Nat) : Nat :=
  cond (Nat.ble c0 c1)
    (cond (Nat.ble c2 c1)
      (cond (Nat.ble c2 c0) (ins4 c2 c0 c1 c3) (ins4 c0 c2 c1 c3))
      (ins4 c0 c1 c2 c3))
    (cond (Nat.ble c2 c0)
      (cond (Nat.ble c2 c1) (ins4 c2 c1 c0 c3) (ins4 c1 c2 c0 c3))
      (ins4 c1 c0 c2 c3))

private lemma sort4Flat_eq_sort4Pack (a b c d : Nat) : sort4Flat a b c d = sort4Pack a b c d := by
  simp only [sort4Flat, ins4, pack4, sort4Pack, cond_ble_eq]
  split_ifs <;> omega

private def pair1dTbl : Nat → Nat → Nat
  | 0, 0 => 0 | 0, 1 => 1 | 0, 2 => 2 | 0, 3 => 3 | 0, 4 => 3 | 0, 5 => 2 | 0, 6 => 1
  | 1, 0 => 7 | 1, 1 => 8 | 1, 2 => 9 | 1, 3 => 10 | 1, 4 => 11 | 1, 5 => 12 | 1, 6 => 13
  | 2, 0 => 14 | 2, 1 => 15 | 2, 2 => 16 | 2, 3 => 17 | 2, 4 => 18 | 2, 5 => 19 | 2, 6 => 20
  | 3, 0 => 21 | 3, 1 => 22 | 3, 2 => 23 | 3, 3 => 24 | 3, 4 => 25 | 3, 5 => 26 | 3, 6 => 27
  | 4, 0 => 21 | 4, 1 => 27 | 4, 2 => 26 | 4, 3 => 25 | 4, 4 => 24 | 4, 5 => 23 | 4, 6 => 22
  | 5, 0 => 14 | 5, 1 => 20 | 5, 2 => 19 | 5, 3 => 18 | 5, 4 => 17 | 5, 5 => 16 | 5, 6 => 15
  | 6, 0 => 7 | 6, 1 => 13 | 6, 2 => 12 | 6, 3 => 11 | 6, 4 => 10 | 6, 5 => 9 | 6, 6 => 8
  | _, _ => 0

private def sub7 : Nat → Nat → Nat
  | 0, b => match b with | 0 => 0 | 1 => 6 | 2 => 5 | 3 => 4 | 4 => 3 | 5 => 2 | _ => 1
  | 1, b => match b with | 0 => 1 | 1 => 0 | 2 => 6 | 3 => 5 | 4 => 4 | 5 => 3 | _ => 2
  | 2, b => match b with | 0 => 2 | 1 => 1 | 2 => 0 | 3 => 6 | 4 => 5 | 5 => 4 | _ => 3
  | 3, b => match b with | 0 => 3 | 1 => 2 | 2 => 1 | 3 => 0 | 4 => 6 | 5 => 5 | _ => 4
  | 4, b => match b with | 0 => 4 | 1 => 3 | 2 => 2 | 3 => 1 | 4 => 0 | 5 => 6 | _ => 5
  | 5, b => match b with | 0 => 5 | 1 => 4 | 2 => 3 | 3 => 2 | 4 => 1 | 5 => 0 | _ => 6
  | _, b => match b with | 0 => 6 | 1 => 5 | 2 => 4 | 3 => 3 | 4 => 2 | 5 => 1 | _ => 0

private def isFar7 : Nat → Nat → Bool
  | 0, b => match b with | 2 | 3 | 4 | 5 => true | _ => false
  | 1, b => match b with | 3 | 4 | 5 | 6 => true | _ => false
  | 2, b => match b with | 0 | 4 | 5 | 6 => true | _ => false
  | 3, b => match b with | 0 | 1 | 5 | 6 => true | _ => false
  | 4, b => match b with | 0 | 1 | 2 | 6 => true | _ => false
  | 5, b => match b with | 0 | 1 | 2 | 3 => true | _ => false
  | _, b => match b with | 1 | 2 | 3 | 4 => true | _ => false

private lemma pair1dTbl_eq (a b : Fin 7) : pair1dTbl a.val b.val = pair1dNat a.val b.val := by
  revert a b; decide

private lemma pair1dTbl_sub7_0l (a c : Fin 7) :
    pair1dTbl (sub7 0 a.val) (sub7 c.val a.val) = pair1dNat (0 + 7 - a.val) (c.val + 7 - a.val) := by
  revert a c; decide

private lemma pair1dTbl_sub7_0r (a b : Fin 7) :
    pair1dTbl (sub7 b.val a.val) (sub7 0 a.val) = pair1dNat (b.val + 7 - a.val) (0 + 7 - a.val) := by
  revert a b; decide

private lemma isFar7_eq (a b : Fin 7) : isFar7 a.val b.val = decide (c7Dist1 a b ≥ 2) := by
  revert a b; decide

private lemma isFar7_zero_eq (b : Fin 7) : isFar7 0 b.val = decide (c7Dist1 0 b ≥ 2) := by
  revert b; decide

private def minB (a b : Nat) : Nat := cond (Nat.ble a b) a b

private lemma minB_eq_min (a b : Nat) : minB a b = min a b := by
  rw [minB, cond_ble_eq]; split_ifs <;> omega

private def dirF (x0 x1 x2 x3 y0 y1 y2 y3 : Nat) : Nat :=
  sort4Flat (pair1dTbl x0 y0) (pair1dTbl x1 y1) (pair1dTbl x2 y2) (pair1dTbl x3 y3)

private def dirSF (u0 u1 u2 u3 v0 v1 v2 v3 w0 w1 w2 w3 : Nat) : Nat :=
  sort4Flat (pair1dTbl (sub7 v0 u0) (sub7 w0 u0)) (pair1dTbl (sub7 v1 u1) (sub7 w1 u1))
            (pair1dTbl (sub7 v2 u2) (sub7 w2 u2)) (pair1dTbl (sub7 v3 u3) (sub7 w3 u3))

private def tripleCodeFast (x0 x1 x2 x3 y0 y1 y2 y3 : Nat) : Nat :=
  minB (minB (minB (dirF x0 x1 x2 x3 y0 y1 y2 y3) (dirF y0 y1 y2 y3 x0 x1 x2 x3))
             (minB (dirSF x0 x1 x2 x3 0 0 0 0 y0 y1 y2 y3) (dirSF x0 x1 x2 x3 y0 y1 y2 y3 0 0 0 0)))
       (minB (dirSF y0 y1 y2 y3 0 0 0 0 x0 x1 x2 x3) (dirSF y0 y1 y2 y3 x0 x1 x2 x3 0 0 0 0))

private def p3EntryFast (x0 x1 x2 x3 y0 y1 y2 y3 : Nat) : Nat × Nat :=
  cond ((isFar7 0 x0 || isFar7 0 x1 || isFar7 0 x2 || isFar7 0 x3) &&
        (isFar7 0 y0 || isFar7 0 y1 || isFar7 0 y2 || isFar7 0 y3) &&
        (isFar7 x0 y0 || isFar7 x1 y1 || isFar7 x2 y2 || isFar7 x3 y3))
    (p3Lookup (tripleCodeFast x0 x1 x2 x3 y0 y1 y2 y3))
    (0, 0)

private lemma pair1dNat_add7 (a b : Nat) : pair1dNat (a + 7) (b + 7) = pair1dNat a b := by
  simp only [pair1dNat, Nat.add_mod_right]

private lemma p3EntryFast_eq (x y : Fin 4 → Fin 7) :
    p3EntryNat (fun _ => 0) x y =
      p3EntryFast (x 0).val (x 1).val (x 2).val (x 3).val (y 0).val (y 1).val (y 2).val (y 3).val := by
  have hcond : ∀ (b : Bool) (a c : Nat × Nat), (if b = true then a else c) = cond b a c := fun b a c => by
    cases b <;> rfl
  simp only [p3EntryNat, p3EntryFast, hcond, isFar7_zero_eq, isFar7_eq, Fin.val_zero,
    tripleCode, tripleCodeFast, minB_eq_min, dirCode, dirF, dirSF,
    sort4Flat_eq_sort4Pack, pair1dTbl_eq, pair1dTbl_sub7_0l, pair1dTbl_sub7_0r, Nat.sub_zero, pair1dNat_add7]

private def xRepCoords (i : Fin 30) : Nat × Nat × Nat × Nat :=
  match i.val with
  | 0 => (0, 0, 0, 2)
  | 1 => (0, 0, 0, 3)
  | 2 => (0, 0, 1, 2)
  | 3 => (0, 0, 1, 3)
  | 4 => (0, 0, 2, 2)
  | 5 => (0, 0, 2, 3)
  | 6 => (0, 0, 3, 3)
  | 7 => (0, 1, 1, 2)
  | 8 => (0, 1, 1, 3)
  | 9 => (0, 1, 2, 2)
  | 10 => (0, 1, 2, 3)
  | 11 => (0, 1, 3, 3)
  | 12 => (0, 2, 2, 2)
  | 13 => (0, 2, 2, 3)
  | 14 => (0, 2, 3, 3)
  | 15 => (0, 3, 3, 3)
  | 16 => (1, 1, 1, 2)
  | 17 => (1, 1, 1, 3)
  | 18 => (1, 1, 2, 2)
  | 19 => (1, 1, 2, 3)
  | 20 => (1, 1, 3, 3)
  | 21 => (1, 2, 2, 2)
  | 22 => (1, 2, 2, 3)
  | 23 => (1, 2, 3, 3)
  | 24 => (1, 3, 3, 3)
  | 25 => (2, 2, 2, 2)
  | 26 => (2, 2, 2, 3)
  | 27 => (2, 2, 3, 3)
  | 28 => (2, 3, 3, 3)
  | 29 => (3, 3, 3, 3)
  | _ => (0, 0, 0, 2)

private theorem xRepCoords_eq :
    ∀ i : Fin 30, xRepCoords i = ((xRep i 0).val, (xRep i 1).val, (xRep i 2).val, (xRep i 3).val) := by decide

private structure SliceAcc where
  ok : Bool
  freeSum : Nat
  c0 : Nat
  c1 : Nat
  c2 : Nat
  c3 : Nat
  c4 : Nat
  deriving DecidableEq

private def SliceAcc.add (a b : SliceAcc) : SliceAcc :=
  ⟨a.ok && b.ok, a.freeSum + b.freeSum, a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2, a.c3 + b.c3, a.c4 + b.c4⟩

private def SliceAcc.sum7 (f : Nat → SliceAcc) : SliceAcc :=
  ((f 0).add (f 1)).add (((f 2).add (f 3)).add (((f 4).add (f 5)).add (f 6)))

private structure RepPiv5 where
  p0 : Fin 30
  p1 : Fin 30
  p2 : Fin 30
  p3 : Fin 30
  p4 : Fin 30
  t0 : Nat
  t1 : Nat
  t2 : Nat
  t3 : Nat
  t4 : Nat
  h0 : Nat
  h1 : Nat
  h2 : Nat
  h3 : Nat
  h4 : Nat
  n0 : Nat
  n1 : Nat
  n2 : Nat
  n3 : Nat
  n4 : Nat

private def repPiv5 (i : Fin 30) : RepPiv5 :=
  match i.val with
  | 0 => ⟨10, 0, 0, 0, 0, 11, 0, 0, 0, 0, 6095, 0, 0, 0, 0, 96, 0, 0, 0, 0⟩
  | 1 => ⟨11, 0, 0, 0, 0, 12, 0, 0, 0, 0, 4520, 0, 0, 0, 0, 96, 0, 0, 0, 0⟩
  | 2 => ⟨14, 20, 0, 0, 0, 15, 21, 0, 0, 0, 1348, 1125, 0, 0, 0, 16, 16, 0, 0, 0⟩
  | 3 => ⟨12, 20, 23, 0, 0, 13, 21, 24, 0, 0, 405, 1125, 814, 0, 0, 16, 16, 16, 0, 0⟩
  | 4 => ⟨18, 0, 0, 0, 0, 19, 0, 0, 0, 0, 725, 0, 0, 0, 0, 32, 0, 0, 0, 0⟩
  | 5 => ⟨12, 14, 19, 0, 0, 13, 15, 20, 0, 0, 405, 1348, 1178, 0, 0, 16, 16, 16, 0, 0⟩
  | 6 => ⟨8, 0, 0, 0, 0, 9, 0, 0, 0, 0, 2668, 0, 0, 0, 0, 32, 0, 0, 0, 0⟩
  | 7 => ⟨1, 24, 0, 0, 0, 2, 25, 0, 0, 0, 1645, 3084, 0, 0, 0, 8, 16, 0, 0, 0⟩
  | 8 => ⟨0, 8, 28, 0, 0, 1, 9, 29, 0, 0, 4840, 2668, 281, 0, 0, 8, 8, 16, 0, 0⟩
  | 9 => ⟨2, 3, 15, 0, 0, 3, 4, 16, 0, 0, 1978, 1315, 1258, 0, 0, 8, 8, 16, 0, 0⟩
  | 10 => ⟨6, 9, 11, 26, 29, 7, 10, 12, 27, 30, 13257, 4040, 4520, 10295, 8696, 4, 4, 4, 4, 12⟩
  | 11 => ⟨7, 17, 21, 28, 0, 8, 18, 22, 29, 0, 1806, 4078, 4254, 281, 0, 8, 8, 16, 8, 0⟩
  | 12 => ⟨2, 16, 0, 0, 0, 3, 17, 0, 0, 0, 1978, 1337, 0, 0, 0, 24, 24, 0, 0, 0⟩
  | 13 => ⟨4, 25, 27, 0, 0, 5, 26, 28, 0, 0, 2696, 3578, 5639, 0, 0, 16, 8, 8, 0, 0⟩
  | 14 => ⟨0, 27, 0, 0, 0, 1, 28, 0, 0, 0, 4840, 5639, 0, 0, 0, 8, 16, 0, 0, 0⟩
  | 15 => ⟨3, 16, 0, 0, 0, 4, 17, 0, 0, 0, 1315, 1337, 0, 0, 0, 24, 24, 0, 0, 0⟩
  | 16 => ⟨26, 0, 0, 0, 0, 27, 0, 0, 0, 0, 10295, 0, 0, 0, 0, 24, 0, 0, 0, 0⟩
  | 17 => ⟨18, 25, 0, 0, 0, 19, 26, 0, 0, 0, 725, 3578, 0, 0, 0, 12, 24, 0, 0, 0⟩
  | 18 => ⟨7, 23, 24, 0, 0, 8, 24, 25, 0, 0, 1806, 814, 3084, 0, 0, 8, 16, 8, 0, 0⟩
  | 19 => ⟨10, 20, 21, 22, 0, 11, 21, 22, 23, 0, 6095, 1125, 4254, 7572, 0, 4, 4, 4, 12, 0⟩
  | 20 => ⟨18, 19, 0, 0, 0, 19, 20, 0, 0, 0, 725, 1178, 0, 0, 0, 8, 16, 0, 0, 0⟩
  | 21 => ⟨17, 0, 0, 0, 0, 18, 0, 0, 0, 0, 4078, 0, 0, 0, 0, 24, 0, 0, 0, 0⟩
  | 22 => ⟨5, 14, 15, 16, 0, 6, 15, 16, 17, 0, 1494, 1348, 1258, 1337, 0, 8, 4, 4, 4, 0⟩
  | 23 => ⟨10, 11, 12, 13, 0, 11, 12, 13, 14, 0, 6095, 4520, 405, 2784, 0, 4, 4, 4, 12, 0⟩
  | 24 => ⟨8, 9, 0, 0, 0, 9, 10, 0, 0, 0, 2668, 4040, 0, 0, 0, 12, 24, 0, 0, 0⟩
  | 25 => ⟨7, 0, 0, 0, 0, 8, 0, 0, 0, 0, 1806, 0, 0, 0, 0, 48, 0, 0, 0, 0⟩
  | 26 => ⟨6, 0, 0, 0, 0, 7, 0, 0, 0, 0, 13257, 0, 0, 0, 0, 24, 0, 0, 0, 0⟩
  | 27 => ⟨2, 3, 4, 5, 0, 3, 4, 5, 6, 0, 1978, 1315, 2696, 1494, 0, 8, 8, 8, 8, 0⟩
  | 28 => ⟨1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 1645, 0, 0, 0, 0, 24, 0, 0, 0, 0⟩
  | 29 => ⟨0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 4840, 0, 0, 0, 0, 48, 0, 0, 0, 0⟩
  | _ => ⟨0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0⟩



-- Pattern-match Prod forces p3EntryFast ONCE per point!
private def pointAcc (ps : RepPiv5) (tv : Nat × Nat) : SliceAcc :=
  match tv with
  | (0, v) => ⟨true, v, 0, 0, 0, 0, 0⟩
  | (t, v) =>
    cond (Nat.beq t ps.t0 && Nat.beq v ps.h0) ⟨true, 0, 1, 0, 0, 0, 0⟩
    (cond (Nat.beq t ps.t1 && Nat.beq v ps.h1) ⟨true, 0, 0, 1, 0, 0, 0⟩
    (cond (Nat.beq t ps.t2 && Nat.beq v ps.h2) ⟨true, 0, 0, 0, 1, 0, 0⟩
    (cond (Nat.beq t ps.t3 && Nat.beq v ps.h3) ⟨true, 0, 0, 0, 0, 1, 0⟩
    (cond (Nat.beq t ps.t4 && Nat.beq v ps.h4) ⟨true, 0, 0, 0, 0, 0, 1⟩
      ⟨false, 0, 0, 0, 0, 0, 0⟩))))

private def repFullAcc (i : Fin 30) : SliceAcc :=
  let (x0, x1, x2, x3) := xRepCoords i
  let ps := repPiv5 i
  SliceAcc.sum7 fun y0 => SliceAcc.sum7 fun y1 => SliceAcc.sum7 fun y2 => SliceAcc.sum7 fun y3 =>
    pointAcc ps (p3EntryFast x0 x1 x2 x3 y0 y1 y2 y3)

private def repFullAccTarget (i : Fin 30) : SliceAcc :=
  let ps := repPiv5 i
  ⟨true, repFreeSumTarget i, ps.n0, ps.n1, ps.n2, ps.n3, ps.n4⟩

private def Vec7.ofNat {α : Type*} (f : Nat → α) : Vec7 α :=
  ⟨f 0, f 1, f 2, f 3, f 4, f 5, f 6⟩

private lemma Vec7.get_ofNat {α : Type*} (f : Nat → α) (k : Fin 7) :
    (Vec7.ofNat f).get k = f k.val := by fin_cases k <;> rfl

private def repValGrid (i : Fin 30) : Grid4 Nat :=
  let (x0, x1, x2, x3) := xRepCoords i
  Vec7.ofNat fun y0 => Vec7.ofNat fun y1 => Vec7.ofNat fun y2 => Vec7.ofNat fun y3 =>
    (p3EntryFast x0 x1 x2 x3 y0 y1 y2 y3).2

private def repFullBoxOk (i : Fin 30) : Bool :=
  let bound := q4RepLoInt i
  Grid4.all (fun s => Nat.ble s bound) (Grid4.boxSumFast (repValGrid i))

private theorem repPiv5_spec_ok :
    ∀ i : Fin 30,
      let ps := repPiv5 i
      (ps.t0 == 0 || (ps.t0 == ps.p0.val + 1 && ps.h0 == p3PivotHiInt ps.p0)) &&
      (ps.t1 == 0 || (ps.t1 == ps.p1.val + 1 && ps.h1 == p3PivotHiInt ps.p1)) &&
      (ps.t2 == 0 || (ps.t2 == ps.p2.val + 1 && ps.h2 == p3PivotHiInt ps.p2)) &&
      (ps.t3 == 0 || (ps.t3 == ps.p3.val + 1 && ps.h3 == p3PivotHiInt ps.p3)) &&
      (ps.t4 == 0 || (ps.t4 == ps.p4.val + 1 && ps.h4 == p3PivotHiInt ps.p4)) = true := by decide

-- ALL 30 canonical non-neighbor B₄-orbits (72,030 3-pt 2⁴-cliques + 30 exact ℚ(cos(π/7)) marginals!):
private theorem repFullAcc_0 : repFullAcc 0 = repFullAccTarget 0 := by rfl
private theorem repFullAcc_1 : repFullAcc 1 = repFullAccTarget 1 := by rfl
private theorem repFullAcc_2 : repFullAcc 2 = repFullAccTarget 2 := by rfl
private theorem repFullAcc_3 : repFullAcc 3 = repFullAccTarget 3 := by rfl
private theorem repFullAcc_4 : repFullAcc 4 = repFullAccTarget 4 := by rfl
private theorem repFullAcc_5 : repFullAcc 5 = repFullAccTarget 5 := by rfl
private theorem repFullAcc_6 : repFullAcc 6 = repFullAccTarget 6 := by rfl
private theorem repFullAcc_7 : repFullAcc 7 = repFullAccTarget 7 := by rfl
private theorem repFullAcc_8 : repFullAcc 8 = repFullAccTarget 8 := by rfl
private theorem repFullAcc_9 : repFullAcc 9 = repFullAccTarget 9 := by rfl
private theorem repFullAcc_10 : repFullAcc 10 = repFullAccTarget 10 := by rfl
private theorem repFullAcc_11 : repFullAcc 11 = repFullAccTarget 11 := by rfl
private theorem repFullAcc_12 : repFullAcc 12 = repFullAccTarget 12 := by rfl
private theorem repFullAcc_13 : repFullAcc 13 = repFullAccTarget 13 := by rfl
private theorem repFullAcc_14 : repFullAcc 14 = repFullAccTarget 14 := by rfl
private theorem repFullAcc_15 : repFullAcc 15 = repFullAccTarget 15 := by rfl
private theorem repFullAcc_16 : repFullAcc 16 = repFullAccTarget 16 := by rfl
private theorem repFullAcc_17 : repFullAcc 17 = repFullAccTarget 17 := by rfl
private theorem repFullAcc_18 : repFullAcc 18 = repFullAccTarget 18 := by rfl
private theorem repFullAcc_19 : repFullAcc 19 = repFullAccTarget 19 := by rfl
private theorem repFullAcc_20 : repFullAcc 20 = repFullAccTarget 20 := by rfl
private theorem repFullAcc_21 : repFullAcc 21 = repFullAccTarget 21 := by rfl
private theorem repFullAcc_22 : repFullAcc 22 = repFullAccTarget 22 := by rfl
private theorem repFullAcc_23 : repFullAcc 23 = repFullAccTarget 23 := by rfl
private theorem repFullAcc_24 : repFullAcc 24 = repFullAccTarget 24 := by rfl
private theorem repFullAcc_25 : repFullAcc 25 = repFullAccTarget 25 := by rfl
private theorem repFullAcc_26 : repFullAcc 26 = repFullAccTarget 26 := by rfl
private theorem repFullAcc_27 : repFullAcc 27 = repFullAccTarget 27 := by rfl
private theorem repFullAcc_28 : repFullAcc 28 = repFullAccTarget 28 := by rfl
private theorem repFullAcc_29 : repFullAcc 29 = repFullAccTarget 29 := by rfl
private theorem repFullBox_0 : repFullBoxOk 0 = true := by rfl
private theorem repFullBox_1 : repFullBoxOk 1 = true := by rfl
private theorem repFullBox_2 : repFullBoxOk 2 = true := by rfl
private theorem repFullBox_3 : repFullBoxOk 3 = true := by rfl
private theorem repFullBox_4 : repFullBoxOk 4 = true := by rfl
private theorem repFullBox_5 : repFullBoxOk 5 = true := by rfl
private theorem repFullBox_6 : repFullBoxOk 6 = true := by rfl
private theorem repFullBox_7 : repFullBoxOk 7 = true := by rfl
private theorem repFullBox_8 : repFullBoxOk 8 = true := by rfl
private theorem repFullBox_9 : repFullBoxOk 9 = true := by rfl
private theorem repFullBox_10 : repFullBoxOk 10 = true := by rfl
private theorem repFullBox_11 : repFullBoxOk 11 = true := by rfl
private theorem repFullBox_12 : repFullBoxOk 12 = true := by rfl
private theorem repFullBox_13 : repFullBoxOk 13 = true := by rfl
private theorem repFullBox_14 : repFullBoxOk 14 = true := by rfl
private theorem repFullBox_15 : repFullBoxOk 15 = true := by rfl
private theorem repFullBox_16 : repFullBoxOk 16 = true := by rfl
private theorem repFullBox_17 : repFullBoxOk 17 = true := by rfl
private theorem repFullBox_18 : repFullBoxOk 18 = true := by rfl
private theorem repFullBox_19 : repFullBoxOk 19 = true := by rfl
private theorem repFullBox_20 : repFullBoxOk 20 = true := by rfl
private theorem repFullBox_21 : repFullBoxOk 21 = true := by rfl
private theorem repFullBox_22 : repFullBoxOk 22 = true := by rfl
private theorem repFullBox_23 : repFullBoxOk 23 = true := by rfl
private theorem repFullBox_24 : repFullBoxOk 24 = true := by rfl
private theorem repFullBox_25 : repFullBoxOk 25 = true := by rfl
private theorem repFullBox_26 : repFullBoxOk 26 = true := by rfl
private theorem repFullBox_27 : repFullBoxOk 27 = true := by rfl
private theorem repFullBox_28 : repFullBoxOk 28 = true := by rfl
private theorem repFullBox_29 : repFullBoxOk 29 = true := by rfl

private theorem repFullAcc_all : ∀ i : Fin 30, repFullAcc i = repFullAccTarget i := by
  intro i; fin_cases i
  · exact repFullAcc_0
  · exact repFullAcc_1
  · exact repFullAcc_2
  · exact repFullAcc_3
  · exact repFullAcc_4
  · exact repFullAcc_5
  · exact repFullAcc_6
  · exact repFullAcc_7
  · exact repFullAcc_8
  · exact repFullAcc_9
  · exact repFullAcc_10
  · exact repFullAcc_11
  · exact repFullAcc_12
  · exact repFullAcc_13
  · exact repFullAcc_14
  · exact repFullAcc_15
  · exact repFullAcc_16
  · exact repFullAcc_17
  · exact repFullAcc_18
  · exact repFullAcc_19
  · exact repFullAcc_20
  · exact repFullAcc_21
  · exact repFullAcc_22
  · exact repFullAcc_23
  · exact repFullAcc_24
  · exact repFullAcc_25
  · exact repFullAcc_26
  · exact repFullAcc_27
  · exact repFullAcc_28
  · exact repFullAcc_29

private theorem repFullBox_all : ∀ i : Fin 30, repFullBoxOk i = true := by
  intro i; fin_cases i
  · exact repFullBox_0
  · exact repFullBox_1
  · exact repFullBox_2
  · exact repFullBox_3
  · exact repFullBox_4
  · exact repFullBox_5
  · exact repFullBox_6
  · exact repFullBox_7
  · exact repFullBox_8
  · exact repFullBox_9
  · exact repFullBox_10
  · exact repFullBox_11
  · exact repFullBox_12
  · exact repFullBox_13
  · exact repFullBox_14
  · exact repFullBox_15
  · exact repFullBox_16
  · exact repFullBox_17
  · exact repFullBox_18
  · exact repFullBox_19
  · exact repFullBox_20
  · exact repFullBox_21
  · exact repFullBox_22
  · exact repFullBox_23
  · exact repFullBox_24
  · exact repFullBox_25
  · exact repFullBox_26
  · exact repFullBox_27
  · exact repFullBox_28
  · exact repFullBox_29


/-!
================================================================================
## Section 1.6: Full Pure-Kernel `c7_pow4_extendedSA3Cert` & `thm_SA3_CLQ_MET_collapse_all_4k`
================================================================================
-/

private lemma fin7_add_sub_cancel (a b : Fin 7) : a + b - b = a := by revert a b; decide
private lemma fin7_sub_add_cancel (a b : Fin 7) : a - b + b = a := by revert a b; decide
private lemma fin7_add_neg_cancel (a : Fin 7) : a + -a = 0 := by revert a; decide

-- 1.6.1: Exact `q₄` row sum `∑ y, q4Real x y = lovaszThetaC7 ^ 4`
private def fin4Fin7Equiv : (Fin 7 × Fin 7 × Fin 7 × Fin 7) ≃ (Fin 4 → Fin 7) where
  toFun p := ![p.1, p.2.1, p.2.2.1, p.2.2.2]
  invFun y := (y 0, y 1, y 2, y 3)
  left_inv _ := rfl
  right_inv y := by funext i; fin_cases i <;> rfl

private lemma sum_fin4_coords {α : Type*} [AddCommMonoid α] (f : (Fin 4 → Fin 7) → α) :
    (∑ y : Fin 4 → Fin 7, f y) =
      ∑ a0 : Fin 7, ∑ a1 : Fin 7, ∑ a2 : Fin 7, ∑ a3 : Fin 7, f ![a0, a1, a2, a3] := by
  rw [← Equiv.sum_comp fin4Fin7Equiv f]
  simp only [fin4Fin7Equiv, Equiv.coe_fn_mk, Fintype.sum_prod_type]

private lemma c7Dist1_lt_four (a b : Fin 7) : c7Dist1 a b < 4 := by revert a b; decide

private lemma sum_fin7_dist (g : Fin 4 → ℝ) :
    (∑ a : Fin 7, g ⟨c7Dist1 0 a, c7Dist1_lt_four 0 a⟩) = ∑ d : Fin 4, (mult4 d : ℝ) * g d := by
  have h7 : ∀ h : Fin 7 → ℝ, (∑ a : Fin 7, h a) = h 0 + h 1 + h 2 + h 3 + h 4 + h 5 + h 6 := by
    intro h; simp [Fin.sum_univ_succ]; ring
  have h4 : ∀ h : Fin 4 → ℝ, (∑ d : Fin 4, h d) = h 0 + h 1 + h 2 + h 3 := by
    intro h; simp [Fin.sum_univ_succ]; ring
  rw [h7, h4]
  have d0 : (⟨c7Dist1 0 0, c7Dist1_lt_four 0 0⟩ : Fin 4) = 0 := by decide
  have d1 : (⟨c7Dist1 0 1, c7Dist1_lt_four 0 1⟩ : Fin 4) = 1 := by decide
  have d2 : (⟨c7Dist1 0 2, c7Dist1_lt_four 0 2⟩ : Fin 4) = 2 := by decide
  have d3 : (⟨c7Dist1 0 3, c7Dist1_lt_four 0 3⟩ : Fin 4) = 3 := by decide
  have d4 : (⟨c7Dist1 0 4, c7Dist1_lt_four 0 4⟩ : Fin 4) = 3 := by decide
  have d5 : (⟨c7Dist1 0 5, c7Dist1_lt_four 0 5⟩ : Fin 4) = 2 := by decide
  have d6 : (⟨c7Dist1 0 6, c7Dist1_lt_four 0 6⟩ : Fin 4) = 1 := by decide
  rw [d0, d1, d2, d3, d4, d5, d6]
  simp only [mult4, Fin.val_zero, Fin.val_one, Fin.val_two]
  norm_num; ring

private lemma foldl_qcAdd_eval (l : List (Nat × Nat)) (init : QC) :
    evalQC (l.foldl (fun acc p => qcAdd acc (qcScale (p.2 : ℚ) (q4QC p.1))) init) =
      evalQC init + (l.map fun p => (p.2 : ℝ) * evalQC (q4QC p.1)).sum := by
  induction l generalizing init with
  | nil => simp
  | cons hd tl ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih, evalQC_add, evalQC_scale, Rat.cast_natCast]
    ring

private theorem allSig4Mults_codes_eq : allSig4Mults.map Prod.fst = allSig4Codes := by decide
private theorem allSig4Codes_nodup : allSig4Codes.Nodup := by decide

private lemma list_sum_indicator_eq_one (l : List (Nat × Nat)) (hn : (l.map Prod.fst).Nodup)
    (s : Nat) (hs : s ∈ l.map Prod.fst) :
    (l.map fun p => if s == p.1 then (1 : ℝ) else 0).sum = 1 := by
  induction l with
  | nil => simp at hs
  | cons hd tl ih =>
    simp only [List.map_cons, List.nodup_cons, List.mem_cons] at hn hs
    simp only [List.map_cons, List.sum_cons]
    by_cases heq : s = hd.1
    · have hrest : (tl.map fun p => if s == p.1 then (1 : ℝ) else 0).sum = 0 := by
        apply List.sum_eq_zero
        intro x hx
        rcases List.mem_map.mp hx with ⟨p, hp, rfl⟩
        have hne : (s == p.1) = false := beq_false_of_ne fun h => hn.1 (heq ▸ h ▸ List.mem_map_of_mem hp)
        simp [hne]
      have hhd : (s == hd.1) = true := beq_iff_eq.mpr heq
      rw [hhd, hrest]; simp
    · have hs' : s ∈ tl.map Prod.fst := hs.resolve_left heq
      have hhd : (s == hd.1) = false := beq_false_of_ne heq
      rw [hhd, ih hn.2 hs']; simp

private lemma list_sum_finset_comm {α : Type*} {ι : Type*} [Fintype ι] (l : List α) (f : α → ι → ℝ) :
    (∑ i : ι, (l.map fun a => f a i).sum) = (l.map fun a => ∑ i : ι, f a i).sum := by
  induction l with
  | nil => simp
  | cons hd tl ih => simp [Finset.sum_add_distrib, ih]

lemma q4Real_sum (x : Fin 4 → Fin 7) :
    (∑ y : Fin 4 → Fin 7, q4Real x y) = lovaszThetaC7 ^ 4 := by
  have hshift : (∑ y : Fin 4 → Fin 7, q4Real x y) = ∑ y : Fin 4 → Fin 7, q4Real (fun _ => 0) y := by
    let e : (Fin 4 → Fin 7) ≃ (Fin 4 → Fin 7) :=
      ⟨fun y i => y i + x i, fun y i => y i - x i,
       fun y => funext fun i => fin7_add_sub_cancel (y i) (x i),
       fun y => funext fun i => fin7_sub_add_cancel (y i) (x i)⟩
    rw [← Equiv.sum_comp e (fun y => q4Real x y)]
    refine Finset.sum_congr rfl fun y _ => ?_
    have h := q4Real_translate (fun _ => 0) y x
    have hz : (fun i : Fin 4 => (0 : Fin 7) + x i) = x := funext fun i => zero_add (x i)
    rw [hz] at h
    exact h
  rw [hshift, sum_fin4_coords]
  have hcoord : ∀ a0 a1 a2 a3 : Fin 7,
      q4Real (fun _ => 0) ![a0, a1, a2, a3] =
        evalQC (q4QC (sig4FromDists (⟨c7Dist1 0 a0, c7Dist1_lt_four 0 a0⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a1, c7Dist1_lt_four 0 a1⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a2, c7Dist1_lt_four 0 a2⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a3, c7Dist1_lt_four 0 a3⟩ : Fin 4).val)) := by
    intro a0 a1 a2 a3; rfl
  simp_rw [hcoord]
  have h4fold :
      (∑ a0 : Fin 7, ∑ a1 : Fin 7, ∑ a2 : Fin 7, ∑ a3 : Fin 7,
        evalQC (q4QC (sig4FromDists (⟨c7Dist1 0 a0, c7Dist1_lt_four 0 a0⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a1, c7Dist1_lt_four 0 a1⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a2, c7Dist1_lt_four 0 a2⟩ : Fin 4).val
                                     (⟨c7Dist1 0 a3, c7Dist1_lt_four 0 a3⟩ : Fin 4).val))) =
      ∑ d0 : Fin 4, ∑ d1 : Fin 4, ∑ d2 : Fin 4, ∑ d3 : Fin 4,
        ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
          evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val)) := by
    rw [sum_fin7_dist (fun d0 => ∑ a1 : Fin 7, ∑ a2 : Fin 7, ∑ a3 : Fin 7,
        evalQC (q4QC (sig4FromDists d0.val
          (⟨c7Dist1 0 a1, c7Dist1_lt_four 0 a1⟩ : Fin 4).val
          (⟨c7Dist1 0 a2, c7Dist1_lt_four 0 a2⟩ : Fin 4).val
          (⟨c7Dist1 0 a3, c7Dist1_lt_four 0 a3⟩ : Fin 4).val)))]
    refine Finset.sum_congr rfl fun d0 _ => ?_
    rw [sum_fin7_dist (fun d1 => ∑ a2 : Fin 7, ∑ a3 : Fin 7,
        evalQC (q4QC (sig4FromDists d0.val d1.val
          (⟨c7Dist1 0 a2, c7Dist1_lt_four 0 a2⟩ : Fin 4).val
          (⟨c7Dist1 0 a3, c7Dist1_lt_four 0 a3⟩ : Fin 4).val))), Finset.mul_sum]
    refine Finset.sum_congr rfl fun d1 _ => ?_
    rw [sum_fin7_dist (fun d2 => ∑ a3 : Fin 7,
        evalQC (q4QC (sig4FromDists d0.val d1.val d2.val
          (⟨c7Dist1 0 a3, c7Dist1_lt_four 0 a3⟩ : Fin 4).val))), Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun d2 _ => ?_
    rw [sum_fin7_dist (fun d3 => evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val))),
      Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun d3 _ => ?_
    simp only [Nat.cast_mul]; ring
  rw [h4fold]
  have hnodup : (allSig4Mults.map Prod.fst).Nodup := allSig4Mults_codes_eq ▸ allSig4Codes_nodup
  have hpart :
      (∑ d0 : Fin 4, ∑ d1 : Fin 4, ∑ d2 : Fin 4, ∑ d3 : Fin 4,
        ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
          evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val))) =
      (allSig4Mults.map fun p => (p.2 : ℝ) * evalQC (q4QC p.1)).sum := by
    have hstep1 : ∀ d0 d1 d2 d3 : Fin 4,
        ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
          evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val)) =
        (allSig4Mults.map fun p =>
          ((if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then
            mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 else 0 : Nat) : ℝ) * evalQC (q4QC p.1)).sum := by
      intro d0 d1 d2 d3
      have hmem : sig4FromDists d0.val d1.val d2.val d3.val ∈ allSig4Mults.map Prod.fst :=
        allSig4Mults_codes_eq ▸ sig4FromDists_mem_all d0 d1 d2 d3
      have h1 := list_sum_indicator_eq_one allSig4Mults hnodup _ hmem
      have hmul : ∀ (l : List (Nat × Nat)) (c : ℝ),
          c * (l.map fun p => if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then (1 : ℝ) else 0).sum =
          (l.map fun p => (if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then c else 0)).sum := by
        intro l c; induction l with
        | nil => simp
        | cons hd tl ih =>
          simp only [List.map_cons, List.sum_cons, mul_add, ih]
          by_cases h : (sig4FromDists d0.val d1.val d2.val d3.val == hd.1) = true <;> simp [h]
      calc ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
              evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val))
          = ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
              evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val)) * 1 := (mul_one _).symm
        _ = (allSig4Mults.map fun p =>
              if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then
                ((mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 : Nat) : ℝ) *
                  evalQC (q4QC (sig4FromDists d0.val d1.val d2.val d3.val))
              else 0).sum := by rw [← h1, hmul]
        _ = _ := by
            congr 1; apply List.map_congr_left; intro p _
            by_cases h : (sig4FromDists d0.val d1.val d2.val d3.val == p.1) = true
            · have heq : sig4FromDists d0.val d1.val d2.val d3.val = p.1 := beq_iff_eq.mp h
              simp [heq]
            · simp [h]
    simp_rw [hstep1, list_sum_finset_comm]
    congr 1
    apply List.map_congr_left
    intro p hp
    have hcnt : (∑ d0 : Fin 4, ∑ d1 : Fin 4, ∑ d2 : Fin 4, ∑ d3 : Fin 4,
        if sig4FromDists d0.val d1.val d2.val d3.val == p.1 then
          mult4 d0 * mult4 d1 * mult4 d2 * mult4 d3 else 0) = p.2 :=
      beq_iff_eq.mp (List.all_eq_true.mp sig4_counts_ok p hp)
    simp_rw [← Finset.sum_mul, ← Nat.cast_sum]
    rw [hcnt]
  rw [hpart]
  have hfold := foldl_qcAdd_eval allSig4Mults (0, 0, 0)
  rw [q4QC_sum_eq_th4, evalQC_th4] at hfold
  have hz : evalQC (0, 0, 0) = 0 := by simp [evalQC]
  rw [hz, zero_add] at hfold
  exact hfold.symm

-- 1.6.2: Universal `2^4`-Box Clique Covering & `q₄` Clique Bound
private lemma c7_adj_pair_third (u₀ u₁ v : Fin 7)
    (h01 : c7Dist1 u₀ u₁ = 1) (hne : u₁ ≠ u₀ + 1)
    (hv0 : c7Dist1 u₀ v ≤ 1) (hv1 : c7Dist1 u₁ v ≤ 1) :
    v = u₁ ∨ v = u₁ + 1 := by
  revert u₀ u₁ v h01 hne hv0 hv1; decide

private lemma c7_1d_clique_pair (S : Finset (Fin 7))
    (hS : ∀ u ∈ S, ∀ v ∈ S, u = v ∨ (cycleGraph 7).Adj u v) :
    ∃ a : Fin 7, ∀ u ∈ S, u = a ∨ u = a + 1 := by
  by_cases hne : S.Nonempty
  · rcases hne with ⟨u₀, hu₀⟩
    by_cases hall : ∀ u ∈ S, u = u₀ ∨ u = u₀ + 1
    · exact ⟨u₀, hall⟩
    · push Not at hall
      rcases hall with ⟨u₁, hu₁, hne0, hne1⟩
      have h01 : c7Dist1 u₀ u₁ = 1 := by
        have hle := (c7Dist1_le_one_iff u₀ u₁).mpr (hS u₀ hu₀ u₁ hu₁)
        have hnz : c7Dist1 u₀ u₁ ≠ 0 := fun hz => hne0 ((c7Dist1_eq_zero_iff u₀ u₁).mp hz).symm
        omega
      refine ⟨u₁, fun v hv => c7_adj_pair_third u₀ u₁ v h01 hne1
        ((c7Dist1_le_one_iff u₀ v).mpr (hS u₀ hu₀ v hv))
        ((c7Dist1_le_one_iff u₁ v).mpr (hS u₁ hu₁ v hv))⟩
  · exact ⟨0, fun u hu => absurd ⟨u, hu⟩ hne⟩

private def box4Map (a : Fin 4 → Fin 7) (b : Fin 2 × Fin 2 × Fin 2 × Fin 2) : Fin 4 → Fin 7 :=
  ![a 0 + (if b.1 = 0 then 0 else 1),
    a 1 + (if b.2.1 = 0 then 0 else 1),
    a 2 + (if b.2.2.1 = 0 then 0 else 1),
    a 3 + (if b.2.2.2 = 0 then 0 else 1)]

private lemma fin7_add_bit_inj (a : Fin 7) (b₁ b₂ : Fin 2)
    (h : a + (if b₁ = 0 then 0 else 1) = a + (if b₂ = 0 then 0 else 1)) : b₁ = b₂ := by
  have h' : (if b₁ = 0 then (0 : Fin 7) else 1) = (if b₂ = 0 then 0 else 1) := add_left_cancel h
  fin_cases b₁ <;> fin_cases b₂ <;> simp at h' ⊢

private lemma box4Map_injective (a : Fin 4 → Fin 7) : Function.Injective (box4Map a) := by
  rintro ⟨b0, b1, b2, b3⟩ ⟨c0, c1, c2, c3⟩ h
  have h0 := fin7_add_bit_inj (a 0) b0 c0 (by simpa [box4Map] using congrFun h 0)
  have h1 := fin7_add_bit_inj (a 1) b1 c1 (by simpa [box4Map] using congrFun h 1)
  have h2 := fin7_add_bit_inj (a 2) b2 c2 (by simpa [box4Map] using congrFun h 2)
  have h3 := fin7_add_bit_inj (a 3) b3 c3 (by simpa [box4Map] using congrFun h 3)
  subst h0; subst h1; subst h2; subst h3; rfl

private def box4 (a : Fin 4 → Fin 7) : Finset (Fin 4 → Fin 7) :=
  Finset.univ.image (box4Map a)

private lemma sum_box4 (a : Fin 4 → Fin 7) (f : (Fin 4 → Fin 7) → ℝ) :
    (∑ z ∈ box4 a, f z) =
      ∑ b0 : Fin 2, ∑ b1 : Fin 2, ∑ b2 : Fin 2, ∑ b3 : Fin 2,
        f (box4Map a (b0, b1, b2, b3)) := by
  rw [box4, Finset.sum_image (fun x _ y _ h => box4Map_injective a h)]
  simp only [Fintype.sum_prod_type]

private lemma c7_pow4_clique_subset_box (C : Finset (Fin 4 → Fin 7))
    (hC : (c7PowPi 4).IsClique (C : Set (Fin 4 → Fin 7))) :
    ∃ a : Fin 4 → Fin 7, C ⊆ box4 a := by
  have hcoord : ∀ i : Fin 4, ∃ ai : Fin 7, ∀ z ∈ C, z i = ai ∨ z i = ai + 1 := by
    intro i
    let Si : Finset (Fin 7) := C.image (fun z => z i)
    obtain ⟨ai, hai⟩ := c7_1d_clique_pair Si (by
      intro u hu v hv
      rcases Finset.mem_image.mp hu with ⟨x, hx, rfl⟩
      rcases Finset.mem_image.mp hv with ⟨y, hy, rfl⟩
      by_cases hxy : x = y
      · left; rw [hxy]
      · exact ((strongPowPi_adj _ _ _ _).mp (hC hx hy hxy)).2 i)
    exact ⟨ai, fun z hz => hai (z i) (Finset.mem_image_of_mem _ hz)⟩
  choose a ha using hcoord
  refine ⟨a, fun z hz => ?_⟩
  rw [box4, Finset.mem_image]
  let bit (i : Fin 4) : Fin 2 := if z i = a i then 0 else 1
  refine ⟨(bit 0, bit 1, bit 2, bit 3), Finset.mem_univ _, ?_⟩
  have hzi : ∀ i : Fin 4, a i + (if bit i = 0 then (0 : Fin 7) else 1) = z i := fun i => by
    rcases ha i z hz with h0 | h1
    · simp [bit, h0]
    · by_cases h0 : z i = a i
      · simp [bit, h0]
      · simp [bit, h1]
  funext i
  fin_cases i
  · exact hzi 0
  · exact hzi 1
  · exact hzi 2
  · exact hzi 3

private lemma q4Real_zero_box_le_one (a : Fin 4 → Fin 7) (C : Finset (Fin 4 → Fin 7))
    (hsub : C ⊆ box4 a) (h0 : (fun _ => (0 : Fin 7)) ∉ C) :
    (∑ z ∈ C, q4Real (fun _ => 0) z) ≤ 1 := by
  have hle_pt : ∀ z : Fin 4 → Fin 7, z ≠ (fun _ => 0) →
      q4Real (fun _ => 0) z ≤ (q4OffZeroGrid.get (z 0) (z 1) (z 2) (z 3) : ℝ) / 1000000 := by
    intro z hz
    have hnot0 : (z 0 == 0 && z 1 == 0 && z 2 == 0 && z 3 == 0) = false := by
      by_contra htrue
      simp only [Bool.not_eq_false, Bool.and_eq_true, beq_iff_eq] at htrue
      apply hz; funext i; fin_cases i <;> simp [htrue]
    have hget : q4OffZeroGrid.get (z 0) (z 1) (z 2) (z 3) =
        q4HiInt (diffSig4Coords (z 0) (z 1) (z 2) (z 3)) := by
      simp only [q4OffZeroGrid, Grid4.get_ofFn, hnot0, Bool.false_eq_true, ↓reduceIte]
    rw [hget]
    have hzeq : z = ![z 0, z 1, z 2, z 3] := by funext i; fin_cases i <;> rfl
    have hsig : diffSig4 (fun _ => 0) z = diffSig4Coords (z 0) (z 1) (z 2) (z 3) := by
      conv_lhs => rw [hzeq]
      rfl
    rw [q4Real, hsig]
    have hhiQ := q4QC_hi_bound_all _ (diffSig4_mem_all (z 0) (z 1) (z 2) (z 3))
    have hhiR : (qcHi (q4QC (diffSig4Coords (z 0) (z 1) (z 2) (z 3))) : ℝ) ≤
        ((q4HiInt (diffSig4Coords (z 0) (z 1) (z 2) (z 3)) : ℚ) / 1000000 : ℚ) := by
      exact_mod_cast hhiQ
    have hcast : (((q4HiInt (diffSig4Coords (z 0) (z 1) (z 2) (z 3)) : ℚ) / 1000000 : ℚ) : ℝ) =
        (q4HiInt (diffSig4Coords (z 0) (z 1) (z 2) (z 3)) : ℝ) / 1000000 := by push_cast; rfl
    linarith [evalQC_le_hi (q4QC (diffSig4Coords (z 0) (z 1) (z 2) (z 3)))]
  calc ∑ z ∈ C, q4Real (fun _ => 0) z
      ≤ ∑ z ∈ C, (q4OffZeroGrid.get (z 0) (z 1) (z 2) (z 3) : ℝ) / 1000000 :=
        Finset.sum_le_sum fun z hz => hle_pt z (fun heq => h0 (heq ▸ hz))
    _ ≤ ∑ z ∈ box4 a, (q4OffZeroGrid.get (z 0) (z 1) (z 2) (z 3) : ℝ) / 1000000 :=
        Finset.sum_le_sum_of_subset_of_nonneg hsub fun z _ _ => by positivity
    _ = ((Grid4.boxSumFast q4OffZeroGrid).get (a 0) (a 1) (a 2) (a 3) : ℝ) / 1000000 := by
        rw [sum_box4, Grid4.get_boxSumFast]
        simp only [box4Map, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
          Fin.isValue, Nat.cast_sum, Finset.sum_div]
    _ ≤ (1000000 : ℝ) / 1000000 := by
        have hok := of_decide_eq_true ((Grid4.all_true_iff.mp q4_box_clq_ok) (a 0) (a 1) (a 2) (a 3))
        have hokR : ((Grid4.boxSumFast q4OffZeroGrid).get (a 0) (a 1) (a 2) (a 3) : ℝ) ≤ 1000000 := by
          exact_mod_cast hok
        linarith
    _ = 1 := by norm_num

private def translateIso4 (t : Fin 4 → Fin 7) : (c7PowPi 4) ≃g (c7PowPi 4) where
  toFun x i := x i + t i
  invFun x i := x i - t i
  left_inv x := funext fun i => fin7_add_sub_cancel (x i) (t i)
  right_inv x := funext fun i => fin7_sub_add_cancel (x i) (t i)
  map_rel_iff' := by
    intro x y
    simp only [strongPowPi_adj]
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (by subst h; rfl), fun i => ?_⟩
      have hi := (c7Dist1_le_one_iff _ _).mpr (hall i)
      dsimp only [Equiv.coe_fn_mk] at hi
      rw [c7Dist1_add_right] at hi
      exact (c7Dist1_le_one_iff _ _).mp hi
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (funext fun i => add_right_cancel (congrFun h i)), fun i => ?_⟩
      have hi := (c7Dist1_le_one_iff _ _).mpr (hall i)
      rw [← c7Dist1_add_right (x i) (y i) (t i)] at hi
      exact (c7Dist1_le_one_iff _ _).mp hi

lemma q4Real_clique_le_one (x : Fin 4 → Fin 7) (C : Finset (Fin 4 → Fin 7))
    (hC : (c7PowPi 4).IsClique (C : Set (Fin 4 → Fin 7))) :
    (∑ z ∈ C, q4Real x z) ≤ 1 := by
  let e := translateIso4 (fun i => -x i)
  let C' : Finset (Fin 4 → Fin 7) := C.image e
  have hC' : (c7PowPi 4).IsClique (C' : Set (Fin 4 → Fin 7)) := by
    intro u hu v hv huv
    rcases Finset.mem_image.mp hu with ⟨p, hp, rfl⟩
    rcases Finset.mem_image.mp hv with ⟨q, hq, rfl⟩
    exact e.map_adj_iff.mpr (hC hp hq fun h => huv (by rw [h]))
  have hsum : (∑ z ∈ C, q4Real x z) = ∑ z' ∈ C', q4Real (fun _ => 0) z' := by
    rw [Finset.sum_image (fun a _ b _ h => e.injective h)]
    refine Finset.sum_congr rfl fun z _ => ?_
    have htr := q4Real_translate x z (fun i => -x i)
    have hx0 : (fun i : Fin 4 => x i + -x i) = (fun _ => 0) := funext fun i => fin7_add_neg_cancel (x i)
    rw [hx0] at htr; exact htr.symm
  rw [hsum]
  by_cases h0 : (fun _ => (0 : Fin 7)) ∈ C'
  · have hrest : ∑ z' ∈ C', q4Real (fun _ => 0) z' = q4Real (fun _ => 0) (fun _ => 0) := by
      refine Finset.sum_eq_single (fun _ => 0) (fun z' hz' hne => ?_) (fun h => absurd h0 h)
      exact q4Real_edge _ _ (hC' h0 hz' hne.symm)
    rw [hrest, q4Real_diag]
  · obtain ⟨a, ha⟩ := c7_pow4_clique_subset_box C' hC'
    exact q4Real_zero_box_le_one a C' ha h0

-- 1.6.3: B₄ Automorphism Group & Orbit Canonicalization to `xRep 0 .. xRep 29`
private def b4Equiv (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) :
    (Fin 4 → Fin 7) ≃ (Fin 4 → Fin 7) where
  toFun x k := if s (σ k) then -x (σ k) else x (σ k)
  invFun y k := if s k then -y (σ.symm k) else y (σ.symm k)
  left_inv x := by
    funext k; dsimp only; rw [Equiv.apply_symm_apply]; cases s k <;> simp
  right_inv y := by
    funext k; dsimp only; rw [Equiv.symm_apply_apply]; cases s (σ k) <;> simp

private def b4Iso (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) : (c7PowPi 4) ≃g (c7PowPi 4) where
  toEquiv := b4Equiv s σ
  map_rel_iff' := by
    intro x y
    simp only [strongPowPi_adj]
    have hdist : ∀ k : Fin 4, c7Dist1 (b4Equiv s σ x k) (b4Equiv s σ y k) = c7Dist1 (x (σ k)) (y (σ k)) := by
      intro k; dsimp only [b4Equiv, Equiv.coe_fn_mk]
      cases s (σ k)
      · rfl
      · exact c7Dist1_neg _ _
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (by subst h; rfl), fun j => ?_⟩
      have hj := (c7Dist1_le_one_iff _ _).mpr (hall (σ.symm j))
      rw [hdist, Equiv.apply_symm_apply] at hj
      exact (c7Dist1_le_one_iff _ _).mp hj
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne ((b4Equiv s σ).injective h), fun k => ?_⟩
      have hk := (c7Dist1_le_one_iff _ _).mpr (hall (σ k))
      rw [← hdist k] at hk
      exact (c7Dist1_le_one_iff _ _).mp hk

private lemma b4Iso_zero (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) :
    b4Iso s σ (fun _ => 0) = (fun _ => 0) := by
  funext k; dsimp only [b4Iso, b4Equiv, RelIso.coe_fn_mk, Equiv.coe_fn_mk]
  cases s (σ k) <;> simp

private lemma diffSig4_eq_sum (x y : Fin 4 → Fin 7) :
    diffSig4 x y =
      (∑ k : Fin 4, if c7Dist1 (x k) (y k) == 0 then 1 else 0) +
      5 * ((∑ k : Fin 4, if c7Dist1 (x k) (y k) == 1 then 1 else 0) +
      5 * ((∑ k : Fin 4, if c7Dist1 (x k) (y k) == 2 then 1 else 0) +
      5 * (∑ k : Fin 4, if c7Dist1 (x k) (y k) == 3 then 1 else 0))) := by
  simp only [diffSig4, Fin.sum_univ_four]

private lemma q4Real_b4Iso (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) (x y : Fin 4 → Fin 7) :
    q4Real (b4Iso s σ x) (b4Iso s σ y) = q4Real x y := by
  simp only [q4Real]
  congr 2
  rw [diffSig4_eq_sum, diffSig4_eq_sum]
  have hdist : ∀ k : Fin 4, c7Dist1 (b4Iso s σ x k) (b4Iso s σ y k) = c7Dist1 (x (σ k)) (y (σ k)) := by
    intro k; dsimp only [b4Iso, b4Equiv, RelIso.coe_fn_mk, Equiv.coe_fn_mk]
    cases s (σ k)
    · rfl
    · exact c7Dist1_neg _ _
  have hsum : ∀ r : Nat, (∑ k : Fin 4, if c7Dist1 (b4Iso s σ x k) (b4Iso s σ y k) == r then 1 else 0) =
      ∑ k : Fin 4, if c7Dist1 (x k) (y k) == r then 1 else 0 := by
    intro r; simp_rw [hdist]
    exact Equiv.sum_comp σ (fun k => if c7Dist1 (x k) (y k) == r then 1 else 0)
  rw [hsum 0, hsum 1, hsum 2, hsum 3]

private lemma p3ValOfEntry_nonneg (tv : Nat × Nat) : 0 ≤ p3ValOfEntry tv := by
  unfold p3ValOfEntry
  by_cases h2 : 1 ≤ tv.1 ∧ tv.1 ≤ 30
  · rw [dif_pos h2]
    have hpos := p3PivotQC_pos_all ⟨tv.1 - 1, by omega⟩
    have hposR : (0 : ℝ) < (qcLo (p3PivotQC ⟨tv.1 - 1, by omega⟩) : ℝ) := by exact_mod_cast hpos
    linarith [evalQC_ge_lo (p3PivotQC ⟨tv.1 - 1, by omega⟩)]
  · rw [dif_neg h2]; positivity

private lemma p3Real_congr {u' v' w' u v w : Fin 4 → Fin 7}
    (hiff : (u' ≠ v' ∧ u' ≠ w' ∧ v' ≠ w' ∧ ¬(c7PowPi 4).Adj u' v' ∧ ¬(c7PowPi 4).Adj u' w' ∧ ¬(c7PowPi 4).Adj v' w') ↔
            (u ≠ v ∧ u ≠ w ∧ v ≠ w ∧ ¬(c7PowPi 4).Adj u v ∧ ¬(c7PowPi 4).Adj u w ∧ ¬(c7PowPi 4).Adj v w))
    (htc : tripleCode u' v' w' = tripleCode u v w) :
    p3Real u' v' w' = p3Real u v w := by
  unfold p3Real
  by_cases h : u ≠ v ∧ u ≠ w ∧ v ≠ w ∧ ¬(c7PowPi 4).Adj u v ∧ ¬(c7PowPi 4).Adj u w ∧ ¬(c7PowPi 4).Adj v w
  · rw [if_pos (hiff.mpr h), if_pos h, htc]
  · rw [if_neg (fun h' => h (hiff.mp h')), if_neg h]

private lemma p3Real_translate (u v w t : Fin 4 → Fin 7) :
    p3Real (fun i => u i + t i) (fun i => v i + t i) (fun i => w i + t i) = p3Real u v w := by
  let e := translateIso4 t
  refine p3Real_congr ?_ (tripleCode_translate u v w t)
  change (e u ≠ e v ∧ e u ≠ e w ∧ e v ≠ e w ∧
      ¬(c7PowPi 4).Adj (e u) (e v) ∧ ¬(c7PowPi 4).Adj (e u) (e w) ∧ ¬(c7PowPi 4).Adj (e v) (e w)) ↔ _
  simp only [ne_eq, e.injective.eq_iff, e.map_adj_iff]

private lemma p3Real_b4Iso (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) (u v w : Fin 4 → Fin 7) :
    p3Real (b4Iso s σ u) (b4Iso s σ v) (b4Iso s σ w) = p3Real u v w := by
  let e := b4Iso s σ
  refine p3Real_congr ?_ ?_
  · change (e u ≠ e v ∧ e u ≠ e w ∧ e v ≠ e w ∧
      ¬(c7PowPi 4).Adj (e u) (e v) ∧ ¬(c7PowPi 4).Adj (e u) (e w) ∧ ¬(c7PowPi 4).Adj (e v) (e w)) ↔ _
    simp only [ne_eq, e.injective.eq_iff, e.map_adj_iff]
  · let act (x : Fin 4 → Fin 7) : Fin 4 → Fin 7 := fun i => if s i then -x i else x i
    have he : ∀ x, e x = (act x) ∘ σ := fun x => funext fun k => rfl
    rw [he u, he v, he w, tripleCode_perm σ (act u) (act v) (act w)]
    exact tripleCode_signFlip s u v w

private lemma p3Real_symm_12 (u v w : Fin 4 → Fin 7) : p3Real u v w = p3Real v u w :=
  p3Real_congr (by simp only [ne_comm, SimpleGraph.adj_comm]; tauto) (tripleCode_symm_12 u v w)

private lemma p3Real_symm_23 (u v w : Fin 4 → Fin 7) : p3Real u v w = p3Real u w v :=
  p3Real_congr (by simp only [ne_comm, SimpleGraph.adj_comm]; tauto) (tripleCode_symm_23 u v w)

private lemma p3Real_diag_12 (x z : Fin 4 → Fin 7) : p3Real x x z = 0 := by
  unfold p3Real; rw [if_neg (by tauto)]

private lemma p3Real_diag_13 (x y : Fin 4 → Fin 7) : p3Real x y x = 0 := by
  unfold p3Real; rw [if_neg (by tauto)]

private lemma p3Real_diag_23 (x y : Fin 4 → Fin 7) : p3Real x y y = 0 := by
  unfold p3Real; rw [if_neg (by tauto)]

private lemma p3Real_edge_12 (x y z : Fin 4 → Fin 7) (hadj : (c7PowPi 4).Adj x y) : p3Real x y z = 0 := by
  unfold p3Real; rw [if_neg (by tauto)]

private lemma p3Real_nonneg (u v w : Fin 4 → Fin 7) : 0 ≤ p3Real u v w := by
  unfold p3Real
  by_cases h1 : u ≠ v ∧ u ≠ w ∧ v ≠ w ∧ ¬(c7PowPi 4).Adj u v ∧ ¬(c7PowPi 4).Adj u w ∧ ¬(c7PowPi 4).Adj v w
  · rw [if_pos h1]; exact p3ValOfEntry_nonneg _
  · rw [if_neg h1]

private def swapIf4 (i j : Fin 4) (v : Fin 4 → Nat) : Equiv.Perm (Fin 4) :=
  if v i ≤ v j then 1 else Equiv.swap i j

private def sortPerm4 (v : Fin 4 → Nat) : Equiv.Perm (Fin 4) :=
  let p1 := swapIf4 0 1 v; let v1 := v ∘ p1
  let p2 := swapIf4 2 3 v1; let v2 := v1 ∘ p2
  let p3 := swapIf4 0 2 v2; let v3 := v2 ∘ p3
  let p4 := swapIf4 1 3 v3; let v4 := v3 ∘ p4
  let p5 := swapIf4 1 2 v4
  p1 * p2 * p3 * p4 * p5

private theorem sortPerm4_xRep :
    ∀ a0 a1 a2 a3 : Fin 4,
      (a0.val ≥ 2 ∨ a1.val ≥ 2 ∨ a2.val ≥ 2 ∨ a3.val ≥ 2) →
      ∃ i : Fin 30,
        (fun k => ![⟨a0.val, by omega⟩, ⟨a1.val, by omega⟩, ⟨a2.val, by omega⟩, ⟨a3.val, by omega⟩]
          (sortPerm4 ![a0.val, a1.val, a2.val, a3.val] k)) = xRep i := by decide

private lemma fin7_signFlip_le_three (a : Fin 7) :
    (if a.val ≥ 4 then -a else a).val = c7Dist1 0 a := by revert a; decide

private lemma exists_b4_to_xRep (x : Fin 4 → Fin 7) (hne : x ≠ (fun _ => 0))
    (hnadj : ¬(c7PowPi 4).Adj (fun _ => 0) x) :
    ∃ (s : Fin 4 → Bool) (σ : Equiv.Perm (Fin 4)) (i : Fin 30), b4Iso s σ x = xRep i := by
  let s : Fin 4 → Bool := fun k => decide ((x k).val ≥ 4)
  let x' : Fin 4 → Fin 7 := fun k => if s k then -x k else x k
  have hx' : ∀ k : Fin 4, (x' k).val = c7Dist1 0 (x k) := fun k => by
    simp only [x', s, decide_eq_true_eq]; exact fin7_signFlip_le_three (x k)
  have hlt4 : ∀ k : Fin 4, (x' k).val < 4 := fun k => by rw [hx' k]; exact c7Dist1_lt_four 0 (x k)
  have hfar : (x' 0).val ≥ 2 ∨ (x' 1).val ≥ 2 ∨ (x' 2).val ≥ 2 ∨ (x' 3).val ≥ 2 := by
    by_contra hall
    push Not at hall
    apply hnadj
    rw [strongPowPi_adj]
    refine ⟨hne.symm, fun k => ?_⟩
    have hle1 : c7Dist1 0 (x k) ≤ 1 := by
      rw [← hx' k]
      fin_cases k
      · exact Nat.le_of_lt_succ hall.1
      · exact Nat.le_of_lt_succ hall.2.1
      · exact Nat.le_of_lt_succ hall.2.2.1
      · exact Nat.le_of_lt_succ hall.2.2.2
    exact (c7Dist1_le_one_iff 0 (x k)).mp hle1
  let a0 : Fin 4 := ⟨(x' 0).val, hlt4 0⟩
  let a1 : Fin 4 := ⟨(x' 1).val, hlt4 1⟩
  let a2 : Fin 4 := ⟨(x' 2).val, hlt4 2⟩
  let a3 : Fin 4 := ⟨(x' 3).val, hlt4 3⟩
  obtain ⟨i, hi⟩ := sortPerm4_xRep a0 a1 a2 a3 hfar
  refine ⟨s, sortPerm4 ![a0.val, a1.val, a2.val, a3.val], i, ?_⟩
  rw [← hi]
  funext k
  dsimp only [b4Iso, b4Equiv, RelIso.coe_fn_mk, Equiv.coe_fn_mk]
  change x' (sortPerm4 ![a0.val, a1.val, a2.val, a3.val] k) = _
  generalize sortPerm4 ![a0.val, a1.val, a2.val, a3.val] k = j
  fin_cases j <;> ext <;> rfl

-- 1.6.4: Connecting `SliceAcc` & `repFullBox_all` to `p3Real` Marginal and 3-Point Clique Bounds
private lemma not_eq_and_not_adj_iff (u v : Fin 4 → Fin 7) :
    (u ≠ v ∧ ¬(c7PowPi 4).Adj u v) ↔
      (c7Dist1 (u 0) (v 0) ≥ 2 ∨ c7Dist1 (u 1) (v 1) ≥ 2 ∨
       c7Dist1 (u 2) (v 2) ≥ 2 ∨ c7Dist1 (u 3) (v 3) ≥ 2) := by
  constructor
  · rintro ⟨hne, hnadj⟩
    by_contra hall
    push Not at hall
    apply hnadj
    rw [strongPowPi_adj]
    refine ⟨hne, fun k => (c7Dist1_le_one_iff (u k) (v k)).mp (by
      fin_cases k
      · exact Nat.le_of_lt_succ hall.1
      · exact Nat.le_of_lt_succ hall.2.1
      · exact Nat.le_of_lt_succ hall.2.2.1
      · exact Nat.le_of_lt_succ hall.2.2.2)⟩
  · intro hfar
    have h1 : ∀ k : Fin 4, c7Dist1 (u k) (v k) ≥ 2 → u ≠ v ∧ ¬(c7PowPi 4).Adj u v := by
      intro k hk
      have hne_k : u k ≠ v k := fun h => by
        have := (c7Dist1_eq_zero_iff (u k) (v k)).mpr h; omega
      refine ⟨fun h => hne_k (congrFun h k), fun hadj => ?_⟩
      have hle := (c7Dist1_le_one_iff (u k) (v k)).mpr (((strongPowPi_adj _ _ _ _).mp hadj).2 k)
      omega
    rcases hfar with h | h | h | h
    · exact h1 0 h
    · exact h1 1 h
    · exact h1 2 h
    · exact h1 3 h

private lemma isFar4_bool_iff (u v : Fin 4 → Fin 7) :
    (decide (c7Dist1 (u 0) (v 0) ≥ 2) || decide (c7Dist1 (u 1) (v 1) ≥ 2) ||
     decide (c7Dist1 (u 2) (v 2) ≥ 2) || decide (c7Dist1 (u 3) (v 3) ≥ 2)) = true ↔
    (u ≠ v ∧ ¬(c7PowPi 4).Adj u v) := by
  rw [not_eq_and_not_adj_iff u v]
  simp only [Bool.or_eq_true, decide_eq_true_eq]
  tauto

private noncomputable def SliceAcc.eval (ps : RepPiv5) (a : SliceAcc) : ℝ :=
  (a.freeSum : ℝ) / 1000000 +
  (a.c0 : ℝ) * evalQC (p3PivotQC ps.p0) +
  (a.c1 : ℝ) * evalQC (p3PivotQC ps.p1) +
  (a.c2 : ℝ) * evalQC (p3PivotQC ps.p2) +
  (a.c3 : ℝ) * evalQC (p3PivotQC ps.p3) +
  (a.c4 : ℝ) * evalQC (p3PivotQC ps.p4)

private lemma SliceAcc.eval_add (ps : RepPiv5) (a b : SliceAcc) :
    (a.add b).eval ps = a.eval ps + b.eval ps := by
  simp only [SliceAcc.add, SliceAcc.eval, Nat.cast_add]; ring

private lemma SliceAcc.ok_add_iff (a b : SliceAcc) :
    (a.add b).ok = true ↔ a.ok = true ∧ b.ok = true := by
  simp [SliceAcc.add]

private lemma SliceAcc.sum7_ok_iff (f : Nat → SliceAcc) :
    (SliceAcc.sum7 f).ok = true ↔ ∀ k : Fin 7, (f k.val).ok = true := by
  simp only [SliceAcc.sum7, SliceAcc.ok_add_iff]
  constructor
  · intro h k; fin_cases k <;> tauto
  · intro h; exact ⟨⟨h 0, h 1⟩, ⟨⟨h 2, h 3⟩, ⟨⟨h 4, h 5⟩, h 6⟩⟩⟩

private lemma SliceAcc.sum7_eval (ps : RepPiv5) (f : Nat → SliceAcc) :
    (SliceAcc.sum7 f).eval ps = ∑ k : Fin 7, (f k.val).eval ps := by
  have h7 : ∀ h : Fin 7 → ℝ, (∑ k : Fin 7, h k) = h 0 + h 1 + h 2 + h 3 + h 4 + h 5 + h 6 := by
    intro h; simp [Fin.sum_univ_succ]; ring
  rw [h7]
  simp only [SliceAcc.sum7, SliceAcc.eval_add]
  have hv : (0 : Fin 7).val = 0 ∧ (1 : Fin 7).val = 1 ∧ (2 : Fin 7).val = 2 ∧
      (3 : Fin 7).val = 3 ∧ (4 : Fin 7).val = 4 ∧ (5 : Fin 7).val = 5 ∧ (6 : Fin 7).val = 6 := by decide
  rw [hv.1, hv.2.1, hv.2.2.1, hv.2.2.2.1, hv.2.2.2.2.1, hv.2.2.2.2.2.1, hv.2.2.2.2.2.2]
  ring

private lemma pointAcc_entry_spec (i : Fin 30) (tv : Nat × Nat)
    (hok : (pointAcc (repPiv5 i) tv).ok = true) :
    p3ValOfEntry tv = (pointAcc (repPiv5 i) tv).eval (repPiv5 i) ∧
    p3ValOfEntry tv ≤ (tv.2 : ℝ) / 1000000 := by
  have hspec := repPiv5_spec_ok i
  simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq, decide_eq_true_eq] at hspec
  obtain ⟨⟨⟨⟨hs0, hs1⟩, hs2⟩, hs3⟩, hs4⟩ := hspec
  rcases tv with ⟨t, v⟩
  cases t with
  | zero =>
    unfold p3ValOfEntry
    have hn : ¬(1 ≤ 0 ∧ 0 ≤ 30) := by omega
    rw [dif_neg hn]
    simp [pointAcc, SliceAcc.eval]
  | succ t' =>
    have hslot : ∀ (p : Fin 30) (tk hk : Nat),
        (tk = 0 ∨ tk = p.val + 1 ∧ hk = p3PivotHiInt p) →
        t' + 1 = tk → v = hk →
        p3ValOfEntry (t' + 1, v) = evalQC (p3PivotQC p) ∧
        evalQC (p3PivotQC p) ≤ (v : ℝ) / 1000000 := by
      intro p tk hk hs ht hv
      have htk : tk = p.val + 1 ∧ hk = p3PivotHiInt p := hs.resolve_left (by omega)
      have h130 : 1 ≤ t' + 1 ∧ t' + 1 ≤ 30 := by omega
      have hp_eq : (⟨t' + 1 - 1, by omega⟩ : Fin 30) = p := Fin.ext (by dsimp only; omega)
      refine ⟨by unfold p3ValOfEntry; rw [dif_pos h130, hp_eq], ?_⟩
      rw [hv, htk.2]
      have hhiQ := p3PivotQC_hi_all p
      have hhiR : (qcHi (p3PivotQC p) : ℝ) ≤ ((p3PivotHiInt p : ℚ) / 1000000 : ℚ) := by exact_mod_cast hhiQ
      have hcast : (((p3PivotHiInt p : ℚ) / 1000000 : ℚ) : ℝ) = (p3PivotHiInt p : ℝ) / 1000000 := by push_cast; rfl
      linarith [evalQC_le_hi (p3PivotQC p)]
    have hpa : pointAcc (repPiv5 i) (t' + 1, v) =
        cond (Nat.beq (t' + 1) (repPiv5 i).t0 && Nat.beq v (repPiv5 i).h0) ⟨true, 0, 1, 0, 0, 0, 0⟩
        (cond (Nat.beq (t' + 1) (repPiv5 i).t1 && Nat.beq v (repPiv5 i).h1) ⟨true, 0, 0, 1, 0, 0, 0⟩
        (cond (Nat.beq (t' + 1) (repPiv5 i).t2 && Nat.beq v (repPiv5 i).h2) ⟨true, 0, 0, 0, 1, 0, 0⟩
        (cond (Nat.beq (t' + 1) (repPiv5 i).t3 && Nat.beq v (repPiv5 i).h3) ⟨true, 0, 0, 0, 0, 1, 0⟩
        (cond (Nat.beq (t' + 1) (repPiv5 i).t4 && Nat.beq v (repPiv5 i).h4) ⟨true, 0, 0, 0, 0, 0, 1⟩
          ⟨false, 0, 0, 0, 0, 0, 0⟩)))) := rfl
    rw [hpa] at hok ⊢
    cases h0 : (Nat.beq (t' + 1) (repPiv5 i).t0 && Nat.beq v (repPiv5 i).h0)
    · cases h1 : (Nat.beq (t' + 1) (repPiv5 i).t1 && Nat.beq v (repPiv5 i).h1)
      · cases h2 : (Nat.beq (t' + 1) (repPiv5 i).t2 && Nat.beq v (repPiv5 i).h2)
        · cases h3 : (Nat.beq (t' + 1) (repPiv5 i).t3 && Nat.beq v (repPiv5 i).h3)
          · cases h4 : (Nat.beq (t' + 1) (repPiv5 i).t4 && Nat.beq v (repPiv5 i).h4)
            · simp [h0, h1, h2, h3, h4] at hok
            · have h4' := (Bool.and_eq_true _ _).mp h4
              obtain ⟨heq, hle⟩ := hslot (repPiv5 i).p4 _ _ hs4 (Nat.beq_eq.mp h4'.1) (Nat.beq_eq.mp h4'.2)
              simp only [Bool.cond_false, Bool.cond_true, SliceAcc.eval,
                Nat.cast_zero, Nat.cast_one, zero_div, zero_mul, one_mul, zero_add, add_zero]
              exact ⟨heq, heq.symm ▸ hle⟩
          · have h3' := (Bool.and_eq_true _ _).mp h3
            obtain ⟨heq, hle⟩ := hslot (repPiv5 i).p3 _ _ hs3 (Nat.beq_eq.mp h3'.1) (Nat.beq_eq.mp h3'.2)
            simp only [Bool.cond_false, Bool.cond_true, SliceAcc.eval,
              Nat.cast_zero, Nat.cast_one, zero_div, zero_mul, one_mul, zero_add, add_zero]
            exact ⟨heq, heq.symm ▸ hle⟩
        · have h2' := (Bool.and_eq_true _ _).mp h2
          obtain ⟨heq, hle⟩ := hslot (repPiv5 i).p2 _ _ hs2 (Nat.beq_eq.mp h2'.1) (Nat.beq_eq.mp h2'.2)
          simp only [Bool.cond_false, Bool.cond_true, SliceAcc.eval,
            Nat.cast_zero, Nat.cast_one, zero_div, zero_mul, one_mul, zero_add, add_zero]
          exact ⟨heq, heq.symm ▸ hle⟩
      · have h1' := (Bool.and_eq_true _ _).mp h1
        obtain ⟨heq, hle⟩ := hslot (repPiv5 i).p1 _ _ hs1 (Nat.beq_eq.mp h1'.1) (Nat.beq_eq.mp h1'.2)
        simp only [Bool.cond_false, Bool.cond_true, SliceAcc.eval,
          Nat.cast_zero, Nat.cast_one, zero_div, zero_mul, one_mul, zero_add, add_zero]
        exact ⟨heq, heq.symm ▸ hle⟩
    · have h0' := (Bool.and_eq_true _ _).mp h0
      obtain ⟨heq, hle⟩ := hslot (repPiv5 i).p0 _ _ hs0 (Nat.beq_eq.mp h0'.1) (Nat.beq_eq.mp h0'.2)
      simp only [Bool.cond_true, SliceAcc.eval,
        Nat.cast_zero, Nat.cast_one, zero_div, zero_mul, one_mul, zero_add, add_zero]
      exact ⟨heq, heq.symm ▸ hle⟩

private lemma pointAcc_spec (i : Fin 30) (y : Fin 4 → Fin 7)
    (hok : (pointAcc (repPiv5 i) (p3EntryNat (fun _ => 0) (xRep i) y)).ok = true) :
    p3Real (fun _ => 0) (xRep i) y =
      (pointAcc (repPiv5 i) (p3EntryNat (fun _ => 0) (xRep i) y)).eval (repPiv5 i) ∧
    p3Real (fun _ => 0) (xRep i) y ≤ ((p3EntryNat (fun _ => 0) (xRep i) y).2 : ℝ) / 1000000 := by
  let u : Fin 4 → Fin 7 := fun _ => 0
  let x : Fin 4 → Fin 7 := xRep i
  have hcond_iff :
      ((decide (c7Dist1 (u 0) (x 0) ≥ 2) || decide (c7Dist1 (u 1) (x 1) ≥ 2) ||
        decide (c7Dist1 (u 2) (x 2) ≥ 2) || decide (c7Dist1 (u 3) (x 3) ≥ 2)) &&
       (decide (c7Dist1 (u 0) (y 0) ≥ 2) || decide (c7Dist1 (u 1) (y 1) ≥ 2) ||
        decide (c7Dist1 (u 2) (y 2) ≥ 2) || decide (c7Dist1 (u 3) (y 3) ≥ 2)) &&
       (decide (c7Dist1 (x 0) (y 0) ≥ 2) || decide (c7Dist1 (x 1) (y 1) ≥ 2) ||
        decide (c7Dist1 (x 2) (y 2) ≥ 2) || decide (c7Dist1 (x 3) (y 3) ≥ 2))) = true ↔
      (u ≠ x ∧ u ≠ y ∧ x ≠ y ∧ ¬(c7PowPi 4).Adj u x ∧ ¬(c7PowPi 4).Adj u y ∧ ¬(c7PowPi 4).Adj x y) := by
    rw [Bool.and_eq_true, Bool.and_eq_true, isFar4_bool_iff u x, isFar4_bool_iff u y, isFar4_bool_iff x y]
    tauto
  change p3Real u x y = (pointAcc (repPiv5 i) (p3EntryNat u x y)).eval (repPiv5 i) ∧
    p3Real u x y ≤ ((p3EntryNat u x y).2 : ℝ) / 1000000
  change (pointAcc (repPiv5 i) (p3EntryNat u x y)).ok = true at hok
  by_cases hact : u ≠ x ∧ u ≠ y ∧ x ≠ y ∧ ¬(c7PowPi 4).Adj u x ∧ ¬(c7PowPi 4).Adj u y ∧ ¬(c7PowPi 4).Adj x y
  · have hentry : p3EntryNat u x y = p3Lookup (tripleCode u x y) := by
      unfold p3EntryNat; rw [if_pos (hcond_iff.mpr hact)]
    rw [hentry] at hok ⊢
    unfold p3Real; rw [if_pos hact]
    exact pointAcc_entry_spec i (p3Lookup (tripleCode u x y)) hok
  · have hentry : p3EntryNat u x y = (0, 0) := by
      unfold p3EntryNat; rw [if_neg (fun ht => hact (hcond_iff.mp ht))]
    rw [hentry]
    unfold p3Real; rw [if_neg hact]
    simp [pointAcc, SliceAcc.eval]

private lemma repFullAcc_all_ok (i : Fin 30) (y : Fin 4 → Fin 7) :
    (pointAcc (repPiv5 i) (p3EntryNat (fun _ => 0) (xRep i) y)).ok = true := by
  have hacc := repFullAcc_all i
  have hok : (repFullAcc i).ok = true := by rw [hacc]; rfl
  dsimp only [repFullAcc] at hok
  rw [xRepCoords_eq i] at hok
  rw [SliceAcc.sum7_ok_iff] at hok
  have h0 := hok (y 0); rw [SliceAcc.sum7_ok_iff] at h0
  have h1 := h0 (y 1); rw [SliceAcc.sum7_ok_iff] at h1
  have h2 := h1 (y 2); rw [SliceAcc.sum7_ok_iff] at h2
  have h3 := h2 (y 3)
  rw [← p3EntryFast_eq (xRep i) y] at h3
  exact h3

private lemma repFullAccTarget_eval_eq (i : Fin 30) :
    (repFullAccTarget i).eval (repPiv5 i) =
      evalQC ((repPivTargets i).foldl (fun acc kv => qcAdd acc (qcScale (kv.2 : ℚ) (p3PivotQC kv.1)))
        ((repFreeSumTarget i : ℚ) / 1000000, 0, 0)) := by
  fin_cases i <;>
    simp only [repFullAccTarget, SliceAcc.eval, repPiv5, repPivTargets, List.foldl_cons, List.foldl_nil,
      evalQC_add, evalQC_scale, evalQC_rat, Rat.cast_div, Rat.cast_natCast, Rat.cast_ofNat,
      Nat.cast_zero, zero_mul, add_zero]

private lemma p3Real_marginal_xRep (i : Fin 30) :
    (∑ y : Fin 4 → Fin 7, p3Real (fun _ => 0) (xRep i) y) =
      (lovaszThetaC7 ^ 4 - 2) * q4Real (fun _ => 0) (xRep i) := by
  rw [sum_fin4_coords]
  have hpt : ∀ y0 y1 y2 y3 : Fin 7,
      p3Real (fun _ => 0) (xRep i) ![y0, y1, y2, y3] =
        (pointAcc (repPiv5 i)
          (p3EntryFast (xRep i 0).val (xRep i 1).val (xRep i 2).val (xRep i 3).val
            y0.val y1.val y2.val y3.val)).eval (repPiv5 i) := by
    intro y0 y1 y2 y3
    have hs := (pointAcc_spec i ![y0, y1, y2, y3] (repFullAcc_all_ok i ![y0, y1, y2, y3])).1
    rw [p3EntryFast_eq] at hs
    exact hs
  simp_rw [hpt]
  have htot : (∑ y0 : Fin 7, ∑ y1 : Fin 7, ∑ y2 : Fin 7, ∑ y3 : Fin 7,
      (pointAcc (repPiv5 i)
        (p3EntryFast (xRep i 0).val (xRep i 1).val (xRep i 2).val (xRep i 3).val
          y0.val y1.val y2.val y3.val)).eval (repPiv5 i)) =
      (repFullAcc i).eval (repPiv5 i) := by
    dsimp only [repFullAcc]
    rw [xRepCoords_eq i]
    simp_rw [SliceAcc.sum7_eval]
  rw [htot, repFullAcc_all i, repFullAccTarget_eval_eq i, rep_marg_qc_ok i, evalQC_mul, evalQC_th4m2]
  rfl

private lemma p3Real_box_le_q4_xRep (i : Fin 30) (a : Fin 4 → Fin 7) :
    (∑ z ∈ box4 a, p3Real (fun _ => 0) (xRep i) z) ≤ q4Real (fun _ => 0) (xRep i) := by
  have hpt : ∀ z : Fin 4 → Fin 7,
      p3Real (fun _ => 0) (xRep i) z ≤ ((repValGrid i).get (z 0) (z 1) (z 2) (z 3) : ℝ) / 1000000 := by
    intro z
    have hle := (pointAcc_spec i z (repFullAcc_all_ok i z)).2
    rw [p3EntryFast_eq] at hle
    have hget : (repValGrid i).get (z 0) (z 1) (z 2) (z 3) =
        (p3EntryFast (xRep i 0).val (xRep i 1).val (xRep i 2).val (xRep i 3).val
          (z 0).val (z 1).val (z 2).val (z 3).val).2 := by
      dsimp only [repValGrid, Grid4.get]
      rw [xRepCoords_eq i]
      simp only [Vec7.get_ofNat]
    rw [hget]; exact hle
  calc ∑ z ∈ box4 a, p3Real (fun _ => 0) (xRep i) z
      ≤ ∑ z ∈ box4 a, ((repValGrid i).get (z 0) (z 1) (z 2) (z 3) : ℝ) / 1000000 :=
        Finset.sum_le_sum fun z _ => hpt z
    _ = ((Grid4.boxSumFast (repValGrid i)).get (a 0) (a 1) (a 2) (a 3) : ℝ) / 1000000 := by
        rw [sum_box4, Grid4.get_boxSumFast]
        simp only [box4Map, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
          Fin.isValue, Nat.cast_sum, Finset.sum_div]
    _ ≤ (q4RepLoInt i : ℝ) / 1000000 := by
        have hble := (Grid4.all_true_iff.mp (repFullBox_all i)) (a 0) (a 1) (a 2) (a 3)
        have hleN : (Grid4.boxSumFast (repValGrid i)).get (a 0) (a 1) (a 2) (a 3) ≤ q4RepLoInt i :=
          Nat.ble_eq.mp hble
        have hleR : ((Grid4.boxSumFast (repValGrid i)).get (a 0) (a 1) (a 2) (a 3) : ℝ) ≤ (q4RepLoInt i : ℝ) := by
          exact_mod_cast hleN
        linarith
    _ ≤ (qcLo (q4QC (diffSig4 (fun _ => 0) (xRep i))) : ℝ) := by
        have hq := q4RepLo_ok i
        have hqR : (((q4RepLoInt i : ℚ) / 1000000 : ℚ) : ℝ) ≤
            (qcLo (q4QC (diffSig4 (fun _ => 0) (xRep i))) : ℝ) := by exact_mod_cast hq
        simpa using hqR
    _ ≤ q4Real (fun _ => 0) (xRep i) := evalQC_ge_lo _

-- 1.6.5: Full ExtendedSA3Cert on `C₇^4` & Pure-Kernel Collapse Theorems!
/-- Exact `ℚ(cos(π/7))` 3-point tensor `R₄(x, y, z)` on `C₇^4` extending `q₄`. -/
noncomputable def R4 (x y z : Fin 4 → Fin 7) : ℝ :=
  if x = y then q4Real x z
  else if x = z then q4Real x y
  else if y = z then q4Real x y
  else p3Real x y z

private lemma R4_symm_12 (x y z : Fin 4 → Fin 7) : R4 x y z = R4 y x z := by
  unfold R4
  by_cases hxy : x = y
  · subst hxy; rfl
  · have hyx : y ≠ x := Ne.symm hxy
    rw [if_neg hxy, if_neg hyx]
    by_cases hxz : x = z
    · subst hxz; rw [if_pos rfl, if_neg hyx, if_pos rfl, q4Real_symm]
    · by_cases hyz : y = z
      · subst hyz; rw [if_neg hxz, if_pos rfl, if_pos rfl, q4Real_symm]
      · rw [if_neg hxz, if_neg hyz, if_neg hyz, if_neg hxz, p3Real_symm_12]

private lemma R4_symm_23 (x y z : Fin 4 → Fin 7) : R4 x y z = R4 x z y := by
  unfold R4
  by_cases hxy : x = y
  · subst hxy
    by_cases hxz : x = z
    · subst hxz; rfl
    · rw [if_pos rfl, if_neg hxz, if_pos rfl]
  · by_cases hxz : x = z
    · subst hxz; rw [if_neg hxy, if_pos rfl, if_pos rfl]
    · rw [if_neg hxy, if_neg hxz, if_neg hxz, if_neg hxy]
      by_cases hyz : y = z
      · subst hyz; rfl
      · rw [if_neg hyz, if_neg (Ne.symm hyz), p3Real_symm_23]

private lemma R4_edge_12 (x y z : Fin 4 → Fin 7) (hadj : (c7PowPi 4).Adj x y) : R4 x y z = 0 := by
  have hne : x ≠ y := hadj.ne
  unfold R4
  rw [if_neg hne]
  by_cases hxz : x = z
  · rw [if_pos hxz]; exact q4Real_edge x y hadj
  · rw [if_neg hxz]
    by_cases hyz : y = z
    · rw [if_pos hyz]; exact q4Real_edge x y hadj
    · rw [if_neg hyz]; exact p3Real_edge_12 x y z hadj

/-- **Theorem (`c7_pow4_extendedSA3Cert`):** Zero-float pure-kernel `ℚ(cos(π/7))` certificate
showing `C₇^4` admits an `ExtendedSA3Cert` (`SA₃ + ALL 3-pt 2⁴-cliques + ALL 3-pt MET`) at
exact Lovász value `ϑ(C₇)^4`. -/
theorem c7_pow4_extendedSA3Cert :
    Nonempty (ExtendedSA3Cert (c7PowPi 4) (lovaszThetaC7 ^ 4)) := by
  refine ⟨{
    q := q4Real
    R := R4
    q_nonneg := q4Real_nonneg
    q_diag := q4Real_diag
    q_offdiag_le_half := q4Real_offdiag_le_half
    q_symm := q4Real_symm
    q_edge := q4Real_edge
    q_sum := q4Real_sum
    R_nonneg := fun x y z => by
      unfold R4
      by_cases h1 : x = y
      · rw [if_pos h1]; exact q4Real_nonneg _ _
      · rw [if_neg h1]
        by_cases h2 : x = z
        · rw [if_pos h2]; exact q4Real_nonneg _ _
        · rw [if_neg h2]
          by_cases h3 : y = z
          · rw [if_pos h3]; exact q4Real_nonneg _ _
          · rw [if_neg h3]; exact p3Real_nonneg _ _ _
    R_diag := fun x => by unfold R4; rw [if_pos rfl]; exact q4Real_diag x
    R_pair_xy := fun x y => by
      unfold R4
      by_cases h : x = y
      · subst h; rw [if_pos rfl]
      · rw [if_neg h, if_pos rfl]
    R_symm_12 := R4_symm_12
    R_symm_23 := R4_symm_23
    R_edge_12 := R4_edge_12
    R_marginal := fun x y => by
      by_cases hxy : x = y
      · subst hxy
        have hdiag : ∀ z, R4 x x z = q4Real x z := fun z => by unfold R4; rw [if_pos rfl]
        simp_rw [hdiag, q4Real_diag, mul_one]
        exact q4Real_sum x
      · by_cases hadj : (c7PowPi 4).Adj x y
        · rw [q4Real_edge x y hadj, mul_zero]
          exact Finset.sum_eq_zero fun z _ => R4_edge_12 x y z hadj
        · let et := translateIso4 (fun k => -x k)
          have hx0 : et x = (fun _ => 0) := funext fun k => fin7_add_neg_cancel (x k)
          have hne0 : et y ≠ (fun _ => 0) := fun h => hxy (et.injective (hx0.trans h.symm))
          have hnadj0 : ¬(c7PowPi 4).Adj (fun _ => 0) (et y) := fun h => hadj (et.map_adj_iff.mp (hx0.symm ▸ h))
          obtain ⟨s, σ, i, hi⟩ := exists_b4_to_xRep (et y) hne0 hnadj0
          let e : (c7PowPi 4) ≃g (c7PowPi 4) := et.trans (b4Iso s σ)
          have hex : e x = (fun _ => 0) := by simp only [e, RelIso.trans_apply, hx0, b4Iso_zero]
          have hey : e y = xRep i := by simp only [e, RelIso.trans_apply, hi]
          have hqeq : q4Real x y = q4Real (fun _ => 0) (xRep i) := by
            rw [← hex, ← hey]; simp only [e, RelIso.trans_apply, q4Real_b4Iso]
            exact (q4Real_translate x y (fun k => -x k)).symm
          have hR_e : ∀ z, R4 x y z = R4 (fun _ => 0) (xRep i) (e z) := by
            intro z
            have h0ne : (fun _ => (0 : Fin 7)) ≠ xRep i := fun h => hxy (e.injective (hex.trans (h.trans hey.symm)))
            unfold R4
            rw [if_neg hxy, if_neg h0ne]
            by_cases hxz : x = z
            · subst hxz; rw [if_pos rfl, hex, if_pos rfl, hqeq]
            · have h0z : (fun _ => (0 : Fin 7)) ≠ e z := fun h => hxz (e.injective (hex.trans h))
              rw [if_neg hxz, if_neg h0z]
              by_cases hyz : y = z
              · subst hyz; rw [if_pos rfl, hey, if_pos rfl, hqeq]
              · have hiz : xRep i ≠ e z := fun h => hyz (e.injective (hey.trans h))
                rw [if_neg hyz, if_neg hiz, ← hex, ← hey]
                simp only [e, RelIso.trans_apply, p3Real_b4Iso]
                exact (p3Real_translate x y z (fun k => -x k)).symm
          simp_rw [hR_e]
          have hcomp : (∑ z, R4 (fun _ => 0) (xRep i) (e z)) = ∑ z, R4 (fun _ => 0) (xRep i) z :=
            Equiv.sum_comp e.toEquiv (fun z => R4 (fun _ => 0) (xRep i) z)
          rw [hcomp, hqeq]
          have h0ne : (fun _ => (0 : Fin 7)) ≠ xRep i := fun h => hxy (e.injective (hex.trans (h.trans hey.symm)))
          have hsplit : ∀ z : Fin 4 → Fin 7,
              R4 (fun _ => 0) (xRep i) z =
                (if z = (fun _ => 0) then q4Real (fun _ => 0) (xRep i) else 0) +
                (if z = xRep i then q4Real (fun _ => 0) (xRep i) else 0) +
                p3Real (fun _ => 0) (xRep i) z := by
            intro z
            unfold R4; rw [if_neg h0ne]
            by_cases hz0 : z = (fun _ => 0)
            · subst hz0; rw [if_pos rfl, if_pos rfl, if_neg h0ne, p3Real_diag_13]; ring
            · rw [if_neg (Ne.symm hz0), if_neg hz0]
              by_cases hzx : z = xRep i
              · subst hzx; rw [if_pos rfl, if_pos rfl, p3Real_diag_23]; ring
              · rw [if_neg (Ne.symm hzx), if_neg hzx]; ring
          simp_rw [hsplit]
          rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
          simp only [Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
          rw [p3Real_marginal_xRep i]
          ring
    R_clique := fun x y C hC => by
      by_cases hxy : x = y
      · subst hxy
        have hdiag : ∀ z, R4 x x z = q4Real x z := fun z => by unfold R4; rw [if_pos rfl]
        simp_rw [hdiag, q4Real_diag]
        exact q4Real_clique_le_one x C hC
      · by_cases hadj : (c7PowPi 4).Adj x y
        · rw [q4Real_edge x y hadj]
          exact le_of_eq (Finset.sum_eq_zero fun z _ => R4_edge_12 x y z hadj)
        · by_cases hxC : x ∈ C
          · have hrest : ∑ z ∈ C, R4 x y z = R4 x y x := by
              refine Finset.sum_eq_single x (fun z hz hne => ?_) (fun h => absurd hxC h)
              have hadjxz : (c7PowPi 4).Adj x z := hC hxC hz hne.symm
              rw [R4_symm_23]; exact R4_edge_12 x z y hadjxz
            rw [hrest]; unfold R4; rw [if_neg hxy, if_pos rfl]
          · by_cases hyC : y ∈ C
            · have hrest : ∑ z ∈ C, R4 x y z = R4 x y y := by
                refine Finset.sum_eq_single y (fun z hz hne => ?_) (fun h => absurd hyC h)
                have hadjyz : (c7PowPi 4).Adj y z := hC hyC hz hne.symm
                rw [R4_symm_12, R4_symm_23]; exact R4_edge_12 y z x hadjyz
              rw [hrest]; unfold R4; rw [if_neg hxy, if_neg hxy, if_pos rfl]
            · let et := translateIso4 (fun k => -x k)
              have hx0 : et x = (fun _ => 0) := funext fun k => fin7_add_neg_cancel (x k)
              have hne0 : et y ≠ (fun _ => 0) := fun h => hxy (et.injective (hx0.trans h.symm))
              have hnadj0 : ¬(c7PowPi 4).Adj (fun _ => 0) (et y) := fun h => hadj (et.map_adj_iff.mp (hx0.symm ▸ h))
              obtain ⟨s, σ, i, hi⟩ := exists_b4_to_xRep (et y) hne0 hnadj0
              let e : (c7PowPi 4) ≃g (c7PowPi 4) := et.trans (b4Iso s σ)
              have hex : e x = (fun _ => 0) := by simp only [e, RelIso.trans_apply, hx0, b4Iso_zero]
              have hey : e y = xRep i := by simp only [e, RelIso.trans_apply, hi]
              let C' : Finset (Fin 4 → Fin 7) := C.image e
              have hC' : (c7PowPi 4).IsClique (C' : Set (Fin 4 → Fin 7)) := by
                intro u hu v hv huv
                rcases Finset.mem_image.mp hu with ⟨p, hp, rfl⟩
                rcases Finset.mem_image.mp hv with ⟨q, hq, rfl⟩
                exact e.map_adj_iff.mpr (hC hp hq fun h => huv (by rw [h]))
              obtain ⟨a, ha⟩ := c7_pow4_clique_subset_box C' hC'
              have hqeq : q4Real x y = q4Real (fun _ => 0) (xRep i) := by
                rw [← hex, ← hey]; simp only [e, RelIso.trans_apply, q4Real_b4Iso]
                exact (q4Real_translate x y (fun k => -x k)).symm
              calc ∑ z ∈ C, R4 x y z
                  = ∑ z ∈ C, p3Real (fun _ => 0) (xRep i) (e z) := by
                    refine Finset.sum_congr rfl fun z hz => ?_
                    have hxz : x ≠ z := fun h => hxC (h ▸ hz)
                    have hyz : y ≠ z := fun h => hyC (h ▸ hz)
                    unfold R4; rw [if_neg hxy, if_neg hxz, if_neg hyz, ← hex, ← hey]
                    simp only [e, RelIso.trans_apply, p3Real_b4Iso]
                    exact (p3Real_translate x y z (fun k => -x k)).symm
                _ = ∑ z' ∈ C', p3Real (fun _ => 0) (xRep i) z' :=
                    (Finset.sum_image fun u _ v _ h => e.injective h).symm
                _ ≤ ∑ z' ∈ box4 a, p3Real (fun _ => 0) (xRep i) z' :=
                    Finset.sum_le_sum_of_subset_of_nonneg ha fun _ _ _ => p3Real_nonneg _ _ _
                _ ≤ q4Real (fun _ => 0) (xRep i) := p3Real_box_le_q4_xRep i a
                _ = q4Real x y := hqeq.symm
  }⟩

/-- **Theorem (`thm_SA3_CLQ_MET_collapse_all_4k`):** Unconditional pure-kernel zero-float proof
that for EVERY `k ≥ 1`, `C₇^(4k)` admits a valid `ExtendedSA3Cert` (`SA₃ + ALL 3-pt 2^(4k)-cliques
+ ALL 3-pt MET`) attaining exact Lovász value `ϑ(C₇)^(4k)`. -/
theorem thm_SA3_CLQ_MET_collapse_all_4k (k : ℕ) (hk : 1 ≤ k) :
    Nonempty (ExtendedSA3Cert (c7PowPi (4 * k)) (lovaszThetaC7 ^ (4 * k))) := by
  induction k with
  | zero => omega
  | succ m ih =>
    by_cases hm : m = 0
    · subst hm; simpa using c7_pow4_extendedSA3Cert
    · obtain ⟨c1⟩ := ih (by omega)
      obtain ⟨c2⟩ := c7_pow4_extendedSA3Cert
      obtain ⟨cprod⟩ := thm_SA3_CLQ_MET_tensor_closure c1 c2
      have hpow : lovaszThetaC7 ^ (4 * m) * lovaszThetaC7 ^ 4 = lovaszThetaC7 ^ (4 * (m + 1)) := by
        rw [← pow_add]; ring_nf
      rw [hpow] at cprod
      have hdim : 4 * m + 4 = 4 * (m + 1) := by ring
      exact ⟨(cprod.transport (strongPowPiAddIso (cycleGraph 7) (4 * m) 4)).transport
        (hdim ▸ SimpleGraph.Iso.refl)⟩

/-- **Theorem (`thm_C23_frobenius_4567_all_d_ge_4`):** Frobenius coin generation from `{4, 5, 6, 7}`:
given `ExtendedSA3Cert` on `C₇^5, C₇^6, C₇^7` at `ϑ(C₇)^d` (paired with pure-kernel `c7_pow4_extendedSA3Cert`),
EVERY integer power `d ≥ 4` admits an `ExtendedSA3Cert` at exact Lovász value `ϑ(C₇)^d`. -/
theorem thm_C23_frobenius_4567_all_d_ge_4
    (h5 : Nonempty (ExtendedSA3Cert (c7PowPi 5) (lovaszThetaC7 ^ 5)))
    (h6 : Nonempty (ExtendedSA3Cert (c7PowPi 6) (lovaszThetaC7 ^ 6)))
    (h7 : Nonempty (ExtendedSA3Cert (c7PowPi 7) (lovaszThetaC7 ^ 7))) :
    ∀ d : ℕ, 4 ≤ d → Nonempty (ExtendedSA3Cert (c7PowPi d) (lovaszThetaC7 ^ d)) := by
  intro d
  induction d using Nat.strong_induction_on with
  | h d ih =>
    intro hd
    by_cases hlt : d < 8
    · interval_cases d
      · exact c7_pow4_extendedSA3Cert
      · exact h5
      · exact h6
      · exact h7
    · obtain ⟨c1⟩ := ih (d - 4) (by omega) (by omega)
      obtain ⟨c2⟩ := c7_pow4_extendedSA3Cert
      obtain ⟨cprod⟩ := thm_SA3_CLQ_MET_tensor_closure c1 c2
      have hdim : (d - 4) + 4 = d := by omega
      have hpow : lovaszThetaC7 ^ (d - 4) * lovaszThetaC7 ^ 4 = lovaszThetaC7 ^ d := by
        rw [← pow_add, hdim]
      rw [hpow] at cprod
      exact ⟨(cprod.transport (strongPowPiAddIso (cycleGraph 7) (d - 4) 4)).transport
        (hdim ▸ SimpleGraph.Iso.refl)⟩


-- ============================================================================
-- Section 2.1: Exact Cubic Galois Potential & Norm Floor on `C₇^d`
-- ============================================================================

noncomputable def b7Root1 : ℝ := -(2 * c7Real) ^ 2 + (2 * c7Real) + 2
noncomputable def b7Root2 : ℝ := (2 * c7Real) ^ 2 - 1
noncomputable def b7Root3 : ℝ := 1 - (2 * c7Real)

private lemma two_c7_cubic : (2 * c7Real) ^ 3 - (2 * c7Real) ^ 2 - 2 * (2 * c7Real) + 1 = 0 := by
  linear_combination cos_pi_div_seven_cubic

lemma b7Root1_eq_inv : b7Root1 = (2 * c7Real)⁻¹ := by
  apply eq_inv_of_mul_eq_one_left
  simp only [b7Root1]
  linear_combination -two_c7_cubic

lemma b7Root1_cubic : b7Root1 ^ 3 - 2 * b7Root1 ^ 2 - b7Root1 + 1 = 0 := by
  simp only [b7Root1]
  set t : ℝ := 2 * c7Real
  have h : t ^ 3 - t ^ 2 - 2 * t + 1 = 0 := two_c7_cubic
  have ht3 : t ^ 3 = t ^ 2 + 2 * t - 1 := by linear_combination h
  have ht4 : t ^ 4 = 3 * t ^ 2 + t - 1 := by linear_combination (t + 1) * h
  have ht5 : t ^ 5 = 4 * t ^ 2 + 5 * t - 3 := by linear_combination (t ^ 2 + t + 3) * h
  have ht6 : t ^ 6 = 9 * t ^ 2 + 5 * t - 4 := by linear_combination (t ^ 3 + t ^ 2 + 3 * t + 4) * h
  linear_combination (-1) * ht6 + 3 * ht5 + ht4 - 7 * ht3

lemma b7Root2_cubic : b7Root2 ^ 3 - 2 * b7Root2 ^ 2 - b7Root2 + 1 = 0 := by
  simp only [b7Root2]
  set t : ℝ := 2 * c7Real
  have h : t ^ 3 - t ^ 2 - 2 * t + 1 = 0 := two_c7_cubic
  have ht4 : t ^ 4 = 3 * t ^ 2 + t - 1 := by linear_combination (t + 1) * h
  have ht6 : t ^ 6 = 9 * t ^ 2 + 5 * t - 4 := by linear_combination (t ^ 3 + t ^ 2 + 3 * t + 4) * h
  linear_combination ht6 - 5 * ht4

lemma b7Root3_cubic : b7Root3 ^ 3 - 2 * b7Root3 ^ 2 - b7Root3 + 1 = 0 := by
  simp only [b7Root3]
  linear_combination -two_c7_cubic

lemma b7Root2_gt_one : (1 : ℝ) < b7Root2 := by
  simp only [b7Root2]
  have hc := c7Real_gt_three_fourths
  nlinarith

abbrev ZB7 := ℤ × ℤ × ℤ

def evalZB7 (p : ZB7) (r : ℝ) : ℝ :=
  (p.1 : ℝ) + (p.2.1 : ℝ) * r + (p.2.2 : ℝ) * r ^ 2

def zb7Add (x y : ZB7) : ZB7 := (x.1 + y.1, x.2.1 + y.2.1, x.2.2 + y.2.2)
def zb7Sub (x y : ZB7) : ZB7 := (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)
def zb7MulByRoot (x : ZB7) : ZB7 := (-x.2.2, x.1 + x.2.2, x.2.1 + 2 * x.2.2)

def zb7Pow : ℕ → ZB7
  | 0 => (1, 0, 0)
  | k + 1 => zb7MulByRoot (zb7Pow k)

def zb7Norm (p : ZB7) : ℤ :=
  let a := p.1; let b := p.2.1; let c := p.2.2
  a ^ 3 + 2 * a ^ 2 * b + 6 * a ^ 2 * c - a * b ^ 2 + a * b * c + 5 * a * c ^ 2 -
    b ^ 3 - 2 * b ^ 2 * c + b * c ^ 2 + c ^ 3

lemma evalZB7_add (x y : ZB7) (r : ℝ) : evalZB7 (zb7Add x y) r = evalZB7 x r + evalZB7 y r := by
  simp only [evalZB7, zb7Add, Int.cast_add]; ring

lemma evalZB7_sub (x y : ZB7) (r : ℝ) : evalZB7 (zb7Sub x y) r = evalZB7 x r - evalZB7 y r := by
  simp only [evalZB7, zb7Sub, Int.cast_sub]; ring

lemma evalZB7_mulByRoot (x : ZB7) (r : ℝ) (hr : r ^ 3 - 2 * r ^ 2 - r + 1 = 0) :
    evalZB7 (zb7MulByRoot x) r = r * evalZB7 x r := by
  simp only [evalZB7, zb7MulByRoot, Int.cast_neg, Int.cast_add, Int.cast_mul, Int.cast_ofNat]
  linear_combination -(x.2.2 : ℝ) * hr

lemma evalZB7_pow (r : ℝ) (hr : r ^ 3 - 2 * r ^ 2 - r + 1 = 0) (k : ℕ) :
    evalZB7 (zb7Pow k) r = r ^ k := by
  induction k with
  | zero => simp [zb7Pow, evalZB7]
  | succ m ih => rw [zb7Pow, evalZB7_mulByRoot _ r hr, ih, pow_succ']

lemma evalZB7_norm_eq_prod (p : ZB7) :
    (zb7Norm p : ℝ) = evalZB7 p b7Root1 * evalZB7 p b7Root2 * evalZB7 p b7Root3 := by
  rcases p with ⟨a, b, c⟩
  simp only [zb7Norm, evalZB7, b7Root1, b7Root2, b7Root3]
  push_cast
  set t : ℝ := 2 * c7Real
  have h : t ^ 3 - t ^ 2 - 2 * t + 1 = 0 := two_c7_cubic
  have ht3 : t ^ 3 = t ^ 2 + 2 * t - 1 := by linear_combination h
  have ht4 : t ^ 4 = 3 * t ^ 2 + t - 1 := by linear_combination (t + 1) * h
  have ht5 : t ^ 5 = 4 * t ^ 2 + 5 * t - 3 := by linear_combination (t ^ 2 + t + 3) * h
  have ht6 : t ^ 6 = 9 * t ^ 2 + 5 * t - 4 := by linear_combination (t ^ 3 + t ^ 2 + 3 * t + 4) * h
  have hf1 : (a : ℝ) + (b : ℝ) * (-t ^ 2 + t + 2) + (c : ℝ) * (-t ^ 2 + t + 2) ^ 2 =
      ((a : ℝ) + 2 * b + 5 * c) + ((b : ℝ) + c) * t + (-(b : ℝ) - 2 * c) * t ^ 2 := by
    linear_combination (c : ℝ) * ht4 - 2 * (c : ℝ) * ht3
  have hf2 : (a : ℝ) + (b : ℝ) * (t ^ 2 - 1) + (c : ℝ) * (t ^ 2 - 1) ^ 2 =
      ((a : ℝ) - b) + (c : ℝ) * t + ((b : ℝ) + c) * t ^ 2 := by
    linear_combination (c : ℝ) * ht4
  have hf3 : (a : ℝ) + (b : ℝ) * (1 - t) + (c : ℝ) * (1 - t) ^ 2 =
      ((a : ℝ) + b + c) + (-(b : ℝ) - 2 * c) * t + (c : ℝ) * t ^ 2 := by ring
  rw [hf1, hf2, hf3]
  set A1 : ℝ := (a : ℝ) + 2 * b + 5 * c; set B1 : ℝ := (b : ℝ) + c; set C1 : ℝ := -(b : ℝ) - 2 * c
  set A2 : ℝ := (a : ℝ) - b; set B2 : ℝ := (c : ℝ); set C2 : ℝ := (b : ℝ) + c
  set A3 : ℝ := (a : ℝ) + b + c; set B3 : ℝ := -(b : ℝ) - 2 * c; set C3 : ℝ := (c : ℝ)
  have hmul : (A1 + B1 * t + C1 * t ^ 2) * (A2 + B2 * t + C2 * t ^ 2) * (A3 + B3 * t + C3 * t ^ 2) =
      A1 * A2 * A3 +
      (A1 * A2 * B3 + A1 * B2 * A3 + B1 * A2 * A3) * t +
      (A1 * A2 * C3 + A1 * B2 * B3 + A1 * C2 * A3 + B1 * A2 * B3 + B1 * B2 * A3 + C1 * A2 * A3) * t ^ 2 +
      (A1 * B2 * C3 + A1 * C2 * B3 + B1 * A2 * C3 + B1 * B2 * B3 + B1 * C2 * A3 + C1 * A2 * B3 + C1 * B2 * A3) * t ^ 3 +
      (A1 * C2 * C3 + B1 * B2 * C3 + B1 * C2 * B3 + C1 * A2 * C3 + C1 * B2 * B3 + C1 * C2 * A3) * t ^ 4 +
      (B1 * C2 * C3 + C1 * B2 * C3 + C1 * C2 * B3) * t ^ 5 +
      (C1 * C2 * C3) * t ^ 6 := by ring
  rw [hmul, ht3, ht4, ht5, ht6]
  simp only [A1, B1, C1, A2, B2, C2, A3, B3, C3]
  ring

private lemma zb7Norm_zmod2_zero :
    ∀ x y z : ZMod 2,
      x ^ 3 + 2 * x ^ 2 * y + 6 * x ^ 2 * z - x * y ^ 2 + x * y * z + 5 * x * z ^ 2 -
        y ^ 3 - 2 * y ^ 2 * z + y * z ^ 2 + z ^ 3 = 0 →
      x = 0 ∧ y = 0 ∧ z = 0 := by decide

private lemma zb7Norm_mod2_odd (a b c : ℤ) (h : zb7Norm (a, b, c) % 2 = 0) :
    a % 2 = 0 ∧ b % 2 = 0 ∧ c % 2 = 0 := by
  have hdvd : (2 : ℤ) ∣ zb7Norm (a, b, c) := Int.dvd_of_emod_eq_zero h
  have hz : ((zb7Norm (a, b, c) : ℤ) : ZMod 2) = 0 :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ 2).mpr hdvd
  simp only [zb7Norm, Int.cast_add, Int.cast_sub, Int.cast_mul, Int.cast_pow, Int.cast_ofNat] at hz
  obtain ⟨hx, hy, hz'⟩ := zb7Norm_zmod2_zero (a : ZMod 2) (b : ZMod 2) (c : ZMod 2) hz
  refine ⟨Int.emod_eq_zero_of_dvd ((ZMod.intCast_zmod_eq_zero_iff_dvd a 2).mp hx),
          Int.emod_eq_zero_of_dvd ((ZMod.intCast_zmod_eq_zero_iff_dvd b 2).mp hy),
          Int.emod_eq_zero_of_dvd ((ZMod.intCast_zmod_eq_zero_iff_dvd c 2).mp hz')⟩

lemma zb7Norm_eq_zero_iff (p : ZB7) : zb7Norm p = 0 ↔ p = (0, 0, 0) := by
  constructor
  · intro h0
    suffices ∀ n : ℕ, ∀ a b c : ℤ, a.natAbs + b.natAbs + c.natAbs ≤ n →
        zb7Norm (a, b, c) = 0 → a = 0 ∧ b = 0 ∧ c = 0 by
      rcases p with ⟨a, b, c⟩
      obtain ⟨ha, hb, hc⟩ := this (a.natAbs + b.natAbs + c.natAbs) a b c (le_refl _) h0
      simp [ha, hb, hc]
    intro n
    induction n with
    | zero => intro a b c hle _; omega
    | succ m ih =>
      intro a b c hle hnorm
      by_cases hall0 : a = 0 ∧ b = 0 ∧ c = 0
      · exact hall0
      · have hmod2 : zb7Norm (a, b, c) % 2 = 0 := by rw [hnorm]; norm_num
        obtain ⟨ha2, hb2, hc2⟩ := zb7Norm_mod2_odd a b c hmod2
        have hae : a = 2 * (a / 2) := by omega
        have hbe : b = 2 * (b / 2) := by omega
        have hce : c = 2 * (c / 2) := by omega
        have hhom : zb7Norm (a, b, c) = 8 * zb7Norm (a / 2, b / 2, c / 2) := by
          conv_lhs => rw [hae, hbe, hce]
          simp only [zb7Norm]; ring
        have hnorm' : zb7Norm (a / 2, b / 2, c / 2) = 0 := by linarith
        have hlt : (a / 2).natAbs + (b / 2).natAbs + (c / 2).natAbs ≤ m := by omega
        obtain ⟨h1, h2, h3⟩ := ih (a / 2) (b / 2) (c / 2) hlt hnorm'
        omega
  · rintro rfl; simp [zb7Norm]

def hammingDistC7 {d : ℕ} (x y : Fin d → Fin 7) : ℕ :=
  (Finset.univ.filter fun i : Fin d => x i ≠ y i).card

def closedNbhdC7 {d : ℕ} (x u : Fin d → Fin 7) : Prop :=
  ∀ i : Fin d, c7Dist1 (x i) (u i) ≤ 1

instance {d : ℕ} (x : Fin d → Fin 7) : DecidablePred (closedNbhdC7 x) := fun u =>
  inferInstanceAs (Decidable (∀ i : Fin d, c7Dist1 (x i) (u i) ≤ 1))

noncomputable def lovaszPotentialAt {d : ℕ} (S : Finset (Fin d → Fin 7))
    (x : Fin d → Fin 7) (r : ℝ) : ℝ :=
  ∑ u ∈ S.filter (closedNbhdC7 x), r ^ hammingDistC7 x u

noncomputable def lovaszPotentialZB7 {d : ℕ} (S : Finset (Fin d → Fin 7)) (x : Fin d → Fin 7) : ZB7 :=
  (S.filter (closedNbhdC7 x)).toList.foldl
    (fun acc u => zb7Add acc (zb7Pow (hammingDistC7 x u))) (0, 0, 0)

private lemma foldl_zb7Add_eval {α : Type*} (l : List α) (f : α → ZB7) (init : ZB7) (r : ℝ) :
    evalZB7 (l.foldl (fun acc u => zb7Add acc (f u)) init) r =
      evalZB7 init r + (l.map fun u => evalZB7 (f u) r).sum := by
  induction l generalizing init with
  | nil => simp
  | cons hd tl ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih, evalZB7_add]; ring

private lemma lovaszPotentialZB7_eval {d : ℕ} (S : Finset (Fin d → Fin 7))
    (x : Fin d → Fin 7) (r : ℝ) (hr : r ^ 3 - 2 * r ^ 2 - r + 1 = 0) :
    evalZB7 (lovaszPotentialZB7 S x) r = lovaszPotentialAt S x r := by
  simp only [lovaszPotentialZB7, lovaszPotentialAt, foldl_zb7Add_eval]
  have hz : evalZB7 (0, 0, 0) r = 0 := by simp [evalZB7]
  rw [hz, zero_add]
  have h1 : ∀ u, evalZB7 (zb7Pow (hammingDistC7 x u)) r = r ^ hammingDistC7 x u :=
    fun u => evalZB7_pow r hr (hammingDistC7 x u)
  simp_rw [h1]
  rw [← Multiset.sum_coe, ← Multiset.map_coe, Finset.coe_toList]
  rfl

theorem thm_C23_galois_potential_never_one {d : ℕ} (S : Finset (Fin d → Fin 7))
    (x : Fin d → Fin 7) (hx : x ∉ S) :
    lovaszPotentialAt S x b7Root1 ≠ 1 ∧
    (1 : ℝ) ≤ |(1 - lovaszPotentialAt S x b7Root1) *
               (1 - lovaszPotentialAt S x b7Root2) *
               (1 - lovaszPotentialAt S x b7Root3)| := by
  let T := S.filter (closedNbhdC7 x)
  let p : ZB7 := zb7Sub (1, 0, 0) (lovaszPotentialZB7 S x)
  have hp1 : evalZB7 p b7Root1 = 1 - lovaszPotentialAt S x b7Root1 := by
    rw [show p = zb7Sub (1, 0, 0) (lovaszPotentialZB7 S x) from rfl, evalZB7_sub,
        lovaszPotentialZB7_eval S x b7Root1 b7Root1_cubic]; simp [evalZB7]
  have hp2 : evalZB7 p b7Root2 = 1 - lovaszPotentialAt S x b7Root2 := by
    rw [show p = zb7Sub (1, 0, 0) (lovaszPotentialZB7 S x) from rfl, evalZB7_sub,
        lovaszPotentialZB7_eval S x b7Root2 b7Root2_cubic]; simp [evalZB7]
  have hp3 : evalZB7 p b7Root3 = 1 - lovaszPotentialAt S x b7Root3 := by
    rw [show p = zb7Sub (1, 0, 0) (lovaszPotentialZB7 S x) from rfl, evalZB7_sub,
        lovaszPotentialZB7_eval S x b7Root3 b7Root3_cubic]; simp [evalZB7]
  have hp_ne : p ≠ (0, 0, 0) := by
    intro h0
    have h2 : evalZB7 p b7Root2 = 0 := by rw [h0]; simp [evalZB7]
    rw [hp2] at h2
    have hV2 : lovaszPotentialAt S x b7Root2 = 1 := by linarith
    by_cases hne : T.Nonempty
    · rcases hne with ⟨u₀, hu₀⟩
      have hxu₀ : x ≠ u₀ := fun h => hx (h ▸ (Finset.mem_filter.mp hu₀).1)
      have hdist_pos : 1 ≤ hammingDistC7 x u₀ := by
        have hex : ∃ i : Fin d, x i ≠ u₀ i := by
          by_contra hall; push Not at hall; exact hxu₀ (funext hall)
        rcases hex with ⟨i, hi⟩
        exact Finset.card_pos.mpr ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi⟩⟩
      have hgt1 : (1 : ℝ) < b7Root2 ^ hammingDistC7 x u₀ := by
        have hr := b7Root2_gt_one
        have : b7Root2 ^ 1 ≤ b7Root2 ^ hammingDistC7 x u₀ :=
          pow_le_pow_right₀ (by linarith) hdist_pos
        linarith [pow_one b7Root2]
      have hsum_ge : b7Root2 ^ hammingDistC7 x u₀ ≤ lovaszPotentialAt S x b7Root2 := by
        refine Finset.single_le_sum (f := fun u => b7Root2 ^ hammingDistC7 x u)
          (fun u _ => pow_nonneg (by linarith [b7Root2_gt_one]) _) hu₀
      linarith
    · rw [Finset.not_nonempty_iff_eq_empty] at hne
      have hzero : lovaszPotentialAt S x b7Root2 = 0 := by
        dsimp only [lovaszPotentialAt]
        rw [show S.filter (closedNbhdC7 x) = ∅ from hne]; simp
      linarith
  have hnorm_ne : zb7Norm p ≠ 0 := fun h => hp_ne ((zb7Norm_eq_zero_iff p).mp h)
  have hnorm_ge1 : (1 : ℝ) ≤ |(zb7Norm p : ℝ)| := by
    have : (1 : ℤ) ≤ |zb7Norm p| := Int.one_le_abs hnorm_ne
    exact_mod_cast this
  rw [evalZB7_norm_eq_prod, hp1, hp2, hp3] at hnorm_ge1
  refine ⟨fun h1 => ?_, hnorm_ge1⟩
  rw [h1, sub_self, zero_mul, zero_mul, abs_zero] at hnorm_ge1
  linarith

-- ============================================================================
-- Section 2.2: PSD-Matrix Quartic Minimax Collapse (`thm_C23_quartic_psd_minimax_collapse`)
-- ============================================================================

def IsEdgeSupported {V : Type*} (G : SimpleGraph V) (Q : V → V → ℝ) : Prop :=
  ∀ u v : V, u ≠ v → ¬G.Adj u v → Q u v = 0

def IsLovaszDualCert {V : Type*} [Fintype V] (G : SimpleGraph V) (t : ℝ) (Q : V → V → ℝ) : Prop :=
  IsEdgeSupported G Q ∧
  (∀ v : V, Q v v ≤ 1) ∧
  (∀ x : V → ℝ, (∑ u : V, x u) ^ 2 ≤ t * ∑ u : V, ∑ v : V, x u * Q u v * x v)

def IsQuarticPSDDualCert {V : Type*} [Fintype V] (G : SimpleGraph V) (m : ℕ) (t : ℝ)
    (Q : Fin m → V → V → ℝ) (u : Fin m → ℝ) : Prop :=
  (∀ a : Fin m, IsEdgeSupported G (Q a)) ∧
  (∀ v : V, (∑ a : Fin m, Q a v v ^ 2) ≤ 1) ∧
  (∑ a : Fin m, u a ^ 2) ≤ 1 ∧
  (∀ x : V → ℝ, (∑ i : V, x i) ^ 2 ≤ t * ∑ a : Fin m, u a * ∑ i : V, ∑ j : V, x i * Q a i j * x j)

theorem thm_C23_quartic_psd_minimax_collapse {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) (t : ℝ) (ht : 0 < t) :
    (∃ (m : ℕ) (Q : Fin m → V → V → ℝ) (u : Fin m → ℝ), IsQuarticPSDDualCert G m t Q u) ↔
    (∃ Q : V → V → ℝ, IsLovaszDualCert G t Q) := by
  constructor
  · rintro ⟨m, Q, u, hsupp, hdiag, hu, hpsd⟩
    refine ⟨fun i j => ∑ a : Fin m, u a * Q a i j, ?_, ?_, ?_⟩
    · intro i j hij hnadj
      exact Finset.sum_eq_zero fun a _ => by rw [hsupp a i j hij hnadj, mul_zero]
    · intro v
      have hcs : ∀ a : Fin m, u a * Q a v v ≤ (u a ^ 2 + Q a v v ^ 2) / 2 := fun a => by
        nlinarith [sq_nonneg (u a - Q a v v)]
      calc ∑ a : Fin m, u a * Q a v v
          ≤ ∑ a : Fin m, (u a ^ 2 + Q a v v ^ 2) / 2 := Finset.sum_le_sum fun a _ => hcs a
        _ = ((∑ a : Fin m, u a ^ 2) + (∑ a : Fin m, Q a v v ^ 2)) / 2 := by
            rw [← Finset.sum_div, Finset.sum_add_distrib]
        _ ≤ (1 + 1) / 2 := by linarith [hu, hdiag v]
        _ = 1 := by norm_num
    · intro x
      have hquad : (∑ i : V, ∑ j : V, x i * (∑ a : Fin m, u a * Q a i j) * x j) =
          ∑ a : Fin m, u a * ∑ i : V, ∑ j : V, x i * Q a i j * x j := by
        calc ∑ i : V, ∑ j : V, x i * (∑ a : Fin m, u a * Q a i j) * x j
            = ∑ i : V, ∑ j : V, ∑ a : Fin m, u a * (x i * Q a i j * x j) := by
              refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
              rw [Finset.mul_sum, Finset.sum_mul]
              refine Finset.sum_congr rfl fun a _ => by ring
          _ = ∑ i : V, ∑ a : Fin m, ∑ j : V, u a * (x i * Q a i j * x j) := by
              refine Finset.sum_congr rfl fun i _ => Finset.sum_comm
          _ = ∑ a : Fin m, ∑ i : V, ∑ j : V, u a * (x i * Q a i j * x j) := Finset.sum_comm
          _ = ∑ a : Fin m, u a * ∑ i : V, ∑ j : V, x i * Q a i j * x j := by
              refine Finset.sum_congr rfl fun a _ => ?_
              simp_rw [← Finset.mul_sum]
      rw [hquad]
      exact hpsd x
  · rintro ⟨Q, hsupp, hdiag, hpsd⟩
    refine ⟨1, fun _ => Q, fun _ => 1, fun _ => hsupp, fun v => ?_, by simp, fun x => by simpa using hpsd x⟩
    simp only [Fin.sum_univ_one]
    have hx := hpsd (fun i => if i = v then 1 else 0)
    have hsum1 : (∑ i : V, if i = v then (1 : ℝ) else 0) = 1 := by simp
    have hsum2 : (∑ i : V, ∑ j : V, (if i = v then (1 : ℝ) else 0) * Q i j * (if j = v then 1 else 0)) = Q v v := by
      simp
    rw [hsum1, hsum2] at hx
    have hqpos : 0 ≤ Q v v := by nlinarith
    nlinarith [hdiag v]

-- ============================================================================
-- Section 2.3: Cherry-Supported 3-Tensor Strong-Product Closure
-- ============================================================================

def IsCherrySupported {V : Type*} (G : SimpleGraph V) (T : V → V → V → ℝ) : Prop :=
  (∀ v : V, T v v v = 1) ∧
  (∀ i j k : V, ((i ≠ j ∧ ¬G.Adj i j) ∨ (k ≠ j ∧ ¬G.Adj k j)) → T i j k = 0)

def cherryTensorProd {V₁ V₂ : Type*} (T₁ : V₁ → V₁ → V₁ → ℝ) (T₂ : V₂ → V₂ → V₂ → ℝ) :
    (V₁ × V₂) → (V₁ × V₂) → (V₁ × V₂) → ℝ :=
  fun i j k => T₁ i.1 j.1 k.1 * T₂ i.2 j.2 k.2

theorem thm_C23_cherry_3tensor_strongProd_closed {V₁ V₂ : Type*}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {T₁ : V₁ → V₁ → V₁ → ℝ} {T₂ : V₂ → V₂ → V₂ → ℝ}
    (h₁ : IsCherrySupported G₁ T₁) (h₂ : IsCherrySupported G₂ T₂) :
    IsCherrySupported (G₁ ⊠ G₂) (cherryTensorProd T₁ T₂) := by
  refine ⟨fun ⟨v₁, v₂⟩ => by simp [cherryTensorProd, h₁.1, h₂.1], fun i j k hbad => ?_⟩
  have hnon : ∀ u v : V₁ × V₂, u ≠ v → ¬(G₁ ⊠ G₂).Adj u v →
      (u.1 ≠ v.1 ∧ ¬G₁.Adj u.1 v.1) ∨ (u.2 ≠ v.2 ∧ ¬G₂.Adj u.2 v.2) := by
    intro u v hne hnadj
    by_contra hall
    push Not at hall
    apply hnadj
    rw [strongProd_adj]
    refine ⟨hne, ?_, ?_⟩
    · by_cases h : u.1 = v.1
      · exact Or.inl h
      · exact Or.inr (hall.1 h)
    · by_cases h : u.2 = v.2
      · exact Or.inl h
      · exact Or.inr (hall.2 h)
  rcases hbad with ⟨hne, hnadj⟩ | ⟨hne, hnadj⟩
  · rcases hnon i j hne hnadj with h | h
    · simp [cherryTensorProd, h₁.2 i.1 j.1 k.1 (Or.inl h)]
    · simp [cherryTensorProd, h₂.2 i.2 j.2 k.2 (Or.inl h)]
  · rcases hnon k j hne hnadj with h | h
    · simp [cherryTensorProd, h₁.2 i.1 j.1 k.1 (Or.inr h)]
    · simp [cherryTensorProd, h₂.2 i.2 j.2 k.2 (Or.inr h)]

theorem thm_C23_cherry_3tensor_indepSet_diag {V : Type*} [DecidableEq V]
    {G : SimpleGraph V} {T : V → V → V → ℝ} (hT : IsCherrySupported G T)
    {S : Set V} (hS : G.IsIndepSet S) {i j k : V} (hi : i ∈ S) (hj : j ∈ S) (hk : k ∈ S) :
    T i j k = if i = j ∧ j = k then 1 else 0 := by
  split_ifs with h
  · rcases h with ⟨rfl, rfl⟩; exact hT.1 i
  · by_cases hij : i = j
    · have hkj : k ≠ j := fun heq => h ⟨hij, heq.symm⟩
      exact hT.2 i j k (Or.inr ⟨hkj, hS hk hj hkj⟩)
    · exact hT.2 i j k (Or.inl ⟨hij, hS hi hj hij⟩)

-- ============================================================================
-- Section 2.4: Pure K_{7/2} Function Graphs ↔ Circular Homomorphisms to C₇^c
-- ============================================================================

def funcGraphLift {d : ℕ} (f : (Fin d → Fin 7) → Fin 7) (x : Fin d → Fin 7) :
    Fin (d + 1) → Fin 7 :=
  Fin.snoc x (f x)

theorem thm_C23_K72_func_eq_circular_hom (d : ℕ) (B : Set (Fin d → Fin 7))
    (f : (Fin d → Fin 7) → Fin 7) :
    (strongPowPi (cycleGraph 7) (d + 1)).IsIndepSet (funcGraphLift f '' B) ↔
    ∀ x ∈ B, ∀ y ∈ B, (strongPowPi (cycleGraph 7) d).Adj x y → (cycleGraph 7)ᶜ.Adj (f x) (f y) := by
  constructor
  · intro hind x hx y hy hadj
    have hne : funcGraphLift f x ≠ funcGraphLift f y := by
      intro heq
      apply hadj.ne
      funext i
      simpa [funcGraphLift] using congrFun heq i.castSucc
    have hnadj := hind ⟨x, hx, rfl⟩ ⟨y, hy, rfl⟩ hne
    rw [strongPowPi_adj] at hadj hnadj
    have hlast : ¬(f x = f y ∨ (cycleGraph 7).Adj (f x) (f y)) := by
      intro hok
      apply hnadj
      refine ⟨hne, fun i => ?_⟩
      refine Fin.lastCases ?_ (fun j => ?_) i
      · simpa [funcGraphLift] using hok
      · simpa [funcGraphLift] using hadj.2 j
    push Not at hlast
    exact ⟨hlast.1, hlast.2⟩
  · intro hhom u hu v hv hne hadj
    rcases hu with ⟨x, hx, rfl⟩
    rcases hv with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := fun h => hne (by rw [h])
    rw [strongPowPi_adj] at hadj
    have hadj_d : (strongPowPi (cycleGraph 7) d).Adj x y := by
      rw [strongPowPi_adj]
      refine ⟨hxy, fun j => ?_⟩
      simpa [funcGraphLift] using hadj.2 j.castSucc
    have hc := hhom x hx y hy hadj_d
    have hlast : f x = f y ∨ (cycleGraph 7).Adj (f x) (f y) := by
      simpa [funcGraphLift] using hadj.2 (Fin.last d)
    rcases hlast with heq | ha
    · exact hc.1 heq
    · exact hc.2 ha

-- ============================================================================
-- Section 2.5: Infinite Mod-7 Phase-Locked Beatty Tower (`∀ k ≥ 2, α(C₇^{2k}) ≥ 105 · 10^{k-2}`)
-- ============================================================================

def beattyWeight (j : ℕ) : ℕ :=
  (if j % 2 == 0 then 1 else 3) * 10 ^ (j / 2)

def beattyCoord (M w t : ℕ) : Fin 7 :=
  ⟨(7 * w * t / M) % 7, Nat.mod_lt _ (by omega)⟩

def beattyPoint (k : ℕ) (t : ℕ) : Fin (2 * k) → Fin 7 :=
  fun j => beattyCoord (105 * 10 ^ (k - 2)) (beattyWeight j.val) t

private lemma beatty_floor_sep (M w t1 t2 : ℕ) (hM : 0 < M) (ht : t1 < t2)
    (hrem_lo : 2 * M ≤ (7 * w * (t2 - t1)) % (7 * M))
    (hrem_hi : (7 * w * (t2 - t1)) % (7 * M) ≤ 5 * M) :
    2 ≤ c7Dist1 (beattyCoord M w t1) (beattyCoord M w t2) := by
  let d := 7 * w * (t2 - t1)
  have hd_eq : 7 * w * t2 = 7 * w * t1 + d := by
    have : 7 * w * t2 = 7 * w * (t1 + (t2 - t1)) := by congr 1; omega
    rw [this, mul_add]
  let q := d / (7 * M)
  let r := d % (7 * M)
  have hdr : d = 7 * M * q + r := (Nat.div_add_mod d (7 * M)).symm
  let a := 7 * w * t1 / M
  let b := 7 * w * t1 % M
  have hab : 7 * w * t1 = M * a + b := (Nat.div_add_mod (7 * w * t1) M).symm
  have hb : b < M := Nat.mod_lt _ hM
  let s := r / M
  let u := r % M
  have hrs : r = M * s + u := (Nat.div_add_mod r M).symm
  have hu : u < M := Nat.mod_lt _ hM
  have hr_hi : r ≤ 5 * M := hrem_hi
  have hs_lo : 2 ≤ s := (Nat.le_div_iff_mul_le hM).mpr (by omega)
  have hs_hi : s ≤ 5 := by
    have hms : M * s ≤ 5 * M := by omega
    nlinarith
  have hs5 : s = 5 → u = 0 := by intro hs; rw [hs] at hrs; omega
  have hdiv2 : 7 * w * t2 / M = a + 7 * q + s + (b + u) / M := by
    have htot : 7 * w * t2 = M * (a + 7 * q + s) + (b + u) := by
      rw [hd_eq, hab, hdr, hrs]; ring
    rw [htot, Nat.mul_add_div hM]
  have hcarry : (b + u) / M = 0 ∨ ((b + u) / M = 1 ∧ u > 0) := by
    by_cases hbu : b + u < M
    · left; exact Nat.div_eq_of_lt hbu
    · right
      have hbu2 : b + u < 2 * M := by omega
      have hq1 : (b + u) / M = 1 := by
        have hge : 1 ≤ (b + u) / M := (Nat.le_div_iff_mul_le hM).mpr (by omega)
        have hlt : (b + u) / M < 2 := (Nat.div_lt_iff_lt_mul hM).mpr (by omega)
        omega
      exact ⟨hq1, by omega⟩
  have hdiff_mod : ((7 * w * t2 / M) % 7 + 7 - (7 * w * t1 / M) % 7) % 7 =
      (s + (b + u) / M) % 7 := by
    rw [hdiv2]; change ((a + 7 * q + s + (b + u) / M) % 7 + 7 - a % 7) % 7 = _
    omega
  have hval : 2 ≤ s + (b + u) / M ∧ s + (b + u) / M ≤ 5 := by
    rcases hcarry with hc0 | ⟨hc1, hu0⟩
    · omega
    · have : s ≠ 5 := fun hs => by have := hs5 hs; omega
      omega
  have hd_mod : (((beattyCoord M w t2).val + 7 - (beattyCoord M w t1).val) % 7) = s + (b + u) / M := by
    simp only [beattyCoord]
    rw [hdiff_mod, Nat.mod_eq_of_lt (by omega)]
  have hsymm : c7Dist1 (beattyCoord M w t1) (beattyCoord M w t2) =
      c7Dist1 (beattyCoord M w t2) (beattyCoord M w t1) := by
    generalize beattyCoord M w t1 = x; generalize beattyCoord M w t2 = y
    revert x y; decide
  rw [hsymm, c7Dist1, hd_mod]
  split_ifs <;> omega

private theorem beatty_base_k2 :
    ∀ δ : Fin 105, δ.val ≥ 1 →
      (δ.val % 7 ≠ 0 ∧ δ.val % 7 ≠ 3 ∧ δ.val % 7 ≠ 4) ∨
      ∃ j : Fin 4,
        2 * 105 ≤ (7 * beattyWeight j.val * δ.val) % (7 * 105) ∧
        (7 * beattyWeight j.val * δ.val) % (7 * 105) ≤ 5 * 105 := by decide

private lemma beatty_last_coord_mod7 (k : ℕ) (hk : 2 ≤ k) (t1 t2 : ℕ)
    (hmod : (t2 - t1) % 7 ≠ 0 ∧ (t2 - t1) % 7 ≠ 3 ∧ (t2 - t1) % 7 ≠ 4) (ht : t1 < t2) :
    2 ≤ c7Dist1 (beattyPoint k t1 ⟨2 * k - 1, by omega⟩)
                (beattyPoint k t2 ⟨2 * k - 1, by omega⟩) := by
  have hw : 7 * beattyWeight (2 * k - 1) = 2 * (105 * 10 ^ (k - 2)) := by
    have hodd : (2 * k - 1) % 2 = 1 := by omega
    have hdiv : (2 * k - 1) / 2 = k - 1 := by omega
    simp only [beattyWeight, hodd, hdiv]
    have h10 : (if (1 == 0) = true then 1 else 3) = 3 := by decide
    rw [h10]
    have hpow : 10 ^ (k - 1) = 10 * 10 ^ (k - 2) := by
      have : k - 1 = (k - 2) + 1 := by omega
      rw [this, pow_succ']
    rw [hpow]; ring
  have hval : ∀ t : ℕ, (beattyPoint k t ⟨2 * k - 1, by omega⟩).val = (2 * t) % 7 := by
    intro t
    simp only [beattyPoint, beattyCoord]
    have hMpos : 0 < 105 * 10 ^ (k - 2) := by positivity
    rw [hw, mul_assoc, mul_comm (105 * 10 ^ (k - 2)) t, ← mul_assoc,
        Nat.mul_div_cancel _ hMpos]
  simp only [c7Dist1, hval]
  have hsub : ((2 * t1) % 7 + 7 - (2 * t2) % 7) % 7 = (7 - (2 * ((t2 - t1) % 7)) % 7) % 7 := by omega
  rw [hsub]
  have hr : (t2 - t1) % 7 = 1 ∨ (t2 - t1) % 7 = 2 ∨ (t2 - t1) % 7 = 5 ∨ (t2 - t1) % 7 = 6 := by omega
  rcases hr with h | h | h | h <;> (rw [h]; decide)

private lemma beatty_ind_cover (k : ℕ) (hk : 2 ≤ k) :
    ∀ δ : ℕ, 1 ≤ δ → δ < 105 * 10 ^ (k - 2) →
      (δ % 7 = 0 ∨ δ % 7 = 3 ∨ δ % 7 = 4) →
      ∃ j : Fin (2 * k),
        2 * (105 * 10 ^ (k - 2)) ≤ (7 * beattyWeight j.val * δ) % (7 * (105 * 10 ^ (k - 2))) ∧
        (7 * beattyWeight j.val * δ) % (7 * (105 * 10 ^ (k - 2))) ≤ 5 * (105 * 10 ^ (k - 2)) := by
  induction k with
  | zero => omega
  | succ m ih =>
    intro δ hδ1 hδlt hmod7
    by_cases hm : m = 1
    · subst hm
      have hbase := beatty_base_k2 ⟨δ, by simpa using hδlt⟩ hδ1
      rcases hbase with hno | ⟨j, hj⟩
      · dsimp only at hno; omega
      · exact ⟨j, by simpa using hj⟩
    · have hm2 : 2 ≤ m := by omega
      set M : ℕ := 105 * 10 ^ (m - 2)
      have hM10 : 105 * 10 ^ (m + 1 - 2) = 10 * M := by
        have : m + 1 - 2 = (m - 2) + 1 := by omega
        rw [this, pow_succ']; ring
      rw [hM10] at hδlt ⊢
      by_cases hdiv : δ % M = 0
      · let q := δ / M
        have hδq : δ = q * M := by
          have := (Nat.div_add_mod δ M).symm
          rw [hdiv, add_zero, mul_comm] at this; exact this
        have hMpos : 0 < M := by positivity
        have hq_lo : 1 ≤ q := by
          by_contra h0
          have hq0' : q = 0 := by
            have : q < 1 := Nat.lt_of_not_ge h0
            exact Nat.lt_one_iff.mp this
          rw [hq0', zero_mul] at hδq; omega
        have hq_hi : q ≤ 9 := by
          have : q * M < 10 * M := hδq ▸ hδlt
          nlinarith
        have hscale : ∀ c : ℕ, (7 * c * (q * M)) % (7 * (10 * M)) = ((7 * c * q) % 70) * M := by
          intro c
          have h1 : 7 * c * (q * M) = M * (7 * c * q) := by ring
          have h2 : 7 * (10 * M) = M * 70 := by ring
          rw [h1, h2, Nat.mul_mod_mul_left, mul_comm]
        by_cases hq0 : q = 3 ∨ q = 4 ∨ q = 5 ∨ q = 6 ∨ q = 7
        · refine ⟨⟨0, by omega⟩, ?_⟩
          rw [hδq, show beattyWeight 0 = 1 by decide, hscale 1]
          rcases hq0 with h | h | h | h | h <;> (rw [h]; constructor <;> nlinarith)
        · refine ⟨⟨1, by omega⟩, ?_⟩
          rw [hδq, show beattyWeight 1 = 3 by decide, hscale 3]
          have hq1 : q = 1 ∨ q = 2 ∨ q = 8 ∨ q = 9 := by omega
          rcases hq1 with h | h | h | h <;> (rw [h]; constructor <;> nlinarith)
      · -- `δ % M ≠ 0`: lift induction hypothesis via `j' = j + 2` (`beattyWeight (j+2) = 10 * beattyWeight j`)!
        have hM7 : 7 ∣ M := ⟨15 * 10 ^ (m - 2), by simp only [M]; ring⟩
        have hmod7' : (δ % M) % 7 = δ % 7 := Nat.mod_mod_of_dvd δ hM7
        obtain ⟨j, hjlo, hjhi⟩ := ih hm2 (δ % M) (by omega) (Nat.mod_lt δ (by positivity)) (by omega)
        refine ⟨⟨j.val + 2, by omega⟩, ?_⟩
        have hw2 : beattyWeight (j.val + 2) = 10 * beattyWeight j.val := by
          simp only [beattyWeight]
          have h1 : (j.val + 2) % 2 = j.val % 2 := by omega
          have h2 : (j.val + 2) / 2 = j.val / 2 + 1 := by omega
          rw [h1, h2, pow_succ']; ring
        rw [hw2]
        have hmul10 : (7 * (10 * beattyWeight j.val) * δ) % (7 * (10 * M)) =
            10 * ((7 * beattyWeight j.val * (δ % M)) % (7 * M)) := by
          have h1 : 7 * (10 * beattyWeight j.val) * δ = 10 * (7 * beattyWeight j.val * δ) := by ring
          have h2 : 7 * (10 * M) = 10 * (7 * M) := by ring
          rw [h1, h2, Nat.mul_mod_mul_left]
          congr 1
          have h3 : (7 * beattyWeight j.val * δ) % (7 * M) =
              (7 * beattyWeight j.val * (δ % M)) % (7 * M) := by
            have hq : δ = M * (δ / M) + δ % M := (Nat.div_add_mod δ M).symm
            conv_lhs => rw [hq, mul_add]
            have hmul : 7 * beattyWeight j.val * (M * (δ / M)) =
                (7 * M) * (beattyWeight j.val * (δ / M)) := by ring
            rw [hmul, Nat.mul_add_mod]
          exact h3
        rw [hmul10]
        omega

/-- **Theorem (`thm_C23_mod7_beatty_even_tower`):** Infinite closed-form zero-conflict Mod-7
Phase-Locked Beatty Tower: for EVERY `k ≥ 2`, `C₇^(2k)` contains an exact independent set of
cardinality `105 · 10^(k - 2)` (`d=4: 105`, `d=6: 1,050`, `d=8: 10,500`, `d=10: 105,000`, ...). -/
theorem thm_C23_mod7_beatty_even_tower (k : ℕ) (hk : 2 ≤ k) :
    ∃ S : Finset (Fin (2 * k) → Fin 7),
      (strongPowPi (cycleGraph 7) (2 * k)).IsIndepSet (S : Set (Fin (2 * k) → Fin 7)) ∧
      S.card = 105 * 10 ^ (k - 2) := by
  set M : ℕ := 105 * 10 ^ (k - 2)
  have hsep : ∀ t1 t2 : Fin M, t1.val < t2.val →
      ∃ j : Fin (2 * k), 2 ≤ c7Dist1 (beattyPoint k t1.val j) (beattyPoint k t2.val j) := by
    intro t1 t2 hlt
    by_cases hmod : (t2.val - t1.val) % 7 = 0 ∨ (t2.val - t1.val) % 7 = 3 ∨ (t2.val - t1.val) % 7 = 4
    · obtain ⟨j, hlo, hhi⟩ := beatty_ind_cover k hk (t2.val - t1.val) (by omega) (by omega) hmod
      exact ⟨j, beatty_floor_sep M (beattyWeight j.val) t1.val t2.val (by positivity) hlt hlo hhi⟩
    · push Not at hmod
      exact ⟨⟨2 * k - 1, by omega⟩, beatty_last_coord_mod7 k hk t1.val t2.val hmod hlt⟩
  have hinj : Function.Injective (fun t : Fin M => beattyPoint k t.val) := by
    intro t1 t2 heq
    by_contra hne
    have hlt : t1.val < t2.val ∨ t2.val < t1.val := by omega
    rcases hlt with h | h
    · obtain ⟨j, hj⟩ := hsep t1 t2 h
      have heqj : beattyPoint k t1.val j = beattyPoint k t2.val j := congrFun heq j
      have h0 : c7Dist1 (beattyPoint k t1.val j) (beattyPoint k t2.val j) = 0 := by
        rw [heqj]; generalize beattyPoint k t2.val j = a; revert a; decide
      omega
    · obtain ⟨j, hj⟩ := hsep t2 t1 h
      have heqj : beattyPoint k t1.val j = beattyPoint k t2.val j := congrFun heq j
      have h0 : c7Dist1 (beattyPoint k t2.val j) (beattyPoint k t1.val j) = 0 := by
        rw [heqj]; generalize beattyPoint k t2.val j = a; revert a; decide
      omega
  refine ⟨Finset.univ.image (fun t : Fin M => beattyPoint k t.val), ?_, ?_⟩
  · intro u hu v hv hne hadj
    rcases Finset.mem_image.mp hu with ⟨t1, _, rfl⟩
    rcases Finset.mem_image.mp hv with ⟨t2, _, rfl⟩
    have hne_t : t1 ≠ t2 := fun h => hne (by rw [h])
    have hsep_pair : ∃ j : Fin (2 * k), 2 ≤ c7Dist1 (beattyPoint k t1.val j) (beattyPoint k t2.val j) := by
      by_cases hlt : t1.val < t2.val
      · exact hsep t1 t2 hlt
      · obtain ⟨j, hj⟩ := hsep t2 t1 (by omega)
        have hsym : ∀ a b : Fin 7, c7Dist1 a b = c7Dist1 b a := by decide
        exact ⟨j, by rw [hsym]; exact hj⟩
    rcases hsep_pair with ⟨j, hj⟩
    rw [strongPowPi_adj] at hadj
    have hle := (c7Dist1_le_one_iff _ _).mpr (hadj.2 j)
    omega
  · rw [Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fin]

-- ============================================================================
-- Section 3.1: Odd-Dimension Cyclic ↔ Negacyclic Box Isomorphism (`thm_B23_circ_negacyc_iso_odd_d`)
-- ============================================================================

/-- Alternating coordinate sign-flip `σ(x)_i = (-1)^i x_i` on `C₇^d`. -/
def altFlipFun (d : ℕ) (x : Fin d → Fin 7) : Fin d → Fin 7 :=
  fun i => if i.val % 2 = 0 then x i else -x i

def altFlipEquiv (d : ℕ) : (Fin d → Fin 7) ≃ (Fin d → Fin 7) where
  toFun := altFlipFun d
  invFun := altFlipFun d
  left_inv x := funext fun i => by dsimp only [altFlipFun]; split_ifs <;> simp
  right_inv x := funext fun i => by dsimp only [altFlipFun]; split_ifs <;> simp

/-- Alternating sign-flip is a graph automorphism of `C₇^d` in every dimension `d`. -/
def altFlipIso (d : ℕ) : (c7PowPi d) ≃g (c7PowPi d) where
  toEquiv := altFlipEquiv d
  map_rel_iff' := by
    intro x y
    simp only [c7PowPi, strongPowPi_adj]
    have hd : ∀ i : Fin d, c7Dist1 (altFlipEquiv d x i) (altFlipEquiv d y i) = c7Dist1 (x i) (y i) := by
      intro i; dsimp only [altFlipEquiv, Equiv.coe_fn_mk, altFlipFun]
      split_ifs
      · rfl
      · exact c7Dist1_neg _ _
    constructor
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne (by subst h; rfl), fun i => ?_⟩
      have hi := (c7Dist1_le_one_iff _ _).mpr (hall i)
      rw [hd i] at hi
      exact (c7Dist1_le_one_iff _ _).mp hi
    · rintro ⟨hne, hall⟩
      refine ⟨fun h => hne ((altFlipEquiv d).injective h), fun i => ?_⟩
      have hi := (c7Dist1_le_one_iff _ _).mpr (hall i)
      rw [← hd i] at hi
      exact (c7Dist1_le_one_iff _ _).mp hi

/-- Inverted cyclic shift `(-I) ∘ cycShift` (`(x₀,...,x_{d-1}) ↦ (-x_{d-1}, -x₀, ..., -x_{d-2})`). -/
def negCycShift (d : ℕ) (hd : 0 < d) (x : Fin d → Fin 7) : Fin d → Fin 7 :=
  fun i => -x ⟨(i.val + d - 1) % d, Nat.mod_lt _ hd⟩

/-- Negacyclic shift (`(x₀,...,x_{d-1}) ↦ (-x_{d-1}, x₀, ..., x_{d-2})`, generator of `Aut(W_{55555}) = Z₁₀`). -/
def negacycShift (d : ℕ) (hd : 0 < d) (x : Fin d → Fin 7) : Fin d → Fin 7 :=
  fun i => if h : i.val = 0 then -x ⟨d - 1, by omega⟩ else x ⟨i.val - 1, by omega⟩

/-- **Theorem (`thm_B23_circ_negacyc_iso_odd_d`):** For EVERY odd dimension `d` (e.g. `d = 3, 5, 7`),
the `B_d` graph automorphism `altFlipIso d` conjugates the inverted cyclic shift `(-I) ∘ cycShift`
identically to the negacyclic shift `negacycShift`, proving exact graph isomorphism between
centrally-symmetric cyclic and negacyclic sheared boxes (`W_{55555} ≅ cyc(0, 1, 6, 6, 3)`). -/
theorem thm_B23_circ_negacyc_iso_odd_d (d : ℕ) (hodd : d % 2 = 1) (x : Fin d → Fin 7) :
    altFlipIso d (negCycShift d (by omega) (altFlipIso d x)) = negacycShift d (by omega) x := by
  funext i
  dsimp only [altFlipIso, altFlipEquiv, RelIso.coe_fn_mk, Equiv.coe_fn_mk,
    altFlipFun, negCycShift, negacycShift]
  by_cases hi0 : i.val = 0
  · have heven : (d - 1) % 2 = 0 := by omega
    simp [hi0, heven]
  · have hmod : (i.val + d - 1) % d = i.val - 1 := by
      have h1 : i.val + d - 1 = d + (i.val - 1) := by omega
      rw [h1, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
    by_cases hp : i.val % 2 = 0
    · have hp' : (i.val - 1) % 2 ≠ 0 := by omega
      simp [hi0, hmod, hp, hp']
    · have hp' : (i.val - 1) % 2 = 0 := by omega
      simp [hi0, hmod, hp, hp']

-- ============================================================================
-- Section 3.2: Universal Sheared Double-Waveguide Averaging Bound (`thm_B23_double_waveguide_averaging_ub`)
-- ============================================================================

/-- **Theorem (`thm_B23_double_waveguide_averaging_ub`):** For ANY waveguide `W ⊆ (Fin d → ZMod 7)`
invariant under translation by a direction `t` with `v · t = 1` (e.g., any `v ∉ ⟨n⟩` on
`W = {p : n · p ∈ A}`), any band `B ⊆ ZMod 7`, and any independent set `S ⊆ W`: if every
`B`-double-waveguide slice `W ∩ {v · x ∈ B}` has independence number `≤ M`, then
`|B| · |S| ≤ 7 · M` (yielding `α(W) ≤ ⌊7 M / |B|⌋`, e.g., `b₂ = 31 ⇒ α(W) ≤ 108`, `b₂ ≤ 33 ⇒ α(W) ≤ 115`). -/
theorem thm_B23_double_waveguide_averaging_ub (d : ℕ)
    (W : Set (Fin d → Fin 7)) (t v : Fin d → Fin 7)
    (hW_shift : ∀ (c : Fin 7) (x : Fin d → Fin 7), x ∈ W → (fun i => x i + c * t i) ∈ W)
    (hvt : (∑ i : Fin d, v i * t i) = 1)
    (B : Finset (Fin 7)) (M : ℕ)
    (hslice_ub : ∀ S' : Finset (Fin d → Fin 7),
      (↑S' : Set (Fin d → Fin 7)) ⊆ W →
      (c7PowPi d).IsIndepSet (S' : Set (Fin d → Fin 7)) →
      (∀ x ∈ S', (∑ i : Fin d, v i * x i) ∈ B) →
      S'.card ≤ M)
    (S : Finset (Fin d → Fin 7)) (hSW : (↑S : Set (Fin d → Fin 7)) ⊆ W)
    (hS_ind : (c7PowPi d).IsIndepSet (S : Set (Fin d → Fin 7))) :
    B.card * S.card ≤ 7 * M := by
  let dot (x : Fin d → Fin 7) : Fin 7 := ∑ i : Fin d, v i * x i
  -- Step 1: Double-count pairs `(c, x) ∈ Fin 7 × S` with `dot x - c ∈ B`!
  have hsub_sub : ∀ a b : Fin 7, a - (a - b) = b := by decide
  have hmul_lin : ∀ a b c u : Fin 7, a * (b + (-c) * u) = a * b + (-c) * (a * u) := by decide
  have hadd_neg_one : ∀ a c : Fin 7, a + (-c) * 1 = a - c := by decide
  have hcnt_x : ∀ x : Fin d → Fin 7,
      (Finset.univ.filter fun c : Fin 7 => dot x - c ∈ B).card = B.card := by
    intro x
    let e : Fin 7 ≃ Fin 7 :=
      ⟨fun c => dot x - c, fun y => dot x - y, fun c => hsub_sub _ c, fun y => hsub_sub _ y⟩
    have himg : (Finset.univ.filter fun c : Fin 7 => dot x - c ∈ B).image e = B := by
      ext y; simp only [Finset.mem_image, Finset.mem_filter, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨c, hc, rfl⟩; exact hc
      · intro hy; exact ⟨dot x - y, by rw [hsub_sub]; exact hy, hsub_sub _ y⟩
    conv_rhs => rw [← himg]
    exact (Finset.card_image_of_injective _ e.injective).symm
  have hdouble : B.card * S.card =
      ∑ c : Fin 7, (S.filter fun x => dot x - c ∈ B).card := by
    calc B.card * S.card
        = ∑ x ∈ S, B.card := by simp [mul_comm]
      _ = ∑ x ∈ S, (Finset.univ.filter fun c : Fin 7 => dot x - c ∈ B).card := by
          refine Finset.sum_congr rfl fun x _ => (hcnt_x x).symm
      _ = ∑ x ∈ S, ∑ c : Fin 7, if dot x - c ∈ B then 1 else 0 := by
          refine Finset.sum_congr rfl fun x _ => Finset.card_filter _ _
      _ = ∑ c : Fin 7, ∑ x ∈ S, if dot x - c ∈ B then 1 else 0 := Finset.sum_comm
      _ = ∑ c : Fin 7, (S.filter fun x => dot x - c ∈ B).card := by
          refine Finset.sum_congr rfl fun c _ => (Finset.card_filter _ _).symm
  -- Step 2: For each `c : Fin 7`, shift `S_c` by `-c * t` into `W ∩ {dot x ∈ B}`!
  have hle_c : ∀ c : Fin 7, (S.filter fun x => dot x - c ∈ B).card ≤ M := by
    intro c
    let sh (x : Fin d → Fin 7) : Fin d → Fin 7 := fun i => x i + (-c) * t i
    have hsh_inj : Function.Injective sh := by
      intro x y h; funext i; exact add_right_cancel (congrFun h i)
    let S' := (S.filter fun x => dot x - c ∈ B).image sh
    have hcard : S'.card = (S.filter fun x => dot x - c ∈ B).card :=
      Finset.card_image_of_injective _ hsh_inj
    rw [← hcard]
    refine hslice_ub S' ?_ ?_ ?_
    · intro y hy
      rcases Finset.mem_image.mp hy with ⟨x, hx, rfl⟩
      exact hW_shift (-c) x (hSW (Finset.mem_filter.mp hx).1)
    · intro y1 hy1 y2 hy2 hne hadj
      rcases Finset.mem_image.mp hy1 with ⟨x1, hx1, rfl⟩
      rcases Finset.mem_image.mp hy2 with ⟨x2, hx2, rfl⟩
      have hxne : x1 ≠ x2 := fun h => hne (by rw [h])
      apply hS_ind (Finset.mem_filter.mp hx1).1 (Finset.mem_filter.mp hx2).1 hxne
      rw [c7PowPi, strongPowPi_adj] at hadj ⊢
      refine ⟨hxne, fun i => ?_⟩
      have hi := (c7Dist1_le_one_iff _ _).mpr (hadj.2 i)
      dsimp only [sh] at hi
      rw [c7Dist1_add_right] at hi
      exact (c7Dist1_le_one_iff _ _).mp hi
    · intro y hy
      rcases Finset.mem_image.mp hy with ⟨x, hx, rfl⟩
      have hdot : (∑ i : Fin d, v i * sh x i) = dot x - c := by
        dsimp only [dot, sh]
        have h1 : ∀ i : Fin d, v i * (x i + (-c) * t i) = v i * x i + (-c) * (v i * t i) :=
          fun i => hmul_lin (v i) (x i) c (t i)
        simp_rw [h1, Finset.sum_add_distrib, ← Finset.mul_sum, hvt]
        exact hadd_neg_one _ c
      rw [hdot]
      exact (Finset.mem_filter.mp hx).2
  rw [hdouble]
  calc ∑ c : Fin 7, (S.filter fun x => dot x - c ∈ B).card
      ≤ ∑ _c : Fin 7, M := Finset.sum_le_sum fun c _ => hle_c c
    _ = 7 * M := by simp

-- ============================================================================
-- Section 3.3: Strong-Product Clique-Cover Submultiplicativity (`bar_chi(G₁ ⊠ G₂) ≤ bar_chi(G₁) · bar_chi(G₂)`)
-- ============================================================================

/-- **Theorem (`thm_B23_strongProd_cliqueCover_submult`):** If `G₁` is covered by `k₁` cliques
and `G₂` is covered by `k₂` cliques, then `G₁ ⊠ G₂` is covered by `k₁ · k₂` cliques (hence every
independent set `S` in `G₁ ⊠ G₂` has `|S| ≤ k₁ · k₂`, e.g., `bar_chi(W_L ⊠ W_L) ≤ 35² = 1,225`). -/
theorem thm_B23_strongProd_cliqueCover_submult {V₁ V₂ : Type*}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂} {k₁ k₂ : ℕ}
    (f₁ : V₁ → Fin k₁) (hf₁ : ∀ u v : V₁, u ≠ v → f₁ u = f₁ v → G₁.Adj u v)
    (f₂ : V₂ → Fin k₂) (hf₂ : ∀ u v : V₂, u ≠ v → f₂ u = f₂ v → G₂.Adj u v) :
    ∃ f : V₁ × V₂ → Fin k₁ × Fin k₂,
      ∀ u v : V₁ × V₂, u ≠ v → f u = f v → (G₁ ⊠ G₂).Adj u v := by
  refine ⟨fun p => (f₁ p.1, f₂ p.2), fun u v hne heq => ?_⟩
  have h1 : f₁ u.1 = f₁ v.1 := congrArg Prod.fst heq
  have h2 : f₂ u.2 = f₂ v.2 := congrArg Prod.snd heq
  rw [strongProd_adj]
  refine ⟨hne, ?_, ?_⟩
  · by_cases hu1 : u.1 = v.1
    · exact Or.inl hu1
    · exact Or.inr (hf₁ u.1 v.1 hu1 h1)
  · by_cases hu2 : u.2 = v.2
    · exact Or.inl hu2
    · exact Or.inr (hf₂ u.2 v.2 hu2 h2)

-- ============================================================================
-- Section 4: Wedge D & Wedge A Stage 23 Cycle 1 Pure-Kernel Theorems
-- ============================================================================

/-- **Theorem D1 (`thm_D23_homogeneous_clique_dual`):** Exact homogeneous clique-dual quadratic
certification bound used for `Z4_H150_152_4D` (`theta, theta_clq, theta', theta'_clq`).
If `M ≥ 0` satisfies `M^2 ≤ t * M + s` with `t ≥ 0, s ≥ 0`, then:
(1) `M ≤ (t + √(t^2 + 4s)) / 2`, and
(2) for every `M₀ > 0` with `t + s / M₀ ≤ M₀`, we have `M ≤ M₀`. -/
theorem thm_D23_homogeneous_clique_dual {t s M : ℝ} (_ht : 0 ≤ t) (hs : 0 ≤ s) (_hM : 0 ≤ M)
    (hquad : M ^ 2 ≤ t * M + s) :
    M ≤ (t + Real.sqrt (t ^ 2 + 4 * s)) / 2 ∧
    ∀ M₀ : ℝ, 0 < M₀ → t + s / M₀ ≤ M₀ → M ≤ M₀ := by
  constructor
  · have hdisc : 0 ≤ t ^ 2 + 4 * s := by nlinarith
    have hsq : (2 * M - t) ^ 2 ≤ (Real.sqrt (t ^ 2 + 4 * s)) ^ 2 := by
      rw [Real.sq_sqrt hdisc]; nlinarith
    have hsqrt_nn : 0 ≤ Real.sqrt (t ^ 2 + 4 * s) := Real.sqrt_nonneg _
    nlinarith
  · intro M₀ hM₀ hle
    have hmul : t * M₀ + s ≤ M₀ ^ 2 := by
      have h1 := mul_le_mul_of_nonneg_right hle (le_of_lt hM₀)
      rw [add_mul, div_mul_cancel₀ _ (ne_of_gt hM₀)] at h1
      nlinarith
    by_contra hgt
    push Not at hgt
    have htM0 : t ≤ M₀ := by
      have : 0 ≤ s / M₀ := div_nonneg hs (le_of_lt hM₀)
      linarith
    nlinarith

/-- Symmetric pair `{c - h, c + h}` in an additive commutative group. -/
def symPair {G : Type*} [AddCommGroup G] [DecidableEq G] (h c : G) : Finset G :=
  {c - h, c + h}

/-- **Theorem D2 (`thm_D23_midpoint_fourier_real_sym`):** Midpoint-Fourier Reality Theorem
underlying the lossless `54,538 -> 20 real symmetric blocks` reduction of `Las₂(C₇^3)`.
On any additive commutative group `G` (e.g. `(ZMod p)^d` for odd `p`), if `F : Finset G → ℝ` is
translation-invariant and inversion-invariant, then the midpoint-indexed kernel
`K(a, b, c) := F({-h_a, h_a} ∪ {c - h_b, c + h_b})` satisfies both `K(a, b, c) = K(b, a, c)`
and `K(a, b, c) = K(a, b, -c)`. -/
theorem thm_D23_midpoint_fourier_real_sym {G : Type*} [AddCommGroup G] [DecidableEq G]
    (F : Finset G → ℝ)
    (htrans : ∀ (g : G) (S : Finset G), F (S.image (fun x => x + g)) = F S)
    (hinv : ∀ (S : Finset G), F (S.image (fun x => -x)) = F S)
    (h₁ h₂ c : G) :
    F (symPair h₁ 0 ∪ symPair h₂ c) = F (symPair h₂ 0 ∪ symPair h₁ c) ∧
    F (symPair h₁ 0 ∪ symPair h₂ c) = F (symPair h₁ 0 ∪ symPair h₂ (-c)) := by
  have himg_neg : ∀ h g : G, (symPair h g).image (fun x => -x) = symPair h (-g) := by
    intro h g
    ext x
    simp only [symPair, Finset.mem_image, Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro ⟨y, rfl | rfl, rfl⟩
      · right; abel
      · left; abel
    · rintro (rfl | rfl)
      · exact ⟨g + h, Or.inr rfl, by abel⟩
      · exact ⟨g - h, Or.inl rfl, by abel⟩
  have himg_add : ∀ h g t : G, (symPair h g).image (fun x => x + t) = symPair h (g + t) := by
    intro h g t
    ext x
    simp only [symPair, Finset.mem_image, Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro ⟨y, rfl | rfl, rfl⟩
      · left; abel
      · right; abel
    · rintro (rfl | rfl)
      · exact ⟨g - h, Or.inl rfl, by abel⟩
      · exact ⟨g + h, Or.inr rfl, by abel⟩
  have hflip : F (symPair h₁ 0 ∪ symPair h₂ c) = F (symPair h₁ 0 ∪ symPair h₂ (-c)) := by
    rw [← hinv (symPair h₁ 0 ∪ symPair h₂ c), Finset.image_union, himg_neg, himg_neg, neg_zero]
  refine ⟨?_, hflip⟩
  calc F (symPair h₁ 0 ∪ symPair h₂ c)
      = F ((symPair h₁ 0 ∪ symPair h₂ c).image (fun x => x + (-c))) := (htrans (-c) _).symm
    _ = F (symPair h₁ (-c) ∪ symPair h₂ 0) := by
        rw [Finset.image_union, himg_add, himg_add, zero_add, add_neg_cancel]
    _ = F (symPair h₂ 0 ∪ symPair h₁ (-c)) := by rw [Finset.union_comm]
    _ = F ((symPair h₂ 0 ∪ symPair h₁ (-c)).image (fun x => -x)) := (hinv _).symm
    _ = F (symPair h₂ 0 ∪ symPair h₁ c) := by
        rw [Finset.image_union, himg_neg, himg_neg, neg_zero, neg_neg]

/-- Corollary (`thm_D23_even_kernel_sine_zero`): For any even kernel `K(-c) = K(c)` on a finite
abelian group `G`, the imaginary discrete Fourier sine sum vanishes identically. -/
theorem thm_D23_even_kernel_sine_zero {G : Type*} [AddCommGroup G] [Fintype G]
    (K : G → ℝ) (heven : ∀ c : G, K (-c) = K c)
    (φ : G → ℝ) (hodd : ∀ c : G, φ (-c) = -φ c) :
    (∑ c : G, K c * Real.sin (φ c)) = 0 := by
  have hneg : (∑ c : G, K c * Real.sin (φ c)) = -(∑ c : G, K c * Real.sin (φ c)) := by
    let e : G ≃ G := Equiv.neg G
    calc (∑ c : G, K c * Real.sin (φ c))
        = ∑ c : G, K (-c) * Real.sin (φ (-c)) := (Equiv.sum_comp e (fun c => K c * Real.sin (φ c))).symm
      _ = ∑ c : G, -(K c * Real.sin (φ c)) := by
          refine Finset.sum_congr rfl fun c _ => ?_
          rw [heven c, hodd c, Real.sin_neg]; ring
      _ = -(∑ c : G, K c * Real.sin (φ c)) := Finset.sum_neg_distrib _
  linarith

/-- Cyclic bidiagonal `7 × 7` mode-1 matrix of a `C₇` edge-supported clique-3-tensor:
`(M v)_i = a_i * v_i + b_{i - 1} * v_{i - 1}`. -/
def c7BidiagMul (a b v : Fin 7 → ℝ) (i : Fin 7) : ℝ :=
  a i * v i + b (i - 1) * v (i - 1)

/-- **Theorem D3 (`thm_D23_C7_clique3tensor_mode1_rank_ge_6`):** Core algebraic engine of
`Thm D2-QF-CLIQUE-COLLAPSE`. For any nonzero edge weights `a, b : Fin 7 → ℝ`, the `7 × 7`
cyclic bidiagonal mode-1 matrix has kernel dimension `≤ 1` (hence rank `≥ 6`):
(1) any nullvector with `v 0 = 0` is identically zero,
(2) every pair of nullvectors `v, w` is linearly dependent (`v 0 * w i = w 0 * v i`), and
(3) a nontrivial nullvector exists iff `(∏ i, a i) + (∏ i, b i) = 0`. -/
theorem thm_D23_C7_clique3tensor_mode1_rank_ge_6 (a b : Fin 7 → ℝ)
    (ha : ∀ i, a i ≠ 0) (_hb : ∀ i, b i ≠ 0) :
    (∀ v : Fin 7 → ℝ, (∀ i, c7BidiagMul a b v i = 0) → v 0 = 0 → ∀ i, v i = 0) ∧
    (∀ v w : Fin 7 → ℝ, (∀ i, c7BidiagMul a b v i = 0) → (∀ i, c7BidiagMul a b w i = 0) →
      ∀ i, v 0 * w i = w 0 * v i) ∧
    ((∃ v : Fin 7 → ℝ, (∀ i, c7BidiagMul a b v i = 0) ∧ v ≠ 0) ↔
      (∏ i : Fin 7, a i) + (∏ i : Fin 7, b i) = 0) := by
  have hstep : ∀ (v : Fin 7 → ℝ) (hv : ∀ i, c7BidiagMul a b v i = 0) (i : Fin 7),
      a (i + 1) * v (i + 1) = -b i * v i := by
    intro v hv i
    have h := hv (i + 1)
    unfold c7BidiagMul at h
    have hsub : (i + 1) - 1 = i := by fin_cases i <;> decide
    rw [hsub] at h
    linarith
  have hzero : ∀ v : Fin 7 → ℝ, (∀ i, c7BidiagMul a b v i = 0) → v 0 = 0 → ∀ i, v i = 0 := by
    intro v hv h0
    have s0 : a 1 * v 1 = -b 0 * v 0 := hstep v hv 0
    have s1 : a 2 * v 2 = -b 1 * v 1 := hstep v hv 1
    have s2 : a 3 * v 3 = -b 2 * v 2 := hstep v hv 2
    have s3 : a 4 * v 4 = -b 3 * v 3 := hstep v hv 3
    have s4 : a 5 * v 5 = -b 4 * v 4 := hstep v hv 4
    have s5 : a 6 * v 6 = -b 5 * v 5 := hstep v hv 5
    have h1 : v 1 = 0 := (mul_eq_zero.mp (by rw [s0, h0, mul_zero])).resolve_left (ha 1)
    have h2 : v 2 = 0 := (mul_eq_zero.mp (by rw [s1, h1, mul_zero])).resolve_left (ha 2)
    have h3 : v 3 = 0 := (mul_eq_zero.mp (by rw [s2, h2, mul_zero])).resolve_left (ha 3)
    have h4 : v 4 = 0 := (mul_eq_zero.mp (by rw [s3, h3, mul_zero])).resolve_left (ha 4)
    have h5 : v 5 = 0 := (mul_eq_zero.mp (by rw [s4, h4, mul_zero])).resolve_left (ha 5)
    have h6 : v 6 = 0 := (mul_eq_zero.mp (by rw [s5, h5, mul_zero])).resolve_left (ha 6)
    intro i; fin_cases i <;> assumption
  have hdep : ∀ v w : Fin 7 → ℝ, (∀ i, c7BidiagMul a b v i = 0) → (∀ i, c7BidiagMul a b w i = 0) →
      ∀ i, v 0 * w i = w 0 * v i := by
    intro v w hv hw i
    let u : Fin 7 → ℝ := fun j => v 0 * w j - w 0 * v j
    have hu : ∀ j, c7BidiagMul a b u j = 0 := fun j => by
      have hjv := hv j; have hjw := hw j
      unfold c7BidiagMul at hjv hjw ⊢
      dsimp only [u]; linear_combination v 0 * hjw - w 0 * hjv
    have hu0 : u 0 = 0 := by dsimp only [u]; ring
    have hui := hzero u hu hu0 i
    dsimp only [u] at hui; linarith
  refine ⟨hzero, hdep, ?_⟩
  have hprod7 : ∀ f : Fin 7 → ℝ, (∏ i : Fin 7, f i) = f 0 * f 1 * f 2 * f 3 * f 4 * f 5 * f 6 := by
    intro f; simp [Fin.prod_univ_succ]; ring
  rw [hprod7 a, hprod7 b]
  constructor
  · rintro ⟨v, hv, hne⟩
    have hv0 : v 0 ≠ 0 := fun h0 => hne (funext (hzero v hv h0))
    have s0 : a 1 * v 1 = -b 0 * v 0 := hstep v hv 0
    have s1 : a 2 * v 2 = -b 1 * v 1 := hstep v hv 1
    have s2 : a 3 * v 3 = -b 2 * v 2 := hstep v hv 2
    have s3 : a 4 * v 4 = -b 3 * v 3 := hstep v hv 3
    have s4 : a 5 * v 5 = -b 4 * v 4 := hstep v hv 4
    have s5 : a 6 * v 6 = -b 5 * v 5 := hstep v hv 5
    have s6 : a 0 * v 0 = -b 6 * v 6 := hstep v hv 6
    have hmul : (a 0 * a 1 * a 2 * a 3 * a 4 * a 5 * a 6 + b 0 * b 1 * b 2 * b 3 * b 4 * b 5 * b 6) * v 0 = 0 := by
      have e1 : a 1 * v 1 = -b 0 * v 0 := s0
      have e2 : a 1 * a 2 * v 2 = b 0 * b 1 * v 0 := by linear_combination a 1 * s1 - b 1 * e1
      have e3 : a 1 * a 2 * a 3 * v 3 = -b 0 * b 1 * b 2 * v 0 := by linear_combination a 1 * a 2 * s2 - b 2 * e2
      have e4 : a 1 * a 2 * a 3 * a 4 * v 4 = b 0 * b 1 * b 2 * b 3 * v 0 := by linear_combination a 1 * a 2 * a 3 * s3 - b 3 * e3
      have e5 : a 1 * a 2 * a 3 * a 4 * a 5 * v 5 = -b 0 * b 1 * b 2 * b 3 * b 4 * v 0 := by linear_combination a 1 * a 2 * a 3 * a 4 * s4 - b 4 * e4
      have e6 : a 1 * a 2 * a 3 * a 4 * a 5 * a 6 * v 6 = b 0 * b 1 * b 2 * b 3 * b 4 * b 5 * v 0 := by linear_combination a 1 * a 2 * a 3 * a 4 * a 5 * s5 - b 5 * e5
      linear_combination a 1 * a 2 * a 3 * a 4 * a 5 * a 6 * s6 - b 6 * e6
    exact (mul_eq_zero.mp hmul).resolve_right hv0
  · intro hsum
    let v : Fin 7 → ℝ := ![
      1,
      -(b 0 / a 1),
      (b 0 * b 1) / (a 1 * a 2),
      -(b 0 * b 1 * b 2) / (a 1 * a 2 * a 3),
      (b 0 * b 1 * b 2 * b 3) / (a 1 * a 2 * a 3 * a 4),
      -(b 0 * b 1 * b 2 * b 3 * b 4) / (a 1 * a 2 * a 3 * a 4 * a 5),
      (b 0 * b 1 * b 2 * b 3 * b 4 * b 5) / (a 1 * a 2 * a 3 * a 4 * a 5 * a 6)
    ]
    have ha1 := ha 1; have ha2 := ha 2; have ha3 := ha 3
    have ha4 := ha 4; have ha5 := ha 5; have ha6 := ha 6
    refine ⟨v, ?_, fun h => by have := congrFun h 0; norm_num [v] at this⟩
    intro i
    fin_cases i
    · change a 0 * v 0 + b 6 * v 6 = 0
      simp only [v, Matrix.cons_val_zero, Matrix.cons_val, Fin.isValue]
      field_simp; linarith
    · change a 1 * v 1 + b 0 * v 0 = 0
      simp only [v, Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue]
      field_simp; ring
    · change a 2 * v 2 + b 1 * v 1 = 0
      simp only [v, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue]
      field_simp; ring
    · change a 3 * v 3 + b 2 * v 2 = 0
      simp only [v, Matrix.cons_val, Fin.isValue]
      field_simp; ring
    · change a 4 * v 4 + b 3 * v 3 = 0
      simp only [v, Matrix.cons_val, Fin.isValue]
      field_simp; ring
    · change a 5 * v 5 + b 4 * v 4 = 0
      simp only [v, Matrix.cons_val, Fin.isValue]
      field_simp; ring
    · change a 6 * v 6 + b 5 * v 5 = 0
      simp only [v, Matrix.cons_val, Fin.isValue]
      field_simp; ring

/-- **Theorem D4a (`thm_D23_galois_norm_1_plus_2alpha7`):** Exact Galois norm identity
`(1 + 2α₁)(1 + 2α₂)(1 + 2α₃) = -7` for the three conjugates of `α₇ = 1/(2 cos(π/7))`
(explaining why `ϑ^{(1)} ϑ^{(2)} ϑ^{(3)} = -49` and `𝔼[W_S^{(2)}] = |S| ((1 + 2α₂)/7)^d` explodes!). -/
theorem thm_D23_galois_norm_1_plus_2alpha7 :
    (1 + 2 * b7Root1) * (1 + 2 * b7Root2) * (1 + 2 * b7Root3) = -7 := by
  have h := evalZB7_norm_eq_prod (1, 2, 0)
  simp only [zb7Norm, evalZB7] at h
  norm_num at h
  linarith

/-- **Theorem D4b (`thm_D23_galois_W2_gt_one`):** For every nonempty finite nonnegative integer
sequence `(m_r)_{r=1}^d` (`∑ m_r ≥ 1`), the second Galois conjugate strictly exceeds `1`:
`∑_{r=1}^d m_r · α₂^r > 1`. -/
theorem thm_D23_galois_W2_gt_one {d : ℕ} (m : Fin d → ℕ) (hpos : 1 ≤ ∑ r : Fin d, m r) :
    (1 : ℝ) < ∑ r : Fin d, (m r : ℝ) * b7Root2 ^ (r.val + 1) := by
  have hr : (1 : ℝ) < b7Root2 := b7Root2_gt_one
  have hr_nn : (0 : ℝ) ≤ b7Root2 := by linarith
  have hex : ∃ r₀ : Fin d, 1 ≤ m r₀ := by
    by_contra hall
    push Not at hall
    have hz : (∑ r : Fin d, m r) = 0 := Finset.sum_eq_zero fun r _ => Nat.lt_one_iff.mp (hall r)
    omega
  rcases hex with ⟨r₀, hr₀⟩
  have hpow_gt : (1 : ℝ) < b7Root2 ^ (r₀.val + 1) := one_lt_pow₀ hr (Nat.succ_ne_zero r₀.val)
  have hterm : (1 : ℝ) < (m r₀ : ℝ) * b7Root2 ^ (r₀.val + 1) := by
    have hm1 : (1 : ℝ) ≤ (m r₀ : ℝ) := by exact_mod_cast hr₀
    nlinarith
  have hle : (m r₀ : ℝ) * b7Root2 ^ (r₀.val + 1) ≤ ∑ r : Fin d, (m r : ℝ) * b7Root2 ^ (r.val + 1) :=
    Finset.single_le_sum (f := fun r : Fin d => (m r : ℝ) * b7Root2 ^ (r.val + 1))
      (fun r _ => mul_nonneg (Nat.cast_nonneg _) (pow_nonneg hr_nn _)) (Finset.mem_univ r₀)
  linarith

/-- Optimal 1D Lovász kernel `K(x)` on `C₇`: `1` at `0`, `1/(2 cos(π/7))` at `±1`, `0` otherwise. -/
noncomputable def lovaszKernel1D (x : Fin 7) : ℝ :=
  if x = 0 then 1 else if x = 1 ∨ x = 6 then b7Root1 else 0

/-- **Theorem D5 (`thm_D23_Ud_lovasz_kernel`):** Exact 1D Kernel Theorem for `U_d|_{V \ N[0]}`
(`c₃ = 0`). The optimal Lovász product kernel `K^{⊗d}` simultaneously has:
(1) vanishing highest-frequency Fourier coefficient `K̂(±3) = 0` (`K ∈ U₁`), and
(2) identically zero restriction `K^{⊗d}(x) = 0` on ALL non-neighbors `x ∈ V \ N[0]` of `C₇^d`. -/
theorem thm_D23_Ud_lovasz_kernel :
    (∑ x : Fin 7, lovaszKernel1D x * Real.cos (6 * Real.pi * (x.val : ℝ) / 7)) = 0 ∧
    ∀ (d : ℕ) (x : Fin d → Fin 7), x ≠ (fun _ => 0) → ¬(c7PowPi d).Adj (fun _ => 0) x →
      (∏ i : Fin d, lovaszKernel1D (x i)) = 0 := by
  constructor
  · have h7 : ∀ f : Fin 7 → ℝ, (∑ x : Fin 7, f x) = f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 := by
      intro f; simp [Fin.sum_univ_succ]; ring
    rw [h7]
    simp only [lovaszKernel1D, Fin.isValue, ite_true, Fin.reduceEq, ite_false, or_true, or_false,
      Fin.val_zero, Fin.val_one, Nat.cast_zero, Nat.cast_one, mul_zero, zero_div, Real.cos_zero,
      one_mul, zero_mul, add_zero]
    have h6 : (6 : Fin 7).val = 6 := rfl
    rw [h6]
    have hcos1 : Real.cos (6 * Real.pi * 1 / 7) = -c7Real := by
      have : 6 * Real.pi * (1 : ℝ) / 7 = Real.pi - Real.pi / 7 := by ring
      rw [this, Real.cos_pi_sub]
    have hcos6 : Real.cos (6 * Real.pi * (6 : ℕ) / 7) = -c7Real := by
      have hper : 6 * Real.pi * ((6 : ℕ) : ℝ) / 7 = (Real.pi / 7 + Real.pi) + ((2 : ℤ) : ℝ) * (2 * Real.pi) := by
        push_cast; ring
      rw [hper, Real.cos_add_int_mul_two_pi, Real.cos_add_pi]
    rw [hcos1, hcos6, b7Root1_eq_inv]
    have hc : c7Real ≠ 0 := by linarith [c7Real_gt_three_fourths]
    field_simp; ring
  · intro d x hne hnadj
    have hex : ∃ i : Fin d, x i ≠ 0 ∧ x i ≠ 1 ∧ x i ≠ 6 := by
      by_contra hall
      push Not at hall
      apply hnadj
      rw [strongPowPi_adj]
      refine ⟨hne.symm, fun i => ?_⟩
      have hi := hall i
      by_cases h0 : x i = 0
      · left; exact h0.symm
      · right
        have h16 : x i = 1 ∨ x i = 6 := by
          by_cases h1 : x i = 1
          · exact Or.inl h1
          · exact Or.inr (hi h0 h1)
        rcases h16 with h1 | h6
        · rw [h1]; decide
        · rw [h6]; decide
    rcases hex with ⟨i, h0, h1, h6⟩
    apply Finset.prod_eq_zero (Finset.mem_univ i)
    simp [lovaszKernel1D, h0, h1, h6]

/-- **Theorem A1 (`thm_A23_orbit_quotient_lift`):** Exact weighted orbit-quotient lifting theorem
certifying all `8/8` Stage 23 Cycle 1 `Z₇ / Z₇×Z₂ / D₇×Z₂` orbit-quotient lifts (including
`W57(1,3,6,6,0,0,0)/Z₇ = 3,320` and `C₇^7/(D₇×Z₂) = 2,999`). If a family of orbits `orb : ι → Finset V`
is pairwise disjoint, each orbit is an independent set of `G`, and no edge of `G` joins vertices
from distinct orbits in `R`, then `R.biUnion orb` is an independent set of `G` of exact size
`∑ r ∈ R, (orb r).card`. -/
theorem thm_A23_orbit_quotient_lift {ι V : Type*} [DecidableEq ι] [DecidableEq V]
    (G : SimpleGraph V) (R : Finset ι) (orb : ι → Finset V)
    (hdisj : (R : Set ι).PairwiseDisjoint orb)
    (hind : ∀ r ∈ R, G.IsIndepSet (orb r : Set V))
    (hcross : ∀ r₁ ∈ R, ∀ r₂ ∈ R, r₁ ≠ r₂ → ∀ u ∈ orb r₁, ∀ v ∈ orb r₂, ¬G.Adj u v) :
    G.IsIndepSet ((R.biUnion orb : Finset V) : Set V) ∧
    (R.biUnion orb).card = ∑ r ∈ R, (orb r).card := by
  refine ⟨?_, Finset.card_biUnion hdisj⟩
  intro u hu v hv huv
  rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hu) with ⟨r₁, hr₁, hu₁⟩
  rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hv) with ⟨r₂, hr₂, hv₂⟩
  by_cases hrr : r₁ = r₂
  · subst hrr
    exact hind r₁ hr₁ hu₁ hv₂ huv
  · exact hcross r₁ hr₁ r₂ hr₂ hrr u hu₁ v hv₂

end ShannonC7.Stage23C1
