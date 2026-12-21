import Mathlib

/-!
# Finite Gibbs / Kullback–Leibler inequalities and the anti-blocking functional

This module proves, from `Mathlib` only, elementary finite information-theoretic
inequalities relevant to the entropy functional
`F_C(G, P) = min_{b in C(G)} ∑_v P_v log (1 / b_v)` of
Csiszár–Körner–Lovász–Marton–Simonyi (1990):

* wrappers for the two standard real-log inequalities `log x ≤ x - 1` and
  `1 - 1/x ≤ log x` on `x > 0`;
* nonnegativity of the finite Kullback–Leibler divergence
  `klDiv p q = ∑ i, p i * log (p i / q i)` for strictly positive probabilities,
  together with the quantitative sub-probability bound
  `klDiv p q ≥ 1 - ∑ i, q i`;
* the entropy decomposition
  `∑ i, P i * log (1 / a i) = klDiv P a + entropy P`; and
* nonnegativity (and the sharper entropy lower bound) of the spectral
  anti-blocking functional for any strictly positive sub-probability vector `a`
  with `∑ i, a i ≤ 1` and probability vector `P`.

No boundary conventions for `Real.log` at zero are used in the main theorems:
all entries of the relevant vectors are assumed strictly positive.  The
two-point Bernoulli formula is also included.
-/

open scoped BigOperators

namespace GibbsKL

/-! ## Elementary real-log inequalities -/

/-- Wrapper for `Real.log_le_sub_one_of_pos`: for `x > 0`, `log x ≤ x - 1`. -/
theorem log_le_sub_one {x : ℝ} (hx : 0 < x) : Real.log x ≤ x - 1 :=
  Real.log_le_sub_one_of_pos hx

/-- Wrapper for `Real.one_sub_inv_le_log_of_pos`: for `x > 0`,
`1 - 1 / x ≤ log x`. -/
theorem one_sub_inv_le_log {x : ℝ} (hx : 0 < x) : 1 - 1 / x ≤ Real.log x := by
  simpa [one_div] using Real.one_sub_inv_le_log_of_pos hx

/-! ## Finite Kullback–Leibler divergence -/

/-- The finite Kullback–Leibler divergence
`klDiv p q = ∑ i, p i * log (p i / q i)`. -/
noncomputable def klDiv {ι : Type*} [Fintype ι] (p q : ι → ℝ) : ℝ :=
  ∑ i, p i * Real.log (p i / q i)

/-- Termwise Gibbs inequality: for `p i > 0` and `q i > 0`,
`p i - q i ≤ p i * log (p i / q i)`. -/
theorem sub_le_mul_log_div {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    p - q ≤ p * Real.log (p / q) := by
  have hqp : 0 < q / p := div_pos hq hp
  have hlog := log_le_sub_one hqp
  have hmul := mul_le_mul_of_nonneg_left hlog (le_of_lt hp)
  have hrewrite : p * Real.log (q / p) = -(p * Real.log (p / q)) := by
    rw [Real.log_div hq.ne' hp.ne', Real.log_div hp.ne' hq.ne']
    ring
  have hbound : p * Real.log (q / p) ≤ q - p := by
    have hsimp : p * (q / p - 1) = q - p := by
      field_simp [hp.ne']
    linarith
  linarith

/-- Quantitative Gibbs inequality: if `p` is a strictly positive probability
vector and `q` is strictly positive, then
`1 - ∑ i, q i ≤ klDiv p q`.  In particular, if `q` is a sub-probability
(`∑ i, q i ≤ 1`), then `0 ≤ klDiv p q`. -/
theorem klDiv_ge_one_sub_sum {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i) (hp_sum : ∑ i, p i = 1) :
    1 - ∑ i, q i ≤ klDiv p q := by
  have hterm : ∀ i ∈ (Finset.univ : Finset ι), p i - q i ≤ p i * Real.log (p i / q i) :=
    fun i _ => sub_le_mul_log_div (hp i) (hq i)
  have hsum := Finset.sum_le_sum hterm
  rw [Finset.sum_sub_distrib, hp_sum] at hsum
  exact hsum

/-- Finite Gibbs inequality (Kullback–Leibler nonnegativity): for strictly
positive probability vectors `p` and `q` on a finite type, `klDiv p q ≥ 0`. -/
theorem klDiv_nonneg {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (hp_sum : ∑ i, p i = 1) (hq_sum : ∑ i, q i = 1) :
    0 ≤ klDiv p q := by
  have h := klDiv_ge_one_sub_sum p q hp hq hp_sum
  rw [hq_sum, sub_self] at h
  exact h

/-- The divergence of a strictly positive probability vector from itself is
zero. -/
theorem klDiv_self {ι : Type*} [Fintype ι] (p : ι → ℝ) (hp : ∀ i, 0 < p i) :
    klDiv p p = 0 := by
  unfold klDiv
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [div_self (hp i).ne', Real.log_one, mul_zero]

/-! ## Entropy and the anti-blocking spectral functional -/

/-- The Shannon entropy in nats, `H(p) = -∑ i, p i * log (p i)`. -/
noncomputable def entropy {ι : Type*} [Fintype ι] (p : ι → ℝ) : ℝ :=
  -∑ i, p i * Real.log (p i)

/-- The entropy functional `∑ i, P i * log (1 / a i)`.  When `a` ranges over a
nonempty convex anti-blocking family `C(G) ⊆ STAB(G)^∘` and `P` is a
probability vector, its minimum is the Csiszár–Körner–Lovász–Marton–Simonyi
spectral bound `F_C(G, P)`. -/
noncomputable def spectralFunctional {ι : Type*} [Fintype ι] (P a : ι → ℝ) : ℝ :=
  ∑ i, P i * Real.log (1 / a i)

/-- Entropy is nonnegative for a strictly positive probability vector on a
finite type. -/
theorem entropy_nonneg {ι : Type*} [Fintype ι] (p : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hp_sum : ∑ i, p i = 1) :
    0 ≤ entropy p := by
  unfold entropy
  rw [neg_nonneg]
  refine Finset.sum_nonpos fun i _ => ?_
  have hle : p i ≤ 1 := by
    calc p i ≤ ∑ j, p j :=
          Finset.single_le_sum (fun j _ => (hp j).le) (Finset.mem_univ i)
      _ = 1 := hp_sum
  exact mul_nonpos_of_nonneg_of_nonpos (le_of_lt (hp i))
    (Real.log_nonpos (le_of_lt (hp i)) hle)

/-- Decomposition of the spectral entropy functional:
`∑ i, P i * log (1 / a i) = klDiv P a + entropy P`. -/
theorem spectralFunctional_eq_klDiv_add_entropy {ι : Type*} [Fintype ι]
    (P a : ι → ℝ) (hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i) :
    spectralFunctional P a = klDiv P a + entropy P := by
  unfold spectralFunctional klDiv entropy
  rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hPi : P i ≠ 0 := (hP i).ne'
  have hai : a i ≠ 0 := (ha i).ne'
  rw [Real.log_div one_ne_zero hai, Real.log_one, zero_sub,
    Real.log_div hPi hai]
  ring

/-- Sharper anti-blocking lower bound: for a strictly positive probability
vector `P` and a strictly positive vector `a`,
`entropy P + (1 - ∑ i, a i) ≤ ∑ i, P i * log (1 / a i)`. -/
theorem spectralFunctional_ge_entropy_add_one_sub_sum {ι : Type*} [Fintype ι]
    (P a : ι → ℝ) (hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i)
    (hP_sum : ∑ i, P i = 1) :
    entropy P + (1 - ∑ i, a i) ≤ spectralFunctional P a := by
  rw [spectralFunctional_eq_klDiv_add_entropy P a hP ha]
  have hkl := klDiv_ge_one_sub_sum P a hP ha hP_sum
  linarith

/-- For a strictly positive sub-probability vector `a` (`∑ i, a i ≤ 1`) and a
strictly positive probability vector `P`,
`entropy P ≤ ∑ i, P i * log (1 / a i)`; in particular the entropy functional
is nonnegative. -/
theorem spectralFunctional_ge_entropy {ι : Type*} [Fintype ι]
    (P a : ι → ℝ) (hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i)
    (hP_sum : ∑ i, P i = 1) (ha_sum : ∑ i, a i ≤ 1) :
    entropy P ≤ spectralFunctional P a := by
  have h := spectralFunctional_ge_entropy_add_one_sub_sum P a hP ha hP_sum
  have hnonneg : 0 ≤ 1 - ∑ i, a i := by linarith
  linarith

/-- Nonnegativity of the anti-blocking entropy functional: for
`a i > 0`, `∑ i, a i ≤ 1`, and a strictly positive probability vector `P`,
`0 ≤ ∑ i, P i * log (1 / a i)`. -/
theorem spectralFunctional_nonneg {ι : Type*} [Fintype ι]
    (P a : ι → ℝ) (hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i)
    (hP_sum : ∑ i, P i = 1) (ha_sum : ∑ i, a i ≤ 1) :
    0 ≤ spectralFunctional P a :=
  le_trans (entropy_nonneg P hP hP_sum)
    (spectralFunctional_ge_entropy P a hP ha hP_sum ha_sum)

/-! ## Two-point Bernoulli Kullback–Leibler formula -/

/-- The Bernoullli law on `Fin 2` with success probability `p`. -/
def bernoulli (p : ℝ) : Fin 2 → ℝ := fun i => if i = 0 then p else 1 - p

/-- The two-point Kullback–Leibler formula. -/
theorem klDiv_bernoulli (p q : ℝ) :
    klDiv (bernoulli p) (bernoulli q) =
      p * Real.log (p / q) + (1 - p) * Real.log ((1 - p) / (1 - q)) := by
  simp [klDiv, bernoulli, Fin.sum_univ_two]

/-- Nonnegativity of the two-point Bernoulli KL divergence for
`0 < p, q < 1`. -/
theorem klDiv_bernoulli_nonneg {p q : ℝ}
    (hp0 : 0 < p) (hp1 : p < 1) (hq0 : 0 < q) (hq1 : q < 1) :
    0 ≤ p * Real.log (p / q) + (1 - p) * Real.log ((1 - p) / (1 - q)) := by
  rw [← klDiv_bernoulli p q]
  apply klDiv_nonneg
  · intro i
    fin_cases i <;> simp [bernoulli, hp0, sub_pos.mpr hp1]
  · intro i
    fin_cases i <;> simp [bernoulli, hq0, sub_pos.mpr hq1]
  · simp [bernoulli, Fin.sum_univ_two]
  · simp [bernoulli, Fin.sum_univ_two]

#print axioms GibbsKL.log_le_sub_one
#print axioms GibbsKL.one_sub_inv_le_log
#print axioms GibbsKL.klDiv_ge_one_sub_sum
#print axioms GibbsKL.klDiv_nonneg
#print axioms GibbsKL.entropy_nonneg
#print axioms GibbsKL.spectralFunctional_eq_klDiv_add_entropy
#print axioms GibbsKL.spectralFunctional_ge_entropy_add_one_sub_sum
#print axioms GibbsKL.spectralFunctional_nonneg
#print axioms GibbsKL.klDiv_bernoulli
#print axioms GibbsKL.klDiv_bernoulli_nonneg

end GibbsKL
