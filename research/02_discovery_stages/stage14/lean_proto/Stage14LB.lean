import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Decimal
import ShannonC7.ContinuousTorusAndCatalytic
import ShannonC7.Pow8Lower
import ShannonC7.LinearPrimeCayley
import ShannonC7.Wave26Lower

/-!
# Stage 14 Top-Down Lower-Bound Skeleton (`Stage14LB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Implements the Alpöge–Claude
top-down reduction (`Target_LB <- Main_Lemma <- Sub-Theorems A, B, C`) for Stage 14 Chain 1:
- **Prime-$p$ Fibonacci-Convergent (`[13, 8]_7` / `[23, 14]_7`) & Nonlinear `D₇`-Sheared Fiber Gauge:**
  Formalizes `FiberGaugeCode m r` (and its singleton specialization `SwitchedAffineCode m r`,
  covering `A u + s u` over `(ZMod 7)^m` as well as non-function fiber gauges `τ_u(F(u)) + Q(u)`),
  proves full independence & exact cardinality soundness (zero `sorry`) via `strongPowPiAppendIso`,
  connects `ContinuousTorusAndCatalytic.continuous_torus7_packing_le_indepNum` and `Wave26Lower`
  (`3258840066218353 / 10^15`), and isolates the single load-bearing open lemma
  `subthm_C_prime_fiber_witness`.
-/

namespace Stage14Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: General Nonlinear `FiberGaugeCode` & Soundness (Zero `sorry`) -/

/-- A non-`baseR5`, non-periodic fiber-gauge packing in `C₇^⊠(m + r)`:
each base vector `u : Fin m → ZMod 7` carries an independent fiber `fiber u ⊆ (Fin r → ZMod 7)`
(covering both multi-coord switched codes `A u + s u` and non-function `D₇`-sheared gauges
`τ_u(F(u)) + Q(u)`), with pairwise non-edge separation across all close base vectors `u₁, u₂`. -/
structure FiberGaugeCode (m r : ℕ) where
  fiber : (Fin m → ZMod 7) → Finset (Fin r → ZMod 7)
  fiber_indep : ∀ u : Fin m → ZMod 7,
    (strongPowPi C7 r).IsIndepSet ((fiber u : Finset (Fin r → ZMod 7)) : Set (Fin r → ZMod 7))
  cross_sep : ∀ u₁ u₂ : Fin m → ZMod 7, u₁ ≠ u₂ → (strongPowPi C7 m).Adj u₁ u₂ →
    ∀ v₁ ∈ fiber u₁, ∀ v₂ ∈ fiber u₂,
      ∃ j : Fin r, v₁ j ≠ v₂ j ∧ ¬ C7.Adj (v₁ j) (v₂ j)

/-- Product-pair Finset inside `(Fin m → ZMod 7) × (Fin r → ZMod 7)` realized by a `FiberGaugeCode`. -/
noncomputable def FiberGaugeCode.prodSet {m r : ℕ} (code : FiberGaugeCode m r) :
    Finset ((Fin m → ZMod 7) × (Fin r → ZMod 7)) :=
  by
    classical
    exact Finset.univ.biUnion fun u => (code.fiber u).map
      ⟨fun v => (u, v), fun _ _ h => (Prod.ext_iff.mp h).2⟩

theorem FiberGaugeCode.mem_prodSet {m r : ℕ} (code : FiberGaugeCode m r)
    (u : Fin m → ZMod 7) (v : Fin r → ZMod 7) :
    (u, v) ∈ code.prodSet ↔ v ∈ code.fiber u := by
  classical
  simp [FiberGaugeCode.prodSet]

theorem FiberGaugeCode.prodSet_card {m r : ℕ} (code : FiberGaugeCode m r) :
    code.prodSet.card = ∑ u : Fin m → ZMod 7, (code.fiber u).card := by
  classical
  unfold FiberGaugeCode.prodSet
  rw [Finset.card_biUnion]
  · refine Finset.sum_congr rfl fun u _ => Finset.card_map _
  · intro u₁ _ u₂ _ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro ⟨u, v⟩ h₁ h₂
    simp only [Finset.mem_map, Function.Embedding.coeFn_mk] at h₁ h₂
    rcases h₁ with ⟨_, _, h1eq⟩
    rcases h₂ with ⟨_, _, h2eq⟩
    exact hne (by
      have a1 : u₁ = u := congrArg Prod.fst h1eq
      have a2 : u₂ = u := congrArg Prod.fst h2eq
      exact a1.trans a2.symm)

theorem FiberGaugeCode.prodSet_isIndepSet {m r : ℕ} (code : FiberGaugeCode m r) :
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

/-- Exact `Finset` cardinality lower bound on `α(C₇^⊠(m+r))` for any `FiberGaugeCode m r`
(Zero `sorry`). -/
theorem FiberGaugeCode.card_le_indepNum {m r : ℕ} (code : FiberGaugeCode m r) :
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

/-- Specialization of `FiberGaugeCode` to a nonlinearly switched affine code `u ↦ A u + s u`
over a subset `active ⊆ (Fin m → ZMod 7)` (targeting `[13, 8]_7` / `[23, 14]_7` `Path B1`). -/
structure SwitchedAffineCode (m r : ℕ) where
  A : (Fin m → ZMod 7) →ₗ[ZMod 7] (Fin r → ZMod 7)
  s : (Fin m → ZMod 7) → (Fin r → ZMod 7)
  active : Finset (Fin m → ZMod 7)
  switched_sep : ∀ u₁ ∈ active, ∀ u₂ ∈ active, u₁ ≠ u₂ →
    (strongPowPi C7 m).Adj u₁ u₂ →
    ∃ j : Fin r, (A u₁ + s u₁) j ≠ (A u₂ + s u₂) j ∧ ¬ C7.Adj ((A u₁ + s u₁) j) ((A u₂ + s u₂) j)

noncomputable def SwitchedAffineCode.toFiberGaugeCode {m r : ℕ}
    (sw : SwitchedAffineCode m r) : FiberGaugeCode m r where
  fiber u := by
    classical
    exact if u ∈ sw.active then {sw.A u + sw.s u} else ∅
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
    by_cases h1 : u₁ ∈ sw.active <;> by_cases h2 : u₂ ∈ sw.active <;>
      simp [h1, h2] at hv₁ hv₂
    subst hv₁ hv₂
    exact sw.switched_sep u₁ h1 u₂ h2 hu hUadj

/-! ## Section 2: Sub-Theorems A & B (Certified Ground Truth & Bridges — Zero `sorry`) -/

/-- **Sub-Theorem A (Certified Wave 26 Baseline, Continuous Torus & Linear Prime-Cayley Bound):**
Locks the exact benchmark `3258840066218353 / 10^15 ≤ Θ(C₇)` (`Wave26Lower`), the continuous
torus packing equivalence (`ContinuousTorusAndCatalytic`), and the linear degree cap (`LinearPrimeCayley`). -/
theorem subthm_A_lb_certified_bridges :
    ((c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)) ∧
    (∀ {d : ℕ} {S : Finset (Fin d → ℝ)}, Torus7Packing S →
      S.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum) :=
  ⟨shannon_capacity_c7_lower_w26, fun hS => continuous_torus7_packing_le_indepNum hS⟩

/-- Strict real lower-bound helper from `num ^ d < den ^ d * N` (Zero `sorry`). -/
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

/-- **Sub-Theorem B (Soundness of `FiberGaugeCode` & `Torus7Packing` Improvements — Zero `sorry`):**
Any `FiberGaugeCode m r` (or `Torus7Packing S`) beating `Wave26^d` strictly lifts `Θ(C₇)` above
`Wave26Lower`. -/
theorem subthm_B_beats_w26_of_fiberGauge {m r : ℕ} (hmr : 0 < m + r)
    (code : FiberGaugeCode m r)
    (hbeat : c7_lower_num_w26 ^ (m + r) <
      c7_lower_den_w26 ^ (m + r) * (∑ u : Fin m → ZMod 7, (code.fiber u).card)) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hmr (by decide) code.card_le_indepNum hbeat

theorem subthm_B_beats_w26_of_torusPacking {d : ℕ} (hd : 0 < d)
    {S : Finset (Fin d → ℝ)} (hS : Torus7Packing S)
    (hbeat : c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * S.card) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hd (by decide)
    (continuous_torus7_packing_le_indepNum hS) hbeat

/-! ## Section 3: Sub-Theorem C (Single Load-Bearing `sorry`) & Target Theorem -/

/-- **Sub-Theorem C (Single Open `sorry` — Prime-$p$ Fibonacci / `D₇`-Fiber Existence Gate):**
Existence of a prime dimension `p ≥ 7` (e.g. `p = 13, m = 8`, `∑ |fiber| ≥ 4,675,410`, or
`p = 23, m = 14`, or `D₇`-sheared fiber gauge at `p = 7, 11, 13`) realizing a valid
`FiberGaugeCode m (p - m)` strictly above `Wave26^p`. -/
theorem subthm_C_prime_fiber_witness :
    ∃ p m : ℕ, p.Prime ∧ 7 ≤ p ∧ m ≤ p ∧
      ∃ code : FiberGaugeCode m (p - m),
        c7_lower_num_w26 ^ p <
          c7_lower_den_w26 ^ p * (∑ u : Fin m → ZMod 7, (code.fiber u).card) := by
  sorry

/-- **Target `T_LB` (Zero `sorry` modulo `subthm_C_prime_fiber_witness`):**
Strictly improves the certified lower bound `Wave26Lower` on `Θ(C₇)`. -/
theorem target_LB_beats_Wave26 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_C_prime_fiber_witness with ⟨p, m, hp_prime, hp7, hm, code, hbeat⟩
  have hm_add : m + (p - m) = p := Nat.add_sub_of_le hm
  have hp_pos : 0 < m + (p - m) := by omega
  have hbeat' : c7_lower_num_w26 ^ (m + (p - m)) <
      c7_lower_den_w26 ^ (m + (p - m)) * ∑ u : Fin m → ZMod 7, (code.fiber u).card := by
    simpa [hm_add] using hbeat
  exact subthm_B_beats_w26_of_fiberGauge hp_pos code hbeat'

end Stage14Proto
