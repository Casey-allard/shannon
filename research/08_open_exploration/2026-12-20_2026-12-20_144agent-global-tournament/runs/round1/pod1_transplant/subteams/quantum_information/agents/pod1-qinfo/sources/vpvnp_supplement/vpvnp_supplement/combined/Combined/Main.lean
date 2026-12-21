/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Bridge.CaseOne
import Explicit.Thresholds

/-!
# OpenAI's spectral flats and Anthropic's explicit flat-case lower bounds, in one environment

All five theorems are checked by the kernel in one environment (Lean 4.34.1, Mathlib d13f23b): OpenAI's
definitions (`OAI/`, verbatim), Anthropic's development (`Nc/`, `Ov/`, `Paper/`, `NS1/`, ported, see
`PORTING.md`), the bridge `Bridge.caseOne_of_flats` and the explicit thresholds `Explicit.*`. Each theorem is
the bridge followed by the explicit-threshold theorem. The hypothesis `hflat` is OpenAI's statement that there are
spectral flats over `K` in every dimension; `cluster_step/Combined/Final.lean` discharges it with OpenAI's
`prime_flats`.

* T1 `perm_explicit`: the permanent, threshold `2 ^ 43200`.
* T2 `hc_explicit`: the Hamiltonian cycle polynomial, threshold `2 ^ 15901400`.
* T3 `perm_approx_explicit`, T4 `hc_approx_explicit`: the same for approximating circuits.
* T5 `flat_of_flats`: Anthropic's flat hypothesis `Paper.Flat K`.
-/

namespace Combined

/-- T5. OpenAI's spectral flats in every dimension give Anthropic's flat hypothesis. -/
theorem flat_of_flats (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    Paper.Flat K :=
  Bridge.caseOne_of_flats K hflat

/-- T1. The permanent: circuits for `genPerm K m` have more than `2 ^ ((log₂ m) ^ (4/3) / 1600 ^ 2)` gates
for every `m ≥ 2 ^ 43200`. -/
theorem perm_explicit (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d)
    (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Nc.Computes (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  Explicit.thm_flat_rate_explicit (flat_of_flats K hflat) h2

/-- T2. The Hamiltonian cycle polynomial, threshold `2 ^ 15901400`. -/
theorem hc_explicit (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Nc.Computes (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  Explicit.flat_rate_hc_explicit (flat_of_flats K hflat)

/-- T3. T1 for approximating circuits. -/
theorem perm_approx_explicit (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d)
    (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Nc.Approximates (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  Explicit.thm_flat_rate_approx_explicit (flat_of_flats K hflat) h2

/-- T4. T2 for approximating circuits. -/
theorem hc_approx_explicit (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Nc.Approximates (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  Explicit.flat_rate_hc_approx_explicit (flat_of_flats K hflat)

end Combined
