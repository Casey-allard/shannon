/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.

For the cluster step only; it is not built in `combined/` (it needs the 18,768-module cone of
`OAI.Hierarchy.PrimeFlats` and `OAI.Hierarchy.PaperBounds`). Inside a copy of openai/math `lean/` (commit 3344da5),
for instance the tree already built for e10_bridge (job 943519):
  1. copy from `combined/` next to `OAI/`, at the same relative paths:
       Nc/      (236 files)
       Ov/      (11 files)
       NS1/     (29 files)
       Paper/   (43 files)
       Explicit/Thresholds.lean
       Bridge/CaseOne.lean
       Combined/Main.lean
       Combined/AllSizes.lean
     and this file to `Combined/Final.lean`. (`OAI/` is not copied: the 93 vendored OpenAI files of `combined/` are
     byte-identical to the ones in the tree.) If the tree already contains the 17-module `Nc/`, `Ov/`, `Paper/` of
     e10_bridge, replace those directories by the ones of `combined/` (a superset; the 17 files are unchanged).
  2. add to `lakefile.lean` (replacing the four entries of the e10_bridge step, if present):
       lean_lib Ov where
         globs := #[`Ov.+]
       lean_lib NS1 where
         globs := #[`NS1.+]
       lean_lib Nc where
         globs := #[`Nc.+]
       lean_lib Paper where
         globs := #[`Paper.+]
       lean_lib Explicit where
         roots := #[`Explicit.Thresholds]
       lean_lib Bridge where
         roots := #[`Bridge.CaseOne]
       lean_lib Combined where
         roots := #[`Combined.Main, `Combined.AllSizes, `Combined.Final]
  3. `lake build Combined` (after the cone of `OAI.Hierarchy.PrimeFlats` is built). Extra work over the OpenAI
     cone: the 320 Anthropic and Explicit modules, `Bridge.CaseOne`, `Combined.Main`, `Combined.AllSizes`,
     `Combined.Final` (about
     20 minutes on 10 cores locally for the 320 modules).
  4. `lake env lean Combined/Final.lean` prints the axioms below.
-/
import Combined.Main
import Combined.AllSizes
import OAI.Hierarchy.PrimeFlats
import OAI.Hierarchy.PaperBounds

namespace Combined

/-- OpenAI's spectral flats over every field in every dimension (`prime_flats` and its extension
`UnboundedPrimeFieldFlats.all_dimensions`). -/
theorem flats_every_field (K : Type) [Field K] : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d :=
  OAI.Hierarchy.UnboundedPrimeFieldFlats.all_dimensions OAI.Hierarchy.prime_flats K

/-- T5 without hypothesis: Anthropic's flat hypothesis over every field. -/
theorem flat_every_field (K : Type) [Field K] : Paper.Flat K :=
  flat_of_flats K (flats_every_field K)

/-- T1 without `hflat`: the permanent, threshold `2 ^ 43200`. -/
theorem perm_explicit_every_field (K : Type) [Field K] (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Nc.Computes (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  perm_explicit K (flats_every_field K) h2

/-- T2 without `hflat`: the Hamiltonian cycle polynomial, threshold `2 ^ 15901400`. -/
theorem hc_explicit_every_field (K : Type) [Field K] :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Nc.Computes (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  hc_explicit K (flats_every_field K)

/-- T3 without `hflat`: T1 for approximating circuits. -/
theorem perm_approx_explicit_every_field (K : Type) [Field K] (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Nc.Approximates (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  perm_approx_explicit K (flats_every_field K) h2

/-- T4 without `hflat`: T2 for approximating circuits. -/
theorem hc_approx_explicit_every_field (K : Type) [Field K] :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Nc.Approximates (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  hc_approx_explicit K (flats_every_field K)

/-- A1 without `hflat`: the permanent, every `m ≥ 2`. -/
theorem perm_all_every_field (K : Type) [Field K] (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2, ∀ s, Nc.Computes (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  perm_all K (flats_every_field K) h2

/-- A2 without `hflat`: the Hamiltonian cycle polynomial, every `m ≥ 2`. -/
theorem hc_all_every_field (K : Type) [Field K] :
    ∀ m ≥ 2, ∀ s, Nc.Computes (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  hc_all K (flats_every_field K)

/-- A3 without `hflat`: the permanent, approximating circuits, every `m ≥ 2`. -/
theorem perm_approx_all_every_field (K : Type) [Field K] (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2, ∀ s, Nc.Approximates (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  perm_approx_all K (flats_every_field K) h2

/-- A3 without `hflat`: the Hamiltonian cycle polynomial, approximating circuits, every `m ≥ 2`. -/
theorem hc_approx_all_every_field (K : Type) [Field K] :
    ∀ m ≥ 2, ∀ s, Nc.Approximates (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s :=
  hc_approx_all K (flats_every_field K)

end Combined

set_option pp.fullNames true
set_option pp.numericTypes true

#check @Combined.perm_explicit_every_field
#check @Combined.hc_explicit_every_field
#check @Combined.perm_approx_explicit_every_field
#check @Combined.hc_approx_explicit_every_field
#check @Combined.flat_every_field
#check @Combined.perm_all_every_field
#check @Combined.hc_all_every_field
#check @Combined.perm_approx_all_every_field
#check @Combined.hc_approx_all_every_field

#print axioms Combined.perm_explicit_every_field
#print axioms Combined.hc_explicit_every_field
#print axioms Combined.perm_approx_explicit_every_field
#print axioms Combined.hc_approx_explicit_every_field
#print axioms Combined.flat_every_field
#print axioms Combined.perm_all_every_field
#print axioms Combined.hc_all_every_field
#print axioms Combined.perm_approx_all_every_field
#print axioms Combined.hc_approx_all_every_field
