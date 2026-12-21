/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.

For the cluster step only; it is not built in e10_bridge (it needs the 18,768-module cone of
`OAI.Hierarchy.PrimeFlats`). Inside a copy of openai/math `lean/` (commit 3344da5):
  1. copy the directories `Nc/`, `Ov/`, `Paper/` and `Bridge/` of e10_bridge (the ported Anthropic files and the
     bridge) next to `OAI/`, and this file to `Bridge/FlatEveryField.lean`;
  2. add to `lakefile.lean`:
       lean_lib Ov where
         roots := #[`Ov.Core.Tensor]
         globs := #[`Ov.+]
       lean_lib Nc where
         roots := #[`Nc.Flag.Cases]
         globs := #[`Nc.+]
       lean_lib Paper where
         roots := #[`Paper.Tensors]
         globs := #[`Paper.+]
       lean_lib Bridge where
         roots := #[`Bridge.FlatEveryField]
         globs := #[`Bridge.+]
  3. `lake build Bridge` (after the cone of `OAI.Hierarchy.PrimeFlats` is built).
-/
import Bridge.CaseOne
import OAI.Hierarchy.PrimeFlats
import OAI.Hierarchy.PaperBounds

/-- Anthropic's flat hypothesis (`Nc.Flag.CaseOne`, which is `Paper.Flat`) over every field, from OpenAI's
`prime_flats` and its extension `UnboundedPrimeFieldFlats.all_dimensions` to every field and dimension. -/
theorem Bridge.caseOne_every_field (K : Type) [Field K] : Nc.Flag.CaseOne K :=
  Bridge.caseOne_of_flats K (OAI.Hierarchy.UnboundedPrimeFieldFlats.all_dimensions OAI.Hierarchy.prime_flats K)

#print axioms Bridge.caseOne_every_field
