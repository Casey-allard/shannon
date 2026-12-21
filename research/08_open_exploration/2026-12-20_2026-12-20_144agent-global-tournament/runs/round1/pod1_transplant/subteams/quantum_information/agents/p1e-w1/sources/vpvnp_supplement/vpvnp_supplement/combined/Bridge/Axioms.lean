/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Bridge.CaseOne

/-! The statement of the bridge theorem and the axioms it uses. -/

/-- The statement, restated with the fully qualified names of both developments. -/
example (K : Type) [Field K] (h : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) : Nc.Flag.CaseOne K :=
  Bridge.caseOne_of_flats K h

#check @Bridge.caseOne_of_flats

#print axioms Bridge.caseOne_of_flats
