/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Combined.Main
import Combined.AllSizes

/-! The statements as elaborated, with full names, and the axioms each proof depends on: the five theorems of
`Combined.Main` and the four of `Combined.AllSizes` (every `m ≥ 2`) with the counting lemma.
Run with `lake env lean Combined/Axioms.lean`. -/

set_option pp.fullNames true
set_option pp.numericTypes true

#check @Combined.perm_explicit
#check @Combined.hc_explicit
#check @Combined.perm_approx_explicit
#check @Combined.hc_approx_explicit
#check @Combined.flat_of_flats

#print axioms Combined.perm_explicit
#print axioms Combined.hc_explicit
#print axioms Combined.perm_approx_explicit
#print axioms Combined.hc_approx_explicit
#print axioms Combined.flat_of_flats

#check @Combined.perm_all
#check @Combined.hc_all
#check @Combined.perm_approx_all
#check @Combined.hc_approx_all
#check @Combined.card_vars_le
#check @Combined.card_vars_le_of_approximates

#print axioms Combined.perm_all
#print axioms Combined.hc_all
#print axioms Combined.perm_approx_all
#print axioms Combined.hc_approx_all
#print axioms Combined.card_vars_le
#print axioms Combined.card_vars_le_of_approximates
