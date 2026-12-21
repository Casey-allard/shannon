/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider (developed with Claude Code)
-/
import Explicit.Thresholds

/-! The statements as elaborated, with full names, and the axioms each proof depends on.
Run with `lake env lean Explicit/Axioms.lean`. -/

set_option pp.fullNames true
set_option pp.numericTypes true

#check @Explicit.rate_of_projection_explicit
#check @Explicit.exponent_perm
#check @Explicit.exponent_hc
#check @Explicit.flat_rate_complete_explicit
#check @Explicit.thm_flat_rate_explicit
#check @Explicit.flat_rate_hc_explicit
#check @Explicit.flat_rate_approx_complete_explicit
#check @Explicit.thm_flat_rate_approx_explicit
#check @Explicit.flat_rate_hc_approx_explicit

#print axioms Explicit.rate_of_projection_explicit
#print axioms Explicit.exponent_perm
#print axioms Explicit.exponent_hc
#print axioms Explicit.flat_rate_complete_explicit
#print axioms Explicit.thm_flat_rate_explicit
#print axioms Explicit.flat_rate_hc_explicit
#print axioms Explicit.flat_rate_approx_complete_explicit
#print axioms Explicit.thm_flat_rate_approx_explicit
#print axioms Explicit.flat_rate_hc_approx_explicit

/-! Anthropic's statements, for comparison. -/

#check @Paper.rate_of_projection
#check @Paper.flat_rate_complete
#check @Paper.thm_flat_rate
#check @Paper.flat_rate_hc
#check @Paper.flat_rate_approx_complete
