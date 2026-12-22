# Phase 55 synthesis — entropy-budget bound too weak; external state check

**Date:** 2026-12-21.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.

## External literature check

Web search for recent `Θ(C7)` results found only lower-bound constructions
(2026 preprints reporting lower bounds about `3.25883262`, below our
certified lower bound `3.2588407547`) and statements that the exact
capacity and any strict upper bound below `ϑ` remain open.  No new
upper-bound mechanism was found.

## Entropy-budget bound is too weak

Write `P=(θ/7)W`, a symmetric doubly stochastic kernel.  The face
condition is `P^{⊗n}p=uniform`, so `H(Y)=n ln7` with
`H(Y|X)=n h_max`, where `h_max` is the entropy of one row of P.
Direct calculation:

`p0=.473952458199`, `p1=p_{-1}=.263023770900`,
`h_max=1.056417987695`, `ln7−h_max=.889492161361`.

The entropy budget yields only

`H(p) ≥ .889492 n`,

whereas the needed floor is `ln θ = 1.199261888 n` (and n3 H has
`H=2ln7=3.891820` vs the bound 2.668476).  So the bound gives no
positive `H−L` lower bound.  Moreover `H(Y|X)=n h_max` is independent
of p, so optimizing conditional entropy over the face cannot improve
this budget.  Reverse hypercontractivity would need a different,
genuinely distribution-dependent input.

No new proof or counterexample; R_phi remains the sole live positive
entropy relaxation, unproved uniformly.
