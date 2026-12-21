# Phase 25 synthesis — slicing induction refuted; higher-degree n=2 attempts

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-25 ledger: 28 entries, **0 solution claims**.

## All-n entropy slicing

First-coordinate normalized slices of global minimizers are in the face only
for products/uniform, not for the tight non-product points:

- H n3: all 7 first and 7 last slices are uniform on affine 7-point lines,
  so diagonal crystals with `E[a]=0`; their R_J/R2/R_phi are 0. H's whole
  gap is mixing/first-level.
- p2 n2: all 7 slices are non-face (supports 2–4), slice R_J in
  `0–.399924`; two zero-gap slices have mass .122.
- H×H first slices are line-uniform⊗H; slice R_J=.08125121, and H^m
  slices have R_J=(m−1)×.08125121.
- S62/S65/p* have no face slices; Hdef/S20 nonface.

The chain rule for `H(Y|X)` is exact, but the conditional suffix after
`X=x,Y1=y` is a Y-row-weighted slice, not the normalized X-slice.
Consequently the naive induction inequality
`R_J(p) ≥ first-level + Σ w_a R_J(p_a)` is **false** at every tested
non-product point: gaps H −.30002, p2 −.07301, S62 −.10405, S65 −.10381,
p* −.03271, Hdef −.30821, S20 −.05254.  No positive amortized correction or
potential was found.  H's slice energy excess is far below the deficit.

So no all-n slicing proof exists in this form, and no counterexample to
the positive bounds was found.

## Higher-degree n=2 attempts

- The level-2-truncated module SOS has 17,426 variables / 2,925 constraints;
  SCS timed out (~120 s killed), no status, Gram, or dual.
- Degree-5 Handelman has 7,639 orbits / 2,869,685 raw monomials; the LP
  assembler/solver did not complete or save a matrix/status/certificate.
- The tangent Hessian of the corrected cubic is negative definite at all
  104 sampled P2 points.  If NSD at every P2 vertex, the cubic would be
  concave and its minimum would occur at a vertex; this is evidence only,
  with no exhaustive vertex list or all-vertex certificate.

No P2 certificate, exact/interval proof, or `Q<0` counterexample exists.
No Θ(C7) bound moved.
