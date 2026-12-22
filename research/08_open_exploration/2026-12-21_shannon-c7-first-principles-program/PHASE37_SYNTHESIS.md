# Phase 37 synthesis — mixed-crystal n9 mixtures; no improvement yet

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-37 ledger: 28 entries, **0 solution claims**.

## Mixed-crystal n9 families

A convex combination `p=Σ λ_j p_j` of distinct n9 hitting-plane crystals
`p_j=uniform K_j⊥` is a valid P9 face point (not generally a uniform
crystal).  All pairwise cross terms are constant `θ^-9`, so `m=θ^-9` and
the row law can be evaluated by 97 coset classes.

Completed **exact** evaluations:

- Pod E w1: 3 crystals, all three pair curves (43 grid points).
  Every interior point is strongly above both endpoints; maxima ~`.94–1.0`
  for R2 and `~1.26` for R_phi.  Endpoint minima:
  R2 `.006290758767` at n9best; R_phi `.429682791149` at n9 R_phi-min.
- Pod E w2: 2 of 66 pair grids with the same conclusion; the other ten
  crystals and the multi-weight simplex/SLSQP/projected optimization were
  not completed.
- Pod S same-K coset/random scans (2825 + 3078 + 2652 evaluations) never
  went below the vertex minima.

Thus no R2/R_phi≤0 and no below-n9 mixture was found, but only 5 distinct
pair curves were evaluated; this is partial, not a proof that mixtures
cannot beat vertices.

## Corrections

An early w1 mixture output had normalization/weighting bugs giving
impossible R2≈8–14; it was superseded by the corrected evaluator and must
not be cited.  Pod S w3’s wording about unknown cross terms was corrected:
all `p_iᵀWp_j=θ^-9` are constant.  H−L is concave under mixtures and stays
≥`.882103906111`.

No Θ(C7) bound moved; R2/R_phi remain the live unproved entropy targets.
