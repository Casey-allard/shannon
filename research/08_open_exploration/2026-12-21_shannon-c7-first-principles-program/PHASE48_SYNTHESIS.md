# Phase 48 synthesis — continuous R_phi search: no improvement

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-48 ledger: 33 entries, **0 solution claims**.

## H-periodic coset simplex

For a 3×9 hitting K, `p_q(x)=q_{Kx}/|H|` with q∈Δ343 are valid P9 face
points.  `q=δ0` is the uniform-on-H crystal; `q=uniform` is uniform on
all F7^9, with R2 6.332395, R_phi 6.659396 (not 14.73).

At the n9 R_phi-best plane, the C1 vertex is
R2 `.261451487651`, R_phi `.429682791149`.  All 343 vertices are
translation-equivalent.

## Continuous search results

- All 342 single-coset rays from C0/C1 strictly increase R_phi and R2;
  C1 minimum slope `8.96`.
- Sparse/SLSQP/Nelder–Mead/interior candidates all ≥ vertex; best C1
  near-vertex R_phi `.430301724`, SLSQP `.429689493`.
- Nine-plane scan (~3,180 q evals) and independent six-plane scan
  (~3,168) found every best q at a vertex; no below-C1 plane.
- Apparent below-n9 values of `4e−15` and `1e−11` are floating/zero-weight
  boundary artifacts; the E w4 φ-grid value was low by `4.4e−8` due to
  interpolation, not a real drop.

The full 343-simplex global optimum is unproved (dense optimization cost),
no convexity/KKT sufficiency theorem exists.  Pod E w2’s late
`01_coset_opt.json` used an invalid evaluator and is discarded; w3’s
uniform-q number and w5’s C1 baseline had minor numerical errors and were
corrected.

No R_phi≤0 and no genuine below-n9 R_phi; R_phi remains the sole live
positive entropy relaxation and is unproved uniformly.  The smaller tested
R_phi values n3 `.15249` and n6 `.29685` remain lower than n9.
