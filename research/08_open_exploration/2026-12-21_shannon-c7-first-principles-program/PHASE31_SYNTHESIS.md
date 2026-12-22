# Phase 31 synthesis — coset-simplex test and failed variance envelope

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-31 ledger: 30 entries, **0 solution claims**.

## Coset-simplex family at the n9 best-R2 crystal

For the n9 best-R2 hitting plane K, `H=K⊥` has index 343.  Every
`p_q(x)=q(Kx)/|H|`, `q∈Δ_343`, lies in P9 exactly (Fourier support K).

- All 343 vertices `q=δ_s` are affine translates and give the same
  `R2=.006290758767`, `R_phi=.516431574789`, `R_J=−.0208225701`,
  `R_full=.003175785`.
- All 342 pairwise coset mixtures, 19,494 evaluations, are minimized at
  the vertices; all interiors are larger.  No R2/R_phi≤0.
- Dense simplex samples (uniform q gives R2 6.33239, Rphi 6.65940) and
  vertex perturbations all lie above the vertex baseline.
- Full 343-simplex SLSQP/projected optimization was **not completed**;
  no proof that the vertex is the global simplex minimum.

The earlier `R_phi` min `.429682791` is a different n9 plane, not this
one; same-K best permuted order gives `.464045191`.

## Collision-variance envelope

At the n9 baseline, the exact identity is
`R2=R_J+Σ g_i`, `g_i=E[Y_i]+ln E[e^{-Y_i}]`, `Y_i=−ln C_i∈[0,ln7]`.
The sharp marginal mean+variance lower envelope is
`G(μ,v)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)]`, `d=L−μ`.

It **fails**:

- actual gap `Σg_i=.0271133289`; envelope `ΣG=.0156185375` (57.6%);
- `R_J+ΣG=−.0052040326<0`, so it cannot even certify R2≥0;
- `c_env=(ΣG+R_J)/9=−.0005782258<0`.

So mean+variance alone cannot prove R2 positivity; higher moments/support
information are required.  G is not jointly convex, so no marginal
convexity shortcut.  Flattening tests lowered the gap but raised R2;
best R2 remains the baseline `.006290758767`.

No R2/R_phi counterexample exists.  Both remain positive but unproved.
The Pod S w1 moment output and an early wrong-`L` envelope were invalid
artifacts and were retracted.
