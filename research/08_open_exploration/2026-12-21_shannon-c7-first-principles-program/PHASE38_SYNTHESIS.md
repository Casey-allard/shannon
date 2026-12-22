# Phase 38 synthesis — multi-weight n9 crystal hull: partial, no drop

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-38 ledger: 31 entries, **0 solution claims**.

## M≥3 mixture geometry

Convex combinations of M n9 hitting crystals remain valid P9 face
densities, with `m=θ^-9` constant (all cross W energies `θ^-9`).  The
target is quadratic in weights with cross terms that can vary; there is
no general convexity/quasiconcavity or vertex-minimum theorem.

## Completed evaluations

All completed M≥3 weights stay far above n9; no R2/Rphi≤0 and no value
below the n9 minima:

- Pod E w1 exact M3 triple (n9best, n9Rphimin, n9localRphi):
  uniform R2 `1.380746`, R_phi `1.694690`; endpoints and pair slices as
  in Phase 37.  Pod E w5 independent 15-point grid: minimum endpoints,
  no interior lower.
- Pod E w2 second triple (n9best, n9Rphimin, n9scan_greedy_100): seven
  hand weights, min R2 `1.105034` at (.6,.2,.2), all far above n9.
- Pod S multi-family samples (5/10/20/50 mixes, random Dirichlet) all
  large positive; best multi-crystal mixture found `.308651` R2 /
  `.555619` R_phi, still above n9 minima.
- Full continuous Dirichlet/SLSQP/projected/hillclimb over ≥3-crystal
  hulls was **not completed** (at most 3 triples of 220 tested, hand
  weights).  This is partial evidence, not proof mixtures cannot drop.

The n9 single-crystal minima remain `R2=.006290758767`,
`R_phi=.429682791149`.  The n9 crystals are still the tightest tested
entropy points; no all-n proof exists.
