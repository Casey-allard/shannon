# Phase 82 synthesis — n24 D23163 holds under structural search

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-82 ledger: 36 candidate entries, **0 solution claims**.

## n24 D23163 record holds

Deep random-gauge structural search on the current n24 D23163 code found
no genuine lower R_phi and no R_phi≤0.  The exact record is R_phi
`1.0993884731217695325…`, rank8, piv [0,1,2,3,4,7,11,21], D23163,
hitting all 5,764,800 nonzero words.

- Pod S w2 completed a column-replacement/random-gauge ILS:
  99 full-kernel candidates, 15 hitting-valid; all 15 had R_phi above
  baseline.  Best D-changing candidate: D28865, R_phi
  `1.11027411408994–9672` (worse by `.010885640968`).
- Pod S w4 completed 105 full-kernel evals (40 gauge/order + 65 accepted
  structural mutations): none lower.
- Pod S w1 partial random-gauge structural SA: 120 proposals, 115
  rank-8/hitting checks, no lower.
- Pod E w1 wave 1 exhaustively tested feasible single-column replacements
  in 8 columns (3,982 candidates): no lower (13 float ties were exact
  D23163 ties).
- Pod E w2/w3/w5 gauge and structural probes also found no lower.

GL(8,7) row mixing and ± sign flips are exact gauge symmetries; their
float values slightly below the exact record are rounding, not new bests.
Column permutation is order-only and already accounted for.  No R_phi≤0,
no negative R2, no counterexample; no global/all-n proof.  R_phi remains
the sole live positive entropy relaxation.
