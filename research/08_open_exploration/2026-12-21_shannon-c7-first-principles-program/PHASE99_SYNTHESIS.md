# Phase 99 synthesis — n63 outer-A near miss resolved negative

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no recurrence-rate improvement; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-99 ledger: **17 entries, 0 solution claims**.

## n63 actual structured spectrum

The n63 outer-A candidate from Phase 98 was computed exactly.
The current n63 kernel (outer A=n21 on B=n42new at B coordinate j=34)
has

- `R63(0)=2.840086430179001913150929902594562…`
- actual structured minimum
  `R63_min=2.839491093919098073956680015858…`, attained at the
  ±t42* coset
- `δ63=0.0005953362599038391942… = δ21`
- ideal `R63_min/63=.04507128720506504879…` < γ21, **but**
  effective at p*: `(R0−δ63 p*)/63=.045075765952427…` > γ21 by
  3.071e−7.  Achieving the ideal would require
  `p≥.5585502265… > p*=.5260475418008435`.

The block-diagonal n42new⊕n21 has `Rmin=2.83920696308336…`, δ
`.00119067252`, effective rate `.0450757346865…` > γ21 and requires
`p≥.5406445654…`; neither is an improvement.  An earlier Pod E
preliminary with R63(0) off by +3.35e−5 was rejected as a normalization/
coset-weighting bug and is not used.

## General maps

The gain/bad-coset-mass inequality is `Q−(μ/δ)O>p*` with penalty ratio
≈93.873 (n21).  A beating map would need bad non-±t* mass below
≈0.004996.  Exhaustive support-1/2 tests on n21 and n24new, rank1
searches and sampled rank2 maps found no p>p*; all singles gave
`pmax=.4968534945908336<p*` and all tested pairs worsened the effective
rate.  Arbitrary large-rank/nonlinear maps remain not exhaustively
excluded; no global impossibility claim is made.

γ21 remains the recurrence baseline.  These are recurrence-only
statements, not `−ln α`, capacity, or `Θ(C7)` bounds; `R_phi` remains
positive.
