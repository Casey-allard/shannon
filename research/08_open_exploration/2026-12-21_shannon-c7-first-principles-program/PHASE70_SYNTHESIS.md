# Phase 70 synthesis — new n21 .972639366614, n24 1.116996108001

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-70 ledger: 29 candidate entries, **0 solution claims**.

## New additive records from the n18 record

Using `n18new` (D2069, `.820148703660030`), independently verified:

| n | product | rank | D | R_phi | R2 |
|---|---|---|---|---|---|
| 21 | n18⊕line | 7 | 6207 | **.9726393666137** | .602259567594 |
| 24 | n18⊕K6min | 8 | 22759 | **1.1169961080014** | .692963146455 |

- n21 beats `.984332360392` by `.011692993779` (~1.188%); rank7, all
  823,542 nonzero words hit.
- n24 beats `1.117167747200` by `.000171639199` (~.0154%); rank8, all
  5,764,800 nonzero words hit.
- Both remain positive and far above n9 `.429682791149`; no R_phi≤0 or
  negative R2.

Tradeoffs: n21 improves R_phi, RJ and R_full (more negative), but R2 rises
by `.00526933`.  n24 improves R_phi and C_full (D shrinks) only; R2, RJ
and R_full all regress (R_full becomes less negative) plus small Ea/target
increases.  These are not Pareto improvements in every relaxation.

Pod E w1, Pod E w3 Decimal80, Pod S w1/w4, and Pod V independently
verified ranks, hitting, D sets, additivity and values.  Pod S w2’s
φ-grid values are high by ~1e−12, not lower records; its n24 direct
evaluation overflowed and uses additivity.  Other additive variants
(n24 with two lines, n27, n30) are worse than their current records.

Current records: n12 `.559088280290`, n15 `.687484956051`, n18
`.820148703660`, n21 `.972639366614`, n24 `1.116996108001`.  These are
finite additive constructions, not global optimality or an all-n proof.
R_phi remains the sole live positive entropy relaxation.
