# Phase 79 synthesis — additive lattice refresh from n21 D7721

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; finite additive improvements only; corridor
unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-79 ledger: 48 candidate entries, **0 solution claims**.

## Seven new additive minima

Using the new n21 D7721 record (`.946897810168`) and audited lower factors
n6 D11, n12 D153, n15 D563, n18 D2069, plus the current n24 D23163:

| n | composition | rank | D | R_phi | R2 |
|---|---|---|---|---|---|
| 27 | n21 ⊕ n6 | 9 | 84931 | **1.243745214509** | .775533797146 |
| 33 | n21 ⊕ n12 | 11 | 1181313 | **1.505986090458** | .937645374176 |
| 36 | n21 ⊕ n15 | 12 | 4346923 | **1.634382766219** | 1.028614455260 |
| 39 | n21 ⊕ n18 | 13 | 15974749 | **1.767046513828** | 1.124587363702 |
| 42 | n21 ⊕ n21 | 14 | 59613841 | **1.893795620336** | 1.207158014393 |
| 45 | n24 ⊕ n21 | 15 | 178841523 | **2.046286283290** | 1.288409225482 |
| 48 | n21² ⊕ n6 | 16 | 655752251 | **2.190643024678** | 1.379112804343 |

All R_phi and R2 values are positive.  Each improves on the previous
additive reference: n27 by `.002828`, n33 by `.001648`, n36 by
`.005915`, n39 by `.013782`, n42 by `.027564`, n45 by `.016169`,
n48 by `.004476`.  n48 has two compositions: n48b = n21²⊕n6 is the
record; n48a = n24² has R_phi `2.198776946244`, worse than the old
reference `2.195118615762`, so it is not a record.

Verification: full factor kernels were checked (rank, hitting, D,
histogram), and product D/Z/hitting follow by the direct-sum theorem;
ranks, D, hist sums and Cfull/Z multiplicativity were independently
checked.  n27 also has a direct full-kernel check.  The huge products
n42/n45/n48 use the exact additive product theorem with direct factor
checks, not full enumeration.  Mixed trade-offs in R2/RJ/Rfull/D exist;
these are not global optima or all-n proofs.  R_phi remains the sole
live positive entropy relaxation.
