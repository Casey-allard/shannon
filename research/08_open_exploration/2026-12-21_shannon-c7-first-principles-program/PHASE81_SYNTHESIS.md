# Phase 81 synthesis — additive product order decomposes exactly; records hold

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-81 ledger: 36 candidate entries, **0 solution claims**.

## Exact decomposition of product order

For a direct product K27 = blockdiag(K21 D7721, K6best), D27 = D21×D6
exactly, and for any permutation π of the 27 coordinates:

`R_phi27(π) = R_phi21(π|21) + R_phi6(π|6)` exactly;
R2/RJ/Rfull are additive as well and block interleavings are neutral.

All 720 n6 orders were evaluated exactly: identity (and 96 exact ties)
is the minimum `.296847404341358024…`, next distinct `.3121631094…`.
Thus a new n27 order record would require an n21 D7721 internal order
below `.94689781016811920848…`.

Pod E w1 no-improvement checks: 22,995 S21 moves, 63,180 direct S27
moves, and 10,530 basic S27 moves — 0 below baseline.  Pod S w1 checked
all 351 single swaps (rounding tie at best), w2 checked block orders
and 80 random full orders, and w4 626 permutations: none lower.

n33 and n36 identity orders were also tested with sampled/partial
evals; no lower value.  The secondary order trade-offs (R_phi rounding
tie, R2 lower by `.000356448987`, RJ higher by `.001588344634`) are not
records and not Pareto.  Records n27/n33/n36/n39/n42/n45/n48 hold; n21
D7721 and n24 D23163 also hold.

These are finite order searches, not global 27! / all-n proofs.  R_phi
remains the sole live positive entropy relaxation.
