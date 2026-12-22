# Phase 92 synthesis — n18 exact order optimum; n21 exact tie

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; no propagation; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-92 ledger: **24 entries, 0 solution claims**.

## n18 exact order DP

Both Pod S w1 and w2 (and Pod V w4) covered all **2^18 = 262,144 subsets**:
the global R_phi minimum is the identity order (with 362,880 = 9! optimal
orders: prefix coords 0..8 fixed, suffix 9..17 arbitrary).  DP cost
`4.5652226746674396` minus target `3.7450739710074658` gives the
baseline `.8201487036600281658…`.  No n18 lower, so no propagation to
n27=n18⊕n9, n39, n45 or n60.

Secondary R2-optimal and RJ-optimal orders lower R2/RJ substantially
(e.g. R2 `.13508147348256`, RJ `.03312855932825`) but worsen R_phi to
`1.033696…` / `1.032953…` — tradeoffs only, not records.

## n21 order DP: exact tie, not lower

Pod E w2 ran both a closed-lattice DP (108,506 closed states, 1,391,517
edges) and a full 2^21-subset DP cross-check; both give the baseline as
global optimum, with **311,351,040 optimal coordinate permutations**.
An initial printed candidate was affected by an approximate target;
corrected target gives:
opt total `5.3605705544690299` vs identity `5.3605705544690307`, a
rounding-level difference.  Independent direct full evaluations by
Pod V w1/w2/w4/w5 give order vs identity ±8.9e−16, and Decimal230
strings identical through 230 digits (raw guard-digit difference
−6e−229, sign varies with precision).  This is an **exact tie with the baseline global optimum**, not a
new n21 record; do not accept a sub-ulp Decimal sign as improvement.
Pod S full n21 order DP did not complete/publish a verified result;
heuristic search found no lower.

No propagation: n21/n18 current records and all dependent additive
records (n30,n33,n36,n39,n42,n48,n51,n57,n60, periodic families)
are unchanged.  No R_phi≤0, no negative R2 witness; R_phi remains the
sole live positive entropy relaxation.
