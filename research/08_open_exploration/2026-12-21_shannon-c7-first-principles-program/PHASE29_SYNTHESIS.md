# Phase 29 synthesis — n=12 4D scanning; R2/R_phi stay positive

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-29 ledger: 29 entries, **0 solution claims**.

## n=12 4D hitting planes

4D `K≤𝔽7^12` hitting `{3,4}` gives exact P12 `u1` face points (uniform
`K⊥`, 5,764,801 points; true gap `8ln7−12lnθ=1.176138541482`).  Tested
minima are positive and do **not** beat n9:

- **R2 min `+.043910864451`** at an order-minimized K*⊕K* plane
  (`R_J=.005354764`, `R_phi=.654844100`, `R_full=.096342222`).
- **R_phi min `+.573899143626`** at a permutation-search plane
  (`R2=.348599872`, `R_J=.272202479`, `R_full=−.047301849`).
- Direct sums remain positive and additive: K*⊕K* R2 `.061494216`,
  K6⊕K6 `.380506946`, K6⊕K* `.221000581`; K6⊕K6 has
  R_J `.211297534`, R_full `−.130694002`.

For comparison, the n9 shear still has the smallest tested R2
`+.006290758767` and R_phi `+.429682791149`.  No n12 crossing.

## Scan coverage

- Pod E: 712 hitting planes (direct sums + greedy covers), plus shears;
  no R2≤0/R_phi≤0.  R_J≤0 at K*⊕K* (`−.040796240`), R_full≤0 in
  695/712 (min `−.274558080`).
- Pod S: direct-sum order scans, 8,725 of 588,245 rank-1 shears,
  5,559 heuristic evaluations; no R2/R_phi≤0.  Best n12 R2
  `.043910864` (order search), best R_phi `.573899144`.
- Direct sums verified additive; n12 K has 2400 nonzero codewords hitting
  `{3,4}`, `K∩{0,±1,±2}^12={0}`, D-trie exact and P12 face membership
  verified to numerical precision.

Coverage is non-exhaustive; all values are float64/high-precision, no
interval/rational global certificate.  Only R2 and R_phi remain live
entropy targets; both positive at all tested n6/n9/n12 crystals, unproved.
