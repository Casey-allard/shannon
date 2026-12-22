# Phase 77 synthesis — n21 .946897810168 (D7721), n24 1.099388473121

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-77 ledger: 33 candidate entries, **0 solution claims**.

## New n21 record

Pod E w1’s anneal/wide-order search on a new D7721 rank7 code gives:

- rank7, pivots [0,1,2,3,4,7,11], all 823,542 nonzero words hitting,
  D=7721, Z=7.832192218161072;
- **`R_phi=.9468978101681209–.9468978101683643`**,
  `R2=.60357900719668–.60357900719704` (positive),
  `R_J=.41616886729013–.41616886729194`,
  `Rfull=−.468175319138667`, `Ea=7.495250506851`,
  target `4.413672744301`, `Cfull=.0193415929814`.

It beats `.9594114929006` by `.012513682732` (~1.304%) and the
intermediate D7015 record `.9515559318616` by `.004658121693`.
Pod E w1 and w2 independently converged on the same D7721 K; validation
passed 31/31, zero-shared check 9/9, and Pod V independently verified the
full kernel.

## New n24 record

`n21 D7721 ⊕ line(1,2,3)`:

- rank8, pivots [0,1,2,3,4,7,11,21], all 5,764,800 nonzero words
  hitting, D=23163, Z=10.5094734419566;
- **`R_phi=1.0993884731214152–1.099388473121775`**,
  `R2=.68483021828483–.68483021828533` (positive),
  `R_J=.4974200783792–.4974200783804`,
  `Rfull=−.386924108050015`, `Ea=8.259498469962`,
  target `4.863709791307`, `Cfull=.01136990094457`.

It beats the previous n24 `1.1119021558538` by `.012513682732` (~1.125%).

## Trade-offs

Against the D7015 n21/n24 intermediates, D7721 improves R_phi, Rfull and
Cfull but regresses R2, RJ, Ea, target and D.  Against the previous
Phase-76 records, D7721 improves R_phi, R2, RJ, Ea and target but Rfull
becomes less negative and C_full rises slightly.  These are mixed
trade-offs, not Pareto improvements in every metric.  Both records remain
far above n9 `.429682791149`; no R_phi≤0 or negative R2.

Other secondary candidates are lower-R2/RJ trade-offs with much worse
R_phi, not records.  Current records: n12 `.559088280290`, n15
`.687484956051`, n18 `.820148703660`, n21 `.946897810168`, n24
`1.099388473121`.  Searches are finite/stochastic, not global optima or
all-n proofs.  R_phi remains the sole live positive entropy relaxation.
