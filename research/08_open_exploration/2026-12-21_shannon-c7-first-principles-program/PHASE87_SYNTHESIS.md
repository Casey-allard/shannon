# Phase 87 synthesis — late new n9 record `.427026129957` and n30 `1.373923940125`

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; new finite records; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-87 ledger: **12 entries, 0 solution claims**; earlier
negative snapshots are superseded/historical.

## New n9 record

Late in Phase 87, Pod E's fresh wide column-SA found a new n9 record:

- rank3, piv [0,1,2], D41, hitting all 342 nonzero words (bad0),
  weight hist `{0:1,3:2,4:4,5:4,6:6,7:14,8:8,9:2}`;
- **`R_phi=.427026129956518156511595620355438249596272201193633…`**,
  `R2=.24943751747963279123…` (positive),
  `RJ=.19909195389280017798…`,
  `Rfull=−.0268797130249618532…`,
  Ea `2.856764132919276`, target `1.682241571357350`,
  Cfull `.191022919962281`, Z `2.415977352615860`.

It beats the old n9 `.429682791149130` by `.002656661192612`.
Several independent RREF/gauge minimizers (154 seen) have identical
exact metrics; order DP still puts identity first globally among the
new code's orders; 33 lower-than-old candidates all share these metrics.

The new record improves R2, RJ, Ea and target, but Rfull is less
negative and Cfull higher than the old n9; mixed tradeoff, not Pareto-all.

## New n30 record

The new n9 triggers an additive record:
`n30 = n21 D7721 ⊕ new n9 D41`, rank10, D316561, hitting all
282,475,248 nonzero words.

- **`R_phi=1.37392394012463736499567552421208563648867188797191336…`**,
  `R2=.85301652467632429…` (positive), `RJ=.61526082118467946…`,
  `Rfull=−.49505503216362980…`, Ea `10.352014639770389`,
  target `6.095914315658248`, Cfull `.003694687568027413`.

It beats old n30 = n15² `1.3749699121019736` by `.001045971977335`.
R2 and Rfull are worse and Cfull higher; RJ slightly improves, Ea/target
lower and D shrinks — mixed tradeoff, not Pareto.

Other additive powers do not improve: n9² `.85405226` > n18
`.82014870`; n9³ `1.28107839` > n27 `1.24374521`.  No R_phi≤0, no
negative R2; R_phi remains the sole live positive entropy relaxation.
