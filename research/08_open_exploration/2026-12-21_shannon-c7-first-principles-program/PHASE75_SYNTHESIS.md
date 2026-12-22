# Phase 75 synthesis — n24 record 1.1131703946951

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-75 ledger: 30 candidate entries, **0 solution claims**.

## New n24 record

`n24new = n21final(D7633) ⊕ line(1,2,3)`:

- rank8, RREF pivots [0,1,2,3,4,5,13,21], all 5,764,800 nonzero
  words hit (bad0), D=7633×3=22899;
- **`R_phi=1.1131703946951–.6955591`** (observed eval range),
  `R2=.7010905112047–.7010905112053` (positive),
  `R_J=.5174854656284–.5174854656295`,
  `Rfull=−.4128922790457`, `Ea=8.303733947128`,
  target `4.8897584096578`, `Cfull=.01136898630290`.

It beats the previous n24 `1.1169961080014` by `.003825713306`
(~.3425%).  The full-kernel D was directly verified by MITM split12+12;
the n21 factor is the final structural D7633 K, not the D7317 record.

Trade-offs vs the previous n24: R_phi, Rfull (more negative) and Cfull
(lower) improve; R2 is positive but higher by `.008127364752`, RJ rises
by `.000044220108`, and Ea/target also rise slightly.  It is an
R_phi/R_full record, not Pareto in every relaxation.  It remains far
above n9 `.429682791149`; no R_phi≤0 or negative R2.

No other additive lift improves (n27, n30, n33, n36, n42 stay worse).
Current records: n12 `.559088280290`, n15 `.687484956051`, n18
`.820148703660`, n21 `.960679731742`, n24 `1.113170394695`.
These are finite tensor constructions, not global optimality or an
all-n proof.  R_phi remains the sole live positive entropy relaxation.
