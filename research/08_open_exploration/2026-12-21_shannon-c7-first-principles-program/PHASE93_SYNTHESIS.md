# Phase 93 synthesis — n27 and n18 hold

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no new record; no propagation; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-93 ledger: **24 entries, 0 solution claims**.

## n18 D2069 holds

Pod E w2 completed an exhaustive single-column replacement sweep:
**72,455 exact feasible candidates, 0 strict improvements, 23 float ties**.
The best reported tie was independently audited at Decimal240 and equals
the baseline `.820148703660028165857…` through 240 digits (difference
0E−239); its additive n27 lift also equals the current n27.  No n18
lower, so no propagation.

## n27 D97243 holds

Current n27 = n18 D2069 ⊕ n9 Kopt D47 remains
`R_phi=1.2391139908767391442627…`, rank9, D97243, piv
[0,1,2,3,5,9,18,20,22], hitting all 40,353,606 nonzero words.

- Pod E w1: exhaustive single-entry (216), single-column (4,104) and
  two-entry (22,680) neighborhoods → no lower (a tie within rounding);
  deep F1 SA 357,082 evaluations → 0 improvements.
- Pod E w3: valid dense/F1/F2 candidates D118943/154965/143675 all have
  much worse R_phi (`1.497`–`2.229`); no lower.
- Pod E w5: six distinct n27 RREFs, five fully audited; 0 strictly
  lower/decimal ties; all nonbaseline candidates worse.
- Pod S w1/w4 were partial/frozen (24 proposals; 2 mutations) with no
  lower.  Pod S w2 initially ran a stale seed (D138039); after
  correction only 14/1458 edits were tried, no lower (9 evaluated).
- Pod V w1/w2/w4/w5 verified baselines and candidates: no lower.

No n27 lower means n48 and the n27-driven periodic family are unchanged,
and n51/n57/n60 alternative combinations remain worse.  Other current
records hold.  No R_phi≤0 and no negative R2; R_phi remains the sole
live positive entropy relaxation.
