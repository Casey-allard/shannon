# Phase 90 synthesis — n9 holds; new n27 = n18 D2069 ⊕ n9 record

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no n9 improvement; one new additive record;
corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V corrected live Phase-90 ledger: **23 entries, 0 solution claims**.

## No lower n9 after full-budget search

Full-budget fresh searches around n9 Kopt D47
`.4189652872167109784…` found no lower value:

- Pod E w1: 8 fresh workers, full 430 s budgets, 1,578,005 proposals /
  1,156,770 exact evals, all baseline.
- Pod E w2: 8 workers × 420 s, 4,312,648 proposals / 1,980,920 evals,
  all baseline.  Exhaustive single-column and pair checks plus
  constructive 3/4/5-column runs: no lower.
- Pod E w3: 227/227 checks; exact 9! order DP still identity optimum.
- Pod S: exact 9! order DP, 8,678 structural trials / 2,240 evals,
  3,392 independent evals: no lower.
- Pod V w5: 2,681 distinct RREFs, 480 near-band; 475 exact ties,
  5 near-higher, 0 strictly lower, 0 invalid.

Current n9 Kopt, n30 `1.365863097384830…`, n48 `2.186011801044858…`,
n51 `2.312760907552949…` and n54 (existing tie) are unchanged.

## New n27 record

An additive improvement missed earlier was found in the baseline factors:
`n27 = n18 D2069 ⊕ n9 Kopt D47`, rank9, D=2069×47=97,243,
piv [0,1,2,3,5,9,18,20,22], hitting all 40,353,606 nonzero words
(direct factor theorem plus a full 40,353,606-tuple brute check).

- **`R_phi=1.239113990876739144262741841359932888204…`**
- `R2=.66376492229732290138…` (positive),
  `RJ=.45875967978467033685…`,
  `Rfull=−.49065779007062331961…`,
  Ea `9.402983011123714768…`, target `5.537065077863116234…`,
  Cfull `.00643240175084749058…`, Z `14.101930717569079968…`,
  HminusL `2.646311718334069720…`.

It strictly beats old n27 = n21 D7721 ⊕ n6 D11
`1.2437452145094772325` by `.00463122363273808828`.  The full
97,243-row Cartesian D was enumerated and verified; the float trie
matches additive values within float noise.  It is the only new record
from Phase 90.  n48 is also equal to n27⊕n21 (same D750,813,203),
confirming the existing n48 record at lower-rank decomposition.

No R_phi≤0 and no negative R2; R_phi remains the sole live positive
entropy relaxation.
