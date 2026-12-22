# Phase 61 synthesis — n12 R_phi record .559088280290 (D153, new row space)

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-61 ledger: 35 entries, **0 solution claims**.

## Newest n12 record

Pod S w1 annealing found a new D153 rank4 hitting subspace (RREF, order
0..11):

```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```

Pod V and pod workers independently verified: rank4, all 2400 nonzero
codewords hit (bad0), new D153 row space (different weight histogram from
Phase60 D153 base), Z=3.241831803464918.

**`R_phi=.5590882802896–.559088280289622`**,
`R2=.334066366978966`, `R_J=.2517945674526`,
`R_full=−.1444046802902`, D153.

This beats the Phase61 permutation intermediate `.5642481330892415` by
`.005159852800`, the Phase60 D153 base `.5650165430524434` by
`.005928262763`, and the old D141 record `.5692533082091198` by
`.010165027920` (~1.79%).

It is still positive and **above n9 `.429682791149`** by
`.129405489140`; no R_phi≤0, no below-n9, no negative R2 at the record.
R2 `.334066366979` is positive (a new positive n12 low, not negative).

## Search and nearby checks

- Pod S w1 anneal: completed, 74,446 proposals / 22,165 valid evaluations
  / 21,701 unique, 163 s; archive 300.
- Pod S w2 order optimization: 16,337 unique permutations, found
  `.5642481330892415` (now superseded).
- Pod E w2 independently found the same `.564248` order; its full scan
  also includes valid baseline .565016543.
- All 66 swaps and all 288 single-entry edits from the Phase60 D153 base:
  no R_phi lower; 105 feasible edits, 183 hit-fail.
- Pod S w4 found a bonus deeper D173 R2 witness `−.091859078475`,
  R_phi `.626351127633>0`.  Overall most-negative R2 remains the D149
  order `−.098152577055`, still with positive R_phi `.643255619926`.

All searches are finite stochastic/local, not a global n12 optimum or
all-n proof.  Record updated to n12 `.5590882802896`; the older
`.564248`, `.565016`, and `.569253` values are superseded as current
best.  R_phi remains the sole live positive entropy relaxation.
