# Phase 60 synthesis — new n12 R_phi record .565016543052 (D153)

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-60 ledger: 31 entries, **0 solution claims**.

## New n12 record

Global stochastic search over general rank4 hitting subspaces found a new
D153 witness (RREF, order 0..11):

```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```

Independently verified by Pod V (own evaluator and w1/w2/w4/w5):
rank4, all 2400 nonzero codewords hit (bad0), D=153.  Values:

**`R_phi=.565016543052–.565016543059`**,
`R2=.343297148991`, `R_J=.257369186786`,
`R_full=−.147573449896`, D153.

This beats the old n12 D141 record `.569253308209` by `.004236765`
(~0.744%).  It is still **positive and above n9 `.429682791149`** by
`.13533375`; no R_phi≤0, no below-n9, no new negative R2.  R2 at the new
record is `.343297149`, slightly *above* the old D141 R2 `.341589236`.

## Search status

- Pod S w2 annealing/evolution: 11,973 distinct valid rank4 hitting
  subspaces, 3500 permutations, 52.4 s; found the new record at evals 9879.
  Earlier `.565031876` is superseded; final is `.565016543`.
- Pod E w2: 2206 valid subspaces, 99 s — no improvement; Pod E w1/w4 and
  Pod S w1/w4 also no improvement.
- This is a finite stochastic search, **not** a global optimum proof.
  Gr(4,12)(F7) has ~1.32e27 subspaces; random hitting probability ~2.8e−19.

Pod E’s root still reports the old D141 record and should be corrected;
the new global n12 R_phi record is D153 `.565016543052`.

No R_phi≤0; R_phi remains the sole live positive entropy relaxation,
unproved uniformly.  n9 `.429682791149` remains lower than the new n12
record.
