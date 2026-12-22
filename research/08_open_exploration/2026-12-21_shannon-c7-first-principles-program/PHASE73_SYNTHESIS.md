# Phase 73 synthesis — n21 D7317 order record .967705039632

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-73 ledger: 33 candidate entries, **0 solution claims**.

## New n21 order record

The n21 D7317 standalone non-product code was coordinate-reordered by
`[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]`:

- rank7, pivots [0,1,2,3,5,8,12], all 823,542 nonzero words hitting,
  D=7317 (full-kernel MITM, same histogram); the order changes sequential
  entropy but not D;
- **`R_phi=.9677050396321487–.9677050396324391`**,
  `R2=.61104913168284–.61104913168327` positive,
  `R_J=.44878989371868–.44878989372074`,
  `Rfull=−.41908259929045`, Ea `7.40579739754526`,
  target `4.36099715326157`, Cfull `.01941101570975693`.

It beats the previous n21 identity order `.9694505041325705` by
`.0017454645004` (~.180%) and the intermediate swap record
`.9689125033620027` by `.00120746`.  It still is positive and far above
n9 `.429682791149`.  R2 is slightly higher (trade-off), RJ slightly
lower; it is an R_phi-only order record.

Pod S w1 found the order via 3×210 swap hillclimbing; w2 Pod E/ Pod S
and w5 audits verify the same value (Decimal70 `.9677050396321498`).
Pod E w2’s `.9677050396321487` is a sign-flip-equivalent copy within
rounding, not a separate lower record.

No new n24 record.  Current records: n12 `.559088280290`, n15
`.687484956051`, n18 `.820148703660`, n21 `.967705039632`, n24
`1.116996108001`.  These remain finite stochastic/additive records, not
global optima or an all-n proof.  R_phi is the sole live positive entropy
relaxation.
