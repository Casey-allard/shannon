# Phase 65 synthesis — new n15 R_phi record .701946172904 (D539)

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-65 ledger: 32 candidate entries, **0 solution claims**.

## New n15 record

Pod S w1’s parallel anneal found a non-product rank5 hitting K15 (D539):

```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```

Independently verified by Pod V (own evaluator and w1/w2/w3/w4/w5):
rank5, pivots [0,1,2,4,5], all 16,806 nonzero codewords hit (bad0),
D=539.

**`R_phi=.7019461729036891`** (range `.701946172903683–.690`),
`R2=.429171462758733`, `R_J=.31821269425234`,
`R_full=−.18767988723644`, `E[a]=5.026707944855289`,
target `2.960040338810423`, C_full `.062514268545096`,
H−L `1.47017317685226`.

It beats the additive n15 record `.7115789432432664` by
`.00963277033958` (~1.354%) and the old `.7217439711627711` by
`.019797798259`.  All earlier intermediate candidates
`.709217878285` (D445) and `.704173070092` (D563) are superseded.

It remains positive and far above n9 `.429682791149` (margin
`.272263381754`); R2 is positive (and slightly higher than the previous
n15 factor), no R_phi≤0 and no new negative R2.

## Search notes

- Pod S w1 anneal: 50,597 proposals total, 10,808 valid evaluations
  across three partial chains (116 s–316 s each); all stopped before the
  planned chain budget, so not exhaustive.  The best came from state b.
- Pod E’s ~2,000 evaluated candidates and external evolutionary searches
  stayed at baseline; those are local coverage and are superseded.
- Pod S w2’s exact order DP, edits, swaps and shears found no lower
  within their neighborhoods.
- Root docs that said “n15 baseline holds” are stale; the new record
  `.701946172904` is the current n15 value.

This is a finite stochastic-search record, not a global n15 optimum or
all-n proof.  R_phi remains the sole live positive entropy relaxation.
Immediate additive propagation (not yet constructed) suggests n18 may
drop to about `.701946172904+.152490662954=.854436835858`.
