# Phase 45 synthesis — n12 witness improved to R2 .013283064285

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-45 ledger: 35 entries, **0 solution claims**.

## New n12 best

Starting from the Phase-44 D149 witness (R2 `.040428933615`):

1. Single coordinate swap (coords 3↔4): R2 `.019390791170`, R_phi
   `.647015195134`, D149.
2. Then edit row 4, column 6 from 0→5:

```
[4,5,0,5,2,1,1,3,4,4,0,0]
[5,3,4,5,5,6,5,3,1,2,0,0]
[0,0,0,0,0,0,1,2,3,2,0,0]
[0,0,0,0,0,0,5,0,0,1,2,3]
```

Pod V and Pod S independently brute-verified rank4, all 2400 nonzero
codewords hitting (0 bad), D=171, and:

**`R2=.0132830642853`**, `R_phi=.638258822395`, `R_J=−.059821711058`,
`R_full=−.200704186987`, true gap `H−L=1.176138541482`.

This is 69.8% below `2a=.043910864451` and below the n6 minimum
`a=.021955432225`, but it is **above** n18's `2b=.012581517534` by
`.000701546751` and **2.11× above the n9 minimum `.006290758767`**.  R_phi is positive and
above the prior n12 R_phi best `.573899143626`; that R_phi record is
unchanged.

## Search and artifacts

- All 66 coordinate swaps: best R2 `.019390791`; best R_phi
  `.613381447`.  Greedy R_phi hillclimb `.597010956`.
- Additional swaps/edits/SA in Pod E/S found no lower R2 than the D171
  witness.
- An initial Pod S w3 negative-R2 table was invalid (missing `u^3`
  weight); it was corrected to positive values and must not be cited.
- Pod E’s root headline `.019390791` is superseded by Pod S’s
  `.013283064`.

No R2/R_phi≤0 and no below-n9 value.  n12 R2 record improves, but n9
remains the tightest tested entropy point.  No all-n proof; no Θ(C7)
bound moved.
