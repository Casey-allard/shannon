# Phase 46 synthesis — R2 positivity refuted at n12; R_phi remains

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-46 ledger: 35 entries, **0 solution claims**.

## R2≤0 counterexample A

Swap columns 6↔11 of the Phase-45 D171 witness:

```
K = [[4,5,0,5,2,1,0,3,4,4,0,1],
     [5,3,4,5,5,6,0,3,1,2,0,5],
     [0,0,0,0,0,0,0,2,3,2,0,1],
     [0,0,0,0,0,0,3,0,0,1,2,5]]
```

It has rank4, all 2400 nonzero codewords hit `{3,4}`, D=171.
Independent brute recomputation (Pod S, Pod V, and root) gives:

`R2=−.091654324888`, `R_phi=+.631184166760`,
`R_J=−.154220326134`, `R_full=−.200704186987`.

The entropy gap `H−L=1.176138541482` stays positive.

## Second R2<0 witness B

Editing the fourth row, column 7 from 0→5 gives a distinct D=149 crystal:
`R2=−.012314902275`, `R_phi=+.658238108061`.

Pod V also found a third negative D149 hillclimb witness R2
`−.019005533140`.  All are valid rank4/hitting crystals; these are
genuine finite counterexamples, not roundoff or infeasible points.

## Consequences

- **R2 positivity is refuted at n12.** R2 can no longer serve as a
  positive uniform lower bound for `H−L`/TRMI.
- `R_phi` remains positive at both negative-R2 witnesses
  (`.631184`, `.658238`), above n9 `.429682791149` and the prior n12
  R_phi best `.573899143626` (that best is unchanged).
- A positive-R2 D171 crystal with `R2=.001893861361` (below n9
  `.006290758767` and n18 `2b`) was also found; raw negative points are
  lower, so R2 positivity is dead regardless.
- The true gap/H−L and the Θ corridor are not refuted.  No all-n proof;
  no Θ bound moved.  `R_phi` is now the sole live positive entropy
  relaxation.
