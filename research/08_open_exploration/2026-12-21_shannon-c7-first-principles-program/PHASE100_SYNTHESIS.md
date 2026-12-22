# Phase 100 synthesis — restricted hyperplane certificate; rank≤1 gap remains

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no rate/record improvement; a rigorous restricted
no-go fragment; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-100 ledger: **13 entries, 0 solution claims**.

## Correction to the literal hyperplane claim

`W=span(D_B)` is strictly smaller than `V=ker K_B` (ranks 13/14/19 vs
14/16/20 for B=n21,n24new,n30new).  Functionals nonzero on V but vanishing
on W have zero-mass hyperplanes of mass 1.  Therefore the literal
`H_B=max_{a∉rowspace K_B} Pr(a·y=0)` is 1, not ≤.909081; those witnesses
are degenerate on the support and are not rate counterexamples.
The correct domain is **W=span(D_B)**.

## Rigorous restricted certificate

For every nonzero functional ℓ on W, its outside mass is at least
`c21=.010540394276585707` for all three B (w3 exhaustive DFS proof;
w1/w2/w4/w5 branch checks agree; residual observed minimum outside
`.090918980026475056…`).  This is stronger than
`Bmax=δ21(1−p*)/(δ21+μ21)=.004995645777792601` and gives
`H_W≤.9894596057234143` (the stronger H≤.9318247 is not needed).

Consequently, if **U(W) is not contained in span(t*)**, choose β with
β(t*)=0 and a=β∘U nonzero on W.  Then the bad mass is >Bmax and the
gain `δ(1−O)−μO<δp*`, so the effective rate exceeds γ21.  Outer
A=n12 is impossible even ideally: `Rmin12/12=.04629469875>γ21`.

**Open gap:** when U(W)⊆span(t*) (effective rank ≤1 on W), Uy=ℓ(y)t*
and the bad-mass argument does not exclude it.  Searches give P1max
`.49685349` (n21), `.49845663` (n24new), `.51019044` (n30new), all
<p*=.5260475418008436, but these are finite/search-only.  No actual
map with p>p*, no rate improvement, and no counterexample was found.

This is a recurrence-only structural result, not `−ln α`, Shannon
capacity, or `Θ(C7)`.
