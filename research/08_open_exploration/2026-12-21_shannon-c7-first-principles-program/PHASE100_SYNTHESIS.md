# Phase 100 synthesis — restricted hyperplane certificate; rank≤1 gap remains

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no rate/record improvement; a rigorous restricted
no-go fragment; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-100 ledger: **19 entries, 0 solution claims**.

## Correction to the literal hyperplane claim

`W=span(D_B)` is strictly smaller than `V=ker K_B` (ranks 13/14/19 vs
14/16/20 for B=n21,n24new,n30new).  Functionals nonzero on V but vanishing
on W have zero-mass hyperplanes of mass 1.  Therefore the literal
`H_B=max_{a∉rowspace K_B} Pr(a·y=0)` is 1, not ≤.909081; those witnesses
are degenerate on the support and are not rate counterexamples.
The correct domain is **W=span(D_B)**.

## Rigorous restricted certificate

Pod V w4 disjoint spanning-basis bounds were independently recomputed and accepted by Pod S and the Pod V lead: for
every functional a nonzero on W, `Pr(a·y≠0)≥m_B` with
m=.0855107005873423 (n21), .0845021350799801 (n24new), .0685013413867368
(n30new), giving **H_W≤.9144892994126577 / .9154978649200198 /
.9314986586132632**.  These meet both thresholds Hthr21=.9894596057
and Hthr12=.9318242671 (n30 margin .0003256).  Pod E w1 then gave an
exhaustive branch-and-bound proof of the exact restricted maximum
`H_W=.9090810199735249439…` (outside mass `.090918980026475056…`)
for all three B, with the full-corrected Z; w3/w2 corrected
certificates agree.  An earlier c21 DFS claim was invalid (wrong
normalisation) and is superseded.  Combining the c=.09 bound with the
rank split proves **rank(U|_W)≥2 is impossible to beat γ21 for all
three B × both outer A=n21,n12**.  Rank 0 gives additive gain 0;
rank 1 with image not parallel to t_A is negative; only the in-span
effective rank1 family remains search-only/unproven.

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
