# Phase 54 synthesis — scalar entropy lower bounds cannot beat R_phi

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-54 ledger: 35 entries, **0 solution claims**.

## Corrected new bound

The first two-basis candidate `g(C)=α(−ln C)+β(1−C)` with
α≈−.803, β≈2.494 is numerically below φ on [1/7,1].  However my initial
n9 value `.45707` used `−ln(E[C_i])`; the correct `ΣE[−ln C_i]=R2+target`
is `1.969911416`, giving

`G=.409867` at n9, **below** R_phi `.429683`.

The corrected four-basis bound (basis 1, lnC, C, C², with E[C²] computed
from the trie, not `(EC)²`) gives `.416840955` at n9, also below R_phi.
Earlier inflated `.493` values were artifacts and are retracted.

## Structural obstruction

For any pointwise scalar `b(C)≤φ(C)`,

`M_b=ΣE[b(C_i)]−target ≤ ΣE[φ(C_i)]−target = R_phi`

on every crystal.  Thus no valid scalar bound can exceed R_phi; scalar
relaxations can only approximate it.  A uniform proof of R_phi>0 needs
joint/prefix/type structure beyond pointwise entropies.

Numerical evidence: g≤φ on dense grids (no violation found) but no
rigorous interval proof; all 15 tested crystals have G>0 and G<R_phi;
the minimum margin is at n3.  Chords and τ (2,3) tangent bounds give
smaller positive margins, never above R_phi.  No R_phi≤0; R_phi remains
the sole live positive entropy relaxation, unproved uniformly.
