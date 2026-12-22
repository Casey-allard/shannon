# Phase 43 synthesis — P5 LP still unsampled; product vertex remains minimum

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-43 ledger: 34 entries, **0 solution claims**.

## P5 LP retry

Highspy/IPM/warm-start retries still returned **zero P5 vertices**.  The
model is 3125×16807 with 759,375 nonzeros; all runs hit time limits
(25–180 s), with only infeasible/incomplete partial iterates.  Empty-model
statuses were API bugs, not P5 infeasibility; known line/H×p2 crystals
satisfy `Ap=b` to ~1e−18.

## Valid structural P5 vertices

Product-of-vertices theorem: `H×p2` (support 1029) is a genuine P5 vertex
(smallest singular value .01268), with

`R2=.392719957156917`, `R_phi=.584176013899461`,
`R_J=.315947742545`, `R_full=.342165886701`.

This stays the lowest valid tested P5 value.  Other products:
`p1×H×p1` R2 `.609177`, `p1³×p2` R2 `1.103358`, `p1⁵` R2 `1.319815`,
line L1230 R2 `1.488450`.

New line crystals, all 1360 hitting lines evaluated, give best
`R2=1.286922578` / best `R_phi=1.486162931`, still far above H×p2.
426 coset tests and 15 line-pair mixtures all stay above the product
minimum.

## Discarded invalid artifact

Pod S w1’s pseudo-vertex product had negative components (`x_min≈−15.29`),
face residual `.0137`, and is infeasible; its apparent R2 `.073664` /
R_phi `.160790` are invalid and must not be cited.  Pod E w1’s H×p2
`R_J=.334809` was also wrong; correct is `.315947743` (sum of the
component R_J values).

No R2/R_phi≤0 or below-target value; P5 random-vertex sampling and P5
global minimum remain open.  No Θ(C7) bound moved.
