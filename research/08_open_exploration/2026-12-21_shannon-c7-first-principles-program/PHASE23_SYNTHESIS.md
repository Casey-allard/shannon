# Phase 23 synthesis — n=2 exact certificate attempt

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-23 ledger: 31 entries, **0 solution claims**.

## n=2 face P2

`P2` has affine dimension 24.  p2 is an exact algebraic vertex
(`W_{u1}^{⊗2}p2=θ^{-2}1`, support21).

- p2 remains the best sampled point for R_J/B2:
  `R_J=.2346965314568`, `B2=.2261146694122`, `R2=.311468746`,
  `B1=.1810922014`, target `.2285188583`.
- B1 (linear mean bound) is positive on all 253 sampled P2 rows, min
  `.17877708`; B1≥0 on P2 would imply B2>0 and R_J>0.
- No below-p2/negative R_J/B2 point found. No global proof.

A support-23 LP vertex was found with
`C_full=.57091727256`, `target=.3340795625`, `R_full=.2264313990>0`,
`Q_C0*=.15999667835 < p2 .161684456`.  So p2 is **not** the sampled Q
minimum.  Q is still positive; the new vertex has larger R_J/B2.  p2 is
strictly first-order optimal on the feasible tangent cone
(`min∇Q·d=+1.69715589`).

## n=2 Handelman/SOS attempt

- Symmetry-reduced orbit-sum Handelman LPs at degrees 3 and 4 were
  numerically infeasible on sample points:
  d3 85 columns/rank12, d4 893 columns/rank81; d4 saved A,b and
  rounded Farkas `b·y<0`, `min Aᵀy>0` on the floating data.
- This is only a numerical sampled obstruction: no exact/interval
  certificate, and d5+ not attempted.
- The SDP target scaling was wrong (`Tcoef` missed `1/u1`; e.g. uniform
  1.234902 vs true .959181); the **face was valid**.  In Phase 24 the
  corrected level-1 SDP was run and returned numerical infeasibility from
  CLARABEL and SCS, with no certificate or dual gap.
- A P2 proof would lift only to product subsets `P2⊗P1`; it does not cover
  the active nonproduct P3/P6 points (H, p1⊗p2, p1³, p_outer).

No exact P2/N2 global certificate exists.  No Θ(C7) bound.
