# Phase 24 synthesis — corrected n=2 SOS SDP; B1 search

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-24 ledger: 26 entries, **0 solution claims**.

## Corrections from Phase 23

The P2 affine face was **valid**; `uniform` does satisfy
`W2 u=θ^{-2}1` (residual 2.78e−17), so `B=nullspace(W2)` is correct.
The only old w2 error was target scaling: `A1_old=M7−I=u1 A_ind`
gave `T_old=u1 T_true` and
`L_old=L_true+(1−u1)T_true`.

True values: p2 `.1616844563`, p1² `.3843055794`, uniform
`.9591810653`, w4 vertex `.15999667835`; old values were
`.263384916`, `.507012966`, `1.234902060`, `.308676071`.

## Corrected n=2 SOS SDP

The corrected level-1 quadratic-module SOS ansatz has 50 PSD blocks
25×25, 16,250 Gram variables, 2,925 constraints:

- CLARABEL: status **infeasible** (145.6 s);
- SCS: status **infeasible** (25.3 s);
- no Gram matrices, no min-eigenvalues, no identity residual, no dual/Farkas
  gap was extracted;
- an independent w2 SCS attempt timed out.

So the level-1 SOS ansatz is numerically infeasible, but this is not a
rigorous algebraic/interval proof, not a `Q<0` counterexample, and yields
no certificate.  Higher module degree or other SOS/Handelman ansätze
remain open.  A P2 proof would lift only to products, not to the active
non-product P3/P6 points.

## B1 on P2

B1 was positive on all wider samples; new sampled minimum
`+.1703205175864` at w2 LP_1 (support25), below the old `.17877708`.
No `B1≤0` counterexample and no exact/global proof.  p2 remains the
sampled minimum for B2/R_J but not for B1.

No Θ(C7) bound moved.
