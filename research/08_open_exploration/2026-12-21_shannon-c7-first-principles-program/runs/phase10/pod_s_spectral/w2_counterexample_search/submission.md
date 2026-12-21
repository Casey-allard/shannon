# Phase 10 submission — second-round nonlinear counterexample search on P_n

**Worker:** c7-s-w2 (task-97, tree-6be26c8968d658d3).

## Result

**No certified counterexample** to `||p||^2 <= 7^{-2n/3}`, `H(p) >= (2/3)n ln7`, or the
weaker gap `H(p) >= (17/16)L_n` found.  All new n=3/n=2 vertices and all n=4 structured
products pass; hyperplane cosets attain equality at n=3.

## n=3 new tests

1. **Max-atom LP** `max p_0` over P3 (HiGHS): value `0.02738429342` at a support-125
   vertex with `H=4.5090215`, collision `0.01282238 < 1/49=0.02040816`.  So the
   pointwise bound `p_x<=1/49` is false, but the vertex collision is far below target.
2. **Allowed Fourier subgroups.** Exactly 8 projective lines of F7^3 satisfy that every
   nonzero multiple has a coordinate ±3 (the zero-mode condition): `(1,2,3),(1,2,4),
   (1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`; there are **0 allowed planes**.
   So all uniform subgroup codes are the `8*7=56` affine hyperplane cosets (size49):
   `H=ln49`, collision `1/49` (equality).  Mixtures of them have collision `<=1/49`
   (convexity of `||.||^2`) and entropy `>=ln49` (concavity of H).  These 56 vertices
   span at most a 55-dim subpolytope of the 218-dim face.
3. **Swap/trade search around p_H.** All `49*294=14,406` supports
   `S=(H\\{x}) u {y}`, `x in H`, `y outside H`, were solved for `A_S p=b`; **0 feasible**
   nonnegative solutions (residual<1e-8).  Removing points from H only is infeasible
   (rank A_H=49 full, b not in smaller column span).  p_H is isolated among size-49
   supports under single swaps.
4. **Collision ascent** from 13 random starts (Phase9): endpoint collisions
   `.01432-.01562`, H `4.3485-4.4138`; best remains p_H at 1/49, H=ln49.  Phase8
   120 random vertices had H>=4.4348.

## n=2 global evidence

- lead/w3: 4000+ samples, min H~2.8465, max collision `.063173<.0746797` target.
- w2: max collision `.061334`, min H `2.902-2.904`.
- Max-atom LP: `max p_0=0.090852` at a support-24 vertex, but that vertex has collision
  `.057103<target` and `H=2.97446>floor2.59455`.
- n=1 exact: p1 support5, H=1.52764>1.29727, collision .230851<.273276.

## n=4 structured

Collision target `7^{-8/3}=0.00557705884`.  `p1^tensor4`: collision `.00284006`,
H=6.11055>floor5.18909; `p2_maxcoll x p2_maxcoll`: collision `.00376188`, H=5.84008;
`p2_minent x p2_minent`: `.00367491`, H=5.80792.  All pass.  No n4 vertex LP (1776-dim
face).

## Thresholds

n=3: `L_3=3ln theta=3.59778566`; floor `ln49=3.89182030`; `(17/16)L_3=3.82264727`.
A point with `H` between `3.82265` and `3.89182` would refute the stronger Rényi-2 /
entropy-floor conjecture while still satisfying the sufficient TRMI(1/16) entropy gap;
only `H<3.82265` would threaten TRMI(1/16) through that route.  None found.
No finite-only Theta(C7) claim.  Missing proof remains the collision/entropy bound on
nonuniform extreme points of P_n beyond the linear-subspace Alon–Füredi case.

## Files

- `scripts/01_max_atom_hyperplanes.py`, `scripts/02_swap_trade_search.py`
- `outputs/01_max_atom_hyperplanes.json`, `outputs/02_swap_trade_summary.json`,
  `outputs/03_n2_max_atom_thresholds.json`
