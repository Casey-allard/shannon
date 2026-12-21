# Phase 10 / Pod S / c7-s-w2 — counterexample search on P_n at u1 (round 2)

**Write scope:** this directory only (`runs/phase10/pod_s_spectral/w2_counterexample_search/`).
No git/installs/pycache/other-pod writes.

## Verdict

**No counterexample found** to `||p||_2^2 <= 7^{-2n/3}`, `H(p) >= (2/3)n ln7`, or the
weaker entropy gap `H(p) >= (17/16) L_n` on `P_n=ker R_n cap Delta` at u1.  New tests
strengthen the evidence at n=2 and n=3; n=4 remains structured-only.

## New Phase-10 tests

### n=3 vertex / sparse search
- **Max-atom LP** (`maximize p_0` over P3, HiGHS): optimum `p_0=0.0273843`, attained at a
  support-125 vertex with `H=4.5090`, collision `.0128224 < 1/49=.0204082`.  Thus the
  naive pointwise atom bound `p_x<=1/49` is FALSE (atoms can be larger than 1/49), yet
  the vertex's collision/entropy still pass; a collision bound cannot be proved by an
  atom cap alone.
- **Allowed Fourier subgroups:** exactly **8 allowed projective lines** in F7^3 (lines
  contained in `{0} union {freq with a coordinate ±3}`): `(1,2,3),(1,2,4),(1,3,2),
  (1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`; **0 allowed planes**.  Hence all uniform
  subgroup-code minimizers are the `8*7=56` affine hyperplane cosets (support49), all
  with `H=ln49`, collision `1/49` equality.  Since collision is convex, any mixture of
  them has collision `<=1/49`; by concavity of entropy any mixture has `H>=ln49`.  They
  span only a 55-dimensional subpolytope of the 218-dimensional face, so this does not
  cover all vertices.
- **Single-swap trades around p_H:** tested every `S=(H\\{x}) u {y}` (x in H, y outside;
  `49*294=14,406` supports), solving `A_S p=b`; **0 feasible** nonnegative solutions.
  Removing points from H without replacement is infeasible because columns on H are
  independent and b has a nonzero component on each.  So p_H is isolated among
  size-49 supports under single swaps.
- **Collision ascent** (13 random starts, Phase9): all endpoints collision
  `.01432-.01562`, `H=4.3485-4.4138`, strictly below p_H collision and above floor.
  Phase8 random LP vertices (120) had `H>=4.4348`.

### n=2 global evidence
- lead/w3 4000+ samples: min `H~2.8465`, max collision `.063173 < target .0746797`.
- w2 samples: max collision `.061334`, min H `2.902-2.904`.
- **Max-atom LP n=2:** max atom `.090852` at a support-24 vertex; that vertex has
  collision `.057103<.074680`, `H=2.97446>floor2.59455`.  Again the pointwise atom cap
  is false, while collision passes.
- n=1: exact extreme `p1` support5, `H=1.52764>1.29727`, collision `.230851<.273276`.

### n=4
- collision target is `7^{-8/3}=0.00557706` (not .00491 approx).
- structured products pass: `p1^tensor4` collision `.0028401<target`, `H=6.1106>5.1891`;
  `p2 x p2` collisions `.00367-.00376<target`, `H=5.81-5.84>floor`.

## Thresholds / consequences

At n=3: `L_3=3ln theta=3.5977857`, floor `ln49=3.8918203`, and
`(17/16)L_3=3.8226473`.  A point with `H<ln49` but `H>3.82265` would refute the stronger
entropy/Renyi-2 target but still satisfy the sufficient TRMI(1/16) entropy-gap bound
`H>=17/16 L`; only `H<3.82265` could threaten TRMI(1/16) via this route.  No point below
either bound was found.  No finite-only Theta(C7) claim.

## Files

- `scripts/01_max_atom_hyperplanes.py` → `outputs/01_max_atom_hyperplanes.json`
- `scripts/02_swap_trade_search.py` → `outputs/02_swap_trade_summary.json`
- `outputs/03_n2_max_atom_thresholds.json` (n1/n2 max-atom LPs and n3 thresholds)
- Phase9 evidence in `runs/phase9/.../w2_counterexample_search/outputs/`.

Missing proof remains the collision/entropy bound for nonuniform extreme points of P_n
beyond the proved uniform-code Alon–Furedi case (n=2 dim24, n=3 dim218, n=4 dim1776).
