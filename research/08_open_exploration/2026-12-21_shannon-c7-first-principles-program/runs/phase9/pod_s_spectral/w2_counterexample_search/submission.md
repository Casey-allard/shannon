# Phase 9 submission — nonlinear counterexample search on P_n at u1

**Worker:** c7-s-w2 (task-93, tree-6be26c8968d658d3).

## Result

**No certified nonlinear counterexample found** to
`||p||_2^2 <= 7^{-2n/3}` or `H(p) >= (2/3)n ln7` for `p in P_n` at u1, n=2,3,4 (n=4
structured families only). All searched vertices have strictly lower collision and
strictly higher entropy than the targets; the hyperplane uniform distribution at n=3
is equality (`||p_H||^2=1/49`, `H=ln49`).

## Targets and exact structure

`P_n={p>=0,sum p=1,\hat p(xi)=0 for xi in B^n\{0}}`, `B={0,±1,±2}`.
Rows rank of constraints incl. sum: 5,25,125,625 for n=1..4; face dims 2,24,218,1776.
Targets: H floor `(2/3)nln7` = 1.29727, 2.59455, 3.89182, 5.18909; collision
`7^{-2n/3}` = .273276, .0746797, .0204082, **.00557706** (assignment's .00491 approx is
corrected by exact `7^{-8/3}`).

Hyperplane n=3: `H={x0+2x1+3x2=0}` (49 points), `p_H=1/49` on H. Fourier support
`K=span(1,2,3)` lies outside `B^3\{0}`, so feasible. `rank A_H=49` full column rank, so
no nullspace perturbation supported on H; `p_H` is a vertex. Collision and entropy
equal targets. `p_H.q` maximized over `q in P_3` at q=p_H because `sum_H q<=1` and
`p_H.q=(1/49)sum_H q`. Coset mixtures (translates of H) have disjoint supports:
collision `=sum lambda_i^2/49 <=1/49`, entropy >ln49 if mixed.

## Search evidence

- **n=2:** w2 300 random vertices + local descent: best H 2.9022, max collision .061334;
  lead/w3 4000+ samples: min H~2.8465, max collision .06317. Both collision values are
  below target .0746797; min H above floor2.59455. Random sparse supports sizes15..24
  were infeasible (only size25 full-rank generic feasible); lead reports nonlinear
  support21 vertices existing but none violating targets.
- **n=3:** 120 random LP vertices (Phase8) best H4.4348 (range above4.43), collision
  ~.0119-.0156. Collision-ascent `q=argmax 2 p_old.q` from 13 random starts ended at
  collision .01432-.01562, H4.3485-4.4138; best remains p_H (1/49, H3.89182). Random
  sparse supports sizes21..100 infeasible; only full generic size125 feasible. Products
  `p2 x p1`: collision .0140-.0142, H4.43-4.45, both pass.
- **n=4:** structured products only: `p1^tensor4` collision .002840 < .005577, H6.1106 >
  5.1891; `p2_maxcoll x p2_maxcoll` .003762 < target, H5.8401 > floor;
  `p2_minent x p2_minent` .003675 < target, H5.8079 > floor. No n4 vertex LP was run
  (1776-dim face).

## Consequence and blockers

If a candidate had `H<ln49` at n=3 but `H> (17/16)*3 ln theta =3.8226`, it would falsify
the stronger entropy/Renyi-2 bound but still pass the sufficient TRMI(1/16) entropy gap
`H>=17/16 L`; only `H<3.8226` would threaten TRMI(1/16) through that route. None found.
No finite-only Theta(C7) claim or conditional Theta<theta assertion is made.
The exact missing result is a proof of the collision/entropy bound on nonuniform extreme
points of P_n (n=2 dim24, n=3 dim218, n=4 dim1776), beyond the proved linear-subspace
(Alon-Furedi rate<=1/3) case.

## Files

- `scripts/01_sparse_support_search.py`, `scripts/03_structured_products.py`,
  `scripts/04_collision_ascent_n3.py`
- `outputs/01_sparse_support_search.json`, `outputs/02_structured.json`,
  `outputs/03_collision_ascent_n3.json`
