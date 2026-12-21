# Phase 9 / Pod S / c7-s-w2 — nonlinear counterexample search on P_n at u1

**Write scope:** this directory only (`runs/phase9/pod_s_spectral/w2_counterexample_search/`).
No git/installs/pycache/other-pod writes.

## Verdict

**No certified counterexample** to `||p||_2^2 <= 7^{-2n/3}` or
`H(p) >= (2/3)n ln7` on `P_n=ker R_n cap Delta` at u1 was found at n=2,3,4 (structured).
Evidence remains strongly on the side of the entropy/Renyi-2 bound:
- n=2: lead/w3 4000+ samples min H~2.8465, max collision .06317 (w2: .06133); target
  collision `7^{-4/3}=.0746797`, H floor `2.5945469`; all pass.
- n=3: target collision `1/49=.0204082` equals the hyperplane equality. Random LP vertices
  (120 in Phase8 + 13 collision-ascent starts here) have collision .0143-.0156 and
  H 4.35-4.44 > floor 3.89182; the best collision remains `p_H` at 1/49. Sparse random
  supports of size 21..100 were infeasible; only the full-rank generic size 125 was
  feasible at random.
- n=4 structured products pass: `p1^tensor4` collision .002840 < target .005577, H 6.1106
  > floor5.1891; `p2 x p2` collisions .00367-.00376 < target, H 5.81-5.84 > floor.
  (`7^{-8/3}=0.00557706`, not .00491 as roughly quoted in the assignment.)

## Targets

| n | H floor `(2/3)n ln7` | collision target `7^{-2n/3}` | zero-Fourier constraints `5^n-1` | face dim `7^n-5^n` |
|---|---|---|---|---|
|1|1.297273|.2732759|4|2|
|2|2.594547|.0746797|24|24|
|3|3.891820|.02040816|124|218|
|4|5.189094|.00557706|624|1776|

`P_n={p>=0,sum1,\hat p(xi)=0 ∀xi in B^n\{0}}`, B={0,±1,±2}; extreme vertices have support
`|S|<=5^n` with restricted characters independent.

## Exact/structural findings

- **Hyperplane vertex n=3.** `H={x: x0+2x1+3x2=0}`, `p_H=uniform` on H (support49):
  feasible; `rank A_H=49=full column rank`, so p_H is a **vertex** (no nullspace direction
  on its support; any perturbation increasing collision must leave the face/vertex or use
  other atoms). `H(p_H)=ln49=floor`, `||p_H||^2=1/49=target` equality. Also mass on H <=1
  shows p_H is the unique maximizer of the linear collision gradient `p_H . q` (q=p_H).
- **Coset mixtures** of the 49 translates of H are feasible; cross terms vanish, so
  collision `= sum lambda_i^2/49 <= 1/49` and entropy strictly >ln49 unless a single coset.
- **Products** (see table in `outputs/02_structured.json`) stay strictly above entropy
  floor and below collision target at n=3,4.
- **Random sparse supports** (`outputs/01_sparse_support_search.json`): n=2 sizes15..24
  no feasible random support (only k=25 full rank); n=3 sizes21..100 no feasible random
  support (only k=125 full rank generic). Sparse feasible vertices such as p_H (support49)
  are non-generic and need structure.

## Consequence if a candidate were found

At n=3, `H floor=ln49=3.89182` while `(17/16)n ln theta = (17/16)*3*1.199262=3.8226`.
So a point with `H<floor` but `H>3.8226` would falsify the stronger Renyi-2/entropy
conjecture yet still satisfy the sufficient TRMI(1/16) bound (`H>=17/16 L`); only
`H<3.8226` could threaten TRMI(1/16) via the entropy route. No such point was found;
no finite-only Theta(C7) claim.

## Files

- `scripts/01_sparse_support_search.py` → `outputs/01_sparse_support_search.json`
- `scripts/03_structured_products.py` → `outputs/02_structured.json`
- `scripts/04_collision_ascent_n3.py` → `outputs/03_collision_ascent_n3.json`
  (summary from the observed 13 starts; run stopped at wrap-up)

No exact rational nonlinear counterexample exists in our search; the missing proof is
the same positivity/Fourier-uncertainty bound on nonuniform extreme points of P_n.
