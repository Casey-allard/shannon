# Phase 8 submission — nonuniform u1-face entropy/uncertainty search

**Worker:** c7-s-w2 (task-89, tree-6be26c8968d658d3).

## 1. Face and exact n=1

`u1=1/(2cos(pi/7))`, `theta=7/(1+2u1)`.  At s=u1, `W_{u1}^{tensor n} p = theta^{-n} 1`
iff the Fourier transform of p vanishes on `B^n\\{0}` with `B={0,±1,±2}` (zero-mode
frequencies are `±3`).  So `P_n={p>=0, sum p=1, p_hat=0 on B^n\\{0}}`.
Ranks: n=1: 5 (dim2); n=2: 25 (dim24); n=3: 125 (dim218).

n=1 extreme points: minimal support MILP gives support 5,
`p=[0.301417,0.241717,0.107574,0.107574,0.241717]` (on 5 vertices), `H=1.5275 >
(2/3)ln7=1.2973`.  Uniform `p` has H=ln7=1.9459.

## 2. Searches

### n=2
- independent 300 random LP extreme points in P2 (uniform/sparse/Gaussian objectives):
  best H=2.9022, support25; local smoothed-entropy descent best H=2.9022
  (`outputs/01_search_n2.json`).
- lead/w3 4000 samples min H~2.8465 (reported); both above floor `(4/3)ln7=2.594547`.
- adaptive max-collision/min-entropy: max `||p||_2^2=0.061334`, min H=2.904345
  (`outputs/03_collision_n2.json`); lead max collision 0.06317.  Both are below the
  stronger Rényi-2 target `7^{-4/3}=0.074680` (which would imply H≥floor).

### n=3
- 120 random LP extreme points (all support 125): best H=4.471176; local descent best
  H=4.434843; target/floor `(2/3)*3ln7=ln49=3.891820`; equality is attained by the
  direct-sum uniform hyperplane `K=span(1,2,3)` (support49, H=ln49).  No p below floor
  found (`outputs/02_search_n3.json`).

No nonuniform p with H below `(2/3)n ln7` and no counterexample to the Rényi-2 bound
`||p||_2^2<=7^{-2n/3}` was found.

## 3. Proved reductions / structure

- `P_n` is a polytope with `dim=7^n-1-2*|B^n\\{0}|/2`; entropy is concave, so its minimum
  over P_n is attained at an extreme point, whose support size is at most the row rank
  (`<=5,25,125` for n=1,2,3).  Random LP vertices had full rank support (25/125), so
  sparse extreme points, if any, need structured objectives.
- Products `p1^{tensor n}` have additive entropy `1.5275 n > floor`; convex combinations
  have entropy ≥ the weighted average (concavity), so cannot beat the minimum component.
- Lead/w1 proved the uniform-subgroup-code ray bound via Alon–Füredi: for uniform p on
  `H=K^perp`, `dim K<=n/3`, hence `H=(n-k)ln7 >= (2/3)nln7` (equality direct sums).
- Sufficient stronger target: `||p||_2^2 <= 7^{-2n/3}` ⇒
  `H(p) >= H_2(p) = -ln||p||_2^2 >= (2/3)n ln7`.

## 4. Exact missing lemma

> Prove for all `n`, all `p in P_n`: either the Shannon bound `H(p) >= (2/3)n ln7`
> (equivalently for our purposes the Rényi-2 collision bound `||p||_2^2 <= 7^{-2n/3}`).
> The uniform-subgroup-code / linear-subspace case is proved by the Alon–Füredi
> hit-property rate bound.  Missing: nonuniform extreme points of P_n (n=2 dim24, n=3
> dim218) and a positivity/Fourier uncertainty or compression argument excluding
> low-entropy nonuniform points.

No finite-only Theta(C7) claim; if the entropy bound (or any uniform TRMI beta) is
proved, the conditional `Theta(C7)<theta` corollary follows in the usual architecture.
