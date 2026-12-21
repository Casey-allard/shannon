# Phase 8 / Pod S / c7-s-w2 — nonuniform u1-face entropy search

**Write scope:** this directory only (`runs/phase8/pod_s_spectral/w2_entropy_search/`).
No git/installs/pycache/other-pod writes.

## Outcome

No nonuniform `p in P_n = ker R_n cap Delta` at u1 with `H(p) < (2/3)n ln7` was
found.  n=1 exact: min-support extreme `p1` has support 5 and `H=1.5275>(2/3)ln7=1.2973`.
n=2: 300 (w2) + 4000 (lead/w3) random LP extreme points and local entropy descent give
min `H` around 2.8465–2.90, above the floor `2.59455`; max collision `||p||_2^2`
0.0613–0.06317 is below the stronger Rényi-2 target `7^{-4/3}=0.07468`.  n=3: 120 random
LP extreme points (support 125) and local descent give best `H=4.4348 > floor 3.89182`;
direct-sum hyperplane equality `H=ln49=3.89182` is attained.  The stronger Rényi-2
conjecture `||p||_2^2 <= 7^{-2n/3}` (which implies `H >= (2/3)n ln7` by Rényi monotonicity)
holds in all samples and is exact at n=3.

## Face structure verified

`P_n={p>=0, sum p=1, p_hat(xi)=0 for xi in B^n\\{0}}`, `B={0,±1,±2}` (the Fourier
support of the zero modes is `±3`):
n=1 rank 5 (dim 2, N=7); n=2 rank 25 (dim 24, N=49); n=3 rank 125 (dim 218, N=343).
`p=uniform` on direct-sum hyperplane `K=span(1,2,3)` at n=3 has support 49 and
`H=ln49=(2/3)*3ln7` (equality).  Products of n=1 extremes have `H` additive:
`p1^tensor n` has `H=1.5275 n > (2/3)n ln7`.  Convex combinations cannot lower entropy
below the minimum of components (concavity).

## Files

- `scripts/01_search_n2.py` — 300 random LP vertices + local descent in P2;
  `outputs/01_search_n2.json`.
- `scripts/02_search_n3.py` — 120 random LP vertices + local descent in P3;
  `outputs/02_search_n3.json` (job stopped after several local starts at wrap-up;
  best recorded H=4.4348429, support125, target 3.89182).
- `scripts/03_collision_n2.py` — adaptive max-collision/min-entropy in P2;
  `outputs/03_collision_n2.json` (max collision 0.061334 < 7^{-4/3}=0.074680, min
  entropy 2.904345 > floor 2.594547).

## Exact missing lemma

Prove `H(p) >= (2/3)n ln7` for all `p in P_n`, equivalently the stronger Rényi-2 bound
`||p||_2^2 <= 7^{-2n/3}` (since `H>=H_2=-log||p||_2^2`).  The linear-subspace (uniform
subgroup code) case is proved by the lead/w1 Alon–Füredi hit-property rate bound
`dim K<=n/3`; the missing part is nonuniform extreme points of `P_n` and the general
positivity/Fourier uncertainty step.  No counterexample found; no finite-only Theta(C7)
claim.

Calibration unchanged (C5, G27, Q; no finite-level Theta claim).  Conditional TRMI
follows only if the entropy bound (or a uniform beta>0) is proved.
