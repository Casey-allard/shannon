# PHASE5_BLOCKER.md — Pod A Round 5

## Active open window: `0 < p < p* = 0.12381820485186351`

Proved (this round):
```
G_p(C7) ≥ B(p) := 2^{p−1}(5+2^p) ≥ θ(C7)   for all p ≥ p*,
p* = log₂((√(25+8θ)−5)/2) = 0.12381820485186351…
```
(and Phase-4 `G_p≥7^p`, superseded since B(p)≥7^p for 0<p≤1).
For `0<p<p*` the best proved lower is `max(B(p), 3.2588407547461085)`; upper
is `3.5·2^p`.

**Missing Lemma / Falsifier (single target).** Either
1. prove `G_p(C7) ≥ θ(C7)` for all `p∈(0, p*)` (enough: any lower bound
   `≥θ`), or
2. exhibit an explicit `d`-representation `M` of C7 (blocks `M_vv=I_d`,
   nonedges zero) with `Σ_i σ_i(M)^p / d < θ(C7)` for some `p∈(0,p*)`,
   certified by exact/rational/interval arithmetic.

No candidate for (2) was found; no proof for (1). The obstruction to extending
the pinching DP below p* is that its p→0 limit is only 3 (partition
`{0,2,4,5}|{1,3,6}`: `(1/2)(3 + (2+1)) = 3`), while θ=3.3177; path-subgraph
values do not improve the DP; unequal-rank/weighted/two-step pinching do not
improve the sharp `k^{1−p}` constant.

## Sharpest candidate to close the gap: top-k singular-product conjecture (w3)

**Conjecture.** For every d-representation `M` of C7,
```
∏_{i=1}^{⌈7d/2⌉} σ_i(M) ≥ 1
```
(top `⌈7d/2⌉` singular values).
**Consequence if proved:** by AM–GM on top `k=⌈7d/2⌉`,
`Σ_{i=1}^{k} σ_i^p ≥ k·(∏σ_i)^{p/k} ≥ k` for all p>0; hence
`G_p(C7) ≥ k/d → 7/2 = H_f(C7)` (indeed `k/d≥3.5` for every d), so
`G_p(C7) ≥ 3.5 > θ(C7)` for **all** p>0, `G_p≥H_f`, `lim_{p→0}G_p=7/2`, and
the entire G_p question is closed. Numerically supported (w3): d=1 k=4 min
products 1.024/1.280/3.863 (scales .01/.1/.5), optimization min exactly1 at
identity; d=2 k=7 min 1.083/2.515/97.33, min product1.00000000000005 at
identity; d=3 k=11 min1.207/7.104/10033. No product<1 found.
**Why not immediate:** product of all nonzero σ can be <1 (valid d=2
one-edge-block t=1.1 rep product 0.0441); a proof must use the top-`⌈7d/2⌉`
cutoff. Equivalent form: `‖Λ^{⌈7d/2⌉}M‖ ≥ 1` or some `⌈7d/2⌉`-minor
`|det|≥1`.
**Falsifier:** a d-representation with top-k product<1.

## Other open lower-bound obligations (carried)

- **`G_p(G) ≥ H_f(G)` for all G,p∈(0,1)** — would give `G_p(C7)≥7/2>θ`.
  Open; no proof or counterexample. `liminf_{p→0}G_p(C7)≥7/2` is equivalent to
  the small-p limit of this statement. `limsup_{p→0}G_p(C7)≤7/2` proved.
- **Rank≥8 d=2 lower bound** `Σσ_i^p/2 ≥ θ` (or `≥(7/2)2^p`): open; rank-7
  d=2 stratum is exactly N7-similar with value `(7/2)2^p` (Phase 2).
- **Monotonicity/interpolation:** fixed-matrix `Σσ^p` nonmonotone (t=1.1
  example) and log-convex; no closure.
- **Variational dual gives no lower bound:** concave tangent formula yields
  upper bounds on `Σσ^p` for fixed tangents.
- **Numerical caution:** zero singular values raised to p are numerically
  large for small p (`(6.6e−16)^0.01≈0.705`); threshold singular values
  `<1e−9` in all numeric G_p/pinching tests. An initial untruncated pinching
  test reported false violations; corrected all_valid=true.

## What is settled / not to retry

- Block-identity theorem `Σσ_i^p≥d n^p` (Phase 4) and its consequences.
- Partition pinching `‖E(M)‖_p^p≤k^{1−p}‖M‖_p^p` for arbitrary orthogonal
  projections summing I (proof + numeric), sharp constant `k^{1−p}` even for
  unequal ranks; rank-sharpened candidate FALSE (ranks[1,2],p=.5 attain √2).
- Component additivity `G_p(G⊔H)=G_p(G)+G_p(H)`; `G_p(E_m)=m`;
  `G_p(K2)=2^p`; DP closed form `B(p)` and threshold `p*`.
- No rational/integer sub-θ d=2/d=3 representation found; small-p complex
  d=2 best=N7.
- Paths P_k numeric values equal clique-partition formula; DP gains zero.
