# Phase 29 / W4 — n=12 4D hitting-plane search for low R2/R_phi (D-trie evaluator)

**Worker:** `c7-pod-s/c7-s-w4` (task-156, tree-6be26c8968d658d3)
**Write scope:** `runs/phase29/pod_s_spectral/w4_n12_opt/` only.

## 0. Bottom line

- Implemented fast correct D-trie evaluator for n=12 (4 constraints, D12 implicit
  531441; trie with suffix reachable syndrome sets). **Validated exact n9
  known values:** K9 bestR2 → R2=.006290758767102833,
  R_phi=.516431574789006; K9 bestRphi → R2=.26145148765148174,
  R_phi=.429682791149131 (match Phase28 bit-for-bit).
- Best n12 R2 = **`.087541969856`** at baseline `n9bestR2⊕line` (worse than n9
  `.006290758767`); best n12 R_phi = **`.573899143626`** at a coordinate
  permutation candidate (worse than n9 `.429682791149`). No n12 value below n9
  minima, no `R2≤0` or `R_phi≤0`.
- Search 5559 n12 evaluations: rank-1 shears of both n9 bases
  (`(u,h3)`, u∈F7^9 random), K6lead+random K6 sheared direct sums, coordinate
  permutations. No negative R2/Rphi; some R_full negative (e.g.
  K6lead⊕K6lead R_full=−.130694; candidate permutations R_full≈−.045..−.047),
  but R_J/R2/R_phi stayed positive.
- No finite-only Θ(C7) claim.

## 1. Evaluator and validation

For K∈F7^{4×12}, D12={0,±1}^{12}. Split syndromes: suffix reachable sets
`S_i` for coordinates i..11; DFS choosing d_i∈{0,1,6} prunes when residual
cannot be cancelled by suffix. Typical A=D12∩K⊥ sizes 117–169 (expected
531441/7^4≈221), so evaluation is fast (5559 evals in ~102 s including hitting
tests). For A weights `u1^{a(d)}`, `Z`, `prob`, compute `C_full=Σprob²`,
`E=Σprob a`, `R_full=−lnC_full−E ln(1/u1)`; sequential conditional prefix
recursion for `R_J`, `R2`, `R_phi` (order coords0..11).

## 2. Values

| candidate | A | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|
| n9bestR2⊕line (best R2 n12) | 117 | **.0875419699** | .6689222377 | .0604286410 | +.0844269960 |
| n9bestRphi⊕line | 123 | .3427026987 | .5821734541 | .2838807842 | +.0341067686 |
| K6lead⊕K6lead | 169 | .3805069461 | .6576401011 | .2112975338 | −.1306940016 |
| searched best R2 (perm) | 145 | .0899069144 | .6537030637 | .0241462655 | −.0450268700 |
| searched best R_phi (perm) | 141 | .3485998724 | **.5738991436** | .2722024795 | −.0473018493 |
| n9 thresholds | — | .0062907588 | .4296827911 | — | — |

K vectors, A sizes, EC, shears, permutations in `outputs/01_n12_search.json`
(`top_R2`, `top_Rphi`, `baselines`, `best_R2`, `best_R_phi`, `negative_examples`).

## 3. Coverage / assessment

- Rank-1 shear family: `K12=span((K9 rows,0),(u,h3))` for random u∈F7^9
  (2×1200 evaluations) preserves hitting because last3 line hits whenever its
  coefficient nonzero; tested for both n9 best bases.
- K6lead plus random hitting K6′ with random shear of first6 rows into last6
  coordinates (800 trials; 759 evaluated) preserves hitting; no low R2/R_phi.
- Coordinate permutations of best found candidates (1200 each for R2/R_phi)
  change order-dependent R2/R_phi; improved R_phi from .6537→.5739 but still
  above n9 min.
- Baseline direct sums and three-line products verify additivity behaviors;
  negative R_full reproduces n6 phenomenon but R2/R_phi remain positive.
- Search is not exhaustive over all 4D hitting K12; no counterexample to
  R2/R_phi positivity; n12 minima remain above n9 minima. No finite-only Θ(C7)
  claim.

## 4. Files

- [scripts/01_n12_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_s_spectral/w4_n12_opt/scripts/01_n12_search.py>)
- [outputs/01_n12_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_s_spectral/w4_n12_opt/outputs/01_n12_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_s_spectral/w4_n12_opt/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
