# w5_phase17_audit — Phase 17 independent audit of sparse n6 R_phi/R2 evaluator

**Worker:** `c7-s-w5` · **task-121** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase17/pod_s_spectral/w5_phase17_audit/`.

## Files
- `scripts/sparse_audit.py` — own exact sparse sequential evaluator; H n3/H×H n6/p1^⊗6, random small-support sparse-vs-dense, coset mixture direction; writes `outputs/sparse_audit.json`.
- `outputs/sparse_audit.log`, `outputs/verify_phase17_audit.json`.

## Certified results
- **Evaluator correctness:** own sparse q_i/C_i/φ evaluator enumerates all coordinatewise equal/±1 neighbor pairs within support, groups prefixes, uses exact phi7 formula and Λ from q adjacency expectation.
  - H n3: Rφ=.152490662954, R2=.081251211089 (matches Phase16).
  - **H×H n6:** support2401, q nonzero pairs21609, **Rφ=.3049813259074**, **R2=.1625024221775**, EH=1.4881433647523, target=.9000740940114, chain residual2.2e-13; matches 2×H values to <1e-12.
  - **p1^⊗6:** support15625, q pairs1771561, Rφ=1.967741593173, R2=1.583778157244 =6×p1 values; W^⊗6 p residual **6.5e-19**.
  - 5 random small supports n3 (sizes4,4,8,6,4): sparse vs dense Rφ/R2 max diff ≤1.4e-16.
- **Baseline/counterexample search:** no candidate Rφ<.3049813259074 or ≤0 found. Independent mixture HxH with coset(1,0) of H3×H3 (support4802, pairs100842, in P6, p≥0): t=.001/.01/.1 gives Rφ=.312798/.360107/.624305 (increases), R2=.165203/.189534/.427541. Worker outputs w1/w2/w3 mixtures all > baseline; w4 nonproduct p_outer (H6=ker(1,2,3,1,2,3), support16807) has Rφ first variation +∞ at HxH due deterministic levels C_i=1 and φ(1−ε)~(ε/2)ln(2/ε); R2 derivative not computed; lead-requested p_outer mixtures not independently re-evaluated by w5 (heavy sparse support16807), no descending candidate reported.
- **Mixture/tangent constraints:** coset-uniform HxH and coset(1,0) both in P6; convex combos valid, full q support enumerated, no truncation; φ near C=1 handled exact formula. No numerical artifacts found.
- `pass:true`, discrepancies empty; no finite-only Θ claim.
