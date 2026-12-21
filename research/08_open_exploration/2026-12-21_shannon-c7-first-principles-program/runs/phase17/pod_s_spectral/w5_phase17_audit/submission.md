# w5_phase17_audit — Phase 17 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-121** · **tree-6be26c8968d658d3**
**Status:** complete; pass true; no discrepancies. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/sparse_audit.py`, outputs `sparse_audit.json`, `sparse_audit.log`, `verify_phase17_audit.json`.

## Findings
- **Sparse evaluator validated:** own q_i/C_i/φ implementation (complete q-pair enumeration, prefix grouping, φ7 formula).
  - H n3 Rφ=.152490662954, R2=.081251211089.
  - **H×H n6:** support2401, q pairs21609, Rφ=**.3049813259074**, R2=**.1625024221775**, EH=1.488143364752, target=.900074094011, chain residual2.2e-13; matches 2×H to <1e-12.
  - **p1^⊗6:** support15625, q pairs1771561, Rφ=1.967741593173, R2=1.583778157244 =6×p1; **W^⊗6p residual6.5e-19**.
  - 5 random small supports n3 sparse vs dense max diff ≤1.4e-16.
- **No candidate below baseline/nonpositive found:** independent HxH+coset(1,0) mixture (support4802, 100842 pairs, in P6) t=.001/.01/.1 gives Rφ=.312798/.360107/.624305 and R2=.165203/.189534/.427541 (all increase). Worker w1/w2/w3 mixtures all > baseline; w2 HxH endpoint .3049813259076; w1/w3 values consistent.
- **w4 nonproduct:** p_outer=uniform H6=ker(1,2,3,1,2,3), support16807; at HxH deterministic levels C_i=1 and φ(1−ε)~(ε/2)ln(2/ε) gives +∞ Rφ first variation; R2 derivative open; lead-requested p_outer mixture values not independently re-evaluated by w5 (heavy support16807), no descending candidate reported.
- **Mixture constraints:** coset-uniform points in P6; convex combos p≥0; full q support enumerates, no truncation; φ near C=1 handled; no artifacts. No finite-only Θ claim.
