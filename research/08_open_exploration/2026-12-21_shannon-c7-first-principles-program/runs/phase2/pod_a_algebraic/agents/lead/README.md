# c7-pod-a (lead) — Phase 2

**Task:** shared task-62 (`solve-p2-a`), tree-6be26c8968d658d3. **Scope:** G_p only.

## Lead contributions
- `scripts/gp_d2_complex_search.py`: general complex d=2 (112 real params) analytic-gradient
  multistart. Gradient checked to 1e-9. Best ~6.50 at p=.005 because the `s^p` derivative is
  singular at rank-deficient matrices; documented as not evidential. (w4 ε-homotopy / w1 / w3
  / w2 searches properly recover the clique witness.)
- `scripts/gp_rank7_manifold.py`: rank-7 d=2 parametrization M=UV^T with 140 fitting constraints.
  **Bug fixed:** initial NONEDGES omitted cyclic differences 4,5; old
  `outputs/gp_rank7_random_solutions.json` marked INVALID. Corrected script
  `gp_rank7_random_solutions_corrected.py`: 58 rank-7 solutions, all M²−2M residual ≤3e-11,
  pseudo-determinant ≥151.3 (≥2⁷), numerically confirming w1's rank-7 classification theorem.
- `scripts/gp_rank7_verify_lowP.py`: reproduced the invalid low-P samples, showing they violated
  the missing nonedge blocks (diagnostic of the bug).
- `scripts/gp_spectral_relax.py` (Phase 1): trace/Fan/rank relaxation admits <θ at d=2 for
  p∈[.05,.2]; naive spectral inequalities insufficient.
- Integration: `PHASE2_RESULTS.md`, `PHASE2_BLOCKER.md`, `PHASE2_LEDGER.md`, `ROSTER.json`,
  `POD_REPORT.md/json`.
