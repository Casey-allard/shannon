# c7-pod-a (lead) — Phase 4

**Task:** shared task-67 (`solve-p4-a`), tree-6be26c8968d658d3.
**Scope:** fractional Haemers / G_p / other nonconic bounds for Q_H; G_p(C7) lower bound.

## Lead contributions
- `scripts/qh_basic.py` → `outputs/qh_basic.json`, `QH_adjacency.npy`:
  rebuilt Q_H = Cay(Z7²,S0(B=(1,2,3))), verified n=49, degree26, 637 edges,
  α=4 (MILP), ω=8, θ SDP 5.2167547527837 vs θ(C₇)³/7=5.216754752740535,
  fractional clique cover 49/8=6.125; adjacency spectrum 11 distinct eigenvalues.
- `scripts/qh_simple_fitting_ranks.py` (inline) → `qh_simple_fitting_ranks.json`:
  ranks of I+cA(Q_H) over F2..F43; min observed F3 30, F7 35, F13 37, etc.
- `scripts/qh_gp_d1_fourier_search.py` → `qh_gp_d1_fourier_search.json`:
  optimized translation-invariant d=1 Fourier G_p upper for Q_H; best 36.09–48.63,
  far above θ(Q_H) (consistent with full Fourier-support obstruction).
- `scripts/qh_minrank_factor_search.py` → `qh_minrank_factor_search.json`,
  `qh_minrank_factor_r{5,6,7,8}.npy`: rank-r fitting matrices M=UVᵀ over R via
  L-BFGS on all 539 non-edges (1078 ordered constraints) + diagonal:
  r=5 residual 19.17, r=6 3.66 (not feasible); **r=7 residual 3.1e−16
  (max nonedge 4.4e−9, diag err 2.5e−10), r=8 7.2e−16** → numerical
  evidence minrank_R(Q_H)≤7 (matches exact rank-7 field constructions).
- Integration of all worker results, bug correction for w1 F2 rank formula
  (actual rank 7), and `PHASE4_RESULTS.md`, `PHASE4_BLOCKER.md`,
  `PHASE4_LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`.
