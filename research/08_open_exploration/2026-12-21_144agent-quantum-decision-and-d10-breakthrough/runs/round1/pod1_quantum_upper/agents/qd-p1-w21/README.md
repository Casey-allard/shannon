# qd-p1-w21 — Gap strip general-PSD counterexample search (d = 4..8)

Pod 1 Gap Lemma sub-track, Round 1. Led by `qd-pod1`; tree
`tree-a7e8c2de89848c9d`, shared task `task-35`. See `SEARCH_REPORT.md` for the
full report.

## Outcome

**No strip-local general-PSD counterexample with `Tr V_{P_a} = T > 3` was
found for d = 4..8.** The Gap strip inequality remains open; here is no proof
of it either. T = 3 is attained exactly by a rational classical configuration
(`X_0^0 = X_1^2 = X_2^4 = I_4`) and numerically to residuals `≤ 6.5e-10` by
cyclic equality projections for every d = 4..8.

Key evidence:

- Prior Round-2 claims reproduced exactly: classical-start `T = 3.2219,
  3.2463, 3.4477` (d=2,3,4) with sum violation 0.035–0.151 and orthogonality
  violation 0.016–0.027; random starts `T = 8.20–10.98` with orthogonality
  violation 0.073–0.206; weak-penalty `T ≈ 12.03–12.06`. All infeasible.
- Projected-gradient feasibility search with the sum constraint exact:
  d=4, target T ≥ 3.02 gives best `T = 3.019533` with orthogonality penalty
  `P = 0.4098` and max product 0.0325 — infeasible.
- Tangent-cone SDPs at T = 3 boundary points (classical d=2,3,4;
  equality projections d=4..8) give max first-order trace increase
  `≤ 1.4e-8` (numerically zero): no first-order ascent branch found.
- Exact rational evidence: `outputs/exact_evidence.json`.

## Files

- `SEARCH_REPORT.md` — full report (formulation, methods, tables, limitations).
- `submission.json` — structured seat submission.
- `scripts/`:
  - `prior_repro.py` — self-contained re-run of prior w08 Adam losses.
  - `psd_lib.py` — PSD-factor loss/gradient/diagnostics library.
  - `ratio_search.py` — scale-invariant ratio objective multi-start.
  - `projected_search.py` — projected-gradient search over the convex body.
  - `tangent_check.py` — first-order tangent-cone SDP.
  - `equality_points.py` — cyclic projection equality points d=4..8.
  - `tangent_equality.py` — tangent SDP at equality points.
  - `verify_exact_evidence.py` — exact Fraction checks and residuals.
- `outputs/`:
  - `prior_repro_refined.json`, `prior_repro_weak.json`
  - `ratio_test.json`, `projected_test.json`
  - `tangent_check.json`, `tangent_equality.json`, `tangent_equality_d78.json`
  - `equality_points.json`, `equality_projections.npz`
  - `exact_evidence.json`

## Reproduction

Run from this directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`
(commands per script are listed in `SEARCH_REPORT.md` §6). No git commands;
no packages installed; no protected paths touched; no `__pycache__`/`.pyc` or
binaries left.
