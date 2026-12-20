# Checks for the curvature-asymmetry campaign

Run all checks from the campaign `checks/` directory (or via the repository root):

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/checks
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 bash run_all.sh
```

- `verify_rank_homotopy.py` — exact rational Gate-1 refutation of the rank-inequality corner homotopy `C_a`, a small-subset enumeration of its vertex-transitive formulas, and the numerical theta-controlled repair counterexample at `C_7^3`. Writes `../results/rank_homotopy_results.json`.
- `verify_combinatorial_candidates.py` — LP gate screen for the odd-hole design and the full-support fractional biclique cover; reproduces their exact values, the all-`n` value checks needed for Gate 1, the `P_4` vs `2K_1` monotonicity counterexample, and three fixed-seed random small-graph checks for the rectangle bound. Writes `../results/combinatorial_candidates_results.json`.
- `verify_convex_corner_candidates.py` — gates for the complement-reflection theta mixture (scalar window passes; Gate 1 normalization/validity fails on $\overline K_2$ and $P_6$) and the local perfect-subgraph saturation corner (C5 calibration and C2 fail). Writes `../results/convex_corner_candidates_results.json`.
- `run_all.sh` — executes all three with `CUDA_VISIBLE_DEVICES=""`, `python3 -B -W error`.

The scripts use only local CPU HiGHS via SciPy for LPs. No solver residual is treated as a proof: the decisive failures of the rank homotopy are exact rational identities; all LP values are cross-checked by primal/dual status and the stated exact rationals.

Independent audits are in `../notes/theory_audit.md` and `../notes/independent_audit.md`.
