# Submission — c7-pod-s/c7-s-w4, Phase 58 (task-234)

**Scope:** `runs/phase58/pod_s_spectral/w4_independent_hessian/` only. Prior dirs read-only.

## Results

- C1 coset vertex q=δ0 validated: Rphi=.429682791149131,R2=.26145148765148174.
- (a) All342 single-coset ray curvatures negative (quadratic fit t=[.001,.003,.01,.03]); min curvature −103.7574919724 at c=257; all slopes positive, min slope5.078048365.
- (b) All150 random sparse tangent directions (k=3,4,5,6,8,10) negative curvature; min v^T H v=−316.101174913; all tested directions concave.
- (c) Line search top10 negative-curvature directions at t=.001–1: all Rphi > base, best values range .4380666–.4391766 at t=.001; no finite-step descent. Trust-region/SLSQP/multi-start not completed before wrap; no new lower q/witness.
- **No Rphi below .429682791149, no Rphi≤0, no R2≤0.** Negative curvature ubiquitous but first-order positive dominates finite steps. Total~2088 evals, wall44.2s. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_hessian.py`; `outputs/01_hessian.json`.
