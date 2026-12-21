# W01 — Baseline replication + Riemannian/Adam rank sweep r=3..12 (m=11)

Agent `lq-p4l-w01`, pod4_lower, tree `tree-cf3b9aaf4be9b9c1`, task `task-26`.
(Lead assembled this README/submission from the worker's completed artifacts at
Round-1 wrap-up.)

## Method

Rank-one-per-site frame ansatz: `W_i = Q_i diag(lam)`, `Q_i` 49×r complex
isometry (`Q_i^* Q_i=I_r`), `lam` positive unit sphere, `rho=diag(lam^2)`,
objective `Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2` (exact same conventions as
`common/c7sq.py`; m=10 calibration Fo=0, residuals 0).  Optimizers: Riemannian
conjugate gradient / Adam / L-BFGS-B / gradient descent with Barzilai–Borwein,
random complex and real initialisations, warm starts from the classical m=10
independent-set frame + random/perturbed 11th frame, rank-best restarts.
148 evaluated runs across r=3..12, complex field (plus warm checks).

## Results (m=11)

| r | best Fo | optimizer / start | orth err | best lam |
|---:|---:|---|---:|---|
| 3 | 0.4444444444 | rcg_restart / rank_best | 1.11e-15 | near-uniform |
| 4 | 0.3125000236 | rcg_restart / rank_best | 2.00e-15 | near-uniform |
| 5 | 0.2401771845 | adam / warm_probe | 2.78e-15 | near-uniform |
| 6 | 0.1944463458 | rcg_restart / rank_best | 2.00e-15 | near-uniform |
| 7 | 0.1632777196 | adam / warm | 2.66e-15 | near-uniform |
| 8 | 0.1407312648 | adam / warm_probe | 2.55e-15 | near-uniform |
| 9 | 0.1234583383 | rcg_restart / rank_best | 1.55e-15 | near-uniform |
| 10 | 0.1100010808 | rcg_restart / rank_best | 2.66e-15 | near-uniform |
| 11 | 0.1044201499 | adam / warm | 3.22e-15 | 10 near .309, 1 at .217 |
| 12 | 0.0976849589 | adam / warm_probe | 3.77e-15 | near-uniform |

Overall best Fo = 0.09768496 at r=12; **no residual near 0** (far above 1e-12);
no candidate/witness found.  Best `Fo` decreases roughly ~1.3/r, consistent with
smooth local minima; all saved frames are local stationary points (see
`outputs/best_analysis.md`).  Reproduces the 2026-12-20 baseline at r=3..6
(0.4444/0.3125/0.2402/0.1944) and extends to r=12.  Nonzero Fo is numerical
negative evidence only, not an impossibility proof.

## Files

- Scripts: `scripts/w01lib.py`, `baseline_replication.py`, `check_gradients.py`,
  `rank_sweep.py`, `warm_check.py`, `save_probe_frames.py`, `merge_results.py`,
  `analyze_best.py`, `promote_best.py`, `finalize_summary.py`.
- Outputs: `outputs/baseline_replication.json` (m=10 Fo=0 reproductions, baseline
  comparison), `outputs/rank_sweep_summary.json` (148 runs, best per rank),
  `outputs/sweep_records_{A,B,C,probe,all}.jsonl`, `outputs/best_analysis.{json,md}`,
  `outputs/best_frames/r{03..12}_best.npz` + manifests (sha256/shape/dtype),
  `outputs/promote_best.json`, logs in `outputs/logs/`.
- All scripts exit 0 under `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
