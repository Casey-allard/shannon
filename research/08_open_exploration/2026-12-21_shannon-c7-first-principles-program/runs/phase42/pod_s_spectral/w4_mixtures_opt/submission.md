# Submission — c7-pod-s/c7-s-w4, Phase 42 (task-195)

**Scope:** `runs/phase42/pod_s_spectral/w4_mixtures_opt/` only. Prior dirs read-only.

## Results

- P4 matrix shape625×2401,nnz50625; line-H crystal feasible residual5.2e−18: R2=.784850621874,Rphi=.892423554035 (matches lead .78485/.89242).
- 4 P4 random-objective HiGHS vertices (2 Gaussian,2 sparse), all optimal support625, residual≤2.3e−12: R2 .966828438004/.961734047257/1.025398537054/.987300656203; Rphi1.177105833790/1.163266365732/1.223072890489/1.181856437388 — all above line baseline; consistent with w1/w2 vertices .90–1.04/1.11–1.23. Four 0.5 line+vertex mixtures R2 1.2346–1.2710,Rphi1.4737–1.5102 worse.
- P5 line-H crystal evaluated exactly: R2=1.488450032659,Rphi=1.632356445116 (matches lead1.48845/1.63236). P5 HiGHS LP vertices not completed: long run exceeded budget and was killed at lead wrap; w2 owns P5 (no vertex yet). No P5 mixtures from this worker.
- No R2/Rphi below n9/n3/P4 product H×p1 or P4/P5 line baselines; no R2/Rphi≤0 or counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_p45_vertices.py`; `outputs/01_p4_vertices.json`, `outputs/01_p45_vertices.json`.
