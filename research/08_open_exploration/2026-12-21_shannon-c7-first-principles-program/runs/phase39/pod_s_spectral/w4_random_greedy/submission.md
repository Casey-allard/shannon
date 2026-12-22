# Submission — c7-pod-s/c7-s-w4, Phase 39 (task-186)

**Scope:** `runs/phase39/pod_s_spectral/w4_random_greedy/` only. Prior dirs read-only.

## Results

- Systematic hitting cover: K=[I7|C14], bad set A={a∈{0,1,2,5,6}^7\{0}}, size78124. Two randomized greedy cover trials (250 random +80 sparse candidates/step for14 steps) residual bad **226** and **228**; local single-entry/column-replacement search reduced to **222**; no zero/new hitting systematic matrix.
- Known n21 best values (Phase36 read-only, full matrices in outputs/02_summary.json): direct n12bestR2⊕n9bestR2 R2=.050201623218,Rphi1.171275675,RJ−.015467806,Rfull.099518007,hitting all823542 true; shear baseline R2=.093832728623; lead other shear .121268174; n9 min .006290758767. No R2/Rphi drop or negative; no new greedy hitting to evaluate.
- No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_greedy_cover.py`; `outputs/01_greedy_cover.json`, `outputs/02_summary.json`.
