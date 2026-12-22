# Submission — c7-pod-s/c7-s-w4, Phase 41 (task-192)

**Scope:** `runs/phase41/pod_s_spectral/w4_local_mixtures/` only. Prior dirs read-only.

## Results

- Validated n6 crystals with P6 evaluators: orbit5 R2=.021955432225/Rphi=.327422050195; K* R2=.030747107975/Rphi=.328194578472; lead R2=.190253473026/Rphi=.328820050559; Rphi-min plane [[0,2,0,6,4,0],[2,2,6,0,2,4]] R2=.171954789950/Rphi=.296847404341.
- n6 coset-simplex scans: 336 single-coset mixtures per crystal (orbit5,Rphi-min,K*) +56 random sparse q per orbit5/Rphi-min; all strictly above baseline; no improvement in R2 or Rphi.
- Distinct-K arbitrary-P6 mixtures: 6 pairs ×5 t (30) + triple (support4753/7057). All much worse; best pair R2 .294724269907 (K*+0.1 Rphi-min,Rphi.632375253); best pair Rphi .618428656909 (Rphi-min+0.1 lead,R2.423432329); triple R2 1.249428936/Rphi1.471312889. **No R2 below .021955432225, no Rphi below .296847404341, no R2/Rphi≤0.**
- Full HiGHS P6 vertex sampling not run in this worker (owned w1/w2); no local vertex run completed. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n6_coset.py`, `scripts/02_mix_diffK.py`; `outputs/01_n6_coset.json`, `outputs/02_mix_diffK.json`.
