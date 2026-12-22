# Submission — c7-pod-s/c7-s-w4, Phase 48 (task-213)

**Scope:** `runs/phase48/pod_s_spectral/w4_independent_simplex/` only. Prior dirs read-only.

## Results

- Exact n9 coset-simplex evaluator q∈Δ343 applied to six hitting planes: C1 n9bestRphi, C0 baseline, shear(1,2),(2,5),(0,0),(1,3).
- Baselines/no improvement: C1 Rphi=.429682791149131,R2=.261451487651482; C0 .516431574789007/.006290758767103; shear .477095115039/.194811174010, .482648522204/.134593782962, .483797849567/.125286163881, .498438180266/.077958686464. Best q differs only ≤1e−14 roundoff; **no Rphi below .429682791149, no Rphi≤0, no R2≤0**.
- Directional derivative at δ0 for all342 cosets (ε=1e−4): all slopes strictly positive, min slope per plane 8.9063/4.8549/7.2004/5.1344/4.9819/6.2638; negative_count0 all. δ0 strict first-order local min along every coset ray.
- Random sparse q supports k=2,3,4,5,6,8 ×30 Dirichlet weights, plus Nelder-Mead k=2,3,4 (2 starts each) never lower Rphi. Total 3168 evals; wall37.9s.
- Dense k=343 not run; sparse k≤8+complete ray slopes cover local behavior; no proof all-q min. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_simplex_Rphi.py`; `outputs/01_simplex_Rphi.json`.
