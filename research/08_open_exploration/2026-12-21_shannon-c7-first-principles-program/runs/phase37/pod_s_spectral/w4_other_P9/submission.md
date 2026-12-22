# Submission — c7-pod-s/c7-s-w4, Phase 37 (task-180)

**Scope:** `runs/phase37/pod_s_spectral/w4_other_P9/` only. Prior dirs read-only.

## Results

- Implemented coset-simplex P9 evaluator for K fixed: p(x)=q(Kx)/|K⊥|, q∈Δ343; any q feasible P9. Baseline q=δ0 reproduces K0 R2=.006290758767102833,Rphi=.516431574789006 exactly; K1 baseline R2=.261451487651,Rphi=.429682791149.
- Searched 5730 coset-simplex points: K0 single-coset (1−ε)δ0+εδ_c all342 c ×9 eps (3078) all increased R2/Rphi (best R2 .006311023178 at c154,eps1e-5); K0 random sparse q (300) no improvement; K1 random sparse (300) no improvement; K1 single-coset (2052) no improvement.
- **No R2 below .006290758767, no Rphi below .429682791149, no R2≤0/Rphi≤0.** q=δ0 strict local min along all coset directions for K0/K1.
- Coverage: coset translates/mixtures of same K covered; different-K crystal mixtures (support union~235k) not completed due exact row cost; dense q not exhaustively optimized. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_coset_eval.py`, `scripts/02_single_coset_scan.py`, `scripts/03_random_q_search.py`; `outputs/02_single_coset_scan.json`, `outputs/03_random_q.json`.
