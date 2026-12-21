# Submission — c7-pod-s/c7-s-w4, Phase 21 (task-132)

**Scope:** `runs/phase21/pod_s_spectral/w4_orbit_assembly/` only. Prior dirs read-only.

## Results

- Generated all **586 monomial orbits degree≤3** under G=F7³⋊(C2³⋊S3) order16464. Counts by degree **[1,1,20,564]** verified; orbit-size sums **[1,343,58996,6784540]** equal raw monomial counts (total nonconstant6,843,879). Representatives+sizes JSON and full member lists gzip JSON (base64 uint32 codes) saved.
- Built vectorized orbit-sum evaluator and 600×586 matrix on 600 random positive affine face points p=u+αQz. SVD: svmax34.79262, svmin1.71e-19; **rank137** (tol1e-10; 121 at1e-7). Hence586 orbit sums restrict to rank137 on P3, **449 dependencies**, matching w1/w2 full assembly rank137.
- Rank<586 ⇒ coefficients of L_C0* nonunique; least-squares residual7.3e-14 with mixed nonunique coefficients (296 neg/290 pos), not a certificate. Full586 LP **infeasible** per lead/w1/w2: w1 b·y=-.00283555, min A^Ty≈-1.7e-18; w2 -0.00130788/min≈-8.7e-19. No degree≤3 invariant Handelman certificate in this ansatz. Needs higher degree/non-invariant/nonlinear proof; no proof/counterexample R_full≥0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_orbit_generation.py`, `scripts/02_orbit_rank_eval.py`; `outputs/orbits_degree0123_reps_sizes.json`, `outputs/orbits_degree0123_members.json.gz`, `outputs/orbit_rank_eval.json`.
