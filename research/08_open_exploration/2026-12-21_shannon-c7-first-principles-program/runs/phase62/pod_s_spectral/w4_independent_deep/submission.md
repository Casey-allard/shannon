# Submission — c7-pod-s/c7-s-w4, Phase 62 (task-246)

**Scope:** `runs/phase62/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Evolution from8 seeds (NEW_D153,OLD_D153,D141,D149,D171,K6r²,Kstar²,identity),2 restarts×80 steps:573 evals,573 valid hitting,552 unique states,wall30.1s; single/two-entry,swaps,signs,row replacement,crossover.
- **No genuine Rphi below new record .5590882802896164:** best Rphi=.5590882802896151, delta−1.33e−15 roundoff, same NEW_D153 record; D153,rank4,hittingbad0; R2=.33406636697896586,RJ=.2517945674526274,Rfull=−.14440468029020392,E=4.029036883450889,target=2.372549157898807,Cfull=.10772813676838937. No Rphi≤0.
- Best R2 in run D171 .013283064285295687,Rphi.6382588223950361,D171,rank4,bad0; no new negative R2 (Phase61 deep-negative remains elsewhere).
- New D153 record holds; no counterexample to Rphi positivity; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_evolution_newD153.py`; `outputs/01_evolution_newD153.json`.
