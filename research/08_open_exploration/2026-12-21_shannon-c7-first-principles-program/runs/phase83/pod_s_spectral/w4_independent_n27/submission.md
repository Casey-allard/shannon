# Submission — c7-pod-s/c7-s-w4, solve-phase83

**Scope:** `runs/phase83/pod_s_spectral/w4_independent_n27/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split13+14 D rebuild on full9×27 K27 per accepted candidate; no D-slicing; D allowed to change. Baseline D84931,rank9,hittingbad0 over7^9−1=40,354,606,Rphi=1.243745214507718 (lead1.2437452145094772,roundoff),R2=.7755337971436109.
- 10 random gauge/order evals (column perms/signs/rowGL9), no lower.37 structural mutation attempts (single/two-entry,column replacement,row replacement/crossover,multi-entry) ->18 accepted hitting evaluated full MITM; best mutant1.2453930699339448 >baseline; none lower.28 full D rebuilds,wall487.8s; final full hitting baseline+best bad0.
- Best remains identity baseline; no Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n27_gauge_search.py`; `outputs/01_n27_gauge_search.json`.
