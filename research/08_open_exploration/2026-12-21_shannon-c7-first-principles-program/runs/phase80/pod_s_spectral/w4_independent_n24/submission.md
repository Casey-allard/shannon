# Submission — c7-pod-s/c7-s-w4, solve-phase80

**Scope:** `runs/phase80/pod_s_spectral/w4_independent_n24/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split12+12/full hitting5764800 per candidate; no D-slicing. Current n24 validated D23163,rank8,hittingbad0,Rphi=1.0993884731213397 (lead range..1214152–.121775),R2=.6848302182847448.
- Tested54 order candidates (swap9↔11,all23 adjacent swaps,30 random swaps)+15 nonzero lower-left twists φ7×3 (random single/double+structured) all full MITM: none lower; identity baseline best;15 twists all higher (e.g.1.323870,1.257442,1.560048).71 full evals,total wall47.6s.
- Arbitrary edits/row replacements/crossover not completed (hitting5.76M expensive); honest partial coverage. No Rphi≤0/counterexample; current record holds; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n24_full_search.py`; `outputs/01_n24_full_search.json`.
