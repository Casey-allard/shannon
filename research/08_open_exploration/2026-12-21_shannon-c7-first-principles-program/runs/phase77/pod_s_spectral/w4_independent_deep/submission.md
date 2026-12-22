# Submission — c7-pod-s/c7-s-w4, solve-phase77

**Scope:** `runs/phase77/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split10+11/full hitting823542 every eval, no D-slicing.
- Current ordered D7633 validated D7633,rank7,hitbad0,Rphi=.9594114929008253 (lead .9594114929005944),R2=.6098371161031508.
- Adjacent20 swaps+30 random swap hillclimb no improvement;100 hitting-filtered mutation attempts (37 valid) full MITM no improvement; identity best;87 full MITM evals beyond seeds,wall29.6s.
- Extra seed baselines higher: orderedD7317 .9677050396323876,D7633base .9606797317420623,D6207 .9726393666139064,D6193 .984332360392516,D6273 .988771071438947.
- No Rphi≤0/counterexample; current record holds; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_ordered959_search.py`; `outputs/01_n21_ordered959_search.json`.
