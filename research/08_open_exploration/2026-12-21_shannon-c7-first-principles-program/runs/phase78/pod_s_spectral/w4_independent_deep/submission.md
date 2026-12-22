# Submission — c7-pod-s/c7-s-w4, solve-phase78

**Scope:** `runs/phase78/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split10+11/full hitting823542 every eval, no D-slicing.
- Current ordered D7721 validated D7721,rank7,hitbad0,Rphi=.9468978101684291 (lead .9468978101681191),R2=.6035790071971512.
- Adjacent20 swaps+30 random swap hillclimb no improvement;120 hitting-filtered mutation attempts (29 valid) full MITM no improvement; identity best;79 full MITM evals beyond seeds,wall34.3s.
- Extra seeds all higher: orderedD7633 .9594114929008253,D7633base .9606797317420623,D6207 .9726393666139064,D6193 .984332360392516,D6273 .988771071438947.
- No Rphi≤0/counterexample; current record holds; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_D7721_search.py`; `outputs/01_n21_D7721_search.json`.
