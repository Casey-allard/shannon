# Submission — c7-pod-s/c7-s-w4, solve-phase76

**Scope:** `runs/phase76/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split10+11/full hitting823542 per eval; no slicing.
- Current D7633 validated D7633,rank7,hitbad0,Rphi=.9606797317420623 (lead .9606797317418057),R2=.6198393001169116.
- Adjacent20 swaps+30 random swap hillclimb no improvement;80 hitting-filtered mutation attempts (25 valid) full MITM no improvement; identity best;75 full evals beyond baseline seeds,wall26.8s.
- Extra seeds full MITM: orderedD7317 .9677050396323876,D6207 .9726393666139064,D6193 .984332360392516,D6273 .988771071438947 all higher.
- No Rphi≤0/counterexample; current record holds; multi-seed deep SA partial/cut; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_D7633_search.py`; `outputs/01_n21_D7633_search.json`.
