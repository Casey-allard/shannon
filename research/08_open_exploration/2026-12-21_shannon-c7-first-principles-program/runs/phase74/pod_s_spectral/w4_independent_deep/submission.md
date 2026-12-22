# Submission — c7-pod-s/c7-s-w4, solve-phase74

**Scope:** `runs/phase74/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split10+11 per eval, full hitting823542, no D-slice shortcut. Ordered current K21 validated D7317,rank7,hittingbad0,Rphi=.9677050396323876 (lead .967705039632162),R2=.6110491316831999.
- Order polish: all20 adjacent swaps +30 random-swap hillclimb steps no improvement; identity best.30 hitting-filtered subspace mutation attempts (3 valid) no improvement. Total54 full MITM evals,wall41.6s; best baseline identity.
- No Rphi≤0/counterexample; current ordered record holds. Multi-seed deep evolution partial/cut; honest coverage note. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_ordered_search.py`; `outputs/01_n21_ordered_search.json`.
