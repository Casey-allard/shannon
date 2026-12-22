# Submission — c7-pod-s/c7-s-w4, Phase 44 (task-201)

**Scope:** `runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/` only. Prior dirs read-only.

## Results

- n18 block twist n12bestR2→n6bestR2 (φ4×6): direct φ=0 baseline R2=.065866296676,Rphi=.982266150585,RJ=−.006214151431,Rfull=.144513333236,D1331. 40 random twists all worse;300 single-entry hillclimb moves no improvement; best baseline, no hit verification change. Known n18 best remains n9bestR2² R2=.012581517534,D1521; no non-product below.
- n21 block twist n12bestR2→n9bestR2 (φ4×9): direct φ=0 validated R2=.050201623218,Rphi=1.171275675179,D4719. Four random dense twists (D8409–8725) R2 .845899798–.994600950,Rphi1.372618138–1.509461852 far worse; no improvement. General MITM evaluator matches known direct baseline.
- Tensor check: n18 min=2×.006290758767=.012581517534; n21 direct=.043910864451+.006290758767=.050201623218. Non-product twists break product and increase both metrics.
- **No strict below 2b=.012581517534 or 2a+b=.050201623218; no R2/Rphi≤0; no counterexample.** n21 full F7^36 local search not run (random eval~4–7s); n18 F7^24 not exhaustive but sampled/local adverse. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n18_twist.py`, `scripts/02_n21_twist.py`; `outputs/01_n18_twist.json`, `outputs/02_n21_twist.json`.
