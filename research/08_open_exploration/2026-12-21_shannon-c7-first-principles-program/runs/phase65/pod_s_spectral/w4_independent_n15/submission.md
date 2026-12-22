# Submission — c7-pod-s/c7-s-w4, Phase 65 (task-255)

**Scope:** `runs/phase65/pod_s_spectral/w4_independent_n15/` only. Prior dirs read-only.

## Results

- Own MITM n15 evaluator/hitting16806/RREF; baseline new D153⊕L3 validated D459,rank5,bad0,Rphi=.7115789432432718,R2=.41531757806762615,RJ=.3330457785413019,Rfull=−.0631534692015503 (lead Rphi .7115789432432673,diff4.4e−15).
- Evolution6 seeds×2 restarts×90 steps:594 evals,594 valid hitting,583 unique states,wall20.2s; single/two-entry,cell swaps,signs,row replace,crossover.
- **No Rphi below baseline .7115789432432673:** best baseline itself (roundoff tie),no Rphi≤0; best R2 in run .09453427537395331 at D171⊕L3,D513,rank5,bad0 (not new low).
- No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n15_evolution.py`; `outputs/01_n15_evolution.json`.
