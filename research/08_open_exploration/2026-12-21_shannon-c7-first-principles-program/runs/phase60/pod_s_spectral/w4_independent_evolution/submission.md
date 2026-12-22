# Submission — c7-pod-s/c7-s-w4, Phase 60 (task-240)

**Scope:** `runs/phase60/pod_s_spectral/w4_independent_evolution/` only. Prior dirs read-only.

## Results

- Own evaluator/hitting2400/RREF evolution over4 seeds×2 restarts×140 mutations;452 evals,452 valid hitting,438 unique,wall18.5s.
- **No genuine Rphi below .5692533082091198:** best Rphi=.5692533082091193 (delta−5e−16 roundoff, same D141 seed/order),D141,rank4,hittingbad0; R2=.3415892356811643,RJ=.2683432305131226,Rfull=−.047301849339272284,E=3.812281431596304,target=2.2449099777066657,Cfull=.11106850250167996. No Rphi≤0.
- **Bonus new low positive R2** at D171: R2=.0005645459703491618,Rphi=.5987458024108716,RJ=−.08322629035091245,Rfull=−.20070418698672698,E=4.128111492897207,target=2.4308904905821866,Cfull=.10750839906863438; independently verified rank4,hitting2400 bad0. Full RREF K in outputs/01_evolution.json `best_R2.K`. This beats prior positive n12 R2 minima .013283/.019391/.040429 but remains positive and above Phase46 negative-R2 counterexamples.
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_evolution.py`; `outputs/01_evolution.json`.
