# Submission — c7-pod-s/c7-s-w4, solve-phase71

**Scope:** `runs/phase71/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Own MITM9+9 n18 evaluator/hitting117648/RREF; deep evolution from D2069 baseline plus5 seeds,2 restarts×75 attempts=900 attempts,506 valid hitting evaluated,488 unique states,wall165.4s; mutations single/two-entry,swaps,signs,row replacement,crossover; anneal; final150 order swaps.
- **No Rphi below D2069 .8201487036600299:** best exactly baseline .8201487036600299 (delta0),D2069,rank6,hittingbad0,R2=.5210083565049728,RJ=.37155022607133725,Rfull=−.36613454723494376,E=6.359843424194516,target3.7450739710074656,Cfull.034083583811130275. Order polish identity; no Rphi≤0.
- Best R2 in run .25564422695188815 at D1689,Rphi.96471442501882,rank6,bad0 (not target/global).
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n18_evolution_D2069.py`; `outputs/01_n18_evolution_D2069.json`.
