# Submission — c7-pod-s/c7-s-w4, Phase 61 (task-243)

**Scope:** `runs/phase61/pod_s_spectral/w4_independent_search_D153/` only. Prior dirs read-only.

## Results

- Evolutionary search from D153 + D141/D149/D171/identity seeds:562 evals,562 valid hitting,549 unique states,wall28.3s; single-entry/column swaps/sign flips/row replacement.
- **No genuine Rphi below D153 .5650165430592486:** best Rphi=.5650165430524434 is same D153 K numeric diff−6.8e−12; D153,rank4,hittingbad0; R2=.3432971489908172,RJ=.2573691867855956,Rfull=−.14757344989641386,E=4.034708077850381,target=2.3758887122106733,Cfull=.10770974002124672. No Rphi≤0.
- **Bonus new deep-negative R2:** **R2=−.09185907847529462**, Rphi=.6263511276327378,RJ=−.1561353405548016,Rfull=−.2079607924803506,E=4.140854551041586,target=2.438394401006458,Cfull=.1074818149987799,D173,rank4,hitting2400 bad0. Full RREF K in outputs/01_evolution_D153.json `best_R2.K`; deeper than Phase46 −.025739/−.012315 and Phase60 .000564. Rphi remains positive; needs audit.
- No Rphi≤0 counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_evolution_D153.py`; `outputs/01_evolution_D153.json`.
