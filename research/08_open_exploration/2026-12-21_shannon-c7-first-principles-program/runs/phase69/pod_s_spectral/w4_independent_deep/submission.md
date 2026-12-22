# Submission — c7-pod-s/c7-s-w4, solve-phase69

**Scope:** `runs/phase69/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- n15 deep evolution from final D563 +10 seeds:1040 evals,1040 valid hitting,1014 unique,wall61.0s; no genuine improvement over D563 Rphi .6874849560509868 (best .6874849560509926 roundoff;lead value). n15 final D563 validated D563,rank5,hitting16806 bad0,Rphi .6874849560509926,R2 .4250354480634222.
- n18 final K18=D563⊕L3 independently verified D1689,rank6,hitting117648 bad0,Rphi .8399756190046603 (lead .8399756190046381),R2 .5062866591521034,RJ .38921505266344747,Rfull −.19372376396909718,E5.992889329447282,target3.528988426579691,Cfull.035605161609234846,Z5.83694656835274. Order search500 rand+1200 swaps identity remains best/no improvement.
- No Rphi≤0/counterexample; final records hold. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n15_evolution_d563.py`, `scripts/02_n18_final_verify_order.py`; `outputs/01_n15_evolution_d563.json`, `outputs/02_n18_final_verify_order.json`.
