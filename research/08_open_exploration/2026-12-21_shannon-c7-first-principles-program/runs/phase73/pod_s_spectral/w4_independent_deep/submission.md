# Submission — c7-pod-s/c7-s-w4, solve-phase73

**Scope:** `runs/phase73/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Full-kernel MITM split10+11 per candidate, full hitting823542, no D-slice shortcut.
- Deep evolution from D7317+5 seeds:210 attempts,105 valid hitting evaluated,101 unique,wall57.0s; best baseline .9694505041328032 (lead .9694505041325705,roundoff); no mutation lower.
- Independently validated w1/w2 swap[4,5]: D7317,rank7,hittingbad0,Rphi=.9689125033622359,R2=.6110452716249499 matches lead.
- Adjacent-swap polish found perm[0,2,1,3,5,4,6,7,...]: Rphi=.9689124896512205,R2=.6110453101466353,RJ=.44878233809422774,Rfull=−.41908259929044966,E7.405797397545263,target4.360997153261569,Cfull.01941101570975693,D7317,rank7,hittingbad0. Full K in outputs/02_swap45_validation.json.
- Lead reports w1 final order hillclimb .967705039632162 perm[0,2,3,1,5,4,...],R2 .6110491316828526,RJ .4487898937190815,D7317,rank7,hittingbad0 (external, not revalidated here).
- No Rphi≤0/counterexample; no lower than w1 final claimed; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_D7317_evolution.py`, `scripts/02_validate_swap45.py`; `outputs/01_n21_D7317_evolution.json`, `outputs/02_swap45_validation.json`.
