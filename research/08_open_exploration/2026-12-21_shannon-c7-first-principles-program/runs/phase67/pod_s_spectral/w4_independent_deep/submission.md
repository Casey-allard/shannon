# Submission — c7-pod-s/c7-s-w4, solve-phase67

**Scope:** `runs/phase67/pod_s_spectral/w4_independent_deep/` only. Prior dirs read-only.

## Results

- Own n15 deep evolution from D539 record +7 seeds:840 evals,840 valid,819 unique,wall42.9s; no improvement over D539 `.7019461729036869` (roundoff tie). Own n18 D1617 order search500 random+2000 swaps no improvement over `.8544368358573374`.
- Independently validated w1 new n15 K15 record: D451,rank5,hitting16806 bad0,Z4.349988393135242,Rphi=.700007271216625 (lead .7000072712166232),R2=.4257401471622262,RJ=.3307104473219753,Rfull=−.1622792867879559,E=5.028424058018903,target=2.9610508936797304,Cfull=.060884807185510106.
- Constructed/verified n18=K15new⊕L3: D1353,rank6,hitting117648 bad0,Rphi=.8524979341702843,R2=.5069913582508887,RJ=.4119616584106236,Rfull=−.08102807569930182,E=5.792672021130103,target=3.4110879406854475,Cfull=.035790962378053,Z=5.836946568352741.
- **Further n18 order improvement:** perm [1,2,0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17] gives Rphi=.8524971950493065,R2=.5069829058406499,D1353,rank6,hitting bad0. Full ordered K18 in outputs/03_verify_newcandidate.json.
- Local K15 single edits:450 tried,217 hitting rank5 evaluated, no improvement over w1 candidate. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n15_evolution_d539.py`, `scripts/02_n18_order.py`, `scripts/03_verify_newcandidate_local.py`; `outputs/01_n15_evolution_d539.json`, `outputs/02_n18_order.json`, `outputs/03_verify_newcandidate.json`.
