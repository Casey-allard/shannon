# Submission — c7-pod-s/c7-s-w4, Phase 34 (task-171)

**Scope:** `runs/phase34/pod_s_spectral/w4_n18_search/` only. Prior dirs read-only.

## Results

- n18 MITM D-trie evaluator (9+9; F7^6 syndrome matching; D18 implicit3^18). Validated direct n9bestR2⊕n9bestR2: A1521,R2=.012581517534,Rphi=1.032863149578,RJ=−.0416451402,Rfull=.006351569738; n15best⊕line baseline: A1287,R2=.109497402081,Rphi=.996344287938,RJ=.048859725646,Rfull=.132598107036 (matches assignment).
- Searched **3324** n18 hitting planes (triangular shears A/B/C, local parameter mutations, coordinate permutation hillclimb): **no R2 below n9 .006290758767, no R2≤0, no Rphi≤0.**
- Best n18 R2 remains direct sum n9bestR2⊕n9bestR2 **.012581517534**; best n18 Rphi `.912006041902` (permutation hillclimb; A1681,R2=.394621661,RJ=.275017504,Rfull=−.094288885). Baseline n9R2⊕n9Phi Rphi .946114366, R2 .267742246; K6best^3 R2 .065866297,Rphi .982266151.
- Best candidates verified hitting all117,648 nonzero k∈F7^6. Full 6×18 matrices in outputs/02_search18.json (`best_R2.K`,`best_R_phi.K`). No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_n18_eval.py`, `scripts/02_search18.py`; `outputs/02_search18.json`.
