# Submission — c7-pod-s/c7-s-w4, Phase 45 (task-204)

**Scope:** `runs/phase45/pod_s_spectral/w4_local_search/` only. Prior dirs read-only.

## Results

- Own n12 D-trie evaluator (D12=3^12 scanned; witness D149) validated Phase44 witness exactly: R2=.04042893361482491,Rphi=.6619989804046233,RJ=−.003234735523713894,Rfull=−.06503595227842762,E=3.84309280552469,target=2.263053643645233,Cfull=.11102302226680162; hitfull2400 true, rank4.
- **Major R2 drop via coordinate permutation:** best perm [0,1,2,4,3,5,6,7,8,9,10,11] (swap coords3,4) gives **R2=.0193907911701241** (< target .040428933615; also below n6 min .021955432225), Rphi=.6470151951342253,RJ=−.02093093216670061,Rfull=−.06503595227842762,D149; hits all2400 nonzero k true. This is a real validated drop.
- Best Rphi permutation [0,1,2,5,6,4,7,9,10,11,3,8]: Rphi=.5970109562787651,R2=.16449530878734953, hitfull true; still above target .573899143626 and n9 .429682791149 — **no Rphi drop below target**.
- Local edits/shears no improvement: 54 free last3 single-entry edits best R2 .162232814684/Rphi .624619401466; 8 row3 hitting-line replacements no improvement; 41/162 K9 single-entry edits preserve hitting342, all41 evaluated no improvement (best R2 baseline, best Rphi .661998980405); 120-step mixed hillclimb R2 unchanged, Rphi .629585777993 worse than perm.
- **No R2≤0/Rphi≤0; no counterexample.** Best R2 perm full K in outputs/01_n12_local.json (`permutations.best_R2.K`); best Rphi perm likewise. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n12_local.py`; `outputs/01_n12_local.json`.

## Addendum

Lead reports w2 combined move (swap coords3↔4 then edit row3 col6=5) gives R2=.0132830642853,D171,Rphi=.6382588224, improving on our local R2=.01939079117; our best Rphi remains .5970109563. Both still above n9 R2 .006290758767 and Rphi target .573899143626/n9 .429682791149. No further runs.
