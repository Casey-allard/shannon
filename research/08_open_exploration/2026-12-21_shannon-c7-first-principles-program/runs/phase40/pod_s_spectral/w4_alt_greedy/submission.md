# Submission — c7-pod-s/c7-s-w4, Phase 40 (task-189)

**Scope:** `runs/phase40/pod_s_spectral/w4_alt_greedy/` only. Prior dirs read-only.

## Results

- Alternative large-pool greedy systematic cover found **new general n21 hitting G=[I7|14 cols]** (seed20261240, pool16000=10000 random+1500 each support1–4). Residual history [46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0], residual0 step14,35.7s.
- Verified new G: rank7, all823543 words, nonzero823542, hitting_bad0; MITM D21 size8609, max|G D^t|=0, Z7.832192218161. Metrics: **R2=1.035291962244, R_phi=1.555506545093, R_J=.794299507409, R_full=−.829200746572, E_a=8.181779370661, target=4.817943919975, C_full=.018522979670.**
- Reevaluated Phase39 w1 G: D9533,R2=1.082317860029,Rphi=1.594580738673,RJ=.786685063193,Rfull=−.927891573025,Ea8.334282935661,target4.907747566648,Cfull=.018688330383 (matches w1). New G improves R2 by .047026 and Rphi by .039074 over w1 but remains far above n21 direct best R2 .050201623218 and n9 .006290758767; no R2/Rphi≤0 or drop below known minima.
- Second trial seed20261242 pool14000 also residual0 (24.8s), exact G saved unevaluated in outputs/01_alt_greedy_extra.json; stopped per lead. Full exact new G in outputs/02_verify_eval.json. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_alt_greedy.py`, `scripts/02_verify_eval.py`; `outputs/01_alt_greedy.json`, `outputs/01_alt_greedy_extra.json`, `outputs/02_verify_eval.json`.
