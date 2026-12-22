# Submission — c7-pod-s/c7-s-w4, Phase 53 (task-228)

**Scope:** `runs/phase53/pod_s_spectral/w4_independent_n21/` only. Prior dirs read-only.

## Partial results at wrap

- Implemented n21 18+3 block-syndrome shear evaluator; **only s=0 baselines completed for two bases before third-base block bug crashed script; no nonzero shears evaluated.**
- n18 n9phi²⊕line s0: D5043,Rphi=1.011856245251924,R2=.6041541863916176,RJ=.4865103573636671,Rfull=−.013037673952462026,E=6.566823679618614,target=3.866956903557718,Cfull=.02119649948424905 (matches w3 baseline).
- n18 D141⊕K6min⊕line s0: D4653,Rphi=1.0185913755041502,R2=.5947952367193841,RJ=.49548546105156444,Rfull=.08212047282792811,E=6.346920952313383,target=3.7374644105426595,Cfull=.021936905378639963 (matches w2 baseline).
- No nonzero shear beat .859365582278 or .998936099358; no Rphi≤0; no counterexample/new record. Known w3 n21 additive best .998936099358.
- Script bug `get_block` on H3 blocks unpatched; partial JSON saved. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_shears.py`; `outputs/01_n21_shears_partial.json`.
