# Phase 53 / W4 — n21 18+3 shear scan (partial at wrap)

**Worker:** `c7-pod-s/c7-s-w4` (task-228, tree-6be26c8968d658d3)
**Write scope:** `runs/phase53/pod_s_spectral/w4_independent_n21/` only.

## Status / bottom line

- Implemented block-product n21 18+3 shear evaluator (n18 blocks from D12/D9/D6
  syndrome groups + L3 line) and validated **s=0 additive baselines for two
  bases**. A block-lookup bug on the third base (D141⊕H3²) crashed the script
  before it wrote JSON; **no nonzero n21 shear completed before wrap**.
- Completed s=0 baselines (honest partial results):
  - **n18 n9phi²⊕line**: D=5043, Rphi **`1.011856245251924`**,
    R2 `.6041541863916176`, RJ `.4865103573636671`,
    Rfull `−.013037673952462026`, E=6.566823679618614,
    target=3.866956903557718, Cfull=.02119649948424905.
    (Matches w3 n18best×H3 baseline1.01185624523,D5043.)
  - **n18 D141⊕K6min⊕line**: D=4653, Rphi **`1.0185913755041502`**,
    R2 `.5947952367193841`, RJ `.49548546105156444`,
    Rfull `.08212047282792811`, E=6.346920952313383,
    target=3.7374644105426595, Cfull=.021936905378639963.
    (Matches w2 baseline1.01859137550,D4653.)
- **No n21 shear beat `.859365582278` or `.998936099358` because no nonzero
  shear samples completed.** No Rphi≤0; no counterexample; no new record.
- Known reference: w3 additive n21 best D141×n9bestRphi `.998936099358`
  (D5781,R2 .6030407233,Rfull−.09444629186); our s0 values above are higher.

## Files / honesty note

- Partial JSON saved as `outputs/01_n21_shears_partial.json`; the script
  `scripts/01_n21_shears.py` contains the buggy `get_block` for H3 blocks
  (`y[0]` on int when m==1 is3 block) and had no time to fix/rerun before
  lead wrap. No nonzero shear results exist; coverage=2 s0 baselines only.
- No n18 local orders/perms/signs in this phase; no finite-only Θ(C7) claim.

## Files

- [scripts/01_n21_shears.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_s_spectral/w4_independent_n21/scripts/01_n21_shears.py>)
- [outputs/01_n21_shears_partial.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_s_spectral/w4_independent_n21/outputs/01_n21_shears_partial.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_s_spectral/w4_independent_n21/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase53/pod_s_spectral/w4_independent_n21/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
