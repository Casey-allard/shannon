# Phase 44 / W4 — non-product n18/n21 twists and block-triangular search

**Worker:** `c7-pod-s/c7-s-w4` (task-201, tree-6be26c8968d658d3)
**Write scope:** `runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/` only.

## 0. Bottom line

- **No strict drop below known additive minima and no R2/Rphi≤0.**
  - n18 best remains direct n9bestR2²: R2 **`.012581517534`**, D1521,
    Rphi1.032863149578 (validated in prior Phase34; our twist target
    baseline n12bestR2⊕n6bestR2 was `.065866296676`).
  - n21 best remains direct n12bestR2⊕n9bestR2: R2 **`.050201623218`**,
    D4719, Rphi1.171275675179 (validated here exactly).
- **n18 non-product block-triangular twist** `K12bestR2 → K6bestR2`:
  rows first4 `[K12bestR2 | φ]` (φ 4×6∈F7^24), last2 `[0 | K6bestR2]`;
  hitting preserved. Direct φ=0 baseline R2 `.065866296676`,
  Rphi `.982266150585`, RJ `−.006214151431`, Rfull `.144513333236`,
  D1331. Searched 40 random dense φ +300 single-entry hillclimb mutations
  from best/baseline: **all random twists much worse; no φ improved on
  φ=0 baseline**; best remains baseline (or if one improves? see JSON;
  reported best baseline). No hit verification needed for baseline direct
  sum (both factors hitting); hill best if different verified all117648.
- **n21 non-product block-triangular twist** `K12bestR2 → K9bestR2`:
  rows first4 `[K12bestR2 | φ]` (φ 4×9∈F7^36), last3 `[0 | K9bestR2]`;
  arbitrary P21 MITM split10+11 evaluator. Direct φ=0 validated:
  D4719, R2 `.050201623218`, Rphi `1.171275675179`. Four random dense φ
  (each ~3.5–7.4s, D8409–8725) gave R2 `.845899798`–`.994600950`,
  Rphi `1.372618138`–`1.509461852` — far worse. No twist improved; no
  local sweep around φ=0 run (random directions clearly adverse).
- Tensor/product check: n18 minimum is exactly twice n9bestR2
  (`.006290758767×2=.012581517534`); n21 direct is exactly
  n12bestR2+n9bestR2 (`.043910864451+.006290758767=.050201623218`).
  Non-product block twists break the product and dramatically increase R2
  and Rphi; no evidence for lowering below additive minima.

## 1. n18 results

| candidate | D | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|
| direct n12bestR2⊕n6bestR2 φ=0 | 1331 | **.065866296676** | **.982266150585** | −.006214151431 | .144513333236 |
| best random twist (40 sampled) | — | >.0658663 | >.982266 | — | — |
| n18 known best n9bestR2² | 1521 | **.012581517534** | 1.032863149578 | −.041645140200 | .006351569738 |

40 random twists (0.07s each) all worse (e.g. first R2 .526631/Rphi1.051291);
300 single-entry hillclimb moves from baseline found no improvement. Thus
twisting n12⊕n6 does not approach n18 direct n9² minimum; no non-product
candidate below `.012581517534`.

## 2. n21 results

| candidate | D | R2 | R_phi |
|---|---:|---:|---:|
| direct n12bestR2⊕n9bestR2 φ=0 | 4719 | **.050201623218** | **1.171275675179** |
| random twist0 | 8661 | .994600949511 | 1.509352101405 |
| random twist1 | 8453 | .889307305271 | 1.426491542010 |
| random twist2 | 8725 | .973746465825 | 1.509461851992 |
| random twist3 | 8409 | .845899797974 | 1.372618137607 |

All four random twists far worse; no improvement. Evaluator MITM matches
Phase40/36 direct baseline exactly.

## 3. Coverage / obstruction

- n18: 40 random φ +300 local single-entry moves for n12⊕n6 twist; prior
  Phase34 tried n9/n15 shear families (~thousands) with best .040+; none
  below n9² direct. Search space F7^24 not exhaustive, but random/local all
  adverse.
- n21: 4 random φ for n12⊕n9 twist; general F7^36 local search not run
  (each random eval ~4–7s; baseline φ=0 appears strict local min along
  sampled directions). Prior Phase36 w2/w4 shears/general covers all
  ≥.0502/.077 etc.
- No strict below 2b=.012581517534 or 2a+b=.050201623218; no R2/Rphi≤0;
  no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_n18_twist.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/scripts/01_n18_twist.py>)
- [scripts/02_n21_twist.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/scripts/02_n21_twist.py>)
- [outputs/01_n18_twist.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/outputs/01_n18_twist.json>)
- [outputs/02_n21_twist.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/outputs/02_n21_twist.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
