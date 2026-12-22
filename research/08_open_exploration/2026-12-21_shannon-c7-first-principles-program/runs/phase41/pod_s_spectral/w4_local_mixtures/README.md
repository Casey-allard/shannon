# Phase 41 / W4 — P6 local/coset/different-K crystal mixtures

**Worker:** `c7-pod-s/c7-s-w4` (task-192, tree-6be26c8968d658d3)
**Write scope:** `runs/phase41/pod_s_spectral/w4_local_mixtures/` only.

## 0. Bottom line

- Implemented n6 P6 coset-simplex evaluator over K⊥ cosets (49 cosets; each
  coset size7^4=2401) and an arbitrary-support P6 evaluator for mixtures of
  distinct crystals. Validated known n6 crystals exactly:
  - **n6 R2-min orbit5** K=[[0,1,0,1,2,3],[1,2,2,0,5,3]]: R2
    `.021955432225`, Rphi `.327422050195`, RJ `−.011568915343`, Rfull
    `.048171111079`;
  - **K***: R2 `.030747107975`, Rphi `.328194578472`, RJ
    `−.020398119960`, Rfull `.048171111079`;
  - **lead K**: R2 `.190253473026`, Rphi `.328820050559`, RJ
    `.105648766899`, Rfull `−.065347000818`;
  - **Rphi-min plane** [[0,2,0,6,4,0],[2,2,6,0,2,4]]: R2 `.171954789950`,
    Rphi **`.296847404341`**, RJ `.145891019450`, Rfull `.048171111079`.
- **Single-coset scans** (48 nonidentity cosets ×7 eps∈[1e-5,.5] =336
  per crystal) for orbit5, Rphi-min, K*: all mixtures strictly increased
  R2/Rphi; baseline δ0 remains best. Random sparse coset-simplex q
  (m=2,3,4,6,8,12,20, 8 each =56 per crystal) for orbit5 and Rphi-min also
  no improvement. No q=δ0 direction lowers either metric.
- **Different-K crystal mixtures** (arbitrary P6 evaluator, support4753 etc):
  6 pairs ×5 t values =30 plus one equal-weight triple; all mixture R2/Rphi
  much larger than both component minima. Best trivial tiny-t pair:
  K*+0.1 Rphi-min → R2 `.294724269907`, Rphi `.632375252722`;
  best Rphi pair Rphi-min+0.1 lead → R2 `.423432329098`, Rphi
  `.618428656909`; triple orbit5+K*+Rphi-min equal weights R2
  `1.249428935780`, Rphi `1.471312889071`. **No R2 below `.021955432225`,
  no Rphi below `.296847404341`, no R2/Rphi≤0.**
- Full HiGHS random-objective vertex sampling of P6 (15625×117649) not run
  here; w1/w2 own vertices/LP. Our search covers all 49 coset directions
  around three crystals, random sparse coset q, 30 pair mixtures and a
  triple at fixed t grid. No finite-only Θ(C7) claim.

## 1. Results detail

### Coset scans (outputs/01_n6_coset.json)

| crystal | base R2 | base Rphi | tested coset q | best R2 | best Rphi |
|---|---:|---:|---:|---:|---:|
| orbit5 R2-min | .021955432225 | .327422050195 | 336+56 | **.021955432225** | .327422050195 |
| Rphi-min | .171954789950 | .296847404341 | 336+56 | .171954789950 | **.296847404341** |
| K* | .030747107975 | .328194578472 | 336 | **.030747107975** | .328194578472 |

All single-coset rays `(1−ε)δ0+εδ_c` increase both metrics; no coset translate
mixture improves.

### Distinct-K mixtures (outputs/02_mix_diffK.json)

Arbitrary P6 row `q(y|x)=p_y W_xy/θ^{-6}` normalized per row; sequential
prefix collision recursion. Pairs tested orbit5/Rphi-min, orbit5/K*, orbit5/lead,
K*/Rphi-min, K*/lead, Rphi-min/lead at t=.1,.25,.5,.75,.9 (weights
(1−t)p_A+t p_B). All hump-shaped with large positive R2/Rphi; support4753.

| mixture | t | support | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|---:|
| K* + Rphi-min (best mixture R2) | .1 | 4753 | .294724269907 | .632375252722 | .197146436149 | .170852296566 |
| Rphi-min + lead (best mixture Rphi) | .1 | 4753 | .423432329098 | .618428656909 | .356770376756 | .169478911424 |
| orbit5+K*+Rphi-min triple | 1/3 each | 7057 | 1.249428935780 | 1.471312889071 | 1.101117341387 | 1.134582893850 |

No pairing/triple lowers below individual minima; R2/Rphi remain strictly
positive. No negative Rfull issue affects R2/Rphi.

## 2. Coverage / timing / obstruction

- n6 coset evaluator: ~1126 fast evaluations (<1s total).
- arbitrary P6 different-K evaluator: ~3–7s per eval; 31 mixtures ~207s.
- No LP vertices sampled in this worker (full matrix build/HiGHS delegated to
  w1/w2; no local HiGHS vertex run completed here). Mixtures of >3 different
  crystals and interior/non-uniform distributions beyond coset-simplex not
  exhaustively searched; different-K mixtures at other t could be sampled but
  fixed-grid all strongly worse. No proof of global P6 min; no counterexample
  to positivity; no finite-only Θ(C7) claim.

## 3. Files

- [scripts/01_n6_coset.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/scripts/01_n6_coset.py>)
- [scripts/02_mix_diffK.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/scripts/02_mix_diffK.py>)
- [outputs/01_n6_coset.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/outputs/01_n6_coset.json>)
- [outputs/02_mix_diffK.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/outputs/02_mix_diffK.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase41/pod_s_spectral/w4_local_mixtures/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
