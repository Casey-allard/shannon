# Phase 64 / W4 — independent Iq/R_phi ratios and adversarial ratio search

**Worker:** `c7-pod-s/c7-s-w4` (task-252, tree-6be26c8968d658d3)
**Write scope:** `runs/phase64/pod_s_spectral/w4_independent_ratios/` only.

## 0. Bottom line

- Computed exact uniform-crystal
  `Iq = ln|K⊥| − ln Z − target = ln M − ln Z − E[a]ln(1/u1)`
  (M=7^(n−dimK)), `Rphi=ΣEφ(C_i)−target` for 17 crystals and 14 additive
  products/factor combinations; all natural logs. Products additive in
  Iq,Rphi,R2; their ratio is the Rphi-weighted average of factor ratios, so
  **no product exceeds its best factor ratio** (verified numerically).
- **Maximum observed Iq/Rphi = `21.496772364529036` at n12 D153 new record**
  (Iq `12.018593493061891`, Rphi `.5590882802896164`, D153; Rphi/Iq
  `.046523`). Minimum observed ratio `17.705751583681767` at n9 C0 baseline
  (Iq `9.143809173183712`, Rphi `.516431574789006`).
  Other key ratios: n3 H `.20.6422383821`; n6 Rphi-min `20.7280031749`;
  n9 C1 bestRphi `21.1432648621`; n12 D141 gap `21.3371314634`; n12 D153
  old `21.265313532`; n12 D141 identity `21.164402854`; n15 new `21.313646578`;
  n18 new `21.230155208`; n21 new `21.343151274`; negative-R2 D171
  `.19.4953` (n12), D149 edit `.18.3460` (n12) — negative-R2 crystals have
  **lower** ratios, not adversarial high ones.
- **General coset-simplex q ratio search at n9 C1** (own evaluator with
  `Iq=ln|H|+H(q)−Σ_a q_a H(row_a)`, `Rphi` sequential):
  base vertex q=δ0 Iq `9.08489705994452`, Rphi `.42968279114913`,
  ratio `21.14326486208`. All342 single-coset mixtures ε=1e−3 and120 random
  sparse q (k=2,3,4,5,6,8) gave **max ratio `20.9255661722223`** (k=2,
  Rphi `.4341003556205`, Iq `9.0837957169213`) and **min Rphi
  `.4341003556205`**, both strictly above base Rphi / below base ratio.
  No interior/mixed q increased Iq/Rphi or lowered Rphi below vertex.
- **No Rphi≤0 candidate; no ratio blow-up observed.** All observed ratios
  lie in [17.71,21.50]; products cannot exceed factor max. Cannot prove
  `Iq≤C Rphi` uniformly from finite data; ratio would grow only if Rphi→0
  while Iq stays bounded below, not observed. No finite-only Θ(C7) claim.

## 1. Formulas / table (excerpt; full in outputs/01_ratios.json)

Uniform crystal: D=K⊥∩{0,±1}^n, Z=Σ_{d∈D}u1^{wt(d)},
target=E_d[a(d)]ln1/u1, `Iq=ln M−lnZ−target`; `Rphi=Σ_i Eφ(C_i)−target`.

| crystal | n | D | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|---:|---:|
| n3 H line | 3 | 3 | 3.147748616 | .152490663 | 20.642238382 |
| n6 Rphi-min | 6 | 11 | 6.153053940 | .296847404 | 20.728003175 |
| n6 K* | 6 | 11 | 6.153053940 | .328194578 | 18.748188859 |
| n6 R2-min | 6 | 11 | 6.153053940 | .327422050 | 18.792423833 |
| n9 C0 baseline | 9 | 39 | 9.143809173 | .516431575 | **17.705751584** |
| n9 C1 Rphibest | 9 | 41 | 9.084897060 | .429682791 | 21.143264862 |
| n12 D141 gap | 12 | 141 | 12.146232673 | .569253308 | 21.337131463 |
| n12 D141 identity | 12 | 141 | 12.146232673 | .573899144 | 21.164402854 |
| n12 D153 new | 12 | 153 | 12.018593493 | .559088280 | **21.496772365** |
| n12 D153 old | 12 | 153 | 12.015253939 | .565016543 | 21.265313532 |
| n12 D149 witness | 12 | 149 | 12.128089007 | .661998980 | 18.320404361 |
| n12 D171 base | 12 | 171 | 11.960252160 | .638258822 | 18.738874796 |
| n12 D171 negperm | 12 | 171 | 11.960252160 | .613493723 | 19.495313000 |
| n12 D149 edit | 12 | 149 | 12.076019365 | .658238108 | 18.345974226 |
| n12 K6r² | 12 | 121 | 12.306107879 | .593694809 | 20.728003175 |
| n12 Kstar² | 12 | 121 | 12.306107879 | .656389157 | 18.748188859 |

Products (additive):
| product | n | Iq | Rphi | ratio |
|---|---:|---:|---:|---:|
| n15 new D153+L3 | 15 | 15.166342109 | .711578943 | 21.313646578 |
| n15 old D141+L3 | 15 | 15.293981289 | .721743971 | 21.190313879 |
| n18 new D153+K6min | 18 | 18.171647433 | .855935685 | 21.230155208 |
| n18 old n9phi² | 18 | 18.169794120 | .859365582 | 21.143264862 |
| n18 D141+K6min | 18 | 18.299286613 | .866100713 | 21.128358801 |
| n21 new D153+n9phi | 21 | 21.103490553 | .988771071 | 21.343151274 |
| n21 old D141+n9phi | 21 | 21.231129733 | .998936099 | 21.253741603 |
| n21 old n9base²+H3 | 21 | 21.435366962 | 1.185353813 | 18.083517964 |
| n21 old D141+K6min+L3 | 21 | 21.447035229 | 1.018591376 | 21.055582979 |
| n15 negR2 D171+L3 | 15 | 15.108000776 | .765984386 | 19.723640646 |
| n18 negR2 D171+K6min | 18 | 18.113306100 | .910341128 | 19.897273175 |
| n21 negR2 D171+n9phi | 21 | 21.045149220 | 1.043176515 | 20.174101820 |
| n15 D149+L3 | 15 | 15.275837623 | .814489643 | 18.755103576 |
| n21 D149+n9phi | 21 | 21.212986067 | 1.091681772 | 19.431474098 |

Max ratio `n12_D153_new` 21.49677; `Rphi/Iq = 0.55908828/12.01859349 = 0.046523`. Products:
new records ratios are Rphi-weighted averages; max factor n12 D153 new
dominates; n3/n6 ratios lower; no product exceeds21.49677.

## 2. Coset q generalization / adversarial search

`p(x)=q(Kx)/|H|`, H=7^6 n9; `H(p)=ln|H|+H(q)`,
`Iq=ln|H|+H(q)−Σ_a q_a H(row_a)`. Evaluated at n9 C1:
- base q=δ0: `Iq=9.08489705994452`, Rphi `.42968279114913`, ratio21.14326486208.
- 342 single-coset mixtures +120 random sparse q supports2–8: max ratio
  `20.92556617222` (k=2, Rphi `.43410035562`, Iq `9.08379571692`); min Rphi
  `.43410035562`; **no q beat vertex ratio or lowered Rphi**.
- Mixed/interior q strictly worse at this K; no Rphi→0 / ratio growth found.
  No proof of uniform `Iq≤C Rphi`; all observed ratios bounded ~[17.7,21.5];
  high-ratio adversarial candidates are instead new high-Rphi-efficiency
  crystals (D153 max), not small-Rphi points. No finite-only Θ(C7) claim.

## 3. Files / timings

- Main table ~2.1s; coset search ~3.0s; total ~5s.
- [scripts/01_ratios.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/scripts/01_ratios.py>)
- [scripts/02_coset_ratio.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/scripts/02_coset_ratio.py>)
- [outputs/01_ratios.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/outputs/01_ratios.json>)
- [outputs/02_coset_ratio.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/outputs/02_coset_ratio.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase64/pod_s_spectral/w4_independent_ratios/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
