# Phase 28 / W4 — n=9 hitting-plane search/optimization for low R2/R_phi

**Worker:** `c7-pod-s/c7-s-w4` (task-153, tree-6be26c8968d658d3)
**Write scope:** `runs/phase28/pod_s_spectral/w4_n9_search_opt/` only.

## 0. Bottom line

- Built a large family of n=9 hitting planes: take any n=6 hitting plane
  `K6=span(v1,v2)` and append `h3=(1,2,3)` with arbitrary shear
  `phi=(phi1,phi2)`, `K9=span((v1,phi1),(v2,phi2),(0,h3))`. Every such K9 is
  hitting (nonzero first6 component hits in n6; zero first6 component hits in
  the last3 line).
- Searched 101 n6 planes (top R2/R_phi plus random plus lead) × 25 shears
  (zero+24 random) plus 300 hill-climb mutations for each of R2 and R_phi;
  total **3125** n9 evaluations (~4.3 s) + 6000 extra local mutations.
  Row-normalized evaluator as in Phase27; coordinate order 0..8 fixed
  (R2/R_phi order-dependent).
- **Best R2 = `+.006290758767`** (positive), below n6 threshold
  `.021955432225`; best candidate:
  `v1=(4,5,0,2,5,1), v2=(5,3,4,5,5,6)`, `phi=[[1,6],[0,1],[0,1]]`,
  K rows `(v1,phi1),(v2,phi2),(0,h3)`; A_size39,
  `R_phi=.5164315748`, `R_J=−.0208225701`, `R_full=+.0031757849`.
- **Best R_phi = `+.429682791149`**, NOT below n6 min `.296847404341`;
  candidate base `v1=(6,4,4,4,2,1),v2=(6,6,1,4,2,2)`,
  `phi=[[3,0],[6,3],[0,4]]`, A_size41; `R2=.2614514877`,
  `R_J=.2026295731`, `R_full=−.0471444425`.
- **No R2≤0 or R_phi≤0 found.** Some R_J/R_full negatives appear (1874
  evaluations had at least one nonpositive metric; mostly R_J/R_full); R2 and
  R_phi stayed positive in every tested plane. Lead K6⊕K3 baseline verified:
  `R2=.2715046841`, `R_phi=.4813107135`, `R_J=.1868999780`,
  `R_full=+.0159042103`.
- No n9 failure to positivity of R2/R_phi; R2 improved below n6 min but
  positive; R_phi minimum remains above n6 min. No finite-only Θ(C7) claim.

## 1. Search design / coverage

n6 source: Phase27 Pod E w2 `01_scan_hitting_planes.json` (647 distinct hitting
2D planes, lead K included). Candidate bases selected: 40 lowest R2, 40 lowest
R_phi, 25 random, union + lead =101.

For each base K6:
- shear φ=0 and 24 random 3×2 matrices over F7;
- construct K rows `[v1 | φ1]`, `[v2 | φ2]`, `[0,0,0,0,0,0,h3]`;
- verify hitting all nonzero k∈F7³ (342);
- enumerate `A=D9∩K⊥` (D9 19683 vectors), weights u1^{a(d)};
  `Z,C_full,E,target`; `R_full=−ln C−target`;
- sequential conditional rows over d∈A grouped by prefixes (order coordinates
  0..8) for `R_J,R2,R_phi`; φ(C) min 7-symbol entropy at collision C.

Then hill-climb 300 mutations of φ per objective from best candidates; a second
script ran 3000 additional mutations around each best (no further improvement).

## 2. Results table

| candidate | R2 | R_phi | R_J | R_full | A |
|---|---:|---:|---:|---:|---:|
| lead K9=K6lead⊕K3 | .2715046841 | .4813107135 | .1868999780 | +.0159042103 | 39 |
| three lines K3³ | .2437536333 | .4574719889 | .2437536333 | +.2437536333 | 27 |
| **best R2** | **+.0062907588** | .5164315748 | −.0208225701 | +.0031757849 | 39 |
| **best R_phi** | .2614514877 | **+.4296827911** | .2026295731 | −.0471444425 | 41 |
| n6 thresholds (w2) | .0219554322 | .2968474043 | — | — | — |

Best R2 base `(4,5,0,2,5,1),(5,3,4,5,5,6)` φ `[[1,6],[0,1],[0,1]]`.
Best R_phi base `(6,4,4,4,2,1),(6,6,1,4,2,2)` φ `[[3,0],[6,3],[0,4]]`.
K rows/representations are in output JSON.

## 3. Assessment / obstruction

- Shear family is guaranteed hitting; search finds R2 down to .00629 (< n6
  min .021955) but stays positive; R_phi best .42968 > n6 min .296847, so
  n9 R2/R_phi positivity not refuted.
- Many evaluations show negative R_J and/or R_full (e.g. best R2 has
  R_J=−.0208226; best R_phi has R_full=−.0471444), consistent with n6 failing
  R_J/R_full; R2/R_phi remain positive in all 3125+6000 tested planes.
- Search is not exhaustive over all 3D hitting K9 (only shear family from 101
  n6 bases); non-split/general families not covered. No failure found; no
  finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_shear_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_s_spectral/w4_n9_search_opt/scripts/01_shear_search.py>)
- [scripts/02_more_local.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_s_spectral/w4_n9_search_opt/scripts/02_more_local.py>)
- [outputs/01_shear_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_s_spectral/w4_n9_search_opt/outputs/01_shear_search.json>)
- [outputs/02_more_local.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_s_spectral/w4_n9_search_opt/outputs/02_more_local.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_s_spectral/w4_n9_search_opt/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
