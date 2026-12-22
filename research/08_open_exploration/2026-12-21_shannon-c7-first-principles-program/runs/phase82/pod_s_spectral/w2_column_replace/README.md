# Phase 82 / Pod S / c7-s-w2 — n24 D23163 column replacements / random-gauge ILS

**Write scope:** this directory only (`runs/phase82/pod_s_spectral/w2_column_replace/`).
**Every candidate: full MITM split12+12 D rebuild + full hitting5764800; no
D-slicing.**

## Result: no lower Rphi; no Rphi≤0; gauge invariance confirmed

Baseline K24=n21(D7721)⊕line; own full MITM+full hitting:
**D=23163, rank8, hitting all5764800/0bad, Z=10.509473441956604,
Rphi=1.0993884731206993, R2=.6848302182848336,
R_J=.4974200783803946, Rfull=−.38692410805001476,
Ea=8.259498469962315, target=4.863709791306615,
Cfull=.011369900944571841.**
(assignment Rphi1.0993884731214152–.121775; ~7e−13 float/phi rounding.)
**No lower Rphi; no Rphi≤0.**

## Gauge invariance
- random invertible **row GL8** (`gl@K`): D23163, rank8, **Rphi diff 0.0**,
  R2 diff0.0 — row basis/gauge irrelevant.
- random **column signs ±1**: D23163, rank8, Rphi diff −1.78e−15, R2 diff
  +1.8e−15 — sign-flip invariant.

## Column replacement / ILS (88.3s,99 candidates)
Generators at each step: `col_random` (random F7^8 column), `col_sparse`
(1–3 nonzero column), `block_last3` (replace line columns21–23 by random 8×3),
`block_three` (3 random n21 columns replaced randomly), `col_shear`
(K[:,j]+=c K[:,k]).  Every proposed candidate passed rank8 (99/99 after rank
filter), then full MITM D + full hitting5764800; ILS acceptance with cooling
and periodic reset to baseline; archive all hitting-passing candidates.

- **99 full-MITM+full-hitting candidates; all rank8.**
- **15 passed full hitting5764800**:12 `col_shear`,2 `col_random`,
  1 `block_last3`; `block_three` none passed before wrap.
- **All 15 valid candidates had Rphi > baseline**; **LOWER COUNT 0**.
- **Best archive candidate:** `col_shear j=5 += 6*k=22`,
  **D=28865, Rphi=1.1102741140906307, R2=.6977633777668579,
  RJ=.4742599106190122** — worse than baseline1.0993884731206993.
- Second: `col_shear j=17 += 5*k=2`, D=22983, Rphi1.1176083482426504,
  R2=.7061866667202414.
- Next valid:1.1657106483 (D24499),1.1678473175 (D23029),
  1.1737964556 (D23835), etc.  All top10 in `02_archive_top.json`;
  full candidate K rows in `01_ils.json`/`02_archive_top.json`.

## Timings/coverage
88.3s total: baseline+gauge ~0.7s/2s;99 ILS candidates with full MITM+full
hitting.  `col_random`/`col_sparse`/`block_three` mostly failed hitting (e.g.
random column replacements rarely preserve all5764800 hitting); only15 valid
edits total.  ILS restarts/reset at every20 evaluated; no crossover/explicit
multi-step tabu beyond SA acceptance; no order polish of top candidates.

## Caveats
No lower Rphi; gauge invariance exact; sample limited by expensive full hitting;
all numeric double; no exact rational certificate; no global-min/all-n proof;
no finite-only Theta(C7) claim.

## Files
- `scripts/01_column_ils.py`
- `outputs/01_ils_summary.json`, `01_ils.json`, `02_archive_top.json`,
  `03_summary.json`, `run.log`
