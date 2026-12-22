# Phase 30 / Pod S / c7-s-w2 — single-entry row edits + hillclimb of n9 R2-minimum K9

**Write scope:** this directory only (`runs/phase30/pod_s_spectral/w2_row_edits/`).
No git/installs/pycache/other-pod writes.  Evaluator: Phase29 D-trie (`trie_lib`).

## Baseline validated

K9 rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`
(rank3, hitting True, 342 nonzero vectors all hit {3,4}):
**R2=.006290758767103055**, **R_phi=.5164315747914949**, R_J=-.020822570099732207,
R_full=+.0031757848687965495, Ea=2.801243955545723, Dsize=39, C_full=.191527553174,
target=1.649547815036809, EC=[.650216817,.819798773,.610892988,.818746807,1,
.735823056,1,1,1].  (R_J is already negative at baseline; R2/R_phi positive.)

## 1. Exhaustive single-entry edits (162 neighbors)

All 27 entries x6 alternative values = **162 edits**; **all 162 have rank3**;
**41 of 162 are hitting** (the rest fail hitting).  Evaluated all hitting edits
(R2,R_phi,R_J,R_full,Ea,Dsize) — all records in `outputs/01_row_edits.json`.

- **Best R2 = .006290758767103055 = baseline** (edit [1,2,3] gives identical metrics);
  no single-entry edit lowers R2; no R2<=0.
- Best R_phi = **.4770951150395357** (edit [1,6,2]: row1 col6 6→2; rows
  `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,1,1],[0,0,0,0,0,0,1,2,3]]`), lower than
  baseline .516431575; at this point R2=.194811174010,R_J=.121825993180,
  R_full=-.059853781244,Ea=2.925996661699,Dsize=41.
- Best R_full (most negative single entry) = **-.10720274702142274** (edit [0,6,6],
  rows `[[4,5,0,2,5,1,6,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`), Ea=3.012328213,
  Dsize=45; at this point R2=.373786448771,R_phi=.551721532522,R_J=.270221946353.
- Best R_J = -.020822570099732207 = baseline.

## 2. R2 hillclimb (best-improvement, single-entry edits, GL3 basis randomization)

Started baseline.  At each step evaluates all 162 single-entry edits; if none improves
R2, randomizes basis with up to30 random GL3(7) row operations and repeats single-entry
edits (basis-invariant neighborhood).  Result: **immediate local minimum at step0**;
no improving edit in original basis or any of30 random bases (evals=5184 including
initial neighbors and all randomized-basis trials).  Hillclimb stops; no R2<=0 found;
all-time best remains baseline .006290758767 with rows above.

## 3. Multi-row random tweaks / R_phi supplementary

- From R2-best: 300 trials random GL3 basis + change 2 or3 random entries; **0
  improvements**; best R2 stays .006290758767.
- Supplementary R_phi best-improvement hillclimb from best single-entry Rphi neighbor
  (2 steps, basis randomizations used): best **R_phi=.47284029743645073** at rows
  `[[0,0,0,0,0,0,3,6,2],[4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]]`; at this point
  R2=.213198690232,R_J=.126981557527,R_full=**-.124882544109** (new more-negative
  R_full), Dsize=43.  R2/R_phi/R_J all positive; no <=0.

## Witnesses / verification (`outputs/03_summary.json`)

Baseline R2-best rows, best Rphi hillclimb rows, best Rfull single-entry rows:
all verified **hitting True, rank3**.  Full per-edit neighbor list and values in
`01_row_edits.json`; Rphi hillclimb trajectory in `02_rphi_hillclimb.json`.
No R2<=0 and no R_phi<=0 found; R_J<=0 already at baseline (not target).

## Caveats
Single-entry neighborhood from given basis plus random GL3 basis randomizations;
not exhaustive over all 3D hitting subspaces or coordinate orderings (R2/Rphi are
order/prefix-dependent).  All floats; no exact certificate; no finite-only Theta(C7)
claim; no all-n proof.

## Files
- `scripts/01_row_edits.py`, `scripts/02_rphi_hillclimb.py`
- `outputs/01_row_edits.json`, `02_rphi_hillclimb.json`, `03_summary.json`
