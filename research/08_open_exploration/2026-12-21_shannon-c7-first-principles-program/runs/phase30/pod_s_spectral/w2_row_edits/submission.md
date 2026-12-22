# Phase 30 submission — single-entry edits + R2 hillclimb of n9 R2-minimum K9

**Worker:** c7-s-w2 (task-159, tree-6be26c8968d658d3).

## Baseline validated (D-trie)
Rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`: rank3,
hitting True (342 nonzero vectors all hit), **R2=.006290758767103055**,
R_phi=.5164315747914949, R_J=-.020822570099732207, R_full=.0031757848687965495,
Ea=2.801243955545723, Dsize39, C_full=.191527553174, target1.649547815037,
EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1].

## 1. Exhaustive single-entry edits (162)
All162 edits: **rank3 all162; hitting 41/162**; all hitting edits evaluated for
R2,Rphi,RJ,Rfull,Ea,D.
- **Best R2 = baseline .006290758767** (edit [1,2,3] identical metrics); no edit lowers
  R2; no R2<=0.
- **Best R_phi=.4770951150395357** (edit [1,6,2]: row1 col6 6→2; rows
  `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,1,1],[0,0,0,0,0,0,1,2,3]]`); R2=.194811174010,
  R_J=.121825993180,R_full=-.059853781244,Ea2.925996661699,D41.
- Best (most negative) R_full = **-.10720274702142274** (edit [0,6,6]; rows
  `[[4,5,0,2,5,1,6,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`), Ea3.012328213,
  D45; R2=.373786448771,Rphi=.551721532522,RJ=.270221946353.
- Best R_J=-.020822570099732207 = baseline.

## 2. R2 hillclimb
Best-improvement single-entry edits; at stalls random GL3(7) basis changes + single
edits (basis-invariant neighborhood, up to30 bases). Result: **local minimum at
step0**; no improving edit in original or randomized bases; evals=5184. No R2<=0;
all-time best baseline .006290758767.

## 3. Multi-row tweaks / Rphi supplementary
- 300 trials (random GL3 basis + 2–3 random entry changes from R2-best): 0 improvements;
  best R2 unchanged.
- Supplementary Rphi hillclimb from best single-entry Rphi neighbor: 2 steps, best
  **R_phi=.47284029743645073** at rows
  `[[0,0,0,0,0,0,3,6,2],[4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]]`;
  R2=.213198690232,R_J=.126981557527,R_full=**-.124882544109** (new more-negative
  R_full), Dsize43.  All positive except R_full.

## Witnesses/caveats
All three chosen witnesses verified hitting True/rank3 (`03_summary.json`); full
neighbor records in `01_row_edits.json`. No R2<=0 or Rphi<=0 found; R_J<=0 already at
baseline (not target).  Heuristic/sampled neighborhood and random bases only; no
exhaustive all-subspace/order claim.  No finite-only Theta(C7) claim; all floats, no
exact certificate; no all-n proof.

## Files
- `scripts/01_row_edits.py`, `scripts/02_rphi_hillclimb.py`
- `outputs/01_row_edits.json`, `02_rphi_hillclimb.json`, `03_summary.json`
