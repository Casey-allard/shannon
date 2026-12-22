# Phase 45 submission — K12 witness local moves: new R2 .0132830642853

**Worker:** c7-s-w2 (task-204, tree-6be26c8968d658d3).

## New record (below target .040428933615 and n6 R2 min .0219554322)
Start Phase44 w1 K12 witness (K9=n9bestgap,s[4,2,2]): baseline D149,
R2=.04042893361483424,Rphi=.6619989804111488 (validated).
1. Coordinate swap positions3↔4 → **R2=.019390791170133426**,
   Rphi=.6470151951431364,D149.
2. On swapped K, edit [3,6]=5 (row3 col6→5) → **R2=.013283064285307233**,
   Rphi=.638258822403627,RJ=−.059821711058423155,Rfull=−.20070418698672698,
   **D171, rank4, hitting True all2400/0bad**.  Full K12 rows in
   `03_final_witnesses.json`.  Still > n9 R2 .006290758767.

## Other local moves
- Original K12 66 coordinate swaps: best Rphi .6133814474399677 (swap3↔6; R2
  .108498900121); best R2 .019390791170 at swap3↔4.
- Original K12 288 single-entry edits (99 hitting evaluated): best R2 baseline
  .040428933615; best Rphi .6246194014680615 (R2 .249291730617).
- Refine swapped K: 66 further swaps no R2 improvement; **best Rphi improved to
  .6022507336944805** at K rows in `02_K12_refine.json` (R2 .08900749954251053,
  D149,RJ.03657465773578,Rfull−.06503595227843).  Edits on swapped K (99 hitting
  evaluated): best R2 the final .013283 edit; best Rphi edit .6287865 not better.
- **Best Rphi .6022507336945 still > known n12 best Rphi .573899143626**; no Rphi
  target. No R2/Rphi≤0.

## Witnesses
`03_final_witnesses.json`: best_R2 K12 rows rank4,hitting2400/0bad,D171, values;
best_Rphi K12 rows rank4,hitting2400/0bad,D149, values.

## Coverage/caveats
**Family (a) additional K9 bases and their all343-s scans NOT completed**; only
Phase44 w1 five bases used, local moves on bestgap witness.  No new K9 mutants/
common-base K9 inventory/permutations.  No mixtures/broader GL/local moves.
Counts: original witness +66 swaps +288 edits(99 hitting) +66 refine swaps +99
hitting edits.  R2 .013283 is new n12/n6/n15 best found but > n9 .006290758767;
Rphi .60225 > .573899143626.  No global minimum claim; all numeric double; no
finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_K12_local.py`, `02_K12_refine.py`, `03_final_witnesses.py`
- `outputs/01_K12_local.json`, `02_K12_refine.json`, `03_final_witnesses.json`,
  `04_summary.json`, logs
