# Phase 82 submission — n24 column replacement/random-gauge ILS: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase82).

## Baseline/full MITM
K24=n21 D7721⊕line: **D23163,rank8,hitting all5764800/0bad,Z10.509473441956604,
Rphi1.0993884731206993,R2.6848302182848336,RJ.4974200783803946,
Rfull−.38692410805001476,Ea8.259498469962315,target4.863709791306615,
Cfull.011369900944571841.** No lower Rphi/≤0.

## Gauge tests
Random rowGL8: D23163,rank8,Rphi diff0.0,R2 diff0.0.
Random column signs±1: D23163,rank8,Rphi diff−1.78e−15,R2 diff+1.8e−15.

## ILS/column replacements (88.3s)
Generators col_random,col_sparse,block_last3(21:23),block_three,col_shear
(j+=c k). **99 evaluated full MITM+full hitting candidates;99 rank8;15 passed
full hitting** (12 col_shear,2 col_random,1 block_last3; block_three none).
**All15 valid candidates Rphi>baseline; LOWER COUNT0.**
Best `col_shear j=5 += 6*k=22`: **D28865,Rphi1.1102741140906307,
R2.6977633777668579,RJ.4742599106190122** (worse).
Second `col_shear j=17 += 5*k=2`: D22983,Rphi1.1176083482426504,
R2.7061866667202414. Next1.1657106483,1.1678473175,1.1737964556,all worse.
Top archive K rows in `02_archive_top.json`; full ILS in `01_ils.json`.

## Caveats
Many random column replacements failed hitting; only15 valid edits total; no
order polish/crossover beyond SA cooling/reset; all numeric double; no exact
rational certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
No D-slicing used.

## Files
- `scripts/01_column_ils.py`
- `outputs/01_ils_summary.json`, `01_ils.json`, `02_archive_top.json`,
  `03_summary.json`, `run.log`
