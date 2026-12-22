# Phase 45 / Pod S / c7-s-w2 — K12 witness local moves: new R2 .013283

**Write scope:** this directory only (`runs/phase45/pod_s_spectral/w2_more_shears/`).
No git/installs/pycache/other-pod writes.

## Headline: new record n12 R2 .0132830642853 (beats target .0404289)

Starting from Phase44 w1 n12 shear witness (K9=n9bestgap, s=[4,2,2], D149,
R2=.04042893361483424, Rphi=.6619989804111488), **coordinate swap + one entry
edit gives R2=.013283064285307233**:
1. swap coordinate positions 3↔4 → R2 **.019390791170133426**, Rphi=.6470151951431364,
   D149 (still same K up to coordinate order).
2. on that swapped K, single-entry edit **[3,6]=5** (row3 col6 from0 to5) →
   **R2=.013283064285307233**, Rphi=.638258822403627, R_J=−.059821711058423155,
   R_full=−.20070418698672698, **D=171**, rank4, hitting True over all2400
   nonzero combinations (0 bad).  Full K12 rows in `03_final_witnesses.json`.
This is below Phase44 target .040428933615, below n6 R2-min .021955432225, below
n15 semigroup .028246190993, but **still above n9 R2 .006290758767**.

## Local moves performed (`01_K12_local.json`, `02_K12_refine.json`)

- Coordinate single swaps on original D149 (66 evals,0.62s):
  * best R2 .019390791170133426 at perm [0,1,2,4,3,5,6,7,8,9,10,11] (swap3↔4),
    Rphi there .6470151951431364.
  * best Rphi .6133814474399677 at perm [0,1,2,6,4,5,3,7,8,9,10,11] (swap3↔6),
    R2 there .10849890012093422.
- Single-entry edits of original K12 (48 entries×6 alternatives=288; all rank4;
  **99 hitting** evaluated via MITM D12):
  * best R2 remained baseline .04042893361483424;
  * best Rphi .6246194014680615 at K rows in `01_K12_local.json` (R2 .249291730617);
    not better than swap results.
- Further local refinement from swapped K (best-R2 state):
  * one full swap scan (66 evals): no R2 improvement beyond .01939079117; best
    Rphi improved to **.6022507336944805** at K12 rows in `02_K12_refine.json`
    (there R2=.08900749954251053, D149, R_J=.03657465773577995,
    R_full=−.06503595227842762).
  * single-entry edits on swapped K: 99 hitting edits evaluated; best R2 was edit
    [3,6,5] giving the final .0132830642853 witness (Rphi .638258822403627,
    RJ/Rfull above); best Rphi edit .6287865291983561 (R2 .245927818311) not better
    than .6022507336945.
- **Best Rphi found .6022507336944805** is still **above known n12 best Rphi
  .573899143626** and far above n6/n9 Rphi mins (.29685/.42968).  No Rphi target
  reached.

## Final witnesses (`03_final_witnesses.json`)

- **best_R2:** K12 rows (4×12) listed; rank4, hitting True all2400/0 bad, D171,
  R2=.013283064285307233, Rphi=.638258822403627, RJ=−.059821711058423155,
  Rfull=−.20070418698672698.
- **best_Rphi:** K12 rows; rank4, hitting True all2400/0 bad, D149,
  Rphi=.6022507336944805, R2=.08900749954251053, RJ=.03657465773577995,
  Rfull=−.06503595227842762.

## Coverage gaps / caveats
- **Family (a) additional K9 hitting bases / all343-s scans NOT completed**: we
  used only the Phase44 w1 five bases and focused local moves on the bestgap
  n12 witness.  No new K9 inventory (common-base shears, K9 mutants, coordinate
  permutations of K9) or their 343-s scans was run before wrap.
- Family (d) broader local moves beyond coordinate swaps/single-entry edits not
  done; no mixtures.
- No R2≤0 or Rphi≤0; R2 below prior n12/n6/n15 records but NOT below n9 .006290758767;
  Rphi not below .573899143626.  No global minimum/counterexample claim; no
  finite-only Theta(C7) claim; all numeric double; no exact certificate.

## Files
- `scripts/01_K12_local.py`, `02_K12_refine.py`, `03_final_witnesses.py`
- `outputs/01_K12_local.json`, `02_K12_refine.json`, `03_final_witnesses.json`,
  `04_summary.json`, `run_K12.log`, `run_refine.log`, `witnesses.log`
