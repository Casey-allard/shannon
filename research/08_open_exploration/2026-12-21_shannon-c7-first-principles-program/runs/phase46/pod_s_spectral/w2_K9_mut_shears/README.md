# Phase 46 / Pod S / c7-s-w2 — **R2 negative counterexample**; K12 D171 local moves

**Write scope:** this directory only (`runs/phase46/pod_s_spectral/w2_K9_mut_shears/`).
No git/installs/pycache/other-pod writes.  Phase45 w2 outputs read-only.

## HEADLINE: R2 = −0.09165432488814851 < 0 at a genuine n12 hitting crystal

Starting from our Phase45 D171 K12 witness (R2=.013283064285307233), a single
**coordinate swap columns 6↔11** gives a new K12 (4×12 over F7, rank4) whose
uniform K⊥ distribution has:

```
K12 rows:
[[4,5,0,5,2,1,0,3,4,4,0,1],
 [5,3,4,5,5,6,0,3,1,2,0,5],
 [0,0,0,0,0,0,0,2,3,2,0,1],
 [0,0,0,0,0,0,3,0,0,1,2,5]]
```

- **rank4**, **hitting True over all2400 nonzero combinations, bad=0**
  (so K∩{0,±1}^12={0}, K⊂A12; uniform K⊥ ∈P12).
- **D=171**; weights u1^wt over D.
- **R2 = −0.09165432488814851**, Rphi=.63118416676578,
  R_J=−.15422032613440972, R_full=−.20070418698672654,
  Ea=4.128111492897206, target=2.430890490582186, C_full=.1075083990686344.
- **Independent verification:** direct enumeration of all3^12=531441 ternary
  vectors (not MITM) + trie_lib.eval_D gives D=171 and
  R2=−.0916543248881605, Rphi=.6311841667657769, R_J=−.1542203261344235,
  R_full=−.20070418698672698 — matches.  Saved `02_verified_negative.json`.

This **refutes the R2≥0 nonnegativity relaxation** at n12/n=12 finite n (R2≤0
counterexample).  It does NOT refute actual H−L12>0 (H−L12=8ln7−12lnθ≈1.332>0)
nor give a finite-only Θ claim; R_J/Rfull already had negative points.  Rphi at
this witness is positive .631; no Rphi<.573899 target/counterexample.

## Local search around D171 record (`01_D171_local.json`)

Started Phase45 D171 witness R2=.013283064285307233,Rphi=.638258822403627,
D171.  Performed greedy coordinate single swaps (132 evals across steps) and
single-entry edits (288 checked rank4; 82 hitting evaluated):
- **At first swap step, R2 became negative −.09165432488814851** (the verified
  witness above; swap columns6↔11 on D171 K).  Best R2 after swaps negative;
  best Rphi from swap search .5957880380859777 at second K (see JSON; R2
  .08227631642326871,RJ−.0030733814497159,Rfull−.20070418698672654,D171,
  rank4,hitting2400/0bad).
- Single-entry edits on best R2 K: best R2 remains the negative value (edit
  [3,6,4] gave same metrics; 82 hitting tested); best edit Rphi .63118417
  (=negative witness Rphi), not better than swap best .595788.
- `seconds` in JSON; no further runs.

## Coverage gap
- **Other K9 bestgap mutations × all343 shears NOT scanned** before wrap
  (Phase45/46 time used on D171 local moves; negative R2 found).  No K9 mutant
  inventory/full343 scans done.  n15/n12 record was from previous phases; we did
  not rescan all K9 mutants.
- Best Rphi found .595788 > known n12 best Rphi .573899143626; no Rphi target.
- No global statement; R2 negative verified only at this explicit n12 witness.
  All numeric double; no exact rational certificate; no finite-only Θ claim; no
  all-n proof.

## Files
- `scripts/01_D171_local.py`
- `outputs/01_D171_local.json`, `02_verified_negative.json`, `03_summary.json`,
  `run_D171.log`
