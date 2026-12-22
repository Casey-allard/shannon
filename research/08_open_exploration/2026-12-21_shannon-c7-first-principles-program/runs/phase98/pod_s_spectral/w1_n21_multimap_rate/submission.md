# Phase 98 submission — `c7-s-w1`: multi-coset F2 maps A=n21; no map beats single-column rate

**Scope:** Phase 98, Pod S. Write scope only this directory.
**Verdict:** Full n21 spectrum only ±t* below R0 (R0 .9468978101681138/Rmin .946302473908208; all other nonzero cosets ≥1.002783877), delta .00059533626. Exact B=n24new model D22755: best single col j13 pmax .4968534945908336, Eff .946602015266923, rate .04507628644128205; at fixed p* .5260475418008436 single Eff* .9465846349920519 rate* .045075458809145328 = assigned target .04507545880914533. Searches: 24 single cols exhaustive; dense rank1 7,324 evals best e13; pair rank1 1,656 exhaustive best worse .94674615; random rank2/3/4/7 160 samples Eff1.43–1.66,bad mass.72–.90. Analytic high-coset penalty requires bad-coset mass b<(a−pmax)delta/(Rhigh−R0)≤.00536 for B (.00505 at p*) to beat single; no map found. Ideal Rmin/21 correct .045062022567057875 (assigned .0450610701859 arithmetic off9.52e−7; room correct1.34362e−5); nonlinear constant map not valid linear F2. No lower map/new record; no Θ overclaim.

## 1. Files

`scripts/{01_search_Bmaps.py,02_bounds_samples.py}`; outputs `{01_Bmaps.json,02_bounds_samples.json,summary.json}`; README/submission. No files outside scope; no __pycache__.
