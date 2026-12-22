# Phase 65 submission — `c7-s-w1`: new n15 Rphi record `.701946172904`

**Scope:** Phase 65, Pod S, task-255. Write scope only this directory.
**HEADLINE:** New n15 Rphi record **.7019461729036869** (D=539,rank5,hitting16806 bad0,R2=.4291714627587324,RJ=.3182126942523338,Rfull=-.1876798872364409,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566,Z4.349988393135243), improving baseline n12new⊕L3 .7115789432432673 by **.009632770339580**. K15 rows in README/JSON; source variant b chain8 step146. Direct validation p36.stats/splitD done.

## 1. Search coverage (partial at checkpoints)

`01_anneal_n15.py` variants main/b/c: partial chains stopped at main16/40,b14/28,c15/28; total proposals50,597, valid evals10,808, per-run unique sum10,623; times316.36s/244.36s/246.85s. Improvements: .710319877→.709217878285 (main D445); c .704173070092 (D563); b .701946172904 (D539). All2401 rank-1 shears from new n12 scanned in12.46s: best s0 baseline .711578943, D437–665; no shear improvement. Seeds old n15/D141⊗H3 etc, n9⊕n6min, n9⊕L3⊕L3, random penalty trials; mutation/repair/diversity archive.

## 2. Files/caveats

`scripts/{fast_stats_m3.py,n15_lib.py,01_anneal_n15.py,_b.py,_c.py,02_n15_shears.py,03_validate_best_n15.py}`; outputs `{01_n15_state.json,_b.json,_c.json,02_n15_shears.json,03_validate_best_n15.json,summary.json}`; logs. No Rphi≤0; stochastic/partial not global n15 minimum; no finite-only Θ claim; no files outside scope; no __pycache__.
