# Phase 69 CORRECTED submission — `c7-s-w1`: final-D563-seeded deep anneal; no lower

**Scope:** Phase 69, Pod S. Write scope only this directory.
**CORRECTION:** old D539/D451-seeded runs misconfigured; stopped and renamed STALE_D539_* (not current). Corrected scripts actually evaluate final Phase67 n15 D563 K15 rows (logs SEED n15finalrecord D563 Rphi .6874849560509926; globalbest .687484956051 D563).
**Verdict:** three corrected partial runs (main2/30,b2/20,c2/20): total proposals8,202, valid1,582, per-run unique sum1,584; times48.19s/42.61s/42.58s. Best remains final D563 baseline **R_phi=.6874849560509868** (validated .6874849560509886,D563,rank5,hitting16806 bad0,Z4.349988393135243,R2 .4250354480634133,RJ .30796384157477,Rfull -.27497497505775,Ea5.228641366336081,target3.078951379573974,Cfull.0605687373390242). **No lower than .6874849560509868 and no Rphi≤0 found** in corrected partials. Local order hillclimb all105 swaps: identity already local optimum.

## 1. Files

Current: `03_deep_final_state.json/_b/_c`, `03_validate_final_best.json`, `01_order_local.json`, `summary.json`, logs `deep_final_*`. Scripts `02_deep_n15.py`,`02_deep_n15_final_b.py/c.py`,`03_validate_final_best.py`. Stale old files `STALE_D539_*` not current. No Rphi≤0; partial not exhaustive; no finite-only Theta claim; no files outside scope; no __pycache__.
