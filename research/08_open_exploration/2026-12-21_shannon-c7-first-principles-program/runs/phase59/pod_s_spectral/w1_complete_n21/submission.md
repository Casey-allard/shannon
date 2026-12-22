# Phase 59 submission — `c7-s-w1`: n21 all117649 scan (partial at wrap, checkpointed)

**Scope:** Phase 59, Pod S, task-237. Write scope only this directory.
**Verdict:** Implemented full117649 candidate scan (D21=1681+2c(sA)c(sB), low-D-first, 8-fork, m≤3 optimized φ evaluator) with per-row checkpointing; at lead wrap **partial unique coverage** was saved (exact count in summary/02_partial_scan.json; first 2000 rows ~30.9s under shared CPU; total not completed). Best covered = s0 baseline R_phi=1.011856245252067,D5043,R2=.604154186391844,R_J=.486510357364016,R_full=−.013037673952462,Ea6.566823679618614,target3.866956903557718,Cfull.021196499484249. Best R2=.539781145691350 at s[0,0,0,1,4,5],D5945,Rphi1.098. No covered shear below s0 or known .998936099358/.859365582278/.569253308209; no Rphi≤0. Full not completed; no finite-only Θ claim.

## 1. Files/results

`scripts/fast_stats_m3.py` (φ m≤3 exact on[1/3,1], validated vs Phase36 phi7), `scripts/01_full_scan.py`; checkpoints `outputs/checkpoints/rows.jsonl`,`checkpoint.json`; aggregate `outputs/02_partial_scan.json`,`summary.json`,`full_scan.log`. Best row details above; top30 and all covered rows in JSON. D range4723–9873 for covered.

## 2. Coverage/limits

`complete=false`; exact rows count from summary; only low-D-first prefix evaluated. No claim of global minimum over117649; no lower/counterexample found in covered set; no finite-only `Theta(C7)` claim. Job stopped at wrap; no files outside scope; no `__pycache__`.
