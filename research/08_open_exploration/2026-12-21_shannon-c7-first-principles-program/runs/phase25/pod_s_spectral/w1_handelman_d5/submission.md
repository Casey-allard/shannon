# Phase 25 submission — `c7-s-w1`: n=2 degree5 Handelman LP checkpoint

**Scope:** Phase 25, Pod S, task-143. Write scope only this directory.
**Verdict:** degree5 orbit data+Lp assembled; training LP feasible but held-out residual .000714≫0 → **no valid Handelman certificate**; underdetermined rank=M_train. No Farkas/max slack. Inconclusive at bounded wrap; no finite-only Θ claim.

## 1. Orbits

G2 order392; degree5 orbits **7639**, raw members **2,869,685** (verified sum); counts deg0..5 `[1,1,10,73,808,7639]`; cumulative **8532** columns. Files `deg5_orbits_meta.json`, `deg5_orbits_members.npz`.

## 2. LP

True P2: uniform p0 verified Wp0=θ⁻²1 (res2.8e−17); B=null_space(W) dim24; target indicator fixed. 80 train+20 held-out positive true-face points.
A 100×8532; build218.65 s. rank(A_train)=80 (=M_train; sv_max12.7469,sv_min1.17e−7).
HiGHS training LP `c≥0, Ac=b`: **optimal feasible**, objective0, 41 s; train residual6.66e−16; nonzero c=80.
Held-out residual max **.000714351417** → not polynomial identity/certificate. No Farkas or max slack computed.

## 3. Status

Degree5 inconclusive; valid certificate test needs larger M/rank saturation and reassembly (~3.6 min). Degree3/4 infeasible from Phase23. No actual certificate/rigorous dual; no finite-only Theta claim.

## 4. Files

`scripts/01_deg5_orbits.py`, `scripts/02_assemble_d5_lp.py`, `scripts/q2_lib.py`; outputs `deg5_orbits_meta.json`, `deg5_orbits_members.npz`, `n2_d5_Ab.npz`, `02_n2_d5_lp.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
