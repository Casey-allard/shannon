# Phase 22 submission — `c7-s-w1`: multistart search for L_C0*<0 / R_full≤0 on P3

**Scope:** Phase 22, Pod S, task-135. Write scope only this directory.
**Verdict:** no `L_C0*<0` and no `R_full≤0` found. Best remains H-type: L≈.00222473747 (vertex), best SLSQP near-H `.002224737436` (p_min −1.1e−13 numerical), R_full `.081251211070>0`. Numeric only; no finite-only Θ claim.

## 1. Extreme-point search (`outputs/01_multistart_p3.json`)

134 LP vertices on P3 (`C0*=.404881748688`):
- 60 dense normal objectives, 50 sparse-support random objectives (support1–12), 20 coordinate ±e_i, ±gradient at H/uniform.
- min vertex L **.002224737470** (support **49**, H-type via grad_H); max .556906.
- min support seen **49**; most sparse/dense vertices had supports124–125; no vertex below support49 in this sample.
- No vertex with L<0.

## 2. Mixtures/rays/SLSQP

- 100 random convex mixtures of H/uniform/selected vertices: min L `.002224737470` (H vertex); all positive.
- 12 random vertex rays from H, ε∈{1e−4,1e−3,.01,.05,.1}: min L `.002429727` at ε1e−4; all >H.
- SLSQP multistarts: uniform `.856718`; H_eps values `.00222473744–.00222473746` (returns H; p_min numerical ~1e−13); valid random-vertex starts L `.25848,.25973,.27855,.29272,.30192`; mixture starts H-type `.00222473747`, uniform `.856718`. Some status4/8 runs diverged to huge infeasible p (huge negative L) — filtered as invalid, not candidates.

## 3. Best point

`outputs/best_p.npy`: L=.002224737436, p_min=−1.12e−13 (numerical zero), p_max=.020408163266=1/49, sum1, `max|Aeq p−b|=8.7e−16`, `max|W3p−m1|=2.1e−17`, support49, R_full=.081251211070. This is H up to tolerance; stricter feasible vertices L≥.002224737470. No L<0/R_full≤0.

## 4. Files

- `scripts/01_multistart_p3.py`, `scripts/q_lib.py`, `scripts/jfull_lib.py`.
- `outputs/01_multistart_p3.json`, `outputs/best_p.npy`, `outputs/summary.json`, `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
