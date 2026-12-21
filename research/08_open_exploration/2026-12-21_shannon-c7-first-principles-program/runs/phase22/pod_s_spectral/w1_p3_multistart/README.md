# Phase 22 / Pod S / worker `c7-s-w1` — broader multistart search for `L_{C0*}<0` / `R_full≤0` on P3

**Write scope:** only `runs/phase22/pod_s_spectral/w1_p3_multistart/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No `L_{C0*}<0` and no `R_full≤0` found.** Best remains the H-type minimizer:
```
C0*=0.404881748688;  L(H)≈0.002224737484 (vertex grad_H .002224737470);
best SLSQP near-H .002224737436 (p_min −1.1e−13, numerically H);
R_full(best)=0.081251211070>0.
```
All searches numeric only; no proof/global certificate; no finite-only Θ claim.

## 1. Extreme points / LP vertices (`outputs/01_multistart_p3.json`)

134 vertices from `linprog` over P3 (`Aeq p=b`, p≥0):
- **min L = .002224737470** at support **49** (H-type vertex found by gradient objective);
- max L .556906; min support seen **49**; sparse/min-support objectives still returned supports mostly124–125, no vertex below49 in this sample;
- vertex cost families: 60 dense random, 50 sparse support1–12 random, 20 coordinate ±e_i, gradient ± directions at H/uniform.
- H vertex L exactly `.002224737470`; this is the minimum vertex sample.

## 2. Mixtures and ray scans

- 100 random convex mixtures of H, uniform, best vertices and small-support vertices: **min L=.002224737470** (H vertex); all positive.
- 12 random vertex rays from H at ε∈{1e−4,1e−3,1e−2,.05,.1}: min L=**.002429727** (ε=1e−4), all >H.

## 3. SLSQP multistarts

- uniform: L=.856718410 (nit1).
- H_eps .001/.01/.05/.2: L≈.00222473744–.00222473746, all return H-type boundary (p_min ~1e−13 numerical negative, p_max=1/49).
- valid random-vertex starts: L .25848, .25973, .27855, .29272, .30192 (all >H); some status4/8 diverged to infeasible p with huge or negative entries — **filtered out as invalid**, not candidates.
- mixture starts: H-type values .00222473747; uniform .856718; no negative.

## 4. Best-point verification

Best saved `outputs/best_p.npy` (SLSQP near-H `.002224737436`):
`p_min=−1.12e−13` (numerical zero), `p_max=.020408163266=1/49`, sum=1.0,
`max|Aeq p−b|=8.67e−16`, `max|W3 p−m1|=2.08e−17`, support49, `R_full=.081251211070`.
This is H up to numerical tolerance; no valid L<0 point. Boundary p_min<0 is solver numerical noise; stricter feasible vertices have L≥.002224737470.

## Files / reproduce

- `scripts/01_multistart_p3.py` — LP vertex/mixture/ray/SLSQP search; filters infeasible p before updating best.
- `scripts/q_lib.py`, `scripts/jfull_lib.py` — exact Q/R_full evaluator copied from Phase19.
- `outputs/01_multistart_p3.json`, `outputs/best_p.npy`, `outputs/summary.json`.
- `README.md`, `submission.md`.

Run pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_multistart_p3.py` (~37 s). No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
