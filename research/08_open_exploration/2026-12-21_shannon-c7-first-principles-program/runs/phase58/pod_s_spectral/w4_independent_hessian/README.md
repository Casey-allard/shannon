# Phase 58 / W4 — Hessian/negative-curvature at n9 C1 coset vertex

**Worker:** `c7-pod-s/c7-s-w4` (task-234, tree-6be26c8968d658d3)
**Write scope:** `runs/phase58/pod_s_spectral/w4_independent_hessian/` only.

## 0. Bottom line

- Own/Phase37 exact coset evaluator at C1 K confirms vertex q=δ0:
  **Rphi `.429682791149131`**, R2 `.26145148765148174`,
  RJ/Rfull in JSON. No Rphi below `.429682791149`/≤0 found.
- **(a) All 342 single-coset ray curvatures are NEGATIVE** (fit quadratic
  f(t)=f0+a t+b t² on t=[.001,.003,.01,.03]; f''=2b):
  min curvature **−103.7574919724** at coset c=257; max/median in JSON;
  all ray slopes strictly positive (min slope **5.078048365**), so δ0 is
  first-order increasing along every ray but strictly concave quadratically
  along every coordinate ray (strict local min with negative ray curvature).
- **(b) All 150 random sparse tangent directions have negative curvature**
  (supports k=3,4,5,6,8,10; q(t)=(1−t)δ0+t w, w∈Δ_S; fit quadratic at
  t=.0005,.001,.003,.01; v^T H v=2*quad): count negative **150/150**,
  min vHv **−316.101174913**, max/median in JSON. Negative curvature is
  generic, not rare.
- **(c) Line search along top10 most-negative directions** at
  t∈{.001,.003,.01,.03,.05,.1,.2,.3,.5,.7,.9,1}: all increased Rphi; best
  point on lines was at t=.001 with Rphi `.4380666`–`.4391766`, still above
  base `.429682791149`. **No finite-step descent found along tested
  negative-curvature lines** (quadratic negative curvature is offset by
  positive linear slope and higher-order stabilization before t=.01).
  Trust-region/SLSQP/multi-start not completed before wrap (partial coverage,
  honestly noted); no new lower q/witness.
- No Rphi≤0/R2≤0 counterexample. No finite-only Θ(C7) claim.

## 1. Curvature details

| object | count | negative curvature | min | median/max |
|---|---:|---:|---:|---|
| coordinate coset rays c=1..342 | 342 | **342** | **−103.757491972** (c257) | all negative; min slope5.078048365 |
| random sparse tangents k=3..10 | 150 | **150** | **−316.101174913** (k3) | max/median in JSON |

Ray t-grid fit: f(t)−f0 ≈ slope·t+0.5·curv·t²; slope positive all,
curvature negative all. Tangent fit: q(t)=(1−t)δ0+t w with random
w; linear term positive (by Phase48 direction derivatives), quadratic term
negative but line values remain >f0 for all t≥.001 tested.

Line search top10 directions (curv −316.1 to−292.9): best Rphi values
range **.4380666–.4391766** — all above base; best at t=.001; larger t
increases further. Full per-direction values/support/weights/t grid in
`outputs/01_hessian.json`.

## 2. Interpretation / proof route limits

Negative Hessian curvature is ubiquitous at δ0 (all sampled rays/tangents),
so local second-order condition is not a sufficient certificate of global
minimum; first-order positivity dominates near δ0. No descent direction in
the sampled negative-curvature subspace at steps≥.001; trust-region/SLSQP
and larger support k>10 not run. Still no Rphi below `.429682791149` or ≤0.
No finite-only Θ(C7) claim.

## 3. Files / timings

- Ray scan342×4 t =1368 evals (~4.8s); random tangents150×4 =600 evals
  (~34s); line search10×12=120 evals (~10s); total~2088 evals, wall44.2s.
- [scripts/01_hessian.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase58/pod_s_spectral/w4_independent_hessian/scripts/01_hessian.py>)
- [outputs/01_hessian.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase58/pod_s_spectral/w4_independent_hessian/outputs/01_hessian.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase58/pod_s_spectral/w4_independent_hessian/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase58/pod_s_spectral/w4_independent_hessian/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
