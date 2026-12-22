# Phase 42 / W4 — P4/P5 vertex and mixture optimization (expedited wrap)

**Worker:** `c7-pod-s/c7-s-w4` (task-195, tree-6be26c8968d658d3)
**Write scope:** `runs/phase42/pod_s_spectral/w4_mixtures_opt/` only.

## 0. Bottom line

- Built P4=P4 face matrix `A=R^{⊗4}` (625×2401, nnz50,625) with `R=W[:5,:]`,
  `b=θ^{-4}1`, verified known line-H crystal feasible (support343,
  residual5.2e−18) and evaluated exactly:
  **P4 line R2=.784850621874, Rphi=.892423554035** (matches lead baseline
  .78485/.89242).
- P4 random-objective HiGHS vertices (4 solves, Gaussian/sparse objectives):
  all status optimal, basic support625, residual≤2.3e−12:
  - v0 R2=.966828438004,Rphi1.177105833790;
  - v1 R2=.961734047257,Rphi1.163266365732;
  - v2 R2=1.025398537054,Rphi1.223072890489;
  - v3 R2=.987300656203,Rphi1.181856437388.
  **All vertices above line baseline**; R2 .90–1.04 / Rphi1.11–1.23 range
  consistent with w1/w2 P4 findings. Mixtures 0.5 line+0.5 vertex (4) all
  worse: R2 1.2346–1.2710, Rphi1.4737–1.5102.
- P5 line-H crystal evaluated exactly: **R2=1.488450032659,
  Rphi=1.632356445116** (matches lead 1.48845/1.63236), support2401,
  residual tiny (checked p feasible by construction).
  **P5 random-objective LP vertices not completed here**: long P5 LP run
  exceeded time budget and was killed per lead wrap instruction; w2 owns P5
  vertices and had none yet. No P5 vertex/mixture values from this worker.
- No R2/Rphi below n9 `.006290758767`/`.429682791149`, n3 H
  `.081251211`/`.152490662`, P4 product H×p1 `.345214`/`.480448`, or P4/P5
  line baselines; **no R2/Rphi≤0, no counterexample**. No finite-only Θ(C7)
  claim.

## 1. P4 results

Matrix: W7 row diag1, neighbors u1; R=W[:5,:] rank5; A=kron(R,R,R,R)
shape625×2401, A nnz50,625; b=θ^-4 ones. Known line H: K=(1,2,3,0) dim1
hitting, uniform K⊥ support7³=343, Ap−b residual5.20e−18.

| candidate | support | R2 | R_phi |
|---|---:|---:|---:|
| P4 line H | 343 | **.784850621874** | **.892423554035** |
| P4 vertex v0 (Gaussian) | 625 | .966828438004 | 1.177105833790 |
| P4 vertex v1 (sparse20) | 625 | .961734047257 | 1.163266365732 |
| P4 vertex v2 (Gaussian) | 625 | 1.025398537054 | 1.223072890489 |
| P4 vertex v3 (sparse20) | 625 | .987300656203 | 1.181856437388 |
| mix 0.5 line+0.5 v0 | ~625 | 1.255628133588 | 1.495635119954 |
| mix 0.5 line+0.5 v1 | ~625 | 1.249056071131 | 1.484145915591 |
| mix 0.5 line+0.5 v2 | ~625 | 1.270975972667 | 1.510230355697 |
| mix 0.5 line+0.5 v3 | ~625 | 1.234571976574 | 1.473738303655 |

LP timings: 0.69s,5.18s,0.77s,5.44s per random objective; eval each ~0.1s.
All vertex residuals≤2.3e−12; `linprog(method='highs')` status optimal.
Full vertex sparse p vectors saved in `outputs/01_p4_vertices.json`.

## 2. P5 result (line only)

P5 line H: K=(1,2,3,0,0), uniform K⊥ support7⁴=2401. Evaluator
`q(y|x)=p_yW_xy/θ^-5` arbitrary-P exact rows; R2=1.488450032659,
Rphi=1.632356445116. P5 LP matrix would be shape3125×16807, nnz759,375;
construction is in `01_p45_vertices.py`; P5 HiGHS sampling not completed
(long run killed at lead wrap; no output file from that run). P5 mixture
search therefore absent; obstruction is runtime, not mathematical failure.

## 3. Coverage / comparison / obstruction

- P4: 4 random LP vertices (2 Gaussian,2 sparse), line baseline, 4 line+vertex
  mixtures; all vertices worse than line; mix hump worse than both. Known lead
  P4 product H×p1 `.345214`/`.480448` is much lower than any P4 vertex/line;
  random top-face vertices do not approach crystal/product minima.
- P5: line baseline only; no vertices/mixtures in this worker.
- Baselines: n9 `.006290758767`/`.429682791149`, n3 H
  `.081251211`/`.152490662`, n6 minima `.021955432225`/`.296847404346`.
  No candidate below any; no R2/Rphi≤0.
- Search not exhaustive; no proof P4/P5 minima; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_p45_vertices.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w4_mixtures_opt/scripts/01_p45_vertices.py>)
- [outputs/01_p4_vertices.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w4_mixtures_opt/outputs/01_p4_vertices.json>)
- [outputs/01_p45_vertices.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w4_mixtures_opt/outputs/01_p45_vertices.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w4_mixtures_opt/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w4_mixtures_opt/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
