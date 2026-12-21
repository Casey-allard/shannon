# Phase 18 / W4 — R_J and R_full at u1 faces: values, rays, local behavior

**Worker:** `c7-pod-s/c7-s-w4` (task-124, tree-6be26c8968d658d3)
**Write scope:** `runs/phase18/pod_s_spectral/w4_rj_rfull_theory/` only.

## 0. Bottom line

- Verified exact definitions and values: at H n3
  `R_J=R_full=.081251211089` (=R2); at uniform n3 both `=2.110798232355`;
  at `p1³` both `.6149997102` (while R2=.7918890786). At nonproduct n6
  outer hyperplane `R_full=2.1847504978`, > H×H `.1625024222`.
- Along `H→uniform`, `R_J` and `R_full` have **finite positive slopes**
  (`2.19117` and `1.18632`); no φ-type +∞ barrier. They increase monotonically;
  R_full is lower than R_J along the ray (more dangerous lower bound) but still
  above H. Product ray at H×H doubles positive slopes (`4.38234`, `2.37263`)
  by tensor additivity.
- At `H×H` deterministic levels `E C_i=1`; under outside-mass perturbation
  `E C_i=1−a_i t`, so `−ln(E C_i)≈a_i t` finite positive; `R_full` finite.
  No negative first-order direction found. No R_J/R_full≤0 candidate; no proof
  of uniform lower bound; no finite-only Θ(C7) claim.

## 1. Definitions / exact relation

`K_x(y)=p_y W_xy/m_n`; `C_x=Σ_y K_x(y)²`; `C_full=Σ_x p_x C_x`:
`C_full = m_n^{-2} Σ_{x,y} p_x p_y² W_xy²`.
`R_full=−ln C_full − nΛln(1/u1)`. For sequential rows `q_i`:
`R_J=Σ_i −ln(E C_i)−nΛln(1/u1)`, `R2=Σ_i E[−ln C_i]−target`,
`Rφ=Σ_i Eφ(C_i)−target`.
Jensen gives `R_J≤R2`; `φ≥−ln C` gives `R2≤Rφ`; `−ln` concavity/conditional
Rényi gives `R_full≤H−L`. `R_full` and `R2` are not ordered in general.
At H/uniform/p1³ the computed `R_J=R_full` (these points have enough row
structure); no general equality claimed.

## 2. Values (script 01)

| point | Rφ | R2 | R_J | R_full | target |
|---|---:|---:|---:|---:|---:|
| H n3 | .152490663 | .081251211 | **.081251211** | **.081251211** | .450037047 |
| uniform n3 | 2.219798673 | 2.110798232 | **2.110798232** | **2.110798232** | .929309179 |
| p1³ | .983870797 | .791889079 | **.614999710** | **.614999710** | .413581493 |
| p_outer n6 | — | — | not computed | **2.184750498** | 1.858618357 |
| H×H n6 (additivity) | .304981326 | .162502422 | .162502422 | .162502422 | .900074094 |

`p_outer` is uniform on `H6=ker(1,2,3,1,2,3)` (support16807; 105 `D6` vectors in
H6; `Z=12.6035613368`); its `Ea=3.1562852508`, `C_x=.017538288828`,
`R_full=2.1847504978`. R_J sequential n6 not computed (1.76M pairs). All tested
values positive; minimum `.081251211089` at H (and H×H scaled).

## 3. Local rays / first variation

Along `p_t=(1−t)H+t·uniform` (n3; script 02):

| t | Rφ | R2 | R_J | R_full |
|---:|---:|---:|---:|---:|
| 0 | .152490663 | .081251211 | .081251211 | .081251211 |
| .001 | .160325324 | .083812287 | .083442717 | .082438649 |
| .01 | .211105846 | .106893914 | .103199994 | .093238000 |
| .1 | .541185418 | .340080463 | .304254584 | .212640057 |
| 1 | 2.219798673 | 2.110798232 | 2.110798232 | 2.110798232 |

Slopes at 0 from t=1e-4: `Rφ 9.80819` (singular growth later), `R2 2.56075`,
**`R_J 2.19117`, `R_full 1.18632`** — all positive finite for R_J/R_full.
R_full stays below R_J and R2 but above H.

At H deterministic levels C_i=1: `E C_i(t)=1−a_i t+O(t²)`,
`−ln(E C_i)=a_i t+O(t²)` finite (no φ barrier); `C_full` finite and
`−ln C_full` finite. At H×H nonproduct perturbation with outside mass likewise
finite for R_J/R_full (unlike Rφ's +∞); no negative slope found. Product rays
at H×H: additivity gives slopes double positive values above
(`R_J 4.38234`, `R_full 2.37263`). No descent/mixture below H found.

## 4. Proof fragments / obstructions

- R_J and R_full avoid the `φ(1−ε)` +∞ derivative obstruction at deterministic
  levels, but their first variations are finite and positive only along tested
  rays; no uniform inequality `R_J≥c n` or `R_full≥c n` proved.
- H is a vertex; non-product feasible directions remain; local first-order
  checks do not establish global/local minimum on full tangent cone.
- Need: bound `−ln(E C_i)`/`−ln C_full` for all feasible directions or a global
  joint-convexity/entropy inequality; R_full can be below R2/R_J, so it is the
  more dangerous scalar target.
- No counterexample, no uniform lower bound, no finite-only Θ(C7) claim.

## 5. Files

- [scripts/01_RJ_Rfull_values.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_s_spectral/w4_rj_rfull_theory/scripts/01_RJ_Rfull_values.py>)
- [scripts/02_ray_RJ_Rfull.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_s_spectral/w4_rj_rfull_theory/scripts/02_ray_RJ_Rfull.py>)
- [outputs/01_RJ_Rfull_values.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_s_spectral/w4_rj_rfull_theory/outputs/01_RJ_Rfull_values.json>)
- [outputs/02_ray_RJ_Rfull.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_s_spectral/w4_rj_rfull_theory/outputs/02_ray_RJ_Rfull.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase18/pod_s_spectral/w4_rj_rfull_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
