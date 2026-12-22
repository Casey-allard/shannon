# Phase 48 / W4 — continuous/local R_phi search on n9 coset simplices

**Worker:** `c7-pod-s/c7-s-w4` (task-213, tree-6be26c8968d658d3)
**Write scope:** `runs/phase48/pod_s_spectral/w4_independent_simplex/` only.

## 0. Bottom line

- Implemented/used exact n9 coset-simplex evaluator (q∈Δ343,
  p(x)=q(Kx)/|K⊥|; D9 syndrome groups) for **six hitting planes**:
  C1 n9bestRphi, C0 n9 baseline, and shear planes s=(1,2),(2,5),(0,0),(1,3).
- **No R_phi improvement below `.429682791149`, no R_phi≤0, no R2≤0.**
  Best values remain plane vertex baselines:
  - C1 best Rphi `.429682791149131` (within ~4e−15 numerical at optimized q),
    R2 `.261451487651482`;
  - C0 `.516431574789007`, R2 `.006290758767103`;
  - shear (1,2) `.477095115039144`; (2,5) `.482648522203767`;
    (0,0) `.483797849566902`; (1,3) `.498438180266116`.
- **All local coset directions at δ0 have strictly positive R_phi slope** on
  every plane (all342 nonidentity cosets, ε=1e-4):
  min slopes C1 `8.9063`, C0 `4.8549`, (1,2) `7.2004`, (2,5) `5.1344`,
  (0,0) `4.9819`, (1,3) `6.2638`; negative_count `0` everywhere. Thus q=δ0
  is a strict first-order local minimum in every coset-ray direction.
- Random sparse q supports k=2,3,4,5,6,8 (30 Dirichlet-weight samples each)
  and Nelder-Mead continuous optimization on random supports k=2,3,4
  (2 starts each) never lowered Rphi below plane baseline. No interior lower
  point found.
- Total **3,168 evaluations** (528/plane:342 directional+180 random+6
  Nelder-Mead); wall ~37.9s. No finite-only Θ(C7) claim.

## 1. Plane table

| plane | K rows source | base R2 | base R_phi | min coset slope | best R_phi found |
|---|---|---:|---:|---:|---:|
| C1 n9bestRphi | Phase30 best-Rphi K | .261451487651 | **.429682791149** | 8.9063 | .429682791149 (same) |
| C0 baseline | baseline n9 K | **.006290758767** | .516431574789 | 4.8549 | .516431574789 (same) |
| shear (1,2) | K6 v1,v2 + line h3 | .194811174010 | .477095115039 | 7.2004 | .477095115039 (same) |
| shear (2,5) | K6 + line | .134593782962 | .482648522204 | 5.1344 | .482648522204 (same) |
| shear (0,0) | K6 + line | .125286163881 | .483797849567 | 4.9819 | .483797849567 (same) |
| shear (1,3) | K6 + line | .077958686464 | .498438180266 | 6.2638 | .498438180266 (same) |

Differences at optimized/best q are ≤~1e−14 floating roundoff; no genuine
below-baseline value. R2 at each best equals plane base R2 (optimization
sought Rphi, but no lower Rphi point found).

## 2. Method / coverage

- Coset-simplex exact row for X coset a: `P(d)∝q_{a+Kd}u1^{a(d)}`, d∈D9;
  sequential9-prefix recursion gives C_i/Elog/Ephi; q=δ0 recovers uniform
  crystal K⊥ exactly (validated known baselines).
- Direction check: for each of342 nontrivial cosets c, q=(1−ε)δ0+εδ_c at
  ε=1e−4; slope=(Rphi(q)−Rphi(base))/ε. All positive per table.
- Random sparse q: supports k=2,3,4,5,6,8, 30 random Dirichlet weights each
  (180/plane).
- Continuous: Nelder-Mead in simplex/softmax-like normalized weights on
  random supports k=2,3,4 (2 starts each, maxiter80); evaluated normalized
  weights; no improvement.
- No dense softmax over all343 cosets due O(s²) row cost/support; sparse
  k≤8 and ray checks cover local behavior; exact positive directional
  derivatives at δ0 document strict local minimum along all cosets.

## 3. Assessment / obstruction

C1 n9bestRphi remains global tested R_phi minimum `.429682791149`. All342
coset directional slopes strictly positive (≥4.85) and random/Nelder-Mead
sparse mixtures increase Rphi; no interior support≤8 lower point. Dense or
larger-support nonlocal mixtures not exhausted; no proof all-q minimum, but
no counterexample/drop. R2≤Rphi observed at all points (C1 R2 .26145<Rphi
.42968; C0 R2 .00629<Rphi .51643; etc); no Rphi≤0, hence no negative R2
from these simplices. No finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_simplex_Rphi.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase48/pod_s_spectral/w4_independent_simplex/scripts/01_simplex_Rphi.py>)
- [outputs/01_simplex_Rphi.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase48/pod_s_spectral/w4_independent_simplex/outputs/01_simplex_Rphi.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase48/pod_s_spectral/w4_independent_simplex/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase48/pod_s_spectral/w4_independent_simplex/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
