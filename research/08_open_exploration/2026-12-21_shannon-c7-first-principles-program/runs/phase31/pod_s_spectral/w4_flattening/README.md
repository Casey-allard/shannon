# Phase 31 / W4 — flattening Jensen gaps at n9 R2 shear baseline

**Worker:** `c7-pod-s/c7-s-w4` (task-162, tree-6be26c8968d658d3)
**Write scope:** `runs/phase31/pod_s_spectral/w4_flattening/` only.

## 0. Bottom line

- Validated baseline exactly: A=39, `R2=.006290758767102833`,
  `R_J=−.020822570099733`, `R_phi=.516431574789006`,
  target=`E ln(1/u1)=1.649547815037` (E=2.801243955546), and
  **`gap_sum=.027113328866836`**. Per-level EC and gaps match assignment:
  EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1];
  gaps=[0,.002319437,.017281464,.000726528,0,.006785900,0,0,0].
- **Found gap_sum smaller than baseline:** best gap `.017078442202`
  (reduction .010035) with shear φ=[[1,5],[3,3],[4,1]] on baseline K6 base,
  A=33; but its **R2 rises to `.125286164`** and R_J rises to `+.108207722`
  (from −.020823), target1.492554. So flattening gaps does not lower R2 here;
  the R_J/target increase dominates. No R2 lower than baseline, no R2≤0.
- Searches (13,909 evals? this run 11,542 + earlier? report phase counts):
  all162 single-entry edits (41 hitting, min R2 unchanged, min gap unchanged);
  5000 random coordinate permutations +3000 permutation gap swaps;
  1000 random shear +2500 shear gap SA; 2500 full gap SA; plus known R_phi
  permutation. Total tested **11,542**. No R2 improvement; no negative R2.
- Best R_phi still `.429682791` from prior Phase28 (not in this run's random
  search; our bestRphi baseline search initialized baseline and didn't reach
  .429; known perm R_phi=.464045 with R2=.261294, gap .091929). No new lower.

## 1. Baseline per-level data

| level i | EC_i | gap_i | Var(C_i) |
|---:|---:|---:|---:|
| 0 | .650216817 | 0 | 0 |
| 1 | .819798773 | .002319437 | .002911240 |
| 2 | .610892988 | .017281464 | .017149738 |
| 3 | .818746807 | .000726528 | .000967942 |
| 4 | 1.000000 | 0 | 0 |
| 5 | .735823056 | .006785900 | .008539103 |
| 6,7,8 | 1.000000 | 0 | ~2e-16 |

Exact Var(C_i) for baseline is in JSON (`validation`); gaps sum `.027113328867`.
`R_J=−Σln EC_i−target=−.020822570100`; `R2=R_J+gap_sum=.006290758767`.

## 2. Flattening results

Best gap candidate (shear φ=[[1,5],[3,3],[4,1]] on base v1,v2, h3=(1,2,3)):
K rows: first6 base `[4,5,0,2,5,1]`, `[5,3,4,5,5,6]`; last3 row0=(1,3,4),
row1=(5,3,1), row2=(1,2,3). A=33, E=2.534639521,target=1.492554433,
C_full=.197507888,R_full=.129422322.
- EC=[.665230240,.835271315,.617637758,1,1,1,.587847183,1,1]
- gaps=[0,.002328932,.014749511,0,0,0,0,0,0] sum **`.017078442202`**
- `R2=.125286163881`, `R_J=.108207721679`, `R_phi=.483797849567`.
Var(C_i)=[~0,.00302243,.01491713,0,0,0,~0,~0,~0].

So minimizing gap pushes EC_i→1 many levels (reduces gap) but increases
target/E and R_J; R2 = R_J+gap is much worse. No gap-lowering candidate lowered
R2; no R2≤0.

Other coverage:
- single-entry edits: 162 tried, 41 hitting; min R2=.006290758767,
  min gap=.027113328867, min R_phi=.516431575 (no change).
- 5000 random permutations: gap best `.026815758730` (slight lower), R2
  remained baseline; permutation gap hillclimb didn't beat significantly.
- known R_phi-permutation [6,1,0,2,3,4,5,7,8]: R2=.261294197,
  R_J=.169364809, R_phi=.464045191, gap=.091929389 (high gap, not flattening).
- shear/full SA on gap: best gap `.017078442`, best R2 baseline.

## 3. Assessment

Reducing Jensen gap sum does not lower R2 at n9 baseline; it drives EC_i toward1
and increases R_J/target, so R2 rises. Baseline appears a compromise minimizing
R_J at the cost of a moderate gap; no flattening counterexample to R2 positivity
or lower R2 found. Search not exhaustive; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_flattening.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase31/pod_s_spectral/w4_flattening/scripts/01_flattening.py>)
- [outputs/01_flattening.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase31/pod_s_spectral/w4_flattening/outputs/01_flattening.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase31/pod_s_spectral/w4_flattening/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
