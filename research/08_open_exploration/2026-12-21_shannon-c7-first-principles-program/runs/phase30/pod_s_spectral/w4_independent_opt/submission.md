# Submission — c7-pod-s/c7-s-w4, Phase 30 (task-159)

**Scope:** `runs/phase30/pod_s_spectral/w4_independent_opt/` only. Prior dirs read-only.

## Results

- Baseline validated exactly: K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], hitting342, A39, E=2.8012439555457, **R2=.006290758767102833**, Rphi=.516431574789006, RJ=−.020822570100, Rfull=+.003175784869.
- Strong search **13,909** n9 hitting-plane evaluations: 6000 baseline coordinate permutations; 2400 random shears across 60 n6 bases; greedy single-entry φ hillclimb top20 R2/top12 Rphi bases; full 3×9 entry/coordinate-swap/row-op SA mutations 2500 R2+1500 Rphi. Wall17.2s.
- **No lower R2 and no R2≤0 found**; best R2 unchanged `.006290758767` (0 lower, 0 negative). Best R_phi `.429682791149` (Phase28 shear candidate, not below previous; A41,R2=.261451488,RJ=.202629573,Rfull=−.047144443). Baseline permutations reached Rphi `.464045191` but not lower. No Rphi≤0.
- Search not exhaustive; residual directions non-shear 3D planes/higher n; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_strong_search.py`; `outputs/01_strong_search.json`.
