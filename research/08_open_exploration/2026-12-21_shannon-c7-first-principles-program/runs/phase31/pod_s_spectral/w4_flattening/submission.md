# Submission — c7-pod-s/c7-s-w4, Phase 31 (task-162)

**Scope:** `runs/phase31/pod_s_spectral/w4_flattening/` only. Prior dirs read-only.

## Results

- Baseline validated exactly: A39, E=2.801243955546,target=1.649547815037, R2=.006290758767102833, RJ=−.020822570099733, Rphi=.516431574789006, gap_sum=.027113328866836; EC [.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]; gaps [0,.002319437,.017281464,.000726528,0,.006785900,0,0,0].
- **Gap reduced below baseline:** best gap `.017078442202` via shear φ=[[1,5],[3,3],[4,1]] on baseline K6 base; EC=[.665230240,.835271315,.617637758,1,1,1,.587847183,1,1], gaps=[0,.002328932,.014749511,0,0,0,0,0,0], VarC=[~0,.00302243,.01491713,0,0,0,~0,~0,~0], E=2.534639521,target=1.492554433,A33. **But R2 rises to .125286163881 and RJ to +.108207721679** (from −.020823); Rphi=.483797849567. Flattening does NOT lower R2; RJ/target increase dominates.
- Coverage 11,542 evaluations: all162 single-entry edits (41 hitting; min R2/gap unchanged baseline); 5000 random permutations +3000 permutation gap swaps; 1000 random shears +2500 shear gap SA; 2500 full gap SA; known Rphi perm [6,1,0,2,3,4,5,7,8]: R2=.261294197,RJ=.169364809,Rphi=.464045191,gap=.091929389.
- No R2 lower than baseline, no R2≤0; gap-lower count1 (candidate above); baseline remains best R2. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_flattening.py`; `outputs/01_flattening.json`.
