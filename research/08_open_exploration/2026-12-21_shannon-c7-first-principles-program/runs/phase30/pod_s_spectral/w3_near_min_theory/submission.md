# W3 Phase-30 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-159, tree-6be26c8968d658d3). **Scope:** only `runs/phase30/pod_s_spectral/w3_near_min_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Baseline and construction

Rows r1=(4,5,0,2,5,1|1,0,0), r2=(5,3,4,5,5,6|6,1,1), r3=(0,…,0|1,2,3): K(φ;v1,v2,L) with K6 base v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6), L=(1,2,3), φ=[[1,6],[0,1],[0,1]].

**Hitting independent of φ:** nonzero combination with (a,b)≠0 hits in first6 via hitting K6; a=b=0 gives cL hitting last3. Thus all 7^6=117,649 φ preserve hitting; any n6 hitting base (4,228 signed row multisets/7 orbits), any of8 hitting lines L, coordinate permutations also preserve hitting. (Last3 projection of baseline is invertible, so as row-space it is r=3 graph; structurally φ-sheared K6+L extension.) Baseline reproduced exactly: D39, E[a]2.801243955546,Cfull.191527553174,target1.649547815037,R2**.006290758767**,Rphi**.516431574789**,RJ**−.020822570100**,Rfull**.003175784869**; H−L9=.882103906111.

## 2. Why R2 near zero: prefix decomposition

EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1].

| i | EC | Elog=E[−lnC] | −lnEC | Jensen gap |
|---:|---:|---:|---:|---:|
|1|.650216817|.430449407|.430449407|0|
|2|.819798773|.201015804|.198696367|.002319437|
|3|.610892988|.510114941|.492833477|.017281464|
|4|.818746807|.200706920|.199980392|.000726528|
|5|1|0|0|0|
|6|.735823056|.313551502|.306765602|.006785900|
|7–9|1|0|0|0|

Sums: Elog **1.655838574**; −lnEC **1.628725245**; target **1.649547815**; gaps **.027113329**.
**R_J=−.0208225701**; **R2=R_J+gaps=−.0208225701+.0271133289=.0062907588**.
R2 small is a delicate cancellation: RJ already negative; Jensen gaps (mostly level3 .01728, level6 .00679) barely lift above0. Levels5,7–9 deterministic EC=1; large target(E[a]2.80124) paid by levels1–4 Elog1.342287 + level6 .313552. R2≤Rphi; baseline Rphi=.51643 much larger because distribution far from φ-minimizing.

## 3. Local probes (no lower R2)

- **36 single-entry φ neighbors:** all R2≥baseline; min neighbor R2=**.077958686** (entry[0,1],δ4); min neighbor Rphi=.498438180. Baseline strict single-entry local min.
- **1000 random φ:** min R2=**.006290758767** (same value at φ=[[4,6],[6,2],[2,2]],D39; degenerate/equivalent) — no lower. Min Rphi=**.477095115** at φ=[[4,4],[6,2],[4,1]], but there R2=**.194811174**,RJ=.121825993,Rfull=−.059853781,D41. Lower Rphi raises R2.
- **200 random coordinate permutations:** min R2=**.123570666** (>baseline); min Rphi=**.464045191** at perm[0,7,1,4,2,6,3,8,5] (lower Rphi, R2 rises); no lower R2.
- **8 hitting lines L (fixed φ):** R2=.006290759 for L=(1,2,3),(1,3,2),(1,4,5),(1,5,4); others give .373786449 or .384390103; Rphi .5388–.5517; Rfull can negative; none lower R2.
- No R2≤0 or Rphi≤0 found.

## 4. Candidate families / constraints

1. Exhaust all117,649 φ per base/L/order (hitting automatic); local+1000 random found none below .006290759; w4 prior 3,125+6,000 local same floor. Structured rank≤1/2 φ, GL2 equivalences, two-entry moves candidates.
2. Base K6 edits across4,228 hitting signed multisets/7 orbits; target n6 base R2/order (K* order R2 .030747; low base .044035 used here).
3. 8 hitting lines × coordinate permutations: baseline L class/order favorable for R2, not Rphi.
4. Broader r1 shears/non-φ structures; Phase28 shears lowered R2 for low-R2 n6 base vs split; baseline is such a φ-shear; nonmonotone order dependence remains.
5. **R2=R_J+Σgaps; gaps≥0; RJ can negative.** R2≤0 requires gaps≤−RJ; no analytic bound prevents crossing; R2≤Rphi means Rphi must also fall; sampled Rphi≥.464. Rate1/3 tight; no all-n proof.

## Files

- `scripts/01_r2_analysis.py` → `outputs/01_r2_analysis.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified:** baseline values/EC; φ family hitting-free (117,649); per-level decomposition R2=.006291=RJ(−.020823)+gaps(.027113); deterministic levels5,7–9. **Probes:** 36 single-entry φ,1000 random φ,200 orders,8 lines — none lower R2 than .006290758; lower Rphi (.464/.477) raises R2; no R2/Rphi≤0. **Open:** exhaustive φ/order/line/base, nonlocal φ moves, broader shears; no analytic lower bound R2>0. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
