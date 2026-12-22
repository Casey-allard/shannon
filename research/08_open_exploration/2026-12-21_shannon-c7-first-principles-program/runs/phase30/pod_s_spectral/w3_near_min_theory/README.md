# Pod S / W3 Phase 30 — structure of the n9 R2-min crystal and local perturbation families

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-159, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase30/pod_s_spectral/w3_near_min_theory/` only |
| status | phase-30 complete; baseline reproduced; R2≈.006291 is a delicate R_J+Jensen-gap cancellation; single-entry φ/random φ/line/order probes find no lower R2; R_phi can be lowered only while R2 rises |

## 0. Baseline K9 and construction / hitting freedom

Rows:
\(r_1=(4,5,0,2,5,1\mid1,0,0)\), \(r_2=(5,3,4,5,5,6\mid6,1,1)\), \(r_3=(0,0,0,0,0,0\mid1,2,3)\).
Represent as \(K(\phi;v1,v2,L)\) rows \([v1,\phi e_1]\), \([v2,\phi e_2]\), \([0,L]\), with K6 base v1=(4,5,0,2,5,1), v2=(5,3,4,5,5,6), L=(1,2,3), φ=[[1,6],[0,1],[0,1]].

* **Hitting is independent of φ:** every nonzero combination \(a r_1+b r_2+c r_3\) with (a,b)≠0 has first6 = a v1+b v2, nonzero combination of the hitting K6 plane, so hits{3,4} in first6; if a=b=0 then cL hits last3 (L=(1,2,3) is a hitting line). Thus **all 7^6=117,649 matrices φ∈F7^{3×2} preserve hitting**, and base K6 may be any n6 hitting plane (4,228 signed row multisets/7 GL2 orbits) and L any of8 hitting lines. Coordinate permutations also preserve hitting. (Projection to last3 for baseline is invertible, so as a 9×3 row-space it is r=3 graph over last3; structurally it is the φ-sheared extension of K6 by L, with hitting guaranteed by base+line.)

Baseline values reproduced exactly: D=|D9∩K⊥|=39; E[a]=**2.801243955546**; C_full=**.191527553174**; target=**1.649547815037**; **R2=.006290758767**; **R_phi=.516431574789**; **R_J=−.020822570100**; **R_full=.003175784869**; H−L9=6ln7−9lnθ=**.882103906111**.

## 1. Why R2 is near zero: prefix-collision decomposition

EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]. Per-level contributions:

| level i | EC_i | Elog_i=E[−lnC_i] | −ln(EC_i) | Jensen gap Elog_i+lnEC_i |
|---:|---:|---:|---:|---:|
|1|.650216817|.430449407|.430449407|0|
|2|.819798773|.201015804|.198696367|.002319437|
|3|.610892988|.510114941|.492833477|.017281464|
|4|.818746807|.200706920|.199980392|.000726528|
|5|1|0|0|0|
|6|.735823056|.313551502|.306765602|.006785900|
|7,8,9|1|0|0|0|

Sums: Elog=**1.655838574**; −lnEC=**1.628725245**; target=**1.649547815**; Jensen-gap sum=**.027113329**.
\[
R_J=\sum_i(-\ln EC_i)-\text{target}=-.0208225701,\qquad
R_2=R_J+\sum_i Gap_i=-.0208225701+.0271133289=\mathbf{.0062907588}.
\]
Thus R2 is small through a delicate cancellation: R_J is already negative; the Jensen gaps (mostly level3 .01728 and level6 .00679) barely lift it above zero. Levels5,7,8,9 are deterministic (EC=1, zero entropy); the large target (E[a]=2.80124) is paid almost entirely by Elog at levels1–4 (sum1.342287) plus level6 .313552. R2≈target equality is accidental/near-tuned, not from small entropy: total Elog 1.65584 is large but target 1.64955 is larger; the difference is .00629. Since R2≤R_phi (Elog≥Ephi by definition of φ as minimum entropy at collision), if R2 could cross zero Rphi would also; but at baseline Rphi=.51643 is much larger because gap distribution is far from φ-minimizing.

## 2. Local perturbation probes (no lower R2 found)

* **Single-entry φ neighbors** (36 changes of one of6 φ entries by nonzero δ): all R2≥baseline; minimum neighbor R2=**.077958686** (entry [0,1],δ=4); min neighbor Rphi=.498438180. Baseline is strict local min in this single-entry φ-neighborhood.
* **Random φ scan (1000 random φ, hitting always preserved):** min R2=**.006290758767** (same baseline value at φ=[[4,6],[6,2],[2,2]], D39; degenerate/equivalent family) — no lower. Min Rphi=**.477095115** at φ=[[4,4],[6,2],[4,1]], but there R2=**.194811174**, RJ=.121825993, Rfull=−.059853781, D41. Lowering Rphi raises R2 substantially; not a route to lower R2.
* **Random coordinate permutations (200 of 9! on baseline):** min R2=**.123570666** (>baseline); min Rphi=**.464045191** at perm [0,7,1,4,2,6,3,8,5] (lower Rphi, but R2 rises); no lower R2. Coordinate order affects prefix collisions; baseline order is favorable for R2.
* **Hitting line L on row3 (all8 hitting lines, fixed φ):** R2=.006290759 for L=(1,2,3),(1,3,2),(1,4,5),(1,5,4) (same class); other four give R2 .373786449 (L=(1,2,4),(1,4,2)) or .384390103 (L=(1,3,5),(1,5,3)); Rphi .5388–.5517, Rfull can be negative (−.077/−.107); none lower R2. Baseline L choice is in the good class.
* No R2≤0 found; no Rphi≤0; Rfull already negative in several neighbors (known relaxation failure).

## 3. Candidate families / constraints to push R2 lower

1. **Exhaustive φ family:** all117,649 φ per base/L/order. Hitting automatic. Local single-entry +1000 random found none below .006290759; w4 prior 3,125+6,000 local also stopped at .006290759. Larger structured search (all φ with rank≤1/2, symmetries φ→GL2 equivalence, local 2-entry moves) is a candidate for w2/w4.
2. **Base K6 edits:** any of4,228 hitting signed row multisets/7 orbits (n6 scan); w4 sampled top R2/Rphi bases. To lower R2 target the n6 base R2 itself and its coordinate order; K* order gave .030747, lead .190253; low base R2 .044035 was used here.
3. **Line/order:** 8 hitting lines×coordinate permutations; line class and order matter strongly (section2); baseline L=(1,2,3) class, order [0,1,2,3,4,5,6,7,8] favorable for R2 but not Rphi.
4. **Broader n9 r1 shears / non-φ structures:** Phase28 found r1 shears from low-R2 n6 base can lower R2 relative to split; baseline is exactly such a φ-shear. Further shear/ordering can raise or lower R2 nonmonotonically; search over full affine shears and base orbits is open.
5. **Obstructions:** R2=R_J+ΣJensen gaps; R_J can be negative; Jensen gaps nonnegative. To get R2≤0 requires Σ gaps ≤−R_J (more negative R_J / larger gap balance). Levels with EC=1 contribute zero; the first4-6 levels control both. No analytic bound prevents R2→0 or crossing; R2≤Rphi means Rphi would have to fall too, and currently sampled Rphi≥.464; no R2/Rphi≤0 found. Rate1/3 tight for linear hitting K; no all-n proof.

## 4. Files

* `scripts/01_r2_analysis.py` → `outputs/01_r2_analysis.json` — baseline per-level EC/Elog/gap, single-entry φ neighbors (36), random φ (1000), random orderings (200), 8 line variations, all metrics.
Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Verified:** baseline all values and EC; construction K(φ;K6,L) hitting independent of φ (117,649 free φ); per-level decomposition shows R2=.006291 is R_J(−.020823)+Jensen gaps(.027113) cancellation; deterministic levels5,7–9. **Probes:** 36 single-entry φ neighbors,1000 random φ,200 orderings,8 lines — none lower R2 than .006290758; Rphi can be lowered to .464/.477 only while R2 rises; no R2/Rphi≤0. **Open:** exhaustive φ/order/line/base search, two-entry/nonlocal φ moves, broader shears; analytic lower bound R2>0 not found. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
