# Pod S — PHASE 30 RESULTS (task-159, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase30/pod_s_spectral/`. **Status:** Phase-30 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** take n9 R2=.006290758767 shear and locally optimize row
edits/shears/coordinate permutations preserving hitting; try to lower R2
toward zero or below; report best candidates.

**VERDICT: R2 WAS NOT LOWERED BELOW .006290758767 by any tested local
optimization, and no R2≤0 or R_phi≤0 was found.** Baseline remains the lowest
R2 found in every search (w1 exact all9! orders, w2 row edits/hillclimb, w4
13,909-evaluation strong search). w1's exact subset-DP over **all 9!=362,880
coordinate permutations** proves the baseline order is the global R2 minimum
for this K9; R2 cannot be lowered by any coordinate permutation. w2 exhaustive
single-entry row edits (162;41 hitting) and R2 hillclimb (5,184 evals;300
multiedits) found no improvement. w4 13,909 evaluations found no lower R2
(negative_R2_count=0, lower_than_baseline_R2_count=0). Best n9 R_phi overall
remains **+.429682791149** (w4 candidate, same as Phase28 best; not lowered);
w1 permutation scan lowers baseline R_phi from .516431575 to .464045191372
(all9! exhaustive) at perm[6,1,0,2,3,4,5,7,8], still above .429682791 and
positive. R_J negative at baseline (−.020822570100); R_full positive baseline
(.003175784869) but negative at some R_phi-best/hill candidates. w5 final
audit pass:true,audit_complete:true,discrepancies empty. All values float64
finite sums/DP; no interval/rational exact certificate; no R2≤0 counterexample;
no finite-only Θ claim.

---

## 1. Baseline verified (all workers)

K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
dim3,|K|=343,342 nonzero, hitting{3,4} **0 bad**, D=K⊥∩{0,±1}^9 size**39**,
uniform K⊥ size7^6=117,649 exact P9. E[a]=**2.801243955545724**, target=
**1.6495478150368095**, C_full=**.1915275531742883**, **R_J=
−.020822570099730**, **R2=.006290758767102833**, **R_phi=
.516431574789006**, **R_full=+.003175784868794**, H−L9=.8821039061113574.
EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1].

## 2. w1 exact exhaustive coordinate permutations (all 9! via subset DP)

Sequential collision/entropy/EC depends only on prefix set S and next coord j;
precompute f(S,j) for512×9, DP over subsets covers all362,880 orders exactly
(no truncation).
| objective | global value | best order |
|---|---:|---|
| **min R2** | **.006290758767103** | identity [0,1,2,3,4,5,6,7,8] (baseline; cannot lower) |
| **min R_phi** | **.464045191372372** | [6,1,0,2,3,4,5,7,8]; R_J=.169364809,R2=.261294197 |
| **min R_J** | −.020822570099733 | [0,1,2,3,4,6,7,8,5] (also baseline value) |
| **max R_J** | .437852308674024 | [3,5,6,0,2,1,4,7,8]; R2=.550231604,R_phi=.764142151 |

- **R2 cannot be lowered below baseline .006290758767 by any coordinate
  permutation**; stays positive, no zero/negative.
- R_phi can be lowered to .464045191372 (from baseline .516431575), still
  positive and above Phase28/w4 best .429682791.
- R_full/E[a]/target/C_full are order-invariant; R_full=.003175784869
  positive at all orders. All **512 independent coordinate sign flips** give
  identical R2/R_phi/R_J (max abs diff0.0), hitting preserved; sign flips are
  symbol relabelings. Random5000 orders hit same minima, consistent with DP.

## 3. w2 row edits/hillclimb (single-entry + multi-edit)

- **Exhaustive single-entry edits:** 3×9×6=**162** neighbors; rank3 all162;
  **hitting41/162**; all hitting edited matrices evaluated. **Best R2=
  baseline .006290758767** (edit[1,2,3] identical metrics); **no edit lowers
  R2, no R2≤0**.
- Best single-entry R_phi=**.477095115040** at edit[1,6,2] (row1 col6 6→2):
  rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,1,1],[0,0,0,0,0,0,1,2,3]];
  R2=.194811174010,R_J=.121825993180,R_full=−.059853781244,Ea2.925996661699,
  D41. (Same value as w3 random-phi min R_phi .477095115.)
- Most negative R_full single edit: −.10720274702142274 at edit[0,6,6];
  rows [[4,5,0,2,5,1,6,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
  Ea3.012328213000813,D45; R2=.373786448771,Rphi=.551721532522,RJ=.270221946353.
- Best R_J=−.020822570099732207=baseline.
- **R2 hillclimb:** best-improvement single-entry edits; at stalls random
  GL3(7) basis changes+single-entry edits (basis-invariant neighborhood, up
  to30 bases): **local minimum at step0**, no improving edit; evals=**5,184**;
  all-time best remains baseline .006290758767.
- **Multi-edit trials:**300 trials (random GL3 basis+2–3 random entry changes
  from R2-best):0 improvements; best R2 unchanged.
- Supplementary **R_phi hillclimb** from best single-entry R_phi neighbor:
  2 steps, best R_phi=**.47284029743645073** at rows
  [[0,0,0,0,0,0,3,6,2],[4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]];
  R2=.213198690232,R_J=.126981557527,R_full=−.124882544109,D43. Still above
  w1 perm-min .464045 and w4 best .429683.
All witnesses hitting true/rank3. Heuristic/sampled except single-entry
exhaustive; no R2≤0/R_phi≤0.

## 4. w3 near-min theory/local probes

Baseline written K(φ;v1,v2,L) with n6 base v1=(4,5,0,2,5,1),
v2=(5,3,4,5,5,6), L=(1,2,3), φ=[[1,6],[0,1],[0,1]]. Hitting independent of
φ: any nonzero combination with (a,b)≠0 hits first6 via K6; a=b=0 gives cL
hitting last3 ⇒ **all7^6=117,649 φ preserve hitting**. Any n6 hitting base
(4,228 signed row multisets/7 orbits), any hitting line L, coordinate
permutations preserve hitting.
**Why R2 near zero — prefix-collision decomposition:** EC levels above;
per-level Elog=E[−ln C] vs −ln EC and Jensen gaps:
| i | EC | Elog | −ln EC | gap |
|---:|---:|---:|---:|---:|
|1|.650216817|.430449407|.430449407|0|
|2|.819798773|.201015804|.198696367|.002319437|
|3|.610892988|.510114941|.492833477|.017281464|
|4|.818746807|.200706920|.199980392|.000726528|
|5|1|0|0|0|
|6|.735823056|.313551502|.306765602|.006785900|
|7–9|1|0|0|0|
Sums Elog=1.655838574, −lnEC=1.628725245, target=1.649547815, gaps
=.027113329. **R2=R_J+gaps=−.0208225701+.0271133289=.0062907588.** R2 small
is delicate cancellation: R_J already negative; Jensen gaps (mostly level3
.017281464, level6 .0067859) barely lift above zero. Levels5,7–9 deterministic
(EC=1). R_phi much larger .51643 (far from φ-minimizer).
Local probes: **36 single-entry φ neighbors** all R2≥baseline; min neighbor
R2=.077958686 (entry[0,1],δ=4), min neighbor R_phi=.498438180; baseline
strict single-entry local min. **1000 random φ:** min R2=.006290758767
(degenerate same value, e.g. φ=[[4,6],[6,2],[2,2]]), no lower; min R_phi
=.477095115 at φ=[[4,4],[6,2],[4,1]] where R2=.194811174,RJ=.121825993,
Rfull=−.059853781,D41 (lowering R_phi raises R2). **200 random orders:** min
R2=.123570666>baseline, min R_phi=.464045191 at perm[0,7,1,4,2,6,3,8,5]
(lower R_phi, R2 rises). **8 hitting lines L fixed φ:** R2=.006290759 for
L=(1,2,3),(1,3,2),(1,4,5),(1,5,4); others .373786449/.384390103; Rphi
.5388–.5517; none lower R2. No R2≤0/R_phi≤0. No analytic lower bound
R2>0; R2≤0 would require gaps≤−R_J; sampled R_phi≥.464.

## 5. w4 independent strong search

**13,909 n9 hitting-plane evaluations**, wall~17.2s: 6000 random coordinate
permutations of baseline; 2400 random shears across60 n6 hitting bases
(topR2/Rphi+baseline+random); greedy single-entry φ hillclimb on top20 R2 and
top12 R_phi bases; full3×9 single-entry/coordinate-swap/GL3-row-op simulated
annealing 2500 for R2 +1500 for R_phi.
- **Best R2 remains baseline .006290758767**; **negative_R2_count=0**;
  **lower_than_baseline_R2_count=0**.
- **Best R_phi=+.4296827911491303** at rows
  [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]]
  (meta shear_random; base[0,2,4,0,1,0,6,3,2,4,4,2],φ[[6,2],[1,2],[3,4]]);
  D41, C_full=.189889019428,Ea2.901287858254,target2.244909977708,
  RJ=.202629573138,R2=.261451487651,R_full−.047144442521. Same as Phase28 best
  R_phi; not lowered. No R_phi≤0.
Search not exhaustive: residual directions non-shear3D hitting planes/higher n;
no finite-only Θ claim.

## 6. w5 final audit

pass:true,audit_complete:true (early false superseded), discrepancies empty.
Independently verified baseline values; w1 min-R_phi order values
(K343,bad0,D39,RJ.169364808792,R2.261294197358,Rphi.464045191372,
Rfull.003175784869; did not rerun full362880 DP—exact coverage is w1
subset-DP claim); w2 witnesses/hill values (Rphi hill candidate K343,bad0,D43,
RJ.126981557527,R2.213198690232,Rphi.4728402974266,Rfull−.124882544109);
w4 best R_phi candidate (K343,bad0,D41,RJ.202629573138,R2.261451487651,
Rphi.429682791149,Rfull−.047144442521) and counts; w3 baseline/random orders.
Lowest R2 .006290758767 baseline across w1/w2/w4; lowest R_phi .429682791149
w4; R_J negative baseline; R_full negative some Rphi/hill candidates but
positive baseline. All R2/R_phi positive across tested; no nonpositive
candidate; floats/DP only, no exact interval/rational cert.

## 7. Status/gaps

**Established:** baseline R2=.006290758767 remains the minimum across:
exact all9! coordinate permutations (w1), exhaustive single-entry edits and
R2 hillclimb/multiedits (w2), 1000 random φ/36 single-entry φ/200 orders/8
lines (w3), and13,909 independent strong-search evaluations (w4). **No
R2≤0 or R_phi≤0 found; R2 not lowered below .006290758767.** Baseline R_J
negative; R2=R_J+gaps positive by delicate .027113329 Jensen-gap margin;
best R_phi .429682791149 unchanged from Phase28; R_phi permutation min
.464045191. **Open:** no exhaustive all φ(117,649)/all bases/lines/orders
simultaneously; no analytic lower bound R2>0; no all-n proof; all float64
finite sums/DP, no exact interval/rational certificate; no finite-only Θ
claim; corridor unchanged.

## 8. Files

`PHASE30_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_perm_exhaust/`,
`w2_row_edits/`, `w3_near_min_theory/`, `w4_independent_opt/`,
`w5_phase30_audit/`.
