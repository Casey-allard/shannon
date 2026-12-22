# Pod S — PHASE 31 RESULTS (task-162, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase31/pod_s_spectral/`. **Status:** Phase-31 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** compute per-coordinate distributions of Y_i=−ln C_i at the n9 R2
shear (means/variances/cumulants/Jensen gaps); compute sharp bounded-variable
envelope G(μ,var); test Σ_i G ≥ −R_J+c n; try flattening perturbations.

**VERDICT: THE SHARP MARGINAL MEAN+VARIANCE ENVELOPE FAILS TO CERTIFY R2 AT
BASELINE.** At n9 R2 shear K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
[0,0,0,0,0,0,1,2,3]]:
- actual Jensen gaps Σg_i=.027113328866835; sharp envelope ΣG(μ_i,v_i)=
  **.0156185374521389** (57.60% of actual gap; slack .011494791414697).
- −R_J=.02082257009973. **ΣG−(−R_J)=−.005204032648 <0 ⇒ test fails at c=0.**
- c0=R2/9=.000698973196345; −R_J+c0·9=.0271133288668; margin
  **−.0114947914147 <0 ⇒ test fails at baseline c0.**
- Optimal envelope constant c_env=(ΣG+R_J)/9=**−.000578225850 <0**; no positive
  c follows. R_J+ΣG=−.005204032648<0 (negative lower bound on R2), whereas
  actual R2=.006290758767. Mean+variance marginals alone do not even certify
  R_J≤R2/positive R2 at this shear; higher moments/support/full conditional
  distributions are needed.
- G formula/sharpness: Y∈[0,L=ln7], g=E[Y]+ln E[e^{−Y}], G(μ,v)=μ+ln min
  {E e^{−Y}:EY=μ,Var=v}=ln[(d²e^{v/d}+v e^{−d})/(d²+v)], d=L−μ,
  0≤v≤μd; extremizer two-point {a=μ−v/d,L}, P(L)=v/(d²+v). Verified sharp
  (extremizer gap=G within1.6e−16), G≥0,G≤actual gap. Equality iff conditional
  law is exactly that two-point law; actual C_i laws are interior 2–3 atoms
  with NO mass at C=1/7 (Y=L), so G is strict at every nondegenerate level
  (loss level3 .007475, level6 .002864). G not jointly convex in (μ,v)
  (Hessian indefinite;332/1000 midpoint violations).
- Flattening (w4): 14,042 evaluations; **no move lowered R2 below baseline;
  negative_R2_count0,R2_lower_than_baseline_count0.** Best gap reduced to
  .017078442202 at shear φ=[[1,5],[3,3],[4,1]] rows [[4,5,0,2,5,1,1,3,4],
  [5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]] (D33,A33; R_J=.108207721679,
  R2=.125286163881,R_phi=.483797849567) — gap lowered .010035 but R2 rose
  sharply; baseline remains best R2. R_phi-min perm[6,1,0,2,3,4,5,7,8]
  R2=.261294197,R_phi=.464045191,gap=.091929389 high (not flattening).
- **Worker corrections:** w1_Yidist output is INVALID (reports EC>1, negative
  Y means for i≥1; erroneous indexing); not corrected before finalization and
  NOT used. Correct per-coordinate distributions/moments from w2
  (`01_baseline_moments.json`), w3, w5 (`phase31_audit.json`). w5's earlier G
  used wrong L=.5888626 (ln1/u1) giving wrong ΣG=.025096188; retracted;
  final w5 uses L=ln7 and matches w2/w3 ΣG=.015618537452. w5 final audit
  pass:true,audit_complete:true (discrepancies record w1 invalidity and its
  own corrected L). Corridor unchanged; no finite-only Θ claim.

---

## 1. Baseline per-coordinate distributions (w2,w3,w5 correct; w1 invalid)

K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]];
|K|=343,342 nonzero,hitting0 bad,D39,|K⊥|=117,649; E[a]=2.801243955545724,
target=1.6495478150368095,C_full=.1915275531742883,R_full=.003175784868794,
R_J=−.020822570099730,R2=.006290758767102833,R_phi=.516431574789006,
H−L9=.8821039061113574. For x uniform K⊥, Y_i(x)=−ln C_i(x),
C_i(x)∈[1/7,1]; correct moments/cumulants and EC:
| i | μ_i=E[Y] | v_i=Var(Y) | κ3(Y) central | κ4(Y) central | EC_i=E[C] | g_i=μ+lnEC | G(μ,v) |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0|.430449407|0|0|0|.650216817|0|0|
|1|.201015804|.004798711|+.000480695|7.11797e−5|.819798773|.002319436706|.001449770685|
|2|.510114941|.029922283|−.012927570|.006827278|.610892988|.017281463891|.009806298213|
|3|.200706920|.001457489|+.0000123135|2.41116e−6|.818746807|.000726528389|.000440203380|
|4|0|0|0|0|1|0|0|
|5|.313551502|.012613254|−.002744899|.001013902|.735823056|.006785899881|.003922265174|
|6,7,8|0|0|0|0|1|0|0|
Excess kurtosis κ4/v²: i1 .0911,i2 4.6253,i3 −1.8649,i5 3.3730. Sums:
Σμ=1.6558385738039125; Σ−lnEC=1.628725244937079; **Σg=.0271133288668336**
(=R2−R_J); ΣG=**.015618537452138882**; loss Σ(g−G)=.011494791414697
(42.40% of actual gap).
C_i distributions (w2; probabilities): i0{.650216817:1}; i1
{.847369: .792959, .714206: .207041}; i2{1:.100206,.576242:.728516,
.530629:.171278}; i3{.780327:.299345,.795573:.164649,.847322:.536006};
i4{1:1}; i5{1:.100206,.719232:.754173,.639961:.145621}; i6–i8{1:1}.
Y_i atom values are Y=−ln C for the listed C atoms (2–3 atoms per
nontrivial level); exact Y values are in w2/w3 outputs. No C_i atom at1/7.

## 2. Sharp bounded-variable envelope G(μ,v) (w2,w3,w5)

Y∈[0,L=ln7=1.945910149055313]; g=E[Y]+ln E[e^{−Y}]=E[−ln C]+ln EC≥0;
R2=R_J+Σg_i. For μ=EY, v=VarY, d=L−μ:
**G(μ,v)=ln[(d² e^{v/d}+v e^{−d})/(d²+v)]**, 0≤v≤μd.
Extremizer: P(Y=L)=v/(d²+v), P(Y=a)=d²/(d²+v), a=μ−v/d. Family
{1,y,y²,e^{−y}} extended Chebyshev (Wronskian −2e^{−y}≠0): lower moment bound
extremal supported at interior a (double) + endpoint L (simple); dual
quadratic q tangent at a/matches at L, q≤e^{−y}; w2 grid LP/dual and w5
extremizer check confirm sharpness (g_ext=G within~1.6e−16). G≥0,G≤actual
gap all levels. Equality iff actual conditional law is exactly that two-point
law; actual laws have interior 2–3 atoms/no endpoint mass, so strict at i1,i2,
i3,i5. G convex in v at fixed μ but **not jointly convex** in (μ,v)
(Hessian indefinite: eigenvalues ~−.058/+ .097 at baseline;332/1000 random
midpoint convexity violations). No Jensen-over-marginals convexity shortcut.
w5 initial G erroneously used L=ln(1/u1)=.5888626 (wrong), giving G
[.0021238,.0164892,...],ΣG=.025096188, and a claimed positive lower bound
+.0042736; **retracted**; correct L=ln7 yields values above and lower bound
−.005204032648<0. w2/w3 were correct throughout.

## 3. Envelope certification test at baseline

| quantity | value |
|---|---:|
| ΣG | **.0156185374521389** |
| −R_J | .0208225700997304 |
| ΣG−(−R_J) | **−.005204032648 <0 (FAIL c=0)** |
| c0=R2/9 | .0006989731963448 |
| −R_J+c0·9 | .0271133288668337 |
| ΣG−threshold | **−.0114947914147 <0 (FAIL c0)** |
| c_env=(ΣG+R_J)/9 | **−.000578225850 <0** |
| R_J+ΣG | **−.005204032648 <0** |
| actual R2 | .006290758767 |
Pass/fail: (a) ΣG≥−R_J (c=0, certifies R_J≤R2) **FAIL** by .00520403.
(b) ΣG≥−R_J+c0 n (c0=R2/n, certifies baseline R2 via marginals)
**FAIL** by .01149479. c_env negative: no positive c certified. The envelope
lower bound R_J+ΣG=−.005204<0 is negative/trivial; actual R2 positive only
because actual gaps exceed the marginal lower bounds by .01149479. Higher
moments/full distributions/support info needed; two moments insufficient
(actual gap .02711333 vs envelope .01561854).

## 4. Flattening perturbations (w4,w5)

Baseline gaps [0,.002319437,.017281464,.000726528,0,.006785900,0,0,0],
EC above; VarC=[0,.002911240,.017149738,.000967942,0,.008539103,~0,~0,~0].
w4 tested **14,042** evaluations: all162 single-entry edits (41 hitting; min
R2/gap baseline);5000 random coordinate perms;3000 perm gap swaps;1000 random
shears;2500 shear gap simulated annealing;2500 full gap simulated annealing.
**Best R2 remains baseline .006290758767; R2_lower_than_baseline_count=0;
negative_R2_count=0; gap_lower_than_baseline_count=1.**
**Best gap candidate** (shear φ=[[1,5],[3,3],[4,1]] on baseline K6 base):
K=[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]], A/D33,
E=2.534639520717,target=1.492554432836,C_full=.197507888236,
EC=[.665230240,.835271315,.617637758,1,1,1,.587847183,1,1],
VarC=[~0,.003022425,.014917127,0,0,0,~0,~0,~0],
gaps=[0,.002328932,.014749511,0,0,0,0,0,0], **gap_sum=.017078442202**
(below baseline .027113329 by .010035), **but R_J=+.108207721679 (vs baseline
−.020823), R2=.125286163881 (much worse), R_phi=.483797849567,
R_full=.129422322167.** Flattening reduces Jensen gaps but raises target/R_J
enough that R2 worsens; no gap-lowering move lowered R2. Other top gap
candidate R2=.135148654,gap=.026815759. Known R_phi-min perm
[6,1,0,2,3,4,5,7,8]: R2=.261294197,R_J=.169364809,R_phi=.464045191,
gap=.091929389 (high gap, not flattening). w5 independently verified best
gap candidate hitting/K343/D33/values.

## 5. w5 audit/final status

Final audit pass:true,audit_complete:true; discrepancies: (i) own earlier G
L-error retracted and corrected; (ii) w1_Yidist output erroneous (EC>1,
negative Y means) still uncorrected at audit, flagged do not use. w5
independently verified baseline moments, correct G formula/sharpness and
ΣG=.015618537452, both certification tests fail, w4 best gap candidate.
Floats finite sums; no exact interval/rational certificate; w1 invalid output
not used. No finite-only Θ claim; corridor unchanged.

## 6. Status/gaps

**Established:** correct per-coordinate Y_i distributions/moments/cumulants
(above); sharp G and ΣG=.015618537452; **envelope fails both c=0 and c0
tests; c_env<0; marginal mean+variance insufficient**; actual gaps exceed
envelope by42.4%; G not jointly convex; flattening can reduce gap but not R2
(best R2 baseline; best gap .017078442202 has R2 .125286); no R2≤0.
**Open:** no higher-moment/support envelope capable of certifying positive c
at baseline (or all-n); w1 distribution output uncorrected/invalid; no exact
certificate; no analytic lower bound R2>0; no finite-only Θ claim.

## 7. Files

`PHASE31_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_Yidist/` (INVALID output,
flagged; fallback docs), `w2_envelope/`, `w3_envelope_theory/`,
`w4_flattening/`, `w5_phase31_audit/`.
