# c7-v-w1 — Phase-43 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 43 (goal round 42), shared
task-199, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase43/pod_v_verify/c7-v-w1/`; phase0–42 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase42_baseline.md`, `submission_phase42_baseline.md`; phase42 hash
baseline `outputs/phase42_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop below P5 product minimum
R2 .392719957157 / R_phi .584176013899 or n9 .006290758767/.429682791149 or
n3 H .0812512111/.152490662.** Corridor `3.2588407547461085 ≤ Θ(C7) ≤
θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER upper** (authority108–112,
Lean114). **Structural product P5 vertices verified (Kronecker injectivity);
minimum structural/product vertex H×p2 R2 .392719957157,Rphi .584176013899.
NO feasible P5 random-objective LP vertex returned (highspy attempts
kModelEmpty API artifact; E w4 lp_runs empty). W1 `product_vertex`/saved
`vertex_product.npy` is INFEASIBLE artifact — low values .07366/.11434 etc
must be discarded.** No all-n proof.

Own `scripts/audit_p5_vertices_phase43.py` → `outputs/p5_vertices_phase43_audit.json`;
own invalid-npy audit `outputs/p5_product_own_audit.json`.

## 1. P5 formulation verified

P5={p≥0: W1^⊗5 p=θ^-5 1}; R=W1[:5,:], A=R^⊗5 shape **3125×16807**,
nnz **759,375=3125·3^5**, rank **3125**, affine dim **13682**,
b=θ^-5 1=**.0024879170669000715**; sum p=1 implied; uniform feasible
residual2.6e−18. Any P5 point valid u1 face density, not necessarily crystal.

## 2. Structural vertices — verified by tensor injectivity

W on support injectivity: p1 support5 rank5 min eig .10205887994948; p2
support21 rank21 min eig .12810124593682; H support49 rank49 min eig
.69202147163009. Kronecker product of vertices is a vertex (W_S=⊗W_{S_i}
injective). Values (E w1/Pod S w3; all positive, far above minima):
- **H×p2 support1029: R2 .39271995715691743, R_phi .5841760138994618,
  R_J .31594774254546376, R_full .3421658867014634**; w1 product eval
  maxrowres4.22e−15, Ea1.1523161746497765, target.6785559052655981,
  Cfull.3603347595513356, EC[.5878471828,1,1,.7397222878,.8506666526].
  Equals known P5 product minimum; no drop below it.
- p1×H×p1 support1225: R2 .6091772635039662, R_phi .8084045273463342,
  R_J .49125101788865244.
- p1^3×p2 support2625: R2 1.103357824691234, R_phi1.4155561475348377,
  R_J .8496962416568128.
- **p1^5 support3125: R2 1.3198151310382826, R_phi1.6397846609817102,
  R_J/R_full1.0249995170000015** (nondegenerate vertex).
- Component values: H n3 R2 .0812512111,Rphi .15249066,RJ/Rfull .0812512111,
  support49; p1 R2 .26396302620765655,Rphi .32795693219634203,
  RJ .2049999034,support5; p2 R2 .31146874606826436,
  Rphi .43168535094581173,RJ .23469653145681188,Rfull .26091468,support21.
  **Corrects E w3 Phase42 p1^5 R2 1.0249995 (that was R_J/R_full); true R2
  1.31981513,Rphi1.63978466.**
- Known P5 line L1230 support2401 R2 1.488450032658642,
  R_phi1.6323564451156616,RJ/Rfull1.48845003265848; residual2.6e−18.

## 3. Invalid artifact falsified — W1 product_vertex/npy

W1 `candidates.product_vertex` basis-solve attempt: x_min −15.29375,
x_max13.28973,extra abs max15.29,face_residual .013736594; own recompute
on saved `vertex_product.npy` shape16807,sum1,min0(neg clipped),nnz934:
**max|Ap−b|=.013736594 (INFEASIBLE), m=.0440492283684 vs θ^-5
.0024879170669**. Apparent R2 .073664/Rphi .160790 (w1) or own recompute
on invalid vector R2 .114340309138/Rphi .201465731525 are **NOT valid P5
vertices/counterexamples; discard.** True product candidate separately
feasible maxrowres4.2e−15 gives R2 .392719957/Rphi .584176014. Never cite
npy low values as a drop.

## 4. P5 random-objective LP — no feasible vertex

- **Pod S w2 highspy:** 4 attempts default_dual/ipm/simplex/ipm all
  `model_status HighsModelStatus.kModelEmpty`,success:false,times0.08–0.22s,
  nit−1,vertices[] — **empty-model/API setup artifact, NOT P5
  infeasibility** (known line feasible). No objective/status/support/duals/
  reduced-cost/vertex R2/Rphi to audit.
- **E w4 P5_retry:** lp_runs[] empty; only known_line re-evaluated with
  correct D1=uAmat: R2 1.4884500326581767,Rphi1.6323564451154235,
  RJ1.4884500326586416,support2401,resid2.6e−18.
- E w1/E w2 scripts present no output at snapshot; E w5 PASS baseline-only
  says no member claims audited yet; Pod S w5 early false/incomplete
  predates outputs. **No feasible P5 LP vertex exists to verify; P5
  random-vertex sampling remains OPEN; no P5 LP vertex R2/Rphi.**

## 5. Pod S w4 P5 local hitting-line/coset scans (not full LP vertices)

1360 hitting-line crystals support2401,D27/33. **best R2 1.2869225780238218**
at line[0,1,3,2,2] (Rphi1.5010336797998387,RJ1.2352237324067916,
Rfull1.406787399908458,D33); **best Rphi 1.4861629312790992** at
line[1,3,2,2,2] (R2 1.3060019041612534,RJ1.2445299357365183,
Rfull1.4516413011825533,D33); baseline L1230 R2/Rphi1.488450032659/
1.632356445116. Coset mixtures142 each for h3_line/bestR2_line/
bestRphi_line all best at baseline vertex (no lower). Line-pair mixtures15
t0.1: best R2 1.5338284768359765/Rphi1.7746186260741699/RJ1.4852070662699324/
Rfull1.572823620916729,support4459 (worse). All positive/far above product
min .39272/.58418 and n9/n3 minima; no drop/no R2,Rphi≤0.

## 6. Verdict / carried

Structural product vertices verified; min H×p2 R2 .392719957157/Rphi
.584176013899; no structural vertex below product min or n9/n3 minima.
Invalid w1 product_vertex/npy artifact discarded. No P5 random-objective
LP vertex; no P5 LP drop/counterexample/proof. LP sampling heuristic/not
uniform; R2/Rphi nonlinear not guaranteed vertex-minimized; P5 random
vertex sampling open; no all-n proof; no Θ bound; corridor unchanged.

Carried: no R2≤0/Rφ≤0 counterexample; n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12
best R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0;
n18 exact P18 K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L
1.7642078122227147; E w2 n18 minR2+.012581517534207 n9best²,minRφ
+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split n18 Rφ
min+.909595504277,R2.364658131. n21 exact P21 own-verified three baselines
K823543/all823542 hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453,m=θ^-21,
H−L2.058242447593166; overall n21 minR2+.0502016232179465 own
(n12bestR2⊕n9bestR2,D4719),minRφ+1.0118562452519209 own(n9rphi2_line,D5043).
Phase42 P4 vertices corrected: saved gaussian/sparse R2 .948095/.904328,
Rphi1.160974/1.118162, D9533? no D P4; E w4 raw .215/.412 falsified by
missing u in D1 corrected to .9887/1.1858 etc; no P5 vertex; no drop.
Phase41 P6 formulation verified A=W^⊗6 shape15625×117649,nnz11,390,625,rank
15625,m=θ^-6; no P6 LP vertex; known n6 values corrected. Phase40 general
G seed rank7/all823542 hit/D9533/R2 1.082317860029/Rφ1.594580738673;
local improvements vs seed only E w2 colperm_0 R2 .917220074911179/Rφ
1.5648695686282537,E w1 reverse-perm Rφ1.3993805454649122/R2.9805108967167833;
new alt cover D8609 R2 1.0352919622439/Rφ1.5555065450925; all far above
minima. Phase39 covering expected uncovered703.0674689,m*40.4829. Phase38
M≥3 mixtures valid P9 face,m=θ^-9 constant,H−L concave≥.882103906111;
independent evaluators~1e−12; E w1 exact triple endpoints etc; no drop
below n9/no negatives. E w5 PASS independent exact triple K3
[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] uniform3
1.333360593110/1.636345882000;15-grid mins endpoints only. E w2 triple
cosets7057 only7 weights minR2 1.105033601774,minRφ1.464866039325;
optimizer incomplete. E w4 zero M≥3 evals; E w3 hull pairs66 rank5=8/
rank6=58,triples220 rS{7:9,8:91,9:120},cosets min7057/max351919,quads495
rS{8:4,9:491},cosets65197–468595; Carathéodory no vertex-min for
non-quasiconcave,no convexity/quasiconcavity theorem. Phase37 mixtures valid
P9 face,m=θ^-9 constant,H−L concave≥.882103906111; E w1 3 pairs/E w2 2
pairs/E w5 coset grid above endpoints/E w4 endpoints only; Pod S w4
other-P9 single-coset3078/random2652 lower counts0. Phase35 Grassmannian no
improvement;support baseline185 nodes4 shapes triple9/singleton156/
adjacent_pair12/gap2_pair8,C constant20 groups range≤2.22e−16;type barG≈
actual gap tautological,size residual2.6124e−6;all6 products same4 shapes,
R2 positive;Pod S w5 pass:true caveat numeric only. Phase33 late rigorous
G3 interval cert n9 baseline R2≥.006262318627345616>0 local only;barG worst
G2 fails,G3 not distribution-free positive,G4/G5 numeric. Phase32 C_i≥1/3
sequential true,C_full distinct .191527553<1/3,Y_full>ln3,Lln3 fails,Gcond
positive,G_stratified invalid,G_det_mass numeric. Phase31 coset-simplex343
vertices baseline,pairwise342 no R2/Rφ≤0,full343 not completed,Lln7 failed,
w1Yidist erroneous. Phase26 superadditivity FALSE;arbitrary nonface n2
RJ/R2 negative;PodS lead/w1 violations unreproduced;crystals not in Pn;
iteration no all-n gap. Phase25 P2 higher-degree no cert(d5 LP no output;
module2 SOS timeout no status/Gram/dual;d3/d4/level1 numeric infeasible
only;d5/d6 ranks unknown). Corrected P2 vertex.159996678354<p2.161684456312<
p1².384305579362<uniform.959181065323;B1 min.170320517586/.171582642/
.172510703(w1 own),no B1≤0,p2 min B2/RJ.226114669/.234696531;Phase23 t65
Q.159996678<p2.161684456,Rfull.226431399<p2.260914676 while RJ.282407662,
B2.257748344>p2. Phase21 Handelman numeric only;K2 bounds R2 only;corrected
mixture Cfull.199885639488,Rfull.403201620267/per n.067200270>cH;prior
.11489899/.01914983 retracted.V=1 fails p1;harmonic equivalence only;roots≤1
at cH;support bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;
α(QH²)=21;Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower.0908519569864053 valid;CE/Fourier refuted;no
new Θ bound.

## Receipts

`outputs/selftest_phase43.json`, `outputs/phase43_claim_audit.json`,
`outputs/p5_vertices_phase43_audit.json`,
`outputs/p5_product_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
