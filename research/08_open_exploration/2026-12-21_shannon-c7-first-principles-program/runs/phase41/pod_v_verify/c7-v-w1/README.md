# c7-v-w1 — Phase-41 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 41 (goal round 40), shared
task-193, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase41/pod_v_verify/c7-v-w1/`; phase0–40 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase40_baseline.md`, `submission_phase40_baseline.md`; phase40 hash
baseline `outputs/phase40_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop below n6 R2
.021955432225 / R_phi .296847404341 or n9 .006290758767 / .429682791149.**
Corridor `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108
NEVER upper** (authority108–112,Lean114). **No P6 LP vertex was sampled or
evaluated in delivered outputs at snapshot**; only P6 formulation/known
crystal feasibility/vertex proof and n6 local coset/random scans. No vertex
counterexample/proof; construction/solver attempts failed/heavy; no all-n
proof.

Own `scripts/audit_p6_lp_phase41.py` → `outputs/p6_lp_phase41_audit.json`.

## 1. P6 exact formulation verified

- W7=I+u1 Adj(C7), 7×7 circulant; eigen zeros k=3,4, rank5; row sum
  1+2u1=2.1099162641747427. Reduced R rank5/Wsel first5 rows rank5;
  W=S R,S1=1.
- **A=W^⊗6=R^⊗6 shape 15625×117649; nnz=15625·3^6=11,390,625; b=θ^-6 1;
  m=θ^-6=.0007498995261957689; b_norm=.09373744077447074; rank A=15625
  full row rank** (tensor rank5^6; B5/W0 rank5).
- P6={p∈R^{117649}: A p=b, p≥0}; sum p=1 implied by 1^TW=(7/θ)^6 1^T;
  affine dim117649−15625=102024. **Any P6 p is valid full-n6 u1 face
  density; NOT necessarily a uniform K⊥ crystal.**
- Uniform p=1/117649 feasible residual6.29e−18,sum1; known n6 crystals
  support2401 feasible residual7.59e−19,sum1 (Pod S w1 build0.43s; E w5
  independent PASS A rank/feasibility).
- **Known uniform H crystals are vertices of full P6:** Pod S w3 checked7
  orbit reps K+P6=F7^6 (cosets2401/2401 hit,hitting_bad0); support
  2401<<15625; W restricted to H injective via Fourier zero-coset argument
  q supported H∧Wq=0⇒q=0. Generic vertex support≤15625 (nondegenerate
  15625); random Gaussian objective selects generic high-support vertex not
  crystal; sampling not uniform/global proof; R2/Rφ nonlinear not guaranteed
  vertex-minimized.

## 2. LP vertex status — NONE sampled/delivered

- **E w4:** full HiGHS random-objective vertex sampling NOT run;
  Wtensor nnz85,766,121 (~0.686GB CSR),117649 vars; no time/memory before
  deadline; no vertices/no R2/Rφ.
- **Pod S w2:** reduced A built (15625×117649,11.39M nnz,rank5 tensor,0.46s);
  HiGHS LP attempt `status:1, success:false, message "Time limit reached.
  (HiGHS Status 13: model_status is Time limit reached; primal_status is
  Infeasible)"`, nit2284, seconds27.77 — **no feasible vertex/no values**;
  no drop/counterexample claim.
- **Pod S w1:** face setup + crystal evaluations only (build0.43s); LP
  script `02_lp_vertices.py` exists but no output snapshot. **E w1**
  `p6_lp.py` and **E w2** probe scripts present/processes running, no output
  snapshot. **E w5 PASS baseline-only** reports w1/w2 empty/no LP vertices.
  **Pod S w5 early pass:false/incomplete** says no matrix A/LP vertex outputs
  yet; our audit covers later setup.
- **No vertex objective/support/q/A-residual/nonneg/optimality data exists
  to audit; no vertex R2/Rφ/RJ/Rfull values beyond known crystals.**

## 3. Verified known n6 crystals (all positive; distinct orbits)

| label | K rows | D | R2 | R_phi | R_J | R_full |
|---|---|---|---|---|---|---|
| K* orbit5 | [[0,2,3,1,1,0],[1,5,3,2,0,2]] | 11 | **.030747107974952614** | **.32819457847277556** | −.020398119959793792 | .048171111078503026 |
| n6 R2-min orbit5 | [[0,1,0,1,2,3],[1,2,2,0,5,3]] | 11 | **.02195543222541385** | **.3274220501950149** | −.011568915343396657 | .048171111078503026 |
| Rφ-min scan (Pod S w4 K) | [[0,2,0,6,4,0],[2,2,6,0,2,4]] | 11 | **.17195478994956304** | **.2968474043413578** | .14589101945006422 | .04817111107854677 |
| lead K | [[1,1,2,4,6,4],[5,3,2,1,5,6]] | 13 | **.19025347302610252** | **.32882005055922336** | .10564876689942637 | −.06534700081815759 |

support2401,sum1,maxrowres6.66e−16; Ea/target/Cfull: orbit5 K*,R2min
Ea1.7703915576059157,target1.0425173858302983,Cfull.335985089359858;
leadK Ea2.012287188989414,target1.1849606776491517,Cfull.3264058684183269.
Pod S w5 independently verifies K* R2/Rφ/RJ. E w3 known values match K*
and Rφ .328194578473; R2-min orbit Rφ .327422050195.

**Baseline discrepancies flagged:**
- Lead baseline `.030747108/.296847404` pairs K* R2 with n6 Rφ-min
  `.296847404` at another crystal/orbit/order — **not one crystal**; K*
  actual Rφ .328194578473.
- Pod S w3 `known_values` says Rφ .312163109 at R2-min point; actual
  computed orbit5 R2min Rφ **.327422050195** (w1+w4/E w3) — .312163109 NOT
  reproduced/erroneous.
- Pod S w3 says R2 .047651994 at Rφ-min point; actual Pod S w4 `Rphimin_scan`
  crystal gives R2 **.171954789950**; Pod S w1 `Rphi_min_orbit1` label K
  [[0,0,0,1,2,3],[1,2,3,0,0,1]] gives R2 .263106220384/Rφ .464593747368,
  NOT .296847 — not the actual min. Use verified table above.
- Global n6 minima remain separate: R2 min .021955432225 at orbit5_R2min
  with Rφ .327422050195; Rφ min .296847404341 at Rphimin_scan with R2
  .171954789950; no single known n6 crystal has both.

## 4. Pod S w4 local n6 scans (not LP vertices)

Same-K coset/random-q local scans only: single coset tested336 each for K*,
orbit5_R2min, Rphimin_scan; random_q tested56 for orbit5_R2min,Rphimin_scan.
**Every best_R2/best_Rφ is baseline (meta delta0); no lower value/no
negative; n6 minima unchanged.** No P6 LP vertices; no drop below n6/n9
minima; no vertex-based proof/counterexample.

## 5. Verdict / carried

No P6 LP vertex delivered; no vertex R2/Rφ/RJ/Rfull to verify; no drop below
n6 R2 .021955432225/Rφ .296847404341 or n9 .006290758767/.429682791149; no
R2/Rφ≤0; no counterexample/proof. Known crystal values all positive;
R_J/R_full signs vary; lead/n6 R2min etc. Random objective vertex sampling
heuristic not uniform/no global min proof. No all-n proof; no Θ bound;
corridor unchanged.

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
Phase40 general G seed verified rank7/all823542 hit/D9533/R2 1.082317860029/
Rφ1.594580738673/RJ.786685063193/Rfull−.927891573025; local improvements vs
seed only: E w2 colperm_0 R2 .917220074911179/Rφ1.5648695686282537, E w1
reverse-perm Rφ1.3993805454649122/R2.9805108967167833; Pod S w4 new alt
cover D8609 R2 1.0352919622439/Rφ1.5555065450925; all far above n21 direct
minima R2 .050201623218/Rφ1.011856245252 and n9 minima; no R2/Rφ≤0; no drop
toward/below n9. Phase39 covering expected uncovered703.0674689,m*40.4829.
Phase38 M≥3 mixtures valid P9 face,m=θ^-9 constant,H−L concave≥.882103906111;
independent evaluators~1e−12; E w1 exact triple endpoints
.0062907587671055/.5164315747890067,.261451487651482/.429682791149131,
.13676212017765743/.46407611506135793; pair mids pair01 .939978155607974/
1.256519525907691,pair02 .8924122647926249/1.2288211743040578,pair12
1.006450260102079/1.2738565267707531; uniform3 R2 1.380745966/Rφ1.6946899;
no drop below n9/no negatives. E w5 PASS independent exact triple K3
[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] endpoints
.006290758767/.516431574789,.261451487651/.429682791149,.383500767848/
.660584614714; pair slices match; uniform3 1.333360593110/1.636345882000;
15-grid mins endpoints only. E w2 triple n9best+n9Rphimin+greedy100
cosets7057 only7 weights minR2 1.105033601774,minRφ1.464866039325; pair
check .9399781556079723/1.256519525907689; optimizer incomplete. E w4 zero
M≥3 evals; E w3 hull pairs66 rank5=8/rank6=58,triples220 rS{7:9,8:91,9:120},
cosets min7057/max351919,quads495 rS{8:4,9:491},cosets65197–468595;
Carathéodory no vertex-min for non-quasiconcave,no convexity/quasiconcavity
theorem. Pod S w1 validates C0/C1 midpoint .9399781556079734/
1.2565195259076891,C0/C4 .6554035656037518/1.0667116505219953; familyC
same-K huge; w2 FamilyB49 singles bestR2 baseline.006290758767,minRφ
.477095115(worse global); w4 tested21 best mixture R2.308651380494/
Rφ.555618999402 worse baseline,no_lower true,no negative. Pod S w5 early
false/incomplete. Phase37 mixtures valid P9 face,m=θ^-9 constant,H−L concave
≥.882103906111; E w1 3 pairs/E w2 2 pairs/E w5 coset grid above endpoints/
E w4 endpoints only; Pod S w4 other-P9 single-coset3078/random2652 lower
counts0. Phase35 Grassmannian no improvement;support baseline185 nodes4
shapes triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups
range≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;
all6 products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric
only. Phase33 late rigorous G3 interval cert n9 baseline R2≥
.006262318627345616>0 local only;barG worst G2 fails,G3 not distribution-free
positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential true,C_full distinct
.191527553<1/3,Y_full>ln3,Lln3 fails,Gcond positive,G_stratified invalid,
G_det_mass numeric. Phase31 coset-simplex343 vertices baseline,pairwise342
no R2/Rφ≤0,full343 not completed,Lln7 failed,w1Yidist erroneous. Phase26
superadditivity FALSE;arbitrary nonface n2 RJ/R2 negative;PodS lead/w1
violations unreproduced;crystals not in Pn;iteration no all-n gap. Phase25
P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no status/Gram/
dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown). Corrected
P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform.959181065323;
B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2 min B2/RJ
.226114669/.234696531;Phase23 t65 Q.159996678<p2.161684456,Rfull.226431399
<p2.260914676 while RJ.282407662,B2.257748344>p2.Phase21 Handelman numeric
only;K2 bounds R2 only;corrected mixture Cfull.199885639488,Rfull.403201620267/
per n.067200270>cH;prior .11489899/.01914983 retracted.V=1 fails p1;harmonic
equivalence only;roots≤1 at cH;support bound refuted at H×H n6;m4 QH² best
225/no≥226/225≤α≤299;α(QH²)=21;Phase13 closures;α(C7⁴)=108 never upper;
Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid;
CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase41.json`, `outputs/phase41_claim_audit.json`,
`outputs/p6_lp_phase41_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
