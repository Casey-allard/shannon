# c7-v-w1 — Phase-38 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 38 (goal round 37), shared
task-184, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase38/pod_v_verify/c7-v-w1/`; phase0–37 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase37_baseline.md`, `submission_phase37_baseline.md`; phase37 hash
baseline `outputs/phase37_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no multi-weight mixture value below n9
R2 .006290758767 or global n9 R_phi .429682791149 found in completed
evaluations; no genuine improvement below n9 (roundoff/normalization bugs
absent).** Corridor `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`;
**α(C7⁴)=108 NEVER upper** (authority108–112,Lean114). M≥3 optimization is
partial/non-exhaustive; no all-n proof.

Own `scripts/audit_multiw_mix_phase38.py` → `outputs/multiw_mix_phase38_audit.json`.

## 1. Validity / normalization / exactness

Every M≥3 convex `p=Σλ_jp_j` of distinct n9 hitting crystals is a **valid P9
face mixture/pseudocrystal density, NOT generally a single uniform-K⊥
crystal**. R2/Rphi/RJ/Rfull are general P9 face functionals; an interior drop
would be a genuine face-value drop (not automatically a crystal-geometry
counterexample); none found. `Wp_j=θ^-9 1` ⇒ **m=θ^-9 constant,
p_i^TWp_j=θ^-9, Z0=Nθ^-9=2.41597735261586, N117649**; target=Ea ln1/u with
Ea=p^T(W∘A)p/m quadratic in weights; row law
`K_x(x+d)=Σ_kλ_k W_d1_{x+d∈H_k}/Z0`; `p_x=Σ_kλ_k1_{x∈H_k}/N`.
Normalization consistent: independent evaluators E w1/E w2/E w5/Pod S w1
agree on endpoints/pair slices to ~1e−12; no impossible values; E w1 early
bug output superseded in Phase37; no new normalization bug. `pow`/int/float
roundoff alone: E w1–w4 best differences only endpoints/ties; no
improvement.

## 2. Multi-weight optimization results/minima

**E w1 exact triple** (`mixture_multi.json`): crystals n9best,n9Rphimin,
n9localRphi; build1.82s, full uniform interior39.17s; exact endpoints e0
R2 .0062907587671055/Rphi .5164315747890067; e1 .261451487651482/
.429682791149131; e2 .13676212017765743/.46407611506135793. Pair midpoints
pair01 .939978155607974/1.256519525907691; pair02 .8924122647926249/
1.2288211743040578; pair12 1.006450260102079/1.2738565267707531; pair01
quarter .650018827861/1.035452667144. **Uniform3 R2 1.380745966/Rphi
1.6946899/RJ1.242185309/Rfull1.174483701/Ea3.566245287.** All interiors far
above endpoints; **best R2 endpoint e0, best Rphi endpoint e1; no drop/
negative**. `dirichlet:[]`, SLSQP loop stopped; only uniform/pair slices.

**E w5 PASS independent exact triple:** K1 n9best,K2 n9Rphimin,K3 rows
`[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` (new
hitting crystal inside span(K1+K2),342/342 hit). K sum rank5,Ldim4,Lsize2401,
qsize49,union139 cosets; tot_weight~1,Zerr2.66e−15. Endpoints K1
.0062907587671050536/.5164315747890094; K2 .261451487651482/
.4296827911491297; K3 .3835007678479461/.6605846147140892. Pair slices
K1-K2 t.25/.5/.75 reproduce Phase37 .650018827861406/1.035452667143546,
.9399781556079725/1.2565195259076913,.850674145693102/1.1078989416486404.
**Uniform3 R2 1.3333605931097576/Rphi1.6363458820000858/RJ1.1813069034551669/
Ea3.442557877081668/target2.027193601983707.** 15-point grid weights
multiples .25: minima R2 endpoint K1 .0062907587671050536; minima Rphi
endpoint K2 .42968279114912966; interiors far above (e.g .5,.25,.25 R2
1.224188159347941/Rphi1.554931366333699); no R2/Rphi≤0/no drop. Continuous
optimization not done; one triple.

**E w2 exact M3 subset** (`01_m3_mix_search.json`): subset n9best+n9Rphimin+
n9scan_greedy_100, cosets7057; **only 7 weight evaluations** completed
(small exact set). any_R2_le_0 false,any_Rphi_le_0 false,below_n9_R2 false,
below_n9_Rphi false; **min_R2 1.1050336017738602, min_Rphi
1.464866039324861** (all far above endpoints). Pair check weights[.5,.5]
R2 .9399781556079723/Rphi1.256519525907689 matches Phase37. Full Dirichlet/
SLSQP/projected optimization NOT completed.

**E w4 partial:** inventory all12 crystals endpoints only; **zero M≥3
weight evaluations**; no minima/drop claims. **E w3 hull geometry/theory:**
12 crystals; pairs66 rank5=8/rank6=58; triples220 rS hist `{7:9,8:91,9:120}`,
dimL 2/1/0,Lsize49/7/1; quotient union coset classes via inclusion-exclusion
hist `{7057:4,7099:3,7141:1,7183:1,49981:61,50275:30,351919:120}`; min7057
at n9best+n9Rphimin+n9scan_greedy_100; max351919 generic. Quadruples495
rS{8:4,9:491},coset classes65197–468595; min/max listed. **Carathéodory
does not force vertex minimum for non-quasiconcave objective; no general
convexity/concavity/quasiconcavity theorem for R2/Rphi on M≥3 hull; pair
interiors-above-endpoints does not prove M≥3; no theoretical obstruction to
an interior M≥3 drop; no proof.**

**Pod S:** w1 independent evaluator validates C0/C1 midpoint
.9399781556079734/1.2565195259076891 (matches Phase37) and C0/C4 midpoint
.6554035656037518/1.0667116505219953; lower-support Hdim5,size16807,reps13.
w1 familyC same-K cosets huge (equal R2 2.702581576819203/Rphi
3.024486426097955); no drop/negative. w2 familyB all49 hitting singles:
**best R2 s[1,6] .006290758767103055 baseline; best Rphi s[1,2]
.4770951150395357 (worse than global n9 .429682791149)**; no R2/Rphi≤0; no
single improves minima. familyB_mix.log random20 best R2 .790997840842989/
Rphi1.0958023555300023; equal5 R2 1.6713820720989854/Rphi2.0252968157663704;
**log only, no final JSON at snapshot; no drop.** w4 random_many tested21
mixtures (16 common_mix triples+5 K0 coset random multiweights): pure49
minR2 baseline .006290758767103943,minRphi .47709511503914; **best mixture
R2 .30865138049377205/Rphi .5556189994020639/RJ .2452454071814647/Rfull
−.04629888884831468 at m3 crystals[[1,6],[4,2],[4,0]],weights
[.00021825109423357,.9993083096439036,.00047343926186285],support133;
`no_lower_R2:true,no_lower_Rphi:true`; both worse than baseline; no
mixture drop/R2≤0/Rphi≤0.** (baseline_Rphi here is C0 .516431575, not global
.42968279; best mixture .555619 is worse than both.) K0 coset random R2 up
to2.0/Rphi2.42; no drop. Pod S w5 verify is early/incomplete (mtime before
w1/w4 outputs; only baselines C0..C4); no multiweight claims; our audit
covers later outputs. E root PHASE38_RESULTS says w1/w2 absent but outputs
were delivered later and audited here.

## 3. Verdict / carried

No R2/Rphi≤0 and no value below n9 R2 .006290758767 or global n9 Rphi
.429682791149 in completed M≥3 evaluations. Best completed interiors: E w5
uniform3 1.33336/1.63635; E w1 uniform3 1.38075/1.69469; E w2 subset min
1.10503/1.46487; Pod S w4 best mixture .30865/.55562 — all far above
endpoints minima. No genuine improvement below n9; no roundoff/optimizer-bug
improvement; no normalization bug. **Full M≥3 Dirichlet/SLSQP/projected/
hillclimb/global optimization NOT completed (E w1 only uniform+pairs/
Dirichlet loop stopped; E w2 only7 evals; E w4 zero; Pod S w4 21 tested;
Pod S w2 log partial).** No quasiconcavity/vertex-min proof; no all-n proof;
no Θ bound; corridor unchanged. Own from-scratch M≥3 DP not performed;
relied on E w5 independent exact PTC plus E w1/E w2 cross-values and Pod S
w1 validation; own algebra validity/normalization audited.

Carried: no R2≤0/Rφ≤0 counterexample; n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12
best R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0;
n18 exact P18 K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L
1.7642078122227147; E w2 n18 minR2+.012581517534207 n9best²,minRφ
+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split n18 Rφ
min+.909595504277,R2.364658131 positive. n21 exact P21 own-verified K823543/
all823542 hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453,m=θ^-21,H−L
2.058242447593166; overall n21 minR2+.050201623217962 (n12bestR2⊕n9bestR2;
own+.0502016232179465),minRφ+1.01185624525192 (E w2 n9rphi2_line; own
+1.0118562452519209); E w2 17 planes R2neg0/Rφneg0/RJneg2 min−.06161881/
Rfullneg12 min−.98710474503; E w4 direct no negative; Pod S w1/w2/w4 n21
shears no negative/no below-n9. Phase37 mixtures valid P9 face points,m=θ^-9
constant,p_i^TWp_j=θ^-9,H−L concave≥.882103906111; E w1 exact 3 pairs/3
crystals all interiors above endpoints; E w2 2 pairs; E w5 coset grid
interiors far above; E w4 endpoints only; Pod S w4 other-P9 single-coset
3078/random2652 lower counts0,no improvement; no mixture drop below n9.
Phase35 Grassmannian no improvement; support baseline185 nodes4 shapes
triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups range
≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;all6
products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric only.
Phase33 late rigorous G3 interval cert n9 baseline R2≥.006262318627345616>0
local only;barG worst G2 fails,G3 not distribution-free positive,G4/G5
numeric. Phase32 C_i≥1/3 sequential true,C_full distinct .191527553<1/3,
Y_full>ln3,Lln3 fails,Gcond positive,G_stratified invalid,G_det_mass numeric.
Phase31 coset-simplex343 vertices baseline,pairwise342 no R2/Rφ≤0,full343
not completed,Lln7 failed,w1Yidist erroneous. Phase26 superadditivity FALSE;
arbitrary nonface n2 RJ/R2 negative;PodS lead/w1 violations unreproduced;
crystals not in Pn;iteration no all-n gap. Phase25 P2 higher-degree no cert
(d5 LP no output;module2 SOS timeout no status/Gram/dual;d3/d4/level1
numeric infeasible only;d5/d6 ranks unknown). Corrected P2 vertex
.159996678354<p2.161684456312<p1².384305579362<uniform.959181065323;B1 min
.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2 min B2/RJ.226114669/
.234696531;Phase23 t65 Q.159996678<p2.161684456,Rfull.226431399<p2.260914676
while RJ.282407662,B2.257748344>p2. Phase21 Handelman numeric only;K2 bounds
R2 only;corrected mixture Cfull.199885639488,Rfull.403201620267/per n
.067200270>cH;prior .11489899/.01914983 retracted.V=1 fails p1;harmonic
equivalence only;roots≤1 at cH;support bound refuted at H×H n6;m4 QH² best
225/no≥226/225≤α≤299;α(QH²)=21;Phase13 closures;α(C7⁴)=108 never upper;
Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid;
CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase38.json`, `outputs/phase38_claim_audit.json`,
`outputs/multiw_mix_phase38_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
