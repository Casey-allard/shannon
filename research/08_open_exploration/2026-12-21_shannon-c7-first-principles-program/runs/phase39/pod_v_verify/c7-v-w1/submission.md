# c7-v-w1 — Phase-39 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 39. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-187. **Write scope:** only
`runs/phase39/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase38_baseline.md, submission_phase38_baseline.md.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/Rφ≤0 counterexample; no general-n21 drop below n9 R2
.006290758767 or global n9 Rφ .429682791149.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never
upper** (authority108–112,Lean114). **No general non-block n21 7D hitting K
constructed/evaluated in delivered outputs at snapshot; only Phase36
direct-sum/triangular baselines remain. Construction failure is not negative
evidence/no proof; no all-n proof.** Own `scripts/audit_n21_general_phase39.py`
→ `outputs/n21_general_phase39_audit.json`.

## 1. General K and exact P21

21 columns l_i∈(F7^7)*; every nonzero k∈F7^7 (823542 vectors) has some
l_i(k)=k·col_i∈{3,4}; equivalently42 hyperplanes {l_i=±3} cover K\{0}, or
K∩{0,±1,±2}^21={0}. Then K⊥ size **7^14=678,223,072,849**, uniform K⊥
exact P21 W^⊗21p=θ^-21 1, H−L=14ln7−21lnθ=2.058242447593166. General =
non-block/non-triangular columns (random/greedy covers/general shears/row
replacements).

## 2. Construction results — no general candidate

**E w4:** greedy/random repair **did not converge**; random21 columns +
stochastic single-column repair; first attempt None after20 sweeps;
stochastic run killed deadline; **general_covers:[] (0)**; no general K
evaluated/no R2/Rφ values; earlier crash `AttributeError: NoneType.T` line83;
negative_claims[]; baselines recorded only.
**Pod S w4 greedy:** systematic I7+14 cols,2 trials; bad_set_size78124;
history step1 uncovered53124 (newly25000),...; **local_best_residual222
uncovered (not hitting; not a candidate)**; local_columns14,wall9.85s;
new_hitting_from_random_greedy false; summary greedy_best_residual_bad222;
known baselines only.
**E w1/w2:** no README/submission/output delivered snapshot; E w2
test-greedy scripts only; E root confirms w2 empty/w1 no new general K.
**Pod S w1/w2:** w1 exploration script only; w2 shears_local run.log baseline
validation only (n12best D121 R2.043910864451/Rφ.654844100371; direct n21
D4719 R2.050201623218/Rφ1.171275675/RJ−.015467806/Rfull.099518007); no
general candidate. **E w5 PASS baseline-only:** arbitrary-hitting/MITM
D-trie evaluator verified n9best (342 hit,D39,R2.006290758767,Rφ
.516431574789,RJ−.020822570100,m=θ^-9); no general n21 K to audit. **Pod S
w5 early pass:false/incomplete:** baselines only, no candidates.

## 3. Covering theory/arithmetic

PG(6,7)137257 points/823542 nonzero;42 hyperplanes each7^6=117649;
incidences **4,941,258**,avg multiplicity **6.0000072856**. Per fixed k
random column covers prob2/7; 21 iid uncovered `(5/7)^21=.0008537117341`,
cover probability **.999146288** NOT .9997; expected uncovered
**823542*(5/7)^21=703.0674689** NOT≈233 (lead typo corrected); independent
heuristic no-uncovered `e^-703.07≈10^-305.34`; E[U]<1 needs
`m*=ln823542/ln(7/5)=40.4828938` columns (~2×21); correlations may help
(n9 observed~2e−4 vs independent e^-16.5~7e−8) but random21 far from cover.
Systematic I7 leaves D7\{0} **78124** (fraction.0948634071);
`[I7|2I7,3I7]` direct-sum covers it (uncovered0). Moves: GL rows trivial;
RREF edits/pivot swaps may break hitting (test all823542); column
permutations preserve hitting not R2/Rφ/RJ/Rfull (order-dependent);
triangular block shears preserve hitting; general shears/generator
replacements need test. General K expected D≈3^21/7^7≈12700 vs39 n9best.
No obstruction theorem/proof.

## 4. Known Phase36 n21 baselines (own verified, unchanged)

Own evaluator verified3 planes: **K dim7 size823543,all823542 nonzero
hit{3,4},K∩D21={0},K⊥7^14=678,223,072,849,D3993–9453,Z/7^14=θ^-21,H−L
2.058242447593166.** Overall n21 minR2 **+.05020162321794652 own** at Pod S
C n12bestR2⊕n9bestR2 D4719 (reported .050201623217962066;Rφ
1.1712756751789741,RJ−.015467806187513755,Rfull+.09951800702588764),
equiv n15bestR2⊕n6bestR2 .0502016232179603; n21 minRφ **+1.0118562452519209
own** at E w2 n9rphi2_line D5043 (R2.6041541863916153,RJ+.4865103573638381,
Rfull−.01303767395246247). E w2 17 planes R2neg0/Rφneg0/RJneg2 min
−.061618810019254/Rfullneg12 min−.9871047450347703. R2/Rφ positive;
R_J/Rfull negative in some baselines already refuted. No drop below n9
.006290758767/.429682791149; no R2/Rφ≤0; no new general values.

## 5. Carried

No R2≤0/Rφ≤0 counterexample; no general n21 candidate to recompute; no
drop/negative/counterexample/proof. General construction failure not
negative evidence; greedy residual222 not a hitting plane; E w4 crash no
values; no bug-based improvement. No all-n proof/no Θ bound; corridor
unchanged. n9 global R2+.006290758767,Rφ+.429682791149; n15 best
R2+.028246190992524234,Rφ+.726389806580; n15 E w2 R2neg0 min+.037037866742,
Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12 best R2+.043910864451,
Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0; n18 exact P18
K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L1.7642078122227147;
E w2 n18 minR2+.012581517534207 n9best²,minRφ+.984583735418306 n6K*³,
RJneg4,Rfullneg37; synthesis Pod S split n18 Rφ min+.909595504277,
R2.364658131. Phase38 M≥3 mixtures valid P9 face,m=θ^-9 constant,
p_i^TWp_j=θ^-9,H−L concave≥.882103906111; independent evaluators~1e−12;
no R2/Rφ≤0/no mixture below n9 minima. E w1 exact triple n9best,n9Rphimin,
n9localRphi endpoints .0062907587671055/.5164315747890067,.261451487651482/
.429682791149131,.13676212017765743/.46407611506135793; pair mids pair01
.939978155607974/1.256519525907691,pair02.8924122647926249/1.2288211743040578,
pair12 1.006450260102079/1.2738565267707531; uniform3 R2 1.380745966/Rφ
1.6946899; best endpoints only,Dirichlet/SLSQP stopped. E w5 PASS
independent exact triple K3 [[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],
[0,0,0,0,0,0,1,2,3]]; rank5,Ldim4,L2401,q49,union139 cosets; endpoints
.006290758767/.516431574789,.261451487651/.429682791149,.383500767848/
.660584614714; pair slices match Phase37; uniform3 1.333360593110/1.636345882000;
15-grid mins endpoints only; no drop. E w2 triple n9best+n9Rphimin+greedy100
cosets7057 only7 weights: minR2 1.105033601774,minRφ1.464866039325,no
negatives/below; pair check .9399781556079723/1.256519525907689; optimizer
incomplete. E w4 zero M≥3 evals; E w3 hull pairs66 rank5=8/rank6=58,
triples220 rS{7:9,8:91,9:120},cosets min7057/max351919,quads495 rS
{8:4,9:491},cosets65197–468595;Carathéodory no vertex-min for
non-quasiconcave,no convexity/quasiconcavity theorem. Pod S w1 validates
C0/C1 midpoint .9399781556079734/1.2565195259076891,C0/C4 .6554035656037518/
1.0667116505219953; familyC same-K huge e.g equal2.702581577/3.024486426;
w2 FamilyB49 singles bestR2 baseline.006290758767,minRφ.477095115(worse
global); w4 tested21 best mixture R2.308651380494/Rφ.555618999402 worse
baseline,no_lower true,no negative. Pod S w5 early false/incomplete.
Phase37 mixtures valid P9 face,m=θ^-9 constant,H−L concave≥.882103906111;
E w1 3 pairs/E w2 2 pairs/E w5 coset grid above endpoints/E w4 endpoints
only; Pod S w4 other-P9 single-coset3078/random2652 lower counts0.
Phase35 Grassmannian no improvement;support baseline185 nodes4 shapes
triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups range
≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;all6
products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric only.
Phase33 late rigorous G3 interval cert n9 baseline R2≥.006262318627345616>0
local only;barG worst G2 fails,G3 not distribution-free positive,G4/G5
numeric. Phase32 C_i≥1/3 sequential true,C_full distinct .191527553<1/3,
Y_full>ln3,Lln3 fails,Gcond positive,G_stratified invalid,G_det_mass
numeric. Phase31 coset-simplex343 vertices baseline,pairwise342 no R2/Rφ≤0,
full343 not completed,Lln7 failed,w1Yidist erroneous. Phase26 superadditivity
FALSE;arbitrary nonface n2 RJ/R2 negative;PodS lead/w1 violations
unreproduced;crystals not in Pn;iteration no all-n gap. Phase25 P2
higher-degree no cert(d5 LP no output;module2 SOS timeout no status/Gram/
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

`outputs/selftest_phase39.json`, `outputs/phase39_claim_audit.json`,
`outputs/n21_general_phase39_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
