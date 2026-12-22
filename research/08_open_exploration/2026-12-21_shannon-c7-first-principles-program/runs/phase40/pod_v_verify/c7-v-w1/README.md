# c7-v-w1 — Phase-40 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 40 (goal round 39), shared
task-190, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase40/pod_v_verify/c7-v-w1/`; phase0–39 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase39_baseline.md`, `submission_phase39_baseline.md`; phase39 hash
baseline `outputs/phase39_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop toward/below n9 minima
R2 .006290758767 / R_phi .429682791149 or n21 direct minima R2 .050201623218
/ R_phi 1.011856245252 from general n21 local optimization.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114). Local optimization gives **genuine but
modest improvements vs the general seed G only**; still far above n21 direct
and n9 minima. Search limited/nonexhaustive; no full SA/tabu/global proof; no
all-n proof.

Own `scripts/audit_n21_general_opt_phase40.py` → `outputs/n21_general_opt_phase40_audit.json`.

## 1. Seed G verified (Phase39 late correction)

Pod S w1 general non-block systematic `G=[I7|C14]` (rows in audit JSON and
E w1/E w2/w4/w5); Phase39 snapshot had no general candidate, late candidate
now verified. **rank7, all 823542 nonzero hit{3,4}, K∩D21={0}, D9533,
Ea8.3342829356607, target4.90774756664824, Cfull.0186883303827166,
R2=1.0823178600285, R_phi=1.5945807386725, R_J=.786685063193,
R_full=−.927891573025**, H−L2.058242447593166. Lead reaudit and E w5
independent PASS agree (E w4 R_phi1.594580776045 differs ~3.7e−8 float;
D/energies agree). R_full negative allowed relaxation; R2/R_phi positive
far above minima.

## 2. Local optimization — genuine improvements vs seed only

**E w1 `local_search_G.json` (delivered late; E root stale says w1 missing):**
26 permutations, 588 single-entry edits total/269 feasible (subset evaluated),
256 column replacements tried/12 feasible, total wall73.57s. **Best R2 and
best R_phi both at permutation k=1 reverse coordinate order
(perm[20,19,...,0]), D9533, Ea8.334282935660706, target4.907747566648264,
Cfull.018688330382716535, R_full−.9278915730253519, R_J .658045167088714,
R2 .9805108967167833, R_phi 1.3993805454649122.** D/Ea/target/Cfull/Rfull
exactly invariant vs seed (order-only change); R2/R_phi order-dependent
genuine effect (seed1.08232/1.59458 → .98051/1.39938). Other permutations/
edits R2≥.98,R_phi≥1.399; column replacement best D7849 R2 .98627/R_phi
1.52331; no negatives/below.

**E w2 12 planes:** seed +8 hitting single-entry edits (196 attempted,94
hitting feasible) +2 column permutations +1 hitting generator replacement
(40 attempts); D range9277–9567; per eval~1–1.6s. **Best `colperm_0`: D9533,
Ea8.334282935660706,target4.907747566648264,Cfull.018688330382716535,
Rfull−.9278915730253519,RJ .6444055680269525,R2 .917220074911179,
R_phi1.5648695686282537** (seed R2 1.08232→.91722,Rphi1.59458→1.56487).
D/Cfull/Ea/target/Rfull exactly invariant vs seed (pure column permutation);
R2/R_phi genuine order effect, not roundoff/bug. Other planes R2
1.071–1.180,R_phi1.572–1.693; no negatives/below. Coverage12 planes only;
no full SA/tabu/multi-entry/restart.

**E w4 `G_search.json`:** 9 random multi-entry C14 edit trials,3 hitting+
original evaluated (elapsed11.48s); **no R2 drop** (min original
1.0823178600285); best R_phi `edit_t9` D9237,E8.3086464288974,
target4.8926511864730,Cfull.01869115055252365,Rfull−.912946086856218,
R2 1.09914087997654,R_phi1.5849134308888 (tiny improvement vs seed1.59458);
no negatives/below; systematic C edits only; SA/tabu/perms/shears/generator
not done. **E w4 R_J field0.0 is default/missing (not computed), not zero;
ignore R_J0.** Rfull computed.

**Pod S w4 alternative greedy — genuine new general cover:** seed20261240,
pool16000,I7+14 columns,residual sequence ends0,wall35.68s. **New general
hitting K** (rows in audit JSON): rank7, hitting_bad0 of823542, K∩D21={0},
**D8609**, Ea8.181779370661225, target4.817943919974724,
Cfull.01852297966988521, Rfull−.8292007465719813, R_J .7942995074086605,
**R2 1.0352919622439192, R_phi 1.5555065450925474.** Improves seed
1.08232/1.59458→1.03529/1.55551 but worse than E w2 colperm_0 R2 .91722 and
E w1 reverse perm R_phi1.39938; far above n21 direct/n9 minima; positive/no
≤0. Pod S w4 alt greedy wall35.68; Pod S w2 perm_sign log sign flip only
(automorphism diff~1e−15) and baseline; no final magnitude order search at
snapshot. Pod S w5 early pass:false/incomplete predates candidates.

## 3. Best general overall / comparison

- Best general **R2 +.917220074911179** at E w2 `colperm_0` (pure coordinate
  permutation of seed; D9533,Ea8.334282935660706,target4.907747566648264,
  Cfull.018688330382716535,Rfull−.9278915730253519,RJ .6444055680269525,
  R_phi1.5648695686282537).
- Best general **R_phi +1.3993805454649122** at E w1 reverse permutation k1
  (D9533,Ea8.334282935660706,target4.907747566648264,
  Cfull.018688330382716535,Rfull−.9278915730253519,RJ .658045167088714,
  R2 .9805108967167833).
- New cover Pod S w4: R2+1.0352919622439192,R_phi+1.5555065450925474,D8609,
  Rfull−.8292007465719813,RJ .7942995074086605.
- **n21 direct best R2 +.050201623218** (n12bestR2⊕n9bestR2 / n9best+2n6R2min,
  D4719), **R_phi min +1.011856245252** (2×n9Rphimin+line,D5043); n9 global
  R2+.006290758767,R_phi+.429682791149. **All general candidates remain far
  above n21 direct and n9 minima; no R2/R_phi≤0; no drop toward/below n9.**
  No optimizer bug/roundoff-only improvement: D/Ea/target/Cfull/Rfull
  invariance and sizable consistent R2/RJ/R_phi changes confirm genuine
  order effects; new cover independently reported rank/hitting true.

## 4. Coverage/quantifiers

E w2 only12 planes (8 single edits of94 hitting,2 perms,1 generator of40);
E w1 26 perms/many edits/some replacements; E w4 9 trials/4 evals; Pod S w2
log sign flip/baseline only, w1/w4 anchors; no full SA/tabu/multi-entry/
restart/shear/generator sweep; no global/local-optimum proof; no proof general
K cannot lower further; no all-n proof. E root PHASE40_RESULTS stale re w1
missing/w2 best R_phi (w1 delivered later R_phi1.39938 and new alt cover
later); E w5 PASS baseline only at snapshot; Pod S w5 early incomplete.
Own full D-trie for the optimized permutations was not recomputed; values
are from E w1/E w2 exact evaluator outputs and cross-checked invariants/
baseline G (lead+E w5 independent); no unverified improvement below n9.

## 5. Carried

No R2≤0/R_phi≤0 counterexample; n9 global R2+.006290758767,R_phi
+.429682791149; n15 best R2+.028246190992524234,R_phi+.726389806580; n15 E
w2 R2neg0 min+.037037866742,R_phi neg0 min+.808879819899,RJneg2,
Rfullneg263; n12 best R2+.043910864451,R_phi+.573899143626; n6 K*/lead/
exhaustive no R2/R_phi≤0; n18 exact P18 K117649/all117648 hit/K∩D18={0}/
Kperp7^12/D1287–3035/H−L1.7642078122227147; E w2 n18 minR2+.012581517534207
n9best²,minR_phi+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S
split n18 R_phi min+.909595504277,R2.364658131. n21 exact P21 own-verified
three baselines K823543/all823542 hit/K∩D21={0}/Kperp7^14=678223072849,
D3993–9453,m=θ^-21,H−L2.058242447593166; overall n21 minR2+.0502016232179465
own (n12bestR2⊕n9bestR2,D4719),minR_phi+1.0118562452519209 own
(n9rphi2_line,D5043); E w2 17 planes R2neg0/R_phi neg0/RJneg2/Rfullneg12;
E w4 direct no negative; Pod S w1/w2/w4 shears no negative/no below-n9.
Phase39 late general G correction above; covering arithmetic expected
uncovered703.0674689,m*40.4829. Phase38 M≥3 mixtures valid P9 face,
m=θ^-9 constant,H−L concave≥.882103906111; independent evaluators~1e−12;
E w1 exact triple endpoints .0062907587671055/.5164315747890067,
.261451487651482/.429682791149131,.13676212017765743/.46407611506135793;
pair mids pair01 .939978155607974/1.256519525907691,pair02
.8924122647926249/1.2288211743040578,pair12 1.006450260102079/
1.2738565267707531; uniform3 R2 1.380745966/R_phi1.6946899; no drop below
n9/no negatives. E w5 PASS independent exact triple K3 [[1,0,6,2,3,2,0,6,3],
[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]: endpoints .006290758767/
.516431574789,.261451487651/.429682791149,.383500767848/.660584614714;
pair slices match; uniform3 1.333360593110/1.636345882000; 15-grid mins
endpoints only. E w2 triple n9best+n9Rphimin+greedy100 cosets7057 only7
weights: minR2 1.105033601774,minR_phi1.464866039325; pair check
.9399781556079723/1.256519525907689; optimizer incomplete. E w4 zero M≥3
evals; E w3 hull pairs66 rank5=8/rank6=58,triples220 rS{7:9,8:91,9:120},
cosets min7057/max351919,quads495 rS{8:4,9:491},cosets65197–468595;
Carathéodory no vertex-min for non-quasiconcave,no convexity/quasiconcavity
theorem. Pod S w1 validates C0/C1 midpoint .9399781556079734/
1.2565195259076891,C0/C4 .6554035656037518/1.0667116505219953; familyC
same-K huge; w2 FamilyB49 singles bestR2 baseline.006290758767,minR_phi
.477095115(worse global); w4 tested21 best mixture R2.308651380494/
R_phi.555618999402 worse baseline,no_lower true,no negative. Pod S w5 early
false/incomplete. Phase37 mixtures valid P9 face,m=θ^-9 constant,H−L concave
≥.882103906111; E w1 3 pairs/E w2 2 pairs/E w5 coset grid above endpoints/
E w4 endpoints only; Pod S w4 other-P9 single-coset3078/random2652 lower
counts0. Phase35 Grassmannian no improvement; support baseline185 nodes4
shapes triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups
range≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;
all6 products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric
only. Phase33 late rigorous G3 interval cert n9 baseline R2≥
.006262318627345616>0 local only;barG worst G2 fails,G3 not distribution-free
positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential true,C_full distinct
.191527553<1/3,Y_full>ln3,Lln3 fails,Gcond positive,G_stratified invalid,
G_det_mass numeric. Phase31 coset-simplex343 vertices baseline,pairwise342
no R2/R_phi≤0,full343 not completed,Lln7 failed,w1Yidist erroneous. Phase26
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

`outputs/selftest_phase40.json`, `outputs/phase40_claim_audit.json`,
`outputs/n21_general_opt_phase40_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
