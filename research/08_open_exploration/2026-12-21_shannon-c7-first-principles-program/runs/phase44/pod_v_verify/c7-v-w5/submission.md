# c7-v-w5 Phase-44 submission — direct-sum semigroup 2a,a+b,2b,2a+b verified (rank1/MI0); atoms n3H/n6K*/n9 indecomposable; n9 sheared b not product; nonproduct shears/twists/perms no R2 violation/equal-R2 (some Rphi improve vs naive product but not global best); no R2/Rphi≤0; no product-forcing proof; no proof/Θ; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Direct-sum semigroup verified: a=n6 R2min .021955432225420513,b=n9best .006290758767102833; n12 2a block[6,6] R2=.043910864450841025,Rphi=.6548441003899672; n15 a+b[6,9] R2=.028246190992523346,Rphi=.8438536249839899; n18 2b[9,9] R2=.012581517534205666,Rphi=1.0328631495780125; n21 2a+b[6,6,9] R2=.05020162321794386,Rphi=1.1712756751789735; each K sum rank4/5/6/7,Kperp product sizes5764801/282475249/13841287201/678223072849=product component sizes; support rectangle true,flattening rank1,other singular values0,MI0,product residual0. n12 brief best Rphi .573899143626 is different nonproduct orbit, not product Rphi .654844100390. MI theorem Pod S w3: I(A;B)=(rankK_A+rankK_B−dimK)ln7≥0,product iff block diagonal; n3 H indecomposable MIln7; n6 Kstar indecomp MI2ln7; n9 baseline indecomp MI2ln7(6+3)/ln7(1+8); direct sums MI0. R2 tensor-additive,order-dependent; n9 split base R2.044034952792,product withH .125286163881,sheared best b .006290758767; n9 not product of n6min×H (product ~.103206); n12 K* canonical² .061494215950 vs order-min 2a .043910864451. Nonproduct searches: Pod S w1 n12 shears over n9bestR2/Rphimin bases bestR2 .049675300895 (s[0,1,3],Rphi.656772267922) and .278329658 (n9Rphibase); >2a .04391086445; shear Rphi low .582173454 >known n12 best .573899143626. Pod S w2 n15 direct product D429 R2 .028246190992527342,Rphi .8438536249769721; direct perms106 bestR2 same .028246190992527342,bestRphi .7962926500708414 perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14],R2.245204613428; shear2000 bestR2 .12261103992859734 s(2,5,0,0),D429;bestRphi .8062623936032183 s(6,4,0,5),D513; no R2 below a+b; best Rphi .79629265 above global n15 best .72638980658. Pod S w4 n18 twists341 tested: baseline R2=.06586629667626376,Rphi=.982266150584949; best_R2=best_R_phi same baseline; lower_direct_n18 False,negative False; no R2 below 2b .012581517534; Rphi .982266 below direct product1.032863 but above known n18 best .973515619. No nonproduct R2 violation/no equal-R2 nonproduct found; no R2/Rphi≤0; no product-forcing KKT/global optimality proof; semigroup matches construction not proof. Status: Pod E w5 PASS direct-sum/flattening + inventory only; at its run w3 IndentationError, later w3 fixed/output now valid so w5 note stale; w4 flattening log 0 bytes, w1/w2 no outputs; Pod S w5 early passfalse; roots E/S absent poll; no pycache phase44; no npy from me; no Pod T. alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open.


## P44-SEMIGROUP-DIRECT-SUMS — VALID IDENTITIES/SEMIGROUP: direct-sum products literal rank1/MI0 and match 2a,a+b,2b,2a+b; n12 broad Rphi .573899 is other orbit; existence not optimality proof

**Pod:** Pod E w5, Pod S w3, Pod V + my audit  
**Claim:** Known n12/15/18/21 R2 minimizers literal tensor products; semigroup predictions 2a,a+b,2b,2a+b; flattening rank1/MI0.

**Checks:**
- `values`: a=n6 R2min .021955432225420513 (K rows v1=(2,5,5,1,0,4),v2=(4,1,5,5,6,1),D11),b=n9best .006290758767102833 (D39). Direct-sum block K=⊕K_i ⇒ K⊥=∏K_i⊥,uniform p=⊗uniform; products: n12 2a block[6,6],rankK4,Kperp size2401²=5,764,801; R2=.043910864450841025,Rphi=.6548441003899672,R2diff1.59e−13; n15 a+b block[6,9],rankK5,Kperpsize2401*117649=282,475,249; R2=.028246190992523346,Rphi=.8438536249839899,diff4.77e−13; n18 2b block[9,9],rankK6,Kperpsize117649²=13,841,287,201; R2=.012581517534205666,Rphi=1.0328631495780125,diff2.06e−13; n21 2a+b block[6,6,9],rankK7,Kperpsize2401²*117649=678,223,072,849; R2=.05020162321794386,Rphi=1.1712756751789735,diff5.61e−14.
- `flattening`: Each construction: support rectangle true,flattening rank expected1,top singular value1/sqrt(N1N2),other singular values0,MI0.0,product residual maxabs0.0. Pod E w3 small n3 examples: p1×p2 singular top.1207625 others~1e−17 rank1,MI−8.88e−16,support_rect True,size105; p1³ rank1 MI0,size125; H_n3 rank7 MIln7=1.94591,support_rect False,size49. Pod S w3 block MI formula I(A;B)=(rankK_A+rankK_B−dimK)ln7≥0; direct sums MI0; n3 H 1+2 MIln7,n6 K* 3+3 MI2ln7,n9 baseline6+3 MI2ln7,1+8 MIln7.
- `flags`: n12 brief 'best Rphi .573899143626' belongs to different nonproduct orbit, NOT this product Rphi .654844100390; flag. All four product constructions are exact literal products matching semigroup predictions by construction/order optimization; this proves existence/additivity, NOT global optimality or that all minimizers factor.
- `scope`: valid identities/numerical matches; no nonproduct violation; no KKT/product-forcing proof; noΘ.

**Exact checks/outcomes:**
- n12 2a R2.043910864450841,Rphi.654844100389967,rank1 MI0 residual0,Kperp product size5764801;Pod E w5 direct
- n15 a+b .028246190992523/.843853624983990;n18 2b .012581517534206/1.032863149578013;n21 2a+b .050201623217944/1.171275675178974;all rank1,MI0,residual0,rankK sum
- n3 p1xp2,p1³ rank1 MI0,support rect;H_n3 rank7 MIln7,support rect false;n12 bestRphi .573899 belongs other orbit not product .654844

**Verdict:** VALID IDENTITIES/SEMIGROUP: direct-sum products literal rank1/MI0 and match 2a,a+b,2b,2a+b; n12 broad Rphi .573899 is other orbit; existence not optimality proof
**Proof gaps:** direct sums only;semigroup match not proof minimizers must factor;no global optimization;noΘ
**Prior art:** tensor product/Kronecker/flattening MI standard;internal Phase44
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase44_report.txt; .../pod_s_spectral/w3_factorization/outputs/01_factorization.json

## P44-FLATTENING-MI-THEORY — VALID THEORY: MI formula/flattening criterion and atom indecomposability/order-dependence verified; semigroup via atoms; no global product-forcing proof

**Pod:** Pod S w3, Pod E w3, Pod V + my audit  
**Claim:** MI/flattening criterion, indecomposability of atoms, order dependence and entanglement lesson.

**Checks:**
- `theory`: For uniform p on H=K⊥ (coset), H_total=(n−k)ln7; marginal block A uniform subgroup dim d_A=Hdim−(|B|−rankK_B), d_B=Hdim−(|A|−rankK_A); MI I(A;B)=(rankK_A+rankK_B−dimK)ln7≥0. Product iff I=0 iff K=K_A⊕K_B (block diagonal under partition).
- `atoms`: Pod S w3: decomposable_n3_H false (indecomposable over all coordinate bipartitions); n6 Kstar indecomposable; n9 baseline indecomposable. Block MI: n3_H(1,2)1·ln7; n6_Kstar(3,3)2·ln7; n9_baseline(6,3)2·ln7,(1,8)1·ln7. Direct sums n12_Kstar×Kstar(6,6) MI0, n15_Kstar×K9(6,9) MI0, n18_K9×K9(9,9) MI0, n21_n12×n9(12,9) MI0.
- `order`: R2/Rphi/RJ tensor-additive for any coordinate order; R2 order-dependent via interleaving/induced block order. n9 split base order R2 .044034952792; product with H R2 .125286163881; n9 sheared best .006290758767; product a+h≈.103206 is far above—n9 b is sheared K6base+L entangled, not product of n6min and H. Once treated as atom b, products match semigroup. n12 K* canonical square R2 .061494215950 vs order-min .043910864451=2a.
- `scope`: MI/flattening theorem valid; known n12/15/18/21 minimizers factor as products of atoms by construction; no proof every minimizer/product-forcing KKT; no all-n proof; noΘ.

**Exact checks/outcomes:**
- I=(rankK_A+rankK_B−dimK)ln7≥0, product iff block diagonal; direct sums MI0
- n3 H,n6 Kstar,n9 baseline indecomposable;MI ln7,2ln7,2ln7;n12 K* canonical² .061494216 vs order-min2a .043910864
- n9 shear atom b .006290759 vs product a+h.103206;R2 order-dependent; no product-forcing optimality proof

**Verdict:** VALID THEORY: MI formula/flattening criterion and atom indecomposability/order-dependence verified; semigroup via atoms; no global product-forcing proof
**Proof gaps:** no KKT/product-forcing theorem; order optimization; no all-n;noΘ
**Prior art:** flattening rank/MI/Kronecker/tensor additivity standard; internal Phase44
**Receipts:** .../pod_s_spectral/w3_factorization/outputs/01_factorization.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_run.log

## P44-NONPRODUCT-SEARCH — VALID NEGATIVE/PARTIAL: nonproduct shears/twists/perms do not beat semigroup R2 minima; some improve Rphi over naive product values but not global Rphi best; no R2/Rphi≤0; no equal-R2 nonproduct violation

**Pod:** Pod S w1/w2/w4, Pod E w1/w2/w4, Pod V + my audit  
**Claim:** Search non-product shears/twists/permutations at n12/n15/n18/n21 for equal/lower R2 or Rphi violations.

**Checks:**
- `n12`: Pod S w1 n12 shear scans over bases n9bestR2,n9bestRphi: n9bestR2 best R2=.04967530089528038 at s[0,1,3],Rphi.656772267922,RJ−.001812738626,Rfull−.108415955499,D None; best Rphi .6167566463601095 at s[1,6,6],R2.227861135,RJ.15067267,Rfull−.158918839; n9bestRphi base best R2=.27832965803957244,Rphi.5821734541027817. All R2 > direct product 2a .04391086445; shears can lower Rphi vs product .654844100390 (to .58217) but NOT below known n12 best .573899143626; no R2 violation. Validation Kstar+Kstar D121 order R2.043910864450841,Rphi.654844100389967.
- `n15`: Pod S w2 direct product base D429 R2=.028246190992527342,Rphi=.8438536249769721,RJ−.032391485443,Rfull.051346895947; direct coordinate perms106 evals best R2 same .028246190992527342 (identity),best Rphi=.7962926500708414 at perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14],R2.245204613428; shear2000 evals best R2=.12261103992859734 at s(2,5,0,0),D429; best Rphi=.8062623936032183 at s(6,4,0,5),D513. Shears/perms do NOT lower R2 below a+b .02824619099; best Rphi .796292650071 (perm) or .806262394 (shear) above global n15 best .72638980658; no R2 violation.
- `n18`: Pod S w4 n18 twists341 tested,wall17.85s: baseline K6 rows A_size1331,Z5.836946568353,C_full.037928006169,E5.311174672818,target3.127552157491,R_full.144513333236,RJ−.006214151431,R2=.06586629667626376,Rphi=.982266150584949. best_R2 and best_R_phi same baseline; lower_direct_n18 False,negative False. No twist lowers R2 below direct 2b .012581517534; Rphi .982266 below direct product1.032863 but above known n18 best .973515619; no R2 violation.
- `scope`: Non-product shears/twists/perms lower some Rphi values vs naive product but never R2 below semigroup direct minima and never global best Rphi; no R2/Rphi≤0; no equal-R2 nonproduct violation; no proof all minimizers factor; noΘ.

**Exact checks/outcomes:**
- n12 shears bestR2 .049675300895>2a .043910864;bestRphi .582173454 (n9Rphibase) >known .573899; Rphi lower than product but no R2 violation
- n15 product direct R2.028246190993;perms106 bestR2 same,bestRphi.796292650071;shear2000 bestR2.122611039929,bestRphi.806262393603;above global .72638980658;no R2 violation
- n18 twists341 best baseline R2.065866296676,Rphi.982266150585 same;lower_direct False,negative False;Rphi below direct product but above known .973515619;no R2 violation

**Verdict:** VALID NEGATIVE/PARTIAL: nonproduct shears/twists/perms do not beat semigroup R2 minima; some improve Rphi over naive product values but not global Rphi best; no R2/Rphi≤0; no equal-R2 nonproduct violation
**Proof gaps:** search limited;no KKT/product-forcing proof;no global optimum;no all-n;noΘ
**Prior art:** shear/twist/trie scan standard;internal Phase44
**Receipts:** .../pod_s_spectral/w1_n12_nonsemigroup/outputs/01_n12_shear_scan.json; .../pod_s_spectral/w2_n15_nonsemigroup/outputs/01_partial.json; .../pod_s_spectral/w4_n18_n21_nonsemigroup/outputs/01_n18_twist.json

## P44-AUDIT-STATUS — VALID STATUS: direct-sum audit PASS; Pod E w4/w1/w2 missing, Pod S w5 early; w5 w3-crash note stale after w3 fix; no all-n proof

**Pod:** Pod E w1/w2/w4/w5, Pod S w5, Pod V + my audit  
**Claim:** Delivered/undelivered worker outputs and early audit accuracy.

**Checks:**
- `delivered`: Pod S w1 n12 shear output present; Pod S w2 n15 partial output present; Pod S w3 factorization theory output present; Pod S w4 n18 twist output present; Pod E w3 factorization theory now output present (log successful small n3 examples) after initial run crashed; Pod E w5 report PASS direct-sum/flattening values + inventory/claims.
- `missing`: Pod E w4 flattening_semigroup.log remains 0 bytes at poll, no flattening JSON/nonproduct claims; Pod E w1/w2 no outputs at w5 audit and still no result files poll (w2 flattening script only); Pod S w5 early passfalse only baselines; root E/S absent poll. Pod E w5 audit at its run saw w3 IndentationError 'unexpected indent' line18 and concluded no w3 values; w3 later fixed and produced JSON/log, so w5 w3-absence statement is STALE; w5 PASS did NOT audit Pod S w1/w2/w4 or later w3.
- `scope`: w5 PASS covers only its own direct-sum semigroup constructions/flattening plus inventory; not global audit of nonproduct search or product-forcing proof. Late Pod S searches valid but partial. No R2/Rphi≤0; no Θ.

**Exact checks/outcomes:**
- delivered Pod S w1 n12 shear,w2 n15 partial,w3 factorization,w4 n18 twist;Pod E w3 theory fixed/now output;w5 PASS direct-sum only
- missing Pod E w4 empty log,w1/w2 no outputs,Pod S w5 early;w5 w3 absence stale after w3 fixed
- w5 PASS not audit of nonproduct searches;late Pod S outputs partial;no proof/Θ

**Verdict:** VALID STATUS: direct-sum audit PASS; Pod E w4/w1/w2 missing, Pod S w5 early; w5 w3-crash note stale after w3 fix; no all-n proof
**Proof gaps:** missing w4/w1/w2 results;stale w5 audit;searches partial;noΘ
**Prior art:** worker inventory/hygiene;internal Phase44
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase44_report.txt; .../pod_e_entropy/members/c7-e-w3/outputs/01_run.log

## P44-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested n3/n4/n6/n9/n12/n15/n18/n21; direct semigroup n12 R2.04391086445/n15.028246190993/n18.012581517534/n21.050201623218; n6 a.021955432225,n9 b.006290758767; n9 R2 still lowest; no nonproduct R2 violation. n5 product H×p2 .392719957/.584176014; n4 valid vertices far above n3/n9;n9 global Rphi.429682791149,n21 minRphi1.011856245252 unchanged. Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested semigroup products/nonproduct;n6 a/n9 b unchanged;no nonproduct R2 violation;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no product-forcing proof;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE43_SYNTHESIS.md

## P44-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Tensor products/Kronecker, flattening rank/MI, block-diagonal hitting K, direct-sum semigroup, shear/twist nonproduct search standard; internal Phase44; no external prior hit.
- `hygiene`: Roots E/S absent poll; no pycache phase44 at poll; no npy from me; no Pod T. Pod E w5 report at run saw w3 IndentationError; w3 later fixed/produced output—stale note; Pod E w4 flattening log 0 bytes/no output; Pod E w1/w2 no outputs; Pod S w5 early passfalse; Pod S w1/w2/w3/w4 outputs valid but partial. n12 brief best Rphi .573899143626 is different nonproduct orbit, not product .654844100390. Semigroup matches are by literal tensor construction/order optimization, not proof global optimality or all minimizers factor. Nonproduct shears lower some Rphi vs naive product but not R2 below semigroup nor global Rphi best. No R2/Rphi≤0; no violation; no product-forcing KKT proof; noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w3 initial crash fixed,w5 stale;w4 empty,w1/w2 missing;n12 Rphi orbit flag
- no nonproduct R2 violation;semigroup matches construction not optimality proof;no all-n proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase44.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Direct-sum semigroup verified: a=n6 R2min .021955432225420513,b=n9best .006290758767102833; n12 2a block[6,6] R2=.043910864450841025,Rphi=.6548441003899672; n15 a+b[6,9] R2=.028246190992523346,Rphi=.8438536249839899; n18 2b[9,9] R2=.012581517534205666,Rphi=1.0328631495780125; n21 2a+b[6,6,9] R2=.05020162321794386,Rphi=1.1712756751789735; each K sum rank4/5/6/7,Kperp product sizes5764801/282475249/13841287201/678223072849=product component sizes; support rectangle true,flattening rank1,other singular values0,MI0,product residual0. n12 brief best Rphi .573899143626 is different nonproduct orbit, not product Rphi .654844100390. MI theorem Pod S w3: I(A;B)=(rankK_A+rankK_B\u2212dimK)ln7\u22650,product iff block diagonal; n3 H indecomposable MIln7; n6 Kstar indecomp MI2ln7; n9 baseline indecomp MI2ln7(6+3)/ln7(1+8); direct sums MI0. R2 tensor-additive,order-dependent; n9 split base R2.044034952792,product withH .125286163881,sheared best b .006290758767; n9 not product of n6min\u00d7H (product ~.103206); n12 K* canonical\u00b2 .061494215950 vs order-min 2a .043910864451. Nonproduct searches: Pod S w1 n12 shears over n9bestR2/Rphimin bases bestR2 .049675300895 (s[0,1,3],Rphi.656772267922) and .278329658 (n9Rphibase); >2a .04391086445; shear Rphi low .582173454 >known n12 best .573899143626. Pod S w2 n15 direct product D429 R2 .028246190992527342,Rphi .8438536249769721; direct perms106 bestR2 same .028246190992527342,bestRphi .7962926500708414 perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14],R2.245204613428; shear2000 bestR2 .12261103992859734 s(2,5,0,0),D429;bestRphi .8062623936032183 s(6,4,0,5),D513; no R2 below a+b; best Rphi .79629265 above global n15 best .72638980658. Pod S w4 n18 twists341 tested: baseline R2=.06586629667626376,Rphi=.982266150584949; best_R2=best_R_phi same baseline; lower_direct_n18 False,negative False; no R2 below 2b .012581517534; Rphi .982266 below direct product1.032863 but above known n18 best .973515619. No nonproduct R2 violation/no equal-R2 nonproduct found; no R2/Rphi\u22640; no product-forcing KKT/global optimality proof; semigroup matches construction not proof. Status: Pod E w5 PASS direct-sum/flattening + inventory only; at its run w3 IndentationError, later w3 fixed/output now valid so w5 note stale; w4 flattening log 0 bytes, w1/w2 no outputs; Pod S w5 early passfalse; roots E/S absent poll; no pycache phase44; no npy from me; no Pod T. alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open.",
 "key_findings": [
  "direct semigroup values/flattening rank1/MI0/residual0 verified n12/15/18/21;n12 Rphi .573899 is different orbit not product .6548441",
  "MI formula I=(rankK_A+rankK_B\u2212dimK)ln7;n3 H/n6 K*/n9 baseline indecomposable;direct sums MI0;n9 sheared atom b not product n6min\u00d7H",
  "nonproduct n12 shears bestR2 .0496753>.0439109; n15 shears bestR2 .122611>,perms bestR2 same direct .02824619,bestRphi .79629>global .72639; n18 twists341 no R2 below .0125815,Rphi .982266 below product but above known .973516",
  "some nonproduct shears lower Rphi vs naive product but never R2 below semigroup/no equal-R2 violation/no\u22640;semigroup proves existence not global optimality/no KKT forcing proof",
  "status w5 PASS direct-sum only/stale w3 crash;w4 empty,w1/w2 missing;Pod S w3/w1/w2/w4 valid partial;roots absent;no pycache;no Pod T;no proof/no\u0398;alphaC74 only[108,112]never108 upper"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase44.txt"
 ]
}
```
