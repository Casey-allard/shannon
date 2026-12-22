# c7-v-w5 Phase-38 submission — exact M=3 triple/15-grid minima at pure endpoints; no R2/Rphi≤0/drop; continuous M≥3 optimizer absent; w5 PASS only harness audit; geometry/Carathéodory no vertex-min proof; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Only completed valid M≥3 continuous evidence is the exact coset-reduced M=3 evaluator/triple K1,K2,K3 in Pod E w5 harness: K1 n9best,K2 n9Rphimin,K3 rows[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] hitting;K1+K2+K3 rank5,L dim4 size2401,qsize49,union cosets139,Z0=2.415977352616. Endpoints K1 R2.006290758767105054,Rphi.5164315747890094,RJ−.020822570099703785; K2 R2.26145148765148174,Rphi.42968279114912966,RJ.20262957313770014; K3 R2.38350076784794607,Rphi.6605846147140892,RJ.2837585684618633. Pair slices λ(.75,.25,0) R2.650018827861406,Rphi1.035452667143546; λ(.5,.5,0) R2.939978155607973,Rphi1.256519525907691; λ(.25,.75,0) R2.850674145693102,Rphi1.1078989416406404 reproduce Phase37. Uniform3 R2=1.333360593109758,Rphi1.636345882000086,RJ1.181306903455167. 15-point coarse simplex grid weights multiples.25: minR2 pure K1 .006290758767105054,minRphi pure K2 .42968279114912966,minRJ pure K1−.020822570099703785; interiors high; no R2/Rphi≤0/drop below pure endpoints. tot_weight1.0000000000000007,Zerr2.66e−15..3.11e−15. But coverage: one triple, 15 grid points, no continuous Dirichlet/SLSQP/projected optimizer result; Pod E w2 output dir empty; w1 no new M3 JSON (scripts only);w4 M3 explicitly NOT completed endpoints only; Pod S w2 familyB_singles bestR2 baseline .006290758767103055,bestPhi .477095115>global .429682791,bestRJ−.0208225701;familyB_mix log empty/script pending;Pod S w4 multi_search pending;w1 validate_pairs exists;w5 early passfalse. Pod E w5 report PASS is only its own M3 endpoints/pair-slices/15-grid + inventory/claims audit, NOT optimizer/global certificate. Geometry: 12 crystals pair ranks{6:58,5:8},220 triples rS{7:9,8:91,9:120},coset classes7057–351919;495 quads rS{8:4,9:491},classes65197–468595. Carathéodory does not imply vertex min absent quasiconcavity;pairwise interiors above endpoints not proof;no convexity theorem;no obstruction;no proof mixtures cannot beat vertices. No R2/Rphi≤0;no proof;noΘ;alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;roots E/S absent poll.Pyncache created by Pod S w2 scripts/__pycache__/02_familyB_mixtures.cpython-315.pyc flagged,not by me.


## P38-M3-EVALUATOR-VALID — VALID M=3 EVALUATOR/NUMERIC: exact coset-reduced M3 endpoints/pair slices reproduce; coarse simplex grid minima at pure endpoints; no R2/Rphi≤0/drop; limited1 triple/15 grid; no global proof

**Pod:** Pod E w5 (independent M3 harness), Pod V + my audit  
**Claim:** Exact coset-reduced M=3 mixture evaluator; endpoints/pair slices; simplex grid; any drop/≤0.

**Checks:**
- `geometry`: Triple K1 n9best rows[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]; K2 n9Rphimin rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; K3 rows[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] hitting True; K1+K2+K3 rank5,L=H1∩H2∩H3 dim4 size2401,qsize49,union cosets139,Z0=Nθ^-9=2.415977352616. Row law μ_kx(d)=W_d1_{x+d∈Hk}/Z0, mixture Σλμ; exactly coset-reduced.
- `endpoints`: λ(1,0,0): R2.006290758767105054,Rphi.5164315747890094,RJ−.020822570099703785,Ea2.8012439555457207,target1.6495478150368077. λ(0,1,0): R2.26145148765148174,Rphi.42968279114912966,RJ.20262957313770014,Ea2.9012878582537036,target1.7084599282759985. λ(0,0,1) K3: R2.38350076784794607,Rphi.6605846147140892,RJ.2837585684618633,Ea2.9012878582537036,target1.7084599282759985; tot_weight1.0000000000000007,Zerr2.66e−15..3.11e−15.
- `slices_grid`: Pair slices reproduce Phase37: λ(.75,.25,0) R2.6500188278614059,Rphi1.035452667143546,RJ.5431389565602185; λ(.5,.5,0) R2.9399781556079725,Rphi1.2565195259076913,RJ.8074805099995184; λ(.25,.75,0) R2.8506741456931022,Rphi1.1078989416406404,RJ.7195627491108381. Uniform3 λ(1/3,1/3,1/3): R2=1.3333605931097576,Rphi1.6363458820000858,RJ1.1813069034551669. 15-point coarse simplex grid weights multiples.25: min_R2 λ(1,0,0) .0062907587671050536; min_Rphi λ(0,1,0) .42968279114912966; min_RJ λ(1,0,0) −.020822570099703785; every interior high positive (e.g. λ(.25,.25,.5) R2 1.275155721,Rphi1.581474535; λ(.5,0,.5) .958303750/1.270525823; λ(0,.25,.75) .771490627/1.107607806). No R2/Rphi≤0; no drop below pure endpoint minima.
- `scope`: M=3 one triple, 15 grid points + endpoints/pair slices; exact numeric float64; no global optimizer proof; no all-n/uniform proof; no counterexample; noΘ.

**Exact checks/outcomes:**
- triple K1,K2,K3 hitting;rank5,L dim4 size2401,qsize49,union139,Z0=2.415977352616;coset evaluator
- endpoints K1 R2.0062907587671/Rphi.5164315747891;K2 .2614514876515/.4296827911491;K3 .383500767848/.660584614714; pair slices t.25/.5/.75 reproduce Phase37
- 15-grid min R2 pure K1 .006290758767105,minRphi pure K2 .429682791149130;uniform3 R2 1.333360593,Rphi1.636345882;no drop/no≤0;tot weight/Zerr passed

**Verdict:** VALID M=3 EVALUATOR/NUMERIC: exact coset-reduced M3 endpoints/pair slices reproduce; coarse simplex grid minima at pure endpoints; no R2/Rphi≤0/drop; limited1 triple/15 grid; no global proof
**Proof gaps:** only one triple/15 grid points; no continuous optimizer/Dirichlet/SLSQP completed; float64; no all-n; noΘ
**Prior art:** coset-reduced mixture/trie evaluator standard; internal Phase38
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase38_report.txt; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase38_report.json

## P38-M3-SEARCH-STATUS — VALID STATUS/NEGATIVE: no M≥3 continuous optimizer result/witness at poll beyond exact one-triple endpoints/pair slices/15-grid; no drop/≤0 found; w5 PASS not global optimization; no proof/counterexample

**Pod:** Pod E w1/w2/w4, Pod S w1/w2/w4/w5, Pod V + my audit  
**Claim:** Multi-weight M≥3 search/optimization claims beyond valid triple grid; w2 empty/w4 endpoints only; Pod S pending.

**Checks:**
- `podE`: Pod E w5 audit at run: w2 output dir empty; w1 no new Phase38 M≥3 mixture JSON (only old files incl old mixture_n9.json); w4 crystal_set M3_status explicitly 'M>=3 exact mixture evaluator and Dirichlet/grid/SLSQP/projected optimization NOT completed'; w4 endpoints only12 crystals minR2 n9best .006290758767103277,minRphi n9Rphimin .429682791149131. Root E/S absent at poll. Pod E w1 mixture_multi.py script20:21:38 and w2 01_m3_mix_search.py script20:21:03 present but no outputs at poll; no M≥3 optimizer minima accepted beyond w5 harness grid.
- `podS`: Pod S w1 validate_pairs output present; Pod S w2 familyB_singles log: C0 s(1,6) R2.006290758767103055,Rphi.5164315747914949,RJ−.020822570099732207; C4 s(0,0) R2.12528616388052427,Rphi.4837978495718205,RJ.10820772167894743; s(1,0) R2.309521188916,Rphi.503656873143,RJ.225728139894,Rfull−.077177145; bestR2[1,6]=.006290758767103055,bestPhi[1,2]=.4770951150395357>global .429682791,bestRJ[6,1]=−.02082257009973265; no lower. Pod S w2 familyB_mix.log empty/script20:22:25 running; Pod S w4 02_multi_search.py script20:22:07 pending no output; Pod S w5 early passfalse no Phase38 w1/w2/w4 outputs at its run. Pod S w3 many theory only.
- `scope`: No completed M≥3 continuous multiweight optimization output at poll; w5 PASS is its own M3 endpoints/slices/15-grid + inventory/claims audit, NOT certification of w1/w2 optimizer minima. No drop/≤0 found in completed valid evaluations; no proof mixtures cannot beat vertices; no counterexample; noΘ.

**Exact checks/outcomes:**
- w2 output dir empty,w1 no new M3 JSON,w4 M3 not completed; root absent poll; scripts pending
- Pod S familyB singles bestR2 baseline .006290758767103055,bestPhi .477095115>global,bestRJ−.0208225701; familyB_mix log empty;w4 pending;w5 early passfalse
- w5 PASS only own triple/grid/audit; no w1/w2 optimizer minima accepted; no proof/counterexample

**Verdict:** VALID STATUS/NEGATIVE: no M≥3 continuous optimizer result/witness at poll beyond exact one-triple endpoints/pair slices/15-grid; no drop/≤0 found; w5 PASS not global optimization; no proof/counterexample
**Proof gaps:** w1/w2/w4 pending or absent; optimizer/Dirichlet/SLSQP/projected not delivered; Pod S pending; no all-n; noΘ
**Prior art:** mixture evaluator/simplex optimization standard; internal Phase38
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase38_report.txt; .../pod_s_spectral/w2_multiweight_opt/outputs/familyB_singles.log

## P38-GEOMETRY-THEORY — VALID GEOMETRY/THEORY: coset quotient/counts verified; Carathéodory does not imply vertex minimum; no convexity/quasiconcavity theorem; no obstruction to multiweight dip; no proof/counterexample

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** M≥3 hull geometry, common stabilizer quotient, coset class counts, Carathéodory/obstruction.

**Checks:**
- `counts`: Pod E w3 12 crystals: pair ranks hist{6:58,5:8}, pair intersections{343:58,2401:8}. 220 triples rS hist{8:91,7:9,9:120}; coset class hist{49981:61,7057:4,7099:3,351919:120,7183:1,50275:30,7141:1}. min triple ['n9best','n9Rphimin','n9scan_greedy_100'] rS7,dimL2,Lsize49,rpairs[5,5,5],classes7057; max ['n9best','n9scan_greedy_1','n9scan_greedy_2'] rS9,dimL0,Lsize1,classes351919. 495 quadruples rS hist{9:491,8:4}; coset classes min65197,max468595.
- `theory`: For subset S, L_S=∩H_k=(ΣK_k)⊥ has dim9−rS,size7^{9−rS}; Q=G/L_S dim rS; H_k/L dim rS−3; intersection T cosets size7^{rS−rankΣ_{k∈T}K_k}; union coset classes inclusion-exclusion Σ_{∅≠T⊆S}(−1)^{|T|+1}7^{rS−rankK_T}. Row law invariant on L_S cosets: x class determines membership x+d∈H_k; K_x(x+d)=Σλ_k W_d1_{x+d∈H_k}/Z0. Exact quotient DP on |Q| cosets.
- `convexity`: Carathéodory gives ≤M weights already; does NOT imply minimum at vertex absent quasiconcavity/sublevel convexity. Pairwise interiors above endpoints only say edges; a nonconvex function can have multi-component interior minimum not on any pair edge. No stationarity/convexity theorem; no obstruction to multiweight interior dip; no proof mixtures cannot beat vertices. M=3 evaluator valid exact quotient (one triple qsize49, union139). Support≤3/four centered types remain.

**Exact checks/outcomes:**
- pair ranks{6:58,5:8};220 triples rS7:9,8:91,9:120;classes min7057,max351919;495 quads rS8:4,9:491,classes65197–468595
- L_S dim9−rS,size7^{9−rS};Q dim rS;H_k/L dim rS−3;intersection T size7^{rS−rank};inclusion-exclusion coset count; row invariant on L_S
- Carathéodory no vertex-min without quasiconcavity;pair edges don't prove;no obstruction;no proof;M3 exact quotient valid

**Verdict:** VALID GEOMETRY/THEORY: coset quotient/counts verified; Carathéodory does not imply vertex minimum; no convexity/quasiconcavity theorem; no obstruction to multiweight dip; no proof/counterexample
**Proof gaps:** no convexity/quasiconcavity proof;no optimizer global proof;no all-n bound;noΘ
**Prior art:** coset quotient/Carathéodory/simplex geometry standard; internal Phase38
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_hull_geometry.json; .../pod_s_spectral/w3_many_theory/outputs/01_many_theory.json

## P38-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested incl n21;n9 bestR2 .006290758767 and global Rphi .429682791149 unchanged; M3 exact one triple/grid minima pure endpoints;no multiweight lower found;full optimizer incomplete; Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl n21;n9 minima unchanged;M3 grid endpoints only;full optimizer incomplete;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no convexity/multiweight proof;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE37_SYNTHESIS.md

## P38-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Coset-reduced mixture/trie evaluator, simplex/Carathéodory geometry, P9 convex face row law standard; internal Phase38; no external prior hit.
- `hygiene`: Root E/S absent at poll. Pod E w5 report PASS is its own M3 endpoints/pair slices/15-grid plus inventory/claims audit; it explicitly records w2 output dir empty,w1 no new M3 JSON,w4 M3 not completed; PASS must not be read as optimizer/global certificate. Pod E w1 mixture_multi/w2 01_m3_mix_search scripts present no outputs at poll; Pod E w4 endpoints12 only. Pod S w5 early passfalse; Pod S w1 validate_pairs output; Pod S w2 familyB_singles good,bestR2 baseline,bestRphi .477095115 >global; familyB_mix.log empty,script running; Pod S w4 02_multi_search.py pending. HYGIENE VIOLATION by Pod S w2: runs/phase38/pod_s_spectral/w2_multiweight_opt/scripts/__pycache__/02_familyB_mixtures.cpython-315.pyc created20:22:25 (not by me; I created no pycache/npy). Old Phase37 w1 mixture_n9 invalid artifact remains in copied prior outputs? phase37 w1 output old impossible endpoints; not used; Phase38 w1 has no new M3 JSON. w3 theory corrected cross/m constant; no Pod T; no R2/Rphi≤0; no proof.

**Exact checks/outcomes:**
- prior standard/internal;roots absent poll;w5 PASS only own triple/grid/audit not optimizer;Pod S w2 pycache .pyc created by teammate flagged;no pycache from me
- no R2/Rphi≤0;no multiweight drop;full optimizer incomplete;no all-n proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase38.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Only completed valid M\u22653 continuous evidence is the exact coset-reduced M=3 evaluator/triple K1,K2,K3 in Pod E w5 harness: K1 n9best,K2 n9Rphimin,K3 rows[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] hitting;K1+K2+K3 rank5,L dim4 size2401,qsize49,union cosets139,Z0=2.415977352616. Endpoints K1 R2.006290758767105054,Rphi.5164315747890094,RJ\u2212.020822570099703785; K2 R2.26145148765148174,Rphi.42968279114912966,RJ.20262957313770014; K3 R2.38350076784794607,Rphi.6605846147140892,RJ.2837585684618633. Pair slices \u03bb(.75,.25,0) R2.650018827861406,Rphi1.035452667143546; \u03bb(.5,.5,0) R2.939978155607973,Rphi1.256519525907691; \u03bb(.25,.75,0) R2.850674145693102,Rphi1.1078989416406404 reproduce Phase37. Uniform3 R2=1.333360593109758,Rphi1.636345882000086,RJ1.181306903455167. 15-point coarse simplex grid weights multiples.25: minR2 pure K1 .006290758767105054,minRphi pure K2 .42968279114912966,minRJ pure K1\u2212.020822570099703785; interiors high; no R2/Rphi\u22640/drop below pure endpoints. tot_weight1.0000000000000007,Zerr2.66e\u221215..3.11e\u221215. But coverage: one triple, 15 grid points, no continuous Dirichlet/SLSQP/projected optimizer result; Pod E w2 output dir empty; w1 no new M3 JSON (scripts only);w4 M3 explicitly NOT completed endpoints only; Pod S w2 familyB_singles bestR2 baseline .006290758767103055,bestPhi .477095115>global .429682791,bestRJ\u2212.0208225701;familyB_mix log empty/script pending;Pod S w4 multi_search pending;w1 validate_pairs exists;w5 early passfalse. Pod E w5 report PASS is only its own M3 endpoints/pair-slices/15-grid + inventory/claims audit, NOT optimizer/global certificate. Geometry: 12 crystals pair ranks{6:58,5:8},220 triples rS{7:9,8:91,9:120},coset classes7057\u2013351919;495 quads rS{8:4,9:491},classes65197\u2013468595. Carath\u00e9odory does not imply vertex min absent quasiconcavity;pairwise interiors above endpoints not proof;no convexity theorem;no obstruction;no proof mixtures cannot beat vertices. No R2/Rphi\u22640;no proof;no\u0398;alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots E/S absent poll.Pyncache created by Pod S w2 scripts/__pycache__/02_familyB_mixtures.cpython-315.pyc flagged,not by me.",
 "key_findings": [
  "M3 exact evaluator one triple K1,K2,K3; rank5,Ldim4 size2401,qsize49,cosets139,Z0=2.4159773526; endpoints/pair slices t.25/.5/.75 reproduce Phase37;totweight1,Zerr3e\u221215",
  "15-grid minR2 pure K1 .006290758767105,minRphi pure K2 .429682791149130;uniform3 R2 1.333360593,Rphi1.636345882;no drop/no\u22640",
  "no M3 continuous optimizer outputs: w2 dir empty,w1 scripts only,w4 M3 not completed;Pod S familyB singles baseline-ish bestR2.006290758767103055,bestRphi.477095115>global;mix pending;w5 PASS is own grid/audit only",
  "geometry counts pairs{6:58,5:8},triples rS{7:9,8:91,9:120},classes7057\u2013351919,quads{8:4,9:491},classes65197\u2013468595;Carath\u00e9odory no vertex min;no convexity/proof/counterexample",
  "Pod S w2 created __pycache__ .pyc flagged;no pycache from me;alphaC74 only[108,112]never108 upper;no Pod T;no\u0398"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase38.txt"
 ]
}
```
