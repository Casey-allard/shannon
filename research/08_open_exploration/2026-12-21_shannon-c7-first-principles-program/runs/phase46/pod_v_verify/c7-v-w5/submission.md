# c7-v-w5 Phase-46 submission — MAJOR: genuine R₂≤0 counterexamples at n12 independently verified (swap[6,11] R₂=−.0916543248882; edit row3col7=5 R₂=−.0123149022748), refuting R₂ positivity; Rφ remains positive .631184/.658238 and H−L1.176138541482 positive; no complete Θ proof and no Θ/H−L counterexample; w5 edits 'all positive' text stale; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity is REFUTED.** MAJOR: NO complete proof for Theta(C7); NO Theta/C7 entropy-gap counterexample, but GENUINE R2≤0 COUNTEREXAMPLES FOUND AND INDEPENDENTLY VERIFIED at n12, refuting R2 positivity as a lower-bound route. Corridor unchanged3.258840745<=Theta(C7)<=3.317667207;Theta(C7) open; R_phi remains positive on all tested incl negative-R2 witnesses; H−L positive. Witness A swap[6,11] of D171 n9? n12 K: K_swap rows[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]];rank4,2400/2401 hit bad0,D171,Z3.241831803465,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,EC[.610108659401,.736183350345,.556482508802,.877068779215,.858232830971,.821753512865,.814984284600,.814480015128,1,1,1,1]; **R2=−.0916543248881605**,Rphi=.6311841667604474,RJ=−.1542203261344257,Rfull=−.200704186986727; independently my enumeration+Pod E w1/w2/w4+Pod S w5 agree to e−13. Witness B single-entry edit row3 col7 0→5 on D171 K: rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]];rank4,bad0/2401,D149,Z3.241831803465,Ea3.93151689969175,target2.315123286148564,Cfull.108724494008195,EC[.619099591118,.755359142063,.568525442647,.896602162471,.807790870229,.745963071261,.725074309340,1,1,1,1,1]; **R2=−.0123149022747651**,Rphi=.6582381080606767,RJ−.053207557048799,Rfull−.0961851117712391; matches Pod E w1/Pod S w5 values; Pod S w5 edits text 'All positive;no negative' contradicts its own best_R2 negative—flag stale. Both witnesses H−L=ln2401−12lnθ=1.176138541482 positive. R2 is NOT universally positive; cannot certify H−L/Θ. R_phi positive .631184/.658238; best tested n12 Rphi remains .573899143626; n9 Rphi .429682791149; n21 minRphi1.011856245252. All66 swaps/all288 edits around D171: swaps bestR2 swap6,11 negative; bestRphi swap4,6 R2.082276316423,Rphi.595788038085>prior .573899; edits rankfail0,hittingfail206,feasible82,bestR2 edit3,7=5 negative,bestRphi edit1,2=3 R2.013283064285,Rphi.638258822395 no improvement. No Rphi≤0; no Rphi counterexample; no complete proof Θ. alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent poll;no pycache from me.


## P46-D171-BASELINE-VALID — VALID BASELINE: D171 witness metrics verified; positive R2 .013283064285; superseded by negative witnesses below

**Pod:** Pod E w1/w5, Pod S w5, Pod V + my audit  
**Claim:** Phase45 D171 n12 witness baseline rank/hitting/D/metrics verified.

**Checks:**
- `K`: K12 rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]; rank4 pivots[0,1,6,7]; hitting2400/2400 bad0; D171; Z3.241831803464918; hist{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}.
- `values`: Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,Eneg2.444173554867482? Ephi3.069149312977? EC[.610108659401,.736183350345,.556482508802,.877068779215,.858232830971,.821753512865,.653111651334,1,1,1,.924794924654,1]; R2=.013283064285295687,Rphi=.6382588223950361,RJ−.059821711058444,Rfull−.200704186986727; H−L=ln2401−12lnθ=1.176138541481809. Pod E w1/w5 and our Phase45 independent verification agree; w5 base R2.013283064285302,Rphi.638258822395041,RJ−.059821711058434.
- `scope`: baseline valid positive R2; now superseded by negative witnesses; noΘ.

**Exact checks/outcomes:**
- K rank4 pivots[0,1,6,7],bad0/2400,D171,Z3.241831803465;Ea4.128111492897,target2.430890490582,Cfull.1075083990686
- R2.013283064285296,Rphi.638258822395036,RJ−.059821711058444,Rfull−.200704186986727;H−L1.176138541482
- matches Pod E w1/w5 and our Phase45 independent; baseline only

**Verdict:** VALID BASELINE: D171 witness metrics verified; positive R2 .013283064285; superseded by negative witnesses below
**Proof gaps:** baseline only;no global proof;noΘ
**Prior art:** n12 trie/sequential collision standard;internal Phase45/46
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/n12_d171_search.json; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase46_report.txt

## P46-R2-REFUTED-SWAP — REFUTED R2 POSITIVITY / VALID COUNTEREXAMPLE: swap6,11 genuine rank4 hitting D171 crystal has R2=−.0916543248882<0; Rphi positive .631184; H−L positive; refutes R2 bound route, not Θ

**Pod:** Pod E w1/w2/w4, Pod S w5, Pod V + my independent audit  
**Claim:** Coordinate swap[6,11] of D171 witness: genuine valid crystal with R2<0 refuting R2 positivity.

**Checks:**
- `K`: K_swap rows[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] = D171 K columns reordered order[0,1,2,3,4,5,11,7,8,9,10,6]; rank4; num_codewords2401; hitting_bad0; D_size171; Z3.241831803464918; Ea4.128111492897206; target2.430890490582186; Cfull.10750839906863441.
- `independent`: My own enumeration F7^4/all3^12 gives EC[.610108659401232,.736183350345036,.556482508801599,.877068779215374,.858232830971478,.821753512865365,.814984284599626,.814480015127642,1,1,1,1]; R2=−.0916543248881605,Rphi=.6311841667604474,RJ=−.1542203261344257,Rfull=−.20070418698672698. Matches Pod E w1 n12_d171_search swap best R2−.0916543248881605/Rphi.631184166760447/RJ−.1542203261344377; Pod E w2 verify_neg R2−.09165432488816005/Rphi.631184166760447; Pod E w4 log −.09165432488816139; Pod S w5 swaps R2−.09165432488815428,Rphi.6311841667604514.
- `meaning`: GENUINE R2≤0 COUNTEREXAMPLE on valid P12 face crystal: R2−.091654<0. Rphi remains POSITIVE .631184>0; H−L true gap1.176138541482>0 positive. Negative R2 refutes R2 positivity/lower-bound route, NOT H−L positivity/Theta corridor. R_J/Rfull negative allowed already known. No below-n9 issue—negative is below; no Θ counterexample.

**Exact checks/outcomes:**
- K_swap rank4,bad0/2401,D171,Ea4.128111492897,target2.430890490582,Cfull.107508399069
- independent R2−.0916543248881605,Rphi+.6311841667604474,RJ−.154220326134426,Rfull−.200704186986727; EC levels7=.814984,8=.814480
- matches Pod E w1/w2/w4/Pod S w5 to e−13; R2 positivity REFUTED;Rphi positive;H−L1.176138541482 positive;no Θ counterexample

**Verdict:** REFUTED R2 POSITIVITY / VALID COUNTEREXAMPLE: swap6,11 genuine rank4 hitting D171 crystal has R2=−.0916543248882<0; Rphi positive .631184; H−L positive; refutes R2 bound route, not Θ
**Proof gaps:** Rphi remains positive;no proof Rphi>0 all n;no H−L/Θ counterexample; no global proof
**Prior art:** n12 coordinate permutation/D-trie/conditional trie standard; internal Phase46
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/n12_d171_search.json; .../pod_e_entropy/members/c7-e-w2/outputs/02_verify_neg.json; outputs/independent_n12_candidates.json; scripts/verify_n12_candidates.py

## P46-R2-REFUTED-EDIT — REFUTED R2 POSITIVITY / VALID COUNTEREXAMPLE: edit row3 col7=5 rank4 hitting D149 crystal R2=−.0123149022748<0,Rphi+.658238; H−L positive; w5 'all positive' text stale/contradictory

**Pod:** Pod E w1/w2, Pod S w1/w5, Pod V + independent audit  
**Claim:** Single-entry edit row3 col7 0→5: second genuine valid crystal with R2<0.

**Checks:**
- `K`: K_edit rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]] (D171 K row3 col7=5); rank4;2401 codewords;hitting_bad0;D149;Z3.241831803464918; Ea3.93151689969175;target2.315123286148564;Cfull.108724494008195;EC[.619099591117566,.75535914206328,.568525442646513,.8966021624707,.807790870229205,.74596307126124,.725074309339913,1,1,1,1,1]; **R2=−.0123149022747651,Rphi=.6582381080606767,RJ−.053207557048799,Rfull−.0961851117712391**.
- `matches`: Matches Pod E w1 edits best_R2 −.012314902274765949,Rphi.6582381080606758,D149; Pod S w5 edits −.012314902274761064,Rphi.6582381080606803,RJ−.05320755704879776,Rfull−.09618511177123956; Pod E w2 verify_neg/swap analysis. My independent enumeration gives R2−.01231490227476506.
- `meaning`: Second genuine R2<0 valid crystal via single-entry edit; Rphi positive .658238>0; H−L1.176138541482>0. Refutes R2 positivity again; not Θ/H−L counterexample.
- `w5_contradiction`: Pod S w5 edits conclusion text says 'All positive; no negative' while the same record reports best_R2−.012314902274761 and my/other checks confirm negative; that conclusion sentence is a stale/template ERROR—do not rely; values negative.

**Exact checks/outcomes:**
- K_edit rank4,bad0/2401,D149,Ea3.931516899692,target2.315123286149,Cfull.108724494008
- independent R2−.012314902274765,Rphi+.658238108060677,RJ−.053207557048799,Rfull−.096185111771239
- matches Pod E w1/Pod S w5 values; w5 'All positive;no negative' conclusion contradicts its own best_R2; flagged; R2 positivity refuted;Rphi/H−L positive

**Verdict:** REFUTED R2 POSITIVITY / VALID COUNTEREXAMPLE: edit row3 col7=5 rank4 hitting D149 crystal R2=−.0123149022748<0,Rphi+.658238; H−L positive; w5 'all positive' text stale/contradictory
**Proof gaps:** Rphi positive;no all-n proof;no H−L/Θ counterexample;w5 conclusion text error flagged
**Prior art:** n12 single-entry edit/D-trie standard;internal Phase46
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/n12_d171_search.json; .../pod_s_spectral/w5_phase46_audit/README.md; outputs/independent_n12_candidates.json

## P46-SEARCH-COVERAGE — VALID SEARCH COVERAGE: exhaustive swaps/edits find two genuine R2<0 witnesses; Rphi never negative; best Rphi .595788 > prior .573899; w5 edits conclusion stale; no Rphi/Θ counterexample/proof

**Pod:** Pod E w1/w2/w4/w5, Pod S w1/w2/w4/w5, Pod V + my audit  
**Claim:** Exhaustive swaps/single edits around D171; minima/coverage; Rphi record and solver artifacts.

**Checks:**
- `swaps`: All66 swaps of D171 K: best R2 swap[6,11] order[0,1,2,3,4,5,11,7,8,9,10,6] R2−.0916543248881605,Rphi.631184166760447; best Rphi swap[4,6] order[0,1,2,3,6,5,4,7,8,9,10,11],K rows[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,5,0,0,0,0,1,2,3]],D171,R2.082276316423264,Rphi.595788038084921,RJ−.003073381449728,Rfull−.200704186986727; Rphi best .595788 > prior n12 Rphi best .573899143626, still positive.
- `edits`: All288 single-entry changes (4x12x6): rank_fail0,hitting_fail206,feasible/hitting82. best R2 edit[3,7]:0→5 (K above) D149 R2−.012314902274765,Rphi.658238108060677; second negative witness. best Rphi edit[1,2]:4→3 D171 R2.013283064285296,Rphi.638258822395041 (=base) no Rphi improvement; Pod E w1/w5 values agree. Pod S w1 exhaustive_edits output present; Pod S w2 local/search run output present; Pod E w2 local search big output present; Pod E w4 log covers swaps after initial crash fixed; D171_search.json0 bytes at our poll but log values valid.
- `scope`: All66 swaps/all288 edits exhaustive around D171; both yield genuine R2<0 witnesses (swap6,11; edit3,7=5); Rphi remains >0 everywhere (.595788 best with R2positive .082276; negative witnesses Rphi .631184/.658238); Rphi best .595788 > prior .573899; no Rphi≤0; no proof Θ/no all-n. w5 edits conclusion 'All positive;no negative' contradicts its own best_R2 negative—flag stale text.

**Exact checks/outcomes:**
- all66 swaps: bestR2 swap[6,11]−.091654324888,Rphi.631184;bestRphi swap[4,6] R2.082276316423,Rphi.595788038085,RJ−.00307338145,Rfull−.200704186987
- all288 edits:rankfail0,hittingfail206,feasible82;bestR2 edit[3,7]→5 D149 R2−.012314902274765,Rphi.658238108061;bestRphi edit[1,2]→3 R2.013283064285,Rphi.638258822395 no improvement
- Rphi stays positive .595788 best>.573899 prior;R2<0 two witnesses;w5 edits conclusion all positive stale flagged;w4 initial crash fixed/JSON0 bytes poll;no Rphi≤0/no proof/Θ

**Verdict:** VALID SEARCH COVERAGE: exhaustive swaps/edits find two genuine R2<0 witnesses; Rphi never negative; best Rphi .595788 > prior .573899; w5 edits conclusion stale; no Rphi/Θ counterexample/proof
**Proof gaps:** Rphi positivity unproved all-n;bestRphi .595788>.573899;no global K search;noΘ
**Prior art:** n12 trie/local search/SA standard;internal Phase46
**Receipts:** .../pod_s_spectral/w1_D171_local/outputs/01_exhaustive_edits.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_local_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/D171_search.log

## P46-THEORY-IMPLICATIONS — VALID THEORY: negative R2 mechanism verified; R2 positivity refuted; Rphi/H−L remain positive on witnesses; Rphi only live entropy target, no all-n proof/Θ

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** D171 order/edit structure and implications of negative R2 witnesses.

**Checks:**
- `theory`: Coordinate permutation preserves D size/weights multiset,Ea,target,Cfull,Rfull; only sequential order changes EC_i and E[−ln C_i]. Swapping cols6,11 reorders D prefixes so EC levels7,8 drop from1,1 to .814984,.814480 while earlier EC unchanged; Eneg2.339236<target2.430890 giving R2−.091654. Single-entry edit D171→D149 changes weights/Ea/target too; gives R2−.012315. R2 is not universally nonnegative; R2 positivity conjecture REFUTED. Rphi computed via entropy envelope remains positive .631184/.658238 on the negative-R2 witnesses; R_J,Rfull already refuted; H−L=ln2401−12lnθ=1.176138541482 positive. Thus R2 cannot serve as positive lower bound to H−L; Rphi remains solely live entropy target among those tested (if uniform positive).
- `consequences`: Supports no Θ(C7) lower bound improvement; contradicts any claim R2≥0 for all P12/crystals; no contradiction to corridor Θ≥3.25884 or H−L positive; no Θ counterexample; no proof Rphi>0 all n.
- `scope`: exact numeric witnesses+order mechanism; no all-n Rphi proof; noΘ.

**Exact checks/outcomes:**
- permutation preserves D/Ea/target/Cfull/Rfull; EC levels7,8 drop to .814984/.814480 making Eneg<target; R2−.091654
- single-entry edit changes D171→D149,Ea3.9315169,target2.3151233,R2−.012315; R2 positivity REFUTED
- Rphi+.631184/.658238 positive;H−L1.1761385 positive;R2 no longer live positive bound; Rphi remains live unproved;noΘ counterexample/proof

**Verdict:** VALID THEORY: negative R2 mechanism verified; R2 positivity refuted; Rphi/H−L remain positive on witnesses; Rphi only live entropy target, no all-n proof/Θ
**Proof gaps:** no Rphi all-n proof;no Θ bound; no global K classification;noΘ
**Prior art:** sequential collision order/trie/Jensen gap standard;internal Phase46
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_D171_theory.json; .../pod_s_spectral/w3_structure/outputs/01_d171_structure.json

## P46-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; R2 positivity refuted; Rphi still unproved positive; corridor/Θ open

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; updated R2/Rphi status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `status`: R_J/Rfull positivity refuted P6–P21; R2 POSITIVITY NOW REFUTED at n12 by two genuine crystals: swap6,11 R2−.0916543248881605,Rphi+.631184166760447; edit3,7=5 R2−.012314902274765,Rphi+.658238108060677; both H−L1.176138541482 positive. R2 no longer a live positive lower-bound candidate; Rphi remains positive at negative-R2 witnesses (.631184/.658238) and best tested n12 Rphi .573899143626; n9 Rphi .429682791149; n9 R2 .006290758767 still lowest positive tested but route R2 positivity dead. n21 bestR2.050201623218,Rphi1.011856245252;n18;n15;n6a;P5 product. Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 was for R2 bound; R2 refuted does not refute G3 validity at n9 but removes its significance as general positive target. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2 positivity REFUTED n12 two genuine negative witnesses; Rphi positive .631184/.658238 on them; best n12 Rphi .573899143626/n9 .429682791149; H−L positive;c_H stands;noΘ counterexample/proof;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; R2 positivity refuted; Rphi still unproved positive; corridor/Θ open
**Proof gaps:** theta-tightness/all-n rate open;no Rphi all-n proof;no Θ proof/counterexample;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46 refutation
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE45_SYNTHESIS.md

## P46-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: n12 D-trie, coordinate permutation/order collision, single-entry edits, SA/tabu/hillclimb standard; R2/φ envelope definitions standard;internal Phase46;no external prior hit.
- `hygiene`: Roots E/S absent our poll. No pycache phase46 from me;no npy from me;no Pod T. Pod E w4 initial crash ValueError matmul dims(4 vs3) fixed; D171_search.json0 bytes at our poll but log values valid. Pod E w1 n12_d171_search.json valid; Pod E w2 verify_neg confirms negative swap; Pod S w5 report computes R2−.09165432488815428 swap and edits best_R2−.012314902274761 but its edits conclusion text 'All positive; no negative' is internally contradictory/stale—flag; values negative. Pod S w5 README maybe early stale; report headings include negative R2 FOUND for swaps. Pod S w1 exhaustive edits/w2 local present; w3 theory. Our independent scripts verify_n12_candidates.py reproduce both negative-R2 witnesses to e−14 (and later baseline D171 .013283064285296). No Rphi≤0; Rphi positive .631184/.658238; no Θ counterexample/proof. n12 R2 positivity dead; n9 Rphi remains best .429682791149;n12 Rphi best .573899143626.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w4 crash fixed/JSON0 bytes poll;w5 edits all-positive conclusion contradicts best_R2 negative—flag
- R2 negative genuine;Rphi positive;H−L positive;no Θ counterexample/proof;no all-n

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase46.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "r2_counterexample_exists": true,
 "answer": "MAJOR: NO complete proof for Theta(C7); NO Theta/C7 entropy-gap counterexample, but GENUINE R2\u22640 COUNTEREXAMPLES FOUND AND INDEPENDENTLY VERIFIED at n12, refuting R2 positivity as a lower-bound route. Corridor unchanged3.258840745<=Theta(C7)<=3.317667207;Theta(C7) open; R_phi remains positive on all tested incl negative-R2 witnesses; H\u2212L positive. Witness A swap[6,11] of D171 n9? n12 K: K_swap rows[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]];rank4,2400/2401 hit bad0,D171,Z3.241831803465,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,EC[.610108659401,.736183350345,.556482508802,.877068779215,.858232830971,.821753512865,.814984284600,.814480015128,1,1,1,1]; **R2=\u2212.0916543248881605**,Rphi=.6311841667604474,RJ=\u2212.1542203261344257,Rfull=\u2212.200704186986727; independently my enumeration+Pod E w1/w2/w4+Pod S w5 agree to e\u221213. Witness B single-entry edit row3 col7 0\u21925 on D171 K: rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]];rank4,bad0/2401,D149,Z3.241831803465,Ea3.93151689969175,target2.315123286148564,Cfull.108724494008195,EC[.619099591118,.755359142063,.568525442647,.896602162471,.807790870229,.745963071261,.725074309340,1,1,1,1,1]; **R2=\u2212.0123149022747651**,Rphi=.6582381080606767,RJ\u2212.053207557048799,Rfull\u2212.0961851117712391; matches Pod E w1/Pod S w5 values; Pod S w5 edits text 'All positive;no negative' contradicts its own best_R2 negative\u2014flag stale. Both witnesses H\u2212L=ln2401\u221212ln\u03b8=1.176138541482 positive. R2 is NOT universally positive; cannot certify H\u2212L/\u0398. R_phi positive .631184/.658238; best tested n12 Rphi remains .573899143626; n9 Rphi .429682791149; n21 minRphi1.011856245252. All66 swaps/all288 edits around D171: swaps bestR2 swap6,11 negative; bestRphi swap4,6 R2.082276316423,Rphi.595788038085>prior .573899; edits rankfail0,hittingfail206,feasible82,bestR2 edit3,7=5 negative,bestRphi edit1,2=3 R2.013283064285,Rphi.638258822395 no improvement. No Rphi\u22640; no Rphi counterexample; no complete proof \u0398. alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent poll;no pycache from me.",
 "key_findings": [
  "GENUINE R2\u22640 COUNTEREXAMPLE A: swap[6,11] rank4 bad0/2401,D171,Ea4.128111492897,target2.430890490582,Cfull.107508399069,EC levels7/8 .814984/.814480, R2=\u2212.0916543248881605,Rphi+.631184166760447,RJ\u2212.154220326134426,Rfull\u2212.200704186986727; independently verified mine+Pod E w1/w2/w4+Pod S w5",
  "GENUINE R2\u22640 COUNTEREXAMPLE B: edit row3 col7=5 rank4 bad0,D149,Ea3.931516899692,target2.315123286149,Cfull.108724494008,R2=\u2212.012314902274765,Rphi+.658238108060677,RJ\u2212.053207557049,Rfull\u2212.096185111771; matches Pod E w1/Pod S w5; w5 edits 'all positive;no negative' contradictory stale",
  "R2 positivity REFUTED; R2 cannot be positive lower bound; both witnesses H\u2212L1.176138541482 positive;Rphi positive .631184/.658238; not \u0398/H\u2212L counterexample; Rphi remains live unproved; best n12 Rphi .573899143626, n9 .429682791149",
  "search: all66 swaps/all288 edits exhaustive around D171 (rankfail0,hittingfail206,feasible82); bestRphi swap4,6 .595788038085,R2.082276316423; edit1,2=3 Rphi.638258822395; no Rphi\u22640; no Rphi improvement below prior .573899",
  "no complete \u0398 proof; no \u0398/C7 entropy-gap counterexample; corridor unchanged;alphaC74 only[108,112]never108 upper;alphaQH2=21;theta open;no Pod T;roots absent poll;no pycache;w4 initial crash fixed/JSON0 bytes poll"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase46.txt",
  "outputs/independent_n12_candidates.json",
  "scripts/verify_n12_candidates.py"
 ]
}
```
