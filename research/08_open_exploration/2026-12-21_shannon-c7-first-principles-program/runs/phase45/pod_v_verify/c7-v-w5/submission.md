# c7-v-w5 Phase-45 submission — original n12 D149 witness verified; swap3,4 cuts R₂ to .019390791; refined edit[3,6]=5 D171 independently verified new n12 R₂ .013283064285 (still above n9 .006290759 by .006992306, Rφ>prior .573899); best n12 Rφ remains .573899143626; no R₂/Rφ≤0; no global proof/Θ; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Original n12 nonproduct D149 witness verified rank4 pivots[0,1,6,9],hitting2400/2400 bad0,D149,Z3.241831803465,Ea3.843092805525,target2.263053643645,Cfull.111023022267,R2.040428933614828,Rphi.661998980404619,RJ−.003234735523714,Rfull−.065035952278428 (Pod V w4/w5/Pod S w2/Pod E w2/w3/w4 agree). All66 single swaps: swap[3,4] K row0[4,5,0,5,2,1,1,3,4,4,0,0],D149,rank4,bad0, Ea/target/Cfull unchanged, R2=.0193907911701241,Rphi=.647015195134,RJ−.0209309321666895,Rfull−.065035952278428 (all workers agree); swap[3,6] minRphi R2.108498900121,Rphi.613381447428; hill Rphi order[0,1,2,5,6,4,3,7,8,9,10,11] R2.164495308787,Rphi.597010947; Pod E w2 2200 evals SA/random no lower R2 than .019390791; minRphi .597010947 > prior n12 best .573899143626. FURTHER REFINED NEW n12 R2 BEST: Pod S w2 edit[3,6]=5 on swapped K → K rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]; my independent enumeration F7^4/all3^12: rank4,2401 codewords bad0,D171,Z3.2418318034649185,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,EC[.610108659401232,.736183350345036,.556482508801599,.877068779215374,.858232830971478,.821753512865365,.653111651334341,1,1,1,.924794924653617,1], R2=.013283064285295687,Rphi=.6382588223950365,RJ−.05982171105843648,Rfull−.20070418698672698; matches Pod S w2 .013283064285307/.638258822404 to e−12. New n12 R2 min .0132830642853 < old .040428933615/2a .043910864451, but STILL ABOVE n9 .006290758767 by .006992305518 (≈2.11×); Rphi .638258822 > prior n12 Rphi best .573899143626 and n9 .429682791149. Best n12 Rphi remains .573899143626 (Pod S w2 final bestRphi D149,R2.089007499543,Rphi.602250733694>.573899). No R2/Rphi≤0; no drop below n9; no Theta counterexample; no global order proof. Pod E w1 n12_order_opt.json truncated/invalid JSON at poll flagged; w5 PASS covers initial/permutation, refine verified independently by us + Pod S w2 final witnesses; Pod V w4 audit did not include refine. No pycache phase45 from me; no npy from me; no Pod T; alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open.


## P45-WITNESS-VERIFIED — VALID WITNESS: original n12 D149 rank4 hitting witness and R2/Rphi values independently verified; beats semigroup 2a but far above n9; no Theta counterexample

**Pod:** Pod V w4/w5, Pod S w2/w3, Pod E w2/w3/w4, Pod V + my audit  
**Claim:** Original n12 non-product D149 witness K rank/hitting/D/R2/Rphi verified.

**Checks:**
- `K`: K12 rows[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]; rank4 pivots[0,1,6,9]; hitting size2401 nonzero2400 bad0; D149; Z3.2418318034649185; weight_hist{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}.
- `values`: Ea3.843092805524691,target2.2630536436452333,Cfull.1110230222668016,Eneg2.3034825772600613,Ephi2.9250526240498527,EC[.62379264851113,.76023805065139,.570762776482318,.82881184207524,.917331229675988,.821129504015222,.617637757783282,1,1,1,1,1]; R2=.04042893361482802,Rphi=.6619989804046194,RJ−.003234735523713894,Rfull−.06503595227842807. Pod V w4/w5 independent,Pod S w2,Pod E w2/w3/w4 agree≤~e−12; Pod S w2 run base R2.040428933614834,Rphi.661998980411; Pod V w4 original same.
- `meaning`: Genuine nonproduct n12 witness beats 2a .04391086445 in R2 by .00348193; still far above n9 .006290758767; Rphi>.pending prior n12 best .573899; no Theta counterexample/no≤0.
- `scope`: witness valid; Rfull negative allowed relaxation only; no proof/Θ.

**Exact checks/outcomes:**
- K rank4,bad0/2400,D149,Z3.241831803465;R2.040428933614828,Rphi.661998980404619,RJ−.003234735523714,Rfull−.065035952278428
- Ea3.843092805525,target2.263053643645,Cfull.111023022267,EC list;Pod V w4/w5/Pod S w2/Pod E w2/w3/w4 agree
- beats 2a by.00348193;far above n9;no≤0/no counterexample

**Verdict:** VALID WITNESS: original n12 D149 rank4 hitting witness and R2/Rphi values independently verified; beats semigroup 2a but far above n9; no Theta counterexample
**Proof gaps:** witness only;Rfull negative allowed;no global bound;noΘ
**Prior art:** n12 D-trie/conditional trie standard; internal Phase45
**Receipts:** .../pod_v_verify/lead/outputs/n12_nonproduct_witness_reaudit.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_order_search.json

## P45-PERM-SWAP-HILL — VALID NUMERIC/ORDER OPT: all66 swaps/hill/SA find new n12 witness-order R2 .019390791 (swap3,4) vs old .040428934; best Rphi .597010947>prior .573899; far above n9; no counterexample

**Pod:** Pod E w2/w4/w5, Pod S w2, Pod V w4 + my audit  
**Claim:** Coordinate-permutation order optimization on original D149 witness: all66 swaps, hillclimb, SA/random.

**Checks:**
- `swaps`: All66 single swaps of original K: min_R2 swap[3,4] perm[0,1,2,4,3,5,6,7,8,9,10,11],K swapped rows row0[4,5,0,5,2,1,1,3,4,4,0,0],other rows same; rank4,hit True bad0,D149,Z3.241831803465,Ea3.843092805525,target2.263053643645,Cfull.111023022267; R2=.0193907911701241,Rphi=.647015195134226,RJ−.0209309321666895,Rfull−.065035952278428. Pod E w2 .019390791170124544/.6470151951342258; Pod S w2 .019390791170133426/.6470151951431364; Pod E w4 .0193907911701241/.647015185294742; Pod V w4 .0193907911701241/.6470151951342253 agree. min_Rphi swap[3,6] perm[0,1,2,6,4,5,3,7,8,9,10,11]: R2=.108498900120924,Rphi=.613381437983576,RJ.06929442961964,Rfull−.065035952278428 (Pod S .61338144744).
- `hill`: Pod E w4 hill R2 gives same swap[3,4] .0193907911701241 in2 iters; hill Rphi order[0,1,2,5,6,4,3,7,8,9,10,11] R2=.16449530878735,Rphi=.597010947054738,RJ.111944386256,Rfull−.065035952278 (Pod V .597010956279). Pod E w2 2200 evaluations incl SA/random restarts: no R2 below .019390791170124544; random best R2 .065439219400; min_Rphi summary hill .597010947>prior n12 Rphi .573899143626. Pod S w2 perm scans match.
- `scope`: order permutations preserve hitting/rank/D multiset and reduce original witness R2 .040428934→.019390791 (new best for this fixed D149 K) but not below n9 .006290759; Rphi best .597010947 > prior n12 best .573899143626; no R2/Rphi≤0; no proof optimal order.

**Exact checks/outcomes:**
- all66 swaps minR2 swap[3,4] .0193907911701241,Rphi.647015195134,K swapped row0[4,5,0,5,2,1,1,3,4,4,0,0],D149 rank4 bad0;Pod E w2/w4/Pod S w2/Pod V w4 agree
- bestRphi swap[3,6] .613381438,R2.1084989;hill Rphi .597010947,R2.164495309;hill R2 same swap .019390791 in2 steps
- 2200 evals SA/random no R2 below.019390791;minRphi.59701>prior n12 .573899;no≤0

**Verdict:** VALID NUMERIC/ORDER OPT: all66 swaps/hill/SA find new n12 witness-order R2 .019390791 (swap3,4) vs old .040428934; best Rphi .597010947>prior .573899; far above n9; no counterexample
**Proof gaps:** fixed D149 K order search;SA random not exhaustive;no global order proof;no all-n;noΘ
**Prior art:** coordinate permutation/trie evaluator standard; internal Phase45
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_order_search.json; .../pod_v_verify/c7-v-w4/outputs/audit_n12_order.out

## P45-REFINED-R2-NEW-BEST — VALID NEW BEST R2 (independent): refined D171 K n12 R2 .0132830642853 new n12 minimum, matches Pod S w2; still above n9 by .0069923; Rphi .638259 above prior n12 best; no R2/Rphi≤0 no Theta counterexample

**Pod:** Pod S w2 refine + my independent audit  
**Claim:** Single-entry edit [3,6]=5 on swapped K: D171 new n12 R2 .0132830642853, independent recomputation.

**Checks:**
- `K`: Refined K rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]] (start swapped swap3,4 then edit row3 col6=5). My independent enumeration over all F7^4 coefficients and all3^12 offsets: rank4,num_codewords2401,hitting_bad0,D_size171,Z3.2418318034649185,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,EC[.610108659401232,.736183350345036,.556482508801599,.877068779215374,.858232830971478,.821753512865365,.653111651334341,1,1,1,.924794924653617,1]; **R2=.013283064285295687,Rphi=.6382588223950365,RJ−.05982171105843648,Rfull−.20070418698672698**. weight_hist{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}.
- `matches`: Pod S w2 refine/final witnesses: D171,R2=.013283064285307233,Rphi=.638258822403627,RJ−.059821711058423155,Rfull−.20070418698672698; my values match to ~e−12. Pod S w2 final witnesses verifies bestR2 hit True bad0 rank4 D171.
- `comparison`: Refined R2 .0132830642853 is LOWER than old n12 best witness .040428933615 and semigroup2a .043910864451; it is the new n12 R2 minimum. Still ABOVE n9 .006290758767102833 by .006992305518193 (≈2.11× n9); Rphi .638258822 > prior n12 Rphi best .573899143626 and n9 .429682791149. Best n12 Rphi remains .573899143626; Pod S w2 final bestRphi K rows[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]] D149,R2.089007499542511,Rphi.602250733694,RJ.036574657736,Rfull−.065035952278; >.573899.
- `scope`: New refined n12 witness genuine/lower R2; no R2/Rphi≤0; no drop below n9; no Theta counterexample; no global proof; Pod V w4 audit only original/swap/hill not refine edit—our independent script verifies refine.

**Exact checks/outcomes:**
- refined K row3[0,0,0,0,0,0,5,0,0,1,2,3]; independent rank4,bad0/2401,D171,Z3.241831803465,Ea4.128111492897,target2.430890490582,Cfull.107508399069
- independent R2=.013283064285295687,Rphi=.6382588223950365,RJ−.059821711058436,Rfull−.200704186986727; matches Pod S w2 .013283064285307/.638258822404 to e−12
- new n12 R2 min < old .040428934/2a;still > n9 .006290759 by .006992306;Rphi .638259>prior .573899; bestRphi .602250734>prior;no≤0/no counterexample/proof

**Verdict:** VALID NEW BEST R2 (independent): refined D171 K n12 R2 .0132830642853 new n12 minimum, matches Pod S w2; still above n9 by .0069923; Rphi .638259 above prior n12 best; no R2/Rphi≤0 no Theta counterexample
**Proof gaps:** single edit search partial;no global proof;Rfull negative allowed;no all-n;noΘ
**Prior art:** n12 trie/sequential collision evaluator standard; internal Phase45 + my independent verify
**Receipts:** .../pod_s_spectral/w2_more_shears/outputs/02_K12_refine.json; .../pod_s_spectral/w2_more_shears/outputs/03_final_witnesses.json; outputs/independent_n12_refine.json; scripts/verify_n12_refine.py

## P45-ORDER-THEORY — VALID THEORY/COVERAGE: order dependence/D invariance verified; new local minima found; no global order lower bound/exhaustive search/proof

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** Permutation action invariance, order dependence, search coverage/limits.

**Checks:**
- `theory`: Coordinate permutation π preserves K rank/hitting and permutes D offsets (same D size/weights) for pure permutation; R2/Rphi/RJ/Rfull depend on sequential order. Single swaps demonstrate: original D149 R2.040428934→swap3,4 D149 same multiset R2.019390791; Rphi .66199898→.647015195. Single-entry edit changes D multiset 149→171 yielding R2 .013283064285. Pod E w3 PrefixSeparating structures/load-bearing prefix; no rearrangement/global optimal-order lower bound.
- `coverage`: All66 swaps exact; hillclimb R2 1-2 steps; hillclimb Rphi 3-4 steps; Pod E w2 2200 evals SA/random/restarts no lower R2 than .019390791; Pod S w2 refine 99 edits on best swap finds edit[3,6]=5 R2 .013283064285; Pod S w2 perm minRphi .613381; bestRphi refined .602250733694; no global permutation/order optimum proof; no exhaustive S12=479M; no search beyond local edits; no R2 below n9 .006290759; no R2/Rphi≤0; no Theta theorem.
- `scope`: valid permutation/edit identities and local numeric minima; no all-order/global proof; noΘ.

**Exact checks/outcomes:**
- coordinate permutation preserves D multiset/rank/hitting but R2/Rphi order-dependent; swap3,4 sameD149 .040428934→.019390791
- single-entry edit changes D149→171 gives .013283064285;all66 swaps/2200 SA/random/99 edits local;no S12 exhaustive/global order bound
- no R2 below n9/no≤0;bestRphi .60225>.prior .573899;no all-n/no proof/Θ

**Verdict:** VALID THEORY/COVERAGE: order dependence/D invariance verified; new local minima found; no global order lower bound/exhaustive search/proof
**Proof gaps:** only local swaps/edits/SA;no S12 exhaustive;no global proof;no all-n;noΘ
**Prior art:** permutation/trie/sequential collision standard;internal Phase45
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_order_theory.json; .../pod_s_spectral/w3_local_theory/outputs/01_witness_structure.json

## P45-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested n3/n4/n5/n6/n9/n12/n15/n18/n21; n12 R2 best updated to .0132830642853 (refined D171 K) below old .040428933615/2a .043910864451; n12 Rphi best remains .573899143626; n9 best R2.006290758767,Rphi.429682791149 unchanged and still tighter; n21 bestR2.050201623218,Rphi1.011856245252;n18 .012581517534;n15 .028246190993;n6 a .021955432225; P5 product .392719957/.584176014; Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested;n12 R2 min updated .013283064285;n12 Rphi best .573899143626 unchanged;n9 minima unchanged;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no global order proof;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE44_SYNTHESIS.md

## P45-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Coordinate permutation order optimization, D-trie/sequential collision evaluator, single-entry K edits, simulated annealing/hillclimb standard;internal Phase45;no external prior hit.
- `hygiene`: Roots E/S absent poll. No pycache phase45 at poll;no npy from me;no Pod T. Pod E w1 outputs/n12_order_opt.json JSONDecodeError at poll line2097 col7 (file26758 bytes, likely truncated/incomplete); do not use w1 JSON; w2/w4 and Pod S w2/Pod V w4 valid. Pod E w5 report PASS covers initial witness and permutation search; refine edit[3,6]=5 (D171,R2.013283064285) was later Pod S w2 refine/final witnesses and independently verified here—not rely solely on w5. Pod E w4 log n12_perm_search matches swaps/hill; Pod S w2 logs ResourceWarnings unclosed files (not value errors). Pod V w4 audit original/swap/hill only, not refine; our independent script fills refine. No R2/Rphi≤0; no global proof; noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w1 JSON invalid/truncated flagged;w5 PASS witness/perm only;refine verified independently
- no global order proof;no all-n;no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase45.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Original n12 nonproduct D149 witness verified rank4 pivots[0,1,6,9],hitting2400/2400 bad0,D149,Z3.241831803465,Ea3.843092805525,target2.263053643645,Cfull.111023022267,R2.040428933614828,Rphi.661998980404619,RJ\u2212.003234735523714,Rfull\u2212.065035952278428 (Pod V w4/w5/Pod S w2/Pod E w2/w3/w4 agree). All66 single swaps: swap[3,4] K row0[4,5,0,5,2,1,1,3,4,4,0,0],D149,rank4,bad0, Ea/target/Cfull unchanged, R2=.0193907911701241,Rphi=.647015195134,RJ\u2212.0209309321666895,Rfull\u2212.065035952278428 (all workers agree); swap[3,6] minRphi R2.108498900121,Rphi.613381447428; hill Rphi order[0,1,2,5,6,4,3,7,8,9,10,11] R2.164495308787,Rphi.597010947; Pod E w2 2200 evals SA/random no lower R2 than .019390791; minRphi .597010947 > prior n12 best .573899143626. FURTHER REFINED NEW n12 R2 BEST: Pod S w2 edit[3,6]=5 on swapped K \u2192 K rows[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]; my independent enumeration F7^4/all3^12: rank4,2401 codewords bad0,D171,Z3.2418318034649185,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,EC[.610108659401232,.736183350345036,.556482508801599,.877068779215374,.858232830971478,.821753512865365,.653111651334341,1,1,1,.924794924653617,1], R2=.013283064285295687,Rphi=.6382588223950365,RJ\u2212.05982171105843648,Rfull\u2212.20070418698672698; matches Pod S w2 .013283064285307/.638258822404 to e\u221212. New n12 R2 min .0132830642853 < old .040428933615/2a .043910864451, but STILL ABOVE n9 .006290758767 by .006992305518 (\u22482.11\u00d7); Rphi .638258822 > prior n12 Rphi best .573899143626 and n9 .429682791149. Best n12 Rphi remains .573899143626 (Pod S w2 final bestRphi D149,R2.089007499543,Rphi.602250733694>.573899). No R2/Rphi\u22640; no drop below n9; no Theta counterexample; no global order proof. Pod E w1 n12_order_opt.json truncated/invalid JSON at poll flagged; w5 PASS covers initial/permutation, refine verified independently by us + Pod S w2 final witnesses; Pod V w4 audit did not include refine. No pycache phase45 from me; no npy from me; no Pod T; alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open.",
 "key_findings": [
  "original D149 witness valid R2.040428933615,Rphi.661998980404619;beats2a but far above n9",
  "all66 swaps swap[3,4] gives R2.0193907911701241,Rphi.647015195134,same D149;bestRphi swap[3,6].613381447;hillRphi.597010947;2200 SA/random no lower R2;minRphi.59701>prior .573899",
  "refined edit[3,6]=5 D171 K independently verified R2.013283064285296,Rphi.638258822395037,RJ\u2212.059821711058436,Rfull\u2212.200704186986727;new n12 R2 min below old .040428934/2a but still above n9 .006290759 by .006992306;Rphi above prior .573899",
  "best n12 Rphi remains .573899143626;Pod S final bestRphi .602250733694>.573899;no R2/Rphi\u22640/no counterexample/no global order proof",
  "w1 n12_order_opt.json invalid/truncated poll flagged;w5 PASS initial/permutation;refine independently verified;no Pod T;no pycache;alphaC74 only[108,112]never108 upper"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase45.txt",
  "outputs/independent_n12_refine.json",
  "scripts/verify_n12_refine.py"
 ]
}
```
