# c7-v-w5 Phase-35 submission — Grassmannian search no drop below n9 minima; support-type envelope exact only via crystal-specific tautology; no R2/Rphi≤0; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n9 best R2 .006290758767102833 and global tested Rphi min .429682791149 unchanged; Grassmannian RREF neighbors/hillclimb/SA/search find no lower R2 or Rphi and no negative. Pod E w1 baseline D39 values; neighbors535 raw unique179 feasible free_entry72/19,pivot_free18/18,col_swap36/36,shear274/76,generator_replace135/30; best neighbor R2=.006290758767103499 same baseline pivot_free_swap; hillclimb steps0. w2 22 seeds1075 evals; best R2 .006290758767103277 n9best,best Rphi .429682791149131 n9Rphimin; SA160 steps no improvement. Pod S w3 84 pivot sets/756 edges degree18; n9bestR2 single-entry84 feasible29 bestR2.135765961 worse; pivot-free18 bestR2 same .006290758767103055 [6,4],bestRphi.483032509>global; n9bestRphi baseR2.261451488,Rphi.429682791; single-entry43 bestR2.254781834,Rphi same .429682791149; pivot-free bestR2.187479226 [1,3],bestRphi.429682791149 unchanged. w4 final3000 proposed/2535 hittingfail/465 evaluated; bestR2 .006290758767102167 vs start .006290758767102389 diff2.2e−16 roundoff; below_baseline_R2 list only start name; bestRphi .429683371984 start n9Rphimin,below_global_Rphi[]; w4 Rphi values offset5.8e−7 from authoritative w2; no real improvement/negative. Support types: four centered types contiguous_triple size3 count9 mass3.811654126534, adjacent_pair size2 count12 mass.616243729185, gap2_pair distance2 size2 count8 mass.371690064521, singleton size1 count156 mass4.20041207976;185 nodes total; prefix-state counts[1,3,7,11,23,23,39,39,39]; unique C values per level[1,2,3,3,1,3,1,1,1]. barG_size sum.027110716433222 residual2.6124e−6,RJ+.006288146333; barG_type sum.027113328866836 residual3.33e−16,RJ+.006290758767103 equals actual R2; but every support-subset-mod-negation actual type has conditional variance0 and single C value, so type envelope uses crystal-specific actual support labels and recovers gap tautologically—not distribution-free/all-n proof. Finite-state/KKT analysis: type alone insufficient (same type C1 vs1/3); need probability vector/subtree polynomials; finite per fixed n but coefficients unbounded across n, product states multiply, shears7^10, KKT strata exponential; no uniform certificate. No R2/Rphi≤0; no proof; noΘ; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent poll.


## P35-GRASSMANN-SEARCH — VALID NEGATIVE/NUMERIC: extensive local/SA search finds no R2 below +.006290758767 or Rphi below +.429682791149; no R2/Rphi counterexample; tiny w4 R2 difference roundoff; no proof

**Pod:** Pod E w1/w2/w3/w4, Pod S w2/w3/w4/w5, Pod V + my audit  
**Claim:** Grassmannian RREF/Grassmannian local/SA search over n9 3D hitting K optimizing R2/Rphi; any drop below .006290758767/.429682791149 or ≤0.

**Checks:**
- `w1`: Pod E w1 canonical RREF baseline same space rows[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]],pivots[0,1,6],D39,R2.0062907587671035,Rphi.516431574789007,RJ−.020822570099732. Baseline neighbors535 raw unique,179 feasible by category free_entry72/19,pivot_free_swap18/18,col_swap36/36,shear274/76,generator_replace135/30. best_R2 neighbor .006290758767103499 same baseline (pivot_free_swap),best_R2_phi? Rphi .516431574789; hillclimb R2 steps0 same; wall4.475s.
- `w2`: Pod E w2 22 seeds,1075 evals; hillclimb4,SA4 (160 steps each). baseline_best R2 .006290758767103277 n9best, Rphi .429682791149131 n9Rphimin,RJ−.020822570099734 n9best,Rfull−.204708068915 sa. best_overall R2 same .006290758767103277 n9best rows, Rphi same .429682791149131 n9Rphimin rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],RJ same,Rfull−.204708 sa point; no lower R2/Rphi,no negative.
- `w3`: Pod S w3 finite geometry:84 pivot sets,756 edges,all degrees18; r free-entry hist0..18 sum7^r=1945063360640100. n9bestR2 piv[0,1,6] r14 baseR2.006290759,Rphi.516431575,D39; single-entry84 feasible29 bestR2.135765961311959 (worse),bestRphi.499167696583; pivot-free swaps18 bestR2 .006290758767103055 [6,4] equal baseline, bestRphi.483032509514 [6,3]. n9bestRphi piv[0,1,6] r14 baseR2.261451488,Rphi.429682791,D41; single-entry84 feasible43 bestR2.254781834195,bestRphi.429682791149 unchanged; pivot-free swaps18 bestR2.187479226121 [1,3], bestRphi.429682791149 unchanged [6,4]. No R2 below baseline, no Rphi below global .429682791149.
- `w4`: Pod E w4 final run3000 proposed,2535 hittingfail,465 evaluated; bestR2=.006290758767102167 at rows[[1,0,1,2,4,0,2,4,1],[0,1,2,3,2,0,0,2,5],[0,0,0,0,0,1,5,3,0]] D39; start .006290758767102389 difference2.2e−16 numerical tolerance, not real drop; below_baseline_R2 only n9best_R2 start,name. bestRphi=.429683371984076 at n9Rphimin start rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] D41; below_global_Rphi[],negative_R2[],negative_Rphi[]. w4 Rphi evaluator base .429683371984 differs authoritative .429682791149 by5.8e−7; only baseline/no lower, so not a claimed improvement. From n9best Rphi start .516431574747 best .444148282237 >global; from Rphibest untouched. w4 initial crash ValueError matmul dims fixed.
- `combined`: No tested Grassmannian neighbor/hillclimb/SA/search yields R2 below authoritative .006290758767 or Rphi below .429682791149; no R2/Rphi≤0. w4 tiny2e−16 R2 is roundoff/start equality; w4 Rphi absolute scale offset~6e−7 unreliable for sub-1e−6 claims but no lower claimed. Search nonexhaustive/no proof/Θ.

**Exact checks/outcomes:**
- w1 neighbors535 raw/179 feasible; best neighbor R2 baseline; hillclimb steps0
- w2 1075 evals22 seeds; best R2 baseline .006290758767103277,Rphi .429682791149131; no lower
- w3 single-entry/pivot-free no R2 lower; Rphibest unchanged .429682791149; w4 3000 proposed/465 evaluated bestR2 same baseline within2e−16, bestRphi start no below global; no negative; w4 Rphi offset~6e−7 flagged
- no R2 drop/no Rphi drop/no R2/Rphi≤0; nonexhaustive/no proof

**Verdict:** VALID NEGATIVE/NUMERIC: extensive local/SA search finds no R2 below +.006290758767 or Rphi below +.429682791149; no R2/Rphi counterexample; tiny w4 R2 difference roundoff; no proof
**Proof gaps:** searches nonexhaustive; w4 Rphi small numerical discrepancy; no global/local-optimality proof; noΘ
**Prior art:** Grassmannian RREF neighbor/SA/trie DP standard; internal Phase35
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/grassmann_n9.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_grassmann_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/grassmann_search.json; .../pod_s_spectral/w3_finite_state_theory/outputs/01_finite_state.json

## P35-SUPPORT-TYPES — VALID EXTRACTION + OVERCLAIM QUALIFICATION: barG_type equals actual gap to3e−16 because each actual support type has variance0/single C; crystal-specific tautological numeric baseline certificate, not distribution-free/all-n proof

**Pod:** Pod S w1/w2/w4/w5, Pod E w2, Pod V + my audit  
**Claim:** n9 support-type extraction and type-conditioned barG certificate claims.

**Checks:**
- `types`: Pod S w1 support-node extraction185 nodes across9 levels; actual support types up to translation/reflection: contiguous_triple size3, adjacent_pair size2, gap2_pair size2,distance2 endpoints, singleton size1. Global type counts/masses: contiguous_triple count9 mass3.81165412653436; gap2_pair count8 mass.371690064521; singleton count156 mass4.200412079760; adjacent_pair count12 mass.616243729185 (total count185,mass9 across levels). Prefix-state counts[1,3,7,11,23,23,39,39,39]; unique C values per level[1,2,3,3,1,3,1,1,1]; max support3, level4/6/7/8 deterministic1. w1 validates EC/μ/var/kappa3 exact baseline.
- `envelope`: Pod S w2 size envelope sum_barG_size=.027110716433221993 residual2.6124e−6 vs actual gap sum.027113328866836428; RJ+barG_size=.00628814633349. Type envelope sum_barG_type=.027113328866836095 residual3.33e−16; RJ+barG_type=.006290758767103888 equals actual R2 .006290758767103055 to8.3e−16. w4 support-type independent sum_barG_type=.027113328866835373 residual~3e−16,RJ+barG_type=.006290758767102278; baseline_types4; known checks direct n18 .012581517534,n15 .028246190993,n12Kstar .043910864.
- `interpretation`: Type envelope closes residual only because every support-subset-mod-negation type at every level has conditional variance0 and a single C value at baseline; it conditions on actual crystal-specific support pattern/type labels, effectively recovers each node's actual distribution/gap. That is overfit tautological relative to uniform/all-n proof; type masses/moments/counts are crystal-specific; no distribution-free envelope, no interval/rational cert. Numeric baseline c0 .0006989731963447839 equals R2/9; c_type .0006989731963448764; c_size .0006986829259433095. No R2/Rphi counterexample.

**Exact checks/outcomes:**
- 4 support types: contiguous_triple count9 mass3.811654,adjacent_pair12 mass.616244,gap2_pair8 mass.371690,singleton156 mass4.200412;185 nodes
- barG_size sum.027110716433 residual2.6124e−6;barG_type sum.027113328866836 residual3.33e−16 equals actual gap/R2; type variance0 single C value every level
- type envelope uses actual crystal-specific support-pattern labels → tautological/overfit; no distribution-free/all-n proof; numeric only

**Verdict:** VALID EXTRACTION + OVERCLAIM QUALIFICATION: barG_type equals actual gap to3e−16 because each actual support type has variance0/single C; crystal-specific tautological numeric baseline certificate, not distribution-free/all-n proof
**Proof gaps:** no distribution-free bound; type labels/masses crystal-specific; no interval cert; no all-n proof; no counterexample R2
**Prior art:** support-pattern classification/trie standard; internal Phase35
**Receipts:** .../pod_s_spectral/w1_n9_support_states/outputs/01_support_nodes.json; .../pod_s_spectral/w2_type_envelope/outputs/02_summary.json; .../pod_s_spectral/w4_products_types/outputs/01_support_types.json

## P35-FINITE-STATE-THEORY — VALID NEGATIVE/OBSTRUCTION: finite-state abstraction does not close all-n positivity; state/probability complexity grows; KKT strata exponential; no proof/counterexample to R2

**Pod:** Pod S w3, Pod E w3 + my audit  
**Claim:** Finite-state abstraction/KKT support stratification route to all-n R2 positivity.

**Checks:**
- `theory`: Conditional next-symbol probabilities P_i(σ|u)=W_{u,σ}/W_u; C_i(u)=ΣP²; support S_i(u)⊆{−1,0,1} size≤3, up to translation/reflection only4 centered support types:{0}, adjacent pair, distance2 endpoints, full triple. But type alone does not determine C_i: same type can carry different probabilities; need normalized probability vector/subtree weight polynomials. State counts prefix[1,3,7,11,23,23,39,39,39]; unique C per level[1,2,3,3,1,3,1,1,1]; max support3. Finite per fixed n because u1 algebraic root and subtree weights integer polynomials degree≤suffix,coeff sum≤#D≤3^m; crude bound≤(3^m+1)^{m+1}; across n,m coefficients unbounded → no uniform finite automaton.
- `growth`: Products K_{n+m}: D product and state pairs multiply; block-junction transition product of block states; state set multiplicative in blocks. Shears at n18 7^{5·2}=7^10 distinct variants each may new subtree weights; known supports p1:5,p2:21,H:49,p1³:125,p1⊗p2:105,p_outer:16807,H×H:2401,n9:117649,n12:7^8,n18:7^12. KKT strata indexed active zeros up to2^{7^n},observed supports5..7^12; KKT active zeros don't fix conditional probabilities/C_i; no uniform closure.
- `scope`: No uniform finite-state/KKT/all-n R2 positivity certificate; no analytic obstruction to negative; numerical search only; noΘ.

**Exact checks/outcomes:**
- support types4 but same type C=1 or1/3; need probability vector/subtree weights; prefix nodes/unique C vary
- finite per fixed n but coefficients unbounded across n; products state multiply; shears7^10; KKT strata exponential
- no uniform finite-state/KKT certificate; no all-n proof; noΘ

**Verdict:** VALID NEGATIVE/OBSTRUCTION: finite-state abstraction does not close all-n positivity; state/probability complexity grows; KKT strata exponential; no proof/counterexample to R2
**Proof gaps:** no uniform finite-state/KKT theorem; crystal-specific; no interval/all-n cert;noΘ
**Prior art:** finite-state/KKT support stratification standard; internal Phase35
**Receipts:** .../pod_s_spectral/w3_finite_state_theory/README.md; .../pod_e_entropy/members/c7-e-w3/outputs/01_grassmann_geometry.json

## P35-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P18;R2/Rphi positive tested incl n18;n9 bestR2 .006290758767 and global Rphi min .429682791149 unchanged;support-type type envelope tautological numeric baseline only;G3 rigorous local n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 Phase33 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl n18;n9 minima unchanged;type envelope crystal-specific;Phase33 G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE34_SYNTHESIS.md

## P35-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Grassmannian RREF neighbor/SA search, hitting subspace/D-trie, support-pattern stratification, finite-state/KKT analysis standard; internal Phase35; no new external prior hit.
- `hygiene`: Pod E w4 initial crash ValueError matmul dims B.T size9 vs dim3; fixed/rerun final465 evaluated,3000 proposed,2535 hittingfail. w4 bestR2 .006290758767102167 vs start .006290758767102389 diff2.2e−16 only roundoff; below_baseline_R2 list contains start name only; w4 Rphi values offset~5.8e−7 vs authoritative w2 .429682791149131 (w4 best .429683371984 start; no below_global_Rphi). Pod S w2 type envelope finding barG_type actual gap residual3e−16 because every actual support type has variance0/single C; crystal-specific tautology not uniform proof. Pod S w2 README absent at poll but summary present; w1/w3/w4 outputs present. Pod E w1 baseline RREF rows differ but same space metrics; Pod E w2 full search1075 evals; Pod S w3 local single-entry first moves worsen R2, pivot-free equal; no lower. Root E/S absent poll; no Pod T; binary npys prior flagged;no npy from me;no pycache.

**Exact checks/outcomes:**
- prior standard/internal;w4 crash fixed/tiny roundoff/below list start;w4 Rphi offset5.8e−7;type envelope tautology;roots absent poll
- no R2/Rphi≤0;no drop below n9;no lower Rphi;no all-n proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase35.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n9 best R2 .006290758767102833 and global tested Rphi min .429682791149 unchanged; Grassmannian RREF neighbors/hillclimb/SA/search find no lower R2 or Rphi and no negative. Pod E w1 baseline D39 values; neighbors535 raw unique179 feasible free_entry72/19,pivot_free18/18,col_swap36/36,shear274/76,generator_replace135/30; best neighbor R2=.006290758767103499 same baseline pivot_free_swap; hillclimb steps0. w2 22 seeds1075 evals; best R2 .006290758767103277 n9best,best Rphi .429682791149131 n9Rphimin; SA160 steps no improvement. Pod S w3 84 pivot sets/756 edges degree18; n9bestR2 single-entry84 feasible29 bestR2.135765961 worse; pivot-free18 bestR2 same .006290758767103055 [6,4],bestRphi.483032509>global; n9bestRphi baseR2.261451488,Rphi.429682791; single-entry43 bestR2.254781834,Rphi same .429682791149; pivot-free bestR2.187479226 [1,3],bestRphi.429682791149 unchanged. w4 final3000 proposed/2535 hittingfail/465 evaluated; bestR2 .006290758767102167 vs start .006290758767102389 diff2.2e\u221216 roundoff; below_baseline_R2 list only start name; bestRphi .429683371984 start n9Rphimin,below_global_Rphi[]; w4 Rphi values offset5.8e\u22127 from authoritative w2; no real improvement/negative. Support types: four centered types contiguous_triple size3 count9 mass3.811654126534, adjacent_pair size2 count12 mass.616243729185, gap2_pair distance2 size2 count8 mass.371690064521, singleton size1 count156 mass4.20041207976;185 nodes total; prefix-state counts[1,3,7,11,23,23,39,39,39]; unique C values per level[1,2,3,3,1,3,1,1,1]. barG_size sum.027110716433222 residual2.6124e\u22126,RJ+.006288146333; barG_type sum.027113328866836 residual3.33e\u221216,RJ+.006290758767103 equals actual R2; but every support-subset-mod-negation actual type has conditional variance0 and single C value, so type envelope uses crystal-specific actual support labels and recovers gap tautologically\u2014not distribution-free/all-n proof. Finite-state/KKT analysis: type alone insufficient (same type C1 vs1/3); need probability vector/subtree polynomials; finite per fixed n but coefficients unbounded across n, product states multiply, shears7^10, KKT strata exponential; no uniform certificate. No R2/Rphi\u22640; no proof; no\u0398; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent poll.",
 "key_findings": [
  "Grassmannian RREF/hillclimb/SA/search no lower R2 than .006290758767 or Rphi than .429682791149; no negative; w4 tiny2e\u221216 difference roundoff/start; w4 Rphi offset5.8e\u22127 flagged",
  "Pod S w3 pivot-free/single-entry moves equal or worse R2; n9Rphimin Rphi unchanged .429682791149; best Rphi neighbor .483>global",
  "four support types extraction: contiguous_triple9/3.81165,adjacent_pair12/.61624,gap2_pair8/.37169,singleton156/4.20041;185 nodes;barG_type=.027113328866836 residual3.3e\u221216 equals actual gap because each actual type variance0/single C \u2192 tautological crystal-specific, not uniform proof",
  "finite-state/KKT theory no uniform closure; type insufficient; states grow with n/products/shears; no all-n proof",
  "no R2/Rphi\u22640;no counterexample;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase35.txt"
 ]
}
```
