# c7-v-w5 Phase-40 submission — verified general G=[I7|C14] D9533 R2 1.0823179/Rphi1.5945807; local/perm improvements still far above n21/n9 minima; no R2/Rphi≤0; no proof/Θ; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Verified general non-block 7D hitting G=[I7|C14] from Pod S w1 (late Phase39; runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json): rank7, systematic bad universe78124=5^7−1, auto-covered745418, all823542 nonzero hit bad0. Pod V w4 + Pod E w5 independent: D9533,Z7.832192218161072,m=1.1548106414694087e−11=theta^-21,Ea8.33428293566067,target4.9077475666482435,Cfull.018688330382716643; R2=1.0823178600287804,Rphi=1.594580738672727,RJ=.7866850631939615,Rfull=−.9278915730253372; H−L=2.058242447593 positive; Rfull negative allowed relaxation only. Far above n21 direct minima R2.050201623218,Rphi1.011856245252 and n9 R2.006290758767,Rphi.429682791149; no R2/Rphi≤0/no drop. Local search: Pod E w2 12 planes (single-entry total196,hitting94,evaluated8; colperms2; generator attempts40,hitting1): D range9277–9567; minR2=.917220074911179 at colperm_0, minRphi=1.5648695686282537 at colperm_0; any_R2≤0/Rphi≤0 False,below_n9 both False. Improvements over G base1.0823/1.5946 but still far above n21/n9 minima. Pod E w4 9 trials/3 hitting/4 eval: original D9533,R2 1.0823178600285015,Rphi1.5945807760445758,Rfull−.927891573025351; edit3 D9147 R2 1.112490326567,Rphi1.614406239343 (worse); edit4 D9563 1.083359165326/1.604817859441 (worse); edit9 D9237 1.099140879977/1.584913430889 (phi lower,R2 higher); minR2 original,minRphi edit9; negatives/below n9 lists empty. Pod S w2 sign flip identical within9e−16 (base D9533 R21.0823178600289118,Rphi1.5945807386885908); no improvement. Systematic counts: C nonzero49/98; bad universe78124; cover counts min1 max12 mean4.3222825252 hist{1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2}; per-col bad coverage[31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,22300,22350,22324]; row nonzero[5,14,11,7,3,7,9]; col nonzero C[1,1,2,1,3,3,4,3,4,5,5,5,5,7]. No general lower bound/no proof/noΘ;alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alphaQH2=21;theta open;no Pod T;roots absent poll;no pycache phase40. Correction: my Phase39 audit early poll no general K; Pod S w1 delivered G later; synthesis39 verifies.


## P40-GENERAL-G-VERIFIED — VALID GENERAL-K VERIFICATION: genuine rank7 general n21 hitting G verified independently; D9533/R2 1.082317860029/Rphi1.594580738673/RJ.786685063193/Rfull−.927891573025; no drop/≤0

**Pod:** Pod S w1 Phase39 late, Pod V w4, Pod E w5/w3, Pod V + my audit  
**Claim:** Verified general non-block 7D hitting G=[I7|C14]≤F7^21: rank/hitting/D-trie/R2/Rphi values.

**Checks:**
- `object`: G 7x21=[I7|C14] from runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json; rank7 pivots[0..6]; systemic bad-vector universe U0=5^7−1=78124; auto-covered vectors823542−78124=745418; all823542 nonzero hit{3,4},hitting_bad=0. Pod S w1 lead_check all823542 bad0 rank7; later synthesis39 confirms non-block systematic genuine K; earlier Phase39 audit at poll predated delivery.
- `values`: Pod V w4 independent general_G audit (R2/phi Pod V values in synthesis39) and Pod E w5 independent harness agree: D=9533,Z=7.832192218161072,m=Z/7^14=1.1548106414694087e−11=theta^-21 (m_err3.23e−26); Ea=8.33428293566067,target=4.9077475666482435,C_full=.018688330382716643; R2=1.0823178600287804,Rphi=1.594580738672727,RJ=.7866850631939615,Rfull=−.9278915730253372. Pod E w2 seed and w4 original independently: R2=1.0823178600285015/1.0823178600285068,Rphi=1.5945807760445758/1.5945807386724988; Pod V expected rounded D9533,Ea8.334282936,Cfull.018688330383,target4.907747567,R2 1.082317860029,Rphi1.594580738673,RJ.786685063193,Rfull−.927891573025; diffs≤~1e−10. H−L=14ln7−21lnθ=2.058242447593>0.
- `scope`: Genuine general n21 hitting plane and exact float64 P21 u1 crystal; R2/Rphi far above best known n21 direct minima R2.050201623218,Rphi1.011856245252 and n9 minima R2.006290758767,Rphi.429682791149; Rfull negative allowed relaxation only; no R2/Rphi≤0; no drop; no proof/Θ.

**Exact checks/outcomes:**
- G=[I7|C14] rank7,bad universe78124=5^7−1,auto-covered745418,all823542 nonzero hit bad0;Pod V w4/Pod E w5 verify
- D9533,Z7.832192218161072,m=theta^-21,Ea8.33428293566067,target4.90774756664824,Cfull.0186883303827166
- R2=1.08231786002878,Rphi1.59458073867273,RJ.78668506319396,Rfull−.92789157302534;matches Pod V rounded≤e−10;H−L2.058242447593 positive;far above n21/n9 minima

**Verdict:** VALID GENERAL-K VERIFICATION: genuine rank7 general n21 hitting G verified independently; D9533/R2 1.082317860029/Rphi1.594580738673/RJ.786685063193/Rfull−.927891573025; no drop/≤0
**Proof gaps:** float64 numeric; Rfull negative relaxation only; no general lower bound; no all-n; noΘ
**Prior art:** systematic [I7|C14]/MITM D-trie/hitting standard; late Phase39+Phase40
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase40_report.txt; .../pod_v_verify/c7-v-w4/scripts/audit_general_G.py; .../PHASE39_SYNTHESIS.md

## P40-LOCAL-SEARCH — VALID NEGATIVE/NUMERIC: local edits/perms/sign yield at best R2.917220074911/Rphi1.564869568628 (colperm) or edit9 Rphi1.584913431; still far above n21/n9 minima; no R2/Rphi≤0; no proof

**Pod:** Pod E w2/w4, Pod S w2/w4, Pod V + my audit  
**Claim:** Local Grassmannian/hitting-preserving edits/perms/sign flips around general G; seek R2/Rphi drop toward n9 or negative.

**Checks:**
- `w2`: Pod E w2 12 planes evaluated from G: coverage single_entry_total196,single_entry_hitting94,single_entry_evaluated8,colperms_evaluated2,generator_attempts40,generator_hitting_evaluated1,total_planes12. D range9277–9567. summary min_R2=.917220074911179 at colperm_0; min_Rphi=1.5648695686282537 at colperm_0; any_R2≤0 False,any_Rphi≤0 False; below_n9_R2 False,below_n9_Rphi False. Both are improvements over G base 1.0823/1.5946 but still far above n21 direct minima .050201623/1.011856245 and n9 .006290759/.429682791. No negative/no drop near n9.
- `w4`: Pod E w4 limited systematic C14 entry edits: trials9,hitting_hits3,n_evaluated4,elapsed11.48s. original D9533,R2 1.0823178600285015,Rphi1.5945807760445758,Rfull−.927891573025351,Ea8.334282935660706,target4.907747566648264,Cfull.01868833038271652. edit3 D9147 R2 1.1124903265671664,Rphi1.6144062393432232,Rfull−.8995758778497698 (worse both); edit4 D9563 R2 1.0833591653262493,Rphi1.6048178594405105 (worse both); edit9 D9237 R2 1.0991408799765443,Rphi1.584913430888796 (Rphi lower,R2 higher). min_R2=original,min_Rphi=edit9; negative_R2/negative_Rphi/below_n9_R2/below_n9_Rphi lists empty. note systematic C14 edits only,limited,no perms/shears done.
- `podS`: Pod S w2 perm_sign.log baseline D9533,R2 1.0823178600289118,Rphi1.5945807386885908,RJ.7866850631950673,Rfull−.9278915730253501,Ea8.334282935660704; sign flip R2 1.082317860028911,Rphi1.5945807386885917,RJ.7866850631950681,Rfull−.9278915730253501; diff_R2−8.8818e−16,diff_Rphi+8.8818e−16 numerical identical. Pod S w4 alt_greedy pending at poll; Pod E w1 local_search_G.py script no output at poll.
- `scope`: Local/permutation/sign search finds some improvements over base G (w2 min R2.917220074911/Rphi1.564869568628, still huge) but NO R2/Rphi≤0 and NO drop toward n9/n21 direct minima. Search limited; no proof local/global optimum; noΘ.

**Exact checks/outcomes:**
- w2 12 planes minR2.917220074911 colperm_0,minRphi1.564869568628 colperm_0;any negatives false,below n9 false;D9277–9567
- w4 9 trials/3 hitting/4 eval; original minR2 1.0823178600285;edit9 minRphi1.584913431; edits3/4 worse; negatives/below n9 empty
- Pod S sign flip identical within9e−16;base D9533 R2 1.0823178600289,Rphi1.5945807386886;no negative/no drop near n9

**Verdict:** VALID NEGATIVE/NUMERIC: local edits/perms/sign yield at best R2.917220074911/Rphi1.564869568628 (colperm) or edit9 Rphi1.584913431; still far above n21/n9 minima; no R2/Rphi≤0; no proof
**Proof gaps:** search limited;no perms/shears in w4;Pod S w4/w1 pending;float64;no lower bound;noΘ
**Prior art:** systematic RREF edits/column permutation/sign symmetry/MITM standard; internal Phase40
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n21_local_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/G_search.json; .../pod_s_spectral/w2_optimize_general/outputs/perm_sign.log

## P40-SYSTEMATIC-THEORY — VALID THEORY/COUNTS: systematic cover geometry/counts verified; general G high R2/Rphi,D9533; no obstruction/improvement proof

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** Systematic G=[I7|C14] cover counts/geometry; effect on D/trie/target and possible lowering.

**Checks:**
- `counts`: G rank7; C shape7x14 nonzero49/98; bad universe U0=78124=5^7−1; total823542; auto-covered745418; uncovered bad0; cover counts over bad vectors min1,max12,mean4.322282525216322,hist{1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2}. Per-column bad coverage [31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,22300,22350,22324]. Row nonzero counts[5,14,11,7,3,7,9]; col nonzero counts C[1,1,2,1,3,3,4,3,4,5,5,5,5,7].
- `meaning`: Systematic G=[I7|C14]: first7 identity coordinates auto-cover nonzero coefficient k with some k_i∈{3,4} (total745418); remaining bad vectors have first7 coords in{0,1,2,5,6} (5^7−1=78124); C14 must hit these. General G D9533 > n21 direct D4719; target4.907747567,Ea8.334282936,C_full.018688330383,R2 1.082317860,Rphi1.594580739. Edits/order change D/trie/target; no obstruction theorem; general K could in principle alter collision tails but no evidence lower; no proof; noΘ.
- `w3`: Pod S w3 cover strategy theory/alternative greedy; Pod E w1 local_search_G.py script no output poll; Pod S w1 more covers script; no new verified K beyond G.

**Exact checks/outcomes:**
- rank7;C nonzero49/98;bad universe78124=5^7−1;auto745418;uncovered0;cover mean4.32228 hist min1 max12
- per-column bad coverage31250..22324;row counts[5,14,11,7,3,7,9];col counts[1,1,2,1,3,3,4,3,4,5,5,5,5,7]
- D9533>direct4719,Ea8.334282936,target4.907747567; no obstruction/no evidence lower/no proof/Θ

**Verdict:** VALID THEORY/COUNTS: systematic cover geometry/counts verified; general G high R2/Rphi,D9533; no obstruction/improvement proof
**Proof gaps:** theory no constructed better K; no general proof; no all-n;noΘ
**Prior art:** systematic systematic-form covering/MITM standard; internal Phase40
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_systematic_theory.json; .../pod_s_spectral/w3_cover_strategy/README.md

## P40-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested incl general G; n21 best R2.050201623218,Rphi1.011856245252;n9 bestR2.006290758767,global Rphi.429682791149 unchanged; Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. General G Rfull−.927891573025 negative allowed relaxation,RJK.786685063194,R2/Rphi positive. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl general G;n9/n21 minima unchanged;G Rfull negative relaxation only;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no general lower bound;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE39_SYNTHESIS.md

## P40-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Systematic [I7|C14] hitting-set-cover/MITM D-trie/RREF local edits/column perms/sign symmetry standard; internal Phase39/40; no external prior hit.
- `hygiene`: Root E/S absent at poll. Correction to my Phase39 audit snapshot: at its early poll no general K delivered; Pod S w1 delivered G later, verified in synthesis39; Phase40 treats G as verified baseline (rank7,bad0,D9533,R2 1.082317860029,Rphi1.594580738673). Pod V w4 audit_general_G.out only ResourceWarning traceback from unclosed file, no computed values visible in that .out; Pod V R2/phi values from synthesis39 and Pod E w5 independent harness agree; Pod E w5 PASS general_G.rank_hitting_Dtrie + inventory only, not optimizer certificate. Pod E w1 local_search_G.py script no output poll; Pod S w4 alt_greedy pending; Pod S w2 perm sign only; Pod S w5 baselines early only. No pycache phase40 at poll;no npy from me;no Pod T;binary npys prior flagged.

**Exact checks/outcomes:**
- prior standard/internal;correct Phase39 poll note G delivered late;Pod V w4 out only ResourceWarning traces but values synthesis39/w5 agree;w5 PASS baseline verification not optimizer
- no R2/Rphi≤0;no drop near n9;no general proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase40.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Verified general non-block 7D hitting G=[I7|C14] from Pod S w1 (late Phase39; runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json): rank7, systematic bad universe78124=5^7\u22121, auto-covered745418, all823542 nonzero hit bad0. Pod V w4 + Pod E w5 independent: D9533,Z7.832192218161072,m=1.1548106414694087e\u221211=theta^-21,Ea8.33428293566067,target4.9077475666482435,Cfull.018688330382716643; R2=1.0823178600287804,Rphi=1.594580738672727,RJ=.7866850631939615,Rfull=\u2212.9278915730253372; H\u2212L=2.058242447593 positive; Rfull negative allowed relaxation only. Far above n21 direct minima R2.050201623218,Rphi1.011856245252 and n9 R2.006290758767,Rphi.429682791149; no R2/Rphi\u22640/no drop. Local search: Pod E w2 12 planes (single-entry total196,hitting94,evaluated8; colperms2; generator attempts40,hitting1): D range9277\u20139567; minR2=.917220074911179 at colperm_0, minRphi=1.5648695686282537 at colperm_0; any_R2\u22640/Rphi\u22640 False,below_n9 both False. Improvements over G base1.0823/1.5946 but still far above n21/n9 minima. Pod E w4 9 trials/3 hitting/4 eval: original D9533,R2 1.0823178600285015,Rphi1.5945807760445758,Rfull\u2212.927891573025351; edit3 D9147 R2 1.112490326567,Rphi1.614406239343 (worse); edit4 D9563 1.083359165326/1.604817859441 (worse); edit9 D9237 1.099140879977/1.584913430889 (phi lower,R2 higher); minR2 original,minRphi edit9; negatives/below n9 lists empty. Pod S w2 sign flip identical within9e\u221216 (base D9533 R21.0823178600289118,Rphi1.5945807386885908); no improvement. Systematic counts: C nonzero49/98; bad universe78124; cover counts min1 max12 mean4.3222825252 hist{1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2}; per-col bad coverage[31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,22300,22350,22324]; row nonzero[5,14,11,7,3,7,9]; col nonzero C[1,1,2,1,3,3,4,3,4,5,5,5,5,7]. No general lower bound/no proof/no\u0398;alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alphaQH2=21;theta open;no Pod T;roots absent poll;no pycache phase40. Correction: my Phase39 audit early poll no general K; Pod S w1 delivered G later; synthesis39 verifies.",
 "key_findings": [
  "G=[I7|C14] verified rank7,bad0 all823542;bad universe78124=5^7\u22121,auto-covered745418;Pod V w4/Pod E w5 agree",
  "G D9533,Ea8.33428293566067,target4.90774756664824,Cfull.0186883303827166,R2 1.08231786002878,Rphi1.59458073867273,RJ.78668506319396,Rfull\u2212.92789157302534;H\u2212L2.058242447593;far above n21/n9 minima",
  "w2 12 planes minR2.917220074911/minRphi1.564869568628 colperm_0 (improvement over base but still far above n21 direct/n9); no negatives/below n9",
  "w4 edits3/4 worse,edit9 phi lower1.584913431/R2higher1.09914; minR2 original; Pod S sign flip identical9e\u221216; no R2/Rphi\u22640/no drop toward n9",
  "systematic cover counts C49/98,cover mean4.32228 min1 max12,row/col nonzeros;no obstruction/no proof/no\u0398;alphaC74 only[108,112]never108 upper;no Pod T;roots absent poll;no pycache phase40"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase40.txt"
 ]
}
```
