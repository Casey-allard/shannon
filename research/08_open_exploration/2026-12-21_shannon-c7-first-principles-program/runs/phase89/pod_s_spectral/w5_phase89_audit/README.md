# w5_phase89_audit — Phase 89 additive records audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-328** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase89/pod_s_spectral/w5_phase89_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** NEW n9 Kopt independently full-kernel verified; additive products expected; no Phase89 worker outputs at audit time.

## NEW n9 Kopt — w5 independently verified
Kopt = [[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]] (PHASE88_RESULTS new_records.n9_order_optimized_record).
- **w5 full-kernel MITM split4/5 + full hitting:** **rank3,pivots[0,2,4]; all342 nonzero hitting bad0; D47, Z2.4159773526158603.**
- **Rφ=.4189652872167102 (lead .7109784), R2=.1427565657923504, RJ=.08720945371309496, Rfull=−.12452324283567884**, Ea3.0431395869292017,target1.791991106855651,Cfull.18872433680952672. Matches PHASE88_RESULTS ~1e−15. EC in verification JSON.
- **Source discrepancy flagged:** w1 `identity_K_w1` rows differ at cols7,8 from Kopt; they do NOT column-permute to Kopt; independently give D47,Z2.4159773526158608,Rφ=.4246734368029623,R2=.14209591345567318,RJ=.09119397710387256 (worse than Kopt .4189652872). Kopt is verified better independent witness.

## Expected additive products (from verified factors; not yet witness-verified)
- **n48=n21⊕n18⊕n9:** Rφ≈2.186011801044881,D750,813,203,rank16; beats old n482.1906430246775965 by .0046312236327156.
- **n51=n21²⊕n9:** Rφ≈2.312760907552989,D2,801,850,527,rank17.
- **n54=n21²⊕n12:** Rφ≈2.4528839006258956,D9,120,917,673,rank18.
Full expected R2/RJ/Rfull/Ea/target/Cfull/Z in `phase89_additive_expected.json`. Equivalences n39⊕n9 and n30(new1.3658630973848302)⊕n18; n51/n54 prior-record status not specified in assignment/Phase79 table — TBD.

## Pending
No Phase89 w1/w2/w3/w4 outputs present; product witnesses/EC concat/hitting theorem pending. Pass false; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — additive records verified; source discrepancy resolved
- **n9 Kopt:** w5 independent D47,rank3,piv[0,2,4],hit342 bad0,Z2.4159773526158603,**Rφ=.4189652872167102** (w4 .21671067,w2 .21804116 rounding); source discrepancy **resolved**: K_json Kopt and K_w1 order-optimized K differ coordinate representation only, both same D47/hit342/metrics; earlier worse .4246734 was non-order-optimized identity_K rows, not competitor.
- **n48=n21⊕n18⊕n9:** w2/w4 real outputs **Rφ=2.1860118010494647,D750813203,rank16,Z110.44903202719118**,R2=1.2673439294944202,RJ=.8749285470766146,Rfull=−.9588331092092888,Ea16.89823351797483,target9.950737822164012,Cfull.00012441289655768355; **improves old n48 2.1906430246775965 by .00463122363238 — NEW record**. Direct small products n18⊕n9 D97243 directRφ1.2391139908852429 vs additive diff~4e−12; n21⊕n9 D362887 directRφ1.3658630973895125 vs additive diff3.2e−12 (new n30); equivalence n39⊕n9=n30⊕n18 gives same2.1860118010494647,D750813203,rank16,Z110.44903202719118. Hitting by direct-sum factor theorem (full750M not enumerated).
- **n51=n21²⊕n9:** **Rφ=2.312760907553569,D2801850527,rank17,Z148.20386635660435**,R2=1.3499145801866528,RJ=.9195471882971111,Rfull=−1.0608738811130116,Ea18.03364060063143,target10.619336595457444,Cfull7.060124956897566e−05; **prior DP min2.3218677222700927 → improves .0091068147165 — NEW improvement**.
- **n54=n21²⊕n12:** **Rφ=2.45288390062648,D9120917673,rank18,Z198.86444996311855**,R2=1.5412243813732767,RJ=1.0841323020366662,Rfull=−1.0807553185675371,Ea19.019537897153118,target11.1998946465006,Cfull4.030079637933515e−05; **prior DP min2.4528839006258547 → matches within~6e−13 rounding, NOT new improvement.**
- w2/w4 real docs saved; **w1/w3 outputs being saved pending**. Semi-audit caveat; no finite-only Θ claim.

## FINAL UPDATE — w1 coordinate classes; w3 structural metrics; docs gaps
- **w1 real outputs:** n9_headline_A Kopt D47,hit342 bad0,weight_hist[1,0,0,2,2,4,10,18,10,0],Z2.4159773526158603,Rφ=.41896528721671067,R2=.1427565657923504,RJ=.08720945371309363,Rfull=−.1245232428356784,Ea3.0431395869292013,target1.7919911068556507,Cfull.18872433680952672. n9_w1_order_optimized_B K=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] **also D47,Z same, identical stats/hit342/weight_hist; A and B are distinct coordinate-equivalence classes (B_to_A/C_to_A false among362880).** identity_C=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] worse Rφ=.4246734368029619,R2=.14209591345567207; C transforms toB by perm[0,2,1,3,4,5,6,7,8]. Use Kopt A. **Earlier w1 discrepancy resolved:** worse variant C is just non-order-optimized; no metric contradiction.
- **w3 real output:** factors n21,n9,n12 direct MITM/trie; direct products n30=M+n9 D362887,n33=M+n12 D1,181,313; M2 reference D59613841,Z61.34323494222287,Rφ1.8937956203362383.
  - **n51:** rank17,D2801850527,Z148.20386635660435,**Rφ=2.3127609075529483**,R2=1.3499145801857366,RJ=.9195471882968584,Rfull=−1.0608738811130112,Ea18.03364060063143,target10.619336595457444,Cfull7.060124956897563e−05,gap.9628463273672117,per.045348253089273496,margin2.1914739105014966,Iq50.54301967112551,ratio21.853975266558496; **prior DP min2.3218677222700927 → improves .0091068147165.**
  - **n54:** rank18,D9120917673,Z198.86444996311855,**Rφ=2.452883900625854**,R2=1.5412243813723507,RJ1.084132302036413,Rfull=−1.0807553185675358,Ea19.019537897153114,target11.1998946465006,Cfull4.0300796379335135e−05,gap.9116595192535031,per.045423775937515815,margin2.328322174986805,Iq53.56024728282254,ratio21.835622659986733; **prior DP min2.4528839006258547 → matches within~7e−16 rounding, NOT new.**
- **n48 NEW record** (w2/w4 verified); direct small products match~1e−12; equivalence n39⊕n9=n30new⊕n18 same. **w2/w4 real docs saved; w1/w3 docs pending/being saved** flagged. Semi-audit; no finite-only Θ claim.

## w1 docs SAVED — labeling caveat on K variants
w1 README/submission/submission.json/scripts/outputs saved; headline Kopt A independently verified D47,rank3,piv[0,2,4],hitting342 bad0,Rφ=.41896528721671067,R2=.1427565657923504,RJ=.08720945371309363,Rfull=−.1245232428356784,Ea3.0431395869292013,target1.7919911068556507,Cfull.18872433680952672,EC saved. w1 order_optimized_K B also gives identical advertised metrics/EC/D47, but exhaustive all9!=362880 permutations found A and B NOT coordinate-equivalent (B→A false); **C=identity K_rref is coordinate-equiv B (swap cols1,2) and gives .4246734368029619**. **PHASE88 top-level identity metrics .4246734 describe C, while order_optimized_K B gives .418965; field/labeling caveat noted; headline A valid, two inequivalent ties.** Factors: n21 D7721 rank7 hit823542 bad0 Rφ=.9468978101681351,R2=.6035790071966884,Rfull=−.4681753191386666; n18 D2069 rank6 hit117648 bad0 Rφ=.8201487036600725,R2=.5210083565050341,Rfull=−.36613454723494376; n12 D153 rank4 hit2400 bad0 Rφ=.5590882802896218,R2=.3340663669789743,Rfull=−.14440468029020392;all within rounding. Full rows/EC/D digests in w1 01_factor_audit.json. All w1/w2/w4 docs saved; w3 docs pending/being saved. No Rφ≤0; semi-audit; no finite-only Θ claim.
