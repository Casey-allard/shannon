# W3 Phase-90 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase90, tree-6be26c8968d658d3). **Scope:** only `runs/phase90/pod_s_spectral/w3_n9_kopt_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Invariants A/B/C
All rank3,D47,Z2.4159773526158603,hit342bad0,stab2/orbit256,weight hist{0:1,3:2,4:2,5:4,6:10,7:18,8:10}; MI cuts k3,4 (2,3)2ln7,k6(3,3)3ln7 all positive nonproduct.
**A:** piv[0,2,4],free[1,3,5,6,7,8],deg18; Rphi**.4189652872167102**,R2**.14275656579235085**,RJ**.08720945371309319**,Rfull−.12452324283567884,Ea3.0431395869292017,target1.791991106855651,Cfull.18872433680952672,gap.276208721424359,per.0465516985796345,margin**.40191109731368946**,Iq9.00136588136487,ratio21.484753405618.
**B:** same piv/free/deg,D47,same exact stats/margin/Iq. Digest differs; simple invariants weight hist,col signature,pair-support multiset all same.
**C:** piv[0,1,4],free[2,3,5,6,7,8],deg18,D47,same weight hist etc; identity Rphi**.42467343680296143**,R2.1420959134556723,RJ.09119397710386967,Rfull−.12452324283567884,margin.4073697751921388,Iq9.00136588136487,ratio21.195971071629078.
**Inequivalence:** canonical PG(2,7) projective multiset under rowGL3+col permutations: A={001×3,010,011,100,103,142,152}; B=C={001×3,010,011,100,103,116,135}. A differs⇒**A inequivalent to B (and C) even ignoring signs**; B/C same projective config⇒related by rowGL/perm/signs; C order perm[0,2,1,3,4,5,6,7,8] ties best.

## Exact all9! order DP
Held–Karp subset DP over all362,880 orders (inc(S,j) from D; additive Rphi/R2/RJ):
- **A:** global min Rphi**.4189652872167102 at identity [0,1,2,3,4,5,6,7,8] — current order already global optimum; no order lower.** Best R2 **.032853768705292774** at [0,1,5,3,2,4,6,7,8]; best RJ **−.04045772602630815** at [0,1,3,5,2,4,6,7,8].
- **B:** same min Rphi at identity; R2 .032853768705 at[0,1,7,3,2,4,5,6,8]; RJ−.040457726026 at[0,1,3,7,2,4,5,6,8].
- **C:** min Rphi**.4189652872167102 at[0,2,1,3,4,5,6,7,8]**; R2 .032853768705 at[0,2,7,3,1,4,6,7,8]; RJ−.040457726026 at[0,2,3,7,1,4,5,6,8]. Identity C worse due order only; after order ties.
All share same global min Rphi/R2/RJ values; order cannot lower below .418965 for A/B/C.

## Gauge/exhaustive probes on A
- rowGL6/6 valid D47 exact ties; sign4/4 valid D47 exact ties.
- all45 scalings: valid9 only a=6 sign flips,non-sign valid0,D47.
- **exhaustive single replacements3078 rank3 alternatives:277 valid(9.0%)/2801 invalid**,D37–51; **min valid Rphi=base tie .4189652872167102; lower0**; min valid R2**.03923064850964231** at col4 v=[1,5,5]/[6,2,2],D45,Rphi.456913163835,RJ−.008661608725 (R2/RJ lower atRphi cost); next minR2.0540999.
- **exhaustive shears432:130 valid(30.1%)/302 invalid**,D39–51; **min valid Rphi=base tie; lower0**; best ties e.g dst0/src1/c3,D47; min shear R2**.0694417122335762** at dst4/src0/c2,D47,Rphi.467353149460,RJ.009594243002.
- replace2 sample100:1 valid/99 cols[5,8],D49,Rphi.647768040503,R2.379918581111 worse; replace3 0/20.
- **No lower Rphi candidate found** in exact order DP nor structural probes.

## Propagation if n9 lower by Δ>0
n9 new; **n30=n21+n9 current1.3658630973848302 lowersΔ** (rank10,D7721×Dnew,Z product); **n48 current2.186011801045 lowersΔ**; **n51 current2.3127609075529483 lowersΔ** (rank17,D7721²×Dnew). Other current records unaffected unless n9 enters alternatives. No lower found→no actual change.

## Bounds/guidance
Rphi≥R2 strict gap.276208721424;margin.401911097313>0;Iq ratio21.484753405618;no Rphi≤0;no theorem/no evidence/no all-n/no finite-only Θ;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
A current order globally optimal Rphi; exhaustive single replacements/shears no lower (ties only); hitting harsh replace9.0%,shears30.1%,double1%,triple0; rowGL/sign exact; non± scalings invalid. Seek multi-entry/anneal/coordinated multi-column/crossover/nonproduct; R2/RJ-optimized orders available (R2 .03285 vs base .14276) for R2 tracks; A-B genuine inequivalent tie, B/C projectively equivalent; D47 nonproduct all MI positive. Lower n9 would reduce n30,n48,n51.

## Files
README.md,submission.md/json,scripts/01_kopt_theory.py,outputs/01_kopt_theory.json.

## Verdict
Verified A/B/C invariants; A-B inequivalent via PG canonical; exact all9! DP global min Rphi .4189652872167102 for all A/B/C, A identity optimal; best R2 .032853768705/RJ−.040457726026 at other orders. Probes rowGL6/sign4 exact;45 scalings sign9/non-sign0; exhaustive replacements277/3078 valid minRphi tie no lower; exhaustive shears130/432 valid minRphi tie no lower; replace2 1/100 valid worse;replace3 0/20. **No lower Rphi**. Limits: exhaustive single-column only; multi random sample; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
